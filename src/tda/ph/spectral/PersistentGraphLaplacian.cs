// src/tda/ph/spectral/PersistentGraphLaplacian.cs
#nullable enable
using System;
using System.Collections.Generic;
using Graphs.Primitives;
using Maths.LinAlg;

namespace TDA.Ph.Spectral;

/// <summary>
/// Result of the degree-0 persistent up-Laplacian <c>Δ₀,up^(K,L)</c> (equivalently, the
/// Kron-reduced electrical network on <c>m</c> terminal vertices or contracted vertex cores).
/// </summary>
public sealed class PersistentGraphLaplacianResult
{
    /// <summary>Symmetric PSD <c>m × m</c> Kron-reduced Laplacian <c>Δ₀,up^(K,L)</c> with zero row sums.</summary>
    public double[,] Matrix { get; }

    /// <summary>Ascending eigenvalues <c>λ₀ ≤ λ₁ ≤ … ≤ λ_{m−1}</c> of <see cref="Matrix"/>.</summary>
    public double[] Eigenvalues { get; }

    /// <summary>Exact persistent 0-Betti number <c>β₀^(K,L) = nullity(Δ₀,up^(K,L))</c>: the number of
    /// connected components of <c>L</c> containing at least one terminal core.</summary>
    public int PersistentBetti0 { get; }

    /// <summary>Algebraic connectivity <c>λ₁</c> across the <c>m</c> terminals (<c>0</c> when disconnected or <c>m &lt; 2</c>).
    /// For <c>m = 2</c>, <c>λ₁ = 2 · EffectiveConductance(0, 1)</c> decays smoothly to <c>0</c> as the bridge weakens.</summary>
    public double AlgebraicConnectivity => Eigenvalues.Length >= 2 ? Math.Max(0.0, Eigenvalues[1]) : 0.0;

    /// <summary>Smallest non-zero eigenvalue of <see cref="Matrix"/> above the <see cref="PersistentBetti0"/>
    /// harmonic zero modes (<c>0</c> when all eigenvalues vanish).</summary>
    public double SmallestPositiveEigenvalue =>
        PersistentBetti0 < Eigenvalues.Length ? Math.Max(0.0, Eigenvalues[PersistentBetti0]) : 0.0;

    /// <summary>Maximum CG iterations used across interior bridging components.</summary>
    public int MaxSolverIterations { get; }

    /// <summary>Whether every interior bridging solve met the requested tolerance.</summary>
    public bool AllConverged { get; }

    private readonly int[] _componentOfTerminal;

    internal PersistentGraphLaplacianResult(
        double[,] matrix,
        double[] eigenvalues,
        int persistentBetti0,
        int[] componentOfTerminal,
        int maxSolverIterations,
        bool allConverged)
    {
        Matrix = matrix;
        Eigenvalues = eigenvalues;
        PersistentBetti0 = persistentBetti0;
        _componentOfTerminal = componentOfTerminal;
        MaxSolverIterations = maxSolverIterations;
        AllConverged = allConverged;
    }

    /// <summary>Direct off-diagonal Kron conductance <c>−Δ[a, b] ≥ 0</c> in the <c>m</c>-terminal mesh.</summary>
    public double DirectConductance(int coreA, int coreB)
    {
        ValidateTerminal(coreA);
        ValidateTerminal(coreB);
        if (coreA == coreB) return 0.0;
        return Math.Max(0.0, -Matrix[coreA, coreB]);
    }

    /// <summary>
    /// Exact two-terminal effective conductance <c>1 / R_eff(a, b)</c> between terminals
    /// <paramref name="coreA"/> and <paramref name="coreB"/> with all other terminals floating
    /// (<c>0</c> when they lie in distinct connected components of <c>L</c>).
    /// </summary>
    public double EffectiveConductance(int coreA, int coreB)
    {
        ValidateTerminal(coreA);
        ValidateTerminal(coreB);
        if (coreA == coreB)
            throw new ArgumentException("Two-terminal effective conductance requires distinct terminals.");

        if (_componentOfTerminal[coreA] != _componentOfTerminal[coreB])
            return 0.0;

        int m = Eigenvalues.Length;
        if (m == 2)
            return DirectConductance(0, 1);

        // Compute R_eff(a, b) = (e_a - e_b)^T Δ^+ (e_a - e_b) on the small m x m Kron Laplacian.
        IReadOnlyList<EigenPair> pairs = SpectralMath.BottomK(Matrix, m);
        double rEff = 0.0;
        for (int k = PersistentBetti0; k < pairs.Count; k++)
        {
            double lam = pairs[k].Lambda;
            if (lam <= 1e-13) continue;
            double diff = pairs[k].Vector[coreA] - pairs[k].Vector[coreB];
            rEff += (diff * diff) / lam;
        }

        return rEff > 0.0 ? 1.0 / rEff : 0.0;
    }

    private void ValidateTerminal(int idx)
    {
        if ((uint)idx >= (uint)Eigenvalues.Length)
            throw new ArgumentOutOfRangeException(nameof(idx));
    }
}

/// <summary>
/// Degree-0 persistent up-Laplacian <c>Δ₀,up^(K,L) = L_KK − L_KI L_II⁻¹ L_IK</c>
/// (Mémoli–Wan–Wang; Wolf–Fan–Monod) and multi-terminal Kron conductance reduction over
/// sparse graphs via component-localized Preconditioned Conjugate Gradient (<see cref="ConjugateGradient"/>).
/// </summary>
public static class PersistentGraphLaplacian
{
    /// <summary>
    /// Computes <c>Δ₀,up^(K,L)</c> for the vertex inclusion <c>K ↪ L</c>, where <paramref name="terminalVertices"/>
    /// lists the distinct vertices of <c>K</c> and <paramref name="ambientGraph"/> supplies positive edge
    /// conductances (zero-weight slots are treated as absent; negative weights throw).
    /// </summary>
    public static PersistentGraphLaplacianResult Compute(
        CsrGraph ambientGraph,
        IReadOnlyList<int> terminalVertices,
        double tolerance = 1e-11,
        int maxIterations = 1000)
    {
        ArgumentNullException.ThrowIfNull(terminalVertices);
        var cores = new int[terminalVertices.Count][];
        for (int i = 0; i < terminalVertices.Count; i++)
            cores[i] = new[] { terminalVertices[i] };

        return ComputeCoreNetwork(ambientGraph, cores, tolerance, maxIterations);
    }

    /// <summary>
    /// Computes <c>Δ₀,up^(K,L)</c> on a thresholded per-edge field (such as SPC co-membership or spin
    /// agreement <c>δ̄_e(T)</c> parallel to <see cref="CsrGraph.Targets"/>), retaining edges with
    /// <c>edgeField[slot] ≥ threshold</c>. When <paramref name="unitConductance"/> is <see langword="true"/>,
    /// retained edges carry conductance <c>1.0</c>; otherwise they carry <c>edgeField[slot]</c>.
    /// </summary>
    public static PersistentGraphLaplacianResult ComputeFromEdgeField(
        CsrGraph substrate,
        ReadOnlySpan<double> edgeField,
        double threshold,
        IReadOnlyList<int> terminalVertices,
        bool unitConductance = false,
        double tolerance = 1e-11,
        int maxIterations = 1000)
    {
        ArgumentNullException.ThrowIfNull(terminalVertices);
        var cores = new int[terminalVertices.Count][];
        for (int i = 0; i < terminalVertices.Count; i++)
            cores[i] = new[] { terminalVertices[i] };

        return ComputeCoreNetworkFromEdgeField(
            substrate, edgeField, threshold, cores, unitConductance, tolerance, maxIterations);
    }

    /// <summary>
    /// Contracts <c>m</c> disjoint non-empty vertex cores <c>S₀, …, S_{m−1} ⊆ V(L)</c> into terminal
    /// supernodes and computes the <c>m × m</c> Schur/Kron persistent up-Laplacian eliminating
    /// <c>V(L) \ ⋃ S_r</c>. Singleton cores <c>S_r = {v_r}</c> recover <see cref="Compute"/> identically.
    /// </summary>
    public static PersistentGraphLaplacianResult ComputeCoreNetwork(
        CsrGraph ambientGraph,
        IReadOnlyList<IReadOnlyList<int>> cores,
        double tolerance = 1e-11,
        int maxIterations = 1000)
    {
        ReadOnlySpan<double> weights = ambientGraph.Weights.AsSpan();
        for (int e = 0; e < weights.Length; e++)
        {
            if (double.IsNaN(weights[e]) || weights[e] < 0.0)
                throw new ArgumentException(
                    $"PersistentGraphLaplacian requires non-negative finite edge conductances; got {weights[e]}.",
                    nameof(ambientGraph));
        }

        return SolveCoreNetwork(ambientGraph, weights, minThreshold: double.Epsilon, cores, unitConductance: false, tolerance, maxIterations);
    }

    /// <summary>
    /// Core-contracted overload of <see cref="ComputeFromEdgeField"/> for multi-core SPC splits.
    /// </summary>
    public static PersistentGraphLaplacianResult ComputeCoreNetworkFromEdgeField(
        CsrGraph substrate,
        ReadOnlySpan<double> edgeField,
        double threshold,
        IReadOnlyList<IReadOnlyList<int>> cores,
        bool unitConductance = false,
        double tolerance = 1e-11,
        int maxIterations = 1000)
    {
        if (edgeField.Length != substrate.Targets.Length)
            throw new ArgumentException(
                $"Edge field length ({edgeField.Length}) must equal substrate CSR slot count ({substrate.Targets.Length}).",
                nameof(edgeField));

        if (!unitConductance && threshold < 0.0)
        {
            for (int e = 0; e < edgeField.Length; e++)
            {
                if (edgeField[e] >= threshold && edgeField[e] < 0.0)
                    throw new ArgumentException("Retained edge conductances must be non-negative.", nameof(edgeField));
            }
        }

        return SolveCoreNetwork(substrate, edgeField, threshold, cores, unitConductance, tolerance, maxIterations);
    }

    private static PersistentGraphLaplacianResult SolveCoreNetwork(
        CsrGraph graph,
        ReadOnlySpan<double> slotField,
        double minThreshold,
        IReadOnlyList<IReadOnlyList<int>> cores,
        bool unitConductance,
        double tolerance,
        int maxIterations)
    {
        ArgumentNullException.ThrowIfNull(cores);
        int n = graph.NodeCount;
        int m = cores.Count;
        if (m == 0)
            return new PersistentGraphLaplacianResult(
                new double[0, 0], Array.Empty<double>(), 0, Array.Empty<int>(), 0, true);

        // Map each vertex v -> core index [0..m-1], or -1 for interior vertices I = V \ U S_r.
        var coreOf = new int[n];
        Array.Fill(coreOf, -1);
        for (int r = 0; r < m; r++)
        {
            IReadOnlyList<int> members = cores[r] ?? throw new ArgumentNullException(nameof(cores));
            if (members.Count == 0)
                throw new ArgumentException($"Core {r} must contain at least one vertex.", nameof(cores));

            for (int k = 0; k < members.Count; k++)
            {
                int v = members[k];
                if ((uint)v >= (uint)n)
                    throw new ArgumentOutOfRangeException(nameof(cores), $"Vertex {v} in core {r} is outside [0, {n}).");
                if (coreOf[v] >= 0)
                    throw new ArgumentException($"Vertex {v} appears in both core {coreOf[v]} and core {r}; cores must be disjoint.", nameof(cores));
                coreOf[v] = r;
            }
        }

        var delta = new double[m, m];
        ReadOnlySpan<int> rowPtrs = graph.RowPointers.AsSpan();
        ReadOnlySpan<int> targets = graph.Targets.AsSpan();

        // Full connectivity union-find over contracted terminals + active edges (exact persistent Betti_0).
        // Index 0..n-1 are vertices; core members are unioned first.
        var fullUf = new DisjointSet(n);
        for (int r = 0; r < m; r++)
        {
            int anchor = cores[r][0];
            for (int k = 1; k < cores[r].Count; k++)
                fullUf.Union(anchor, cores[r][k]);
        }

        // Interior-only connected components via union-find on vertices with coreOf[u] == -1.
        var interiorUf = new DisjointSet(n);

        for (int u = 0; u < n; u++)
        {
            int cu = coreOf[u];
            int end = rowPtrs[u + 1];
            for (int e = rowPtrs[u]; e < end; e++)
            {
                int v = targets[e];
                if (v <= u) continue;

                double raw = slotField[e];
                if (!(raw >= minThreshold)) continue;
                double w = unitConductance ? 1.0 : raw;
                if (w <= 0.0) continue;

                fullUf.Union(u, v);
                int cv = coreOf[v];

                if (cu >= 0 && cv >= 0)
                {
                    if (cu != cv)
                    {
                        delta[cu, cv] -= w;
                        delta[cv, cu] -= w;
                        delta[cu, cu] += w;
                        delta[cv, cv] += w;
                    }
                }
                else if (cu < 0 && cv < 0)
                {
                    interiorUf.Union(u, v);
                }
            }
        }

        // Group interior vertices by their interior component root.
        var compNodes = new Dictionary<int, List<int>>();
        for (int u = 0; u < n; u++)
        {
            if (coreOf[u] >= 0) continue;
            int root = interiorUf.Find(u);
            if (!compNodes.TryGetValue(root, out List<int>? list))
            {
                list = new List<int>();
                compNodes[root] = list;
            }
            list.Add(u);
        }

        var localIdx = new int[n];
        Array.Fill(localIdx, -1);

        int maxItersUsed = 0;
        bool allConverged = true;

        foreach (List<int> nodes in compNodes.Values)
        {
            int cSize = nodes.Count;
            for (int i = 0; i < cSize; i++)
                localIdx[nodes[i]] = i;

            // Discover which terminal cores touch this interior component and build its grounded CSR Laplacian.
            var touchedCores = new List<int>();
            var coreLocalCol = new Dictionary<int, int>();

            int nnz = 0;
            for (int i = 0; i < cSize; i++)
            {
                int u = nodes[i];
                for (int e = rowPtrs[u]; e < rowPtrs[u + 1]; e++)
                {
                    double raw = slotField[e];
                    if (!(raw >= minThreshold)) continue;
                    double w = unitConductance ? 1.0 : raw;
                    if (w <= 0.0) continue;

                    int v = targets[e];
                    int cv = coreOf[v];
                    if (cv >= 0)
                    {
                        if (!coreLocalCol.ContainsKey(cv))
                        {
                            coreLocalCol[cv] = touchedCores.Count;
                            touchedCores.Add(cv);
                        }
                    }
                    else if (localIdx[v] >= 0 && v != u)
                    {
                        nnz++;
                    }
                }
            }

            // Dead-end or isolated component: touches <= 1 terminal core => zero net conductance between distinct cores!
            if (touchedCores.Count <= 1)
            {
                for (int i = 0; i < cSize; i++)
                    localIdx[nodes[i]] = -1;
                continue;
            }

            int p = touchedCores.Count;
            var cRowPtr = new int[cSize + 1];
            var cTargets = new int[nnz];
            var cWeights = new double[nnz];
            var cDiag = new double[cSize];
            var boundaryLeak = new double[cSize * p]; // column-major: col t is -L_{C, touchedCores[t]}

            int slot = 0;
            for (int i = 0; i < cSize; i++)
            {
                cRowPtr[i] = slot;
                int u = nodes[i];
                double diag = 0.0;

                for (int e = rowPtrs[u]; e < rowPtrs[u + 1]; e++)
                {
                    int v = targets[e];
                    if (v == u) continue;

                    double raw = slotField[e];
                    if (!(raw >= minThreshold)) continue;
                    double w = unitConductance ? 1.0 : raw;
                    if (w <= 0.0) continue;

                    diag += w;
                    int cv = coreOf[v];
                    if (cv >= 0)
                    {
                        int col = coreLocalCol[cv];
                        boundaryLeak[col * cSize + i] += w;
                    }
                    else
                    {
                        int j = localIdx[v];
                        cTargets[slot] = j;
                        cWeights[slot] = w;
                        slot++;
                    }
                }

                cDiag[i] = diag;
            }
            cRowPtr[cSize] = slot;

            // Add the boundary degree D_{K, C} for touched cores, then subtract L_{KC} L_{CC}^{-1} L_{CK}.
            // Solve only the first (p - 1) columns via PCG; column (p - 1) is 1_C - sum_{t < p - 1} X_{:, t} by Kirchhoff conservation.
            int solveCols = p - 1;
            var xCols = new double[cSize * p];
            var op = new GroundedComponentOperator(cSize, cRowPtr, cTargets, cWeights, cDiag);
            var precond = new GroundedJacobiPreconditioner(cDiag);

            ConjugateGradient.Result cg = ConjugateGradient.Solve(
                op,
                boundaryLeak.AsSpan(0, cSize * solveCols),
                xCols.AsSpan(0, cSize * solveCols),
                columns: solveCols,
                options: new ConjugateGradient.Options
                {
                    MaxIterations = maxIterations,
                    Tolerance = tolerance,
                    Preconditioner = precond,
                });

            if (cg.Iterations > maxItersUsed) maxItersUsed = cg.Iterations;
            allConverged &= cg.Converged;

            int lastOff = (p - 1) * cSize;
            for (int i = 0; i < cSize; i++)
            {
                double rem = 1.0;
                for (int t = 0; t < solveCols; t++)
                    rem -= xCols[t * cSize + i];
                xCols[lastOff + i] = rem;
            }

            // Accumulate Schur contribution onto touched terminal pairs:
            // For a != b, Δ[r_a, r_b] -= B_{:, a}^T X_{:, b}, where B_{:, a} = -L_{C, r_a} >= 0.
            for (int a = 0; a < p; a++)
            {
                int ra = touchedCores[a];
                int offA = a * cSize;
                for (int b = a + 1; b < p; b++)
                {
                    int rb = touchedCores[b];
                    int offB = b * cSize;

                    double ab = 0.0;
                    double ba = 0.0;
                    for (int i = 0; i < cSize; i++)
                    {
                        ab += boundaryLeak[offA + i] * xCols[offB + i];
                        ba += boundaryLeak[offB + i] * xCols[offA + i];
                    }

                    double cond = Math.Max(0.0, 0.5 * (ab + ba));
                    delta[ra, rb] -= cond;
                    delta[rb, ra] -= cond;
                }
            }

            for (int i = 0; i < cSize; i++)
                localIdx[nodes[i]] = -1;
        }

        // Enforce exact zero row-sums on the diagonal so constant vectors per component lie in ker(Δ) to machine precision.
        for (int r = 0; r < m; r++)
        {
            double diag = 0.0;
            for (int s = 0; s < m; s++)
                if (s != r)
                    diag -= delta[r, s];
            delta[r, r] = diag;
        }

        // Exact persistent Betti_0: distinct fullUf roots across the m cores.
        var rootToCompId = new Dictionary<int, int>();
        var compOfTerminal = new int[m];
        for (int r = 0; r < m; r++)
        {
            int root = fullUf.Find(cores[r][0]);
            if (!rootToCompId.TryGetValue(root, out int cid))
            {
                cid = rootToCompId.Count;
                rootToCompId[root] = cid;
            }
            compOfTerminal[r] = cid;
        }

        int persistentBetti0 = rootToCompId.Count;
        IReadOnlyList<EigenPair> pairs = SpectralMath.BottomK(delta, m);
        var evals = new double[m];
        for (int i = 0; i < m; i++)
            evals[i] = i < persistentBetti0 ? 0.0 : Math.Max(0.0, pairs[i].Lambda);

        return new PersistentGraphLaplacianResult(
            delta, evals, persistentBetti0, compOfTerminal, maxItersUsed, allConverged);
    }

    private sealed class GroundedComponentOperator : ILinearOperator
    {
        private readonly int _n;
        private readonly int[] _rowPtr;
        private readonly int[] _targets;
        private readonly double[] _weights;
        private readonly double[] _diag;

        public GroundedComponentOperator(int n, int[] rowPtr, int[] targets, double[] weights, double[] diag)
        {
            _n = n;
            _rowPtr = rowPtr;
            _targets = targets;
            _weights = weights;
            _diag = diag;
        }

        public int Dimension => _n;

        public void Apply(ReadOnlySpan<double> block, Span<double> result, int columns)
        {
            int n = _n;
            for (int c = 0; c < columns; c++)
            {
                int off = c * n;
                for (int i = 0; i < n; i++)
                {
                    double sum = _diag[i] * block[off + i];
                    int end = _rowPtr[i + 1];
                    for (int e = _rowPtr[i]; e < end; e++)
                        sum -= _weights[e] * block[off + _targets[e]];
                    result[off + i] = sum;
                }
            }
        }
    }

    private sealed class GroundedJacobiPreconditioner : IPreconditioner
    {
        private readonly double[] _invDiag;

        public GroundedJacobiPreconditioner(double[] diag)
        {
            _invDiag = new double[diag.Length];
            for (int i = 0; i < diag.Length; i++)
                _invDiag[i] = diag[i] > 1e-15 ? 1.0 / diag[i] : 1.0;
        }

        public void Apply(ReadOnlySpan<double> residualBlock, Span<double> resultBlock, int columns)
        {
            int n = _invDiag.Length;
            for (int c = 0; c < columns; c++)
            {
                int off = c * n;
                for (int i = 0; i < n; i++)
                    resultBlock[off + i] = residualBlock[off + i] * _invDiag[i];
            }
        }
    }

    private sealed class DisjointSet
    {
        private readonly int[] _parent;
        private readonly int[] _rank;

        public DisjointSet(int n)
        {
            _parent = new int[n];
            _rank = new int[n];
            for (int i = 0; i < n; i++)
                _parent[i] = i;
        }

        public int Find(int x)
        {
            while (_parent[x] != x)
            {
                _parent[x] = _parent[_parent[x]];
                x = _parent[x];
            }
            return x;
        }

        public void Union(int a, int b)
        {
            int ra = Find(a), rb = Find(b);
            if (ra == rb) return;
            if (_rank[ra] < _rank[rb]) (ra, rb) = (rb, ra);
            _parent[rb] = ra;
            if (_rank[ra] == _rank[rb]) _rank[ra]++;
        }
    }
}
