#nullable enable
using System;
using System.Collections.Generic;
using Graphs.Primitives;
using Maths.LinAlg;
using Maths.Rng;

namespace Graphs.Spectral;

/// <summary>
/// Strategy used by <see cref="EffectiveResistance.ComputeEdgeWeights"/> to evaluate effective
/// resistance distances on connected components of a weighted graph.
/// </summary>
public enum EffectiveResistanceMode
{
    /// <summary>
    /// Exact grounded <see cref="DenseCholesky"/> on components with at most
    /// <see cref="EffectiveResistanceOptions.ExactComponentMaxNodes"/> ungrounded vertices, and
    /// Spielman–Srivastava Johnson–Lindenstrauss projections solved via grounded Jacobi-preconditioned
    /// <see cref="ConjugateGradient"/> on larger components.
    /// </summary>
    Auto = 0,

    /// <summary>
    /// Exact resistance on every component (grounded <see cref="DenseCholesky"/> up to order 2048,
    /// falling back to per-edge grounded Jacobi-PCG above 2048 so memory stays linear).
    /// </summary>
    Exact = 1,

    /// <summary>
    /// Spielman–Srivastava Johnson–Lindenstrauss random Rademacher projections solved via matrix-free
    /// grounded Jacobi-PCG across the full Laplacian spectrum (unbiased, <c>O(s·|E|·iters)</c>,
    /// zero <c>O(N³)</c> dense eigendecomposition).
    /// </summary>
    JohnsonLindenstrauss = 2,
}

/// <summary>
/// Solver configuration for <see cref="EffectiveResistance.ComputeEdgeWeights"/>.
/// </summary>
public sealed record EffectiveResistanceOptions
{
    public EffectiveResistanceMode Mode { get; init; } = EffectiveResistanceMode.Auto;

    /// <summary>
    /// Maximum grounded order <c>|C| − 1</c> solved via exact <see cref="DenseCholesky"/> when
    /// <see cref="Mode"/> is <see cref="EffectiveResistanceMode.Auto"/>.
    /// </summary>
    public int ExactComponentMaxNodes { get; init; } = 256;

    /// <summary>
    /// Number of Spielman–Srivastava Rademacher projection rows <c>s</c> (<c>≈ 24 log n / ε²</c>;
    /// <c>96</c> gives ~10–14% per-edge relative concentration across all frequencies).
    /// </summary>
    public int JlDimensions { get; init; } = 96;

    public double CgTolerance { get; init; } = 1e-10;
    public int CgMaxIterations { get; init; } = 2_000;
    public int Seed { get; init; } = 12345;
}

/// <summary>
/// Effective resistance distances on weighted graphs (DBK2023 gate metric).
/// Conductance weights enter the weighted combinatorial Laplacian; output <c>R_eff</c> values
/// are the filtration metric — never raw couplings or ambient distances.
/// </summary>
public static class EffectiveResistance
{
    public const double DefaultTailEpsilon = 1e-2;
    public const int DefaultKMax = 256;
    private const double LambdaTolerance = 1e-12;
    private const int InitialK = 8;
    private const int MaxDenseCholeskyOrder = 2_048;
    private const int JlSolveBatchSize = 16;

    private readonly record struct CanonicalEdge(int U, int V, double Conductance);

    /// <summary>
    /// Computes effective resistances on every canonical undirected edge (<c>u &lt; v</c>) of
    /// <paramref name="graph"/> without truncated spectral sums or <c>O(N³)</c> eigendecomposition:
    /// small connected components use exact grounded <see cref="DenseCholesky"/>, while larger
    /// components use Spielman–Srivastava JL projections with Jacobi-preconditioned
    /// <see cref="ConjugateGradient"/>.
    /// </summary>
    public static Dictionary<(int Lo, int Hi), double> ComputeEdgeWeights(
        CsrGraph graph,
        EffectiveResistanceOptions? options = null)
    {
        options ??= new EffectiveResistanceOptions();
        if (options.ExactComponentMaxNodes < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "ExactComponentMaxNodes must be non-negative.");
        if (options.JlDimensions <= 0)
            throw new ArgumentOutOfRangeException(nameof(options), "JlDimensions must be positive.");
        if (options.CgTolerance <= 0.0 || double.IsNaN(options.CgTolerance))
            throw new ArgumentOutOfRangeException(nameof(options), "CgTolerance must be positive.");
        if (options.CgMaxIterations <= 0)
            throw new ArgumentOutOfRangeException(nameof(options), "CgMaxIterations must be positive.");

        int n = graph.NodeCount;
        var result = new Dictionary<(int Lo, int Hi), double>();
        if (n <= 1 || graph.Targets.Length == 0)
            return result;

        List<CanonicalEdge> edges = ExtractCanonicalEdges(graph);
        if (edges.Count == 0)
            return result;

        var uf = new UnionFind(n);
        for (int i = 0; i < edges.Count; i++)
            uf.Union(edges[i].U, edges[i].V);

        var compIdByRoot = new Dictionary<int, int>();
        var compNodes = new List<List<int>>();
        var nodeToComp = new int[n];
        var nodeToLocal = new int[n];
        Array.Fill(nodeToComp, -1);

        for (int i = 0; i < edges.Count; i++)
        {
            CanonicalEdge ce = edges[i];
            int root = uf.Find(ce.U);
            if (!compIdByRoot.TryGetValue(root, out int cid))
            {
                cid = compNodes.Count;
                compIdByRoot[root] = cid;
                compNodes.Add(new List<int>());
            }

            if (nodeToComp[ce.U] < 0)
            {
                nodeToComp[ce.U] = cid;
                nodeToLocal[ce.U] = compNodes[cid].Count;
                compNodes[cid].Add(ce.U);
            }

            if (nodeToComp[ce.V] < 0)
            {
                nodeToComp[ce.V] = cid;
                nodeToLocal[ce.V] = compNodes[cid].Count;
                compNodes[cid].Add(ce.V);
            }
        }

        var compEdges = new List<CanonicalEdge>[compNodes.Count];
        for (int c = 0; c < compNodes.Count; c++)
            compEdges[c] = new List<CanonicalEdge>();
        for (int i = 0; i < edges.Count; i++)
            compEdges[nodeToComp[edges[i].U]].Add(edges[i]);

        int[] compSeeds = SeedTree.Derive(options.Seed, compNodes.Count);

        for (int c = 0; c < compNodes.Count; c++)
        {
            List<int> verts = compNodes[c];
            List<CanonicalEdge> cEdges = compEdges[c];
            int compSize = verts.Count;

            if (compSize == 2 && cEdges.Count == 1)
            {
                CanonicalEdge only = cEdges[0];
                result[(only.U, only.V)] = 1.0 / only.Conductance;
                continue;
            }

            int groundedOrder = compSize - 1;
            bool useExact = options.Mode switch
            {
                EffectiveResistanceMode.Exact => true,
                EffectiveResistanceMode.JohnsonLindenstrauss => false,
                _ => groundedOrder <= options.ExactComponentMaxNodes || cEdges.Count <= options.JlDimensions,
            };

            if (useExact && groundedOrder <= MaxDenseCholeskyOrder)
            {
                SolveComponentExactCholesky(verts, cEdges, nodeToLocal, result);
            }
            else if (useExact)
            {
                SolveComponentExactPcg(verts, cEdges, nodeToLocal, options, result);
            }
            else
            {
                SolveComponentJohnsonLindenstrauss(verts, cEdges, nodeToLocal, options, compSeeds[c], result);
            }
        }

        return result;
    }

    /// <summary>
    /// Computes the exact effective resistance <c>R_eff(u, v)</c> between a single vertex pair
    /// via a grounded Laplacian solve (exact <see cref="DenseCholesky"/> on small components,
    /// matrix-free Jacobi-preconditioned <see cref="ConjugateGradient"/> on larger components).
    /// Returns <see cref="double.PositiveInfinity"/> when <paramref name="u"/> and <paramref name="v"/>
    /// lie in different connected components.
    /// </summary>
    public static double ComputePair(
        CsrGraph graph,
        int u,
        int v,
        double tolerance = 1e-10,
        int maxIterations = 2_000)
    {
        int n = graph.NodeCount;
        if ((uint)u >= (uint)n)
            throw new ArgumentOutOfRangeException(nameof(u));
        if ((uint)v >= (uint)n)
            throw new ArgumentOutOfRangeException(nameof(v));
        if (tolerance <= 0.0 || double.IsNaN(tolerance))
            throw new ArgumentOutOfRangeException(nameof(tolerance));
        if (maxIterations <= 0)
            throw new ArgumentOutOfRangeException(nameof(maxIterations));

        if (u == v)
            return 0.0;

        List<CanonicalEdge> allEdges = ExtractCanonicalEdges(graph);
        if (allEdges.Count == 0)
            return double.PositiveInfinity;

        var uf = new UnionFind(n);
        for (int i = 0; i < allEdges.Count; i++)
            uf.Union(allEdges[i].U, allEdges[i].V);

        int rootU = uf.Find(u);
        if (uf.Find(v) != rootU)
            return double.PositiveInfinity;

        var compVerts = new List<int>();
        var nodeToLocal = new int[n];
        Array.Fill(nodeToLocal, -1);
        var cEdges = new List<CanonicalEdge>();

        for (int i = 0; i < allEdges.Count; i++)
        {
            CanonicalEdge ce = allEdges[i];
            if (uf.Find(ce.U) != rootU)
                continue;

            if (nodeToLocal[ce.U] < 0)
            {
                nodeToLocal[ce.U] = compVerts.Count;
                compVerts.Add(ce.U);
            }
            if (nodeToLocal[ce.V] < 0)
            {
                nodeToLocal[ce.V] = compVerts.Count;
                compVerts.Add(ce.V);
            }
            cEdges.Add(ce);
        }

        int m = compVerts.Count - 1;
        int uLoc = nodeToLocal[u];
        int vLoc = nodeToLocal[v];

        // Ground v itself: solving L_{-v} z = e_u yields R_eff(u, v) = z[u] directly.
        if (m <= 256)
        {
            double[,] lg = BuildDenseGroundedLaplacian(compVerts.Count, cEdges, nodeToLocal, groundLocal: vLoc, out int[] mapToGrounded);
            var chol = new DenseCholesky(m);
            chol.Decompose(lg);
            var rhs = new double[m];
            rhs[mapToGrounded[uLoc]] = 1.0;
            return Math.Max(0.0, chol.InverseQuadraticForm(rhs));
        }
        else
        {
            GroundedCsrLaplacian grounded = GroundedCsrLaplacian.Build(compVerts.Count, cEdges, nodeToLocal, groundLocal: vLoc);
            var rhs = new double[m];
            var sol = new double[m];
            int iu = grounded.MapToGrounded[uLoc];
            rhs[iu] = 1.0;

            var cgOpts = new ConjugateGradient.Options
            {
                MaxIterations = maxIterations,
                Tolerance = tolerance,
                Preconditioner = grounded.Preconditioner,
            };
            ConjugateGradient.Solve(grounded.Operator, rhs, sol, columns: 1, options: cgOpts);
            return Math.Max(0.0, sol[iu]);
        }
    }

    /// <summary>
    /// Bottom-K Laplacian eigenpairs with adaptive K: grow until
    /// <c>(1/λ_K)/(1/λ_1) ≤ tailEpsilon</c> on the first non-trivial mode, capped at
    /// <c>min(n−1, kMax)</c>.
    /// </summary>
    public static IReadOnlyList<EigenPair> ComputeEigenpairs(
        CsrGraph graph,
        double tailEpsilon = DefaultTailEpsilon,
        int kMax = DefaultKMax,
        int seed = 12345,
        LaplacianType lapType = LaplacianType.Combinatorial,
        SolverKind solverKind = SolverKind.Auto)
    {
        if (tailEpsilon <= 0.0)
            throw new ArgumentOutOfRangeException(nameof(tailEpsilon));
        if (kMax <= 0)
            throw new ArgumentOutOfRangeException(nameof(kMax));

        int n = graph.NodeCount;
        if (n <= 1 || graph.Targets.Length == 0)
            return Array.Empty<EigenPair>();

        int cap = Math.Min(n, kMax);
        int k = Math.Min(InitialK, cap);
        IReadOnlyList<EigenPair> pairs = Spectral.ComputeBottomK(
            graph, seed, k, lapType, solverKind);

        while (k < cap && !TailConverged(pairs, tailEpsilon, out _))
        {
            int next = Math.Min(Math.Max(k + InitialK, k * 2), cap);
            if (next == k)
                break;
            k = next;
            pairs = Spectral.ComputeBottomK(graph, seed, k, lapType, solverKind);
        }

        return pairs;
    }

    /// <summary>
    /// R_eff(i,j) = Σ_{λ_k &gt; 0} (1/λ_k)(φ_k(i) − φ_k(j))².
    /// Returns <see cref="double.PositiveInfinity"/> when <paramref name="i"/> and
    /// <paramref name="j"/> lie in different connected components.
    /// </summary>
    public static double Pair(
        int i,
        int j,
        IReadOnlyList<EigenPair> eigenpairs,
        ReadOnlySpan<int> componentId)
    {
        if (i < 0 || j < 0 || i >= componentId.Length || j >= componentId.Length)
            throw new ArgumentOutOfRangeException(i == j ? nameof(i) : nameof(j));

        if (componentId[i] != componentId[j])
            return double.PositiveInfinity;

        double sum = 0.0;
        foreach (EigenPair pair in eigenpairs)
        {
            if (pair.Lambda <= LambdaTolerance)
                continue;

            double diff = pair.Vector[i] - pair.Vector[j];
            sum += diff * diff / pair.Lambda;
        }

        return sum;
    }

    /// <summary>
    /// Effective resistance on each undirected CSR edge (canonical u &lt; v) from precomputed eigenpairs.
    /// Cross-component edges are +∞. Prefer <see cref="ComputeEdgeWeights"/> to avoid truncated
    /// spectral bias and <c>O(N³)</c> dense eigensolves.
    /// </summary>
    public static Dictionary<(int Lo, int Hi), double> BuildEdgeWeights(
        CsrGraph graph,
        IReadOnlyList<EigenPair> eigenpairs)
    {
        ArgumentNullException.ThrowIfNull(eigenpairs);
        int[] componentId = BuildComponentIds(graph);
        var map = new Dictionary<(int Lo, int Hi), double>();

        for (int u = 0; u < graph.NodeCount; u++)
        {
            int rowEnd = graph.RowPointers[u + 1];
            for (int e = graph.RowPointers[u]; e < rowEnd; e++)
            {
                int v = graph.Targets[e];
                if (v <= u) continue;

                double r = Pair(u, v, eigenpairs, componentId);
                if (double.IsNaN(r) || r < 0.0)
                    throw new InvalidOperationException(
                        $"Effective resistance on edge ({u},{v}) is {r}; expected non-negative finite or +∞.");

                map[(u, v)] = r;
            }
        }

        return map;
    }

    internal static bool TailConverged(
        IReadOnlyList<EigenPair> pairs,
        double tailEpsilon,
        out double tailRatio)
    {
        tailRatio = double.PositiveInfinity;
        double lambda1 = 0.0;
        double lambdaK = 0.0;
        int seen = 0;

        foreach (EigenPair pair in pairs)
        {
            if (pair.Lambda <= LambdaTolerance)
                continue;

            if (seen == 0)
                lambda1 = pair.Lambda;
            lambdaK = pair.Lambda;
            seen++;
        }

        if (seen == 0)
            return false;

        tailRatio = (1.0 / lambdaK) / (1.0 / lambda1);
        return tailRatio <= tailEpsilon;
    }

    private static List<CanonicalEdge> ExtractCanonicalEdges(CsrGraph graph)
    {
        var accum = new Dictionary<(int Lo, int Hi), double>();
        for (int u = 0; u < graph.NodeCount; u++)
        {
            int rowEnd = graph.RowPointers[u + 1];
            for (int e = graph.RowPointers[u]; e < rowEnd; e++)
            {
                int v = graph.Targets[e];
                if (v == u) continue;

                // Match GraphLaplacian.BuildDense(..., LaplacianType.Combinatorial): non-positive weights clamp to 1.0.
                double w = graph.Weights[e] > 0.0 ? graph.Weights[e] : 1.0;
                int lo = u < v ? u : v;
                int hi = u < v ? v : u;
                accum.TryGetValue((lo, hi), out double prev);
                accum[(lo, hi)] = prev + 0.5 * w;
            }
        }

        var edges = new List<CanonicalEdge>(accum.Count);
        foreach (var ((lo, hi), cond) in accum)
            edges.Add(new CanonicalEdge(lo, hi, cond));
        return edges;
    }

    private static int PickHighestDegreeLocalVertex(int compSize, List<CanonicalEdge> cEdges, int[] nodeToLocal)
    {
        var deg = new double[compSize];
        for (int i = 0; i < cEdges.Count; i++)
        {
            CanonicalEdge ce = cEdges[i];
            deg[nodeToLocal[ce.U]] += ce.Conductance;
            deg[nodeToLocal[ce.V]] += ce.Conductance;
        }

        int best = 0;
        double bestDeg = deg[0];
        for (int i = 1; i < compSize; i++)
        {
            if (deg[i] > bestDeg)
            {
                bestDeg = deg[i];
                best = i;
            }
        }
        return best;
    }

    private static double[,] BuildDenseGroundedLaplacian(
        int compSize,
        List<CanonicalEdge> cEdges,
        int[] nodeToLocal,
        int groundLocal,
        out int[] mapToGrounded)
    {
        int m = compSize - 1;
        mapToGrounded = new int[compSize];
        for (int i = 0; i < compSize; i++)
            mapToGrounded[i] = i < groundLocal ? i : (i > groundLocal ? i - 1 : -1);

        var lg = new double[m, m];
        for (int i = 0; i < cEdges.Count; i++)
        {
            CanonicalEdge ce = cEdges[i];
            int iu = mapToGrounded[nodeToLocal[ce.U]];
            int iv = mapToGrounded[nodeToLocal[ce.V]];
            double c = ce.Conductance;

            if (iu >= 0) lg[iu, iu] += c;
            if (iv >= 0) lg[iv, iv] += c;
            if (iu >= 0 && iv >= 0)
            {
                lg[iu, iv] -= c;
                lg[iv, iu] -= c;
            }
        }

        return lg;
    }

    private static void SolveComponentExactCholesky(
        List<int> verts,
        List<CanonicalEdge> cEdges,
        int[] nodeToLocal,
        Dictionary<(int Lo, int Hi), double> result)
    {
        int compSize = verts.Count;
        int m = compSize - 1;
        int ground = PickHighestDegreeLocalVertex(compSize, cEdges, nodeToLocal);
        double[,] lg = BuildDenseGroundedLaplacian(compSize, cEdges, nodeToLocal, ground, out int[] mapToGrounded);

        var chol = new DenseCholesky(m);
        chol.Decompose(lg);

        var inv = new double[m, m];
        if (chol.TryWriteInverseTo(inv))
        {
            for (int i = 0; i < cEdges.Count; i++)
            {
                CanonicalEdge ce = cEdges[i];
                int iu = mapToGrounded[nodeToLocal[ce.U]];
                int iv = mapToGrounded[nodeToLocal[ce.V]];

                double r = iu < 0
                    ? inv[iv, iv]
                    : iv < 0
                        ? inv[iu, iu]
                        : inv[iu, iu] + inv[iv, iv] - 2.0 * inv[iu, iv];

                result[(ce.U, ce.V)] = Math.Max(0.0, r);
            }
            return;
        }

        var rhs = new double[m];
        for (int i = 0; i < cEdges.Count; i++)
        {
            CanonicalEdge ce = cEdges[i];
            int iu = mapToGrounded[nodeToLocal[ce.U]];
            int iv = mapToGrounded[nodeToLocal[ce.V]];

            Array.Clear(rhs);
            if (iu >= 0) rhs[iu] = 1.0;
            if (iv >= 0) rhs[iv] = -1.0;
            result[(ce.U, ce.V)] = Math.Max(0.0, chol.InverseQuadraticForm(rhs));
        }
    }

    private static void SolveComponentExactPcg(
        List<int> verts,
        List<CanonicalEdge> cEdges,
        int[] nodeToLocal,
        EffectiveResistanceOptions options,
        Dictionary<(int Lo, int Hi), double> result)
    {
        int compSize = verts.Count;
        int m = compSize - 1;
        int ground = PickHighestDegreeLocalVertex(compSize, cEdges, nodeToLocal);
        GroundedCsrLaplacian grounded = GroundedCsrLaplacian.Build(compSize, cEdges, nodeToLocal, ground);

        var cgOpts = new ConjugateGradient.Options
        {
            MaxIterations = options.CgMaxIterations,
            Tolerance = options.CgTolerance,
            Preconditioner = grounded.Preconditioner,
        };

        int edgeCount = cEdges.Count;
        int batchCap = Math.Min(edgeCount, JlSolveBatchSize);
        var rhs = new double[m * batchCap];
        var sol = new double[m * batchCap];

        for (int start = 0; start < edgeCount; start += batchCap)
        {
            int batch = Math.Min(batchCap, edgeCount - start);
            Array.Clear(rhs, 0, m * batch);

            for (int b = 0; b < batch; b++)
            {
                CanonicalEdge ce = cEdges[start + b];
                int iu = grounded.MapToGrounded[nodeToLocal[ce.U]];
                int iv = grounded.MapToGrounded[nodeToLocal[ce.V]];
                int off = b * m;
                if (iu >= 0) rhs[off + iu] = 1.0;
                if (iv >= 0) rhs[off + iv] = -1.0;
            }

            ConjugateGradient.Solve(grounded.Operator, rhs, sol, batch, cgOpts);

            for (int b = 0; b < batch; b++)
            {
                CanonicalEdge ce = cEdges[start + b];
                int iu = grounded.MapToGrounded[nodeToLocal[ce.U]];
                int iv = grounded.MapToGrounded[nodeToLocal[ce.V]];
                int off = b * m;
                double zu = iu >= 0 ? sol[off + iu] : 0.0;
                double zv = iv >= 0 ? sol[off + iv] : 0.0;
                result[(ce.U, ce.V)] = Math.Max(0.0, zu - zv);
            }
        }
    }

    private static void SolveComponentJohnsonLindenstrauss(
        List<int> verts,
        List<CanonicalEdge> cEdges,
        int[] nodeToLocal,
        EffectiveResistanceOptions options,
        int componentSeed,
        Dictionary<(int Lo, int Hi), double> result)
    {
        int compSize = verts.Count;
        int m = compSize - 1;
        int ground = PickHighestDegreeLocalVertex(compSize, cEdges, nodeToLocal);
        GroundedCsrLaplacian grounded = GroundedCsrLaplacian.Build(compSize, cEdges, nodeToLocal, ground);

        int edgeCount = cEdges.Count;
        int s = options.JlDimensions;
        double invSqrtS = 1.0 / Math.Sqrt(s);

        var edgeIu = new int[edgeCount];
        var edgeIv = new int[edgeCount];
        var scaledSqrtCond = new double[edgeCount];
        for (int e = 0; e < edgeCount; e++)
        {
            CanonicalEdge ce = cEdges[e];
            edgeIu[e] = grounded.MapToGrounded[nodeToLocal[ce.U]];
            edgeIv[e] = grounded.MapToGrounded[nodeToLocal[ce.V]];
            scaledSqrtCond[e] = Math.Sqrt(ce.Conductance) * invSqrtS;
        }

        int[] projSeeds = SeedTree.Derive(componentSeed, s);
        int batchCap = Math.Min(s, JlSolveBatchSize);
        var rhs = new double[m * batchCap];
        var sol = new double[m * batchCap];
        var accum = new double[edgeCount];

        var cgOpts = new ConjugateGradient.Options
        {
            MaxIterations = options.CgMaxIterations,
            Tolerance = options.CgTolerance,
            Preconditioner = grounded.Preconditioner,
        };

        for (int rStart = 0; rStart < s; rStart += batchCap)
        {
            int batch = Math.Min(batchCap, s - rStart);
            Array.Clear(rhs, 0, m * batch);

            for (int b = 0; b < batch; b++)
            {
                var rng = new Xoshiro256PlusPlus(projSeeds[rStart + b]);
                int colOff = b * m;
                ulong bits = 0;
                int bitRem = 0;

                for (int e = 0; e < edgeCount; e++)
                {
                    if (bitRem == 0)
                    {
                        bits = rng.NextUInt64();
                        bitRem = 64;
                    }

                    double signedWeight = (bits & 1UL) != 0 ? scaledSqrtCond[e] : -scaledSqrtCond[e];
                    bits >>= 1;
                    bitRem--;

                    int iu = edgeIu[e];
                    int iv = edgeIv[e];
                    if (iu >= 0) rhs[colOff + iu] += signedWeight;
                    if (iv >= 0) rhs[colOff + iv] -= signedWeight;
                }
            }

            ConjugateGradient.Solve(grounded.Operator, rhs, sol, batch, cgOpts);

            for (int b = 0; b < batch; b++)
            {
                int colOff = b * m;
                for (int e = 0; e < edgeCount; e++)
                {
                    int iu = edgeIu[e];
                    int iv = edgeIv[e];
                    double zu = iu >= 0 ? sol[colOff + iu] : 0.0;
                    double zv = iv >= 0 ? sol[colOff + iv] : 0.0;
                    double diff = zu - zv;
                    accum[e] += diff * diff;
                }
            }
        }

        for (int e = 0; e < edgeCount; e++)
            result[(cEdges[e].U, cEdges[e].V)] = accum[e];
    }

    static int[] BuildComponentIds(CsrGraph graph)
    {
        var uf = new UnionFind(graph.NodeCount);
        for (int u = 0; u < graph.NodeCount; u++)
        {
            int rowEnd = graph.RowPointers[u + 1];
            for (int e = graph.RowPointers[u]; e < rowEnd; e++)
            {
                int v = graph.Targets[e];
                if (u != v)
                    uf.Union(u, v);
            }
        }

        var ids = new int[graph.NodeCount];
        var roots = new Dictionary<int, int>();
        int next = 0;
        for (int i = 0; i < graph.NodeCount; i++)
        {
            int root = uf.Find(i);
            if (!roots.TryGetValue(root, out int id))
            {
                id = next++;
                roots[root] = id;
            }

            ids[i] = id;
        }

        return ids;
    }

    private readonly struct GroundedCsrLaplacian
    {
        public GroundedCsrLaplacianOperator Operator { get; }
        public GroundedJacobiPreconditioner Preconditioner { get; }
        public int[] MapToGrounded { get; }

        private GroundedCsrLaplacian(
            GroundedCsrLaplacianOperator op,
            GroundedJacobiPreconditioner precond,
            int[] mapToGrounded)
        {
            Operator = op;
            Preconditioner = precond;
            MapToGrounded = mapToGrounded;
        }

        public static GroundedCsrLaplacian Build(
            int compSize,
            List<CanonicalEdge> cEdges,
            int[] nodeToLocal,
            int groundLocal)
        {
            int m = compSize - 1;
            var mapToGrounded = new int[compSize];
            for (int i = 0; i < compSize; i++)
                mapToGrounded[i] = i < groundLocal ? i : (i > groundLocal ? i - 1 : -1);

            var diag = new double[m];
            var offDeg = new int[m];
            for (int i = 0; i < cEdges.Count; i++)
            {
                CanonicalEdge ce = cEdges[i];
                int iu = mapToGrounded[nodeToLocal[ce.U]];
                int iv = mapToGrounded[nodeToLocal[ce.V]];
                if (iu >= 0) diag[iu] += ce.Conductance;
                if (iv >= 0) diag[iv] += ce.Conductance;
                if (iu >= 0 && iv >= 0)
                {
                    offDeg[iu]++;
                    offDeg[iv]++;
                }
            }

            var rowPtr = new int[m + 1];
            for (int i = 0; i < m; i++)
                rowPtr[i + 1] = rowPtr[i] + offDeg[i];

            int nnz = rowPtr[m];
            var targets = new int[nnz];
            var conds = new double[nnz];
            var cursor = new int[m];
            Array.Copy(rowPtr, cursor, m);

            for (int i = 0; i < cEdges.Count; i++)
            {
                CanonicalEdge ce = cEdges[i];
                int iu = mapToGrounded[nodeToLocal[ce.U]];
                int iv = mapToGrounded[nodeToLocal[ce.V]];
                if (iu >= 0 && iv >= 0)
                {
                    int pu = cursor[iu]++;
                    targets[pu] = iv;
                    conds[pu] = ce.Conductance;

                    int pv = cursor[iv]++;
                    targets[pv] = iu;
                    conds[pv] = ce.Conductance;
                }
            }

            var op = new GroundedCsrLaplacianOperator(m, rowPtr, targets, conds, diag);
            var precond = new GroundedJacobiPreconditioner(diag);
            return new GroundedCsrLaplacian(op, precond, mapToGrounded);
        }
    }

    private sealed class GroundedCsrLaplacianOperator : ILinearOperator
    {
        private readonly int _m;
        private readonly int[] _rowPtr;
        private readonly int[] _targets;
        private readonly double[] _conds;
        private readonly double[] _diag;

        public GroundedCsrLaplacianOperator(
            int m,
            int[] rowPtr,
            int[] targets,
            double[] conds,
            double[] diag)
        {
            _m = m;
            _rowPtr = rowPtr;
            _targets = targets;
            _conds = conds;
            _diag = diag;
        }

        public int Dimension => _m;

        public void Apply(ReadOnlySpan<double> block, Span<double> result, int columns)
        {
            int m = _m;
            ReadOnlySpan<int> rowPtr = _rowPtr;
            ReadOnlySpan<int> targets = _targets;
            ReadOnlySpan<double> conds = _conds;
            ReadOnlySpan<double> diag = _diag;

            for (int col = 0; col < columns; col++)
            {
                ReadOnlySpan<double> x = block.Slice(col * m, m);
                Span<double> y = result.Slice(col * m, m);

                for (int i = 0; i < m; i++)
                {
                    double acc = diag[i] * x[i];
                    int end = rowPtr[i + 1];
                    for (int p = rowPtr[i]; p < end; p++)
                        acc -= conds[p] * x[targets[p]];
                    y[i] = acc;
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
            int m = _invDiag.Length;
            ReadOnlySpan<double> inv = _invDiag;
            for (int col = 0; col < columns; col++)
            {
                int off = col * m;
                for (int i = 0; i < m; i++)
                    resultBlock[off + i] = residualBlock[off + i] * inv[i];
            }
        }
    }
}
