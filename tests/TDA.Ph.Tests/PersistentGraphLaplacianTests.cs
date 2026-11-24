#nullable enable
using System;
using System.Collections.Generic;
using Graphs.Primitives;
using Graphs.Spectral;
using Maths.LinAlg;
using TDA.Ph.Spectral;
using Xunit;

namespace TDA.Ph.Tests;

public sealed class PersistentGraphLaplacianTests
{
    [Fact]
    public void ParallelPathsAndDanglingBranches_MatchExactTwoTerminalConductanceAndDoubleEigenvalue()
    {
        // Terminals 0 and 4 joined by:
        //   Path A: 0 - 1 - 2 - 4 (three unit edges in series => conductance 1/3)
        //   Path B: 0 - 3 - 4     (two edges of conductance 2.0 in series => conductance 1.0)
        //   Dangling hair on interior node 1: 1 - 5 - 6 (conductance 5.0; carries zero net current)
        //   Isolated component: 7 - 8 (carries zero current)
        // Total C_eff(0, 4) = 1/3 + 1 = 4/3; nonconstant persistent eigenvalue λ₁ = 2 * C_eff = 8/3.
        var edges = new[]
        {
            new Edge(0, 1, 1.0),
            new Edge(1, 2, 1.0),
            new Edge(2, 4, 1.0),
            new Edge(0, 3, 2.0),
            new Edge(3, 4, 2.0),
            new Edge(1, 5, 5.0),
            new Edge(5, 6, 5.0),
            new Edge(7, 8, 3.0),
        };
        CsrGraph g = CsrGraph.FromEdges(edges, nodeCount: 9);

        PersistentGraphLaplacianResult res = PersistentGraphLaplacian.Compute(g, new[] { 0, 4 });

        Assert.True(res.AllConverged);
        Assert.Equal(1, res.PersistentBetti0);
        Assert.Equal(4.0 / 3.0, res.EffectiveConductance(0, 1), precision: 10);
        Assert.Equal(8.0 / 3.0, res.AlgebraicConnectivity, precision: 10);
        Assert.Equal(8.0 / 3.0, res.SmallestPositiveEigenvalue, precision: 10);
    }

    [Fact]
    public void RandomWeightedGraphs_MatchesDensePseudoinverseSchurComplementAndEffectiveResistance()
    {
        var rng = new Random(2026);

        for (int trial = 0; trial < 40; trial++)
        {
            int n = rng.Next(6, 22);
            int k = rng.Next(2, Math.Min(6, n));

            // Pick k distinct terminal vertices.
            var perm = new int[n];
            for (int i = 0; i < n; i++) perm[i] = i;
            for (int i = 0; i < k; i++)
            {
                int swap = rng.Next(i, n);
                (perm[i], perm[swap]) = (perm[swap], perm[i]);
            }
            var terminals = new int[k];
            Array.Copy(perm, terminals, k);

            var edgeSet = new Dictionary<(int, int), double>();
            int edgeAttempts = rng.Next(n / 2, 2 * n);
            for (int e = 0; e < edgeAttempts; e++)
            {
                int u = rng.Next(0, n);
                int v = rng.Next(0, n);
                if (u == v) continue;
                var key = u < v ? (u, v) : (v, u);
                edgeSet[key] = 0.1 + rng.NextDouble() * 3.0;
            }

            var edgeList = new List<Edge>(edgeSet.Count);
            foreach (var ((u, v), w) in edgeSet)
                edgeList.Add(new Edge(u, v, w));

            CsrGraph g = CsrGraph.FromEdges(edgeList.ToArray(), n);
            PersistentGraphLaplacianResult got = PersistentGraphLaplacian.Compute(g, terminals, tolerance: 1e-12);
            Assert.True(got.AllConverged);

            double[,] expected = DenseSchurOracle(n, edgeSet, terminals, out int denseNullity);
            Assert.Equal(denseNullity, got.PersistentBetti0);

            for (int a = 0; a < k; a++)
            {
                for (int b = 0; b < k; b++)
                    Assert.InRange(Math.Abs(expected[a, b] - got.Matrix[a, b]), 0.0, 1e-8);
            }

            // Cross-check 2-terminal EffectiveConductance against full-graph EffectiveResistance where connected.
            if (edgeList.Count > 0)
            {
                IReadOnlyList<EigenPair> fullPairs = EffectiveResistance.ComputeEigenpairs(
                    g, tailEpsilon: 1e-12, kMax: n, solverKind: SolverKind.Dense);
                var compIds = BuildComponents(n, edgeSet);

                for (int a = 0; a < k; a++)
                {
                    for (int b = a + 1; b < k; b++)
                    {
                        double rEff = EffectiveResistance.Pair(terminals[a], terminals[b], fullPairs, compIds);
                        double expectedCond = double.IsPositiveInfinity(rEff) ? 0.0 : 1.0 / rEff;
                        Assert.InRange(Math.Abs(expectedCond - got.EffectiveConductance(a, b)), 0.0, 1e-7);
                    }
                }
            }
        }
    }

    [Fact]
    public void CoreNetworkFromEdgeField_TracksMultiBranchWeakeningBeforeDisconnection()
    {
        // Four 3-node cores:
        //   Core 0: {0,1,2}, Core 1: {3,4,5} joined via interior relay 12 with field 0.85
        //   Core 2: {6,7,8}, Core 3: {9,10,11} joined directly with field 0.65
        //   Cross-bridge between Core 1 and Core 2 via relay 13 with field 0.42
        var specs = new (int u, int v, double delta)[]
        {
            // Intra-core edges
            (0, 1, 0.99), (1, 2, 0.99),
            (3, 4, 0.99), (4, 5, 0.99),
            (6, 7, 0.99), (7, 8, 0.99),
            (9, 10, 0.99), (10, 11, 0.99),
            // Bridges
            (2, 12, 0.85), (12, 3, 0.85),
            (1, 12, 0.80), (12, 4, 0.80),
            (8, 9, 0.65),
            (5, 13, 0.42), (13, 6, 0.42),
        };

        var edges = new Edge[specs.Length];
        for (int i = 0; i < specs.Length; i++)
            edges[i] = new Edge(specs[i].u, specs[i].v, specs[i].delta);

        CsrGraph substrate = CsrGraph.FromEdges(edges, 14);
        double[] slotField = substrate.Weights;

        int[][] cores =
        {
            new[] { 0, 1, 2 },
            new[] { 3, 4, 5 },
            new[] { 6, 7, 8 },
            new[] { 9, 10, 11 },
        };

        // At θ = 0.30: all four cores connected (β₀ = 1, λ₁ > 0)
        var t030 = PersistentGraphLaplacian.ComputeCoreNetworkFromEdgeField(substrate, slotField, 0.30, cores);
        Assert.Equal(1, t030.PersistentBetti0);
        Assert.True(t030.AlgebraicConnectivity > 0.0);
        double c01At030 = t030.EffectiveConductance(0, 1);

        // At θ = 0.50: cross-bridge (0.42) drops => two separate pairs {0,1} and {2,3} (β₀ = 2, λ₁ == 0, λ₊ > 0)
        var t050 = PersistentGraphLaplacian.ComputeCoreNetworkFromEdgeField(substrate, slotField, 0.50, cores);
        Assert.Equal(2, t050.PersistentBetti0);
        Assert.Equal(0.0, t050.AlgebraicConnectivity, precision: 12);
        Assert.True(t050.SmallestPositiveEigenvalue > 0.0);
        Assert.Equal(0.0, t050.EffectiveConductance(1, 2), precision: 12);
        Assert.Equal(c01At030, t050.EffectiveConductance(0, 1), precision: 10);

        // At θ = 0.82: the secondary (1-12-4, 0.80) route drops while primary (2-12-3, 0.85) stays =>
        // Core 0–1 remains connected in H₀, yet EffectiveConductance strictly weakens before disconnection!
        var t082 = PersistentGraphLaplacian.ComputeCoreNetworkFromEdgeField(substrate, slotField, 0.82, cores);
        Assert.Equal(3, t082.PersistentBetti0); // {0,1}, {2}, {3}
        Assert.True(t082.EffectiveConductance(0, 1) > 0.0);
        Assert.True(t082.EffectiveConductance(0, 1) < t050.EffectiveConductance(0, 1));

        // At θ = 0.90: all inter-core bridges gone (β₀ = 4, conductance 0)
        var t090 = PersistentGraphLaplacian.ComputeCoreNetworkFromEdgeField(substrate, slotField, 0.90, cores);
        Assert.Equal(4, t090.PersistentBetti0);
        Assert.Equal(0.0, t090.EffectiveConductance(0, 1), precision: 12);
    }

    private static double[,] DenseSchurOracle(
        int n,
        Dictionary<(int, int), double> edges,
        int[] terminals,
        out int nullity)
    {
        var full = new double[n, n];
        foreach (var ((u, v), w) in edges)
        {
            full[u, v] -= w;
            full[v, u] -= w;
            full[u, u] += w;
            full[v, v] += w;
        }

        int k = terminals.Length;
        var inK = new bool[n];
        foreach (int t in terminals) inK[t] = true;
        var interior = new List<int>(n - k);
        for (int i = 0; i < n; i++)
            if (!inK[i]) interior.Add(i);

        var lkk = new double[k, k];
        for (int a = 0; a < k; a++)
            for (int b = 0; b < k; b++)
                lkk[a, b] = full[terminals[a], terminals[b]];

        int m = interior.Count;
        if (m > 0)
        {
            var lii = new double[m, m];
            var lki = new double[k, m];
            for (int i = 0; i < m; i++)
            {
                for (int j = 0; j < m; j++)
                    lii[i, j] = full[interior[i], interior[j]];
                for (int a = 0; a < k; a++)
                    lki[a, i] = full[terminals[a], interior[i]];
            }

            // Moore-Penrose pseudoinverse of symmetric PSD L_II via full eigendecomposition.
            IReadOnlyList<EigenPair> pairs = SpectralMath.BottomK(lii, m);
            var liiPinji = new double[m, m];
            foreach (EigenPair pair in pairs)
            {
                if (pair.Lambda <= 1e-11) continue;
                double inv = 1.0 / pair.Lambda;
                for (int i = 0; i < m; i++)
                    for (int j = 0; j < m; j++)
                        liiPinji[i, j] += inv * pair.Vector[i] * pair.Vector[j];
            }

            for (int a = 0; a < k; a++)
            {
                for (int b = 0; b < k; b++)
                {
                    double sub = 0.0;
                    for (int i = 0; i < m; i++)
                    {
                        double tmp = 0.0;
                        for (int j = 0; j < m; j++)
                            tmp += liiPinji[i, j] * lki[b, j];
                        sub += lki[a, i] * tmp;
                    }
                    lkk[a, b] -= sub;
                }
            }
        }

        IReadOnlyList<EigenPair> schurPairs = SpectralMath.BottomK(lkk, k);
        nullity = 0;
        foreach (EigenPair p in schurPairs)
            if (p.Lambda <= 1e-8) nullity++;

        return lkk;
    }

    private static int[] BuildComponents(int n, Dictionary<(int, int), double> edges)
    {
        var parent = new int[n];
        for (int i = 0; i < n; i++) parent[i] = i;
        int Find(int x) { while (parent[x] != x) x = parent[x] = parent[parent[x]]; return x; }
        foreach (var ((u, v), _) in edges)
        {
            int ru = Find(u), rv = Find(v);
            if (ru != rv) parent[rv] = ru;
        }
        var comp = new int[n];
        for (int i = 0; i < n; i++) comp[i] = Find(i);
        return comp;
    }
}
