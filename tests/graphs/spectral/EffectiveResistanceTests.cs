#nullable enable
using System;
using System.Collections.Generic;
using Graphs.Primitives;
using Graphs.Spectral;
using Maths.LinAlg;
using Xunit;

namespace Graphs.Spectral.Tests;

public sealed class EffectiveResistanceTests
{
    [Fact]
    public void PathGraph_UnitConductance_ResistanceDistanceIsTwo()
    {
        var g = CsrGraph.FromEdges(new[]
        {
            new Edge(0, 1, 1.0),
            new Edge(1, 2, 1.0),
        }, nodeCount: 3);

        IReadOnlyList<EigenPair> pairs = EffectiveResistance.ComputeEigenpairs(
            g, tailEpsilon: 1e-6, kMax: 8, solverKind: SolverKind.Dense);
        int[] sameComponent = { 0, 0, 0 };

        double r02 = EffectiveResistance.Pair(0, 2, pairs, sameComponent);
        Assert.Equal(2.0, r02, precision: 6);
    }

    [Fact]
    public void CrossComponentPair_ReturnsInfinity()
    {
        var g = CsrGraph.FromEdges(new[]
        {
            new Edge(0, 1, 1.0),
            new Edge(2, 3, 1.0),
        }, nodeCount: 4);

        IReadOnlyList<EigenPair> pairs = EffectiveResistance.ComputeEigenpairs(
            g, kMax: 8, solverKind: SolverKind.Dense);
        int[] components = { 0, 0, 1, 1 };

        double r = EffectiveResistance.Pair(0, 3, pairs, components);
        Assert.True(double.IsPositiveInfinity(r));
    }

    [Fact]
    public void BuildEdgeWeights_SameComponentEdges_AreFiniteAndPositive()
    {
        var g = CsrGraph.FromEdges(new[]
        {
            new Edge(0, 1, 1.0),
            new Edge(1, 2, 1.0),
        }, nodeCount: 3);

        IReadOnlyList<EigenPair> pairs = EffectiveResistance.ComputeEigenpairs(
            g, kMax: 8, solverKind: SolverKind.Dense);
        var weights = EffectiveResistance.BuildEdgeWeights(g, pairs);

        Assert.Equal(2, weights.Count);
        foreach (double w in weights.Values)
        {
            Assert.False(double.IsPositiveInfinity(w));
            Assert.True(w > 0.0);
        }
    }

    [Fact]
    public void ComputeEigenpairs_DefaultSeedAtIterativeThreshold_SucceedsAndProducesPositiveResistances()
    {
        const int n = 260; // >= SpectralSolverPolicy.IterativeMinNodes (256)
        var edges = new Edge[n];
        for (int i = 0; i < n; i++)
            edges[i] = new Edge(i, (i + 1) % n, 1.0);

        CsrGraph ring = CsrGraph.FromEdges(edges, nodeCount: n);
        IReadOnlyList<EigenPair> pairs = EffectiveResistance.ComputeEigenpairs(ring, kMax: 16);
        var weights = EffectiveResistance.BuildEdgeWeights(ring, pairs);

        Assert.Equal(n, weights.Count);
        foreach (double w in weights.Values)
            Assert.True(double.IsFinite(w) && w > 0.0);
    }

    [Fact]
    public void ComputeEigenpairs_MoreThanInitialKComponents_AdvancesPastNullSpaceToPositiveModes()
    {
        // 9 isolated singletons (nodes 0..8) + one 2-edge path (9-10-11): 10 connected components > InitialK (8).
        var g = CsrGraph.FromEdges(new[]
        {
            new Edge(9, 10, 1.0),
            new Edge(10, 11, 1.0),
        }, nodeCount: 12);

        IReadOnlyList<EigenPair> pairs = EffectiveResistance.ComputeEigenpairs(
            g, tailEpsilon: 1e-6, kMax: 12, solverKind: SolverKind.Dense);
        var weights = EffectiveResistance.BuildEdgeWeights(g, pairs);

        Assert.Equal(1.0, weights[(9, 10)], precision: 6);
        Assert.Equal(1.0, weights[(10, 11)], precision: 6);
    }

    [Fact]
    public void ComputeEdgeWeights_ExactCholesky_SatisfiesFostersTheoremAndBeatsTruncatedEigensum()
    {
        // 8x8 2D grid (n = 64, 112 edges) with spatially varying positive conductances.
        // Foster's theorem: sum_{e=(u,v)} c_e * R_eff(u, v) == n - 1 = 63 exactly across all 63 modes,
        // whereas a truncated bottom-K eigensum (kMax = 12) sums to only ~11 (massive short-range bias).
        const int side = 8;
        const int n = side * side;
        var edges = new List<Edge>();
        var condMap = new Dictionary<(int Lo, int Hi), double>();

        for (int r = 0; r < side; r++)
        {
            for (int c = 0; c < side; c++)
            {
                int u = r * side + c;
                if (c + 1 < side)
                {
                    int v = u + 1;
                    double w = 1.0 + 0.25 * ((r + c) % 5);
                    edges.Add(new Edge(u, v, w));
                    condMap[(u, v)] = w;
                }
                if (r + 1 < side)
                {
                    int v = u + side;
                    double w = 0.75 + 0.3 * ((2 * r + c) % 4);
                    edges.Add(new Edge(u, v, w));
                    condMap[(u, v)] = w;
                }
            }
        }

        CsrGraph grid = CsrGraph.FromEdges(edges.ToArray(), n);

        Dictionary<(int Lo, int Hi), double> exact = EffectiveResistance.ComputeEdgeWeights(
            grid, new EffectiveResistanceOptions { Mode = EffectiveResistanceMode.Exact });

        double fosterExact = 0.0;
        foreach (var (key, rEff) in exact)
            fosterExact += condMap[key] * rEff;

        Assert.Equal(n - 1, fosterExact, precision: 10);

        // Compare against truncated bottom-12 eigensum: trace(L * L_K^+) == K - 1 = 11 << 63.
        IReadOnlyList<EigenPair> truncatedPairs = EffectiveResistance.ComputeEigenpairs(
            grid, tailEpsilon: 1e-12, kMax: 12, solverKind: SolverKind.Dense);
        Dictionary<(int Lo, int Hi), double> truncated = EffectiveResistance.BuildEdgeWeights(grid, truncatedPairs);
        double fosterTruncated = 0.0;
        foreach (var (key, rEff) in truncated)
            fosterTruncated += condMap[key] * rEff;

        Assert.True(fosterTruncated < 13.0);

        // Verify ComputePair agrees with ComputeEdgeWeights to machine precision.
        Assert.Equal(exact[(0, 1)], EffectiveResistance.ComputePair(grid, 0, 1), precision: 11);
        Assert.Equal(exact[(27, 35)], EffectiveResistance.ComputePair(grid, 27, 35), precision: 11);
    }

    [Fact]
    public void ComputeEdgeWeights_JohnsonLindenstraussAbove256Nodes_ConcentratesAroundExactAndIsDeterministic()
    {
        // 18x18 2D grid (n = 324 > ExactComponentMaxNodes = 256, 612 edges):
        // Auto routes to Spielman-Srivastava JL + Jacobi-PCG without touching O(N^3) DenseEigen.
        const int side = 18;
        const int n = side * side;
        var edges = new List<Edge>();
        var condMap = new Dictionary<(int Lo, int Hi), double>();

        for (int r = 0; r < side; r++)
        {
            for (int c = 0; c < side; c++)
            {
                int u = r * side + c;
                if (c + 1 < side)
                {
                    int v = u + 1;
                    double w = 1.0 + 0.5 * ((r + c) & 1);
                    edges.Add(new Edge(u, v, w));
                    condMap[(u, v)] = w;
                }
                if (r + 1 < side)
                {
                    int v = u + side;
                    double w = 1.2;
                    edges.Add(new Edge(u, v, w));
                    condMap[(u, v)] = w;
                }
            }
        }

        CsrGraph largeGrid = CsrGraph.FromEdges(edges.ToArray(), n);

        Dictionary<(int Lo, int Hi), double> exact = EffectiveResistance.ComputeEdgeWeights(
            largeGrid, new EffectiveResistanceOptions { Mode = EffectiveResistanceMode.Exact });

        var jlOpts = new EffectiveResistanceOptions
        {
            Mode = EffectiveResistanceMode.Auto,
            ExactComponentMaxNodes = 256,
            JlDimensions = 192,
            Seed = 4242,
        };
        Dictionary<(int Lo, int Hi), double> autoJl1 = EffectiveResistance.ComputeEdgeWeights(largeGrid, jlOpts);
        Dictionary<(int Lo, int Hi), double> autoJl2 = EffectiveResistance.ComputeEdgeWeights(largeGrid, jlOpts);

        // Bit-exact deterministic replay under identical seed.
        Assert.Equal(autoJl1.Count, autoJl2.Count);
        foreach (var (k, v1) in autoJl1)
            Assert.Equal(v1, autoJl2[k]);

        // Foster's sum concentrates tightly around n - 1 = 323 (unbiased across all 323 modes!).
        double fosterExact = 0.0;
        double fosterJl = 0.0;
        double relSqErrSum = 0.0;
        foreach (var (k, rExact) in exact)
        {
            double rJl = autoJl1[k];
            fosterExact += condMap[k] * rExact;
            fosterJl += condMap[k] * rJl;
            double relErr = (rJl - rExact) / rExact;
            relSqErrSum += relErr * relErr;
        }

        Assert.Equal(n - 1, fosterExact, precision: 9);
        Assert.InRange(fosterJl, 0.94 * (n - 1), 1.06 * (n - 1));

        double rmsRelError = Math.Sqrt(relSqErrSum / exact.Count);
        // Theoretical JL per-edge std is sqrt(2 / s) = sqrt(2 / 192) ~= 0.102.
        Assert.True(rmsRelError < 0.15, $"Expected RMS relative error < 0.15, got {rmsRelError:F4}.");

        // Large-component single-pair PCG path matches exact non-edge and edge resistances.
        Assert.Equal(exact[(0, 1)], EffectiveResistance.ComputePair(largeGrid, 0, 1), precision: 8);
    }

    [Fact]
    public void ComputeEdgeWeights_DisconnectedMixedComponents_HandlesSingletonsBridgesAndCrossComponentPair()
    {
        // Singleton node 0, 2-node bridge (1-2, w=4 => R=0.25), triangle (3-4-5, w=1 => R=2/3 each).
        var g = CsrGraph.FromEdges(new[]
        {
            new Edge(1, 2, 4.0),
            new Edge(3, 4, 1.0),
            new Edge(4, 5, 1.0),
            new Edge(3, 5, 1.0),
        }, nodeCount: 6);

        Dictionary<(int Lo, int Hi), double> weights = EffectiveResistance.ComputeEdgeWeights(g);

        Assert.Equal(4, weights.Count);
        Assert.Equal(0.25, weights[(1, 2)], precision: 12);
        Assert.Equal(2.0 / 3.0, weights[(3, 4)], precision: 12);
        Assert.Equal(2.0 / 3.0, weights[(4, 5)], precision: 12);
        Assert.Equal(2.0 / 3.0, weights[(3, 5)], precision: 12);

        Assert.True(double.IsPositiveInfinity(EffectiveResistance.ComputePair(g, 1, 4)));
        Assert.True(double.IsPositiveInfinity(EffectiveResistance.ComputePair(g, 0, 3)));
        Assert.Equal(0.0, EffectiveResistance.ComputePair(g, 0, 0));
    }
}
