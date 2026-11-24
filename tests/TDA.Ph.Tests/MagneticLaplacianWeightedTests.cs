#nullable enable
using System;
using Graphs.Primitives;
using Graphs.Spectral;
using Maths.LinAlg;
using Xunit;

namespace TDA.Ph.Tests;

public sealed class MagneticLaplacianWeightedTests
{
    [Fact]
    public void WeightedZeroCharge_MatchesCombinatorialGraphLaplacianBitForBit()
    {
        var directed = new (int from, int to, double weight)[]
        {
            (0, 1, 2.5),
            (1, 2, 0.75),
            (2, 3, 4.2),
            (3, 0, 1.1),
            (0, 2, 0.3),
        };

        var op = MagneticLaplacianOperator.FromDirectedEdges(4, directed, charge: 0.0);
        double[,] embed = op.ToDenseEmbedding();

        var undirectedEdges = new Edge[directed.Length];
        for (int i = 0; i < directed.Length; i++)
            undirectedEdges[i] = new Edge(directed[i].from, directed[i].to, directed[i].weight);
        CsrGraph g = CsrGraph.FromEdges(undirectedEdges, 4);
        double[,] lap = GraphLaplacian.BuildDense(g, LaplacianType.Combinatorial);

        for (int i = 0; i < 4; i++)
        {
            for (int j = 0; j < 4; j++)
            {
                Assert.Equal(lap[i, j], embed[i, j]);
                Assert.Equal(lap[i, j], embed[4 + i, 4 + j]);
                Assert.Equal(0.0, embed[i, 4 + j]);
                Assert.Equal(0.0, embed[4 + i, j]);
            }
        }
    }

    [Fact]
    public void WeightedFrustratedCycle_IsSymmetricPsdAndScalesGapMonotonicallyWithChordWeight()
    {
        var backbone = new (int from, int to, double weight)[]
        {
            (0, 1, 2.0),
            (1, 2, 2.0),
            (2, 3, 2.0),
        };

        var weakChord = MagneticLaplacianOperator.FromBackboneAndChords(
            4, backbone, new (int, int, double)[] { (0, 3, 0.25) }, charge: 0.11);
        var strongChord = MagneticLaplacianOperator.FromBackboneAndChords(
            4, backbone, new (int, int, double)[] { (0, 3, 2.5) }, charge: 0.11);

        // Embedding must be symmetric, and Apply must match ToDenseEmbedding.
        double[,] denseStrong = strongChord.ToDenseEmbedding();
        int dim = strongChord.Dimension;
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                Assert.InRange(Math.Abs(denseStrong[i, j] - denseStrong[j, i]), 0.0, 1e-15);

        var vec = new double[] { 0.4, -0.7, 1.1, -0.2, 0.3, 0.8, -0.5, 0.6 };
        var got = new double[dim];
        strongChord.Apply(vec, got, 1);
        for (int i = 0; i < dim; i++)
        {
            double expected = 0.0;
            for (int j = 0; j < dim; j++)
                expected += denseStrong[i, j] * vec[j];
            Assert.InRange(Math.Abs(expected - got[i]), 0.0, 1e-13);
        }

        // Stronger frustrated return lifts the smallest magnetic eigenvalue strictly higher than a weak return,
        // whereas an unchorded tree (no cycle) retains an exact zero mode at every charge.
        var treeOnly = MagneticLaplacianOperator.FromBackboneAndChords(
            4, backbone, Array.Empty<(int, int, double)>(), charge: 0.11);

        var opts = new LOBPCG.Options { Seed = 12345, Tolerance = 1e-11, MaxIterations = 300 };
        double gapTree = MagneticSpectral.BottomKEigenvalues(treeOnly, 1, opts)[0];
        double gapWeak = MagneticSpectral.BottomKEigenvalues(weakChord, 1, opts)[0];
        double gapStrong = MagneticSpectral.BottomKEigenvalues(strongChord, 1, opts)[0];

        Assert.InRange(Math.Abs(gapTree), 0.0, 1e-8);
        Assert.True(gapWeak > 1e-3, $"Expected positive frustrated gap for weak chord, got {gapWeak}");
        Assert.True(gapStrong > gapWeak * 2.0, $"Expected stronger chord to lift gap ({gapStrong} vs {gapWeak})");
    }
}
