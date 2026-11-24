using System;
using Graphs.Primitives;
using TDA.Mapper.Filters;
using Xunit;

namespace TDA.Mapper.Tests;

public sealed class GraphMapperTests
{
    [Fact]
    public void FiedlerVectorFilter_ConnectedPathGraph_MatchesHandComputedReference()
    {
        CsrGraph graph = BuildGraph(3,
            (0, 1, 1.0),
            (1, 2, 1.0));

        double[] actual = GraphFilters.FiedlerVector.Apply(graph);
        double invSqrt2 = 1.0 / Math.Sqrt(2.0);
        double[] expected = { invSqrt2, 0.0, -invSqrt2 };

        if (Dot(actual, expected) < 0.0)
        {
            for (int i = 0; i < actual.Length; i++)
                actual[i] = -actual[i];
        }

        for (int i = 0; i < expected.Length; i++)
            Assert.InRange(Math.Abs(actual[i] - expected[i]), 0.0, 1e-9);
    }

    [Fact]
    public void FiedlerVectorFilter_DisconnectedGraph_ThrowsConnectivityGuard()
    {
        CsrGraph graph = BuildGraph(4,
            (0, 1, 1.0),
            (2, 3, 1.0));

        InvalidOperationException ex = Assert.Throws<InvalidOperationException>(() => GraphFilters.FiedlerVector.Apply(graph));

        Assert.Contains("requires a connected graph", ex.Message, StringComparison.Ordinal);
    }

    [Fact]
    public void FiedlerVectorFilter_LargeConnectedGraphAbove256Nodes_UsesIterativeSolverWithoutSeedFailure()
    {
        const int n = 260; // >= SpectralSolverPolicy.IterativeMinNodes (256)
        var edges = new (int, int, double)[n - 1 + (n - 2)];
        int k = 0;
        for (int i = 0; i < n - 1; i++)
            edges[k++] = (i, i + 1, 1.0);
        for (int i = 0; i < n - 2; i++)
            edges[k++] = (i, i + 2, 0.5);

        CsrGraph graph = BuildGraph(n, edges);
        double[] fiedler = GraphFilters.FiedlerVector.Apply(graph);

        Assert.Equal(n, fiedler.Length);
        // Orthogonal to constant vector and unit norm
        double mean = 0.0;
        double normSq = 0.0;
        for (int i = 0; i < n; i++)
        {
            mean += fiedler[i];
            normSq += fiedler[i] * fiedler[i];
        }

        Assert.InRange(Math.Abs(mean / n), 0.0, 1e-6);
        Assert.InRange(Math.Abs(normSq - 1.0), 0.0, 1e-6);
    }

    private static double Dot(double[] left, double[] right)
    {
        double sum = 0.0;
        for (int i = 0; i < left.Length; i++)
            sum += left[i] * right[i];

        return sum;
    }

    private static CsrGraph BuildGraph(int nodeCount, params (int Source, int Target, double Weight)[] edges)
    {
        var graphEdges = new Edge[edges.Length];
        for (int i = 0; i < edges.Length; i++)
            graphEdges[i] = new Edge(edges[i].Source, edges[i].Target, edges[i].Weight);

        return CsrGraph.FromEdges(graphEdges, nodeCount);
    }
}
