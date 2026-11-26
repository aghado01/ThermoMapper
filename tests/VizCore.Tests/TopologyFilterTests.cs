using System;
using Graphs;
using Graphs.Pipeline.Filters;
using Graphs.Primitives;
using Graphs.Proximity;
using Xunit;

namespace VizCore.Tests;

public sealed class TopologyFilterTests
{
    [Fact]
    public void RadiusSelectionKeepsScaleSamplesAlignedAcrossIsolatedVertices()
    {
        double[] x = [10, 0, 20, .25, .75];
        var selection = ProximityGraph.SelectEpsilonBall(x.Length, .6, (i, j) => Math.Abs(x[i] - x[j]));
        Assert.Empty(selection.AllNeighbors[0]);
        Assert.Empty(selection.AllNeighbors[2]);
        Assert.Equal(new[] { double.PositiveInfinity, .25, double.PositiveInfinity, .25, .5 }, selection.NearestNeighborDistances);
        Assert.Equal(new[] { double.PositiveInfinity, .25, double.PositiveInfinity, .5, .5 }, selection.KthNeighborDistances);
    }

    [Fact]
    public void OrFilterRetainsAOneSidedNominationAfterAReciprocalPair()
    {
        Neighbor[][] rows = [
            [new() { Index = 1, Distance = 1 }], [new() { Index = 0, Distance = 1 }],
            [new() { Index = 1, Distance = 2 }]];
        var input = new NeighborSelection(rows, [1, 1, 2], [1, 1, 2]);
        var union = new PassThroughFilter().Filter(input, 3, static (_, _) => throw new InvalidOperationException());
        Assert.Contains(union.AllNeighbors[1], neighbor => neighbor.Index == 2 && neighbor.Distance == 2);
        Assert.Contains(union.AllNeighbors[2], neighbor => neighbor.Index == 1 && neighbor.Distance == 2);
        Assert.Equal(input.KthNeighborDistances, union.KthNeighborDistances);
    }

    [Fact]
    public void MutualKnnFilter_IsolatedNodes_ProduceLengthNArrays()
    {
        const int n = 5;
        // Directed 1-NN chain: 0→1, 1→2, 2→3, 3→4, 4→0 — no mutual pairs for 3,4
        var directed = new Neighbor[n][];
        var kth = new double[n];
        var nn = new double[n];
        for (int i = 0; i < n; i++)
        {
            directed[i] = new[] { new Neighbor { Index = (i + 1) % n, Distance = 1.0 } };
            kth[i] = 1.0;
            nn[i] = 1.0;
        }

        var directedSel = new NeighborSelection(directed, nn, kth);
        var filter = new MutualKnnFilter(MutualBandwidthSource.DirectedKth);
        NeighborSelection result = filter.Filter(directedSel, n, static (_, _) => 1.0);

        Assert.Equal(n, result.NearestNeighborDistances.Length);
        Assert.Equal(n, result.KthNeighborDistances.Length);
        Assert.Equal(double.PositiveInfinity, result.NearestNeighborDistances[3]);
        Assert.Equal(double.PositiveInfinity, result.NearestNeighborDistances[4]);
        Assert.Empty(result.AllNeighbors[3]);
        Assert.Empty(result.AllNeighbors[4]);
    }

    [Fact]
    public void PassThroughFilter_EmptyRow_ProducesLengthNNearestNeighborDistances()
    {
        const int n = 3;
        var directed = new Neighbor[n][]
        {
            new[] { new Neighbor { Index = 1, Distance = 1.0 } },
            new[] { new Neighbor { Index = 0, Distance = 1.0 } },
            Array.Empty<Neighbor>(),
        };
        var kth = new double[] { 1.0, 1.0, 0.5 };
        var nn = new double[] { 1.0, 1.0, double.PositiveInfinity };

        var directedSel = new NeighborSelection(directed, nn, kth);
        var filter = new PassThroughFilter();
        NeighborSelection result = filter.Filter(directedSel, n, static (_, _) => 1.0);

        Assert.Equal(n, result.NearestNeighborDistances.Length);
        Assert.Equal(double.PositiveInfinity, result.NearestNeighborDistances[2]);
    }
}
