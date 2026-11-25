using System;
using System.Linq;
using Clustering.Primitives;
using Graphs.Primitives;
using Xunit;

namespace Clustering.Graphical.Indexing.Tests;

public sealed class ThermalLineageTests
{
    private static ThermalLineage<double> Family(SuccessorRule rule, params (double T, int[] Labels)[] levels)
    {
        var domain = new VertexDomain("fixture", "rows", levels[0].Labels.Length);
        var index = new MembershipIndex<double>(domain,
            levels.Select(l => new PartitionObservation<double>(l.T, Assignment.FromLabels(l.Labels))));
        return new(index.Partitions.Select(p => new ThermalLevel<double>(p.Source, p)), rule);
    }

    [Fact]
    public void EveryObservationHasOneTransferIncludingNoiseAndMergers()
    {
        int[] a = [0, 0, 0, 0, 1, 1, -1, -1], b = [2, 1, -1, -1, 2, 2, 1, -1];
        var transfer = PartitionTransfer.Between(a, b);
        foreach (var old in a.Distinct())
        foreach (var next in b.Distinct())
        {
            var vertices = Enumerable.Range(0, a.Length).Where(i => a[i] == old && b[i] == next).ToArray();
            var cell = transfer.Cells.SingleOrDefault(c => c.From == old && c.To == next);
            if (vertices.Length == 0) Assert.Null(cell);
            else
            {
                Assert.Equal(vertices.Length, cell!.Count);
                Assert.Equal(a.Count(x => x == old), cell.FromSize);
                Assert.Equal(b.Count(x => x == next), cell.ToSize);
            }
        }
        var tied = transfer.Interpret(new(1, .25)).Single(d => d.From == 0);
        Assert.True(tied.TiedPlurality);
        Assert.Equal(SuccessorKind.Split, tied.Kind);
        var high = transfer.Interpret(new(1, .26));
        Assert.All(high, d => Assert.Equal(2, d.Successor));
        var filtered = transfer.Interpret(new(3));
        Assert.Equal(SuccessorKind.BelowMinimumSize, filtered.Single(d => d.From == 1).Kind);
        Assert.Equal(2, filtered.Single(d => d.From == 0).Successor);
    }

    [Fact]
    public void RefinementAndRelabelingPreserveTheSpanAndAnAllNoiseLevelEndsTheTrace()
    {
        var rule = new SuccessorRule(1);
        var coarse = Family(rule, (4, [1, 1, 0]), (1, [0, 0, 1]));
        var fine = Family(rule, (8, [-1, -1, -1]), (2, [0, 0, 1]), (1, [1, 1, 0]), (4, [0, 0, 1]));
        var original = coarse.Trace(1, 0);
        var refined = fine.Trace(1, 1);
        Assert.Equal(Math.Log(4), refined.LogTemperatureSpan);
        Assert.Equal(original.LogTemperatureSpan, refined.LogTemperatureSpan);
        Assert.Equal(original.Observations[0].Occurrence.Membership.Id, refined.Observations[0].Occurrence.Membership.Id);
        Assert.Equal(new double[] { 1, 2, 4 }, refined.Observations.Select(p => p.Temperature));
        Assert.Null(original.Stop);
        Assert.Null(original.FirstUnlinkedTemperature);
        Assert.Equal(SuccessorKind.NoEligibleSuccessor, refined.Stop!.Kind);
        Assert.Equal(8, refined.FirstUnlinkedTemperature);
        var reference = new NamedMembership("frozen", original.Observations[0].Occurrence.Membership);
        var fixedSamples = fine.FixedSamples(reference).ToArray();
        Assert.Equal(8, fixedSamples[^1].Temperature);
        Assert.All(fixedSamples, s => Assert.Same(reference.Membership, s.Membership));
        Assert.Equal(4, refined.TrackedSamples().Last().Temperature);
        Assert.All(fine.Steps[^1].Transfers, cell => Assert.Equal(-1, cell.To));
        Assert.Throws<ArgumentException>(() => Family(rule, (1, [0]), (1, [0])));
        Assert.Throws<ArgumentException>(() => Family(rule, (double.NaN, [0])));
    }

    [Fact]
    public void AControlSquareReturnsBothDisagreeingEndpointsAndTheirDirectOverlaps()
    {
        var rule = new SuccessorRule(1, .8);
        var first = Family(rule, (1, [0, 0, 0, 0, 1, 1]), (2, [0, 0, 1, 2, 0, 3]));
        var second = Family(rule, (1, [0, 1, 0, 0, 1, 1]), (2, [0, 0, 1, 1, 0, 1]));
        var square = ThermalSquare.Compare(first, second, 1, 2, 0);
        var path1 = Assert.Single(square.WarmThenCross);
        var path2 = Assert.Single(square.CrossThenWarm);
        Assert.Equal(0, path1.EndLabel);
        Assert.Equal(1, path2.EndLabel);
        Assert.Equal(1, path1.CrossControlOverlap!.Jaccard);
        Assert.Equal(2, path2.ThermalOverlap!.Count);
        Assert.Equal(.4, path1.StartToEndOverlap!.Jaccard);
        Assert.Equal(.4, path2.StartToEndOverlap!.Jaccard);
        Assert.Throws<ArgumentException>(() => ThermalSquare.Compare(first, second, 1, 3, 0));
    }

    [Fact]
    public void AControlSquareRetainsCrossControlTiesAndShowsWhereAThermalPathStopped()
    {
        var rule = new SuccessorRule(1);
        var first = Family(rule, (1, [0, 0, 0, 0]), (2, [1, 1, 0, 0]));
        var second = Family(rule, (1, [0, 0, 1, 1]), (2, [1, 1, 0, 0]));
        var square = ThermalSquare.Compare(first, second, 1, 2, 0);
        Assert.Equal(SuccessorKind.Split, Assert.Single(square.WarmThenCross).ThermalDecision!.Kind);
        Assert.Null(square.WarmThenCross[0].EndLabel);
        Assert.Equal(new int?[] { 0, 1 }, square.CrossThenWarm.Select(p => p.EndLabel).Order());
        Assert.All(square.CrossThenWarm, p => Assert.Equal(.5, p.CrossControlOverlap!.Jaccard));
    }
}
