using System;
using System.Linq;
using System.Text.Json;
using Clustering.Graphical.Indexing;
using Clustering.Primitives;
using Graphs.Primitives;
using Graphs.Spectral;
using Xunit;

namespace Clustering.Graphical.Indexing.Tests;

public sealed class PartitionIndexTests
{
    private static readonly VertexDomain Domain = new("observations", "original", 6);
    private static readonly CsrGraph Graph = CsrGraph.FromEdges(
        [new(0, 1, 4), new(1, 2, .1), new(2, 3, 2), new(3, 4, 3), new(4, 5, 4), new(2, 5, 3)], 6);

    [Fact]
    public void OverlapSurvivesRelabelingBisectionAndNoise()
    {
        static PartitionObservation<double> At(double t, params int[] labels) => new(t, Assignment.FromLabels(labels));
        var parent = At(.03, 0, 0, 0, 0, 0, -1);
        var first = At(.05, 1, 0, 1, 0, -1, -1);
        var changedRank = At(.09, 0, 1, 0, 1, 1, -1);
        var mid = At(.07, 0, 1, 0, 1, -1, -1);
        var original = new MembershipIndex<double>(Domain, [parent, first, changedRank]);
        var refined = new MembershipIndex<double>(Domain, [changedRank, mid, first, parent]);
        var named = new NamedMembership("A", original.Occurrences.Single(x => x.Source == .05 && x.Label == 1).Membership);
        var frozen = JsonSerializer.Deserialize<NamedMembership>(JsonSerializer.Serialize(named))!;
        Assert.Equal(named.Membership.Id, frozen.Membership.Id);
        Assert.Equal(new[] { .05, .07, .09 }, refined.Recurrences(frozen.Membership).Select(o => o.Source).Order());
        foreach (var m in refined.Overlaps(frozen.Membership))
        {
            var expected = m.Occurrence.Membership.Vertices.Intersect(new[] { 0, 2 }).Count();
            Assert.Equal(expected, m.Intersection);
            Assert.Equal(expected / 2d, m.ReferenceFraction);
            Assert.Equal(expected / (double)m.CandidateSize, m.CandidateFraction);
        }
        var enclosing = refined.Overlaps(frozen.Membership).Single(o => o.Occurrence.Source == .03);
        Assert.True(enclosing.ContainsReference);
        Assert.False(enclosing.WithinReference);
        Assert.Equal(.4, enclosing.Jaccard);
        Assert.DoesNotContain(refined.Occurrences, o => o.Membership.Vertices.Contains(5));
        Assert.Throws<ArgumentException>(() => refined.Recurrences(new(new("elsewhere", "original", 6), [0, 2])).ToArray());
    }

    [Theory]
    [InlineData(VertexCutRule.RowOrderMedian)]
    [InlineData(VertexCutRule.FiedlerMedian)]
    [InlineData(VertexCutRule.FiedlerMinimumConductance)]
    public void EverySubsetHasAnExactMaximalAddressAfterReopening(VertexCutRule rule)
    {
        var result = SpectralPartitionTree.Build(new(rule), Graph, Domain);
        var tree = JsonSerializer.Deserialize<SpectralTreeResult>(JsonSerializer.Serialize(result))!.Tree;
        Assert.Equal(result.Tree.Id, tree.Id);
        for (int mask = 0; mask < 64; mask++)
        {
            var set = Enumerable.Range(0, 6).Where(v => (mask & (1 << v)) != 0).ToArray();
            var address = tree.Encode(set);
            Assert.Equal(set, tree.Decode(address).ToArray());
            foreach (string prefix in address.Prefixes.Where(p => p.EndsWith('0')))
                Assert.DoesNotContain(prefix[..^1] + "1", address.Prefixes);
        }
        Assert.Equal(new[] { "" }, tree.Encode(tree.LeafOrder).Prefixes.ToArray());
        Assert.Empty(tree.Encode([]).Prefixes);
        Assert.Throws<ArgumentException>(() => tree.Decode(new("another-tree", ["0"])));
        Assert.Throws<ArgumentException>(() => tree.Decode(new(tree.Id, ["", "0"])));
    }

    [Fact]
    public void ConductanceCutIsTheWeakBridgeAndLocalAddressesUseOriginalIds()
    {
        var result = SpectralPartitionTree.Build(new(VertexCutRule.FiedlerMinimumConductance), Graph, Domain);
        Assert.Equal(new[] { 0, 1 }, result.Tree.Decode(new(result.Tree.Id, ["0"])).ToArray());
        var subset = SpectralPartitionTree.Build(new(), Graph, Domain, [5, 2, 3]);
        Assert.Equal(new[] { 2, 3, 5 }, subset.Tree.Decode(subset.Tree.Encode([3, 5, 2])).ToArray());
        Assert.Throws<ArgumentException>(() => subset.Tree.Encode([0]));
        var singleton = SpectralPartitionTree.Build(new(), Graph, Domain, [4]).Tree;
        Assert.Equal(new[] { 4 }, singleton.Decode(new(singleton.Id, [""])).ToArray());
    }

    [Fact]
    public void SparsePathHasTheAnalyticMedianCutAndReportsAnExhaustedSolver()
    {
        int n = SpectralSolverPolicy.IterativeMinNodes;
        var path = CsrGraph.FromEdges(Enumerable.Range(1, n - 1).Select(i => new Edge(i - 1, i, 1)).ToArray(), n);
        var domain = new VertexDomain("path", "in-order", n);
        Assert.Throws<InvalidOperationException>(() => SpectralPartitionTree.Build(new(MaxIterations: 1), path, domain));
        var tree = SpectralPartitionTree.Build(new(), path, domain).Tree;
        Assert.Equal(Enumerable.Range(0, n / 2), tree.Decode(new(tree.Id, ["0"])));
    }

    [Fact]
    public void DisconnectedSupportAndReorderedObservationsHaveExplicitSemantics()
    {
        var graph = CsrGraph.FromEdges([new(0, 3, 1), new(2, 3, 0), new(1, 2, 1)], 6);
        var tree = SpectralPartitionTree.Build(new(), graph, Domain).Tree;
        var left = tree.Decode(new(tree.Id, ["0"]));
        Assert.Equal(left.Contains(0), left.Contains(3));
        Assert.Equal(left.Contains(1), left.Contains(2));
        Assert.Equal(new[] { 1, 0, 2, 3, 4, 5 }, Domain.Align(new[] { 0, 1, 2, 3, 4, 5 }, [1, 0, 2, 3, 4, 5]));
        Assert.Throws<ArgumentException>(() => Domain.Align(new[] { 0, 1, 2, 3, 4, 5 }, [1, 1, 2, 3, 4, 5]));
        Assert.Throws<ArgumentException>(() => new FrozenPartitionTree(Domain, [0, 1, 2], [0, 1]));
        graph.Weights[0] = -1;
        Assert.Throws<ArgumentException>(() => SpectralPartitionTree.Build(new(), graph, Domain));
    }
}
