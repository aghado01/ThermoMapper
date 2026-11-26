using System;
using System.IO;
using System.Linq;
using System.Text.Json;
using Clustering.Graphical.Indexing;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Execution;
using Graphs.Primitives;
using UserRepl.Commands;
using Xunit;

namespace VizCore.Tests;

public sealed class DrawMembershipTests
{
    private static readonly VertexDomain Domain = new("four", "rows", 4);
    private static readonly ReferencePartition Reference = new([
        new("left", new(Domain, [0, 1])), new("right", new(Domain, [2, 3]))]);
    private static readonly CsrGraph Graph = CsrGraph.FromEdges([new(0, 1, 1), new(2, 3, 1)], 4);

    [Fact]
    public void DrawLabelsAreLocalAndHalfOverlapsStayUnmatched()
    {
        var counter = new MembershipCounter(Reference);
        counter.Add([17, 17, 4, 4]);
        counter.Add([4, 4, 17, 17]);
        counter.Add([2, 2, 2, 2]); // Both names tie for half of the candidate.
        counter.Add([0, 1, 2, -1]); // Each candidate covers at most half of its reference.
        var counts = counter.Snapshot();
        Assert.Equal(new[] { 2, 2 }, counts.Recognized);
        Assert.Equal(new[] { 2, 0, 2, 2, 0, 2, 0, 2, 2, 0, 2, 2 }, counts.SiteCounts);

        var partial = new ReferencePartition([Reference.References[0]]);
        var core = new MembershipCounter(partial);
        core.Add([5, 5, 5, -1]); // The peripheral site inherits the name too.
        Assert.Equal(new[] { 1, 0, 1, 0, 1, 0, 0, 1 }, core.Snapshot().SiteCounts);
        Assert.Throws<ArgumentException>(() => new ReferencePartition([Reference.References[0],
            new("overlap", new(Domain, [1, 3]))]));
    }

    [Theory]
    [InlineData(DrawPartitionKind.ConnectedColors)]
    [InlineData(DrawPartitionKind.FkComponents)]
    public void LiveReplayAndResumedCountsAreIdentical(DrawPartitionKind partition)
    {
        var spec = new DrawMembershipSpec(partition, Reference, Every: 6);
        var raw = new AccumulationSpec { SpinsEvery = 2, PartitionEvery = 2 };
        SwendsenWang<NoCurrencies> Engine(AccumulationSpec retention, int seed = 810) =>
            new(Graph, .8, 5, retention, seed);
        var live = Engine(new() { DrawMembership = spec });
        live.BurnIn(19);
        live.Run(73);
        var expected = live.GetCheckpoint();
        Assert.Null(expected.KeptSpins);
        Assert.Null(expected.KeptPartitions);
        var recorder = Engine(raw);
        recorder.BurnIn(19);
        recorder.Run(73);
        var recorded = recorder.GetCheckpoint();
        Assert.Null(recorded.DrawMembership);
        Assert.Equal(recorded.Spins, expected.Spins);
        Assert.Equal(recorded.MagPerDraw, expected.MagPerDraw);
        var replay = new DrawMembershipReducer(Graph, spec).Replay(recorded);
        AssertCounts(expected.DrawMembership!, replay);
        Assert.Throws<InvalidDataException>(() => new DrawMembershipReducer(Graph, spec with { Every = 3 }).Replay(recorded));
        Assert.Throws<InvalidDataException>(() => new DrawMembershipReducer(Graph, spec).Replay(expected));

        var first = Engine(new() { DrawMembership = spec });
        first.BurnIn(19);
        first.Run(17);
        using var stream = new MemoryStream();
        AccumulatorSerializer.Instance.WriteTo(first.GetCheckpoint(), stream);
        stream.Position = 0;
        var checkpoint = AccumulatorSerializer.Instance.ReadFrom(stream);
        var second = Engine(new() { DrawMembership = spec }, seed: 999);
        second.Restore(checkpoint);
        second.Run(56);
        Assert.Equal(expected.Spins, second.GetCheckpoint().Spins);
        AssertCounts(expected.DrawMembership!, second.GetCheckpoint().DrawMembership!);
        Assert.Throws<InvalidDataException>(() => Engine(new() { DrawMembership = spec with { Every = 1 } }).Restore(checkpoint));
        var renamed = new ReferencePartition([new("other", Reference.References[0].Membership), Reference.References[1]]);
        Assert.Throws<InvalidDataException>(() => Engine(new() { DrawMembership = spec with { Reference = renamed } }).Restore(checkpoint));
        Assert.Equal(13, replay.Counts.Draws);
    }

    [Fact]
    public void DisconnectedSitesWithTheSameColorCanReceiveDifferentNames()
    {
        var frame = SwRunner.Run(new() { Graph = Graph, Temperature = 1, Q = 5, Budget = new(0, 2), Seed = 21 }).Accumulator with
        {
            SpinsEvery = 1, KeptSpins = [1, 1, 1, 1, 4, 4, 4, 4],
            PartitionEvery = 1, KeptPartitions = [0, 1, 2, 2, 0, 0, 2, 3]
        };
        var colors = new DrawMembershipReducer(Graph, new(DrawPartitionKind.ConnectedColors, Reference)).Replay(frame);
        var fk = new DrawMembershipReducer(Graph, new(DrawPartitionKind.FkComponents, Reference)).Replay(frame);
        Assert.Equal(new[] { 2, 2 }, colors.Counts.Recognized);
        Assert.Equal(new[] { 2, 0, 0, 2, 0, 0, 0, 2, 0, 0, 2, 0 }, colors.Counts.SiteCounts);
        Assert.Equal(new[] { 1, 1 }, fk.Counts.Recognized);
        Assert.Equal(new[] { 1, 0, 1, 1, 0, 1, 0, 1, 1, 0, 1, 1 }, fk.Counts.SiteCounts);
    }

    private static void AssertCounts(DrawMembershipResult expected, DrawMembershipResult actual)
    {
        Assert.Equal(expected.Partition, actual.Partition);
        Assert.Equal(expected.Every, actual.Every);
        Assert.Equal(expected.Counts.ReferenceId, actual.Counts.ReferenceId);
        Assert.Equal(expected.Counts.Draws, actual.Counts.Draws);
        Assert.Equal(expected.Counts.Recognized, actual.Counts.Recognized);
        Assert.Equal(expected.Counts.SiteCounts, actual.Counts.SiteCounts);
        actual.Counts.Validate(4);
    }

    [Fact]
    public void SavedPresetAndArchiveReplayUseTheSameReference()
    {
        var root = Directory.CreateTempSubdirectory("draw-membership-");
        try
        {
            const string json = """
                {"partition":"connected_colors","every":2,"references":[
                 {"name":"left","membership":{"domain":{"dataset_id":"four","node_order_id":"rows","count":4},"vertices":[0,1]}},
                 {"name":"right","membership":{"domain":{"dataset_id":"four","node_order_id":"rows","count":4},"vertices":[2,3]}}]}
                """;
            string request = Path.Combine(root.FullName, "scoring.json");
            File.WriteAllText(request, json);
            string preset = Path.Combine(root.FullName, "preset.json");
            File.WriteAllText(preset, "{\"retention\":{\"draw_membership\":" + json + "}}");
            var options = new SpcCommand.Options();
            SpcPreset.Load(preset).ApplyTo(options);
            new SpcPreset { Accumulation = "spins=1" }.ApplyTo(options);
            var retention = options.Accumulation;
            var spec = retention.DrawMembership!;
            Assert.Equal(Reference.Id, spec.Reference.Id);
            using var writer = SweepArchiveWriter.Create(root.FullName, new("test", "four", "rows", 5, retention), Graph);
            var batch = new SweepBatch(.7, 2, MeasurementRole.Sweep, 17, new(7, 29));
            writer.BeginRound(1, [batch]);
            var frame = SwRunner.Run(new() { Graph = Graph, Temperature = .7, ReplicaIndex = 2, Q = 5, Seed = 17,
                Budget = batch.Budget, Accumulation = retention }).Accumulator;
            writer.Store(batch, new SpcRunResult { Graph = Graph, Accumulator = frame });
            writer.Publish();
            var archive = SweepArchive.Open(root.FullName);
            Assert.Equal(retention, archive.Manifest.Run.Retention);
            var row = Assert.Single(archive.ReplayMembership(spec, .7, 2));
            AssertCounts(frame.DrawMembership!, row.Result);
            AssertCounts(row.Result, Assert.Single(archive.ReadMembership()).Result);
            AssertCounts(frame.DrawMembership!, archive.ReadCheckpoint(batch.Id).DrawMembership!);
            Assert.Throws<ArgumentException>(() => archive.ReplayMembership(spec, replica: 8).ToArray());
            Assert.Throws<ArgumentException>(() => spec.RequireDomain(new("four", "reordered", 4)));
            string output = Path.Combine(root.FullName, "votes.jsonl");
            Assert.Equal(0, UserRepl.SubcommandRouter.Run(["spc-index", "--run-dir", root.FullName, "--replay",
                request, "--replica", "2", "--temperature", "0.7", "--output", output]));
            using var doc = JsonDocument.Parse(Assert.Single(File.ReadLines(output)));
            var counts = doc.RootElement.GetProperty("result").GetProperty("counts");
            Assert.Equal(15, counts.GetProperty("draws").GetInt32());
            Assert.Equal(row.Result.Counts.SiteCounts, counts.GetProperty("site_counts").Deserialize<int[]>());
        }
        finally { root.Delete(recursive: true); }
    }
}
