using System;
using System.IO;
using System.Linq;
using System.Threading;
using System.Threading.Tasks;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Execution;
using Clustering.Graphical.SPC.Runtime.Execution.Sinks;
using Clustering.Graphical.SPC.Runtime.Scheduling;
using Graphs.Primitives;
using UserRepl.Commands;
using Xunit;

namespace VizCore.Tests;

public sealed class SweepArchiveTests : IDisposable
{
    private readonly DirectoryInfo _root = Directory.CreateTempSubdirectory("spc-archive-");
    private readonly CsrGraph _graph = SwAccumulatorProbeTests.Triangle();
    private static readonly AccumulationSpec Retention = new() { CoMembership = true };
    private static readonly SweepAnalysisConfig Request = SweepAnalysisConfig.Parse("""
        { "partitions": { "cores": { "threshold": { "greater_than": 0.5 } } },
          "analysis": { "series": { "variance": "chi_m * T / N" } } }
        """);
    private string Root => _root.FullName;
    public void Dispose() => _root.Delete(recursive: true);

    [Fact]
    public void MeasuredCutAndParentCarryTheirNativeOriginsIntoTheIndex()
    {
        var domain = new VertexDomain("observations", "original", 3);
        using var writer = SweepArchiveWriter.Create(Root,
            new("run", "metric-specific-cache", "original", 4, Retention, Observations: domain,
                WeightKind: Graphs.EdgeWeightKind.Coupling), _graph);
        var task = Batch(.5);
        writer.BeginRound(1, [task], Request.Partitions);
        writer.Store(task, Acquire(task));
        writer.Publish();
        var archive = SweepArchive.Open(Root);
        var selection = new MeasuredCluster("core", "cores", .5, archive.ReadPartitions().Single().Labels![0]);
        var request = new SpcIndexRequest(Select: selection, BuildTree: new(), TreeScope: selection);
        var report = SavedMembershipIndex.Query(archive, request);
        Assert.Equal(domain, report.Reference.Membership.Domain);
        Assert.Equal(archive.RevisionSha256, report.Origin.Occurrence.RevisionSha256);
        Assert.Equal(report.Origin, report.TreeScope!.Origin);
        Assert.Equal(report.Reference.Membership.Id, report.TreeScope.MembershipId);
        Assert.Equal(new[] { "" }, report.Address!.Prefixes.ToArray());
        Assert.Throws<ArgumentException>(() => SavedMembershipIndex.Query(archive,
            request with { WeightKind = Graphs.EdgeWeightKind.Unweighted }));
    }

    [Fact]
    public void FrozenMembershipQueriesFollowThermalOrderAcrossArchiveRefinement()
    {
        var cold = Batch(.5);
        var hot = Batch(2);
        var middle = Batch(1);
        using var writer = Create(limit: 0);
        writer.BeginRound(1, [hot, cold], Request.Partitions);
        writer.Store(hot, Acquire(hot));
        writer.Store(cold, Acquire(cold));
        var old = writer.Publish();
        int label = old.ReadPartitions().Single(c => c.Temperature == .5).Labels![0];
        var request = new SpcIndexRequest(Select: new("frozen", "cores", .5, label),
            BuildTree: new(), WeightKind: Graphs.EdgeWeightKind.Coupling, Lineage: new(new(1)));
        var first = SavedMembershipIndex.Query(old, request);
        writer.BeginRound(2, [middle]);
        writer.Store(middle, Acquire(middle));
        var latest = SavedMembershipIndex.Query(writer.Publish(), request);
        Assert.Equal(new[] { .5, 1, 2 }, latest.Cuts.Select(c => c.Occurrence.Temperature));
        Assert.Equal(new[] { .5, 2 }, first.Cuts.Select(c => c.Occurrence.Temperature));
        Assert.Equal((.5, 2.0), (first.Lineage!.Steps.Single().Cold, first.Lineage.Steps.Single().Hot));
        Assert.Equal(new[] { (.5, 1.0), (1.0, 2.0) }, latest.Lineage!.Steps.Select(s => (s.Cold, s.Hot)));
        Assert.All(latest.Lineage.Levels, l => Assert.Equal(2, l.Occurrence.Revision));
        Assert.All(latest.Lineage.Steps, s => Assert.Equal(3, s.Transfers.Sum(c => c.Count)));
        Assert.Equal(first.Reference.Membership.Id, latest.Lineage.Trace.Observations[0].Occurrence.Membership.Id);
        string json = Path.Combine(Root, "index-request.json"), output = Path.Combine(Root, "query.json");
        File.WriteAllText(json, """
            {"select":{"name":"cold core","cut":"cores","temperature":0.5,"label":LABEL},
             "lineage":{"rule":{"min_cluster_size":1,"split_share":0.1}}}
            """.Replace("LABEL", label.ToString(System.Globalization.CultureInfo.InvariantCulture)));
        Assert.Equal(0, UserRepl.SubcommandRouter.Run(["spc-index", "--run-dir", Root, "--revision", "1",
            "--request", json, "--output", output]));
        using var document = System.Text.Json.JsonDocument.Parse(File.ReadAllText(output));
        var lineage = document.RootElement.GetProperty("lineage");
        Assert.Equal("cold core", lineage.GetProperty("anchor_name").GetString());
        Assert.Equal(2, lineage.GetProperty("steps")[0].GetProperty("hot").GetDouble());
        Assert.Equal(first.Reference.Membership.Id, latest.Reference.Membership.Id);
        Assert.Equal(first.Address!.TreeId, latest.Address!.TreeId);
        Assert.Equal(cold.Id, Assert.Single(latest.Cuts[0].Occurrence.Batches));
        Assert.Equal(1, latest.Cuts[0].Matches[0].Jaccard);
        Assert.Throws<ArgumentException>(() => SavedMembershipIndex.Query(old, request with { WeightKind = Graphs.EdgeWeightKind.Distance }));
        var reordered = SavedMembershipIndex.Query(old, request with
        {
            Alignment = new(new("aligned observations", "reverse", 3), [2, 1, 0])
        });
        Assert.Equal(first.Reference.Membership.Vertices.Select(v => 2 - v).Order(), reordered.Reference.Membership.Vertices);
        Assert.Equal(reordered.Reference.Membership.Vertices.ToArray(), reordered.Tree!.Tree.Decode(reordered.Address!).ToArray());
    }

    private SweepArchiveWriter Create(int? limit = null) => SweepArchiveWriter.Create(Root,
        new("run", "triangle", "vertices 0,1,2", 4, Retention, limit), _graph);

    private static SweepBatch Batch(double t, int replica = 0, MeasurementRole role = MeasurementRole.Sweep) =>
        new(t, replica, role, 1729 + replica, new(5, 24 + replica));

    private SpcRunResult Acquire(SweepBatch task) => new()
    {
        Graph = _graph,
        Accumulator = SwRunner.Run(new SwRunSpec { Graph = _graph, Temperature = task.Temperature,
            Q = 4, ReplicaIndex = task.Replica, Seed = task.Seed, Budget = task.Budget, Accumulation = Retention }).Accumulator
    };

    [Fact]
    public void ADetachedArchiveRetriesItsReservedBudgetAndSeedsWithoutRepeatingOverrides()
    {
        using (var writer = Create())
        {
            var tasks = new[] { Batch(.5), Batch(2) };
            writer.BeginRound(1, tasks);
            foreach (var task in tasks) writer.Store(task, Acquire(task));
            writer.Publish();
        }
        var basis = SweepArchive.Open(Root, 1);
        var window = basis.SurveyWindow();
        var grid = new SurveyGridDefinition("unrecorded", "unrecorded", window, window, TemperatureCoordinate.Log);
        var plan = SurveyGridPlanner.Preview(grid, basis.MeasuredGrid(), new(ReplicasPerNewTemperature: 2));
        var receipt = new SurveyGridReceipt("run", 1, basis.RevisionSha256, basis.Manifest.Graph.Sha256, "measured", "measured", plan);
        Assert.Throws<InvalidDataException>(() => SurveyRefinement.Acquire(basis, receipt with { RevisionSha256 = "different" }));
        Assert.Throws<InvalidDataException>(() => SurveyRefinement.Acquire(basis, receipt with { Plan = plan with { Proposed = [1.5] } }));
        using var stop = new CancellationTokenSource();
        var budget = new RunBudget(8, 31);
        Assert.ThrowsAny<OperationCanceledException>(() => SurveyRefinement.Acquire(basis, receipt,
            new(budget, 555, new() { MaxWorkers = 1 }), stop.Token, _ => stop.Cancel()));
        var resumed = SurveyRefinement.Acquire(basis, receipt);
        Assert.Equal(1, resumed.ExecutedTasks);
        Assert.All(resumed.Archive.Plan!.Tasks, task =>
        {
            Assert.Equal(budget, task.Budget);
            Assert.Equal(SpcSeedHelper.Derive(555, task.Temperature, task.Replica), task.Seed);
        });
        Assert.Equal(0, SurveyRefinement.Acquire(basis, receipt).ExecutedTasks);
        // A wider transform can be published without sampling when both gap filling and endpoints are disabled.
        var next = resumed.Archive;
        var wider = SurveyGridPlanner.Preview(next.RecordedGrid!, next.MeasuredGrid(),
            new(Window: new(.5, 4), IncludeWindowEndpoints: false, BisectMeasuredGaps: false));
        var metadata = receipt with { BaseRevision = next.Revision, RevisionSha256 = next.RevisionSha256, Plan = wider };
        var expanded = SurveyRefinement.Acquire(next, metadata);
        Assert.Equal(0, expanded.PlannedTasks);
        Assert.Equal(3, expanded.Archive.Revision);
        Assert.Equal(new TemperatureWindow(.5, 4), expanded.Archive.SurveyWindow());
        Assert.Equal(next.Measurements.Length, expanded.Archive.Measurements.Length);
        Assert.Equal(window, SweepArchive.Open(Root, 2).SurveyWindow());
    }

    [Theory]
    [InlineData(null)]
    [InlineData(0)]
    public void PublishedRevisionsPoolOnlyTheirSweepInputsAndMoveWithTheDirectory(int? limit)
    {
        var first = Batch(0.5);
        var equilibrium = Batch(0.5, role: MeasurementRole.Equilibrium);
        var another = Batch(0.5, 1);
        var hot = Batch(2);
        var a = Acquire(first);
        var b = Acquire(another);
        var c = Acquire(hot);
        var expected = MeasuredSweep.FromFrames([c.Accumulator, b.Accumulator, a.Accumulator]).Analyze(Request, _graph);
        using (var writer = Create(limit))
        {
            writer.BeginRound(1, [first, equilibrium], Request.Partitions);
            writer.Store(equilibrium, Acquire(equilibrium));
            writer.Store(first, a);
            writer.Publish();
            writer.BeginRound(2, [hot, another, first]);
            writer.Store(first, a);
            Parallel.Invoke(() => writer.Store(hot, c), () => writer.Store(another, b));
            Assert.Equal(1, SweepArchive.Open(Root).Revision);
            Assert.Equal(2, writer.Publish().Revision);
            Assert.Equal(4, writer.Publish().Measurements.Length);
        }
        string moved = Path.Combine(Root, "relocated");
        Directory.CreateDirectory(moved);
        foreach (var dir in _root.GetDirectories().Where(d => d.FullName != moved))
            Directory.Move(dir.FullName, Path.Combine(moved, dir.Name));
        foreach (var file in _root.GetFiles()) file.MoveTo(Path.Combine(moved, file.Name));

        var old = SweepArchive.Open(moved, 1);
        Assert.Equal(2, old.Measurements.Length);
        Assert.Equal([first.Id], old.ReadPartitions().Single().Inputs.ToArray());
        var latest = SweepArchive.Open(moved);
        Assert.Equal(expected.Series["variance"].Values.ToArray(), latest.Analyze(Request).Series["variance"].Values.ToArray());
        var cuts = latest.ReadPartitions().ToArray();
        Assert.Equal(2, cuts.Length);
        Assert.Equal([first.Id, another.Id], cuts[0].Inputs.ToArray());
        Assert.Equal([hot.Id], cuts[1].Inputs.ToArray());
        for (int i = 0; i < cuts.Length; i++)
        {
            Assert.Equal(expected.Partitions["cores"][i].Labels, cuts[i].Labels);
            Assert.Equal(limit.HasValue, cuts[i].LabelFile is not null);
        }
        var checkpoint = latest.Measurements.Single(m => m.BatchId == another.Id).Checkpoint;
        File.AppendAllText(Path.Combine(moved, checkpoint.Path), "changed");
        Assert.Throws<InvalidDataException>(() => latest.Analyze(Request));
        File.AppendAllText(Path.Combine(moved, latest.Manifest.Graph.Path), "changed");
        Assert.Throws<InvalidDataException>(() => old.Analyze(Request));
        var scalar = Request with { Partitions = Request.Partitions.Clear() };
        Assert.Equal(expected.Series["variance"].Values.ToArray(), SweepArchive.Open(moved).Analyze(scalar).Series["variance"].Values.ToArray());
        Assert.Equal(cuts[0].Labels, latest.ReadPartitions().First().Labels);
        if (cuts[0].LabelFile is { } vector)
        {
            File.AppendAllText(Path.Combine(moved, vector.Path), "changed");
            Assert.Throws<InvalidDataException>(() => latest.ReadPartitions().ToArray());
        }
    }

    [Fact]
    public void FullyCachedAcquisitionChecksTheSuppliedGraphAndQ()
    {
        var batch = Batch(0.75);
        using var writer = Create();
        writer.BeginRound(1, [batch], Request.Partitions);
        writer.Store(batch, Acquire(batch));
        writer.Publish();
        var acquisition = new SweepArchiveAcquisition(writer, Request.Partitions);
        var task = new SpcTaskSpec { Temperature = batch.Temperature, Q = 4, ReplicaIndex = batch.Replica,
            Budget = batch.Budget, Accumulation = Retention, BaseSeed = batch.Seed };
        var options = new SpcExecutionOptions { FrameSink = NullFrameSink.Instance };
        Assert.Throws<InvalidDataException>(() => acquisition.RunBatch(new(), SwAccumulatorProbeTests.Random16(),
            [task], options, MeasurementRole.Sweep));
        Assert.Throws<InvalidDataException>(() => acquisition.RunBatch(new(), _graph,
            [task with { Q = 5 }], options, MeasurementRole.Sweep));
        Assert.Single(acquisition.RunBatch(new(), _graph, [task], options, MeasurementRole.Sweep).AlignedRuns);
    }

    [Fact]
    public void RestartReconcilesCheckpointsAndSealedUnpublishedSegments()
    {
        var first = Batch(0.75);
        var second = Batch(1.5);
        var a = Acquire(first);
        using (var writer = Create())
        {
            Assert.Throws<IOException>(() => SweepArchiveWriter.Open(Root));
            writer.BeginRound(1, [first, second], Request.Partitions);
            writer.Store(first, a);
            Assert.Throws<InvalidOperationException>(() => writer.Publish());
        }
        Assert.Empty(SweepArchive.Open(Root).Measurements);
        string obstacle = Path.Combine(Root, "rounds", "00000001", "partitions.jsonl.tmp");
        using (var writer = SweepArchiveWriter.Open(Root))
        {
            Assert.Throws<InvalidDataException>(() => writer.BeginRound(1, [first], Request.Partitions));
            writer.ResumeRound(1);
            Assert.Equal([second], writer.Pending().ToArray());
            writer.Store(first, a);
            Assert.Throws<InvalidDataException>(() => writer.Store(first, a with { Accumulator =
                a.Accumulator with { RunningSumMag = a.Accumulator.RunningSumMag + 1 } }));
            Assert.Throws<InvalidDataException>(() => writer.Store(first, a with { Graph = SwAccumulatorProbeTests.Random16() }));
            writer.Store(second, Acquire(second));
            using (new FileStream(obstacle, FileMode.Create, FileAccess.Write, FileShare.None))
                Assert.ThrowsAny<IOException>(() => writer.Publish());
            Assert.True(File.Exists(Path.Combine(Path.GetDirectoryName(obstacle)!, "measurements.jsonl")));
            Assert.Equal(0, SweepArchive.Open(Root).Revision);
        }
        using (var writer = SweepArchiveWriter.Open(Root))
        {
            writer.BeginRound(1, [second, first], Request.Partitions);
            Assert.Empty(writer.Pending());
            Assert.Equal(2, writer.Publish().Measurements.Length);
            writer.ResumeRound(1);
            Assert.Empty(writer.Pending());
            Assert.Equal(2, writer.Publish().Measurements.Length);
            Assert.Throws<InvalidDataException>(() => writer.BeginRound(2, [first with { Seed = 78 }]));
            Assert.Throws<ArgumentException>(() => writer.BeginRound(2, [first with { Replica = 5 }]));
            Assert.Throws<ArgumentException>(() => writer.BeginRound(2, [], Request.Partitions.SetItem("cores",
                new() { Periphery = "invalid" })));
            writer.BeginRound(2, [first]);
            Assert.Empty(writer.Pending());
            Assert.Throws<InvalidDataException>(() => writer.Store(first, a with { Accumulator =
                a.Accumulator with { RunningSumMag = a.Accumulator.RunningSumMag + 1 } }));
            Assert.Equal(2, writer.Publish().Measurements.Length);
        }
        File.AppendAllText(Path.Combine(Root, "rounds", "00000002", "measurements.jsonl"), "changed");
        Assert.Throws<InvalidDataException>(() => SweepArchive.Open(Root));
        Assert.Equal(2, SweepArchive.Open(Root, 1).ReadPartitions().Count());
    }
}
