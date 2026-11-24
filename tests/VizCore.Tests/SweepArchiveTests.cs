using System;
using System.IO;
using System.Linq;
using System.Threading.Tasks;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Execution;
using Clustering.Graphical.SPC.Runtime.Execution.Sinks;
using Graphs.Primitives;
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
