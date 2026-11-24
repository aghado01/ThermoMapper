using System;
using System.Collections.Generic;
using System.IO;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Execution;
using Graphs.Primitives;

namespace UserRepl.Commands;

/// <summary>Read-only analysis of the measured replicas in a saved fixed-grid SPC run.</summary>
public sealed class SavedSweep
{
    public RunManifest Manifest { get; }
    public MeasuredSweep Measurements { get; }
    private readonly Lazy<CsrGraph> _graph;

    private SavedSweep(RunManifest manifest, MeasuredSweep measurements)
    {
        Manifest = manifest;
        Measurements = measurements;
        _graph = new Lazy<CsrGraph>(() =>
        {
            var spec = manifest.Graph ?? throw new InvalidDataException("Partition extraction requires the recorded graph.");
            var graph = spec.Materialize(manifest.Dataset.Materialize()).Graph;
            VerifyGraph(manifest.Sweep!, graph);
            return graph;
        });
    }

    public static SavedSweep Open(string runDirectory, string? checkpointDirectory = null, bool requireComplete = true)
    {
        var manifest = RunManifest.ReadFrom(runDirectory);
        var sweep = manifest.Sweep ?? throw new InvalidDataException("Expected an SPC sweep manifest.");
        string recorded = manifest.Output.CheckpointDirectory ?? Path.Combine(manifest.Output.RunDirectory, "checkpoints");
        // The default checkpoint subdirectory moves with the run. Honor an explicitly shared directory.
        string directory = checkpointDirectory ?? (Path.GetFullPath(recorded) ==
            Path.GetFullPath(Path.Combine(manifest.Output.RunDirectory, "checkpoints"))
                ? Path.Combine(runDirectory, "checkpoints") : recorded);
        return new(manifest, new MeasuredSweep(ReadGroups(sweep, directory, requireComplete)));
    }

    public SweepAnalysisResult Analyze(SweepAnalysisConfig config)
    {
        ArgumentNullException.ThrowIfNull(config);
        return Measurements.Analyze(config, config.Partitions is { Count: > 0 } ? _graph.Value : null);
    }

    internal static void VerifyGraph(SweepSpec sweep, CsrGraph graph)
    {
        if (sweep.BwdGraphSha256 is { } expected && expected != GraphConstructionPersistence.ComputeGraphFingerprint(graph))
            throw new InvalidDataException("The reconstructed graph differs from the recorded sweep graph. Checkpoint edge counts require the original CSR slot order and couplings.");
    }

    internal static IEnumerable<IReadOnlyList<Accumulator>> ReadGroups(SweepSpec sweep, string directory, bool requireComplete)
    {
        if (!Directory.Exists(directory)) throw new DirectoryNotFoundException($"Checkpoint directory not found: {directory}");
        string grid = sweep.TemperaturesResolved ?? sweep.TemperaturesSpec
            ?? throw new InvalidDataException("The sweep manifest has no recorded temperature grid.");
        foreach (double t in TemperatureGridSpec.Parse(grid))
        {
            var frames = new List<Accumulator>();
            for (int replica = 0; replica < sweep.Replicas; replica++)
            {
                string file = Path.Combine(directory, SpcExecutor.GetCheckpointFileName(t, replica, schedule: 0));
                if (!File.Exists(file))
                {
                    if (requireComplete) throw new FileNotFoundException($"Missing sweep checkpoint at T={t:R}, replica {replica}.", file);
                    continue;
                }
                var frame = AccumulatorSerializer.Instance.ReadFromFile(file);
                if (frame.Temperature != t || frame.Q != sweep.Q || frame.ReplicaIndex != replica ||
                    frame.DrawCount != sweep.SweepBudget.Cycles)
                    throw new InvalidDataException($"Checkpoint does not match the recorded sweep: {file}");
                frames.Add(frame);
            }
            if (frames.Count > 0) yield return frames;
        }
    }
}
