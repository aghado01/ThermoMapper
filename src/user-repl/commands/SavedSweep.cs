using System;
using System.Collections.Generic;
using System.IO;
using System.Globalization;
using System.Linq;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Execution;
using Graphs.Primitives;

namespace UserRepl.Commands;

/// <summary>Read-only analysis of the measured replicas in a saved fixed-grid SPC run.</summary>
public sealed class SavedSweep
{
    public RunManifest Manifest { get; }
    private readonly Lazy<MeasuredSweep> _measurements;
    private readonly SweepArchive? _archive;
    public MeasuredSweep Measurements => _measurements.Value;
    private readonly Lazy<CsrGraph>? _graph;

    private SavedSweep(RunManifest manifest, MeasuredSweep measurements)
    {
        Manifest = manifest;
        _measurements = new(() => measurements);
        _graph = new Lazy<CsrGraph>(() =>
        {
            var spec = manifest.Graph ?? throw new InvalidDataException("Partition extraction requires the recorded graph.");
            var graph = spec.Materialize(manifest.Dataset.Materialize()).Graph;
            VerifyGraph(manifest.Sweep!, graph);
            return graph;
        });
    }

    private SavedSweep(RunManifest manifest, SweepArchive archive)
    {
        Manifest = manifest;
        _archive = archive;
        _measurements = new(archive.ReadMeasuredSweep);
    }

    public static SavedSweep Open(string runDirectory, string? checkpointDirectory = null, bool requireComplete = true)
    {
        var manifest = RunManifest.ReadFrom(runDirectory);
        var sweep = manifest.Sweep ?? throw new InvalidDataException("Expected an SPC sweep manifest.");
        if (checkpointDirectory is null && manifest.Output.SweepArchive is not null)
            return new(manifest, OpenArchive(runDirectory, manifest));
        string directory = checkpointDirectory ?? CheckpointDirectory(manifest, runDirectory);
        return new(manifest, new MeasuredSweep(ReadGroups(sweep, directory, requireComplete)));
    }

    internal static SweepArchive OpenArchive(string runDirectory, RunManifest manifest, int? revision = null)
    {
        string relative = manifest.Output.SweepArchive ?? throw new InvalidDataException("Missing sweep archive reference.");
        if (Path.IsPathRooted(relative) || relative != Path.GetFileName(relative) || relative is "." or "..")
            throw new InvalidDataException($"Invalid run-relative archive reference '{relative}'.");
        var archive = SweepArchive.Open(Path.Combine(runDirectory, relative), revision);
        if (manifest.Sweep is not { } sweep || sweep.Q != archive.Manifest.Run.Q ||
            sweep.GraphSha256 != archive.Manifest.Graph.Sha256 ||
            manifest.Identity?.Family + "/" + Path.GetFileName(manifest.Output.RunDirectory) != archive.Manifest.Run.RunId)
            throw new InvalidDataException("The sweep archive differs from the recorded run, q or ordered graph.");
        return archive;
    }

    internal static string CheckpointDirectory(RunManifest manifest, string runDirectory)
    {
        string recorded = manifest.Output.CheckpointDirectory ?? Path.Combine(manifest.Output.RunDirectory, "checkpoints");
        // The default checkpoint subdirectory moves with the run. Honor an explicitly shared directory.
        return Path.GetFullPath(recorded) ==
            Path.GetFullPath(Path.Combine(manifest.Output.RunDirectory, "checkpoints"))
                ? Path.Combine(runDirectory, "checkpoints") : recorded;
    }

    public SweepAnalysisResult Analyze(SweepAnalysisConfig config)
    {
        ArgumentNullException.ThrowIfNull(config);
        return _archive?.AnalyzeWithSavedCuts(config) ?? Measurements.Analyze(config, config.Partitions is { Count: > 0 } ? _graph!.Value : null);
    }

    internal static void VerifyGraph(SweepSpec sweep, CsrGraph graph)
    {
        if (sweep.GraphSha256 is { } expected && expected != GraphConstructionPersistence.ComputeGraphFingerprint(graph))
            throw new InvalidDataException("The reconstructed graph differs from the recorded sweep graph. Checkpoint edge counts require the original CSR slot order and couplings.");
    }

    internal static IEnumerable<IReadOnlyList<Accumulator>> ReadGroups(SweepSpec sweep, string directory, bool requireComplete)
        => ReadGroups(sweep, directory, requireComplete, RecordedTemperatures(sweep, directory));

    internal static double[] RecordedTemperatures(SweepSpec sweep, string directory)
    {
        if (!Directory.Exists(directory)) throw new DirectoryNotFoundException($"Checkpoint directory not found: {directory}");
        string grid = sweep.TemperaturesResolved ?? sweep.TemperaturesSpec
            ?? throw new InvalidDataException("The sweep manifest has no recorded temperature grid.");
        var temperatures = TemperatureGridSpec.Parse(grid);
        // Older auto manifests rounded their bracket endpoints to six significant digits. Recover the
        // actual survey coordinates from native filenames, rejecting ambiguity in shared directories.
        if (string.Equals(sweep.TemperaturesSpec, "auto", StringComparison.OrdinalIgnoreCase) &&
            grid.StartsWith("logspace:", StringComparison.OrdinalIgnoreCase))
        {
            var actual = new SortedSet<double>();
            foreach (string path in Directory.EnumerateFiles(directory, "T_*_rep_*_s0.spcx"))
            {
                string name = Path.GetFileName(path);
                int end = name.IndexOf("_rep_", StringComparison.Ordinal);
                if (end > 2 && double.TryParse(name.AsSpan(2, end - 2), NumberStyles.Float, CultureInfo.InvariantCulture, out double t))
                    actual.Add(t);
            }
            for (int i = 0; i < temperatures.Length; i++)
            {
                double t = temperatures[i];
                var candidates = actual.GetViewBetween(t * (1 - 5.1e-6), t * (1 + 5.1e-6));
                if (candidates.Count > 1) throw new InvalidDataException($"Ambiguous legacy auto grid near T={t:R}.");
                if (candidates.Count == 1) temperatures[i] = candidates.Min;
            }
        }
        return temperatures;
    }

    internal static IEnumerable<IReadOnlyList<Accumulator>> ReadGroups(SweepSpec sweep, string directory,
        bool requireComplete, double[] temperatures)
    {
        foreach (double t in temperatures)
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
