using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.IO;
using System.Linq;
using System.Text.Json;
using Archivory;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Execution;
using Clustering.Graphical.SPC.Runtime.Scheduling;
using Graphs.Primitives;

namespace Clustering.Graphical.SPC.Export;

/// <summary>The coordinator owns a single writer. Completed tasks may arrive concurrently and out of order.</summary>
public sealed class SweepArchiveWriter : IDisposable
{
    private readonly SweepArchiveFiles _files;
    private readonly FileStream _lease;
    private readonly object _gate = new();
    private readonly SweepArchiveManifest _manifest;
    private readonly AccumulatorSerializer _serializer;
    private static readonly AccumulatorSerializer RawSerializer = new(new CheckpointEncoding(ChunkCompression.Raw));
    private SweepRoundPlan? _plan;
    private SweepArchive? _parent;
    private Dictionary<string, ArchiveMeasurement> _prior = new(StringComparer.Ordinal);
    private Dictionary<string, SweepBatch> _tasks = new(StringComparer.Ordinal);
    private readonly Dictionary<string, ArchiveFile> _staged = new(StringComparer.Ordinal);

    public static SweepArchiveWriter Create(string directory, SweepArchiveSpec spec, CsrGraph graph) =>
        new(directory, spec, graph);
    public static SweepArchiveWriter Open(string directory) => new(directory, null, default);
    internal int LatestRevision => SweepArchive.Latest(_files);

    private SweepArchiveWriter(string directory, SweepArchiveSpec? spec, CsrGraph graph)
    {
        _files = new(directory);
        if (spec is not null) Directory.CreateDirectory(_files.Root);
        _lease = new FileStream(_files.Resolve("writer.lock"), FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None);
        try
        {
            if (spec is null)
            {
                _manifest = new SweepArchive(_files, 0).Manifest;
                _serializer = new(_manifest.Run.CheckpointEncoding ?? new());
                return;
            }
            if (File.Exists(_files.Resolve("archive.json"))) throw new IOException("A sweep archive already exists here.");
            ArgumentException.ThrowIfNullOrWhiteSpace(spec.RunId);
            ArgumentException.ThrowIfNullOrWhiteSpace(spec.DatasetId);
            ArgumentException.ThrowIfNullOrWhiteSpace(spec.NodeOrderId);
            if (spec.Observations is { } domain && domain.Count != graph.NodeCount)
                throw new ArgumentException("Observation domain size differs from graph node count.");
            spec.Retention.DrawMembership?.RequireDomain(spec.Observations ?? new(spec.DatasetId, spec.NodeOrderId, graph.NodeCount));
            if (spec.Q < 2 || graph.NodeCount <= 0 || spec.InlineLabelLimit < 0 ||
                spec.Retention.PartitionEvery < 0 || spec.Retention.SpinsEvery < 0)
                throw new ArgumentException("Invalid archive dimensions or retention settings.", nameof(spec));
            spec = spec with { CheckpointEncoding = spec.CheckpointEncoding ?? new() };
            _serializer = new(spec.CheckpointEncoding);
            Directory.CreateDirectory(_files.Resolve("revisions"));
            string graphPath = _files.Resolve("graph.bin");
            if (!File.Exists(graphPath))
                ArtifactFile.WriteAtomic(graphPath, stream => SweepArchiveFiles.WriteGraph(graph, stream), overwrite: false);
            else if (_files.Reference("graph.bin").Sha256 != SweepArchiveFiles.Digest(s => SweepArchiveFiles.WriteGraph(graph, s)))
                throw new InvalidDataException("The existing graph differs from the requested archive graph.");
            _manifest = new(1, spec, graph.NodeCount, graph.Targets.Length, _files.Reference("graph.bin"));
            SweepArchiveFiles.Writer.WriteDocumentToFile(_manifest, _files.Resolve("archive.json"), overwrite: false);
        }
        catch { _lease.Dispose(); throw; }
    }

    /// <summary>Reserve task identities before dispatch. Omitted cuts inherit the preceding revision's definitions.</summary>
    public void BeginRound(int revision, IEnumerable<SweepBatch> tasks, IReadOnlyDictionary<string, TemperatureCutSpec>? cuts = null,
        SurveyRoundSource? refinement = null, SurveyGridDefinition? grid = null)
    {
        lock (_gate)
        {
            EnsureOpen();
            if (revision < 1 || revision > SweepArchive.Latest(_files) + 1)
                throw new ArgumentOutOfRangeException(nameof(revision));
            var parent = new SweepArchive(_files, revision - 1);
            var definitions = cuts?.ToImmutableDictionary(StringComparer.Ordinal) ?? parent.Plan?.Cuts
                ?? ImmutableDictionary<string, TemperatureCutSpec>.Empty;
            var plan = new SweepRoundPlan(revision, _manifest.Run.RunId, _manifest.Graph.Sha256,
                tasks.OrderBy(t => t.Id, StringComparer.Ordinal).ToImmutableArray(), definitions, refinement, grid ?? parent.RecordedGrid);
            string path = PlanPath(revision);
            if (File.Exists(_files.Resolve(path)))
            {
                var existing = _files.Document<SweepRoundPlan>(path);
                if (existing.Revision != revision || existing.RunId != plan.RunId || existing.GraphSha256 != plan.GraphSha256 ||
                    (grid != null && existing.Grid != grid) || !SameRefinement(existing.Refinement, plan.Refinement) ||
                    !existing.Tasks.SequenceEqual(plan.Tasks) || existing.Cuts.Count != plan.Cuts.Count ||
                    plan.Cuts.Any(c => !existing.Cuts.TryGetValue(c.Key, out var cut) || c.Value != cut))
                    throw new InvalidDataException($"Conflicting acquisition plan for revision {revision}.");
            }
            Activate(plan, parent, persistPlan: true);
        }
    }

    // Deserialized immutable arrays have new backing stores. Compare the recorded request by value.
    private static bool SameRefinement(SurveyRoundSource? left, SurveyRoundSource? right) =>
        left == right || JsonElement.DeepEquals(JsonSerializer.SerializeToElement(left, SweepArchiveFiles.Options),
            JsonSerializer.SerializeToElement(right, SweepArchiveFiles.Options));

    public void ResumeRound(int revision)
    {
        lock (_gate)
        {
            EnsureOpen();
            if (revision < 1 || revision > SweepArchive.Latest(_files) + 1) throw new ArgumentOutOfRangeException(nameof(revision));
            var plan = _files.Document<SweepRoundPlan>(PlanPath(revision));
            if (plan.Revision != revision || plan.RunId != _manifest.Run.RunId || plan.GraphSha256 != _manifest.Graph.Sha256)
                throw new InvalidDataException("Acquisition plan does not match the archive.");
            Activate(plan, new SweepArchive(_files, revision - 1));
        }
    }

    internal void VerifySampler(CsrGraph graph, int q)
    {
        if (q != _manifest.Run.Q ||
            SweepArchiveFiles.Digest(stream => SweepArchiveFiles.WriteGraph(graph, stream)) != _manifest.Graph.Sha256)
            throw new InvalidDataException("The sampler q or ordered graph differs from the sweep archive.");
    }

    internal SweepRoundPlan? ReadPlanIfPresent(int revision)
    {
        lock (_gate)
        {
            EnsureOpen();
            string path = PlanPath(revision);
            return File.Exists(_files.Resolve(path)) ? _files.Document<SweepRoundPlan>(path) : null;
        }
    }

    private static string PlanPath(int revision) => SweepArchiveFiles.Round(revision) + "/plan.json";

    private void Activate(SweepRoundPlan plan, SweepArchive parent, bool persistPlan = false)
    {
        if (plan.Refinement is { } source && (parent.Revision < 1 || parent.RevisionSha256 != source.BaseRevisionSha256))
            throw new InvalidDataException("Refinement refers to a different base revision.");
        foreach (var (name, spec) in plan.Cuts)
        {
            ArgumentNullException.ThrowIfNull(spec);
            spec.ResolvePeripheralCapture(name);
            if (!_manifest.Run.Retention.CoMembership)
                throw new ArgumentException($"Partition '{name}' requires FK co-membership retention.");
        }
        var prior = parent.Measurements.ToDictionary(m => m.BatchId, StringComparer.Ordinal);
        var tasks = new Dictionary<string, SweepBatch>(StringComparer.Ordinal);
        var seeds = prior.Values.Where(m => m.Task.Seed.HasValue)
            .Select(m => (m.Task.Role, m.Task.Temperature, m.Task.Seed)).ToHashSet();
        foreach (var task in plan.Tasks)
        {
            if (!(double.IsFinite(task.Temperature) && task.Temperature > 0) || task.Replica < 0 ||
                !Enum.IsDefined(task.Role) || task.Budget.Cycles <= 0 || task.Budget.BurnIn < 0 || !tasks.TryAdd(task.Id, task))
                throw new ArgumentException($"Invalid or repeated planned task {task.Id}.");
            if (prior.TryGetValue(task.Id, out var committed))
            {
                if (committed.Task != task) throw new InvalidDataException($"Conflicting task identity {task.Id}.");
            }
            else if (task.Seed.HasValue && !seeds.Add((task.Role, task.Temperature, task.Seed)))
                throw new ArgumentException($"Duplicate replica seed at T={task.Temperature:R}.");
        }
        if (File.Exists(_files.Resolve(SweepArchiveFiles.Marker(plan.Revision))))
        {
            var published = new SweepArchive(_files, plan.Revision);
            _prior = published.Measurements.ToDictionary(m => m.BatchId, StringComparer.Ordinal);
            _tasks = tasks;
            _parent = parent;
            _staged.Clear();
            _plan = plan;
            return;
        }
        string prefix = SweepArchiveFiles.Round(plan.Revision) + "/checkpoints";
        string payloads = Directory.CreateDirectory(_files.Resolve(prefix)).FullName;
        var staged = new Dictionary<string, ArchiveFile>(StringComparer.Ordinal);
        foreach (string file in Directory.EnumerateFiles(payloads, "*.spcx"))
        {
            string name = Path.GetFileName(file);
            string[] fields = name.Split('.');
            if (fields.Length != 3 || !tasks.TryGetValue(fields[0], out var task) || prior.ContainsKey(task.Id))
                throw new InvalidDataException($"Unplanned checkpoint {name}.");
            var reference = new ArchiveFile(prefix + "/" + name, fields[1]);
            if (!staged.TryAdd(task.Id, reference)) throw new InvalidDataException($"Conflicting checkpoints for {task.Id}.");
            ReadStaged(task, reference);
        }
        string path = _files.Resolve(PlanPath(plan.Revision));
        if (persistPlan && !File.Exists(path))
            SweepArchiveFiles.Writer.WriteDocumentToFile(plan, path, overwrite: false);
        _prior = prior;
        _tasks = tasks;
        _parent = parent;
        _staged.Clear();
        foreach (var entry in staged) _staged.Add(entry.Key, entry.Value);
        _plan = plan;
    }

    public ImmutableArray<SweepBatch> Pending()
    {
        lock (_gate)
            return Current().Tasks.Where(t => !_prior.ContainsKey(t.Id) && !_staged.ContainsKey(t.Id)).ToImmutableArray();
    }

    internal Accumulator LoadCompleted(SweepBatch task)
    {
        lock (_gate)
        {
            if (_prior.TryGetValue(task.Id, out var committed)) return _parent!.ReadCheckpoint(committed);
            return ReadStaged(task, _staged[task.Id]);
        }
    }

    public void Store(SweepBatch task, SpcRunResult result)
    {
        lock (_gate)
        {
            var plan = Current();
            if (!_tasks.TryGetValue(task.Id, out var planned) || planned != task)
                throw new InvalidDataException($"Unplanned or conflicting task {task.Id}.");
            VerifySampler(result.Graph, result.Accumulator.Q);
            SweepArchive.CheckFrame(_manifest, task, result.Accumulator);
            var existing = _prior.GetValueOrDefault(task.Id)?.Checkpoint ?? _staged.GetValueOrDefault(task.Id);
            if (existing is not null)
            {
                using var verified = _files.OpenVerified(existing);
                var previous = _serializer.ReadFrom(verified);
                // A published v12 frame and a v13 frame can contain the identical state.
                string StateDigest(Accumulator frame) => SweepArchiveFiles.Digest(s => RawSerializer.WriteTo(frame, s));
                if (StateDigest(previous) != StateDigest(result.Accumulator))
                    throw new InvalidDataException($"Conflicting payload for task {task.Id}.");
                return;
            }
            string prefix = $"{SweepArchiveFiles.Round(plan.Revision)}/checkpoints/{task.Id}";
            string temp = _files.Resolve(prefix + ".tmp");
            try
            {
                string digest;
                using (var output = File.Create(temp))
                    digest = SweepArchiveFiles.Digest(s => _serializer.WriteTo(result.Accumulator, s), output);
                string relative = $"{prefix}.{digest}.spcx";
                File.Move(temp, _files.Resolve(relative));
                _staged.Add(task.Id, new(relative, digest));
            }
            finally { File.Delete(temp); }
        }
    }

    public SweepArchive Publish()
    {
        lock (_gate)
        {
            var plan = Current();
            string marker = SweepArchiveFiles.Marker(plan.Revision);
            if (File.Exists(_files.Resolve(marker))) return new(_files, plan.Revision);
            if (Pending().Length != 0) throw new InvalidOperationException("The acquisition round has unfinished tasks.");
            string prefix = SweepArchiveFiles.Round(plan.Revision);
            var added = plan.Tasks.Where(t => !_prior.ContainsKey(t.Id)).Select(task =>
            {
                var file = _staged[task.Id];
                return new ArchiveMeasurement(plan.RunId, task.Id, task, SweepScalarSums.From(ReadStaged(task, file)), file);
            }).ToArray();
            string measurements = prefix + "/measurements.jsonl";
            SweepArchiveFiles.Writer.WriteRecords(added, _files.Resolve(measurements));
            var parent = _parent!;
            ArchiveFile partitions;
            if (parent.PartitionSegment is { } previous && added.All(m => m.Task.Role == MeasurementRole.Equilibrium) &&
                plan.Cuts.Count == parent.Plan!.Cuts.Count && plan.Cuts.All(c => parent.Plan.Cuts.TryGetValue(c.Key, out var d) && d == c.Value))
                partitions = previous;
            else
            {
                string path = prefix + "/partitions.jsonl";
                SweepArchiveFiles.Writer.WriteRecords(ExtractCuts(plan, parent.Measurements.Concat(added)), _files.Resolve(path));
                partitions = _files.Reference(path);
            }
            var revision = new ArchiveRevision(plan.Revision, _files.Reference("archive.json").Sha256,
                _files.Reference(PlanPath(plan.Revision)), parent.Segments.Add(_files.Reference(measurements)), partitions);
            SweepArchiveFiles.Writer.WriteDocumentToFile(revision, _files.Resolve(marker), overwrite: false);
            return new(_files, plan.Revision);
        }
    }

    private IEnumerable<ArchivedCut> ExtractCuts(SweepRoundPlan plan, IEnumerable<ArchiveMeasurement> measurements)
    {
        if (plan.Cuts.Count == 0) yield break;
        var graph = _files.Graph(_manifest);
        var config = new SweepAnalysisConfig { Partitions = plan.Cuts };
        var definitions = plan.Cuts.OrderBy(entry => entry.Key, StringComparer.Ordinal).ToArray();
        int vector = 0;
        foreach (var group in SweepArchive.SweepGroups(measurements))
        {
            var inputs = group.Select(m => m.BatchId).ToImmutableArray();
            var result = MeasuredSweep.FromFrames(group.Select(_parent!.ReadCheckpoint)).Analyze(config, graph);
            foreach (var (name, definition) in definitions)
            {
                int[]? labels = result.Partitions[name][0].Labels;
                ArchiveFile? file = null;
                if (_manifest.Run.InlineLabelLimit is int limit && labels.Length > limit)
                {
                    string path = FormattableString.Invariant($"{SweepArchiveFiles.Round(plan.Revision)}/labels-{vector++:D8}.bin");
                    ArtifactFile.WriteAtomic(_files.Resolve(path), stream =>
                    {
                        using var writer = new BinaryWriter(stream, System.Text.Encoding.UTF8, leaveOpen: true);
                        foreach (int label in labels) writer.Write(label);
                    });
                    file = _files.Reference(path);
                    labels = null;
                }
                yield return new(name, definition, group.Key, plan.GraphSha256, inputs, labels, file);
            }
        }
    }

    private Accumulator ReadStaged(SweepBatch task, ArchiveFile file)
    {
        using var stream = _files.OpenVerified(file);
        var frame = AccumulatorSerializer.Instance.ReadFrom(stream);
        SweepArchive.CheckFrame(_manifest, task, frame);
        return frame;
    }

    private void EnsureOpen() => ObjectDisposedException.ThrowIf(_lease.SafeFileHandle.IsClosed, this);
    private SweepRoundPlan Current()
    {
        EnsureOpen();
        return _plan ?? throw new InvalidOperationException("Begin or resume a round first.");
    }

    public void Dispose() { lock (_gate) _lease.Dispose(); }
}
