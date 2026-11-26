using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text.Json;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Scheduling;
using Graphs.Primitives;

namespace Clustering.Graphical.SPC.Export;

/// <summary>A published SPC archive revision. Its immutable segments are shared with later revisions.</summary>
public sealed class SweepArchive
{
    private readonly SweepArchiveFiles _files;
    private readonly ArchiveRevision? _revision;
    public SweepArchiveManifest Manifest { get; }
    public int Revision => _revision?.Number ?? 0;
    public string DirectoryPath => _files.Root;
    public string RevisionSha256 => Revision == 0 ? throw new InvalidOperationException("Unpublished survey.") :
        _files.Reference(SweepArchiveFiles.Marker(Revision)).Sha256;
    public SweepRoundPlan? Plan { get; }
    public ImmutableArray<ArchiveMeasurement> Measurements { get; }
    internal ArchiveFile? PartitionSegment => _revision?.Partitions;
    internal ImmutableArray<ArchiveFile> Segments => _revision?.MeasurementSegments ?? [];

    public static SweepArchive Open(string directory, int? revision = null) => new(new(directory), revision);

    /// <summary>Open the verified, ordered graph used for the measurements in this archive.</summary>
    public CsrGraph ReadGraph() => _files.Graph(Manifest);
    public VertexDomain ObservationDomain => Manifest.Run.Observations ??
        new(Manifest.Run.DatasetId, Manifest.Run.NodeOrderId, Manifest.SiteCount);

    private SurveyGridDefinition? StoredGrid => Plan?.Grid ?? Manifest.Run.Grid;
    public SurveyGridDefinition? RecordedGrid => StoredGrid?.Enclose(SurveyWindow());

    public TemperatureWindow SurveyWindow()
    {
        var (lo, hi) = StoredGrid?.Window ?? InitialWindow();
        foreach (var row in Measurements.Where(m => m.Task.Role == MeasurementRole.Sweep))
        {
            lo = Math.Min(lo, row.Task.Temperature);
            hi = Math.Max(hi, row.Task.Temperature);
        }
        return new(lo, hi);

        TemperatureWindow InitialWindow()
        {
            var (minimum, maximum) = InitialSurveyWindow();
            return new(minimum, maximum);
        }
    }

    public ImmutableArray<MeasuredGridPoint> MeasuredGrid() => SweepGroups(Measurements)
        .Select(g => new MeasuredGridPoint(g.Key, g.Select(m => m.Task.Replica).ToImmutableArray())).ToImmutableArray();

    /// <summary>Physical extent of the first declared survey grid, including for archives predating fit readouts.</summary>
    public (double Minimum, double Maximum) InitialSurveyWindow()
    {
        var plan = Revision == 1 ? Plan : new SweepArchive(_files, 1).Plan;
        var temperatures = plan!.Tasks.Where(t => t.Role == MeasurementRole.Sweep).Select(t => t.Temperature).ToArray();
        if (temperatures.Length == 0) throw new InvalidOperationException("The initial round declares no survey temperatures.");
        return (temperatures.Min(), temperatures.Max());
    }

    internal SweepArchive(SweepArchiveFiles files, int? number)
    {
        _files = files;
        Manifest = files.Document<SweepArchiveManifest>("archive.json");
        if (Manifest.Version != 1) throw new InvalidDataException($"Unknown sweep archive version {Manifest.Version}.");
        int revision = number ?? Latest(files);
        ArgumentOutOfRangeException.ThrowIfNegative(revision);
        if (revision == 0) { Measurements = []; return; }
        _revision = files.Document<ArchiveRevision>(SweepArchiveFiles.Marker(revision));
        if (_revision.Number != revision || _revision.ManifestSha256 != files.Reference("archive.json").Sha256 ||
            _revision.MeasurementSegments.Length != revision)
            throw new InvalidDataException($"Revision {revision} does not match the run manifest.");
        using var plan = files.OpenVerified(_revision.Plan);
        Plan = JsonSerializer.Deserialize<SweepRoundPlan>(plan, SweepArchiveFiles.Options)
            ?? throw new InvalidDataException("Empty round plan.");
        if (Plan.Revision != revision || Plan.RunId != Manifest.Run.RunId || Plan.GraphSha256 != Manifest.Graph.Sha256)
            throw new InvalidDataException("Round plan does not match the published revision.");
        Measurements = Segments.SelectMany(files.Records<ArchiveMeasurement>).ToImmutableArray();
        var ids = new HashSet<string>(StringComparer.Ordinal);
        foreach (var row in Measurements)
        {
            if (row.RunId != Manifest.Run.RunId || row.BatchId != row.Task.Id || !ids.Add(row.BatchId))
                throw new InvalidDataException($"Invalid or duplicate measurement {row.BatchId}.");
            files.Resolve(row.Checkpoint.Path);
        }
    }

    internal static int Latest(SweepArchiveFiles files) =>
        Directory.EnumerateFiles(files.Resolve("revisions"), "*.json")
            .Select(path => int.Parse(Path.GetFileNameWithoutExtension(path), CultureInfo.InvariantCulture)).DefaultIfEmpty(0).Max();

    /// <summary>Scalar requests use the compact index. New cut definitions use the exact graph and sweep-role checkpoints.</summary>
    public SweepAnalysisResult Analyze(SweepAnalysisConfig config) => Analyze(config, Measurements);

    private SweepAnalysisResult Analyze(SweepAnalysisConfig config, IEnumerable<ArchiveMeasurement> measurements)
    {
        ArgumentNullException.ThrowIfNull(config);
        var groups = SweepGroups(measurements);
        if (groups.Length == 0) throw new InvalidOperationException("This revision has no measured sweep batches.");
        if (config.Partitions.Count != 0)
        {
            var sweep = new MeasuredSweep(groups.Select(group => group.Select(ReadCheckpoint)));
            return sweep.Analyze(config, _files.Graph(Manifest));
        }
        var levels = groups.Select(group =>
        {
            var replicas = group.Select(m => new ReplicaMeasurement(m.Task.Replica, m.Task.Budget.Cycles)).ToImmutableArray();
            var inputs = new TemperatureMeasurements(group.Key, replicas.Sum(r => (long)r.Draws), replicas);
            return (inputs, group.Aggregate(default(SweepScalarSums), (s, m) => s + m.Sums));
        });
        return new MeasuredSweep(Manifest.SiteCount, Manifest.Run.Q, levels).Analyze(config);
    }

    private SweepAnalysisConfig ResolveCuts(SweepAnalysisConfig request)
    {
        ArgumentNullException.ThrowIfNull(request);
        var definitions = request.Partitions;
        if (request.Analysis.ClusterSizes is { } sizes && !definitions.ContainsKey(sizes.Partition) &&
            Plan?.Cuts.TryGetValue(sizes.Partition, out var saved) == true)
            definitions = definitions.Add(sizes.Partition, saved);
        var config = request with { Partitions = definitions };
        config.Validate();
        return config;
    }

    /// <summary>Reuse published cuts by name and definition. Changed definitions use verified checkpoints.</summary>
    public SweepAnalysisResult AnalyzeWithSavedCuts(SweepAnalysisConfig request)
    {
        var config = ResolveCuts(request);
        var definitions = config.Partitions;
        var reuse = definitions.Where(pair => Plan?.Cuts.TryGetValue(pair.Key, out var spec) == true && pair.Value == spec)
            .Select(pair => pair.Key).ToHashSet(StringComparer.Ordinal);
        if (reuse.Count == 0) return Analyze(config);
        var result = Analyze(config with { Partitions = definitions.RemoveRange(reuse),
            Analysis = config.Analysis with { ClusterSizes = null } });
        var assignments = result.Partitions.ToBuilder();
        foreach (var group in ReadPartitions().Where(c => reuse.Contains(c.Name)).GroupBy(c => c.Name))
            assignments.Add(group.Key, group.OrderBy(c => c.Temperature)
                .Select(c => Clustering.Primitives.Assignment.FromLabels(c.Labels!)).ToImmutableArray());
        result = result with { Config = config, Partitions = assignments.ToImmutable() };
        return config.Analysis.ClusterSizes is { } ranks ? result with { RankedSizes = result.RankSizes(ranks) } : result;
    }

    public MeasuredSweep ReadMeasuredSweep() =>
        new(SweepGroups(Measurements).Select(group => group.Select(ReadCheckpoint)));

    /// <summary>Recompute a single replica's series and requested cuts using only its own survey measurements.</summary>
    public SweepAnalysisResult AnalyzeReplica(int replica, SweepAnalysisConfig request)
    {
        return Analyze(ResolveCuts(request), Measurements.Where(m => m.Task.Replica == replica));
    }

    public IEnumerable<(ArchiveMeasurement Measurement, Accumulator Frame)> ReadSurveyFrames(int? replica = null)
    {
        foreach (var group in SweepGroups(Measurements.Where(m => !replica.HasValue || m.Task.Replica == replica)))
            foreach (var row in group) yield return (row, ReadCheckpoint(row));
    }

    /// <summary>Score retained survey states independently per temperature and replica in this revision.</summary>
    public IEnumerable<ArchiveMembershipReadout> ReplayMembership(DrawMembershipSpec spec, double? temperature = null, int? replica = null) =>
        MembershipRows(spec, temperature, replica, replay: true);

    /// <summary>Read the per-site counts accumulated during sampling, including runs with raw retention off.</summary>
    public IEnumerable<ArchiveMembershipReadout> ReadMembership(double? temperature = null, int? replica = null) =>
        MembershipRows(Manifest.Run.Retention.DrawMembership ?? throw new InvalidOperationException("Survey did not accumulate named membership."),
            temperature, replica, replay: false);

    private IEnumerable<ArchiveMembershipReadout> MembershipRows(DrawMembershipSpec spec, double? temperature, int? replica, bool replay)
    {
        spec.RequireDomain(ObservationDomain);
        var groups = SweepGroups(Measurements.Where(m =>
            (!temperature.HasValue || m.Task.Temperature == temperature) && (!replica.HasValue || m.Task.Replica == replica)));
        if (groups.Length == 0) throw new ArgumentException("No survey measurements match the requested temperature and replica.");
        var reducer = replay ? new DrawMembershipReducer(ReadGraph(), spec) : null;
        string revision = RevisionSha256;
        ImmutableArray<string> names = [.. spec.Reference.References.Select(r => r.Name)];
        foreach (var group in groups)
            foreach (var row in group)
            {
                var frame = ReadCheckpoint(row);
                yield return new(Manifest.Run.RunId, Revision, revision, Manifest.Graph.Sha256, row.BatchId,
                    row.Checkpoint.Sha256, row.Task.Temperature, row.Task.Replica, names, reducer?.Replay(frame) ?? frame.DrawMembership!);
            }
    }

    internal static IGrouping<double, ArchiveMeasurement>[] SweepGroups(IEnumerable<ArchiveMeasurement> measurements) =>
        measurements.Where(m => m.Task.Role == MeasurementRole.Sweep).OrderBy(m => m.Task.Replica)
            .GroupBy(m => m.Task.Temperature).OrderBy(g => g.Key).ToArray();

    /// <summary>Recover one sweep or equilibrium task from this revision, verifying its digest and indexed moments.</summary>
    public Accumulator ReadCheckpoint(string batchId) => ReadCheckpoint(
        Measurements.FirstOrDefault(m => m.BatchId == batchId) ??
        throw new KeyNotFoundException($"Revision {Revision} has no measurement '{batchId}'."));

    internal Accumulator ReadCheckpoint(ArchiveMeasurement row)
    {
        using var input = _files.OpenVerified(row.Checkpoint);
        var frame = AccumulatorSerializer.Instance.ReadFrom(input);
        CheckFrame(Manifest, row.Task, frame);
        if (SweepScalarSums.From(frame) != row.Sums)
            throw new InvalidDataException($"Indexed moments differ from checkpoint {row.BatchId}.");
        return frame;
    }

    internal static void CheckFrame(SweepArchiveManifest manifest, SweepBatch task, Accumulator f)
    {
        if (f.Temperature != task.Temperature || f.ReplicaIndex != task.Replica || f.DrawCount != task.Budget.Cycles ||
            f.Spins.Length != manifest.SiteCount || f.Q != manifest.Run.Q)
            throw new InvalidDataException($"Checkpoint identity differs from task {task.Id}.");
        var r = task.Role == MeasurementRole.Equilibrium ? task.Retention ?? manifest.Run.Retention : manifest.Run.Retention;
        r.DrawMembership?.RequireDomain(manifest.Run.Observations ?? new(manifest.Run.DatasetId, manifest.Run.NodeOrderId, manifest.SiteCount));
        DrawMembershipResult.Check(r.DrawMembership, f);
        static bool Missing(Array? array, long length) => array?.LongLength != length;
        long KeptLength(int interval) => (1L + (f.DrawCount - 1) / interval) * manifest.SiteCount;
        if (!double.IsFinite(f.RunningSumMag) || !double.IsFinite(f.RunningSumMagSq) ||
            !double.IsFinite(f.RunningSumEnergy) || !double.IsFinite(f.RunningSumEnergySq) ||
            !double.IsFinite(f.RunningSumSqClusterSizes) || !double.IsFinite(f.RunningSumSqClusterSizesExcl))
            throw new InvalidDataException($"Non-finite indexed moment in task {task.Id}.");
        if ((r.CoMembership && Missing(f.CoMembershipCount, manifest.EdgeSlots)) ||
            (r.Affinities && Missing(f.BondFormedCount, manifest.EdgeSlots)) ||
            (r.Alignments && Missing(f.SpinAgreementCount, manifest.EdgeSlots)) ||
            (r.ClusterSizeLandscape && Missing(f.SumClusterSizePerNode, manifest.SiteCount)) ||
            (r.OrderLandscape && Missing(f.SumInGiantClusterPerNode, manifest.SiteCount)) ||
            (r.ExactClusterSizeHistogram && Missing(f.ExactClusterSizeHistogram, manifest.SiteCount + 1L)) ||
            (r.BurnInTrace && (Missing(f.BurnInEnergyPerDraw, task.Budget.BurnIn) || Missing(f.BurnInMagPerDraw, task.Budget.BurnIn) ||
                Missing(f.BurnInSumSqClusterSizesPerDraw, task.Budget.BurnIn) || Missing(f.BurnInMaxClusterSizePerDraw, task.Budget.BurnIn))) ||
            (r.PartitionEvery > 0 && (f.PartitionEvery != r.PartitionEvery || Missing(f.KeptPartitions, KeptLength(r.PartitionEvery)))) ||
            (r.SpinsEvery > 0 && (f.SpinsEvery != r.SpinsEvery || Missing(f.KeptSpins, KeptLength(r.SpinsEvery)))))
            throw new InvalidDataException($"Checkpoint lacks retained statistics for task {task.Id}.");
    }

    /// <summary>Reads the committed cuts, resolving and checking any binary label vectors on demand.</summary>
    public IEnumerable<ArchivedCut> ReadPartitions()
    {
        if (_revision is null) yield break;
        var inputs = SweepGroups(Measurements).ToDictionary(g => g.Key, g => g.Select(m => m.BatchId).ToArray());
        var seen = new HashSet<(double, string)>();
        foreach (var cut in _files.Records<ArchivedCut>(_revision.Partitions))
        {
            if (!Plan!.Cuts.TryGetValue(cut.Name, out var spec) || spec != cut.Definition ||
                cut.GraphSha256 != Manifest.Graph.Sha256 || !inputs.TryGetValue(cut.Temperature, out var ids) ||
                !cut.Inputs.SequenceEqual(ids) || !seen.Add((cut.Temperature, cut.Name)) ||
                (cut.Labels is null) == (cut.LabelFile is null))
                throw new InvalidDataException($"Invalid partition record '{cut.Name}' at T={cut.Temperature:R}.");
            int[] labels;
            if (cut.LabelFile is { } file)
            {
                using var stream = _files.OpenVerified(file);
                if (stream.Length != (long)Manifest.SiteCount * sizeof(int)) throw new InvalidDataException("Invalid label vector length.");
                using var reader = new BinaryReader(stream);
                labels = new int[Manifest.SiteCount];
                for (int i = 0; i < labels.Length; i++) labels[i] = reader.ReadInt32();
            }
            else labels = cut.Labels!;
            if (labels.Length != Manifest.SiteCount || labels.Any(l => l < 0 || l >= labels.Length))
                throw new InvalidDataException("Invalid partition labels.");
            yield return cut with { Labels = labels };
        }
        if (seen.Count != (long)inputs.Count * Plan!.Cuts.Count)
            throw new InvalidDataException("Incomplete partition segment.");
    }
}
