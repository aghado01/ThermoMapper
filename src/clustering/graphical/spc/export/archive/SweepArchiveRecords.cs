using System;
using System.Collections.Immutable;
using System.Text.Json.Serialization;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Scheduling;

namespace Clustering.Graphical.SPC.Export;

public sealed record SweepArchiveSpec(string RunId, string DatasetId, string NodeOrderId, int Q,
    AccumulationSpec Retention, int? InlineLabelLimit = null, SurveyGridDefinition? Grid = null,
    SurveySamplingSpec? Sampling = null, Graphs.Primitives.VertexDomain? Observations = null,
    Graphs.EdgeWeightKind? WeightKind = null, CheckpointEncoding? CheckpointEncoding = null);

public sealed record SurveySamplingSpec(RunBudget Budget, int? BaseSeed);
public sealed record SurveyRoundSource(string BaseRevisionSha256,
    TemperatureWindow PlanningWindow, SurveyGridRequest Request, SurveySamplingSpec Sampling);

[JsonConverter(typeof(JsonStringEnumConverter<MeasurementRole>))]
public enum MeasurementRole { Sweep, Equilibrium }

/// <summary>One independently acquired task. Seed is the resolved sampler seed, or null for unknown provenance.</summary>
public sealed record SweepBatch(double Temperature, int Replica, MeasurementRole Role, int? Seed, RunBudget Budget,
    AccumulationSpec? Retention = null)
{
    [JsonIgnore]
    public string Id => FormattableString.Invariant($"{Role}-{BitConverter.DoubleToInt64Bits(Temperature):X16}-{Replica}");
}

public sealed record ArchiveFile(string Path, string Sha256);
public sealed record SweepArchiveManifest(int Version, SweepArchiveSpec Run, int SiteCount, int EdgeSlots, ArchiveFile Graph);
public sealed record SweepRoundPlan(int Revision, string RunId, string GraphSha256, ImmutableArray<SweepBatch> Tasks,
    ImmutableDictionary<string, TemperatureCutSpec> Cuts, SurveyRoundSource? Refinement = null, SurveyGridDefinition? Grid = null);
public sealed record ArchiveMeasurement(string RunId, string BatchId, SweepBatch Task, SweepScalarSums Sums, ArchiveFile Checkpoint);
public sealed record ArchiveMembershipReadout(string RunId, int Revision, string RevisionSha256, string GraphSha256,
    string BatchId, string CheckpointSha256, double Temperature, int Replica, ImmutableArray<string> Names, DrawMembershipResult Result);
public sealed record ArchivedCut(string Name, TemperatureCutSpec Definition, double Temperature, string GraphSha256,
    ImmutableArray<string> Inputs, int[]? Labels, ArchiveFile? LabelFile);
internal sealed record ArchiveRevision(int Number, string ManifestSha256, ArchiveFile Plan,
    ImmutableArray<ArchiveFile> MeasurementSegments, ArchiveFile Partitions);

[JsonSerializable(typeof(SweepArchiveManifest))]
[JsonSerializable(typeof(SweepRoundPlan))]
[JsonSerializable(typeof(ArchiveRevision))]
[JsonSerializable(typeof(ArchiveMeasurement))]
[JsonSerializable(typeof(ArchivedCut))]
internal sealed partial class SweepArchiveJson : JsonSerializerContext { }
