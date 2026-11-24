using System.Collections.Immutable;
using System.Text.Json;
using System.Text.Json.Serialization;

namespace Clustering.Graphical.SPC.Profiling;

/// <summary>The partition and analysis blocks of a post-run request.</summary>
public sealed record SweepAnalysisConfig
{
    public ImmutableDictionary<string, TemperatureCutSpec> Partitions { get; init; } =
        ImmutableDictionary<string, TemperatureCutSpec>.Empty;
    public SweepReadoutSpec Analysis { get; init; } = new();

    private static readonly JsonSerializerOptions Options = new()
    {
        PropertyNamingPolicy = JsonNamingPolicy.SnakeCaseLower,
        UnmappedMemberHandling = JsonUnmappedMemberHandling.Disallow
    };

    public static SweepAnalysisConfig Parse(string json) =>
        JsonSerializer.Deserialize<SweepAnalysisConfig>(json, Options) ?? throw new JsonException("Expected a sweep analysis object.");
}

public sealed record SweepReadoutSpec
{
    public ImmutableDictionary<string, string> Series { get; init; } = ImmutableDictionary<string, string>.Empty;
    public ClusterSizeSpec? ClusterSizes { get; init; }
}

public sealed record TemperatureCutSpec
{
    public string At { get; init; } = "each_measured_temperature";
    public string Replicas { get; init; } = "pool_measured_draws";
    public string EdgeStatistic { get; init; } = "spin_agreement_from_fk_connectivity";
    public CorrelationThreshold Threshold { get; init; } = new();
    public string Periphery { get; init; } = "none";
}

public sealed record CorrelationThreshold(double GreaterThan = 0.5);
public sealed record ClusterSizeSpec(string Partition, int Take, string RankOrder = "descending");
