using System;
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

    public void Validate()
    {
        ArgumentNullException.ThrowIfNull(Analysis);
        ArgumentNullException.ThrowIfNull(Analysis.Series);
        ArgumentNullException.ThrowIfNull(Partitions);
        foreach (var (name, expression) in Analysis.Series)
        {
            ArgumentException.ThrowIfNullOrWhiteSpace(name);
            _ = new SweepFormula(expression);
        }
        foreach (var (name, cut) in Partitions)
        {
            ArgumentNullException.ThrowIfNull(cut);
            cut.ResolvePeripheralCapture(name);
        }
        if (Analysis.ClusterSizes is { } sizes && (sizes.Take <= 0 || sizes.RankOrder != "descending" ||
            !Partitions.ContainsKey(sizes.Partition)))
            throw new ArgumentException("Cluster sizes require a named partition, descending order and a positive rank count.");
    }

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

    internal bool ResolvePeripheralCapture(string name)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(name);
        if (At != "each_measured_temperature" || Replicas != "pool_measured_draws" ||
            EdgeStatistic != "spin_agreement_from_fk_connectivity" || Threshold is null ||
            !(Threshold.GreaterThan >= 0 && Threshold.GreaterThan <= 1))
            throw new ArgumentException($"Invalid temperature cut '{name}'. Check its measurement, edge statistic and threshold.");
        return Periphery switch
        {
            "none" => false,
            "link_to_strongest_neighbor" => true,
            _ => throw new ArgumentException($"Unknown periphery '{Periphery}' in partition '{name}'.")
        };
    }
}

public sealed record CorrelationThreshold(double GreaterThan = 0.5);
public sealed record ClusterSizeSpec(string Partition, int Take, string RankOrder = "descending");
