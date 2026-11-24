using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Linq;
using Clustering.Dendrograms;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Primitives;
using Graphs.Models.Potts.Observables;
using Graphs.Primitives;

namespace Clustering.Graphical.SPC.Profiling;

public sealed record ReplicaMeasurement(int ReplicaIndex, int Draws);
public sealed record TemperatureMeasurements(double Temperature, long Draws, ImmutableArray<ReplicaMeasurement> Replicas);
public sealed record ThermalSeries(string Expression, string Definition, ImmutableArray<double> Values);

/// <summary>All series and cut vectors share the ordered temperature axis and replica references in Inputs.</summary>
public sealed record SweepAnalysisResult(
    SweepAnalysisConfig Config, int SiteCount, int Q, ImmutableArray<TemperatureMeasurements> Inputs,
    ImmutableDictionary<string, ThermalSeries> Series,
    ImmutableDictionary<string, ImmutableArray<Assignment>> Partitions,
    ImmutableArray<ImmutableArray<int>> RankedSizes)
{
    /// <summary>Rank the full cut at each temperature. Missing ranks produce shorter vectors.</summary>
    public ImmutableArray<ImmutableArray<int>> RankSizes(ClusterSizeSpec spec) => RankSizes(Partitions, spec);

    internal static ImmutableArray<ImmutableArray<int>> RankSizes(
        ImmutableDictionary<string, ImmutableArray<Assignment>> partitions, ClusterSizeSpec spec)
    {
        ArgumentNullException.ThrowIfNull(spec);
        if (spec.Take <= 0 || spec.RankOrder != "descending")
            throw new ArgumentException("Cluster sizes require a positive take and descending rank order.", nameof(spec));
        if (string.IsNullOrWhiteSpace(spec.Partition) || !partitions.TryGetValue(spec.Partition, out var cuts))
            throw new ArgumentException($"Unknown partition '{spec.Partition}'.", nameof(spec));
        return cuts.Select(cut =>
        {
            int[] counts = new int[cut.Count];
            foreach (int label in cut.Labels) counts[label]++;
            return counts.OrderDescending().Take(spec.Take).ToImmutableArray();
        }).ToImmutableArray();
    }
}

/// <summary>Sufficient statistics pooled once per measured temperature, reusable for scalar readouts and raw cuts.</summary>
public sealed class MeasuredSweep
{
    private sealed record Level(TemperatureMeasurements Inputs, SweepMoments Moments, double[]? Correlations,
        int? MissingEdgeReplica);
    private readonly SortedDictionary<double, Level> _levels = new();
    public int SiteCount { get; }
    public int Q { get; }
    public ImmutableArray<TemperatureMeasurements> Inputs { get; }

    /// <summary>Accepts sweep-role frames in any order from one run on one graph.</summary>
    public static MeasuredSweep FromFrames(IEnumerable<Accumulator> frames) =>
        new(frames.GroupBy(f => f.Temperature));

    /// <summary>Consumes one group per temperature. A disk reader can release the replica arrays after each group.</summary>
    public MeasuredSweep(IEnumerable<IEnumerable<Accumulator>> temperatureGroups)
    {
        ArgumentNullException.ThrowIfNull(temperatureGroups);
        foreach (var group in temperatureGroups)
        {
            var replicas = group.OrderBy(f => f.ReplicaIndex).ToArray();
            if (replicas.Length == 0) throw new ArgumentException("Empty temperature group.", nameof(temperatureGroups));
            var first = replicas[0];
            double t = first.Temperature;
            if (_levels.Count == 0)
            {
                SiteCount = first.Spins.Length;
                Q = first.Q;
            }
            if (!double.IsFinite(t) || t <= 0 || SiteCount <= 0 || Q < 2 || _levels.ContainsKey(t))
                throw new ArgumentException($"Invalid or duplicate temperature group at T={t:R}.");
            for (int i = 0; i < replicas.Length; i++)
            {
                var f = replicas[i];
                if (f.Temperature != t || f.Spins.Length != SiteCount || f.Q != Q || f.DrawCount <= 0 ||
                    f.ReplicaIndex < 0 || (i > 0 && f.ReplicaIndex == replicas[i - 1].ReplicaIndex))
                    throw new ArgumentException($"Invalid or repeated sweep measurement at T={t:R}, replica {f.ReplicaIndex}.");
            }
            long draws = replicas.Sum(f => (long)f.DrawCount);
            var inputs = new TemperatureMeasurements(t, draws,
                replicas.Select(f => new ReplicaMeasurement(f.ReplicaIndex, f.DrawCount)).ToImmutableArray());
            var moments = new SweepMoments(
                Magnetization.Reduce(replicas.Sum(f => f.RunningSumMag), replicas.Sum(f => f.RunningSumMagSq), draws).Variance,
                SpecificHeat.EnergyVariance(replicas.Sum(f => f.RunningSumEnergy), replicas.Sum(f => f.RunningSumEnergySq), draws),
                Susceptibility.Reduce(replicas.Sum(f => f.RunningSumSqClusterSizes), draws, SiteCount));
            var missing = replicas.FirstOrDefault(f => f.CoMembershipCount is null);
            var correlations = missing is null ? SweepEdgeCurves.PoolAtTemperature(replicas, t, Q) : null;
            _levels.Add(t, new Level(inputs, moments, correlations, missing?.ReplicaIndex));
        }
        if (_levels.Count == 0) throw new ArgumentException("Expected measured sweep frames.", nameof(temperatureGroups));
        Inputs = _levels.Values.Select(level => level.Inputs).ToImmutableArray();
    }

    /// <summary>Evaluate new readouts on the same Inputs axis while reusing existing partitions.</summary>
    public ImmutableDictionary<string, ThermalSeries> EvaluateSeries(IReadOnlyDictionary<string, string> expressions)
    {
        ArgumentNullException.ThrowIfNull(expressions);
        var series = ImmutableDictionary.CreateBuilder<string, ThermalSeries>();
        foreach (var (name, expression) in expressions)
        {
            ArgumentException.ThrowIfNullOrWhiteSpace(name);
            var formula = new SweepFormula(expression);
            var values = _levels.Values.Select(level => formula.Evaluate(level.Moments, level.Inputs.Temperature, SiteCount));
            series.Add(name, new ThermalSeries(expression, formula.Definition, values.ToImmutableArray()));
        }
        return series.ToImmutable();
    }

    public SweepAnalysisResult Analyze(SweepAnalysisConfig config, CsrGraph? graph = null)
    {
        ArgumentNullException.ThrowIfNull(config);
        ArgumentNullException.ThrowIfNull(config.Analysis);
        ArgumentNullException.ThrowIfNull(config.Partitions);
        var series = EvaluateSeries(config.Analysis.Series);
        var cuts = ImmutableDictionary.CreateBuilder<string, ImmutableArray<Assignment>>();
        foreach (var (name, spec) in config.Partitions)
        {
            ArgumentException.ThrowIfNullOrWhiteSpace(name);
            if (spec is null || spec.At != "each_measured_temperature" || spec.Replicas != "pool_measured_draws" ||
                spec.EdgeStatistic != "spin_agreement_from_fk_connectivity" || spec.Threshold is null ||
                !(spec.Threshold.GreaterThan >= 0 && spec.Threshold.GreaterThan <= 1))
                throw new ArgumentException($"Invalid temperature cut '{name}'. Check its measurement, edge statistic and threshold.");
            bool capture = spec.Periphery switch
            {
                "none" => false,
                "link_to_strongest_neighbor" => true,
                _ => throw new ArgumentException($"Unknown periphery '{spec.Periphery}' in partition '{name}'.")
            };
            if (graph is not { } csr || csr.NodeCount != SiteCount)
                throw new ArgumentException($"Partition '{name}' requires the original graph of {SiteCount} sites.", nameof(graph));
            cuts.Add(name, _levels.Values.Select(level =>
            {
                var edges = level.Correlations ?? throw new InvalidOperationException(
                    $"Partition '{name}' requires edge co-membership counts at T={level.Inputs.Temperature:R}, replica {level.MissingEdgeReplica}.");
                if (edges.Length != csr.Targets.Length)
                    throw new ArgumentException($"Partition '{name}' requires matching CSR slots at T={level.Inputs.Temperature:R}.");
                return AffinityThreshold.Connect(csr, edges, spec.Threshold.GreaterThan, capture);
            }).ToImmutableArray());
        }

        var partitions = cuts.ToImmutable();
        var sizes = config.Analysis.ClusterSizes is { } ranks ? SweepAnalysisResult.RankSizes(partitions, ranks) : [];
        return new(config, SiteCount, Q, Inputs, series, partitions, sizes);
    }
}
