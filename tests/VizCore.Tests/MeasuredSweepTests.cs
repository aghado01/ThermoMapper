using System;
using System.Linq;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Xunit;

namespace VizCore.Tests;

public sealed class MeasuredSweepTests
{
    private const string Readouts = """
        { "analysis": { "series": {
          "variance": "chi_m * T / N", "per_site": "chi_m / N", "heat": "C_v / N", "fk": "chi_fk"
        } } }
        """;

    private static (Accumulator Low, Accumulator High) Replicas()
    {
        var graph = SwAccumulatorProbeTests.Triangle();
        var frame = SwAccumulatorProbeTests.Run(new("triangle", graph, 4, 1, AccumulationSpec.Currencies));
        var low = frame with { Temperature = 0.5, ReplicaIndex = 0, DrawCount = 1, RunningSumMag = 0,
            RunningSumMagSq = 0, RunningSumEnergy = 1, RunningSumEnergySq = 1, RunningSumSqClusterSizes = 3,
            CoMembershipCount = new int[graph.Targets.Length] };
        var high = low with { ReplicaIndex = 2, DrawCount = 3, RunningSumMag = 3, RunningSumMagSq = 3,
            RunningSumEnergy = -3, RunningSumEnergySq = 3, RunningSumSqClusterSizes = 27,
            CoMembershipCount = Enumerable.Repeat(3, graph.Targets.Length).ToArray() };
        return (low, high);
    }

    [Fact]
    public void ScalarOnlyPoolsUnequalReplicasAndPreservesInputsAndDefinitions()
    {
        var (low, high) = Replicas();
        var sweep = MeasuredSweep.FromFrames([high, low with { CoMembershipCount = null }]);
        var config = SweepAnalysisConfig.Parse(Readouts);
        var result = sweep.Analyze(config);
        Assert.Equal([new ReplicaMeasurement(0, 1), new ReplicaMeasurement(2, 3)], result.Inputs.Single().Replicas.ToArray());
        Assert.Equal(4L, result.Inputs[0].Draws);
        Assert.Equal(3, result.SiteCount);
        Assert.Empty(result.Partitions);
        Assert.Equal(0.1875, result.Series["variance"].Values.Single());
        Assert.Equal("Var(m)", result.Series["variance"].Definition);
        Assert.Equal(0.375, result.Series["per_site"].Values.Single());
        Assert.Equal(1.0, result.Series["heat"].Values.Single());
        Assert.Equal(2.5, result.Series["fk"].Values.Single());
        var error = Assert.Throws<InvalidOperationException>(() => sweep.Analyze(config with
            { Partitions = config.Partitions.Add("cores", new()) }, SwAccumulatorProbeTests.Triangle()));
        Assert.Contains("replica 0", error.Message);
        Assert.Throws<ArgumentException>(() => MeasuredSweep.FromFrames([low, low]));
    }

    [Fact]
    public void NamedCutsRespectStrictEqualityCaptureAndIndependentRanking()
    {
        var (low, high) = Replicas();
        var sweep = MeasuredSweep.FromFrames([high, low, low with { Temperature = 0.25 }]);
        var config = SweepAnalysisConfig.Parse("""
            {
              "partitions": {
                "equal": { "threshold": { "greater_than": 0.8125 } },
                "below": { "threshold": { "greater_than": 0.8124 } },
                "capture": { "threshold": { "greater_than": 0.8125 }, "periphery": "link_to_strongest_neighbor" }
              },
              "analysis": { "cluster_sizes": { "partition": "equal", "take": 2 } }
            }
            """);
        var result = sweep.Analyze(config, SwAccumulatorProbeTests.Triangle());
        Assert.Empty(result.Series);
        Assert.Equal(new[] { 0.25, 0.5 }, result.Inputs.Select(i => i.Temperature));
        Assert.Equal(3, result.Partitions["equal"][1].Count);
        Assert.Equal(1, result.Partitions["below"][1].Count);
        Assert.Equal(1, result.Partitions["capture"][1].Count);
        Assert.Equal(new[] { 1, 1 }, result.RankedSizes[1].ToArray());
        Assert.Equal(new[] { 1, 1, 1 }, result.RankSizes(new("equal", 5))[1].ToArray());
        Assert.Equal(new[] { 3 }, result.RankSizes(new("capture", 5))[1].ToArray());
        var additional = sweep.EvaluateSeries(SweepAnalysisConfig.Parse(Readouts).Analysis.Series);
        Assert.Equal(0.1875, additional["variance"].Values[1]);
        Assert.Equal(sweep.Inputs, result.Inputs);
    }

    [Fact]
    public void CancelledScalesPreserveTheVarianceAtTinyPositiveTemperatures()
    {
        var (a, b) = Replicas();
        var sweep = MeasuredSweep.FromFrames([a with { Temperature = double.Epsilon }, b with { Temperature = double.Epsilon }]);
        var config = SweepAnalysisConfig.Parse("""{ "analysis": { "series": { "v": "T/N*chi_m" } } }""");
        Assert.Equal(0.1875, sweep.Analyze(config).Series["v"].Values.Single());
    }

    [Theory]
    [InlineData("chi_m /")]
    [InlineData("chi_m ** T")]
    [InlineData("chi / N")]
    [InlineData("chi_m + T")]
    public void RejectsAmbiguousOrMalformedExpressions(string expression)
    {
        var (a, _) = Replicas();
        var config = new SweepAnalysisConfig();
        var request = config with { Analysis = config.Analysis with { Series = config.Analysis.Series.Add("v", expression) } };
        Assert.Throws<FormatException>(() => MeasuredSweep.FromFrames([a]).Analyze(request));
    }
}
