using System;
using System.IO;
using System.Text.Json;
using Clustering.Graphical.SPC.Runtime.Execution;
using Graphs;
using Graphs.Coupling;
using Graphs.Distance;
using UserRepl.Commands;
using Xunit;

namespace VizCore.Tests;

/// <summary>
/// The REPL's side of the compiler revision: the BWD presets keep their kernel by declaring the gauge
/// and the post-repair bandwidth, the new flags reach the projection, and the projection survives the
/// manifest's JSON.
/// </summary>
public sealed class GraphCompilerConfigWiringTests
{
    private static string PresetPath(string name)
    {
        for (DirectoryInfo? dir = new(AppContext.BaseDirectory); dir is not null; dir = dir.Parent)
        {
            string candidate = Path.Combine(dir.FullName, "presets", "spc", name + ".json");
            if (File.Exists(candidate)) return candidate;
        }
        throw new FileNotFoundException($"presets/spc/{name}.json not found above the test binary.");
    }

    [Theory]
    [InlineData("bwd1995-toy", true, 1e-10)]
    [InlineData("bwd1996-iris", false, 0.0)]
    [InlineData("bwd1997-iris-profile", false, 0.0)]
    [InlineData("domany1999-iris", false, 0.0)]
    public void BwdPresetsResolveTheirGraphSettings(string name, bool repair, double floor)
    {
        var options = new SpcCommand.Options();
        SpcPreset.Load(PresetPath(name)).ApplyTo(options);

        var projection = (CouplingProjection)GraphRun.BuildGraphConfig(options).Projection;

        Assert.IsType<Gaussian>(projection.Kernel);
        Assert.Equal(BandwidthStrategy.MeanEdgeDistance, projection.BandwidthOverride);
        Assert.Equal(GaugeKind.InverseMeanDegree, projection.Gauge);
        Assert.Equal(ScaleEdgeSet.AfterRepair, projection.ScaleEdges);
        Assert.False(projection.LmpRescale);
        Assert.Equal(repair, options.EnsureConnected);
        Assert.Equal(floor, projection.CouplingFloor);
    }

    [Theory]
    [InlineData("bwd1995-toy", "chi_fk_reduced", false)]
    [InlineData("bwd1996-iris", "chi_fk_reduced", false)]
    [InlineData("domany1999-iris", "chi_fk_reduced", true)]
    [InlineData("bwd1997-iris-profile", "chi_m * T / N", true)]
    public void PresetsResolveTheirDetectorAndChosenCut(string name, string expression, bool capture)
    {
        var options = new SpcCommand.Options();
        SpcPreset.Load(PresetPath(name)).ApplyTo(options);
        Assert.Equal(expression, options.ResolveAnalyzerInput().Expression);
        Assert.Equal(capture, options.PeripheralCapture);
        options.AnalysisRequest?.Validate();
    }

    [Fact]
    public void TheNewFlags_ReachTheProjection()
    {
        string[] args =
        {
            "--gauge", "none", "--scale-edges", "before-repair", "--scale-rank", "3",
            "--ensure-connected", "--k", "7", "--filter", "or_rule", "--bandwidth-strategy", "metric",
            "--coupling-floor", "1e-12", "--lmp-rank", "inclusive",
        };
        var options = new SpcCommand.Options();
        for (int i = 0; i < args.Length; i++) Assert.True(GraphRun.TryParse(options, args, ref i));

        var config = GraphRun.BuildGraphConfig(options);
        var projection = (CouplingProjection)config.Projection;

        Assert.Equal(RepairKind.MstMin, config.Repair.Kind);
        Assert.Equal(7, config.Topology.K);
        Assert.Equal(FilterKind.OrRule, config.Filter.Kind);
        Assert.Null(projection.BandwidthOverride);
        Assert.Equal(GaugeKind.None, projection.Gauge);
        Assert.Equal(ScaleEdgeSet.BeforeRepair, projection.ScaleEdges);
        Assert.Equal(3, projection.ScaleRank);
        Assert.Equal(1e-12, projection.CouplingFloor);
        Assert.Equal(LmpRankRule.Inclusive, projection.LmpRank);
    }

    [Fact]
    public void SpcCommandAndFeatureSessionShareTheMutualFiveNeighborGaussianDefaults()
    {
        var config = GraphRun.BuildGraphConfig(new SpcCommand.Options());
        Assert.Equal(SpcGraphBuilder.DefaultConfig, config);
        Assert.Equal(TopologyKind.Knn, config.Topology.Kind);
        Assert.Equal(5, config.Topology.K);
        Assert.Equal(FilterKind.MutualKnn, config.Filter.Kind);
        Assert.Equal(RepairKind.NoRepair, config.Repair.Kind);
        var projection = (CouplingProjection)config.Projection;
        Assert.Equal(0.0, Assert.IsType<Gaussian>(projection.Kernel).Bandwidth);
        Assert.Equal(BandwidthStrategy.MeanEdgeDistance, projection.BandwidthOverride);
        Assert.Equal(GaugeKind.InverseMeanDegree, projection.Gauge);
        Assert.Equal(ScaleEdgeSet.AfterRepair, projection.ScaleEdges);
        Assert.Null(projection.ScaleRank);
        Assert.Equal(0.0, projection.CouplingFloor);
        Assert.False(projection.LmpRescale);
        Assert.Equal(LmpRankRule.Strict, projection.LmpRank);
    }

    [Fact]
    public void TheProjectionAndTheAutoThresholds_RoundTripThroughTheManifestJson()
    {
        var config = new GraphCompilerConfig
        {
            Topology = new TopologyConfig { Kind = TopologyKind.Knn, K = 7 },
            Projection = new CouplingProjection
            {
                Kernel = new Cauchy(0.25),
                LmpRescale = null,
                BandwidthOverride = BandwidthStrategy.MeanEdgeDistance,
                Gauge = GaugeKind.InverseMeanDegree,
                ScaleEdges = ScaleEdgeSet.AfterRepair,
                ScaleRank = 4,
                CouplingFloor = 1e-12,
                LmpRank = LmpRankRule.Inclusive,
            },
            Auto = new AutoThresholds { FilterSkewness = 2.5, RepairCoverage = 0.9, NearZeroCoupling = 1e-9, LmpNearZeroRatio = 0.1 },
        };

        string json = JsonSerializer.Serialize(config, GraphConstructionManifest.JsonOptions);
        GraphCompilerConfig read = JsonSerializer.Deserialize<GraphCompilerConfig>(json, GraphConstructionManifest.JsonOptions)!;

        Assert.Equal(config.Auto, read.Auto);
        Assert.Equal(config.Projection, read.Projection);
    }
}
