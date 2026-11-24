using System;
using System.IO;
using System.Linq;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using UserRepl.Commands;
using Xunit;

namespace VizCore.Tests;

public sealed class BwdTemperatureProfileTests
{
    [Fact]
    public void PoolsDrawsBeforeVarianceAndThresholdAndKeepsTheRawCuts()
    {
        var graph = SwAccumulatorProbeTests.Triangle();
        var frame = SwAccumulatorProbeTests.Run(new("triangle", graph, 4, 1, AccumulationSpec.Currencies));
        var low = frame with { Temperature = 0.2, DrawCount = 1, RunningSumMag = 0,
            RunningSumMagSq = 0, CoMembershipCount = new int[graph.Targets.Length] };
        var high = low with { DrawCount = 3, RunningSumMag = 3, RunningSumMagSq = 3,
            CoMembershipCount = Enumerable.Repeat(3, graph.Targets.Length).ToArray() };
        var hot = low with { Temperature = 0.9 };
        var levels = BwdTemperatureProfile.Build(graph, [hot, high, low], theta: 0.7, peripheralCapture: false);

        // Pooled FK rate 3/4 -> G = 13/16. Equal-replica averaging would give G = 5/8.
        Assert.Equal(4L, levels[0].Draws);
        Assert.Equal(0.1875, levels[0].SusceptibilityDensity);
        Assert.Equal(new[] { 3 }, levels[0].RankedSizes);
        Assert.Equal(0.9, levels[1].Temperature);
        Assert.Equal(new[] { 1, 1, 1 }, levels[1].RankedSizes);
        Assert.Equal(3, levels[1].Partition.Labels.Distinct().Count());
        Assert.Equal(new[] { 3 }, BwdTemperatureProfile.Build(graph, [hot], peripheralCapture: true)[0].RankedSizes);
        Assert.Throws<InvalidOperationException>(() => BwdTemperatureProfile.Build(graph, [low with { CoMembershipCount = null }]));
    }

}
