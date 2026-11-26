using System;
using System.Linq;
using System.Numerics;
using System.Text.Json;
using Graphs;
using Graphs.Coupling;
using Graphs.Primitives;
using Graphs.Spectral;
using Xunit;

namespace VizCore.Tests;

public class MagneticHeatTests
{
    [Theory]
    [InlineData(.1, 0)]
    [InlineData(1.5, .63)]
    [InlineData(5, 1.0471975511965976)]
    public void TriangleAgreesWithExactFourierHeat(double time, double phase)
    {
        var triangle = CsrGraph.FromEdges([new(0, 1, 1), new(1, 2, 1), new(0, 2, 1)], 3);
        double Phase(int i, int j) => j - i == 1 ? phase : -phase;
        var graph = MagneticHeat.Affinities(triangle, time, Phase);
        double[] modes = Enumerable.Range(0, 3).Select(k =>
            Math.Exp(-time * (1 - Math.Cos(phase + k * 2 * Math.PI / 3)))).ToArray();
        Complex off = Complex.Zero;
        for (int k = 0; k < 3; k++) off += Complex.FromPolarCoordinates(modes[k], k * 2 * Math.PI / 3);
        double expected = off.Magnitude / modes.Sum();
        foreach (var weight in graph.Weights) Assert.Equal(expected, weight, 9);
    }

    [Fact]
    public void GaugeAndTreeControlsPreserveMagnitudesAndStructuralZeros()
    {
        var tree = CsrGraph.FromEdges([new(0, 1, .4), new(1, 2, 1.3), new(0, 2, 0)], 4);
        var gauged = MagneticHeat.Affinities(tree, .8, (i, j) => Math.Sin(i + j));
        var flat = MagneticHeat.Affinities(tree, .8, (i, j) => 0);
        Assert.Equal(flat.RowPointers, gauged.RowPointers);
        for (int i = 0; i < flat.Weights.Length; i++) Assert.Equal(flat.Weights[i], gauged.Weights[i], 12);
        Assert.Equal(2, flat.Weights.Count(w => w == 0));

        var cycle = CsrGraph.FromEdges([new(0, 1, .7), new(0, 2, .2), new(1, 2, 1.3)], 3);
        double Phase(int i, int j) => i + .25 * j;
        var a = MagneticHeat.Affinities(cycle, 1, Phase);
        var b = MagneticHeat.Affinities(cycle, 1, (i, j) => Phase(i, j) + Math.Sin(j) - Math.Sin(i));
        for (int i = 0; i < a.Weights.Length; i++) Assert.Equal(a.Weights[i], b.Weights[i], 12);
    }

    [Fact]
    public void DegreeNormalizationRecoversUnderflowedLogConductance()
    {
        var pair = CsrGraph.FromEdges([new(0, 1, 0, -1200)], 2);
        var heat = MagneticHeat.Affinities(pair, .75, (_, _) => .31);
        Assert.Equal(Math.Tanh(.75), heat.Weights[0], 10);
        Assert.Equal(Math.Log(heat.Weights[0]), heat.LogWeights![0]);
        Assert.Throws<ArgumentOutOfRangeException>(() => MagneticHeat.Affinities(pair, 0, (_, _) => 0));
    }

    [Fact]
    public void CompilerSerializesFieldAndAppliesGaugeAfterHeat()
    {
        double[][] points = [[0, 0], [1, 0], [.5, .8]];
        var config = new GraphCompilerConfig {
            Topology = new() { Kind = TopologyKind.Knn, K = 2 },
            Projection = new CouplingProjection { Kernel = new Gaussian(1), LmpRescale = false,
                Gauge = GaugeKind.None, MagneticDiffusion = new(1.5, 6) }
        };
        var projection = (CouplingProjection)config.Projection;
        GraphBuildResult Build(GraphCompilerConfig c) => GraphCompiler.Build(c, 3, GraphMetric.FromFeatures(points));
        var baseGraph = Build(config with { Projection = projection with { MagneticDiffusion = null } }).Graph;
        var expected = MagneticHeat.Affinities(baseGraph, 1.5, (i, j) =>
            3 * (points[i][0] * points[j][1] - points[i][1] * points[j][0]));
        var gauged = config with { Projection = projection with { Gauge = GaugeKind.InverseMeanDegree } };
        var result = Build(JsonSerializer.Deserialize<GraphCompilerConfig>(JsonSerializer.Serialize(gauged))!);
        Assert.Equal(projection.MagneticDiffusion, result.Resolved!.Coupling!.MagneticDiffusion);
        Assert.False(result.Resolved.Coupling.HasBwdUnits);
        for (int i = 0; i < expected.Weights.Length; i++)
            Assert.Equal(.5 * expected.Weights[i], result.Graph.Weights[i], 12);
        Assert.Throws<ArgumentException>(() => Build(config with { Projection = projection with { MagneticDiffusion = new(1, 6, 0, 2) } }));

        var observed = config with { Projection = projection with { MagneticDiffusion = new(1.5) { ObservedFieldId = "measurement-1" } } };
        Assert.Throws<ArgumentException>(() => Build(observed));
        MagneticPhaseField field = new("measurement-1", (i, j) => 3 * (points[i][0] * points[j][1] - points[i][1] * points[j][0]));
        var measured = new GraphSession(3, GraphMetric.FromFeatures(points)).Build(observed, magneticField: field);
        Assert.Equal(expected.Weights, measured.Graph.Weights);
    }
}
