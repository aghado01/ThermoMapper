using System;
using System.Collections.Generic;
using System.Linq;
using System.Text.Json;
using Graphs;
using Graphs.Distance.Euclidean;
using Xunit;

namespace VizCore.Tests;

public class AnnularPathGraphTests
{
    private static GraphCompilerConfig Config(double inner, double outer, double step, double angle, LandmarkProposals? lm = null) => new()
    {
        Topology = new() { Kind = TopologyKind.EpsilonBall, Epsilon = outer },
        Filter = new() { Kind = FilterKind.OrRule, AngleConstrainedPaths = new(inner, step, angle, lm) },
        Projection = new UnweightedProjection()
    };

    private static HashSet<(int, int)> Edges(GraphBuildResult result)
    {
        var pairs = new HashSet<(int, int)>();
        var g = result.Graph;
        for (int i = 0; i < g.NodeCount; i++)
            for (int p = g.RowPointers[i]; p < g.RowPointers[i + 1]; p++)
            {
                Assert.Equal(1d, g.Weights[p]);
                pairs.Add((i, g.Targets[p]));
            }
        Assert.All(pairs, p => Assert.Contains((p.Item2, p.Item1), pairs));
        return pairs;
    }

    [Theory]
    [InlineData(17)]
    [InlineData(42)]
    [InlineData(73)]
    public void IndexedSearchAgreesWithExhaustiveDirectedTransitiveClosure(double degrees)
    {
        double[][] points = Enumerable.Range(0, 28).Select(i =>
            new[] { Math.Sin(i * .27), Math.Cos(i * .31), .4 * Math.Sin(i * 1.29) }).ToArray();
        var config = Config(.56, .97, .51, degrees);
        var metric = GraphMetric.FromFeatures(points);
        var result = GraphCompiler.Build(config, points.Length, metric);
        var expected = new HashSet<(int, int)>();
        long tested = 0;
        for (int i = 0; i < points.Length; i++)
            for (int j = 0; j < points.Length; j++)
            {
                double length = metric.Distance(i, j);
                if (length <= .56 || length >= .97) continue;
                tested++;
                var reached = new HashSet<int> { i };
                int previous;
                do
                {
                    previous = reached.Count;
                    foreach (int u in reached.ToArray())
                        for (int v = 0; v < points.Length; v++)
                        {
                            double step = metric.Distance(u, v);
                            if (step == 0 || step >= .51) continue;
                            double dot = Enumerable.Range(0, 3).Sum(d =>
                                (points[j][d] - points[i][d]) * (points[v][d] - points[u][d]));
                            double angle = Math.Acos(Math.Clamp(dot / (step * length), -1, 1));
                            if (angle < degrees * Math.PI / 180) reached.Add(v);
                        }
                } while (reached.Count != previous);
                if (reached.Contains(j)) expected.Add((i, j));
            }
        Assert.Equal(expected.Order(), Edges(result).Order());
        Assert.Equal(new AnnularEdgeCounts(tested / 2, expected.Count / 2), result.Resolved!.AnnularPaths);
        Assert.Equal(EdgeWeightKind.Unweighted, result.WeightKind);
    }

    [Fact]
    public void AnnulusAndStepAreOpenAndDuplicatePointsDoNotWitnessAPath()
    {
        double[][] points = [[0], [.5], [1], [1], [1.5], [2]];
        var metric = GraphMetric.FromFeatures(points);
        var edges = Edges(GraphCompiler.Build(Config(1, 2, .51, 15), points.Length, metric));
        Assert.Contains((0, 4), edges);
        Assert.DoesNotContain((0, 2), edges);
        Assert.DoesNotContain((0, 5), edges);
        Assert.Empty(Edges(GraphCompiler.Build(Config(1, 2, .5, 15), points.Length, metric)));
    }

    [Fact]
    public void LandmarkReplayIsDeterministicAndAdmitsOnlyCertifiedEdges()
    {
        double[][] points = Enumerable.Range(0, 80).Select(i => new[] { i * .04, Math.Sin(i * .04) }).ToArray();
        var metric = GraphMetric.FromFeatures(points);
        var full = Config(.2, .6, .14, 30);
        var approx = Config(.2, .6, .14, 30, new(12, 3, 4, .25, 82));
        var graph = GraphCompiler.Build(approx, points.Length, metric);
        var replay = JsonSerializer.Deserialize<GraphCompilerConfig>(JsonSerializer.Serialize(approx))!;
        var subset = Edges(graph);
        Assert.NotEmpty(subset);
        Assert.True(graph.Resolved!.AnnularPaths!.Tested <= points.Length * 4);
        Assert.True(subset.IsProperSubsetOf(Edges(GraphCompiler.Build(full, points.Length, metric))));
        Assert.Equal(subset.Order(), Edges(GraphCompiler.Build(replay, points.Length, metric)).Order());
        var moreDraws = Config(.2, .6, .14, 30, new(12, 3, 16, .25, 82));
        Assert.True(subset.IsSubsetOf(Edges(GraphCompiler.Build(moreDraws, points.Length, metric))));
    }

    [Fact]
    public void InvalidGeometryAndLandmarkSettingsFailBeforeSearch()
    {
        double[][] points = [[0, 0], [1, 2]];
        Assert.Throws<ArgumentException>(() => GraphCompiler.Build(Config(.2, .5, .1, 30), 2,
            GraphMetric.FromFeatures(points, new ManhattanMetric())));
        Assert.Throws<ArgumentException>(() => GraphCompiler.Build(Config(.2, .5, .2, 30), 2, GraphMetric.FromFeatures(points)));
        Assert.Throws<ArgumentException>(() => GraphCompiler.Build(Config(.2, .5, .1, 30, new(3, 1, 1, .1, 42)), 2, GraphMetric.FromFeatures(points)));
    }
}
