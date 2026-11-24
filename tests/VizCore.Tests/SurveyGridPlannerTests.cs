using System;
using System.Collections.Immutable;
using System.IO;
using System.Linq;
using System.Text.Json;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Scheduling;
using Graphs.Models.Potts;
using UserRepl.Commands;
using Xunit;

namespace VizCore.Tests;

public sealed class SurveyGridPlannerTests
{
    private static SurveyGridDefinition Grid(double lo, double hi, TemperatureCoordinate coord = TemperatureCoordinate.Log) =>
        new("fixture", "explicit", new(lo, hi), new(lo, hi), coord);

    private static MeasuredGridPoint Measured(double t) => new(t, [0, 1]);

    [Theory]
    [InlineData(TemperatureCoordinate.Linear, .505)]
    [InlineData(TemperatureCoordinate.Log, .1)]
    public void InitialAndRefinedMidpointsHaveTheSameIdentity(TemperatureCoordinate coordinate, double expected)
    {
        var grid = Grid(.01, 1, coordinate);
        var three = SurveyGridPlanner.Initial(grid.Window, coordinate, 3);
        var bisected = SurveyGridPlanner.Preview(grid, [Measured(1), Measured(.01)], new());
        Assert.Equal(three[1], Assert.Single(bisected.Proposed));
        Assert.InRange(Math.Abs(expected - three[1]), 0, 1e-15);
        foreach (int n in new[] { 2, 7, 25, 721 })
        {
            var initial = SurveyGridPlanner.Initial(grid.Window, coordinate, n);
            var preview = SurveyGridPlanner.Preview(grid, [], new(InitialCount: n));
            Assert.Equal(initial, preview.Proposed.ToArray());
            Assert.Equal(.01, initial[0]);
            Assert.Equal(1, initial[^1]);
        }
    }

    [Fact]
    public void OnlySelectedAdjacentMeasuredGapsAreSubdividedAndReceiptReopens()
    {
        var grid = Grid(.01, 1);
        MeasuredGridPoint[] measurements = [new(.2, [1]), Measured(1), Measured(.01), Measured(.07), new(.2, [0])];
        var request = new SurveyGridRequest(SelectedGaps: [new(.07, .2, 4)], ReplicasPerNewTemperature: 3);
        var plan = SurveyGridPlanner.Preview(grid, measurements, request);
        Assert.Equal(4, plan.Reused.Length);
        Assert.All(plan.Reused, p => Assert.Equal(new[] { 0, 1 }, p.Replicas.ToArray()));
        Assert.Equal(3, plan.Proposed.Length);
        Assert.All(plan.Proposed, t => Assert.True(.07 < t && t < .2));
        Assert.Throws<ArgumentException>(() => SurveyGridPlanner.Preview(grid, measurements,
            new(SelectedGaps: [new(.01, .2)])));
        var receipt = new SurveyGridReceipt("fixture", 1, "revision-hash", "graph-hash", "measured", "measured", plan);
        var json = JsonSerializer.Serialize(receipt, RunManifest.JsonOptions);
        var saved = JsonSerializer.Deserialize<SurveyGridReceipt>(json, RunManifest.JsonOptions)!;
        var replay = SurveyGridPlanner.Preview(saved.Plan.Grid, saved.Plan.Reused, saved.Plan.Request);
        Assert.Equal(json, JsonSerializer.Serialize(saved with { Plan = replay }, RunManifest.JsonOptions));
    }

    [Fact]
    public void GapFractionUsesTheWholeActiveWindowAndCanBeAppliedTwice()
    {
        var grid = Grid(1e-12, .2);
        var request = new SurveyGridRequest(MaximumGapFraction: .05);
        var uniform = SurveyGridPlanner.Preview(grid, [], request);
        Assert.Equal(21, uniform.Proposed.Length);
        Assert.Empty(SurveyGridPlanner.Preview(grid, uniform.Proposed.Select(Measured), request).Proposed);
        var partial = new[] { Measured(1e-12), Measured(.001), Measured(.2) };
        var expanded = SurveyGridPlanner.Preview(grid, partial, request with { Window = new(1e-12, 2.86) });
        Assert.Equal(partial.Select(p => p.Temperature), expanded.Reused.Select(p => p.Temperature));
        Assert.Contains(2.86, expanded.Proposed);
        Assert.DoesNotContain(.2, expanded.Proposed);
        var all = expanded.Proposed.Concat(partial.Select(p => p.Temperature)).Order().ToArray();
        Assert.All(all.Zip(all.Skip(1)), p =>
            Assert.True(Math.Log(p.Second / p.First) / Math.Log(2.86 / 1e-12) <= .05 + 1e-14));
        var interiorOnly = SurveyGridPlanner.Preview(grid, partial, expanded.Request with { IncludeWindowEndpoints = false });
        Assert.Equal(expanded.Proposed.Where(t => t != 2.86), interiorOnly.Proposed);
    }

    [Fact]
    public void LegacyAliasesUseOnlyExactDeclaredBounds()
    {
        var stored = Grid(Math.BitIncrement(.01), Math.BitIncrement(1d)) with { DeclaredWindow = new(.01, 1) };
        var measured = new[] { Measured(stored.Window.Minimum), Measured(stored.Window.Maximum) };
        var old = SurveyGridPlanner.Preview(stored, measured, new(Window: new(.01, 1)));
        Assert.Equal(stored.Window, old.ActiveWindow);
        Assert.Equal(2, old.Reused.Length);
        Assert.Single(old.Proposed);
        double wider = Math.BitIncrement(stored.Window.Maximum);
        var expanded = SurveyGridPlanner.Preview(stored, measured, new(Window: new(.01, wider)));
        Assert.Contains(wider, expanded.Proposed);
        Assert.Equal(stored.Window.Maximum, expanded.Reused[^1].Temperature);
    }

    [Fact]
    public void ColdSingletonAndUnrepresentableGapAreReportedExactly()
    {
        double left = 1e-250, next = Math.BitIncrement(left), right = Math.BitIncrement(next);
        var cold = SurveyGridPlanner.Preview(Grid(left, right), [Measured(left), Measured(right)], new());
        Assert.Equal(next, Assert.Single(cold.Proposed));
        var collapsed = SurveyGridPlanner.Preview(Grid(left, next), [Measured(left), Measured(next)], new());
        Assert.False(collapsed.Complete);
        Assert.Equal(new SurveyGap(left, next), Assert.Single(collapsed.Subdivisions).Gap);
        Assert.Empty(collapsed.Proposed);
        Assert.Throws<ArgumentException>(() => SurveyGridPlanner.Initial(new(left, next), TemperatureCoordinate.Log, 3));
        var singleton = SurveyGridPlanner.Preview(Grid(left, left), [Measured(left)], new());
        Assert.Empty(singleton.Proposed);
        Assert.Empty(singleton.Subdivisions);
        Assert.Throws<ArgumentException>(() => SurveyGridPlanner.Preview(Grid(0, 1), [], new(InitialCount: 3)));
        Assert.Throws<ArgumentException>(() => SurveyGridPlanner.Preview(Grid(.1, 1) with { Coordinate = null }, [], new()));
    }

    [Fact]
    public void DetachedArchivePreviewsItsRecordedIrregularGridWithoutPublishing()
    {
        var root = Directory.CreateTempSubdirectory("spc-grid-");
        try
        {
            var graph = SwAccumulatorProbeTests.Random16();
            string archive = Path.Combine(root.FullName, "archive");
            var grid = Grid(.1, 1) with { Rule = ".1,.3,1" };
            var config = new FixedGridSweepConfig { Temperatures = [.1, .3, 1], Replicas = 2, BaseSeed = 927,
                Sampler = new PottsModelConfig { Q = 4 }, SweepBudget = new(5, 10), Accumulation = AccumulationSpec.None };
            using (var writer = SweepArchiveWriter.Create(archive, new("fixture", "dataset", "sites", 4, config.Accumulation, Grid: grid), graph))
                new FixedGridSweepStrategy(config, new(writer, ImmutableDictionary<string, TemperatureCutSpec>.Empty)).AcquireSurvey(graph);
            string output = Path.Combine(root.FullName, "preview.json");
            string[] args = ["--run-dir", archive, "--revision", "1", "--window", ".1,2", "--output", output];
            var before = SweepArchive.Open(archive);
            Assert.Equal(0, SpcGridCommand.Run(args));
            var receipt = JsonSerializer.Deserialize<SurveyGridReceipt>(File.ReadAllText(output), RunManifest.JsonOptions)!;
            Assert.Equal(grid, receipt.Plan.Grid);
            Assert.Equal(before.RevisionSha256, receipt.RevisionSha256);
            Assert.Equal(3, receipt.Plan.Reused.Length);
            Assert.Equal(3, receipt.Plan.Proposed.Length);
            Assert.Equal(2, receipt.Plan.Request.ReplicasPerNewTemperature);
            Assert.Equal("unmeasured", receipt.HotEndpointCoverage);
            Assert.Equal("measured", receipt.ColdEndpointCoverage);
            Assert.Equal(1, SweepArchive.Open(archive).Revision);
        }
        finally { root.Delete(true); }
    }
}
