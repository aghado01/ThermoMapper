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

    [Fact]
    public void CheckpointsReproduceTheLiveProfileAndExcludeTheEquilibriumPass()
    {
        var directory = Directory.CreateTempSubdirectory("bwd-profile-");
        try
        {
            string dataset = Path.Combine(directory.FullName, "points.csv");
            File.WriteAllLines(dataset, ["0,0,0", "0,1,0", "1,0,0", "4,4,1", "4,5,1", "5,4,1"]);
            Assert.Equal(0, SpcCommand.Run(["--dataset-file", dataset, "--no-header", "--label-column", "2",
                "--base-dir", directory.FullName, "--k", "3", "--seed", "42", "--temperatures", "linspace:0.01,0.3,3",
                "--sweep", "burnin=2,cycles=8", "--equilibrium", "burnin=3,cycles=11", "--replicas", "2",
                "--bwd-profile", "--bwd-ranks", "5"]));
            var profile = directory.EnumerateFiles("spc_bwd_profile.csv", SearchOption.AllDirectories).Single();
            var csv = profile.Directory!;
            var rows = File.ReadAllLines(profile.FullName);
            Assert.Equal(4, rows.Length);
            Assert.EndsWith("rank_5", rows[0]);
            Assert.All(rows.Skip(1), row => Assert.Equal("16", row.Split(',')[1]));
            Assert.Equal(19, File.ReadLines(Path.Combine(csv.FullName, "spc_bwd_memberships.csv")).Count());
            var originals = csv.GetFiles("spc_bwd_*").ToDictionary(f => f.FullName, f => File.ReadAllBytes(f.FullName));
            Assert.Equal(4, originals.Count);
            foreach (string path in originals.Keys) File.Delete(path);
            string run = csv.Parent!.FullName;
            Assert.Equal(0, ExtractCommand.Run(["--run-dir", run, "--bwd-profile"]));
            foreach (var (path, bytes) in originals) Assert.Equal(bytes, File.ReadAllBytes(path));
            Assert.Equal(1, ExtractCommand.Run(["--run-dir", run, "--bwd-profile", "--k", "1"]));

            // Scalar replay needs neither the source CSV nor the equilibrium checkpoint.
            File.Delete(dataset);
            var scalar = SweepAnalysisConfig.Parse("""{ "analysis": { "series": { "v": "chi_m * T / N" } } }""");
            var saved = SavedSweep.Open(run);
            var measured = saved.Analyze(scalar);
            Assert.Equal(3, measured.Inputs.Length);
            Assert.All(measured.Inputs, level => Assert.Equal(16L, level.Draws));
            var checkpoint = Clustering.Graphical.SPC.Runtime.Execution.SpcExecutor.GetCheckpointFileName(
                measured.Inputs[0].Temperature, replicaIndex: 1, schedule: 0);
            File.Delete(Path.Combine(run, "checkpoints", checkpoint));
            Assert.Throws<FileNotFoundException>(() => SavedSweep.Open(run));
            var partial = SavedSweep.Open(run, requireComplete: false).Analyze(scalar);
            Assert.Equal(8L, partial.Inputs[0].Draws);
            Assert.Single(partial.Inputs[0].Replicas);
        }
        finally
        {
            directory.Delete(recursive: true);
        }
    }
}
