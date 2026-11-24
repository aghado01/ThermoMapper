using System;
using System.IO;
using System.Linq;
using System.Security.Cryptography;
using Clustering.Graphical.SPC.Bars;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Scheduling;
using Graphs.Models.Potts;
using Maths.Regression.Spline;
using Maths.Regression.Spline.Bars;
using Xunit;

namespace VizCore.Tests;

public sealed class ThermalProfileFitTests
{
    [Fact]
    public void SurveyMatchesTheClusteringPathAndBothFitsReopenAgainstTheSameMeasurements()
    {
        var root = Directory.CreateTempSubdirectory("thermal-profile-");
        try
        {
            string settingsPath = Path.Combine(root.FullName, "request.json");
            File.WriteAllText(settingsPath, """{ "response": "variance", "regression": { "chains": 2 } }""");
            var parsed = ThermalFitArchive.ReadRequest(settingsPath);
            Assert.Equal(new BarsFitSpec { Chains = 2 }, parsed.Regression);
            Assert.Empty(parsed.PeakIntervals);
            var analysis = SweepAnalysisConfig.Parse("""
                { "partitions": {"cores": {}}, "analysis": {"series": {"variance": "chi_m * T / N", "chi": "chi_m"}} }
                """);
            var grid = Enumerable.Range(1, 19).Select(i => i / 13d).ToArray();
            var config = new FixedGridSweepConfig { Temperatures = grid, Replicas = 2, BaseSeed = 927,
                Sampler = new PottsModelConfig { Q = 4 }, SweepBudget = new(15, 40), EquilibriumBudget = new(5, 8),
                Accumulation = new AccumulationSpec { CoMembership = true, SpinsEvery = 1 } };
            var graph = SwAccumulatorProbeTests.Random16();
            SweepArchive Acquire(string name, bool clustering)
            {
                var path = Path.Combine(root.FullName, name);
                using var writer = SweepArchiveWriter.Create(path, new(name, "fixture", "sites", 4, config.Accumulation), graph);
                var scheduler = new FixedGridSweepStrategy(config, new(writer, analysis.Partitions));
                if (clustering) scheduler.Run(graph);
                else scheduler.AcquireSurvey(graph);
                return SweepArchive.Open(path);
            }
            var survey = Acquire("survey", false);
            var full = Acquire("full", true);
            Assert.Equal(1, survey.Revision);
            Assert.Equal(grid.Length * config.Replicas, survey.Measurements.Length);
            Assert.Equal(survey.Measurements.Select(m => (m.BatchId, m.Task.Seed)),
                full.Measurements.Where(m => m.Task.Role == MeasurementRole.Sweep).Select(m => (m.BatchId, m.Task.Seed)));
            foreach (var (measurement, state) in survey.ReadSurveyFrames())
            {
                var comparison = full.ReadCheckpoint(measurement.BatchId);
                using var bytes = new MemoryStream();
                AccumulatorSerializer.Instance.WriteTo(comparison with { TimestampUtc = state.TimestampUtc }, bytes);
                Assert.Equal(measurement.Checkpoint.Sha256, Convert.ToHexString(SHA256.HashData(bytes.ToArray())));
            }
            var (_, frame) = survey.ReadSurveyFrames(1).First();
            for (int i = 0; i < frame.DrawCount; i++)
            {
                var labels = frame.KeptSpins!.AsSpan(i * graph.NodeCount, graph.NodeCount).ToArray();
                Assert.Equal(labels.GroupBy(label => label).Max(g => g.Count()), frame.MaxSpinLabelCount(i));
            }
            var byReplica = survey.AnalyzeReplica(1, analysis);
            Assert.All(byReplica.Inputs, t => Assert.Equal(1, Assert.Single(t.Replicas).ReplicaIndex));
            Assert.Single(byReplica.Partitions);

            var request = new ThermalFitSpec { Response = "variance", EvaluationCount = 37, RetainDraws = true,
                Regression = new() { Chains = 2, BurnIn = 14, MaxSamples = 20, MasterSeed = 22 } };
            var live = ThermalProfileFit.Build(survey, analysis, request);
            var directory = root.CreateSubdirectory("fit").FullName;
            ThermalFitArchive.Write(directory, live);
            var reopened = ThermalFitArchive.Open(directory);
            double[] t = [grid[0], .7341, grid[^1]];
            var x = t.Select(live.Receipt.Axis.ToUnit).ToArray();
            var basis = new SplineBasis();
            var replay = reopened.Evaluate(t).ToArray();
            Assert.Equal(40, replay.Length);
            foreach (var row in replay)
            {
                var liveDraw = live.Posterior.Draws[row.Chain][row.Index];
                Assert.Equal(x.Select(z => basis.Evaluate(liveDraw.Knots, liveDraw.Coefficients, z)), row.Values);
            }
            var other = ThermalProfileFit.Build(survey, analysis, request with { Response = "chi", RetainDraws = false });
            Assert.Equal(live.Receipt.Observations.SelectMany(r => r.BatchIds), other.Receipt.Observations.SelectMany(r => r.BatchIds));
            var savedCuts = reopened.ReadMeasurements().Partitions["cores"];
            for (int i = 0; i < grid.Length; i++) Assert.Equal(other.Measurements.Partitions["cores"][i].Labels, savedCuts[i].Labels);
            string summary = root.CreateSubdirectory("summary").FullName;
            ThermalFitArchive.Write(summary, other);
            var summaryOnly = ThermalFitArchive.Open(summary);
            Assert.Equal(other.Posterior.Fit, summaryOnly.Posterior.Fit.Summary.Fit);
            Assert.Throws<InvalidOperationException>(() => summaryOnly.Evaluate(t).ToArray());
            Assert.Equal(1, SweepArchive.Open(survey.DirectoryPath).Revision);
            File.AppendAllText(Path.Combine(directory, "posterior", "draws.jsonl"), "{}");
            Assert.Throws<InvalidDataException>(() => reopened.Evaluate(t).ToArray());
        }
        finally { root.Delete(recursive: true); }
    }
}
