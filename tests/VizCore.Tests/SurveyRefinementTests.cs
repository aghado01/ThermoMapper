using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.IO;
using System.Linq;
using System.Threading;
using Clustering.Graphical.SPC.Bars;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Execution;
using Clustering.Graphical.SPC.Runtime.Scheduling;
using Graphs.Models.Potts;
using Xunit;

namespace VizCore.Tests;

public sealed class SurveyRefinementTests
{
    [Fact]
    public void InterruptedRoundResumesAndRefitMatchesIndependentAcquisitionOfTheUnion()
    {
        var root = Directory.CreateTempSubdirectory("spc-refinement-");
        try
        {
            var graph = SwAccumulatorProbeTests.Random16();
            var window = new TemperatureWindow(.07, 2);
            var grid = new SurveyGridDefinition("logspace:0.07,2,10", "explicit", window, window, TemperatureCoordinate.Log);
            var temperatures = SurveyGridPlanner.Initial(window, TemperatureCoordinate.Log, 10);
            var sampling = new SurveySamplingSpec(new(15, 40), 927);
            var retention = new AccumulationSpec { CoMembership = true };
            var system = new SweepArchiveSpec("fixture", "data", "nodes", 4, retention, Grid: grid, Sampling: sampling);
            var analysis = SweepAnalysisConfig.Parse("""
                { "partitions": {"cores": {}}, "analysis": {"series": {"variance": "chi_m * T / N"}} }
                """);
            var request = new ThermalFitSpec { Response = "variance", EvaluationCount = 37, RetainDraws = true,
                Regression = new() { Chains = 2, BurnIn = 14, MaxSamples = 20, MasterSeed = 22 } };
            string path = Path.Combine(root.FullName, "survey");
            using (var writer = SweepArchiveWriter.Create(path, system, graph))
                new FixedGridSweepStrategy(new() { Temperatures = temperatures, Replicas = 2, BaseSeed = sampling.BaseSeed,
                    SweepBudget = sampling.Budget, Sampler = new PottsModelConfig { Q = 4 }, Accumulation = retention },
                    new(writer, analysis.Partitions)).AcquireSurvey(graph);
            var first = SweepArchive.Open(path, 1);
            var initialFit = ThermalProfileFit.Build(first, analysis, request);
            string fitDirectory = root.CreateSubdirectory("first-fit").FullName;
            ThermalFitArchive.Write(fitDirectory, initialFit);

            var bisect = Preview(first, new(ReplicasPerNewTemperature: 2));
            Assert.Equal(9, bisect.Plan.Proposed.Length);
            int saved = 0;
            using var stop = new CancellationTokenSource();
            Assert.ThrowsAny<OperationCanceledException>(() => SurveyRefinement.Acquire(first, bisect, new(Parallelism: new() { MaxWorkers = 1 }),
                stop.Token, _ => { saved++; stop.Cancel(); }));
            Assert.Equal(1, saved);
            Assert.Equal(1, SweepArchive.Open(path).Revision);
            string checkpoint = Assert.Single(Directory.GetFiles(Path.Combine(path, "rounds", "00000002", "checkpoints"), "*.spcx"));
            var bytes = File.ReadAllBytes(checkpoint);
            Assert.Throws<InvalidDataException>(() => SurveyRefinement.Acquire(first, bisect, new(BaseSeed: 16)));
            var second = SurveyRefinement.Acquire(SweepArchive.Open(path, 1), bisect);
            Assert.Equal(17, second.ExecutedTasks);
            Assert.Equal(18, second.PlannedTasks);
            Assert.Equal(bytes, File.ReadAllBytes(checkpoint));
            Assert.Equal(19, second.Archive.MeasuredGrid().Length);
            Assert.Equal(0, SurveyRefinement.Acquire(first, bisect).ExecutedTasks);
            Assert.Throws<InvalidDataException>(() => SurveyRefinement.Acquire(first, Preview(first, new(InitialCount: 3))));

            double t = temperatures[4];
            var add = Preview(second.Archive, new(BisectMeasuredGaps: false), [(t, 1)]);
            Assert.Empty(add.Plan.Proposed);
            Assert.Equal(new SurveyReplica(t, 2), Assert.Single(add.AdditionalReplicas!.Value));
            var third = SurveyRefinement.Acquire(second.Archive, add);
            Assert.Equal(1, third.ExecutedTasks);
            var rows = third.Archive.AnalyzeWithSavedCuts(analysis);
            Assert.Equal(120, rows.Inputs.Single(r => r.Temperature == t).Draws);
            var spins = third.Archive.ReadSurveyFrames().Where(g => g.Measurement.Task.Temperature == t)
                .SelectMany(g => g.Frame.MagPerDraw!).ToArray();
            double mean = spins.Average();
            double variance = spins.Average(m => (m - mean) * (m - mean));
            int index = Array.FindIndex(rows.Inputs.ToArray(), row => row.Temperature == t);
            Assert.InRange(Math.Abs(variance - rows.Series["variance"].Values[index]), 0, 1e-14);

            // Narrow the planning domain on the left while adding a hotter endpoint.
            var widen = Preview(third.Archive, new(Window: new(t, 3), BisectMeasuredGaps: false, ReplicasPerNewTemperature: 2));
            Assert.Equal(3d, Assert.Single(widen.Plan.Proposed));
            var fourth = SurveyRefinement.Acquire(third.Archive, widen);
            Assert.Equal(new TemperatureWindow(.07, 3), fourth.Archive.SurveyWindow());
            Assert.Equal(3, SurveyRefinement.Acquire(second.Archive, add).Archive.Revision);
            Assert.Equal(4, SweepArchive.Open(path).Revision);
            var noop = SurveyRefinement.Acquire(fourth.Archive, Preview(fourth.Archive, new(MaximumGapFraction: 1)));
            Assert.Equal(0, noop.ExecutedTasks);
            Assert.Equal(4, noop.Archive.Revision);

            // Acquire the same union in one round. Derive each task directly from (root, physical T, replica).
            var expectedTemperatures = temperatures.Concat(bisect.Plan.Proposed).Append(3d).Order().ToArray();
            var tasks = expectedTemperatures.SelectMany(temp => Enumerable.Range(0, temp == t ? 3 : 2)
                .Select(rep => new SweepBatch(temp, rep, MeasurementRole.Sweep,
                    SpcSeedHelper.Derive(sampling.BaseSeed, temp, rep), sampling.Budget))).ToArray();
            using var directWriter = SweepArchiveWriter.Create(Path.Combine(root.FullName, "direct"), system with { RunId = "direct", Grid = null }, graph);
            directWriter.BeginRound(1, tasks, analysis.Partitions);
            var executor = new SpcExecutor();
            foreach (var batch in tasks)
                directWriter.Store(batch, executor.ExecuteTask(graph, new() { Temperature = batch.Temperature,
                    Q = 4, ReplicaIndex = batch.Replica, BaseSeed = batch.Seed, Budget = batch.Budget, Accumulation = retention }));
            var direct = ThermalProfileFit.Build(directWriter.Publish(), analysis, request);
            var refit = ThermalProfileFit.Build(fourth.Archive, analysis, request);
            Assert.Equal(expectedTemperatures, refit.Receipt.Observations.Select(r => r.Temperature));
            Assert.Equal(direct.Receipt.Observations.Select(r => r.Value), refit.Receipt.Observations.Select(r => r.Value));
            Assert.Equal(direct.Receipt.Observations.SelectMany(r => r.BatchIds), refit.Receipt.Observations.SelectMany(r => r.BatchIds));
            Assert.Equal(direct.Posterior.Fit, refit.Posterior.Fit);
            Assert.Equal(direct.Posterior.FitSd, refit.Posterior.FitSd);
            for (int i = 0; i < expectedTemperatures.Length; i++)
                Assert.Equal(direct.Measurements.Partitions["cores"][i].Labels, refit.Measurements.Partitions["cores"][i].Labels);
            var reopened = ThermalFitArchive.Open(fitDirectory);
            Assert.Equal(window.Maximum, reopened.Fit.Axis.Maximum);
            Assert.Equal(10, reopened.ReadMeasurements().Inputs.Length);
            Assert.Equal(3d, refit.Receipt.Axis.Maximum);
        }
        finally { root.Delete(true); }
    }

    private static SurveyGridReceipt Preview(SweepArchive archive, SurveyGridRequest request,
        IEnumerable<(double, int)>? additions = null)
    {
        var plan = SurveyGridPlanner.Preview(archive.RecordedGrid!, archive.MeasuredGrid(), request);
        return new(archive.Manifest.Run.RunId, archive.Revision, archive.RevisionSha256, archive.Manifest.Graph.Sha256,
            "measured", "measured", plan, SurveyGridPlanner.NextReplicas(plan, additions ?? []));
    }
}
