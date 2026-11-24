using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Security.Cryptography;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using UserRepl.Commands;
using Xunit;

namespace VizCore.Tests;

public sealed class SavedIrisSweepTests
{
    private const string ReferenceVariable = "SPC_IRIS_REFERENCE_RUN";

    private sealed class IrisReferenceFactAttribute : FactAttribute
    {
        public IrisReferenceFactAttribute()
        {
            if (string.IsNullOrEmpty(Environment.GetEnvironmentVariable(ReferenceVariable)))
                Skip = $"Set {ReferenceVariable} to the saved five-rank Iris run.";
        }
    }

    private const string ArchiveVariable = "SPC_IRIS_ARCHIVE_DIRECTORY";
    private sealed class IrisArchiveFactAttribute : FactAttribute
    {
        public IrisArchiveFactAttribute()
        {
            if (string.IsNullOrEmpty(Environment.GetEnvironmentVariable(ReferenceVariable)) ||
                string.IsNullOrEmpty(Environment.GetEnvironmentVariable(ArchiveVariable)))
                Skip = $"Set {ReferenceVariable} and {ArchiveVariable} to qualify a revision archive.";
        }
    }

    private static readonly SweepAnalysisConfig Request = SweepAnalysisConfig.Parse("""
            {
              "partitions": { "cores": {
                "at": "each_measured_temperature", "replicas": "pool_measured_draws",
                "edge_statistic": "spin_agreement_from_fk_connectivity",
                "threshold": { "greater_than": 0.5 }, "periphery": "link_to_strongest_neighbor"
              } },
              "analysis": {
                "series": { "variance": "chi_m * T / N", "per_site": "chi_m / N" },
                "cluster_sizes": { "partition": "cores", "rank_order": "descending", "take": 5 }
              }
            }
            """);
    [IrisReferenceFact]
    [Trait("Tier", "Qualification")]
    public void RecoversEveryDensityMembershipAndRankFromTheSavedSweep()
    {
        string root = Environment.GetEnvironmentVariable(ReferenceVariable)!;
        VerifyReference(root, SavedSweep.Open(root).Analyze(Request));
    }

    [IrisArchiveFact]
    [Trait("Tier", "Qualification")]
    public void RecoversIrisFromRevisionArchive()
    {
        string root = Environment.GetEnvironmentVariable(ReferenceVariable)!;
        string directory = Environment.GetEnvironmentVariable(ArchiveVariable)!;
        if (Environment.GetEnvironmentVariable("SPC_IRIS_ARCHIVE_IMPORT") == "1")
        {
            var manifest = RunManifest.ReadFrom(root);
            var sweep = manifest.Sweep!;
            var graph = manifest.Graph!.Materialize(manifest.Dataset.Materialize()).Graph;
            SavedSweep.VerifyGraph(sweep, graph);
            using var csv = File.OpenRead(manifest.Dataset.CsvPath!);
            string dataset = "sha256:" + Convert.ToHexString(SHA256.HashData(csv));
            using var writer = SweepArchiveWriter.Create(directory, new("iris-five-rank", dataset, "csv-row-order",
                sweep.Q, new AccumulationSpec { CoMembership = true }), graph);
            SweepBatch Batch(double t, int r) => new(t, r, MeasurementRole.Sweep, null, sweep.SweepBudget);
            var temperatures = TemperatureGridSpec.Parse(sweep.TemperaturesResolved ?? sweep.TemperaturesSpec!);
            writer.BeginRound(1, temperatures.SelectMany(t => Enumerable.Range(0, sweep.Replicas).Select(r => Batch(t, r))),
                Request.Partitions);
            foreach (var group in SavedSweep.ReadGroups(sweep, Path.Combine(root, "checkpoints"), requireComplete: true))
                foreach (var frame in group)
                    writer.Store(Batch(frame.Temperature, frame.ReplicaIndex), new() { Graph = graph, Accumulator = frame });
            writer.Publish();
        }
        var archive = SweepArchive.Open(directory, 1);
        Assert.Equal(1804, archive.Measurements.Length);
        var result = archive.Analyze(Request);
        var scalar = archive.Analyze(Request with { Partitions = Request.Partitions.Clear(),
            Analysis = Request.Analysis with { ClusterSizes = null } });
        foreach (var (name, series) in result.Series)
            Assert.Equal(series.Values.ToArray(), scalar.Series[name].Values.ToArray());
        var cuts = archive.ReadPartitions().ToArray();
        Assert.Equal(result.Inputs.Length, cuts.Length);
        for (int i = 0; i < cuts.Length; i++)
        {
            Assert.Equal(result.Inputs[i].Temperature, cuts[i].Temperature);
            Assert.Equal(4, cuts[i].Inputs.Length);
            Assert.Null(cuts[i].LabelFile);
            Assert.Equal(result.Partitions["cores"][i].Labels, cuts[i].Labels);
        }
        VerifyReference(root, result);
    }

    private sealed class IrisCommandFactAttribute : FactAttribute
    {
        public IrisCommandFactAttribute()
        {
            if (string.IsNullOrEmpty(Environment.GetEnvironmentVariable(ReferenceVariable)) ||
                string.IsNullOrEmpty(Environment.GetEnvironmentVariable("SPC_IRIS_COMMAND_RUN")))
                Skip = "Set SPC_IRIS_REFERENCE_RUN and SPC_IRIS_COMMAND_RUN to compare the migrated CLI products.";
        }
    }

    [IrisCommandFact]
    [Trait("Tier", "Qualification")]
    public void FreshPresetAndReopenedCommandProductsRecoverTheReference()
    {
        string reference = Environment.GetEnvironmentVariable(ReferenceVariable)!;
        string run = Environment.GetEnvironmentVariable("SPC_IRIS_COMMAND_RUN")!;
        var manifest = RunManifest.ReadFrom(run);
        Assert.Equal("magnetization_fluctuation", manifest.Sweep!.AnalyzerInput!.Name);
        var archive = SweepArchive.Open(Path.Combine(run, manifest.Output.SweepArchive!));
        Assert.Equal(1804, archive.Measurements.Count(m => m.Task.Role == MeasurementRole.Sweep));
        Assert.Single(archive.Measurements.Where(m => m.Task.Role == MeasurementRole.Equilibrium));
        var measured = archive.Analyze(Request);
        VerifyReference(reference, measured);

        var products = Directory.GetDirectories(Path.Combine(run, "analysis"));
        Assert.True(products.Length >= 2, "Run extract on the completed preset to qualify the reopened products.");
        foreach (var file in new[] { "sweep.csv", "memberships.csv", "sweep.svg", "sweep_log.svg" })
        {
            byte[] live = File.ReadAllBytes(Path.Combine(products[0], file));
            Assert.All(products.Skip(1), p => Assert.Equal(live, File.ReadAllBytes(Path.Combine(p, file))));
        }
        var rows = File.ReadAllLines(Path.Combine(products[0], "sweep.csv"));
        Assert.Equal("temperature,draws,series.magnetization_fluctuation,series.susceptibility_per_site,cluster_count,rank_1,rank_2,rank_3,rank_4,rank_5", rows[0]);
        Assert.Equal(measured.Inputs.Length + 1, rows.Length);
        using var members = File.ReadLines(Path.Combine(products[0], "memberships.csv")).Skip(1).GetEnumerator();
        for (int i = 0; i < measured.Inputs.Length; i++)
        {
            var row = rows[i + 1].Split(',');
            double t = measured.Inputs[i].Temperature;
            Assert.Equal(t, double.Parse(row[0], CultureInfo.InvariantCulture));
            Assert.Equal("4000", row[1]);
            Assert.Equal(measured.Series["variance"].Values[i], double.Parse(row[2], CultureInfo.InvariantCulture));
            Assert.Equal(measured.Series["per_site"].Values[i], double.Parse(row[3], CultureInfo.InvariantCulture));
            var cut = measured.Partitions["cores"][i];
            Assert.Equal(cut.Count, int.Parse(row[4], CultureInfo.InvariantCulture));
            Assert.Equal(measured.RankedSizes[i], row.Skip(5).Where(s => s.Length > 0).Select(s => int.Parse(s, CultureInfo.InvariantCulture)));
            for (int node = 0; node < cut.PointCount; node++)
            {
                Assert.True(members.MoveNext());
                Assert.Equal(FormattableString.Invariant($"{t:R},spin_correlation_cut,{node},{cut.Labels[node]}"), members.Current);
            }
        }
        Assert.False(members.MoveNext());
    }

    private static void VerifyReference(string root, SweepAnalysisResult result)
    {
        string[] summary = File.ReadAllLines(Path.Combine(root, "csv", "spc_bwd_profile.csv"));
        using var members = File.ReadLines(Path.Combine(root, "csv", "spc_bwd_memberships.csv")).Skip(1).GetEnumerator();
        var ranks = result.RankedSizes;
        Assert.Equal(451, result.Inputs.Length);
        Assert.Equal(452, summary.Length);
        Assert.Equal(150, result.SiteCount);
        Assert.Equal(20, result.Q);
        for (int i = 0; i < result.Inputs.Length; i++)
        {
            var input = result.Inputs[i];
            string[] row = summary[i + 1].Split(',');
            double t = double.Parse(row[0], CultureInfo.InvariantCulture);
            double variance = double.Parse(row[2], CultureInfo.InvariantCulture);
            Assert.Equal(t, input.Temperature);
            Assert.Equal(4000L, input.Draws);
            Assert.Equal(4, input.Replicas.Length);
            Assert.All(input.Replicas, replica => Assert.Equal(1000, replica.Draws));
            Assert.InRange(Math.Abs(variance - result.Series["variance"].Values[i]), 0, 1e-12);
            Assert.InRange(Math.Abs(variance / t - result.Series["per_site"].Values[i]), 0, 1e-12 * Math.Max(1, variance / t));
            Assert.Equal(row.Skip(4).Where(s => s.Length > 0).Select(s => int.Parse(s, CultureInfo.InvariantCulture)), ranks[i]);
            var labels = result.Partitions["cores"][i].Labels;
            Assert.Equal(result.SiteCount, labels.Length);
            var correspondence = new Dictionary<int, int>();
            for (int node = 0; node < labels.Length; node++)
            {
                Assert.True(members.MoveNext());
                string[] fields = members.Current.Split(',');
                Assert.Equal(t, double.Parse(fields[0], CultureInfo.InvariantCulture));
                Assert.Equal(node, int.Parse(fields[1], CultureInfo.InvariantCulture));
                int original = int.Parse(fields[2], CultureInfo.InvariantCulture);
                if (!correspondence.TryAdd(original, labels[node])) Assert.Equal(correspondence[original], labels[node]);
            }
            Assert.Equal(correspondence.Count, correspondence.Values.Distinct().Count());
        }
        Assert.False(members.MoveNext());

        int cold = Array.FindIndex(result.Inputs.ToArray(), x => x.Temperature == 0.044471481332288454);
        int warm = Array.FindIndex(result.Inputs.ToArray(), x => x.Temperature == 0.07062993325379359);
        Assert.InRange(Math.Abs(result.Series["variance"].Values[cold] - 0.01735761538627), 0, 1e-12);
        Assert.InRange(Math.Abs(result.Series["per_site"].Values[cold] - 0.39030890958), 0, 1e-10);
        Assert.Equal(new[] { 88, 46, 4, 4, 4, 2, 2 }, result.RankSizes(new("cores", 150))[cold].ToArray());
        Assert.Equal(new[] { 41, 39, 25 }, result.RankSizes(new("cores", 3))[warm].ToArray());
        string[] species = File.ReadLines(RunManifest.ReadFrom(root).Dataset.CsvPath!).Select(row => row.Split(',')[4]).ToArray();
        int[][] SpeciesCounts(int index) => result.Partitions["cores"][index].Labels
            .Select((label, node) => (label, node)).GroupBy(x => x.label).OrderByDescending(group => group.Count())
            .Select(group => new[] { "0", "1", "2" }.Select(id => group.Count(x => species[x.node] == id)).ToArray()).ToArray();
        Assert.Equal(new[] { 0, 44, 44 }, SpeciesCounts(cold)[0]);
        var warmCounts = SpeciesCounts(warm);
        Assert.Equal(new[] { 41, 0, 0 }, warmCounts[0]);
        Assert.Equal(new[] { 0, 39, 0 }, warmCounts[1]);
        Assert.Equal(new[] { 0, 0, 25 }, warmCounts[2]);
    }
}
