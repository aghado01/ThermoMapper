using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Globalization;
using System.IO;
using System.Linq;
using Archivory;
using Archivory.Jso;
using Archivory.Tabular;
using Clustering.Graphical.SPC.Bars;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Profiling;

namespace UserRepl.Commands;

internal sealed record SweepAnalysisReceipt(string RunId, int? Revision, string? GraphSha256, int SiteCount, int Q,
    SweepAnalysisConfig Request, ImmutableDictionary<string, string> ResolvedSeries, ImmutableArray<TemperatureMeasurements> Inputs);

internal static class SweepAnalysisExport
{
    public static string WriteRevision(string runDirectory, SweepArchive archive, SweepAnalysisConfig analysis,
        ThermalFitSpec? bars, int? replica = null, bool spinOccupancy = false)
    {
        if (replica.HasValue && bars is not null) throw new ArgumentException("Thermal fits consume pooled survey measurements.");
        var fit = bars is null ? null : ThermalProfileFit.Build(archive, analysis, bars);
        var measured = fit?.Measurements ?? (replica.HasValue ? archive.AnalyzeReplica(replica.Value, analysis) : archive.AnalyzeWithSavedCuts(analysis));
        return Write(runDirectory, measured, archive.Manifest.Run.RunId, archive.Revision, archive.Manifest.Graph.Sha256,
            fit, spinOccupancy ? Occupancies(archive, replica) : null);
    }

    private static IEnumerable<IReadOnlyList<object?>> Occupancies(SweepArchive archive, int? replica)
    {
        foreach (var (row, frame) in archive.ReadSurveyFrames(replica))
        {
            for (int i = 0; i < frame.DrawCount; i++)
                yield return new object?[] { Number(row.Task.Temperature), row.Task.Replica, i, row.BatchId,
                    frame.MaxSpinLabelCount(i), frame.MaxClusterSizePerDraw[i] };
        }
    }

    public static string Write(string runDirectory, SweepAnalysisResult result, string runId, int? revision, string? graphSha256,
        ThermalProfileFit? fit = null, IEnumerable<IReadOnlyList<object?>>? occupancies = null)
    {
        var parent = Directory.CreateDirectory(Path.Combine(runDirectory, "analysis"));
        string id = Guid.NewGuid().ToString("N");
        string stage = Directory.CreateDirectory(Path.Combine(parent.FullName, "." + id)).FullName;
        string destination = Path.Combine(parent.FullName, RunStamp.Now() + "-" + id[..8]);
        try
        {
            var series = result.Series.Keys.Order(StringComparer.Ordinal).ToArray();
            var columns = new List<string> { "temperature", "draws" };
            columns.AddRange(series.Select(name => "series." + name));
            var ranks = result.Config.Analysis.ClusterSizes;
            // Ranks above N are structurally absent at every temperature.
            int take = ranks is null ? 0 : Math.Min(ranks.Take, result.SiteCount);
            if (ranks is not null)
            {
                columns.Add("cluster_count");
                columns.AddRange(Enumerable.Range(1, take).Select(i => $"rank_{i}"));
            }
            IEnumerable<IReadOnlyList<object?>> Summary()
            {
                for (int i = 0; i < result.Inputs.Length; i++)
                {
                    var row = new List<object?> { Number(result.Inputs[i].Temperature), result.Inputs[i].Draws };
                    row.AddRange(series.Select(name => Number(result.Series[name].Values[i])));
                    if (ranks is not null)
                    {
                        row.Add(result.Partitions[ranks.Partition][i].Count);
                        for (int j = 0; j < take; j++)
                            row.Add(j < result.RankedSizes[i].Length ? result.RankedSizes[i][j] : null);
                    }
                    yield return row;
                }
            }
            IEnumerable<IReadOnlyList<object?>> Memberships()
            {
                foreach (var (name, cuts) in result.Partitions.OrderBy(p => p.Key, StringComparer.Ordinal))
                    for (int i = 0; i < cuts.Length; i++)
                    {
                        string t = Number(result.Inputs[i].Temperature);
                        for (int node = 0; node < cuts[i].Labels.Length; node++)
                            yield return new object?[] { t, name, node, cuts[i].Labels[node] };
                    }
            }
            void Table(string name, IReadOnlyList<string> header, IEnumerable<IReadOnlyList<object?>> rows)
            {
                using var output = File.CreateText(Path.Combine(stage, name));
                TabularData.WriteCsv(output, header, rows);
            }
            Table("sweep.csv", columns, Summary());
            if (occupancies is not null)
                Table("spin-occupancy.csv", ["temperature", "replica", "draw", "batch_id", "max_spin_label_count", "max_fk_component_size"], occupancies);
            if (fit is not null)
            {
                ThermalFitArchive.Write(stage, fit);
                var p = fit.Posterior;
                Table("bars-curve.csv", ["temperature", "x", "mean", "sd", "rhat_state", "rhat", "peak_intensity", "span_coverage"],
                    p.Grid.Select((x, i) => new object?[] { Number(fit.Receipt.EvaluationTemperatures[i]), Number(x),
                        Number(p.Fit[i]), Number(p.FitSd[i]), p.RHatFit[i].State, Number(p.RHatFit[i].Value),
                        Number(p.PeakIntensity[i]), Number(p.SpanCoverage[i]) }));
            }
            if (result.Partitions.Count > 0)
                Table("memberships.csv", ["temperature", "partition", "node_index", "cluster_label"], Memberships());
            if (series.Length > 0 || ranks is not null)
            {
                SweepAnalysisFigure.Write(Path.Combine(stage, "sweep.svg"), result, series, false);
                SweepAnalysisFigure.Write(Path.Combine(stage, "sweep_log.svg"), result, series, true);
            }
            var receipt = new SweepAnalysisReceipt(runId, revision, graphSha256, result.SiteCount, result.Q, result.Config,
                result.Series.ToImmutableDictionary(p => p.Key, p => p.Value.Definition), result.Inputs);
            new JsonArtifactWriter(RunManifest.JsonOptions).WriteDocumentToFile(receipt, Path.Combine(stage, "analysis.json"));
            Directory.Move(stage, destination);
        }
        finally { if (Directory.Exists(stage)) Directory.Delete(stage, recursive: true); }
        Console.WriteLine($"Sweep analysis     : {destination}");
        return destination;
    }

    private static string Number(double value) => value.ToString("R", CultureInfo.InvariantCulture);
}
