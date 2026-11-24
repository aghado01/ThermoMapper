using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using Archivory.Tabular;
using Clustering.Graphical.SPC.Bars;

namespace UserRepl.Commands;

internal static class BarsReadCommand
{
    public static int Run(string[] args)
    {
        try
        {
            if (args.Length == 1 && args[0] is "--help" or "-h")
            {
                Console.WriteLine("bars-read <analysis-directory> [--temperatures <grid> --output <new.csv>]");
                return 0;
            }
            if (args.Length == 0) throw new ArgumentException("Supply the analysis directory containing bars-fit.json.");
            var fit = ThermalFitArchive.Open(args[0]);
            if (args.Length == 1)
            {
                var r = fit.Fit;
                Console.WriteLine($"{r.RunId}, revision {r.Revision}, {r.Request.Response} = {r.Expression}");
                Console.WriteLine($"{r.Observations.Length} measured temperatures, {r.EvaluationTemperatures.Length} evaluation points");
                Console.WriteLine($"Convergence: {fit.Posterior.Fit.Summary.Verdict.Outcome}. Joint draws retained: {r.Request.RetainDraws}.");
                Console.WriteLine(FormattableString.Invariant($"Global argmax mean T {r.MeanArgmaxTemperature:G8}, central 95% [{r.ArgmaxTemperatureLo:G8}, {r.ArgmaxTemperatureHi:G8}]"));
                foreach (var mode in r.Modes)
                    Console.WriteLine(FormattableString.Invariant($"Gridded mode T {mode.TemperatureAtModeCoordinate:G8}, span [{mode.SpanLeft:G8}, {mode.SpanRight:G8}]"));
                foreach (var (name, interval) in r.Peaks.OrderBy(p => p.Key, StringComparer.Ordinal))
                {
                    var p = interval.Temperature;
                    Console.WriteLine(FormattableString.Invariant($"{name} median T {p.Median:G8}, central 95% [{p.Lower:G8}, {p.Upper:G8}], detections by chain [{string.Join(", ", p.DetectedByChain)}], location R-hat {p.Convergence?.RHat.ToString() ?? "unavailable"}"));
                }
                return 0;
            }
            if (args.Length != 5 || args[1] != "--temperatures" || args[3] != "--output")
                throw new ArgumentException("Use bars-read <directory> --temperatures <grid> --output <new.csv>.");
            double[] t = TemperatureGridSpec.Parse(args[2]);
            var header = new[] { "chain", "draw" }.Concat(t.Select(v => "T=" + v.ToString("R", CultureInfo.InvariantCulture))).ToArray();
            IEnumerable<IReadOnlyList<object?>> rows = fit.Evaluate(t).Select(row =>
                new object?[] { row.Chain, row.Index }.Concat(row.Values.Select(v => (object?)v.ToString("R", CultureInfo.InvariantCulture))).ToArray());
            string destination = Path.GetFullPath(args[4]);
            string pending = destination + "." + Guid.NewGuid().ToString("N") + ".tmp";
            try
            {
                using (var writer = File.CreateText(pending)) TabularData.WriteCsv(writer, header, rows);
                File.Move(pending, destination, overwrite: false);
            }
            finally { File.Delete(pending); }
            return 0;
        }
        catch (Exception error)
        {
            Console.Error.WriteLine(error.Message);
            return 1;
        }
    }
}
