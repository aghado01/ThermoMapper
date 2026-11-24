using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Xml.Linq;
using Clustering.Graphical.SPC.Profiling;

namespace UserRepl.Commands;

internal static class SweepAnalysisFigure
{
    private static readonly string[] Colors = ["#006685", "#bd5200", "#754b94", "#458042", "#aa395c"];
    private static readonly XNamespace Svg = "http://www.w3.org/2000/svg";

    public static void Write(string path, SweepAnalysisResult result, string[] series, bool logTemperature)
    {
        const int left = 92, right = 872, panel = 190, plotHeight = 128;
        int panels = series.Length + (result.RankedSizes.IsEmpty ? 0 : 1);
        int height = 88 + panels * panel;
        var root = new XElement(Svg + "svg", new XAttribute("viewBox", $"0 0 900 {height}"),
            new XAttribute("width", 900), new XAttribute("height", height),
            new XAttribute("font-family", "Segoe UI, sans-serif"), new XAttribute("font-size", 14),
            new XAttribute("fill", "#24323a"), new XElement(Svg + "title", "SPC across temperature"),
            new XElement(Svg + "rect", new XAttribute("width", 900), new XAttribute("height", height), new XAttribute("fill", "white")));
        void Label(double x, double y, string value, string anchor = "start") =>
            root.Add(new XElement(Svg + "text", new XAttribute("x", x), new XAttribute("y", y),
                new XAttribute("text-anchor", anchor), value));
        var axis = result.Inputs.Select(p => logTemperature ? Math.Log10(p.Temperature) : p.Temperature).ToArray();
        double lo = axis[0], hi = axis[^1];
        double X(double coordinate) => hi == lo ? (left + right) / 2.0 : left + (right - left) * ((coordinate - lo) / (hi - lo));
        Label(left, 23, $"SPC across temperature · {result.SiteCount} sites · {axis.Length} temperatures");
        void Grid(int top, string title, double max, bool integer)
        {
            Label(left, top - 12, title);
            int ticks = integer ? Math.Min(4, (int)max) : 4;
            for (int i = 0; i <= ticks; i++)
            {
                double v = max * ((double)i / ticks);
                if (integer) v = Math.Round(v);
                double y = top + plotHeight * (1 - v / max);
                root.Add(new XElement(Svg + "line", new XAttribute("x1", left), new XAttribute("x2", right),
                    new XAttribute("y1", y), new XAttribute("y2", y), new XAttribute("stroke", "#dce2e5")));
                Label(left - 8, y + 4, v.ToString("G3", CultureInfo.InvariantCulture), "end");
            }
        }
        void Trace(int top, double max, Func<int, double?> read, string color, string name)
        {
            var points = new List<string>();
            void Flush()
            {
                if (points.Count == 0) return;
                if (points.Count == 1) points.Add(points[0]);
                root.Add(new XElement(Svg + "polyline", new XAttribute("points", string.Join(" ", points)),
                    new XAttribute("fill", "none"), new XAttribute("stroke", color), new XAttribute("stroke-width", 2),
                    new XAttribute("stroke-linecap", "round"), new XElement(Svg + "title", name)));
                points.Clear();
            }
            for (int i = 0; i < axis.Length; i++)
                if (read(i) is double value && double.IsFinite(value))
                    points.Add(FormattableString.Invariant($"{X(axis[i]):F3},{top + plotHeight * (1 - value / max):F3}"));
                else Flush();
            Flush();
        }
        int top = 68;
        foreach (string name in series)
        {
            var curve = result.Series[name];
            double max = curve.Values.Where(double.IsFinite).DefaultIfEmpty(0).Max();
            if (max <= 0) max = 1;
            Grid(top, $"{name}   {curve.Expression} = {curve.Definition}", max, false);
            Trace(top, max, i => curve.Values[i], "#34465a", name);
            top += panel;
        }
        if (!result.RankedSizes.IsEmpty)
        {
            int count = result.RankedSizes.Max(sizes => sizes.Length);
            int max = result.RankedSizes.Max(sizes => sizes[0]);
            Grid(top, $"Cluster size · {result.Config.Analysis.ClusterSizes!.Partition}", max, true);
            for (int rank = 0; rank < count; rank++)
            {
                string color = Colors[rank % Colors.Length];
                Trace(top, max, i => rank < result.RankedSizes[i].Length ? result.RankedSizes[i][rank] : null, color, $"Rank {rank + 1}");
                if (count <= 8)
                    root.Add(new XElement(Svg + "text", new XAttribute("x", right - (count - rank) * 55),
                        new XAttribute("y", top - 12), new XAttribute("fill", color), $"Rank {rank + 1}"));
            }
        }
        int intervals = hi == lo ? 0 : 5;
        for (int i = 0; i <= intervals; i++)
        {
            double c = intervals == 0 ? lo : lo + (hi - lo) * i / intervals;
            Label(X(c), height - 39, (logTemperature ? Math.Pow(10, c) : c).ToString("G3", CultureInfo.InvariantCulture), "middle");
        }
        Label((left + right) / 2, height - 13, logTemperature ? "Temperature T (log scale)" : "Temperature T", "middle");
        root.Save(path);
    }
}
