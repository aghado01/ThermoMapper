using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Xml.Linq;
using Archivory;
using Clustering.Graphical.SPC.Profiling;

namespace UserRepl.Commands;

internal static class BwdProfileExport
{
    internal const string FigureName = "spc_bwd_profile.svg";
    private static readonly string[] Colors = { "#006685", "#bd5200", "#754b94", "#458042", "#aa395c" };

    internal static void ValidateRankCount(int ranks)
    {
        if (ranks < 1 || ranks > Colors.Length)
            throw new ArgumentOutOfRangeException(nameof(ranks), "Choose between one and five displayed cluster sizes.");
    }

    internal static void Write(string directory, IReadOnlyList<BwdTemperatureLevel> levels, double theta, bool capture, int ranks)
    {
        ValidateRankCount(ranks);
        Directory.CreateDirectory(directory);
        ArtifactFile.WriteAtomic(Path.Combine(directory, "spc_bwd_profile.csv"), stream =>
        {
            using var summary = new StreamWriter(stream, leaveOpen: true);
            summary.WriteLine("temperature,draws,chi_T_over_N,cluster_count," +
                string.Join(",", Enumerable.Range(1, ranks).Select(i => $"rank_{i}")));
            foreach (var level in levels)
            {
                summary.Write(FormattableString.Invariant($"{level.Temperature:R},{level.Draws},{level.SusceptibilityDensity:R},{level.Partition.Count}"));
                for (int rank = 0; rank < ranks; rank++)
                {
                    summary.Write(',');
                    if (rank < level.RankedSizes.Count) summary.Write(level.RankedSizes[rank].ToString(CultureInfo.InvariantCulture));
                }
                summary.WriteLine();
            }
        });
        ArtifactFile.WriteAtomic(Path.Combine(directory, "spc_bwd_memberships.csv"), stream =>
        {
            using var members = new StreamWriter(stream, leaveOpen: true);
            members.WriteLine("temperature,node_index,cluster_label");
            foreach (var level in levels)
            {
                string t = level.Temperature.ToString("R", CultureInfo.InvariantCulture);
                for (int i = 0; i < level.Partition.PointCount; i++)
                    members.WriteLine(FormattableString.Invariant($"{t},{i},{level.Partition.Labels[i]}"));
            }
        });
        WriteFigure(Path.Combine(directory, FigureName), levels, theta, capture, ranks, logTemperature: false);
        WriteFigure(Path.Combine(directory, "spc_bwd_profile_log.svg"), levels, theta, capture, ranks, logTemperature: true);
    }

    private static void WriteFigure(string path, IReadOnlyList<BwdTemperatureLevel> levels, double theta, bool capture,
        int ranks, bool logTemperature)
    {
        XNamespace svg = "http://www.w3.org/2000/svg";
        const int left = 85, right = 850, height = 135;
        var root = new XElement(svg + "svg", new XAttribute("viewBox", "0 0 900 510"),
            new XAttribute("width", 900), new XAttribute("height", 510),
            new XAttribute("font-family", "Segoe UI, sans-serif"), new XAttribute("font-size", 14),
            new XAttribute("fill", "#24323a"), new XElement(svg + "title", "SPC susceptibility density and ranked cluster sizes"),
            new XElement(svg + "rect", new XAttribute("width", 900), new XAttribute("height", 510), new XAttribute("fill", "white")));
        double Coordinate(double t) => logTemperature ? Math.Log10(t) : t;
        double lo = Coordinate(levels[0].Temperature), hi = Coordinate(levels[^1].Temperature);
        double X(double coordinate) => hi == lo ? (left + right) / 2.0 : left + (right - left) * ((coordinate - lo) / (hi - lo));
        void Label(double x, double y, string value, string anchor = "start", string color = "#24323a",
            int size = 14) => root.Add(new XElement(svg + "text", new XAttribute("x", x), new XAttribute("y", y),
                new XAttribute("text-anchor", anchor), new XAttribute("fill", color), new XAttribute("font-size", size), value));
        void Panel(int top, double max, string title, bool integerAxis)
        {
            Label(left, top - 13, title, size: 17);
            int ticks = integerAxis ? Math.Min(4, (int)max) : 4;
            for (int i = 0; i <= ticks; i++)
            {
                double value = max * i / ticks;
                if (integerAxis) value = Math.Round(value);
                double y = top + height * (1 - value / max);
                root.Add(new XElement(svg + "line", new XAttribute("x1", left), new XAttribute("x2", right),
                    new XAttribute("y1", y), new XAttribute("y2", y), new XAttribute("stroke", "#dce2e5")));
                Label(left - 9, y + 4, value.ToString("G3", CultureInfo.InvariantCulture), "end");
            }
        }
        void Trace(int top, double max, Func<BwdTemperatureLevel, double?> read, string color)
        {
            var points = new List<string>();
            void Flush()
            {
                if (points.Count == 0) return;
                // A doubled point and a round cap also render an isolated valid rank.
                if (points.Count == 1) points.Add(points[0]);
                root.Add(new XElement(svg + "polyline", new XAttribute("points", string.Join(" ", points)),
                    new XAttribute("fill", "none"), new XAttribute("stroke", color),
                    new XAttribute("stroke-width", 2.3), new XAttribute("stroke-linecap", "round")));
                points.Clear();
            }
            foreach (var level in levels)
            {
                if (read(level) is double value)
                    points.Add(FormattableString.Invariant($"{X(Coordinate(level.Temperature)):F3},{top + height * (1 - value / max):F3}"));
                else Flush();
            }
            Flush();
        }
        Label(left, 31, "SPC across temperature", size: 23);
        string captureLabel = capture ? "on" : "off";
        Label(left, 54, FormattableString.Invariant($"{levels[0].Partition.PointCount} observations · {levels.Count} temperatures · correlation threshold {theta:G4} · peripheral capture {captureLabel}"));
        double densityMax = levels.Max(level => level.SusceptibilityDensity);
        if (densityMax == 0) densityMax = 1;
        Panel(98, densityMax, "Magnetization fluctuations   χT/N = Var(m)", false);
        Trace(98, densityMax, level => level.SusceptibilityDensity, "#34465a");
        int sizeMax = levels.Max(level => level.RankedSizes[0]);
        Panel(295, sizeMax, "Cluster size (observations)", true);
        for (int rank = 0; rank < ranks; rank++)
        {
            Label(right - (ranks - rank) * 78, 281, $"Rank {rank + 1}", color: Colors[rank]);
            Trace(295, sizeMax, level => rank < level.RankedSizes.Count ? level.RankedSizes[rank] : null, Colors[rank]);
        }
        void Tick(double coordinate)
        {
            double t = logTemperature ? Math.Pow(10, coordinate) : coordinate;
            Label(X(coordinate), 452, t.ToString("G3", CultureInfo.InvariantCulture), "middle");
        }
        if (hi == lo) Tick(lo);
        else if (logTemperature && hi - lo >= 3)
        {
            int stride = (int)Math.Ceiling((hi - lo) / 6);
            for (double tick = stride * Math.Ceiling(lo / stride); tick <= hi; tick += stride)
                Tick(tick);
        }
        else
        {
            for (int i = 0; i <= 5; i++) Tick(lo + (hi - lo) * i / 5);
        }
        Label((left + right) / 2.0, 483, logTemperature ? "Temperature T (log scale)" : "Temperature T", "middle", size: 16);
        ArtifactFile.WriteAtomic(path, stream => root.Save(stream));
    }
}
