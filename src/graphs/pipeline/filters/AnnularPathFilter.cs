using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;
using Graphs.Primitives;
using Graphs.Proximity;

namespace Graphs.Pipeline.Filters;

/// <summary>García Trillos–He–Li annular adjacency. Reachability suffices for binary edge admission.</summary>
internal sealed class AnnularPathFilter
{
    private readonly double[][] points;
    private readonly AngleConstrainedPaths config;
    private readonly double outer, cutoffCosine;
    private readonly EuclideanNeighborhoodIndex index;

    internal AnnularPathFilter(TopologyConfig topology, AngleConstrainedPaths config, GraphMetric metric, int n)
    {
        if (topology.Kind != TopologyKind.EpsilonBall || topology.Epsilon is not double radius ||
            !double.IsFinite(radius) || !(0 < config.MaxStepDistance && config.MaxStepDistance < config.InnerRadius &&
            config.InnerRadius < radius && config.MaxAngleDegrees > 0 && config.MaxAngleDegrees < 90))
            throw new ArgumentException("Angle-constrained paths require an epsilon ball, 0 < step < inner < outer radius and an angle between 0 and 90 degrees.");
        if (!metric.EuclideanFeatureDistance || metric.Features is not { } features || features.Length != n ||
            features.Any(row => row is null || row.Length == 0 || row.Length != metric.AmbientDimension || !Array.TrueForAll(row, double.IsFinite)))
            throw new ArgumentException("Angle-constrained paths require finite Euclidean features bound with GraphMetric.FromFeatures.");
        if (config.Landmarks is { } lm && (lm.Count < 1 || lm.Count > n || lm.Nearest < 1 || lm.Nearest > lm.Count ||
            lm.DrawsPerPoint < 1 || !(lm.Bandwidth > 0 && double.IsFinite(lm.Bandwidth))))
            throw new ArgumentException("Invalid landmark count, nearest count, draw budget or bandwidth for this cloud.");
        this.config = config;
        points = features;
        outer = radius;
        cutoffCosine = Math.Cos(config.MaxAngleDegrees * Math.PI / 180);
        index = new(points, Enumerable.Range(0, n).ToArray());
    }

    internal NeighborSelection Candidates()
    {
        if (config.Landmarks is { } lm)
            return LandmarkWalk.Propose(points, lm, config.InnerRadius, outer);
        var rows = new Neighbor[points.Length][];
        Parallel.For(0, rows.Length, i => rows[i] = index.Within(i, outer, config.InnerRadius));
        return Selection(rows);
    }

    internal (NeighborSelection, AnnularEdgeCounts, AnnularBirthEdge[]?) Admit(NeighborSelection candidates)
    {
        var steps = new Neighbor[points.Length][];
        Parallel.For(0, steps.Length, i => steps[i] = index.Within(i, config.MaxStepDistance));
        var births = config.CaptureBirthAngles ? new List<AnnularBirthEdge>[points.Length] : null;
        // An undirected short-step disconnection rules out every acute-angle path.
        int[]? components = null;
        if (births is not null)
        {
            var sets = new UnionFind(points.Length);
            for (int u = 0; u < steps.Length; u++)
                foreach (var step in steps[u]) if (step.Index > u) sets.Union(u, step.Index);
            components = Enumerable.Range(0, points.Length).Select(sets.Find).ToArray();
        }
        var kept = new List<Neighbor>[points.Length];
        Parallel.For(0, points.Length, () => new SearchScratch(points.Length, births is not null), (i, _, scratch) =>
        {
            var accepted = new List<Neighbor>();
            if (births is not null) births[i] = new();
            foreach (var edge in candidates.AllNeighbors[i])
            {
                if (edge.Index <= i) continue;
                if (births is null)
                {
                    if (Reachable(i, edge, steps, scratch)) accepted.Add(edge);
                    continue;
                }
                if (components![i] != components[edge.Index]) continue;
                double birth = BirthAngle(i, edge, steps, scratch);
                if (birth >= 90) continue;
                births[i].Add(new(i, edge.Index, edge.Distance, birth));
                if (birth < config.MaxAngleDegrees) accepted.Add(edge);
            }
            kept[i] = accepted;
            return scratch;
        }, _ => { });

        long tested = candidates.AllNeighbors.Sum(row => (long)row.Length) / 2;
        long count = kept.Sum(row => (long)row.Count);
        for (int i = 0; i < kept.Length; i++)
            foreach (var edge in kept[i])
                if (edge.Index > i) kept[edge.Index].Add(new Neighbor { Index = i, Distance = edge.Distance });
        var rows = new Neighbor[points.Length][];
        for (int i = 0; i < rows.Length; i++)
        {
            kept[i].Sort(EuclideanNeighborhoodIndex.Compare);
            rows[i] = kept[i].ToArray();
        }
        return (Selection(rows, candidates.KthNeighborDistances), new(tested, count), births?.SelectMany(row => row).ToArray());
    }

    // Widest path on step-to-chord cosines. When the target is popped, no alternative
    // witness can improve its bottleneck. Acute paths strictly advance in chord projection.
    private double BirthAngle(int source, Neighbor target, Neighbor[][] steps, SearchScratch scratch)
    {
        int stamp = scratch.Begin(source);
        var best = scratch.Best!;
        var queue = scratch.Queue!;
        queue.Clear();
        best[source] = 1;
        queue.Enqueue(source, -1);
        while (queue.TryDequeue(out int u, out double priority))
        {
            if (-priority < best[u]) continue;
            if (u == target.Index) return Degrees(best[u]);
            foreach (var step in steps[u])
            {
                int v = step.Index;
                double alignment = Alignment(source, target, u, step);
                double candidate = Math.Min(-priority, alignment);
                if (candidate <= 0 || (scratch.Seen[v] == stamp && candidate <= best[v])) continue;
                best[v] = candidate;
                scratch.Seen[v] = stamp;
                queue.Enqueue(v, -candidate);
            }
        }
        return 90;
    }

    private static double Degrees(double cosine) => Math.Acos(Math.Clamp(cosine, -1, 1)) * (180 / Math.PI);

    private double Alignment(int source, Neighbor target, int u, Neighbor step)
    {
        int v = step.Index;
        double dot = 0, remaining = 0;
        for (int d = 0; d < points[source].Length; d++)
        {
            double chord = points[target.Index][d] - points[source][d];
            dot += chord * (points[v][d] - points[u][d]);
            remaining += chord * (points[target.Index][d] - points[v][d]);
        }
        return v != target.Index && remaining <= 0 ? -1 : dot / (target.Distance * step.Distance);
    }

    private bool Reachable(int source, Neighbor target, Neighbor[][] steps, SearchScratch scratch)
    {
        int end = target.Index;
        int stamp = scratch.Begin(source);
        scratch.Pending.Clear();
        scratch.Pending.Push(source);
        while (scratch.Pending.TryPop(out int u))
        {
            foreach (var step in steps[u])
            {
                int v = step.Index;
                if (scratch.Seen[v] == stamp) continue;
                double alignment = Alignment(source, target, u, step);
                // Match a replay at the exact recorded birth even at a rounding boundary.
                if (Math.Abs(alignment - cutoffCosine) < 1e-14
                    ? Degrees(alignment) >= config.MaxAngleDegrees : alignment <= cutoffCosine) continue;
                if (v == end) return true;
                scratch.Seen[v] = stamp;
                scratch.Pending.Push(v);
            }
        }
        return false;
    }

    internal static NeighborSelection Selection(Neighbor[][] sortedRows, double[]? searchRadii = null)
    {
        var nearest = sortedRows.Select(row => row.Length > 0 ? row[0].Distance : double.PositiveInfinity).ToArray();
        var radii = searchRadii ?? sortedRows.Select(row => row.Length > 0 ? row[^1].Distance : double.PositiveInfinity).ToArray();
        return new(sortedRows, nearest, radii);
    }

    private sealed class SearchScratch(int count, bool capture)
    {
        internal readonly int[] Seen = new int[count];
        internal readonly Stack<int> Pending = new();
        internal readonly double[]? Best = capture ? new double[count] : null;
        internal readonly PriorityQueue<int, double>? Queue = capture ? new() : null;
        private int stamp;

        internal int Begin(int source)
        {
            if (stamp == int.MaxValue) { Array.Clear(Seen); stamp = 0; }
            Seen[source] = ++stamp;
            return stamp;
        }
    }
}
