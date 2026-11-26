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
    private readonly double outer, cosine;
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
        cosine = Math.Cos(config.MaxAngleDegrees * Math.PI / 180);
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

    internal (NeighborSelection, AnnularEdgeCounts) Admit(NeighborSelection candidates)
    {
        var steps = new Neighbor[points.Length][];
        Parallel.For(0, steps.Length, i => steps[i] = index.Within(i, config.MaxStepDistance));
        var kept = new List<Neighbor>[points.Length];
        Parallel.For(0, points.Length, () => new SearchScratch(points.Length), (i, _, scratch) =>
        {
            var accepted = new List<Neighbor>();
            foreach (var edge in candidates.AllNeighbors[i])
                if (edge.Index > i && Reachable(i, edge, steps, scratch)) accepted.Add(edge);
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
        return (Selection(rows, candidates.KthNeighborDistances), new(tested, count));
    }

    private bool Reachable(int source, Neighbor target, Neighbor[][] steps, SearchScratch scratch)
    {
        int end = target.Index;
        double[] origin = points[source], dest = points[end];
        int stamp = scratch.Begin(source);
        while (scratch.Pending.TryPop(out int u))
        {
            foreach (var step in steps[u])
            {
                int v = step.Index;
                if (scratch.Seen[v] == stamp) continue;
                double dot = 0, remaining = 0;
                for (int d = 0; d < origin.Length; d++)
                {
                    double chord = dest[d] - origin[d];
                    dot += chord * (points[v][d] - points[u][d]);
                    remaining += chord * (dest[d] - points[v][d]);
                }
                // Every admissible step advances strictly along the endpoint chord.
                if (dot <= cosine * target.Distance * step.Distance) continue;
                if (v == end) return true;
                if (remaining <= 0) continue;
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

    private sealed class SearchScratch(int count)
    {
        internal readonly int[] Seen = new int[count];
        internal readonly Stack<int> Pending = new();
        private int stamp;

        internal int Begin(int source)
        {
            if (stamp == int.MaxValue) { Array.Clear(Seen); stamp = 0; }
            Seen[source] = ++stamp;
            Pending.Clear();
            Pending.Push(source);
            return stamp;
        }
    }
}
