using System;
using System.Collections.Generic;
using System.Linq;
using System.Threading.Tasks;
using Graphs.Primitives;
using Graphs.Proximity;
using Maths.Rng;

namespace Graphs.Pipeline.Filters;

/// <summary>Draw point → landmark → point proposals without forming the dense two-step matrix.</summary>
internal static class LandmarkWalk
{
    private readonly record struct Entry(int Index, double Cumulative);

    internal static NeighborSelection Propose(double[][] points, LandmarkProposals options, double inner, double outer)
    {
        int n = points.Length;
        var streams = SeedTree.Derive(options.Seed, n + 1);
        var random = new Xoshiro256PlusPlus(streams[n]);
        var ids = Enumerable.Range(0, n).ToArray();
        for (int i = 0; i < options.Count; i++)
        {
            int chosen = i + random.NextInt(n - i);
            (ids[chosen], ids[i]) = (ids[i], ids[chosen]);
        }
        var index = new EuclideanNeighborhoodIndex(points, ids[..options.Count]);
        var nearest = new Neighbor[n][];
        Parallel.For(0, n, i => nearest[i] = index.Nearest(i, options.Nearest));

        var mass = new int[n];
        var kernelSum = new double[n];
        double width = options.Bandwidth;
        foreach (var row in nearest)
        {
            mass[row[0].Index]++;
            foreach (var landmark in row)
            {
                double z = 0.5 * landmark.Distance / width;
                kernelSum[landmark.Index] += Math.Exp(-z * z);
            }
        }

        var forward = new List<Entry>[n];
        var reverse = new List<Entry>[n];
        foreach (int anchor in ids[..options.Count]) reverse[anchor] = new();
        for (int i = 0; i < n; i++)
        {
            var row = nearest[i];
            var choices = forward[i] = new(row.Length);
            double min = row[0].Distance;
            double total = 0;
            foreach (var landmark in row)
            {
                int a = landmark.Index;
                if (mass[a] == 0) continue;
                // Subtract the nearest squared distance before exponentiating; the common
                // factor cancels in the row normalization of He et al., equation (4).
                double exponent = landmark.Distance == min ? 0 :
                    (0.5 * (landmark.Distance - min) / width) * (0.5 * (landmark.Distance + min) / width);
                double weight = Math.Exp(-exponent) * mass[a] / kernelSum[a];
                if (weight == 0) continue;
                total += weight;
                choices.Add(new(a, total));
            }
            double previous = 0;
            foreach (var entry in choices)
            {
                var column = reverse[entry.Index];
                double z = (entry.Cumulative - previous) / total;
                previous = entry.Cumulative;
                if (z > 0) column.Add(new(i, z + (column.Count == 0 ? 0 : column[^1].Cumulative)));
            }
        }

        var rows = new Neighbor[n][];
        Parallel.For(0, n, i =>
        {
            var rng = new Xoshiro256PlusPlus(streams[i]);
            var seen = new HashSet<int>();
            var row = new List<Neighbor>();
            for (int draw = 0; draw < options.DrawsPerPoint; draw++)
            {
                int a = Draw(forward[i], rng);
                int j = Draw(reverse[a], rng);
                if (i == j || !seen.Add(j)) continue;
                double sum = 0;
                for (int d = 0; d < points[i].Length; d++)
                {
                    double delta = points[i][d] - points[j][d];
                    sum += delta * delta;
                }
                double distance = Math.Sqrt(sum);
                if (distance > inner && distance < outer) row.Add(new Neighbor { Index = j, Distance = distance });
            }
            row.Sort(EuclideanNeighborhoodIndex.Compare);
            rows[i] = row.ToArray();
        });
        return AnnularPathFilter.Selection(rows);
    }

    private static int Draw(List<Entry> cdf, Xoshiro256PlusPlus rng)
    {
        double value = rng.NextDouble() * cdf[^1].Cumulative;
        int lo = 0, hi = cdf.Count - 1;
        while (lo < hi)
        {
            int mid = lo + (hi - lo) / 2;
            if (value < cdf[mid].Cumulative) hi = mid;
            else lo = mid + 1;
        }
        return cdf[lo].Index;
    }
}
