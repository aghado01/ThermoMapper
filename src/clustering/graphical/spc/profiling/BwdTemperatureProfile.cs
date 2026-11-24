using System;
using System.Collections.Generic;
using System.Linq;
using Clustering.Dendrograms;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Primitives;
using Graphs.Models.Potts.Observables;
using Graphs.Primitives;

namespace Clustering.Graphical.SPC.Profiling;

/// <summary>One raw temperature cut and the magnetic susceptibility density χT/N of the same measured draws.
/// Cluster labels are local to the cut. Sizes are in descending order.</summary>
public sealed record BwdTemperatureLevel(double Temperature, long Draws, double SusceptibilityDensity,
    Assignment Partition, IReadOnlyList<int> RankedSizes);

/// <summary>The paired measurements in Blatt, Wiseman and Domany (1997), Figs. 7 and 9.</summary>
public static class BwdTemperatureProfile
{
    public static IReadOnlyList<BwdTemperatureLevel> Build(CsrGraph graph, IReadOnlyList<Accumulator> frames,
        double theta = 0.5, bool peripheralCapture = true)
    {
        ArgumentNullException.ThrowIfNull(frames);
        if (frames.Count == 0) throw new ArgumentException("Expected measured sweep frames.", nameof(frames));
        if (!(theta >= 0 && theta <= 1)) throw new ArgumentOutOfRangeException(nameof(theta));

        int q = frames[0].Q;
        if (q < 2) throw new ArgumentException("Potts q must be at least two.", nameof(frames));
        var levels = new List<BwdTemperatureLevel>();
        foreach (var group in frames.GroupBy(f => f.Temperature).OrderBy(g => g.Key))
        {
            if (!(double.IsFinite(group.Key) && group.Key > 0) ||
                group.Any(f => f.Spins.Length != graph.NodeCount || f.DrawCount <= 0))
                throw new ArgumentException("Each frame must contain measured draws on the supplied graph.", nameof(frames));
            double[] correlations = SweepEdgeCurves.PoolAtTemperature(group, group.Key, q);
            if (correlations.Length != graph.Targets.Length)
                throw new ArgumentException("Co-membership slots must match the supplied CSR graph.", nameof(frames));
            var partition = AffinityThreshold.Connect(graph, correlations, theta, peripheralCapture);
            long draws = group.Sum(f => (long)f.DrawCount);
            double density = Magnetization.Reduce(group.Sum(f => f.RunningSumMag),
                group.Sum(f => f.RunningSumMagSq), draws).Variance;
            int[] sizes = new int[partition.Count];
            foreach (int label in partition.Labels) sizes[label]++;
            Array.Sort(sizes);
            Array.Reverse(sizes);
            levels.Add(new(group.Key, draws, density, partition, sizes));
        }
        return levels;
    }
}
