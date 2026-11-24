using System;
using System.Collections.Generic;
using System.Linq;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;

namespace Clustering.Graphical.SPC.Profiling;

/// <summary>The named response supplied to the plateau detector and chosen-temperature criteria.</summary>
public sealed record AnalyzerSeries(string Name, string Expression)
{
    public static AnalyzerSeries For(SusceptibilityKind kind) => kind switch
    {
        SusceptibilityKind.FkCluster => new("SusceptibilityFkCluster", "chi_fk"),
        SusceptibilityKind.FkReduced => new("SusceptibilityFkReduced", "chi_fk_reduced"),
        SusceptibilityKind.Magnetization => new("SusceptibilityMagnetization", "chi_m"),
        SusceptibilityKind.MagnetizationVariance => new("MagnetizationVariance", "chi_m * T / N"),
        _ => throw new ArgumentOutOfRangeException(nameof(kind))
    };

    internal double[] Evaluate(IEnumerable<Accumulator> frames)
    {
        var formula = new SweepFormula(Expression);
        return frames.GroupBy(f => f.Temperature).OrderBy(g => g.Key).Select(group =>
        {
            var sums = group.OrderBy(f => f.ReplicaIndex).Aggregate(default(SweepScalarSums), (total, f) => total + SweepScalarSums.From(f));
            int sites = group.First().Spins.Length;
            double value = formula.Evaluate(sums.Reduce(group.Sum(f => (long)f.DrawCount), sites), group.Key, sites);
            if (!double.IsFinite(value))
                throw new ArgumentException($"Analyzer series '{Name}' is non-finite at T={group.Key:R}.");
            return value;
        }).ToArray();
    }
}
