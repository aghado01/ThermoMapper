using System;
using System.Collections.Immutable;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;

namespace UserRepl.Commands;

public sealed record SweepRetentionSpec(ImmutableArray<string> EdgeStatistics)
{
    internal AccumulationSpec Apply(AccumulationSpec retention)
    {
        if (EdgeStatistics.IsDefault) throw new ArgumentException("retention requires edge_statistics.");
        foreach (string statistic in EdgeStatistics)
            retention = statistic switch
            {
                "fk_co_membership" => retention with { CoMembership = true },
                "bond_formation" => retention with { Affinities = true },
                "spin_agreement" => retention with { Alignments = true },
                _ => throw new ArgumentException($"Unknown retained edge statistic '{statistic}'.")
            };
        return retention;
    }
}
