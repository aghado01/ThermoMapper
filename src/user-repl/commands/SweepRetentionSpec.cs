using System;
using System.Collections.Immutable;
using System.Text.Json.Serialization;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;

namespace UserRepl.Commands;

public sealed record SweepRetentionSpec(
    [property: JsonIgnore(Condition = JsonIgnoreCondition.WhenWritingDefault)] ImmutableArray<string> EdgeStatistics = default,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.WhenWritingNull)] DrawMembershipSpec? DrawMembership = null)
{
    internal AccumulationSpec Apply(AccumulationSpec retention)
    {
        if (EdgeStatistics.IsDefault && DrawMembership == null) throw new ArgumentException("Declare edge_statistics or draw_membership.");
        if (DrawMembership != null) retention = retention with { DrawMembership = DrawMembership };
        foreach (string statistic in EdgeStatistics.IsDefault ? ImmutableArray<string>.Empty : EdgeStatistics)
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
