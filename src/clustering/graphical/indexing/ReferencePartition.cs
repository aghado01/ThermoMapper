using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Text.Json.Serialization;
using Clustering.Primitives;
using Graphs.Primitives;

namespace Clustering.Graphical.Indexing;

/// <summary>Ordered, disjoint named memberships. Observations outside these sets can still receive votes.</summary>
public sealed class ReferencePartition : IEquatable<ReferencePartition>
{
    private readonly int[] _labels;
    internal ReadOnlySpan<int> Labels => _labels;
    public ImmutableArray<NamedMembership> References { get; }
    [JsonIgnore] public VertexDomain Domain => References[0].Membership.Domain;
    [JsonIgnore] public string Id { get; }

    public ReferencePartition(ImmutableArray<NamedMembership> references)
    {
        if (references.IsDefaultOrEmpty) throw new ArgumentException("Supply at least one named membership.");
        References = references;
        ArgumentNullException.ThrowIfNull(references[0]);
        _labels = new int[Domain.Count];
        Array.Fill(_labels, Assignment.Unassigned);
        var names = new HashSet<string>(StringComparer.Ordinal);
        for (int j = 0; j < references.Length; j++)
        {
            var reference = references[j];
            if (reference == null || reference.Membership.Domain != Domain || !names.Add(reference.Name))
                throw new ArgumentException("References must have distinct names in one observation domain.");
            foreach (int site in reference.Membership.Vertices)
            {
                if (_labels[site] != Assignment.Unassigned) throw new ArgumentException("Named memberships overlap.");
                _labels[site] = j;
            }
        }
        Id = Domain.Fingerprint("reference-partition-v1", w =>
        {
            foreach (var reference in references)
            {
                w.Write(reference.Name);
                w.Write(reference.Membership.Id);
            }
        });
    }

    /// <summary>Map each recognized candidate label to its reference ordinal by a strict majority of both sets.</summary>
    public Dictionary<int, int> Match(ReadOnlySpan<int> labels)
    {
        var matches = new Dictionary<int, int>();
        foreach (var cell in PartitionTransfer.Between(_labels, labels).Cells)
            if (cell.From >= 0 && cell.To >= 0 && cell.Count > cell.FromSize / 2 && cell.Count > cell.ToSize / 2)
                matches.Add(cell.To, cell.From);
        return matches;
    }

    public bool Equals(ReferencePartition? other) => other?.Id == Id;
    public override bool Equals(object? obj) => obj is ReferencePartition other && Equals(other);
    public override int GetHashCode() => StringComparer.Ordinal.GetHashCode(Id);
}

/// <summary>Counts per named group and per site. The last column of each site row counts unmatched draws.</summary>
public sealed record MembershipCounts(string ReferenceId, int Draws, int[] Recognized, int[] SiteCounts)
{
    public void Validate(int sites)
    {
        int k = Recognized.Length;
        if (ReferenceId.Length != 64 || Draws < 0 || k == 0 || k > sites || SiteCounts.LongLength != sites * (k + 1L))
            throw new ArgumentException("Invalid membership count dimensions.");
        foreach (int value in Recognized)
            if ((uint)value > Draws) throw new ArgumentException("Invalid group recognition count.");
        for (int site = 0, i = 0; site < sites; site++)
        {
            long total = 0;
            for (int j = 0; j <= k; j++, i++)
            {
                int count = SiteCounts[i];
                if ((uint)count > (j < k ? Recognized[j] : Draws))
                    throw new ArgumentException("Invalid per-site membership count.");
                total += count;
            }
            if (total != Draws) throw new ArgumentException("Site counts must sum to the number of scored draws.");
        }
    }
}

public sealed class MembershipCounter(ReferencePartition reference)
{
    private readonly int[] _recognized = new int[reference.References.Length];
    private readonly int[] _siteCounts = new int[checked(reference.Domain.Count * (reference.References.Length + 1))];
    private int _draws;

    public void Add(ReadOnlySpan<int> labels)
    {
        var matches = reference.Match(labels);
        _draws = checked(_draws + 1);
        foreach (int ordinal in matches.Values) _recognized[ordinal]++;
        for (int i = 0; i < labels.Length; i++)
        {
            int column = matches.GetValueOrDefault(labels[i], _recognized.Length);
            _siteCounts[i * (_recognized.Length + 1) + column]++;
        }
    }

    public MembershipCounts Snapshot() => new(reference.Id, _draws, (int[])_recognized.Clone(), (int[])_siteCounts.Clone());

    public void Clear()
    {
        _draws = 0;
        Array.Clear(_recognized);
        Array.Clear(_siteCounts);
    }

    public void Restore(MembershipCounts counts)
    {
        counts.Validate(reference.Domain.Count);
        if (counts.ReferenceId != reference.Id || counts.Recognized.Length != _recognized.Length)
            throw new ArgumentException("Counts belong to a different reference partition.");
        counts.Recognized.CopyTo(_recognized, 0);
        counts.SiteCounts.CopyTo(_siteCounts, 0);
        _draws = counts.Draws;
    }
}
