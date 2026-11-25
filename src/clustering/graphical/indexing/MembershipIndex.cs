using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Linq;
using Clustering.Primitives;
using Graphs.Primitives;

namespace Clustering.Graphical.Indexing;

/// <summary>Exact membership of one nonempty set in its original vertex domain.</summary>
public sealed class ClusterMembership
{
    public VertexDomain Domain { get; }
    public ImmutableArray<int> Vertices { get; }
    public string Id { get; }

    public ClusterMembership(VertexDomain domain, ImmutableArray<int> vertices, string? id = null)
    {
        ArgumentNullException.ThrowIfNull(domain);
        if (vertices.IsDefaultOrEmpty) throw new ArgumentException("A cluster must contain at least one vertex.");
        Domain = domain;
        Vertices = vertices.Sort();
        int previous = -1;
        foreach (int v in Vertices)
        {
            if ((uint)v >= domain.Count || v == previous)
                throw new ArgumentException("Membership requires distinct vertices within the domain.");
            previous = v;
        }
        Id = domain.Fingerprint("cluster-membership-v1", w =>
        {
            foreach (int v in Vertices) w.Write(v);
        });
        if (id != null && id != Id) throw new ArgumentException("The recorded membership digest differs from its vertices.");
    }

    public VertexAddress Address(FrozenPartitionTree tree)
    {
        if (tree.Domain != Domain) throw new ArgumentException("Tree and membership have different vertex domains.");
        return tree.Encode(Vertices);
    }
}

/// <summary>A portable alias with its exact observations, independent of revision and source labels.</summary>
public sealed record NamedMembership
{
    public string Name { get; }
    public ClusterMembership Membership { get; }

    public NamedMembership(string name, ClusterMembership membership)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(name);
        ArgumentNullException.ThrowIfNull(membership);
        Name = name;
        Membership = membership;
    }
}

public sealed record PartitionObservation<T>(T Source, Assignment Assignment);
public sealed record MembershipOccurrence<T>(T Source, int Label, ClusterMembership Membership);

/// <summary>A measured partition, including a cut for which every observation was unassigned.</summary>
public sealed class IndexedPartition<T>
{
    public T Source { get; }
    public VertexDomain Domain { get; }
    public ImmutableArray<MembershipOccurrence<T>> Clusters { get; }
    internal ImmutableArray<int> Labels { get; }

    internal IndexedPartition(T source, VertexDomain domain, ImmutableArray<MembershipOccurrence<T>> clusters, int[] labels)
    {
        Source = source;
        Domain = domain;
        Clusters = clusters;
        Labels = [.. labels];
    }

    public PartitionTransfer TransfersTo(IndexedPartition<T> target)
    {
        if (target.Domain != Domain) throw new ArgumentException("Align the observations before comparing partitions.");
        return PartitionTransfer.Between(Labels.AsSpan(), target.Labels.AsSpan());
    }
}

public sealed record MembershipMatch<T>(MembershipOccurrence<T> Occurrence, int Intersection, int ReferenceSize)
{
    public int CandidateSize => Occurrence.Membership.Vertices.Length;
    public double ReferenceFraction => (double)Intersection / ReferenceSize;
    public double CandidateFraction => (double)Intersection / CandidateSize;
    public double Jaccard => Intersection / ((double)ReferenceSize + CandidateSize - Intersection);
    public bool ContainsReference => Intersection == ReferenceSize;
    public bool WithinReference => Intersection == CandidateSize;
}

/// <summary>Indexes partitions over one vertex order. The caller owns each occurrence's measurement provenance and axis.</summary>
public sealed class MembershipIndex<T>
{
    public VertexDomain Domain { get; }
    public ImmutableArray<MembershipOccurrence<T>> Occurrences { get; }
    public ImmutableArray<IndexedPartition<T>> Partitions { get; }
    private readonly ILookup<string, MembershipOccurrence<T>> _byId;

    public MembershipIndex(VertexDomain domain, IEnumerable<PartitionObservation<T>> partitions)
    {
        ArgumentNullException.ThrowIfNull(domain);
        Domain = domain;
        var entries = ImmutableArray.CreateBuilder<MembershipOccurrence<T>>();
        var levels = ImmutableArray.CreateBuilder<IndexedPartition<T>>();
        var distinct = new Dictionary<ImmutableArray<int>, ClusterMembership>(new MemberComparer());
        var digests = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (source, assignment) in partitions)
        {
            if (assignment.PointCount != domain.Count || assignment.Count < 0 || assignment.Count > domain.Count)
                throw new ArgumentException("Partition size or label count is inconsistent with its domain.");
            var clusters = ImmutableArray.CreateBuilder<MembershipOccurrence<T>>();
            foreach (var group in assignment.Assigned.GroupBy(item => item.Label))
            {
                if ((uint)group.Key >= assignment.Count) throw new ArgumentException("Invalid assigned label.");
                var vertices = group.Select(item => item.Index).ToImmutableArray();
                if (!distinct.TryGetValue(vertices, out var membership))
                {
                    membership = new(domain, vertices);
                    if (!digests.Add(membership.Id)) throw new InvalidOperationException("Membership digest collision.");
                    distinct.Add(vertices, membership);
                }
                clusters.Add(new(source, group.Key, membership));
            }
            var measured = clusters.ToImmutable();
            entries.AddRange(measured);
            levels.Add(new(source, domain, measured, assignment.Labels));
        }
        Partitions = levels.ToImmutable();
        Occurrences = entries.ToImmutable();
        _byId = Occurrences.ToLookup(o => o.Membership.Id, StringComparer.Ordinal);
    }

    private sealed class MemberComparer : IEqualityComparer<ImmutableArray<int>>
    {
        public bool Equals(ImmutableArray<int> a, ImmutableArray<int> b) => a.AsSpan().SequenceEqual(b.AsSpan());
        public int GetHashCode(ImmutableArray<int> a)
        {
            var hash = new HashCode();
            foreach (int v in a) hash.Add(v);
            return hash.ToHashCode();
        }
    }

    public IEnumerable<MembershipOccurrence<T>> Recurrences(ClusterMembership reference)
    {
        RequireDomain(reference);
        return _byId[reference.Id].Where(o => o.Membership.Vertices.AsSpan().SequenceEqual(reference.Vertices.AsSpan()));
    }

    /// <summary>All positive intersections, including both directions of containment and all tied candidates.</summary>
    public IEnumerable<MembershipMatch<T>> Overlaps(ClusterMembership reference)
    {
        RequireDomain(reference);
        var members = new bool[Domain.Count];
        foreach (int v in reference.Vertices) members[v] = true;
        foreach (var group in _byId)
        {
            int count = group.First().Membership.Vertices.Count(v => members[v]);
            if (count > 0)
                foreach (var occurrence in group) yield return new(occurrence, count, reference.Vertices.Length);
        }
    }

    private void RequireDomain(ClusterMembership reference)
    {
        if (reference.Domain != Domain) throw new ArgumentException("Align the observations before comparing vertex domains.");
    }
}
