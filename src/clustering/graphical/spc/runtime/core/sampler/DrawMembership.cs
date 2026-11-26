using System;
using System.Collections.Immutable;
using System.IO;
using System.Text.Json.Serialization;
using Clustering.Graphical.Indexing;
using Graphs.Primitives;

namespace Clustering.Graphical.SPC.Runtime.Core.Sampler;

[JsonConverter(typeof(JsonStringEnumConverter<DrawPartitionKind>))]
public enum DrawPartitionKind
{
    [JsonStringEnumMemberName("connected_colors")] ConnectedColors = 1,
    [JsonStringEnumMemberName("fk_components")] FkComponents = 2
}

/// <summary>Score measured draws 0, Every, 2*Every, ... against one frozen reference family.</summary>
public sealed record DrawMembershipSpec(DrawPartitionKind Partition, [property: JsonIgnore] ReferencePartition Reference, int Every = 1)
{
    public ImmutableArray<NamedMembership> References => Reference.References;

    [JsonConstructor]
    public DrawMembershipSpec(DrawPartitionKind partition, ImmutableArray<NamedMembership> references, int every = 1)
        : this(partition, new ReferencePartition(references), every) { }

    internal void Validate(int sites)
    {
        if (!Enum.IsDefined(Partition) || Every <= 0 || Reference == null || Reference.Domain.Count != sites)
            throw new ArgumentException("Draw membership requires a partition kind, a positive stride and references in the graph's observation domain.");
    }

    public void RequireDomain(VertexDomain domain)
    {
        Validate(domain.Count);
        if (domain != Reference.Domain) throw new ArgumentException("Draw membership references differ from the dataset or row order.");
    }
}

/// <summary>The count matrix is site-major in frozen reference order with unmatched last.</summary>
public sealed record DrawMembershipResult(DrawPartitionKind Partition, int Every, MembershipCounts Counts)
{
    internal void Validate(int sites, int measuredDraws)
    {
        if (!Enum.IsDefined(Partition) || Every <= 0 || measuredDraws < 0 ||
            Counts.Draws != (measuredDraws + (long)Every - 1) / Every)
            throw new InvalidDataException("Draw membership disagrees with the measured draw schedule.");
        Counts.Validate(sites);
    }

    internal static void Check(DrawMembershipSpec? spec, Accumulator frame)
    {
        var saved = frame.DrawMembership;
        if (spec == null && saved == null) return;
        if (spec == null || saved == null || saved.Partition != spec.Partition || saved.Every != spec.Every ||
            saved.Counts.ReferenceId != spec.Reference.Id || saved.Counts.Recognized.Length != spec.Reference.References.Length)
            throw new InvalidDataException("Checkpoint draw membership differs from the requested references, representation or stride.");
        saved.Validate(frame.Spins.Length, frame.DrawCount);
    }
}

internal sealed class DrawMembershipReducer
{
    private readonly CsrGraph _graph;
    private readonly DrawMembershipSpec _spec;
    private readonly MembershipCounter _counter;
    private readonly int[] _labels;
    private readonly UnionFind? _colors;
    internal DrawMembershipSpec Spec => _spec;

    internal DrawMembershipReducer(CsrGraph graph, DrawMembershipSpec spec)
    {
        spec.Validate(graph.NodeCount);
        _graph = graph;
        _spec = spec;
        _counter = new(spec.Reference);
        _labels = new int[graph.NodeCount];
        if (spec.Partition == DrawPartitionKind.ConnectedColors) _colors = new(graph.NodeCount);
    }

    internal void Observe(int index, ReadOnlySpan<int> spins, UnionFind fk)
    {
        if (index % _spec.Every != 0) return;
        if (_colors != null) AddColors(spins);
        else AddComponents(fk);
    }

    private void AddColors(ReadOnlySpan<int> spins)
    {
        var components = _colors!;
        components.Reset();
        for (int i = 0; i < spins.Length; i++)
            for (int e = _graph.RowPointers[i]; e < _graph.RowPointers[i + 1]; e++)
            {
                int j = _graph.Targets[e];
                if (j > i && spins[i] == spins[j]) components.Union(i, j);
            }
        AddComponents(components);
    }

    private void AddComponents(UnionFind components)
    {
        for (int i = 0; i < _labels.Length; i++) _labels[i] = components.Find(i);
        _counter.Add(_labels);
    }

    internal void Clear() => _counter.Clear();
    internal void Restore(DrawMembershipResult result) => _counter.Restore(result.Counts);
    internal DrawMembershipResult Snapshot() => new(_spec.Partition, _spec.Every, _counter.Snapshot());

    internal DrawMembershipResult Replay(Accumulator frame)
    {
        int n = _graph.NodeCount;
        int retainedEvery = _colors == null ? frame.PartitionEvery : frame.SpinsEvery;
        Array? kept = _colors == null ? (Array?)frame.KeptPartitions : frame.KeptSpins;
        if (frame.Spins.Length != n || kept == null || retainedEvery <= 0 || _spec.Every % retainedEvery != 0 ||
            kept.LongLength != ((frame.DrawCount + (long)retainedEvery - 1) / retainedEvery) * n)
            throw new InvalidDataException($"Requested {_spec.Partition} draws every {_spec.Every}. Checkpoint retention stride is {retainedEvery}.");
        Clear();
        for (long index = 0; index < frame.DrawCount; index += _spec.Every)
        {
            int offset = checked((int)(index / retainedEvery * n));
            if (_colors == null) _counter.Add(frame.KeptPartitions.AsSpan(offset, n));
            else
            {
                // The colors are consumed before AddComponents reuses the label buffer.
                for (int i = 0; i < n; i++) _labels[i] = frame.KeptSpins![offset + i];
                AddColors(_labels);
            }
        }
        return Snapshot();
    }
}
