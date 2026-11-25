using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Linq;

namespace Graphs.Primitives;

public sealed record VertexAddress(string TreeId, ImmutableArray<string> Prefixes);

/// <summary>An oriented binary partition of all or some original vertices. Each subtree occupies a contiguous leaf range.</summary>
public sealed class FrozenPartitionTree
{
    public VertexDomain Domain { get; }
    public ImmutableArray<int> LeafOrder { get; }
    /// <summary>Number of leaves in the left child of each internal node, in preorder.</summary>
    public ImmutableArray<int> LeftSizes { get; }
    public string Id { get; }
    private readonly Dictionary<int, int> _positions;

    public FrozenPartitionTree(VertexDomain domain, ImmutableArray<int> leafOrder, ImmutableArray<int> leftSizes, string? id = null)
    {
        ArgumentNullException.ThrowIfNull(domain);
        if (leafOrder.IsDefaultOrEmpty || leftSizes.IsDefault || leftSizes.Length != leafOrder.Length - 1)
            throw new ArgumentException("A tree requires one fewer split than leaves.");
        Domain = domain;
        LeafOrder = leafOrder;
        LeftSizes = leftSizes;
        _positions = new(leafOrder.Length);
        for (int i = 0; i < leafOrder.Length; i++)
            if ((uint)leafOrder[i] >= domain.Count || !_positions.TryAdd(leafOrder[i], i))
                throw new ArgumentException("Tree leaves must be distinct vertices of the domain.");

        var pending = new Stack<Node>();
        pending.Push(Root);
        while (pending.TryPop(out var node))
        {
            if (node.Length == 1) continue;
            var (left, right) = Children(node);
            pending.Push(right);
            pending.Push(left);
        }
        Id = domain.Fingerprint("binary-vertex-tree-v1", w =>
        {
            w.Write(leafOrder.Length);
            foreach (int v in leafOrder) w.Write(v);
            foreach (int n in leftSizes) w.Write(n);
        });
        if (id != null && id != Id) throw new ArgumentException("The recorded tree digest differs from its layout.");
    }

    private readonly record struct Node(int Start, int Length, int Split);
    private Node Root => new(0, LeafOrder.Length, 0);

    private (Node Left, Node Right) Children(Node node)
    {
        int left = LeftSizes[node.Split];
        if (left <= 0 || left >= node.Length) throw new ArgumentException("Invalid subtree split.");
        return (new(node.Start, left, node.Split + 1),
            new(node.Start + left, node.Length - left, node.Split + left));
    }

    /// <summary>Return the maximal completely occupied prefixes, in left-to-right order. The empty string denotes the root.</summary>
    public VertexAddress Encode(IEnumerable<int> vertices)
    {
        var counts = new int[LeafOrder.Length + 1];
        foreach (int v in vertices)
        {
            if (!_positions.TryGetValue(v, out int p) || counts[p + 1] != 0)
                throw new ArgumentException("Expected distinct vertices within this tree's scope.");
            counts[p + 1] = 1;
        }
        for (int i = 1; i < counts.Length; i++) counts[i] += counts[i - 1];
        var prefixes = ImmutableArray.CreateBuilder<string>();
        var pending = new Stack<(Node Node, string Prefix)>();
        pending.Push((Root, ""));
        while (pending.TryPop(out var item))
        {
            var (node, prefix) = item;
            int count = counts[node.Start + node.Length] - counts[node.Start];
            if (count == 0) continue;
            if (count == node.Length) prefixes.Add(prefix);
            else
            {
                var (left, right) = Children(node);
                pending.Push((right, prefix + "1"));
                pending.Push((left, prefix + "0"));
            }
        }
        return new(Id, prefixes.ToImmutable());
    }

    public ImmutableArray<int> Decode(VertexAddress address)
    {
        if (address.TreeId != Id || address.Prefixes.IsDefault)
            throw new ArgumentException("The address must belong to this tree.");
        var members = new SortedSet<int>();
        foreach (string prefix in address.Prefixes)
        {
            ArgumentNullException.ThrowIfNull(prefix);
            var node = Root;
            foreach (char bit in prefix)
            {
                if (node.Length == 1 || bit is not ('0' or '1')) throw new ArgumentException("Invalid vertex prefix.");
                var (left, right) = Children(node);
                node = bit == '0' ? left : right;
            }
            for (int i = node.Start; i < node.Start + node.Length; i++)
                if (!members.Add(LeafOrder[i])) throw new ArgumentException("Overlapping vertex prefixes.");
        }
        return [.. members];
    }
}
