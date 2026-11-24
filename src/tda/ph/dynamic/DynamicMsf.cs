#nullable enable
using System;
using System.Collections.Generic;

namespace TDA.Ph.Dynamic;

/// <summary>
/// Fully-dynamic minimum spanning forest with a max-edge-weight path query — the structure §4.1 of
/// Dey–Hou uses for H1 graph-zigzag (Z5c). Distinct integer edge weights (the zigzag's add-steps).
/// <para>The MSF itself is held twice: an <see cref="EulerTourTree"/> for connectivity / tree size /
/// enumeration of the smaller side, and a <see cref="LinkCutTree"/> for <see cref="PathMax"/>. Non-tree
/// edges sit in per-vertex weighted adjacency; vertices incident to one are ETT-marked. <see cref="Insert"/>
/// adds a tree edge if it joins two components, else compares the new weight against the heaviest edge
/// on the cycle and swaps if lighter (kept general, though the zigzag inserts in increasing weight so a
/// connecting edge is always non-tree). <see cref="Delete"/> of a tree edge reconnects with the
/// <i>minimum</i>-weight crossing non-tree edge, found by scanning the smaller side's marked vertices.
/// Pure, integer-id; internal to <c>TDA.Ph</c>.</para>
/// </summary>
internal sealed class DynamicMsf
{
    readonly EulerTourTree _tree;
    readonly LinkCutTree _lct;
    readonly Dictionary<int, HashSet<(int Neighbor, int Weight)>> _nonTree = new(); // x -> incident non-tree edges
    readonly HashSet<int> _treeWeights = new();                                     // weights currently in the MSF
    readonly Dictionary<int, (int U, int V)> _endpoints = new();                    // weight -> canonical (min, max)

    public DynamicMsf(int n)
    {
        _tree = new EulerTourTree(Math.Max(1, n));
        _lct = new LinkCutTree(Math.Max(1, n));
    }

    static (int U, int V) Key(int u, int v) => u < v ? (u, v) : (v, u);

    public bool Connected(int u, int v) => u == v || _tree.Connected(u, v);

    /// <summary>Max edge weight on the u–v MSF path (caller ensures they are connected).</summary>
    public int PathMax(int u, int v) => _lct.PathMax(u, v);

    /// <summary>Weights of the edges on the u–v MSF path (caller ensures they are connected). With the
    /// zigzag's distinct add-step weights, each maps back to a unique edge.</summary>
    public List<int> PathEdgeWeights(int u, int v) => _lct.PathEdgeWeights(u, v);

    HashSet<(int Neighbor, int Weight)> Bag(int x)
    {
        if (!_nonTree.TryGetValue(x, out var set)) { set = new HashSet<(int Neighbor, int Weight)>(); _nonTree[x] = set; }
        return set;
    }

    void Mark(int x) => _tree.SetVertexMark(x, _nonTree.TryGetValue(x, out var set) && set.Count > 0);

    void AddNonTree(int u, int v, int w) { Bag(u).Add((v, w)); Bag(v).Add((u, w)); Mark(u); Mark(v); }

    void RemoveNonTree(int u, int v, int w)
    {
        if (_nonTree.TryGetValue(u, out var du)) du.Remove((v, w));
        if (_nonTree.TryGetValue(v, out var dv)) dv.Remove((u, w));
        Mark(u); Mark(v);
    }

    void AddTree(int u, int v, int w)
    {
        _tree.Link(u, v); _lct.LinkEdge(u, v, w);
        _treeWeights.Add(w);
    }

    void RemoveTree(int u, int v, int w)
    {
        _tree.Cut(u, v); _lct.CutEdge(u, v);
        _treeWeights.Remove(w);
    }

    public void Insert(int u, int v, int w)
    {
        var (lo, hi) = Key(u, v);
        _endpoints[w] = (lo, hi);
        if (lo == hi) return; // Self-loop never enters a spanning forest.

        if (!_tree.Connected(lo, hi)) { AddTree(lo, hi, w); return; }
        int heaviest = _lct.PathMax(lo, hi);
        if (w < heaviest)
        {
            var (mu, mv) = _endpoints[heaviest];
            RemoveTree(mu, mv, heaviest);
            AddNonTree(mu, mv, heaviest);
            AddTree(lo, hi, w);
        }
        else AddNonTree(lo, hi, w);
    }

    /// <summary>Deletes the specific edge identified by its unique weight <paramref name="w"/> (multigraph- and self-loop-safe).</summary>
    public void DeleteEdge(int w)
    {
        var (u, v) = _endpoints[w];
        _endpoints.Remove(w);
        if (u == v) return;

        if (!_treeWeights.Contains(w)) { RemoveNonTree(u, v, w); return; }

        RemoveTree(u, v, w);
        // Reconnect with the minimum-weight non-tree edge crossing the cut (scan the smaller side).
        int a = _tree.TreeSize(u) <= _tree.TreeSize(v) ? u : v;
        int bestU = -1, bestV = -1, bestW = int.MaxValue;
        foreach (int x in _tree.CollectMarkedVertices(a))
        {
            if (!_nonTree.TryGetValue(x, out var dx)) continue;
            foreach (var (neighbor, nw) in dx)
                if (!_tree.Connected(x, neighbor) && nw < bestW) { bestW = nw; bestU = x; bestV = neighbor; }
        }
        if (bestU >= 0)
        {
            var (blo, bhi) = Key(bestU, bestV);
            RemoveNonTree(blo, bhi, bestW);
            AddTree(blo, bhi, bestW);
        }
    }

    /// <summary>Deletes an edge between <paramref name="u"/> and <paramref name="v"/> (the lightest live instance if parallel edges exist).</summary>
    public void Delete(int u, int v)
    {
        var (lo, hi) = Key(u, v);
        int chosenW = int.MaxValue;
        bool found = false;

        if (lo == hi)
        {
            foreach (var (w, ep) in _endpoints)
                if (ep == (lo, hi) && (!found || w < chosenW)) { chosenW = w; found = true; }
        }
        else
        {
            foreach (int tw in _treeWeights)
                if (_endpoints[tw] == (lo, hi) && (!found || tw < chosenW)) { chosenW = tw; found = true; }

            if (_nonTree.TryGetValue(lo, out var bag))
                foreach (var (neighbor, nw) in bag)
                    if (neighbor == hi && (!found || nw < chosenW)) { chosenW = nw; found = true; }
        }

        if (!found)
            throw new KeyNotFoundException($"No live edge between {u} and {v}.");

        DeleteEdge(chosenW);
    }
}
