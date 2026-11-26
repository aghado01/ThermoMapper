#nullable enable
using System;
using System.Collections.Generic;
using Graphs.Primitives;
using Graphs.Spectral;
using Maths.Topology;

namespace TDA.Ph;

/// <summary>
/// Graph-backed Vietoris–Rips filtration without materializing <see cref="Simplex"/> heap objects
/// or upfront cofacet tables. Packs simplex metadata into flat contiguous arrays across arbitrary
/// <c>maxDimension</c> and enumerates boundaries and coboundaries lazily on demand via sorted
/// neighbor-list intersections.
/// </summary>
public sealed class LazyRipsFiltration : IFiltration
{
    private readonly record struct RawSimplex(double Birth, byte Dim, long Key, int RawVertexOffset);

    public string Label { get; }
    public bool EmergentPairs => false;
    public int Count => _births.Length;

    private readonly int _maxDimension;
    private readonly int[][] _sortedAdj;
    private readonly double[] _births;
    private readonly byte[] _dims;
    private readonly int[] _vertexOffsets;
    private readonly int[] _vertexPool;
    private readonly Dictionary<long, int> _index;

    public LazyRipsFiltration(CsrGraph graph, FiltrationWeights weights, string label = "LazyRips")
        : this(graph, weights, maxDimension: 2, label)
    {
    }

    public LazyRipsFiltration(CsrGraph graph, FiltrationWeights weights, int maxDimension, string label = "LazyRips")
    {
        ArgumentNullException.ThrowIfNull(weights);
        if (maxDimension < 0 || maxDimension > 126)
            throw new ArgumentOutOfRangeException(nameof(maxDimension), "Max dimension must be in [0, 126].");

        Label = label;
        _maxDimension = maxDimension;

        Dictionary<(int Lo, int Hi), double> edgeWeights = ResolveEdgeWeights(graph, weights);
        int n = graph.NodeCount;
        _sortedAdj = BuildSortedAdjacency(n, edgeWeights);

        int initialSimplexCap = n + (maxDimension >= 1 ? edgeWeights.Count : 0);
        var discovered = new List<RawSimplex>(initialSimplexCap);
        var rawVertices = new List<int>(n + (maxDimension >= 1 ? edgeWeights.Count * 2 : 0));

        Span<int> pairBuf = stackalloc int[2];
        for (int i = 0; i < n; i++)
        {
            pairBuf[0] = i;
            long key = CombinatorialIndex.PackKey(0, pairBuf.Slice(0, 1));
            int off = rawVertices.Count;
            rawVertices.Add(i);
            discovered.Add(new RawSimplex(0.0, 0, key, off));
        }

        if (maxDimension >= 1)
        {
            foreach (var ((lo, hi), w) in edgeWeights)
            {
                pairBuf[0] = lo;
                pairBuf[1] = hi;
                long key = CombinatorialIndex.PackKey(1, pairBuf);
                int off = rawVertices.Count;
                rawVertices.Add(lo);
                rawVertices.Add(hi);
                discovered.Add(new RawSimplex(w, 1, key, off));
            }
        }

        for (int dim = 2; dim <= maxDimension; dim++)
        {
            int[] cliques = dim == 2 ? FlagComplex.Triangles(graph) : FlagComplex.Cliques(graph, dim);
            if (cliques.Length == 0)
                break;

            int stride = dim + 1;
            ReadOnlySpan<int> cliqueSpan = cliques.AsSpan();
            for (int offset = 0; offset < cliqueSpan.Length; offset += stride)
            {
                ReadOnlySpan<int> verts = cliqueSpan.Slice(offset, stride);
                double birth = 0.0;
                for (int a = 0; a < stride; a++)
                {
                    int va = verts[a];
                    for (int b = a + 1; b < stride; b++)
                    {
                        double w = edgeWeights[(va, verts[b])];
                        if (w > birth) birth = w;
                    }
                }

                long key = CombinatorialIndex.PackKey(dim, verts);
                int poolOff = rawVertices.Count;
                for (int k = 0; k < stride; k++)
                    rawVertices.Add(verts[k]);
                discovered.Add(new RawSimplex(birth, (byte)dim, key, poolOff));
            }
        }

        RawSimplex[] sorted = discovered.ToArray();
        Array.Sort(sorted, static (a, b) =>
        {
            int cmp = a.Birth.CompareTo(b.Birth);
            return cmp != 0 ? cmp : a.Key.CompareTo(b.Key);
        });

        int count = sorted.Length;
        _births = new double[count];
        _dims = new byte[count];
        _vertexOffsets = new int[count + 1];
        _vertexPool = new int[rawVertices.Count];
        _index = new Dictionary<long, int>(count);

        int writePos = 0;
        for (int i = 0; i < count; i++)
        {
            RawSimplex s = sorted[i];
            _births[i] = s.Birth;
            _dims[i] = s.Dim;
            _vertexOffsets[i] = writePos;
            _index[s.Key] = i;

            int len = s.Dim + 1;
            int srcOff = s.RawVertexOffset;
            for (int k = 0; k < len; k++)
                _vertexPool[writePos++] = rawVertices[srcOff + k];
        }
        _vertexOffsets[count] = writePos;
    }

    public int GetDimension(int simplexIndex) => _dims[simplexIndex];

    public double GetBirth(int simplexIndex) => _births[simplexIndex];

    public ReadOnlySpan<int> GetVertices(int simplexIndex) =>
        _vertexPool.AsSpan(_vertexOffsets[simplexIndex], _dims[simplexIndex] + 1);

    public int[] GetBoundaryIndices(int simplexIndex)
    {
        ReadOnlySpan<int> v = GetVertices(simplexIndex);
        if (v.Length <= 1)
            return Array.Empty<int>();

        int faceLen = v.Length - 1;
        int faceDim = faceLen - 1;
        Span<int> face = faceLen <= 64 ? stackalloc int[faceLen] : new int[faceLen];
        var result = new int[v.Length];

        for (int k = 0; k < v.Length; k++)
        {
            if (k > 0)
                v.Slice(0, k).CopyTo(face.Slice(0, k));
            if (k + 1 < v.Length)
                v.Slice(k + 1).CopyTo(face.Slice(k));

            result[k] = _index[CombinatorialIndex.PackKey(faceDim, face)];
        }

        return result;
    }

    public int[] GetCoboundaryIndices(int simplexIndex)
    {
        int dim = _dims[simplexIndex];
        if (dim >= _maxDimension)
            return Array.Empty<int>();

        ReadOnlySpan<int> v = GetVertices(simplexIndex);
        if (dim == 0)
        {
            int u = v[0];
            int[] nbrs = _sortedAdj[u];
            if (nbrs.Length == 0)
                return Array.Empty<int>();

            var edgeCofacets = new int[nbrs.Length];
            Span<int> edgeVerts = stackalloc int[2];
            for (int m = 0; m < nbrs.Length; m++)
            {
                int w = nbrs[m];
                edgeVerts[0] = u < w ? u : w;
                edgeVerts[1] = u < w ? w : u;
                edgeCofacets[m] = _index[CombinatorialIndex.PackKey(1, edgeVerts)];
            }

            Array.Sort(edgeCofacets);
            Array.Reverse(edgeCofacets);
            return edgeCofacets;
        }

        // Find lowest-degree vertex to bound the common-neighbor buffer tightly.
        int pivot = 0;
        int minDeg = _sortedAdj[v[0]].Length;
        for (int r = 1; r < v.Length; r++)
        {
            int deg = _sortedAdj[v[r]].Length;
            if (deg < minDeg)
            {
                minDeg = deg;
                pivot = r;
            }
        }

        if (minDeg == 0)
            return Array.Empty<int>();

        Span<int> common = minDeg <= 256 ? stackalloc int[minDeg] : new int[minDeg];
        int otherFirst = pivot == 0 ? 1 : 0;
        int candCount = IntersectSorted(_sortedAdj[v[pivot]], _sortedAdj[v[otherFirst]], common);
        if (candCount == 0)
            return Array.Empty<int>();

        for (int r = 0; r < v.Length; r++)
        {
            if (r == pivot || r == otherFirst)
                continue;

            candCount = FilterIntersectionInPlace(common.Slice(0, candCount), _sortedAdj[v[r]]);
            if (candCount == 0)
                return Array.Empty<int>();
        }

        var cofacets = new int[candCount];
        int cofaceLen = dim + 2;
        int cofaceDim = dim + 1;
        Span<int> cofaceVerts = cofaceLen <= 64 ? stackalloc int[cofaceLen] : new int[cofaceLen];

        for (int m = 0; m < candCount; m++)
        {
            int w = common[m];
            int ins = 0;
            while (ins < v.Length && v[ins] < w)
                ins++;

            if (ins > 0)
                v.Slice(0, ins).CopyTo(cofaceVerts.Slice(0, ins));
            cofaceVerts[ins] = w;
            if (ins < v.Length)
                v.Slice(ins).CopyTo(cofaceVerts.Slice(ins + 1));

            cofacets[m] = _index[CombinatorialIndex.PackKey(cofaceDim, cofaceVerts)];
        }

        Array.Sort(cofacets);
        Array.Reverse(cofacets);
        return cofacets;
    }

    private static int[][] BuildSortedAdjacency(int nodeCount, Dictionary<(int Lo, int Hi), double> edgeWeights)
    {
        var degrees = new int[nodeCount];
        foreach (var (lo, hi) in edgeWeights.Keys)
        {
            degrees[lo]++;
            degrees[hi]++;
        }

        var adj = new int[nodeCount][];
        for (int i = 0; i < nodeCount; i++)
            adj[i] = degrees[i] == 0 ? Array.Empty<int>() : new int[degrees[i]];

        var cursors = new int[nodeCount];
        foreach (var (lo, hi) in edgeWeights.Keys)
        {
            adj[lo][cursors[lo]++] = hi;
            adj[hi][cursors[hi]++] = lo;
        }

        for (int i = 0; i < nodeCount; i++)
        {
            if (adj[i].Length > 1)
                Array.Sort(adj[i]);
        }

        return adj;
    }

    private static int IntersectSorted(ReadOnlySpan<int> a, ReadOnlySpan<int> b, Span<int> dst)
    {
        int ia = 0, ib = 0, count = 0;
        while (ia < a.Length && ib < b.Length)
        {
            int va = a[ia], vb = b[ib];
            if (va == vb)
            {
                dst[count++] = va;
                ia++;
                ib++;
            }
            else if (va < vb)
            {
                ia++;
            }
            else
            {
                ib++;
            }
        }
        return count;
    }

    private static int FilterIntersectionInPlace(Span<int> current, ReadOnlySpan<int> sortedOther)
    {
        int ic = 0, io = 0, write = 0;
        while (ic < current.Length && io < sortedOther.Length)
        {
            int vc = current[ic], vo = sortedOther[io];
            if (vc == vo)
            {
                current[write++] = vc;
                ic++;
                io++;
            }
            else if (vc < vo)
            {
                ic++;
            }
            else
            {
                io++;
            }
        }
        return write;
    }

    static Dictionary<(int Lo, int Hi), double> ResolveEdgeWeights(CsrGraph g, FiltrationWeights weights) =>
        weights switch
        {
            RawDistanceWeights => BuildRawDistanceWeights(g),
            EffectiveResistanceWeights er => EffectiveResistance.BuildEdgeWeights(g, er.Eigenpairs),
            _ => throw new ArgumentException($"Unknown {nameof(FiltrationWeights)}: {weights.GetType().Name}", nameof(weights)),
        };

    static Dictionary<(int Lo, int Hi), double> BuildRawDistanceWeights(CsrGraph g)
    {
        var map = new Dictionary<(int Lo, int Hi), double>();
        for (int u = 0; u < g.NodeCount; u++)
        {
            int rowEnd = g.RowPointers[u + 1];
            for (int e = g.RowPointers[u]; e < rowEnd; e++)
            {
                int v = g.Targets[e];
                if (v <= u) continue;

                double w = g.Weights[e];
                if (w < 0.0)
                    throw new ArgumentException("Rips filtration requires non-negative edge weights (distances).");

                map[(u, v)] = w;
            }
        }

        return map;
    }
}
