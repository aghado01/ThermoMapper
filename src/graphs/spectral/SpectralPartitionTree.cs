using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.IO;
using System.Linq;
using System.Security.Cryptography;
using System.Text;
using Graphs.Primitives;

namespace Graphs.Spectral;

public enum VertexCutRule { FiedlerMedian, FiedlerMinimumConductance, RowOrderMedian }

public sealed record SpectralTreeConfig(VertexCutRule Cut = VertexCutRule.FiedlerMedian,
    int SolverSeed = 12345, int MaxIterations = 32000, double ResidualTolerance = 1e-7);

public sealed record SpectralTreeResult(SpectralTreeConfig Config, string GraphSha256, FrozenPartitionTree Tree);

/// <summary>Build a frozen reference tree on an undirected nonnegative affinity graph. Zero edges are absent from its support.</summary>
public static class SpectralPartitionTree
{
    public static SpectralTreeResult Build(SpectralTreeConfig config, CsrGraph affinity, VertexDomain domain,
        IReadOnlyCollection<int>? scope = null)
    {
        ArgumentNullException.ThrowIfNull(config);
        if (!Enum.IsDefined(config.Cut) || config.MaxIterations <= 0 ||
            !double.IsFinite(config.ResidualTolerance) || config.ResidualTolerance <= 0)
            throw new ArgumentException("Invalid spectral cut or solver settings.");
        if (affinity.NodeCount != domain.Count || domain.Count == 0)
            throw new ArgumentException("Expected a nonempty graph on the declared vertex domain.");
        var graph = PositiveSupport(affinity);
        using var hash = SHA256.Create();
        using var stream = new CryptoStream(Stream.Null, hash, CryptoStreamMode.Write);
        using (var writer = new BinaryWriter(stream, Encoding.UTF8, true)) affinity.WriteTo(writer);
        stream.FlushFinalBlock();

        int[] ids = Enumerable.Range(0, domain.Count).ToArray();
        if (scope != null)
        {
            var mask = new bool[domain.Count];
            foreach (int v in scope)
            {
                if ((uint)v >= domain.Count || mask[v]) throw new ArgumentException("Invalid tree scope.");
                mask[v] = true;
            }
            if (scope.Count == 0) throw new ArgumentException("The tree scope is empty.");
            graph = graph.InducedSubgraph(mask, out ids, out _);
        }
        var leaves = ImmutableArray.CreateBuilder<int>(ids.Length);
        var splits = ImmutableArray.CreateBuilder<int>(ids.Length - 1);
        var pending = new Stack<(CsrGraph Graph, int[] Ids)>();
        pending.Push((graph, ids));
        while (pending.TryPop(out var item))
        {
            if (item.Ids.Length == 1)
            {
                leaves.Add(item.Ids[0]);
                continue;
            }
            var leftMask = SelectLeft(config, item.Graph);
            // Orient towards the smallest original vertex. InducedSubgraph preserves row order.
            if (!leftMask[0])
                for (int i = 0; i < leftMask.Length; i++) leftMask[i] = !leftMask[i];
            var left = item.Graph.InducedSubgraph(leftMask, out var leftIds, out _);
            var right = item.Graph.InducedSubgraph(Array.ConvertAll(leftMask, x => !x), out var rightIds, out _);
            splits.Add(leftIds.Length);
            pending.Push((right, Array.ConvertAll(rightIds, i => item.Ids[i])));
            pending.Push((left, Array.ConvertAll(leftIds, i => item.Ids[i])));
        }
        return new(config, Convert.ToHexString(hash.Hash!), new(domain, leaves.MoveToImmutable(), splits.MoveToImmutable()));
    }

    private static CsrGraph PositiveSupport(CsrGraph g)
    {
        int n = g.NodeCount;
        if (g.RowPointers?.Length != n + 1 || g.Weights == null || g.Targets == null ||
            g.RowPointers[0] != 0 || g.RowPointers[n] != g.Targets.Length || g.Targets.Length != g.Weights.Length)
            throw new ArgumentException("Invalid CSR storage.");
        var edges = new List<Edge>();
        var seenRow = new int[n];
        for (int v = 0; v < n; v++)
        {
            int end = g.RowPointers[v + 1];
            if (end < g.RowPointers[v] || end > g.Targets.Length) throw new ArgumentException("Invalid CSR row.");
            for (int slot = g.RowPointers[v]; slot < end; slot++)
            {
                int other = g.Targets[slot];
                double w = g.Weights[slot];
                if ((uint)other >= n || other == v || seenRow[other] == v + 1 || !double.IsFinite(w) || w < 0)
                    throw new ArgumentException("Expected a simple graph with finite nonnegative affinity weights.");
                seenRow[other] = v + 1;
                if (v < other && w > 0) edges.Add(new(v, other, w));
            }
        }
        var mirror = g.BuildReverseSlotMap();
        for (int i = 0; i < mirror.Length; i++)
            if (g.Weights[i] != g.Weights[mirror[i]]) throw new ArgumentException("Affinity must be symmetric.");
        return CsrGraph.FromEdges([.. edges], n);
    }

    private static bool[] SelectLeft(SpectralTreeConfig config, CsrGraph g)
    {
        int n = g.NodeCount;
        var order = Enumerable.Range(0, n).ToArray();
        int cut = n / 2;
        if (config.Cut != VertexCutRule.RowOrderMedian && n > 2)
        {
            var components = Components(g);
            if (components.Count > 1)
            {
                // Preserve whole disconnected components, with the most balanced prefix in original vertex order.
                order = components.SelectMany(c => c).ToArray();
                int length = 0;
                cut = components[0].Count;
                foreach (var component in components)
                {
                    length += component.Count;
                    if (length < n && Math.Abs(n - 2L * length) < Math.Abs(n - 2L * cut)) cut = length;
                }
            }
            else
            {
                double[] direction = Fiedler(g, config);
                int pivot = order.MaxBy(i => Math.Abs(direction[i]));
                if (direction[pivot] < 0)
                    for (int i = 0; i < n; i++) direction[i] = -direction[i];
                Array.Sort(order, (a, b) => direction[a] == direction[b] ? a.CompareTo(b) : direction[a].CompareTo(direction[b]));
                if (config.Cut == VertexCutRule.FiedlerMinimumConductance) cut = ConductanceCut(g, order);
            }
        }
        var left = new bool[n];
        for (int i = 0; i < cut; i++) left[order[i]] = true;
        return left;
    }

    private static List<List<int>> Components(CsrGraph g)
    {
        var components = new UnionFind(g.NodeCount);
        foreach (var edge in g.UndirectedEdges()) components.Union(edge.Source, edge.Target);
        return Enumerable.Range(0, g.NodeCount).GroupBy(components.Find).Select(c => c.ToList()).ToList();
    }

    private static double[] Fiedler(CsrGraph g, SpectralTreeConfig config)
    {
        if (SpectralSolverPolicy.Resolve(g.NodeCount, 2) == SolverKind.Dense)
            return Spectral.ComputeBottomK(g, k: 2)[1].Vector;
        // Set a dimensionless residual target by scaling the Laplacian by its maximum weighted degree.
        double scale = Enumerable.Range(0, g.NodeCount).Max(g.WeightedDegree);
        if (!double.IsFinite(scale) || scale <= 0) throw new ArgumentException("Invalid weighted degree.");
        g.Weights = Array.ConvertAll(g.Weights, w => w / scale);
        var result = GraphSpectral.ComputeBottomK(g, k: 1, maxIter: config.MaxIterations,
            tol: config.ResidualTolerance, seed: config.SolverSeed);
        if (!result.Converged)
            throw new InvalidOperationException($"Fiedler solve for {g.NodeCount} vertices reached residual {result.ResidualNorm:G6} in {result.Iterations} iterations.");
        return result.Eigenpairs[0].Vector;
    }

    private static int ConductanceCut(CsrGraph g, int[] order)
    {
        // Add a positive edge to every gap it crosses. Canonical intervals avoid subtracting
        // strong internal edges from a running sum when the surviving bridge is much weaker.
        int n = order.Length;
        var rank = new int[n];
        var rightVolume = new double[n + 1];
        for (int i = n - 1; i >= 0; i--)
        {
            rank[order[i]] = i;
            rightVolume[i] = rightVolume[i + 1] + g.WeightedDegree(order[i]);
        }
        int width = 1;
        while (width < n) width = checked(2 * width);
        var boundary = new double[checked(2 * width)];
        foreach (var edge in g.UndirectedEdges())
        {
            int a = rank[edge.Source], b = rank[edge.Target];
            int lo = width + Math.Min(a, b), hi = width + Math.Max(a, b);
            while (lo < hi)
            {
                if ((lo & 1) != 0) boundary[lo++] += g.Weights[edge.Slot];
                if ((hi & 1) != 0) boundary[--hi] += g.Weights[edge.Slot];
                lo /= 2;
                hi /= 2;
            }
        }
        for (int i = 2; i < boundary.Length; i++) boundary[i] += boundary[i / 2];
        double leftVolume = 0, best = double.PositiveInfinity;
        int cut = 1;
        for (int i = 0; i < n - 1; i++)
        {
            leftVolume += g.WeightedDegree(order[i]);
            double value = boundary[width + i] / Math.Min(leftVolume, rightVolume[i + 1]);
            if (value < best)
            {
                best = value;
                cut = i + 1;
            }
        }
        return cut;
    }
}
