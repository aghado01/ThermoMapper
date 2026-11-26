using System;
using System.Collections.Generic;
using System.Numerics;
using System.Threading.Tasks;
using Graphs.Primitives;

namespace Graphs.Spectral;

/// <summary>Normalized magnetic heat affinities on the existing edges of an undirected CSR graph.
/// S_ij = w_ij exp(i A_ij) / sqrt(d_i d_j), H = exp(-t(I-S)). A phase is in radians.
/// The normalized magnitude |H_ij| / sqrt(H_ii H_jj) is invariant under vertex rephasing.</summary>
public static class MagneticHeat
{
    /// <param name="graph">Symmetric, loopless CSR of nonnegative conductances. Zero edges stay inactive.</param>
    /// <param name="time">Positive dimensionless diffusion time on the degree-normalized graph.</param>
    /// <param name="edgePhase">Phase from lower to higher vertex index. The reverse is its negative.</param>
    public static CsrGraph Affinities(CsrGraph graph, double time, Func<int, int, double> edgePhase)
    {
        ArgumentNullException.ThrowIfNull(edgePhase);
        var coefficients = PoissonWeights(time);
        var slots = graph.Targets.Length;
        var logWeight = new double[slots];
        var logDegree = new double[graph.NodeCount];
        for (int i = 0; i < graph.NodeCount; i++)
        {
            int first = graph.RowPointers[i], end = graph.RowPointers[i + 1];
            double largest = double.NegativeInfinity;
            for (int e = first; e < end; e++)
            {
                double w = graph.Weights[e];
                double log = graph.LogWeights?[e] ?? Math.Log(w);
                if (graph.Targets[e] == i || w < 0 || !double.IsFinite(w) || double.IsNaN(log) || double.IsPositiveInfinity(log))
                    throw new ArgumentException("Magnetic diffusion requires a loopless graph with finite nonnegative conductances.");
                logWeight[e] = log;
                largest = Math.Max(largest, log);
            }
            double sum = 0;
            if (double.IsFinite(largest))
                for (int e = first; e < end; e++) sum += Math.Exp(logWeight[e] - largest);
            logDegree[i] = largest + Math.Log(sum);
        }

        var adjacency = new Complex[slots];
        var reverse = graph.BuildReverseSlotMap();
        foreach (var edge in graph.UndirectedEdges())
        {
            int e = edge.Slot, i = edge.Source, j = edge.Target;
            if (reverse[e] < 0 || logWeight[e] != logWeight[reverse[e]])
                throw new ArgumentException("Magnetic diffusion requires symmetric conductances.");
            if (double.IsNegativeInfinity(logWeight[e])) continue;
            double phase = edgePhase(i, j);
            if (!double.IsFinite(phase)) throw new ArgumentException("Edge phases must be finite.");
            double magnitude = Math.Exp(.5 * ((logWeight[e] - logDegree[i]) + (logWeight[e] - logDegree[j])));
            adjacency[e] = Complex.FromPolarCoordinates(magnitude, phase);
            adjacency[reverse[e]] = Complex.Conjugate(adjacency[e]);
        }

        var diagonal = new double[graph.NodeCount];
        var offDiagonal = new double[slots];
        Parallel.For(0, graph.NodeCount, () => new Walk(graph.NodeCount), (i, _, walk) =>
        {
            walk.Measure(i, graph, adjacency, coefficients, offDiagonal, diagonal);
            return walk;
        }, _ => { });

        var weights = new double[slots];
        var logs = new double[slots];
        foreach (var edge in graph.UndirectedEdges())
        {
            double weight = double.IsNegativeInfinity(logWeight[edge.Slot]) ? 0 :
                Math.Min(1, offDiagonal[edge.Slot] / (Math.Sqrt(diagonal[edge.Source]) * Math.Sqrt(diagonal[edge.Target])));
            int mirror = reverse[edge.Slot];
            weights[edge.Slot] = weights[mirror] = weight;
            logs[edge.Slot] = logs[mirror] = Math.Log(weight);
        }
        return new CsrGraph { NodeCount = graph.NodeCount, Targets = graph.Targets, RowPointers = graph.RowPointers,
            Weights = weights, LogWeights = logs };
    }

    // ||S|| <= 1. Beyond the Poisson mode a geometric tail bounds the absolute
    // entry error. H_ii >= exp(-t) by Jensen, so normalize the error budget to that floor.
    private static double[] PoissonWeights(double time)
    {
        double first = Math.Exp(-time);
        double tolerance = first * 1e-10;
        if (!double.IsFinite(time) || time <= 0 || tolerance == 0)
            throw new ArgumentOutOfRangeException(nameof(time), "Diffusion time must be positive and its Poisson error budget representable.");
        var weights = new List<double> { first };
        for (int k = 1; ; k++)
        {
            double term = weights[^1] * (time / k);
            weights.Add(term);
            double ratio = time / (k + 1);
            if (ratio < 1 && term * ratio / (1 - ratio) <= tolerance) return weights.ToArray();
        }
    }

    // One sparse frontier per worker. Only walks ending back at source or at one
    // of its neighbours matter. After halfway, discard vertices too far to return.
    private sealed class Walk(int count)
    {
        private Frontier current = new(count), next = new(count);
        private readonly int[] seen = new int[count], depth = new int[count];
        private readonly Complex[] heat = new Complex[count];

        internal void Measure(int source, CsrGraph g, Complex[] adjacency, double[] terms, double[] off, double[] diag)
        {
            int stamp = source + 1, degree = terms.Length - 1;
            int first = g.RowPointers[source], end = g.RowPointers[source + 1];
            seen[source] = stamp;
            depth[source] = 0;
            current.Add(source, Complex.One);
            heat[source] = terms[0];
            for (int e = first; e < end; e++) heat[g.Targets[e]] = Complex.Zero;
            for (int k = 1; k <= degree && current.Nodes.Count > 0; k++)
            {
                int maxDepth = degree - k + 1;
                foreach (int u in current.Nodes)
                {
                    Complex value = current.Values[u];
                    for (int e = g.RowPointers[u]; e < g.RowPointers[u + 1]; e++)
                    {
                        if (adjacency[e] == Complex.Zero) continue;
                        int v = g.Targets[e];
                        if (seen[v] != stamp) { seen[v] = stamp; depth[v] = k; }
                        if (depth[v] <= maxDepth) next.Add(v, value * adjacency[e]);
                    }
                }
                heat[source] += terms[k] * next.Values[source];
                for (int e = first; e < end; e++)
                    if (g.Targets[e] > source) heat[g.Targets[e]] += terms[k] * next.Values[g.Targets[e]];
                current.Clear();
                (current, next) = (next, current);
            }
            current.Clear();
            diag[source] = heat[source].Real;
            for (int e = first; e < end; e++)
                if (g.Targets[e] > source) off[e] = heat[g.Targets[e]].Magnitude;
        }
    }

    private sealed class Frontier(int count)
    {
        internal readonly List<int> Nodes = new();
        internal readonly Complex[] Values = new Complex[count];
        private readonly bool[] present = new bool[count];
        internal void Add(int v, Complex value)
        {
            if (!present[v]) { present[v] = true; Nodes.Add(v); }
            Values[v] += value;
        }
        internal void Clear()
        {
            foreach (int v in Nodes) { present[v] = false; Values[v] = Complex.Zero; }
            Nodes.Clear();
        }
    }
}
