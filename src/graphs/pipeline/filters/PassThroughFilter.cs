using System;
using Graphs.Neighbors;

namespace Graphs.Pipeline.Filters;

/// <summary>
/// Stage 2 — the OR-rule symmetrizer. Edge (i, j) exists if either
/// <c>i</c> is in <c>j</c>'s top-K *or* <c>j</c> is in <c>i</c>'s top-K.
/// </summary>
public sealed class PassThroughFilter : ITopologyFilter
{
    public NeighborSelection Filter(NeighborSelection directed, int n, Func<int, int, double> pairDistance)
        => Symmetrization.OrUnion(directed, n);
}
