#nullable enable
using System.Collections.Generic;
using System.Linq;
using Graphs.Primitives;
using Xunit;

using Maths.Topology;
namespace TDA.Ph.Tests;

public sealed class LazyRipsFiltrationTests
{
    static IEnumerable<(double Birth, double Death, int Dimension)> Signatures(Barcode bc) =>
        bc.Bars
            .Select(b => (b.Birth, b.Death, b.Dimension))
            .OrderBy(x => x.Dimension)
            .ThenBy(x => x.Birth)
            .ThenBy(x => x.Death);

    [Fact]
    public void MatchesMaterializedRipsFiltration()
    {
        Edge[] edges = new[]
        {
            new Edge(0, 1, 1.0),
            new Edge(0, 2, 1.0),
            new Edge(1, 2, 1.0),
            new Edge(0, 3, 2.0),
            new Edge(1, 3, 2.0),
            new Edge(2, 3, 2.0),
        };
        var g = CsrGraph.FromEdges(edges, 4);

        var materialized = RipsFiltration.GraphRips(g, FiltrationWeights.RawDistance, maxDimension: 2);
        var lazy = new LazyRipsFiltration(g, FiltrationWeights.RawDistance);

        Barcode phMat = PersistentHomology.Compute(materialized);
        Barcode phLazy = PersistentHomology.Compute(lazy);
        Barcode pcohMat = PersistentCohomology.Compute(materialized);
        Barcode pcohLazy = PersistentCohomology.Compute(lazy);

        Assert.Equal(Signatures(phMat), Signatures(phLazy));
        Assert.Equal(Signatures(pcohMat), Signatures(pcohLazy));
    }

    [Fact]
    public void UnsortedCsrRows_DiscoversTrianglesAndMatchesGraphRips()
    {
        // Descending neighbor order on vertex 0 ([3, 2, 1]) caused the old unsorted merge-walk to miss triangle (0, 1, 2).
        Edge[] edges = new[]
        {
            new Edge(0, 3, 2.0),
            new Edge(0, 2, 1.5),
            new Edge(0, 1, 1.0),
            new Edge(1, 2, 1.2),
        };
        var g = CsrGraph.FromEdges(edges, 4);

        var materialized = RipsFiltration.GraphRips(g, FiltrationWeights.RawDistance, maxDimension: 2);
        var lazy = new LazyRipsFiltration(g, FiltrationWeights.RawDistance, maxDimension: 2);

        Assert.Equal(materialized.Count, lazy.Count);
        Assert.Equal(
            Signatures(PersistentHomology.Compute(materialized)),
            Signatures(PersistentHomology.Compute(lazy)));
    }

    [Fact]
    public void HighVertexIdTriangles_Above32BitColexLimit_DoNotCollide()
    {
        // Triangles {0, 1, 2} and {171, 2519, 2954} both had (uint)Index == 0 under 32-bit arithmetic.
        Edge[] edges = new[]
        {
            new Edge(0, 1, 1.0),
            new Edge(1, 2, 1.0),
            new Edge(0, 2, 1.5),
            new Edge(171, 2519, 1.0),
            new Edge(2519, 2954, 1.0),
            new Edge(171, 2954, 2.0),
        };
        var g = CsrGraph.FromEdges(edges, 2955);

        var materialized = RipsFiltration.GraphRips(g, FiltrationWeights.RawDistance, maxDimension: 2);
        var lazy = new LazyRipsFiltration(g, FiltrationWeights.RawDistance, maxDimension: 2);

        // Both triangles fill their 3-cycles immediately when their 3rd edge arrives => zero positive-length H1 bars,
        // and no essential H1 bars survive.
        Barcode phMat = PersistentCohomology.Compute(materialized, maxDimension: 1, cutoff: 1e-9);
        Barcode phLazy = PersistentCohomology.Compute(lazy, maxDimension: 1, cutoff: 1e-9);

        Assert.DoesNotContain(phMat.Bars, b => b.Dimension == 1);
        Assert.DoesNotContain(phLazy.Bars, b => b.Dimension == 1);
    }
}
