#nullable enable
using System;
using System.Linq;
using Graphs.Primitives;
using Maths.Distance;
using Maths.Distance.Euclidean;
using Maths.Topology;
using Xunit;

namespace TDA.Ph.Tests;

public sealed class FullRipsTests
{
    private sealed class ManhattanMetric : IDistanceMetric
    {
        public double Distance(ReadOnlySpan<double> a, ReadOnlySpan<double> b) =>
            Minkowski.ManhattanDistance(a, b);
    }

    [Fact]
    public void Build_UnboundedTriangle_MaterializesFullTwoSkeleton()
    {
        double[][] points =
        [
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
        ];

        SimplicialFiltration filtration = FullRips.Build(points);

        Assert.Equal("FullRips", filtration.Label);
        Assert.Equal(3, filtration.Simplices.Count(s => s.Dimension == 0));
        Assert.Equal(3, filtration.Simplices.Count(s => s.Dimension == 1));
        Assert.Equal(1, filtration.Simplices.Count(s => s.Dimension == 2));
    }

    [Fact]
    public void Build_ThresholdOmittedDiagonal_LeavesPathOnly()
    {
        double[][] points =
        [
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
        ];

        SimplicialFiltration filtration = FullRips.Build(points, threshold: 1.0);

        Assert.Equal(3, filtration.Simplices.Count(s => s.Dimension == 0));
        Assert.Equal(2, filtration.Simplices.Count(s => s.Dimension == 1));
        Assert.DoesNotContain(filtration.Simplices, s => s.Dimension == 2);

        Barcode barcode = PersistentHomology.Compute(filtration, maxDimension: 1);
        Assert.Equal(1, barcode.Bars.Count(b => b.Dimension == 0 && b.IsInfinite));
        Assert.DoesNotContain(barcode.Bars, b => b.Dimension == 1 && b.IsInfinite);
    }

    [Fact]
    public void FlagComplex_Cliques_CompleteGraphK5_MatchesBinomialCountsThroughDim4()
    {
        var edges = new System.Collections.Generic.List<Edge>();
        var src = new System.Collections.Generic.List<int>();
        var dst = new System.Collections.Generic.List<int>();
        for (int u = 0; u < 5; u++)
        {
            for (int v = u + 1; v < 5; v++)
            {
                edges.Add(new Edge(u, v, 1.0));
                src.Add(v);
                dst.Add(u);
            }
        }

        CsrGraph k5 = CsrGraph.FromEdges(edges.ToArray(), 5);
        int[] expectedCounts = [5, 10, 10, 5, 1, 0];

        for (int dim = 0; dim < expectedCounts.Length; dim++)
        {
            int stride = dim + 1;
            int[] csrCliques = FlagComplex.Cliques(k5, dim);
            int[] edgeCliques = FlagComplex.CliquesFromEdges(src.ToArray(), dst.ToArray(), dim);

            Assert.Equal(expectedCounts[dim] * stride, csrCliques.Length);
            Assert.Equal(csrCliques, edgeCliques);

            for (int offset = 0; offset < csrCliques.Length; offset += stride)
            {
                for (int k = 1; k < stride; k++)
                    Assert.True(csrCliques[offset + k - 1] < csrCliques[offset + k]);
            }
        }
    }

    [Fact]
    public void Build_Octahedron_MaxDimension3_KillsH2VoidWithTetrahedra()
    {
        double[][] octahedron =
        [
            [ 1.0,  0.0,  0.0],
            [-1.0,  0.0,  0.0],
            [ 0.0,  1.0,  0.0],
            [ 0.0, -1.0,  0.0],
            [ 0.0,  0.0,  1.0],
            [ 0.0,  0.0, -1.0],
        ];

        // With maxDimension = 2, no 3-simplices exist: the [sqrt(2), +inf) sphere void never dies at 2.0,
        // and the 2-skeleton of K6 at scale 2.0 leaves 9 additional uncapped [2.0, +inf) H2 cycles (beta_2 = 10).
        SimplicialFiltration twoSkeleton = FullRips.Build(octahedron, maxDimension: 2);
        Barcode h2Uncapped = PersistentHomology.Compute(twoSkeleton, maxDimension: 2);
        Assert.Equal(10, h2Uncapped.Bars.Count(b => b.Dimension == 2 && b.IsInfinite));
        Bar essentialH2 = Assert.Single(h2Uncapped.Bars, b => b.Dimension == 2 && b.Birth < 1.9);
        Assert.Equal(Math.Sqrt(2.0), essentialH2.Birth, 1e-12);
        Assert.True(essentialH2.IsInfinite);

        // With maxDimension = 3, the 15 tetrahedra enter at antipodal distance 2.0, killing every H2 cycle
        // and leaving the single true finite void bar [sqrt(2), 2.0).
        SimplicialFiltration threeSkeleton = FullRips.Build(octahedron, maxDimension: 3);
        Assert.Equal(15, threeSkeleton.Simplices.Count(s => s.Dimension == 3)); // C(6, 4) = 15

        Barcode ph = PersistentHomology.Compute(threeSkeleton, maxDimension: 2);
        Barcode pcoh = PersistentCohomology.Compute(threeSkeleton, maxDimension: 2);

        Assert.DoesNotContain(ph.Bars, b => b.Dimension == 2 && b.IsInfinite);
        Assert.DoesNotContain(pcoh.Bars, b => b.Dimension == 2 && b.IsInfinite);

        Bar finiteH2Ph = Assert.Single(ph.Bars, b => b.Dimension == 2 && b.Death - b.Birth > 1e-9);
        Bar finiteH2Pcoh = Assert.Single(pcoh.Bars, b => b.Dimension == 2 && b.Death - b.Birth > 1e-9);

        Assert.Equal(Math.Sqrt(2.0), finiteH2Ph.Birth, 1e-12);
        Assert.Equal(2.0, finiteH2Ph.Death, 1e-12);
        Assert.Equal(Math.Sqrt(2.0), finiteH2Pcoh.Birth, 1e-12);
        Assert.Equal(2.0, finiteH2Pcoh.Death, 1e-12);
    }

    [Fact]
    public void Build_CustomDistanceMetric_UsesMetricForFiltrationValues()
    {
        double[][] points =
        [
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
        ];

        var l1 = new ManhattanMetric();
        SimplicialFiltration filtration = FullRips.Build(points, maxDimension: 2, metric: l1);

        double maxEdgeBirth = filtration.Simplices.Where(s => s.Dimension == 1).Max(s => s.FiltrationValue);
        Simplex triangle = Assert.Single(filtration.Simplices, s => s.Dimension == 2);

        // Under L1, d((1,0), (0,1)) = 2.0 instead of Euclidean sqrt(2).
        Assert.Equal(2.0, maxEdgeBirth, 1e-12);
        Assert.Equal(2.0, triangle.FiltrationValue, 1e-12);
    }

    [Fact]
    public void EnclosingRadius_And_BuildAtEnclosingRadius_PrunesContractibleTail()
    {
        // Regular square of side sqrt(2) (diagonal 2.0) plus an interior off-center hub at (0.2, 0.0):
        // hub eccentricities are <= 1.2, whereas boundary vertices have eccentricity 2.0.
        double[][] points =
        [
            [ 1.0,  0.0],
            [ 0.0,  1.0],
            [-1.0,  0.0],
            [ 0.0, -1.0],
            [ 0.2,  0.0],
        ];

        double rEnc = FullRips.EnclosingRadius(points);
        Assert.Equal(1.2, rEnc, 1e-12);

        SimplicialFiltration clipped = FullRips.BuildAtEnclosingRadius(points, maxDimension: 2);
        SimplicialFiltration manual = FullRips.Build(points, maxDimension: 2, threshold: rEnc);

        Assert.Equal(manual.Count, clipped.Count);
        Assert.All(clipped.Simplices, s => Assert.True(s.FiltrationValue <= rEnc + 1e-12));

        // Above rEnc the complex is a cone over vertex 4, so no homology can be born or survive past rEnc.
        SimplicialFiltration full = FullRips.Build(points, maxDimension: 2);
        Barcode bcFull = PersistentHomology.Compute(full, maxDimension: 1);
        Barcode bcClipped = PersistentHomology.Compute(clipped, maxDimension: 1);

        Assert.Equal(
            bcFull.Bars.Where(b => b.Death - b.Birth > 1e-9 || b.IsInfinite).Select(b => (b.Dimension, b.Birth, b.Death)),
            bcClipped.Bars.Where(b => b.Death - b.Birth > 1e-9 || b.IsInfinite).Select(b => (b.Dimension, b.Birth, b.Death)));
    }
}
