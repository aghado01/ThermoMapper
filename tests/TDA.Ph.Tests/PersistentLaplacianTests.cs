#nullable enable
using System;
using System.Collections.Generic;
using System.Linq;
using Graphs.Primitives;
using Maths.LinAlg;
using Maths.Topology;
using TDA.Ph.Spectral;
using Xunit;

namespace TDA.Ph.Tests;

public sealed class PersistentLaplacianTests
{
    [Fact]
    public void OrientedBoundarySquaredIsZero_ThroughTetrahedra()
    {
        var simplices = new List<Simplex>
        {
            new(0.0, 0), new(0.0, 1), new(0.0, 2), new(0.0, 3),
            new(1.0, 0, 1), new(1.0, 0, 2), new(1.0, 0, 3),
            new(1.0, 1, 2), new(1.0, 1, 3), new(1.0, 2, 3),
            new(2.0, 0, 1, 2), new(2.0, 0, 1, 3), new(2.0, 0, 2, 3), new(2.0, 1, 2, 3),
            new(3.0, 0, 1, 2, 3),
        };
        var f = new SimplicialFiltration(simplices, "K4");

        for (int idx = 0; idx < f.Count; idx++)
        {
            if (f.GetDimension(idx) < 2) continue;
            var accum = new Dictionary<int, int>();
            foreach (var (faceIdx, s1) in f.GetOrientedBoundary(idx))
            {
                foreach (var (subFaceIdx, s2) in f.GetOrientedBoundary(faceIdx))
                    accum[subFaceIdx] = accum.GetValueOrDefault(subFaceIdx) + s1 * s2;
            }

            foreach (int coeff in accum.Values)
                Assert.Equal(0, coeff);
        }
    }

    [Fact]
    public void OctahedronVoidFilledByTetrahedra_MatchesPersistentBettiHodgeOrthogonalityAndUpMonotonicity()
    {
        // Octahedron on 6 vertices {0,1} (poles), {2,3,4,5} (equator):
        //   t = 0: vertices
        //   t = 1: 12 edges of octahedron
        //   t = 2: 8 triangles of octahedron => S^2 void born at t = 2 (β₂ = 1, β₁ = 0, β₀ = 1)
        //   t = 3: equatorial chord (2, 4) + 4 interior triangles + 4 tetrahedra filling the void => β₂ dies at t = 3!
        var s = new List<Simplex>();
        for (int v = 0; v < 6; v++) s.Add(new Simplex(0.0, v));

        (int, int)[] eq = { (2, 3), (3, 4), (4, 5), (2, 5) };
        foreach (var (a, b) in eq) s.Add(new Simplex(1.0, a, b));
        for (int pole = 0; pole <= 1; pole++)
            for (int eqV = 2; eqV <= 5; eqV++)
                s.Add(new Simplex(1.0, pole, eqV));

        foreach (var (a, b) in eq)
        {
            s.Add(new Simplex(2.0, 0, a, b));
            s.Add(new Simplex(2.0, 1, a, b));
        }

        // Fill at t = 3 via chord (2, 4)
        s.Add(new Simplex(3.0, 2, 4));
        s.Add(new Simplex(3.0, 0, 2, 4));
        s.Add(new Simplex(3.0, 1, 2, 4));
        s.Add(new Simplex(3.0, 2, 3, 4));
        s.Add(new Simplex(3.0, 2, 4, 5));
        s.Add(new Simplex(3.0, 0, 2, 3, 4));
        s.Add(new Simplex(3.0, 0, 2, 4, 5));
        s.Add(new Simplex(3.0, 1, 2, 3, 4));
        s.Add(new Simplex(3.0, 1, 2, 4, 5));

        var f = new SimplicialFiltration(s, "FilledOctahedron");
        Barcode barcode = PersistentHomology.Compute(f);
        double[] levels = { 0.0, 1.0, 2.0, 3.0 };

        for (int q = 0; q <= 2; q++)
        {
            for (int ia = 0; ia < levels.Length; ia++)
            {
                PersistentLaplacianResult? prevUp = null;
                for (int ib = ia; ib < levels.Length; ib++)
                {
                    double a = levels[ia], b = levels[ib];
                    PersistentLaplacianResult pl = PersistentLaplacian.Compute(f, q, a, b);

                    int expectedBetti = barcode.Bars.Count(bar =>
                        bar.Dimension == q && bar.Birth <= a && bar.Death > b);
                    Assert.Equal(expectedBetti, pl.PersistentBetti);

                    // Hodge orthogonality: DownMatrix * UpMatrix == 0
                    int dim = pl.ChainDimension;
                    for (int i = 0; i < dim; i++)
                    {
                        for (int j = 0; j < dim; j++)
                        {
                            double prod = 0.0;
                            for (int k = 0; k < dim; k++)
                                prod += pl.DownMatrix[i, k] * pl.UpMatrix[k, j];
                            Assert.InRange(Math.Abs(prod), 0.0, 1e-9);
                        }
                    }

                    // Non-zero eigenvalues of Full equal disjoint union of non-zero eigenvalues of Up and Down.
                    double[] nonZeroUnion = pl.UpEigenvalues.Where(x => x > 1e-8)
                        .Concat(pl.DownEigenvalues.Where(x => x > 1e-8))
                        .OrderBy(x => x)
                        .ToArray();
                    double[] nonZeroFull = pl.FullEigenvalues.Where(x => x > 1e-8).OrderBy(x => x).ToArray();
                    Assert.Equal(nonZeroUnion.Length, nonZeroFull.Length);
                    for (int i = 0; i < nonZeroFull.Length; i++)
                        Assert.InRange(Math.Abs(nonZeroUnion[i] - nonZeroFull[i]), 0.0, 1e-8);

                    // Wolf-Fan-Monod up-monotonicity: λ_k(Δ_{q,up}^(a, b1)) <= λ_k(Δ_{q,up}^(a, b2)) for b1 <= b2.
                    if (prevUp is not null)
                    {
                        for (int k = 0; k < dim; k++)
                            Assert.True(prevUp.UpEigenvalues[k] <= pl.UpEigenvalues[k] + 1e-9,
                                $"Up eigenvalue {k} decreased from {prevUp.UpEigenvalues[k]} to {pl.UpEigenvalues[k]} at q={q}, a={a}, b={b}");
                    }
                    prevUp = pl;
                }
            }
        }
    }

    [Fact]
    public void RandomPlanarRipsComplexes_NullityEqualsPersistentBettiAndMatrixFreeOperatorMatchesDense()
    {
        var rng = new Random(91);

        for (int trial = 0; trial < 15; trial++)
        {
            int n = rng.Next(6, 11);
            var pts = new double[n][];
            for (int i = 0; i < n; i++)
                pts[i] = new[] { rng.NextDouble() * 4.0, rng.NextDouble() * 4.0 };

            SimplicialFiltration f = FullRips.Build(pts, maxDimension: 2);
            Barcode bc = PersistentHomology.Compute(f, maxDimension: 1);

            double[] values = f.Simplices.Select(s => s.FiltrationValue).Distinct().OrderBy(x => x).ToArray();
            double[] grid = values.Length <= 5
                ? values
                : new[] { values[0], values[values.Length / 4], values[values.Length / 2], values[(3 * values.Length) / 4], values[^1] };

            for (int q = 0; q <= 1; q++)
            {
                for (int ia = 0; ia < grid.Length; ia++)
                {
                    for (int ib = ia; ib < grid.Length; ib++)
                    {
                        double a = grid[ia], b = grid[ib];
                        PersistentLaplacianResult dense = PersistentLaplacian.Compute(f, q, a, b);

                        int expectedBetti = bc.Bars.Count(bar =>
                            bar.Dimension == q && bar.Birth <= a && bar.Death > b);
                        Assert.Equal(expectedBetti, dense.PersistentBetti);

                        // Matrix-free PersistentUpLaplacianOperator action must match dense UpMatrix.
                        PersistentUpLaplacianOperator upOp = PersistentLaplacian.CreateUpOperator(f, q, a, b);
                        PersistentDownLaplacianOperator downOp = PersistentLaplacian.CreateDownOperator(f, q, a);
                        int dim = dense.ChainDimension;
                        Assert.Equal(dim, upOp.Dimension);
                        Assert.Equal(dim, downOp.Dimension);

                        if (dim > 0)
                        {
                            var x = new double[dim];
                            for (int i = 0; i < dim; i++) x[i] = (i % 3) - 1.0 + 0.25 * i;
                            var gotUp = new double[dim];
                            var gotDown = new double[dim];
                            upOp.Apply(x, gotUp, 1);
                            downOp.Apply(x, gotDown, 1);

                            for (int i = 0; i < dim; i++)
                            {
                                double expUp = 0.0, expDown = 0.0;
                                for (int j = 0; j < dim; j++)
                                {
                                    expUp += dense.UpMatrix[i, j] * x[j];
                                    expDown += dense.DownMatrix[i, j] * x[j];
                                }
                                Assert.InRange(Math.Abs(expUp - gotUp[i]), 0.0, 1e-8);
                                Assert.InRange(Math.Abs(expDown - gotDown[i]), 0.0, 1e-10);
                            }

                            if (dim >= 3)
                            {
                                LOBPCG.Result lobpcg = LOBPCG.Solve(
                                    upOp, 2, new LOBPCG.Options { Seed = 12345, Tolerance = 1e-8, MaxIterations = 250 });
                                for (int k = 0; k < lobpcg.Eigenpairs.Count; k++)
                                    Assert.InRange(Math.Abs(Math.Max(0.0, lobpcg.Eigenpairs[k].Lambda) - dense.UpEigenvalues[k]), 0.0, 1e-5);
                            }
                        }
                    }
                }
            }
        }
    }

    [Fact]
    public void RealProjectivePlane6Vertex_DistinguishesRealCoefficientsFromZ2Torsion_AndDegreeZeroMatchesGraphEngine()
    {
        // Minimal 6-vertex, 15-edge, 10-triangle triangulation of RP²:
        //   H_1(RP²; Z/2) = Z/2 (β₁ = 1 in PersistentHomology), whereas H_1(RP²; R) = 0 (β₁ = 0 in PersistentLaplacian)!
        var rp2 = new List<Simplex>();
        for (int v = 0; v < 6; v++) rp2.Add(new Simplex(0.0, v));
        for (int u = 0; u < 6; u++)
            for (int v = u + 1; v < 6; v++)
                rp2.Add(new Simplex(1.0, u, v));

        int[][] tris =
        {
            new[] { 0, 1, 2 }, new[] { 0, 2, 3 }, new[] { 0, 3, 4 }, new[] { 0, 4, 5 }, new[] { 0, 1, 5 },
            new[] { 1, 2, 4 }, new[] { 2, 3, 5 }, new[] { 1, 3, 4 }, new[] { 2, 4, 5 }, new[] { 1, 3, 5 },
        };
        foreach (int[] t in tris)
            rp2.Add(new Simplex(2.0, t));

        var f = new SimplicialFiltration(rp2, "RP2");
        Barcode z2 = PersistentHomology.Compute(f);
        int z2Betti1 = z2.Bars.Count(b => b.Dimension == 1 && b.Birth <= 2.0 && double.IsPositiveInfinity(b.Death));
        int z2Betti2 = z2.Bars.Count(b => b.Dimension == 2 && b.Birth <= 2.0 && double.IsPositiveInfinity(b.Death));
        Assert.Equal(1, z2Betti1);
        Assert.Equal(1, z2Betti2);

        PersistentLaplacianResult realH1 = PersistentLaplacian.Compute(f, dimension: 1, birthA: 2.0, birthB: 2.0);
        PersistentLaplacianResult realH2 = PersistentLaplacian.Compute(f, dimension: 2, birthA: 2.0, birthB: 2.0);
        Assert.Equal(0, realH1.PersistentBetti); // 2-torsion lifted off zero over ℝ!
        Assert.True(realH1.HarmonicSpectralGap > 0.5);
        Assert.Equal(0, realH2.PersistentBetti); // non-orientable 2-manifold has H_2(RP²; ℝ) = 0!

        // Degree-0 cross-engine parity with PersistentGraphLaplacian when vertices have staggered births:
        var staggered = new SimplicialFiltration(new[]
        {
            new Simplex(0.0, 0),
            new Simplex(0.0, 3),
            new Simplex(1.0, 1),
            new Simplex(1.0, 2),
            new Simplex(2.0, 0, 1),
            new Simplex(2.0, 1, 2),
            new Simplex(2.0, 2, 3),
            new Simplex(2.0, 0, 2),
        }, "StaggeredGraph");

        PersistentLaplacianResult pl0 = PersistentLaplacian.Compute(staggered, dimension: 0, birthA: 0.0, birthB: 2.0);
        CsrGraph unitG = CsrGraph.FromEdges(new[]
        {
            new Edge(0, 1, 1.0),
            new Edge(1, 2, 1.0),
            new Edge(2, 3, 1.0),
            new Edge(0, 2, 1.0),
        }, nodeCount: 4);
        PersistentGraphLaplacianResult pgl0 = PersistentGraphLaplacian.Compute(unitG, new[] { 0, 3 });

        for (int a = 0; a < 2; a++)
            for (int b = 0; b < 2; b++)
                Assert.InRange(Math.Abs(pgl0.Matrix[a, b] - pl0.UpMatrix[a, b]), 0.0, 1e-10);
    }
}
