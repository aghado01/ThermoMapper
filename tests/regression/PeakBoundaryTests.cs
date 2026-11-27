using System;
using System.Collections.Generic;
using System.Linq;
using Maths.Regression.Spline;
using Maths.Regression.Spline.Bars;
using Maths.Rng;
using Xunit;

namespace Maths.Regression.Tests;

/// <summary>
/// The boundary policy of the peak readout: each end of the window is cut or closed, cut by default. At a cut end a
/// maximum at the end is not a peak and a flank that runs to the end stops counting there; at a closed end it is a
/// peak and such a flank imposes nothing. The list cases are the ones the Lean statements use
/// (<c>lean/Enthymemata/BARS/Prominence.lean</c>, <c>PathPersistence.lean</c>), and the reference is the elder rule
/// on the path, computed by a union of classes and sharing nothing with the scan in <see cref="SplineExtrema"/>.
/// </summary>
public sealed class PeakBoundaryTests
{
    private static readonly BoundaryPolicy Cut = default;
    private static readonly BoundaryPolicy Closed = new(WindowEnd.Closed, WindowEnd.Closed);

    private static (int Index, double Prominence)[] Peaks(double[] f, double gate, BoundaryPolicy boundary)
        => SplineExtrema.SignificantPeakIndices(f, gate, boundary).ToArray();

    [Fact]
    public void BothEndsCut_IsTheDefault()
    {
        Assert.Equal(new BoundaryPolicy(WindowEnd.Cut, WindowEnd.Cut), default(BoundaryPolicy));
        Assert.Equal(default, new BarsConfig { Prior = new PoissonPrior(3.0) }.PeakBoundary);
    }

    [Fact]
    public void AnEndMaximum_IsAPeakOnlyWhereItsEndIsClosed()
    {
        // (1, 5, 0, 10) at the gate 0.45 of the range 10. With both ends cut the top is a cut end and the interior
        // peak dies at 1, so nothing passes; with both closed the interior peak dies at 0 and the top never dies.
        double[] f = [1, 5, 0, 10];
        Assert.Empty(Peaks(f, 0.45, Cut));
        Assert.Equal([(1, 5.0), (3, 10.0)], Peaks(f, 0.45, Closed));

        // The right end closed and the left cut: the top is a peak, and the interior one still dies at 1.
        Assert.Equal([(3, 10.0)], Peaks(f, 0.45, new BoundaryPolicy(WindowEnd.Cut, WindowEnd.Closed)));
        Assert.Equal([(1, 4.0), (3, 10.0)], Peaks(f, 0.0, new BoundaryPolicy(WindowEnd.Cut, WindowEnd.Closed)));
    }

    [Fact]
    public void TheGlobalMaximum_CanFailTheGate_WithBothEndsCut()
    {
        // (0, 10, 9): the top dies at 9 with both ends cut, a prominence of 1 against a range of 10. With both ends
        // closed it never dies and its prominence is the range.
        double[] f = [0, 10, 9];
        Assert.Equal([(1, 1.0)], Peaks(f, 0.05, Cut));
        Assert.Empty(Peaks(f, 0.2, Cut));
        Assert.Equal([(1, 10.0)], Peaks(f, 0.2, Closed));
    }

    [Fact]
    public void AFlankThatRunsToAClosedEnd_ImposesNothing()
    {
        // (2, 6, 1, 9, 0): the peak 6 meets higher ground on its right past the floor 1, and runs to the left end
        // at 2. Cut on the left it dies at 2; closed on the left only the right side binds and it dies at 1.
        double[] f = [2, 6, 1, 9, 0];
        Assert.Contains((1, 4.0), Peaks(f, 0.0, Cut));
        Assert.Contains((1, 5.0), Peaks(f, 0.0, new BoundaryPolicy(WindowEnd.Closed, WindowEnd.Cut)));
    }

    [Fact]
    public void TheScan_AgreesWithTheElderRule_OnRandomLists()
    {
        var rng = new Xoshiro256PlusPlus(20261127);
        WindowEnd[] ends = [WindowEnd.Cut, WindowEnd.Closed];
        int peaksSeen = 0;
        for (int trial = 0; trial < 4000; trial++)
        {
            int n = 2 + rng.NextInt(11);
            var f = new double[n];
            for (int i = 0; i < n; i++) f[i] = rng.NextDouble();
            var boundary = new BoundaryPolicy(ends[rng.NextInt(2)], ends[rng.NextInt(2)]);

            Dictionary<int, double> reference = ElderRule(f, boundary);
            (int Index, double Prominence)[] scanned = Peaks(f, 0.0, boundary);

            Assert.Equal(reference.Keys.OrderBy(i => i), scanned.Select(p => p.Index));
            foreach ((int i, double prominence) in scanned) Assert.Equal(reference[i], prominence);
            peaksSeen += scanned.Length;
        }
        Assert.True(peaksSeen > 4000, $"only {peaksSeen} peaks were compared");
    }

    // The prominence of every strict local maximum the policy admits, by the elder rule relative to the cut ends:
    // vertices enter in falling order, a cut end carries a class that never dies, and where two classes meet the
    // younger dies at that level. A class that never dies has the range.
    private static Dictionary<int, double> ElderRule(double[] f, BoundaryPolicy boundary)
    {
        int n = f.Length;
        bool Anchored(int i) => (i == 0 && boundary.Left == WindowEnd.Cut) || (i == n - 1 && boundary.Right == WindowEnd.Cut);

        var parent = new int[n];
        var birth = new double[n];
        var top = new int[n];
        var entered = new bool[n];
        var death = new double?[n];
        int Find(int i) { while (parent[i] != i) i = parent[i]; return i; }

        foreach (int v in Enumerable.Range(0, n).OrderByDescending(i => f[i]))
        {
            parent[v] = v;
            top[v] = v;
            birth[v] = Anchored(v) ? double.PositiveInfinity : f[v];
            entered[v] = true;
            foreach (int w in new[] { v - 1, v + 1 })
            {
                if (w < 0 || w >= n || !entered[w]) continue;
                int a = Find(v), b = Find(w);
                if (a == b) continue;
                (int young, int old) = birth[a] < birth[b] ? (a, b) : (b, a);
                if (!double.IsPositiveInfinity(birth[young])) death[top[young]] = f[v];
                parent[young] = old;
            }
        }

        double range = f.Max() - f.Min();
        var prominence = new Dictionary<int, double>();
        for (int i = 0; i < n; i++)
        {
            if (Anchored(i)) continue;
            bool higherLeft = i > 0 && f[i - 1] > f[i], higherRight = i < n - 1 && f[i + 1] > f[i];
            if (higherLeft || higherRight) continue;
            prominence[i] = death[i] is { } level ? f[i] - level : range;
        }
        return prominence;
    }

    [Fact]
    public void ARisingSpline_HasNoPeak_UnlessItsRightEndIsClosed()
    {
        var basis = new SplineBasis(3);
        var config = new KnotConfig(new[] { 0.5 });
        double[] coef = [0.0, 0.1, 0.5, 0.8, 1.0];   // rising control points: the maximum is at the right end
        var rightClosed = new BoundaryPolicy(WindowEnd.Cut, WindowEnd.Closed);

        Assert.Empty(SplineExtrema.SignificantPeaks(config, coef, basis, relativeProminence: 0.1));
        Assert.Equal(0, SplineExtrema.SignificantPeakCount(config, coef, basis, relativeProminence: 0.1));
        Assert.Empty(SplineExtrema.SignificantPeakSpans(config, coef, basis, relativeProminence: 0.1, dropFraction: 0.5));

        (double location, double height) = Assert.Single(SplineExtrema.SignificantPeaks(config, coef, basis, 0.1, rightClosed));
        Assert.Equal(1.0, location);
        Assert.Equal(1.0, height, 12);
        Assert.Equal(1, SplineExtrema.SignificantPeakCount(config, coef, basis, 0.1, rightClosed));

        // The end peak's flank runs down to the cut left end at 0, so its prominence is the range and its half-drop
        // level is the mid-height.
        PeakSpan span = Assert.Single(SplineExtrema.SignificantPeakSpans(config, coef, basis, 0.1, 0.5, rightClosed));
        Assert.Equal(1.0, span.Location);
        Assert.True(span.RightClipped);
        Assert.False(span.LeftClipped);
        Assert.Equal(0.5, basis.Evaluate(config, coef, span.Left), 9);
    }

    [Fact]
    public void AnInteriorHump_ReadsTheSame_UnderEitherPolicy()
    {
        var basis = new SplineBasis(3);
        var config = new KnotConfig(new[] { 0.25, 0.5, 0.75 });
        double[] coef = [0.0, 0.2, 0.6, 1.0, 0.6, 0.2, 0.0];

        PeakSpan cut = Assert.Single(SplineExtrema.SignificantPeakSpans(config, coef, basis, 0.1, 0.5));
        PeakSpan closed = Assert.Single(SplineExtrema.SignificantPeakSpans(config, coef, basis, 0.1, 0.5, Closed));
        Assert.Equal(cut, closed);
    }

    [Fact]
    public void TheRun_ReadsEdgeMaximaByItsConfig()
    {
        // A rising response: every draw's maximum sits at the right end.
        var rng = new Xoshiro256PlusPlus(7);
        int n = 80;
        var x = new double[n];
        var y = new double[n];
        for (int i = 0; i < n; i++)
        {
            x[i] = (i + 0.5) / n;
            y[i] = x[i] + 0.02 * (rng.NextDouble() - 0.5);
        }
        BarsConfig Config(BoundaryPolicy boundary) => new()
        {
            Prior = new PoissonPrior(3.0), Chains = 2, MasterSeed = 5, BurnIn = 300, MaxSamples = 200, PeakBoundary = boundary,
        };

        BarsResult cut = Bars.Run(Config(default), x, y, x);
        BarsResult rightClosed = Bars.Run(Config(new BoundaryPolicy(WindowEnd.Cut, WindowEnd.Closed)), x, y, x);

        // The policy reads the draws and leaves the chain alone, so the two runs hold the same draws.
        BarsDraw[] cutDraws = cut.Draws.SelectMany(c => c).ToArray();
        BarsDraw[] closedDraws = rightClosed.Draws.SelectMany(c => c).ToArray();
        Assert.Equal(cutDraws.Select(d => d.Coefficients), closedDraws.Select(d => d.Coefficients));

        Assert.DoesNotContain(cutDraws, d => d.Peak.Spans.Any(s => s.Location is 0.0 or 1.0));
        Assert.All(closedDraws, d => Assert.DoesNotContain(d.Peak.Spans, s => s.Location == 0.0));
        int atRightEnd = closedDraws.Count(d => d.Peak.Spans.Any(s => s.Location == 1.0));
        Assert.True(atRightEnd > closedDraws.Length / 2, $"{atRightEnd} of {closedDraws.Length} draws peak at the right end");
        Assert.True(rightClosed.PeakCountMean > cut.PeakCountMean);
    }
}
