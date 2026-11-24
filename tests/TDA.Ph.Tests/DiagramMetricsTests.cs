#nullable enable
using System;
using Maths.Topology;
using Xunit;

namespace TDA.Ph.Tests;

public sealed class DiagramMetricsTests
{
    [Fact]
    public void IdenticalFiniteDiagrams_ReturnZero()
    {
        var bars = new[] { new Bar(0.0, 2.0, 1), new Bar(1.0, 3.0, 1) };
        var a = new Barcode(bars);
        var b = new Barcode(bars);

        double w2 = DiagramMetrics.Wasserstein(a, b, dimension: 1, p: 2.0);
        Assert.Equal(0.0, w2, precision: 12);
    }

    [Fact]
    public void SinglePointVsEmpty_W2EqualsDiagonalDistance()
    {
        var a = new Barcode(new[] { new Bar(0.0, 2.0, 0) });
        var b = new Barcode(Array.Empty<Bar>());

        // L∞ distance to diagonal = (Death - Birth) / 2 = 1
        double w2 = DiagramMetrics.Wasserstein(a, b, dimension: 0, p: 2.0);
        Assert.Equal(1.0, w2, precision: 12);
    }

    [Fact]
    public void EssentialBars_MatchedInfiniteOnMismatch_ReturnsZero()
    {
        var a = new Barcode(new[] { new Bar(0.0, double.PositiveInfinity, 0) });
        var b = new Barcode(new[] { new Bar(0.0, double.PositiveInfinity, 0) });

        double w = DiagramMetrics.Wasserstein(a, b, dimension: 0);
        Assert.Equal(0.0, w);
    }

    [Fact]
    public void EssentialBars_MismatchedInfiniteOnMismatch_ReturnsInfinity()
    {
        var a = new Barcode(new[] { new Bar(0.0, double.PositiveInfinity, 0) });
        var b = new Barcode(Array.Empty<Bar>());

        double w = DiagramMetrics.Wasserstein(a, b, dimension: 0);
        Assert.True(double.IsPositiveInfinity(w));
    }

    [Fact]
    public void EssentialBars_MismatchedFinitePenalty_ChargesPerBar()
    {
        var a = new Barcode(new[] { new Bar(0.0, double.PositiveInfinity, 0) });
        var b = new Barcode(Array.Empty<Bar>());
        var policy = DiagramMetrics.EssentialPolicy.FinitePenalty(perBar: 2.0);

        double w2 = DiagramMetrics.Wasserstein(a, b, dimension: 0, p: 2.0, essential: policy);
        Assert.Equal(2.0, w2, precision: 12);
    }

    [Fact]
    public void EssentialBars_SameCountDifferentBirth_ChargesBirthDistance()
    {
        // A preserved-but-shifted loop must score its shift, not zero: (1, ∞) vs (100, ∞) is
        // |Δbirth| = 99 (death = ∞ on both sides collapses the L∞ ground metric to the births).
        var a = new Barcode(new[] { new Bar(1.0, double.PositiveInfinity, 1) });
        var b = new Barcode(new[] { new Bar(100.0, double.PositiveInfinity, 1) });

        double w2 = DiagramMetrics.Wasserstein(a, b, dimension: 1, p: 2.0);
        Assert.Equal(99.0, w2, precision: 12);
    }

    [Fact]
    public void EssentialBars_SameCountSameBirth_ReturnsZero()
    {
        var a = new Barcode(new[] { new Bar(3.0, double.PositiveInfinity, 1) });
        var b = new Barcode(new[] { new Bar(3.0, double.PositiveInfinity, 1) });

        double w2 = DiagramMetrics.Wasserstein(a, b, dimension: 1, p: 2.0);
        Assert.Equal(0.0, w2, precision: 12);
    }

    [Fact]
    public void EssentialBars_MatchedBirthTermJoinsFiniteMatching()
    {
        // Identical finite bars contribute 0; the essential pair contributes |1 − 3|² = 4 → W₂ = 2.
        var a = new Barcode(new[] { new Bar(1.0, double.PositiveInfinity, 1), new Bar(0.0, 2.0, 1) });
        var b = new Barcode(new[] { new Bar(3.0, double.PositiveInfinity, 1), new Bar(0.0, 2.0, 1) });

        double w2 = DiagramMetrics.Wasserstein(a, b, dimension: 1, p: 2.0);
        Assert.Equal(2.0, w2, precision: 12);
    }

    [Fact]
    public void EssentialBars_FinitePenalty_MatchesMinCountThenChargesSurplus()
    {
        // Births {1, 5} vs {2}: the assignment pairs 1 ↔ 2 (distance 1) and leaves 5 as the
        // surplus bar charged at perBar — total (1 + 10)^(1/1) = 11 for p = 1.
        var a = new Barcode(new[]
        {
            new Bar(1.0, double.PositiveInfinity, 1),
            new Bar(5.0, double.PositiveInfinity, 1),
        });
        var b = new Barcode(new[] { new Bar(2.0, double.PositiveInfinity, 1) });
        var policy = DiagramMetrics.EssentialPolicy.FinitePenalty(perBar: 10.0);

        double w1 = DiagramMetrics.Wasserstein(a, b, dimension: 1, p: 1.0, essential: policy);
        Assert.Equal(11.0, w1, precision: 12);
    }

    [Fact]
    public void Wasserstein_RejectsNaNP()
    {
        var a = new Barcode(Array.Empty<Bar>());
        var b = new Barcode(Array.Empty<Bar>());

        Assert.Throws<ArgumentOutOfRangeException>(() =>
            DiagramMetrics.Wasserstein(a, b, dimension: 0, p: double.NaN));
    }

    [Theory]
    [InlineData(-1.0)]
    [InlineData(double.NaN)]
    [InlineData(double.PositiveInfinity)]
    public void FinitePenalty_RejectsNegativeOrNonFinitePerBar(double perBar)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            DiagramMetrics.EssentialPolicy.FinitePenalty(perBar));
    }

    [Fact]
    public void FinitePenalty_ZeroPerBar_DisablesSurplusCharge()
    {
        // Zero is a legitimate degenerate policy: surplus essentials go uncharged by choice.
        var a = new Barcode(new[] { new Bar(0.0, double.PositiveInfinity, 0) });
        var b = new Barcode(Array.Empty<Bar>());
        var policy = DiagramMetrics.EssentialPolicy.FinitePenalty(perBar: 0.0);

        double w2 = DiagramMetrics.Wasserstein(a, b, dimension: 0, p: 2.0, essential: policy);
        Assert.Equal(0.0, w2, precision: 12);
    }

    [Fact]
    public void Wasserstein_RejectsPBelowOne()
    {
        var a = new Barcode(Array.Empty<Bar>());
        var b = new Barcode(Array.Empty<Bar>());

        Assert.Throws<ArgumentOutOfRangeException>(() =>
            DiagramMetrics.Wasserstein(a, b, dimension: 0, p: 0.5));
    }

    [Fact]
    public void Wasserstein_RejectsPositiveInfinityP()
    {
        var a = new Barcode(Array.Empty<Bar>());
        var b = new Barcode(Array.Empty<Bar>());

        var ex = Assert.Throws<ArgumentOutOfRangeException>(() =>
            DiagramMetrics.Wasserstein(a, b, dimension: 0, p: double.PositiveInfinity));
        Assert.Contains("Bottleneck", ex.Message);
    }

    [Fact]
    public void Bottleneck_ExactOnFiniteAndEssentialCases_AndAgreesWithHighPWasserstein()
    {
        var empty = new Barcode(Array.Empty<Bar>());
        Assert.Equal(0.0, DiagramMetrics.Bottleneck(empty, empty, dimension: 0));

        // Single finite bar vs empty -> diagonal distance (2 - 0)/2 = 1.0
        var one = new Barcode(new[] { new Bar(0.0, 2.0, 0) });
        Assert.Equal(1.0, DiagramMetrics.Bottleneck(one, empty, dimension: 0), precision: 12);

        // Two close bars in A competing for one bar in B: one must project to diagonal at cost 2.0
        var twoClose = new Barcode(new[] { new Bar(0.0, 4.0, 1), new Bar(0.1, 4.1, 1) });
        var singleTarget = new Barcode(new[] { new Bar(0.0, 4.0, 1) });
        Assert.Equal(2.0, DiagramMetrics.Bottleneck(twoClose, singleTarget, dimension: 1), precision: 12);

        // Essential mismatch: +Infinity under default policy, max(|1 - 2|, perBar) under FinitePenalty
        var essA = new Barcode(new[] { new Bar(1.0, double.PositiveInfinity, 1), new Bar(5.0, double.PositiveInfinity, 1) });
        var essB = new Barcode(new[] { new Bar(2.0, double.PositiveInfinity, 1) });
        Assert.True(double.IsPositiveInfinity(DiagramMetrics.Bottleneck(essA, essB, dimension: 1)));
        Assert.Equal(3.5, DiagramMetrics.Bottleneck(essA, essB, dimension: 1, DiagramMetrics.EssentialPolicy.FinitePenalty(3.5)), precision: 12);
        Assert.Equal(1.0, DiagramMetrics.Bottleneck(essA, essB, dimension: 1, DiagramMetrics.EssentialPolicy.FinitePenalty(0.5)), precision: 12);

        // Random finite diagrams: d_B <= W_p <= (n + m)^(1/p) * d_B for every p >= 1
        var rng = new Random(17);
        for (int trial = 0; trial < 25; trial++)
        {
            int n = rng.Next(0, 10);
            int m = rng.Next(0, 10);
            var barsA = new Bar[n];
            var barsB = new Bar[m];
            for (int i = 0; i < n; i++)
            {
                double b = rng.NextDouble() * 5.0;
                barsA[i] = new Bar(b, b + rng.NextDouble() * 4.0, 1);
            }
            for (int j = 0; j < m; j++)
            {
                double b = rng.NextDouble() * 5.0;
                barsB[j] = new Bar(b, b + rng.NextDouble() * 4.0, 1);
            }

            var dgmA = new Barcode(barsA);
            var dgmB = new Barcode(barsB);
            double db = DiagramMetrics.Bottleneck(dgmA, dgmB, dimension: 1);
            double dbSym = DiagramMetrics.Bottleneck(dgmB, dgmA, dimension: 1);
            Assert.Equal(db, dbSym, precision: 12);

            const double p = 32.0;
            double wp = DiagramMetrics.Wasserstein(dgmA, dgmB, dimension: 1, p: p);
            double factor = Math.Pow(Math.Max(1, n + m), 1.0 / p);
            Assert.True(db <= wp + 1e-9, $"Expected d_B ({db}) <= W_{p} ({wp})");
            Assert.True(wp <= factor * db + 1e-9, $"Expected W_{p} ({wp}) <= {factor} * d_B ({factor * db})");
        }
    }
}
