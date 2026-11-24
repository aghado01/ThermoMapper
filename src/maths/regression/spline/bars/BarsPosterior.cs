using System;
using System.Collections.Generic;
using System.Linq;
using Maths.Samplers.Ensemble;

namespace Maths.Regression.Spline.Bars;

/// <summary>Published BARS functionals, including the conditional-mean fit and its total posterior SD.</summary>
public sealed record BarsFitSummary(double[] Grid, double[] Fit, double[] FitSd, RHatDiagnostic[] RHatFit,
    double[] PeakIntensity, double[] SpanCoverage, double PeakCountMean, PeakPosterior Peak, IReadOnlyList<PeakMode> PeakModes,
    double MeanKnots, ConvergenceDiagnostic Knots, RHatDiagnostic RHatFitMax, ConvergenceVerdict Verdict,
    int SamplesUsed, int[] ChainSeeds, double AcceptanceRate, CoefficientUncertainty Uncertainty)
{
    public static BarsFitSummary From(BarsResult r) => new(r.Grid, r.Fit, r.FitSd, r.RHatFit,
        r.PeakIntensity, r.SpanCoverage, r.PeakCountMean, r.Peak, r.PeakModes, r.MeanKnots,
        r.Knots, r.RHatFitMax, r.Verdict, r.SamplesUsed, r.ChainSeeds, r.AcceptanceRate, r.Uncertainty);
}

/// <summary>Draw-wise global maxima summarized after changing the reporting coordinate.</summary>
public sealed record ArgmaxLocationSummary(double Mean, double Lower, double Upper)
{
    public static ArgmaxLocationSummary Project(BarsResult fit, Func<double, double> coordinate)
    {
        var locations = new DrawSample();
        double mean = 0;
        foreach (var chain in fit.Draws)
            foreach (var draw in chain)
            {
                double value = coordinate(draw.Peak.ArgmaxLocation);
                locations.Add(value);
                mean += (value - mean) / locations.Count;
            }
        return new(mean, locations.Quantile(.025), locations.Quantile(.975));
    }
}

/// <summary>One ordered coefficient draw. Evaluation returns the sampled latent curve.</summary>
public sealed record BarsPosteriorDraw(int Chain, int Index, BarsDraw Draw)
{
    public double[] Evaluate(SplineBasis basis, double[] coordinates)
    {
        if (Draw.Coefficients.Length != basis.Dimension(Draw.Knots.Count))
            throw new ArgumentException("Draw coefficient count differs from the fitted basis dimension.");
        return coordinates.Select(x => x is >= 0 and <= 1 ? basis.Evaluate(Draw.Knots, Draw.Coefficients, x) :
            throw new ArgumentOutOfRangeException(nameof(coordinates))).ToArray();
    }

    public static IEnumerable<BarsPosteriorDraw> Ordered(BarsResult result)
    {
        for (int chain = 0; chain < result.Draws.Count; chain++)
            for (int index = 0; index < result.Draws[chain].Count; index++)
                yield return new(chain, index, result.Draws[chain][index]);
    }
}

/// <summary>Highest significant interior peak in an interval per draw. Quantiles condition on detection.
/// Chain diagnostics require a location for every draw, preserving draw order and autocorrelation.</summary>
public sealed record PeakLocationReadout(int[] DetectedByChain, double Lower, double Median, double Upper,
    ConvergenceDiagnostic? Convergence)
{
    public static PeakLocationReadout InInterval(IReadOnlyList<IReadOnlyList<BarsDraw>> chains,
        double lower, double upper, Func<double, double> reportCoordinate)
    {
        if (!(0 <= lower && lower < upper && upper <= 1)) throw new ArgumentException("Invalid peak interval.");
        var sample = new DrawSample();
        var series = new double[chains.Count][];
        for (int c = 0; c < chains.Count; c++)
        {
            var locations = new List<double>();
            foreach (var draw in chains[c])
            {
                PeakSpan? selected = null;
                foreach (var peak in draw.Peak.Spans)
                    if (peak.Location >= lower && peak.Location < upper && peak.Location > 0 &&
                        (selected is null || peak.Height > selected.Value.Height))
                        selected = peak;
                if (selected is not { } match) continue;
                double location = reportCoordinate(match.Location);
                locations.Add(location);
                sample.Add(location);
            }
            series[c] = locations.ToArray();
        }
        var counts = series.Select(s => s.Length).ToArray();
        bool complete = series.Length >= 2 && counts[0] >= 4 &&
            chains.Select((chain, i) => counts[i] == counts[0] && counts[i] == chain.Count).All(full => full);
        double Quantile(double p) => sample.Count == 0 ? double.NaN : sample.Quantile(p);
        return new(counts, Quantile(0.025), Quantile(0.5), Quantile(0.975),
            complete ? ChainDiagnostics.Diagnose(series) : null);
    }
}
