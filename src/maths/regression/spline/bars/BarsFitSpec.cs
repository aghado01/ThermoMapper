using System;
using Maths.Regression.GPrior;

namespace Maths.Regression.Spline.Bars;

public enum BarsObservationFamily { Normal, StudentT }
public enum BarsKnotProposal { LocalBeta, Uniform }

/// <summary>Reproducible B-spline fit with a Normal or Student-t observation law and Poisson knot count.</summary>
public sealed record BarsFitSpec : BarsSamplingSettings
{
    public BarsObservationFamily ObservationModel { get; init; } = BarsObservationFamily.Normal;
    public GPriorCentre PriorCentre { get; init; } = GPriorCentre.Median;
    public double StudentDegreesOfFreedom { get; init; } = 4;
    public double PoissonMean { get; init; } = 5;
    public BarsKnotProposal Proposal { get; init; } = BarsKnotProposal.LocalBeta;
    public double LocalBetaTau { get; init; } = 50;

    public FittedBarsModel Fit(double[] x, double[] y, double[] grid) => new(this, Bars.Run(Resolve(), x, y, grid));

    public BarsConfig Resolve() => new(this)
    {
        Model = new WeightedNormalModel(PriorCentre),
        Robustness = ObservationModel switch
        {
            BarsObservationFamily.Normal => null,
            BarsObservationFamily.StudentT => new StudentTWeights(StudentDegreesOfFreedom),
            _ => throw new ArgumentOutOfRangeException(nameof(ObservationModel))
        },
        Prior = new PoissonPrior(PoissonMean),
        Kernel = Proposal switch
        {
            BarsKnotProposal.LocalBeta => new LocalBetaKernel(LocalBetaTau),
            BarsKnotProposal.Uniform => new UniformKernel(),
            _ => throw new ArgumentOutOfRangeException(nameof(Proposal))
        }
    };
}

/// <summary>The resolved fit and the settings that produced it, kept together for publication.</summary>
public sealed class FittedBarsModel
{
    internal FittedBarsModel(BarsFitSpec settings, BarsResult posterior) => (Settings, Posterior) = (settings, posterior);
    public BarsFitSpec Settings { get; }
    public BarsResult Posterior { get; }
}
