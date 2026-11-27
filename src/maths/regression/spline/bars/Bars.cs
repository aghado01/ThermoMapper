using System;

using Maths.Regression.Spline;

namespace Maths.Regression.Spline.Bars;

/// <summary>
/// Declarative configuration for a BARS run — the "state of the universe" the strict core consumes
/// (<see cref="Bars.Run"/>). Components are supplied as instances (model / prior / kernel / robustness) with
/// sensible defaults; the ensemble and stopping knobs follow. A fluent/chained surface, if wanted, belongs at
/// the REPL boundary, not here.
/// </summary>
public sealed record BarsConfig : BarsSamplingSettings
{
    public BarsConfig() { }
    internal BarsConfig(BarsSamplingSettings settings) : base(settings) { }

    /// <summary>Carrier realization; null = cubic <see cref="SplineBasis"/>(<see cref="Degree"/>). Use a <see cref="StepBasis"/> for step-function fits.</summary>
    public IBasis? Basis { get; init; }

    /// <summary>Observation model — the likelihood (default exact weighted-Normal).</summary>
    public IObservationModel Model { get; init; } = new WeightedNormalModel();

    /// <summary>Prior on the knot count.</summary>
    public IComplexityPrior Prior { get; init; } = new PoissonPrior(5.0);

    /// <summary>Proposal locality kernel, shared by every chain (immutable).</summary>
    public IKnotKernel Kernel { get; init; } = new LocalBetaKernel(50.0);

    /// <summary>When set, each chain tunes its own local-Beta kernel from this initial τ during burn-in, then
    /// freezes it; overrides <see cref="Kernel"/> for proposals. Null = the fixed <see cref="Kernel"/>.</summary>
    public double? AdaptKernelTau { get; init; }

    /// <summary>Optional scale-mixture robustness (null = non-robust least squares).</summary>
    public IWeightResampler? Robustness { get; init; }

    /// <summary>Optional variance-mean noise (<see cref="BarsNoise"/>, OQ20): skewed or quantile BARS, or a scale mixture with its latents
    /// kept; in place of <see cref="Robustness"/>, on <see cref="WeightEvery"/>'s cadence.</summary>
    public BarsNoise? Noise { get; init; }
}

/// <summary>Value settings shared by live and serializable BARS specifications.</summary>
public abstract record BarsSamplingSettings
{
    /// <summary>Spline degree (3 = cubic).</summary>
    public int Degree { get; init; } = 3;

    public int Chains { get; init; } = 4;
    public int MasterSeed { get; init; }
    public int BurnIn { get; init; } = 2000;
    public int MaxSamples { get; init; } = 2000;
    public int StartDispersion { get; init; } = 4;
    public int WeightEvery { get; init; } = 25;

    /// <summary>Stop once every reported functional's R̂ meets this target and the knot count's bulk and tail ESS reach
    /// <see cref="MinEssPerChain"/> per chain (0 = run the full <see cref="MaxSamples"/>); frozen or unavailable
    /// readings never do. Needs at least two chains.</summary>
    public double RHatTarget { get; init; }

    /// <summary>Samples per round between R̂ checks (≤0 = a single round).</summary>
    public int BatchSize { get; init; }

    /// <summary>The ESS per chain an R̂ stop waits for (Vehtari et al. 2021 recommend 100). BARS's knot count mixes
    /// slowly, so meeting it can take tens of thousands of draws per chain.</summary>
    public double MinEssPerChain { get; init; } = Maths.Samplers.Ensemble.ChainEnsemble.MinEssPerChain;

    /// <summary>Relative prominence (fraction of the fit's range) for the significant-peak count.</summary>
    public double PeakProminence { get; init; } = 0.1;

    /// <summary>
    /// Drop fraction defining each peak's span: the span runs to where the curve falls this fraction of the peak's
    /// prominence below the apex (½ = the FWHM analogue). A <c>DOMAIN-PREMISE</c> — the consumer's notion of "the
    /// span around the peak", not BARS's.
    /// </summary>
    public double SpanDropFraction { get; init; } = 0.5;

    /// <summary>
    /// How each end of the window is read by the peak readout: <see cref="WindowEnd.Cut"/> or
    /// <see cref="WindowEnd.Closed"/>, both cut by default, so a maximum at an end is not a peak. A
    /// <c>DOMAIN-PREMISE</c> — whether an edge maximum is a transition is the consumer's to say.
    /// </summary>
    public BoundaryPolicy PeakBoundary { get; init; }

    /// <summary>The support gate: every basis function needs column mass Σᵢ Bⱼ(xᵢ) at least this, one data point's worth
    /// by default; 0 turns it off. It restricts the knot prior's support, since it reads only the inputs and the knots.</summary>
    public double MinColumnMass { get; init; } = SplineTarget.DefaultMinColumnMass;

    /// <summary>ε, the share of births drawn from <see cref="BirthBase"/> rather than near an existing knot. The default 1
    /// draws every birth from the base; below 1 restores DMGK's local births in part, and 0 entirely. A positive share lets
    /// a knot far from the others be removed (<see cref="KnotBirthDensity"/>).</summary>
    public double BirthExploration { get; init; } = 1.0;

    /// <summary>The base measure of the exploratory births and of the first knot.</summary>
    public BirthBase BirthBase { get; init; } = BirthBase.Uniform;
}

/// <summary>Strict-core entry point: build the ensemble from a <see cref="BarsConfig"/> and run it.</summary>
public static class Bars
{
    public static BarsResult Run(BarsConfig config, double[] x, double[] y, double[] grid)
    {
        ArgumentNullException.ThrowIfNull(config);
        IBasis basis = config.Basis ?? new SplineBasis(config.Degree);
        var ensemble = new BarsEnsemble(basis, config.Model, config.Prior, config.Kernel, config.Robustness,
                                        adaptKernelTau: config.AdaptKernelTau, minColumnMass: config.MinColumnMass,
                                        birthExploration: config.BirthExploration, birthBase: config.BirthBase, noise: config.Noise);
        return ensemble.Run(x, y, grid,
            config.Chains, config.MasterSeed, config.BurnIn, config.MaxSamples,
            config.StartDispersion, config.WeightEvery, config.RHatTarget, config.BatchSize, config.PeakProminence,
            config.SpanDropFraction, config.MinEssPerChain, config.PeakBoundary);
    }
}
