using System;
using System.Linq;
using Clustering.Graphical.SPC.Bars;
using Clustering.Graphical.SPC.Runtime.Scheduling;
using Maths.Regression.Spline.Bars;

namespace VizApi;

internal sealed record EyeBarsSettings(string Coordinate = "log", int Chains = 4, int BurnIn = 6000,
    int Samples = 8000, int Seed = 112402, double MeanKnots = 5);
internal sealed record EyeObservation(double Temperature, double Value);
internal sealed record EyeBarsRequest(EyeObservation[] Observations, EyeBarsSettings Settings)
{
    public object Fit()
    {
        if (Settings is null || Observations is null || Observations.Length is < 4 or > 128)
            throw new ArgumentException("A cubic fit needs settings and at least four measured temperatures (maximum 128).");
        if (Settings.Chains is < 2 or > 8 || Settings.BurnIn is < 0 or > 50000 ||
            Settings.Samples is < 100 or > 50000 || !(Settings.MeanKnots is >= 0.25 and <= 30))
            throw new ArgumentException("Check the chain count, sampling budget and Poisson knot prior.");
        double previous = 0;
        foreach (var row in Observations)
        {
            if (row is null || !double.IsFinite(row.Value) || !double.IsFinite(row.Temperature) || row.Temperature <= previous)
                throw new ArgumentException("Measurements need finite values and strictly increasing positive temperatures.");
            previous = row.Temperature;
        }
        if (Observations.All(row => row.Value == Observations[0].Value))
            throw new ArgumentException("All measured values are equal. There is no variation to fit.");

        var axis = new ThermalAxis(Observations[0].Temperature, Observations[^1].Temperature, Settings.Coordinate switch
        {
            "linear" => TemperatureCoordinate.Linear,
            "log" => TemperatureCoordinate.Log,
            _ => throw new ArgumentException("Choose a linear or log temperature coordinate.")
        });
        var regression = new BarsFitSpec
        {
            Chains = Settings.Chains, BurnIn = Settings.BurnIn, MaxSamples = Settings.Samples,
            PoissonMean = Settings.MeanKnots, MasterSeed = Settings.Seed
        };
        var grid = Enumerable.Range(0, 121).Select(i => i / 120.0).ToArray();
        var fit = regression.Fit(Observations.Select(r => axis.ToUnit(r.Temperature)).ToArray(),
            Observations.Select(r => r.Value).ToArray(), grid).Posterior;
        return new
        {
            Settings, Count = Observations.Length, Temperatures = grid.Select(axis.ToPhysical),
            Mean = fit.Fit, Sd = fit.FitSd, Verdict = fit.Verdict.Outcome.ToString(),
            FitRHat = double.IsFinite(fit.RHatFitMax.Value) ? fit.RHatFitMax.Value : (double?)null,
            FitRHatState = fit.RHatFitMax.State.ToString(),
            Peak = ArgmaxLocationSummary.Project(fit, axis.ToPhysical)
        };
    }
}
