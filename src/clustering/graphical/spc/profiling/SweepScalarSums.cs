using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Graphs.Models.Potts.Observables;

namespace Clustering.Graphical.SPC.Profiling;

public readonly record struct SweepScalarSums(double MagnetizationSum, double MagnetizationSquaredSum,
    double EnergySum, double EnergySquaredSum, double FkSizeSquaredSum, double FkSizeSquaredExcludingGiantSum)
{
    public static SweepScalarSums From(Accumulator f) => new(f.RunningSumMag, f.RunningSumMagSq,
        f.RunningSumEnergy, f.RunningSumEnergySq, f.RunningSumSqClusterSizes, f.RunningSumSqClusterSizesExcl);

    public static SweepScalarSums operator +(SweepScalarSums a, SweepScalarSums b) =>
        new(a.MagnetizationSum + b.MagnetizationSum, a.MagnetizationSquaredSum + b.MagnetizationSquaredSum,
            a.EnergySum + b.EnergySum, a.EnergySquaredSum + b.EnergySquaredSum,
            a.FkSizeSquaredSum + b.FkSizeSquaredSum, a.FkSizeSquaredExcludingGiantSum + b.FkSizeSquaredExcludingGiantSum);

    internal SweepMoments Reduce(long draws, int sites) => new(
        Magnetization.Reduce(MagnetizationSum, MagnetizationSquaredSum, draws).Variance,
        SpecificHeat.EnergyVariance(EnergySum, EnergySquaredSum, draws),
        Susceptibility.Reduce(FkSizeSquaredSum, draws, sites),
        Susceptibility.Reduce(FkSizeSquaredExcludingGiantSum, draws, sites));
}
