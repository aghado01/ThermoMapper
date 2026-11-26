using System;
using System.Linq;
using Graphs.Primitives;
using Graphs.Spectral;

namespace Graphs.Pipeline.Scalers;

internal sealed class MagneticDiffusionScaler(IEdgeScaler inner, MagneticDiffusionConfig config, double[][]? points,
    MagneticPhaseField? observed) : IEdgeScaler
{
    public ScalerResult Scale(NeighborSelection refined, int n)
    {
        if (!double.IsFinite(config.FluxDensity))
            throw new ArgumentException("Magnetic flux density must be finite.");
        if (observed is not null && config.FluxDensity != 0)
            throw new ArgumentException("Choose an observed phase field or a uniform projected flux density.");
        int a = config.FirstAxis, b = config.SecondAxis;
        if (config.FluxDensity != 0 && (a < 0 || b < 0 || a == b || points is null || points.Length != n ||
            points.Any(row => row is null || row.Length <= Math.Max(a, b) || !double.IsFinite(row[a]) || !double.IsFinite(row[b]))))
            throw new ArgumentException("A nonzero uniform field requires two distinct finite feature coordinates.");
        double Phase(int i, int j)
        {
            if (config.FluxDensity == 0) return 0;
            // The cyclic sum is field strength times signed projected area. Centering is a gauge choice.
            var x = points![i]; var y = points[j]; var o = points[0];
            return (.5 * config.FluxDensity) * ((x[a] - o[a]) * (y[b] - o[b]) - (x[b] - o[b]) * (y[a] - o[a]));
        }
        var result = inner.Scale(refined, n);
        return result with { Graph = MagneticHeat.Affinities(result.Graph, config.Time, observed?.Radians ?? Phase) };
    }
}
