using System;
using Graphs;
using Graphs.Coupling;
using Graphs.Distance;

namespace VizApi;

// Editor values map onto the production construction stages; K comes from the existing SPC request.
internal sealed record EyeGraphSettings(
    string Metric = "euclidean", double MinkowskiP = 1.5,
    string Neighborhood = "MutualKnn", double Radius = .15, string Repair = "NoRepair",
    string Kernel = "Gaussian", double GaussianWeight = 1, double CauchyWeight = 1, double LaplacianWeight = 1,
    string Bandwidth = "MeanEdgeDistance", double FixedBandwidth = .1, string ScaleEdges = "BeforeRepair",
    string Gauge = "InverseMeanDegree", string Lmp = "Off", double CouplingFloor = 1e-10,
    int? ScaleRank = null, string LmpRank = "Strict")
{
    internal GraphMetric Bind(double[][] points)
    {
        // Preserve the original eye viewer's inline Euclidean distance and its floating-point path.
        if (Metric == "euclidean") return GraphMetric.FromFeatures(points);
        var spec = Metric switch
        {
            "manhattan" => new MetricSpec(MetricKind.Manhattan),
            "minkowski" when MinkowskiP is >= 1 and <= 2 => new MetricSpec(MetricKind.Minkowski, MinkowskiP),
            _ => throw new ArgumentException("Choose Euclidean, Manhattan or Minkowski with p between 1 and 2.")
        };
        return GraphMetric.FromFeatures(points, MetricRegistry.Create(spec));
    }

    internal GraphCompilerConfig Compiler(int k)
    {
        bool radius = Neighborhood == "EpsilonBall";
        if (radius && !(double.IsFinite(Radius) && Radius > 0))
            throw new ArgumentException("The neighborhood radius must be finite and positive.");
        bool fixedScale = Bandwidth == "Fixed";
        if (fixedScale && !(double.IsFinite(FixedBandwidth) && FixedBandwidth > 0))
            throw new ArgumentException("The fixed bandwidth must be finite and positive.");
        if (!double.IsFinite(CouplingFloor) || CouplingFloor < 0)
            throw new ArgumentException("The coupling floor must be finite and nonnegative.");
        if (!radius && !fixedScale && ScaleRank is int rank && (rank < 1 || rank > k))
            throw new ArgumentException($"Bandwidth neighbor rank must be between 1 and the effective K ({k}).");
        double width = fixedScale ? FixedBandwidth : 0;
        IKernelDescriptor kernel = Kernel switch
        {
            "Gaussian" => new Gaussian(width), "Cauchy" => new Cauchy(width),
            "Laplacian" => new Laplacian(width), "Linear" => new Linear(width),
            "Mixture" => MixtureKernel(width),
            _ => throw new ArgumentException($"Unknown coupling kernel '{Kernel}'.")
        };
        return new()
        {
            Topology = radius ? new() { Kind = TopologyKind.EpsilonBall, Epsilon = Radius } : new() { Kind = TopologyKind.Knn, K = k },
            Filter = new() { Kind = radius ? FilterKind.OrRule : Choice<FilterKind>(Neighborhood) },
            Repair = new() { Kind = Choice<RepairKind>(Repair) },
            Projection = new CouplingProjection
            {
                Kernel = kernel, BandwidthOverride = fixedScale || Bandwidth == "Metric" ? null : Choice<BandwidthStrategy>(Bandwidth),
                ScaleEdges = Choice<ScaleEdgeSet>(ScaleEdges), ScaleRank = radius || fixedScale ? null : ScaleRank,
                Gauge = Choice<GaugeKind>(Gauge), CouplingFloor = CouplingFloor, LmpRank = Choice<LmpRankRule>(LmpRank),
                LmpRescale = Lmp switch { "Off" => false, "On" => true, "Auto" => null, _ => throw new ArgumentException("Unknown LMP mode.") }
            }
        };
    }

    private Mixture MixtureKernel(double width)
    {
        double sum = GaussianWeight + CauchyWeight + LaplacianWeight;
        if (GaussianWeight < 0 || CauchyWeight < 0 || LaplacianWeight < 0 || !double.IsFinite(sum) || sum <= 0)
            throw new ArgumentException("Mixture weights must be nonnegative and have a finite positive sum.");
        return new(GaussianWeight / sum, CauchyWeight / sum, LaplacianWeight / sum, width, width, width);
    }

    private static T Choice<T>(string name) where T : struct, Enum =>
        Enum.TryParse<T>(name, out var value) && Enum.GetName(value) == name ? value :
            throw new ArgumentException($"Unknown {typeof(T).Name} '{name}'.");
}
