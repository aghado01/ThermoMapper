using System.Text.Json.Serialization;
using Graphs.Coupling;
using Graphs.Distance;

namespace Graphs;

// =========================================================================
// IEdgeProjection — the L3 stage of the graph spine
// =========================================================================
// The caller DECLARES the projection it wants; GraphCompiler.Build emits
// exactly that and echoes the kind onto GraphBuildResult.WeightKind, so a
// consumer can assert it was handed the weight semantics it expects (Potts
// requires Coupling, HDBSCAN-sparse requires Distance).
//
// This replaces the former mandatory/terminal ScalingConfig: "couple via a
// kernel" is now one projection among several, not the only way to finish a
// build. The conditioned distance graph (L2 output) is reachable directly via
// DistanceProjection.
// =========================================================================

/// <summary>
/// Declares how the conditioned (post-refinement) edge distances become the
/// output edge weights a given consumer needs. See <see cref="EdgeWeightKind"/>.
/// </summary>
[JsonPolymorphic(TypeDiscriminatorPropertyName = "kind")]
[JsonDerivedType(typeof(DistanceProjection), "distance")]
[JsonDerivedType(typeof(UnweightedProjection), "unweighted")]
[JsonDerivedType(typeof(CouplingProjection), "coupling")]
[JsonDerivedType(typeof(AffinityProjection), "affinity")]
public interface IEdgeProjection
{
    [JsonIgnore] EdgeWeightKind Kind { get; }
}

/// <summary>
/// Pass-through: output weights are the conditioned distances themselves —
/// the L2 artifact. Consumed by HDBSCAN-sparse (which lifts to mutual
/// reachability) and Mapper (which wants the structural distance graph and no
/// kernel). Carries no parameters.
/// </summary>
public sealed record DistanceProjection : IEdgeProjection
{
    [JsonIgnore] public EdgeWeightKind Kind => EdgeWeightKind.Distance;
}

/// <summary>Binary adjacency with weight one for every admitted edge.</summary>
public sealed record UnweightedProjection : IEdgeProjection
{
    [JsonIgnore] public EdgeWeightKind Kind => EdgeWeightKind.Unweighted;
}

/// <summary>
/// Coupling kernel: <c>J = kernel(distance)</c>. The SPC / Potts terminal
/// projection and the role the former <c>ScalingConfig</c> played. The kernel,
/// LMP rescaling, and bandwidth-strategy override live here because they are
/// meaningful only for a kernel projection — they no longer clutter
/// <see cref="GraphCompilerConfig"/> as top-level fields that go inert in
/// distance mode.
/// </summary>
public sealed record CouplingProjection : IEdgeProjection
{
    /// <summary>Optional normalized heat on the surviving conductive graph, before the final coupling gauge.</summary>
    [JsonIgnore(Condition = JsonIgnoreCondition.WhenWritingNull)]
    public MagneticDiffusionConfig? MagneticDiffusion { get; init; }

    /// <summary><b>Required.</b> Kernel descriptor driving coupling
    /// computation (Gaussian, Cauchy, Laplacian, Linear, Mixture).</summary>
    public required IKernelDescriptor Kernel { get; init; }

    /// <summary>Local Mutual Proximity post-rescaling. <c>null</c> =
    /// diagnostic-driven; <c>true</c>/<c>false</c> = explicit user assertion. Repair edges keep
    /// their kernel coupling under LMP.</summary>
    public bool? LmpRescale { get; init; }

    /// <summary>Override for the metric's declared
    /// <see cref="MetricProperties.BandwidthStrategy"/>. <c>null</c> = use the
    /// metric's preference; non-null is an explicit override. (Was
    /// <c>BandwidthConfig.StrategyOverride</c>.)</summary>
    public BandwidthStrategy? BandwidthOverride { get; init; }

    /// <summary>Coupling fidelity — how the metric's curvature enters the kernel.
    /// <c>Auto</c> resolves from geometry at build time.</summary>
    public CouplingFidelity Fidelity { get; init; } = CouplingFidelity.Auto;

    /// <summary>Spherical intrinsic mode — whether to use a local heat kernel parametrix
    /// or a global Schoenberg Gegenbauer kernel. Only active when geometry is Spherical
    /// and fidelity is Intrinsic.</summary>
    public SphericalIntrinsicMode SphericalMode { get; init; } = SphericalIntrinsicMode.Auto;

    /// <summary>Thinning on kernel couplings: an edge whose coupling is at or under this is
    /// dropped. Repair edges are exempt and keep their kernel coupling, and so does the strongest
    /// edge across each split dropping the others would open, so the floor never changes what is
    /// connected, under any kernel. <c>0</c> keeps every edge. The default is the historical 1e-10.</summary>
    public double CouplingFloor { get; init; } = 1e-10;

    /// <summary>How LMP ranks an edge among a node's edges, when LMP runs. <see cref="LmpRankRule.Strict"/>
    /// is the historical rule and writes an exact 0 on every node's weakest edge.</summary>
    public LmpRankRule LmpRank { get; init; } = LmpRankRule.Strict;

    /// <summary>A global factor on the finished couplings, applied last (after the floor and LMP), so it
    /// only rescales temperature. <see cref="GaugeKind.None"/> by default; the bandwidth estimator no
    /// longer implies it.</summary>
    public GaugeKind Gauge { get; init; } = GaugeKind.None;

    /// <summary>The edges the <see cref="Distance.BandwidthStrategy.MeanEdgeDistance"/> bandwidth
    /// averages. The other strategies read the directed k-th-neighbour sample, which repair never touches.</summary>
    public ScaleEdgeSet ScaleEdges { get; init; } = ScaleEdgeSet.BeforeRepair;

    /// <summary>Reads the bandwidth from each node's first r directed neighbours instead of all K, so a larger
    /// K adds edges without widening the kernel (r ≤ K, k-NN topology only). <c>null</c> = the K-th
    /// neighbour (MAD family) or every edge (mean-edge-distance). For mean-edge-distance the sample is the
    /// unique undirected pairs among the first r directed neighbours, before repair.</summary>
    public int? ScaleRank { get; init; }

    [JsonIgnore] public EdgeWeightKind Kind => EdgeWeightKind.Coupling;
}

/// <summary>Uniform magnetic field in a chosen coordinate plane. Flux density is radians per unit
/// projected area; zero gives ordinary heat. Time is in units of the normalized graph Laplacian.</summary>
public sealed record MagneticDiffusionConfig(double Time = 1, double FluxDensity = 0, int FirstAxis = 0, int SecondAxis = 1)
{
    /// <summary>Use measured transport angles from the named field supplied to Build. The field includes its full phase in radians.</summary>
    [JsonIgnore(Condition = JsonIgnoreCondition.WhenWritingNull)]
    public string? ObservedFieldId { get; init; }
}

/// <summary>Observed phase from the lower to the higher vertex index, in radians. Id identifies the field in the manifest.</summary>
public sealed record MagneticPhaseField(string Id, System.Func<int, int, double> Radians);

/// <summary>
/// Affinity (similarity in [0,1], distance-decreasing) for spectral / diffusion
/// consumers. Declared here as the third L3 sibling; <b>not yet wired</b> in
/// <see cref="GraphCompiler.Build"/> — it throws until a consumer earns it.
/// </summary>
public sealed record AffinityProjection : IEdgeProjection
{
    public required IKernelDescriptor Kernel { get; init; }
    [JsonIgnore] public EdgeWeightKind Kind => EdgeWeightKind.Affinity;
}
