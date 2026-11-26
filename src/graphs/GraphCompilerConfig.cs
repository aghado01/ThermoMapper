using Graphs.Coupling;
using Graphs.Distance;
using Graphs.Pipeline;

namespace Graphs;

// =========================================================================
// GraphCompilerConfig — the declarative DTO that drives GraphCompiler.Build
// =========================================================================
// One record per pipeline stage. The caller chooses the topology and
// explicitly opts into any connectivity repair. Build() evaluates the whole config
// holistically before executing, so order-of-method-calls and
// X-interrupts-Y questions go away (LMP renders global bandwidth dead,
// for example — the engine sees the whole board).
//
// This file declares the config types. Build() consumption lives in
// GraphCompiler.cs.
// =========================================================================

/// <summary>
/// Top-level configuration for <see cref="GraphCompiler.Build"/>.
/// Deeply immutable; a 1:1 snapshot ends up in the
/// <c>GraphConstructionManifest</c> for reproducibility.
/// </summary>
public sealed record GraphCompilerConfig
{
    /// <summary><b>Required.</b> No sensible engine default for the
    /// fundamental "what does local mean" choice.</summary>
    public required TopologyConfig Topology { get; init; }

    public FilterConfig             Filter      { get; init; } = new();
    public RepairConfig             Repair      { get; init; } = new();
    public RefinementConfig         Refinement  { get; init; } = new();

    /// <summary><b>Required.</b> L3 projection — declares the output weight
    /// kind the caller wants. <see cref="DistanceProjection"/> stops at the
    /// conditioned distance graph; <see cref="CouplingProjection"/> applies a
    /// kernel (SPC / Potts). The engine emits exactly what is requested and
    /// echoes <see cref="IEdgeProjection.Kind"/> onto
    /// <see cref="GraphBuildResult.WeightKind"/>.</summary>
    public required IEdgeProjection Projection { get; init; }

    public PathologyInterruptConfig Interrupts  { get; init; } = new();

    /// <summary>The thresholds the <c>Auto</c> strategies decide by, chosen here and recorded in the manifest.</summary>
    public AutoThresholds           Auto        { get; init; } = new();
}

/// <summary>
/// The statistics-to-decision thresholds behind every <c>Auto</c> and the collapse detectors.
/// The defaults are the values the compiler used before they were fields.
/// </summary>
public sealed record AutoThresholds
{
    /// <summary>In-degree skewness above which <see cref="FilterKind.Auto"/> picks MutualKnn.</summary>
    public double FilterSkewness { get; init; } = 3.0;

    /// <summary>Largest-component coverage below which <see cref="RepairKind.Auto"/> picks MstMin.</summary>
    public double RepairCoverage { get; init; } = 0.95;

    /// <summary>A coupling under this counts as collapsed in the delta-collapse detectors.</summary>
    public double NearZeroCoupling { get; init; } = 1e-8;

    /// <summary>Collapsed fraction of the kept edges above which auto-LMP applies LMP.</summary>
    public double LmpNearZeroRatio { get; init; } = 0.05;
}

// ── Stage 1: Topology ───────────────────────────────────────────────────

public sealed record TopologyConfig
{
    public required TopologyKind Kind { get; init; }

    /// <summary>Honored when <see cref="Kind"/> is
    /// <see cref="TopologyKind.Knn"/>. Defaults to 10 when omitted.</summary>
    public int? K { get; init; }

    /// <summary>Honored when <see cref="Kind"/> is
    /// <see cref="TopologyKind.EpsilonBall"/>. Required on that path.</summary>
    public double? Epsilon { get; init; }
}

public enum TopologyKind { Knn, EpsilonBall }

// ── Stage 2: Filter ─────────────────────────────────────────────────────

public sealed record FilterConfig
{
    public FilterKind Kind { get; init; } = FilterKind.Auto;

    /// <summary>Restrict Euclidean radius candidates to pairs joined by an angle-constrained path.</summary>
    [System.Text.Json.Serialization.JsonIgnore(Condition = System.Text.Json.Serialization.JsonIgnoreCondition.WhenWritingNull)]
    public AngleConstrainedPaths? AngleConstrainedPaths { get; init; }

    /// <summary>Honored when <see cref="Kind"/> resolves to
    /// <see cref="FilterKind.MutualKnn"/> (either explicit or
    /// auto-picked). Null falls back to
    /// <see cref="MutualBandwidthSource.DirectedKth"/>.</summary>
    public MutualBandwidthSource? MutualBandwidthSource { get; init; }
}

/// <summary>Annular proximity graph (García Trillos, He and Li, definitions 12–13).
/// The outer radius is Topology.Epsilon. Omitting landmarks tests the entire annulus.</summary>
public sealed record AngleConstrainedPaths(double InnerRadius, double MaxStepDistance, double MaxAngleDegrees,
    LandmarkProposals? Landmarks = null, bool CaptureBirthAngles = false);

/// <summary>Sample endpoints by a sparse Gaussian point-to-landmark walk and its column-normalized return.</summary>
public sealed record LandmarkProposals(int Count, int Nearest, int DrawsPerPoint, double Bandwidth, int Seed);

public enum FilterKind
{
    /// <summary>Diagnostic-driven: hubness skewness &gt; 3.0 →
    /// MutualKnn; else OrRule. The auto-pick decision is recorded in
    /// the DiagnosticsLog.</summary>
    Auto,
    /// <summary>OR-rule: edge (i,j) exists if either side nominated
    /// the other. Denser; hub-prone in high D.</summary>
    OrRule,
    /// <summary>AND-rule: edge (i,j) only if both nominated. Suppresses
    /// hubs and can leave disconnected components.</summary>
    MutualKnn,
}

// ── Stage 3: Repair ─────────────────────────────────────────────────────

public sealed record RepairConfig
{
    public RepairKind Kind { get; init; } = RepairKind.NoRepair;
}

public enum RepairKind
{
    /// <summary>Diagnostic-driven: largest-component coverage &lt; 0.95 →
    /// MstMin; else NoRepair.</summary>
    Auto,
    NoRepair,
    /// <summary>Minimal Borůvka bridges across disconnected components.</summary>
    MstMin,
    // MstAll deferred — no current use case.
}

// ── Stage 4: Refinement ─────────────────────────────────────────────────

public sealed record RefinementConfig
{
    public RefinementKind Kind { get; init; } = RefinementKind.Auto;

    /// <summary>
    /// Optional upper-bound on geodesic path distances used by the
    /// <see cref="RefinementKind.PathNeighbor"/> refiner. When specified,
    /// refinement stops exploring paths longer than this distance.
    /// </summary>
    public double? MaxDistance { get; init; }
}

public enum RefinementKind
{
    /// <summary>Use PathNeighbor, or preserve Euclidean chord lengths for annular paths
    /// unless a path-distance limit was explicitly supplied.</summary>
    Auto,
    /// <summary>Geodesic path-neighbor refinement over the Stage 3 topology.</summary>
    PathNeighbor,
    /// <summary>Preserve the original edge lengths.</summary>
    None,
}

// ── Stage 5: Projection (L3) ─────────────────────────────────────────────
// The former ScalingConfig + BandwidthConfig are gone. Coupling — kernel,
// LMP, and bandwidth-strategy override — now lives on CouplingProjection
// (see GraphProjection.cs); DistanceProjection stops at the L2 distance graph.

// ── Pathology interrupts ────────────────────────────────────────────────

/// <summary>
/// Fatal-threshold settings. Any non-null field activates a fail-fast
/// check at the relevant diagnostic gate inside <see cref="GraphCompiler.Build"/>.
/// Crossing the threshold raises
/// <see cref="GraphPathologyException"/>.
/// </summary>
/// <remarks>
/// Engine-default heuristics still emit <c>Warning</c>-level messages
/// into the <c>DiagnosticsLog</c> when something looks suspicious —
/// these interrupt thresholds escalate specific signals from warning
/// to fatal.
/// </remarks>
public sealed record PathologyInterruptConfig
{
    /// <summary>Maximum allowed in-degree skewness on the directed
    /// KNN graph (Stage 1 output). Cross → Fatal.</summary>
    public double? MaxHubnessSkewness { get; init; }

    /// <summary>Minimum allowed coverage of the largest connected
    /// component after Stage 3. Below → Fatal.</summary>
    public double? MinLargestCoverage { get; init; }

    /// <summary>Minimum median edge weight on the final CsrGraph
    /// (Stage 5 output). Below → bandwidth collapsed → Fatal.</summary>
    public double? MinMedianWeight { get; init; }

    /// <summary>Maximum median edge weight on the final CsrGraph
    /// (Stage 5 output). Above → bandwidth too tight (saturation)
    /// → Fatal.</summary>
    public double? MaxMedianWeight { get; init; }

    /// <summary>Maximum allowed fraction of edges whose coupling weight
    /// rounds to near-zero (&lt; 1e-8). Caught via Stage 5's speculative
    /// pre-pass before the final weight array is allocated. Above →
    /// "delta-collapse" pathology → Fatal. Recommended setting for
    /// MST-repaired graphs: 0.05 (5%).</summary>
    public double? MaxNearZeroEdgeRatio { get; init; }
}
