using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using Clustering.Graphical.SPC.Profiling;
using System.IO;
using System.Text.Json;
using Archivory.Jso;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Scheduling;
using Graphs;

namespace UserRepl.Commands;

/// <summary>
/// Self-describing artifact written at the root of every CLI run
/// directory. Captures the dataset source, graph construction inputs,
/// sweep/algorithm parameters, and output layout so the
/// <see cref="ExtractCommand"/> (and future tooling) can reconstruct
/// the run end-to-end without re-passing flags.
/// </summary>
/// <remarks>
/// <para><b>Schema versioning.</b> <see cref="SchemaVersion"/> is bumped
/// when the on-disk layout changes in a way that older readers couldn't
/// understand. Readers should warn (not fail) on a newer schema and
/// degrade gracefully when possible.</para>
///
/// <para><b>What's NOT captured.</b> Per-task results
/// (<c>.spcx</c>/<c>.spce</c>) and the post-run CSVs live alongside the
/// manifest but are addressed by convention, not by manifest entries —
/// adding files to the run dir doesn't require manifest churn.</para>
/// </remarks>
public sealed record RunManifest(
    string                    SchemaVersion,
    DateTime                  CreatedUtc,
    string                    Algorithm,        // "spc-sw" | "cumulative-field" | "hdbscan"
    string                    CommandLine,
    DatasetSpec               Dataset,
    GraphSpec?                Graph,            // null for hdbscan
    SweepSpec?                Sweep,            // spc only
    HdbscanSpec?              Hdbscan,          // hdbscan only
    CumulativeFieldSpec?      CumulativeField,  // cumulative-field only
    OutputSpec                Output,
    RunIdentitySpec?          Identity = null)  // null in pre-Phase-C manifests
{
    public const string CurrentSchemaVersion = "1.1";
    public const string FileName = "manifest.json";

    public static string PathFor(string runDirectory) => Path.Combine(runDirectory, FileName);

    public void WriteTo(string runDirectory)
    {
        string path = PathFor(runDirectory);
        Directory.CreateDirectory(runDirectory);
        new JsonArtifactWriter(JsonOptions).WriteDocumentToFile(this, path);
    }

    public static RunManifest ReadFrom(string runDirectory)
    {
        string path = PathFor(runDirectory);
        if (!File.Exists(path))
            throw new FileNotFoundException($"No manifest at {path}.", path);
        string json = File.ReadAllText(path);
        var manifest = JsonSerializer.Deserialize<RunManifest>(json, JsonOptions)
            ?? throw new InvalidDataException($"Manifest at {path} deserialized to null.");
        return ImportLegacySweep(manifest, json);
    }

    // Read the method encoded by the historical Figure 7 switch without rewriting the source recording.
    private static RunManifest ImportLegacySweep(RunManifest manifest, string json)
    {
        if (manifest.SchemaVersion != "1.0" || manifest.Sweep is not { } sweep) return manifest;
        using var document = JsonDocument.Parse(json);
        var record = document.RootElement.GetProperty("sweep");
        if (record.TryGetProperty("bwd_graph_sha256", out var digest))
            sweep = sweep with { GraphSha256 = digest.GetString() };
        if (record.TryGetProperty("bwd_profile", out var flag) && flag.GetBoolean())
        {
            const string name = "spin_correlation_cut";
            int ranks = record.TryGetProperty("bwd_ranks", out var count) ? count.GetInt32() : 4;
            sweep = sweep with { AnalysisRequest = new SweepAnalysisConfig
            {
                Partitions = ImmutableDictionary<string, TemperatureCutSpec>.Empty.Add(name, new()
                {
                    Threshold = new(sweep.Theta),
                    Periphery = (sweep.PeripheralCapture ?? true) ? "link_to_strongest_neighbor" : "none"
                }),
                Analysis = new() { Series = ImmutableDictionary<string, string>.Empty.Add("magnetization_fluctuation", "chi_m * T / N"),
                    ClusterSizes = new(name, ranks) }
            } };
        }
        return manifest with { Sweep = sweep };
    }

    public static readonly JsonSerializerOptions JsonOptions =
        JsonArtifactConventions.Create(UserReplJsonContext.Default,
            indented: true, snakeCase: true, allowNamedFloatingPointLiterals: false);
}

/// <summary>Dataset provenance. Either synthetic-generator info or CSV path is set.</summary>
public sealed record DatasetSpec(
    string                              Source,                 // "synthetic" | "csv"
    string?                             GeneratorName,
    IReadOnlyDictionary<string, object?>? GeneratorParameters,
    int?                                Seed,                   // synthetic-only
    string?                             CsvPath,
    string?                             LabelColumn,
    bool?                               HasHeader,
    string?                             Delimiter);             // serialized as string for readability

/// <summary>Graph construction inputs sufficient to deterministically rebuild the CsrGraph.
/// The L3 <see cref="Projection"/> (Distance / Coupling / Affinity) is embedded directly and
/// carries its own kernel + LMP + bandwidth — no flattened kernel fields, no string
/// discriminator to keep in sync. Topology/filter/repair stay flat (enums/scalars, not
/// unions). Round-trips polymorphically via the <c>kind</c> discriminator on
/// <see cref="IEdgeProjection"/>.</summary>
public sealed record GraphSpec(
    string?          TopologyKind = null,
    string?          FilterKind = null,
    int              K = 0,
    double           Epsilon = 0.0,
    string?          DistanceMetric = null,
    bool             EnsureConnected = false,
    IEdgeProjection? Projection = null);

/// <summary>SPC sweep + cut configuration.</summary>
public sealed record SweepSpec(
    string                              Schedule,               // "FixedGrid" (adaptive scheduling parked)
    string?                             TemperaturesSpec,       // raw --temperatures string for FixedGrid
    int                                 Replicas,
    RunBudget                           SweepBudget,
    RunBudget                           EquilibriumBudget,
    int                                 Q,
    string                              Analyzer,
    string                              PartitionStrategy,
    double                              Theta,
    string?                             TemperaturesResolved = null,
    string?                             TemperatureBasis = null,
    bool?                               PeripheralCapture = null,
    string?                             GraphSha256 = null,
    SweepAnalysisConfig?                AnalysisRequest = null,
    AnalyzerSeries?                     AnalyzerInput = null,
    AccumulationSpec?                   Retention = null,
    int?                                BaseSeed = null,
    bool                                SurveyOnly = false,
    SurveyGridDefinition?               Grid = null);

/// <summary>Cumulative-field configuration: the ladder, its reconciliation, the
/// temperature grid, and the thermal-EOM resolution settings.</summary>
public sealed record CumulativeFieldSpec(
    string                              Field,                  // "Mean" | "Local"
    string                              Symmetrization,         // "Mutual" | "Inclusive" | "Mean"
    double                              Theta,
    string?                             TemperaturesSpec,       // raw --temperatures string ("auto" by default)
    int                                 MinClusterSize,
    string                              Periphery,              // "None" | "Ascend"
    double?                             CutTemperature,
    string?                             TemperaturesResolved = null,
    string?                             TemperatureBasis = null,    // explicit | own-ladder (the solver's units, never the SW gauge)
    double?                             CutLogTemperature = null);  // the edge slice as ln T (a grid of ln T reaches below the double range)

/// <summary>HDBSCAN configuration.</summary>
public sealed record HdbscanSpec(
    int                                 MinPts,
    int?                                MinClusterSize,
    bool                                AllowSingleCluster,
    string                              DistanceMetric);

/// <summary>Run-directory layout (where the artifacts live).</summary>
public sealed record OutputSpec(
    string                              RunDirectory,
    string?                             CheckpointDirectory,
    string?                             SweepArchive = null,
    CheckpointEncoding? CheckpointEncoding = null);

/// <summary>How the run's family folder name was chosen — requested-vs-resolved
/// provenance mirroring the <c>Archivory.RunIdentity</c> resolution.</summary>
public sealed record RunIdentitySpec(
    string                              Family,
    string                              Source,         // "explicit" | "auto:caller={stub}"
    string?                             Requested);
