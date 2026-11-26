using System;
using System.Collections.Immutable;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Serialization;
using Archivory.Jso;
using Clustering.Graphical.Indexing;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Primitives;
using Graphs;
using Graphs.Primitives;
using Graphs.Spectral;

namespace UserRepl.Commands;

public sealed record CutOccurrence(string RunId, int Revision, string RevisionSha256, string GraphSha256,
    string Cut, TemperatureCutSpec Definition, double Temperature, ImmutableArray<string> Batches);
public sealed record MeasuredCluster(string Name, string Cut, double Temperature, int Label);
public sealed record VertexAlignment(VertexDomain Domain, ImmutableArray<int> SourceToDomain);
public sealed record SpcIndexRequest(MeasuredCluster? Select = null, string? ReferenceFrom = null,
    SpectralTreeConfig? BuildTree = null, string? TreeFrom = null, MeasuredCluster? TreeScope = null,
    EdgeWeightKind? WeightKind = null, VertexAlignment? Alignment = null, string? Cut = null, SpcLineageRequest? Lineage = null);
public sealed record SpcLineageRequest(SuccessorRule? Rule = null, MeasuredCluster? Anchor = null);
public sealed record LineageCluster(int Label, string MembershipId, int Size);
public sealed record LineageCut(CutOccurrence Occurrence, ImmutableArray<LineageCluster> Clusters);
public sealed record SpcThermalReport(string Cut, string AnchorName, SuccessorRule Rule, ImmutableArray<LineageCut> Levels,
    ImmutableArray<ThermalStep> Steps, ThermalTrace<CutOccurrence> Trace);
public sealed record ClusterHit(int Label, string MembershipId, int Size, int Intersection,
    double ReferenceFraction, double CandidateFraction, double Jaccard);
public sealed record CutMatches(CutOccurrence Occurrence, ImmutableArray<ClusterHit> Matches);
public sealed record ReferenceOrigin(CutOccurrence Occurrence, int Label);
public sealed record MeasuredTreeScope(string Name, string MembershipId, ReferenceOrigin Origin);
public sealed record SpcIndexReport(NamedMembership Reference, ReferenceOrigin Origin, SpectralTreeResult? Tree, VertexAddress? Address,
    MeasuredTreeScope? TreeScope, ImmutableArray<CutMatches> Cuts,
    [property: JsonIgnore(Condition = JsonIgnoreCondition.WhenWritingNull)] SpcThermalReport? Lineage = null);

/// <summary>Read measured cuts once per revision. Thermal ordering belongs to this adapter.</summary>
public static class SavedMembershipIndex
{
    private static VertexDomain Domain(SweepArchive archive) => archive.ObservationDomain;

    public static MembershipIndex<CutOccurrence> Read(SweepArchive archive, VertexAlignment? alignment = null)
    {
        var domain = alignment?.Domain ?? Domain(archive);
        if (domain.Count != archive.Manifest.SiteCount) throw new ArgumentException("Vertex domain size differs from archive.");
        string revision = archive.RevisionSha256;
        var observations = archive.ReadPartitions().Select(cut =>
        {
            var source = new CutOccurrence(archive.Manifest.Run.RunId, archive.Revision, revision,
                cut.GraphSha256, cut.Name, cut.Definition, cut.Temperature, cut.Inputs);
            int[] labels = alignment == null ? cut.Labels! : domain.Align(cut.Labels!, alignment.SourceToDomain);
            return new PartitionObservation<CutOccurrence>(source, Assignment.FromLabels(labels));
        });
        return new(domain, observations);
    }

    public static SpcIndexReport Query(SweepArchive archive, SpcIndexRequest request)
    {
        if ((request.Select == null) == (request.ReferenceFrom == null))
            throw new ArgumentException("Select a measured cluster or supply reference_from.");
        if ((request.BuildTree != null && request.TreeFrom != null) ||
            (request.BuildTree == null && (request.TreeScope != null || request.WeightKind != null)))
            throw new ArgumentException("Choose one tree source. Scope and weight declarations apply to construction.");
        var index = Read(archive, request.Alignment);

        MembershipOccurrence<CutOccurrence> Resolve(MeasuredCluster selection) =>
            index.Occurrences.SingleOrDefault(o => o.Source.Cut == selection.Cut &&
                o.Source.Temperature == selection.Temperature && o.Label == selection.Label) ??
            throw new ArgumentException($"No measured cluster '{selection.Cut}' at T={selection.Temperature:R} with label {selection.Label}.");

        NamedMembership reference;
        ReferenceOrigin origin;
        if (request.Select is { } selected)
        {
            var hit = Resolve(selected);
            reference = new(selected.Name, hit.Membership);
            origin = new(hit.Source, hit.Label);
        }
        else
        {
            using var saved = SpcIndexCommand.OpenReport(request.ReferenceFrom!);
            reference = SpcIndexCommand.ReadReportPart<NamedMembership>(saved, "reference");
            origin = SpcIndexCommand.ReadReportPart<ReferenceOrigin>(saved, "origin");
        }
        SpectralTreeResult? tree = null;
        MeasuredTreeScope? treeScope = null;
        if (request.BuildTree is { } config)
        {
            var recorded = archive.Manifest.Run.WeightKind;
            if (recorded.HasValue && request.WeightKind.HasValue && recorded != request.WeightKind)
                throw new ArgumentException("The weight declaration disagrees with the archive.");
            if ((recorded ?? request.WeightKind) is not (EdgeWeightKind.Coupling or EdgeWeightKind.Affinity or EdgeWeightKind.Unweighted))
                throw new ArgumentException("A reference tree requires similarity weights. Declare weight_kind for an older archive.");
            var parent = request.TreeScope == null ? null : Resolve(request.TreeScope);
            var mask = parent?.Membership.Vertices.ToHashSet();
            if (parent != null)
            {
                ArgumentException.ThrowIfNullOrWhiteSpace(request.TreeScope!.Name);
                treeScope = new(request.TreeScope.Name, parent.Membership.Id, new(parent.Source, parent.Label));
            }
            var localDomain = Domain(archive);
            var localScope = mask == null ? null : Enumerable.Range(0, localDomain.Count)
                .Where(i => mask.Contains(request.Alignment?.SourceToDomain[i] ?? i)).ToArray();
            tree = SpectralPartitionTree.Build(config, archive.ReadGraph(), localDomain, localScope);
            if (tree.GraphSha256 != archive.Manifest.Graph.Sha256) throw new InvalidDataException("Reference graph fingerprint mismatch.");
            if (request.Alignment is { } map)
                tree = tree with { Tree = new(index.Domain, [.. tree.Tree.LeafOrder.Select(i => map.SourceToDomain[i])], tree.Tree.LeftSizes) };
        }
        else if (request.TreeFrom != null)
        {
            using var saved = SpcIndexCommand.OpenReport(request.TreeFrom);
            tree = SpcIndexCommand.ReadReportPart<SpectralTreeResult>(saved, "tree");
            if (saved.RootElement.GetProperty("tree_scope").ValueKind != JsonValueKind.Null)
                treeScope = SpcIndexCommand.ReadReportPart<MeasuredTreeScope>(saved, "tree_scope");
        }
        var address = tree == null ? null : reference.Membership.Address(tree.Tree);

        if (request.Cut != null && !archive.Plan!.Cuts.ContainsKey(request.Cut))
            throw new ArgumentException($"Unknown query cut '{request.Cut}'.");
        var matches = index.Overlaps(reference.Membership).ToLookup(m => m.Occurrence.Source);
        var cuts = index.Partitions.Select(p => p.Source)
            .Where(s => request.Cut == null || s.Cut == request.Cut)
            .OrderBy(s => s.Temperature).ThenBy(s => s.Cut, StringComparer.Ordinal)
            .Select(s => new CutMatches(s, [.. matches[s].OrderByDescending(m => m.Jaccard)
                .ThenBy(m => m.Occurrence.Membership.Id, StringComparer.Ordinal)
                .Select(m => new ClusterHit(m.Occurrence.Label, m.Occurrence.Membership.Id, m.CandidateSize,
                    m.Intersection, m.ReferenceFraction, m.CandidateFraction, m.Jaccard))]));
        SpcThermalReport? lineage = null;
        if (request.Lineage is { } tracking)
        {
            string cut = request.Cut ?? tracking.Anchor?.Cut ?? origin.Occurrence.Cut;
            var family = ThermalFamily(index, cut, tracking.Rule);
            double temperature = tracking.Anchor?.Temperature ?? origin.Occurrence.Temperature;
            var level = family.Levels.SingleOrDefault(l => l.Temperature == temperature) ??
                throw new ArgumentException("The anchor temperature must be measured in the target family.");
            int label;
            if (tracking.Anchor is { } anchor)
            {
                if (anchor.Cut != cut) throw new ArgumentException("The lineage anchor must belong to the selected cut.");
                ArgumentException.ThrowIfNullOrWhiteSpace(anchor.Name);
                label = Resolve(anchor).Label;
            }
            else label = level.Partition.Clusters.SingleOrDefault(c => c.Membership.Id == reference.Membership.Id &&
                c.Membership.Vertices.AsSpan().SequenceEqual(reference.Membership.Vertices.AsSpan()))?.Label ??
                throw new ArgumentException("The frozen reference does not recur at its origin temperature here. Supply a measured lineage anchor.");
            lineage = new(cut, tracking.Anchor?.Name ?? reference.Name, family.Rule, [.. family.Levels.Select(l => new LineageCut(l.Partition.Source,
                [.. l.Partition.Clusters.Select(c => new LineageCluster(c.Label, c.Membership.Id, c.Membership.Vertices.Length))]))],
                family.Steps, family.Trace(temperature, label));
        }
        return new(reference, origin, tree, address, treeScope, [.. cuts], lineage);
    }

    public static ThermalLineage<CutOccurrence> ThermalFamily(MembershipIndex<CutOccurrence> index, string cut,
        SuccessorRule? rule = null)
    {
        var levels = index.Partitions.Where(p => p.Source.Cut == cut).ToArray();
        if (levels.Length == 0) throw new ArgumentException($"No measured partitions for cut '{cut}'.");
        var first = levels[0].Source;
        if (levels.Any(p => p.Source.RunId != first.RunId || p.Source.RevisionSha256 != first.RevisionSha256 ||
            p.Source.GraphSha256 != first.GraphSha256 || p.Source.Definition != first.Definition))
            throw new ArgumentException("A thermal family requires one run, revision, graph and cut definition.");
        return new(levels.Select(p => new ThermalLevel<CutOccurrence>(p.Source.Temperature, p)), rule);
    }
}

internal static class SpcIndexCommand
{
    private static readonly JsonSerializerOptions Options = new()
    {
        PropertyNamingPolicy = JsonNamingPolicy.SnakeCaseLower,
        UnmappedMemberHandling = JsonUnmappedMemberHandling.Disallow,
        Converters = { new JsonStringEnumConverter(JsonNamingPolicy.SnakeCaseLower, allowIntegerValues: false) }
    };

    internal static JsonDocument OpenReport(string path)
    {
        using var file = File.OpenRead(path);
        return JsonDocument.Parse(file);
    }

    internal static T ReadReportPart<T>(JsonDocument report, string field) =>
        report.RootElement.GetProperty(field).Deserialize<T>(Options) ??
        throw new InvalidDataException($"No {field} in the index report.");

    public static int Run(string[] args)
    {
        try
        {
            if (args.Contains("--help") || args.Contains("-h"))
            {
                Console.WriteLine("""
                    spc-index --run-dir <archive or run> --request <json> [--revision N] [--output new.json]
                    spc-index --run-dir <archive or run> --replay <draw-membership.json> [--revision N]
                              [--temperature T] [--replica R] [--output new.jsonl]
                    Use --recorded-membership to export counts already accumulated by the sampler.
                    Replay accepts the same draw_membership object as SPC preset retention. Each entry in references
                    is the reference object in a saved index report. The final site-count column is unmatched.
                    Request example: {"select":{"name":"daughter","cut":"cores","temperature":0.05,"label":2},
                                      "build_tree":{"cut":"fiedler_median"},"weight_kind":"coupling"}
                    Use an exact measured temperature. Use reference_from or tree_from to reopen a previous report.
                    tree_scope selects a measured parent. Cut rules: fiedler_median, fiedler_minimum_conductance, row_order_median.
                    alignment declares a canonical domain and a source_to_domain permutation for reordered archives.
                    lineage optionally tracks the selected cluster cold to hot and includes every adjacent transfer.
                    Example: "lineage":{"rule":{"min_cluster_size":3,"split_share":0.1}}
                    """);
                return 0;
            }
            string? directory = null, requestFile = null, replayFile = null, output = null;
            bool recorded = false;
            int? revision = null, replica = null;
            double? temperature = null;
            for (int i = 0; i < args.Length; i++)
            {
                if (args[i] == "--recorded-membership") { recorded = true; continue; }
                if (i + 1 == args.Length) throw new ArgumentException($"Missing value for {args[i]}.");
                string option = args[i], value = args[++i];
                switch (option)
                {
                    case "--run-dir": directory = value; break;
                    case "--request": requestFile = value; break;
                    case "--replay": replayFile = value; break;
                    case "--temperature": temperature = double.Parse(value, System.Globalization.CultureInfo.InvariantCulture); break;
                    case "--replica": replica = GraphRun.ParseInt(value); break;
                    case "--revision": revision = GraphRun.ParseInt(value); break;
                    case "--output": output = value; break;
                    default: throw new ArgumentException($"Unknown spc-index option {option}.");
                }
            }
            int modes = (requestFile != null ? 1 : 0) + (replayFile != null ? 1 : 0) + (recorded ? 1 : 0);
            if (directory == null || modes != 1)
                throw new ArgumentException("Supply --run-dir and one of --request, --replay or --recorded-membership.");
            if (requestFile != null && (temperature.HasValue || replica.HasValue))
                throw new ArgumentException("--temperature and --replica select replay measurements.");
            var archive = File.Exists(Path.Combine(directory, "archive.json")) ? SweepArchive.Open(directory, revision)
                : SavedSweep.OpenArchive(directory, RunManifest.ReadFrom(directory), revision);
            if (recorded || replayFile != null)
            {
                var rows = recorded ? archive.ReadMembership(temperature, replica) :
                    archive.ReplayMembership(JsonSerializer.Deserialize<DrawMembershipSpec>(File.ReadAllText(replayFile!), Options)
                        ?? throw new JsonException("Expected a draw membership specification."), temperature, replica);
                if (output == null)
                    foreach (var row in rows) Console.WriteLine(JsonSerializer.Serialize(row, Options));
                else new JsonArtifactWriter(Options).WriteRecords(rows, output, overwrite: false);
                return 0;
            }
            var request = JsonSerializer.Deserialize<SpcIndexRequest>(File.ReadAllText(requestFile!), Options)
                ?? throw new JsonException("Expected an index request.");
            var report = SavedMembershipIndex.Query(archive, request);
            if (output == null) Console.WriteLine(JsonSerializer.Serialize(report, Options));
            else new JsonArtifactWriter(Options).WriteDocumentToFile(report, output, overwrite: false);
            return 0;
        }
        catch (Exception ex) { Console.Error.WriteLine(ex.Message); return 1; }
    }
}
