using System;
using System.Collections.Immutable;
using System.Linq;
using Clustering.Graphical.Indexing;
using Clustering.Graphical.SPC.Partitions.Strategies;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Primitives;
using Graphs;
using Graphs.Coupling;
using Graphs.Models.Potts.Observables;
using Graphs.Primitives;
using Synthetic;

namespace VizApi;

internal sealed record EyeClusterResult(int[] Labels, ImmutableArray<ClusterCorrespondence> Groups,
    double Temperature, int Q, int K, int BurnIn, int Draws, int Seed, EyeSusceptibility? Measurement, EyeCompiledGraph? Graph);

internal sealed record EyeCompiledGraph(string Metric, int? K, double? Radius, int Edges, int CoupledComponents,
    string Filter, string Repair, int RepairEdges,
    string Kernel, double? Bandwidth, MixtureBandwidth? MixtureBandwidth, bool Lmp, double GaugeFactor,
    AnnularEdgeCounts? AnnularPaths, long[]? BirthCountsBelow15DegreeSteps, MagneticDiffusionConfig? MagneticDiffusion);

internal sealed record EyeSusceptibility(double Magnetic, double ScaledMagnetic, double Fk);
internal sealed record EyeSpcSettings(int Q = 20, int K = 10, int BurnIn = 200, int Draws = 1000)
{
    internal void Validate()
    {
        if (Q is < 2 or > 256 || K is < 1 or > 64 || BurnIn is < 0 or > 50000 || Draws is < 1 or > 50000)
            throw new ArgumentException("Check the Potts state count, neighbor count and SW sampling budget.");
    }
}

// The graph and reference memberships belong to the cloud; only the SW frame depends on T.
internal sealed class EyeClusterModel
{
    internal const double DefaultTemperature = .045;
    private readonly int seed, k;
    private readonly EyeSpcSettings settings;
    private readonly CsrGraph graph;
    private readonly EyeCompiledGraph? compiled;
    private readonly VertexDomain domain;
    private readonly ReferencePartition reference;

    public EyeClusterModel(SyntheticDataset data, int seed, EyeSpcSettings settings, EyeGraphSettings construction)
    {
        settings.Validate();
        this.settings = settings;
        this.seed = seed;
        var points = data.Features;
        k = Math.Min(settings.K, points.Length - 1);
        var config = construction.Compiler(k);
        var metric = construction.Bind(points);
        if (k > 0)
        {
            var build = GraphCompiler.Build(config, points.Length, metric);
            graph = build.Graph;
            var resolved = build.Resolved!;
            var coupling = resolved.Coupling!;
            compiled = new(metric.Properties?.Name ?? "Euclidean", config.Topology.K, config.Topology.Epsilon,
                graph.Targets.Length / 2, coupling.CoupledComponents, resolved.Filter.ToString(),
                resolved.Repair.ToString(), resolved.RepairEdges, coupling.Kernel, coupling.Bandwidth,
                build.MixtureBandwidth, coupling.Lmp, coupling.GaugeFactor, resolved.AnnularPaths,
                build.AnnularBirths is { } births ? BirthCounts(births) : null, coupling.MagneticDiffusion);
        }
        var rows = new VertexDomain("EyeTorusToy", "generator-order", points.Length);
        string coordinates = rows.Fingerprint("xyz", writer =>
        {
            foreach (var point in points) foreach (double value in point) writer.Write(value);
        });
        domain = new VertexDomain(coordinates, rows.NodeOrderId, rows.Count);
        var names = EyeTorusScene.ComponentNames(data);
        reference = new ReferencePartition([.. data.Labels.Select((label, i) => (label, i))
            .GroupBy(x => x.label).OrderBy(g => g.Key).Select(g => new NamedMembership(
                names[g.Key], new(domain, [.. g.Select(x => x.i)])))]);
    }

    private static long[] BirthCounts(AnnularBirthEdge[] births)
    {
        var bins = new long[6];
        foreach (var edge in births) bins[Math.Min(5, (int)(edge.Degrees / 15))]++;
        for (int i = 1; i < bins.Length; i++) bins[i] += bins[i - 1];
        return bins;
    }

    public EyeClusterResult At(double temperature)
    {
        var (q, _, burnIn, draws) = settings;
        Assignment assignment;
        EyeSusceptibility? measurement = null;
        if (k == 0) assignment = Assignment.FromLabels([0]);
        else
        {
            var frame = SwRunner.Run(new() { Graph = graph, Temperature = temperature, Q = q, Seed = seed, Budget = new(burnIn, draws),
                Accumulation = new() { Affinities = true, CoMembership = true } }).Accumulator;
            var m = Magnetization.Reduce(frame.RunningSumMag, frame.RunningSumMagSq, frame.DrawCount);
            measurement = new(MagnetizationSusceptibility.Reduce(m.Mean, m.SecondMoment, domain.Count, temperature),
                m.Variance, Susceptibility.Reduce(frame.RunningSumSqClusterSizes, frame.DrawCount, domain.Count));
            assignment = new ThresholdCoMembership { Theta = .5, PeripheralCapture = true }.Apply(graph,
                SwCurrencies.ToAffinities(frame), alignments: null, coMembership: SwCurrencies.ToCoMembership(frame));
        }
        var index = new MembershipIndex<string>(domain, [new("SPC", assignment)]);
        return new(assignment.Labels, PartitionCorrespondence.Match(index.Partitions[0], reference),
            temperature, q, k, k == 0 ? 0 : burnIn, k == 0 ? 0 : draws, seed, measurement, compiled);
    }
}
