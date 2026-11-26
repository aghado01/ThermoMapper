using System;
using System.Collections.Immutable;
using System.Linq;
using Clustering.Graphical.Indexing;
using Clustering.Graphical.SPC.Partitions.Strategies;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Primitives;
using Graphs;
using Graphs.Coupling;
using Graphs.Distance;
using Graphs.Primitives;
using Synthetic;

namespace VizApi;

internal sealed record EyeClusterResult(int[] Labels, ImmutableArray<ClusterCorrespondence> Groups,
    double Temperature, int Q, int K, int BurnIn, int Draws, int Seed);

// The graph and reference memberships belong to the cloud; only the SW frame depends on T.
internal sealed class EyeClusterModel
{
    internal const double DefaultTemperature = .045;
    private readonly int seed, k;
    private readonly CsrGraph graph;
    private readonly VertexDomain domain;
    private readonly ReferencePartition reference;

    public EyeClusterModel(SyntheticDataset data, int seed)
    {
        this.seed = seed;
        var points = data.Features;
        k = Math.Min(10, points.Length - 1);
        if (k > 0)
        {
            var config = new GraphCompilerConfig
            {
                Topology = new() { Kind = TopologyKind.Knn, K = k },
                Filter = new() { Kind = FilterKind.MutualKnn }, Repair = new() { Kind = RepairKind.NoRepair },
                Projection = new CouplingProjection { Kernel = new Gaussian(0), BandwidthOverride = BandwidthStrategy.MeanEdgeDistance,
                    Gauge = GaugeKind.InverseMeanDegree, LmpRescale = false }
            };
            graph = GraphCompiler.Build(config, points.Length, GraphMetric.FromFeatures(points)).Graph;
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

    public EyeClusterResult At(double temperature)
    {
        const int q = 20, burnIn = 200, draws = 1000;
        Assignment assignment;
        if (k == 0) assignment = Assignment.FromLabels([0]);
        else
        {
            var frame = SwRunner.Run(new() { Graph = graph, Temperature = temperature, Q = q, Seed = seed, Budget = new(burnIn, draws),
                Accumulation = new() { Affinities = true, CoMembership = true } }).Accumulator;
            assignment = new ThresholdCoMembership { Theta = .5, PeripheralCapture = true }.Apply(graph,
                SwCurrencies.ToAffinities(frame), alignments: null, coMembership: SwCurrencies.ToCoMembership(frame));
        }
        var index = new MembershipIndex<string>(domain, [new("SPC", assignment)]);
        return new(assignment.Labels, PartitionCorrespondence.Match(index.Partitions[0], reference),
            temperature, q, k, k == 0 ? 0 : burnIn, k == 0 ? 0 : draws, seed);
    }
}
