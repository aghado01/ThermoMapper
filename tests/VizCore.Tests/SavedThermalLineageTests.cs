using System;
using System.Globalization;
using System.IO;
using System.Linq;
using Clustering.Graphical.Indexing;
using Clustering.Graphical.SPC.Export;
using Clustering.Primitives;
using Graphs.Primitives;
using UserRepl.Commands;
using Xunit;
using Xunit.Abstractions;

namespace VizCore.Tests;

public sealed class SavedThermalLineageTests(ITestOutputHelper output)
{
    private const string Iris = "SPC_IRIS_ARCHIVE_DIRECTORY", Landsat = "SPC_LANDSAT_FK_DIRECTORY";
    private sealed class ReplayFactAttribute : FactAttribute
    {
        public ReplayFactAttribute(string variable)
        {
            if (string.IsNullOrEmpty(Environment.GetEnvironmentVariable(variable)))
                Skip = $"Set {variable} to the saved measurement directory.";
        }
    }

    [ReplayFact(Iris)]
    [Trait("Tier", "Qualification")]
    public void IrisParentSplitsAndNamedDaughterSurvivesAChangeInRank()
    {
        var archive = SweepArchive.Open(Environment.GetEnvironmentVariable(Iris)!);
        var index = SavedMembershipIndex.Read(archive);
        const string cut = "spin_correlation_cut";
        var family = SavedMembershipIndex.ThermalFamily(index, cut);
        var parentLevel = family.Levels.MinBy(l => Math.Abs(l.Temperature - .04712))!;
        var childLevel = family.Levels.MinBy(l => Math.Abs(l.Temperature - .04992))!;
        var parent = parentLevel.Partition.Clusters.Single(c => c.Membership.Vertices.Length == 83);
        var daughter = childLevel.Partition.Clusters.Single(c => c.Membership.Vertices.Length == 42);
        var step = family.Steps.Single(s => s.Cold == parentLevel.Temperature);
        Assert.Equal(childLevel.Temperature, step.Hot);
        Assert.Equal(new[] { 42, 25, 16 }, step.Transfers.Where(c => c.From == parent.Label).Select(c => c.Count).OrderDescending());
        Assert.Equal(SuccessorKind.Split, step.Decisions.Single(d => d.From == parent.Label).Kind);
        var report = SavedMembershipIndex.Query(archive, new(Select: new("daughter A", cut, childLevel.Temperature, daughter.Label),
            Cut: cut, Lineage: new()));
        var trace = report.Lineage!.Trace;
        Assert.Equal(451, report.Lineage.Levels.Length);
        var exact = trace.Observations.Where(o => o.Occurrence.Membership.Id == daughter.Membership.Id).ToArray();
        Assert.Equal(4, exact.Length);
        int Rank(BranchObservation<CutOccurrence> observed) => 1 + family.Levels.Single(l => l.Temperature == observed.Temperature)
            .Partition.Clusters.Count(c => c.Membership.Vertices.Length > 42);
        Assert.Equal(new[] { 2, 2, 2, 1 }, exact.Select(Rank));
        var eroded = report.Cuts.MinBy(c => Math.Abs(c.Occurrence.Temperature - .07063))!;
        Assert.Equal((39, 39), (eroded.Matches[0].Size, eroded.Matches[0].Intersection));
        var followed = trace.Observations.Single(o => o.Temperature == eroded.Occurrence.Temperature);
        Assert.Equal(eroded.Matches[0].MembershipId, followed.Occurrence.Membership.Id);
        Assert.Equal(42, report.Reference.Membership.Vertices.Length);
        output.WriteLine($"Iris daughter: {trace.Observations.Length} measured levels, log span {trace.LogTemperatureSpan:R}; last T={trace.Observations[^1].Temperature:R}, stop={trace.Stop?.Kind}.");
    }

    private sealed record Source(int Seed, double Threshold, double Temperature);
    private static MembershipIndex<Source> ReadLandsat(string directory, int seed, params double[] thresholds)
    {
        var edges = File.ReadLines(Path.Combine(directory, "k05-edges.tsv")).Select(line => line.Split('\t'))
            .Select(c => (A: int.Parse(c[0], CultureInfo.InvariantCulture), B: int.Parse(c[1], CultureInfo.InvariantCulture))).ToArray();
        var domain = new VertexDomain("Landsat", "saved row order", 6435);
        var columns = ClosureGapProbeHarness.KeptColumns(Path.Combine(directory, $"k05-{seed}.bin"), edges.Length);
        return new(domain, thresholds.SelectMany(threshold => columns.Select(level =>
        {
            var components = new UnionFind(domain.Count);
            double fkThreshold = (20 * threshold - 1) / 19;
            for (int i = 0; i < edges.Length; i++)
                if (level.Column[i] > fkThreshold) components.Union(edges[i].A, edges[i].B);
            var labels = Enumerable.Range(0, domain.Count).Select(components.Find).ToArray();
            return new PartitionObservation<Source>(new(seed, threshold, level.Temperature), Assignment.FromLabels(labels));
        })));
    }

    [ReplayFact(Landsat)]
    [Trait("Tier", "Qualification")]
    public void LandsatRetrievesBothDaughtersAndComparesTwoRoutesOnTheSameDraws()
    {
        string directory = Environment.GetEnvironmentVariable(Landsat)!;
        var reference = ReadLandsat(directory, 20261102, .5, .55);
        ThermalLineage<Source> Family(MembershipIndex<Source> index, double threshold) => new(index.Partitions
            .Where(p => p.Source.Threshold == threshold).Select(p => new ThermalLevel<Source>(p.Source.Temperature, p)));
        var first = Family(reference, .5);
        Assert.Equal(65, first.Levels.Length);
        ThermalLevel<Source> At(double t) => first.Levels.MinBy(l => Math.Abs(l.Temperature - t))!;
        var cottonLevel = At(.02471);
        var redLevel = At(.07912);
        var warmer = At(.08473);
        var beforeSplit = At(.09073);
        var daughters = At(.09716);
        static ClusterMembership OfSize(ThermalLevel<Source> level, int size) =>
            level.Partition.Clusters.Single(c => c.Membership.Vertices.Length == size).Membership;
        var cotton = OfSize(cottonLevel, 389);
        var red = OfSize(redLevel, 916);
        var a = OfSize(daughters, 387);
        var b = OfSize(daughters, 273);
        static MembershipMatch<Source> Best(MembershipIndex<Source> index, ClusterMembership members, double temperature) =>
            index.Overlaps(members).Where(m => m.Occurrence.Source.Threshold == .5 && m.Occurrence.Source.Temperature == temperature)
                .MaxBy(m => m.Jaccard)!;

        foreach (int seed in new[] { 20261102, 20261103, 20261104 })
        {
            var index = seed == 20261102 ? reference : ReadLandsat(directory, seed, .5);
            var family = seed == 20261102 ? first : Family(index, .5);
            Assert.Equal(1, Best(index, cotton, cottonLevel.Temperature).Jaccard);
            var same = Best(index, red, redLevel.Temperature);
            var shifted = Best(index, red, warmer.Temperature);
            if (seed != 20261102)
            {
                Assert.InRange(same.Jaccard, .259, .271);
                Assert.InRange(shifted.Jaccard, .873, .885);
            }
            var aa = Best(index, a, daughters.Temperature);
            var bb = Best(index, b, daughters.Temperature);
            Assert.NotEqual(aa.Occurrence.Label, bb.Occurrence.Label);
            Assert.True(aa.Jaccard > .97 && bb.Jaccard > .97);
            var anchor = seed == 20261102 ? same.Occurrence : shifted.Occurrence;
            var trace = family.Trace(anchor.Source.Temperature, anchor.Label);
            var last = trace.Observations[^1];
            var stop = family.Steps.Single(s => s.Cold == last.Temperature);
            output.WriteLine($"Seed {seed}, red J={same.Jaccard:F4} and {shifted.Jaccard:F4} one warmer, daughters {aa.Jaccard:F4}/{bb.Jaccard:F4}; trace ends {trace.Stop?.Kind} in ({stop.Cold:R}, {stop.Hot:R}].");
            Assert.Equal(SuccessorKind.Split, trace.Stop!.Kind);
            // Check the local rule directly from the measured vertex sets at its stopping interval.
            var hot = family.Levels.Single(l => l.Temperature == stop.Hot);
            int secondCount = hot.Partition.Clusters.Where(c => c.Membership.Vertices.Length >= family.Rule.MinClusterSize)
                .Select(c => c.Membership.Vertices.Intersect(last.Occurrence.Membership.Vertices).Count())
                .OrderDescending().Skip(1).First();
            Assert.True(secondCount >= family.Rule.SplitShare * last.Occurrence.Membership.Vertices.Length);
            if (seed == 20261102) Assert.Equal(beforeSplit.Temperature, stop.Hot);

            // Reproduce the independent Landsat frozen-core protocol at every warmer measurement.
            var firstPair = index.Overlaps(anchor.Membership)
                .Where(m => m.Occurrence.Source.Threshold == .5 && m.Occurrence.Source.Temperature > anchor.Source.Temperature &&
                    m.ReferenceFraction >= .20 && m.CandidateFraction >= .80)
                .GroupBy(m => m.Occurrence.Source.Temperature).OrderBy(g => g.Key)
                .Select(g => (Temperature: g.Key, Pair: g.OrderByDescending(m => m.Intersection).Take(2).ToArray()))
                .First(g => g.Pair.Length == 2 && g.Pair.Sum(m => m.Intersection) >= .70 * anchor.Membership.Vertices.Length);
            Assert.Equal(daughters.Temperature, firstPair.Temperature);
            Assert.Equal(new[] { aa.Occurrence.Label, bb.Occurrence.Label }.Order(), firstPair.Pair.Select(m => m.Occurrence.Label).Order());
        }

        var start = Best(reference, red, beforeSplit.Temperature).Occurrence;
        var stricter = Family(reference, .55);
        var square = ThermalSquare.Compare(first, stricter, beforeSplit.Temperature, daughters.Temperature, start.Label);
        Assert.Equal(SuccessorKind.Split, Assert.Single(square.WarmThenCross).ThermalDecision!.Kind);
        var path = Assert.Single(square.CrossThenWarm);
        Assert.Equal(SuccessorKind.Continue, path.ThermalDecision!.Kind);
        var end = stricter.Levels.Single(l => l.Temperature == daughters.Temperature).Partition.Clusters.Single(c => c.Label == path.EndLabel);
        Assert.Equal(start.Membership.Vertices.Intersect(end.Membership.Vertices).Count(), path.StartToEndOverlap!.Count);
        output.WriteLine($"Threshold .50 -> .55 then warm: cross J={path.CrossControlOverlap!.Jaccard:R}; thermal={path.ThermalDecision.Kind}; end label={path.EndLabel}; direct J={path.StartToEndOverlap.Jaccard:R}.");
    }
}
