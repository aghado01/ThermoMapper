using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Linq;
using Clustering.Primitives;

namespace Clustering.Graphical.Indexing;

public sealed record SquarePath(SuccessorDecision? ThermalDecision, MemberTransfer? ThermalOverlap,
    MemberTransfer? CrossControlOverlap, int? EndLabel, MemberTransfer? StartToEndOverlap);
public sealed record ThermalSquareResult<T>(T FirstCold, T FirstHot, T SecondCold, T SecondHot, int StartLabel,
    ImmutableArray<SquarePath> WarmThenCross, ImmutableArray<SquarePath> CrossThenWarm);

/// <summary>Compare the two routes through four measured cells. Across controls, keep every best positive Jaccard match.</summary>
public static class ThermalSquare
{
    public static ThermalSquareResult<T> Compare<T>(ThermalLineage<T> first, ThermalLineage<T> second,
        double cold, double hot, int startLabel)
    {
        int i = first.LevelIndex(cold), j = second.LevelIndex(cold);
        if (i >= first.Steps.Length || j >= second.Steps.Length ||
            first.Steps[i].Hot != hot || second.Steps[j].Hot != hot)
            throw new ArgumentException("Both controls must have the same two adjacent measured temperatures.");
        var a = first.Levels[i].Partition;
        var b = first.Levels[i + 1].Partition;
        var c = second.Levels[j].Partition;
        var d = second.Levels[j + 1].Partition;
        var diagonal = a.TransfersTo(d).Cells.Where(x => x.From == startLabel).ToDictionary(x => x.To);
        var firstThermal = first.Steps[i];
        var secondThermal = second.Steps[j];
        var firstDecision = firstThermal.Decisions.SingleOrDefault(x => x.From == startLabel) ??
            throw new ArgumentException("The starting label must identify an assigned cluster in the first cold cell.");
        var warmThenCross = ImmutableArray.CreateBuilder<SquarePath>();
        if (firstDecision.Successor is int warmLabel)
        {
            var thermal = firstThermal.Transfers.Single(x => x.From == startLabel && x.To == warmLabel);
            foreach (var cross in Best(b.TransfersTo(d), warmLabel))
                warmThenCross.Add(new(firstDecision, thermal, cross, cross.To, diagonal.GetValueOrDefault(cross.To)));
            if (warmThenCross.Count == 0) warmThenCross.Add(new(firstDecision, thermal, null, null, null));
        }
        else warmThenCross.Add(new(firstDecision, null, null, null, null));

        var crossThenWarm = ImmutableArray.CreateBuilder<SquarePath>();
        foreach (var cross in Best(a.TransfersTo(c), startLabel))
        {
            var decision = secondThermal.Decisions.Single(x => x.From == cross.To);
            if (decision.Successor is int end)
            {
                var overlap = secondThermal.Transfers.Single(x => x.From == cross.To && x.To == end);
                crossThenWarm.Add(new(decision, overlap, cross, end, diagonal.GetValueOrDefault(end)));
            }
            else crossThenWarm.Add(new(decision, null, cross, null, null));
        }
        if (crossThenWarm.Count == 0) crossThenWarm.Add(new(null, null, null, null, null));
        return new(a.Source, b.Source, c.Source, d.Source, startLabel, warmThenCross.ToImmutable(), crossThenWarm.ToImmutable());
    }

    private static IEnumerable<MemberTransfer> Best(PartitionTransfer transfer, int from)
    {
        // Cross multiplication preserves exact ties even for large partitions.
        var matches = new List<MemberTransfer>();
        long count = 0, union = 1;
        foreach (var cell in transfer.Cells.Where(x => x.From == from && x.To != Assignment.Unassigned))
        {
            long size = (long)cell.FromSize + cell.ToSize - cell.Count;
            int order = (cell.Count * union).CompareTo(count * size);
            if (order < 0) continue;
            if (order > 0) { matches.Clear(); count = cell.Count; union = size; }
            matches.Add(cell);
        }
        return matches;
    }
}
