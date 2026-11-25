using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Linq;

namespace Clustering.Primitives;

/// <summary>One occupied cell of the contingency table, including the unassigned row and column.</summary>
public sealed record MemberTransfer(int From, int To, int Count, int FromSize, int ToSize)
{
    public double FromFraction => (double)Count / FromSize;
    public double ToFraction => (double)Count / ToSize;
    public double Jaccard => Count / ((double)FromSize + ToSize - Count);
}

public enum SuccessorKind { Continue, Split, NoEligibleSuccessor, BelowMinimumSize }
public sealed record SuccessorDecision(int From, SuccessorKind Kind, int? Successor, bool TiedPlurality);

/// <summary>The plurality and second-share rule used by the lineage-persistence resolver.</summary>
public sealed record SuccessorRule(int MinClusterSize = 3, double SplitShare = SuccessorRule.DefaultSplitShare)
{
    public const double DefaultSplitShare = 0.10;

    public void Validate()
    {
        if (!(SplitShare > 0 && SplitShare <= 1))
            throw new ArgumentOutOfRangeException(nameof(SplitShare), "SplitShare must lie in (0, 1].");
    }
}

public sealed class PartitionTransfer
{
    public ImmutableArray<MemberTransfer> Cells { get; }

    private PartitionTransfer(ImmutableArray<MemberTransfer> cells) => Cells = cells;

    /// <summary>Count each observation once. Rows and their ties follow first shared observation order.</summary>
    public static PartitionTransfer Between(ReadOnlySpan<int> from, ReadOnlySpan<int> to)
    {
        if (from.Length != to.Length) throw new ArgumentException("Both partitions must cover the same observations.");
        var rows = new Dictionary<int, int>();
        var columns = new Dictionary<int, int>();
        var counts = new Dictionary<(int From, int To), int>();
        var order = new List<(int From, int To)>();
        for (int i = 0; i < from.Length; i++)
        {
            int a = from[i], b = to[i];
            if (a < Assignment.Unassigned || b < Assignment.Unassigned)
                throw new ArgumentException("A label must be nonnegative or unassigned.");
            rows[a] = rows.GetValueOrDefault(a) + 1;
            columns[b] = columns.GetValueOrDefault(b) + 1;
            if (!counts.TryGetValue((a, b), out int count)) order.Add((a, b));
            counts[(a, b)] = count + 1;
        }
        return new([.. order.Select(cell => new MemberTransfer(cell.From, cell.To, counts[cell],
            rows[cell.From], columns[cell.To]))]);
    }

    /// <summary>One decision per assigned source. All transfers remain available under every reading.</summary>
    public ImmutableArray<SuccessorDecision> Interpret(SuccessorRule rule)
    {
        rule.Validate();
        var result = ImmutableArray.CreateBuilder<SuccessorDecision>();
        foreach (var row in Cells.Where(cell => cell.From != Assignment.Unassigned).GroupBy(cell => cell.From))
        {
            int size = row.First().FromSize;
            var ranked = row.Where(cell => cell.To != Assignment.Unassigned && cell.ToSize >= rule.MinClusterSize)
                .OrderByDescending(cell => cell.Count).Take(2).ToArray();
            bool tied = ranked.Length == 2 && ranked[0].Count == ranked[1].Count;
            var kind = size < rule.MinClusterSize ? SuccessorKind.BelowMinimumSize
                : ranked.Length == 0 ? SuccessorKind.NoEligibleSuccessor
                : ranked.Length == 2 && ranked[1].FromFraction >= rule.SplitShare ? SuccessorKind.Split
                : SuccessorKind.Continue;
            result.Add(new(row.Key, kind, kind == SuccessorKind.Continue ? ranked[0].To : null, tied));
        }
        return result.ToImmutable();
    }
}
