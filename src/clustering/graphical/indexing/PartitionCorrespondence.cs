using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Linq;
using Clustering.Primitives;

namespace Clustering.Graphical.Indexing;

/// <summary>One local cluster, its exact indexed identity and its optional partner in an ordered reference.</summary>
public sealed record ClusterCorrespondence(int Label, string MembershipId, int StableIndex, int Size,
    string? ReferenceName, int Overlap);

public static class PartitionCorrespondence
{
    /// <summary>Index an exact partition for display, optionally pairing groups one-to-one by maximum total overlap.
    /// Stable ordinals and tie breaks depend on group memberships and declared reference order. Noise never competes.</summary>
    public static ImmutableArray<ClusterCorrespondence> Match<T>(IndexedPartition<T> partition, ReferencePartition? reference = null)
    {
        if (reference != null && reference.Domain != partition.Domain)
            throw new ArgumentException("The partitions require the same observation domain.");
        var groups = partition.Clusters.OrderBy(g => g.Membership.Id, StringComparer.Ordinal).ToArray();
        var result = groups.Select((g, i) => new ClusterCorrespondence(g.Label, g.Membership.Id, i,
            g.Membership.Vertices.Length, null, 0)).ToArray();
        if (reference == null || groups.Length == 0) return [.. result];

        var ordinal = groups.Select((g, i) => (g.Label, i)).ToDictionary(x => x.Label, x => x.i);
        int references = reference.References.Length;
        bool rowsAreReferences = references <= groups.Length;
        var weights = new int[Math.Min(references, groups.Length), Math.Max(references, groups.Length)];
        foreach (var cell in PartitionTransfer.Between(reference.Labels, partition.Labels.AsSpan()).Cells)
        {
            if (cell.From < 0 || cell.To < 0) continue;
            int candidate = ordinal[cell.To];
            if (rowsAreReferences) weights[cell.From, candidate] = cell.Count;
            else weights[candidate, cell.From] = cell.Count;
        }
        var columns = MaximumAssignment(weights);
        for (int row = 0; row < columns.Length; row++)
        {
            int col = columns[row], overlap = weights[row, col];
            if (overlap == 0) continue;
            int candidate = rowsAreReferences ? col : row;
            var name = reference.References[rowsAreReferences ? row : col].Name;
            result[candidate] = result[candidate] with { ReferenceName = name, Overlap = overlap };
        }
        return [.. result];
    }

    // Rectangular Hungarian assignment on negated counts. The smaller side supplies the rows.
    private static int[] MaximumAssignment(int[,] weights)
    {
        int rows = weights.GetLength(0), cols = weights.GetLength(1);
        var u = new long[rows + 1];
        var v = new long[cols + 1];
        var owner = new int[cols + 1];
        var previous = new int[cols + 1];
        var slack = new long[cols + 1];
        var visited = new bool[cols + 1];
        for (int i = 1; i <= rows; i++)
        {
            owner[0] = i;
            int col = 0;
            Array.Fill(slack, long.MaxValue);
            Array.Clear(visited);
            do
            {
                visited[col] = true;
                int row = owner[col], next = 0;
                long delta = long.MaxValue;
                for (int j = 1; j <= cols; j++)
                {
                    if (visited[j]) continue;
                    long cost = -weights[row - 1, j - 1] - u[row] - v[j];
                    if (cost < slack[j]) { slack[j] = cost; previous[j] = col; }
                    if (slack[j] < delta) { delta = slack[j]; next = j; }
                }
                for (int j = 0; j <= cols; j++)
                {
                    if (visited[j]) { u[owner[j]] += delta; v[j] -= delta; }
                    else slack[j] -= delta;
                }
                col = next;
            } while (owner[col] != 0);
            do
            {
                int prior = previous[col];
                owner[col] = owner[prior];
                col = prior;
            } while (col != 0);
        }
        var assigned = new int[rows];
        for (int j = 1; j <= cols; j++)
            if (owner[j] != 0) assigned[owner[j] - 1] = j - 1;
        return assigned;
    }
}
