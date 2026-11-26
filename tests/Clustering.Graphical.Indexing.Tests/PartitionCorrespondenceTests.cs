using System;
using System.Linq;
using Clustering.Graphical.Indexing;
using Clustering.Primitives;
using Graphs.Primitives;
using Xunit;

namespace Clustering.Graphical.Indexing.Tests;

public sealed class PartitionCorrespondenceTests
{
    [Fact]
    public void PairingMaximizesPointAgreementIncludingRectangularAndTiedTables()
    {
        var rng = new Random(42);
        for (int rows = 1; rows <= 4; rows++)
            for (int cols = 1; cols <= 4; cols++)
            {
                const int n = 48;
                var domain = new VertexDomain("observations", "row", n);
                int[] truth = Enumerable.Range(0, n).Select(i => i < cols ? i : rng.Next(-1, cols)).ToArray();
                int[] predicted = Enumerable.Range(0, n).Select(i => i < rows ? i : rng.Next(-1, rows)).ToArray();
                var reference = new ReferencePartition([.. Enumerable.Range(0, cols).Select(c =>
                    new NamedMembership($"class {c}", new(domain, [.. Enumerable.Range(0,n).Where(i => truth[i] == c)])))]);
                var index = new MembershipIndex<int>(domain, [new(0, Assignment.FromLabels(predicted)),
                    new(1, Assignment.FromLabels(predicted.Select(x => x < 0 ? x : rows - 1 - x).ToArray()))]);
                var result = PartitionCorrespondence.Match(index.Partitions[0], reference);
                var permuted = PartitionCorrespondence.Match(index.Partitions[1], reference);
                Assert.Equal(result.Select(g => (g.MembershipId, g.StableIndex, g.ReferenceName)),
                    permuted.Select(g => (g.MembershipId, g.StableIndex, g.ReferenceName)));
                Assert.Equal(result.Select(g => g.MembershipId), PartitionCorrespondence.Match(index.Partitions[1]).Select(g => g.MembershipId));
                Assert.All(result, g => Assert.Equal(g.ReferenceName == null, g.Overlap == 0));
                Assert.Equal(Optimum(0, 0), result.Sum(g => g.Overlap));

                int Optimum(int group, int taken)
                {
                    if (group == rows) return 0;
                    int best = Optimum(group + 1, taken);
                    for (int c = 0; c < cols; c++)
                    {
                        if ((taken & (1 << c)) != 0) continue;
                        int shared = Enumerable.Range(0, n).Count(i => truth[i] == c && predicted[i] == group);
                        best = Math.Max(best, shared + Optimum(group + 1, taken | (1 << c)));
                    }
                    return best;
                }
            }
    }
}
