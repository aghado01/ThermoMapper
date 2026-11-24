using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using Clustering.Graphical.SPC.Profiling;
using UserRepl.Commands;
using Xunit;

namespace VizCore.Tests;

public sealed class SavedIrisSweepTests
{
    private const string ReferenceVariable = "SPC_IRIS_REFERENCE_RUN";

    private sealed class IrisReferenceFactAttribute : FactAttribute
    {
        public IrisReferenceFactAttribute()
        {
            if (string.IsNullOrEmpty(Environment.GetEnvironmentVariable(ReferenceVariable)))
                Skip = $"Set {ReferenceVariable} to the saved five-rank Iris run.";
        }
    }

    [IrisReferenceFact]
    [Trait("Tier", "Qualification")]
    public void RecoversEveryDensityMembershipAndRankFromTheSavedSweep()
    {
        string root = Environment.GetEnvironmentVariable(ReferenceVariable)!;
        var request = SweepAnalysisConfig.Parse("""
            {
              "partitions": { "cores": {
                "at": "each_measured_temperature", "replicas": "pool_measured_draws",
                "edge_statistic": "spin_agreement_from_fk_connectivity",
                "threshold": { "greater_than": 0.5 }, "periphery": "link_to_strongest_neighbor"
              } },
              "analysis": {
                "series": { "variance": "chi_m * T / N", "per_site": "chi_m / N" },
                "cluster_sizes": { "partition": "cores", "rank_order": "descending", "take": 5 }
              }
            }
            """);
        var result = SavedSweep.Open(root).Analyze(request);
        string[] summary = File.ReadAllLines(Path.Combine(root, "csv", "spc_bwd_profile.csv"));
        using var members = File.ReadLines(Path.Combine(root, "csv", "spc_bwd_memberships.csv")).Skip(1).GetEnumerator();
        var ranks = result.RankedSizes;
        Assert.Equal(451, result.Inputs.Length);
        Assert.Equal(452, summary.Length);
        Assert.Equal(150, result.SiteCount);
        Assert.Equal(20, result.Q);
        for (int i = 0; i < result.Inputs.Length; i++)
        {
            var input = result.Inputs[i];
            string[] row = summary[i + 1].Split(',');
            double t = double.Parse(row[0], CultureInfo.InvariantCulture);
            double variance = double.Parse(row[2], CultureInfo.InvariantCulture);
            Assert.Equal(t, input.Temperature);
            Assert.Equal(4000L, input.Draws);
            Assert.Equal(4, input.Replicas.Length);
            Assert.All(input.Replicas, replica => Assert.Equal(1000, replica.Draws));
            Assert.InRange(Math.Abs(variance - result.Series["variance"].Values[i]), 0, 1e-12);
            Assert.InRange(Math.Abs(variance / t - result.Series["per_site"].Values[i]), 0, 1e-12 * Math.Max(1, variance / t));
            Assert.Equal(row.Skip(4).Where(s => s.Length > 0).Select(s => int.Parse(s, CultureInfo.InvariantCulture)), ranks[i]);
            var labels = result.Partitions["cores"][i].Labels;
            Assert.Equal(result.SiteCount, labels.Length);
            var correspondence = new Dictionary<int, int>();
            for (int node = 0; node < labels.Length; node++)
            {
                Assert.True(members.MoveNext());
                string[] fields = members.Current.Split(',');
                Assert.Equal(t, double.Parse(fields[0], CultureInfo.InvariantCulture));
                Assert.Equal(node, int.Parse(fields[1], CultureInfo.InvariantCulture));
                int original = int.Parse(fields[2], CultureInfo.InvariantCulture);
                if (!correspondence.TryAdd(original, labels[node])) Assert.Equal(correspondence[original], labels[node]);
            }
            Assert.Equal(correspondence.Count, correspondence.Values.Distinct().Count());
        }
        Assert.False(members.MoveNext());
    }
}
