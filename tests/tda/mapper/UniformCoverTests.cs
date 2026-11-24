#nullable enable
using System;
using TDA.Mapper.Cover;
using Xunit;

namespace TDA.Mapper.Tests;

public sealed class UniformCoverTests
{
    [Fact]
    public void UniformCover_ProducesEqualWidthIntervalsAndExactOverlapAcrossFullRange()
    {
        var values = new double[1001];
        for (int i = 0; i < values.Length; i++)
            values[i] = i * 0.01; // [0, 10]

        const int n = 12;
        const double overlap = 0.4;
        var cover = Cover.Cover.Uniform(n, overlap);
        CoverResult result = cover.Generate(values);

        Assert.Equal(n, result.Bins.Count);
        double expectedWidth = 10.0 / (1.0 + (n - 1) * (1.0 - overlap));
        double expectedStep = expectedWidth * (1.0 - overlap);

        for (int i = 0; i < n; i++)
        {
            CoverBin bin = result.Bins[i];
            double width = bin.Upper - bin.Lower;
            Assert.InRange(Math.Abs(bin.Lower - i * expectedStep), 0.0, 1e-9);
            Assert.InRange(Math.Abs(width - expectedWidth), 0.0, 1e-6);

            if (i > 0)
            {
                double shared = result.Bins[i - 1].Upper - bin.Lower;
                Assert.InRange(Math.Abs(shared - expectedWidth * overlap), 0.0, 1e-6);
            }
        }

        // Endpoints must be covered.
        Assert.Contains(0, result.Bins[0].PointIndices);
        Assert.Contains(values.Length - 1, result.Bins[n - 1].PointIndices);
    }
}
