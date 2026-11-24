#nullable enable
using Xunit;

namespace Maths.Topology.Tests;

public sealed class CombinatorialIndexTests
{
    [Fact]
    public void IndexAndVertices_RoundTrip()
    {
        int[] verts = { 1, 4, 7 };
        long idx = CombinatorialIndex.Index(verts);
        int[] round = CombinatorialIndex.Vertices(idx, dimension: 2);
        Assert.Equal(verts, round);
    }

    [Fact]
    public void IndexAndVertices_HighVertexIdsPast32BitBoundary_NoWrapOrCollision()
    {
        // C(171,1) + C(2519,2) + C(2954,3) == 2^32, which wrapped to 0 (colliding with {0, 1, 2}) in 32-bit arithmetic.
        int[] origin = { 0, 1, 2 };
        int[] wrapTarget = { 171, 2519, 2954 };
        int[] landsatScale = { 19, 3401, 6434 };

        long idxOrigin = CombinatorialIndex.Index(origin);
        long idxWrap = CombinatorialIndex.Index(wrapTarget);
        long idxLandsat = CombinatorialIndex.Index(landsatScale);

        Assert.Equal(0L, idxOrigin);
        Assert.Equal(1L << 32, idxWrap);
        Assert.True(idxLandsat > idxWrap);

        Assert.NotEqual(CombinatorialIndex.PackKey(2, origin), CombinatorialIndex.PackKey(2, wrapTarget));
        Assert.NotEqual(CombinatorialIndex.PackKey(2, wrapTarget), CombinatorialIndex.PackKey(2, landsatScale));

        Assert.Equal(wrapTarget, CombinatorialIndex.Vertices(idxWrap, dimension: 2));
        Assert.Equal(landsatScale, CombinatorialIndex.Vertices(idxLandsat, dimension: 2));
    }

    [Fact]
    public void PackKey_DistinctDimensions()
    {
        int[] edge = { 0, 2 };
        long k0 = CombinatorialIndex.PackKey(0, edge[..1]);
        long k1 = CombinatorialIndex.PackKey(1, edge);
        Assert.NotEqual(k0, k1);
    }
}
