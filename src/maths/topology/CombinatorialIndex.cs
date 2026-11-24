#nullable enable
using System;

namespace Maths.Topology;

/// <summary>
/// Combinatorial number system for k-subsets of {0,…,n−1} in colex order:
/// index = Σᵢ C(vᵢ, i+1) for vertices sorted ascending.
/// </summary>
public static class CombinatorialIndex
{
    /// <summary>Maximum combinatorial index packable alongside an 8-bit dimension in a 64-bit key.</summary>
    public const long MaxPackedIndex = (1L << 56) - 1;

    public static long Index(ReadOnlySpan<int> verticesAscending)
    {
        long acc = 0;
        for (int i = 0; i < verticesAscending.Length; i++)
        {
            int v = verticesAscending[i];
            if (v < 0)
                throw new ArgumentOutOfRangeException(nameof(verticesAscending), "Simplex vertex indices must be non-negative.");
            acc = checked(acc + Binomial(v, i + 1));
        }

        return acc;
    }

    public static int[] Vertices(long index, int dimension)
    {
        if (dimension < 0)
            throw new ArgumentOutOfRangeException(nameof(dimension), "Dimension must be non-negative.");
        if (index < 0)
            throw new ArgumentOutOfRangeException(nameof(index), "Combinatorial index must be non-negative.");

        int k = dimension + 1;
        var verts = new int[k];
        long remaining = index;
        for (int i = k - 1; i >= 0; i--)
        {
            int r = i + 1;
            int lo = i;
            int hi = i + 1;
            while (hi > 0 && BinomialAtMost(hi, r, remaining))
            {
                lo = hi;
                hi = hi <= int.MaxValue / 2 ? hi * 2 : int.MaxValue;
                if (lo == int.MaxValue)
                    break;
            }

            while (lo < hi - 1)
            {
                int mid = lo + ((hi - lo) >> 1);
                if (BinomialAtMost(mid, r, remaining))
                    lo = mid;
                else
                    hi = mid;
            }

            if (lo < hi && BinomialAtMost(hi, r, remaining))
                lo = hi;

            verts[i] = lo;
            remaining -= Binomial(lo, r);
        }

        return verts;
    }

    public static long PackKey(int dimension, ReadOnlySpan<int> verticesAscending) =>
        PackKey(dimension, Index(verticesAscending));

    public static long PackKey(int dimension, long combinatorialIndex)
    {
        if ((uint)dimension > 127u)
            throw new ArgumentOutOfRangeException(nameof(dimension), "Packed simplex dimension must be in [0, 127].");
        if ((ulong)combinatorialIndex > (ulong)MaxPackedIndex)
            throw new OverflowException($"Combinatorial index {combinatorialIndex} exceeds 56-bit packed key capacity.");

        return ((long)dimension << 56) | combinatorialIndex;
    }

    public static long Binomial(int n, int k)
    {
        if (k < 0 || n < k)
            return 0;
        int m = Math.Min(k, n - k);
        if (m == 0)
            return 1;

        Int128 result = 1;
        for (int i = 0; i < m; i++)
            result = result * (n - i) / (i + 1);

        return checked((long)result);
    }

    private static bool BinomialAtMost(int n, int k, long bound)
    {
        if (k < 0 || n < k)
            return 0 <= bound;
        int m = Math.Min(k, n - k);
        if (m == 0)
            return 1 <= bound;

        Int128 result = 1;
        Int128 limit = bound;
        for (int i = 0; i < m; i++)
        {
            result = result * (n - i) / (i + 1);
            if (result > limit)
                return false;
        }

        return true;
    }
}
