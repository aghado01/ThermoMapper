using System;
using System.Collections.Generic;
using System.Linq;
using Graphs.Primitives;

namespace Graphs.Proximity;

/// <summary>Balanced k-d tree for exact radius and nearest-landmark queries on fixed coordinates.</summary>
internal sealed class EuclideanNeighborhoodIndex
{
    private readonly double[][] points;
    private readonly int[] ids;
    private readonly int dimension;

    internal EuclideanNeighborhoodIndex(double[][] points, int[] ids)
    {
        this.points = points;
        this.ids = (int[])ids.Clone();
        dimension = points.Length == 0 ? 0 : points[0].Length;
        Partition(0, ids.Length, 0);
    }

    private void Partition(int start, int end, int axis)
    {
        if (end - start <= 1) return;
        Array.Sort(ids, start, end - start, Comparer<int>.Create((a, b) =>
        {
            int order = points[a][axis].CompareTo(points[b][axis]);
            return order != 0 ? order : a.CompareTo(b);
        }));
        int mid = start + (end - start) / 2;
        int nextAxis = (axis + 1) % dimension;
        Partition(start, mid, nextAxis);
        Partition(mid + 1, end, nextAxis);
    }

    internal Neighbor[] Within(int source, double radius, double inner = 0)
    {
        var row = new List<Neighbor>();
        Query(source, () => radius, (id, distance) =>
        {
            if (distance > inner && distance < radius) row.Add(new Neighbor { Index = id, Distance = distance });
        });
        row.Sort(Compare);
        return row.ToArray();
    }

    internal Neighbor[] Nearest(int source, int count)
    {
        var heap = new PriorityQueue<Neighbor, (double, int)>();
        double Bound() => heap.Count < count ? double.PositiveInfinity : heap.Peek().Distance;
        Query(source, Bound, (id, distance) =>
        {
            var neighbor = new Neighbor { Index = id, Distance = distance };
            if (heap.Count == count)
            {
                if (Compare(neighbor, heap.Peek()) >= 0) return;
                heap.Dequeue();
            }
            heap.Enqueue(neighbor, (-distance, -id));
        });
        return heap.UnorderedItems.Select(item => item.Element).OrderBy(x => x.Distance).ThenBy(x => x.Index).ToArray();
    }

    private void Query(int source, Func<double> bound, Action<int, double> visit)
    {
        var point = points[source];
        Search(0, ids.Length, 0);

        void Search(int start, int end, int axis)
        {
            if (start >= end) return;
            int mid = start + (end - start) / 2;
            int id = ids[mid];
            var other = points[id];
            double gap = point[axis] - other[axis];
            double sum = 0;
            for (int d = 0; d < dimension; d++)
            {
                double diff = point[d] - other[d];
                sum += diff * diff;
            }
            visit(id, Math.Sqrt(sum));
            int next = (axis + 1) % dimension;
            if (gap <= 0)
            {
                Search(start, mid, next);
                if (-gap <= bound()) Search(mid + 1, end, next);
            }
            else
            {
                Search(mid + 1, end, next);
                if (gap <= bound()) Search(start, mid, next);
            }
        }
    }

    internal static int Compare(Neighbor a, Neighbor b)
    {
        int order = a.Distance.CompareTo(b.Distance);
        return order != 0 ? order : a.Index.CompareTo(b.Index);
    }
}
