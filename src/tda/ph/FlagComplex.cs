using System;
using System.Collections.Generic;
using Graphs.Primitives;

namespace TDA.Ph
{
    /// <summary>
    /// Enumerates cliques (simplices) induced by an undirected graph skeleton:
    /// fast 2-simplex path (<see cref="Triangles"/>) plus general <c>d</c>-simplex enumeration
    /// (<see cref="Cliques"/>) via forward-neighborhood intersection (Chiba–Nishizeki / Danisch et al.).
    /// </summary>
    public static class FlagComplex
    {
        public static int[] FromEdges(ReadOnlySpan<int> src, ReadOnlySpan<int> dst)
        {
            if (src.Length != dst.Length)
                throw new ArgumentException("Source and destination edge arrays must be the same length.");

            if (src.Length == 0)
                return Array.Empty<int>();

            int vertexCount = GetVertexCount(src, dst);
            var adjacencySets = new HashSet<int>[vertexCount];

            for (int i = 0; i < src.Length; i++)
            {
                int a = src[i];
                int b = dst[i];
                if (a < 0 || b < 0)
                    throw new ArgumentOutOfRangeException(nameof(src), "Vertex indices must be non-negative.");
                if (a == b)
                    continue;

                int u = Math.Min(a, b);
                int v = Math.Max(a, b);

                (adjacencySets[u] ??= new HashSet<int>()).Add(v);
                (adjacencySets[v] ??= new HashSet<int>()).Add(u);
            }

            int[][] adjacency = BuildSortedAdjacency(adjacencySets);
            var triangles = new List<int>();
            AppendTriangles(adjacency, triangles);
            return triangles.ToArray();
        }

        /// <summary>
        /// Counts triangles (3-cycles) in the undirected graph without materializing
        /// the triangle triple list. Delegates to
        /// <see cref="TriangleCount.OnCsrGraph(CsrGraph)"/> — the algorithm
        /// is structural and lives in <c>Graphs.Primitives</c> so graph
        /// diagnostics don't need a TDA-layer dependency.
        /// </summary>
        public static int CountTriangles(CsrGraph graph) => TriangleCount.OnCsrGraph(graph);

        /// <summary>
        /// Enumerates triangle vertex triples (u &lt; v &lt; w) in a symmetric CSR graph.
        /// Uses the same sorted-neighbor merge-walk as <see cref="FromEdges"/>.
        /// </summary>
        public static int[] Triangles(CsrGraph graph)
        {
            int[][] adjacency = BuildSortedAdjacencyFromCsr(graph);
            var triangles = new List<int>();
            AppendTriangles(adjacency, triangles);
            return triangles.ToArray();
        }

        /// <summary>
        /// Enumerates all <paramref name="dimension"/>-simplices (<c>(dimension + 1)</c>-cliques) of a symmetric
        /// <see cref="CsrGraph"/> as a flat array of strictly ascending vertex tuples <c>v₀ &lt; v₁ &lt; … &lt; v_d</c>.
        /// </summary>
        public static int[] Cliques(CsrGraph graph, int dimension)
        {
            if (dimension < 0)
                throw new ArgumentOutOfRangeException(nameof(dimension));

            int n = graph.NodeCount;
            if (n < dimension + 1)
                return Array.Empty<int>();

            if (dimension == 0)
            {
                var verts = new int[n];
                for (int i = 0; i < n; i++) verts[i] = i;
                return verts;
            }

            if (dimension == 2)
                return Triangles(graph);

            int[][] forward = BuildForwardAdjacencyFromCsr(graph);
            if (dimension == 1)
            {
                int total = 0;
                for (int u = 0; u < n; u++) total += forward[u].Length;
                var edges = new int[total * 2];
                int pos = 0;
                for (int u = 0; u < n; u++)
                {
                    foreach (int v in forward[u])
                    {
                        edges[pos++] = u;
                        edges[pos++] = v;
                    }
                }
                return edges;
            }

            return EnumerateForwardCliques(forward, dimension + 1);
        }

        /// <summary>
        /// Enumerates all <paramref name="dimension"/>-simplices (<c>(dimension + 1)</c>-cliques) from undirected edge
        /// endpoint spans as a flat array of strictly ascending vertex tuples.
        /// </summary>
        public static int[] CliquesFromEdges(ReadOnlySpan<int> src, ReadOnlySpan<int> dst, int dimension)
        {
            if (src.Length != dst.Length)
                throw new ArgumentException("Source and destination edge arrays must be the same length.");
            if (dimension < 0)
                throw new ArgumentOutOfRangeException(nameof(dimension));
            if (src.Length == 0)
                return Array.Empty<int>();
            if (dimension == 2)
                return FromEdges(src, dst);

            int n = GetVertexCount(src, dst);
            if (n < dimension + 1)
                return Array.Empty<int>();

            if (dimension == 0)
            {
                var verts = new int[n];
                for (int i = 0; i < n; i++) verts[i] = i;
                return verts;
            }

            var forwardSets = new HashSet<int>[n];
            for (int i = 0; i < src.Length; i++)
            {
                int a = src[i], b = dst[i];
                if (a < 0 || b < 0)
                    throw new ArgumentOutOfRangeException(nameof(src), "Vertex indices must be non-negative.");
                if (a == b) continue;
                int u = Math.Min(a, b), v = Math.Max(a, b);
                (forwardSets[u] ??= new HashSet<int>()).Add(v);
            }

            int[][] forward = BuildSortedAdjacency(forwardSets);
            if (dimension == 1)
            {
                int total = 0;
                for (int u = 0; u < n; u++) total += forward[u].Length;
                var edges = new int[total * 2];
                int pos = 0;
                for (int u = 0; u < n; u++)
                {
                    foreach (int v in forward[u])
                    {
                        edges[pos++] = u;
                        edges[pos++] = v;
                    }
                }
                return edges;
            }

            return EnumerateForwardCliques(forward, dimension + 1);
        }

        private static int[][] BuildForwardAdjacencyFromCsr(CsrGraph graph)
        {
            var forwardSets = new HashSet<int>[graph.NodeCount];
            for (int u = 0; u < graph.NodeCount; u++)
            {
                int rowEnd = graph.RowPointers[u + 1];
                for (int e = graph.RowPointers[u]; e < rowEnd; e++)
                {
                    int v = graph.Targets[e];
                    if (v == u) continue;
                    int lo = u < v ? u : v;
                    int hi = u < v ? v : u;
                    (forwardSets[lo] ??= new HashSet<int>()).Add(hi);
                }
            }

            return BuildSortedAdjacency(forwardSets);
        }

        private static int[] EnumerateForwardCliques(int[][] forward, int targetSize)
        {
            int n = forward.Length;
            var output = new List<int>();
            var current = new int[targetSize];

            for (int u = 0; u <= n - targetSize; u++)
            {
                int[] cand = forward[u];
                if (cand.Length < targetSize - 1)
                    continue;

                current[0] = u;
                ExtendClique(forward, current, depth: 1, cand, targetSize, output);
            }

            return output.ToArray();
        }

        private static void ExtendClique(
            int[][] forward,
            int[] current,
            int depth,
            int[] candidates,
            int targetSize,
            List<int> output)
        {
            if (depth == targetSize - 1)
            {
                for (int i = 0; i < candidates.Length; i++)
                {
                    for (int d = 0; d < depth; d++)
                        output.Add(current[d]);
                    output.Add(candidates[i]);
                }
                return;
            }

            int neededAfterPick = targetSize - depth - 1;
            int limit = candidates.Length - neededAfterPick;
            for (int i = 0; i < limit; i++)
            {
                int v = candidates[i];
                int[] fwdV = forward[v];
                if (fwdV.Length < neededAfterPick)
                    continue;

                int[] intersected = IntersectSuffix(candidates, i + 1, fwdV);
                if (intersected.Length < neededAfterPick)
                    continue;

                current[depth] = v;
                ExtendClique(forward, current, depth + 1, intersected, targetSize, output);
            }
        }

        private static int[] IntersectSuffix(int[] sortedA, int startA, int[] sortedB)
        {
            int maxPossible = Math.Min(sortedA.Length - startA, sortedB.Length);
            if (maxPossible <= 0)
                return Array.Empty<int>();

            var buf = new int[maxPossible];
            int ia = startA, ib = 0, count = 0;
            while (ia < sortedA.Length && ib < sortedB.Length)
            {
                int va = sortedA[ia], vb = sortedB[ib];
                if (va == vb)
                {
                    buf[count++] = va;
                    ia++;
                    ib++;
                }
                else if (va < vb)
                {
                    ia++;
                }
                else
                {
                    ib++;
                }
            }

            if (count == 0) return Array.Empty<int>();
            if (count == buf.Length) return buf;
            var trimmed = new int[count];
            Array.Copy(buf, trimmed, count);
            return trimmed;
        }

        private static int[][] BuildSortedAdjacencyFromCsr(CsrGraph graph)
        {
            var adjacencySets = new HashSet<int>[graph.NodeCount];
            for (int u = 0; u < graph.NodeCount; u++)
            {
                int rowEnd = graph.RowPointers[u + 1];
                for (int e = graph.RowPointers[u]; e < rowEnd; e++)
                {
                    int v = graph.Targets[e];
                    if (v <= u) continue;

                    (adjacencySets[u] ??= new HashSet<int>()).Add(v);
                    (adjacencySets[v] ??= new HashSet<int>()).Add(u);
                }
            }

            return BuildSortedAdjacency(adjacencySets);
        }

        private static int GetVertexCount(ReadOnlySpan<int> src, ReadOnlySpan<int> dst)
        {
            int maxVertex = -1;
            for (int i = 0; i < src.Length; i++)
            {
                maxVertex = Math.Max(maxVertex, src[i]);
                maxVertex = Math.Max(maxVertex, dst[i]);
            }

            return maxVertex + 1;
        }

        private static int[][] BuildSortedAdjacency(HashSet<int>[] adjacencySets)
        {
            var adjacency = new int[adjacencySets.Length][];
            for (int i = 0; i < adjacencySets.Length; i++)
            {
                if (adjacencySets[i] is null || adjacencySets[i].Count == 0)
                {
                    adjacency[i] = Array.Empty<int>();
                    continue;
                }

                int[] neighbors = new int[adjacencySets[i].Count];
                adjacencySets[i].CopyTo(neighbors);
                Array.Sort(neighbors);
                adjacency[i] = neighbors;
            }

            return adjacency;
        }

        private static void AppendTriangles(int[][] adjacency, List<int> triangles)
        {
            for (int u = 0; u < adjacency.Length; u++)
            {
                int[] neighborsOfU = adjacency[u];
                for (int index = 0; index < neighborsOfU.Length; index++)
                {
                    int v = neighborsOfU[index];
                    if (v <= u)
                        continue;

                    AppendSharedHigherNeighbors(u, v, neighborsOfU, adjacency[v], triangles);
                }
            }
        }

        private static void AppendSharedHigherNeighbors(
            int u,
            int v,
            int[] neighborsOfU,
            int[] neighborsOfV,
            List<int> triangles)
        {
            int left = AdvancePast(neighborsOfU, v);
            int right = AdvancePast(neighborsOfV, v);

            while (left < neighborsOfU.Length && right < neighborsOfV.Length)
            {
                int leftValue = neighborsOfU[left];
                int rightValue = neighborsOfV[right];

                if (leftValue == rightValue)
                {
                    triangles.Add(u);
                    triangles.Add(v);
                    triangles.Add(leftValue);
                    left++;
                    right++;
                    continue;
                }

                if (leftValue < rightValue)
                    left++;
                else
                    right++;
            }
        }

        private static int AdvancePast(int[] values, int lowerBoundExclusive)
        {
            int index = 0;
            while (index < values.Length && values[index] <= lowerBoundExclusive)
                index++;
            return index;
        }
    }
}
