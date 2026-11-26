#nullable enable
using System;
using System.Collections.Generic;
using Graphs.Primitives;
using Maths.Distance;

namespace TDA.Ph;

/// <summary>
/// Full Vietoris–Rips builder for point clouds: constructs the threshold-bounded proximity graph
/// under Euclidean or arbitrary <see cref="IDistanceMetric"/> distances and delegates to
/// <see cref="RipsFiltration.GraphRips"/> across any skeleton dimension.
/// </summary>
public static class FullRips
{
    /// <summary>
    /// Build a threshold-bounded full Vietoris–Rips filtration up to <paramref name="maxDimension"/>-simplices.
    /// Edges with distance greater than <paramref name="threshold"/> are omitted; when <paramref name="metric"/>
    /// is <see langword="null"/>, standard Euclidean distance is used.
    /// </summary>
    public static SimplicialFiltration Build(
        double[][] points,
        int maxDimension = 2,
        double threshold = double.PositiveInfinity,
        string label = "FullRips",
        IDistanceMetric? metric = null)
    {
        ArgumentNullException.ThrowIfNull(points);
        if (maxDimension < 0)
            throw new ArgumentOutOfRangeException(nameof(maxDimension));
        if (double.IsNaN(threshold) || threshold < 0.0)
            throw new ArgumentOutOfRangeException(nameof(threshold), "Full Rips threshold must be non-negative.");

        int n = points.Length;
        if (n == 0)
            return EmptyFiltration(maxDimension, label);

        int dimension = points[0]?.Length ?? throw new ArgumentException("Point rows must not be null.", nameof(points));
        for (int i = 0; i < n; i++)
            RequirePoint(points, i, dimension);

        var edges = new List<Edge>(n * (n - 1) / 2);
        for (int i = 0; i < n; i++)
        {
            double[] pi = points[i];
            for (int j = i + 1; j < n; j++)
            {
                double dist = PairDistance(pi, points[j], metric);
                if (dist <= threshold)
                    edges.Add(new Edge(i, j, dist));
            }
        }

        CsrGraph graph = CsrGraph.FromEdges(edges.ToArray(), n);
        return RipsFiltration.GraphRips(graph, FiltrationWeights.RawDistance, maxDimension, label);
    }

    /// <summary>
    /// Computes the enclosing radius <c>min_i max_j d(x_i, x_j)</c> (Ripser's default threshold bound,
    /// above which the full Rips complex becomes a cone over the minimizing vertex and is contractible).
    /// </summary>
    public static double EnclosingRadius(double[][] points, IDistanceMetric? metric = null)
    {
        ArgumentNullException.ThrowIfNull(points);
        int n = points.Length;
        if (n <= 1)
        {
            if (n == 1 && points[0] is null)
                throw new ArgumentException("Point rows must not be null.", nameof(points));
            return 0.0;
        }

        int dimension = points[0]?.Length ?? throw new ArgumentException("Point rows must not be null.", nameof(points));
        for (int i = 0; i < n; i++)
            RequirePoint(points, i, dimension);

        var maxEccentricity = new double[n];
        for (int i = 0; i < n; i++)
        {
            double[] pi = points[i];
            for (int j = i + 1; j < n; j++)
            {
                double d = PairDistance(pi, points[j], metric);
                if (d > maxEccentricity[i]) maxEccentricity[i] = d;
                if (d > maxEccentricity[j]) maxEccentricity[j] = d;
            }
        }

        double enclosing = maxEccentricity[0];
        for (int i = 1; i < n; i++)
            if (maxEccentricity[i] < enclosing)
                enclosing = maxEccentricity[i];

        return enclosing;
    }

    /// <summary>
    /// Builds the full Vietoris–Rips filtration clipped to <see cref="EnclosingRadius"/> in a single
    /// pairwise distance pass.
    /// </summary>
    public static SimplicialFiltration BuildAtEnclosingRadius(
        double[][] points,
        int maxDimension = 2,
        string label = "FullRips",
        IDistanceMetric? metric = null)
    {
        ArgumentNullException.ThrowIfNull(points);
        if (maxDimension < 0)
            throw new ArgumentOutOfRangeException(nameof(maxDimension));

        int n = points.Length;
        if (n == 0)
            return EmptyFiltration(maxDimension, label);

        int dimension = points[0]?.Length ?? throw new ArgumentException("Point rows must not be null.", nameof(points));
        for (int i = 0; i < n; i++)
            RequirePoint(points, i, dimension);

        if (n == 1)
            return Build(points, maxDimension, threshold: 0.0, label, metric);

        int pairCount = n * (n - 1) / 2;
        var dists = new double[pairCount];
        var maxEcc = new double[n];
        int p = 0;
        for (int i = 0; i < n; i++)
        {
            double[] pi = points[i];
            for (int j = i + 1; j < n; j++)
            {
                double d = PairDistance(pi, points[j], metric);
                dists[p++] = d;
                if (d > maxEcc[i]) maxEcc[i] = d;
                if (d > maxEcc[j]) maxEcc[j] = d;
            }
        }

        double enclosing = maxEcc[0];
        for (int i = 1; i < n; i++)
            if (maxEcc[i] < enclosing)
                enclosing = maxEcc[i];

        var edges = new List<Edge>(pairCount);
        p = 0;
        for (int i = 0; i < n; i++)
        {
            for (int j = i + 1; j < n; j++)
            {
                double d = dists[p++];
                if (d <= enclosing)
                    edges.Add(new Edge(i, j, d));
            }
        }

        CsrGraph graph = CsrGraph.FromEdges(edges.ToArray(), n);
        return RipsFiltration.GraphRips(graph, FiltrationWeights.RawDistance, maxDimension, label);
    }

    private static SimplicialFiltration EmptyFiltration(int maxDimension, string label)
    {
        var emptyGraph = new CsrGraph
        {
            Targets = Array.Empty<int>(),
            Weights = Array.Empty<double>(),
            RowPointers = new[] { 0 },
            NodeCount = 0,
        };
        return RipsFiltration.GraphRips(emptyGraph, FiltrationWeights.RawDistance, maxDimension, label);
    }

    private static double PairDistance(double[] a, double[] b, IDistanceMetric? metric)
    {
        double d = metric is null ? EuclideanDistance(a, b) : metric.Distance(a, b);
        if (double.IsNaN(d) || d < 0.0)
            throw new ArgumentException($"Distance metric returned invalid Rips distance {d} (expected non-negative value).");
        return d;
    }

    private static double[] RequirePoint(double[][] points, int index, int dimension)
    {
        double[]? point = points[index];
        if (point is null)
            throw new ArgumentException("Point rows must not be null.", nameof(points));
        if (point.Length != dimension)
            throw new ArgumentException("Point cloud rows must have a consistent dimension.", nameof(points));
        return point;
    }

    private static double EuclideanDistance(double[] a, double[] b)
    {
        double sum = 0.0;
        for (int k = 0; k < a.Length; k++)
        {
            double d = a[k] - b[k];
            sum += d * d;
        }
        return Math.Sqrt(sum);
    }
}
