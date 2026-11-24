using System;
using System.Collections.Immutable;
using System.Linq;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Scheduling;
using Maths.Regression.Spline.Bars;

namespace Clustering.Graphical.SPC.Bars;

public sealed record ThermalAxis(double Minimum, double Maximum, TemperatureCoordinate Coordinate)
{
    private double Scale(double t) => Coordinate switch
    {
        TemperatureCoordinate.Linear => t,
        TemperatureCoordinate.Log => Math.Log(t),
        _ => throw new ArgumentOutOfRangeException(nameof(Coordinate))
    };

    public double ToUnit(double temperature)
    {
        double width = Scale(Maximum) - Scale(Minimum);
        if (!(Minimum > 0 && double.IsFinite(Maximum) && width > 0 && double.IsFinite(width) &&
              temperature >= Minimum && temperature <= Maximum))
            throw new ArgumentOutOfRangeException(nameof(temperature), $"Expected a temperature in [{Minimum:R}, {Maximum:R}] on a nondegenerate axis.");
        return (Scale(temperature) - Scale(Minimum)) / width;
    }

    public double ToPhysical(double x)
    {
        if (!(x >= 0 && x <= 1)) throw new ArgumentOutOfRangeException(nameof(x));
        if (x == 0) return Minimum;
        if (x == 1) return Maximum;
        double value = Scale(Minimum) + x * (Scale(Maximum) - Scale(Minimum));
        return Coordinate == TemperatureCoordinate.Log ? Math.Exp(value) : value;
    }
}

public sealed record TemperatureInterval(double? Minimum = null, double? Maximum = null);

public sealed record ThermalFitSpec
{
    public required string Response { get; init; }
    public TemperatureCoordinate Coordinate { get; init; } = TemperatureCoordinate.Log;
    public int? EvaluationCount { get; init; }
    public double[]? EvaluationTemperatures { get; init; }
    public bool RetainDraws { get; init; }
    public BarsFitSpec Regression { get; init; } = new();
    public ImmutableDictionary<string, TemperatureInterval> PeakIntervals { get; init; } =
        ImmutableDictionary<string, TemperatureInterval>.Empty;

    internal double[] Grid(ThermalAxis axis)
    {
        if (EvaluationTemperatures is { } points)
        {
            if (EvaluationCount.HasValue || points.Length < 2)
                throw new ArgumentException("Choose an evaluation count or a mesh of at least two physical temperatures.");
            var x = points.Select(axis.ToUnit).ToArray();
            if (x[0] != 0 || x[^1] != 1 || x.Skip(1).Where((value, i) => value <= x[i]).Any())
                throw new ArgumentException("The readout mesh must increase strictly and span the survey window.");
            return x;
        }
        int n = EvaluationCount ?? 201;
        ArgumentOutOfRangeException.ThrowIfLessThan(n, 2);
        return Enumerable.Range(0, n).Select(i => i / (n - 1d)).ToArray();
    }
}

public sealed record FitObservation(double Temperature, double X, double Value, long Draws, string[] BatchIds);
public sealed record ThermalPeakMode(double TemperatureAtModeCoordinate, double LocationLo, double LocationHi,
    double SpanLeft, double SpanRight);
public sealed record IntervalReadout(PeakLocationReadout Unit, PeakLocationReadout Temperature);

public sealed record ThermalFitReceipt(int Version, string RunId, int Revision, string RevisionSha256, string GraphSha256, string DatasetId,
    string NodeOrderId, int SiteCount, int Q, string Expression, string Definition, ThermalFitSpec Request,
    SweepAnalysisConfig Analysis, ThermalAxis Axis, FitObservation[] Observations, double[] EvaluationTemperatures,
    double MeanArgmaxTemperature, double TemperatureAtMeanArgmaxCoordinate, double ArgmaxTemperatureLo,
    double ArgmaxTemperatureHi, ThermalPeakMode[] Modes, ImmutableDictionary<string, IntervalReadout> Peaks)
{
    public int TemperatureCount => Observations.Length;
    public int EvaluationCount => EvaluationTemperatures.Length;
}

/// <summary>The only fit boundary that joins Potts measurements to a regression posterior.</summary>
public sealed record ThermalProfileFit(SweepAnalysisResult Measurements, ThermalFitReceipt Receipt, FittedBarsModel Model,
    string ArchiveDirectory)
{
    public BarsResult Posterior => Model.Posterior;
    public static ThermalProfileFit Build(SweepArchive archive, SweepAnalysisConfig analysis, ThermalFitSpec request)
    {
        var measured = archive.AnalyzeWithSavedCuts(analysis);
        if (!measured.Series.TryGetValue(request.Response, out var series))
            throw new ArgumentException($"Unknown measured response '{request.Response}'.");
        var (lo, hi) = archive.InitialSurveyWindow();
        var axis = new ThermalAxis(lo, hi, request.Coordinate);
        var ids = archive.Measurements.Where(m => m.Task.Role == MeasurementRole.Sweep)
            .OrderBy(m => m.Task.Replica).ToLookup(m => m.Task.Temperature, m => m.BatchId);
        var rows = measured.Inputs.Select((row, i) => new FitObservation(row.Temperature, axis.ToUnit(row.Temperature),
            series.Values[i], row.Draws, ids[row.Temperature].ToArray())).ToArray();
        if (rows.Any(r => !double.IsFinite(r.Value))) throw new ArgumentException("The response contains non-finite values.");
        var mesh = request.Grid(axis);
        var intervals = request.PeakIntervals.ToDictionary(p => p.Key,
            p => (Lo: axis.ToUnit(p.Value.Minimum ?? lo), Hi: axis.ToUnit(p.Value.Maximum ?? hi)));
        if (intervals.Any(p => string.IsNullOrWhiteSpace(p.Key) || p.Value.Lo >= p.Value.Hi))
            throw new ArgumentException("Each named peak interval requires increasing bounds.");
        var model = request.Regression.Fit(rows.Select(r => r.X).ToArray(), rows.Select(r => r.Value).ToArray(), mesh);
        var fit = model.Posterior;
        var peaks = intervals.ToImmutableDictionary(p => p.Key, p => new IntervalReadout(
            PeakLocationReadout.InInterval(fit.Draws, p.Value.Lo, p.Value.Hi, x => x),
            PeakLocationReadout.InInterval(fit.Draws, p.Value.Lo, p.Value.Hi, axis.ToPhysical)));
        var locations = ArgmaxLocationSummary.Project(fit, axis.ToPhysical);
        var modes = fit.PeakModes.Select(m => new ThermalPeakMode(axis.ToPhysical(m.Location),
            axis.ToPhysical(m.LocationLo), axis.ToPhysical(m.LocationHi), axis.ToPhysical(m.SpanLeft),
            axis.ToPhysical(m.SpanRight))).ToArray();
        var manifest = archive.Manifest;
        var receipt = new ThermalFitReceipt(1, manifest.Run.RunId, archive.Revision, archive.RevisionSha256, manifest.Graph.Sha256,
            manifest.Run.DatasetId, manifest.Run.NodeOrderId, measured.SiteCount, measured.Q, series.Expression,
            series.Definition, request, measured.Config, axis, rows, request.EvaluationTemperatures ?? mesh.Select(axis.ToPhysical).ToArray(),
            locations.Mean, axis.ToPhysical(fit.Peak.LocationMean), locations.Lower, locations.Upper, modes, peaks);
        return new(measured, receipt, model, archive.DirectoryPath);
    }
}
