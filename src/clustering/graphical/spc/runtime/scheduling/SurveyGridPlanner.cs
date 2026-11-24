using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Linq;
using System.Text.Json.Serialization;
using Maths.Distributions;

namespace Clustering.Graphical.SPC.Runtime.Scheduling;

[JsonConverter(typeof(JsonStringEnumConverter<TemperatureCoordinate>))]
public enum TemperatureCoordinate { Log, Linear }

public sealed record TemperatureWindow(double Minimum, double Maximum)
{
    internal void Validate()
    {
        if (!(Minimum > 0 && Minimum <= Maximum && double.IsFinite(Maximum)))
            throw new ArgumentException("A survey window requires ordered, finite, positive temperatures.");
    }
}

/// <summary>Declared physical bounds and exact sampler anchors can differ in an older recording.</summary>
public sealed record SurveyGridDefinition(string Rule, string Basis, TemperatureWindow DeclaredWindow,
    TemperatureWindow Window, TemperatureCoordinate? Coordinate, bool IncludeWindowEndpoints = true)
{
    /// <summary>Extend the survey bounds while retaining the declared aliases of previously measured endpoints.</summary>
    internal SurveyGridDefinition Enclose(TemperatureWindow other)
    {
        double lo = Math.Min(Window.Minimum, other.Minimum);
        double hi = Math.Max(Window.Maximum, other.Maximum);
        if (lo == Window.Minimum && hi == Window.Maximum) return this;
        return this with { Window = new(lo, hi), DeclaredWindow = new(
            lo == Window.Minimum ? DeclaredWindow.Minimum : lo, hi == Window.Maximum ? DeclaredWindow.Maximum : hi) };
    }
}

public sealed record SurveyGap(double Left, double Right, int Intervals = 2);
public sealed record SurveyGridRequest(int? InitialCount = null, double? MaximumGapFraction = null,
    ImmutableArray<SurveyGap> SelectedGaps = default, TemperatureWindow? Window = null,
    bool? IncludeWindowEndpoints = null, int ReplicasPerNewTemperature = 1,
    ImmutableArray<double> ExplicitTemperatures = default, bool? BisectMeasuredGaps = null);
public sealed record MeasuredGridPoint(double Temperature, ImmutableArray<int> Replicas);
public sealed record SurveyReplica(double Temperature, int Replica);
public sealed record GridSubdivision(SurveyGap Gap, ImmutableArray<double> Interior)
{
    public bool Complete => Interior.Length == Gap.Intervals - 1;
}

public sealed record SurveyGridPreview(SurveyGridDefinition Grid, TemperatureWindow ActiveWindow, bool IncludeWindowEndpoints, SurveyGridRequest Request,
    ImmutableArray<MeasuredGridPoint> Reused, ImmutableArray<double> Proposed, ImmutableArray<GridSubdivision> Subdivisions)
{
    public bool Complete => Subdivisions.All(g => g.Complete);
}

/// <summary>Deterministic physical grid geometry. Identities of existing measurements are exact doubles.</summary>
public static class SurveyGridPlanner
{
    public static ImmutableArray<SurveyReplica> NextReplicas(SurveyGridPreview plan, IEnumerable<(double Temperature, int Count)> additions)
    {
        var measured = plan.Reused.ToDictionary(p => p.Temperature);
        var replicas = ImmutableArray.CreateBuilder<SurveyReplica>();
        foreach (var (t, count) in additions.OrderBy(a => a.Temperature))
        {
            if (count < 1 || !measured.Remove(t, out var point))
                throw new ArgumentException("Specify each measured temperature once with a positive additional replica count.");
            int last = point.Replicas.Max();
            for (int i = 0; i < count; i++) replicas.Add(new(t, checked(last + i + 1)));
        }
        return replicas.ToImmutable();
    }

    // Subtracting two large, nearly equal logarithms can erase a representable cold gap.
    private static double Width(double left, double right, TemperatureCoordinate coordinate) => coordinate switch
    {
        TemperatureCoordinate.Linear => right - left,
        TemperatureCoordinate.Log when right - left < left => SpecialFunctions.Log1p((right - left) / left),
        TemperatureCoordinate.Log when double.IsFinite(right / left) => Math.Log(right / left),
        TemperatureCoordinate.Log => Math.Log(right) - Math.Log(left),
        _ => throw new ArgumentOutOfRangeException(nameof(coordinate))
    };

    public static GridSubdivision Subdivide(SurveyGap gap, TemperatureCoordinate coordinate)
    {
        var (left, right, count) = gap;
        if (!(left > 0 && left < right && double.IsFinite(right)) || count < 1)
            throw new ArgumentException("A gap requires increasing positive finite flanks and at least one interval.");
        double width = Width(left, right, coordinate);
        long available = BitConverter.DoubleToInt64Bits(right) - BitConverter.DoubleToInt64Bits(left);
        if (count > available) return new(gap, []);
        var points = ImmutableArray.CreateBuilder<double>(count - 1);
        double previous = left;
        for (int j = 1; j < count; j++)
        {
            double delta = width * ((double)j / count);
            double point = coordinate switch
            {
                TemperatureCoordinate.Linear => left + delta,
                _ when right - left < left => left + left * SpecialFunctions.Expm1(delta),
                _ when double.IsFinite(right / left) => left * Math.Exp(delta),
                _ => Math.Exp(Math.Log(left) + delta)
            };
            if (point > previous && point < right)
            {
                points.Add(point);
                previous = point;
            }
        }
        return new(gap, points.ToImmutable());
    }

    public static double[] Initial(TemperatureWindow window, TemperatureCoordinate coordinate, int count)
    {
        window.Validate();
        ArgumentOutOfRangeException.ThrowIfLessThan(count, 1);
        if (count == 1 && window.Minimum == window.Maximum) return [window.Minimum];
        if (count == 1 || window.Minimum == window.Maximum)
            throw new ArgumentException("An endpoint-inclusive grid needs two distinct bounds or exactly one singleton point.");
        var split = Subdivide(new(window.Minimum, window.Maximum, count - 1), coordinate);
        if (!split.Complete) throw new ArgumentException($"Cannot represent {count} distinct temperatures in the requested window.");
        return [window.Minimum, .. split.Interior, window.Maximum];
    }

    public static SurveyGridPreview Preview(SurveyGridDefinition source, IEnumerable<MeasuredGridPoint> measurements,
        SurveyGridRequest request)
    {
        var coordinate = source.Coordinate ?? throw new ArgumentException("Declare a linear or log coordinate for this explicit grid.");
        // A singleton can be the historical "take the lower bound" rule over a wider declared range.
        // Its unvisited upper bound is a real expansion if requested, never an alias for the one measurement.
        bool pairedFlanks = source.Window.Minimum != source.Window.Maximum;
        var window = request.Window is { } bounds ? new TemperatureWindow(
            bounds.Minimum == source.DeclaredWindow.Minimum ? source.Window.Minimum : bounds.Minimum,
            pairedFlanks && bounds.Maximum == source.DeclaredWindow.Maximum ? source.Window.Maximum : bounds.Maximum) : source.Window;
        window.Validate();
        bool endpoints = request.IncludeWindowEndpoints ?? source.IncludeWindowEndpoints;
        var selected = request.SelectedGaps.IsDefault ? ImmutableArray<SurveyGap>.Empty : request.SelectedGaps;
        var explicitPoints = request.ExplicitTemperatures.IsDefault ? ImmutableArray<double>.Empty : request.ExplicitTemperatures;
        request = request with { SelectedGaps = selected, ExplicitTemperatures = explicitPoints };
        if (request.ReplicasPerNewTemperature < 1 ||
            (request.InitialCount.HasValue ? 1 : 0) + (request.MaximumGapFraction.HasValue ? 1 : 0) +
            (selected.IsEmpty ? 0 : 1) + (explicitPoints.IsEmpty ? 0 : 1) > 1)
            throw new ArgumentException("Select one spacing rule and a positive replica count.");
        var reused = measurements.Where(p => p.Temperature >= window.Minimum && p.Temperature <= window.Maximum)
            .GroupBy(p => p.Temperature).OrderBy(group => group.Key)
            .Select(group => new MeasuredGridPoint(group.Key, group.SelectMany(p => p.Replicas).Distinct().Order().ToImmutableArray()))
            .ToImmutableArray();
        var measured = reused.Select(p => p.Temperature).ToHashSet();
        var proposed = new SortedSet<double>();
        void Propose(double t) { if (!measured.Contains(t)) proposed.Add(t); }
        if (endpoints) { Propose(window.Minimum); Propose(window.Maximum); }
        var splits = ImmutableArray.CreateBuilder<GridSubdivision>();
        void Split(SurveyGap gap)
        {
            var split = Subdivide(gap, coordinate);
            splits.Add(split);
            foreach (double t in split.Interior) Propose(t);
        }
        if (request.InitialCount is { } count)
        {
            if (count < 1 || (window.Minimum == window.Maximum && count != 1) ||
                (endpoints && window.Minimum < window.Maximum && count == 1))
                throw new ArgumentException("A singleton window takes one point. A wider window takes at least two.");
            if (window.Minimum == window.Maximum) Propose(window.Minimum);
            else Split(new(window.Minimum, window.Maximum, endpoints ? count - 1 : checked(count + 1)));
        }
        else if (!explicitPoints.IsEmpty)
        {
            foreach (double t in explicitPoints)
            {
                if (!(t >= window.Minimum && t <= window.Maximum))
                    throw new ArgumentException("An explicitly requested temperature lies outside the active window.");
                Propose(t);
            }
        }
        else if (!selected.IsEmpty)
        {
            var axis = reused.Select(p => p.Temperature).ToArray();
            var seen = new HashSet<double>();
            foreach (var gap in selected.OrderBy(g => g.Left))
            {
                int i = Array.BinarySearch(axis, gap.Left);
                if (i < 0 || i + 1 == axis.Length || axis[i + 1] != gap.Right || !seen.Add(gap.Left))
                    throw new ArgumentException("Select each gap once by two adjacent measured temperatures in the active window.");
                Split(gap);
            }
        }
        else if (request.MaximumGapFraction.HasValue || request.BisectMeasuredGaps != false)
        {
            double? fraction = request.MaximumGapFraction;
            if (fraction.HasValue && !(fraction > 0 && fraction <= 1))
                throw new ArgumentException("The maximum gap fraction must be in (0,1].");
            double span = Width(window.Minimum, window.Maximum, coordinate);
            var flanks = fraction.HasValue ? measured.Append(window.Minimum).Append(window.Maximum).Distinct().Order().ToArray()
                : reused.Select(p => p.Temperature).ToArray();
            for (int i = 1; i < flanks.Length; i++)
            {
                int k = 2;
                if (fraction is { } f)
                {
                    double ratio = (Width(flanks[i - 1], flanks[i], coordinate) / span) / f;
                    // A grid mapped to physical doubles and back can straddle an integer by a few ulps.
                    double nearest = Math.Round(ratio);
                    if (Math.Abs(ratio - nearest) <= 32 * (Math.BitIncrement(ratio) - ratio)) ratio = nearest;
                    k = checked((int)Math.Ceiling(ratio));
                }
                if (k > 1) Split(new(flanks[i - 1], flanks[i], k));
            }
        }
        return new(source, window, endpoints, request, reused, proposed.ToImmutableArray(), splits.ToImmutable());
    }
}
