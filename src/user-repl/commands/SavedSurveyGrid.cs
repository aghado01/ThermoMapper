using System;
using System.Collections.Immutable;
using System.IO;
using System.Linq;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Runtime.Scheduling;

namespace UserRepl.Commands;

/// <summary>Resolve scheduling provenance independently of the fit coordinate and its evaluation mesh.</summary>
internal sealed record SavedSurveyGrid(SurveyGridDefinition Definition, ImmutableArray<MeasuredGridPoint> Points,
    string RunId, int? Revision, string? RevisionSha256, string? GraphSha256, int Replicas, bool Legacy)
{
    internal SweepArchive? Archive { get; init; }
    internal SurveySamplingSpec? RunManifestSampling { get; init; }
    public static SavedSurveyGrid Open(string path, int? revision)
    {
        string directory = Path.TrimEndingDirectorySeparator(Path.GetFullPath(path));
        RunManifest? manifest = null;
        SweepArchive? archive = null;
        if (File.Exists(Path.Combine(directory, "archive.json")))
        {
            string? parent = Path.GetDirectoryName(directory);
            if (parent != null && File.Exists(Path.Combine(parent, "manifest.json")))
            {
                var outer = RunManifest.ReadFrom(parent);
                if (outer.Output.SweepArchive == Path.GetFileName(directory))
                {
                    manifest = outer;
                    archive = SavedSweep.OpenArchive(parent, outer, revision);
                }
            }
            archive ??= SweepArchive.Open(directory, revision);
        }
        else
        {
            manifest = RunManifest.ReadFrom(directory);
            if (manifest.Output.SweepArchive != null) archive = SavedSweep.OpenArchive(directory, manifest, revision);
        }

        var sweep = manifest?.Sweep;
        if (archive != null)
        {
            if (archive.Revision < 1) throw new InvalidDataException("Select a published survey revision.");
            var typed = archive.RecordedGrid ?? sweep?.Grid;
            var definition = typed ?? RecoverDefinition(sweep, archive.SurveyWindow());
            var points = archive.MeasuredGrid();
            return new(definition, points, archive.Manifest.Run.RunId, archive.Revision, archive.RevisionSha256,
                archive.Manifest.Graph.Sha256, archive.Plan?.Refinement?.Request.ReplicasPerNewTemperature ??
                    sweep?.Replicas ?? points.Select(p => p.Replicas.Length).DefaultIfEmpty(1).Max(), typed == null)
            {
                Archive = archive,
                RunManifestSampling = sweep == null ? null : new(sweep.SweepBudget, sweep.BaseSeed)
            };
        }
        if (revision != null) throw new ArgumentException("A checkpoint-only run has no numbered revisions.");
        if (sweep == null) throw new InvalidDataException("The manifest must describe an SPC sweep.");
        string checkpoints = SavedSweep.CheckpointDirectory(manifest!, directory);
        var scheduled = SavedSweep.RecordedTemperatures(sweep, checkpoints);
        var measured = SavedSweep.ReadGroups(sweep, checkpoints, false, scheduled)
            .Select(g => new MeasuredGridPoint(g[0].Temperature, g.Select(a => a.ReplicaIndex).Order().ToImmutableArray())).ToImmutableArray();
        return new(sweep.Grid ?? RecoverDefinition(sweep, new(scheduled.Min(), scheduled.Max())), measured,
            manifest!.Identity?.Family + "/" + Path.GetFileName(manifest.Output.RunDirectory),
            null, null, sweep.GraphSha256, sweep.Replicas, sweep.Grid == null);
    }

    private static SurveyGridDefinition RecoverDefinition(SweepSpec? sweep, TemperatureWindow anchors)
    {
        string rule = sweep?.TemperaturesSpec?.Trim() ?? "unrecorded";
        var parts = rule.Split(':', 2);
        string mode = parts[0].Trim().ToLowerInvariant();
        var declared = anchors;
        string? spacing = mode is "linspace" or "logspace" ? rule : sweep?.TemperaturesResolved;
        if (spacing?.Split(':', 2) is [var spacingMode, var body] &&
            spacingMode.Trim().ToLowerInvariant() is "linspace" or "logspace")
        {
            var (lo, hi, _) = TemperatureGridSpec.SpacingParameters(body, spacingMode.Trim().ToLowerInvariant());
            declared = new(lo, hi);
        }
        // A migrated archive may contain just the measured middle of the declared schedule.
        // Recover the scheduled flanks before assigning endpoint coverage to any measurements.
        string? recorded = sweep?.TemperaturesResolved ?? sweep?.TemperaturesSpec;
        if (!string.IsNullOrWhiteSpace(recorded) && recorded.Trim().ToLowerInvariant() is not ("auto" or "span"))
        {
            var scheduled = TemperatureGridSpec.Parse(recorded);
            bool roundedAuto = mode == "auto" && recorded.StartsWith("logspace:", StringComparison.OrdinalIgnoreCase);
            double Anchor(double planned, double literal, double observed) =>
                observed == literal || observed == planned ||
                (roundedAuto && Math.Abs(observed / planned - 1) <= 5.1e-6) ? observed : planned;
            if (spacing?.Contains(':') != true) declared = new(scheduled.Min(), scheduled.Max());
            anchors = new(Anchor(scheduled.Min(), declared.Minimum, anchors.Minimum),
                Anchor(scheduled.Max(), declared.Maximum, anchors.Maximum));
        }
        TemperatureCoordinate? coordinate = mode switch {
            "linspace" => TemperatureCoordinate.Linear, "logspace" or "auto" or "span" => TemperatureCoordinate.Log, _ => null };
        return new(rule, sweep?.TemperatureBasis ?? "unrecorded", declared, anchors, coordinate);
    }
}
