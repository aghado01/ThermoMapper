using System;
using System.Collections.Immutable;
using System.Linq;
using System.Text.Json;
using Archivory.Jso;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Runtime.Scheduling;

namespace UserRepl.Commands;

internal static class SpcGridCommand
{
    public static int Run(string[] args)
    {
        try
        {
            if (args.Any(a => a is "--help" or "-h"))
            {
                Console.WriteLine("""
                    UserRepl spc-grid --run-dir <run or archive> [--revision N] [spacing options]
                    UserRepl spc-grid --config <spc-preset.json> [--temperatures <spec>] [spacing options]
                    UserRepl spc-grid --window <Tmin,Tmax> --coordinate <log|linear> --count N
                    Spacing options (choose one):
                      --bisect                 Bisect adjacent measured locations (default for saved runs)
                      --count N                Uniform grid of N temperatures
                      --max-gap-fraction f     Maximum gap as a fraction of the active coordinate width
                      --gap left,right[,k]     Subdivide one measured gap into k intervals (default 2, repeatable)
                    --window Tmin,Tmax         Override the recorded window for this preview
                    --coordinate log|linear    Declare a missing interpolation coordinate
                    --no-endpoints             Disable automatic endpoint proposals
                    --replicas N               Replicas requested per proposed new temperature
                    --add-replica T[,count]    Additional independent replicas at a measured T (repeatable)
                    --output file.json         Write a new receipt (default: JSON on stdout)
                    """);
                return 0;
            }
            string? directory = null, config = null, spec = null, output = null;
            int? revision = null, replicas = null, count = null;
            double? fraction = null;
            TemperatureWindow? window = null;
            TemperatureCoordinate? coordinate = null;
            bool? endpoints = null;
            bool bisect = false;
            var gaps = ImmutableArray.CreateBuilder<SurveyGap>();
            var additions = ImmutableArray.CreateBuilder<(double Temperature, int Count)>();
            for (int i = 0; i < args.Length; i++)
            {
                string flag = args[i];
                string Value() => GraphRun.RequireValue(++i < args.Length ? args[i] : null, flag);
                switch (flag)
                {
                    case "--run-dir": directory = Value(); break;
                    case "--config": config = Value(); break;
                    case "--temperatures": spec = Value(); break;
                    case "--output": output = Value(); break;
                    case "--revision": revision = GraphRun.ParseInt(Value()); break;
                    case "--replicas": replicas = GraphRun.ParseInt(Value()); break;
                    case "--count": count = GraphRun.ParseInt(Value()); break;
                    case "--coordinate": coordinate = TemperatureGridSpec.ParseCoordinate(Value()); break;
                    case "--max-gap-fraction": fraction = GraphRun.ParseDouble(Value()); break;
                    case "--bisect": bisect = true; break;
                    case "--no-endpoints": endpoints = false; break;
                    case "--add-replica":
                        var extra = Value().Split(',');
                        if (extra.Length > 2) throw new ArgumentException("Use --add-replica T[,count].");
                        additions.Add((GraphRun.ParseDouble(extra[0]), extra.Length == 2 ? GraphRun.ParseInt(extra[1]) : 1));
                        break;
                    case "--window":
                        if (Value().Split(',') is not [var lo, var hi]) throw new ArgumentException("Use --window Tmin,Tmax.");
                        window = new(GraphRun.ParseDouble(lo), GraphRun.ParseDouble(hi));
                        break;
                    case "--gap":
                        var flanks = Value().Split(',');
                        if (flanks.Length is < 2 or > 3) throw new ArgumentException("Use --gap left,right[,k].");
                        gaps.Add(new(GraphRun.ParseDouble(flanks[0]), GraphRun.ParseDouble(flanks[1]),
                            flanks.Length == 3 ? GraphRun.ParseInt(flanks[2]) : 2));
                        break;
                    default: throw new ArgumentException($"Unknown spc-grid option '{flag}'.");
                }
            }
            if ((directory != null && config != null) || (revision.HasValue && directory == null) || (spec != null && config == null))
                throw new ArgumentException("Use one grid source. --revision requires --run-dir and --temperatures requires --config.");
            bool spacingRequested = count.HasValue || fraction.HasValue || gaps.Count > 0;
            if (bisect && spacingRequested) throw new ArgumentException("Choose one spacing rule.");

            SavedSurveyGrid? saved = null;
            SurveyGridDefinition grid;
            string? graphSha = null;
            ImmutableArray<double> explicitTemperatures = [];
            if (directory != null)
            {
                saved = SavedSurveyGrid.Open(directory, revision);
                grid = saved.Definition;
                graphSha = saved.GraphSha256;
                replicas ??= saved.Replicas;
            }
            else if (config != null)
            {
                var options = new SpcCommand.Options();
                SpcPreset.Load(config).ApplyTo(options);
                options.TemperaturesSpec = spec ?? options.TemperaturesSpec;
                var dataset = GraphRun.LoadDataset(options, Console.Error);
                var graph = GraphRun.CompileGraph(dataset, GraphRun.BuildGraphConfig(options), GraphRun.DistanceMetric(options));
                graphSha = GraphConstructionPersistence.ComputeGraphFingerprint(graph.Graph);
                var resolved = SpcCommand.ResolveTemperatureGrid(options, graph.Graph, graph.Resolved);
                grid = resolved.Definition;
                replicas ??= options.Replicas;
                if (!spacingRequested && !bisect)
                {
                    if (resolved.Uniform) count = resolved.Temperatures.Length;
                    else explicitTemperatures = resolved.Temperatures.ToImmutableArray();
                }
            }
            else
            {
                if (window == null || !spacingRequested)
                    throw new ArgumentException("An initial preview requires a preset or an explicit window and spacing rule.");
                grid = new("explicit-window", "explicit", window, window, coordinate);
            }
            if ((bisect || gaps.Count > 0 || additions.Count > 0) && saved == null)
                throw new ArgumentException("Selecting measured gaps or additional replicas requires a saved survey.");
            if (coordinate.HasValue && grid.Coordinate.HasValue && coordinate != grid.Coordinate)
                throw new ArgumentException($"This grid declares {grid.Coordinate} interpolation.");
            grid = grid with { Coordinate = grid.Coordinate ?? coordinate };
            var plan = SurveyGridPlanner.Preview(grid, saved?.Points ?? [], new(count, fraction, gaps.ToImmutable(), window,
                endpoints, replicas ?? 1, explicitTemperatures, additions.Count > 0 && !bisect && !spacingRequested ? false : null));
            string Coverage(double t) => plan.Reused.Any(p => p.Temperature == t) ? "measured" :
                saved?.Legacy == true && (t == grid.Window.Minimum || t == grid.Window.Maximum) ? "unknown" : "unmeasured";
            var receipt = new SurveyGridReceipt(saved?.RunId, saved?.Revision, saved?.RevisionSha256, graphSha,
                Coverage(plan.ActiveWindow.Minimum), Coverage(plan.ActiveWindow.Maximum), plan, SurveyGridPlanner.NextReplicas(plan, additions));
            if (output == null) Console.WriteLine(JsonSerializer.Serialize(receipt, RunManifest.JsonOptions));
            else
            {
                new JsonArtifactWriter(RunManifest.JsonOptions).WriteDocumentToFile(receipt, output, overwrite: false);
                Console.WriteLine($"{plan.Reused.Length} measured temperatures reused, {plan.Proposed.Length} new temperatures, " +
                    $"{receipt.AdditionalReplicas!.Value.Length} additional replicas at measured temperatures. Receipt: {output}");
            }
            return 0;
        }
        catch (Exception ex) { Console.Error.WriteLine(ex.Message); return 1; }
    }
}
