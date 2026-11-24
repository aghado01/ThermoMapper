using System;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Threading;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;

namespace UserRepl.Commands;

internal static class SpcAcquireCommand
{
    public static int Run(string[] args)
    {
        try
        {
            if (args.Any(a => a is "--help" or "-h"))
            {
                Console.WriteLine("""
                    UserRepl spc-acquire --run-dir <run or archive> --plan <spc-grid receipt.json>
                        [--sweep burnin=N,cycles=N] [--seed N] [--workers N]
                    Uses the recorded graph, retention and survey settings. Repeat the command to resume.
                    Use extract --revision N --bars-fit <request.json> to fit a published revision.
                    """);
                return 0;
            }
            string? directory = null, file = null;
            int? seed = null, workers = null;
            RunBudget? budget = null;
            for (int i = 0; i < args.Length; i++)
            {
                string flag = args[i];
                string value = GraphRun.RequireValue(++i < args.Length ? args[i] : null, flag);
                switch (flag)
                {
                    case "--run-dir": directory = value; break;
                    case "--plan": file = value; break;
                    case "--seed": seed = GraphRun.ParseInt(value); break;
                    case "--workers": workers = GraphRun.ParseInt(value); break;
                    case "--sweep": budget = SpcCommand.ParseRunBudget(value, flag); break;
                    default: throw new ArgumentException($"Unknown spc-acquire option '{flag}'.");
                }
            }
            if (directory == null || file == null || workers < 1) throw new ArgumentException("Supply --run-dir, --plan and a positive worker count if specified.");
            using var stream = File.OpenRead(file);
            var receipt = JsonSerializer.Deserialize<SurveyGridReceipt>(stream, RunManifest.JsonOptions);
            if (receipt?.BaseRevision is not > 0) throw new InvalidDataException("Acquisition requires a preview of a published revision.");
            var saved = SavedSurveyGrid.Open(directory, receipt.BaseRevision);
            var basis = saved.Archive ?? throw new InvalidDataException("The run has no published sweep archive.");
            if (saved.Definition.Rule != "unrecorded" &&
                receipt.Plan.Grid != (saved.Definition with { Coordinate = saved.Definition.Coordinate ?? receipt.Plan.Grid.Coordinate }))
                throw new InvalidDataException("The receipt differs from the recorded grid definition.");
            using var stop = new CancellationTokenSource();
            ConsoleCancelEventHandler cancel = (_, e) => { e.Cancel = true; stop.Cancel(); };
            Console.CancelKeyPress += cancel;
            try
            {
                var result = SurveyRefinement.Acquire(basis, receipt, new(budget, seed, new() { MaxWorkers = workers }, saved.RunManifestSampling),
                    stop.Token);
                Console.WriteLine($"Revision {result.Archive.Revision} ({result.Archive.RevisionSha256}), " +
                    $"{result.ExecutedTasks} of {result.PlannedTasks} survey tasks executed.");
            }
            finally { Console.CancelKeyPress -= cancel; }
            return 0;
        }
        catch (OperationCanceledException) { Console.Error.WriteLine("Survey interrupted. Repeat the acquisition to resume."); return 130; }
        catch (Exception ex) { Console.Error.WriteLine(ex.Message); return 1; }
    }
}
