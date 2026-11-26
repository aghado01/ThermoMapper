using System;
using System.Collections.Generic;
using System.Linq;

namespace UserRepl.Commands;

internal static class SpcCommandHelp
{
    public static void PrintHelp()
    {
        Console.WriteLine("Usage: userrepl spc --dataset <generator> [options]");
        Console.WriteLine("       userrepl spc --dataset-file <path> [options]");
        Console.WriteLine("       userrepl spc --config <preset.json> [options]");
        Console.WriteLine();
        Console.WriteLine("Presets:");
        Console.WriteLine("  --config <path>               Load a JSON preset. Pre-applied before other flags");
        Console.WriteLine("                                so any CLI flag passed alongside --config overrides");
        Console.WriteLine("                                the corresponding preset entry. Multiple --config");
        Console.WriteLine("                                files stack in argv order (later wins).");
        Console.WriteLine();
        GraphRun.PrintHelp(new SpcCommand.Options());
        Console.WriteLine("SPC output:");
        Console.WriteLine("  --analysis <file>             Archive the sweep and export the requested series, cuts and ranks.");
        Console.WriteLine("  --analyzer-series <name>      Use this named analysis.series entry to select the equilibrium temperature.");
        Console.WriteLine("  --no-guid                     Don't append a GUID to the run folder");
        Console.WriteLine("  --checkpoint-dir <path>       Persist per-task .spcx here for resume.");
        Console.WriteLine("  --checkpoint-codec <codec>    Dense SPCX blocks: brotli (default), gzip, or raw.");
        Console.WriteLine("                                Analysis runs use <runDir>/sweep-archive. Pointing at an");
        Console.WriteLine("                                existing dir resumes any completed work.");
        Console.WriteLine();
        Console.WriteLine("Schedule:");
        Console.WriteLine("  --schedule <fixed-grid>              Default: fixed-grid (adaptive is parked)");
        Console.WriteLine("  --survey-only                        Publish the fixed-grid survey and its requested readouts");
        Console.WriteLine("  --bars-fit <file>                    Fit a named measured response with a thermal BARS request");
        Console.WriteLine("  --temperatures <spec>                Required for fixed-grid. Formats:");
        Console.WriteLine("                                         auto[:count] (graph bracket, default 48 levels)");
        Console.WriteLine("                                         span[:count] (first break to last melt; bottom follows --min-cluster-size)");
        Console.WriteLine("                                         linspace:Tmin,Tmax,N");
        Console.WriteLine("                                         logspace:Tmin,Tmax,N");
        Console.WriteLine("                                         0.01,0.05,0.1,0.5  (explicit list)");
        Console.WriteLine("  --grid-coordinate <log|linear>       Interpolation coordinate for refining an explicit list");
        Console.WriteLine("  --replicas <int>                     Independent replicas per T (default: 1)");
        Console.WriteLine("  --sweep burnin=N,cycles=N            Sweep-probe budget (default: burnin=200,cycles=1000)");
        Console.WriteLine("  --equilibrium burnin=N,cycles=N      Equilibrium-pass budget (default: burnin=1000,cycles=5000)");
        Console.WriteLine("  --accumulation <spec>                What to collect beyond the scalar sums, the size histogram");
        Console.WriteLine("                                       and the per-draw record (default: none)");
        Console.WriteLine("                                         none | affinities | alignments | comembership");
        Console.WriteLine("                                         | cluster-size-landscape | order-landscape");
        Console.WriteLine("                                         | burnin-trace | exact-cluster-size-histogram");
        Console.WriteLine("                                         | partitions=K | spins=K  (every K-th draw's FK partition");
        Console.WriteLine("                                           or spins; thin to about one per autocorrelation time)");
        Console.WriteLine("                                         or comma-joined, e.g. affinities,alignments,comembership");
        Console.WriteLine("  --q <int>                            Potts q (number of colors; default: 20)");
        Console.WriteLine();
        Console.WriteLine("Profile analyzer + cut:");
        Console.WriteLine("  --analyzer <chi-peak>                             Default: chi-peak");
        Console.WriteLine("  --susceptibility <fk-cluster|fk-reduced|magnetization>  Peak-driver χ; default: fk-cluster");
        Console.WriteLine("                                                    (all three always emitted as profile channels)");
        Console.WriteLine("  --partition-strategy <co-membership|spin-agreement|bond-frequency>  Default: co-membership");
        Console.WriteLine("  --peripheral-capture                              Union each node with its max-G neighbor");
        Console.WriteLine("                                                    post-threshold (Domany1999 step 2).");
        Console.WriteLine("                                                    Defaults to off for the chosen-temperature cut.");
        Console.WriteLine("  --hierarchical-strategy <none|blatt>              Opt-in cross-T partition tree.");
        Console.WriteLine("                                                    'blatt' detects pseudo-transitions on");
        Console.WriteLine("                                                    χ_m, cuts at each stable phase, and");
        Console.WriteLine("                                                    writes partition_hierarchy.json.");
        Console.WriteLine("  --theta <double>                                  Cut threshold (default: 0.5)");
        Console.WriteLine();
        Console.WriteLine("T-stack resolver (post-sweep; resolves the whole stack, not one cut; off by default):");
        Console.WriteLine("  --resolver <none|thermal-eom|hierarchy|lineage>   thermal-eom: merge tree from per-edge G(T)");
        Console.WriteLine("                                                    hierarchy:   Blatt/Domany dendrogram-across-T");
        Console.WriteLine("                                                    lineage:     read lineages by persistence");
        Console.WriteLine("                                                    thermal-eom/hierarchy need --accumulation");
        Console.WriteLine("                                                    comembership,cluster-size-landscape;");
        Console.WriteLine("                                                    lineage needs only comembership.");
        Console.WriteLine("  --min-cluster-size <int>                          Selection floor (default: 1)");
        Console.WriteLine("  --lineage-split-share <float>                     Second successor's share that ends a lineage (default: 0.10)");
        Console.WriteLine("  --lineage-representative <largest|midpoint|least-decided>  The level standing for a lineage (default: largest)");
        Console.WriteLine("  --lineage-temperature <float>                     Read the lineages alive at this T, over the full grid");
        Console.WriteLine("                                                    (default: the longest-lived on each branch, in the SP window)");
        Console.WriteLine("  --periphery <none|ascend>                         Complete abstains by modal ascent (default: none)");
        Console.WriteLine();
        Console.WriteLine("  --help, -h                    Show this help text");
    }

    public static void PrintGeneratorList()
    {
        Console.WriteLine("Available synthetic generators:");
        foreach (var g in SpcUserSession.ListAvailableSyntheticGenerators())
        {
            Console.WriteLine($"- {g.GeneratorName}");
            if (!string.IsNullOrWhiteSpace(g.Description))
                Console.WriteLine($"    {g.Description}");
        }
    }

    public static void PrintGeneratorSchema(string generatorName)
    {
        var g = SpcUserSession.ListAvailableSyntheticGenerators()
            .FirstOrDefault(d => string.Equals(d.GeneratorName, generatorName, StringComparison.OrdinalIgnoreCase));
        if (g is null)
            throw new ArgumentException($"Unknown generator '{generatorName}'.", nameof(generatorName));

        Console.WriteLine($"Generator: {g.GeneratorName}");
        if (!string.IsNullOrWhiteSpace(g.Description)) Console.WriteLine(g.Description);
        Console.WriteLine("Parameters:");
        foreach (var p in g.Parameters)
        {
            string def = p.DefaultValue is null ? "" : $" [default={p.DefaultValue}]";
            string opt = p.IsOptional ? " (optional)" : "";
            string desc = string.IsNullOrWhiteSpace(p.Description) ? "" : $" - {p.Description}";
            Console.WriteLine($"  {p.Name}: {p.TypeName}{opt}{def}{desc}");
        }
    }
}
