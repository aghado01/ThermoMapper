using System;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Text.Json;
using Archivory;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Runtime.Execution;
using UserRepl.Commands;
using Xunit;

namespace VizCore.Tests;

public sealed class SweepAnalysisCommandTests : IDisposable
{
    private readonly DirectoryInfo _root = Directory.CreateTempSubdirectory("spc-command-");
    private string Dataset => Path.Combine(_root.FullName, "points.csv");
    private const string Analysis = """
        { "partitions": { "cores": { "threshold": { "greater_than": 0.5 } } },
          "analysis": { "series": { "variance": "chi_m * T / N", "thermal_axis": "T" },
                        "cluster_sizes": { "partition": "cores", "take": 5 } } }
        """;
    public void Dispose() => _root.Delete(true);

    private string Request(string json)
    {
        string path = Path.Combine(_root.FullName, "request.json");
        File.WriteAllText(path, json);
        return path;
    }

    private string Run(params string[] options)
    {
        File.WriteAllLines(Dataset, ["0,0,0", "0,1,0", "1,0,0", "4,4,1", "4,5,1", "5,4,1"]);
        Assert.Equal(0, SpcCommand.Run(["--dataset-file", Dataset, "--no-header", "--label-column", "2",
            "--base-dir", _root.FullName, "--run-name", "survey", "--k", "3", "--seed", "42",
            "--temperatures", "0.01,0.15,0.3", "--sweep", "burnin=2,cycles=8",
            "--equilibrium", "burnin=3,cycles=11", "--replicas", "2", ..options]));
        return Directory.GetDirectories(Path.Combine(_root.FullName, "survey")).Single();
    }

    [Fact]
    public void LiveAndReopenedAnalysisAgreeAndSavedRanksNeedOnlyLabels()
    {
        string run = Run("--analysis", Request(Analysis), "--analyzer-series", "thermal_axis");
        var manifest = RunManifest.ReadFrom(run);
        Assert.Equal("T", manifest.Sweep!.AnalyzerInput!.Expression);
        Assert.False(manifest.Sweep.PeripheralCapture);
        Assert.True(manifest.Sweep.Retention!.Value.CoMembership);
        string archiveDir = Path.Combine(run, manifest.Output.SweepArchive!);
        var archive = SweepArchive.Open(archiveDir);
        Assert.Equal(ChunkCompression.Brotli, archive.Manifest.Run.CheckpointEncoding!.Codec);
        Assert.Equal(manifest.Output.CheckpointEncoding, archive.Manifest.Run.CheckpointEncoding);
        using (var header = new BinaryReader(File.OpenRead(Path.Combine(archiveDir, archive.Measurements[0].Checkpoint.Path))))
        {
            Assert.Equal(0x58435053u, header.ReadUInt32());
            Assert.Equal(13, header.ReadInt32());
        }
        Assert.Equal(2, archive.Revision);
        var eq = Assert.Single(archive.Measurements.Where(m => m.Task.Role == MeasurementRole.Equilibrium));
        Assert.Equal(0.3, eq.Task.Temperature);
        Assert.All(archive.Measurements, m => Assert.NotNull(m.Task.Seed));
        Assert.Equal(7, Directory.GetFiles(run, "*.spcx", SearchOption.AllDirectories).Length);
        string products = Path.Combine(run, "analysis");
        var live = Directory.GetDirectories(products).Single();
        Assert.Equal(4, File.ReadAllLines(Path.Combine(live, "sweep.csv")).Length);
        Assert.All(File.ReadLines(Path.Combine(live, "sweep.csv")).Skip(1), row => Assert.Equal("16", row.Split(',')[1]));
        Assert.Equal(19, File.ReadLines(Path.Combine(live, "memberships.csv")).Count());
        File.Delete(Dataset);
        Assert.Equal(0, ExtractCommand.Run(["--run-dir", run]));
        string replay = Directory.GetDirectories(products).Single(p => p != live);
        foreach (string file in new[] { "sweep.csv", "memberships.csv", "sweep.svg", "sweep_log.svg" })
            Assert.Equal(File.ReadAllText(Path.Combine(live, file)), File.ReadAllText(Path.Combine(replay, file)));
        // A different cut uses retained counts; changing the threshold must leave the original result readable.
        var changed = Request(Analysis.Replace("0.5", "1.0", StringComparison.Ordinal));
        Assert.Equal(0, ExtractCommand.Run(["--run-dir", run, "--analysis", changed]));
        var recut = Directory.GetDirectories(products).Except([live, replay]).Single();
        Assert.Contains("1,1,1,1,1", File.ReadAllText(Path.Combine(recut, "sweep.csv")));
        File.Delete(Path.Combine(archiveDir, archive.Manifest.Graph.Path));
        foreach (var row in archive.Measurements) File.Delete(Path.Combine(archiveDir, row.Checkpoint.Path));
        string ranks = Request("""{ "analysis": { "series": { "per_site": "chi_m/N" }, "cluster_sizes": { "partition": "cores", "take": 3 } } }""");
        Assert.Equal(0, ExtractCommand.Run(["--run-dir", archiveDir, "--revision", "1", "--analysis", ranks]));
        string ranked = Directory.GetDirectories(Path.Combine(archiveDir, "analysis")).Single();
        Assert.EndsWith("rank_3", File.ReadLines(Path.Combine(ranked, "sweep.csv")).First());
        Assert.Equal(File.ReadAllText(Path.Combine(live, "memberships.csv")), File.ReadAllText(Path.Combine(ranked, "memberships.csv")));
        using var receipt = JsonDocument.Parse(File.ReadAllText(Path.Combine(ranked, "analysis.json")));
        Assert.Equal(1, receipt.RootElement.GetProperty("revision").GetInt32());
        Assert.Equal(1, ExtractCommand.Run(["--run-dir", run, "--analysis", Request(Analysis.Replace("0.5", "0.9"))]));
    }

    [Fact]
    public void OrdinaryCheckpointsKeepTheChosenInputAndSupportPartialScalarReplay()
    {
        string preset = Request("""{ "checkpoint_encoding": { "codec": "gzip", "level": "optimal" } }""");
        string run = Run("--susceptibility", "fk-reduced", "--config", preset, "--checkpoint-codec", "raw");
        var manifest = RunManifest.ReadFrom(run);
        Assert.Equal(ChunkCompression.Raw, manifest.Output.CheckpointEncoding!.Codec);
        Assert.Equal(CompressionLevel.Optimal, manifest.Output.CheckpointEncoding.Level);
        using (var header = new BinaryReader(File.OpenRead(Directory.GetFiles(Path.Combine(run, "checkpoints"), "*.spcx").First())))
        {
            Assert.Equal(0x58435053u, header.ReadUInt32());
            Assert.Equal(13, header.ReadInt32());
            header.BaseStream.Position = 32; // First block of the final spin vector
            Assert.Equal((byte)ChunkCompression.Raw, header.ReadByte());
        }
        Assert.Null(manifest.Output.SweepArchive);
        Assert.Equal("chi_fk_reduced", manifest.Sweep!.AnalyzerInput!.Expression);
        string profile = Path.Combine(run, "csv", "spc_sweep.csv");
        string criteria = Path.Combine(run, "csv", "spc_criteria.csv");
        string before = File.ReadAllText(profile);
        string beforeCriteria = File.ReadAllText(criteria);
        Assert.Equal(0, ExtractCommand.Run(["--run-dir", run]));
        Assert.Equal(before, File.ReadAllText(profile));
        Assert.Equal(beforeCriteria, File.ReadAllText(criteria));
        File.Delete(Dataset);
        File.Delete(Path.Combine(run, "checkpoints", SpcExecutor.GetCheckpointFileName(0.01, 1, 0)));
        Assert.Throws<FileNotFoundException>(() => SavedSweep.Open(run));
        string request = Request("""{ "analysis": { "series": { "variance": "chi_m*T/N" } } }""");
        Assert.Equal(0, ExtractCommand.Run(["--run-dir", run, "--analysis", request]));
        var result = Directory.GetDirectories(Path.Combine(run, "analysis")).Single();
        var rows = File.ReadAllLines(Path.Combine(result, "sweep.csv"));
        Assert.Equal(new[] { "8", "16", "16" }, rows.Skip(1).Select(line => line.Split(',')[1]));
        Assert.False(File.Exists(Path.Combine(result, "memberships.csv")));
    }
}
