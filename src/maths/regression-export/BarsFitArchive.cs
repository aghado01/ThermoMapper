using System;
using System.Collections.Generic;
using System.IO;
using System.Security.Cryptography;
using System.Text.Json;
using System.Text.Json.Serialization;
using Archivory.Jso;
using Maths.Regression.Spline.Bars;

namespace Maths.Regression.Export;

public sealed record SavedBarsFit(int Version, BarsFitSpec Settings, BarsFitSummary Summary, string? DrawsSha256);

[JsonSourceGenerationOptions(UseStringEnumConverter = true, GenerationMode = JsonSourceGenerationMode.Metadata)]
[JsonSerializable(typeof(SavedBarsFit))]
[JsonSerializable(typeof(BarsPosteriorDraw))]
internal sealed partial class BarsArchiveJson : JsonSerializerContext { }

/// <summary>An immutable B-spline fit with optional ordered joint draws. The directory is the publication unit.</summary>
public sealed class BarsFitArchive
{
    private readonly string _directory;
    private static readonly JsonArtifactWriter Writer = new(BarsArchiveJson.Default);
    private BarsFitArchive(string directory, SavedBarsFit fit, string digest) =>
        (_directory, Fit, Sha256) = (directory, fit, digest);
    public SavedBarsFit Fit { get; }
    public string Sha256 { get; }

    public static BarsFitArchive Write(string directory, FittedBarsModel model, bool retainDraws)
    {
        string stage = Path.GetFullPath(directory) + "." + Guid.NewGuid().ToString("N");
        Directory.CreateDirectory(stage);
        try
        {
            string? digest = null;
            if (retainDraws)
            {
                string path = Path.Combine(stage, "draws.jsonl");
                Writer.WriteRecords(BarsPosteriorDraw.Ordered(model.Posterior), path);
                using var stream = File.OpenRead(path);
                digest = Convert.ToHexString(SHA256.HashData(stream));
            }
            var fit = new SavedBarsFit(1, model.Settings, BarsFitSummary.From(model.Posterior), digest);
            Writer.WriteDocumentToFile(fit, Path.Combine(stage, "fit.json"));
            Directory.Move(stage, directory);
        }
        finally { if (Directory.Exists(stage)) Directory.Delete(stage, recursive: true); }
        return Open(directory);
    }

    public static BarsFitArchive Open(string directory)
    {
        using var stream = File.OpenRead(Path.Combine(directory, "fit.json"));
        string digest = Convert.ToHexString(SHA256.HashData(stream));
        stream.Position = 0;
        var fit = JsonSerializer.Deserialize<SavedBarsFit>(stream, JsonArtifactConventions.Create(BarsArchiveJson.Default));
        if (fit?.Version != 1) throw new InvalidDataException("Invalid or unsupported BARS fit.");
        return new(directory, fit, digest);
    }

    public IEnumerable<BarsPosteriorDraw> ReadDraws()
    {
        if (Fit.DrawsSha256 is null) throw new InvalidOperationException("This BARS fit retained summaries only.");
        string path = Path.Combine(_directory, "draws.jsonl");
        using var stream = File.OpenRead(path);
        if (Convert.ToHexString(SHA256.HashData(stream)) != Fit.DrawsSha256)
            throw new InvalidDataException("Joint draws differ from the published fit.");
        stream.Position = 0;
        int perChain = Fit.Summary.SamplesUsed;
        long expected = (long)perChain * Fit.Summary.ChainSeeds.Length;
        long ordinal = 0;
        foreach (var item in new JsonArtifactReader(BarsArchiveJson.Default).ReadRecords<BarsPosteriorDraw>(stream, path))
        {
            if (ordinal >= expected || item.Chain != ordinal / perChain || item.Index != ordinal % perChain)
                throw new InvalidDataException("Unexpected chain or draw index.");
            ordinal++;
            yield return item;
        }
        if (ordinal != expected) throw new InvalidDataException("Incomplete joint draw stream.");
    }
}
