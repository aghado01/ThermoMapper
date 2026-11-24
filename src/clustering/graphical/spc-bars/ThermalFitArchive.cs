using System;
using System.IO;
using System.Linq;
using System.Text.Json;
using System.Text.Json.Nodes;
using System.Text.Json.Serialization;
using Archivory.Jso;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Profiling;
using Maths.Regression.Export;
using Maths.Regression.Spline;

namespace Clustering.Graphical.SPC.Bars;

public sealed record ThermalDrawEvaluation(int Chain, int Index, double[] Values);
public sealed record StoredThermalFit(ThermalFitReceipt Fit, string PosteriorSha256, string SurveyArchive);

[JsonSourceGenerationOptions(UseStringEnumConverter = true, GenerationMode = JsonSourceGenerationMode.Metadata)]
[JsonSerializable(typeof(StoredThermalFit))]
internal sealed partial class ThermalFitJson : JsonSerializerContext { }

/// <summary>A thermal receipt and its linked regression posterior.</summary>
public sealed record ThermalFitArchive(ThermalFitReceipt Fit, BarsFitArchive Posterior, string SurveyArchive)
{
    private static readonly JsonSerializerOptions Options = JsonArtifactConventions.Create(ThermalFitJson.Default);

    public static ThermalFitSpec ReadRequest(string path)
    {
        var strict = new JsonSerializerOptions(Options) { UnmappedMemberHandling = JsonUnmappedMemberHandling.Disallow };
        using var stream = File.OpenRead(path);
        var input = JsonNode.Parse(stream) as JsonObject ?? throw new InvalidDataException("Expected a thermal fit object.");
        string response = (string?)input["response"] ?? throw new InvalidDataException("A BARS fit requires a named response.");
        ArgumentException.ThrowIfNullOrWhiteSpace(response);
        // Source-generated constructors for init-only records otherwise set omitted members to CLR zero.
        // Fill from the domain defaults so a partial preset and a programmatic request resolve identically.
        var defaults = JsonSerializer.SerializeToNode(new ThermalFitSpec { Response = response }, Options)!.AsObject();
        FillMissing(input, defaults);
        if (input["regression"] is not JsonObject regression || input["peak_intervals"] is not JsonObject)
            throw new InvalidDataException("regression and peak_intervals must be objects.");
        FillMissing(regression, defaults["regression"]!.AsObject());
        return input.Deserialize<ThermalFitSpec>(strict)!;
    }

    private static void FillMissing(JsonObject input, JsonObject defaults)
    {
        foreach (var (key, value) in defaults)
            if (!input.ContainsKey(key)) input.Add(key, value?.DeepClone());
    }

    /// <summary>Write into the unpublished analysis directory alongside its measured series and memberships.</summary>
    public static void Write(string directory, ThermalProfileFit result)
    {
        var request = result.Receipt.Request;
        var posterior = BarsFitArchive.Write(Path.Combine(directory, "posterior"), result.Model, request.RetainDraws);
        string relative = Path.GetRelativePath(directory, result.ArchiveDirectory).Replace(Path.DirectorySeparatorChar, '/');
        new JsonArtifactWriter(Options).WriteDocumentToFile(new StoredThermalFit(result.Receipt, posterior.Sha256, relative),
            Path.Combine(directory, "bars-fit.json"), overwrite: false);
    }

    public static ThermalFitArchive Open(string directory)
    {
        using var stream = File.OpenRead(Path.Combine(directory, "bars-fit.json"));
        var stored = JsonSerializer.Deserialize<StoredThermalFit>(stream, Options);
        if (stored?.Fit.Version != 1) throw new InvalidDataException("Invalid or unsupported thermal fit receipt.");
        var posterior = BarsFitArchive.Open(Path.Combine(directory, "posterior"));
        if (posterior.Sha256 != stored.PosteriorSha256)
            throw new InvalidDataException("The posterior differs from the thermal fit receipt.");
        return new(stored.Fit, posterior, Path.GetFullPath(stored.SurveyArchive, Path.GetFullPath(directory)));
    }

    public SweepAnalysisResult ReadMeasurements()
    {
        var archive = SweepArchive.Open(SurveyArchive, Fit.Revision);
        if (archive.RevisionSha256 != Fit.RevisionSha256 || archive.Manifest.Run.RunId != Fit.RunId)
            throw new InvalidDataException("The survey revision differs from the published fit.");
        return archive.AnalyzeWithSavedCuts(Fit.Analysis);
    }

    public System.Collections.Generic.IEnumerable<ThermalDrawEvaluation> Evaluate(double[] temperatures)
    {
        ArgumentOutOfRangeException.ThrowIfZero(temperatures.Length);
        var x = temperatures.Select(Fit.Axis.ToUnit).ToArray();
        var basis = new SplineBasis(Posterior.Fit.Settings.Degree);
        return Posterior.ReadDraws().Select(row => new ThermalDrawEvaluation(row.Chain, row.Index, row.Evaluate(basis, x)));
    }
}
