using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using Archivory.Jso;
using Graphs.Primitives;

namespace Clustering.Graphical.SPC.Export;

internal sealed class SweepArchiveFiles
{
    internal static readonly JsonSerializerOptions Options = JsonArtifactConventions.Create(SweepArchiveJson.Default,
        allowNamedFloatingPointLiterals: false);
    internal static readonly JsonArtifactWriter Writer = new(Options);
    private static readonly JsonArtifactReader Reader = new(Options);
    public string Root { get; }
    public SweepArchiveFiles(string root) => Root = Path.GetFullPath(root);
    public static string Round(int revision) => FormattableString.Invariant($"rounds/{revision:D8}");
    public static string Marker(int revision) => FormattableString.Invariant($"revisions/{revision:D8}.json");

    public string Resolve(string relative)
    {
        if (string.IsNullOrWhiteSpace(relative) || Path.IsPathRooted(relative) || relative.Contains('\\') ||
            relative.Contains(':') || relative.Split('/').Any(s => s is "" or "." or ".."))
            throw new InvalidDataException($"Expected an archive-relative path, got '{relative}'.");
        return Path.Combine(Root, relative);
    }

    public T Document<T>(string relative)
    {
        using var stream = File.OpenRead(Resolve(relative));
        return JsonSerializer.Deserialize<T>(stream, Options) ?? throw new InvalidDataException($"Empty document {relative}.");
    }

    public ArchiveFile Reference(string relative)
    {
        using var stream = File.OpenRead(Resolve(relative));
        return new(relative, Convert.ToHexString(SHA256.HashData(stream)));
    }

    public FileStream OpenVerified(ArchiveFile reference)
    {
        var input = File.OpenRead(Resolve(reference.Path));
        try
        {
            if (Convert.ToHexString(SHA256.HashData(input)) != reference.Sha256)
                throw new InvalidDataException($"Digest mismatch at {reference.Path}.");
            input.Position = 0;
            return input;
        }
        catch { input.Dispose(); throw; }
    }

    public IEnumerable<T> Records<T>(ArchiveFile reference)
    {
        using var stream = OpenVerified(reference);
        foreach (var row in Reader.ReadRecords<T>(stream, Resolve(reference.Path))) yield return row;
    }

    public static void WriteGraph(CsrGraph graph, Stream stream)
    {
        using var writer = new BinaryWriter(stream, Encoding.UTF8, leaveOpen: true);
        graph.WriteTo(writer);
    }

    public static string Digest(Action<Stream> write, Stream? destination = null)
    {
        using var hash = SHA256.Create();
        using var stream = new CryptoStream(destination ?? Stream.Null, hash, CryptoStreamMode.Write, leaveOpen: true);
        write(stream);
        stream.FlushFinalBlock();
        return Convert.ToHexString(hash.Hash!);
    }

    public CsrGraph Graph(SweepArchiveManifest manifest)
    {
        using var stream = OpenVerified(manifest.Graph);
        using var reader = new BinaryReader(stream);
        var graph = CsrGraph.FromBinary(reader);
        if (graph.NodeCount != manifest.SiteCount || graph.Targets.Length != manifest.EdgeSlots)
            throw new InvalidDataException("Graph dimensions differ from the run manifest.");
        return graph;
    }
}
