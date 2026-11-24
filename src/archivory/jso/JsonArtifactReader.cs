using System.Text;
using System.Text.Json;
using System.Text.Json.Serialization.Metadata;

namespace Archivory.Jso;

/// <summary>Reads one typed UTF-8 JSON value per line using the artifact writer's conventions.</summary>
public sealed class JsonArtifactReader
{
    private readonly JsonSerializerOptions _options;
    private static readonly UTF8Encoding Utf8 = new(false, true);

    public JsonArtifactReader(IJsonTypeInfoResolver? typeInfoResolver = null)
        : this(JsonArtifactConventions.Create(typeInfoResolver)) { }

    public JsonArtifactReader(JsonSerializerOptions options) =>
        _options = options ?? throw new ArgumentNullException(nameof(options));

    public IEnumerable<T> ReadRecords<T>(string path)
    {
        using var stream = File.OpenRead(path);
        foreach (var record in ReadRecords<T>(stream, path)) yield return record;
    }

    /// <summary>Leaves the caller's stream open. Errors identify the one-based physical line.</summary>
    public IEnumerable<T> ReadRecords<T>(Stream stream, string source)
    {
        ArgumentNullException.ThrowIfNull(stream);
        var buffer = new byte[16 * 1024];
        using var line = new MemoryStream();
        long number = 1;
        int read;
        while ((read = stream.Read(buffer)) > 0)
        {
            int start = 0;
            while (start < read)
            {
                int end = Array.IndexOf(buffer, (byte)'\n', start, read - start);
                int count = (end < 0 ? read : end) - start;
                line.Write(buffer, start, count);
                if (end < 0) break;
                yield return Decode<T>(line, source, number++);
                line.SetLength(0);
                start = end + 1;
            }
        }
        if (line.Length > 0) yield return Decode<T>(line, source, number);
    }

    private T Decode<T>(MemoryStream line, string source, long number)
    {
        ReadOnlySpan<byte> bytes = line.GetBuffer().AsSpan(0, checked((int)line.Length));
        if (number == 1 && bytes.StartsWith(Encoding.UTF8.Preamble)) bytes = bytes[Encoding.UTF8.Preamble.Length..];
        try
        {
            Utf8.GetCharCount(bytes);
            return JsonSerializer.Deserialize<T>(bytes, _options)!;
        }
        catch (Exception error) when (error is JsonException or DecoderFallbackException)
        {
            throw new InvalidDataException($"Invalid JSONL record in {source}, line {number}: {error.Message}", error);
        }
    }
}
