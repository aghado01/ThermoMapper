using System.Collections.Immutable;
using System.Text.Json;
using System.Text.Json.Serialization;
using System.Text.RegularExpressions;

namespace Archivory;

[JsonConverter(typeof(ChunkTagConverter<ChunkDataType>))]
public enum ChunkDataType { U8, I8, U16, I16, U32, I32, U64, I64, F32, F64 }

[JsonConverter(typeof(ChunkTagConverter<ChunkCompression>))]
public enum ChunkCompression { Raw = 0, Gzip = 1, Brotli = 2 }

public sealed class ChunkTagConverter<T>() : JsonStringEnumConverter<T>(JsonNamingPolicy.CamelCase, allowIntegerValues: false)
    where T : struct, Enum;

/// <summary>One dense, row-major chunk of little-endian values. An empty shape denotes one scalar.</summary>
public record ChunkSpec(
    [property: JsonPropertyName("name"), JsonRequired] string Name,
    [property: JsonPropertyName("dtype"), JsonRequired] ChunkDataType Dtype,
    [property: JsonPropertyName("shape"), JsonRequired] ImmutableArray<long> Shape,
    [property: JsonPropertyName("codec"), JsonRequired] ChunkCompression Codec)
{
    internal long ExpectedLength()
    {
        if (string.IsNullOrEmpty(Name) || !Regex.IsMatch(Name, @"\A[a-z][a-z0-9]*(?:_[a-z0-9]+)*\z"))
            throw new InvalidDataException("A chunk name must be a snake_case identifier.");
        if (Shape.IsDefault || Shape.Any(d => d < 0))
            throw new InvalidDataException("A chunk needs an explicit shape with nonnegative dimensions.");
        if (!Enum.IsDefined(Codec)) throw new InvalidDataException($"Unknown compression codec {Codec}.");
        long bytes = Dtype switch
        {
            ChunkDataType.U8 or ChunkDataType.I8 => 1,
            ChunkDataType.U16 or ChunkDataType.I16 => 2,
            ChunkDataType.U32 or ChunkDataType.I32 or ChunkDataType.F32 => 4,
            ChunkDataType.U64 or ChunkDataType.I64 or ChunkDataType.F64 => 8,
            _ => throw new InvalidDataException($"Unknown chunk dtype {Dtype}.")
        };
        if (Shape.Contains(0)) return 0;
        try { foreach (long d in Shape) bytes = checked(bytes * d); }
        catch (OverflowException ex) { throw new InvalidDataException("Chunk byte length exceeds Int64.", ex); }
        return bytes;
    }
}

/// <summary>Codec metadata for a container to store alongside its own chunk location.
/// The lowercase SHA-256 checksum covers the decoded bytes.</summary>
public sealed record ChunkDescriptor(string Name, ChunkDataType Dtype, ImmutableArray<long> Shape, ChunkCompression Codec,
    [property: JsonPropertyName("checksum"), JsonRequired] string Checksum,
    [property: JsonPropertyName("encoded_length"), JsonRequired] long EncodedLength,
    [property: JsonPropertyName("decoded_length"), JsonRequired] long DecodedLength)
    : ChunkSpec(Name, Dtype, Shape, Codec)
{
    internal void Validate()
    {
        if (DecodedLength != ExpectedLength() || EncodedLength < 0 ||
            (Codec == ChunkCompression.Raw && EncodedLength != DecodedLength) ||
            (Codec == ChunkCompression.Gzip && EncodedLength < 20) ||
            (Codec != ChunkCompression.Raw && EncodedLength == 0))
            throw new InvalidDataException("Chunk lengths disagree with its shape or encoding.");
        if (Checksum is null || !Regex.IsMatch(Checksum, @"\A[0-9a-f]{64}\z"))
            throw new InvalidDataException("A chunk checksum must be a full lowercase SHA-256 digest.");
    }
}
