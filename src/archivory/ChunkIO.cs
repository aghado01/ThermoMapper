using System.Buffers;
using System.IO.Compression;
using System.Runtime.InteropServices;
using System.Security.Cryptography;

namespace Archivory;

/// <summary>Streams independent typed chunks. Calls leave the caller's streams open.
/// The container supplies their positions and publishes output only after successful verification.</summary>
public static class ChunkIO
{
    private const int BufferSize = 64 * 1024;
    // RFC 1952 member containing one zero byte in a stored DEFLATE block (CRC32 d202ef8d).
    private static readonly byte[] GzipProbeMember =
        [0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255, 1, 1, 0, 0xfe, 0xff, 0, 0x8d, 0xef, 2, 0xd2, 1, 0, 0, 0];

    /// <summary>Encode the complete source of little-endian row-major bytes.</summary>
    public static ChunkDescriptor Write(ChunkSpec spec, Stream source, Stream destination,
        CompressionLevel level = CompressionLevel.Fastest)
    {
        ArgumentNullException.ThrowIfNull(source);
        if (!source.CanRead || ReferenceEquals(source, destination)) throw new ArgumentException("Supply distinct readable and writable streams.");
        return WriteCore(spec, destination, level, writer => source.CopyTo(writer, BufferSize));
    }

    /// <summary>Encode a contiguous array of the declared primitive dtype with no full-size byte copy.</summary>
    public static ChunkDescriptor Write<T>(ChunkSpec spec, ReadOnlyMemory<T> values, Stream destination,
        CompressionLevel level = CompressionLevel.Fastest) where T : unmanaged
    {
        ArgumentNullException.ThrowIfNull(spec);
        Type elementType = spec.Dtype switch
        {
            ChunkDataType.U8 => typeof(byte), ChunkDataType.I8 => typeof(sbyte),
            ChunkDataType.U16 => typeof(ushort), ChunkDataType.I16 => typeof(short),
            ChunkDataType.U32 => typeof(uint), ChunkDataType.I32 => typeof(int),
            ChunkDataType.U64 => typeof(ulong), ChunkDataType.I64 => typeof(long),
            ChunkDataType.F32 => typeof(float), ChunkDataType.F64 => typeof(double),
            _ => throw new ArgumentOutOfRangeException(nameof(spec))
        };
        if (elementType != typeof(T)) throw new ArgumentException($"Element type {typeof(T).Name} does not match {spec.Dtype}.");
        if (!BitConverter.IsLittleEndian && Marshal.SizeOf<T>() > 1)
            throw new PlatformNotSupportedException("Supply little-endian bytes through the stream overload on this host.");
        if ((long)values.Length * Marshal.SizeOf<T>() != spec.ExpectedLength())
            throw new ArgumentException("Value count differs from chunk shape.");
        return WriteCore(spec, destination, level, writer =>
        {
            int block = BufferSize / Marshal.SizeOf<T>();
            var remaining = values.Span;
            while (!remaining.IsEmpty)
            {
                int take = Math.Min(block, remaining.Length);
                writer.Write(MemoryMarshal.AsBytes(remaining[..take]));
                remaining = remaining[take..];
            }
        });
    }

    private static ChunkDescriptor WriteCore(ChunkSpec spec, Stream destination, CompressionLevel level, Action<Stream> copy)
    {
        ArgumentNullException.ThrowIfNull(spec);
        ArgumentNullException.ThrowIfNull(destination);
        if (!destination.CanWrite) throw new ArgumentException("Chunk destination must be writable.");
        long expected = spec.ExpectedLength();
        using var hash = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
        var encoded = new ChunkOutput(destination, long.MaxValue);
        using (Stream? compressor = spec.Codec switch
        {
            ChunkCompression.Brotli => new BrotliStream(encoded, level, leaveOpen: true),
            ChunkCompression.Gzip => new GZipStream(encoded, level, leaveOpen: true),
            _ => null
        })
        {
            var decoded = new ChunkOutput(compressor ?? encoded, expected, hash);
            copy(decoded);
            if (decoded.Count != expected) throw new InvalidDataException("Source ended before the declared chunk shape.");
        }
        // GZipStream can close an empty input without emitting a member. Emit a standard
        // gzip header, final empty DEFLATE block (03 00), CRC32=0 and ISIZE=0.
        if (spec.Codec == ChunkCompression.Gzip && encoded.Count == 0)
            encoded.Write([0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
        return new(spec.Name, spec.Dtype, spec.Shape, spec.Codec, Convert.ToHexStringLower(hash.GetHashAndReset()), encoded.Count, expected);
    }

    /// <summary>Decode exactly one chunk from the current position and verify its size and SHA-256.
    /// On failure the destination may contain provisional bytes. Use ArtifactFile.WriteAtomic for file publication.</summary>
    public static void Read(ChunkDescriptor descriptor, Stream source, Stream destination)
    {
        ArgumentNullException.ThrowIfNull(descriptor);
        ArgumentNullException.ThrowIfNull(source);
        ArgumentNullException.ThrowIfNull(destination);
        if (!source.CanRead || !destination.CanWrite || ReferenceEquals(source, destination))
            throw new ArgumentException("Supply distinct readable and writable streams.");
        descriptor.Validate();
        using var hash = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
        var decoded = new ChunkOutput(destination, descriptor.DecodedLength, hash);
        var encoded = new ChunkInput(source, descriptor.EncodedLength,
            descriptor.Codec == ChunkCompression.Gzip ? GzipProbeMember : default);
        switch (descriptor.Codec)
        {
            case ChunkCompression.Raw:
                encoded.CopyTo(decoded, BufferSize);
                break;
            case ChunkCompression.Gzip:
                ReadGzip(encoded, decoded, descriptor.DecodedLength);
                break;
            case ChunkCompression.Brotli:
                ReadBrotli(encoded, decoded);
                break;
        }
        if (encoded.Remaining != 0 || decoded.Count != descriptor.DecodedLength)
            throw new InvalidDataException("Chunk ended at a different length than its descriptor.");
        if (!string.Equals(Convert.ToHexStringLower(hash.GetHashAndReset()), descriptor.Checksum, StringComparison.Ordinal))
            throw new InvalidDataException("Decoded chunk checksum mismatch.");
    }

    // GZipStream accepts a physical EOF even inside a member. Append a known member in
    // memory: its decoded byte must follow the payload immediately. This checks the final
    // trailer with the BCL inflater and also accepts standard concatenated gzip members.
    private static void ReadGzip(ChunkInput source, Stream destination, long remaining)
    {
        using var gzip = new GZipStream(source, CompressionMode.Decompress, leaveOpen: true);
        byte[] buffer = ArrayPool<byte>.Shared.Rent(BufferSize);
        try
        {
            while (remaining > 0)
            {
                int n = gzip.Read(buffer, 0, (int)Math.Min(remaining, BufferSize));
                if (n == 0) throw new InvalidDataException("Truncated gzip chunk.");
                destination.Write(buffer, 0, n);
                remaining -= n;
            }
            if (gzip.ReadByte() != 0 || gzip.ReadByte() != -1 || !source.SuffixConsumed)
                throw new InvalidDataException("Invalid gzip chunk boundary.");
        }
        finally { ArrayPool<byte>.Shared.Return(buffer); }
    }

    // The incremental decoder exposes the exact end of the Brotli frame, including for empty chunks.
    private static void ReadBrotli(ChunkInput source, Stream destination)
    {
        using var decoder = new BrotliDecoder();
        byte[] input = ArrayPool<byte>.Shared.Rent(BufferSize), output = ArrayPool<byte>.Shared.Rent(BufferSize);
        try
        {
            ReadOnlySpan<byte> pending = default;
            OperationStatus status = OperationStatus.NeedMoreData;
            while (true)
            {
                if (status == OperationStatus.NeedMoreData)
                {
                    int n = source.Read(input, 0, BufferSize);
                    if (n == 0) throw new InvalidDataException("Truncated Brotli frame.");
                    pending = input.AsSpan(0, n);
                }
                status = decoder.Decompress(pending, output.AsSpan(0, BufferSize), out int used, out int written);
                destination.Write(output.AsSpan(0, written));
                pending = pending[used..];
                if (status == OperationStatus.InvalidData) throw new InvalidDataException("Invalid Brotli frame.");
                if (status == OperationStatus.Done)
                {
                    if (!pending.IsEmpty || source.Remaining != 0) throw new InvalidDataException("Trailing bytes in Brotli chunk.");
                    return;
                }
            }
        }
        finally
        {
            ArrayPool<byte>.Shared.Return(input);
            ArrayPool<byte>.Shared.Return(output);
        }
    }
}
