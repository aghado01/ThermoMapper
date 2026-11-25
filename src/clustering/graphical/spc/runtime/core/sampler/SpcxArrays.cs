using System;
using System.Buffers.Binary;
using System.IO;
using System.IO.Compression;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Text.Json.Serialization;
using Archivory;

namespace Clustering.Graphical.SPC.Runtime.Core.Sampler;

/// <summary>Encoding preference for new SPCX array blocks. Each block records its actual codec.</summary>
public sealed record CheckpointEncoding(ChunkCompression Codec = ChunkCompression.Brotli,
    [property: JsonConverter(typeof(ChunkTagConverter<CompressionLevel>))] CompressionLevel Level = CompressionLevel.Fastest);

/// <summary>SPCX supplies the field order, dtype and dimensions. Archivory encodes and verifies each block.</summary>
internal sealed class SpcxArrays
{
    private const int BlockBytes = 256 * 1024;
    private const int HeaderBytes = 1 + sizeof(int) + 32;
    private readonly MemoryStream _scratch = new();
    private readonly byte[] _digest = new byte[32];
    private readonly CheckpointEncoding _encoding;
    private readonly bool _legacy;

    internal SpcxArrays(CheckpointEncoding encoding, bool legacy = false) => (_encoding, _legacy) = (encoding, legacy);

    internal void WriteVector<T>(BinaryWriter writer, string name, T[] values) where T : unmanaged
    {
        writer.Write(values.Length);
        WriteData(writer, name, values);
    }

    internal void WriteData<T>(BinaryWriter writer, string name, T[] values) where T : unmanaged
    {
        int block = BlockBytes / Unsafe.SizeOf<T>();
        for (int start = 0; start < values.Length;)
        {
            int count = Math.Min(block, values.Length - start);
            var slice = values.AsMemory(start, count);
            var spec = new ChunkSpec(name, Dtype<T>(), [count], _encoding.Codec);
            ReadOnlySpan<byte> bytes = MemoryMarshal.AsBytes(slice.Span);
            _scratch.SetLength(0);
            Stream destination = _encoding.Codec == ChunkCompression.Raw ? Stream.Null : _scratch;
            ChunkDescriptor descriptor;
            if (BitConverter.IsLittleEndian || Unsafe.SizeOf<T>() == 1)
                descriptor = ChunkIO.Write<T>(spec, slice, destination, _encoding.Level);
            else
            {
                byte[] littleEndian = bytes.ToArray();
                SwapBytes<T>(littleEndian);
                bytes = littleEndian;
                using var source = new MemoryStream(littleEndian, writable: false);
                descriptor = ChunkIO.Write(spec, source, destination, _encoding.Level);
            }
            bool raw = descriptor.EncodedLength >= bytes.Length;
            writer.Write((byte)(raw ? ChunkCompression.Raw : descriptor.Codec));
            writer.Write(raw ? bytes.Length : checked((int)descriptor.EncodedLength));
            writer.Write(Convert.FromHexString(descriptor.Checksum));
            if (raw) writer.Write(bytes);
            else _scratch.WriteTo(writer.BaseStream);
            start += count;
        }
    }

    internal T[] ReadVector<T>(BinaryReader reader, string name, int? expected = null) where T : unmanaged
    {
        int length = reader.ReadInt32();
        if (expected.HasValue && expected != length) throw new InvalidDataException($"Wrong length for SPCX {name}.");
        return ReadData<T>(reader, name, length);
    }

    internal T[] ReadData<T>(BinaryReader reader, string name, int length) where T : unmanaged
    {
        int width = Unsafe.SizeOf<T>();
        if ((uint)length > Array.MaxLength) throw new InvalidDataException($"Invalid SPCX {name} length {length}.");
        var source = reader.BaseStream;
        long bytes = (long)width * length;
        long minimum = _legacy ? bytes : ((bytes + BlockBytes - 1) / BlockBytes) * (HeaderBytes + 1L);
        if (source.CanSeek && minimum > source.Length - source.Position)
            throw new EndOfStreamException($"Truncated SPCX {name}.");
        if (length == 0) return [];
        if (_legacy)
        {
            var legacy = new T[length];
            // Read in blocks so arrays larger than Int32.MaxValue bytes are supported.
            for (int i = 0; i < length;)
            {
                int count = Math.Min(BlockBytes / width, length - i);
                var span = MemoryMarshal.AsBytes(legacy.AsSpan(i, count));
                source.ReadExactly(span);
                if (!BitConverter.IsLittleEndian) SwapBytes<T>(span);
                i += count;
            }
            return legacy;
        }

        // Only allocate the potentially large destination after verifying the first block.
        T[]? values = null;
        for (int start = 0; start < length;)
        {
            int count = Math.Min(BlockBytes / width, length - start);
            var codec = (ChunkCompression)reader.ReadByte();
            int encoded = reader.ReadInt32();
            if (!Enum.IsDefined(codec) || encoded <= 0 || encoded > count * width)
                throw new InvalidDataException($"Invalid SPCX {name} block header.");
            source.ReadExactly(_digest);
            var descriptor = new ChunkDescriptor(name, Dtype<T>(), [count], codec,
                Convert.ToHexStringLower(_digest), encoded, count * (long)width);
            _scratch.SetLength(0);
            ChunkIO.Read(descriptor, source, _scratch);
            var decoded = _scratch.GetBuffer().AsSpan(0, count * width);
            if (!BitConverter.IsLittleEndian) SwapBytes<T>(decoded);
            values ??= new T[length];
            decoded.CopyTo(MemoryMarshal.AsBytes(values.AsSpan(start, count)));
            start += count;
        }
        return values!;
    }

    private static ChunkDataType Dtype<T>() where T : unmanaged
    {
        if (typeof(T) == typeof(byte)) return ChunkDataType.U8;
        if (typeof(T) == typeof(int)) return ChunkDataType.I32;
        if (typeof(T) == typeof(long)) return ChunkDataType.I64;
        if (typeof(T) == typeof(double)) return ChunkDataType.F64;
        throw new NotSupportedException($"Unsupported SPCX element type {typeof(T)}.");
    }

    private static void SwapBytes<T>(Span<byte> bytes) where T : unmanaged
    {
        if (Unsafe.SizeOf<T>() == 4)
        {
            var words = MemoryMarshal.Cast<byte, int>(bytes);
            BinaryPrimitives.ReverseEndianness(words, words);
        }
        else if (Unsafe.SizeOf<T>() == 8)
        {
            var words = MemoryMarshal.Cast<byte, long>(bytes);
            BinaryPrimitives.ReverseEndianness(words, words);
        }
    }
}
