using System;
using System.Collections.Immutable;
using System.IO;
using System.IO.Compression;
using System.Linq;
using System.Security.Cryptography;
using System.Text.Json;
using Xunit;

namespace Archivory.Tests;

public sealed class ChunkIOTests
{
    [Theory]
    [InlineData(ChunkCompression.Raw)]
    [InlineData(ChunkCompression.Gzip)]
    [InlineData(ChunkCompression.Brotli)]
    public void IndependentChunksRoundTripThroughShortReadsWithExactBoundaries(ChunkCompression codec)
    {
        byte[] first = new byte[174_003];
        new Random(38171).NextBytes(first);
        byte[] second = new byte[196_608];
        using var buffer = new MemoryStream();
        var pipe = new Pipe(buffer, 137);
        var spec = new ChunkSpec("colors", ChunkDataType.U8, [3, 58001], codec);
        var a = ChunkIO.Write(spec, new Pipe(new MemoryStream(first), 123), pipe);
        var b = ChunkIO.Write<byte>(spec with { Shape = [3, 65536] }, second, pipe);
        Assert.Equal(buffer.Length, a.EncodedLength + b.EncodedLength);
        Assert.Equal(Convert.ToHexStringLower(SHA256.HashData(first)), a.Checksum);
        Assert.Equal(first.Length, a.DecodedLength);
        using var decoded = new MemoryStream();
        buffer.Position = a.EncodedLength;
        ChunkIO.Read(b, pipe, decoded);
        Assert.Equal(second, decoded.ToArray());
        buffer.Position = 0;
        decoded.SetLength(0);
        ChunkIO.Read(a, pipe, decoded);
        Assert.Equal(a.EncodedLength, buffer.Position);
        Assert.Equal(first, decoded.ToArray());
        // An independent BCL reader consumes the encoded bytes written for the first chunk.
        using var bytes = new MemoryStream(buffer.ToArray(), 0, checked((int)a.EncodedLength), false);
        using Stream standard = codec switch
        {
            ChunkCompression.Raw => bytes,
            ChunkCompression.Brotli => new BrotliStream(bytes, CompressionMode.Decompress),
            _ => new GZipStream(bytes, CompressionMode.Decompress)
        };
        decoded.SetLength(0);
        standard.CopyTo(decoded);
        Assert.Equal(first, decoded.ToArray());
    }

    [Theory]
    [InlineData(ChunkCompression.Raw)]
    [InlineData(ChunkCompression.Gzip)]
    [InlineData(ChunkCompression.Brotli)]
    public void ScalarAndZeroSizedShapesHaveExplicitPortableDescriptors(ChunkCompression codec)
    {
        using var file = new MemoryStream();
        var layout = new ChunkSpec("scalar", ChunkDataType.I32, [], codec);
        var descriptor = ChunkIO.Write<int>(layout, new[] { 0x12345678 }, file);
        byte[] littleEndian = [0x78, 0x56, 0x34, 0x12];
        Assert.Equal(Convert.ToHexStringLower(SHA256.HashData(littleEndian)), descriptor.Checksum);
        string json = JsonSerializer.Serialize(descriptor);
        using var parsed = JsonDocument.Parse(json);
        Assert.Equal("i32", parsed.RootElement.GetProperty("dtype").GetString());
        Assert.Equal(codec.ToString().ToLowerInvariant(), parsed.RootElement.GetProperty("codec").GetString());
        Assert.Equal(4, parsed.RootElement.GetProperty("decoded_length").GetInt64());
        file.Position = 0;
        using var decoded = new MemoryStream();
        ChunkIO.Read(JsonSerializer.Deserialize<ChunkDescriptor>(json)!, file, decoded);
        Assert.Equal(littleEndian, decoded.ToArray());
        file.SetLength(0);
        var empty = ChunkIO.Write(layout with { Shape = [long.MaxValue, 4, 0] }, Stream.Null, file);
        file.Position = 0;
        ChunkIO.Read(empty, file, Stream.Null);
        Assert.Equal(0, empty.DecodedLength);
        Assert.Equal(Convert.ToHexStringLower(SHA256.HashData(Array.Empty<byte>())), empty.Checksum);
    }

    [Theory]
    [InlineData(ChunkCompression.Raw)]
    [InlineData(ChunkCompression.Gzip)]
    [InlineData(ChunkCompression.Brotli)]
    public void BadLengthsAndCorruptionCannotVerify(ChunkCompression codec)
    {
        byte[] input = new byte[42_000];
        using var file = new MemoryStream();
        var spec = new ChunkSpec("samples", ChunkDataType.U8, [input.Length], codec);
        var good = ChunkIO.Write<byte>(spec, input, file);
        byte[] encoded = file.ToArray();
        Assert.Throws<InvalidDataException>(() => ChunkIO.Read(good, new MemoryStream(encoded[..^1]), Stream.Null));
        Assert.Throws<InvalidDataException>(() => ChunkIO.Read(good with { Checksum = new string('0', 64) },
            new MemoryStream(encoded), Stream.Null));
        Assert.Throws<InvalidDataException>(() => ChunkIO.Read(good with { Shape = [1] }, new MemoryStream(encoded), Stream.Null));
        Assert.Throws<InvalidDataException>(() => ChunkIO.Read(good with { Shape = [1], DecodedLength = 1 },
            new MemoryStream(encoded), Stream.Null));
        Assert.Throws<InvalidDataException>(() => ChunkIO.Write(spec, new MemoryStream(input[..^1]), Stream.Null));
        Assert.Throws<InvalidDataException>(() => ChunkIO.Write(spec with { Shape = [2] }, new MemoryStream(input), Stream.Null));
        if (codec != ChunkCompression.Raw)
        {
            var shortFrame = encoded[..^1];
            Assert.Throws<InvalidDataException>(() => ChunkIO.Read(good with { EncodedLength = shortFrame.Length },
                new MemoryStream(shortFrame), Stream.Null));
        }
    }

    [Fact]
    public void StorageEncodingCanChangeWhileTheDecodedIdentityStaysStable()
    {
        byte[] data = Enumerable.Repeat((byte)16, 913).ToArray();
        var spec = new ChunkSpec("colors", ChunkDataType.U8, [11, 83], ChunkCompression.Raw);
        var raw = ChunkIO.Write<byte>(spec, data, Stream.Null);
        foreach (var codec in new[] { ChunkCompression.Brotli, ChunkCompression.Gzip })
        {
            var packed = ChunkIO.Write<byte>(spec with { Codec = codec }, data, Stream.Null);
            Assert.Equal(raw.Checksum, packed.Checksum);
            Assert.Equal(raw.DecodedLength, packed.DecodedLength);
            Assert.True(packed.EncodedLength < raw.EncodedLength);
        }
    }

    [Fact]
    public void GzipAcceptsConcatenatedMembersAndRejectsAShortOrCorruptTrailer()
    {
        byte[] first = [1, 2, 3], second = [4, 5, 6, 7];
        var spec = new ChunkSpec("data", ChunkDataType.U8, [first.Length + second.Length], ChunkCompression.Gzip);
        using var file = new MemoryStream();
        foreach (byte[] data in new[] { first, second })
        {
            using var gzip = new GZipStream(file, CompressionLevel.Optimal, leaveOpen: true);
            gzip.Write(data);
        }
        byte[] payload = file.ToArray(), all = [.. first, .. second];
        var description = ChunkIO.Write<byte>(spec, all, Stream.Null) with { EncodedLength = payload.Length };
        file.Position = 0;
        using var decoded = new MemoryStream();
        ChunkIO.Read(description, new Pipe(file, 1), decoded);
        Assert.Equal(all, decoded.ToArray());
        for (int missing = 1; missing <= 8; missing++)
            Assert.Throws<InvalidDataException>(() => ChunkIO.Read(description with { EncodedLength = payload.Length - missing },
                new MemoryStream(payload), Stream.Null));
        payload[^8] ^= 1;
        Assert.Throws<InvalidDataException>(() => ChunkIO.Read(description, new MemoryStream(payload), Stream.Null));
    }

    [Fact]
    public void RejectsUnknownDtypesBadShapesAndMistypedArrays()
    {
        var spec = new ChunkSpec("colors", ChunkDataType.U8, [1], ChunkCompression.Raw);
        Assert.Throws<ArgumentException>(() => ChunkIO.Write<sbyte>(spec, new sbyte[] { 0 }, Stream.Null));
        Assert.Throws<ArgumentException>(() => ChunkIO.Write<byte>(spec, Array.Empty<byte>(), Stream.Null));
        foreach (var invalid in new[] { spec with { Shape = [-1] }, spec with { Shape = [long.MaxValue, 2] },
            spec with { Shape = default(ImmutableArray<long>) }, spec with { Codec = (ChunkCompression)787 },
            spec with { Dtype = (ChunkDataType)999 }, spec with { Name = "../colors" } })
            Assert.Throws<InvalidDataException>(() => ChunkIO.Write(invalid, Stream.Null, new MemoryStream()));
        Assert.Throws<JsonException>(() => JsonSerializer.Deserialize<ChunkSpec>("""{"name":"x","dtype":"u8","shape":[]}"""));
    }

    private sealed class Pipe(Stream stream, int fragment) : Stream
    {
        public override bool CanSeek => false;
        public override bool CanRead => stream.CanRead;
        public override bool CanWrite => stream.CanWrite;
        public override long Length => throw new NotSupportedException();
        public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }
        public override int Read(byte[] b, int i, int n) => stream.Read(b, i, Math.Min(n, fragment));
        public override int Read(Span<byte> b) => stream.Read(b[..Math.Min(b.Length, fragment)]);
        public override void Write(byte[] b, int i, int n) => stream.Write(b, i, n);
        public override void Write(ReadOnlySpan<byte> b) => stream.Write(b);
        public override void Flush() => stream.Flush();
        public override long Seek(long o, SeekOrigin origin) => throw new NotSupportedException();
        public override void SetLength(long l) => throw new NotSupportedException();
    }
}
