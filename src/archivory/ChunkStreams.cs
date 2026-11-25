using System.Security.Cryptography;

namespace Archivory;

/// <summary>Borrowed sequential stream over a single chunk. Ownership stays with the caller.</summary>
internal abstract class ChunkStream : Stream
{
    public override bool CanSeek => false;
    public override bool CanRead => false;
    public override bool CanWrite => false;
    public override long Length => throw new NotSupportedException();
    public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }
    public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
    public override void SetLength(long value) => throw new NotSupportedException();
    public override int Read(byte[] buffer, int offset, int count) => throw new NotSupportedException();
    public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
    public override void Flush() { }
}

internal sealed class ChunkOutput(Stream destination, long limit, IncrementalHash? hash = null) : ChunkStream
{
    internal long Count { get; private set; }
    public override bool CanWrite => true;
    public override void Flush() => destination.Flush();
    public override void Write(byte[] buffer, int offset, int count) => Write(buffer.AsSpan(offset, count));

    public override void Write(ReadOnlySpan<byte> buffer)
    {
        if (buffer.Length > limit - Count) throw new InvalidDataException("Data exceeds the declared chunk length.");
        destination.Write(buffer);
        hash?.AppendData(buffer);
        Count += buffer.Length;
    }
}

internal sealed class ChunkInput(Stream source, long length, ReadOnlyMemory<byte> suffix = default) : ChunkStream
{
    internal long Remaining { get; private set; } = length;
    internal bool SuffixConsumed => suffix.IsEmpty;
    public override bool CanRead => true;
    public override int Read(byte[] buffer, int offset, int count) => Read(buffer.AsSpan(offset, count));

    public override int Read(Span<byte> buffer)
    {
        if (buffer.IsEmpty) return 0;
        if (Remaining == 0)
        {
            int take = Math.Min(suffix.Length, buffer.Length);
            suffix.Span[..take].CopyTo(buffer);
            suffix = suffix[take..];
            return take;
        }
        int n = source.Read(buffer[..(int)Math.Min(buffer.Length, Remaining)]);
        if (n == 0) throw new InvalidDataException("Source ended inside the encoded chunk.");
        Remaining -= n;
        return n;
    }
}
