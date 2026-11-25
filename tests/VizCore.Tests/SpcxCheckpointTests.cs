using System;
using System.Buffers.Binary;
using System.IO;
using System.Linq;
using System.Security.Cryptography;
using System.Text.Json.Nodes;
using Archivory;
using Clustering.Graphical.SPC.Export;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Execution;
using Xunit;
using Xunit.Abstractions;

namespace VizCore.Tests;

public sealed class SpcxCheckpointTests(ITestOutputHelper output)
{
    // Frozen v12 wire example. Three sites, two draws, with every spin draw retained.
    private static readonly byte[] V12 = Convert.FromHexString(
        "535043580c000000000000000000e03f040000000000000002000000" + // Header and task
        "030000000200000002000000020000000200000000000000000000000200000000000000" + // Spins and histogram
        "0100000000000000020000000000000003000000000000000400000000000000" + // RNG
        "0000000000003240000000000000000000000000000010c0000000000000204000000000000000400000000000000040" + // Moments
        "0200000000000000000000c000000000000000c0000000000000f03f000000000000f03f090000000000000009000000000000000300000003000000" +
        "00000000000000000101000000060000000000000202020000b3a69ea1da08"); // Optional sections and UTC ticks

    private static Accumulator Decode(byte[] bytes) =>
        AccumulatorSerializer.Instance.ReadFrom(new MemoryStream(bytes, writable: false));

    [Theory]
    [InlineData(ChunkCompression.Brotli)]
    [InlineData(ChunkCompression.Gzip)]
    [InlineData(ChunkCompression.Raw)]
    public void CodecAndChecksumsAreIndependentForEachBlock(ChunkCompression codec)
    {
        var frame = Decode(V12) with { Spins = new int[131073], SpinsEvery = 0, KeptSpins = null };
        frame.Spins[65536] = 3;
        frame.Spins[^1] = 1;
        long nan = 0x7ff800000000002a;
        frame.EnergyPerDraw[0] = BitConverter.Int64BitsToDouble(nan);
        frame.EnergyPerDraw[1] = -0.0;
        using var buffer = new MemoryStream();
        using var stream = new ForwardOnlyStream(buffer);
        new AccumulatorSerializer(new CheckpointEncoding(codec)).WriteTo(frame, stream);
        byte[] bytes = buffer.ToArray();
        Assert.Equal(13, BinaryPrimitives.ReadInt32LittleEndian(bytes.AsSpan(4)));
        int offset = 32; // First block, following spins.Length
        for (int block = 0; block < 3; block++)
        {
            Assert.Equal((byte)(block < 2 ? codec : ChunkCompression.Raw), bytes[offset]);
            int encoded = BinaryPrimitives.ReadInt32LittleEndian(bytes.AsSpan(offset + 1));
            Assert.InRange(encoded, 1, block < 2 ? 256 * 1024 : 4);
            offset += 37 + encoded;
        }
        buffer.Position = 0;
        var restored = AccumulatorSerializer.Instance.ReadFrom(stream);
        Assert.Equal(frame.Spins, restored.Spins);
        Assert.Equal(nan, BitConverter.DoubleToInt64Bits(restored.EnergyPerDraw[0]));
        Assert.Equal(long.MinValue, BitConverter.DoubleToInt64Bits(restored.EnergyPerDraw[1]));
        bytes[offset - 1] ^= 1; // Corrupt just the last raw payload
        Assert.Throws<InvalidDataException>(() => Decode(bytes));
        Assert.Throws<InvalidDataException>(() => Decode(bytes[..(offset - 1)]));
    }

    private sealed class ForwardOnlyStream(Stream backing) : Stream
    {
        public override bool CanRead => true;
        public override bool CanWrite => true;
        public override bool CanSeek => false;
        public override void Flush() => backing.Flush();
        public override int Read(byte[] bytes, int offset, int count) => backing.Read(bytes, offset, count);
        public override void Write(byte[] bytes, int offset, int count) => backing.Write(bytes, offset, count);
        public override long Length => throw new NotSupportedException();
        public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }
        public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
        public override void SetLength(long value) => throw new NotSupportedException();
    }

    [Fact]
    [Trait("Tier", "Pinned")]
    public void InterruptedRoundCanPublishV12AndV13AndRejectAChangedRngOnRetry()
    {
        var old = Decode(V12);
        Assert.Equal(new byte[] { 0, 0, 0, 2, 2, 2 }, old.KeptSpins);
        Assert.Equal(new double[] { -2, -2 }, old.EnergyPerDraw);
        Assert.Equal(638000000000000000L, old.TimestampUtc.Ticks);
        var graph = SwAccumulatorProbeTests.Triangle();
        var cold = new SweepBatch(.5, 0, MeasurementRole.Sweep, 17, new(0, 2));
        var hot = cold with { Temperature = 1, Seed = 41 };
        var root = Directory.CreateTempSubdirectory("spcx-mixed-");
        try
        {
            using (var writer = SweepArchiveWriter.Create(root.FullName,
                new("mixed", "triangle", "vertices", 4, new() { SpinsEvery = 1 }), graph))
                writer.BeginRound(1, [cold, hot]);
            string manifestPath = Path.Combine(root.FullName, "archive.json");
            var manifest = JsonNode.Parse(File.ReadAllText(manifestPath))!;
            Assert.True(manifest["run"]!.AsObject().Remove("checkpoint_encoding"));
            File.WriteAllText(manifestPath, manifest.ToJsonString());
            string hash = Convert.ToHexString(SHA256.HashData(V12));
            File.WriteAllBytes(Path.Combine(root.FullName, "rounds", "00000001", "checkpoints", $"{cold.Id}.{hash}.spcx"), V12);
            using var resumed = SweepArchiveWriter.Open(root.FullName);
            resumed.ResumeRound(1);
            Assert.Equal(hot, Assert.Single(resumed.Pending()));
            var prior = new SpcRunResult { Accumulator = old, Graph = graph };
            resumed.Store(cold, prior);
            Assert.Throws<InvalidDataException>(() => resumed.Store(cold,
                new() { Accumulator = old with { RngState2 = 99 }, Graph = graph }));
            resumed.Store(hot, new() { Accumulator = old with { Temperature = 1 }, Graph = graph });
            resumed.Publish();
            var saved = SweepArchive.Open(root.FullName);
            Assert.Equal(hash, saved.Measurements.Single(m => m.BatchId == cold.Id).Checkpoint.Sha256);
            Assert.Equal(old.KeptSpins, saved.ReadCheckpoint(cold.Id).KeptSpins);
            Assert.Equal(old.KeptSpins, saved.ReadCheckpoint(hot.Id).KeptSpins);
            string path = saved.Measurements.Single(m => m.BatchId == hot.Id).Checkpoint.Path;
            Assert.Equal(13, BinaryPrimitives.ReadInt32LittleEndian(File.ReadAllBytes(Path.Combine(root.FullName, path)).AsSpan(4)));
        }
        finally { root.Delete(recursive: true); }
    }

    private const string IrisArchive = "SPC_V12_COLOR_ARCHIVE";
    private sealed class SavedColorsFactAttribute : FactAttribute
    {
        public SavedColorsFactAttribute()
        {
            if (string.IsNullOrEmpty(Environment.GetEnvironmentVariable(IrisArchive)))
                Skip = $"Set {IrisArchive} to a v12 sweep archive with retained Potts colors.";
        }
    }

    [SavedColorsFact]
    [Trait("Tier", "Qualification")]
    public void HistoricColorArchiveRoundTripsThroughTheProductionWriter()
    {
        string original = Environment.GetEnvironmentVariable(IrisArchive)!;
        var source = SweepArchive.Open(original);
        var copy = Directory.CreateTempSubdirectory("iris-spcx-");
        try
        {
            var graph = source.ReadGraph();
            using var writer = SweepArchiveWriter.Create(copy.FullName, source.Manifest.Run, graph);
            writer.BeginRound(1, source.Measurements.Select(m => m.Task));
            foreach (var row in source.Measurements)
                writer.Store(row.Task, new() { Accumulator = source.ReadCheckpoint(row.BatchId), Graph = graph });
            var saved = writer.Publish();
            long before = 0, after = 0, colors = 0;
            foreach (var row in saved.Measurements)
            {
                var prior = source.Measurements.Single(m => m.BatchId == row.BatchId);
                byte[] legacy = File.ReadAllBytes(Path.Combine(original, prior.Checkpoint.Path));
                Assert.Equal(12, BinaryPrimitives.ReadInt32LittleEndian(legacy.AsSpan(4)));
                var expected = source.ReadCheckpoint(row.BatchId);
                var actual = saved.ReadCheckpoint(row.BatchId);
                Assert.NotNull(expected.KeptSpins);
                Assert.Equal(expected.KeptSpins, actual.KeptSpins);
                Assert.Equal(expected.CoMembershipCount, actual.CoMembershipCount);
                Assert.Equal(expected.MagPerDraw, actual.MagPerDraw);
                Assert.Equal(expected.TimestampUtc, actual.TimestampUtc);
                colors += actual.KeptSpins!.LongLength;
                before += legacy.LongLength;
                after += new FileInfo(Path.Combine(copy.FullName, row.Checkpoint.Path)).Length;
            }
            Assert.True(colors > 0);
            output.WriteLine($"{saved.Measurements.Length} checkpoints, {colors} retained colors, {before} v12 bytes, {after} v13 bytes.");
        }
        finally { copy.Delete(recursive: true); }
    }
}
