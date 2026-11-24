using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Text;
using System.Text.Json;
using Archivory.Jso;
using Xunit;

namespace Archivory.Tests;

public sealed class JsonArtifactReaderTests
{
    private sealed record Sample(int RowId, string Value);

    [Fact]
    public void StreamsTypedRecordsWithWriterOptionsAndStopsBeforeMalformedTail()
    {
        var options = new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.KebabCaseLower };
        var writer = new JsonArtifactWriter(options);
        var reader = new JsonArtifactReader(options);
        using var stream = new MemoryStream();
        string longValue = new string('x', 20_000) + "π\nλ";
        writer.AppendRecord(new Sample(0, longValue), stream);
        for (int i = 1; i < 50_000; i++) writer.AppendRecord(new Sample(i, "v"), stream);
        stream.Write("{"u8);
        stream.Position = 0;
        using var records = reader.ReadRecords<Sample>(stream, "round.jsonl").GetEnumerator();
        Assert.True(records.MoveNext());
        Assert.Equal(new Sample(0, longValue), records.Current);
        Assert.True(stream.Position < stream.Length);
        for (int i = 1; i < 50_000; i++)
        {
            Assert.True(records.MoveNext());
            Assert.Equal(i, records.Current.RowId);
        }
        Assert.Contains("round.jsonl, line 50001", Assert.Throws<InvalidDataException>(() => records.MoveNext()).Message);
    }

    [Fact]
    public void HandlesLineEndingsAndReportsInvalidUtf8AtItsPhysicalLine()
    {
        var reader = new JsonArtifactReader();
        using var valid = new MemoryStream(Encoding.UTF8.GetBytes("\uFEFF1\r\n2"));
        Assert.Equal(new[] { 1, 2 }, reader.ReadRecords<int>(valid, "numbers"));
        Assert.True(valid.CanRead);
        using var invalid = new MemoryStream([49, 10, 34, 255, 34, 10]);
        Assert.Contains("bad, line 2", Assert.Throws<InvalidDataException>(
            () => reader.ReadRecords<JsonElement>(invalid, "bad").ToList()).Message);
    }

    [Fact]
    public void InterruptedBulkWritePreservesPreviousPublishedRecords()
    {
        var directory = Directory.CreateTempSubdirectory("json-segment-");
        try
        {
            string path = Path.Combine(directory.FullName, "records.jsonl");
            var writer = new JsonArtifactWriter();
            writer.WriteRecords(new[] { 1, 2 }, path);
            Assert.Throws<IOException>(() => writer.WriteRecords(FailPartway(), path));
            Assert.Equal(new[] { 1, 2 }, new JsonArtifactReader().ReadRecords<int>(path));
        }
        finally { directory.Delete(true); }

        static IEnumerable<int> FailPartway()
        {
            yield return 3;
            throw new IOException("Interrupted producer.");
        }
    }
}
