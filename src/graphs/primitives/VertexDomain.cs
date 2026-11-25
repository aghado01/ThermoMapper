using System;
using System.Collections.Generic;
using System.IO;
using System.Security.Cryptography;
using System.Text;

namespace Graphs.Primitives;

/// <summary>Identity of the observations and their ordinal order, independent of graph weights.</summary>
public sealed record VertexDomain
{
    public string DatasetId { get; }
    public string NodeOrderId { get; }
    public int Count { get; }

    public VertexDomain(string datasetId, string nodeOrderId, int count)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(datasetId);
        ArgumentException.ThrowIfNullOrWhiteSpace(nodeOrderId);
        ArgumentOutOfRangeException.ThrowIfNegative(count);
        DatasetId = datasetId;
        NodeOrderId = nodeOrderId;
        Count = count;
    }

    /// <summary>Fingerprint a representation in this domain using length-delimited strings and little-endian integers.</summary>
    public string Fingerprint(string representation, Action<BinaryWriter> write)
    {
        using var hash = SHA256.Create();
        using var stream = new CryptoStream(Stream.Null, hash, CryptoStreamMode.Write);
        using (var writer = new BinaryWriter(stream, Encoding.UTF8, leaveOpen: true))
        {
            writer.Write(representation);
            writer.Write(DatasetId);
            writer.Write(NodeOrderId);
            writer.Write(Count);
            write(writer);
        }
        stream.FlushFinalBlock();
        return Convert.ToHexString(hash.Hash!);
    }

    /// <summary>Reorder a row vector under a caller-identified bijection into this domain.</summary>
    public T[] Align<T>(IReadOnlyList<T> rows, IReadOnlyList<int> sourceToDomain)
    {
        if (rows.Count != Count || sourceToDomain.Count != Count)
            throw new ArgumentException("The mapping must cover both orders.");
        var seen = new bool[Count];
        var result = new T[Count];
        for (int i = 0; i < Count; i++)
        {
            int v = sourceToDomain[i];
            if ((uint)v >= Count || seen[v]) throw new ArgumentException("Expected a bijective vertex mapping.");
            seen[v] = true;
            result[v] = rows[i];
        }
        return result;
    }
}
