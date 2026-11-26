using System;
using System.IO;
using System.Text;
using Archivory;
using Clustering.Graphical.Indexing;

namespace Clustering.Graphical.SPC.Runtime.Core.Sampler;

/// <summary>SPCX v12–v14. Named draw counts extend the v13 payload when requested.</summary>
public sealed class AccumulatorSerializer : BinarySerializerBase<Accumulator>
{
    public static AccumulatorSerializer Instance { get; } = new();
    public override string DefaultFileExtension => ".spcx";
    private const uint Magic = 0x58435053;
    private readonly CheckpointEncoding _encoding;

    public AccumulatorSerializer() : this(new CheckpointEncoding()) { }

    public AccumulatorSerializer(CheckpointEncoding encoding)
    {
        ArgumentNullException.ThrowIfNull(encoding);
        if (!Enum.IsDefined(encoding.Codec) || !Enum.IsDefined(encoding.Level))
            throw new ArgumentOutOfRangeException(nameof(encoding));
        _encoding = encoding;
    }

    public override void WriteTo(Accumulator value, Stream stream)
    {
        ArgumentNullException.ThrowIfNull(value);
        var arrays = new SpcxArrays(_encoding);
        using var w = new BinaryWriter(stream, Encoding.UTF8, leaveOpen: true);
        w.Write(Magic);
        w.Write(value.DrawMembership == null ? 13 : 14);
        w.Write(value.Temperature);
        w.Write(value.Q);
        w.Write(value.ReplicaIndex);
        w.Write(value.DrawCount);
        arrays.WriteVector(w, "spins", value.Spins);
        arrays.WriteVector(w, "cluster_size_histogram", value.ClusterSizeHistogram);
        w.Write(value.RngState0);
        w.Write(value.RngState1);
        w.Write(value.RngState2);
        w.Write(value.RngState3);
        w.Write(value.RunningSumSqClusterSizes);
        w.Write(value.RunningSumSqClusterSizesExcl);
        w.Write(value.RunningSumEnergy);
        w.Write(value.RunningSumEnergySq);
        w.Write(value.RunningSumMag);
        w.Write(value.RunningSumMagSq);
        WriteRecord("", value.EnergyPerDraw, value.MagPerDraw, value.SumSqClusterSizesPerDraw, value.MaxClusterSizePerDraw);
        Optional("bond_formed_count", value.BondFormedCount);
        Optional("spin_agreement_count", value.SpinAgreementCount);
        Optional("cluster_size_per_node", value.SumClusterSizePerNode);
        Optional("giant_per_node", value.SumInGiantClusterPerNode);
        Optional("co_membership_count", value.CoMembershipCount);

        bool hasBurn = value.BurnInEnergyPerDraw != null || value.BurnInMagPerDraw != null ||
            value.BurnInSumSqClusterSizesPerDraw != null || value.BurnInMaxClusterSizePerDraw != null;
        w.Write(hasBurn);
        if (hasBurn) WriteRecord("burn_in_", value.BurnInEnergyPerDraw, value.BurnInMagPerDraw,
            value.BurnInSumSqClusterSizesPerDraw, value.BurnInMaxClusterSizePerDraw);
        Optional("exact_cluster_size_histogram", value.ExactClusterSizeHistogram);
        Kept("kept_partitions", value.PartitionEvery, value.KeptPartitions);
        Kept("kept_spins", value.SpinsEvery, value.KeptSpins);
        w.Write(value.TimestampUtc.Ticks);
        if (value.DrawMembership is { } membership)
        {
            membership.Validate(value.Spins.Length, value.DrawCount);
            w.Write((int)membership.Partition);
            w.Write(membership.Every);
            w.Write(Convert.FromHexString(membership.Counts.ReferenceId));
            w.Write(membership.Counts.Draws);
            w.Write(membership.Counts.Recognized.Length);
            arrays.WriteData(w, "recognized", membership.Counts.Recognized);
            arrays.WriteVector(w, "site_membership", membership.Counts.SiteCounts);
        }

        void Optional<T>(string name, T[]? values) where T : unmanaged
        {
            w.Write(values != null);
            if (values != null) arrays.WriteVector(w, name, values);
        }

        void Kept<T>(string name, int interval, T[]? values) where T : unmanaged
        {
            w.Write(values != null);
            if (values == null)
            {
                if (interval != 0) throw new ArgumentException($"Missing SPCX {name} with a nonzero thinning interval.");
                return;
            }
            if (KeptLength(interval, value.DrawCount, value.Spins.Length) != values.Length)
                throw new ArgumentException($"SPCX {name} length differs from its retained-draw and site counts.");
            w.Write(interval);
            arrays.WriteVector(w, name, values);
        }

        void WriteRecord(string prefix, double[]? energy, double[]? mag, long[]? sumSq, int[]? maxSize)
        {
            if (energy == null || mag == null || sumSq == null || maxSize == null || mag.Length != energy.Length ||
                sumSq.Length != energy.Length || maxSize.Length != energy.Length)
                throw new ArgumentException($"SPCX {prefix}per-draw series must all be present with the same length.");
            w.Write(energy.Length);
            arrays.WriteData(w, prefix + "energy", energy);
            arrays.WriteData(w, prefix + "magnetization", mag);
            arrays.WriteData(w, prefix + "sum_sq_cluster_sizes", sumSq);
            arrays.WriteData(w, prefix + "max_cluster_size", maxSize);
        }
    }

    public override Accumulator ReadFrom(Stream stream)
    {
        using var r = new BinaryReader(stream, Encoding.UTF8, leaveOpen: true);
        if (r.ReadUInt32() != Magic) throw new InvalidDataException("Not an SPCX checkpoint.");
        int version = r.ReadInt32();
        if (version is not (12 or 13 or 14)) throw new InvalidDataException($"Unsupported SPCX version {version}.");
        var arrays = new SpcxArrays(_encoding, legacy: version == 12);
        double temperature = r.ReadDouble();
        int q = r.ReadInt32(), replica = r.ReadInt32(), draws = r.ReadInt32();
        var spins = arrays.ReadVector<int>(r, "spins");
        var histogram = arrays.ReadVector<long>(r, "cluster_size_histogram");
        ulong s0 = r.ReadUInt64(), s1 = r.ReadUInt64(), s2 = r.ReadUInt64(), s3 = r.ReadUInt64();
        double sumSqSizes = r.ReadDouble(), sumSqSizesExcl = r.ReadDouble();
        double sumEnergy = r.ReadDouble(), sumEnergySq = r.ReadDouble();
        double sumMag = r.ReadDouble(), sumMagSq = r.ReadDouble();
        var record = ReadRecord("");
        var bonds = Optional<int>("bond_formed_count");
        var agreement = Optional<int>("spin_agreement_count");
        var sizes = Optional<double>("cluster_size_per_node");
        var giant = Optional<double>("giant_per_node");
        var co = Optional<int>("co_membership_count");
        var burn = r.ReadBoolean() ? ReadRecord("burn_in_") : default;
        var exact = Optional<long>("exact_cluster_size_histogram");
        var partitions = Kept<int>("kept_partitions", out int partitionEvery);
        var keptSpins = Kept<byte>("kept_spins", out int spinsEvery);
        var timestamp = new DateTime(r.ReadInt64(), DateTimeKind.Utc);
        DrawMembershipResult? membership = null;
        if (version == 14)
        {
            var partition = (DrawPartitionKind)r.ReadInt32();
            int every = r.ReadInt32();
            string referenceId = Convert.ToHexString(r.ReadBytes(32));
            int scored = r.ReadInt32(), names = r.ReadInt32();
            long length = spins.Length * (names + 1L);
            if (names <= 0 || names > spins.Length || length > Array.MaxLength)
                throw new InvalidDataException("Invalid SPCX membership dimensions.");
            var recognized = arrays.ReadData<int>(r, "recognized", names);
            var counts = arrays.ReadVector<int>(r, "site_membership", (int)length);
            membership = new(partition, every, new MembershipCounts(referenceId, scored, recognized, counts));
            membership.Validate(spins.Length, draws);
        }
        return new Accumulator
        {
            Temperature = temperature, Q = q, ReplicaIndex = replica, DrawCount = draws,
            Spins = spins, ClusterSizeHistogram = histogram,
            RngState0 = s0, RngState1 = s1, RngState2 = s2, RngState3 = s3,
            RunningSumSqClusterSizes = sumSqSizes, RunningSumSqClusterSizesExcl = sumSqSizesExcl,
            RunningSumEnergy = sumEnergy, RunningSumEnergySq = sumEnergySq,
            RunningSumMag = sumMag, RunningSumMagSq = sumMagSq,
            EnergyPerDraw = record.Energy, MagPerDraw = record.Mag,
            SumSqClusterSizesPerDraw = record.SumSq, MaxClusterSizePerDraw = record.MaxSize,
            BurnInEnergyPerDraw = burn.Energy, BurnInMagPerDraw = burn.Mag,
            BurnInSumSqClusterSizesPerDraw = burn.SumSq, BurnInMaxClusterSizePerDraw = burn.MaxSize,
            BondFormedCount = bonds, SpinAgreementCount = agreement, CoMembershipCount = co,
            SumClusterSizePerNode = sizes, SumInGiantClusterPerNode = giant, ExactClusterSizeHistogram = exact,
            KeptPartitions = partitions, PartitionEvery = partitionEvery, KeptSpins = keptSpins, SpinsEvery = spinsEvery,
            TimestampUtc = timestamp, DrawMembership = membership
        };

        T[]? Optional<T>(string name) where T : unmanaged => r.ReadBoolean() ? arrays.ReadVector<T>(r, name) : null;

        T[]? Kept<T>(string name, out int interval) where T : unmanaged
        {
            bool present = r.ReadBoolean();
            interval = present ? r.ReadInt32() : 0;
            return present ? arrays.ReadVector<T>(r, name, KeptLength(interval, draws, spins.Length)) : null;
        }

        (double[] Energy, double[] Mag, long[] SumSq, int[] MaxSize) ReadRecord(string prefix)
        {
            int n = r.ReadInt32();
            return (arrays.ReadData<double>(r, prefix + "energy", n),
                arrays.ReadData<double>(r, prefix + "magnetization", n),
                arrays.ReadData<long>(r, prefix + "sum_sq_cluster_sizes", n),
                arrays.ReadData<int>(r, prefix + "max_cluster_size", n));
        }
    }

    private static int KeptLength(int interval, int draws, int sites)
    {
        if (interval <= 0 || draws < 0) throw new InvalidDataException("Invalid SPCX thinning interval or draw count.");
        long length = ((draws + (long)interval - 1) / interval) * sites;
        if (length > Array.MaxLength) throw new InvalidDataException("SPCX retained matrix exceeds the supported array length.");
        return (int)length;
    }
}
