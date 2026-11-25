using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.Linq;
using Clustering.Primitives;

namespace Clustering.Graphical.Indexing;

public sealed record ThermalLevel<T>(double Temperature, IndexedPartition<T> Partition);
public sealed record ThermalStep(double Cold, double Hot, ImmutableArray<MemberTransfer> Transfers,
    ImmutableArray<SuccessorDecision> Decisions);
public sealed record BranchObservation<T>(double Temperature, MembershipOccurrence<T> Occurrence);
public sealed record MembershipSample<T>(double Temperature, T Source, ClusterMembership Membership);
public sealed record ThermalTrace<T>(ImmutableArray<BranchObservation<T>> Observations,
    double LogTemperatureSpan, SuccessorDecision? Stop, double? FirstUnlinkedTemperature)
{
    public IEnumerable<MembershipSample<T>> TrackedSamples() => Observations.Select(o =>
        new MembershipSample<T>(o.Temperature, o.Occurrence.Source, o.Occurrence.Membership));
}

/// <summary>Adjacent transfers within one fixed-control family. The caller supplies the physically comparable cuts.</summary>
public sealed class ThermalLineage<T>
{
    public ImmutableArray<ThermalLevel<T>> Levels { get; }
    public ImmutableArray<ThermalStep> Steps { get; }
    public SuccessorRule Rule { get; }

    public ThermalLineage(IEnumerable<ThermalLevel<T>> levels, SuccessorRule? rule = null)
    {
        Rule = rule ?? new();
        Rule.Validate();
        Levels = [.. levels.OrderBy(level => level.Temperature)];
        if (Levels.IsEmpty) throw new ArgumentException("A thermal lineage needs a measured partition.");
        var steps = ImmutableArray.CreateBuilder<ThermalStep>();
        for (int i = 0; i < Levels.Length; i++)
        {
            var level = Levels[i];
            if (!double.IsFinite(level.Temperature) || level.Temperature <= 0)
                throw new ArgumentException("Thermal coordinates must be finite and positive.");
            if (i == 0) continue;
            var cold = Levels[i - 1];
            if (cold.Temperature == level.Temperature)
                throw new ArgumentException("Select one measured partition at each temperature for this control.");
            var transfer = cold.Partition.TransfersTo(level.Partition);
            steps.Add(new(cold.Temperature, level.Temperature, transfer.Cells, transfer.Interpret(Rule)));
        }
        Steps = steps.ToImmutable();
    }

    internal int LevelIndex(double temperature)
    {
        for (int i = 0; i < Levels.Length; i++)
            if (Levels[i].Temperature == temperature) return i;
        throw new ArgumentException($"No measured level at T={temperature:R}.");
    }

    /// <summary>Evaluate this fixed observation set at every measured level, even where it is not a cluster.</summary>
    public IEnumerable<MembershipSample<T>> FixedSamples(NamedMembership reference)
    {
        if (reference.Membership.Domain != Levels[0].Partition.Domain)
            throw new ArgumentException("Align the reference to the measured observation order.");
        return Levels.Select(l => new MembershipSample<T>(l.Temperature, l.Partition.Source, reference.Membership));
    }

    /// <summary>Follow the selected occurrence toward higher temperatures until its first stop or the hot boundary.</summary>
    public ThermalTrace<T> Trace(double temperature, int label)
    {
        int i = LevelIndex(temperature);
        var observations = ImmutableArray.CreateBuilder<BranchObservation<T>>();
        SuccessorDecision? stop = null;
        for (; i < Levels.Length; i++)
        {
            var level = Levels[i];
            var occurrence = level.Partition.Clusters.SingleOrDefault(c => c.Label == label)
                ?? throw new ArgumentException($"No assigned cluster {label} at T={level.Temperature:R}.");
            if (occurrence.Membership.Vertices.Length < Rule.MinClusterSize)
                throw new ArgumentException("The anchor is smaller than the configured minimum cluster size.");
            observations.Add(new(level.Temperature, occurrence));
            if (i == Steps.Length) break;
            var decision = Steps[i].Decisions.Single(d => d.From == label);
            if (decision.Successor is not int successor) { stop = decision; break; }
            label = successor;
        }
        // This is the measured endpoint span. A single observed level has zero span.
        return new(observations.ToImmutable(), Math.Log(observations[^1].Temperature) - Math.Log(temperature),
            stop, stop == null ? null : Steps[i].Hot);
    }
}
