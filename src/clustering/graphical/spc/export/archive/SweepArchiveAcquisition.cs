using System.Collections.Generic;
using System.Linq;
using Clustering.Graphical.SPC.Profiling;
using Clustering.Graphical.SPC.Runtime.Execution;
using Clustering.Graphical.SPC.Runtime.Execution.Sinks;
using Graphs.Primitives;

namespace Clustering.Graphical.SPC.Export;

/// <summary>Publish the fixed-grid survey and any separately acquired equilibrium pass as they complete.</summary>
public sealed class SweepArchiveAcquisition(SweepArchiveWriter writer, IReadOnlyDictionary<string, TemperatureCutSpec> cuts)
{
    internal SpcBatchResult RunBatch(SpcExecutor executor, CsrGraph graph, IReadOnlyList<SpcTaskSpec> tasks,
        SpcExecutionOptions options, MeasurementRole role)
    {
        // A fully resumed round may never call Store, so verify its sampler inputs before any cache hit.
        foreach (int q in tasks.Select(t => t.Q).Distinct()) writer.VerifySampler(graph, q);
        var cache = options.FrameSink ?? NullFrameSink.Instance;
        int revision = role == MeasurementRole.Sweep ? 1 : 2;
        var existing = writer.ReadPlanIfPresent(revision)?.Tasks.ToDictionary(b => (b.Temperature, b.Replica));
        var cached = tasks.Where(cache.TaskAlreadyCompleted).ToHashSet();
        var batches = tasks.ToDictionary(task => task, task =>
        {
            bool unknownSeed = existing?.TryGetValue((task.Temperature, task.ReplicaIndex), out var planned) == true
                ? planned.Seed is null : cached.Contains(task);
            return new SweepBatch(task.Temperature, task.ReplicaIndex, role, unknownSeed ? null : task.BaseSeed,
                task.Budget, role == MeasurementRole.Equilibrium ? task.Accumulation : null);
        });
        writer.BeginRound(revision, batches.Values, cuts);
        var pending = writer.Pending().Select(b => b.Id).ToHashSet();
        var sink = new BatchSink(writer, batches, pending, cache, cached);
        var result = executor.RunBatch(graph, tasks, default, options with { FrameSink = sink });
        writer.Publish();
        return result;
    }

    private sealed class BatchSink(SweepArchiveWriter writer, Dictionary<SpcTaskSpec, SweepBatch> batches,
        HashSet<string> pending, IFrameSink cache, HashSet<SpcTaskSpec> cachedTasks) : IFrameSink
    {
        public bool TaskAlreadyCompleted(SpcTaskSpec task) =>
            !pending.Contains(batches[task].Id) || cachedTasks.Contains(task);

        public SpcRunResult? TryLoad(SpcTaskSpec task, CsrGraph graph)
        {
            var batch = batches[task];
            if (!pending.Contains(batch.Id))
                return new() { Graph = graph, Accumulator = writer.LoadCompleted(batch) };
            var cached = cache.TryLoad(task, graph);
            if (cached is not null) writer.Store(batch, cached);
            return cached;
        }

        public void Accept(SpcTaskSpec task, SpcRunResult result)
        {
            writer.Store(batches[task], result);
            cache.Accept(task, result);
        }
    }
}
