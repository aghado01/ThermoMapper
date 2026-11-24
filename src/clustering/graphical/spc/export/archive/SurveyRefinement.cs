using System;
using System.Collections.Generic;
using System.Collections.Immutable;
using System.IO;
using System.Linq;
using System.Security.Cryptography;
using System.Threading;
using Clustering.Graphical.SPC.Runtime.Core.Sampler;
using Clustering.Graphical.SPC.Runtime.Execution;
using Clustering.Graphical.SPC.Runtime.Scheduling;

namespace Clustering.Graphical.SPC.Export;

public sealed record SurveyGridReceipt(string? RunId, int? BaseRevision, string? RevisionSha256, string? GraphSha256,
    string ColdEndpointCoverage, string HotEndpointCoverage, SurveyGridPreview Plan, ImmutableArray<SurveyReplica>? AdditionalReplicas = null);

public sealed record SurveyRefinementResult(SweepArchive Archive, int PlannedTasks, int ExecutedTasks);
public sealed record SurveyRefinementOptions(RunBudget? Budget = null, int? BaseSeed = null,
    WorkerBudgetPolicy? Parallelism = null, SurveySamplingSpec? RunManifestSampling = null);

/// <summary>Apply a preview to its published survey under the archive writer's lease.</summary>
public static class SurveyRefinement
{
    public static SurveyRefinementResult Acquire(SweepArchive basis, SurveyGridReceipt receipt, SurveyRefinementOptions? options = null,
        CancellationToken cancellation = default, Action<SweepBatch>? onStored = null)
    {
        var plan = ReopenPlan(basis, receipt);
        options ??= new();
        var additional = receipt.AdditionalReplicas ?? [];
        // A narrow planning window can select tasks while the fit still spans every observation.
        var nextGrid = plan.Grid.Enclose(basis.SurveyWindow()).Enclose(plan.ActiveWindow) with { IncludeWindowEndpoints = plan.IncludeWindowEndpoints };
        if (plan.Proposed.IsEmpty && additional.IsEmpty && nextGrid == basis.RecordedGrid)
            return new(basis, 0, 0);
        using var writer = SweepArchiveWriter.Open(basis.DirectoryPath);
        int target = checked(basis.Revision + 1);
        var existing = writer.ReadPlanIfPresent(target);
        int latest = writer.LatestRevision;
        if (latest >= target && existing?.Refinement?.BaseRevisionSha256 != receipt.RevisionSha256)
            throw new InvalidDataException($"Stale preview from revision {basis.Revision}. Latest published revision is {latest}.");
        var defaults = existing?.Refinement?.Sampling ?? basis.Plan?.Refinement?.Sampling ?? basis.Manifest.Run.Sampling ?? options.RunManifestSampling;
        var budget = options.Budget ?? defaults?.Budget ?? MeasuredBudget(basis);
        if (budget.BurnIn < 0 || budget.Cycles <= 0)
            throw new ArgumentException("A survey needs nonnegative burn-in and positive measured cycles.");
        int root = options.BaseSeed ?? defaults?.BaseSeed ?? RandomNumberGenerator.GetInt32(int.MaxValue);
        var source = new SurveyRoundSource(basis.RevisionSha256, plan.ActiveWindow, plan.Request, new(budget, root));
        var tasks = plan.Proposed.SelectMany(t => Enumerable.Range(0, plan.Request.ReplicasPerNewTemperature)
                .Select(rep => new SurveyReplica(t, rep))).Concat(additional)
            .Select(r => new SweepBatch(r.Temperature, r.Replica, MeasurementRole.Sweep,
                SpcSeedHelper.Derive(root, r.Temperature, r.Replica), budget)).ToArray();
        writer.BeginRound(target, tasks, refinement: source, grid: nextGrid);
        var pending = writer.Pending();
        if (pending.Length > 0)
        {
            var graph = basis.ReadGraph();
            var dispatch = pending.ToDictionary(batch => new SpcTaskSpec { Temperature = batch.Temperature, ReplicaIndex = batch.Replica,
                Q = basis.Manifest.Run.Q, Budget = batch.Budget, BaseSeed = batch.Seed, Accumulation = basis.Manifest.Run.Retention });
            new SpcExecutor().Run(graph, dispatch.Keys.ToArray(), cancellation, new()
            {
                Parallelism = options.Parallelism ?? new(), FrameSink = new RefinementSink(writer, dispatch, onStored)
            });
        }
        cancellation.ThrowIfCancellationRequested();
        return new(writer.Publish(), tasks.Length, pending.Length);
    }

    private static RunBudget MeasuredBudget(SweepArchive basis)
    {
        var budgets = basis.Measurements.Where(m => m.Task.Role == MeasurementRole.Sweep).Select(m => m.Task.Budget).Distinct().Take(2).ToArray();
        return budgets.Length == 1 ? budgets[0] : throw new ArgumentException("Specify a sweep budget for an archive with multiple or unknown survey budgets.");
    }

    private static SurveyGridPreview ReopenPlan(SweepArchive basis, SurveyGridReceipt receipt)
    {
        if (receipt.BaseRevision != basis.Revision || basis.Revision < 1 || receipt.RunId != basis.Manifest.Run.RunId ||
            receipt.GraphSha256 != basis.Manifest.Graph.Sha256 || receipt.RevisionSha256 != basis.RevisionSha256)
            throw new InvalidDataException("The preview belongs to a different survey, graph or base revision.");
        var grid = receipt.Plan.Grid;
        if (basis.RecordedGrid is { } stored && grid != (stored with { Coordinate = stored.Coordinate ?? grid.Coordinate }))
            throw new InvalidDataException("The preview differs from the archived grid definition.");
        var measured = basis.MeasuredGrid();
        var plan = SurveyGridPlanner.Preview(grid, measured, receipt.Plan.Request);
        if (!plan.Complete || !receipt.Plan.Complete || !plan.Proposed.SequenceEqual(receipt.Plan.Proposed) ||
            plan.ActiveWindow != receipt.Plan.ActiveWindow || plan.IncludeWindowEndpoints != receipt.Plan.IncludeWindowEndpoints ||
            plan.Reused.Length != receipt.Plan.Reused.Length || !plan.Reused.Zip(receipt.Plan.Reused)
                .All(p => p.First.Temperature == p.Second.Temperature && p.First.Replicas.SequenceEqual(p.Second.Replicas)) ||
            plan.Subdivisions.Length != receipt.Plan.Subdivisions.Length || !plan.Subdivisions.Zip(receipt.Plan.Subdivisions)
                .All(p => p.First.Gap == p.Second.Gap && p.First.Interior.SequenceEqual(p.Second.Interior)))
            throw new InvalidDataException("The preview is incomplete or differs from the base survey.");
        var additional = receipt.AdditionalReplicas ?? [];
        var expected = SurveyGridPlanner.NextReplicas(plan, additional.GroupBy(a => a.Temperature).Select(g => (g.Key, g.Count())));
        if (!additional.SequenceEqual(expected)) throw new InvalidDataException("Additional replica IDs differ from the base survey.");
        return plan;
    }

    private sealed class RefinementSink(SweepArchiveWriter writer, Dictionary<SpcTaskSpec, SweepBatch> tasks,
        Action<SweepBatch>? onStored) : IFrameSink
    {
        public bool TaskAlreadyCompleted(SpcTaskSpec task) => false;
        public void Accept(SpcTaskSpec task, SpcRunResult result)
        {
            var batch = tasks[task];
            writer.Store(batch, result);
            onStored?.Invoke(batch);
        }
    }
}
