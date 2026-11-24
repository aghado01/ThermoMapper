# Declarative SPC sweep analysis and archival

Implementation plan, 2026-11-23. The first deliverable is to open the saved Iris sweep, request both `chi_m * T / N` and `chi_m / N`, and join either curve to the measured partition at every temperature. Changing the formula should take one analysis call with zero sampler calls. BWD Figure 7 becomes a named preset for this workflow. [Verified Iris comparison](../spc-BARS/stopping-theory-primer.md#1216-why-iris-reads-differently-and-how-bwd-and-domany-read-it)

## What the caller declares

Proposed JSON fragment for the Iris preset, alongside its existing graph and fixed-grid acquisition settings. The same `analysis` block can be supplied to a later `extract` call.

```json
{
  "retention": {
    "edge_statistics": ["fk_co_membership"]
  },
  "partitions": {
    "spin_correlation_cut": {
      "at": "each_measured_temperature",
      "replicas": "pool_measured_draws",
      "edge_statistic": "spin_agreement_from_fk_connectivity",
      "threshold": { "greater_than": 0.5 },
      "periphery": "link_to_strongest_neighbor"
    }
  },
  "analysis": {
    "series": {
      "magnetization_fluctuation": "chi_m * T / N",
      "susceptibility_per_site": "chi_m / N",
      "heat_capacity_per_site": "C_v / N"
    },
    "cluster_sizes": { "partition": "spin_correlation_cut", "rank_order": "descending", "take": 5 }
  }
}
```

The partition name is a caller-defined reference. Node IDs are input-row IDs in the recorded graph order. Cluster labels and size ranks are local to a cut. A scalar-only analysis needs the measured moments, temperature and system size. A size or overlap analysis needs the saved labels. A different threshold needs the appropriate edge counts and the exact graph. On a live run, resolve the union of the requested analysis inputs and explicit retention and record that resolution. On replay, identify the precise missing input for each unavailable operation. The existing per-draw scalar record and the independent thinning choices for spins and FK labels are part of the sampler contract. [SW retention decisions](sw-retention-brief.md)

For example, the proposed invocation `userrepl extract --run-dir <saved-run> --analysis analysis.json` reads an analysis specification against an existing run. Naming a saved cut reuses its labels. Supplying a new cut definition creates a separate partition result. Omitting both asks only for the scalar series. Each result records the effective cut definition and measurement set where applicable.

## From a completed task to a reusable sweep

| Artifact | Owner and contents | Subsequent use |
| --- | --- | --- |
| Run manifest, JSON | SPC supplies the versioned schema, resolved acquisition and retention, dataset and row-order identity, ordered CSR fingerprint and a relocatable graph reference. Archivory writes the document atomically. | Resolve physical temperature, site count, graph, seed policy and record versions on another invocation. |
| Measurement records, JSONL | One record per completed acquisition task. Carry run identity, exact round-trippable temperature, sweep or equilibrium role, replica, batch ID, seed provenance, burn-in and measured draw count, available scalar sums, and the relative checkpoint reference and digest. | Pool sufficient statistics, fit named curves, inspect individual replicas and track grid coverage. |
| Accumulators, binary SPCX | Retain the existing write-once checkpoint. Edge counts, per-draw scalars and optional thinned spin/FK arrays stay with their owning task. | Recut at a different threshold or examine replica and draw variability. Arrays indexed by edge slot use the recorded CSR order. |
| Extracted partitions | SPC records the cut definition, graph and node identity, temperature, pooling rule and exact input measurement IDs. Store one label vector per cut, inline in JSONL for the Iris reference. Larger vectors may use a referenced binary payload with the same logical record. | Recover every cluster, change the displayed ranks, compare memberships between temperatures or inspect an earlier cut after adding a replica. |
| Analysis products | Record the requested formulas, resolved definitions and input revision with the result. Project scalar series and sizes through Archivory.Tabular. Render CSV and figures from that result. | Compare normalizations, regenerate a paper figure or hand a named series and its aligned cuts to BARS. |

SPC owns the physics, partitions, record identities and merge rules. Archivory owns stream and file I/O. Graph construction continues to produce a neutral CSR artifact. Keep one graph per distinct construction and verify its content on replay. For an existing run, use its validated graph reconstruction where available. Record which provenance an older manifest actually supplies. [Archivory](../../docs/Archivory/Archivory.md) · [Existing task sink](../../src/clustering/graphical/spc/runtime/execution/sinks/SpcxDiskFrameSink.cs) · [Current extraction path](../../src/user-repl/commands/ExtractCommand.cs)

## Implementation sequence

| Slice | Change and deliverable | Acceptance |
| --- | --- | --- |
| 1. Read and analyze an existing sweep | Adapt completed sweep-role accumulators to an in-memory record grouped by temperature. Introduce one immutable analysis config. Reuse the Potts reductions, pooled edge-correlation calculation and component cut. Resolve the formula strings at the boundary to typed observable, multiplication and division operations over registered symbols. Return named scalar series, partitions and their input references independently. | Scalar-only frames produce both `chi_m` normalizations. Unequal-length replicas pool their sums and draw counts before variance. Test strict threshold equality, optional strongest-neighbor linking, tied sizes, and missing edge counts. Changing the number of displayed ranks preserves memberships. |
| 2. Add the Archivory read path | Add streaming typed JSONL reading to Archivory.Jso with matching serializer options, record location on a decoding error, and caller-owned DTOs. Reuse the existing atomic bulk writer to publish immutable JSONL segments. Use the existing JSON document writer for manifest publication with the current source-generated serializer options. | Round-trip records and stream a large sequence without materializing it all. A malformed committed record reports its file and line. An interrupted segment write leaves the previous published revision readable. Test these cases in Archivory with ordinary records. |
| 3. Record acquisition and cut revisions | Introduce an SPC archive writer and reader in the SPC export layer. Preserve task checkpoints and publish the compact measurement index and partition records through Archivory. The run coordinator owns publication. Workers can finish tasks in any order. Verify relative references, graph identity and payload digests on consumption. | Append a temperature, append an independent replica at an existing temperature, retry a completed task, and interrupt between checkpoint and index publication. Each published revision reopens consistently. Replaying a recorded acquisition round recovers its completed tasks exactly once. A changed payload with the same task identity is a conflict. |
| 4. Wire the normal entry points and migrate the preset | Route live `spc` and post-run `extract` through the same analysis engine. Give the chosen-temperature analyzer its own explicit named input series. Migrate the Iris preset, summary CSVs, figures and help. Support analyzing the existing versioned manifest/SPCX recordings in place. In the final cleanup commit remove the paper-specific production flags, profile DTO and exporter once their callers have moved. | An analysis-only run succeeds on a saved scalar record with a known site count. A recut from retained counts changes only the requested cut and its dependent outputs. Live and reopened results agree at all temperatures. Other presets retain their explicit or previously resolved analyzer and peripheral-capture behavior. |
| 5. Hand measured results to BARS-SPC | Expose one revision's named series, measured temperatures, measured draw counts and aligned node memberships. Supply per-replica measurements and cuts when requested and supported. A later acquisition round can add a temperature or an independent replica and publish another revision. See the [manual acquisition and BARS fitting brief](../spc-BARS/manual-sweep-refinement-brief.md) for slices 5A–5D. | A held-out-temperature replay can select its response by name and distinguish the warm fluctuation peak from the later structural split. Bayesian fitting, spending and stopping policy have their own [refinement design](../spc-BARS/thermal-profile-refinement-design.md). |

### Statistical and archival details

- Define `chi_m = (N/T) Var(m)` for normalized Potts magnetization, `C_v = Var(E)/T²` for total energy, and `chi_fk = ⟨Σ |c|²⟩/N` for sampled FK components. `N` is the number of sites in the measured graph. Resolve `chi_m * T / N` directly from the pooled moments as `Var(m)`. Record both the requested expression and its definition. A cluster-local response would require its own measured fluctuations. [Potts reductions](../../src/graphs/models/potts/observables) · [Existing sweep reduction](../../src/clustering/graphical/spc/profiling/SweepProfile.cs)
- A measurement batch initially means one independently seeded, completed replica task. Reserve its identity in the acquisition plan before dispatch. A retry uses that identity and seed. An additional replica gets a new one. Pool only the selected sweep batches, retaining the chosen-temperature equilibrium pass under its own role. Each temperature reports its actual coverage. This permits analysis of explicitly partial sweeps and a completeness check for parity runs.
- Write complete task payloads, seal the round's JSONL segment, then atomically publish a manifest revision referencing it. Keep earlier revision inputs addressable. Where compact scalar sums also appear in SPCX, generate the index record from the same completed accumulator and check agreement on import. After an interrupted round, reconcile existing payloads against the recorded task plan and verify identity before reuse. Only the coordinator publishes a given run revision. This uses Archivory's existing file replacement guarantees. Power-loss durability would require a separate guarantee. [JSONL writer](../../src/archivory/jso/JsonArtifactWriter.cs) · [Atomic file writer](../../src/archivory/ArtifactFile.cs)
- Use the existing tabular and binary formats first. Measure archive bytes, write time and replay time on Iris and a larger Landsat sweep before choosing a default binary threshold for extracted labels or introducing chunking. Keep the logical record readable with either payload encoding.

## Qualification on the saved Iris run

Use [the five-rank reference run](../../artifacts/bwd1997-iris-profile/20261124T043005.466Z/manifest.json) produced by [the seeded preset](../../presets/spc/bwd1997-iris-profile.json). The first gate uses its current checkpoints and calls the sampler zero times. Legacy published scientific results and the new output format can be compared independently.

1. Recover 451 ordered temperatures, four sweep replicas and 4,000 measured draws at each temperature. Match the saved pooled variance within absolute tolerance `1e-12`, all 67,650 memberships up to a within-temperature label permutation, and every ranked size including absent ranks. Exclude the separate equilibrium pass.
2. At T = 0.044471481332288454, recover `chi_m * T / N ≈ 0.01735761538627` and `chi_m / N ≈ 0.39030890958`. The sizes are 88, 46, 4, 4, 4, 2, 2. Verify that both formulas use the same partition and that requesting three ranks leaves the full label vector available.
3. Compare pooled cuts across the measured intervals in the [BARS design](../spc-BARS/thermal-profile-refinement-design.md). At T ≈ 0.04447 the largest component still holds 44 versicolor and 44 virginica. At T ≈ 0.07063 the three largest components are pure groups of 41 setosa, 39 versicolor and 25 virginica. Species labels enter only when scoring the result.
4. Reopen the new archive in a fresh process. Recompute scalar series from the indexed moments, recut from the verified graph and checkpoint counts, and rerun the interrupted-round and duplicate-publication checks. Run the owning Archivory and SPC/VizCore tests at the relevant slice boundaries. Agreement with the saved run establishes implementation parity. Absolute agreement with the published BWD curve remains an empirical question.

## Slice 1 report

The C# entry point is `SavedSweep.Open(runDirectory).Analyze(config)`. The replay adapter reads the fixed-grid sweep checkpoints one temperature at a time, retaining the pooled moments and any available FK correlation field. `MeasuredSweep.FromFrames` accepts in-memory sweep frames. A scalar request uses the recorded site count. A cut request materializes the graph and checks the ordered CSR fingerprint when the manifest supplies one. The result exposes the measured temperature and replica axis, named series with their resolved formulas, named assignments, and a separate ranked-size projection. [C# usage](../../docs/Clustering/SpcAnalysis.md#post-run-sweep-analysis)

The saved-Iris qualification uses `SPC_IRIS_REFERENCE_RUN` to locate the five-rank reference run. It reconstructed both susceptibility normalizations and every partition at 451 temperatures, comparing all 67,650 memberships up to local label permutation and all reported ranks. The direct variance met the planned absolute tolerance of `1e-12`. The small-graph tests cover heterogeneous replica budgets, exact threshold equality, missing counts, scalar replay with the source dataset removed, and partial replica coverage. [Qualification test](../../tests/VizCore.Tests/SavedIrisSweepTests.cs) · [Reduction and cut tests](../../tests/VizCore.Tests/MeasuredSweepTests.cs)

The full VizCore slice ran with the Iris qualification enabled. It passed 713 tests, with two existing skips and zero failures. [Test receipt](../../artifacts/bwd-profile-tests/test-select/20261123_221201-slice/Slice.trx)

## Slices 2 and 3 report

Archivory.Jso now streams typed JSONL from a file or a caller-owned stream with the writer's serializer settings. Decoding errors report the source and physical line. The existing run manifest uses Archivory's atomic document writer. All 22 Archivory tests passed, including a 50,000-record stream and an interrupted replacement of a committed segment. [Reader tests](../../tests/archivory/JsonArtifactReaderTests.cs) · [Receipt](../../artifacts/sweep-archive-tests/Archivory.trx)

The SPC export API publishes numbered revisions. The coordinator records the task plan before dispatch and can reconcile completed SPCX files on restart. Each revision references the cumulative measurement segments and its own complete cut records. The small-graph tests cover out-of-order completion, an additional temperature, an independently seeded replica with a different draw budget, and the equilibrium role at the same temperature. They interrupt publication after sealing the measurement segment, reopen historical revisions, exercise both label encodings, and detect conflicting payloads and digest failures. [Usage](../../docs/Clustering/SpcAnalysis.md#saving-and-reopening-a-sweep-revision) · [Recovery tests](../../tests/VizCore.Tests/SweepArchiveTests.cs)

The Iris import accounted for all 1,804 sweep checkpoints. Each archived SPCX digest matches an original file. The imported task seeds are recorded as unknown because the source manifest and checkpoints omit individual initial seeds. The archive occupies 57,638,545 logical bytes, including 55,745,404 for SPCX, 1,154,982 for the measurement index and 359,008 for the inline partition records. The import and its in-process parity checks together took 70.1 seconds on this host. A Landsat storage comparison is still open before selecting an automatic threshold for binary labels. [Published Iris revision](../../artifacts/sweep-archive-tests/iris-five-rank-v1/revisions/00000001.json) · [Import receipt](../../artifacts/sweep-archive-tests/ArchiveImport.trx)

A fresh test process reopened revision 1. The scalar-only index and the checkpoint-based reductions agreed at all 451 temperatures. Recutting the verified graph reproduced every archived label. The independent CSV comparison matched both susceptibility normalizations, all 67,650 memberships up to local label permutation, and every reported size rank. The largest component at T = 0.04447148 contained 44 versicolor and 44 virginica. At T = 0.07062993 the three largest consisted of 41 setosa, 39 versicolor and 25 virginica respectively. The archive replay and reference assertions took 37.4 seconds during the full suite. The suite passed 717 tests with two existing skips. [Fresh-process receipt](../../artifacts/bwd-profile-tests/test-select/20261124_063847-slice/Slice.trx)

## Slice 4 report

The live `spc` command accepts the declarative analysis blocks in a preset or through `--analysis`. The Iris preset selects `magnetization_fluctuation` as its detector input, requests a second normalization and ranks five clusters from the same named cut. The coordinator records the resolved retention, detector expression, graph fingerprint and survey inputs. It stores the equilibrium pass under its own role when that pass is needed. Runs without an analysis request continue to write native checkpoints. [Iris preset](../../presets/spc/bwd1997-iris-profile.json) · [CLI examples](../../docs/Clustering/SpcAnalysis.md#running-the-iris-analysis-and-revisiting-a-cut)

`extract` accepts a run directory or a standalone revision archive. It can repeat a recorded request, reuse a named cut, or recut the retained edge counts. Scalar replay works with the dataset and graph absent. Each invocation publishes a separate analysis directory containing its request, resolved formulas, input coverage and products. The version 1.0 reader recovers the historical Figure 7 cut and graph fingerprint from the saved manifest. Ordinary fixed-grid extraction also uses the sweep role for its detector and the separate equilibrium checkpoint for chosen-temperature edges.

The migrated Iris preset ran from the input CSV with seed 42. It published 1,804 survey tasks in revision 1 and one equilibrium task in revision 2. The detector selected the historical equilibrium temperature, 7.559655169435432e-8. The live command, a second process running `extract`, and analysis of the original manifest and checkpoints produced byte-identical summary and membership tables and linear- and log-temperature SVGs. [Live analysis](../../artifacts/spc-slice4-tests/qualified/bwd1997-iris-profile/20261124T164345.667Z/analysis/20261124T164402.411Z-1690d65d/analysis.json) · [Reopened analysis](../../artifacts/spc-slice4-tests/qualified/bwd1997-iris-profile/20261124T164345.667Z/analysis/20261124T164403.901Z-37f478f8/analysis.json) · [Legacy replay](../../artifacts/spc-slice4-tests/legacy-recording/analysis/20261124T150810.834Z-b3b729da/analysis.json)

The full SPC/VizCore suite passed 723 tests with two existing skips. The CLI qualification compared both normalizations, all 67,650 memberships and all five ranks against the original five-rank reference. Command tests also cover partial scalar-only native replay, changing a threshold, ranking a saved cut after removing the binary payloads, and the other presets' detector and peripheral-capture choices. All 22 Archivory tests passed. [SPC/VizCore receipt](../../artifacts/bwd-profile-tests/test-select/20261124_084513-slice/Slice.trx) · [Archivory receipt](../../artifacts/spc-slice4-tests/Archivory.trx)
