# SPC Engine

> The computational core of **superparamagnetic clustering (SPC)**, after Blatt, Wiseman and Domany. A coupling-weighted graph is treated as a ferromagnetic q-state Potts model. The engine samples it with the Swendsen–Wang cluster algorithm. It accumulates thermodynamic statistics and the per-edge currencies used for clustering, and runs temperature sweeps in parallel with checkpointing and reproducible seeding. · **Projects:** `Clustering.Graphical.SPC` (`runtime/**`), `Graphs.Models.Potts` · **Maturity:** core

## Overview

The engine samples a [coupling graph](../Graphs/GraphConstruction.md). The clustering session uses its frames for [profiles, partitions and hierarchies](./SpcAnalysis.md). The [manual survey workflow](./SpcSurvey.md) acquires the grid and publishes measurements for fitting and refinement. [Mapper](../TDA/Mapper.md) also uses the engine through `MapperSpcClusterer`.

```mermaid
flowchart LR
  subgraph Potts[Graphs.Models.Potts]
    FK[FkKernel] ; OBS[Observables] ; PMC[PottsModelConfig] ; BWD[BwdPottsCriticalEstimate]
  end
  subgraph Core[runtime/core]
    SPEC[SwRunSpec + AccumulationSpec] --> RUN[SwRunner] --> SW["SwendsenWang&lt;TConfig&gt;"] --> ACC[Accumulator]
    ACC --> CUR[SwCurrencies] ; ACC <--> SER[AccumulatorSerializer: SPCX]
  end
  subgraph Exec[runtime/execution + scheduling]
    FG[FixedGridSweepStrategy] --> EX[SpcExecutor] --> SINK[IFrameSink]
    AG[AutoGridFixedSweep] --> FG
  end
  EX --> RUN
  FG --> SR[SweepResult] -->|currencies| AN[(SPC analysis)]
```

## Key concepts

**The physical picture.** Each node carries a color $\sigma_i\in[0,q)$, and each edge a coupling $J_{ij}\ge0$. As the temperature rises the system passes through three phases:

- **Cold limit.** Spins align within each connected component of positive couplings.
- **Hot limit.** FK bonds vanish and spin labels become independent.
- **Superparamagnetic (SP) band:** densely coupled regions align internally but not with each other. The pairwise correlations then identify the clusters.

**Fortuin–Kasteleyn (FK) bond probability.** $p_e=1-e^{-J_e/T}$ links the couplings to random-cluster bonds.

**Draw.** One Swendsen–Wang update:

1. Freeze bonds on aligned edges.
2. Find the resulting clusters with union–find.
3. Give each cluster a new random color.

**Accumulator.** The run's state: the per-draw record (E, m, Σ|c|² and c_max, one entry per measured draw) and the running sums folded in at every draw (scalar moments, the histogram, optional per-edge counts, optional per-node sums, an optional exact histogram), an optional burn-in trace, plus the resume state (spins and RNG words). The scalar sums are views of the record: each is its series, or the series squared, summed in draw order.

**Currencies (per-edge "1-forms").** Model-agnostic per-edge fields indexed by CSR slot, meaningful only at the j > i slot (see [Concepts](../Concepts.md#per-edge-currencies)):

- **Affinities:** bond survival. Universal; the deterministic [cumulative-field solver](./CumulativeField.md) produces it too.
- **Alignments:** spin agreement. Swendsen–Wang only.
- **CoMembership:** same-cluster frequency. Swendsen–Wang only.

**Landscapes (per-node "0-forms").** Examples are the mean FK cluster size and giant-cluster participation.

**Sweep and chosen temperature.** A sweep runs Swendsen–Wang over a temperature grid × replicas. The analysis layer then picks a **chosen temperature** from the resulting profile, and the currencies computed there are handed on.

## Design

- **Declarative spec with a pure engine.** `AccumulationSpec` declares *what* to collect. `SwRunner.CreateModel` maps that to an engine at a cold boundary, so the hot loop never sees the spec.
- **Struct-generic JIT specialization.**
  - `ISwConfig` declares `static abstract bool Affinities` and `Alignments`.
  - Four `readonly struct`s fold them to constants: `NoCurrencies`, `AffinitiesOnly`, `AlignmentsOnly`, `BothCurrencies`.
  - `SwendsenWang<TConfig>` guards its per-edge writes with `if (TConfig.Alignments)` and `if (TConfig.Affinities)`, which the JIT removes when false.
  - The code's own rule: only an inner-loop scatter write earns a compile-time flag. $O(N)$ or $O(E)$ post-passes (landscapes, co-membership) are checked at run time.
  - The [cumulative-field solver](./CumulativeField.md) reuses the pattern with `IField`.
- **Type erasure at the boundary.** The internal `ISwEngine` hides the generic parameter, so virtual dispatch costs one call per run, not one per draw.
- **Currencies as the narrow waist.** Swendsen–Wang (through `SwCurrencies`) and the cumulative-field solver (through `Solve`) both produce `Affinities`. Once produced, a currency carries no trace of which solver made it.
- **Capability = nullability.** An optional accumulator array is present exactly when its gate was on. The SPCX format writes a presence flag for each optional array.
- **Planner and dumb runner.** `WorkerBudgetResolver` decides how many workers to use. `SpcExecutor` only runs `Parallel.For` behind a single dispatch point.
- **Persistence through a sink.** An `IFrameSink` owns both "already done?" and "what to do with a result". The executor loop is the same for disk, memory and no-op sinks.
- **Extension points.**
  - new `ISweepStrategy` implementations (an adaptive strategy is referenced as parked);
  - new `IFrameSink`s;
  - new `ISwConfig` structs, whose mapping lives in `SwRunner.CreateModel`.

## API at a glance

| Area | Entry points |
|---|---|
| Potts model | `FkKernel.BondProbability`; `PottsModelConfig` (Q = 20); `BwdPottsCriticalEstimate.TpsUpperBound`; `Susceptibility`, `MeanEnergy`, `SpecificHeat`, `Magnetization`, `MagnetizationSusceptibility`, `BinderCumulant` (`.Reduce`; `BinderCumulant.Moments`), `EnergyCumulant` (`.Reduce`; `EnergyCumulant.Moments`, ⟨E⟩ to ⟨E⁴⟩) |
| Single run | `SwRunner.Run(SwRunSpec)` → `SwRunResult`; `SwRunSpec`, `RunBudget`, `AccumulationSpec` (`None`, `Currencies`, …), `Accumulator` |
| Reductions | `SwCurrencies.ToAffinities` / `ToAlignments` / `ToCoMembership`; `SwLandscapes.MeanClusterSize` / `GiantParticipation` |
| Checkpoints | `AccumulatorSerializer.Instance` (writes SPCX v13, reads v12 and v13, `.spcx`) |
| Execution | `ISpcExecutor` / `SpcExecutor` (`BuildTaskList`, `Run`, `RunBatch`, `ExecuteAll`, `ExecuteBatch`, `ExecuteTask`); `SpcTaskSpec`, `SpcBatchResult`, `SpcExecutionOptions`, `SpcRunResult`; sinks `InMemoryFrameSink`, `NullFrameSink`, `SpcxDiskFrameSink`; `WorkerBudgetPolicy`, `WorkerBudgetResolver`; `SpcGraphBuilder.BuildResult` |
| Scheduling | `FixedGridSweepStrategy.AcquireSurvey(graph)` → per-task frames. `ISweepStrategy.Run(graph, analyzer?)` → `SweepResult`. `SurveyGridPlanner` handles subdivision. `SpcScheduleHelpers.AutoBracket` and `SpanBracket` estimate windows. |

## Algorithms

### Potts model

$$H(\sigma)=-\sum_{\{i,j\}\in E}J_{ij}\,\delta_{\sigma_i\sigma_j},\qquad p_e=1-e^{-J_e/T}.$$

Swendsen–Wang passes the raw coupling to the bond kernel. The [cumulative-field solver](./CumulativeField.md) passes a cumulative energy. For couplings in BWD units and $q\ge2$, the upper-transition scale used to estimate the survey window is $T_{ps}(q)=e^{-1/2}/[4\ln(1+\sqrt q)]$.

### One Swendsen–Wang draw

1. **Bonds and energy**, in one pass over the edges. For each upper-half slot whose *current* spins agree:
   - count the agreement (if Alignments is on);
   - add $-J_e$ to the energy;
   - with probability $p_e$, form a bond: count it (if Affinities is on) and union the endpoints.
2. **Cluster flip.** Each union–find root draws a color uniformly from $[0,q)$, and every member inherits it.
3. **FK moments.**
   - Accumulate $\sum_c|c|^2$, and also $\sum_c|c|^2-\max_c|c|^2$, which excludes the giant cluster.
   - Both are computed from union–find roots, so they are unaffected by color collisions.
4. **Magnetization,** measured on the post-flip spins: $m=\frac{q\,N_{\max}/N-1}{q-1}$, where $N_{\max}$ is the size of the largest color class (so, unlike the FK sums, it sees color collisions). Accumulate m and m².
5. **Cluster-size histogram,** binned by $\lfloor\log_2|c|\rfloor$. With `ExactClusterSizeHistogram` on, each cluster is also counted at its exact size, in 64-bit counts at sizes 1..N (entry 0 stays zero); every cluster functional $\sum_k g(c_k)$ then has an exact mean (`Graphs.Observables.ClusterSizeSums`).
6. **Per-node landscapes** (optional, checked at run time).
   - Accumulate $|c(i)|$ and $\mathbb 1[i\in\text{giant}]$.
   - The giant cluster is the lowest-index root of maximal size.
7. **Co-membership** (optional, checked at run time): count the slots whose endpoints share a root.
8. **Kept states** (optional, checked at run time): on every k-th measured draw (draw t is kept when t mod k = 0, as `DrawStore` thins), keep the FK partition, each node labelled by the smallest node index in its cluster (`PartitionEvery`), and the spins leaving the draw, one byte each (`SpinsEvery`, q ≤ 256). Canonical labels compare across draws and replicas as they stand, which is what VI-loss estimates, credible balls and replica link overlaps need.

**Measurement alignment.**

- Energy and alignments are measured on the configuration *entering* the draw.
- Magnetization is measured on the configuration *leaving* it.
- The FK sums, co-membership, landscapes and kept partitions use this draw's bond clusters; the kept spins are the leaving configuration, which colours each of those clusters uniformly.
- So in the per-draw record, E, Σ|c|² and c_max describe the spins entering draw t (and its bonds), and m the spins leaving it. A view pairing E with m on the same spins takes m[t] with E[t+1]; none is built yet. Σ|c|² − c_max² is the giant-excluded view, not a fifth series.

**A useful invariant.** A bond forms only between equal spins. So for every edge, the counts satisfy bonds ≤ co-memberships ≤ agreements ($B_e\le K_e\le S_e$).

**Cost.** Each draw is $O(N+\text{nnz})$ with no allocation. The per-draw record adds 28 bytes a draw; `Run` and `BurnIn` reserve their draw counts up front, so a budgeted run never copies it. Burn-in draws are discarded by resetting the sums and the record while keeping the spins and RNG state. With `BurnInTrace` on, their records are first appended to the burn-in trace, so the burn-in length can be checked.

**Memory.**

- Five `int[N]` arrays (spins, the two union–find arrays, root sizes and the cluster map), about 20N bytes, plus `int[q]` color buckets.
- The bond-probability table, at 8 bytes per slot.
- Each optional per-edge count adds 4 bytes per slot.
- Each optional per-node landscape adds 8 bytes per node.
- The per-draw record adds 28 bytes per measured draw, and the optional burn-in trace 28 bytes per burn-in draw.
- The optional exact cluster-size histogram has $N+1$ 64-bit counters.
- With $D$ measured draws on $N$ sites, retained color data uses $N\lceil D/k_s\rceil$ bytes for a positive spin interval $k_s$. FK partitions use $4N\lceil D/k_p\rceil$ bytes for a positive partition interval $k_p$. An interval of zero allocates no history for that quantity. For example, 200 retained partitions on 1,000 sites contain 800,000 bytes of labels per replica at one temperature. The sampler holds those arrays in memory. Archivory compresses them in blocks when the checkpoint is written.

### Observables

With D retained draws:

| Observable | Formula |
|---|---|
| FK susceptibility | $\chi=\dfrac{\sum_d\sum_c\vert c\vert^2}{D\cdot N}$ |
| Mean energy | $\langle E\rangle$ |
| Specific heat | $C_v=\max(0,\langle E^2\rangle-\langle E\rangle^2)/T^2$ (extensive: no $1/N$) |
| Magnetization | $\langle m\rangle$, $\langle m^2\rangle$ and their variance |
| Magnetic susceptibility | $\chi_m=\frac NT\max(0,\langle m^2\rangle-\langle m\rangle^2)$ |
| Binder cumulant | $U=1-\dfrac{\langle m^4\rangle}{3\langle m^2\rangle^2}$, from the per-draw m series |
| Energy cumulant | $V=1-\dfrac{\langle E^4\rangle}{3\langle E^2\rangle^2}$, from the per-draw E series |

`MagnetizationSusceptibility`, `BinderCumulant.Reduce` and `EnergyCumulant.Reduce` should be fed *pooled* moments (averaged over all replicas at one T), so the nonlinear reduction is taken once and no Jensen bias arises; the functions cannot check this. `BinderCumulant.Reduce` returns NaN when $\langle m^2\rangle\le 0$, and `EnergyCumulant.Reduce` when $\langle E^2\rangle\le 0$, where the cumulant is undefined. `Susceptibility`, `MeanEnergy`, `SpecificHeat` and `Magnetization` return 0 when D ≤ 0; `Susceptibility` and `MagnetizationSusceptibility` also return 0 when N ≤ 0, and `SpecificHeat` and `MagnetizationSusceptibility` when T ≤ 0.

### Currencies and landscapes

- **Currencies.** $G_e=\text{count}_e/D$ for every slot:
  - Affinities from the bond counts;
  - Alignments from the agreement counts;
  - CoMembership from the co-membership counts, as a raw fraction with no $(q-1)/q$ rescaling.

  In expectation, $E[S_e/D]=\langle\delta_{\sigma_i\sigma_j}\rangle$ and $E[B_e/D]=p_e\langle\delta\rangle$.
- **Landscapes.** Two producers create `Landscape` objects: `SweepLandscapes.FromFrames` for Swendsen–Wang (in the analysis layer) and `CumulativeFieldLandscapes.OverGrid` ([CumulativeField](./CumulativeField.md)). `SwLandscapes` is a per-accumulator helper that returns raw per-node arrays, and nothing in the source currently calls it.

### Sweeps

**Temperature bracket.**

- **`auto` in BWD units.** When the construction manifest declares `HasBwdUnits`, `AutoBracket` uses $[0.05,4]\,T_{ps}(q)$. The compiler sets this flag for a Gaussian kernel with mean-edge-distance bandwidth, inverse-mean-degree gauge, Euclidean geometry, `GeodesicLinear` fidelity and LMP disabled. At $q=20$ the window is approximately $[0.0045,0.357]$. A weak cut can split below the cold endpoint.
  The flag currently checks the declared bandwidth strategy. A positive `--bandwidth` overrides the estimator during weighting and can still select the same automatic bracket. For a fixed-bandwidth comparison, use the resolved bandwidth in the graph manifest and specify the temperature window explicitly.
- **`auto` in other units.** With median coupling $\tilde J$, mean node strength $\bar s$ and declared gauge factor $g$ (default 1), the bracket is $[0.05,5]\,\tilde J\bar s/(g\ln q)$.
- **`span`.** The hot estimate is $s_{90}/\ln(1+\sqrt q)$, where $s_{90}$ is the 90th percentile of node strength. The cold estimate is $J_{\rm first}/[4\ln(1+q)]$. Descending through couplings above the effective floor, $J_{\rm first}$ is the weakest level joining two components each at least `--min-cluster-size`. With no qualifying merge the cold estimate is the hot estimate divided by 80. Both bounds are heuristics.
- **Resolution.** The CLI uses 48 log-spaced temperatures for `auto`. The default count for `span` follows the window width up to 240. `auto:K` and `span:K` override the count. The library convenience `AutoGridFixedSweep.BuildConfig` defaults to 12 points on `AutoBracket`.

`FixedGridSweepStrategy.AcquireSurvey(graph)` returns the stage-1 runs. The CLI uses this entry point for `spc --survey-only`. For revision-backed acquisition, replay and refinement see [SPC temperature surveys](./SpcSurvey.md).

**`FixedGridSweepStrategy.Run`.**

1. **Stage 1.** Build one task per (replica, temperature), each with seed `Derive(BaseSeed, T, replica, 0)`, and run them through the executor.
2. **Profile.** The analysis layer builds a `SweepProfile` and picks the chosen temperature $T_{\text{clus}}$, the midpoint of the SP plateau.
3. **Stage 2.** On a rich sweep (Affinities accumulated), the replica-0 run at $T_{\text{clus}}$ is reused if it lies on the grid, which happens when no plateau cliff is found or the midpoint coincides with a grid point. Otherwise an equilibrium pass runs at $T_{\text{clus}}$ with `AccumulationSpec.Currencies`.
4. **Output.** Mint the currencies into a `SweepResult`. In the default sweep, the equilibrium pass collects every currency, so `ChosenAlignments` and `ChosenCoMembership` are non-null. When a rich sweep is reused, they follow that sweep's accumulation settings. This contradicts the `SweepResult` documentation, which ties their presence to the sweep's accumulation flags. Graphs with fewer than two nodes skip the sweep (`SweepKernel.BuildTrivialResult`): `ChosenAffinities` is empty and both optional currencies are null.

**Cost.** Stage 1 is $O(|\mathcal T|\,R\,(B+C)(N+\text{nnz}))$ work spread over W workers. Unless a rich sweep is reused, Stage 2 adds one single-worker equilibrium pass of $O((B_{\text{eq}}+C_{\text{eq}})(N+\text{nnz}))$; at the defaults (6,000 draws against 1,200 per sweep task) it can dominate wall time.

### Execution, seeds and checkpoints

- **Seeds.** `SpcSeedHelper.Derive` folds (base seed, the bits of T, replica, round) through the SplitMix64 finalizer. The result is stable across processes and platforms. Distinct temperatures get distinct streams at every scale, up to the birthday bound of a 32-bit seed. A T reached by a different float path is a different temperature.
- **Worker budget.**
  - Auto: $\max(1,L-\min(R,L-1))$, reserving R = 2 of L logical cores.
  - Explicit: clamped to $[1,L]$.
  - Either way, capped at the number of tasks.
- **Determinism.** Each task owns its RNG, so given seeds the results do not depend on worker count or scheduling.
- **SPCX v13** uses the following little-endian layout.
  1. Magic `SPCX` and version 13.
  2. T, Q, replica index and draw count.
  3. The spins and the histogram, whose counts are 64-bit.
  4. Four RNG state words.
  5. Six scalar sums.
  6. The per-draw record starts with a shared length, then E and m (doubles), Σ|c|² (64-bit) and c_max (32-bit), one series after another.
  7. A presence byte introduces each optional section in order. These are affinities, alignments, the two landscapes, co-membership, burn-in trace, exact cluster-size histogram, kept partitions and kept spins. An array carries its element count. The burn-in trace uses the per-draw layout. Each retained matrix carries the thinning interval k and flattened element count, with sites contiguous within each retained draw. Partition labels are 32-bit integers and Potts colors are bytes.
  8. A UTC timestamp.

  Enabling `retention.draw_membership` writes SPCX v14. It appends the draw partition kind, scoring interval, ordered reference digest, scored draw count, reference count, group recognition counts and site-major membership counts after the timestamp. The last column for each site holds unmatched draws. The archive manifest stores the named memberships. Resuming checks the reference, kind and interval and continues from the measured draw index. [Configuration and replay](./SpcSurvey.md#named-memberships-from-sampled-partitions)

  Each array is divided into independent blocks of up to 256 KiB of decoded little-endian data. Empty arrays have no blocks. Each block stores a codec byte (0 raw, 1 gzip, 2 Brotli), a 32-bit encoded byte count, the 32-byte SHA-256 of the decoded bytes and the payload. Decoding uses the element type and count for that field. The archive separately verifies the SHA-256 of the entire checkpoint file.

  Flat checkpoints and revision archives default to Brotli at the fastest level. A preset can select `"checkpoint_encoding": { "codec": "gzip", "level": "optimal" }`. The CLI flag `--checkpoint-codec raw|gzip|brotli` overrides the codec. Blocks that would grow or stay the same size under compression are stored raw. The v12 reader accepts the original contiguous arrays. An existing archive can retain its published v12 checkpoints and acquire new v13 checkpoints on refinement.

  The fixed-grid sweep names checkpoints `T_{T:R}_rep_{r}_s{k}.spcx` (k = 0 for sweep tasks, 1 for the equilibrium pass). `SpcExecutor.BuildTaskList` uses `T_{T:R}_rep_{r}.spcx`. T is in its round-trip form, so the name carries it exactly.
- **`Restore` validation.**
  - It checks presence of Affinities, Alignments, the landscapes, the burn-in trace and the exact histogram in both directions, but CoMembership only when the engine tracks it.
  - It checks T, Q and array lengths, but not the replica index.
  - It checks each per-draw series' length against the draw count, and each kept state's presence, interval and length (⌈D/k⌉ × N), so a restored run appends to both.

## Configuration

The survey default, `AccumulationSpec.None`, leaves all optional measurements off. Each checkpoint contains the final spin vector and RNG state needed to continue the chain. In JSON presets, `accumulation` accepts the same comma-separated tokens as `--accumulation`. The `retention.edge_statistics` list adds named edge counts to those selections. [Survey preset examples](./SpcSurvey.md#choose-what-the-survey-keeps)

| Optional survey measurement | Preset setting | C# property on `AccumulationSpec` |
|---|---|---|
| Per-edge bond formation, spin agreement or FK co-membership | List any of `bond_formation`, `spin_agreement`, `fk_co_membership` in `retention.edge_statistics` | `Affinities`, `Alignments`, `CoMembership`, respectively |
| Per-node mean cluster size or giant-component participation | `cluster-size-landscape` or `order-landscape` in `accumulation` | `ClusterSizeLandscape`, `OrderLandscape` |
| Four per-draw series during burn-in | `burnin-trace` in `accumulation` | `BurnInTrace` |
| Counts at each exact cluster size | `exact-cluster-size-histogram` in `accumulation` | `ExactClusterSizeHistogram` |
| FK labels per node on sampled draws | `partitions=K` in `accumulation` | `PartitionEvery` |
| Post-recoloring Potts colors per node on sampled draws | `spins=K` in `accumulation` | `SpinsEvery` (requires $q\le256$ when enabled) |

Declaring a per-temperature cut enables FK co-membership. `checkpoint_encoding` selects the on-disk codec and compression level for arrays the sampler has already collected. [SPCX layout and codec options](#execution-seeds-and-checkpoints)

| Setting | Default | Meaning |
|---|---|---|
| `PottsModelConfig.Q` | 20 | Number of Potts colors |
| `AccumulationSpec` | `None` | Scalar moments, the per-draw record and the histogram only; `Currencies` adds all three edge counts |
| `FixedGridSweepConfig` Replicas / SweepBudget / EquilibriumBudget | 1 / (200, 1000) / (1000, 5000) | (burn-in, measured cycles) |
| `FixedGridSweepConfig` SusceptibilityKind / BaseSeed / CheckpointDirectory | `FkCluster` / null / null | Primary χ; OS entropy; no checkpoints (`NullFrameSink`) |
| `FixedGridSweepConfig` Sampler / Parallelism | `new PottsModelConfig()` / `new WorkerBudgetPolicy()` | — |
| `AutoGridFixedSweep.BuildConfig` | 12 steps, cold 0.05, hot 5.0, sweep (200, 400), equilibrium (1000, 5000) | — |
| `SpcExecutionOptions` FrameSink / BaseSeed | null (disk sink) / null | — |
| `WorkerBudgetPolicy` MaxWorkers / ReservedCores | null (auto) / 2 | — |

The fixed-grid sweep builds its own execution options and pre-derives each task's seed from `FixedGridSweepConfig.BaseSeed`.

## Status and caveats

- **Coupling rescaling.** The raw edge-statistics estimate is quadratic in a common rescaling of $J$. `AutoBracket` divides by the declared gauge factor to account for a change of gauge.
- **Task identity.** Each physical temperature and replica identifies one survey task. The CLI rejects duplicate temperatures in an explicit list. Use a new replica ID to repeat a measurement.
- **Native checkpoints.** The native SPCX disk sink resumes by skipping existing task files. Use a shared native checkpoint directory only with an identical configuration. Revision-backed surveys additionally record the graph, plan, seeds and budgets in the archive.
- **Couplings must be non-negative.** This is assumed but not checked. A negative coupling gives a bond probability below 0, contrary to the kernel's documentation.
- **`SpcExecutor.BuildTaskList` with an explicit `baseSeed`.** It stamps that same seed on every task, so all temperatures and replicas share one stream. The production sweep derives distinct seeds per task and is unaffected.

## Source map

| Role | Files |
|---|---|
| Potts model | `ThermoMapper/src/graphs/models/potts/FkKernel.cs`, `PottsModelConfig.cs`, `BwdPottsCriticalEstimate.cs`, `observables/*.cs` |
| Sampler | `ThermoMapper/src/clustering/graphical/spc/runtime/core/sampler/` (`SwendsenWang.cs`, `SwRunner.cs`, `Accumulator.cs`, `AccumulationSpec.cs`, `ISwConfig.cs`, `SwCurrencies.cs`, `SwLandscapes.cs`, `SwRunSerialization.cs`, …) |
| Execution | `…/runtime/execution/` (`SpcExecutor.cs`, `SpcTaskSpec.cs`, `SpcBatchResult.cs`, `SpcGraphBuilder.cs`, `sinks/*`) |
| Scheduling | `…/runtime/scheduling/` (`FixedGridSweepStrategy.cs`, `AutoGridFixedSweep.cs`, `SpcScheduleHelpers.cs`, `SpcSeedHelper.cs`, `SweepKernel.cs`, `SweepResult.cs`, `WorkerBudget*.cs`) |

**See also** · [Survey workflow](./SpcSurvey.md) · [SPC analysis](./SpcAnalysis.md) · [Cumulative field](./CumulativeField.md) · [Graph substrate](../Graphs/GraphSubstrate.md) · [Graph construction](../Graphs/GraphConstruction.md) · [Concepts](../Concepts.md)
