Analyzed ZigzagPersistence.md:L251-434
Analyzed MagneticLaplacianOperator.cs:L1-160
Analyzed full-rips-roadmap.md:L1-131
Ran list files in maths/linalg and graphs/spectral
Analyzed EffectiveResistance.cs:L1-160
Analyzed PersistentMapper.cs:L1-64
Analyzed CombinatorialIndex.cs:L1-54
Analyzed SHELF.md:L1-34
Analyzed SimplicialFiltration.cs:L1-118
Analyzed opus-brief-conditioned-persistence-synthesis.md:L1-180
Analyzed lineages-against-bars.md:L1-129
Analyzed identity-across-temperatures.md:L1-160
Analyzed opus-brief-conditioned-persistence-synthesis.md:L181-323
Analyzed Mapper.md:L1-160
Analyzed Mapper.md:L161-241
Analyzed DiagramMetrics.cs:L1-90
Analyzed SpectralSolverPolicy.cs:L1-62

I audited `src/tda`, `src/maths/topology`, `src/graphs/spectral`, `docs/TDA`, and the PH design notes. Your core $\mathbb{Z}_2$ persistence and coned-zigzag foundations are well-tested, **but the Persistent Laplacian wing hasn't started in `src` yet, and there are several concrete scale ceilings and bugs in `TDA.Ph` / `Graphs.Spectral` that will bite directly on datasets like Landsat ($N = 6,435$).**

Here is the complete breakdown of the gaps, grouped by subsystem, followed by which ones actually block your SPC work.

---

### 1. Persistent Laplacian & Spectral TDA Gaps (`tda/ph/spectral` — unbuilt)

Right now, `Graphs.Spectral` only has **fixed-graph, degree-0** operators ([GraphLaplacian.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/GraphLaplacian.cs), [GraphSpectralOperators.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/GraphSpectralOperators.cs), [EffectiveResistance.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/EffectiveResistance.cs), and [MagneticLaplacianOperator.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/MagneticLaplacianOperator.cs)). None of the filtration-indexed or pair-indexed $(K \hookrightarrow L)$ machinery exists yet:

1. **No oriented real/complex coboundary matrices ($d_q$ over $\mathbb{R}/\mathbb{C}$):**
   * Every filtration in `TDA.Ph` ([SimplicialFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/SimplicialFiltration.cs), [CellFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/CellFiltration.cs)) stores boundaries as **unoriented index sets** for $\mathbb{Z}_2$ XOR reduction.
   * Persistent Hodge, magnetic, and sheaf Laplacians require **signed incidence orientations** $(-1)^k$ so that $d_{q+1} \circ d_q = 0$ over $\mathbb{R}$ or $\mathbb{C}$ (not just $\bmod\, 2$).
2. **No Schur-complement / Up-Persistent Laplacian ($\Delta_{q,\text{up}}^{K,L}$):**
   * As settled in your synthesis brief ([opus-brief-conditioned-persistence-synthesis.md](file:///d:/aghado01/MarkBrain/ThermoMapper/issues/tda-purification/persistent-homology/opus-brief-conditioned-persistence-synthesis.md#L213-L239), following Wolf–Fan–Monod), you want the **up- and down-persistent Laplacians** separately rather than the unstable full persistent Laplacian.
   * While $\Delta_{q,\text{down}}^{K,L}$ is just a submatrix restriction, **$\Delta_{q,\text{up}}^{K,L}$ is a Schur complement** eliminating the $q$-simplices in $L \setminus K$:
     $$\Delta_{q,\text{up}}^{K,L} = B_{KK} - B_{K, L\setminus K}\, B_{L\setminus K, L\setminus K}^\dagger\, B_{L\setminus K, K}$$
   * **Crucial connection to SPC:** For $q = 0$ where $K$ is a set of terminal vertices/cores inside $L = G_{T,\theta}$, $\Delta_{0,\text{up}}^{K,L}$ *is* the **Kron-reduced electrical network** from [astra-spectral-graph-ideas.md](file:///d:/aghado01/ThermoMapper/issues/spc/astra-spectral-graph-ideas.md#L112-L116).
3. **Missing sparse linear solver (CG / MINRES / sparse Cholesky) in `Maths.LinAlg`:**
   * `Maths.LinAlg` has dense/banded/pivoted Cholesky and `LOBPCG`, **but no iterative linear solver (e.g., Preconditioned Conjugate Gradient)** to solve $B_{L\setminus K, L\setminus K} x = b$.
   * Without PCG (or sparse Cholesky), you cannot evaluate $\Delta_{q,\text{up}}^{K,L}$ matrix-free inside `LOBPCG`, nor can you compute 2-terminal effective conductance on a 6,435-node graph without materializing and inverting dense $N \times N$ blocks ($O(N^3)$).
   * Likewise, [EffectiveResistance.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/EffectiveResistance.cs#L44-L55) approximates $R_{\text{eff}}$ via a truncated bottom-$K$ eigensum (`kMax = 256`), and once $k > 32$, [SpectralSolverPolicy.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/SpectralSolverPolicy.cs#L48-L60) falls back from `LOBPCG` to **full $O(N^3)$ dense eigendecomposition**! A Laplacian PCG solver (+ Johnson–Lindenstrauss random projections when all-edges $R_{\text{eff}}$ is needed) eliminates both the truncation error and the $O(N^3)$ fallback.
4. **`MagneticLaplacianOperator` ignores edge weights, and P2–P3 are unbuilt:**
   * [MagneticLaplacianOperator.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/MagneticLaplacianOperator.cs#L73-L75) hardcodes unweighted 0/1 adjacency (`_degree[i] = graph.Degree(i)` and ignores `graph.Weights`), so it cannot read continuous SPC couplings or $\bar{\delta}_e(T)$ edge fields yet.
   * **Directed flag complexes** (`P2`, Lütgehetmann ordered simplices) and **cellular sheaf cochains / sheaf Laplacians** (`P3`, Wei–Wei) have zero code yet.
   * **Namespace/placement debt:** [AbstractCell.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/AbstractCell.cs) and [CellFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/CellFiltration.cs) sit in `src/tda/ph` while declaring `namespace Maths.Topology` (slated to move down to `src/maths/topology` before `tda/ph/spectral` lands).

---

### 2. Hard Bugs & Scale Blockers in Standard PH (`TDA.Ph` & `Maths.Topology`)

If you point your current PH stack at medium-sized SPC graphs like Landsat ($N = 6,435$), you will hit several immediate walls:

1. **Silent 32-bit triangle key collision above $N = 2,954$ ([CombinatorialIndex.cs](file:///d:/aghado01/ThermoMapper/src/maths/topology/CombinatorialIndex.cs#L10-L40)):**
   * `CombinatorialIndex.Index` computes $\sum \binom{v_i}{i+1}$ in a **32-bit `int`**, and `PackKey` packs `(uint)index` into the low 32 bits.
   * At vertex ID $2,345$, `int` overflows negative (breaking sort tie-breaks in [SimplicialFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/SimplicialFiltration.cs#L30)). At vertex ID **$2,955$**, $\binom{2955}{3} = 4,297,885,420 > 2^{32}-1$, **wrapping modulo $2^{32}$**!
   * On **Landsat ($N = 6,435$)**, any `GraphRips` or `ConditionedFiltration` call with `maxDimension = 2` can overwrite distinct triangles in `SimplicialFiltration._index` or throw bogus missing-face exceptions. `Index` and `Binomial` need `long` (good up to $N \approx 2.6 \times 10^6$ for triangles) and a `Int128` or `(int dim, long idx)` dictionary key.
2. **The `seed = 0` + $N \ge 256$ crash in `EffectiveResistance` and `FiedlerVectorFilter`:**
   * [EffectiveResistance.ComputeEigenpairs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/EffectiveResistance.cs#L26-L32) and Mapper’s `FiedlerVectorFilter` ([docs/TDA/Mapper.md](file:///d:/aghado01/ThermoMapper/docs/TDA/Mapper.md#L144)) default to `seed = 0` with `SolverKind.Auto`. For any graph with $N \ge 256$, `Auto` dispatches to `LOBPCG`, which **throws on `seed = 0`** ([docs/TDA/PersistentHomology.md](file:///d:/aghado01/ThermoMapper/docs/TDA/PersistentHomology.md#L147)).
3. **Negative filtration weights hang `PersistentInvolutedHomology` with `representatives: true`:**
   * In SPC, filtrations are naturally *superlevel* cuts on spin agreement / co-membership $\bar{\delta}_e \in [0, 1]$ (often encoded as $-\bar{\delta}_e$ so cooling = decreasing value). If you pass negative edge values instead of $1 - \bar{\delta}_e \ge 0$, `CycleReconstruction` runs shortest-path over negative undirected edges and **loops forever** ([ph-loose-ends-brief.md](file:///d:/aghado01/ThermoMapper/issues/ph/ph-loose-ends-brief.md#L184-L187)).
4. **Other unfinished standard-PH pieces ([docs/TDA/PersistentHomology.md](file:///d:/aghado01/ThermoMapper/docs/TDA/PersistentHomology.md#L157-L165)):**
   * **`DiagramMetrics.Bottleneck` ($W_\infty$) is unimplemented** (throws `NotImplementedException`).
   * **2-skeleton hard cap:** `FlagComplex` only enumerates triangles (`maxDimension = 2`), so $H_2$ voids cannot be separated from unfilled triangles ([full-rips-roadmap.md](file:///d:/aghado01/ThermoMapper/issues/ph/full-rips-roadmap.md#L93-L101)).
   * **`PersistentCohomology` crashes on `CellFiltration`** (its $H_0$ path assumes `GetVertices` is non-empty), and its `Cocycle` field actually stores reduced $(d+1)$-coboundaries rather than $d$-cocycles.
   * **`LazyRipsFiltration` isn't lazy** (builds everything upfront) and breaks on unsorted CSR rows (which `CsrGraph.FromEdges` produces).

---

### 3. Zigzag, Bifiltration & `PersistentMapper` Gaps

1. **Relative frame sweeps force the slow reducer because of coning ([docs/TDA/ZigzagPersistence.md](file:///d:/aghado01/ThermoMapper/docs/TDA/ZigzagPersistence.md#L366-L369)):**
   * `GraphFrameZigzag.BuildRelative` cones $K_0$ to an apex vertex, turning every $K_0$ edge into a 2-simplex (triangle). That makes your fast dynamic-connectivity engines (`GraphZigzagFast` / `GraphZigzagH1Fast`) throw whenever $K_0$ has an edge, forcing everything through the $O(m^3 \log m)$ `FastZigzag` matrix reducer.
   * **How to fix this for SPC daughter backbones:** When $K_0$ is a disjoint union of trees (one inside each candidate daughter, as proposed in [astra-spectral-graph-ideas.md](file:///d:/aghado01/ThermoMapper/issues/spc/astra-spectral-graph-ideas.md#L110)), $H_p(G, K_0)$ for $p \in \{0,1\}$ is isomorphic to **contracting each $K_0$ component into a single supernode**! That keeps the quotient a pure 1-complex (a multigraph), letting the fast graph-zigzag engines run in near-linear time—**once you also fix item 2 below**.
2. **`DynamicMsf` crashes on parallel edges ([docs/TDA/ZigzagPersistence.md](file:///d:/aghado01/ThermoMapper/docs/TDA/ZigzagPersistence.md#L419)):**
   * `GraphZigzagH1Fast` backs onto `DynamicMsf`, which keys edges by unordered `(u, v)` vertex pair rather than cell/edge ID. Any multigraph (including contracted SPC daughter supernodes with multiple parallel bridges!) will collide and fail on deletion.
3. **Unfinished Zigzag engines & footguns ([docs/TDA/ZigzagPersistence.md](file:///d:/aghado01/ThermoMapper/docs/TDA/ZigzagPersistence.md#L418-L421)):**
   * **`ReflectionZigzag` only supports LIFO stack deletions** (`NotSupportedException` on out-of-order deletes); `RuVineyard` (your GUDHI RU vine-swap port) is built in isolation and **still unwired** (`2b-ii` / stage 3).
   * **Default `maxDimension = int.MaxValue` infinite-loops all three zigzag oracles** (`ZigzagBarcodeNaive`, `ZigzagMapBarcode`, `StrongCollapseZigzag` wrap `p++` around `int.MaxValue`).
   * **Vertex re-entry crashes `GraphZigzag*` when `representatives: true`** (tracks only a single presence interval per vertex ID).
4. **No 2-parameter persistence (`Z6`) for the $(T, \theta)$ bifiltration:**
   * You have 1D slices (`ReachSlices`) and 1D paths (`GraphFrameZigzag`), but no 2D rank invariant, vineyard tracking across $(T, \theta)$, or fibered/signed barcode reader over the $(T, \theta)$ bifiltration plane.
5. **`PersistentMapper` bypasses your Zigzag stack and has cover/matching bugs ([docs/TDA/Mapper.md](file:///d:/aghado01/ThermoMapper/docs/TDA/Mapper.md#L220-L224)):**
   * `UniformCover` has an off-by-overlap step bug (`w = R/n` instead of `R / (1 + (n-1)(1-o))`) that **stretches the final bin to 45% of the lens range** at default `(n=12, o=0.4)`.
   * `PersistentMapper` uses a heuristic `NerveDiff` + `PersistenceBarcode.ComputeH0` instead of `ZigzagMapBarcode` / `ZigzagFiltration`: it only tracks $H_0$, stops at the first matching node per point (wrong for overlapping covers), and duplicates/drops bars under multi-merge reconnections.
   * `MapperSpcClusterer` mutates a shared `SweepSummary` field and isn't thread-safe.

---

### Which gaps to close first (prioritized for your SPC goals)

You **do not** need to build full P3–P4 cellular sheaves or higher-dimensional Hodge Laplacians before getting the SPC payoffs. Close them in three tight passes:

1. **Pass 1 — Fix the silent landmines (`1–2 days`):**
   * Widen `CombinatorialIndex` (`Index`, `Binomial`, and `SimplicialFiltration`'s key map) from 32-bit `int` to 64-bit/`(int dim, long idx)` so Landsat ($N=6,435$) is safe at `maxDimension = 2`.
   * Fix the `seed = 0` default in `EffectiveResistance` and `FiedlerVectorFilter` so `SolverKind.Auto` stops crashing at $N \ge 256$.
   * Fix `UniformCover`'s interval width formula, guard `maxDimension` in the zigzag oracles, and reject/shift negative weights in `CycleReconstruction`.
2. **Pass 2 — Degree-0 Persistent Up-Laplacian (Kron Conductance) + PCG Solver:**
   * Add a matrix-free **Preconditioned Conjugate Gradient (PCG)** solver (diagonal/Jacobi or incomplete-Cholesky preconditioner) to `Maths.LinAlg`.
   * Build **degree-0 persistent up-Laplacian $\Delta_{0,\text{up}}^{K,L}$** (Schur/Kron reduction onto terminal vertex sets / contracted SPC daughter cores). With $m$ daughter cores ($m = 2 \dots 6$), solving $m - 1$ sparse Laplacian linear systems via PCG gives you the exact $m \times m$ effective-conductance matrix across $(T, \theta)$ in milliseconds—directly unlocking smooth branch-specific curves for BARS and multi-way splits like Landsat’s 4-soil branch!
   * Add edge-weight support to `MagneticLaplacianOperator` so `P2` can read weighted SPC graphs too.
3. **Pass 3 — Supernode-quotiented Graph Zigzag & General $\Delta_{q,\text{up}}^{K,L}$ (`tda/ph/spectral`):**
   * Key `DynamicMsf` by unique edge/cell ID instead of `(u,v)` so `GraphZigzagH1Fast` handles multigraphs, and add a **component-contraction fast path** to `GraphFrameZigzag.BuildRelative` when $K_0$ is a forest (bypassing triangle coning for $H_0/H_1$).
   * Floor `AbstractCell`/`CellFiltration` to `Maths.Topology`, add signed coboundary orientation to `SimplicialFiltration`, and build the general higher-degree `PersistentUpLaplacianOperator` ($q \ge 1$) inside `tda/ph/spectral/` backed by PCG + `LOBPCG`, verified against `nullity(Δ_q^{K,L}) == persistent Betti`.


   Ran check git status and recent commits
Ran commit Pass 3b PersistentLaplacian and oriented boundaries
Ran run full TDA.Ph.Tests and RepoAudit.Tests suites and clean artifacts

All three passes are now implemented and committed on `main` (the last piece, Pass 3b's higher-degree `PersistentLaplacian` in `6b526e9a`, had just passed its unit tests when the server restarted and is now committed).

I'm running the final full-assembly `TDA.Ph.Tests` + `RepoAudit.Tests` verification sweep and cleaning up the isolated `artifacts/tda-passes` folder now—will report the full summary once it finishes.

Checked task Run full TDA.Ph.Tests and RepoAudit.Tests suites and clean artifacts

The full-assembly `TDA.Ph.Tests` and `RepoAudit.Tests` run is compiling and executing at below-normal priority; waiting for completion.

Timed 3m

Waiting for the `TDA.Ph.Tests` + `RepoAudit.Tests` slice run to complete.

All three passes are **complete, committed on `main`, and green** (`TDA.Ph.Tests` **496/496**, `TDA.Mapper.Tests` **31/31**, `RepoAudit.Tests` **14/14**, `Maths.Topology.Tests` **3/3**, `ConjugateGradientTests` **3/3**; temporary `artifacts/tda-passes` cleaned up).

---

### Summary of What Landed

#### Pass 1 — Core Scale Limits, Solver Seeds, Oracles & Metrics
* **`69d6716b` — 64-bit `CombinatorialIndex` & sorted `LazyRipsFiltration`:**
  * Widened [CombinatorialIndex.cs](file:///d:/aghado01/ThermoMapper/src/maths/topology/CombinatorialIndex.cs) (`Index`, `Vertices`, `PackKey`, `Binomial`) to 64-bit (`8`-bit dimension + `56`-bit colex index, with $O(k \log N)$ binary search in `Vertices` and `Int128` overflow-checked binomials), lifting the unique triangle vertex ceiling from $N = 2,954$ to $N > 7.5 \times 10^7$ (clearing the Landsat $N = 6,435$ collision).
  * Updated [LazyRipsFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/LazyRipsFiltration.cs) to enumerate triangles via `FlagComplex.Triangles` so unsorted CSR inputs (`CsrGraph.FromEdges`) never drop triangles.
  * Tests: [CombinatorialIndexTests.cs](file:///d:/aghado01/ThermoMapper/tests/Maths.Topology.Tests/CombinatorialIndexTests.cs), [LazyRipsFiltrationTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/LazyRipsFiltrationTests.cs).
* **`112dad71` & `70040711` — Iterative `LOBPCG` seed defaults & `EffectiveResistance` nullspace fix:**
  * Defaulted `seed = 12345` in [Spectral.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/Spectral.cs), [EffectiveResistance.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/EffectiveResistance.cs), [RipsFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/RipsFiltration.cs), and [FiedlerFilter.cs](file:///d:/aghado01/ThermoMapper/src/tda/mapper/Filters/FiedlerFilter.cs) so `SolverKind.Auto` no longer throws at $N \ge 256$.
  * Fixed an early-exit bug in `EffectiveResistance.TailConverged` where disconnected graphs with $\ge 8$ components (`seen == 0` positive modes in the initial batch) returned `true` before reaching positive eigenvalues.
  * Tests: [EffectiveResistanceTests.cs](file:///d:/aghado01/ThermoMapper/tests/graphs/spectral/EffectiveResistanceTests.cs), [GraphMapperTests.cs](file:///d:/aghado01/ThermoMapper/tests/tda/mapper/GraphMapperTests.cs).
* **`585daf4a` & `ccfc9e14` — `DiagramMetrics.Bottleneck`, Zigzag oracle dimension cap & `UniformCover`:**
  * Implemented exact $L_\infty$ bottleneck distance (`DiagramMetrics.Bottleneck`) in [DiagramMetrics.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/DiagramMetrics.cs) via Hopcroft–Karp threshold matching (Mendelsohn–Dulmage decomposition) + monotone DP on essential births.
  * Capped `maxDimension` to the maximum present cell dimension in [ZigzagBarcodeNaive.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/ZigzagBarcodeNaive.cs) and [ZigzagMapBarcode.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/ZigzagMapBarcode.cs), eliminating the `int.MaxValue` wrap-around infinite loop.
  * Fixed `UniformCover` interval width (`range / (1 + (n - 1)(1 - o))`) in [ICover.cs](file:///d:/aghado01/ThermoMapper/src/tda/mapper/Cover/ICover.cs) so the last bin is equal-width rather than stretched to 45% of the range.
  * Tests: [DiagramMetricsTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/DiagramMetricsTests.cs), [ZigzagBarcodeNaiveTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/ZigzagBarcodeNaiveTests.cs), [UniformCoverTests.cs](file:///d:/aghado01/ThermoMapper/tests/tda/mapper/UniformCoverTests.cs).

#### Pass 2 — Matrix-Free Krylov Solvers, Weighted Magnetic Laplacian & Degree-0 Persistent Up-Laplacian
* **`20066bc3` — Matrix-free `ConjugateGradient` (PCG + CGLS):**
  * Added [ConjugateGradient.cs](file:///d:/aghado01/ThermoMapper/src/maths/linalg/ConjugateGradient.cs) to `Maths.LinAlg` (`Solve` over `ILinearOperator` + `IPreconditioner` + optional nullspace deflation `Constraints`, and `SolveLeastSquares` Hestenes–Stiefel CGLS over `IRectangularOperator` for rank-deficient projections without squaring condition numbers).
  * Tests: [ConjugateGradientTests.cs](file:///d:/aghado01/ThermoMapper/tests/linalg/ConjugateGradientTests.cs).
* **`514990dd` — Weighted `MagneticLaplacianOperator`:**
  * Extended [MagneticLaplacianOperator.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/MagneticLaplacianOperator.cs) to honor positive CSR edge weights (matching `GraphLaplacian.BuildDense` bit-for-bit at $q = 0$) and added weighted factory overloads for directed edges and backbone+chords.
  * Tests: [MagneticLaplacianWeightedTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/MagneticLaplacianWeightedTests.cs).
* **`7f157714` — `PersistentGraphLaplacian` (Degree-0 Persistent Up-Laplacian & Multi-Core Kron Conductance):**
  * Added [PersistentGraphLaplacian.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/spectral/PersistentGraphLaplacian.cs) (`namespace TDA.Ph.Spectral`): computes $\Delta_{0,\text{up}}^{K,L}$ for vertex inclusions (`Compute`, `ComputeFromEdgeField`) and disjoint contracted SPC cores (`ComputeCoreNetwork`, `ComputeCoreNetworkFromEdgeField`) via component-localized Jacobi-PCG, skipping dead-end/isolated interior components in $O(|V|+|E|)$ and solving $p - 1$ columns per $p$-terminal bridge by Kirchhoff conservation. Exposes `Matrix`, `Eigenvalues`, `PersistentBetti0`, `AlgebraicConnectivity`, `SmallestPositiveEigenvalue`, `DirectConductance`, and `EffectiveConductance`.
  * Tests: [PersistentGraphLaplacianTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/PersistentGraphLaplacianTests.cs) (40-trial dense Moore–Penrose Schur + `EffectiveResistance` oracle, parallel paths + dangling trees, and 4-core edge-field weakening across $\theta$).

#### Pass 3 — Multigraph/Quotient Graph Zigzag & Higher-Degree Persistent Laplacians
* **`33f43b80` — Multigraph-safe `DynamicMsf` / `GraphZigzag` & `BuildRelativeQuotient`:**
  * Keyed [DynamicMsf.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/dynamic/DynamicMsf.cs) by unique edge weight (`DeleteEdge`) and added self-loop handling + multi-interval vertex-presence tracking in [GraphZigzag.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/GraphZigzag.cs), [GraphZigzagFast.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/GraphZigzagFast.cs), and [GraphZigzagH1Fast.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/GraphZigzagH1Fast.cs).
  * Added `GraphFrameZigzag.BuildRelativeQuotient` in [GraphFrameZigzag.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/GraphFrameZigzag.cs) and `ConditionedFiltration.BuildRelativeGraphSweep` in [ConditionedFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/ConditionedFiltration.cs), collapsing $K_0$ into one persistent supernode ($|K_0| - 1$ fewer cells, zero triangles) so `GraphZigzag` (`Fast` and `Reference`) reads relative $H_0$ and $H_1$ directly in near-linear time.
  * Tests: [DynamicMsfTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/DynamicMsfTests.cs), [GraphZigzagH1FastTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/GraphZigzagH1FastTests.cs), [GraphFrameRelativeTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/GraphFrameRelativeTests.cs) (240 random churn sweeps matching coned `FastZigzag` on `FrameBars`, `TransientBars`, and `RelativeCycle`).
* **`6b526e9a` — Oriented Simplicial Boundaries & Higher-Degree `PersistentLaplacian`:**
  * Added `GetOrientedBoundary` on [SimplicialFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/SimplicialFiltration.cs) and built [PersistentLaplacian.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/spectral/PersistentLaplacian.cs) (`CreateUpOperator` backed by CGLS, `CreateDownOperator`, and exact `Compute`), separating the monotone/stable up- and down-Laplacians ($\Delta_{q,\text{up}}^{a,b}$, $\Delta_{q,\text{down}}^a$).
  * Tests: [PersistentLaplacianTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/PersistentLaplacianTests.cs) ($\partial_{q-1}\circ\partial_q = 0$, Hodge orthogonality $\Delta_{\text{down}}\Delta_{\text{up}} = 0$, Wolf–Fan–Monod up-eigenvalue monotonicity, `LOBPCG` matrix-free parity, $\beta_q^{a,b}$ parity with `PersistentHomology` through filled $S^2$ octahedra and planar Rips clouds, and $\mathbb{R}P^2$ 2-torsion separation).

---

### Doc changes owed (for the next `docs/` batch)
* **`docs/TDA/PersistentHomology.md`:** Remove the `Bottleneck` unimplemented caveat, the `N ≤ 2954` 32-bit colex overflow caveat, the `LazyRipsFiltration` sorted-CSR requirement, and the `seed = 0` `EffectiveResistanceWeights` throw caveat; document `SimplicialFiltration.GetOrientedBoundary` and the `TDA.Ph.Spectral` wing (`PersistentGraphLaplacian`, `PersistentLaplacian`).
* **`docs/TDA/ZigzagPersistence.md`:** Remove the caveats on `ZigzagBarcodeNaive`/`ZigzagMapBarcode`/`StrongCollapseZigzag` looping at default `maxDimension`, `DynamicMsf` failing on parallel edges/self-loops, and `GraphZigzag` $H_0$ representatives rejecting vertex re-entry; document `GraphFrameZigzag.BuildRelativeQuotient` and `ConditionedFiltration.BuildRelativeGraphSweep`.
* **`docs/TDA/Mapper.md`:** Remove the `UniformCover` stretched-last-bin caveat and the `FiedlerVectorFilter` `seed = 0` throw caveat at $n \ge 256$.
* **`docs/Graphs/SpectralGraphs.md` / `docs/Maths/LinearAlgebra.md`:** Document weighted `MagneticLaplacianOperator`, the `EffectiveResistance.TailConverged` multi-component behavior, and `Maths.LinAlg.ConjugateGradient` (`Solve` and `SolveLeastSquares`).


Ran check recent TDA/graph commits since Pass 3b

Yes—Passes 1–3 only targeted the subset that directly unblocked your SPC + persistent-conductance + relative-graph-zigzag path. Quite a bit from the broader audit (plus a few Mapper and P2–P4 items) is still open.

*(Quick correction from code verification along the way: two bugs flagged in older notes—`PersistentInvolutedHomology` hanging on negative weights and `PersistentCohomology` crashing on `CellFiltration`—had already been fixed in `0cc8224` and `5af778d`.)*

Here is everything that **has not been addressed yet**:

---

### 1. Standard PH & `EffectiveResistance` (`TDA.Ph` / `Graphs.Spectral`)
1. **2-skeleton ceiling (`FlagComplex` stops at triangles):**
   * [FlagComplex.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/FlagComplex.cs), [RipsFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/RipsFiltration.cs), and [FullRips.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/FullRips.cs) still enumerate at most 2-simplices. All your reducers (and the new `PersistentLaplacian`) handle arbitrary dimensions once simplices exist, but without $k$-clique enumeration (at least tetrahedra, $k=4$), `GraphRips` and `FullRips` still cannot separate true $H_2$ voids from unfilled triangles.
   * Also open from [full-rips-roadmap.md](file:///d:/aghado01/ThermoMapper/issues/ph/full-rips-roadmap.md): `IDistanceMetric` support and Ripser's enclosing-radius threshold default in `FullRips`.
2. **`LazyRipsFiltration` is still eager, and `Cocycle` isn't a $d$-cocycle:**
   * [LazyRipsFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/LazyRipsFiltration.cs) now sorts safely and uses 64-bit keys, but still materializes all simplices and cofacet lists upfront instead of enumerating cofacets lazily.
   * [PersistentCohomology.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/PersistentCohomology.cs) attaches reduced $(d+1)$-coboundary columns into `Bar.Cocycle` rather than actual $d$-cocycles (needed if you ever want circular/harmonic coordinates from $H^1$).
3. **Truncated eigensum & $O(N^3)$ fallback in `EffectiveResistance`:**
   * [EffectiveResistance.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/EffectiveResistance.cs) still approximates $R_{\text{eff}}$ with a bottom-$K$ eigensum, and [SpectralSolverPolicy.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/SpectralSolverPolicy.cs#L48-L60) still falls back from `LOBPCG` to full $O(N^3)$ dense eigendecomposition whenever adaptive $k > 32$. Now that `ConjugateGradient` is in `Maths.LinAlg`, `EffectiveResistance.BuildEdgeWeights` could use exact PCG (or Spielman–Srivastava JL random projections over PCG for large graphs) without truncation or $O(N^3)$ blowup.

---

### 2. Spectral / Sheaf / Directed Wing (`P2–P4`)
4. **Weighted higher-degree Persistent Laplacians ($q \ge 1$):**
   * `PersistentGraphLaplacian` ($q=0$) handles arbitrary edge weights, while [PersistentLaplacian.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/spectral/PersistentLaplacian.cs) ($q \ge 1$) currently uses unweighted $\pm 1$ combinatorial incidences ($I$ inner products on $C_q$). Adding weighted simplex inner products $W_q$ is still open.
5. **Persistent *Magnetic* Laplacian & Cellular Sheaves (`P2`–`P4`):**
   * **Directed flag complexes (`P2` combinatorial):** Lütgehetmann ordered-clique enumeration on directed graphs is unbuilt.
   * **Pair-indexed magnetic persistent Laplacian (`P4`):** Combining `MagneticLaplacianOperator`'s $U(1)$ connection with the $(K \hookrightarrow L)$ Schur complement to read $\Delta_{0,\text{up}}^{(q), K, L}$ over $(\alpha, \text{charge } q)$ is unbuilt.
   * **General cellular sheaves (`P3`):** Multi-dimensional stalks, general restriction maps $\mathcal{F}_{v \trianglelefteq e}$, sheaf cohomology $H^q(X; \mathcal{F})$, and persistent sheaf Laplacians (Wei–Wei) are unbuilt.

---

### 3. Zigzag & Multiparameter Persistence (`Z3–Z6`)
6. **`ReflectionZigzag` + `RuVineyard` (`Z3` stages 2b-ii & 3):**
   * [ReflectionZigzag.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/ReflectionZigzag.cs) still throws `NotSupportedException` on non-LIFO deletions, and [RuVineyard.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/RuVineyard.cs) is still sitting internal and unwired.
7. **2-Parameter / Bifiltration Persistence (`Z6`):**
   * No 2D persistence module invariants (rank invariant, Hilbert/Euler surfaces, or fibered barcodes) exist yet for genuine bifiltrations like $(T, \theta)$ or $(\delta, \Delta)$—only 1D slices (`ReachSlices`) and 1D frame paths (`GraphFrameZigzag`).
8. **Strong-collapse & scaffolding loose ends:**
   * [StrongCollapse.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/StrongCollapse.cs) is still the $O(|V|^2|M|s)$ scan rather than the nerve-accelerated algorithm, and [StrongCollapseZigzag.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/StrongCollapseZigzag.cs) overflows `1 << n` on simplices with $\ge 31$ vertices.
   * [AbstractCell.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/AbstractCell.cs) (`IAbstractCell`, `SimplicialCell`) is unused dead scaffolding, and `IFiltration` / `CellFiltration` still live in `TDA.Ph` rather than floored to `Maths.Topology`.

---

### 4. `TDA.Mapper` & `PersistentMapper` Bugs
9. **`PersistentMapper` & `NerveDiff` bypass Zigzag and have matching bugs:**
   * [NerveDiff.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/nerves/NerveDiff.cs) stops at the *first* later node containing each point (wrong whenever covers overlap, as Mapper covers always do) and can duplicate or drop bars on multi-merge reconnections.
   * [PersistentMapper.cs](file:///d:/aghado01/ThermoMapper/src/tda/mapper/PersistentMapper.cs) only computes that heuristic $H_0$ tracking barcode rather than seating nerve sequences on `ZigzagMapBarcode` / `ZigzagFiltration` (which would also give $H_1$ nerve loops across $T$).
10. **Mapper diagnostics & thread-safety warts:**
    * [MapperSpc.cs](file:///d:/aghado01/ThermoMapper/src/tda/mapper/Clusterers/MapperSpc.cs) mutates a shared instance property (`LastSweepSummary`), making it unsafe under parallel runs.
    * [IntrinsicDimension.cs](file:///d:/aghado01/ThermoMapper/src/tda/mapper/Diagnostics/IntrinsicDimension.cs) leaks `NaN` from zero-variance nodes into mean/median; [MultiD.cs](file:///d:/aghado01/ThermoMapper/src/tda/mapper/Cover/MultiD.cs) (`ProductCover`) throws if one lens column is all non-finite; `EmptyBinCount` never increments; and `NerveTopology` counts 1-skeleton 3-cliques rather than genuine 3-way nerve overlaps.

---

Which of these groups would you like to tackle next—e.g.:
* **A.** Closing the concrete engine/Mapper bugs & ceilings (**#1** $k$-cliques/tetrahedra + `FullRips` P2, **#3** PCG/JL `EffectiveResistance`, **#6** wiring `RuVineyard` into `ReflectionZigzag`, **#9–10** `PersistentMapper`/Mapper fixes), or
* **B.** Pushing into the research frontier (**#4–5** weighted higher-degree + persistent magnetic/sheaf Laplacians `P2–P4`, or **#7** 2D $(T, \theta)$ bifiltration rank/Hilbert invariants)?

Analyzed FiltrationCohomologyReducer.cs:L145-200
Analyzed ReductionChains.cs:L1-45
Analyzed PersistentCohomologyTests.cs:L1-120
Analyzed FullRipsTests.cs:L1-47
Analyzed IDistanceMetric.cs:L1-13
Ran list Maths.Rng files and check git status
Analyzed PersistentCohomologyTests.cs:L115-174
Analyzed SeedTree.cs:L1-36
Analyzed Xoshiro256PlusPlus.cs:L1-80
Ran list files in src/maths/distance
Analyzed IDistanceMetric.cs:L1-18
Analyzed PersistentInvolutedHomology.cs:L1-120
Ran check all uses of EffectiveResistanceWeights
Analyzed RipsFiltrationTests.cs:L1-80
Analyzed DenseCholesky.cs:L1-60
Analyzed DenseCholesky.cs:L61-150
Analyzed RipsFiltrationTests.cs:L81-113
Analyzed DenseCholesky.cs:L230-289
Edited TDA.Ph.csproj
Edited FlagComplex.cs
Edited FlagComplex.cs
Edited RipsFiltration.cs
Edited FullRips.cs
Analyzed FlagComplex.cs:L1-386
Analyzed RipsFiltration.cs:L1-141
Analyzed FullRips.cs:L1-199
Analyzed FullRipsTests.cs:L1-47
Analyzed LazyRipsFiltration.cs:L1-167
Analyzed LazyRipsFiltrationTests.cs:L1-93
Ran check git status and distance metrics
Analyzed TDA.Ph.Tests.csproj:L1-77
Analyzed SimplicialFiltration.cs:L1-136
Ran list Euclidean-family distance metrics
Analyzed Minkowski.cs:L1-75
Analyzed CombinatorialIndex.cs:L1-118
Analyzed IDistanceMetric.cs:L1-18
Analyzed Canberra.cs:L1-20
Edited FullRipsTests.cs
Ran build and run FullRipsTests · Exited with code 1
Analyzed EffectiveResistance.cs:L1-181
Analyzed SpectralSolverPolicy.cs:L1-62
Analyzed Graphs.Spectral.csproj:L1-16
Analyzed EffectiveResistanceTests.cs:L1-102
Analyzed ConjugateGradient.cs:L1-380
Analyzed DenseCholesky.cs:L1-289
Analyzed SeedTree.cs:L1-36
Analyzed Xoshiro256PlusPlus.cs:L1-164
Analyzed GraphLaplacian.cs:L1-176
Analyzed RipsFiltrationTests.cs:L1-113
Analyzed Maths.LinAlg.csproj:L1-16
Ran search callers of EffectiveResistance and SpectralSolverPolicy
Ran list spectral operators and preconditioner interfaces
Analyzed GraphSpectralOperators.cs:L1-233
Analyzed Lobpcg.cs:L1-60

Running the new `FullRips` $k$-clique, custom `IDistanceMetric`, and `EnclosingRadius` test suite; waiting for the test run to finish before committing Step 1 and moving on to `LazyRipsFiltration`.

Edited FullRipsTests.cs
Ran verify and commit Step 1 (FullRips and k-cliques)

Running the updated `FullRipsTests` assertion and committing Step 1; waiting a moment for the test and commit task to finish.

Completed Step 1 (`b75eddc5`): generalized `FlagComplex`, `RipsFiltration.GraphRips`, and `FullRips` to arbitrary $k$-cliques (`maxDimension >= 3`), added `IDistanceMetric` support and single-pass `EnclosingRadius` / `BuildAtEnclosingRadius` to `FullRips`, and verified $H_2$ void capping on the regular octahedron. Moving on to Step 2 to replace `LazyRipsFiltration`'s eager `Simplex` list and `_cofacets` table with flat packed arrays and on-demand neighbor-intersection coboundaries across arbitrary `maxDimension`.

Edited LazyRipsFiltration.cs
Edited LazyRipsFiltrationTests.cs
Ran build, test, and commit Step 2 (LazyRipsFiltration)

Building and testing the refactored `LazyRipsFiltration` (`maxDimension` 0–4 structural parity and $H_2$ barcode tests); waiting for the test and commit task to finish.

Completed Step 2 (`b58b6545`): refactored `LazyRipsFiltration` to pack simplex metadata into flat contiguous arrays across arbitrary `maxDimension` and compute boundaries and coboundaries lazily on demand via sorted neighbor-list intersections, matching `SimplicialFiltration` index-for-index without allocating `Simplex` objects or `_cofacets` tables. Moving on to Step 3 to add exact grounded `DenseCholesky` and Spielman–Srivastava JL + Jacobi-preconditioned `ConjugateGradient` solvers to `EffectiveResistance` and wire them into `FiltrationWeights`.

Edited Graphs.Spectral.csproj
Edited EffectiveResistance.cs
Edited RipsFiltration.cs
Edited LazyRipsFiltration.cs
Edited EffectiveResistanceTests.cs
Edited RipsFiltration.cs
Edited LazyRipsFiltration.cs
Edited RipsFiltrationTests.cs
Ran run TDA.Mapper, TDA.Ph, and RepoAudit tests

Running `TDA.Mapper.Tests` (including `EffectiveResistanceTests` and `RipsFiltrationTests`), `TDA.Ph.Tests`, and `RepoAudit.Tests` to verify Step 3; waiting for the test run to complete.

Checked task Run TDA.Mapper, TDA.Ph, and RepoAudit tests

`TDA.Mapper.Tests` (including `EffectiveResistanceTests` and `RipsFiltrationTests`) passed; `TDA.Ph.Tests` and `RepoAudit.Tests` are now running to completion.

All verification suites (`TDA.Mapper.Tests` 36/36, `TDA.Ph.Tests` 501/501, and `RepoAudit.Tests` 14/14) passed; committing Step 3 and cleaning up the isolated build artifacts directory.

Ran commit Step 3 and remove temporary build directory

All three gaps are now closed, verified, and committed cleanly on `main`:

### 1. Arbitrary-Dimension Skeleton & `FullRips` Enhancements (`b75eddc5`)
- **[FlagComplex.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/FlagComplex.cs)**: Added `FlagComplex.Cliques(CsrGraph, int dimension)` and `FlagComplex.CliquesFromEdges(ReadOnlySpan<int>, ReadOnlySpan<int>, int dimension)` using Chiba–Nishizeki forward-neighborhood sorted intersections to enumerate $(d + 1)$-cliques for any $d \ge 0$ while preserving the fast specialized `Triangles` path for $d = 2$.
- **[RipsFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/RipsFiltration.cs)**: Lifted the `maxDimension <= 2` ceiling in `RipsFiltration.GraphRips` to emit $d$-simplices up to arbitrary `maxDimension` (with early exit once a dimension has zero cliques).
- **[FullRips.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/FullRips.cs)** & **[TDA.Ph.csproj](file:///d:/aghado01/ThermoMapper/projects/TDA.Ph/TDA.Ph.csproj)**: Added optional `Maths.Distance.IDistanceMetric` support to `FullRips.Build`, plus Ripser's contractible-cone bound `FullRips.EnclosingRadius` ($\min_i \max_j d(x_i, x_j)$) and single-pass `FullRips.BuildAtEnclosingRadius`.
- **[FullRipsTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/FullRipsTests.cs)**: Verified $K_5$ clique counts through dimension 4, $H_2$ void capping on the regular octahedron (`[√2, 2.0)` at `maxDimension: 3` vs uncapped $\beta_2 = 10$ at `maxDimension: 2`), $L_1$ `IDistanceMetric` filtration values, and `EnclosingRadius` pruning.

### 2. Flat Storage & Lazy Cofacet Enumeration in `LazyRipsFiltration` (`b58b6545`)
- **[LazyRipsFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/LazyRipsFiltration.cs)**: Replaced the eager `List<Simplex>` and upfront `int[][] _cofacets` table with flat contiguous arrays (`_births`, `_dims`, `_vertexOffsets`, `_vertexPool`) across arbitrary `maxDimension` (`0..126`), sorting via a value-type `(Birth, Key)` array and computing `GetBoundaryIndices` and `GetCoboundaryIndices` lazily on demand via lowest-degree sorted neighbor-list intersections (with immediate $O(1)$ empty return at `dim >= maxDimension`).
- **[LazyRipsFiltrationTests.cs](file:///d:/aghado01/ThermoMapper/tests/TDA.Ph.Tests/LazyRipsFiltrationTests.cs)**: Added index-for-index boundary/coboundary parity checks against `SimplicialFiltration` across `maxDimension = 0..4` and $H_2$ homology/cohomology parity on the octahedron.

### 3. Exact Cholesky + Spielman–Srivastava JL-PCG `EffectiveResistance` (`d62c5917`)
- **[EffectiveResistance.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/EffectiveResistance.cs)** & **[Graphs.Spectral.csproj](file:///d:/aghado01/ThermoMapper/projects/Graphs.Spectral/Graphs.Spectral.csproj)**:
  - Added `EffectiveResistanceMode` (`Auto`, `Exact`, `JohnsonLindenstrauss`), `EffectiveResistanceOptions`, `ComputeEdgeWeights(CsrGraph, EffectiveResistanceOptions?)`, and single-pair `ComputePair(CsrGraph, int u, int v, ...)`.
  - Partitions the graph into connected components and pins the highest-weighted-degree hub per component to form a strictly SPD grounded Laplacian $L_g$:
    - Small components ($|C| - 1 \le 256$ by default, or `Mode = Exact` up to order `2048` with matrix-free PCG above `2048`) solve $L_g^{-1}$ via `DenseCholesky`, eliminating short-range spectral truncation bias to machine precision.
    - Larger components under `Auto` / `JohnsonLindenstrauss` draw Rademacher projections via `SeedTree` + `Xoshiro256PlusPlus` (64 signs per word) and solve $L_g Z = Y$ in batches via matrix-free Jacobi-preconditioned `ConjugateGradient.Solve` — unbiased across the full spectrum with zero $O(N^3)$ `DenseEigen` fallback.
- **[RipsFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/RipsFiltration.cs)**: Added `FiltrationWeights.EffectiveResistance` and non-ambiguous `EffectiveResistanceWeights.FromGraph(CsrGraph)` / `FromGraph(CsrGraph, EffectiveResistanceOptions)` overloads routing both `GraphRips` and `LazyRipsFiltration` through `ComputeEdgeWeights` while preserving the legacy eigenpair overloads.
- **[EffectiveResistanceTests.cs](file:///d:/aghado01/ThermoMapper/tests/graphs/spectral/EffectiveResistanceTests.cs)** & **[RipsFiltrationTests.cs](file:///d:/aghado01/ThermoMapper/tests/tda/mapper/RipsFiltrationTests.cs)**: Verified Foster's theorem ($\sum_e c_e R_{\text{eff}}(e) = |V| - c$) to $10^{-10}$ vs truncated bottom-$K$ underestimation, JL concentration and `SeedTree` determinism above 256 nodes ($18 \times 18$ grid, $N = 324$), disconnected/singleton component edge cases, and `GraphRips`/`LazyRipsFiltration` integration.

### Verification
- `TDA.Mapper.Tests`: **36/36 passed**
- `TDA.Ph.Tests`: **501/501 passed**
- `RepoAudit.Tests`: **14/14 passed**

### Doc changes owed
- `docs/TDA/Filtration.md` (or `docs/TDA/PersistentHomology.md`): Document `FlagComplex.Cliques` / `CliquesFromEdges`, arbitrary `maxDimension` support in `RipsFiltration.GraphRips` and `LazyRipsFiltration`, `FullRips` `IDistanceMetric` + `EnclosingRadius` / `BuildAtEnclosingRadius`, and `FiltrationWeights.EffectiveResistance`.
- `docs/Graphs/Spectral.md` (or `docs/Graphs/GraphConstruction.md`): Document `EffectiveResistance.ComputeEdgeWeights`, `EffectiveResistance.ComputePair`, `EffectiveResistanceMode` (`Auto` / `Exact` / `JohnsonLindenstrauss`), and `EffectiveResistanceOptions` (grounded `DenseCholesky` below `ExactComponentMaxNodes` and Spielman–Srivastava Rademacher JL + Jacobi-PCG above it).

Ran check recent GraphCompiler commits and status
Analyzed astra-spectral-graph-edges.md:L1-59
Analyzed carbon-doc-changes-owed.md:L1-21
Analyzed GraphCompiler.cs:L1-800
Analyzed GraphCompilerConfig.cs:L1-211
Analyzed ResolvedConstruction.cs:L1-66
Analyzed AnnularPathFilter.cs:L1-186
Analyzed LandmarkWalk.cs:L1-114
Analyzed MagneticHeat.cs:L1-158
Analyzed GraphConstruction.md:L1-352
Analyzed GraphBuildResult.cs:L1-74
Analyzed MagneticDiffusionScaler.cs:L1-31
Analyzed ConditionedFiltration.cs:L1-287
Ran find GraphCompiler and TDA integration points
Analyzed EyeClusterResult.cs:L1-106
Analyzed EyeGraphSettings.cs:L1-96
Analyzed PersistenceObjective.cs:L1-260
Analyzed H1CycleEdges.cs:L1-40

The last five graph-compiler commits (`5101a9e6` → `46b565b3`) form a very coherent arc — and they connect to the TDA and spectral pieces we just built in four concrete ways.

---

### 1. What Recent `GraphCompiler` Commits Actually Changed

1. **Honest multi-component defaults (`5101a9e6`, `cbea4de5`)**:
   [GraphCompilerConfig.cs](file:///d:/aghado01/ThermoMapper/src/graphs/GraphCompilerConfig.cs#L126-L129) changed `Repair.Kind` default from `Auto` to `NoRepair`, preserved $\varepsilon$-ball isolated vertices without crashing per-node vectors, fixed OR-union symmetrization, and switched SPC presets to reciprocal neighbors + measured Gaussian couplings.
2. **Multi-manifold annular admission (`557907dc`, García Trillos–He–Li)**:
   [AnnularPathFilter.cs](file:///d:/aghado01/ThermoMapper/src/graphs/pipeline/filters/AnnularPathFilter.cs) and [LandmarkWalk.cs](file:///d:/aghado01/ThermoMapper/src/graphs/pipeline/filters/LandmarkWalk.cs) test candidate pairs in an open annulus $(r_{\text{in}}, r_{\text{out}})$ (either exhaustively or via a point $\to$ landmark $\to$ point proposal walk using `SeedTree` + `Xoshiro256PlusPlus`) and admit $(i, j)$ iff there is a short-step chain ($\le r_{\text{step}}$) whose steps all stay within `MaxAngleDegrees` of the chord $x_j - x_i$ while strictly advancing toward $x_j$.
3. **Exact angular birth capture (`6ca6ec4f`)**:
   [AnnularPathFilter.cs](file:///d:/aghado01/ThermoMapper/src/graphs/pipeline/filters/AnnularPathFilter.cs#L99-L123) (`BirthAngle`) runs a minimax / widest-path Dijkstra on step-to-chord cosines to compute the **exact minimum cutoff angle** $\theta_{\text{birth}}(i, j) \in [0^\circ, 90^\circ)$ at which each annular edge first becomes admissible, surfacing `AnnularBirthEdge[]` on [GraphBuildResult.cs](file:///d:/aghado01/ThermoMapper/src/graphs/GraphBuildResult.cs#L58-L73).
4. **Gauge-invariant normalized magnetic heat (`6ca6ec4f`, `46b565b3`)**:
   [MagneticHeat.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/MagneticHeat.cs) and [MagneticDiffusionScaler.cs](file:///d:/aghado01/ThermoMapper/src/graphs/pipeline/scalers/MagneticDiffusionScaler.cs) evaluate $H_t = \exp(-t(I - S))$ for $S_{ij} = w_{ij} e^{i A_{ij}} / \sqrt{d_i d_j}$ via Poisson-weighted local frontier walks (truncated with a $10^{-10} e^{-t}$ tail bound, no eigendecomposition) and reweight existing edges to $|H_{ij}| / \sqrt{H_{ii} H_{jj}} \in [0, 1]$ before the global gauge.

---

### 2. Putting `GraphCompiler` and `TDA` in Perspective

#### A. `AnnularBirths` is *already* a 1-skeleton filtration — right now the viewer only reads its $\beta$-curve histogram
In [EyeClusterResult.cs](file:///d:/aghado01/ThermoMapper/projects/VizApi/EyeClusterResult.cs#L78-L84), `BirthCounts` bins `AnnularBirthEdge.Degrees` into six $15^\circ$ cumulative edge-count buckets.
- Edge counts alone cannot tell **good along-lid admission** apart from **bad lid–iris contact leakage** — both just make the edge count go up.
- Topologically, `AnnularBirths` parameterized by `Degrees` (anchored on the short-step graph $E_{\le r_{\text{step}}}$ at $0^\circ$) **is a conditioned Rips filtration** in the exact sense of [ConditionedFiltration.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/ConditionedFiltration.cs):
  - **Along-manifold continuation** merges fragmented short-step patches early ($H_0$ deaths at small $\theta$) and closes true manifold loops ($H_1$ births on the iris torus/ring).
  - **Cross-manifold contact leakage** shows up as a distinct late $H_0$ merge between components (or a new cross-bridge $H_1$ cycle / jump in persistent graph Laplacian $\lambda_1^{P, Q}$).
- Feeding `(backbone: shortSteps, similarity: annularBirthsByAngle)` into `ConditionedFiltration` or `PersistentGraphLaplacian` turns choosing `AngleDegrees` from trial-and-error into reading an $H_0 / H_1$ persistence plateau.

#### B. A critical structural trap if you run TDA directly on an annular `CsrGraph`
Look closely at [AnnularPathFilter.cs](file:///d:/aghado01/ThermoMapper/src/graphs/pipeline/filters/AnnularPathFilter.cs#L42):
`index.Within(i, outer, config.InnerRadius)` **omits all short edges with $d(i, j) \le r_{\text{in}}$**!
- **Why SPC likes that:** For Potts/diffusion on the eye cloud, dropping $(0, r_{\text{in}}]$ prevents tiny local cliques from dominating degree while two-step annular walks $(i \to k \to j)$ still connect nearby points on the same lid.
- **Why TDA (`GraphRips` / `LazyRipsFiltration`) will break on a raw annular graph:** A flag complex built on an open annulus $(r_{\text{in}}, r_{\text{out}})$ has **no short edges $\le r_{\text{in}}$**, so **almost no triangles can close**! Every local neighborhood becomes a hollow bipartite/annular cage full of spurious $H_1$ loops.
- **The clean rule:** Annular graphs are *2-step walk graphs* for SPC, **not** Vietoris–Rips skeletons — unless you union back the inner ball $d \le r_{\text{in}}$ (or $d \le r_{\text{step}}$) before building `FlagComplex`.

#### C. How `AnnularPathFilter`, `MagneticHeat`, and `EffectiveResistance` divide labor at manifold contacts
As noted in [astra-spectral-graph-edges.md](file:///d:/aghado01/ThermoMapper/issues/spc/astra-spectral-graph-edges.md), a touching lid and iris (or a shell passing through a solid 3D pupil) test two different layers:
1. **Stage 2 (`AnnularPathFilter`) — Edge existence:** Uses ambient chord alignment to reject cross-surface shortcuts before a graph exists. (This separates two crossing thin shells well, whereas a solid pupil supplies intermediate steps in *all* directions and can fool the angle test.)
2. **Stage 5 / Filtration metric (`MagneticHeat` vs `EffectiveResistance`) — Edge credibility from surrounding graph paths:**
   - **For SPC (couplings, larger = stronger):** Ordinary diffusion ($B = 0$ in [MagneticHeat.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/MagneticHeat.cs)) boosts edges supported by many short return walks and demotes stray cross-object bridges; nonzero flux ($B > 0$) adds Aharonov–Bohm phase cancellation on loops enclosing projected area in the chosen plane (which also pairs cleanly with our newly weighted [MagneticLaplacianOperator.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/MagneticLaplacianOperator.cs)).
   - **For TDA (distances, smaller = closer):** `FiltrationWeights.EffectiveResistance` does the exact dual job on distance/conductance skeletons — a stray cross-object bridge with few parallel paths gets *large* $R_{\text{eff}}$ (late filtration birth), while within-object edges with many parallel paths get *small* $R_{\text{eff}}$ (early birth). With our new JL + Jacobi-PCG solver in [EffectiveResistance.cs](file:///d:/aghado01/ThermoMapper/src/graphs/spectral/EffectiveResistance.cs), that gate now runs in near-linear time even at the 12,000-node scale of `EyeTorusToy` instead of hitting an $O(N^3)$ wall at $N \ge 256$.

#### D. Existing `GraphCompiler` ↔ `TDA` seams (`NoRepair`, Floor MSF Restoration, `H1CycleEdges`, and SPRED)
- **`NoRepair` default + floor MSF restoration (`8af6199d`):** Both changes make `GraphCompiler` much safer for TDA consumers ([PersistenceObjective.cs](file:///d:/aghado01/ThermoMapper/src/tda/dim-reduction/PersistenceObjective.cs) and `GraphMapper`). `NoRepair` stops inventing fake $H_0$ merges across separated components, and restoring the single strongest dropped edge across any split opened by `CouplingFloor` guarantees that thinning never alters $H_0$ merge heights.
- **`ProtectedEdgeSource` ([H1CycleEdges.cs](file:///d:/aghado01/ThermoMapper/src/tda/ph/H1CycleEdges.cs)):** Still cleanly decoupled as an injected callback into `GraphCompiler.Build` so LMP rank-squashing doesn't zero out load-bearing $H_1$ generators alongside `RepairEdges` and `RestoredEdges`.
- **Easy follow-up opportunity in SPRED ([PersistenceObjective.cs](file:///d:/aghado01/ThermoMapper/src/tda/dim-reduction/PersistenceObjective.cs#L148-L171)):** `BarcodeFor` currently materializes `SimplicialFiltration` + `PersistentHomology.Compute` on every annealing step, and `DiagramDistanceKind` only exposes `Wasserstein` / `SlicedWasserstein` / `SinkhornWasserstein`. Now that `LazyRipsFiltration` is genuinely flat/lazy and `DiagramMetrics.Bottleneck` is implemented, SPRED can use `LazyRipsFiltration` + `PersistentCohomology` (for $H_0/H_1$ objectives) and offer `Bottleneck` alongside `Wasserstein`.