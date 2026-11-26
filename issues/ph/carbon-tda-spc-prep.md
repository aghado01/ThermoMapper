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