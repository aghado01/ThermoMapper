# Peak prominence statements: the barcode of a candidate list, with cut and closed ends

Date: 2026-11-24. Status: **posed by the main session after the user's decisions of 2026-11-24**: prominence is superlevel persistence relative to the ends declared cut, and each end of the window is declared cut or closed, default cut. **Commissioned by the user on 2026-11-24** ("Same chip, after stage 4"): the chip of the first brief works it once that brief's stage 4 has landed, then returns to that brief's stages 5 and 6. The main session supervises. Nothing here is compiled. It follows the [free-knot spline statements brief](free-knot-spline-statements-brief.md) and takes up rows of that brief's Waiting table.

## Why

`SplineExtrema` gates peaks by prominence, and the readout obligations ask for a specification of that gate which does not define a second, local notion of prominence. Reading the code against the literature shows it mixes two established conventions, one for interior peaks and one for a maximum at an end of the window, and that the mix is what makes the gated count jump at the boundary. This brief states both conventions on one verified foundation, says exactly what the code computes in their terms, and proves the properties the gate is relied on for.

## Sources

- **Extended persistence,** which is the closed end. Berkouk and Nyckees, *One Diamond to Rule Them All*, arXiv 2210.00916, TeX at `D:\aghado01\codex-scientiae\supellex-private\gauntlet\ph-zigzag\2210.00916v2\2210.00916v2-tex\main.tex`: the subsection "Extended Persistent Homology", its definition of the extended persistence module, and its definition of interval types. Read 2026-11-24, those passages only.
- **The same in the textbook:** Edelsbrunner and Harer, VII.3, at `...\supellex-private\PDFs\textbooks\Edelsbrunner2008.pdf`. Its text layer drops the mathematics, so it was read as prose only; a conversion is asked of the user ([the literature note](free-knot-spline-literature.md)).
- **Persistence relative to a subcomplex that comes first,** which is the cut end: `lean/Lemmas/RelativeHomology.lean`, `RelativePersistence.lean` and `IntervalDecomposition.lean`. Read by their definitions and main statements, not their proofs.
- **The code:** `SignificantPeaks`, `SignificantPeakSpans` and `ValleyFloor` in [SplineExtrema.cs](../../src/maths/regression/spline/bars/SplineExtrema.cs), lines 47 to 170.
- **The statements this takes up:** B3.1 to B3.5, B5.4 and MP-3 of the [BARS theory brief](../../lean/Protolemmata/BARS/bars-theory-brief.md), and O3 of the [obligations ledger](../../lean/Protolemmata/BARS/spc-bars-readout-obligations.md).

## What the literature fixes

- **The extended persistence module** of a complex K with an injective function on its vertices runs the sublevel complexes up and then the pairs (K, superlevel complex) down: H_p(K₀) → … → H_p(K_n) → H_p(K, L₀) → … → H_p(K, L_n). It has a barcode, and its intervals are of four types: within the first half (Ord), within the second (Rel), and two that cross (EP).
- **For a curve read at its peaks,** that is for −f, the classes of dimension 0 are these. A peak that is not the global maximum is born at its height and dies where its component of the superlevel set joins a higher one. The global maximum's class does not die in the first half; the extension pairs it with the global minimum, so its bar is the range. That pairing is the textbook's example, where the lowest critical value is paired with the highest in dimension 0.
- **Nothing in what was read names the cut end.** It is the relative barcode of the same filtration with the cut end vertices placed first, which the three Lemma modules verify for any subcomplex that comes first.

## The setting

- **A value list** is f : Fin n → ℝ. It is *regular* when its values are distinct.
- **The path filtration.** The cells are the vertices i and the edges {i, i + 1}. A vertex's level is fᵢ, and an edge's level is the lower of its two ends'. Cells are ordered by falling level, a vertex before an edge at the same level, and two edges at one level by index. Two edges share a level only at a local minimum, and either order gives the same death levels. For a set E of cut ends, a subset of {0, n − 1}, the vertices of E are moved to the front. On a regular list this is a `SimplicialFiltration`, and E is an initial segment.
- **Bars.** Relative to E, each vertex outside E is born at its level. It dies at the edge the reduction pairs it with (`IsLow`), or it never dies. Its **prominence** is its level less that edge's level. A vertex that never dies takes the range, max f − min f, as extended persistence assigns it.
- **The scan.** For a vertex i and a side s, left or right, floor_s(i) is the least value among fᵢ and the values met going outward from i on side s, up to and excluding the first that is higher than fᵢ, or to the end of the list. The side *reaches* when such a higher value exists.
- **A side binds** when it reaches, or when it is not empty and its end is cut. The **death level** D_E(i) is the greatest floor over the sides that bind. With no side binding, the vertex never dies.

## The statements

Numbering continues the series at S67. Each is the main session's posing. Sharpen as Lean requires and say what changed. A statement found false as posed is a result: record the counterexample and the corrected form.

**S67. A candidate list is faithful to its curve.**
- Let a continuous curve on [lo, hi] have a candidate list x₀ < … < x_(n−1), with x₀ = lo and x_(n−1) = hi, between whose consecutive points it is strictly monotone (O2.3). Then for every level t, the components of {x : f(x) ≥ t} correspond one to one to the maximal runs of consecutive candidates with value at least t, and the correspondence respects lowering t.
- *Why it matters.* After it, every statement about a curve's peaks is a statement about a list. It is the only statement here that needs the carrier, through S53.

**S68. The path filtration and its two ends.**
- *a.* For a regular list and any E, the order above is a valid filtration: each edge comes after both its ends. E is initial.
- *b.* With E empty exactly one vertex never dies, the global maximum. With E not empty every vertex outside E dies.
- *c.* A vertex that is not a strict local maximum of the list has prominence zero.
- *Why it matters.* It puts the curve's peaks on the verified foundation, so `relative_barcode`, `exists_intervalDecomposition` and `barcode_unique` apply, and no prominence is defined apart from them.

**S69. The scan computes the barcode.**
- For a regular list, any E, and any vertex i outside E: i is paired with an edge of level D_E(i), and it never dies exactly when no side binds.
- *Both ends cut:* for 0 < i < n − 1, the death level is the greater of the two floors.
- *Both ends closed:* the death level is the greatest floor over the sides that reach.
- *Why it matters.* It is the core of O3: the closed form the code evaluates is the barcode, with no approximation.

**S70. What the code computes.** For a regular list with positive range:
- *a.* At a strict local maximum 0 < i < n − 1, the coded prominence is the prominence with both ends cut.
- *b.* At an end that is higher than its neighbour, the coded prominence is the prominence with both ends closed. It is also the value with that end closed and the far end cut.
- *c.* B3.2: at an interior maximum the coded prominence is at most the both-closed one, with equality when both sides reach.
- *d.* `SignificantPeaks` returns the candidates whose coded prominence is at least the gate times the range, and `SignificantPeakCount` their number. The span level of `SignificantPeakSpans` is the height less the drop fraction times the coded prominence, which S54a takes as given.
- *Why it matters.* It is the algorithm-to-specification equivalence O3 asks for, at the level of lists, and it names the code's behaviour as a union of two conventions.

**S71. The jump at an end, and its absence under one convention** (B3.3, B3.5).
- *a.* For 0 < δ < 10, take the lists (0, 10) and (0, 10, 10 − δ). They are the candidate lists of two curves within δ of each other: one rises to 10 at the right end, and the other turns down by δ just before it. The coded prominence of the top is 10 in the first and δ in the second.
- *b.* With both ends closed it is 10 in both. With both ends cut the first list has no bar, since its top is a cut end, and the second has one of length δ.
- *c.* B3.5: in (0, 10, 9) with both ends cut, the global maximum has prominence 1 against a range of 10.
- *Why it matters.* It locates the instability the theory brief found: it comes from using the closed convention at an end and the cut one beside it, and neither convention alone has it.

**S72. Invariance** (B3.4).
- Prominence depends on the values alone. Under g = a·f + b with a > 0 every prominence is multiplied by a, the range too, and the gated set is unchanged. Reversing the list exchanges the two ends' roles.

**S73. A pair born on a monotone step leaves every other bar alone** (B5.4).
- Take a regular list with fᵢ < fᵢ₊₁, and insert between them two values p > v with fᵢ < v < p < fᵢ₊₁, each distinct from every value of the list. In the new list, under every E, the vertex of value p has death level v, so prominence p − v, and every other vertex keeps its death level.
- With S48b, p − v is Δ√Δ/(6A²) for a pair born on a cubic piece. So the number of peaks with prominence at least g is unchanged by the birth while that quantity is below g.
- *Why it matters.* It corrects MP-3's event (a): a fold moves the raw count and not the gated one. It holds under either convention, so it did not wait on the decision.

**S74. The pairing depends only on the order of the values** (MP-3).
- *a.* If two lists of one length have the same order type, fᵢ < fⱼ exactly when gᵢ < gⱼ, then under every E they have the same pairs of vertex and death edge.
- *b.* So on the set of lists of one order type, each prominence is a difference of two fixed coordinates, and the gated count is locally constant at every list where no prominence equals the gate.
- *Why it matters.* It is `sigCount_locally_constant` on lists, with its regular set: no tie between values, and no prominence on the gate. The textbook's VIII.1 treats the same fact for a path of functions.

## Still waiting

Added 2026-11-24, after the report: the sandwich, the pooled fields and ties are posed as S79, S92 and S75 in the [barcode stability and spline bridge statements brief](barcode-stability-and-spline-bridge-statements-brief.md).

- **The sandwich under a perturbation** (B9's last row; D3). It needs stability for one convention, cited or proved on lists, and S66.
- **The pooled fields** (C4; MP-4), which need a measure carrier on draws.
- **Two variables.** At degree 1 the lattice with one saddle vertex per bilinear cell (S56d) is the candidate complex. Cubic surfaces wait for Tier 3.
- **Ties.** The code stops a scan only at a strictly higher value, so two equal peaks both keep the larger prominence. A regular list has none; the rule for a tie is not posed.
- **Whether the code gains the per-end policy.** That changes BARS's pinned outputs for maxima at an end, and is the user's decision apart from this brief.

## Scope and order

- **Order.** S68, S69 and S74 first: they need only the Lemma modules. Then S70 to S73. S67 last; it needs S53 of the first brief, which stage 4 lands before this brief starts.
- **One stage,** ending in its commits, a report entry here, and one terse message to the supervising session naming both.
- **A witness for every statement,** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability.
- **Placement** beside the persistence Lemma modules for S68, S69 and S74; the code's correspondence and the witnesses in namespace `BARS`. Name modules by what they state.
- **Left alone:** `src/`, `tests/`, `docs/`, and the three Lemma modules, which are imported and not edited.

## Done

- S67 to S74 proved without `sorry`, each with its witness, or returned with a counterexample and the corrected form proved.
- A report appended here in the first brief's form, ending in a **Methods** section, with an **In progress** entry while work is open.

## Working rules

Those of the [free-knot spline statements brief](free-knot-spline-statements-brief.md#working-rules).

## Report

### In progress

Updated 2026-11-24, after the stage.
- **Committed, not yet reported:** nothing.
- **Running:** nothing in this brief. The chip returns to stages 5 and 6 of the free-knot spline statements brief.

### 2026-11-24 — S67 to S74 proved, none false as posed

**Landed:** `ed1940c7` (S68, S69, S74; S70 to S72), `12a19fb5` (S73, S67, the witnesses), `c320a806` (the theory brief's statuses), the In progress entries `52175b16` and the commit that adds this entry.

**Per statement.** 167 declarations: 150 print `propext`, `Classical.choice` and `Quot.sound`, 13 a subset of them, and 4 none (the list is `artifacts/peak-prominence/axioms.lean`). The three modules are PROOF-CLOSED: `lean/Enthymemata/PathPersistence.lean` (namespace `PathPersistence`, S68, S69, S74), `lean/Enthymemata/BARS/Prominence.lean` (namespace `BARS`, S70 to S73 and the witnesses) and `lean/Enthymemata/Spline/SuperlevelRuns.lean` (S67). The three Lemma modules are imported and unchanged.

| | Module | Status | Changes from the posed form, and why |
|---|---|---|---|
| S67 | `Spline/SuperlevelRuns.lean` | proved | **As two facts:** every point of {F ≥ t} is joined within it to a listed point in it (`superlevel_mem_run`), and two listed points are joined within it exactly when every listed point between them is in it (`superlevel_segment_iff`). A connected subset of the line is an interval, so these are the one-to-one correspondence with maximal runs; lowering t enlarges the set, so runs merge and none split. The hypothesis is strict monotonicity between consecutive listed points; on the carrier it comes from O2.3 (`superlevel_runs_carrier`). |
| S68a | `PathPersistence.lean` | proved | **For any order, not only a regular list's.** `PathOrder` is a linear order on the cells with each edge after both ends, and `filtration` is a `SimplicialFiltration` for every such order. The list order `pathOrder f E` breaks every tie by kind and index, so it is defined for any list. The cut vertices are initial and form a first subcomplex (`isFirstSubcomplex_cut`), and `relative_isLow_iff` reads the pair's barcode through `relative_barcode`. |
| S68b | `PathPersistence.lean` | proved | As posed (`survives_iff_closed`, `dies_of_cut`), both from one count for any order: exactly the oldest vertex never dies (`dies_iff`). |
| S68c | `PathPersistence.lean` | proved | As posed, for a vertex outside E (`prominence_eq_zero`). **Prominence** is read from the barcode (`prominence`, `prominence_eq_of_isLow`, `prominence_eq_range`): its level less the killing edge's, or the range. |
| S69 | `PathPersistence.lean` | proved | As posed, with E ⊆ {0, n} as a hypothesis and the death level as an `Option ℝ` (`deathLevel`, none when no side binds): `barcode_eq_scan`, for any reduction. Both ends cut (`deathLevel_both_cut`) and both closed (`bindsL_closed`, `bindsR_closed`). |
| S70a | `BARS/Prominence.lean` | proved | **The code's infinities in `EReal`.** `ValleyFloor` starts at +∞ and an end's column is −∞; `codedProminence` keeps both. `codedProminence_eq_cut`. |
| S70b | `BARS/Prominence.lean` | proved | As posed at both ends, for lists of at least two values, as the code requires (`codedProminence_zero_closed`, `codedProminence_zero_cut_far`, `codedProminence_last_closed`, `codedProminence_last_cut_far`). |
| S70c | `BARS/Prominence.lean` | proved | As posed (`codedProminence_le_closed`). |
| S70d | `BARS/Prominence.lean` | proved | `significantPeaks` is `SignificantPeaks` on a value list, empty for a non-positive range; `mem_significantPeaks` is the union of the two conventions. The span level lies strictly between the column and the peak (`spanLevel_mem_Ioo`, through S54a's `dropLevel_mem_Ioo`). The model is checked against the code by reading it. |
| S71a | `BARS/Prominence.lean` | proved | Lists (`jump_coded`) and curves (`jump_curves`): the line 10x, and the curve with one break at p = 1 − δ/10, slope 10/p before it and −10 after. Their candidates on [0, 1] are {0, 1} and {0, p, 1}, their values are the two lists, and they are within δ on [0, 1]. |
| S71b | `BARS/Prominence.lean` | proved | As posed (`jump_closed`, `jump_cut`). "No bar" is `¬ IsBar`: a cut vertex starts no bar of the pair. |
| S71c | `BARS/Prominence.lean` | proved | As posed (`global_max_cut`). |
| S72 | `BARS/Prominence.lean` | proved | **Affine maps** for the barcode's prominence, the range, the barcode's gated count and the code's set (`prominence_affine`, `range_affine`, `gatedCount_affine`, `significantPeaks_affine`). **Reversal** with E reflected (`prominence_rev`). A list carries x only through its order, so increasing maps of x need no statement. |
| S73 | `BARS/Prominence.lean` | proved | **The inserted order is p then v,** the only order that makes a peak: f_k < p > v < f_{k+1}. E becomes its image under the shift of positions. `deathLevel_insert` for every old vertex, `deathLevel_newPeak` for the new peak. The count (`gatedCount_insert`) assumes the new list regular and p − v below the gate, whose positivity follows. S48b's value Δ√Δ/(6A²) for p − v is `cubicOf_root_gap`; the two are not composed into one theorem. |
| S74a | `PathPersistence.lean` | proved | As posed (`pathOrder_eq`, `isLow_iff_of_sameOrder`). |
| S74b | `PathPersistence.lean` | proved | The coordinates are i and the vertex where the killing edge's level is attained, or the maximum and the minimum (`prominence_eq_coords`). Local constancy in the product topology (`gatedCount_eventually_eq`), at a regular list where no prominence outside E equals the gate times the range. |

**Witnesses.**
- *S67:* the line x on [0, 1] with its candidates 0 and 1.
- *S68:* (0, 10, 9): the top never dies with both ends closed, dies with the left end cut, and the left end has prominence 0.
- *S69:* (0, 10, 9) with both ends cut: the top dies at level 9, and `barcode_eq_scan`'s equivalence holds there.
- *S70 to S72:* (0, 10) and (0, 10, 10 − δ) for 0 < δ < 10, (0, 10, 9) for B3.5, B3.2 and the code's gate at 1/20, the doubled list and the reversed list.
- *S73:* (0, 3) with 2, 1 inserted: the peak 2 dies at 1, under every E; with the gate ½ the new list is regular and the gated count is unchanged (added in `d9b47965`, after the stage's verify).
- *S74:* (0, 10, 9) and its doubling share one order; near (0, 10, 9) with both ends cut the count at gate ½ is constant.

**Gates:**
- `lean` on each file while drafting; `lake build` of the three modules by name with the linter set: no warnings after fixes. The aggregate `Enthymemata.lean` imports them.
- `#print axioms` on all 167 declarations: standard axioms only.
- `scripts/verify-lean.ps1`'s procedure, with the list copy, on `12a19fb5` from a clean archive, building the three modules by name: build exit 0 with no warnings, all 167 declarations printed, meta-CI `-NoBuild` PASS.

**Follow-ups:**
- *Ties.* Regular lists only, as the brief leaves them; the code's rule for equal peaks is not posed.
- *The code against the model.* `significantPeaks` is the code read, not run. A test in `tests/` that compares `SignificantPeaks` with the model on random lists would close it; that is outside this chip.
- *MP-3 on curves.* S74b is on lists. The curve form needs S67 carried through a perturbation of the curve, and S66.
- *S73 composed with S48b* into one statement about a cubic piece.
- *Promotion review* of the three modules.

#### Methods

**The filtration and its reduction.**
- *Cells.* The path on n + 1 vertices has the vertices i and the edges {j, j + 1}. A filtration order is any linear order on these cells with each edge after both of its ends. With faces of an edge being its two ends, the cells form a `SimplicialFiltration`, and its ℤ/2 boundary has a 1 exactly at (vertex, edge) pairs where the vertex is an end.
- *Runs and roots.* For an edge j, its left run is the longest stretch of edges ending at j that all come before j, and its right run likewise. The vertices they span are the two components that j joins. Each component's root is its oldest vertex, first in the order.
- *The reduction.* The column operations add, to the column of j, the columns of all edges strictly between the two roots. Their boundaries telescope over ℤ/2, so the reduced column of j has exactly two nonzero entries, at the two roots, and its low is the younger of them. These operations stay within edges and add only earlier ones, so they are a graded reduction.
- *Distinct lows.* If v is the younger root at j₁, it is the root of no run of a later edge j₂. The run of j₂ holding v holds the whole of j₁'s runs, because every edge of those runs comes before j₁ and so before j₂, and j₂ is not among them. That run then holds j₁'s older root, which is older than v. So lows are distinct, and `isLow_iff_of_reductions` carries the pairing to every reduction: the elder rule.
- *One survivor.* The n edges kill n distinct vertices, none of them the oldest, which is older than every root. n vertices other than the oldest remain, so each of them is killed.

**The scan computes the barcode.**
- *The order of a list.* Cut vertices first, then falling level, a vertex before an edge at one level, then index, as a lexicographic key. For a regular list and v ∉ E, a vertex u is older than v exactly when u ∈ E or f(u) > f(v). An edge before another is at least as high.
- *Levels in a run.* Every vertex of the runs of j has value at least j's level ℓ, since it ends an edge of the runs. The edge just beyond each run comes after j, so it is no higher than ℓ.
- *The killed vertex.* Let j kill i, with i the root of the left run and the right root o older. Then i ∉ E, every vertex from the left run's start to j is lower than i and outside E, and o is either a higher vertex or the cut end n. Scanning right from i, the values up to j are not higher than fᵢ. So j, and j + 1 if it is not higher, are in the scan, and the floor is at most ℓ. Every vertex of the scan lies within the right run, because a vertex beyond it would put o inside the scan, and o is neither higher nor, being n, followed by anything. So the floor is at least ℓ. The right side binds, by reaching o or by the cut end. On the left, if the run starts at 0 the side cannot bind: no vertex there is higher, and 0 is not cut. Otherwise the edge just before the run is no higher than ℓ, so the left floor is at most ℓ. The greatest floor over binding sides is ℓ. The other case is the mirror.
- *Who dies.* A binding side names an older vertex, a higher one or a cut end, so i is not the oldest and dies. A vertex that dies has a killer, whose level is the death level. So i dies exactly when some side binds.
- *S68c.* A higher neighbour stops the scan at once, so that side binds with floor fᵢ, and every floor is at most fᵢ.

**Order type, S74.** The key compares cut ranks, levels, kinds and indices, and each level is the value at a vertex fixed by the order type (an edge's lower end). Lists with the same order type therefore have the same filtration order, the same roots and the same pairs. Each prominence is then fᵢ less the value at the killer's lower end, or the maximum less the minimum, at vertices fixed by the order type. Near a regular list the order type is constant, since it is a finite set of strict inequalities. Prominence less gate times range is then a fixed linear function of the list, whose nonzero sign persists nearby.

**What the code computes, S70.** For a strict local maximum, the code's valley floor on a side with a neighbour is the least value of the scan with fᵢ removed. The neighbour is lower and is in the scan, so removing fᵢ does not change the minimum, and the column is the floor. With both columns the coded prominence is fᵢ − max(floorL, floorR), the prominence with both ends cut. At an end the outer column is −∞, so the coded prominence is fᵢ − floor on the one side. With both ends closed that side binds exactly when it reaches. If it does not, the end is the global maximum and the scan covers the list, so fᵢ − floor is the range. With the far end cut, the side binds. B3.2: with both ends closed the death level is the greatest floor over the sides that reach, at most the greater floor, or there is none and the prominence is the range, at least fᵢ − min f.

**The jump, S71.** The floors of the three lists are found from their scans. In (0, 10) the top is the last end, so the coded value is 10 − 0. In (0, 10, 10 − δ) it is interior, and 10 − max(0, 10 − δ) = δ. With both ends closed the top reaches nothing on either side and has the range, 10, in both. With both ends cut it is a cut vertex in the first list and has prominence δ in the second. For the curves, the first segment of the second curve exceeds the line by xδ/p, at most δ, and after the break the difference is linear from −δ at p to δ at 1. The candidates are the ends and the break, since neither piece's slope vanishes.

**Invariance, S72.** g = af + b with a > 0 has the same order type, so the coordinates of every prominence are the same and its value is multiplied by a, as is the range. Reversal maps the right scan of i to the left scan of n − i, swaps the two cut ends, and leaves the greatest binding floor unchanged.

**Fold birth, S73.** Shift every old vertex beyond k by two. For an old vertex, its scan in the new list is the image of its old scan, together with the new pair if the scan reaches it. A right scan reaches the pair only if it has already passed f_k, and a left scan only after passing f_{k+1} and continuing to f_k, since both new values lie strictly between f_k and f_{k+1}. The pair's values exceed f_k, so the floor is unchanged. A higher value met in the pair implies f_{k+1} is higher still, so reaching is unchanged. The cut ends map to the cut ends. The new peak's right scan is {p, v}, stopped by f_{k+1}, so its right floor is v, and its left floor is at most f_k < v. The new valley has a higher neighbour, so its prominence is 0, and the range is unchanged.

**Superlevel runs, S67.** Between consecutive listed points the function is strictly monotone, so on that span it is at least the smaller of the two end values. For a point z between two listed points of a run, take the last listed point at or before it: z lies on the span to the next one, and both ends are in the run. For a point y in the superlevel set, on its span the function rises toward one end, and that end, and the segment between, are at least F(y) ≥ t.

### 2026-11-24 — Closers on this brief's statements

The supervising session asked for five closers on S67 to S74 after the first brief's stage 6. They landed in `d1f6e561`, `d22f632b` and `8e26b699`; the full entry, with witnesses, gates and methods, is the closers entry of the free-knot spline statements brief.

| Closer | Module | Declaration | What it adds |
|---|---|---|---|
| 1 | `BARS/Prominence.lean` | `significantPeakCount_eventually_eq` | MP-3 for the code's own count: `SignificantPeakCount` is locally constant at a regular list of positive range where no peak's coded prominence equals the gate times the range |
| 2 | `PathPersistence.lean` | `relative_barcode_eq_scan` | S69 for the pair in one statement, for any reduction of the relative matrix |
| 3 | `BARS/Prominence.lean` | `deathLevel_newPeak_fall`, `deathLevel_insert_fall` | S73 on a falling step (v then p), through reversal (`deathLevel_rev`, `insertPairFall`) |
| 4 | `BARS/Prominence.lean` | `gatedCount_insert_cubic` | S73 with S48b: on a cubic piece with A > 0 the pair's prominence is Δ√Δ/(6A²) |
| 5 | `Spline/SuperlevelRuns.lean` | `superlevel_segment_iff`, `superlevel_mem_run` | S67 under `MonotoneOn ∨ AntitoneOn`, a flat piece allowed |
