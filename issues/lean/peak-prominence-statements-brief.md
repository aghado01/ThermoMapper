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

Updated 2026-11-24, during the stage.
- **Committed, not yet reported:** S68, S69, S74 in `lean/Enthymemata/PathPersistence.lean`, and S70, S71, S72 in `lean/Enthymemata/BARS/Prominence.lean` (`ed1940c7`). None false as posed so far. The barcode is read from an explicit reduction of the path's boundary (`PathOrder.graded`), so `isLow_iff_of_reductions` carries it to any reduction.
- **Running:** S73.
- **Next:** S67, then the stage report.
