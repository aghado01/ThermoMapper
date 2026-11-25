# Barcode stability and the spline bridge: what the free-knot spline statements leave open

Date: 2026-11-24. Status: **posed by the main session at the user's request on 2026-11-24** ("Yes, pose them"). **Commissioned by the user on 2026-11-25** ("Same chip"): the chip of the two earlier briefs works it, and the main session supervises. Nothing here is compiled. It follows the [free-knot spline statements brief](free-knot-spline-statements-brief.md) (S46 to S66) and the [peak prominence statements brief](peak-prominence-statements-brief.md) (S67 to S74), both reported complete, and takes up the follow-ups of their reports and the rows of the first brief's Waiting table that their results unblock.

## Why

The two briefs proved what one draw's readout is: the candidate list, the features, the barcode of a list under cut and closed ends, and what `SplineExtrema` computes in those terms. Three things that work rests on are still not proved.

- **Stability is an axiom about an opaque diagram.** `StabilityOnDomain.lean` restates the cited theorem. It covers the barcode with both ends closed, and no theorem there applies to a concrete curve, since `Tame` is opaque. The decided default reads peaks with the ends cut. A list's barcode now has a definition on the verified foundation, so stability can be proved for it under any cut set, and the confidence statement can be about draws.
- **The global bound on critical points is conditional** on Schumaker's Theorem 4.53, carried as the premise `Theorem453`.
- **A draw is not yet a curve of the carrier.** `band_le` is proved under `BasisPremise`, but no statement says the curve of a coefficient vector is a `PiecewisePoly`. So the enumeration, feature and barcode statements do not yet apply to a BARS draw, nor the surface ones to a BAMRS draw, and the premise is witnessed at orders 1 and 2 only.

The remaining parts are the rows still open for surfaces, invariance and the pooled fields.

## Sources

- **The two briefs' reports and modules.** `lean/Enthymemata/PathPersistence.lean`, `BARS/Prominence.lean`, `Spline/` (`PiecewisePoly`, `Enumeration`, `ZeroCount`, `Features`, `FeatureCounts`, `SuperlevelRuns`), `BAMRS/` (`SurfaceCarrier`, `StratifiedCandidates`), `StabilityOnDomain.lean`, and the three Lemma modules of the barcode foundation. Read by their definitions and main statements during supervision on 2026-11-24.
- **Stability.** Cohen-Steiner, Edelsbrunner and Harer, *Stability of Persistence Diagrams*, at `supellex-private\PDFs\other\s00454-006-1276-5.pdf`. Its Main Theorem, its definition of tameness and its introduction were read on 2026-11-24; § 3.3, the proof by interpolation, was not. Its hypotheses are recorded in the [literature note](free-knot-spline-literature.md).
- **A path of functions.** Edelsbrunner and Harer, VIII.1 and VIII.2 (pages 222 to 234 of the PDF file). The text layer drops the mathematics, so nothing is taken from it; the conversion is asked of the user in the literature note.
- **Located, not read:** Berkouk and Nyckees, arXiv 2210.00916, the subsections "Levelsets persistence modules and interleavings" and "Bottleneck distance and isometry theorem"; Dey and Wang, § 4.1, "Stability of towers".
- **Not held:** a statement of stability for persistence relative to a subcomplex. From memory it follows from the algebraic stability theorem for persistence modules, because the relative modules of two functions within ε are ε-interleaved. S77 is posed to be proved on lists, so it does not rest on this.
- **The zero bound.** Schumaker, Theorems 4.49, 4.50 and 4.53 and Lemmas 4.51 and 4.52, with their proofs, read on 2026-11-24 from the codex at `D:\aghado01\bibliotecha\codices\Schumaker2007` (chapter 4). The B-spline theorems cited in Part 3 (4.13, 4.15 to 4.17, 4.20, 5.9) are as mapped in the literature note.
- **The code.** `ValleyFloor` in [SplineExtrema.cs](../../src/maths/regression/spline/bars/SplineExtrema.cs), lines 160 to 171, for its behaviour at a tie.

## The setting

The prominence brief's setting stands: a value list f, the cut ends E, the path filtration, bars, the scan. In addition:

- **Any list.** `pathOrder f E` is defined for every list, ties broken by kind and index, so every list has a barcode. A *level-compatible order* is a `PathOrder` in which the cut vertices come first and a cell of higher level comes before a cell of lower level.
- **The bar multiset** B_E(f) has one bar for each vertex outside E: its birth level and its death level, the level of the edge that kills it, or no death for the vertex that never dies. Bars of length zero are kept.
- **Symbols.** ε is the size of a perturbation, as in S66. θ is the relative gate of `gatedCount`, and g an absolute gate, as in S73; a second list is h and a second curve H. N_E(f; g) is the number of bars of length at least g, where the bar that never dies has the range as its length.
- **An admissible list** of a function F on [lo, hi] is a set of points lo = x₀ < … < x_n = hi between whose consecutive members F is monotone. This is S67's hypothesis as the closers left it.

## The statements

Numbering continues the series at S75. Each is the main session's posing. Sharpen as Lean requires and say what changed. A statement found false as posed is a result: record the counterexample and the corrected form.

### Part 1. Stability from the verified foundation

**S75. The bar multiset depends on the levels alone** (the tie rule).
- *a.* For any list and any E, every level-compatible order gives the same bar multiset, bars of length zero included.
- *b.* So if h is a regular list whose order refines f's (fₐ < f_b implies hₐ < h_b), the pairs of h, with their levels read from f, are the bars of f.
- *c.* *The code at a tie.* In (0, 5, 1, 5, 0) with both ends cut the bars have lengths 5 and 4. The coded prominence of both peaks is 5, because `ValleyFloor` stops only at a strictly higher value. At the gate θ = 9/10 the code counts 2 and the barcode 1, and at every list (0, 5, 1, 5 + δ, 0) with small δ > 0 both count 1.
- *Why it matters.* It gives every list a barcode that no tie-breaking can change, which the prominence brief left open. *b* is the statement S77 needs where two values cross. *c* names the code's tie rule as the one that disagrees with its neighbours.

**S76. Refinement.**
- *a.* Inserting into a list one value that lies weakly between its two neighbours' values leaves every bar of positive length and the bar that never dies as they were, and adds one bar of length zero. The cut ends stay the ends.
- *b.* So two admissible lists of one function on [lo, hi] give the same bars of positive length. They are the function's *peak barcode* under E.
- *Why it matters.* It makes the barcode a property of the curve. It is S73's argument for one inserted value, and it supplies the common refinement of two curves' lists for S78.

**S77. Stability on lists of one length, under any cut set.**
- For lists f and h of one length with |fᵢ − hᵢ| ≤ ε at every i, and any E, there is a bijection between the bars of f and the bars of h under which the births differ by at most ε and the deaths differ by at most ε, and the bar that never dies goes to the bar that never dies.
- *The held route.* Along the straight path from f to h the order type changes at finitely many places. Inside an order type each bar's two ends are values at fixed vertices (S74), so they move no faster than the list. Where values tie, S75b says the bars arriving from the two sides are the same multiset. This is the interpolation argument of the stability paper's § 3.3 and of the textbook's VIII.1 and VIII.2. Another route may be taken; the report says which.
- *Why it matters.* It is stability for the cut end, the closed end and each mixed E at once, with no axiom, no tameness and no opaque diagram. It is stronger than a bottleneck bound: the bars of length zero are matched too.

**S78. Stability of a curve's peak barcode.**
- Let F and H on [lo, hi] each have an admissible list, with |F − H| ≤ ε on the window. Under any E there is a matching between their bars of positive length in which matched bars differ by at most ε at each end, the bar that never dies is matched to its counterpart, and every unmatched bar has length at most 2ε.
- A continuous curve of the carrier has an admissible list, flat pieces included (S53, S67).
- *Why it matters.* It is D1 as a theorem about the objects the readout uses. The two curves need not share a candidate list: S76 puts both on the union of their lists, and S77 applies there.

**S79. The gated count's sandwich, and local constancy on curves** (B9's last row; D3; MP-3).
- *a.* Under S78's hypotheses, for every absolute gate g: N(F; g + 2ε) ≤ N(H; g) ≤ N(F; g − 2ε).
- *b.* The ranges differ by at most 2ε, so at the relative gate θ ≥ 0: N(F; θ·range F + 2ε(1 + θ)) ≤ N(H; θ·range H) ≤ N(F; θ·range F − 2ε(1 + θ)).
- *c.* If no bar of F has its length within 2ε(1 + θ) of θ·range F, every H within ε of F has the gated count of F. This is `sigCount_locally_constant` on curves, in sup norm. Its regular set is: no bar on the gate. Ties impose nothing.
- *d.* S51b is the case g ≤ 2ε, where the lower gate is not positive and the bound says nothing.
- *Why it matters.* It is the statement the theory brief has carried as an obligation since D1, and it corrects B9's constant for a gate that is relative to the range.

**S80. The confidence statement on draws** (D2 on the readout's own objects).
- Let μ be a measure on Ω, F_ω a function on [lo, hi] with an admissible list for each ω, and F̂ another. If μ{ω : |F_ω − F̂| ≤ ε on the window} ≥ 1 − α, then μ{ω : N(F̂; g + 2ε) ≤ N(F_ω; g) ≤ N(F̂; g − 2ε)} ≥ 1 − α, and likewise for the matching event of S78.
- It is measure monotonicity, as `confidence_pushforward` is, and it needs no measurability of the events.
- With S84 and `band_le`, a coefficient band of width ε is such a band on draws.
- *Why it matters.* It is the capstone with nothing assumed: mass on a band around the fitted curve is mass on a stated interval for the peak count. It is the form that can replace both stability modules for curves, which is the user's decision after review.

### Part 2. Schumaker's zero bound

**S81. Theorem 4.53 at order 1.** A piecewise constant that is not identically zero, with K breaks, has at most K zeros in the count of Definitions 4.45 to 4.47: `Theorem453 1 fun _ => 1`. The book's argument: the only isolated zero is a jump through zero at a break, and a zero interval between the p-th and q-th breaks counts at most q − p + 1.

**S82. Rolle for continuous splines** (Theorem 4.50).
- For a continuous member of the space of order m ≥ 2, the zero count of its derivative, taken in the derivative's space (`InSpace.derivCurve`, Theorem 4.49), is at least the member's zero count less one.
- *The two steps.* A zero of multiplicity z, at a point or on an interval, is a zero of the derivative of multiplicity at least z − 1 at the same point or on the same interval. The book tabulates the isolated case and calls the interval case similar, so that case is to be written out. Between two consecutive zero sets the derivative changes sign.
- The book states it on a window [a, b]; `zeroCount` is on the line. Say which form is proved.

**S83. Theorem 4.53 for simple knots, at every order.**
- `Theorem453 m fun _ => 1` for every m ≥ 1, by induction on m: S81, then S82 applied to a member with too many zeros, whose derivative has simple knots again and so vanishes by the hypothesis at m − 1; a continuous piecewise constant is constant, and a constant with a zero is zero.
- So `cubic_critical_ncard_le` holds with no premise: a cubic spline with k simple knots has at most k + 2 critical points.
- *Why it matters.* It discharges the only premise S53 and S54 carry. Knots of higher multiplicity need the knot-splitting Lemmas 4.51 and 4.52 and stay under Still waiting.

### Part 3. The bridge from coefficients to the carrier

**S84. A draw is a curve of the carrier.**
- *a.* Under `BasisPremise B lo hi knots deg`, for every coefficient vector β there is a `PiecewisePoly` with breaks among the knots and degree at most `deg` that equals Σ βᵢ Bᵢ on [lo, hi].
- *b.* If each member's curve agrees to order r at the breaks, so does the draw's (`agreeOrder_lincomb`). With r = deg − 1 it lies in the space of order deg + 1 with simple knots (`inSpace_simple_iff`). The premise gains this as a field or takes it as a separate hypothesis; say which.
- *c.* As instances, with no new proof: the candidate set and its finiteness (S53), the features (S54), an admissible list (S67), the peak barcode and S78 to S80, and with S83 the bound on critical points.
- *Why it matters.* The sampler holds coefficients. This is the one link from them to every statement on the carrier.

**S85. The clamped B-spline basis meets the premise.**
- *a.* Define the B-splines of order m on a knot sequence by the recurrence (Theorem 4.15), order 1 being the indicator of a half-open span.
- *b.* Each is nonnegative and vanishes outside the span of its m + 1 knots (Theorem 4.17).
- *c.* On a sequence with m-fold end knots they sum to one on [lo, hi] (Theorem 4.20). The half-open spans leave the right end out, so the statement fixes the convention at hi (the end form of Theorem 4.13, which S65 also premises) and proves the sum on the closed window under it.
- *d.* Each is a curve of the carrier with breaks among the knots and degree at most m − 1. With *b* and *c* that is `BasisPremise`.
- *e.* A second tier: the derivative formula (Theorem 4.16), the derivative's coefficients (Theorem 5.9, which is A4), and agreement to order m − 2 at a simple knot, which is S84b's hypothesis.
- *f.* At orders 1 and 2 the definition agrees with `indicatorBasis` and `hat` of `Lemmas/Spline/`.
- *Why it matters.* It replaces a premise witnessed on two small bases by the basis the engine uses. Agreement with `EvaluateBasis` is a test, outside Lean.

**S86. The tensor premise, the surface band, and a surface draw.**
- *a.* If B and C meet the premise on their windows, the products Bⱼ(x)·Cₗ(y) are nonnegative and sum to one on the box, so coefficients within ε give surfaces within ε on the box. This is `band_le` in two variables (S50a).
- *b.* The surface Σ βⱼₗ Bⱼ Cₗ is a `BoxSurface` on the two knot sets over the monomial factors, continuous when the members' curves are. S55, S58 and `AgreeAxis` then apply to a BAMRS draw.
- *Why it matters.* S66 left the surface band unstated for want of the tensor form of the premise.

### Part 4. Surfaces

**S87. A cell's Bernstein coefficients.**
- A polynomial of degree at most n in one variable and m in the other is, on any box, the tensor Bernstein form of some coefficients in the box's coordinates; give the coefficients from a tensor expansion over monomials.
- So `enclosure_bernstein` applies to the partial derivatives of a `BoxSurface` on any subdivision of its cells: the returned cells hold every interior critical point of the surface.
- *Why it matters.* It attaches S58c's enclosure to the surface carrier, which closer 6 could only do for a function already given in Bernstein form.

**S88. Agreement of order r from smoothness.** If a `BoxSurface`'s value is r times continuously differentiable, it satisfies `AgreeAxis i r` on every axis. `agreeAxis_zero_of_continuous` is the case r = 0.

**S89. BASS's expansion is a cell expansion.** `tensorExpansion` is `cellExpansion` with Legendre factors on every axis: one lemma, in a module that imports `BassIntegrals.lean`, which stays as it is.

### Part 5. Readout rows left

**S90. Invariance, the remaining rows** (B8). Under the map of f to x ↦ a·f((x − x₀)/s) + b with a, s > 0: total variation is multiplied by a and is unchanged by any increasing map of x (`eVariationOn_eq_sum`); a span's width at a drop level is multiplied by s, the level being mapped with the curve; and with one shared unit, a = s, arc length is multiplied by s and geometric curvature divided by it. Prominence and the gate are S72.

**S91. The kind of an inflection at a break** (B4.1). At a break where f″ vanishes on a twice continuously differentiable cubic spline, with the two one-sided third derivatives of one sign, |f′| has a local maximum when f′·f‴ < 0 and a local minimum when f′·f‴ > 0. With the two of opposite signs f″ keeps its sign and the point is no inflection, which is S53e at a break.

**S92. The pooled fields, as coded** (C4; MP-4; C5). On a finite ensemble: draws 1 to M with nonnegative weights summing to one, each with its finite set of gated peaks and their spans.
- *a.* λ(A), the weighted number of peaks located in A, is additive over disjoint sets, and λ of the window is the mean count. With each peak assigned to its nearest grid cell, the cells' values sum to the mean count exactly.
- *b.* π(x), the weight of the draws with x in some span, lies in [0, 1], a draw counting once however many of its spans hold x.
- *c.* Binning moves a location by at most half a cell.
- *d.* `fixedK_readout_ill_posed`, as the source note `bars-multipeak-lemmas.md` poses it in prose; restate it on the ensemble.
- *e.* C5: two draws of weight ½, each with one peak, at −1 and at 1. Every draw has count one, and λ has two atoms.
- *f.* The measure form: for a measure on draws under which the count in A is measurable, λ is additive. State it after the finite form.
- *Why it matters.* The pooled fields are finite averages in the code, so their identities need no measure theory. The peak set they wait on is S70's.

**S93. The branch-relative width does not commute with averaging** (C3's width; the ledger's step 5). On two curves of the carrier, with the span level h − ρ(h − c) and c the death level of S69: the width of the mean differs from the mean of the widths. `fwhm_of_mean_ne_mean_of_fwhm` is the half-maximum form on two tents.

## Still waiting

- **Theorem 4.53 with multiple knots,** which needs Lemmas 4.51 and 4.52. A knot of multiplicity between 2 and m − 1 reaches full multiplicity under differentiation, so the general theorem does not come without them.
- **Significance in two variables.** A surface's superlevel components need their own complex. At degree 1 the lattice with one saddle vertex per bilinear cell (S56d) is the candidate; that it carries the components is not from a held source.
- **Stability for surfaces.** It stays on S66's axiom until the two-variable barcode above exists.
- **A5,** the knot-aware difference that vanishes exactly on lower-degree polynomials: after S85, with the linear independence of B-splines.
- **A8 in full,** which waits on Theorem 4.61 past order 2. **D5,** `landscape_stable`, which waits on a landscape in the topology layer.
- **The first-pass grid's density** (`phase1_density_suffices`): it concerns a consumer's schedule and no brief owns it.

## Outside Lean, or the user's decision

- **Whether `SplineExtrema` gains the per-end policy.** Until it does, the code's count is a barcode's count only at interior peaks (S70), and S79 does not cover its value at an end maximum (S71).
- **The code's tie rule** (S75c) and **its absolute tolerances in y** (stage 4's finding).
- **Tests:** `SignificantPeaks` against the model `significantPeaks` on random lists, and `EvaluateBasis` against S85.
- **Replacing the stability modules** by S78 to S80 for curves.
- **Promotion review** of the two briefs' proof-closed modules. It is owed and this brief queues none of it.

## Where each open item went

| Open item | From | Here |
|---|---|---|
| Stability for a cut set | Closers; S66's review | S77, S78 |
| The gated count's sandwich | Waiting table; B9; D3 | S79a, S79b |
| `sigCount_locally_constant` on curves | Prominence report (MP-3 on curves) | S79c |
| A definition of tameness | Stage 6 | Not needed for curves after S78 to S80 |
| Ties; flat pieces | Prominence brief | S75, S76 |
| Theorem 4.53 at order 1, and its proof | Stage 4; closers | S81 to S83; multiple knots under Still waiting |
| Discharging the B-spline premise | Stage 6; decision 3 | S85 |
| The surface band; the tensor premise | Stage 6 | S86 |
| The change of basis to Bernstein coefficients | Stage 5; closers | S87 |
| Agreement of order r ≥ 1 from smoothness | Closers | S88 |
| `tensorExpansion` as an instance | Stage 5; decision 4 | S89 |
| B8's remaining rows | Stage 4 | S90 |
| B4.1 at a break | Stage 4 | S91 |
| The pooled fields; C5 | Waiting table | S92 |
| The branch-relative width | Waiting table | S93 |
| Closer 2's witness written out | Closers | Left until a statement needs it |
| Significance in two variables; D5; A8; grid density | Waiting table | Still waiting |
| The code against the model; y tolerances; the end policy | Stage 4; prominence report | Outside Lean |

## Scope and order

- **What depends on what.** S75 and S76 first; S77 needs S75; S78 needs S76 and S77; S79 and S80 need S78. S81 and S82 before S83. S84 before S85's use and before S86. Parts 4 and 5 are independent of the rest, except that S92 reads S70's peak set and S93 S69's death level.
- **Stages,** each ending in its commits, a report entry here, and one terse message to the supervising session naming both.
  1. S75 and S76. *Checkpoint:* the bar multiset's Lean definition goes into the In progress entry before S77 is built on it.
  2. S77.
  3. S78 to S80.
  4. S81 to S83.
  5. S84 and S86a.
  6. S85 and S86b.
  7. S87 to S89.
  8. S90 to S93.
- **If S77 outgrows a stage,** land S78 to S80 on it as a named premise, as `Theorem453` was carried, with witnesses of the premise on small lists, and say so. The statements after it do not wait.
- **A witness for every statement,** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability.
- **Placement.** S75 to S77 beside `PathPersistence.lean`. S78 to S80 in a module of their own that imports neither stability module. S81 to S83 with the zero count. S84 to S86 in modules that do not import the axioms; `BasisPremise` now sits in `StabilityOnDomain.lean`, so state it where the new modules can reach it and say how. Surface statements in namespace `BAMRS`. Name modules by what they state.
- **Left alone:** `src/`, `tests/`, `docs/`, the Lemma modules, `Stability.lean`, and `StabilityOnDomain.lean`'s axioms.

## Done

- S75 to S93 proved without `sorry`, each with its witness, or returned with a counterexample and the corrected form proved. Any part left open is named with what it lacks.
- A report appended here in the first brief's form, one entry per stage, each ending in a **Methods** section, with an **In progress** entry kept current while work is open. The theory brief's statuses are updated for the IDs that close.

## Working rules

Those of the [free-knot spline statements brief](free-knot-spline-statements-brief.md#working-rules).

## Report

### In progress

Updated 2026-11-25. **Checkpoint, stage 1:** the bar multiset's Lean definition, in `lean/Enthymemata/BarMultiset.lean`, for review before S77 is built on it.

```lean
-- the edge that kills v: the edge whose younger root it is (PathOrder.younger)
noncomputable def PathOrder.killer (O : PathOrder n) (v : Fin (n + 1)) : Option (Fin n) :=
  if h : ∃ j, O.younger j = v then some h.choose else none

-- one bar per vertex outside E: (its level, the level of its killer or none); zero lengths kept
noncomputable def PathOrder.bars (O : PathOrder n) (f : Fin (n + 1) → ℝ)
    (E : Finset (Fin (n + 1))) : Multiset (ℝ × Option ℝ) :=
  (univ.filter fun v => v ∉ E).val.map fun v => (f v, (O.killer v).map (edgeLevel f))

def PathOrder.LevelCompatible (O : PathOrder n) (f) (E) : Prop :=
  (∀ c d : Cell n, IsCutCell E c → ¬ IsCutCell E d → O.ord.lt c d) ∧
    ∀ c d : Cell n, ¬ IsCutCell E c → ¬ IsCutCell E d → level f d < level f c → O.ord.lt c d

noncomputable def barMultiset (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1))) :
    Multiset (ℝ × Option ℝ) := (pathOrder f E).bars f E
```

`killer_eq_some_iff_isLow`: for any reduction of the boundary, `O.killer v = some j` exactly when `IsLow R (vtx v) (edg j)`, so the bars are those of every reduction. `barLength` (birth less death, the range for `none`) and `barCount f E g` (N_E(f; g), a `countP`) sit beside it; `barCount_eq_gatedCount` ties N at the relative gate to S74's `gatedCount`.

- **Built, not yet committed at this update:** S75a (`bars_eq_of_levelCompatible`, `LevelCompatible.bars_eq`), S75b (`bars_of_refines`; `bar_of_refines_some` reads a bar through a regular refinement's scan), S75c (`BARS/TieRule.lean`: `twin_bars`, `twin_coded`, `tie_rule`, `tie_rule_broken`).
- **Next:** S76 (insertion and admissible lists, through an order that prefers the original vertices at ties), then S81 to S83 while this checkpoint is read.
