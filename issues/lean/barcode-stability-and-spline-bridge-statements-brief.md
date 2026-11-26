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

### Part 6. The second partial (posed 2026-11-25, after stage 9)

**S94. Both discard tests on a surface.** Stage 9 encloses the critical points through the first partial's test (`enclosure_critical_of_agree`). An engine discards a cell when either partial's Bernstein coefficients share a strict sign, so the second test needs its statement, in a form the two combine in.
- **(a) The second partial across edges.** `partial₁_eq`, the counterpart of `partial₀_eq` with the axes exchanged: under `AgreeAxis 1 1` and `AgreeAxis 0 0`, at every point of a closed cell whose half-open part lies in the surface's cell at `z`, the second partial of the cell in force is that of the cell at `z`. With it `hasDerivAt_restrict₁`.
- **(b) The test at a cell.** For each axis: if `y` lies in the closed cell `k` and the restriction along that axis is stationary at `y`, the coefficients of cell `k` for that partial do not share a strict sign. This holds for every cell that contains `y`. The statements of stage 9 give one such cell; on a shared edge the two tests could then name different cells.
- **(c) Both tests.** Under agreement of order 1 along both axes, with degrees at most `n + 1` and `m + 1`: every critical point of the surface in the box (`HasFDerivAt S.eval 0 y`) lies in a cell of the subdivision, and every cell that contains it passes both tests. So discarding on either strict sign loses no critical point.
- **(d) The instance.** The bicubic draw of `tensorDraw_cubic_agreeAxis` meets (c)'s hypotheses.
- **(e) A witness where the second test does the work.** `(x − 3/4)² + (y − 1/4)²` on the four quarter cells of `[0, 1]²`. The first test discards the two left cells and the second the two top cells, so `[½, 1] × [½, 1]` is kept by the first and discarded by the second, and the one cell left, `[½, 1] × [0, ½]`, holds the critical point `(3/4, 1/4)`. State it on a `BoxSurface` if that is cheap, otherwise through `bernCoeff` as `enclosure_tensor_halves` does.
- *Why it matters.* Without (b) and (c) only one of the engine's two discard tests is certified.

### Part 7. The sampler reaches its whole support (posed 2026-11-25, after stage 10)

S62 proves the chain reversible for its target. Convergence also needs the chain to reach every admitted configuration, and no statement says that for the engine's moves once the support gate restricts the target. The gate (`SplineTarget`) admits a configuration when every basis function has column mass Σᵢ Bⱼ(xᵢ) at least `MinColumnMass`. `BarsEnsemble.OnSupport` already relies on dropping knots to reach an admitted configuration.

**S95. Removing a knot never lowers the smallest column mass.**
- **(a) One-knot insertion, on the B-splines.** Let `t̂` be the knot sequence `t` with one knot `z` inserted, both of order m. Then N_j = α_j·N̂_j + (1 − α_{j+1})·N̂_{j+1}, with α_j = 1 if z ≥ t_{j+m−1}, α_j = 0 if z ≤ t_j, and α_j = (z − t_j)/(t_{j+m−1} − t_j) between. This is Schumaker's Theorem S.2 (Boehm), which is stated for the coefficients, read for the basis. State it on S85's `bspline`, by induction on the order from the recurrence.
- **(b) The weights.** Each α_j lies in [0, 1] and α_j is nonincreasing in j, so α_j + (1 − α_{j+1}) ≥ 1.
- **(c) The masses.** For points xᵢ and weights wᵢ ≥ 0, write M_j = Σᵢ wᵢN_j(xᵢ) and M̂_j likewise. Then M_j ≥ min(M̂_j, M̂_{j+1}), so the smallest M is at least the smallest M̂.
- **(d) The gate is closed under deletion.** On clamped knots with distinct interior knots, if a configuration passes the gate at level c, so does every configuration obtained by removing interior knots. If any configuration passes, the knot-free one does. The identity is on the half-open window; `clamped`'s value at `hi` is its left limit, so a data point at `hi` is covered by continuity of both sides.
- **Witnesses.** One removal that strictly raises the smallest mass, and one configuration the gate refuses whose sub-configuration it admits.
- **If (a) outgrows the stage,** carry it as a named premise, as `Rolle450` was carried, with instances at orders 1 and 2, prove (b) to (d) from it, and say so.
- *Checked outside Lean.* A seeded sweep (orders 1 to 5, 1 to 7 interior knots, 5,993 removals, with and without weights): the identity of (a) holds to 9·10⁻¹⁶, α is monotone every time, and the smallest mass never drops.

**S96. The admitted set is connected through the knot-free configuration.** For a family of finite sets that is closed under subsets: every member reaches ∅ by removing one element at a time inside the family, and any two members ξ and η are joined inside it by |ξ| removals followed by |η| additions.

**S97. The chain is irreducible and aperiodic on its support.** On S62's `moveKernel`, with states the subsets of a finite candidate set, a birth move that adds one candidate and a death move that removes one, each the other's reverse:
- **(a) An edge carries flow exactly when both ends do.** With π, w and q nonnegative, the off-diagonal kernel from s to t is positive exactly when some move has positive forward mass π(s)·w_j(s)·q_j(s, t) and positive reverse mass.
- **(b) Irreducible.** Suppose the target is positive exactly on a family closed under subsets, the death move is selected with positive probability at every nonempty member and proposes each of its knots with positive probability, and the birth move is selected and proposes z with positive probability whenever adding z stays in the family. Then for all members s and t there is n ≤ |s| + |t| with Pⁿ(s, t) > 0.
- **(c) Aperiodic, with a uniform power.** If also the knot-free state stays put with positive probability, then Pⁿ(s, t) > 0 for every n ≥ |s| + |t|. So one power of the kernel is positive on the whole support, which is the hypothesis the proof of the convergence theorem for finite chains uses (Levin and Peres, Theorem 4.9, through Proposition 1.7; held in `codices/Levin2019`, chapter 4).
- **Witness.** A candidate set of two points with one of the four subsets refused: the hypotheses hold and the three admitted states communicate.
- *Why it matters.* With S62's stationarity this is everything convergence asks of the chain on a finite candidate set. Without it, reversibility alone would allow a chain that samples one piece of the support.

**What Part 7 assumes of the engine,** to be reported with the result and not proved here:
- *The count prior's support is an initial segment* {0, …, K}, so that deaths are selected all the way down (`DmgkSchedule`: d_k > 0 needs p(k − 1) > 0).
- *The birth density is positive at every location.* It is when the exploratory share ε is positive, since both bases are positive on the window. At ε = 0 it depends on the support of the knot kernel, and a kernel of bounded support is not covered.
- *Only the support gate.* The numerical admission of the factor (`DesignAdmission`) and a model's own refusals also set the target to zero. Whether those sets are closed under deletion is not posed.
- *The continuous form is not posed.* On knots in ℝ, φ-irreducibility is S95d with the positive densities integrated, and Roberts and Rosenthal's Theorem 4 then applies as a cited premise.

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
  9. The closers, as the stage 9 report lists them.
  10. S94, posed after stage 9. One commit or two, a stage 10 report entry, and the clean-archive verify.
  11. S95 to S97, posed after stage 10. S95 in a module beside `Spline/BSplineBasis.lean`; S96 and S97 beside `ReversibleJump/MovePairs.lean`, which stays as it is. A stage 11 report entry and the clean-archive verify.
- **If S77 outgrows a stage,** land S78 to S80 on it as a named premise, as `Theorem453` was carried, with witnesses of the premise on small lists, and say so. The statements after it do not wait.
- **A witness for every statement,** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability.
- **Placement.** S75 to S77 beside `PathPersistence.lean`. S78 to S80 in a module of their own that imports neither stability module. S81 to S83 with the zero count. S84 to S86 in modules that do not import the axioms; `BasisPremise` now sits in `StabilityOnDomain.lean`, so state it where the new modules can reach it and say how. Surface statements in namespace `BAMRS`. Name modules by what they state.
- **Left alone:** `src/`, `tests/`, `docs/`, the Lemma modules, `Stability.lean`, and `StabilityOnDomain.lean`'s axioms.

## Done

- S75 to S93 proved without `sorry`, each with its witness, or returned with a counterexample and the corrected form proved. Any part left open is named with what it lacks.
  - **Met 2026-11-25** (stage 9 report): all proved; S79's upper half at `g ≤ 2ε` returned with its counterexample (S79d); nothing left open. What still rests on a premise is listed there.
- S94 proved without `sorry`, with its instance (d) and witness (e), and reported as stage 10.
  - **Met 2026-11-25** (stage 10 report).
- S95 to S97 proved without `sorry`, each with its witness, and reported as stage 11; or S95a carried as a named premise and said so. The report restates what Part 7 assumes of the engine.
  - **Met 2026-11-25** (stage 11 report), S95a proved with no premise.
- A report appended here in the first brief's form, one entry per stage, each ending in a **Methods** section, with an **In progress** entry kept current while work is open. The theory brief's statuses are updated for the IDs that close.

## Working rules

Those of the [free-knot spline statements brief](free-knot-spline-statements-brief.md#working-rules).

## Report

### In progress

Updated 2026-11-25, after stage 11. Stages 1 to 11 are reported below. S75 to S97 are proved, S95a with no premise; S79's upper half at `g ≤ 2ε` is false as posed (S79d). What still rests on a premise is listed in the stage 9 report; what Part 7 assumes of the engine is restated in the stage 11 report.

- **Building:** nothing.

### 2026-11-25 — Stage 1: S75 and S76 proved, none false as posed

**Landed:** `e35e0023` (S75), `a17ac8b6` (the checkpoint), `8933da38` (S76), and the commit that adds this entry.

**Per statement.** The three modules hold 103 declarations: 97 print `propext`, `Classical.choice` and `Quot.sound`, 5 a subset of them, and 1 none (the list is `artifacts/barcode-stability/axioms-stage1.lean`). No `sorry`, no axiom.

| | Module | Status | What it states |
|---|---|---|---|
| S75a | `BarMultiset.lean` | proved | `PathOrder.bars O f E`: for each vertex outside E, its level and the level of its killer (`PathOrder.killer`, the edge whose younger root it is), or `none`; zero lengths kept. `barMultiset f E` is the bars of `pathOrder f E`. `bars_eq_of_levelCompatible`: any two level-compatible orders give one multiset; `LevelCompatible.bars_eq`: it is `barMultiset f E`. `killer_eq_some_iff_isLow`: the killer is the low of every reduction of the boundary. |
| S75b | `BarMultiset.lean` | proved, **no regularity needed** | `bars_of_refines`: if fₐ < f_b implies hₐ < h_b, the bars of `pathOrder h E` with levels read from f are `barMultiset f E`, for any h. For a regular h with the cut vertices among the ends, `bar_of_refines_some` reads a bar off h's scan: death level h w in h gives death level f w. |
| S75c | `BARS/TieRule.lean` | proved | `twin_bars`: in (0, 5, 1, 5, 0) both ends cut the bars are (5, 0), (1, 1), (5, 1). `twin_coded`: the coded prominence of both peaks is 5. `tie_rule`: at θ = 9/10 the code counts 2 and N counts 1. `tie_rule_broken`: at (0, 5, 1, 5 + δ, 0) both count 1, **for every δ > 0**, not only small δ. |
| S76a | `BarRefinement.lean` | proved, **every bar kept** | `barMultiset_insert`: inserting v with f_k ≤ v ≤ f_{k+1} or the reverse, the bars become the old bars plus (v, v), under each choice of cut ends (`endCuts`). Not only the positive bars and the bar that never dies: the zero-length bars stay as well. |
| S76, general | `BarRefinement.lean` | proved | `IsRefinement.barMultiset_eq`: if g holds f at the points of a strictly increasing σ keeping the ends, and g is monotone one way or the other on each stretch between consecutive points, then under any E carried by σ the bars of g are those of f plus (g y, g y) at each inserted y. S76a is one inserted point. |
| S76b | `BarRefinement.lean` | proved | `positiveBars_admissible`: two admissible lists (`IsAdmissible`) of one function give the same `positiveBars`, the bars whose death is not their birth. `peakBarcode F lo hi cl ch` is defined from any admissible list, and `peakBarcode_eq` reads it from each. `exists_merge` builds the common list on the union of the points. |

**Changes from the posed form.**
- *The bar multiset* is `Multiset (ℝ × Option ℝ)`: birth, and death or `none`. Death never exceeds birth, so "positive length" is "death is not the birth", and that set includes the bar that never dies (`positiveBars`).
- *A level-compatible order* is stated on cells: every cut vertex before every other cell, and among the other cells a strictly higher level first. Ties among cut vertices, and between cells of one level, are free.
- *S75b* needs no regularity of h. Regularity is used only to read the pairs off h's scan.
- *S76a* is stated for cut sets of ends, as posed ("the cut ends stay the ends"); the general theorem takes any E, carried by σ.
- *S76b's lists* are strictly increasing functions `Fin (n + 1) → ℝ` from lo to hi, with F `MonotoneOn` or `AntitoneOn` each closed stretch, the closers' form of S67's hypothesis.

**Witnesses.**
- *S75:* the two lists of S75c are the instances, with the refinements (1, 5, 2, 4, 0) and (1, 5, 2, 5 + δ, 0) through which their bars are read.
- *S76a:* 5 inserted into (0, 10), under each choice of cut ends (`barMultiset_insert_witness`).
- *S76b:* the lists (0, 1) and (0, ½, 1) of the line x on [0, 1] are admissible and give one peak barcode (`positiveBars_id`).

**Gates:**
- `lean` on each file while drafting; `lake build` of the three modules by name with the linter set: no warnings.
- `#print axioms` on all 103 declarations, as above.
- Clean-archive verify on `8933da38`: build exit 0, axioms exit 0, meta-CI exit 0.

**Follow-ups:**
- *Decisions asked for:* S77's route, where `BasisPremise` is stated, and whether it gains smoothness as a field are reported at S77 and S84.
- *The code's tie rule* stays outside Lean (the brief's list): S75c shows it is the one that disagrees with both neighbouring lists.

#### Methods

**S75a, the union-find invariant.** Fix a filtration order O and a set I of cells closed downward in O. Call v a root of I if it is the oldest vertex joined to it in I, joined meaning every edge between them lies in I. Then v is killed by an edge of I exactly when v is no root of I. If the edge j of I kills v, its older root lies in j's runs, every edge of which comes no later than j, so the older root is joined to v in I and v is no root. Conversely, if v is joined in I to an older vertex, take among the edges of I whose runs hold v and an older vertex the earliest, j. The latest edge between two joined vertices has runs covering both, so such edges exist, and the same fact shows that v is the root of the run of j that holds it: an older vertex of that run would give an earlier such edge. The older vertex then lies in j's other run, whose root is older than v, so v is j's younger root.

**S75a, the count.** For a level-compatible O, the cut vertices together with the cells of level at least d, or above d, are initial in O. The bars at (b, d) are the vertices of level b killed at level at least d less those killed above d; the bars at (b, none) are those killed nowhere. Each count killed inside I is the number of vertices of I at level b less the number of roots of I at level b. Two level-compatible orders have as many roots at each level in a set initial for both: send each root of O to the root of O' of its component. That root is not cut, since a cut vertex is older than v in O; it has v's level, since a strictly higher level would come first in O and a strictly lower one later in O'; and two roots of O with one image are joined, hence equal. So every count agrees, and the multisets agree count by count.

**S75b and S75c.** If h refines f's order, a strictly lower f-level at a cell is a strictly lower h-level, the min of two values keeping the comparison, so `pathOrder h E` is level-compatible with f. When h is regular its pairs are those of the scan; the killing edge's h-level is the value of its lower end, which is also its lower end in f, so the bar's death in f is f at that vertex. In (0, 5, 1, 5, 0) the refinement (1, 5, 2, 4, 0) gives the floors at 1, 2 and 3, and so the bars. The coded prominences are the list's own floors, since `ValleyFloor` passes the equal peak, and both are 5.

**S76, the order that prefers original points.** For a refinement g of f through σ, read g in the level-compatible order that breaks a tie of levels first by a rank, 0 on the points of σ and 1 on the inserted points, and f in the order with the index alone. On a superlevel set, two points of f are joined in g exactly when they are joined in f: every inserted point between them lies on a monotone stretch whose two ends are between them, so it lies above the lower end. An inserted point above the level is joined, above the level, to the end of its stretch that is at least as high, which is older in the chosen order, so it is never a root. A point of f is then a root in g exactly when it is one in f, since the vertices it is joined to in g are those of f and inserted ones no higher than one of them. So the roots correspond through σ, and of the vertex counts only the inserted points are new. By the count of S75a the bars at (b, d) with d < b, and at (b, none), are unchanged, and those at (b, b) gain the inserted points of level b.

**S76b.** The union of the points of two admissible lists, sorted, is a list through both; each stretch of the union lies inside a stretch of each list, where F is monotone, so F along the union refines F along each list. The added bars have length zero and leave `positiveBars` as it was.

### 2026-11-25 — Stage 2: S77 proved outright, by the held route

**Landed:** `09f2f511` (S77), `3326e9af` (its witness at the tie), and the commit that adds this entry.

**Per statement.** `BarStability.lean` holds 11 declarations, all printing `propext`, `Classical.choice` and `Quot.sound` (the list is `artifacts/barcode-stability/axioms-stage2-4.lean`). No `sorry`, no axiom, **no premise.**

| | Module | Status | What it states |
|---|---|---|---|
| S77 | `BarStability.lean` | proved | `barMultiset_stable`: for lists f, h of one length with \|fᵢ − hᵢ\| ≤ ε and any E, `Multiset.Rel (BarClose ε) (barMultiset f E) (barMultiset h E)`. `Multiset.Rel` pairs the two multisets element by element, so it is a bijection of bars; `BarClose ε` asks births within ε and deaths within ε, `none` only with `none`. Bars of length zero are matched too. |
| route | `BarStability.lean` | proved | `bars_close`: with the order fixed, every bar moves no faster than the list. `levelCompatible_lerp`: between two consecutive crossings of the straight path, the midpoint's filtration order is level-compatible with the list at every point of the closed stretch. `bars_rel_lerp`: the bars at a and at b are matched within (b − a)ε. |

**Decision asked for: S77's route.** The held route. Along `lerp f h t = f + t(h − f)` two vertex values are affine in t, so they agree everywhere or meet at one parameter at most; `crossings` is that finite set. Inside a stretch with no crossing, the order of its midpoint is level-compatible with the list at every point of the closed stretch, its ends included, so S75a reads the bars of each from that one order. S75a thus does the work the posing gave to S74 inside an order type and to S75b at the ties. The stretches are composed by strong induction on the number of crossings inside.

**Changes from the posed form.** The bijection is `Multiset.Rel (BarClose ε)`. Nothing else changed.

**Witnesses.** `twin_stable` (in `BARS/TieRule.lean`): (0, 5, 1, 5, 0) and (0, 5, 1, 5 + δ, 0) are within δ, and their bars (S75c) are matched within δ, (5, 0) with (5 + δ, 0) and the others to themselves.

**Gates:**
- `lean` while drafting; `lake build` of the module by name with the linter set: no warnings.
- `#print axioms` on all 11 declarations, as above.
- Clean-archive verify on `09f2f511`: build exit 0, axioms exit 0, meta-CI exit 0.

**Follow-ups:** none beyond S78 to S80, which build on it.

#### Methods

**S77.** Write f_t = f + t(h − f). For a pair of vertices u, w, the difference f_t(u) − f_t(w) is affine in t; if it is not identically zero it vanishes at one parameter at most, and the parameters so obtained form a finite set C. On an interval (a, b) containing no point of C, take the filtration order O of f at the midpoint. If a cell d has a strictly lower level than a cell c in f_t for some t in [a, b], let u be the vertex of d carrying its level; for every vertex w of c the affine difference f(u) − f(w) is negative at t, and if it were not negative at the midpoint it would vanish strictly between t and the midpoint, a point of (a, b), which is impossible unless it is identically zero, and it is not. So d's level stays strictly lower at the midpoint, and O puts c first: O is level-compatible with f_t on the closed interval, and by S75a the bars of f_a and of f_b are those of O. With O fixed each bar is a vertex value and the minimum of two, so births and deaths move by at most max |f_a − f_b| = (b − a) max |h − f| ≤ (b − a)ε. Between consecutive points of C the matchings compose, a matching within ε₁ and one within ε₂ giving one within ε₁ + ε₂, and the lengths sum to ε over [0, 1].

### 2026-11-25 — Stage 4: S81 proved; S83 proved from S82, which is carried as a named premise

**Landed:** `408722a3` (S81, S83), and the commit that adds this entry. Built ahead of stages 2 and 3, as the checkpoint allowed.

**Per statement.** `Spline/ZeroCountBound.lean` holds 29 declarations, all printing the standard three. No `sorry`, no axiom. One named premise, `Rolle450`.

| | Module | Status | What it states |
|---|---|---|---|
| S81 | `Spline/ZeroCountBound.lean` | proved | `theorem453_one : Theorem453 1 fun _ => 1`. A piecewise constant with K simple breaks has at most K zeros in Definitions 4.45 to 4.47, `∃ x, eval x ≠ 0` not even used. |
| S82 | — | **open, carried as `Rolle450 m`** | Theorem 4.50 at order m with simple knots: for a nonzero member, Z(s) ≤ Z(D₊s) + 1, D₊s counted at order m − 1 with simple knots. Witness: `rolle450_ofPoly_X`, the line x at order 2, with equality. |
| S83 | `Spline/ZeroCountBound.lean` | proved **from `Rolle450`** | `theorem453_simple (hR : ∀ m ≥ 2, Rolle450 m) : ∀ m ≥ 1, Theorem453 m fun _ => 1`, and `theorem453_cubic`, the instance `cubic_critical_ncard_le` asks for. |

**Changes from the posed form.**
- *S82* is stated for simple knots, the case S83 uses; there continuity is automatic for m ≥ 2. The general multiplicities of the posing are not stated: a knot of full multiplicity m has derivative multiplicity m − 1, which changes the interval count.
- *S83's last step* needs no smoothness beyond continuity: a continuous curve whose right derivative vanishes everywhere is constant (`eval_eq_of_derivCurve_zero`), and a nonzero constant has no zeros in the count (`zeroCount_eq_zero_of_const`).

**What S82 lacks.** The proof is written out below in Methods, and its local half reduces to two identities on the definitions: at an isolated zero of a continuous member with orders l, r ≥ 1, the derivative has orders l − 1, r − 1 and cofactors l·Q_L, r·Q_R, so the sign test flips with the parity and the multiplicity drops by exactly one; and a zero interval of the member is a zero interval of the derivative with the same ends, whose count drops by one in m and has the same flipped parity. Its global half is Rolle between consecutive zero sets, where an extremum of the member gives the derivative a zero of count at least one: a sign change through zero, a root of a one-sided piece, or a zero interval on which the member is constant. Neither half is formalized; together they are the next statement of this part.

**Witnesses.**
- *S81:* the piecewise constant 1, 0, 1 (`gapCurve`) attains the bound, two zeros and two knots (`theorem453_one_gapCurve`, with `gapCurve_zeroCount`).
- *`Rolle450`:* the line x at order 2, one zero, and its derivative 1 at order 1, none (`rolle450_ofPoly_X`).

**Gates:**
- `lean` while drafting; `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 29 declarations, as above.
- Clean-archive verify on `09f2f511`, which holds `408722a3`: build exit 0, axioms exit 0, meta-CI exit 0.

**Follow-ups:**
- *S82 itself,* as the Methods below lay it out, which closes S83 and the cubic bound with no premise.
- *Theorem 4.53 with multiple knots* stays under Still waiting.

#### Methods

**S81.** A member of order 1 is piecewise constant. At a point that is not a break the pieces on its two sides are one nonzero constant, so Definition 4.45 gives zero; at a break with nonzero constants a and b on its sides it gives 1 when ab < 0 and 0 otherwise. A zero interval of Definition 4.46 starts at a break p, with the piece left of p nonzero and the piece at p zero, and ends at the next break q with a nonzero piece; it counts 1 plus the breaks strictly inside, plus at most 1 by the parity rule, so at most the breaks of [p, q]. Without such a q it counts the breaks of [p, ∞). The left-end interval counts the breaks up to the first nonzero one. Charge each to its set of breaks. Inside the set of a zero interval the piece just left of every break past p is zero, so no other interval starts there and no isolated zero sits there; the same holds in the left-end set. So the charged sets are disjoint subsets of the K breaks, and Z ≤ K = m + K − 1.

**S83 from Rolle.** Induct on m. At m + 1 ≥ 2 a member with Z > m + K has, by Rolle, a derivative with Z ≥ m + K in the space of order m with the same simple knots. If the derivative is not identically zero, the bound at m gives Z ≤ m + K − 1, a contradiction. If it is, the member is continuous with zero right derivative everywhere, hence constant, and a nonzero constant's count is zero, again a contradiction.

**S82, the proof to be formalized.** Let s be continuous of order m with simple knots, s ≠ 0, and list its zero sets in order, points and closed intervals. At an isolated zero t with left and right orders l, r ≥ 1 (continuity gives both), write the pieces (X − t)^l Q_L and (X − t)^r Q_R. The derivative's pieces are (X − t)^(l−1)(l Q_L + (X − t) Q_L′) and likewise, so their orders are l − 1, r − 1 and their cofactors l Q_L(t), r Q_R(t): α drops by one and the sign test (−1)^l Q_L Q_R < 0 becomes its negation, so Definition 4.45's parity rule fires for the derivative exactly when it fires for s, and the multiplicity drops by exactly one. A zero interval of s from the break p to the break q is a zero interval of the derivative between the same breaks: the derivative of a zero piece is zero, and the pieces at the ends are nonzero polynomials vanishing at the end, so their derivatives are nonzero. Its count m + Σ + parity becomes (m − 1) + Σ with the parity rule again unchanged, since the sign test flips with m's parity. So each zero set of s contributes its multiplicity less one to Z(D₊s). Between two consecutive zero sets s does not vanish; at an extremum x* of s there, the right derivative is of one sign and the left of the other or zero, so D₊s has at x* an isolated zero of multiplicity at least one, or a zero interval through x* on which s is constant and nonzero, which counts at least m − 1 ≥ 1. These zeros lie in the open gaps, apart from the zero sets of s, so Z(D₊s) ≥ Σ(zᵢ − 1) + (r − 1) = Z(s) − 1 for r zero sets.

### 2026-11-25 — Stage 3: S78 to S80 proved; S79 on curves needs the lower gate positive

**Landed:** `f15255d1` (S78 to S80), and the commit that adds this entry.

**Per statement.** `PeakBarcodeStability.lean` imports neither stability module and holds 33 declarations: 31 print `propext`, `Classical.choice` and `Quot.sound`, 2 a subset (the list is `artifacts/barcode-stability/axioms-stage3.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| S78 | proved | `peakBarcode_stable`: for F, H with admissible lists and \|F − H\| ≤ ε on [lo, hi], under any cut ends, `peakBarcode F = A₁ + A₂`, `peakBarcode H = B₁ + B₂` with `Multiset.Rel (BarClose ε) A₁ B₁` and every bar of A₂ and of B₂ dying with length at most 2ε. The bar that never dies is never unmatched, since `BarClose` pairs `none` only with `none`. |
| S78, the carrier | proved, **flat pieces included** | `exists_admissible`: a continuous curve of the carrier has an admissible list on every window lo ≤ hi: the ends, the breaks inside, and the interior roots of the derivatives of the pieces that are not flat. |
| S79a | proved; **on curves for g > 2ε** | Lists: `barCount_sandwich`, at every gate, zero lengths counted. Curves: `peakCount_sandwich`, N(F; g + 2ε) ≤ N(H; g) ≤ N(F; g − 2ε) for g > 2ε. |
| S79b | proved; **on curves with 2ε(1 + θ) < θ·range F** | Lists: `barCount_relative`, θ ≥ 0. Curves: `peakCount_relative`, `peakRange` the range read from any admissible list, and `peakRange_close`: ranges within 2ε. |
| S79c | proved | `barCount_locally_constant`, `peakCount_locally_constant`: with no bar's length within 2ε(1 + θ) of θ·range F, and on curves the lower gate positive, every H within ε has F's gated count. The regular set is the gap alone: ties impose nothing. |
| S79d | a remark, sharpened | On curves the bound needs the lower gate positive. At g ≤ 2ε it fails: F ≡ 0 on [0, 4] with the list (0, …, 4) and H the two-tent curve through (0, ε, 0, ε, 0), both ends closed, give N(H; ε) = 2 (the peak of length ε and the bar that never dies, length ε) while N(F; −ε) = 1 (F's bar that never dies). This is S51b's regime; on lists, which count the bars of length zero, the bound holds at every gate. The counterexample is computed by hand here, not in Lean. |
| S80 | proved | `confidence_peakCount`, `confidence_peakMatching`: if μ gives `ENNReal.ofReal (1 − α)` to the band \|F_ω − F̂\| ≤ ε on the window, it gives at least that to the sandwich, at g > 2ε, and to S78's matching. Measure monotonicity; no measurability. The coefficient band on draws is stage 5's `confidence_draw`. |

**Changes from the posed form.**
- *N on curves* is `peakCount`: the bars of the peak barcode of length at least g, the bar that never dies taking the range, read from any admissible list (`peakCount_eq`). On curves the bars of length zero are not counted, which is why the sandwich needs a positive lower gate; on lists they are, and it holds at every gate.
- *S78's matching* is stated as a split of each barcode into a matched part and an unmatched part, the matched parts related by `Multiset.Rel (BarClose ε)`.
- *S80* takes α real, with `ENNReal.ofReal (1 − α)` as in `confidence_pushforward`.

**Witnesses.** `admissible_of_monotoneOn`; `exists_admissible_line` (the carrier's line x on [0, 1]); `peakCount_sandwich_line` (x and x + ε on [0, 1]); and S80 at a point mass on the line, inside the band of width 0.

**Gates:**
- `lean` while drafting; `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 33 declarations, as above.
- Clean-archive verify on `f15255d1`: build exit 0, axioms exit 0, meta-CI exit 0.

**Follow-ups:**
- *S79d's counterexample in Lean,* if the remark is to be a statement: two five-point lists, read through refinements as in S75c.
- *The code's count at an end maximum* stays outside, as the brief has it: S79 bounds the barcode's count.

#### Methods

**Lists.** S77 matches the bars of f and h within ε. A bar's length is birth less death, or the range for the bar that never dies, and the ranges of lists within ε differ by at most 2ε, since the maximum and the minimum each move by at most ε. So matched bars have lengths within 2ε, and the matching carries the bars of f of length at least g + 2ε into those of h of length at least g, and back with the gates exchanged. With θ ≥ 0 the relative gates differ from the absolute ones by at most 2εθ, which gives the relative form; if no bar's length lies within 2ε(1 + θ) of the gate, the two outer counts agree and squeeze the middle one.

**Curves.** Two admissible lists, one of F and one of H, lie on the union of their points. Along it F refines F's list and H refines H's, so by S76 the bars of positive length are F's and H's peak barcodes, and the ranges are kept: each inserted value lies between the two ends of its monotone stretch. S77 on the common list matches all bars within ε. Splitting the matching by length, a positive bar matched to a bar of length zero has birth and death within ε of one value, so it dies with length at most 2ε; the rest is the matched part. At a positive gate the bars of length zero do not count, so the curves' counts are the lists' counts there.

**The carrier.** On a window, take the ends, the breaks inside and the interior roots of the derivatives of the pieces whose derivative is not zero. Between two consecutive points no break falls, so one piece P is in force, and by continuity the curve equals P on the closed stretch. If P′ = 0 the curve is constant there; otherwise P′ has no root strictly inside, so P is strictly monotone there.

**S80.** The band event is contained in the sandwich event, and in the matching event, by S79a and S78 applied draw by draw; a measure is monotone on all sets.

### 2026-11-25 — Stage 5: S84 and S86a proved; `BasisPremise` moved to an axiom-free module

**Landed:** `e412d984` (S84, S86a), and the commit that adds this entry.

**Per statement.** The three new modules hold 19 declarations, all printing `propext`, `Classical.choice` and `Quot.sound` (the list is `artifacts/barcode-stability/axioms-stage5.lean`). No `sorry`, no axiom.

| | Module | Status | What it states |
|---|---|---|---|
| S84a | `Spline/BasisPremise.lean` | proved | `drawCurve hB β` and `drawCurve_spec`: under `BasisPremise B lo hi knots deg`, every β gives a `PiecewisePoly` with breaks among the knots, degree at most `deg`, equal to Σ βᵢ Bᵢ on [lo, hi]. It is `combo`, a finite linear combination of the members' curves on the union of their breaks (`eval_combo`, `degreeLE_combo`, `combo_breaks_subset`). |
| S84b | `Spline/BasisPremise.lean` | proved | `agreeOrder_combo`: agreement of order r passes to a finite combination. `drawCurveSmooth_spec`: under `BasisSmooth B lo hi knots deg r` the draw agrees to order r; `drawCurveSmooth_inSpace`: at r = deg − 1, deg ≥ 1, it lies in the simple-knot space of order deg + 1. |
| S84c | `Spline/DrawCurve.lean` | proved, instances | A draw over smooth members is continuous and has an admissible list (`drawCurveSmooth_admissible`, S67 and S78's carrier part). Coefficients within ε give draws within ε (`drawCurveSmooth_band`, `band_le`), so S78, S79a and S80 hold between draws (`drawCurveSmooth_peakBarcode_stable`, `drawCurveSmooth_peakCount_sandwich`, `confidence_draw`). A cubic draw over members agreeing to order 2 has at most #knots + 2 critical points, from S83 through `Rolle450` (`drawCurveSmooth_critical_ncard_le`). S53's candidate set and S54's features are statements on any `PiecewisePoly` and apply to `drawCurveSmooth hS β` as they stand. |
| S86a | `BAMRS/TensorBand.lean` | proved | `tensor_nonneg`, `tensor_sum_one`: under the premise for B and for C, the products Bⱼ(x)Cₗ(y) are nonnegative and sum to one on the box. `band_le₂`: coefficients within ε give tensor surfaces within ε on the box. |

**Decisions asked for.**
- *Where `BasisPremise` is stated:* in `Enthymemata/Spline/BasisPremise.lean`, namespace `Spline`, with `band_le`; the module imports no axiom. `StabilityOnDomain.lean` imports it and opens the two names (`open Spline (BasisPremise band_le)`); its axioms, its other theorems and its two witnesses (`indicatorBasis_premise`, `hatBasis_premise`) are unchanged and now witness the moved structure.
- *Smoothness, field or hypothesis:* **a separate hypothesis,** `BasisSmooth B lo hi knots deg r`. The band and the indicator basis need no smoothness, and the order a basis has depends on the basis (order m − 2 for B-splines of order m at simple knots, less at multiple ones), so a field would fix r in the premise's signature.

**Changes from the posed form.** S84a states the draw's curve as a definition with its properties rather than an existential; S84b's space statement takes deg ≥ 1.

**Witnesses.**
- *`BasisPremise`:* `indicatorBasis_premise` and `hatBasis_premise` in `StabilityOnDomain.lean`, now instances of `Spline.BasisPremise`.
- *`BasisSmooth`:* `basisSmooth_indicator`, the one-cell indicator on [0, 1] with the constant 1 as its curve, smooth to every order; with `indicatorBasis_premise` every statement of S84 applies to it.
- *S86a:* the hypotheses are two instances of the premise, such as the two witnesses above.

**Gates:**
- `lean` while drafting; `lake build` of the three modules and of `StabilityOnDomain.lean` by name with the linter set: no warnings in the new modules (`Stability.lean` reports its own `sorry`, unchanged).
- `#print axioms` on all 19 declarations, as above.
- Clean-archive verify on `e412d984`, the three modules and `StabilityOnDomain.lean`: build exit 0, axioms exit 0, meta-CI exit 0.

**Follow-ups:**
- *S86b,* the tensor draw as a `BoxSurface`, is stage 6 with S85.

#### Methods

**S84.** A finite combination Σ βᵢ cᵢ of curves of the carrier is a curve on the union of their breaks: between two points with no break of the union in between, every cᵢ keeps its piece, so the combination of the pieces is kept. Its degree is at most the largest, and its iterated derivatives are the combinations of the members', so agreement of order r at every break of the union holds when it holds for each member: at a point that is not a break of cᵢ, cᵢ's two adjacent pieces coincide. A draw is the combination of the members' curves, equal to Σ βᵢ Bᵢ on the window where each curve equals its member. At r = deg − 1 a curve of degree deg agrees to order (deg + 1) − 2, which is membership in the simple-knot space of order deg + 1.

**S84c.** A curve agreeing to some order agrees to order 0, so it is continuous and has an admissible list. The coefficient band bounds the difference of two draws on the window by the convex-combination bound: on the window the members are nonnegative and sum to one. With the band as the hypothesis of S78, S79 and S80, each applies to two draws.

**S86a.** The products are nonnegative where each factor is. Their sum over the pairs is the product of the two sums, each one. The difference of two tensor surfaces is the sum of the coefficient differences with the products as weights, so the convex-combination bound gives ε.

### 2026-11-25 — Stage 6: S85a to S85d, S85f and S86b proved; S85e's second tier open

**Landed:** `a9b6f89b` (S85, S86b), and the commit that adds this entry.

**Per statement.** `Spline/BSplineBasis.lean` and `BAMRS/TensorDraw.lean` hold 29 declarations: 27 print `propext`, `Classical.choice` and `Quot.sound`, 2 a subset (the list is `artifacts/barcode-stability/axioms-stage6.lean`). No `sorry`, no axiom.

| | Module | Status | What it states |
|---|---|---|---|
| S85a | `Spline/BSplineBasis.lean` | proved | `bspline t m i`: order 1 the indicator of [tᵢ, tᵢ₊₁), order m + 2 by Theorem 4.15's recurrence with the weight (x − tᵢ)/(t_{i+k} − tᵢ), zero on a span of length zero. |
| S85b | same | proved | `bspline_nonneg_support` (Theorem 4.17): on monotone knots, nonnegative and zero outside [tᵢ, tᵢ₊ₘ). |
| S85c | same | proved, **on any monotone knots** | `sum_bspline_Ico` (Theorem 4.20): on [t_{a+m−1}, t_b) the indices a ≤ i < b sum to one. On clamped knots, closed at hi by the left limits (`clamped`), the sum is one on the closed window (`sum_bsplinePoly_last`). |
| S85d | same | proved | `bsplinePoly t m i k`, the piece on [t_k, t_{k+1}), of degree at most m − 1; `clampedCurve`, a member as a curve of the carrier; `clamped_premise`: on `ClampedKnots t m n lo hi` the basis meets `BasisPremise` on [lo, hi] with degree m − 1. |
| S85e | — | **open** | The derivative formula (Theorem 4.16), the derivative's coefficients (Theorem 5.9, A4) and agreement to order m − 2 at a simple knot are not formalized, so `BasisSmooth` for B-splines remains a premise. |
| S85f | same | proved | `clamped_order_one`: on the knots 0, 1, 1, … the clamped basis of order 1 is the indicator of [0, 1], the function `indicatorBasis`. `bspline_two_eq_hat`: order 2 is `Spline.hat` of `Lemmas/Spline/`, on any knots. |
| S86b | `BAMRS/TensorDraw.lean` | proved | `tensorDraw c e p q β`: a `BoxSurface 2 ℕ` on the two families' breaks over the monomial factors, each cell the monomial expansion of Σ βⱼₗ Pⱼ(x)Qₗ(y). `tensorDraw_eval`: it is Σ βⱼₗ cⱼ(x) eₗ(y). `continuous_tensorDraw` and `tensorDraw_agreeAxis_zero`: with continuous members it is continuous and agrees to order 0 along both axes, so S55's and S58's restrictions apply. |

**Changes from the posed form.**
- *The end convention (S85c).* The half-open spans give every B-spline the value 0 at hi = tₙ. `clamped` takes there the left limit of each member, the value of its piece on the last span, which is the end form of Theorem 4.13. Under it the sum is one on the closed window, and each member is still a curve of the carrier, whose piece from hi on is the last span's.
- *Clamped knots* (`ClampedKnots`) have m-fold end knots and interior knots strictly inside (lo, hi), so the last span is not empty.
- *S86b's surface* indexes its cells by exponent pairs up to (p, q), the members' degrees.

**Witnesses.** `clampedKnots_linear` (0, 0, 1, 1) and `clampedKnots_cubic` (0, 0, 0, 0, ½, 1, 1, 1, 1), so `clamped_premise` gives the linear and the cubic clamped bases on [0, 1]; `tensorDraw_line`, x·y as a tensor draw of two lines, continuous along both axes.

**Gates:**
- `lean` while drafting; `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 29 declarations, as above.
- Clean-archive verify on `a9b6f89b`: build exit 0, axioms exit 0, meta-CI exit 0.

**Follow-ups:**
- *S85e,* which would make `BasisSmooth` for B-splines a theorem and close A4.
- *`EvaluateBasis` against S85* stays a test, outside Lean.

#### Methods

**Support and sign.** By induction on the order: a nonzero term of the recurrence has its lower-order B-spline nonzero, so x lies in that B-spline's span, inside [tᵢ, tᵢ₊ₘ); there the weight's denominator is positive, so the first weight lies in [0, 1) and one less the second in (0, 1].

**The sum.** Fix x in [t_{a+m}, t_b). Splitting the recurrence and shifting the second sum's index, the terms at a and at b drop out, because x is past the support of the B-spline of index a and before that of index b, and the two weights of every inner index add to one. What remains is the sum of order m over a + 1 to b − 1, on the same interval, which is one by induction; at order 1 exactly one half-open span of [t_a, t_b) holds x.

**The pieces and the premise.** The same recurrence on polynomials, with the weight as the linear polynomial, gives on each span the polynomial that agrees with the B-spline there, of degree at most m − 1. A member's curve reads its piece at x from the last span with t_k ≤ x, so it changes only at knots. On clamped knots the pieces of the last span sum to one on that span, an infinite set, hence as polynomials, hence at hi; each is nonnegative on the span and so at its right end by continuity. A member is supported between tᵢ and hi.

**S86b.** The product of two polynomial pieces is the double sum of their coefficients times the monomials; summed over the members with the coefficients β it is a monomial expansion whose coefficients change only where a member's piece does, at the union of the breaks of each axis. The surface is then the finite sum Σ βⱼₗ cⱼ(x) eₗ(y), continuous with its members.

### 2026-11-25 — Stage 7: S87 to S89 proved; S87's surface step takes the partial cellwise

**Landed:** `2bbd0034` (S87 to S89), and the commit that adds this entry.

**Per statement.** `BAMRS/BernsteinCoefficients.lean`, `BAMRS/SmoothAgreement.lean` and `BAMRS/BassCell.lean` hold 13 declarations, all printing `propext`, `Classical.choice` and `Quot.sound` (the list is `artifacts/barcode-stability/axioms-stage7.lean`). No `sorry`, no axiom.

| | Module | Status | What it states |
|---|---|---|---|
| S87 | `BAMRS/BernsteinCoefficients.lean` | proved | `pow_eq_sum_bernstein`: sʲ = Σₖ (C(k, j)/C(n, j))·bₙ,ₖ(s) for j ≤ n. `bernCoeff`, `eval_eq_bernstein`: a polynomial of degree at most n is, on any interval, the Bernstein form of explicit coefficients. `tensor_eq_bernsteinForm₂`: a finite sum Σ a·P(x)·Q(y) with deg P ≤ n, deg Q ≤ m, which includes every tensor expansion over monomials, is on any box the tensor Bernstein form of Σ a·bernCoeff P·bernCoeff Q. `enclosure_tensor`: so `enclosure_bernstein` applies to any function given cellwise by such sums; `enclosure_partial₀`: in particular to a `BoxSurface`'s first partial, cell by cell. |
| S88 | `BAMRS/SmoothAgreement.lean` | proved | `agreeOrder_of_contDiff`: a curve of the carrier with Cʳ value agrees to order r. `agreeAxis_of_contDiff`: a `BoxSurface` with Cʳ value satisfies `AgreeAxis i r` on every axis; `agreeAxis_zero_of_continuous` is r = 0. |
| S89 | `BAMRS/BassCell.lean` | proved | `tensorExpansion_eq_cellExpansion`: `BASS.tensorExpansion` is `cellExpansion` over the Legendre factors, by definition; `bassSurface`: a BASS draw as a `BoxSurface` with no breaks. `BassIntegrals.lean` is imported as it stands. |

**Changes from the posed form.** *S87's surface step* takes the partial cellwise: `enclosure_partial₀` asks that the function equal, on each closed subdivision cell, the first partial of the cell of the surface in force there (`hF`). That holds inside the surface's cells; on a shared edge it needs the partials of the two cells to agree, which S88 gives for a C¹ surface but which is not assembled here, so the step from "the surface's partial vanishes at y" to "the function vanishes at y" is the caller's on edges. The second axis is the same statement with the axes exchanged.

**Witnesses.** `bernCoeff_line`: the line x on [2, 4] has the degree-1 Bernstein coefficients 2 and 4, its end values. S88's hypothesis holds for any polynomial surface, such as `tensorDraw_line`'s x·y; S89 is definitional.

**Gates:**
- `lean` while drafting; `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 13 declarations, as above.
- Clean-archive verify on `2bbd0034`: build exit 0, axioms exit 0, meta-CI exit 0.

**Follow-ups:**
- *The edge step of S87 on a C¹ surface:* with S88 at r = 1 on both axes, the cell partials agree on shared edges, so the cellwise function is the surface's partial everywhere.

#### Methods

**S87.** Write sʲ = sʲ(s + (1 − s))ⁿ⁻ʲ and expand by the binomial theorem; the term of (1 − s)ⁿ⁻ᵏ sᵏ has coefficient C(n − j, k − j), which is C(k, j)C(n, k)/C(n, j) by C(n, k)C(k, j) = C(n, j)C(n − j, k − j). A polynomial P of degree at most n composed with s ↦ c + (d − c)s has degree at most n; expanding it in monomials and each monomial in the Bernstein basis gives its Bernstein coefficients. A product P(x)Q(y) is then the product of two Bernstein forms, a tensor Bernstein form, and sums of tensor forms are tensor forms of the summed coefficients. On a closed subdivision cell, the map of the unit square onto the cell carries the function to that tensor form, which is the hypothesis of `enclosure_bernstein`.

**S88.** Along a curve with Cʳ value, the j-th derivative of the value, j ≤ r, is continuous. On the open interval left of a break the value is the left piece, so there the j-th derivative is the piece's j-th derivative, and by continuity also at the break; on the right likewise with the piece at the break. The two pieces' j-th derivatives therefore agree at the break. A surface's restriction to an axis line is such a curve, Cʳ as the composition of the surface with the line.

**S89.** Both expansions are Σ_α a_α Π_v P_{α_v}(x_v) with P the Legendre polynomials; they are equal by definition.

### 2026-11-25 — Stage 8: S90 to S93 proved

**Landed:** `ec9230a2` (S90 to S93), and the commit that adds this entry.

**Per statement.** `Spline/AffineInvariance.lean`, `Spline/BreakInflection.lean`, `BARS/PooledFields.lean` and `BARS/BranchWidth.lean` hold 34 theorems, all printing `propext`, `Classical.choice` and `Quot.sound` (the list is `artifacts/barcode-stability/axioms-stage8.lean`). No `sorry`, no axiom.

| | Module | Status | What it states |
|---|---|---|---|
| S90 | `Spline/AffineInvariance.lean` | proved | Under g(x) = a·f((x − x₀)/s) + b with a, s > 0. `eVariationOn_affine`: the total variation over [x₀ + s·lo, x₀ + s·hi] is a times that of f over [lo, hi]; `eVariationOn_comp_monotone`: it is unchanged by any increasing map of x. `levelWidth_affine`: the width of the superlevel set over the mapped window, at the level a·ℓ + b, is s times that of f at ℓ. `hasDerivAt_affine_unit`: with a = s, g′(x₀ + s·u) = f′(u). `arcLength_affine`: ∫ √(1 + f′((x − x₀)/s)²) over the mapped window is s times ∫ √(1 + f′²) over the window. `curvature`, `curvature_affine`: f″/(1 + f′²)^{3/2} with f′ kept and f″ divided by s is divided by s. |
| S91 | `Spline/BreakInflection.lean` | proved | On a curve of the carrier with `DegreeLE 3` and `AgreeOrder 2`, at any b with f″(b) = 0. `deriv_near`: f′(x) = f′(b) + f‴(b±)(x − b)²/2 on either side of b. `inflection_kind_at_break`: with the third derivatives of the left piece and of the piece at b of one sign, \|f′\| has a local maximum at b when f′(b)·f‴(b⁺) < 0 and a local minimum when f′(b)·f‴(b⁺) > 0. `no_inflection_at_break`: with them of opposite signs, f‴(b⁺)·f″(x) > 0 for every x ≠ b within some δ of b, so f″ keeps one sign across b. |
| S92 | `BARS/PooledFields.lean` | proved | `Ensemble M`: nonnegative weights summing to one, a finite set of peak locations and a finite set of spans per draw; `intensity`, `meanCount`, `cellOf`, `binValue`, `coverage`. a: `intensity_union`, `intensity_window`, `sum_binValue`. b: `coverage_mem`. c: `cellOf_dist`. d: `fixedK_labelling`, `fixedK_no_common_count`. e: `twoAtoms_spec`. f: `intensity_lintegral_union`. |
| S93 | `BARS/BranchWidth.lean` | proved | `branchWidth_mean_ne`: the tents of half-base 1 and 2 (`tentCurve`), curves of the carrier on [−2, 2], read at −2, 0, 2, are (0, 1, 0), and so is their mean; S69's `deathLevel` at the top, both ends cut, is 0 for all three; with h = 1 and ρ = ½ the span level is ½, where the widths are 1 and 2 and the width of the mean is 4/3 ≠ 3/2. |

**Changes from the posed form.**
- *S90's arc length and curvature* are stated on the derivative. Arc length is the integral of √(1 + f′((x − x₀)/s)²), which is √(1 + g′(x)²) by `hasDerivAt_affine_unit`. Curvature is stated on the values f′ and f″ at a point: g′ is f′((x − x₀)/s), so g″ is f″·(1/s) by `PiecewisePoly.hasDerivAt_affine` with A = 1 applied to f′, and `curvature_affine` takes that value. The posed pointer `eVariationOn_eq_sum` is not used: Mathlib's `eVariationOn.comp_eq_of_monotoneOn` gives the increasing map directly. The width is `BARS.levelWidth`, the measure of a superlevel set over a window, at any level mapped with the curve; a span's drop level is one such level.
- *S91* is stated at any point b, a break or not. The one-sided third derivatives are those of `leftPiece b` and of `piece b`; f″(b) = 0 is read from `piece b`, and the left piece agrees there by `AgreeOrder 2`. The posed f′·f‴ takes the right third derivative, which under one sign has the sign of the left. No inflection is stated as a sign: f‴(b⁺)·f″ > 0 on a punctured neighbourhood of b.
- *S92d* restates `fixedK_readout_ill_posed` as two theorems. The component-wise mean of a fixed-K vector depends on how each draw's peaks are labelled, even when every draw has K peaks (`fixedK_labelling`: draws {0, 1} and {0, 3} of weight ½ give the pooled vector (0, 2) under increasing labels and (3/2, 1/2) with the second draw's labels exchanged). When two draws' counts differ, no K fits every draw (`fixedK_no_common_count`). *S92a*'s window is any set holding every peak, and the binning identity holds over any finite set of cells holding every peak's cell. The nearest cell is `round ((x − x₀)/Δ)`, which takes the upper cell on a tie. The peak sets are any finite sets; S70's gated peak set is one instance. *S92f* asks measurability of the count in A only.
- *S93*: c is S69's death level on the candidate list, the curve read at −2, 0, 2.

**Witnesses.** S90's statements are identities with no hypothesis beyond a, s > 0. S91: `cubeAbs_no_inflection`, \|x\|³ as the pieces −x³ and x³ meeting at the break 0 with value, slope and curvature 0 and third derivatives −6 and 6, so f″ > 0 on both sides; `cubePlus_flattest`, x³ + x with no break, f″(0) = 0 and f′(0)·f‴(0) = 6 > 0, so \|f′\| has a local minimum at 0. x³ − x meets the local-maximum branch (f′(0)·f‴(0) = −6); not formalized. S92: `pairEnsemble` (d), `twoAtoms` (e). S93 is its own witness.

**Gates:**
- `lean` while drafting; `lake build` by name with the linter set: no warnings in the four modules; the root `Enthymemata` builds, its two `sorry` warnings being `Stability.lean`'s and `CumulativeField/Local.lean`'s, as before.
- `#print axioms` on all 34 declarations, as above.
- Clean-archive verify on `ec9230a2`: build exit 0, axioms exit 0, meta-CI exit 0, no `sorryAx`.

**Follow-ups:**
- *g″ as one statement:* a `HasDerivAt` chain giving g″(x₀ + s·u) = f″(u)/s, so that `curvature_affine` reads on g directly.
- *S92 on S70's set:* `Ensemble.peaks` instantiated with each draw's gated peaks from S70.
- *The closers stage, next:* S85e's first rung (continuity of the clamped basis's draws), S82, S85e's rest, S79d's counterexample in Lean, the lower half of S79 at g > 0, death at or below birth, and S87's edge step.

#### Methods

**S90.** Total variation is the supremum over increasing finite sequences in the set of Σ\|F(xᵢ₊₁) − F(xᵢ)\|. A monotone φ carries increasing sequences in t to increasing sequences in φ(t), so the variation of F∘φ on t is that of F on φ(t) (`eVariationOn.comp_eq_of_monotoneOn`); x ↦ (x − x₀)/s maps [x₀ + s·lo, x₀ + s·hi] onto [lo, hi]. Each increment of a·F + b is a times the increment of F, so the sums scale by a and, a being a constant factor, so does their supremum. The superlevel set of g at a·ℓ + b over the mapped window is the preimage of F's superlevel set at ℓ over [lo, hi] under x ↦ s⁻¹(x − x₀); Lebesgue measure is invariant under the translation and multiplied by \|s\| under the preimage of multiplication by s⁻¹. With a = s the chain rule gives g′(x₀ + s·u) = s·f′(u)·(1/s) = f′(u). The substitution x = x₀ + s·u carries the arc-length integral over the mapped window to s times the integral over the window. Curvature f″/(1 + f′²)^{3/2} with f′ unchanged and f″ divided by s is divided by s.

**S91.** Near b the curve is the left piece on (leftStart b, b] and the piece at b on [b, b′) for some b′ > b. On each side f′ is the derivative of a cubic, a polynomial Q of degree at most 2 with Q(b) = f′(b) and Q′(b) = f″(b) = 0 by agreement of order 2, and Q″ the piece's third derivative, so Taylor's formula for degree 2 gives f′(x) = f′(b) + f‴(b±)(x − b)²/2. With the two third derivatives of one sign, f′(x) − f′(b) has, on both sides, the weak sign of f‴(b⁺). If f′(b)·f‴(b⁺) < 0, then f′(b) ≠ 0, f′ keeps the sign of f′(b) near b by continuity, and (f′(x) − f′(b))·f′(b) ≤ 0, so \|f′(x)\| ≤ \|f′(b)\|; the local minimum is the same argument with the inequality reversed. The second derivative is, on each side, the derivative of Q, of degree at most 1 with value 0 at b, so f″(x) = f‴(b±)(x − b). With f‴(b⁻) and f‴(b⁺) of opposite signs, f‴(b⁻)(x − b) for x < b and f‴(b⁺)(x − b) for x > b both have the sign of f‴(b⁺).

**S92.** Every pooled field is a finite weighted sum over draws of a finite count, so each identity holds draw by draw. The count of a draw's peaks in A ∪ B, A and B disjoint, is Σ_p 1[p ∈ A ∪ B] = Σ_p (1[p ∈ A] + 1[p ∈ B]); a window holding every peak filters nothing out. Binning assigns each peak one cell, so the counts over the cells of a set holding every peak's cell sum to the draw's count (a fibre decomposition), and exchanging the sums over cells and draws gives the mean count. The binned location x₀ + Δ·round((x − x₀)/Δ) is within Δ/2 of x since \|y − round y\| ≤ ½. Coverage weights each draw by an indicator of whether any of its spans holds x, so each term lies in [0, wᵢ] and the sum in [0, 1]. The fixed-K labelling and the two atoms are computed on their two-draw ensembles. The measure form is the finite identity under the integral, with additivity of the lower integral when one summand is measurable.

**S93.** A tent of half-base w ∈ [1, 2] is 0 at ±2 and 1 at 0, so the two tents and their mean read (0, 1, 0) at the candidate list. S69's death level with both ends cut is the larger of the lowest values left and right of the top vertex, both 0. The span level 1 − ½(1 − 0) is then the half maximum, and the widths there are the full widths at half maximum already proved: 1 and 2 for the tents, and 4/3 for the mean, which on \|x\| ≤ 1 is 1 − 3\|x\|/4 and reaches ½ at \|x\| = 2/3. The mean of the widths is 3/2. The death level, read at the candidate list, is the same for both curves and their mean, while the widths at that shared level do not average.

### 2026-11-25 — Stage 9, the closers: S82 and S85e proved, S87's edge step, S79d in Lean, S79's lower half, death at or below birth

**Landed:** `9de66a64` (S85e's first rung), `b2b95c98` and `e91c4b0b` (S82), `4e68a92c` and `bd2824ed` (S85e's rest, A4), `170f3fa3` (the three small items), `c6ebff5a` (S87's edge step), `666d6f73` (S91's local-maximum witness, asked after stage 8), `d3d29b3f` (the interior-knot breaks, the bound `K + 2`, and S87 at critical points, from the supervisor's reading of the closers), and the commit that adds this entry.

**Per statement.** New modules `Spline/BSplineSmooth.lean`, `Spline/Rolle.lean`, `PeakCountGate.lean` and `BAMRS/EdgeStep.lean`; additions to `Spline/BSplineBasis.lean`, `BAMRS/TensorDraw.lean`, `BarMultiset.lean`, `BarRefinement.lean` and `PeakBarcodeStability.lean`. The 103 declarations listed in `artifacts/barcode-stability/axioms-closers.lean` all print `propext`, `Classical.choice` and `Quot.sound`, or a subset of them. No `sorry`, no axiom.

| | Module | Status | What it states |
|---|---|---|---|
| S85e, first rung | `Spline/BSplineSmooth.lean` | proved | `jump_bsplinePoly`: at `t_k < τ = t_{k+1} = ⋯ = t_{k+μ}`, the piece of order `m` on the span `k + μ` minus its piece on the span `k`, at `τ`, is `[i = k + μ + 1 − m] − [i = k]` for `1 ≤ m ≤ μ + 1`. `eval_bsplinePoly_jump_eq`: zero for every `m ≥ μ + 1`. `clamped_smooth_zero`: the clamped basis meets `BasisSmooth` at `r = 0` when no interior knot has multiplicity `m`. Instances at the clamped cubic basis with one interior knot: `confidence_draw_cubic`, and `tensorDraw_cubic` (`continuous_tensorDraw` and `AgreeAxis i 0`). |
| S82 | `Spline/Rolle.lean` | proved | `zeroCount_le_derivCurve`: a continuous curve not zero everywhere has, at order `m ≥ 2` and for any multiplicities `μ`, `Z_m(s) ≤ Z_{m−1}(D₊s) + 1`, both counts taken with the same `μ`. `rolle450` for every `m ≥ 2`; `theorem453_simple_of_rolle`: Theorem 4.53 for simple knots at every order, with no premise; `cubic_critical_ncard_le_of_rolle`: S53's global bound with none. |
| S85e | `Spline/BSplineSmooth.lean` | proved | `derivative_bsplinePoly` (Theorem 4.16): on a nonempty span the derivative of the piece of order `j + 1` is `j·(P_{j,i}/(t_{i+j} − t_i) − P_{j,i+1}/(t_{i+1+j} − t_{i+1}))`. `derivative_sum_bsplinePoly` (A4): the derivative of a draw's piece has the coefficients `j·(βᵢ − β_{i−1})/(t_{i+j} − t_i)` one order down. `iterate_derivative_bsplinePoly_jump_eq` (Theorem 5.9's agreement): the `r`-th derivatives agree across a knot of multiplicity `μ` for `m ≥ μ + 1 + r`. `clampedCurve_agreeOrder`, `clamped_smooth`: `BasisSmooth` at `r` when no interior knot has multiplicity `m − r`, so `r = m − 2` at simple knots; `clamped_smooth_interior`, the same on the interior knots alone. Instances: `clamped_smooth_cubic_two`; `critical_ncard_le_cubic` and `critical_ncard_le_three`, S53's bound at a cubic draw with one interior knot, `3 = K + 2`, with no premise; `clamped_smooth_cubic₂` with two interior knots. |
| S79d | `PeakCountGate.lean` | the posed form false, counterexample proved | `peakCount_upper_fails`: for `0 < a ≤ ε` the flat curve and the zigzag through `−a, a, −a, a, −a` on `[0, 4]` lie within `ε`, and with both ends cut `N(H; 2a) = 2 > 0 = N(0; 2a − 2ε)`. |
| S79, lower half | `PeakBarcodeStability.lean` | proved | `peakCount_lower`: `N(F; g + 2ε) ≤ N(H; g)` at every `g > 0`. `peakCount_relative_lower`: `N(F; θ·range F + 2ε(1 + θ)) ≤ N(H; θ·range H)` whenever `θ·range H > 0`. |
| Death at or below birth | `BarMultiset.lean`, `BarRefinement.lean` | proved | `PathOrder.LevelCompatible.death_le`, `death_le_birth`; `barLength_nonneg`; `mem_positiveBars_iff`: the positive bars are those that never die and those of positive length. |
| S87's edge step | `BAMRS/EdgeStep.lean` | proved | `partial₀_eq`: under `AgreeAxis 0 1` and `AgreeAxis 1 0`, at every point of a closed cell whose half-open part lies in the surface's cell at `z`, the first partial of the cell in force is that of the cell at `z`. `hasDerivAt_restrict₀`: that partial is the derivative of the restriction along axis 0. `enclosure_partial₀_of_agree`: every point where that restriction is stationary lies in a kept cell; `enclosure_critical_of_agree`: so does every critical point of the surface, a point where its derivative is zero. `tensorDraw_cubic_agreeAxis`: the bicubic draw over the clamped cubic basis agrees to order 2 along both axes. `bernCoeff_halves`, `enclosure_tensor_halves`: `enclosure_tensor` on two cells sharing an edge. |

**Changes from the posed form.**
- *`clampedCurve`* now carries, left of `lo`, the piece of the first nonempty span `[t_{m−1}, t_m)`. The supervisor's reading was right: left of `lo` it carried span 0's piece, which is zero for `m ≥ 2`, so member 0 jumped at `lo`. With its piece no longer changing across `lo` or `hi`, its breaks are now the interior knots `t_m, …, t_{n−1}` (`interiorKnots`), so a draw's break count is `K` and the cubic bound reads `K + 2`. Before, `lo` and `hi` counted and one interior knot gave 5. `clamped_premise` keeps its statement; its curve part is now `clampedCurve_spec`.
- *S82* is stated for any multiplicities, the same on both sides, with continuity as the only hypothesis on the curve. `Rolle450`, simple knots, is the instance. The end intervals, checked against Definition 4.46 as the Lean count states it: a left-end or right-end zero interval counts `m + Σ μ` with no parity rule. It is a zero interval of `D₊s` on the same breaks with count `(m − 1) + Σ μ`, so its count drops by one with the order, as an interior interval's does. `D₊s` can have further end intervals, where `s` is a nonzero constant; they only add to `Z(D₊s)`.
- *S85e*'s multiplicity hypothesis reads `∀ j, m ≤ j → j + (m − r) ≤ n → t_j < t_{j+(m−r)−1}`: no `m − r` equal interior knots. Theorem 4.16 and A4 are stated on nonempty spans. On an empty span the formal pieces of the recurrence need not satisfy them, and on a nonempty span a piece whose knots coincide is zero (`bsplinePoly_eq_zero_of_eq`). A quotient by zero reads as zero, Lean's `0⁻¹ = 0`. Theorem 5.9 enters as the agreement of the two pieces at a knot, the form `BasisSmooth` asks for.
- *S79d* is stated with both ends cut, where the flat curve has no bars and the counts are 2 against 0. The supervisor's closed-end form, 2 against 1, is the same failure with the flat curve's bar that never dies counted. Its barcode, a list with ties and no cut, is not computed here.
- *S87's edge step* assumes `AgreeAxis 0 1` and `AgreeAxis 1 0`, weaker than order 1 on both axes. The partial is read from the cell in force, and "critical point" is stated as stationarity of the restriction along axis 0, which `hasDerivAt_restrict₀` ties to that partial. The second partial is the same statement with the axes exchanged.

**Witnesses.** S91, asked after stage 8: `cubeMinus_steepest`, `x³ − x` at `0`, where `f′(0)·f‴(0) = −6 < 0` and `|f′|` has a local maximum, so with `cubePlus_flattest` both branches of `inflection_kind_at_break` are met. S82: `rolle450_ofPoly_X` (stage 4); the hypotheses of `zeroCount_le_derivCurve` hold for any continuous curve, the line among them. S85e: `clampedKnots_cubicKnots`, one interior knot, where the multiplicity premise is vacuous; `clampedKnots_cubicKnots₂`, the interior knots `⅓` and `⅔`, where it reads `t₄ < t₅`. S79d is its own witness. S87: `tensorDraw_cubic_agreeAxis` meets the edge step's hypotheses on a surface with breaks. `enclosure_tensor_halves`: `y₀ − 3/4` read through `bernCoeff` has coefficients `−3/4, −1/4` on `[0, ½]`, so that cell is discarded, and `−1/4, 1/4` on `[½, 1]`, which holds the zero `(3/4, 0)`.

**Gates:**
- `lean` while drafting; `lake build` by name with the linter set: no warnings in the closer modules. The root `Enthymemata` builds; its two `sorry` warnings are `Stability.lean`'s and `CumulativeField/Local.lean`'s, as before.
- `#print axioms` on all 103 declarations, as above.
- Clean-archive verify on `d3d29b3f` over `Spline/BreakInflection.lean`, `Spline/BSplineSmooth.lean`, `Spline/Rolle.lean`, `PeakCountGate.lean` and `BAMRS/EdgeStep.lean`: build exit 0, axioms exit 0, meta-CI exit 0, no `sorryAx`. An earlier verify on `bd2824ed`, before the last two commits, also passed.

**Done.** S75 to S93 are proved without `sorry`, each with its witness. S79's upper half at `g ≤ 2ε` was returned with a counterexample (S79d), and the form at `g > 2ε` is proved, with the lower half at every `g > 0`. Nothing posed is left open. The theory brief's statuses are updated for B1.6, B4.1, B8, C3, C4, C5 and A4.

**What still rests on a premise,** for the statements of this brief and the theory brief's layers they touch:
- *D1 on curves, the axiom route:* `StabilityOnDomain.lean`'s `diagram_stability_on` (and `Stability.lean`'s `diagram_stability`), axioms over the opaque `Tame`, `DgmOn` and `bottleneck`. Everything that reads them still rests on them: `peak_stability`, `stability_event_subset_on`, `confidence_pushforward_on` and `peak_stability_of_coeffs`. On lists, D1 is proved with no axiom (S77, `barMultiset_stable`), and S78 to S80 on curves go through admissible lists with no axiom.
- *Theorem 4.53 at general multiplicities:* the named premise `Theorem453 m μ` for a knot of multiplicity above 1. `derivCurve_zeroCount_le` still takes it. For simple knots it is proved (`theorem453_simple_of_rolle`); in general it needs Lemmas 4.51 and 4.52. S82 itself holds for any multiplicities.
- *Statements kept with their premise beside a premise-free form:* `theorem453_simple`, `theorem453_cubic`, `cubic_critical_ncard_le` and `drawCurveSmooth_critical_ncard_le` still take `Rolle450` or `Theorem453 3`. Their `_of_rolle` forms and `critical_ncard_le_cubic` take none.
- *Hypotheses that are not premises:* `BasisPremise` and `BasisSmooth` are met by the clamped basis (`clamped_premise`, `clamped_smooth`); S87's `hcell` asks that the subdivision fit the surface's cells; S79's `2ε < g` is necessary (S79d).
- *Outside this brief, for the full picture:* `BgpUnknownVarianceTheorem.lean` carries three axioms (`fixed_constant_contraction`, `gvdv07_theorem1`, `gvdv07_lemma1`). `Stability.lean` and `CumulativeField/Local.lean` each have one declaration using `sorry`.

**Follow-ups:**
- *S79d with closed ends:* the bars of `(−a, a, −a, a, −a)` with no cut, through the refinement `(1, 5, 2, 4, 0)` and death levels without cuts, giving 2 against 1.
- *Theorem 4.53 at general multiplicities:* S82 holds for any `μ`, but the induction of S83 passes to the derivative's space with simple knots. Knots of multiplicity `m` need Lemmas 4.51 and 4.52.
- *S87's second partial:* `partial₁_eq` by exchanging the axes, so that a cell is also discarded when the second partial's coefficients share a strict sign. Critical points are already enclosed through the first partial (`enclosure_critical_of_agree`).

#### Methods

**S85e, the first rung.** At `τ` the recurrence `B_{i,m+1} = w_{i,m}B_{i,m} + (1 − w_{i+1,m})B_{i+1,m}` is linear in the order-`m` pieces, with weights `w_{i,m}(τ)` common to the spans on both sides. So the jump `J_m(i)`, the piece on the span `k + μ` less the piece on the span `k` at `τ`, obeys `J_{m+1}(i) = w_{i,m}(τ)J_m(i) + (1 − w_{i+1,m}(τ))J_m(i+1)`. At order 1 the pieces are the span indicators, so `J_1(i) = [i = k + μ] − [i = k]`. For `m ≤ μ`, `w_{k,m}(τ) = 1` since `t_{k+m} = τ > t_k`, and `w_{p,m}(τ) = 0` at `p = k + μ + 1 − m` since `t_p = τ`. Hence `J_{m+1}(i) = [i = p − 1] − [i = k]`, and at `m = μ + 1` the two indicators coincide and cancel. From there the recurrence keeps the jump zero. On the clamped curve a break `b` lies between the span `k` in force just left of `b` and the span `K` at `b`. Either `k = K`, or `t_k < b = t_{k+1} = ⋯ = t_K` with `K − k ≤ m − 1`, since `m` equal interior knots are excluded. Left of `lo` the curve carries the first nonempty span's piece and right of `hi` the last span's. So the piece changes only at interior knots, and those are the breaks: if no interior knot lies in `(x, y]`, the span index at `y`, once past `m − 1`, is at most the one at `x`.

**S82.** Let `s` be continuous and not zero everywhere. Its zero sets are its isolated zeros, its zero intervals from a break `p` (left piece nonzero, piece zero) to the next break `q` with a nonzero piece or to the right end, and its left-end interval; Definition 4.47 sums their counts. *Local half.* At an isolated zero `t` with orders `l, r ≥ 1` and pieces `(X − t)^l Q_L`, `(X − t)^r Q_R`, the derivatives have orders `l − 1`, `r − 1` and cofactors `l·Q_L(t)`, `r·Q_R(t)`. So the sign test `(−1)^l Q_L Q_R < 0` is negated and scaled by `lr > 0`, the parity of `max(l, r)` flips, the parity rule fires alike, and the multiplicity drops by exactly one. A zero interval of `s` from `p` is one of `D₊s` between the same breaks. The derivative of a zero piece is zero, and the pieces at `p`'s left and at `q` are nonzero polynomials vanishing there by continuity, so their derivatives are nonzero. Its count `m + Σ + rule` becomes `(m − 1) + Σ + rule`, the rule unchanged for the same reason; the end intervals likewise, without the rule. *Gaps.* Call `b` a right end when `s(b) = 0` and the piece at `b` is not zero, so that `s ≠ 0` just right of `b`. Every zero set but an unbounded one has exactly one right end: `t` itself, `q`, or the left-end interval's first nonzero break. There is at most one unbounded zero interval, and with one present every right end has a zero after it; without one, every right end but the last does. So the right ends with a zero after them number at least the zero sets less one. For such a `b`, the next zero `a`, the infimum of the closed set of zeros right of `b`, has `s ≠ 0` on `(b, a)`. At a maximum `x*` of `|s|` on `[b, a]`, inside, the piece at `x*` has slope of sign opposite to `s(x*)` or zero and the left piece the reverse. If both derivative pieces are nonzero polynomials, `D₊s` has at `x*` a zero of order at least one or a strict sign change through `x*`, multiplicity at least one. If either is zero, the zero run of `D₊s` through `x*` starts at a break `p`, found by walking left over the breaks. `s` is constant on that run by the mean value theorem for right derivatives, and nonzero, so `p` lies in `(b, x*]`; the run counts at least `m − 1 ≥ 1`. These points of `D₊s` lie in disjoint gaps, apart from the zeros of `s`. So `Z(D₊s) ≥ Σ_sets (count − 1) + (#sets − 1) = Z(s) − 1`.

**S85e.** Write the weight as `C((t_{i+j} − t_i)⁻¹)·(X − t_i)`, exact also on a span of length zero since `0⁻¹ = 0`. Then its derivative is the constant `(t_{i+j} − t_i)⁻¹`. Theorem 4.16 goes by induction on `j`. Differentiating the recurrence and substituting the hypothesis at `j`, the identity at `j + 1` reduces to three coefficient identities in the pieces of order `j` at `i`, `i + 1` and `i + 2`. The first is a ring identity. The other two hold whenever the knot differences involved are nonzero; when one vanishes, the corresponding piece is zero on the nonempty span, since its B-spline has empty support. A4 follows by summing over a coefficient vector and shifting the index of the second sum. Agreement of the `r`-th derivatives goes by induction on `r`: the `(r + 1)`-th derivative of an order-`(j + 1)` piece is, by Theorem 4.16, a fixed combination of the `r`-th derivatives of order-`j` pieces with the same coefficients on both sides of the knot, and those agree when `j ≥ μ + 1 + r`.

**S79d.** The zigzag's values at `0, 1, 2, 3, 4` are refined, in S75b's sense, by the regular list `(1, 5, 2, 4, 0)`. So the bars of the zigzag list with both ends cut are those of the refinement with levels read from the zigzag: `(a, −a)` twice and `(−a, −a)`. The positive bars are the two of length `2a`. The flat curve's admissible list `0, 4` has both vertices cut and no bars. The curves are within `a ≤ ε` because each linear piece of the zigzag stays in `[−a, a]`.

**Death at or below birth.** The edge that kills a vertex comes after it in the filtration order. Among cells that are not cut, a level-compatible order puts a cell of higher level first. So the killing edge's level is at most the vertex's.

**S79's lower half.** On curves the count equals the list count on a common refinement only at a positive gate, the bars of length zero being dropped. The lower half of the list sandwich, `N(f; g + 2ε) ≤ N(h; g)`, has gates `g + 2ε` and `g`, both positive when `g` is. The relative form likewise: `θ·range F + 2ε(1 + θ) ≥ θ·range H + 2ε > 0`, since the ranges differ by at most `2ε`.

**S87's edge step.** Inside the closed cell the cell in force is the cell at `z`. On the right edge, agreement of order 1 along axis 0 makes the derivative in `x₀` of the polynomial in force equal to that of the polynomial just left, the cell at `z`. On the top edge the cell above and the cell at `z` agree in value at every point of the edge near `y`, by continuity along axis 1. So their polynomials in `x₀` at the height of the edge are one polynomial, and so are their derivatives. At the corner, agreement along axis 0 carries the partial to the top edge just left, where the previous case applies. That partial is the derivative of the restriction along axis 0, a curve of the carrier of order 1, so a stationary point has partial zero and `enclosure_partial₀` applies.

### 2026-11-25 — Stage 10: S94 proved, both discard tests on a surface

**Landed:** `6aa137eb` (S94), and the commit that adds this entry.

**Per statement.** `BAMRS/BothPartials.lean` holds 16 theorems, all printing `propext`, `Classical.choice` and `Quot.sound` (the list is `artifacts/barcode-stability/axioms-stage10.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| S94a | proved | `partial₁_eq`: under `AgreeAxis 1 1` and `AgreeAxis 0 0`, at every point of a closed cell whose half-open part lies in the surface's cell at `z`, the second partial of the cell in force is that of the cell at `z`. `cellPoly₁_right` is the right edge; `hasDerivAt_restrict₁` makes the partial the derivative of the restriction along axis 1. |
| S94b | proved | `cell_test`: on any closed cell where a finite sum of products `a·P(x)·Q(y)` vanishes, the cell's Bernstein coefficients do not share a strict sign. `test₀_of_stationary`, `test₁_of_stationary`: every closed cell containing a point where the restriction along axis 0 (resp. 1) is stationary passes the first (resp. second) test, the coefficients being `coeff₀` and `coeff₁`. |
| S94c | proved | `both_tests_of_critical`: under `AgreeAxis 0 1` and `AgreeAxis 1 1`, with the terms in force of degree at most `n + 1` in `x₀` and `m + 1` in `x₁`, every critical point in the box (`HasFDerivAt S.eval 0 y`) lies in a cell of the subdivision, and every cell that contains it passes both tests. |
| S94d | proved | `tensorDraw_cubic_both`: the bicubic draw of `tensorDraw_cubic_agreeAxis` agrees to order 1 along both axes, and its terms have degree at most 3 on each axis, so (c) applies with `n = m = 2`. |
| S94e | proved | `quarters_tests`: for `(x − 3/4)² + (y − 1/4)²` on the four quarter cells of `[0, 1]²`, read through `bernCoeff`, the first test passes exactly the two right cells and the second exactly the two bottom cells. Only `[½, 1] × [0, ½]` passes both, and it holds the critical point `(3/4, 1/4)`. `[½, 1] × [½, 1]` passes the first test and is discarded by the second. |

**Changes from the posed form.**
- *(b)* is stated per cell: it takes the cell's bounds and its inner point `z`, and needs only that cell's half-open part to lie in one cell of the surface. So it holds for every cell containing the point, which (c) uses to combine the two tests.
- The degree hypotheses read over the terms in force (`∀ x, ∀ α ∈ (S.cell x).1, …`) rather than over the whole factor family. A tensor draw's factors are all the monomials, of unbounded degree, while its cells use those of degree at most `p` and `q`. S87's `enclosure_partial₀` keeps its global form.
- *(e)* is stated through `bernCoeff`, as `enclosure_tensor_halves` is: the two partials `2(x − 3/4)` and `2(y − 1/4)` are each a single tensor term, so the coefficient arrays are `2·bernCoeff (X − 3/4)·bernCoeff 1` and `2·bernCoeff 1·bernCoeff (X − 1/4)` on each quarter.
- `agreeAxis_mono` is new: agreement of order `r` gives every lower order.

**Witnesses.** (d) is the instance of (c). (e) is its own, and it is non-vacuous on the second test, which discards a cell the first keeps.

**Gates:**
- `lean` while drafting; `lake build` by name with the linter set: no warnings. The root `Enthymemata` builds; its two `sorry` warnings are `Stability.lean`'s and `CumulativeField/Local.lean`'s, as before.
- `#print axioms` on all 16 declarations, as above.
- Clean-archive verify on `6aa137eb`: build exit 0, axioms exit 0, meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none from this statement. The premise list of stage 9 stands unchanged.

#### Methods

**S94a.** The second partial mirrors the first with the axes exchanged. Inside the closed cell the cell in force is the cell at `z`. On the top edge, agreement of order 1 along axis 1 makes the derivative in `x₁` of the polynomial in force equal to that of the polynomial just below. On the right edge, the cell to the right and the cell at `z` agree in value at every point of the edge near `y`, by continuity along axis 0. So their polynomials in `x₁` at `x₀ = d₀` coincide on an interval, are one polynomial, and have one derivative. The corner combines the two. The restriction along axis 1 is a curve of the carrier agreeing to order 1, so its derivative at `y₁` is the partial read from the cell in force.

**S94b.** On a closed cell, a finite sum of products `a·P(x)·Q(y)` of degrees at most `n` and `m` is, in the cell's coordinates, the tensor Bernstein form of `Σ a·bernCoeff P·bernCoeff Q` (S87). If those coefficients share a strict sign the form has that sign throughout the cell (`no_zero_on_cell₂`), so a zero in the cell forbids it. On a cell whose half-open part lies in the cell at `z`, the edge steps make the surface's partial, read from the cell in force, equal at every point of the closed cell to the cell at `z`'s partial, which is such a sum. At a stationary point of the restriction that partial is zero, by uniqueness of the derivative. No choice of cell enters, so the conclusion holds at every cell that contains the point.

**S94c.** At a point where the surface's derivative is zero, the restriction along each axis, the surface composed with `t ↦ y` updated at that axis, has derivative zero by the chain rule. The subdivision covers the box, so the point lies in some cell, and by (b) every cell containing it passes both tests. Agreement of order 1 along both axes gives the order 0 agreements that the edge steps ask, by `agreeAxis_mono`.

**S94d.** The bicubic draw agrees to order 2 along both axes (stage 9) and so to order 1. Its cell terms are the exponent pairs `(a, b)` with `a, b ≤ 3`, whose factors `x^a`, `y^b` have degree at most 3.

**S94e.** The Bernstein coefficients of degree 1 of `x − r` on `[c, d]` are its end values `c − r` and `d − r`, and those of degree 0 of `1` are `1`. For `2(x − 3/4)` they are `−3/2, −1/2` on `[0, ½]`, both negative, and `−1/2, 1/2` on `[½, 1]`. For `2(y − 1/4)` they are `−1/2, 1/2` on `[0, ½]` and `1/2, 3/2` on `[½, 1]`, both positive. So the first test discards the left cells and the second the top ones.

### 2026-11-25 — Stage 11: S95 to S97 proved; S95a with no premise

**Landed:** `f95fa78b` (S96, S97), `66359bde` (S95), and the commit that adds this entry.

**Per statement.** `ReversibleJump/Irreducible.lean` and `Spline/KnotInsertion.lean` hold 44 declarations, all printing `propext`, `Classical.choice` and `Quot.sound`, or a subset of them (the list is `artifacts/barcode-stability/axioms-stage11.lean`). No `sorry`, no axiom. `MovePairs.lean` is unchanged.

| | Module | Status | What it states |
|---|---|---|---|
| S95a | `Spline/KnotInsertion.lean` | proved | `knot_insertion`: with `z` inserted strictly between `t_ℓ` and `t_{ℓ+1}` (`insertKnot`), at every order `m ≥ 1`, `N_j = α_j·N̂_j + (1 − α_{j+1})·N̂_{j+1}` on S85's `bspline`, with `α` as posed (`boehm`). By induction on the order from the recurrence; `knot_insertion_one` is the base, `boehm_A` and `boehm_C` the step. |
| S95b | same | proved | `boehm_mem_Icc`: `α_j ∈ [0, 1]`. `boehm_anti`: `α_{j+1} ≤ α_j`. `boehm_sum_ge`: `α_j + (1 − α_{j+1}) ≥ 1`. |
| S95c | same | proved | `colMass_ge_min`: if `N_j = a·N̂_j + b·N̂_{j+1}` at every data point with `a, b ≥ 0`, `a + b ≥ 1`, `N̂ ≥ 0` and weights `wᵢ ≥ 0`, then `M_j ≥ min(M̂_j, M̂_{j+1})`. |
| S95d | same | proved | `clamped_insertion`: the identity for the clamped basis at every point, `hi` included. `gate_insert`: the gate (`Gate`, every member's column mass at least `c`) passes without `z` if it passes with it. `gate_removeAt`: removing any interior knot of a clamped configuration with distinct interior knots keeps it clamped and keeps the gate. `gate_knotFree`: if any configuration passes, the knot-free one does. `gate_witness`: the two witnesses. |
| S96 | `ReversibleJump/Irreducible.lean` | proved | `steps_to_empty`: every member of a family closed under subsets reaches `∅` by `|ξ|` removals inside it. `steps_from_empty`: every member is reached from `∅` by `|η|` additions. `steps_joined`: any two members are joined by `|ξ|` removals then `|η|` additions. |
| S97a | same | proved | `offKernel_pos_iff`: with `π`, `w`, `q` nonnegative, `P(s, t) > 0` off the diagonal exactly when some move has positive forward mass `π(s)·w_j(s)·q_j(s, t)` and positive reverse mass. |
| S97b | same | proved | `ReachHyp.irreducible`: under `ReachHyp`, for all members `s, t`, `Pⁿ(s, t) > 0` at `n = |s| + |t|`. |
| S97c | same | proved | `ReachHyp.aperiodic`: with also `P(∅, ∅) > 0`, `Pⁿ(s, t) > 0` for every `n ≥ |s| + |t|`. |

**Changes from the posed form.**
- *S95a* is proved, not carried as a premise. The insertion is strict, `t_ℓ < z < t_{ℓ+1}`, which removal of a distinct interior knot always gives. With it, the weights have explicit values by region of `j`, and the denominators that occur are positive.
- *S95d* holds at every point, so the data points need not lie in the window. At `hi` the clamped value is the last span's polynomial, and the identity there follows from the identity on the last span, an interval. Distinct interior knots enter as `DistinctInterior`. "Every configuration obtained by removing interior knots" is `gate_removeAt` iterated; the knot-free configuration is `knotFree`, the only clamped sequence with no interior knot (`eq_knotFree`).
- *S96* is stated on a `Set (Finset C)` closed under subsets, with paths of exact length (`Steps`).
- *S97*'s states are the subsets of a finite type `C`. The birth and death moves are two named moves `b`, `d` with `rev d = b` and `rev b = d`; other moves may exist. The hypotheses are gathered in `ReachHyp`. They add `Σ_j w_j(s) ≤ 1` and `Σ_t q_j(s, t) ≤ 1`, which make the kernel nonnegative (`moveKernel_nonneg`), and positivity of the powers rests on that. `Pⁿ` is the `n`-th power of the kernel as a matrix (`kernelMatrix`). S97a is stated for any state and move types.

**Witnesses.** S95: `gate_witness`. On the order-2 knots `0, 0, 1, 2, 2` (`linearWithKnot`, the knot-free `0, 0, 2, 2` with `1` inserted), at the one data point `½` with weight 1, the last member has mass `0`, while on the knot-free knots both masses are at least `1/4`. So removing the knot strictly raises the smallest mass, and at the level `1/8` the gate refuses the configuration and admits its sub-configuration. S97: `twoPoint_irreducible`. Two candidates with the full subset refused, deaths and births selected with probability `½` and proposing each neighbour with probability `½`: `twoHyp` meets `ReachHyp`, and the three admitted states communicate.

**Gates:**
- `lean` while drafting; `lake build` by name with the linter set: no warnings in the two modules. The root `Enthymemata` builds; its two `sorry` warnings are `Stability.lean`'s and `CumulativeField/Local.lean`'s, as before.
- `#print axioms` on all 44 declarations, as above.
- Clean-archive verify on `66359bde` over both modules: build exit 0, axioms exit 0, meta-CI exit 0, no `sorryAx`.

**What Part 7 assumes of the engine,** restated and not proved here:
- *The count prior's support is an initial segment* `{0, …, K}`, so that deaths are selected all the way down (`DmgkSchedule`: `d_k > 0` needs `p(k − 1) > 0`). This is `ReachHyp.death` at the engine.
- *The birth density is positive at every location.* It is when the exploratory share `ε` is positive, since both bases are positive on the window. At `ε = 0` it depends on the support of the knot kernel, and a kernel of bounded support is not covered. This is `ReachHyp.birth` at the engine.
- *Only the support gate.* The numerical admission of the factor (`DesignAdmission`) and a model's own refusals also set the target to zero. Whether those sets are closed under deletion is not posed; `ReachHyp.down` asks it of the whole zero set of the target.
- *The continuous form is not posed.* On knots in ℝ, φ-irreducibility is S95d with the positive densities integrated, and Roberts and Rosenthal's Theorem 4 then applies as a cited premise.

**Sources for S97.**
- Aldous and Fill, § 11.2.1 (held in `codices/Aldous2002`, chapter 11): for Metropolis–Hastings, `π_x·p_xy = min(π_x·k_xy, π_y·k_yx)`, and the chain is irreducible when the graph with edges `min(k_xy, k_yx) > 0` is connected. S97a and S97b are that criterion on the support, for a family closed under subsets.
- Aldous and Fill, § 2.1 (chapter 2): the ergodic theorem (Theorem 2.1) needs irreducibility only, while the convergence theorem (Theorem 2.2) also needs aperiodicity. So S97b serves the readout's averages and S97c the law of one draw.
- Levin and Peres, Theorem 4.9 through Proposition 1.7 (held in `codices/Levin2019`, chapter 4): one positive power of the kernel on the whole support, S97c's conclusion, is the hypothesis of the convergence theorem for finite chains.

**Follow-ups:**
- *S95a at a repeated knot:* the identity with `z` equal to an existing knot needs the weights' degenerate cases; the gate's use, removal of a distinct interior knot, does not.

#### Methods

**S95a.** Write `ω_k = bweight t k m`, `ω̂_k` the same on `t̂`, `α` the weights at order `m` and `β` those at order `m + 1`. Substituting the identity at order `m` into the recurrence for `N^{m+1}_j` gives a combination of `N̂_j`, `N̂_{j+1}` and `N̂_{j+2}`. So does expanding the right side, `β_j N̂^{m+1}_j + (1 − β_{j+1}) N̂^{m+1}_{j+1}`, by the recurrence on `t̂`. The coefficients of `N̂_j` agree by `ω_k α_k = β_k ω̂_k` (A), and those of `N̂_{j+2}` by `(1 − ω_k)(1 − α_{k+1}) = (1 − β_k)(1 − ω̂_{k+1})` (C) at `k = j + 1`. The coefficient of `N̂_{j+1}` is `1 − (1 − ω_j)(1 − α_{j+1}) − ω_{j+1}α_{j+1}` on one side and the same with hats and `β` on the other, so it follows from (C) at `j` and (A) at `j + 1`. A and C hold for every `x`, by region of `k`:
- Where every knot involved lies at or below `t_ℓ`, the weights are 1 and `t̂ = t` on those indices.
- Where `k > ℓ`, the weights are 0 and `t̂` is `t` shifted by one.
- Where `k ≤ ℓ < k + m`, the weights are the quotients `(z − t_k)/(t_{k+m−1} − t_k)` and `(z − t_k)/(t_{k+m} − t_k)`, or 1 at `k + m = ℓ + 1`, and `ω̂` has denominator `t_{k+m−1} − t_k` or `z − t_k`. Both sides are then one rational function: `(x − t_k)(z − t_k)` over the product of the two denominators for A, and the like for C.

Strict insertion keeps every denominator that occurs positive. At order 1 the indicator of `[t_ℓ, t_{ℓ+1})` splits at `z` into the two indicators of `t̂`, and the others shift.

**S95b.** `α_j` is 1 when `z ≥ t_{j+m−1}`, 0 when `z ≤ t_j`, and otherwise the quotient, which lies in `(0, 1)`. Comparing `j` and `j + 1` in the region where both are quotients, `(z − a′)/(b′ − a′) ≤ (z − a)/(b − a)` for `a ≤ a′ < z < b ≤ b′`. After cross-multiplying, the difference is `(b′ − b)(z − a) + (a′ − a)(b − z) ≥ 0`.

**S95c.** `M_j = a·M̂_j + b·M̂_{j+1} ≥ (a + b)·min ≥ min`, the masses being nonnegative.

**S95d.** Away from `hi` the clamped basis is the B-splines and S95a applies. At `hi` the clamped value is the last span's polynomial, read at `hi`. On the last span of `t̂`, an interval inside the last span of `t`, the polynomials agree with the B-splines. So the identity of S95a makes the polynomials one, and their values at `hi` agree. A member's mass is then at least the smaller of the two masses it draws on, both at least `c`. Removing the interior knot at index `p` is inserting it back after index `p − 1`. Distinct interior knots and the clamped ends make that insertion strict. Removing the last interior knot repeatedly reaches the knot-free sequence.

**S96.** Induction on the size: a nonempty member loses one element and stays in the family, being a subset, and the additions are the removals reversed. Paths of a relation compose, adding their lengths.

**S97.** A term `w_j q_j · min(1, R/F)` is positive exactly when `w_j q_j > 0` and `R/F > 0`; with `R, F ≥ 0` that is when `F > 0` and `R > 0`. The off-diagonal kernel is a sum of such terms, so it is positive exactly when one is. A death from `s` to `s ∖ {x}` has positive forward mass, and its reverse, the birth of `x` from `s ∖ {x}` back to `s`, has positive mass because `s ∖ {x}` lies in the family. The same holds for a birth. The kernel's entries are nonnegative, so `(P^{a+b})(s, u) ≥ (P^a)(s, t)(P^b)(t, u)`. The deaths down to `∅` and the births up from it then give `P^{|s|+|t|}(s, t) > 0`, and inserting `k` stays at `∅` gives every larger power.
