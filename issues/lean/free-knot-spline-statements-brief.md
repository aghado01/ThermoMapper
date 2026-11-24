# Free-knot spline statements: the BARS and BAMRS readouts, their carrier and their sampler

Date: 2026-11-24. Status: **posed at the user's request on 2026-11-24** ("codify the BARS readout lean items as well as the other related ABMRS lean readout items, and any other dangling lean objectives so we can work through them"). Drafted by the main session from the sources below. **Commissioned as a chip by the user on 2026-11-24** ("lets chip an opus session to do the slice work and supervise here"); the main session supervises. Nothing here is compiled.

## Why

The Lean objectives of the two free-knot spline engines sat in four notes written at different times: the BARS theory brief, the readout obligations ledger, and the Lean and readout slices of the BAMRS brief. The notes overlap, two of them do not cite each other, and none is a queue. This brief numbers every objective once, in a working order, and says for each where its text lives and what it needs. Objectives that cannot be posed yet are listed with what unblocks them.

## Sources

- **The BARS theory brief:** [bars-theory-brief.md](../../lean/Protolemmata/BARS/bars-theory-brief.md) holds the text of every statement cited below by its ID (A1 to A8, B0 to B9, C1 to C6, D1 to D5, E1 to E8). Work from that text. This brief restates none of it.
- **The obligations ledger:** [spc-bars-readout-obligations.md](../../lean/Protolemmata/BARS/spc-bars-readout-obligations.md), O1 to O3 and the six-step discharge sequence.
- **The revised draft:** [BARS.v2.lean.md](../../lean/Protolemmata/BARS/BARS.v2.lean.md), the source of S46. The first statements are in [Enthymemata/BARS.lean](../../lean/Enthymemata/BARS.lean).
- **The revisions note:** [Fable5-BARS-revisions.md](../../lean/Protolemmata/BARS/Fable5-BARS-revisions.md), for the two count statements of S51 and the merge tree.
- **The BAMRS slices:** [lean-brief.md](../regression/abmrs-bamrs/briefs-slices/lean-brief.md), [readouts.md](../regression/abmrs-bamrs/briefs-slices/readouts.md) and [bamrs-brief.md](../regression/abmrs-bamrs/briefs-slices/bamrs-brief.md). The surface and sampler statements had no note of their own, so their text is written out here.
- **The source's sampler:** `issues/regression/abmrs-bamrs/ABMRS_Revision_V2_Supplementary_Materials/ABMRS/src/mebars.cpp`, lines 132 and 188, for S63.
- **What the statements build on:** `Enthymemata/BassStructureChain.lean` (SC-1), `Enthymemata/BassIntegrals.lean` (`integral_cube_prod`, `tensorExpansion`), `Lemmas/Spline/` (S7 to S9, S16), `Lemmas/BamrsKroneckerGram.lean` (S5).
- **The harness's rules:** [lean/README.md](../../lean/README.md).

## What the check found

Read against the tree on 2026-11-24.

1. **The Kronecker identity is proved.** The Lean slice lists it as waiting for its slice. It is S5, promoted on 2026-11-16 to `Lemmas/BamrsKroneckerGram.lean`: the Gram, the projection and the fitted energy ‖P_A·Y·P_B‖²_F. Nothing is owed.
2. **The Lean slice and the BARS theory brief overlap, and neither cites the other.** They were written a day apart. The fold, the derivative ladder, the readout rule, the schedule identity, the mixture of move pairs, the argmax witness and the B-spline sup-norm bound are in both. [The last table](#where-each-line-of-the-lean-slice-went) maps every line of the slice to a number here.
3. **Nothing in this family has moved in Lean since those notes.** `Enthymemata/BARS.lean` holds six open proofs, `Enthymemata/Stability.lean` holds one open proof and three axioms, and the revised draft is not landed.
4. **A8 is further along than the theory brief records.** S7 proved the necessity half of the Schoenberg–Whitney condition, the greedy check, and sufficiency with Theorem 4.61 as a premise. The premise is met at order 1 by S7 and at order 2 by S16 (`Lemmas/Spline/DesignRank.lean`, `HatDesignRank.lean`).
5. **E8 as written does not cover the chain.** It mixes reversible kernels with constant weights. The chain selects a move with a probability that depends on the state, and such a mixture need not be reversible: the selection probability has to enter the ratio. S62 poses that form, which is the one the Lean slice states.
6. **Two notes disagree on prominence.** The readouts slice says prominence is persistence under the elder rule, up to the boundary convention. The theory brief's first finding is that the coded prominence differs from persistence for a peak with no higher ground on one side, and jumps at the boundary. B3's decision settles it, and every row below that waits on the merge tree waits on that decision too.
7. **The cited Mathlib names exist** in the local checkout, by name; their signatures were not read. `Polynomial.finite_setOf_isRoot` replaces the draft's `setOf_isRoot_finite`, which is gone. Also present: `discrim`, `quadratic_eq_zero_iff`, `monotoneOn_of_deriv_nonneg`, `strictMonoOn_of_deriv_pos`, `exists_deriv_eq_zero`, `bernstein_nonneg`, `bernstein.probability`, `integral_fintype_prod_eq_prod`, `integral_condVar_add_variance_condExp`, `iterate_derivative_eq_zero`, `natDegree_derivative_lt`.
8. **The source's k = 0 pair reads as the slices say.** `mebars.cpp:132` forces a birth at k = 0, and `:188` accepts it with `birth * like_ratio`, while a death from k = 1 is accepted with `like_ratio` alone.
9. **No merge-tree module exists** in the active stages. `Lemmas/RelativeHomology.lean`, `IntervalDecomposition.lean` and `RelativePersistence.lean` hold verified barcodes for filtered boundary matrices (`exists_intervalDecomposition`, `barcode_unique`). I read the headers of the last two only. Whether a curve's superlevel filtration is better built on them or as a merge tree of its own is open, and no brief owns it.

## The statements

Numbering continues the series at S46. Each is the main session's posing. Sharpen hypotheses as Lean requires and say what changed. A statement found false as posed is a result: record the counterexample and the corrected form.

Surfaces are written f(T, θ), as the BAMRS slices write them, with u the coordinate of T along one cell's span. The theory brief's θ is the relative prominence. Here that quantity is called the gate, in words.

### Part 1. One polynomial

These need no carrier.

**S46. The revised per-polynomial statements** (ledger step 1: MP-1, MP-2, MP-2′, SP-1 to SP-3).
- Land the draft as the active module. Its statements are the ones to prove:
  - *a.* `local_max_is_critical` with no interval, and `finite_local_max`.
  - *b.* `level_set_finite`; `unique_crossing_in_monotone_bracket` and its antitone dual.
  - *c.* `superlevel_of_peak_bracket` and `peak_width_eq_bracket_roots`.
  - *d.* `count_of_mean_undercounts` on `mp2F` and `mp2G`, and `count_of_mean_overcounts`.
  - *e.* `levelWidth_not_affine` and `fwhm_of_mean_ne_mean_of_fwhm`.
- *What keeps the draft from compiling.* Two calls to the renamed root-finiteness lemma; the measure rewrites in `peak_width_eq_bracket_roots` and `levelWidth_not_affine`; and four proofs left open with their routes written: the two of *d*, `superlevel_of_peak_bracket` and `fwhm_of_mean_ne_mean_of_fwhm`.
- *The first statements* in `Enthymemata/BARS.lean` keep their names and take the repaired hypotheses. Whether a copy of the old file goes to `Archeion/` is the user's call at landing.
- *Why it matters.* Every later statement is written against these, so nothing else starts first.

**S47. The closed-span argmax and its witness** (O1; C3's argmax).
- *a.* `argmax_in_closed_form_set` as the ledger states it, with no non-constant hypothesis.
- *b.* The candidate set, the two ends with the roots of the derivative, is finite when the derivative is not zero.
- *c.* For f = −a(x − s)² and g = −b(x − t)² with a, b > 0, the mean's only maximiser is (as + bt)/(a + b). It equals (s + t)/2 exactly when a = b or s = t. This replaces `argmax_expectation_noncommute`, which states no inequality.
- *Why it matters.* It is the certificate that a span's maximum is found with no grid search, and the argmax member of the witness family behind "reduce each draw, then pool".

**S48. The cubic normal form and the fold** (B5.1 to B5.3, B4.2).
For a cubic f with f′(u) = Au² + Bu + C, A ≠ 0, Δ = B² − 4AC and u* = −B/(2A):
- *a.* f(u) = f(u*) + m·(u − u*) + (A/3)·(u − u*)³, with m = f′(u*) = −Δ/(4A).
- *b.* If Δ > 0, f′ has exactly the two roots u* ± √Δ/(2|A|), and the values of f at them differ by Δ^(3/2)/(6A²).
- *c.* If Δ < 0, f′ has no root, and the least |f′| is |Δ|/(4|A|), taken at u*.
- *d.* f′(u*)·(A/3) = −Δ/12, so the sign of Δ says whether the inflection is a flattest or a steepest point.
- Mathlib's `discrim` and `quadratic_eq_zero_iff` carry the root set.
- Stated on the whole line, for one polynomial. Which roots fall inside a span is S53's.
- *Why it matters.* One scalar per span orders a strong peak-and-valley pair, a marginal pair, a shoulder and a plain monotone stretch. It also gives "gate and fold are two readouts" its two coordinates: Δ > 0 says the pair exists, and Δ^(3/2)/(6A²) against the gate says its peak is significant.

**S49. Reading the derivative** (new; D4).
- *a.* For a polynomial f and a < b, f is nondecreasing on [a, b] exactly when f′ ≥ 0 on [a, b]. `monotoneOn_of_deriv_nonneg` gives one direction. The slice states that direction alone. The converse is added in posing: the share of draws that pass the sign test is the posterior probability of monotonicity only if the test is exact.
- *b.* (T − ½)³ is strictly increasing on [0, 1] with a stationary point inside. So having no interior critical point is sufficient for monotonicity and not necessary.
- *c.* A band on f gives no band on f′: sin(nx)/n lies within 1/n of zero, and its derivative has sup 1.
- *Why it matters.* *a* and *b* fix the monotonicity readout's test. *c* is why a feature of f′ takes its band from the posterior of f′ (C6) and not from the band on f.

**S50. The convex-hull bound** (new; A6 is an instance).
- *a.* Nonnegative weights that sum to one keep Σ wᵢcᵢ between the least and the greatest cᵢ, and |Σ wᵢcᵢ| ≤ max |cᵢ|.
- *b.* On [0, 1] the Bernstein polynomials of one degree are such weights (`bernstein_nonneg`, `bernstein.probability`), and so are the products of two such families on the square. So a polynomial in Bernstein form lies between its least and its greatest coefficient on the cell.
- *c.* Exclusion. If the Bernstein coefficients of g on a cell are all positive, or all negative, g has no zero there. If the greatest coefficient of f on a cell is below a value f takes elsewhere, the cell holds no global maximiser.
- *Why it matters.* *c* is the certificate behind S58's enclosure. *a* in its absolute-value form turns a coefficient band into the sup-norm band `Stability.lean` consumes; its B-spline instance waits for the bridge.

**S51. Counts under averaging and perturbation** (B9).
- *a.* Two strictly monotone curves whose mean has at least N interior local maxima. The revisions note gives f′ = 1 + (1 − δ)·sin(Kx) and g′ = −1 + (1 − δ)·sin(Kx) with 0 < δ < 1.
- *b.* `peakCount_unstable`: for f continuously differentiable on [a, b], ε > 0 and N, some g within ε of f on [a, b] has N distinct interior local maxima. Posed with distinct points and not with `peakCount`, whose `ncard` reads 0 on an infinite set.
- *c.* `count_of_mean_unconstrained (m n k)` in full. Its gluing is the carrier's, so it follows S52.
- *Why it matters.* The raw count has no stability theorem and no relation to the counts of the draws. That is the formal ground for carrying a prominence gate.

### Part 2. The curve carrier

**S52. Piecewise-polynomial curves** (Layer 0; A1 to A3).
- *a.* The carrier: a finite ascending break set and one polynomial per span, of degree at most p, with agreement of order r at each interior break. Order 0 is continuity, which is all the readouts assume.
- *b.* A1, A2, A2′ and A3.
- *c.* The carrier is closed under affine combinations of two curves, on their merged breaks. That covers the difference of two draws and a pooled mean.
- *Why it matters.* It is what Tier 1's reader takes (breakpoints, an evaluator, a degree), and every later statement about a curve is stated on it. The B-spline coefficient form is a bridge onto it, taken last.

**S53. Enumeration on the carrier, and the derivative ladder** (O2.1 to O2.5; B0, B1.6, B1.7).
- *a.* O2.1 to O2.4 on a continuous curve. Every break is a candidate, which keeps the statements true below C¹.
- *b.* O2.5: the ordered enumeration agrees with `CriticalPoints`, under a numerical contract stated beside it. The theory brief's seventh finding applies: the contract has to be scale-relative.
- *c.* B1.6.
- *d.* B1.7: the same results at `derivative`, through S52b. Steepest slopes are the peaks and valleys of f′. Plateaus are SP-1 and SP-2 applied to f′ at ±ε. An inflection is a sign change of f″, and a span with f″ ≡ 0 is the degenerate case, as the flat span is for peaks.
- *e.* B0 for a cubic: an extremum of f″ is a break or an end.
- *Why it matters.* With S47 this is what Tier 1's exactness reduces to (S55).

**S54. Features on the carrier** (B2.5, B2.6; B4.1, B4.3, B4.4 with A7; B7; B8; ledger step 5's first half).
- *a.* B2.5 and B2.6, with the peak height h and the col level c given as numbers, c < h.
- *b.* B4.1, B4.3, and B4.4 with A7.
- *c.* B7.1 to B7.3.
- *d.* B8's equivariance lemma and its corollaries.
- *e.* S46's count and width witnesses restated as curves of the carrier.

### Part 3. Surfaces

The text of these is new here. A surface is one polynomial in (T, θ) per cell of a box partition, continuous across cell faces.

**S55. Restriction** (Tier 1).
- *a.* Σⱼ Σₗ βⱼₗ Bⱼ(x) Cₗ(θ) = Σⱼ (Σₗ βⱼₗ Cₗ(θ)) Bⱼ(x), for any two finite families of functions. It is an exchange of sums and needs no spline theory.
- *b.* The restriction of a surface to a line θ = θ₀ is a curve of S52 on axis 1's breaks, of that axis's degree.
- *c.* The restriction to an oblique line is a curve of S52 on the merged breaks, of degree at most p₁ + p₂: 6 for a bicubic.
- *d.* The contrast f(g⁺, θ) − f(g⁻, θ) across an interval of T is a curve in θ on axis 2's breaks.
- *e.* The argmax along T is not continuous in θ. On T ∈ [−2, 2], T³ − 3T + θT has its interior maximum and its right end tied at θ = 0, and the maximiser jumps from near −1 to 2 as θ passes through 0.
- *Why it matters.* *a* and *b* reduce Tier 1's exactness to S47 and S53. *e* is why the pooled readout is the peak set along T at each θ, with the argmax ridge as one view of it.

**S56. Degree-1 surfaces** (Tier 2).
- *a.* A function on a box that is affine in each coordinate attains its maximum at a vertex, and its minimum too. By induction on the coordinates.
- *b.* On a continuous surface that is affine in each coordinate on every cell, every strict local extremum is a lattice vertex, the boundary lattice included.
- *c.* A weak maximum can fill a line: 1 − |T − ½|, constant in θ.
- *d.* For d ≠ 0 the one critical point of a + bx + cy + dxy is (x₀, y₀) = (−c/d, −b/d), and f(x₀ + s, y₀ + t) − f(x₀, y₀) = d·s·t. So it is a saddle.
- *Why it matters.* At degree 1 peak inference is knot inference, and `argmax_in_closed_form_set` holds as stated with the lattice as its candidate set. *c* is why the predicate is strict, as O3 already asks for curves.

**S57. The ridge on a bicubic cell, and its folds** (Tier 1's ridge births and ends).
On one cell write ∂_T f = A(θ)u² + B(θ)u + C(θ), with A, B and C polynomials of degree at most 3, and Δ = B² − 4AC.
- *a.* Δ has degree at most 6.
- *b.* Where A ≠ 0 and Δ > 0, the stationary points along T are (−B ± √Δ)/(2A), and ∂_u∂_T f there is ±√Δ. So the ridge is the branch (−B − √Δ)/(2A) whatever the sign of A, and the other branch is the valley. Where Δ < 0 there is neither. This is S48 at each θ.
- *c.* On an interval of θ where A ≠ 0 and Δ > 0, each branch is differentiable, with slope −∂_θ∂_T f / ∂²_T f.
- *d.* The fold identity. Where A ≠ 0 and Δ = 0, Δ′ = −4A·∂_θ∂_T f at the double root u* = −B/(2A).
- *e.* So at a simple root of Δ with A ≠ 0, the pair exists on exactly the side where Δ > 0: a transversal fold.
- *f.* A root need not be a fold. (u − ½)² − (θ − ½)² has Δ = 4(θ − ½)², and two stationary points on both sides of θ = ½.
- *g.* The number of stationary points with u strictly inside the span is locally constant in θ away from the roots of A, of Δ, and of ∂_T f at the span's two ends. Unless one of those four polynomials is zero, that set is finite. So a ridge's ends on a cell are its folds and its exits.
- *Why it matters.* Ridge births and ends are found among the roots of polynomials in one variable, of degree at most 6, which the root finder behind `SplineExtrema`'s general-degree path covers. That makes them a Tier 1 readout.

**S58. The stratified candidate set** (Tier 3; O2 in two variables).
- *a.* A local maximum of a surface is a lattice vertex, or a point inside a cell edge where the derivative along the edge vanishes, or a point inside a cell where both partial derivatives vanish.
- *b.* The candidate set is finite when no edge restriction is flat and each cell holds finitely many interior critical points. −(u − v)² shows the second hypothesis can fail: a line of critical points, which is the surface's counterpart of a flat span and takes its own statement.
- *c.* The enclosure is one-sided. A subdivision that discards only cells certified by S50c returns cells whose union holds every interior critical point. That a returned cell holds exactly one is a separate claim and is not posed.
- *Why it matters.* For cubic surfaces `argmax_in_closed_form_set` weakens from a closed-form set to an enclosure at a stated tolerance. It holds exactly at degree 1 (S56).

### Part 4. Pooling, the model and the sampler

These serve every reversible-jump engine and sit beside SC-1. None needs the carrier.

**S59. The readout rule** (C1, C1′, C2, C6).
- *a.* C1 with C6: a readout affine in the coefficients commutes with the posterior mean, and its conditional mean given the knots is exact. The fit, its derivatives, an integral over an axis and a contrast are such readouts.
- *b.* C1′.
- *c.* C2, as an instance of `integral_condVar_add_variance_condExp`. The spread of every affine readout has the same two terms.
- *d.* For a quadratic readout βᵀQβ the conditional mean is β̄ᵀQβ̄ + tr(Q·Cov(β | ξ)). Read `Lemmas/TimeFrequency/GaussianQuadraticVariance.lean` first: its `secondMoments` may already give this.
- The rule's other half is the witness family: S46d, S46e and S47c.

**S60. The target's form** (E1, E2, E7).
- *a.* E1.
- *b.* E2. Read `Lemmas/BassWhitenedMarginal.lean` (S4, S14) first.
- *c.* E7, and its product form. On a product of axes with count laws pₐ, restricting the prior to an admissible set gives the count vector the law ∝ Πₐ pₐ(kₐ)·s(k), with s(k) the share of knot placements admitted at k. So the axes' counts are dependent after admission whenever s does not factor.
- *d.* Posed from item 6 of the BAMRS brief; the Lean slice does not name it. Drawing every axis and rejecting the whole state samples the restricted law. Redrawing only a refused axis samples another. One finite witness.

**S61. The schedule cancels the count law** (E5; the source's Lemma 3).
- *a.* r·min(1, 1/r) = min(1, r) for r > 0.
- *b.* With b_k = c·min(1, p(k + 1)/p(k)) and d_(k+1) = c·min(1, p(k)/p(k + 1)) for a positive law p: b_k·p(k) = d_(k+1)·p(k + 1).
- *c.* For p(k) ∝ binom(C, k)^(1−γ) and 0 ≤ k < C, the ratio p(k + 1)/p(k) is ((C − k)/(k + 1))^(1−γ), for every real γ.

**S62. A chain that selects among move pairs** (E3, E4, E6, E8).
- *a.* E3 and E4, as instances of `mhRatio_mul_swap` and `mh_detailed_balance`.
- *b.* Let move j be selected at state s with probability w_j(s) and propose with density q_j, and let j′ be its reverse. Accepting with min(1, π(t)·w_j′(t)·q_j′(t, s) / (π(s)·w_j(s)·q_j(s, t))) satisfies detailed balance for the pair, and summing over pairs gives it for the chain. It is `mh_detailed_balance` at the proposal w·q.
- *c.* A move with nothing to propose stays put, and so does the selection mass left over when the w_j sum to less than one. Detailed balance is a condition on pairs of distinct states, which a stay step does not touch.
- *d.* E6. With the target set to zero off an admissible set, a proposal that leaves the set is rejected, and each pair stays balanced for the restricted target. `mh_detailed_balance` assumes a positive target at both states, so this needs the form with π(t) = 0.
- *e.* E8 is *b* with constant weights.
- *Why it matters.* It is the bookkeeping `ReversibleJumpChain` owns, and the corrected form of what S63 shows the source to lack. On the product carrier it covers the 3d moves of the axis adaptor, and *d* is how admission enters each acceptance as an indicator.

**S63. The source's k = 0 pair** (corrections row 5).
- With L the likelihood ratio, the source accepts a birth from k = 0 with b₀·L and the death back from k = 1 with 1/L. Their product is b₀. For L ≠ 0 and b₀ ≠ 1, `not_isMhPair_of_mul_ne_one` applies as it stands: the two factors are the ratio pair of no target and proposal.
- *The hypothesis is met.* b₀ = c·min(1, C^(1−γ)) ≤ c, and the source runs c = 0.3.
- An instance, with no new proof.

**S64. Repeating until acceptance changes the target** (corrections row 7; the preprint's Algorithm 1).
- Let P satisfy detailed balance for π, with holding probability h(s) < 1 at every state. The chain that records accepted states only, P̃(s, t) = P(s, t)/(1 − h(s)) for t ≠ s, satisfies detailed balance for π(s)·(1 − h(s)).
- *Witness.* Two states with P(0, 1) = 1 and P(1, 0) = ½. Then π ∝ (1, 2), and the accept-only chain's law is uniform.

**S65. The corner mass** (item 2's divisor).
- *a.* ∫₀ʰ (1 − x/h)ᵖ dx = h/(p + 1) for h > 0.
- *b.* Over a product of axes, the integral of the product is Πₐ hₐ/(pₐ + 1), by `integral_fintype_prod_eq_prod`, as `integral_cube_prod` uses it for polynomial factors.
- *c.* The divisors the BAMRS brief quotes: 16 for a bicubic, 64 for cubics at d = 3, and 8 for degree 1 at d = 3.
- That a clamped boundary B-spline equals (1 − x/h)ᵖ on its first interval belongs to the bridge.

### Part 5. Stability

**S66. The stability input on a domain** (D1's three repairs; stability for surfaces).
- *a.* `Dgm` takes a function on a domain type, so a curve on a window and a surface on a box are both instances.
- *b.* `diagram_stability` takes a tameness hypothesis, and the sup-norm over the domain.
- *c.* The statement says which sets it reads. The file's docstring reads sublevel sets and the readout reads peaks, so the readout applies it to −f.
- *d.* `stability_event_subset` and `confidence_pushforward` are proved again on the new forms.
- This restates axioms. It lands beside the existing forms and takes a semantic review before it replaces them. Tameness stays an opaque predicate until the diagram has a definition. S53's finiteness is what will discharge it for a curve.
- A surface band's ε then needs only an upper bound on the sup of a difference of two draws. S50a gives one on merged cells once the bridge exists, and it errs on the safe side.

## Waiting

These cannot be posed precisely yet. Each takes a number when its blocker clears.

| Objective | IDs | Waits on |
|---|---|---|
| The policy-bearing readout, and its equivalence to `SplineExtrema` | O3; ledger steps 3 and 4 | The merge-tree foundation; the prominence decision; the boundary policy |
| Prominence as coded, its relation to persistence, the boundary witness, invariance, a global maximum that fails the gate | B3.1 to B3.5 | The prominence decision. B3.2 also needs persistence; the other four need only S53's candidate list |
| A pair born at a fold has zero prominence at birth, so the gated count is unchanged across the fold | B5.4; MP-3's event (a), corrected | A prominence definition. The coded value and persistence agree for a pair born on a monotone stretch, so the result does not turn on which is chosen. S48b supplies the closed form |
| The gated count is locally constant off a null set | MP-3 (`sigCount_locally_constant`) | The merge tree; the prominence decision |
| The gated count's sandwich under a perturbation | B9's last row; D3 | A diagram with a definition; the prominence decision; S66 |
| Significance in two variables: prominence as the persistence of a maximum in the superlevel merge tree, and a span as the superlevel component at the drop level | Readouts slice | The merge tree, which O3 already assigns; saddles, from S58 |
| The branch-relative width does not commute with averaging | C3's width; ledger step 5 | The col level, from the merge tree |
| The pooled fields: λ is additive and sums to the mean count, π lies in [0, 1], the binning error, the fixed-K readout is ill-posed | C4; MP-4 | A measure carrier on draws (ledger step 6); the peak set, from O3 |
| A count of one in every draw does not give a unimodal location posterior | C5; MP-2′ in measure form | The measure carrier |
| `landscape_stable` | D5 | A landscape defined in the topology layer. Until then it is an axiom by the estate's policy |
| The B-spline bridge: derivative coefficients, knot-aware differences, partition of unity, the clamped boundary form, agreement with `EvaluateBasis` | A4 to A6; S65's premise; S66's ε | The decision whether the bridge is in scope. Mathlib has no B-splines |
| Schoenberg–Whitney in full | A8 | Theorem 4.61 past order 2, which is S7e's premise |
| One tensor carrier for BASS and BAMRS | Lean slice, "a candidate, not a decision" | The decision: open `tensorExpansion`'s factors past Legendre, or keep S55's cell polynomials |
| The first-pass grid is dense enough to recover the curve | BARS-S (`phase1_density_suffices`, `spans_audit_sufficiency`) in `fable-BARS-multipeak-lemmas.md` | It concerns a consumer's sampling schedule and not the engine. No brief owns it, and its own note marks the first half as not provable today |

## Left as citation or arithmetic

No Lean target.

- **From the BAMRS slices:** the dimension cost of an axis knot; Chen and Chen's condition, which is quoted from memory and unchecked; the bound of 13 isolated critical points on a bicubic cell, which the solver does not use; Lemma 1's Gaussian integral.
- **From the theory brief:** A4 unless the bridge is taken up; `catastrophe_set_null`; variation diminishing; the Markov-type inequality; tempering's swap and stepping-stone identities; ergodicity and mixing; posterior contraction; spline approximation rates.

## Outside this family

By a search of `lean/Enthymemata` on 2026-11-24. Meta-CI was not run.

- **Open proofs:** six in `BARS.lean` (S46), one in `Stability.lean` (D5), and one in `CumulativeField/Local.lean` (`localCumulative_monotone`). The last has its note at `Protolemmata/CumulativeField/design.md`, unread here.
- **Axioms:** the three in `Stability.lean` (S66, D5), and three in `BgpUnknownVarianceTheorem.lean` (`fixed_constant_contraction`, `gvdv07_theorem1`, `gvdv07_lemma1`), whose notes are the `bgp-*` files under `Protolemmata/BARS/`, unread here.
- **Every other module** there has neither a `sorry` nor an `axiom`. Where a module's report lists a promotion review, that review is still owed. This brief queues none of it.

## Decisions owed

The user's. The first three are the theory brief's, and they gate most of the Waiting table.

1. Which prominence is the specification: the coded one, with its instability stated, or persistence.
2. The boundary policy: interior only, or boundary included.
3. Whether the B-spline bridge is in scope.
4. One tensor carrier for BASS and BAMRS, or a surface carrier of BAMRS's own.
5. Who builds the merge-tree foundation, and on what: a merge tree of its own, or the verified barcode modules.
6. Whether the superseded `Enthymemata/BARS.lean` is copied to `Archeion/` when S46 lands.

## Scope and order

- **What depends on what.** S46, then S47: the ledger's first step, and every later statement is written against it. After that Part 1's remainder and Part 4 are independent; S57b uses S48. S52 comes before S51c, S53, S55b to S55d and S58, and S53 before S54. S56 and S57 need only polynomials.
- **The chip's stages.** One chip works them in this order. Each stage ends in its commits, a report entry, and one terse message to the supervising session naming both.
  1. S46 and S47.
  2. Part 1's remainder and Part 4: S48 to S50, S51a, S51b, and S59 to S65.
  3. S52, the carrier. *Checkpoint:* before S53 is built on it, the carrier's Lean definition and the reasons for its shape go into the report's In progress entry, and the message says so. The chip then goes on with S56 and S57, which need only polynomials, so a correction to the carrier arrives before anything rests on it.
  4. S53, S54 and S51c.
  5. S55 and S58.
  6. S66.
- **Defaults for the decisions owed.** Taken so the chip is not blocked. Each keeps what exists, and the user may change any of them.
  - *Decision 6.* When S46 lands, the superseded `Enthymemata/BARS.lean` is copied to `Archeion/` with its archive date, reason and successor, as that folder's README asks. Only the aggregate `Enthymemata.lean` imports the module.
  - *Decision 4.* S55's surface carrier is BAMRS's own: cells of a box partition. `tensorExpansion` and `BassIntegrals.lean` are left as they are.
  - *S66.* The new forms go in a new module beside `Stability.lean`. Every existing declaration of `Stability.lean` stays as it is, and the report flags the new module for semantic review.
  - *Decisions 1, 2, 3 and 5* stay open. Nothing in S46 to S66 needs them, and the chip starts nothing from the Waiting table. A statement that turns out to need one of its objects is returned with what it lacks.
- **A witness for every statement.** Beside each result, an `example` instantiates its hypotheses on a concrete object, so no proof closes on an unsatisfiable premise. Read each hypothesis set for satisfiability. Record `#print axioms` for each closed result.
- **Placement.** S46 and S47 stay in namespace `BARS`. The carrier and its statements sit beside `Lemmas/Spline/`'s modules. Surface statements take namespace `BAMRS`, as `BamrsKroneckerGram` does. S61 to S64 sit beside SC-1. Name modules by what they state; the report lists the placement.
- **The notes.** As statements are sharpened, their Lean forms go to a note under `lean/Protolemmata/`: the surface ones to a new `BAMRS/` folder beside `BARS/`, which is the home the Lean slice names. The theory brief's statuses are updated for the IDs that close.
- **Left alone:** `src/`, `tests/`, `docs/`. Where a statement and the code disagree (S53b, and the prominence rows under Waiting), the report says so and the code is left as it is.

## Done

- Each of S46 to S66 proved without `sorry`, with its witness, or returned with its counterexample and the corrected form proved. Any part left open is named with what it lacks.
- `Enthymemata/BARS.lean` holds no open proof.
- A report appended to this brief, one entry per stage, in the [first brief's](time-frequency-statements-brief.md#report) form: per statement, the module, its status, its axioms, and each change from the posed form with the reason. Each entry ends in a **Methods** section that documents the logic of the proofs concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.
- An **In progress** entry at the head of the report, kept current while work is open: what is uncommitted, what is running, what comes next.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer. The index is shared with other sessions, so nothing stays staged.
- Another Lean session is working in this checkout, with uncommitted edits under `lean/Enthymemata/TimeFrequency/`. Leave its files alone. In the aggregate `Enthymemata.lean`, add or change only this brief's own import lines.
- `lake build` runs at below-normal priority with capped threads, on this brief's modules by name. The committed sources are the ones built: rebuild after the last edit. `scripts/verify-lean.ps1` checks a commit from a clean archive.
- A witness, counterexample or sharpness claim is checked against its own trivial cases before it is reported.
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages to the supervising session are terse events. Results travel in the report. The supervising session reads the report and the commits, and writes to the chip; it does not edit this brief while the chip works.

## Where each line of the Lean slice went

| The slice's line | Here |
|---|---|
| The first statements, and the draft's repairs | S46 |
| O1 to O3 and the discharge sequence | S47 (O1), S53 (O2), Waiting (O3) |
| The revisions note's pair: the raw count unstable, the thresholded count stable | S51; Waiting (the sandwich) |
| MP-3 as merge-tree definitions | Waiting |
| The two-parabola argmax witness | S47c |
| SC-1 | Built on by S62 and S63; nothing owed |
| `tensorExpansion` | Decision 4 |
| Order | Scope and order |
| The carrier | S52; S55 for a surface; the bridge under Waiting |
| Maxima are strict | S56a to S56c |
| The ridge readout is a peak set at each θ | S55e |
| Tier 3's enclosure is one-sided | S50c, S58c |
| Gate and fold are two readouts | S48; Waiting (B5.4) |
| The derivative ladder is by instantiation | S52b, S53d |
| The fold on a cubic span | S48 |
| The fold leaves the gated count alone | Waiting (B5.4) |
| Monotone is a sign condition | S49a, S49b |
| Restriction | S55a |
| The ridge in closed form | S57a to S57c |
| Which roots are folds | S57d to S57f |
| The bilinear saddle | S56d |
| The convex-hull bound | S50; its B-spline use under Waiting |
| The stratified candidate set | S58a, S58b |
| Stability for surfaces | S66, with S50a |
| The source's k = 0 pair | S63 |
| The schedule cancels the count prior | S61 |
| A mixture of balanced move pairs is balanced | S62 |
| Repeating until acceptance changes the target | S64 |
| The corner mass | S65 |
| The readout rule | S59, with the witnesses of S46d, S46e and S47c |
| Left as citation or arithmetic | That section. The Kronecker identity is proved (S5) |

Taken from the readouts slice, where the Lean slice is silent: the spread's two terms (S59c), the quadratic readout's conditional mean (S59d), the oblique line's degree (S55c), the contrast across an interval (S55d), ridge exits (S57g), and significance in two variables (Waiting).

## Report

### In progress

Updated 2026-11-24, after stage 1.
- **Uncommitted:** nothing.
- **Running:** nothing.
- **Next:** stage 2, Part 1's remainder and Part 4: S48 to S50, S51a, S51b, S59 to S65.

### 2026-11-24 — Stage 1: S46 and S47 proved, none false as posed

**Landed:** `2688d066` (the module, the archive copy, the theory brief's statuses), and the commit that adds this entry.

**Per statement.** Every declaration named below prints only `propext`, `Classical.choice` and `Quot.sound`. Module: `lean/Enthymemata/BARS.lean`, namespace `BARS`, PROOF-CLOSED in meta-CI.

| | Status | Changes from the posed form, and why |
|---|---|---|
| S46a | proved | As drafted. `finite_local_max` takes `Polynomial.finite_setOf_isRoot`. |
| S46b | proved | As drafted. |
| S46c | proved | As drafted. `peak_width_eq_bracket_roots` goes through a new `levelWidth_eq_of_superlevel_eq`: a superlevel set that is an interval has its length as width. That closes the measure rewrite. |
| S46d | proved | **Exact peak sets** are stated as lemmas: `mp2F_peaks` ({1, 3}), `mp2G_peaks` ({−1, −3}) and `mp2_mean_peaks` ({0}) on [−4, 4]; `cornerL_peaks` ({−1}), `cornerR_peaks` ({1}) and `corner_mean_peaks` ({−1, 1}) on [−3, 3]. **The corners** are named `cornerL` and `cornerR`; the draft wrote them as lambdas. **Found in passing:** mp2F is 9/4 − ((x − 1)(x − 3))²/4, so its two maxima are global and of equal height, and the mean of mp2F and mp2G is −x²(x² + 22)/4. |
| S46e | proved | **The witness of `fwhm_of_mean_ne_mean_of_fwhm` changed** from the draft's tent and parabola to two tents of half-base 1 and 2 (`tent`). Their level sets have rational ends, so no square root enters. The draft's witness is also correct, with widths 1, 2√2 and 2. The statement is unchanged. |
| S47a | proved | As the ledger states it. |
| S47b | proved | **The candidate set** is `argmaxCandidates p a b`: the two ends with the roots of the derivative strictly inside the span, as O2 enumerates interior roots. `argmax_mem_candidates` puts every maximiser in it; `argmaxCandidates_finite` needs `derivative p ≠ 0`. |
| S47c | proved | **Three results:** `isMaxOn_mean_parabolas_iff` (the mean's only maximiser is (as + bt)/(a + b)), `parabola_argmax_eq_midpoint_iff` (it is the midpoint exactly when a = b or s = t), and `argmax_mean_ne_mean_argmax`. The mean is written out, (−a(y − s)² − b(y − t)²)/2. |

**Added tools**, used in the proofs and available to later stages: `not_isLocalMax_of_strictMonoOn` and `not_isLocalMax_of_strictAntiOn` (strictly larger values on one side rule out a local maximum), `isLocalMax_of_strictMonoOn_strictAntiOn`, and `strictMonoOn_of_derivative_pos` and `strictAntiOn_of_derivative_neg` (the sign of a polynomial's derivative on an open span gives strict monotonicity on the closed span).

**Declarations to print axioms for:** `not_isLocalMax_of_strictMonoOn`, `not_isLocalMax_of_strictAntiOn`, `isLocalMax_of_strictMonoOn_strictAntiOn`, `strictMonoOn_of_derivative_pos`, `strictAntiOn_of_derivative_neg`, `local_max_is_critical`, `finite_local_max`, `mp2F_eval`, `mp2F_derivative_eval`, `mp2G_eval`, `mp2G_derivative_eval`, `mp2F_peaks`, `mp2G_peaks`, `mp2_mean_peaks`, `count_of_mean_undercounts`, `cornerL_peaks`, `cornerR_peaks`, `corner_mean_peaks`, `count_of_mean_overcounts`, `level_set_finite`, `unique_crossing_in_monotone_bracket`, `unique_crossing_in_antitone_bracket`, `levelWidth_eq_of_superlevel_eq`, `superlevel_of_peak_bracket`, `peak_width_eq_bracket_roots`, `levelWidth_not_affine`, `halfMax_eq_of_isGreatest`, `fwhm_of_mean_ne_mean_of_fwhm`, `argmax_in_closed_form_set`, `argmax_mem_candidates`, `argmaxCandidates_finite`, `parabola_sum_identity`, `isMaxOn_mean_parabolas_iff`, `parabola_argmax_eq_midpoint_iff`, `argmax_mean_ne_mean_argmax`. The list is `artifacts/free-knot-spline/axioms-stage1.lean`.

**Witnesses.** The module ends with `example`s:
- *MP-1* at the top of −x²; *`finite_local_max`* for x², whose derivative is not zero; *SP-1* for x at level 0.
- *SP-2* for the identity on [0, 1] at ½, and its dual for −x at −½.
- *The bracket width* for −x² on [−1, 1] at level −¼, rising on [−1, 0] and falling on [0, 1]: the crossings are ±½.
- *O1* at an end, x on [0, 1]; *the candidate set* of x³ − x on [−2, 2].
- *The two parabolas* at a = 1, b = 3, s = 0, t = 4: the mean peaks at 3, not at 2.
- The four existential statements carry no hypotheses; their proofs are the witnesses. The added tools are instantiated inside the peak-set proofs.

**Gates:**
- `lean` on the file while drafting; `lake build Enthymemata.BARS` with the linter set: no warnings.
- `scripts/meta-ci.ps1` with its build gate: PASS, `BARS.lean` PROOF-CLOSED. The full build also printed warnings in files outside this brief: a line length in `Lemmas/Spline.lean`, and the known `sorry`s in `Stability.lean` and `CumulativeField/Local.lean`.
- `scripts/verify-lean.ps1` on `2688d066` from a clean archive: the module built (exit 0), all 35 declarations printed only the three standard axioms, and meta-CI `-NoBuild` passed on the snapshot.

**Notes and archive.** The superseded first statements are in `lean/Archeion/BARS-v1-2026-11-24/` with their date, reason and successor. `BARS.v2.lean.md` is marked landed. The theory brief's statuses read PROVED for MP-1, `finite_local_max`, O1, SP-1, SP-2, the bracket set and width, and the three C3 witnesses.

**Follow-ups:**
- *Promotion review* of `Enthymemata/BARS.lean`, now PROOF-CLOSED.
- *The code is not touched.* The contracts in the module's docstring (weak `IsLocalMax`, `ncard` reading 0 on a plateau, occupancy not width) stand as the draft wrote them.

#### Methods

**Fermat without an interval (MP-1).** Mathlib's `IsLocalMax.deriv_eq_zero` holds unconditionally, because `deriv` takes the value 0 where a function is not differentiable. For a polynomial, `deriv (p.eval ·) = p′.eval`, so a local maximiser is a root of p′. When p′ ≠ 0 its root set is finite, and the local maxima on any window inject into it.

**Exact peak sets.** Three tools suffice.
- *Exclusion by the critical-point test.* For a polynomial, a local maximum is a root of p′, so only the roots need inspection.
- *Exclusion by one-sided monotonicity.* If f is strictly increasing on [x, d) then x is no local maximum. The right-punctured neighbourhood filter 𝓝[>]x is nontrivial on ℝ, so two of its events, f ≤ f(x) and membership in (x, d), hold together at some point y. Strict monotonicity gives f(x) < f(y), a contradiction. The left-hand form is the mirror.
- *Inclusion by a rise and a fall.* Strictly up on [c, x] and strictly down on [x, d] give a local maximum at x.

**MP-2.** Completing the square, mp2F(x) = 9/4 − ((x − 1)(x − 3))²/4. Its maxima at 1 and 3 are global, so they are local at once. Its third critical point, 2, is excluded because mp2F′ = −(x − 1)(x − 2)(x − 3) is positive on (2, 3). mp2G is the reflection. For the mean, put u = x² + 3. Then (x − 1)(x − 3) = u − 4x and (x + 1)(x + 3) = u + 4x, so the two squares sum to 2u² + 32x², and the mean is 9/4 − u²/4 − 4x² = −x²(x² + 22)/4. Its derivative −x(x² + 11) vanishes only at 0, where the mean attains its global maximum 0. The counts are 2, 2 and 1.

**MP-2′.** Each corner function is piecewise quadratic. On a piece where the sign of each absolute value is fixed, f(v) − f(u) = (v − u)(±1 + (u + v)/4), and its sign is fixed on each of [−4, −2], [−2, −1], [−1, 2] and [2, 4] for `cornerL`. So `cornerL` falls, rises, falls and rises, with turning points −2, −1 and 2. Every point of [−3, 3] other than −1 lies in a half-open piece where the exclusion tool applies. The window's ends are excluded too, because the pieces extend to ±4 and the predicate is two-sided. The mean is y + y²/4 left of −1, −1 + y²/4 between the corners and −y + y²/4 right of 1. It has six monotone pieces with turning points −2, −1, 0, 1 and 2, and its local maxima are exactly the corners. The counts are 1, 1 and 2.

**The bracket (SP-2, widths).** Suppose f rises strictly on [a, t] and falls strictly on [t, b], with f(x_L) = ℓ = f(x_R) on either side of t. A point x ≤ t left of x_L has f(x) < f(x_L) = ℓ, and a point x ≥ t right of x_R has f(x) < ℓ. A point of [x_L, x_R] has f(x) ≥ ℓ by monotonicity from the crossing on its side of t. So the superlevel set is [x_L, x_R], with Lebesgue measure x_R − x_L. No continuity is used.

**SP-3.** The two tents have supremum 1 at 0. The mean is 1 − 3|x|/4 on [−1, 1] and at most ¼ beyond, so it also has supremum 1 and half-level ½. The superlevel sets at ½ are |x| ≤ ½, |x| ≤ 1 and |x| ≤ ⅔, so the widths are 1, 2 and 4/3, and 4/3 ≠ 3/2.

**O1.** If a maximiser t is strictly inside [a, b], the closed span is a neighbourhood of t, so a maximum on it is a local maximum, and MP-1 applies. The ends are the other two disjuncts. A constant polynomial satisfies the third everywhere, which is why no hypothesis is needed. Finiteness of the candidates needs p′ ≠ 0.

**The two parabolas.** The identity (a + b)(a(y − s)² + b(y − t)²) = ((a + b)y − (as + bt))² + ab(s − t)² writes the mean as −[(a + b)(y − m)² + ab(s − t)²/(a + b)]/2 with m = (as + bt)/(a + b). For a + b > 0 it is maximised exactly at m. Then m = (s + t)/2 ⟺ 2(as + bt) = (a + b)(s + t) ⟺ (a − b)(s − t) = 0.
