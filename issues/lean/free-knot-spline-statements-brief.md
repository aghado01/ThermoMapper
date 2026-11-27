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

Added 2026-11-24, after the last report: the rows this brief's results unblocked, and the follow-ups of its reports, are posed as S75 to S93 in the [barcode stability and spline bridge statements brief](barcode-stability-and-spline-bridge-statements-brief.md), whose table says where each went. The prominence rows were S67 to S74.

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

**Decided by the user on 2026-11-24,** as the supervising session relayed them; recorded by the chip with its stage 3 report.
1. *Prominence:* the specification is superlevel persistence relative to the ends of the window declared cut.
2. *Boundary policy:* each end is declared cut or closed, cut by default. At a cut end a maximum at the end is not a peak, and a flank that runs to the end stops counting there. At a closed end it is a peak, and such a flank imposes nothing. The code as it stands is interior peaks under both ends cut, plus end maxima under closed.
   - *Since 2026-11-27 (`48741076`) the code follows this policy.* `SplineExtrema` reads each end by a `BoundaryPolicy`, both ends cut by default, set on `BarsSamplingSettings.PeakBoundary`. The sentence above describes the code before that commit, and so do S70's `significantPeaks` in `BARS/Prominence.lean` and S130's end-peak term. For a positive gate on a list of distinct values, the code's count is now S74's `gatedCount` relative to the cut ends. One consequence of the closed reading, met in the tests: a maximum just inside a closed end, whose flank runs to that end, never dies on that side and so takes its prominence from the other side alone.
3. *Bridge:* in scope, premise-first. Where a statement needs facts about the B-spline basis (S65's end form, S66's band, A6), they are carried as one named premise (nonnegative, summing to one, local support, a polynomial on each span) and witnessed with the indicator and hat bases in `Lemmas/Spline/`. The Cox–de Boor recursion is a later brief.
4. *Tensor carrier:* BAMRS's own, d-variable and generic in its factor family. S55 and S58 build it over a box partition in `Fin d → ℝ`, each cell a finite tensor expansion over an arbitrary family of polynomial factors, so that BASS's Legendre `tensorExpansion` can later be shown an instance by one lemma. `BassIntegrals.lean` and `tensorExpansion` are left as they are. Statements posed in two variables stay at d = 2.

Decisions 5 and 6 stand as this brief's defaults. The Waiting table stays outside the chip's scope; the supervising session poses its unblocked rows separately.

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

Updated 2026-11-24, after the closers. Every stage of this brief and every closer the supervising session asked for has landed and is reported.
- **Committed, not yet reported:** nothing.
- **Running:** nothing.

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

### 2026-11-24 — Stage 2: S48 to S50, S51a, S51b, S59 to S65 proved, none false as posed

**Landed:** `7938ea5b` (ten modules, the aggregate's import lines, the theory brief's statuses), and the commit that adds this entry.

**Per statement.** Every declaration prints only `propext`, `Classical.choice` and `Quot.sound` (102 declarations; the list is `artifacts/free-knot-spline/axioms-stage2.lean`). All ten modules are PROOF-CLOSED in meta-CI. Part 1's modules are in namespace `BARS` under `lean/Enthymemata/BARS/`; Part 4's are in namespace `ReversibleJump` under `lean/Enthymemata/ReversibleJump/`, beside SC-1.

| | Module | Status | Changes from the posed form, and why |
|---|---|---|---|
| S48 | `BARS/CubicFold.lean` | proved | **The cubic is written by its derivative,** `cubicOf A B C d` with `quadOf A B C = f′`; `eval_eq_cubicOf` and `derivative_eval_eq_quadOf` put every polynomial of degree at most three in that form. **(b)** is an iff for Δ ≥ 0 (`quadOf_eq_zero_iff`), with the roots distinct for Δ > 0 (`halfGap_pos`); the gap is stated signed, left minus right `Δ√Δ/(6A·|A|)` (`cubicOf_root_gap`), and in absolute value, `Δ√Δ/(6A²)`. **(d)** adds the two kinds directly: `steepest_of_discrim_pos` (`|f′|` has a local maximum at u*) and `flattest_of_discrim_neg` (its global minimum). |
| S49 | `BARS/DerivativeReading.lean` | proved | **(a)** with its antitone dual. **(b)** adds the sufficiency it names, `strictMonoOn_or_strictAntiOn_of_no_critical`, beside the witness `cube_witness`. **(c)** is stated for every ε > 0 and every slope M (`no_band_on_derivative`); sin(nx)/n is an example. |
| S50 | `BARS/ConvexHull.lean` | proved | **Bernstein form** is Mathlib's `bernstein` on the unit interval, and the products on the unit square (`bernsteinForm`, `bernsteinForm₂`). A cell [c, d] is read through t ↦ c + (d − c)t (`no_zero_on_cell`, `no_global_max_on_cell`). The B-spline instance waits for the bridge, as posed. |
| S51a | `BARS/CountInstability.lean` | proved, sharpened | **Strict maxima** (`IsStrictLocalMax`), which imply weak ones. Witness x + sin x/2 and −x + sin x/2, whose mean sin x/2 peaks strictly at π/2 + 2πj, N of them in (0, 2πN) (`count_of_mean_unbounded`). |
| S51b | `BARS/CountInstability.lean` | proved, sharpened | **f continuous on [a, b]** in place of C¹, and **strict maxima** (`peakCount_unstable`). Reason: under the weak predicate any plateau is a continuum of local maxima, so the weak form is cheap; the strict form is the content. g is continuous. |
| S59 | `ReversibleJump/ReadoutRule.lean` | proved | **(a)** in two forms: a continuous linear readout of a curve in a Banach space (`integral_affine_readout`), and a readout whose rows are fixed by the knots (a sub-σ-algebra) and bounded (`condExp_readout`, `integral_readout_eq_integral_condMean`); the second is C6. **(b)** C1′ concludes "affine" under continuity (`commutes_with_averages_iff`); without it, midpoint-affinity is the hypothesis itself. **(d)** is the unconditional identity (`integral_quadForm_readout`), read under the conditional law for the conditional form. `secondMoments` in `GaussianQuadraticVariance.lean` is E[xₚx_q]; the mean of the quadratic form is computed inside `variance_quadForm`'s proof and not exported, so it is proved here. |
| S60 | `ReversibleJump/TargetForm.lean` | proved | **(a)** E1 as the volume of the ordered simplex, t^k/k! (`volume_orderedSimplex`), with the density (`lintegral_orderedDensity`) and the count marginal (`count_marginal`). **(c)** is general in the placement space; the product of axes is `restricted_count_marginal_prod`; dependence after admission is the iff `count_law_product_iff` on two axes, with a gate that does not factor (`sumGate_not_factor`). **(d)** defines each scheme's output law as its geometric series over refused rounds (`wholeStateLaw`, `partialRedrawLaw`). |
| S61 | `ReversibleJump/CountSchedule.lean` | proved | **(b)** needs the law positive at k and k + 1 only, since He, Yang and Kang's law vanishes past C. |
| S62 | `ReversibleJump/MovePairs.lean` | proved | **No positivity is assumed.** With Lean's y/0 = 0, x·min(1, y/x) = min(x, y) holds at x = 0 too, so a zero target (d, E6) is the same theorem. **(c)** is the kernel with its stays, `moveKernel`, with row sums, nonnegativity when the selection and proposals are subprobabilities, and stationarity. **(a)** E3 and E4 are instances of SC-1 on a two-state birth–death pair. |
| S63 | `ReversibleJump/MovePairs.lean` | proved | General form `kzero_pair_not_mh` (any b₀ ≠ 1, L ≠ 0) and the source's instance at c = 0.3, `source_kzero_pair_not_mh`. |
| S64 | `ReversibleJump/AcceptOnly.lean` | proved | Adds the accept-only kernel's row sums (`acceptOnlyKernel_row_sum`). |
| S65 | `ReversibleJump/CornerMass.lean` | proved | **(b)** integrates over Πₐ (0, hₐ] under the product of restricted Lebesgue measures. **(c)** with the BAMRS brief's admission arithmetic checked: 0.3125, 2.5 and 0.421875. |

**Witnesses.** Each module ends with `example`s that instantiate its results' hypotheses:
- *S48:* f′ = u² − 1 (Δ = 4, roots ±1, gap 4/3, distinct roots); f′ = −u² + 1 (A < 0, steepest); f′ = u² + 1 (Δ = −4, least |f′| = 1); the bridge on x³ − 3x.
- *S49:* x³ + x monotone on [−1, 1]; −x antitone; x² on [1, 2] with no critical point; sin(nx)/n.
- *S50:* a degree-2 form with coefficients 1, 3, 2; a square form with negative coefficients; the cell [0, ½] of the identity on [0, 2].
- *S51:* `peakCount_unstable` on f = 0 over [0, 1], ε = 1/10, three maxima; the strict tool on −x².
- *S59:* a fair coin (`coin`) carrying two sampled curves: C1, C1 with C6 at m = ⊥, C1′ on v₀ + 2v₁, C2, and S59d with β = ±1.
- *S60:* the triangle 0 < ξ₁ < ξ₂ < 1 has area ½; E2 with Z = (1), ỹ = (2), m = 1; E7 with geometric axis laws and the sum gate; item 6 by `rejection_schemes_differ`.
- *S61:* r = 4; the EBIC law at C = 10, γ = ½, k = 3 with c = 0.3; the ratio (7/4)^(1−γ).
- *S62, S63:* a three-state chain with a forward and a backward move, state-dependent selection, and a target zero at one state (balance and nonnegativity); E3 at π = (1, 2); S63 at C = 10, γ = ½, L = 2.
- *S64:* the two-state chain of the brief: its balance, the accept-only kernel `0 → 1 → 0`, and the uniform law.
- *S65:* ∫₀² (1 − x/2) dx = 1; the bicubic corner on the square of side ½, 1/64; the three divisors.

**Gates:**
- `lean` on each file while drafting; `lake build` of the ten modules by name with the linter set: no warnings after fixes.
- `#print axioms` on all 102 declarations: only the three standard axioms.
- `scripts/meta-ci.ps1` with its build gate: the build passed and all ten modules are PROOF-CLOSED; the run failed on one closure violation outside this brief, an untracked `Enthymemata/HiddenState/TargetDirectedState.lean` from another session, not yet imported by the aggregate. It was left alone.
- `scripts/verify-lean.ps1`'s procedure on `7938ea5b` from a clean archive, building the ten modules by name: build exit 0, all 102 declarations on the three standard axioms, meta-CI `-NoBuild` PASS. The script takes one module, so a copy that takes a list was run from the scratchpad; the snapshot, junction and cleanup steps are unchanged.

**Notes.** The theory brief's statuses read PROVED for B4.2, B5.1 to B5.3, `peakCount_unstable`, C1, C1′, C2, C6, D4 and E1 to E8, each with its declaration. The BAMRS note under `lean/Protolemmata/BAMRS/` opens in stage 3 with the surface statements; S60c, S60d and S65 will be listed there.

**Follow-ups:**
- *Promotion review* of the ten modules, all PROOF-CLOSED.
- *`IsStrictLocalMax`* is defined in `BARS/CountInstability.lean`. O3 asks for a strict predicate on curves, and S56 for surfaces; when either lands it may want this definition moved to a shared module.
- *Unformalized by scope:* the conditional form of S59d as a statement about a regular conditional law; the Gaussian convolution behind E2's marginal, which S4 also leaves as a premise.

#### Methods

**S48, the cubic.** Write f(u) = d + Cu + (B/2)u² + (A/3)u³, so f′(u) = Au² + Bu + C. At u* = −B/(2A), f″(u*) = 2Au* + B = 0, so Taylor's expansion of a cubic about u* has no quadratic term: f(u) = f(u*) + m(u − u*) + (A/3)(u − u*)³ with m = f′(u*) = C − B²/(4A) = −Δ/(4A).
- *Roots.* Mathlib's quadratic formula with s = √Δ gives (−B ± √Δ)/(2A), which are u* ∓ √Δ/(2|A|) in an order fixed by the sign of A.
- *The gap.* By the normal form, f(u* − h) − f(u* + h) = −2h(m + Ah²/3). With h² = Δ/(4A²) this is −2h(−Δ/(4A) + Δ/(12A)) = hΔ/(3A) = Δ√Δ/(6A|A|).
- *Kinds.* The identity A·f′(u) = (Au + B/2)² − Δ/4 carries the rest without dividing by A. For Δ < 0, A·f′ ≥ −Δ/4 > 0, so f′ has no root and |A|·|f′| ≥ |Δ|/4, with equality at u*. For Δ > 0, on the open set where (Au + B/2)² < Δ/4, a neighbourhood of u*, A·f′ lies in (−Δ/4, 0], so |A|·|f′(u)| ≤ Δ/4 = |A|·|f′(u*)|: |f′| peaks at the inflection. Finally f′(u*)·(A/3) = −Δ/12, and f‴ = 2A.

**S49, the derivative.**
- *(a), ⇐* is the mean value theorem.
- *(a), ⇒.* Suppose p′(x) < 0 at some x ∈ [a, b]. Continuity keeps p′ < 0 on a ball of radius δ. The interval [max(a, x − δ/2), min(b, x + δ/2)] lies in [a, b] and in the ball, and it is nondegenerate because a < b. p falls strictly on it, which contradicts monotonicity. The ends of [a, b] are covered because the interval takes its room on whichever side has it. The dual is (a) for −p.
- *(b).* If p′ took both signs inside (a, b), the intermediate value theorem on the segment between two such points, which lies inside the open span, would give an interior zero. So p′ keeps one sign, and stage 1's tools give strict monotonicity. (T − ½)³ is an odd power after a translation, so it is strictly increasing, while its derivative 3(T − ½)² vanishes at ½.
- *(c).* ε·sin(Mx/ε) stays within ε of 0, and its slope at 0 is ε·cos 0·(M/ε) = M.

**S50, the hull.** With Σwᵢ = 1 and wᵢ ≥ 0, Σwᵢcᵢ − L = Σwᵢ(cᵢ − L) ≥ 0 and U − Σwᵢcᵢ = Σwᵢ(U − cᵢ) ≥ 0. The Bernstein polynomials of degree n are nonnegative on [0, 1] and sum to one. On the square, Σₖₗ bₖ(x)bₗ(y) = (Σₖbₖ(x))(Σₗbₗ(y)) = 1. Coefficients of one strict sign put f inside [min β, max β], an interval that misses 0. On a cell whose greatest coefficient is below f(y₀), f ≤ max β < f(y₀), so no point of the cell maximises f.

**S51, counts.** A strict local maximum follows from a strict rise on [c, x] and a strict fall on [x, d].
- *(a).* By |sin y − sin x| ≤ |y − x|, f(y) − f(x) ≥ (y − x)/2 > 0 for f = x + sin x/2, and g = −x + sin x/2 falls likewise. Their mean is sin x/2. sin y = 1 forces y = π/2 + 2πm, so within 2π of x_k = π/2 + 2πk only x_k itself reaches 1: a strict maximum. The points x_0, …, x_{N−1} lie in (0, 2πN).
- *(b).* Weierstrass gives a polynomial P within ε/2 of f on [a, b]. P′ is bounded by some D on the compact interval, so P is D-Lipschitz there by the mean value inequality. Put N apexes m_j = a + (j + 1)L with L = (b − a)/(N + 1), and tents of height h = ε/2 and half-width w ≤ min(L/4, h/(2(D + 1))), so the tent slope h/w exceeds D. Apexes at least L apart and w ≤ L/4 make the supports disjoint, so the comb of tents lies in [0, 1] and equals one tent near each apex. Then g = P + h·comb is within ε/2 + h = ε of f. On [m_j − w, m_j], g(v) − g(u) ≥ (h/w − D)(v − u) > 0, and symmetrically g falls after m_j, so each apex is a strict maximum.

**S59, the readout rule.**
- *(a).* The Bochner integral commutes with a continuous linear map, and a constant integrates to itself under a probability. Given the knots, E[Σaᵢβᵢ | m] = ΣE[aᵢβᵢ | m] by finite additivity, = Σaᵢ·E[βᵢ | m] by the pull-out property of a bounded m-measurable factor. The tower property then gives the pooled mean as the mean of the conditional-mean readouts.
- *(b).* Commuting with two-point averages is mapping midpoints to midpoints. With continuity Mathlib builds an affine map from that (additivity at 0, then ℚ-homogeneity, then ℝ by continuity). Affine maps preserve midpoints, which is the converse.
- *(c)* is the law of total variance.
- *(d).* βᵀQβ = Σₚ,qQₚqβₚβ_q, integrated term by term, is ΣQₚqE[βₚβ_q]. Then E[βₚβ_q] = β̄ₚβ̄_q + Covₚq, and tr(Q·Cov) = ΣQₚqCov_qp = ΣQₚqCovₚq, since E[β_qβₚ] = E[βₚβ_q].

**S60, the target.**
- *(a).* Induction on k. With no knots, the space of 0-tuples is a point of measure 1. For the step, split off the last coordinate by the measure-preserving map `piFinSuccAbove` at `Fin.last`. A (k + 1)-tuple lies in the simplex below t exactly when its last coordinate z lies in (0, t) and the first k lie in the k-simplex below z. Tonelli on the product gives the volume ∫₀ᵗ z^k/k! dz = t^{k+1}/(k + 1)!. So k!/t^k integrates to one over the simplex, and integrating the knots out of p(k)·k!/t^k leaves p(k).
- *(b).* Gβ̂ = b gives ‖Zβ̂‖² = β̂ᵀZᵀZβ̂ = β̂ᵀb = bᵀG⁻¹b and (Zβ̂)ᵀỹ = β̂ᵀb, so ‖ỹ − Zβ̂‖² = ỹᵀỹ − β̂ᵀb. Then ỹᵀỹ − (m/(m + 1))β̂ᵀb = (ỹᵀỹ − β̂ᵀb) + β̂ᵀb/(m + 1). Both terms are nonnegative. Their sum is zero only if ỹ − Zβ̂ = 0 and Zβ̂ = 0, that is ỹ = 0, and ỹ = 0 makes b = 0.
- *(c).* Summing the restricted joint p(k)·u_k(ξ)·1_adm over placements pulls out p(k) and leaves the admitted share s(k). On two axes, p₁p₂s/Z = q₁q₂ holds exactly when s = (Zq₁/p₁)(q₂/p₂), that is when s factors. The gate 1{k₁ + k₂ ≤ 1} does not: s(1, 0)s(0, 1) = 1 and s(1, 1)s(0, 0) = 0, while a product s₁s₂ makes both equal s₁(1)s₁(0)s₂(0)s₂(1).
- *(d).* Whole-state rejection draws x with probability P(x) each round and returns it if admitted. x returns after n refusals with probability (1 − P(A))ⁿP(x)1_A(x), and the geometric sum is P(x)1_A(x)/P(A), the restricted law. Redrawing only the second axis keeps x₁ at its prior mass, giving P₁(x₁)P₂(x₂)1_A/P₂(A_{x₁}). With two fair bits and (1, 1) refused, the restricted law puts ⅓ on each admitted state, while the partial redraw puts ½ on (1, 0): x₁ = 1 keeps its mass ½, and only x₂ = 0 is admitted after it.

**S61, the schedule.** r·min(1, 1/r) = min(r, 1). b_k·p(k) = c·min(p(k), p(k + 1)) = d_{k+1}·p(k + 1). For He, Yang and Kang's law, C(C, k + 1)·(k + 1) = C(C, k)·(C − k), and (xy)^α = x^α·y^α for x, y ≥ 0.

**S62, move pairs.** The flow of move j from s to t is x·min(1, y/x) with x = π(s)w_j(s)q_j(s, t) and y = π(t)w_{j′}(t)q_{j′}(t, s). For x, y ≥ 0 it equals min(x, y), at x = 0 as well, since Lean's y/0 = 0 gives 0 = min(0, y). min(x, y) is symmetric under (s, j) ↔ (t, j′). Summing over j and reindexing by the involution j ↦ j′ gives π(s)P(s, t) = π(t)P(t, s).
- *Stays.* The stay mass 1 − Σ_{u≠s}P(s, u) absorbs rejections, empty moves and unselected selection mass. It is nonnegative because Σ_uP(s, u) ≤ Σ_jw_j(s)Σ_uq_j(s, u) ≤ 1. Balance and unit row sums give stationarity.
- *E6.* A zero target at t zeros y, so every flow into t vanishes. Constant weights are E8.
- *E3, E4.* On the pair of states with k and k + 1 knots, with proposals b·q(ξ*∣ξ) and d/(k + 1), the ratio's proposal part d/((k + 1)·b·q) carries −log(k + 1) − log q. SC-1 gives the reciprocity and the balance.

**S63, the source's pair.** The factors b₀L and 1/L multiply to b₀ ≤ c·1 = 0.3 < 1, so by SC-1's contrapositive no target and proposal, nonzero both ways, produce them.

**S64, accept-only.** π(s)(1 − h(s))·P(s, t)/(1 − h(s)) = π(s)P(s, t) = π(t)P(t, s), and the rows sum to Σ_{t≠s}P(s, t)/(1 − P(s, s)) = 1.

**S65, the corner.** (1 − x/h)ᵖ = h^{−p}(h − x)ᵖ, and the substitution u = h − x gives ∫₀ʰuᵖdu = h^{p+1}/(p + 1), so the integral is h/(p + 1). Over a product of axes, Fubini for a product integrand under a product measure factors the integral.

### 2026-11-24 — Stage 3: S52, S56, S57 proved, none false as posed

**Landed:** `cafc328d` (the carrier), `08e75da4` (the carrier in Schumaker's form, S65's citations), `5d283258` (S56, S57, the BAMRS note), `46dc84f7` (S57e's other sign), the checkpoint entries `565f92f5` and `29230638`, and the commit that adds this entry.

**Per statement.** Every declaration prints only `propext`, `Classical.choice` and `Quot.sound` (84 declarations; the list is `artifacts/free-knot-spline/axioms-stage3.lean`). The three modules are PROOF-CLOSED. The carrier is in namespace `Spline` under `lean/Enthymemata/Spline/`, beside `Lemmas/Spline/`'s modules; the surface statements are in namespace `BAMRS` under `lean/Enthymemata/BAMRS/`.

| | Module | Status | Changes from the posed form, and why |
|---|---|---|---|
| S52a | `Spline/PiecewisePoly.lean` | proved | **The carrier** is `PiecewisePoly`: a finite break set and the polynomial in force at each point, as described under **The carrier** below. **In Schumaker's form,** at the supervising session's steer: `InSpace m μ` is Definition 4.1's 𝒮(𝒫_m; 𝔐; Δ), with an order m, a multiplicity per break and half-open pieces. `AgreeOrder r`, one order for every break, is kept for the smoothness statements; the two convert. |
| S52b | `Spline/PiecewisePoly.lean` | proved | **A1** for every order (`contDiff_eval`, `InSpace.contDiff`). **A2** as differentiability everywhere, breaks included, with order at least one (`hasDerivAt_eval`), with the degree and order of `derivCurve`; with multiplicities it is Schumaker's Theorem 4.49 (`InSpace.derivCurve`), and `hasDerivWithinAt_Ici` is the right derivative D₊ with no smoothness assumed. **A2′** for each piece and across a gap. **A3** with the constants fixed by summing the jumps at the breaks; Schumaker has it as Theorems 5.16 and 5.17 in B-spline form, which belongs to the bridge. |
| S52c | `Spline/PiecewisePoly.lean` | proved | **Any linear combination** `a·f + b·g` on the merged breaks, not only affine ones; `affineComb` and `sub` are instances. |
| S56a | `BAMRS/MultiAffine.lean` | proved | **On a box `Icc L U` in `Fin d → ℝ`.** No `L ≤ U` hypothesis is needed: on an empty box the claim is vacuous. |
| S56b | `BAMRS/MultiAffine.lean` | proved | **The hypotheses.** "Affine in each coordinate on every cell" is `CellwiseMultiAffine B f`: on every box whose sides hold no break of the axis sets in their interiors, f agrees with a multi-affine function. Continuity is not needed and is dropped. The extremum is strict and relative to the domain box, whose ends are breaks, which is how the boundary lattice enters. |
| S56c | `BAMRS/MultiAffine.lean` | proved | As posed, with the ridge's two multi-affine pieces. |
| S56d | `BAMRS/MultiAffine.lean` | proved | **"A saddle"** is stated as values on opposite sides of f₀ along s = t and s = −t, at every distance (`bilinear_saddle`). |
| S57a | `BAMRS/CubicRidge.lean` | proved | As posed. |
| S57b | `BAMRS/CubicRidge.lean` | proved | **Adds the kinds:** the ridge branch is a strict maximum along T and the valley a strict minimum, for either sign of A. |
| S57c | `BAMRS/CubicRidge.lean` | proved | **Pointwise:** at each θ with A ≠ 0 and Δ > 0, which covers every point of such an interval. Proved for the ridge branch; the valley's is the same argument with the other sign of √Δ, not stated separately. |
| S57d | `BAMRS/CubicRidge.lean` | proved | As posed. |
| S57e | `BAMRS/CubicRidge.lean` | proved | **Both signs** of a simple root (`discrimPoly_sign_split`, `discrimPoly_sign_split_neg`). Where the pair exists is then S57b and S48. |
| S57f | `BAMRS/CubicRidge.lean` | proved | As posed: Δ = 4(θ − ½)² never changes sign, and `u = θ`, `u = 1 − θ` are two distinct stationary points on both sides. |
| S57g | `BAMRS/CubicRidge.lean` | proved | **Locally constant** as eventual equality of the count near each regular θ. The exceptional set is the roots of A, of Δ, and of `quadAt A B C u₀` and `quadAt A B C u₁`, ∂_T f at the span's ends as polynomials in θ. |

**The carrier.** Posted for review at the checkpoint, before S53 is built on it. Landed in `cafc328d` as `lean/Enthymemata/Spline/PiecewisePoly.lean`, namespace `Spline`, proof-closed, and put in Schumaker's Definition 4.1 form in `08e75da4`:

```lean
structure PiecewisePoly where
  breaks : Finset ℝ
  piece : ℝ → ℝ[X]
  piece_eq : ∀ x y, x ≤ y → (∀ b ∈ breaks, b ≤ x ∨ y < b) → piece y = piece x

noncomputable def eval (x : ℝ) : ℝ := (f.piece x).eval x
def DegreeLE (p : ℕ) : Prop := ∀ x, (f.piece x).natDegree ≤ p
def NoBreakBetween (x b : ℝ) : Prop := ∀ c ∈ f.breaks, c ≤ x ∨ b ≤ c
def AgreeOrder (r : ℕ) : Prop :=
  ∀ x b, x < b → f.NoBreakBetween x b → ∀ j ≤ r,
    (derivative^[j] (f.piece x)).eval b = (derivative^[j] (f.piece b)).eval b
```

- **Pieces as a function of the point.** `piece x` is the polynomial in force at x. It may change only at a break: across an interval (x, y] holding no break it is constant. So each span is half-open on the right, and at a break the right piece is in force. A list indexed by span would need re-indexing whenever two break sets merge. Here the merged curve's piece at x is the combination of the two pieces at x (`lincomb`), and S52c's proof is two lines. S55's restriction to an oblique line merges two break sets the same way. The brief's ascending sequence t₀ < … < t_n is the sorted enumeration of `breaks`.
- **The whole line.** The pieces at either end continue past the last break, so the curve is a function on ℝ and A1 holds globally. A readout takes a window [lo, hi] as its own argument. Breaks outside the window do no harm, and the window's ends are candidates in S53.
- **Degree and order are predicates, not fields.** A spline of degree p with simple knots is `DegreeLE p ∧ AgreeOrder (p − 1)`. The derivative curve, the antiderivative and a combination change both numbers, and the results say how.
- **Agreement is stated against any point to the left with no break in between,** in place of a chosen left piece. It is automatic at a point that is not a break (`piece_eq_of_notMem`), so it constrains only the breaks. `agreeOrder_of_breaks` checks it at each break against one such point.
- **Order 0 is continuity** (`continuous_eval`). The right-piece convention shows only in derivatives above the agreement order: on a C⁰ curve, `derivCurve` reports the right slope at a break.
- **Schumaker's parametrization** (`08e75da4`), at the steer's request: `InSpace m μ` is membership in 𝒮(𝒫_m; 𝔐; Δ), with pieces of order m (degree below m), a multiplicity μ b ∈ [1, m] at each break, and agreement of the derivatives of orders 0, …, m − 1 − μ b across it (`AgreeMult`). `hasDerivWithinAt_Ici` is D₊: it exists everywhere with no smoothness assumed, and it is `derivCurve`. `InSpace.derivCurve` is Theorem 4.49.
- **One order or one per break.** Both are kept, and they convert (`agreeOrder_of_agreeMult`, `agreeMult_of_agreeOrder`, `inSpace_simple_iff`). Membership in the space is stated per break, as Definition 4.1 states it. That is what Theorem 4.49's multiplicities min(m − 1, mᵢ), and later Theorem 4.53's K = Σmᵢ, are written in, and a merged curve or a knot of higher multiplicity needs it. `AgreeOrder r` stays because smoothness is a global property: A1's conclusion Cʳ is set by the worst break, so A1, A2 and A3 are stated in it and reach the space through the conversion (`InSpace.contDiff`). Nothing already proved changed.
- **What S53 will use:** `eval_eventuallyEq_of_notMem` (away from the breaks the curve is locally one polynomial), `eval_eventuallyEq_right` and `eval_eventuallyEq_left` (one-sided at a break), and `exists_gap_left` and `exists_gap_right`. On a window the pieces take finitely many values, so the candidate set will be finite when no piece in force is flat.

**Witnesses.**
- *S52:* |x|, order 0 and not 1 (`absCurve_not_agreeOrder_one`), in 𝒮(𝒫₂; (1); {0}); max(0, x)², order 1, in 𝒮(𝒫₃; (1); {0}), with D₊ in 𝒮(𝒫₂; (1); {0}); a jump in the piecewise constants, mᵢ = m; the antiderivative of |x|; the difference of the two curves.
- *S56:* x₀x₁ on [−1, 2]², for the vertex maximum and as a single-cell `CellwiseMultiAffine` surface; the critical point of x + 2y + xy at (−2, −1).
- *S57:* f′ = −u² + 1 (A < 0), ridge at 1, a strict maximum; A = 1, B = −θ, C = θ²/4 − 1 at θ = 0 for the branch's slope; A = 1, B = 0, C = −θ, Δ = 4θ, a fold at 0, for (d) and (e); the same cell on the span (−3, 3) at θ = 1 for (g).

**Gates:**
- `lean` on each file while drafting; `lake build` of the three modules by name with the linter set: no warnings after fixes.
- `#print axioms` on all 84 declarations: only the three standard axioms.
- `scripts/verify-lean.ps1`'s procedure, with the list copy, on `46dc84f7` from a clean archive, building the carrier, the two surface modules and `CornerMass` by name: build exit 0, all 84 declarations on the three standard axioms, meta-CI `-NoBuild` PASS. An earlier run on `5d283258` passed the same gates except for the one declaration `46dc84f7` adds.

**Decisions.** The four decisions the user took on 2026-11-24 are recorded under "Decisions owed", as the supervising session relayed them.

**Owed to the bridge.** The mass of every column, (y_{i+m} − yᵢ)/m (Schumaker's Theorem 4.23, (4.40)), and the clamped end form (Theorem 4.13, (4.19)), which S65's docstring now cites. The statement of S65 is unchanged.

**Follow-ups:**
- *Promotion review* of the three modules.
- *Two strict predicates:* `BARS.IsStrictLocalMax` on curves and `BAMRS.IsStrictLocalMaxOn` on `Fin d → ℝ`. O3 will want one; they can be unified when it lands.
- *S53* takes Schumaker's zero count (Definitions 4.45 to 4.47) and Theorem 4.53 next, as steered.

#### Methods

**S52, the carrier.**
- *Gluing.* Away from the breaks the curve is locally one polynomial (`eval_eventuallyEq_of_notMem`). At a break b it is the right piece on [b, b + δ) and the left piece on (b − δ, b), both from the finiteness of the break set. With agreement of order 0 the two pieces take the same value at b, so the curve is continuous from both sides. With order 1 the one-sided derivatives within (−∞, b] and [b, ∞) are the two pieces' derivatives, which agree, and their union is the line: the curve is differentiable at b with the right piece's slope.
- *A1* by induction on r: order r + 1 gives differentiability everywhere with derivative the derivative curve, which has order r, and Cʳ⁺¹ is differentiable with a Cʳ derivative.
- *A2′.* A piece of degree p has a constant p-th derivative and a zero (p + 1)-th. Across an interval with no break the piece does not change, so neither does the p-th derivative curve.
- *A3.* Each piece's antiderivative is `antideriv P = Σ cᵢXⁱ⁺¹/(i + 1)`, whose derivative is P coefficient by coefficient. The constant at x is the sum, over the breaks b ≤ x, of the left antiderivative minus the right at b. Just past a break this adds exactly the jump, so the values agree, and the derivatives of every order above zero are the curve's, which agree to order r.
- *S52c.* At a break of f that is not a break of g, g's piece does not change, so each curve's agreement passes to the combination through the linearity of differentiation and evaluation.
- *Theorem 4.49.* If derivatives of orders 0, …, m − 1 − mᵢ agree across a break, those of orders 0, …, m − 2 − mᵢ agree for D₊s, which is order m − 1 with multiplicity min(m − 1, mᵢ). The right derivative exists everywhere because the right piece owns the break.

**S56, degree 1.**
- *(a).* Fix the coordinates one at a time. Along a free coordinate the function is affine, so its value at an interior point is at most its value at one of the two ends. After d steps every coordinate is at an end, and the maximum over the 2^d vertices bounds every point. The minimum is the maximum of −g.
- *(b).* Suppose a strict local maximum x has a coordinate xᵢ at no break. Choose the cell around x: in coordinate i the gap containing xᵢ, in each other coordinate the span starting at xⱼ. Along coordinate i the surface agrees on that cell with an affine function a + c·s, and nearby points stay in the domain box because its ends are breaks. A strict maximum at s = xᵢ of a + c·s would need c(s − xᵢ) < 0 on both sides of xᵢ, so c < 0 and c > 0.
- *(c).* 1 − |T − ½| ≤ 1 with equality on the line T = ½, so every point there is a maximum, and the points (½, θ′) with θ′ ≠ θ arbitrarily near give equality.
- *(d).* ∂ₓ = b + dy and ∂_y = c + dx vanish together exactly at (−c/d, −b/d). Expanding about it, f = f₀ + d·s·t, so along s = t the surface leaves f₀ by ds² and along s = −t by −ds².

**S57, the ridge.**
- *(a).* deg B² ≤ 6 and deg(4AC) ≤ 6.
- *(b).* The quadratic formula gives the roots (−B ∓ √Δ)/(2A), where 2Au + B = ∓√Δ. About the ridge root r, f′(u) = (u − r)(A(u − r) − √Δ). This needs only that r is a root and that 2Ar + B = −√Δ. Within |u − r| ≤ √Δ/(2|A|) the second factor is negative, so f′ has the sign of r − u: the cubic rises into r and falls out of it, for either sign of A. The valley is the mirror, with factor A(u − v) + √Δ > 0.
- *(c).* The formula makes the branch u(θ) differentiable where A ≠ 0 and Δ > 0, since √ is differentiable at a positive argument. Near θ the branch stays a root, so G(t) = ∂_T f(t, u(t)) vanishes on a neighbourhood and G′(θ) = 0. The product rule gives G′ = ∂_θ∂_T f + (2Au + B)·u′, and 2Au + B = −√Δ ≠ 0, so u′ = −∂_θ∂_T f/∂²_T f.
- *(d).* Δ′ = 2BB′ − 4A′C − 4AC′. At u* = −B/(2A), −4A·(A′u*² + B′u* + C′) = −A′B²/A + 2BB′ − 4AC′. The difference is A′(B² − 4AC)/A, zero when Δ = 0.
- *(e).* Δ′ ≠ 0 at the root and Δ′ is continuous, so Δ is strictly monotone on a neighbourhood and changes sign there.
- *(f).* Δ = 4(θ − ½)² ≥ 0 vanishes doubly at ½ and never changes sign, while u = θ and u = 1 − θ solve (u − ½)² = (θ − ½)².
- *(g).* If Δ(θ) < 0, Δ stays negative nearby and there are no stationary points. If Δ(θ) > 0, nearby A ≠ 0 and Δ > 0, and the stationary points are the two distinct branches, each continuous in θ. Neither branch is at u₀ or u₁, because ∂_T f does not vanish there, so each stays on its side of both ends: inside the open span if it was inside, outside the closed one if it was outside. The count, one per branch inside, is unchanged. The exceptional θ are roots of four polynomials, finitely many unless one is zero.

### 2026-11-24 — Stage 4: S53, S54, S51c proved; S53e holds for strict extrema only

**Landed:** `1b0bf218` (S53), `03090062` (S54, first part), `b2521193` (the In progress entry), `6730f0ff` (S54's second part, S51c, the witnesses and the theory brief's statuses), and the commit that adds this entry.

**Per statement.** Every declaration prints only `propext`, `Classical.choice` and `Quot.sound` (93 declarations; the lists are `artifacts/free-knot-spline/axioms-stage4a.lean`, `-stage4b.lean` and `-stage4c.lean`). The five modules are PROOF-CLOSED, all in namespace `Spline.PiecewisePoly` under `lean/Enthymemata/Spline/`: `Enumeration.lean` and `ZeroCount.lean` (S53), `Features.lean` and `FeatureCounts.lean` (S54), `CountUnconstrained.lean` (S51c).

| | Module | Status | Changes from the posed form, and why |
|---|---|---|---|
| S53a | `Enumeration.lean` | proved | **O2.1** (`candidates_finite`) assumes no piece in force inside the window is flat. A flat piece is an interval of critical points; Schumaker counts it as one interval zero (Definition 4.46), which `ZeroCount.lean` implements, so no new convention is made. **O2.2** (`isLocalMax_mem_candidates`) needs no continuity. **O2.3** and **O2.4** as posed, on a curve of order 0. |
| S53b | `Enumeration.lean` | proved for the contract | **The contract, not the code.** `CriticalPoints` is C#, so the agreement is stated as the contract the code has to meet: reported points each within δ of a distinct true candidate, the true candidates more than 2δ apart, keep their order (`strictMono_of_close`). With δ = τ·(hi − lo) the contract is invariant under affine changes of the axis (`closeContract_affine`), which is the theory brief's seventh finding. **The code's tolerances** (`SplineExtrema.cs`) are relative on the x side and absolute on the y side; see **Tolerances** below. |
| S53c | `Enumeration.lean`, `ZeroCount.lean` | proved; Theorem 4.53 a premise | **B1.6** per span (`card_critical_le`, `card_inflection_le`). **With Schumaker's count,** at the steer: `isolatedMult`, `intervalMult`, `leftEndMult` and `zeroCount` are Definitions 4.45 to 4.47, relative to `InSpace m μ` with K = Σ μ over the breaks. **Theorem 4.53 is carried as the named premise `Theorem453`,** as S7e carries Theorem 4.61. Its proof runs through Rolle's theorem for continuous splines (Theorem 4.50) and the smoothing of m-tuple knots (Lemmas 4.51, 4.52); neither was formalized, so the premise did not close. Under it, `derivCurve_zeroCount_le` is the bound at D₊f through Theorem 4.49, and `cubic_critical_ncard_le` gives at most k + 2 critical points for a cubic with k simple knots. |
| S53d | `Enumeration.lean` | proved | As posed, by instantiation at `derivCurve` (`steepest_mem_candidates`, `strictMonoOn_or_strictAntiOn_derivCurve`, `inflection_root`). |
| S53e | `Enumeration.lean` | proved | **Strict extrema.** A span where f″ is constant makes every point of it a non-strict extremum of f″ (x² has f″ ≡ 2), so "an extremum" is read as strict (`secondDeriv_extremum_mem_breaks`). The window's ends are not in the statement: on the whole line a strict extremum inside a span is impossible, and an end is a point where the window, not the curve, stops. Minima are the maxima of −f″. |
| S54a | `Features.lean` | proved | **B2.5** with h, c and ρ given as numbers (`dropLevel_mem_Ioo`). The scan's outcome is stated directly: two adjacent candidates, the inner above ℓ and the outer at or below it, bracket exactly one crossing on a strictly monotone stretch (`crossing_right`, `crossing_left`). **B2.6** (`above_of_candidates_above`) assumes no flat piece in the window, so the candidates are finite. |
| S54b | `Features.lean`, `FeatureCounts.lean` | proved | **B4.1** for a polynomial (`steepest_of_inflection`, `flattest_of_inflection`) and on the carrier at an inflection inside a span. At a break f‴ is one-sided, and the statement there is not made. **B4.3** (`steepest_eq_flattest_add_one`): **the hypothesis is weakened** from "f′ has only simple critical points" to "f″ vanishes at finitely many points of (a, b)". On the carrier the posed hypothesis implies it, since a piece of f″ that vanishes on an interval vanishes identically there and its zeros are not simple. No degree is assumed: order 2 suffices. The proof runs through `turns_count`, a counting lemma for any function strictly monotone between the points of a finite set. **B4.4 with A7** per span (`nonneg_on_span_iff`, `ncard_zeros_on_span`) and summed over a sorted break sequence (`ncard_zeros_sum_eq_signChanges`, `cubic_inflections_eq_signChanges`, `convexOn_of_secondDeriv_nonneg_at_breaks`). The values at the breaks are taken nonzero; a zero value at a break is a touching zero, which B4.4's sign-change count does not see. |
| S54c | `Features.lean`, `FeatureCounts.lean` | proved | **B7.1** (`eVariationOn_eq_sum`) over sorted candidates with none between consecutive ones, on a curve of order 0, in `ENNReal` as Mathlib's `eVariationOn` is. **B7.2, B7.3** on a span normalized to [0, h], with f″(t) = a + (b − a)t/h (`integral_sq_linear`, `integral_abs_linear_same_sign`, `integral_abs_linear_opp_sign`). |
| S54d | `Features.lean` | proved in part | **The lemma and three corollaries:** under g(x) = A·f((x − x₀)/s) + B with A, s > 0, local maxima correspond (`isLocalMax_affine_iff`), slopes scale by A/s (`hasDerivAt_affine`), and the inflection's kind is kept (`kind_affine`); S53's `closeContract_affine` is the contract's. **Not stated:** the rows for prominence and the gate, which wait on the prominence brief; total variation, widths, curvature and arc length. |
| S54e | `FeatureCounts.lean` | proved | As posed: MP-2 (2 and 2 peaks, mean 1), MP-2′ (1 and 1, mean 2) and SP-3 (the tents' widths) as curves of the carrier (`ofPoly`, `cornerCurve`, `tentCurve`), each of order 0, with the mean taken by `affineComb ½`. The tent's width lemmas are now exported from `BARS.lean` (`fwhm_tent_one`, `fwhm_tent_two`, `fwhm_tent_mean`), and SP-3 there uses them. |
| S51c | `CountUnconstrained.lean` | proved | As posed (`count_of_mean_unconstrained m n k`). The two curves are antiderivatives of sums of hats, so they are curves of the carrier of degree 2 and order 1; the statement quantifies over their evaluations. |

**Tolerances in `SplineExtrema.cs`.** The domain is [0, 1]. Interior knots within 1e-12 of an end are dropped, spans shorter than 1e-12 are skipped, and roots are accepted in a span's local coordinate u ∈ (1e-9, 1 − 1e-9), so the x side is relative to the window. The y side is absolute: a polynomial's leading coefficients below 1e-12 are dropped before root finding, the quadratic's leading coefficient below 1e-12 makes it linear, and Durand–Kerner stops at a step of 1e-14 and accepts an imaginary part below 1e-7. A curve multiplied by 1e-13 has every piece read as constant, and its candidates are only the knots and the ends. The contract `closeContract_affine` proves holds for a relative δ; the code meets it in x and not in y.

**Witnesses.**
- *S53:* |x| on [−1, 1], whose candidates are finite and include the break 0, with no strict maximum at 0; two candidates 0 and 1 reported as 0.01 and 0.98 at τ = 0.1, in order; x³ − x, at most two critical points; B0's hypothesis on |x|; Theorem 4.53's instance at the line x in 𝒮(𝒫₂; ∅), with equality Z = 1 = m + K − 1 (`zeroCount_ofPoly_X`).
- *S54:* ρ = ½ between c = 0 and h = 1; the falling line −x on [0, 1], one crossing at ℓ = −½ and above ℓ = −2 everywhere; x³ − x at 0 for a steepest point and x³ + x for a flattest; B7.2 with end values 1 and 3, B7.3 with 1 and −1, on width 2; −x² moved to 3 under x ↦ 3 + x/2 and y ↦ 2y + 1; x − ½ on [0, 1], one zero; the line x, variation one; x²/2 − x³/3 on [0, 1], with f′ = x(1 − x) and f″ = 1 − 2x, one steepest point and no flattest. S54e's statements are themselves witnesses.
- *S51c:* (m, n, k) = (0, 0, 3): two curves with no peaks whose mean has three.

**Gates:**
- `lean` on each file while drafting; `lake build` of `Enthymemata.BARS` and the five modules by name with the linter set: no warnings after fixes. The aggregate `Enthymemata` builds with the two new imports; its only warnings are the existing `sorry`s in `CumulativeField/Local.lean` and `Stability.lean`.
- `#print axioms` on all 93 declarations: only the three standard axioms.
- `scripts/verify-lean.ps1`'s procedure, with the list copy, on `6730f0ff` from a clean archive, building `Enthymemata.BARS` and the five modules by name: build exit 0, all 93 declarations on the three standard axioms, meta-CI `-NoBuild` PASS. A first run passed the module list as one string and built nothing; it is not counted.

**Follow-ups:**
- *Theorem 4.53's proof,* to discharge `Theorem453`: Rolle for continuous splines (Theorem 4.50) and Lemmas 4.51 and 4.52.
- *B8's remaining rows:* prominence and the gate once the prominence brief lands; total variation, widths, curvature and arc length.
- *B4.1 at a break,* with one-sided third derivatives.
- *The code's y-side tolerances* (`SplineExtrema.cs`) are absolute, so the code does not meet the affine-invariant contract in y. That is a code change, outside this chip.
- *Promotion review* of the five modules.

#### Methods

**S53, enumeration.**
- *O2.1.* On a window the pieces in force take finitely many values: the piece at a point left of every break inside the window, and the piece at each break. A piece that is not flat has a derivative with finitely many roots, so the interior roots are finitely many, and the breaks and the two ends add finitely many more.
- *O2.2.* At a local maximum x that is not a break, the curve agrees near x with the polynomial in force, so that polynomial has a local maximum at x and its derivative vanishes there (Fermat). A break is a candidate by definition, so no continuity is used.
- *O2.3.* Between consecutive candidates a and b there is no break, so one polynomial P is in force on (a, b) and P′ has no root there. P′ is continuous, so it has one sign on (a, b), and P is strictly monotone on (a, b). Order 0 makes the curve continuous at a and b, which extends the monotonicity to [a, b].
- *O2.4.* By O2.3 the curve is strictly monotone from the previous candidate to x and from x to the next. It has a strict local maximum at x exactly when it rises on the first stretch and falls on the second, that is, when f(x) exceeds both neighbours.
- *O2.5.* If |x̂ᵢ − xᵢ| ≤ δ and xᵢ₊₁ − xᵢ > 2δ, then x̂ᵢ ≤ xᵢ + δ < xᵢ₊₁ − δ ≤ x̂ᵢ₊₁. Under x ↦ αx + β with α > 0 the window's width and every gap scale by α, and so does δ = τ·(hi − lo), so the hypotheses and the conclusion are unchanged.
- *B1.6.* A nonzero polynomial of degree at most p − 1 has at most p − 1 roots (`card_roots'`), and its derivative at most p − 2.
- *Zero count.* Definition 4.45: at an isolated zero t, write each adjacent piece as (X − t)ᵏ·Q with Q(t) ≠ 0; the orders of vanishing from the two sides are l and r, α = max(l, r), and the sign change is read from the two cofactors' values at t. Definition 4.46 counts a maximal zero interval from a break as m plus the multiplicities of the knots strictly inside it, with the same parity correction when it is interior. Definition 4.47 sums them. A zero outside the breaks and the pieces' roots contributes nothing (`isolatedMult_eq_zero_of_notMem`), so the sum over that finite set is the whole count.
- *Under Theorem 4.53.* D₊f lies in the space of order m − 1 with multiplicities min(m − 1, μ b) (Theorem 4.49), so the premise bounds its zero count by m − 1 + K′ − 1. Each isolated zero contributes at least one, so the number of distinct isolated zeros is at most the count. For a cubic with k simple knots, D₊f has order 3 and K = k, which gives k + 2.
- *B1.7.* A2 makes `derivCurve` a curve of the carrier, of degree one less and order one less, so O2.1 to O2.4 and B1.6 apply to it as stated.
- *B0.* On a cubic, f″ has degree at most 1 on each span. An affine function is strictly monotone or constant on an interval, so it has no strict local extremum inside one, and a strict local maximum of f″ must sit where the polynomial in force changes: at a break.

**S54, features.**
- *B2.5.* ℓ − c = (1 − ρ)(h − c) > 0 and h − ℓ = ρ(h − c) > 0. Between adjacent candidates y < z the curve is strictly monotone (O2.3); f(y) > ℓ ≥ f(z) rules out a rise, so it falls. The intermediate value theorem gives a crossing in [y, z], and strict monotonicity makes it unique.
- *B2.6.* The candidates in [u, v] are finitely many, and every point of [u, v] lies between two consecutive ones. The curve is monotone there, so its value is at least the smaller of the two candidate values, which exceeds ℓ.
- *B4.1.* At x with P″(x) = 0, P′ has a critical point, and P‴(x) is its second derivative. If P′(x)·P‴(x) < 0 with P′(x) > 0, then P‴(x) < 0 and P′ has a strict local maximum at x by the second-derivative test; near x, P′ > 0 by continuity, so |P′| = P′ has the same maximum. With P′(x) < 0 and P‴(x) > 0, P′ has a local minimum and |P′| = −P′ a maximum. The flattest case is the same with the inequalities reversed. On the carrier, away from the breaks the derivative curve agrees near x with the piece's derivative.
- *B4.3, the counting lemma.* Let φ be strictly monotone on each closed stretch between consecutive points of a finite Z ⊂ (a, b). Then Σ_{z∈Z}([z is a local maximum] − [z is a local minimum]) equals [φ rises on the first stretch] − [φ rises on the last]. Induct on Z by adding its largest point c. The stretch ending at c is the last stretch of the smaller set, and the induction hypothesis covers [a, c]. At c, the stretches on either side rise or fall: rise then fall gives a maximum, fall then rise a minimum, and two of the same kind give neither, because φ is strictly monotone through c. In each of the four cases the change on the left equals the change on the right.
- *B4.3 on the carrier.* f′ is continuous and nonzero on (a, b), so by the intermediate value theorem it has one sign there; replace it by −f′ if negative, so that ψ = |f′| on (a, b), ψ(a) = ψ(b) = 0 and ψ > 0 between. Let Z be the zeros of ψ′ in (a, b), finite by hypothesis. On a stretch with no point of Z, ψ is injective (two equal values would give a zero of ψ′ between them, by Rolle) and continuous, so it is strictly monotone. Rolle on [a, b] makes Z nonempty. The first stretch rises from ψ(a) = 0 and the last falls to ψ(b) = 0, so the lemma gives one more maximum than minimum. Every local extremum of ψ in (a, b) is a zero of ψ′ (Fermat), so the extrema in (a, b) are those in Z. Local extrema of |f′| and ψ agree on the open interval.
- *A7 and B4.4.* On a span [t, t′] with no break, a curve of degree at most 1 and order 0 is the chord g(x)(t′ − t) = (t′ − x)g(t) + (x − t)g(t′). It is nonnegative on the span exactly when both end values are. With nonzero end values v, v′ it vanishes inside exactly at x₀ = (t′v − tv′)/(v − v′), which lies in (t, t′) exactly when vv′ < 0; when vv′ > 0 the chord is a positive combination of two values of one sign. Summing over the spans of a sorted sequence counts the sign changes. For a cubic with simple knots f″ is such a curve (A2 twice). If f″ ≥ 0 at every break of a sorted sequence covering a stretch, it is nonnegative on every span, hence on the stretch, and f is convex there by the second-derivative criterion.
- *B7.1.* Split the variation at the last interior candidate (`eVariationOn.Icc_add_Icc`) and induct on the number of stretches. On a stretch where the curve is strictly monotone, the variation is the absolute difference of the end values: at least that by definition, at most that because a monotone function's variation is its increment.
- *B7.2, B7.3.* With f″(t) = a + kt, k = (b − a)/h, the antiderivative of (a + kt)² is a²t + akt² + k²t³/3, which gives h(a² + ab + b²)/3 at t = h. When a and b share a sign, |f″| is ±f″ and its integral is h(a + b)/2 up to sign. Otherwise f″ vanishes at t₀ = −a/k ∈ (0, h); splitting there, the two triangles have areas t₀|a|/2 and (h − t₀)|b|/2, whose sum is h(a² + b²)/(2(|a| + |b|)).
- *B8.* x ↦ x₀ + s·u is a homeomorphism and y ↦ Ay + B is strictly increasing, so a neighbourhood of u where F ≤ F(u) maps to one of x₀ + su where g ≤ g(x₀ + su), and back. The chain rule gives g′ = (A/s)·f′ and g‴ = (A/s³)·f‴, so g′·g‴ = (A²/s⁴)·f′·f‴ has the same sign.
- *S54e.* `ofPoly P` is the polynomial as a curve with no breaks, `cornerCurve c` is −|x − c| + x²/4 with one break at c, and `tentCurve w` is the tent of half-base w with breaks at −w, 0 and w. Each evaluates to S46's function, so S46's counts and widths transfer. The mean of two curves is `affineComb ½`, which evaluates to the pointwise mean.

**S51c, any three counts.**
- *Hats.* The hat at j is max(0, 1 − |x − j|), a curve with breaks j − 1, j, j + 1. A sum L = Σ_{i<N} vᵢ·hatᵢ takes the value vⱼ at the node j and is the chord of vⱼ and vⱼ₊₁ on [j, j + 1]. Its antiderivative F is a curve of degree 2 and order 1 with F′ = L.
- *Counting the maxima of F.* Take every node value nonzero. A local maximum x of F in [0, N − 1] has L(x) = 0, so x is not a node; it lies in some (j, j + 1), where the chord vanishes only if vⱼvⱼ₊₁ < 0, at zⱼ = j + vⱼ/(vⱼ − vⱼ₊₁). The chord has the sign of vⱼ before zⱼ and of vⱼ₊₁ after it, so F rises then falls through zⱼ exactly when vⱼ > 0 > vⱼ₊₁; with vⱼ < 0, F falls into zⱼ and has no maximum there. The maxima are therefore the zⱼ over the + → − changes, distinct because each lies in its own span.
- *Linearity.* The mean of two such antiderivatives has derivative (L_f + L_g)/2, the hat sum of the averaged nodes, so its maxima are read from the averaged sequence in the same way.
- *The layout.* N = 2k + 2m + 2n + 2 nodes. In the first 2k nodes f has 3 and g alternates −4, −2, so the mean alternates −½, ½ and changes from + to − k times, while f is positive and g negative. A separator node follows. In the next 2m nodes f alternates −3, 3 and g is −10, so f changes m times and the mean stays negative. In the last 2n nodes g alternates 1, −1 and f is 3, so g changes n times and the mean stays positive. Filtering the node pairs by the + → − condition gives images of `range k`, `range m` and `range n` under injective maps.

### 2026-11-24 — Stage 5: S55, S58 proved, none false as posed

**Landed:** `711097e1` (S55, S58, the BAMRS note's rows) and the commit that adds this entry with S58c's witness.

**Per statement.** Every declaration prints only `propext`, `Classical.choice` and `Quot.sound` (25 declarations; the list is `artifacts/free-knot-spline/axioms-stage5.lean`). The two modules are PROOF-CLOSED, in namespace `BAMRS` under `lean/Enthymemata/BAMRS/`: `SurfaceCarrier.lean` (S55) and `StratifiedCandidates.lean` (S58). `BassIntegrals.lean` and `tensorExpansion` are unchanged.

| | Module | Status | Changes from the posed form, and why |
|---|---|---|---|
| S55a | `BAMRS/SurfaceCarrier.lean` | proved | As posed, over finite index sets (`sum_exchange`). **The surface carrier,** at the steer: `BoxSurface d κ` is a break set per axis, a factor family per axis, and the terms and coefficients in force at each point, the same at any two points on the same side of every break. Cells are half-open on the right in every axis, as the curve carrier's spans are. A cell's data is the pair (terms, coefficients) of `tensorExpansion`, so BASS's expansion is `cellExpansion` with Legendre factors on every axis; that lemma is left to a module that may import `BassIntegrals.lean`. |
| S55b | `BAMRS/SurfaceCarrier.lean` | proved | **Any axis of any `d`**, the two-variable case included (`restrictAxis`, `restrictAxis_eval`). The degree assumes every factor of that axis in force has degree at most `p` (`restrictAxis_degreeLE`). |
| S55c | `BAMRS/SurfaceCarrier.lean` | proved | **Equal to the surface off the merged breaks, and everywhere when the direction has no negative coordinate** (`restrictLine_eval_of_notMem`, `restrictLine_eval_of_nonneg`). Along a direction with a negative coordinate the line leaves a cell through the cell's closed side, so at such a break the cell in force at the point and the one just past it differ. The curve takes the one just past, as its own spans require; the two values agree when the surface is continuous across that edge, which the carrier does not assume. The degree is at most `Σ p j`, 6 for a bicubic (`restrictLine_degreeLE`). |
| S55d | `BAMRS/SurfaceCarrier.lean` | proved | As posed, along any axis (`contrast`). |
| S55e | `BAMRS/SurfaceCarrier.lean` | proved | **With explicit intervals** (`argmax_jump`): for θ > 0 the maximum over [−2, 2] is at 2 and nowhere else; for θ ∈ (−½, 0) every point outside [−3/2, −½] is below the value at −1, so every maximiser lies there; at θ = 0 the two tie at 2. |
| S58a | `BAMRS/StratifiedCandidates.lean` | proved | **Relative to a domain box whose ends are breaks,** as S56b, and for any `d`: at a local maximum the derivative of the polynomial in force along every axis whose coordinate is off a break vanishes (`axisDeriv_eq_zero`). In two variables that is the three strata (`localMax_strata`). |
| S58b | `BAMRS/StratifiedCandidates.lean` | proved | **The cells' hypothesis is taken for the box at once:** finitely many interior critical points in all, the same as each of the finitely many cells holding finitely many. "No edge restriction is flat": along each line through an edge, the pieces of the restriction have a nonzero derivative inside the window (`candidates_finite`). The failing case: `−(u − v)²` has a local maximum at every point of the diagonal (`diagonal_maxima_infinite`). |
| S58c | `BAMRS/StratifiedCandidates.lean` | proved | **For any cover and any certificate** (`enclosure`). S50c's `no_zero_on_cell` and `bernsteinForm₂_ne_zero`, applied to a partial derivative, are such certificates; their composition with a cell's Bernstein form needs the change of basis from a tensor expansion to Bernstein coefficients, which is not stated. |

**Witnesses.**
- *S55:* x₀x₁ as one cell with breaks ±1: its restriction along axis 0 has degree at most 1, along the diagonal it is t² of degree at most 2, and the contrast between x₀ = 1 and x₀ = −1 along axis 1. S55e is concrete.
- *S58:* x₀ + x₁ on [−1, 1]², whose maximum is the vertex (1, 1), with no flat edge restriction and no interior critical point, so its candidate set is finite; −(u − v)² for the failing hypothesis; the single cell `univ` for the enclosure.

**Gates:**
- `lean` on each file while drafting; `lake build` of the two modules by name with the linter set: no warnings after fixes. The aggregate `Enthymemata.lean` imports them.
- `#print axioms` on all 25 declarations: only the three standard axioms.
- `scripts/verify-lean.ps1`'s procedure, with the list copy, on `711097e1` from a clean archive, building the two modules by name: build exit 0, all 25 declarations on the three standard axioms, meta-CI `-NoBuild` PASS. S58c's witness, added after, builds with no warnings.

**Follow-ups:**
- *`tensorExpansion` as an instance* of `cellExpansion`, by one lemma in a module that imports `BassIntegrals.lean`.
- *Continuity of a surface* across its edges, an agreement order for `BoxSurface`. With it S55c's restriction equals the surface everywhere for every direction.
- *A cell's Bernstein coefficients* from its tensor expansion, to make S50c's certificate a concrete instance of S58c.
- *Promotion review* of the two modules.

#### Methods

**S55, the carrier and its restrictions.**
- *The carrier.* A point's cell is fixed by which side of every break each coordinate lies on, with a coordinate equal to a break counted on its right. Two points on the same side of every break share terms and coefficients.
- *Along an axis.* Fix every coordinate but the i-th. Each term of the cell's expansion is then a constant, the product of the other axes' factors at their fixed coordinates, times the i-th factor, so the cell's value is a polynomial in the i-th coordinate. Moving that coordinate without crossing a break of axis i keeps every coordinate on the same side of every break, so the polynomial changes only at axis i's breaks, and with the right-closed convention the restriction is a curve of the carrier. Its degree is at most the largest degree of axis i's factors in force.
- *Along a line.* On t ↦ y + t·w, coordinate j meets a break c of its axis at t = (c − y_j)/w_j when w_j ≠ 0; these values are the merged breaks. Between two merged breaks every coordinate stays on one side of every break, since y_j + t·w_j − c = w_j(t − τ) keeps its sign while t does not pass τ. Each term becomes a product of the factors composed with the affine maps t ↦ y_j + t·w_j, a polynomial in t of degree at most the sum of the factors' degrees. The cell used at t is the one at a parameter just past t, before the next merged break, so the pieces change only at merged breaks and at a break the right piece is in force. Off the merged breaks that cell is the one at t itself. When no coordinate of w is negative, a coordinate equal to a break at t stays at or above it just past t, so the cells agree at the breaks too.
- *Contrast.* The two parallel restrictions are curves on the same breaks, and their difference is one on the union, the same set.
- *The argmax jump.* f_θ(2) − f_θ(T) = (T + 1)²(2 − T) + θ(2 − T), positive for T < 2 when θ > 0. f_θ(−1) − f_θ(T) = (T + 1)²(2 − T) − θ(1 + T). For T > −½ both terms are positive when θ < 0. For T < −3/2 the first exceeds (¼)(7/2) = 7/8 and the second is at least −½ when θ > −½ and T ≥ −2.

**S58, the stratified candidates.**
- *Local maxima.* If the coordinate y_j is off the breaks of axis j, it lies strictly inside the box's side, whose ends are breaks, so moving it slightly keeps the point in the box. The restriction along axis j then has a local maximum at y_j. Off a break the restriction agrees near y_j with the polynomial in force, whose derivative therefore vanishes there. In two variables, sorting by which coordinates are on breaks gives the three strata.
- *Finiteness.* Vertices are pairs of breaks. A point of an edge, its other coordinate at a break b, has its free coordinate among the candidates of the restriction through b (S53's candidate set on the window), which are finitely many when no piece of that restriction is flat (O2.1). There are finitely many breaks b. The interior points are finite by hypothesis. On −(u − v)² every point of the diagonal attains the global maximum 0, and the diagonal is infinite.
- *Enclosure.* A critical point lies in some cell of the cover. That cell cannot be discarded, since a discarded cell holds no critical point.

### 2026-11-24 — Stage 6: S66 restated beside the old forms, the band proved under the B-spline premise

**Landed:** `22832b22` (S66, the bridge premise, the theory brief's D1 status), `9622286f` (a nonempty domain for the axiom, found in the closing review) and the commit that adds this entry.

**Per statement.** The module is `lean/Enthymemata/StabilityOnDomain.lean`, namespace `Spc.Stability.OnDomain`, beside `Stability.lean`, whose declarations are unchanged. It has no `sorry`. It **restates an axiom**, as `Stability.lean` does, and **takes a semantic review before it replaces the old forms.** Of its 9 theorems, `band_le` and the four witnesses' lemmas print only the three standard axioms; `peak_stability`, `stability_event_subset_on`, `confidence_pushforward_on` and `peak_stability_of_coeffs` also rest on the new axioms `DgmOn` and `diagram_stability_on` (the list is `artifacts/free-knot-spline/axioms-stage6.lean`).

| | Status | Changes from the posed form, and why |
|---|---|---|
| S66a | stated (axiom) | `DgmOn` takes a function on any domain type with a topology. It is an axiom, as the old `Dgm` is, because `PersistenceDiagram` is still opaque. A curve on a window is `curveOn f lo hi`, a surface on a box is `surfaceOn F L U`. |
| S66b | stated (axiom) | `diagram_stability_on` assumes both functions tame (`Tame`, an opaque predicate until the diagram has a definition) and **the domain nonempty**: on an empty domain the bound below would hold for every ε, negative ones included, and the axiom would claim a distance below every real. **The sup over the domain is a uniform bound** `∀ x, |f x − g x| ≤ ε`, not an opaque `supNorm`, so a band discharges it directly and an unbounded difference makes no claim. |
| S66c | proved | `peakDgm f` is `DgmOn (−f)`: the readout's peaks are superlevel sets, the sublevel sets of `−f`. `peak_stability`. |
| S66d | proved | `stability_event_subset_on`, `confidence_pushforward_on`. The draw's tameness is part of the band event. |
| Bridge | proved under the premise | `BasisPremise` carries the B-spline facts as one premise: nonnegative and summing to one on the window, each supported between two knots, each a polynomial of degree at most `deg` on every span as a curve of the carrier. Under it a coefficient band of width ε bounds the difference of the curves by ε (`band_le`, S50a and A6), which closes the chain to the bottleneck ball on a window with lo ≤ hi (`peak_stability_of_coeffs`). The surface band on merged cells is not stated: it needs the tensor-product form of the premise. |

**Witnesses.**
- *The premise:* a one-cell indicator basis of degree 0 on [0, 1] (`indicatorBasis_premise`), and two hats of `Lemmas/Spline/` on the knots −1, 0, 1, 2 (`hatBasis_premise`), each equal on the window to the carrier's `hatAt`.
- *The band:* on the two hats, coefficients (1, 2) and (1, 5/2) give curves within ½.
- *S66a:* `DgmOn` applies to a curve on a window and to a `BoxSurface` on a box.
- *Tameness* is opaque, so its satisfiability cannot be exhibited until the diagram is defined; this is the status of the old axiom too.

**Gates:**
- `lean` on the file while drafting; `lake build Enthymemata.StabilityOnDomain` with the linter set: no warnings in the module. The build prints `Stability.lean`'s existing `sorry` (`landscape_stable`), a dependency left as it is.
- `#print axioms` on all 9 theorems, as above.
- `scripts/verify-lean.ps1`'s procedure, with the list copy, on `9622286f` from a clean archive, building the module by name: build exit 0, its only warning `Stability.lean`'s existing `sorry`, all 9 theorems printed, meta-CI `-NoBuild` PASS. A run on `22832b22`, before the nonempty fix, passed the same gates.

**Owed next, in one closers commit at the supervising session's request:** Theorem 4.53's bound checked on two curves with an interval zero, with "Theorem453 at order 1" named as a follow-up; and closers 1 to 7 (the code's count on lists, S69 for the pair in one statement, S73's mirror, S73 with S48b, S67 under weak monotonicity, S58c's certificate on a cell, and an agreement order on `BoxSurface`).

**Follow-ups:**
- *Semantic review* of the restated axiom, then replacement of the old forms.
- *The surface band:* a tensor-product `BasisPremise` on merged cells, with S50a's bound on products of weights.
- *Discharging the premise* for the clamped B-spline basis needs the Cox–de Boor recursion, a later brief.
- *Tameness:* once the diagram is defined, S53's finiteness discharges it for a curve.

#### Methods

**S66.**
- *Peaks.* |(−f)(x) − (−g)(x)| = |f(x) − g(x)|, so the sublevel axiom applied to −f and −g bounds the peak diagrams' distance by the same ε.
- *Events.* A tame draw within ε of the fitted curve everywhere is, by the axiom, within ε in bottleneck distance, so the band event lies inside the ball event and measure monotonicity carries its mass across.
- *The band.* Σβᵢ Bᵢ(x) − Σγᵢ Bᵢ(x) = Σ Bᵢ(x)(βᵢ − γᵢ), a combination with nonnegative weights summing to one, so its absolute value is at most the largest |βᵢ − γᵢ| (S50a).
- *The witnesses.* The indicator is 1 on [0, 1], so it sums to one there and is the constant curve 1. The two hats are 1 − x and x on [0, 1], each zero outside a window of width 2 around its peak, and each the carrier's `hatAt` there, whose pieces have degree at most 1.

### 2026-11-24 — Closers: Theorem 4.53 on interval zeros, and the eight closers after stage 6

**Landed:** `8e971019` (Theorem 4.53's bound on two interval zeros), `d1f6e561` (closers 1, 2, 5), `d22f632b` (closers 3, 4), `0c7d3db6` (closer 6), `74dfa1c1` (closer 7), `8e26b699` (witnesses for closers 1 and 2), `c6cfd288` (closer 8), and the commit that adds this entry. Each closer was small. They are five commits rather than one, so each stayed checkable as it landed.

**Per statement.** The six touched modules hold 228 declarations: 211 print `propext`, `Classical.choice` and `Quot.sound`, 13 a subset of them, and 4 none (the list is `artifacts/free-knot-spline/axioms-closers.lean`). No module gained a `sorry` or an axiom.

| | Module | Status | What it states |
|---|---|---|---|
| Theorem 4.53, end interval | `Spline/ZeroCount.lean` | proved | `plusCurve m`, the plus function x₊^(m−1) with one simple knot at 0, lies in the space of order m (`plusCurve_inSpace`, m ≥ 1). Its zero interval (−∞, 0) is an end interval and counts m, the only part of Z, so Z = m = m + K − 1 (`plusCurve_zeroCount`, every m). |
| Theorem 4.53, interior interval | `Spline/ZeroCount.lean` | proved | `gapCurve`, the piecewise constant 1, 0, 1 with breaks 0 and 1, lies in the space of order 1 with two simple knots (`gapCurve_inSpace`). Its zero interval [0, 1) is interior, between pieces of one sign, so the parity rule adds one to m: Z = 2 = m + K − 1 (`gapCurve_zeroCount`). **Neither instance contradicts the bound; both are equalities**, so the end-interval rule and the interior parity rule are each exercised at the bound. |
| Closer 1 | `BARS/Prominence.lean` | proved | `significantPeakCount_eventually_eq`: at a regular list of positive range where no strict local maximum's coded prominence (both ends cut inside, both closed at an end, `cutSetAt`) equals the gate times the range, the code's `SignificantPeakCount` is locally constant. With `eventually_sameOrder`, `sameOrder_injective`, `isPeak_iff_of_sameOrder`. |
| Closer 2 | `PathPersistence.lean` | proved | `relative_barcode_eq_scan`: for any reduction of the relative matrix and a vertex outside E, the vertex dies in the pair exactly when some side binds, and its killer's level is the death level. |
| Closer 3 | `BARS/Prominence.lean` | proved | **Through reversal.** `insertPairFall f k v p` is the rising-step insertion into the reversed list, reversed: v at k + 1 and p at k + 2 (`insertPairFall_v`, `insertPairFall_p`), the old values shifted by `shiftFall` (`insertPairFall_shift`, `val_shiftFall`). With f_{k+1} < v < p < f_k the new peak dies at v (`deathLevel_newPeak_fall`) and every old vertex keeps its death level (`deathLevel_insert_fall`), under every E carried through the two reversals. `deathLevel_rev` is the reversal lemma S72 used inside `prominence_rev`. |
| Closer 4 | `BARS/Prominence.lean` | proved | `gatedCount_insert_cubic`: for a cubic piece with A > 0 and Δ > 0, the peak and valley are its values at its two critical points; their difference is Δ√Δ/(6A²) (S48's `cubicOf_root_gap`), and the gated count is unchanged while that is below the gate. |
| Closer 5 | `Spline/SuperlevelRuns.lean` | proved | `superlevel_segment_iff` and `superlevel_mem_run` take `MonotoneOn ∨ AntitoneOn` on each span, so a flat piece with its breaks as listed points is admitted. The proofs carried with the rename. The carrier form's `hgap` is unchanged. |
| Closer 6 | `BAMRS/StratifiedCandidates.lean` | proved | `no_zero_on_cell₂` carries `bernsteinForm₂_ne_zero` to a cell [c₀, d₀] × [c₁, d₁], as `no_zero_on_cell` does in one variable. `enclosure_bernstein`: with the cells covering the box and F on each the tensor Bernstein form of its coefficients, discarding the cells whose coefficients share a strict sign leaves cells holding every zero of F; for F a partial derivative, every interior critical point. |
| Closer 8 | `StabilityOnDomain.lean`, the theory brief | docstrings and rows only | From the semantic review of S66. `Tame`'s docstring says it stands for the Main Theorem's whole hypothesis set (a triangulable domain, continuity, finitely many homological critical values, finite-dimensional sublevel homology in every degree, ℤ/2 coefficients), and the axiom cites Cohen-Steiner, Edelsbrunner and Harer (2007). `peakDgm`'s says it is the both-closed barcode, the global maximum's class never dying, so it covers neither a cut end nor the code's value at an end maximum. The module header and D1's row say no theorem applies to a concrete curve while `Tame` is opaque. The theory brief's row for the paper reads against the source. No axiom or theorem changed. |
| Closer 7 | `BAMRS/SurfaceCarrier.lean` | proved, **a closer and not a stage** | `AgreeAxis i r`: across each break of axis i, the polynomials in force along the axis agree to order r, whatever the other coordinates. Under it every restriction along the axis is a curve of order r (`restrictAxis_agreeOrder`), which is the consequence Tier 1 needs. A continuous surface agrees to order 0 along every axis (`agreeAxis_zero_of_continuous`), and its restriction to any line equals it at every parameter, in every direction (`restrictLine_eval_of_continuous`). |

**Witnesses.**
- *Theorem 4.53:* the two curves above are themselves the instances.
- *Closer 1:* near (0, 10, 9) at the gate 1/20 the code's count is constant: its one peak has prominence 1, not ½.
- *Closer 2:* a reduction of the relative matrix exists for (0, 10, 9) under any E, from the foundation's quotient complex and `exists_gradedReduction`.
- *Closer 3:* (3, 0) with 1, 2 inserted: the peak 2 dies at 1, under every E.
- *Closer 4:* the cubic 3/2 − u + u³/3 (A = 1, B = 0, C = −1, Δ = 4) has critical values 13/6 and 5/6 inside the step (0, 3), a gap 4/3 below the gate ½ × 3, and the count is unchanged.
- *Closer 5:* the line x on [0, 1], as before.
- *Closer 6:* y₀ − 3/4 on the cells [0, ½] × [0, 1] and [½, 1] × [0, 1]: the left cell's coefficients −3/4, −1/4 are all negative and it is discarded; the zero (3/4, 0) lies in the right cell, kept.
- *Closer 7:* x₀x₁, continuous, so its axis restrictions are curves of order 0 and its line restrictions are exact.

**Gates:**
- `lean` on each file while drafting; `lake build` of the six modules by name with the linter set: no warnings.
- `#print axioms` on all 228 declarations, as above.
- `scripts/verify-lean.ps1`'s procedure, with the list copy, on `74dfa1c1` from a clean archive, building the six modules by name: build exit 0 with no warnings, all 228 declarations printed, meta-CI `-NoBuild` PASS. `8e26b699` (two witnesses) and `c6cfd288` (docstrings and rows) came after it and build with no warnings in the module's own `lake build`.

**Follow-ups:**
- *Stability for a cut set,* first: the decided default reads peaks with the ends cut, a statement about a pair, which the restated axiom does not cover. It needs its own source or a proof on lists.
- *Theorem 4.53 at order 1,* Schumaker's base case: a nonzero piecewise constant with K knots has at most K zeros counted by Definition 4.47. It needs no Rolle step, as the hat basis's `h461_hat` needs none, and it would close the premise's first case.
- *Closer 2's witness* as a concrete relative reduction, if a statement comes to need one written out.
- *The change of basis* from a cell's tensor expansion to Bernstein coefficients, so `enclosure_bernstein` applies to a `BoxSurface` directly.
- *Agreement of order r ≥ 1 from smoothness:* `AgreeAxis` is posed at the cells; a differentiable surface's order-r agreement is not derived.

#### Methods

**Theorem 4.53 on interval zeros.** For the plus function, a point right of 0 has the same nonzero piece x^(m−1) on both sides with no root there, so its isolated multiplicity is 0: the sign test multiplies a cofactor by itself and is never negative, and the order of vanishing is 0, which is even. 0 and the points left of it have a zero piece on one side. No break has a nonzero piece on its left and a zero piece at it, so there is no interior interval. The end interval runs to the first break with a nonzero piece, 0, with no knot before it, and counts m. For the piecewise constant 1, 0, 1, the same argument removes every isolated zero. The one interior interval starts at 0, with 1 just left, and ends at 1, with 1 at it, so no knot lies strictly inside. Its count m + 0 = 1 is odd, and the signs on its two sides agree, so the parity rule adds one.

**Closer 1.** Near a regular list the order type is constant, so the strict local maxima are the same, and the coded prominence at each is a fixed difference of two coordinates under its convention. Near f the range stays positive and each gate inequality keeps its strict sign, so the code's set, and its size, do not change.

**Closer 2.** The relative matrix's lows outside the cut vertices are the absolute ones (`relative_barcode`). By S69, a vertex outside E is killed exactly when a side binds, at its death level. Every edge lies outside the cut set, so each absolute low has a relative counterpart.

**Closer 3.** Reversal maps the right scan of i to the left scan of n − i, swaps the cut ends and keeps the greatest binding floor. Reversing a falling step makes it rising, the inserted v, p read as p, v, and rising-step insertion followed by reversal places v at k + 1 and p at k + 2. The death levels follow from S73's two results under the two reversals.

**Closer 4.** For A > 0 the left critical point of the cubic is its maximum and the right its minimum. S48b gives their values' difference as Δ√Δ/(6A|A|) = Δ√Δ/(6A²), positive for Δ > 0, so the pair is a peak over a valley and S73's count applies with p − v below the gate.

**Closer 5.** On a span where F is monotone, weakly or strictly, F is at least the smaller of its end values; that was the only property S67's proofs used.

**Closer 6.** On a cell, map [0, 1]² affinely onto [c₀, d₀] × [c₁, d₁]. A point of the cell is the image of its cell parameters, where F equals the tensor Bernstein form, a convex combination of the coefficients, so it has their common strict sign. A discarded cell holds no zero, and the cover puts each zero in a kept cell.

**Closer 7.** For a point y with x < yᵢ and no break of axis i in (x, yᵢ], the restriction through y has the pieces at x and at yᵢ in force on either side of yᵢ, so its agreement of order r at yᵢ is `AgreeAxis i r` at y. On a continuous surface, the polynomial in force just left of yᵢ equals the surface on (x, yᵢ); both are continuous, so they agree on the closure, at yᵢ. Along a line, the curve's piece at t equals the surface on (t, probe t], where no merged break falls; continuity carries the equality to t.
