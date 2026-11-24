
## Lean

Posed on 2026-11-24 as statements S46 to S66 in the [free-knot spline statements brief](../../../lean/free-knot-spline-statements-brief.md), which is the working record; this slice is its source. That brief's check found two things out of date here: the Kronecker identity is proved (S5, `lean/Lemmas/BamrsKroneckerGram.lean`), and the curve and sampler items overlap the [BARS theory brief](../../../../lean/Protolemmata/BARS/bars-theory-brief.md), which this slice does not cite.

Everything here is at the protolemma stage: candidate statements, none compiled. Their home, once worked, is a note under `lean/Protolemmata/` beside the BARS ones.

**Where the estate stands.**
- `lean/Enthymemata/BARS.lean` holds the first statements of MP-1, MP-2 and SP-1 to SP-3, with six open proofs.
- `lean/Protolemmata/BARS/BARS.v2.lean.md` repairs them:
  - MP-1 loses its interval, which blocked `finite_local_max` at the endpoints.
  - SP-2 gains its antitone dual, and a peak's width becomes the difference of the two bracket roots. `levelWidth` is read as occupancy above a level.
  - SP-3 splits into `levelWidth_not_affine`, which two constants witness, and a version whose level is tied to each curve.
  - MP-2′ joins MP-2 as the overcount witness, so the count has no signed bound under averaging.
  - Its header names what keeps it from compiling: a renamed root-finiteness lemma, now `Polynomial.finite_setOf_isRoot`, and two measure rewrites.
- `lean/Protolemmata/BARS/spc-bars-readout-obligations.md` owns the gap to `SplineExtrema` as O1 to O3. Its discharge sequence is: the revised scaffolding and O1; a piecewise-polynomial carrier and O2; the branch and merge-level carrier; the readout specification; the witnesses restricted to the carrier; the posterior measure carrier.
- `lean/Protolemmata/BARS/Fable5-BARS-revisions.md` adds a general pair: the raw count is unstable under a small perturbation, and the thresholded count is stable. It places the stable half downstream of `Stability.lean`, and moves MP-3 into merge-tree definitions on a connected-components foundation. The active stages hold no such module yet, and `Stability.lean` still takes curves on ℝ with no tameness hypothesis.
- O1 restates `argmax_in_closed_form_set`, and records that the old `argmax_expectation_noncommute` sketch does not state its inequality. A witness that does: f = −a(x − p)² and g = −b(x − q)² have a mean whose argmax is (ap + bq)/(a + b), which differs from (p + q)/2 whenever a ≠ b and p ≠ q.
- On the sampler side, `lean/Enthymemata/BassStructureChain.lean` has SC-1 with no open proof: `mhRatio_mul_swap`, `not_isMhPair_of_mul_ne_one` and `mh_detailed_balance`.
- `lean/Enthymemata/BassIntegrals.lean` has a d-variable `tensorExpansion` with `tensorPartial` and `hasDerivAt_tensorExpansion`, fixed to Legendre factors.

**Order.** Landing the revised draft comes first, and new statements are written against it. They join the ledger's sequence and add no step ahead of it. BAMRS changes what the second step's carrier has to be.

**The carrier.** Polynomial pieces on a finite break set, with continuity as a hypothesis.
- It is closed under each operation the readouts use: differentiation, the restriction of a tensor product to a line, and the difference of two draws on their merged breaks.
- It matches Tier 1's piecewise-polynomial reader, which needs breakpoints, an evaluator and a degree.
- The B-spline coefficient form is a later bridge onto it. Partition of unity and the numerical contract belong to that bridge.
- A surface is one polynomial per cell of a box partition. `tensorExpansion` shows the pattern over `Fin d → ℝ`. Opening its factor family past Legendre would give BASS and BAMRS one tensor carrier; that is a candidate, not a decision.

**Four statements that shape a contract.** These are worth stating before the code exists, and proving after.
1. *Maxima are strict.* A function affine in each coordinate attains its maximum over a box at a vertex, by induction on the coordinates. So the strict local maxima of a degree-1 surface are lattice vertices. Weak maxima can fill a line, which is why the predicate is strict, as O3 already asks for curves.
2. *The ridge readout is a peak set at each θ.* The argmax ridge jumps where two ridges exchange dominance, so the pooled object is MP-4's peak set, read at each θ.
3. *Tier 3's enclosure is one-sided.* No critical point lies outside the returned boxes. That a box holds exactly one is a separate claim.
4. *Gate and fold are two readouts.* The fold statements below give each its coordinate.

**Curve features.**
- *The derivative ladder is by instantiation.* MP-1 and SP-1 hold for any polynomial, so steepest slopes and inflections are those statements at `derivative p`. What is owed is that the carrier is closed under differentiation. O2 already takes every knot as a candidate, which covers the lower smoothness of f′ and f″. An inflection is a sign change of f″, and a span with f″ ≡ 0 is the degenerate case, as the flat span is for peaks.
- *The fold on a cubic span.* For f′(u) = Au² + Bu + C with A ≠ 0: a critical pair exists exactly when Δ > 0; its two values differ by Δ^(3/2)/(6A²); and for Δ < 0 the least |f′| is |Δ|/(4|A|). Mathlib's `discrim` and `quadratic_eq_zero_iff` carry the first part.
- *The fold leaves the gated count alone.* The newborn pair's prominence is that difference of values, which starts at zero. So the pair fails any positive gate until Δ^(3/2)/(6A²) reaches it. MP-3's event (a) is then a jump of the raw count, and the gated count jumps only on the threshold set. In general this is the thresholded-count stability that the revisions note places downstream of `Stability.lean`; here it has a closed form. Read against `SignificantPeaks` and `ValleyFloor`, it holds for a pair born on a monotone stretch. Peaks of equal height are a tie convention there.
- *Monotone is a sign condition.* f′ ≥ 0 on [a, b] gives a nondecreasing f, by Mathlib's `monotoneOn_of_deriv_nonneg`. (T − ½)³ witnesses that having no interior critical point is sufficient and not necessary.

**Surfaces.**
- *Restriction.* Σⱼ Σₗ βⱼₗ Bⱼ(x) Cₗ(θ) = Σⱼ (Σₗ βⱼₗ Cₗ(θ)) Bⱼ(x) for any two families of functions. It is an exchange of sums and needs no spline theory. It reduces Tier 1's exactness to O1 and O2.
- *The ridge in closed form.* On a bicubic cell ∂_T f = A(θ)u² + B(θ)u + C(θ) with cubic coefficients. The ridge branches are the quadratic formula in θ, and the candidate folds are the roots of Δ(θ), of degree at most 6. Where Δ > 0 the ridge's slope is −∂_θ∂_T f / ∂²_T f. The regularity that slope needs is Δ ≠ 0.
- *Which roots are folds.* With A ≠ 0 and Δ = 0, Δ′ = −4A·∂_θ∂_T f at the double root: an identity in A, B, C and their derivatives. So a simple root of Δ is a transversal fold, and the pair exists on exactly the side where Δ > 0. The witness that a root need not be a fold is (T − ½)² − (θ − ½)²: its Δ = 4(θ − ½)² has a double root, and two stationary points stand on both sides of it.
- *The bilinear saddle.* The interior critical point of a + bx + cy + dxy with d ≠ 0 is a saddle.
- *The convex-hull bound.* Nonnegative weights that sum to one keep a combination between its least and its greatest coefficient. It has two uses:
  - With Mathlib's `bernstein_nonneg` and `bernstein.probability` it is the exclusion certificate for statement 3.
  - With the B-splines' partition of unity it bounds a curve's sup-norm by its largest coefficient. That bridges coefficient perturbations to the sup-norm `Stability.lean` consumes.
- *The stratified candidate set.* Lattice vertices, edge critical points and interior critical points exhaust the local maxima of a continuous piecewise-polynomial surface: O2's statement in two variables. Finiteness needs a regularity hypothesis, since a cell can hold a curve of critical points, and that degeneracy gets its own result.
- *Stability for surfaces.* Give `Dgm` a domain type and thread the tameness hypothesis; both are cheap while the types are opaque. A surface band's ε needs only an upper bound on the sup of a difference of two draws. The convex-hull bound gives one on merged cells, and it errs on the safe side.

**Sampler and model.** These sit beside SC-1, since they serve every reversible-jump engine.
- *The source's k = 0 pair.* By `mebars.cpp:132` and `:188` the printed ratio from k = 0 is b₀·L, and the one back from k = 1 is 1/L, with L the likelihood ratio. Their product is b₀ ≠ 1, so `not_isMhPair_of_mul_ne_one` applies as it stands: an instance, with no new proof.
- *The schedule cancels the count prior* (Lemma 3): r·min(1, 1/r) = min(1, r) for r > 0, at r = ((C − k)/(k + 1))^(1−γ).
- *A mixture of balanced move pairs is balanced,* with weights that depend on the state and a null proposal as a stay step. This is the bookkeeping `ReversibleJumpChain` owns.
- *Repeating until acceptance changes the target* (Algorithm 1). If a kernel is reversible for π with holding probability h < 1, its accept-only chain is reversible for π(x)(1 − h(x)).
- *The corner mass.* ∫₀ʰ (1 − x/h)ᵖ dx = h/(p + 1), and the product over axes by Mathlib's `integral_fintype_prod_eq_prod`, as `integral_cube_prod` uses it for polynomial factors. It checks item 2's divisor, which is arithmetic so far.
- *The readout rule.* Its affine half is linearity of expectation. Its other half is the witness family: MP-2, MP-2′, SP-3 and the argmax witness above.

**Left as citation or arithmetic:** the dimension cost of an axis knot, Chen and Chen's condition, the bound of 13 (the solver does not use it), and Lemma 1's Gaussian integral. The Kronecker shortcut's identity waits for its slice, since the harness works back from built code.
