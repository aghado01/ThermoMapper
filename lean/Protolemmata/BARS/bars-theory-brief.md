# BARS: the theory to formalize

Status: protolemma brief, 2026-11-13. Nothing here is compiled.

Queued on 2026-11-24 as statements S46 to S66 in the [free-knot spline statements brief](../../../issues/lean/free-knot-spline-statements-brief.md), which sets the working order, adds the BAMRS statements, and lists what waits on a decision. The statement text stays here. What those statements left open (D1 as a theorem on lists, D3, Theorem 4.53, the B-spline bridge, C4, B8's remaining rows) is posed as S75 to S93 in the [barcode stability and spline bridge statements brief](../../../issues/lean/barcode-stability-and-spline-bridge-statements-brief.md), commissioned on 2026-11-25.

This brief gathers every mathematical claim the BARS engine rests on, says where each one stands in the Lean estate, and adds the ones that are missing. It covers one method. BAPS and BAMRS have their own theory and are out of scope, so that an application can lean on one set of guarantees.

BARS is a general curve engine. Nothing below assumes what the curve measures.

## How to read it

Each statement carries one status, in the vocabulary the revisions note asked for:

| Status | Meaning |
|---|---|
| PROVED | Verified in Lean today |
| DRAFTED | Proof written in `BARS.v2.lean.md`, not yet elaborating |
| OBLIGATION | Statement exists or is given here; proof owed |
| AXIOM | Cited theorem, to be stated and not proved |
| NEW | Not in the estate before this brief |
| CITED | Left as a citation or arithmetic; no Lean target |

In quoted Lean, `p` is a polynomial, as the estate writes it. In prose, p is the spline degree, k the knot count, ξ the knots, ν = k + p + 1 the basis dimension, m the number of observations, θ the relative prominence and ρ the drop fraction, as [BARS.md](../../../docs/Maths/Regression/BARS.md) writes them.

## What exists

| File | Holds | Status |
|---|---|---|
| [`Enthymemata/BARS.lean`](../../Enthymemata/BARS.lean) | The draft below, landed as S46 on 2026-11-24, with O1 and the two-parabola witness (S47) | PROVED; no open proof. The first statements are in `Archeion/BARS-v1-2026-11-24/` |
| [`BARS.v2.lean.md`](BARS.v2.lean.md) | Interval-free MP-1, SP-2 with its dual, bracket width, SP-3 split, MP-2′ witness | Landed as `Enthymemata/BARS.lean`; kept as revision source |
| [`spc-bars-readout-obligations.md`](spc-bars-readout-obligations.md) | O1 argmax, O2 globalization, O3 policy-bearing readout, a six-step discharge order | OBLIGATION |
| [`Fable5-BARS-revisions.md`](Fable5-BARS-revisions.md) | Audit of the first file; `count_of_mean_unconstrained`, `peakCount_unstable`; merge tree as the carrier | OBLIGATION |
| [`bars-multipeak-lemmas.md`](bars-multipeak-lemmas.md), [`bars-span-lemmas.md`](bars-span-lemmas.md) | MP-1 to MP-4, SP-1 to SP-3 in prose | Source notes |
| [`Enthymemata/Stability.lean`](../../Enthymemata/Stability.lean) | `diagram_stability` (AXIOM), `confidence_pushforward` (PROVED), `landscape_stable` | One open proof |
| [`Enthymemata/BassStructureChain.lean`](../../Enthymemata/BassStructureChain.lean) | `mhRatio_mul_swap`, `not_isMhPair_of_mul_ne_one`, `mh_detailed_balance` | No open proof; generic, usable here |

The renamed lemma is `Polynomial.finite_setOf_isRoot` (`Mathlib/Algebra/Polynomial/Roots.lean`).

## What this pass found

These are corrections to the estate or the code's stated behaviour. Each is taken up in its layer below.

1. **The coded prominence is not persistence.** It differs for a peak with no higher ground on one side, and it jumps at the domain boundary (B3). The claim "the thresholded count is stable" does not hold for the coded definition as it stands.
2. **A fold does not change the gated count.** MP-3 lists pair annihilation as a jump of `SignificantPeakCount`. It is a jump of the raw count only (B5).
3. **Extrema of f″ on a cubic sit on knots.** Which feature orders belong to the curve depends on the degree (B0).
4. **`Stability.lean` reads sublevel sets; the readout reads peaks.** The file also lacks the tameness hypothesis and a domain window (D1).
5. **The argmax witness in `fable-BARS-lemma.md` does not state an inequality**, as O1 already records. A two-parabola witness replaces it (C3).
6. **No derivative evaluation exists in code.** [BARS.md](../../../docs/Maths/Regression/BARS.md) says derivatives use the conditional mean "by extension"; `BSpline` has basis values only. Layer A is the theory that capability needs.
7. **The root solvers use absolute tolerances.** The invariance statements of B8 hold for the mathematics and not for the code until the numerical contract of O2 item 5 is scale-relative.

## Layer 0: the carrier

Every later layer is stated on one carrier, so it is defined once.

- **A curve** is a finite ascending break set t₀ < … < t_n and one real polynomial per span, of degree at most p, with a stated order of agreement at each interior break: the pieces and their first r derivatives agree there.
- **A spline of degree p with simple knots** is the case r = p − 1.
- **Why pieces and not B-spline coefficients.** Mathlib has no B-splines (searched the local checkout). Pieces are closed under differentiation, integration and the difference of two draws, and every readout statement needs only pieces. The B-spline form is a bridge, taken last (A4 to A8), and it is what ties Lean to `BSpline.EvaluateBasis`.
- **A draw** is (ξ, β, σ²), and the posterior is a measure on draws. Layers B and D need one curve; layer C needs the measure.

## Layer A: spline calculus

All NEW. These are the guarantees about derivatives, stated so the readout can use them.

| | Statement | Route |
|---|---|---|
| A1 | A curve with agreement order r is r times continuously differentiable | PROVED (S52): `PiecewisePoly.contDiff_eval` in `Enthymemata/Spline/PiecewisePoly.lean` |
| A2 | The derivative of a curve of degree p and order r is a curve of degree p − 1 and order r − 1 on the same breaks | PROVED (S52): `hasDerivAt_eval`, `degreeLE_derivCurve`, `agreeOrder_derivCurve`; with multiplicities, Schumaker's Theorem 4.49 (`InSpace.derivCurve`) |
| A2′ | The p-th derivative is constant on each span and the (p + 1)-th vanishes there | PROVED (S52): `eval_iterate_derivCurve_eq`, `iterate_derivative_piece_eq_zero` |
| A3 | An antiderivative of a curve is a curve of degree p + 1 and order r + 1 | PROVED (S52): `antiderivative`, `agreeOrder_antiderivative`, `hasDerivAt_antiderivative` |
| A4 | In B-spline form the derivative's coefficients are β′ⱼ = p(βⱼ₊₁ − βⱼ)/(tⱼ₊ₚ₊₁ − tⱼ₊₁) on the knot vector without its two end knots | PROVED (S85e) on a nonempty span: `derivative_sum_bsplinePoly`, from Theorem 4.16 (`derivative_bsplinePoly`) in `Enthymemata/Spline/BSplineSmooth.lean`; on clamped knots the end terms vanish |
| A5 | The r-fold knot-aware difference of β is zero exactly when the curve is a polynomial of degree below r | From A4 and linear independence of B-splines |
| A6 | B-splines are nonnegative and sum to one, so min β ≤ f ≤ max β and the sup-norm of f is at most max \|β\| | Bridge; gives a sup-norm band from a coefficient band. Under `BasisPremise` PROVED as `Spline.band_le` (S50a), now in the axiom-free `Spline/BasisPremise.lean`; a draw is a curve of the carrier (S84, `drawCurve_spec`), and in two variables `BAMRS.band_le₂` (S86a) |
| A7 | For a cubic with simple knots, the values of f″ at the breaks are its degree-1 coefficients. So f is convex on a stretch exactly when those values are nonnegative, and the number of inflections equals the number of sign changes in that sequence | PROVED (S54): `nonneg_on_span_iff`, `convexOn_of_secondDeriv_nonneg_at_breaks`, `ncard_zeros_on_span`, `cubic_inflections_eq_signChanges` in `Enthymemata/Spline/FeatureCounts.lean`, with nonzero values at the breaks |
| A8 | The design has full column rank exactly under the Schoenberg–Whitney interlacing condition | CITED; Theorem 4.56's count on the clamped basis with simple interior knots PROVED (`theorem456_clamped`), and the necessity at a cubic witness (`schoenberg_whitney_witness`); local linear independence on a span PROVED (`local_independence`); the sufficiency, Theorem 4.61, PROVED there (`h461_clamped`), so the greedy check decides full rank with no premise (`fullRank_iff_greedy_clamped`, and `fullRank_iff_greedy_clampedLR` for the clamped design on any sites, `hi` included, with its last support closed there); at repeated interior knots of multiplicity at most m − 1 PROVED (S124b: `h461_clamped_mult`, `fullRank_iff_greedy_clamped_mult`, `fullRank_iff_greedy_clampedLR_mult` in `Enthymemata/Spline/RepeatedKnots.lean`); interior knots of full multiplicity open |

- **Checked numerically this session**, on a clamped cubic basis with 25 even knots: A4 against a central difference (error 5.5e-8, the difference's own accuracy), and A5 for a line at order 2 (2e-13) and x² at order 3 (1e-11). The plain difference of the coefficients is not zero for a line on that basis (h/3 at the first two and last two positions), so A5 needs the knot-aware form.
- **A8 and the support gate.** Column mass at least 1 gives each basis function a data point under it. That does not give the distinct matching Schoenberg–Whitney needs, so the gate does not imply full rank; the conditioning gate (`DesignAdmission`) is what refuses a deficient design.
- **Sign-change bounds in general.** For any degree, f has at most as many sign changes as β (variation diminishing, CITED). A7 is the one case where the bound is an equality, and it needs no citation.

## Layer B: features of one curve

### B0. Which feature orders belong to the curve

| Feature | Zero set | Honest when |
|---|---|---|
| Level crossings | f = ℓ | p ≥ 1 |
| Peaks, valleys | f′ = 0 | p ≥ 2 |
| Inflections, steepest and flattest points | f″ = 0 | p ≥ 3 |
| Extrema of curvature f″ | f‴ = 0 | p ≥ 4 |

NEW. A feature defined by zeros of the j-th derivative needs that derivative continuous and not piecewise constant: p ≥ j + 1. On a cubic, f‴ is piecewise constant, so a maximum of f″ is always a knot or an end (PROVED (S53) for strict maxima: `secondDeriv_extremum_mem_breaks`; on a span where f″ is constant every point is a non-strict one). Reading one as a feature of the curve needs degree 4 or more. `SplineBasis` takes any degree.

### B1. Candidate sets and enumeration

| | Statement | Status |
|---|---|---|
| MP-1 | `local_max_is_critical`: a local maximiser of a polynomial is a derivative root, with no interval hypothesis | PROVED |
| | `finite_local_max` | PROVED |
| O1 | `argmax_in_closed_form_set`: a maximiser on a closed span is an end or a derivative root; no non-constant hypothesis | PROVED, with `argmaxCandidates_finite` |
| O2.1 | The candidate set (ends, breaks, per-span interior derivative roots) is finite when no span is flat | PROVED (S53): `candidates_finite`; a flat span is an interval zero of D₊f, counted by `zeroCount` (Schumaker, Def 4.46) |
| O2.2 | Every local maximum of a continuous curve lies in it | PROVED (S53): `isLocalMax_mem_candidates`, without continuity |
| O2.3 | Between consecutive candidates the curve is strictly monotone | PROVED (S53): `strictMonoOn_or_strictAntiOn_between` |
| O2.4 | An interior candidate is a strict local maximum exactly when it exceeds both neighbours | PROVED (S53): `isStrictLocalMax_iff_neighbours` |
| O2.5 | The enumeration agrees with `CriticalPoints`, under a stated numerical contract | PROVED (S53) for the contract: `strictMono_of_close`, `closeContract_affine`; the code's tolerances are not yet scale-relative |
| B1.6 | A span of degree p has at most p − 1 interior critical points and p − 2 inflections | PROVED (S53): `card_critical_le`, `card_inflection_le`; globally, Schumaker's Theorem 4.53 as a premise gives k + 2 for a cubic with k simple knots (`cubic_critical_ncard_le`); Theorem 4.53 PROVED at order 1 (S81, `theorem453_one`) and for simple knots at every order with no premise (S82, S83: `rolle450`, `theorem453_simple_of_rolle` in `Enthymemata/Spline/Rolle.lean`), so the global bound `cubic_critical_ncard_le_of_rolle` carries none. At repeated knots: Theorem 4.53 PROVED at every multiplicity with no premise (S125e, `theorem453`, `zeroCount_le_of_inSpace` in `Enthymemata/Spline/SplitCount.lean`), through the continuous step (S112a, `theorem453_step`), Lemma 4.51 in its corrected reading (S125a to c, `KnotSplitting.lean`) and Lemma 4.52 for every m ≥ 2 (S125d, `lemma452`); the derivative's bound `derivCurve_zeroCount_le'` carries no premise (S112c) |
| B1.7 | The same five results hold for f′ and f″, with A2 supplying the carrier | PROVED (S53) by instantiation: `steepest_mem_candidates`, `strictMonoOn_or_strictAntiOn_derivCurve`, `inflection_root` |

A flat span is a stated degeneracy with its own result, as O2 says.

### B2. Level crossings and widths

| | Statement | Status |
|---|---|---|
| SP-1 | `level_set_finite` | PROVED |
| SP-2 | `unique_crossing_in_monotone_bracket` and its antitone dual | PROVED |
| | `superlevel_of_peak_bracket`: on a rise-then-fall bracket the superlevel set is the interval between the two crossings | PROVED |
| | `peak_width_eq_bracket_roots` | PROVED |
| B2.5 | With ℓ = h − ρ(h − c) and 0 < ρ < 1, c < ℓ < h. Scanning outward from the peak, the first candidate at or below ℓ and its inward neighbour form a monotone bracket straddling ℓ | PROVED (S54): `dropLevel_mem_Ioo`, `crossing_right`, `crossing_left` in `Enthymemata/Spline/Features.lean`; this is the step `SignificantPeakSpans` relies on before it calls the crossing solver |
| B2.6 | If no candidate on a side is at or below ℓ, the curve stays above ℓ to the domain end: the span is clipped there, and no crossing exists | PROVED (S54): `above_of_candidates_above` |

`levelWidth` keeps the name the draft gives it: occupancy above a level, a width only on a single-peak bracket.

### B3. Prominence and the gate

This is the definition the code runs, read from `SignificantPeaks` and `ValleyFloor`. It has to be pinned before O3 can be stated.

- **As coded.** Candidates x₀ < … < x_{n−1} with values fᵢ. For a strict local maximum i, Lᵢ is the least value over the run of candidates to its left that are not higher than fᵢ, stopping before the first higher one or at the end; Rᵢ likewise on the right. At i = 0, Lᵢ = −∞; at i = n − 1, Rᵢ = −∞. Prominence is fᵢ − max(Lᵢ, Rᵢ), and the peak is significant when that is at least θ(max f − min f), with a positive range.
- **Against persistence.** Under the elder rule on superlevel sets, a peak dies at the higher of the cols toward higher ground, and a side with no higher ground imposes nothing. The coded value uses that side's minimum instead. So:
  - with higher ground on both sides, coded prominence equals persistence;
  - with higher ground on one side only, it is at most persistence;
  - for the global maximum, it is fᵢ − max(min left, min right), where persistence is unbounded or the full range.
- **At the boundary it jumps.** A curve that rises to its maximum at the right end has prominence fᵢ − Lᵢ. Move the maximum inward by a perturbation of size δ, so f(1) = max − δ: the right side now contributes f(1), and the prominence is δ. An arbitrarily small change takes the gated count from 1 to 0.
- **Statements.**

| | Statement | Status |
|---|---|---|
| B3.1 | The coded prominence, as a function of the candidate list | DEFINED (S70): `BARS.codedProminence`, with `valleyFloorL`, `valleyFloorR`, `significantPeaks`, `spanLevel` in `Enthymemata/BARS/Prominence.lean` |
| B3.2 | It equals elder-rule persistence when both sides have higher ground, and is at most it otherwise | PROVED (S70c): `codedProminence_le_closed`; S70a, S70b identify it as the prominence with both ends cut at an interior maximum and with both ends closed at an end (`codedProminence_eq_cut`, `codedProminence_zero_closed`, `codedProminence_last_closed`) |
| B3.3 | The boundary witness above | PROVED (S71): `jump_coded`, `jump_closed`, `jump_cut`, with the two carrier curves within δ (`jump_curves`) |
| B3.4 | Prominence is unchanged by increasing maps of x and scales with positive affine maps of y; the gate is unchanged by both | PROVED (S72) on lists: `prominence_affine`, `range_affine`, `gatedCount_affine`, `significantPeaks_affine`, `prominence_rev`; a list depends on x only through its order |
| B3.5 | The global maximum can fail the gate | PROVED (S71c): `global_max_cut`, prominence 1 against a range of 10 in (0, 10, 9) with both ends cut |

A search of `PeakTests.cs` for boundary, edge and endpoint finds nothing, so no test pins this behaviour. Which definition is the specification is a decision (below). O3's instruction stands either way: prominence comes from the carrier-generic merge-tree foundation, not from a second definition local to BARS.

### B4. Inflections

All NEW.

| | Statement |
|---|---|
| B4.1 | At an inflection, \|f′\| has a local maximum when f′·f‴ < 0 (a steepest point) and a local minimum when f′·f‴ > 0 (a flattest point: a shoulder) |
| B4.2 | On a cubic span with f′(u) = Au² + Bu + C and Δ = B² − 4AC, the kind is the sign of Δ: f′(u*)·c₃ = −Δ/12 |
| B4.3 | On a strictly monotone stretch between two consecutive critical points, with f′ having only simple critical points there, steepest points outnumber flattest points by one |
| B4.4 | The inflection count of a cubic is the sign-change count of A7 |

B4.3 is Rolle and counting on f′, which vanishes at both ends of the stretch (`exists_deriv_eq_zero`).

Status 2026-11-24: B4.2 PROVED in `Enthymemata/BARS/CubicFold.lean` (S48): `quadOf_vertex_mul`, with `steepest_of_discrim_pos` and `flattest_of_discrim_neg` for the two kinds. B4.1 PROVED (S54) at an inflection inside a span: `steepest_of_inflection`, `flattest_of_inflection` and their carrier forms in `Enthymemata/Spline/Features.lean`. B4.3 PROVED (S54) with a weaker hypothesis, finitely many zeros of f″ in place of simple critical points of f′, for any curve of order 2: `steepest_eq_flattest_add_one` in `Enthymemata/Spline/FeatureCounts.lean`, through the counting lemma `turns_count`. B4.4 PROVED (S54): `ncard_zeros_sum_eq_signChanges`, `cubic_inflections_eq_signChanges`.

Status 2026-11-25: B4.1 at a break PROVED (S91) in `Enthymemata/Spline/BreakInflection.lean`, on a twice continuously differentiable cubic spline: `inflection_kind_at_break` with the one-sided third derivatives of one sign; with them of opposite signs f″ keeps one sign across the break and the point is no inflection (`no_inflection_at_break`).

### B5. The cubic normal form and the fold

All NEW; algebra on one polynomial.

| | Statement |
|---|---|
| B5.1 | A cubic with c₃ ≠ 0 is f(u*) + m(u − u*) + c₃(u − u*)³ about u* = −B/(2A), with m = −Δ/(4A). It is point-symmetric about its inflection |
| B5.2 | For Δ > 0 the critical points are u* ± √Δ/(2\|A\|) and their values differ by Δ^(3/2)/(6A²) |
| B5.3 | For Δ < 0 there is no critical point and the least \|f′\| is \|Δ\|/(4\|A\|) |
| B5.4 | A pair born at Δ = 0 on a monotone stretch has prominence equal to the height difference of B5.2, which is 0 at birth. So for θ > 0 the gated count is unchanged across the fold |

- Status 2026-11-24: B5.1 to B5.3 PROVED in `Enthymemata/BARS/CubicFold.lean` (S48): `cubicOf_normal_form`, `quadOf_eq_zero_iff`, `cubicOf_root_gap`, `abs_quadOf_ge`. B5.4 PROVED (S73) on lists, for a pair inserted on a rising step under any cut set: `deathLevel_insert`, `deathLevel_newPeak`, `gatedCount_insert` in `Enthymemata/BARS/Prominence.lean`; with S48's `cubicOf_root_gap` the pair's prominence is Δ^(3/2)/(6A²).
- B5.1 is the depressed cubic of Cardano's method, so the crossing solver and the feature reading share one normal form.
- B5.4 corrects MP-3's event (a). One feature then has two posterior probabilities: that the pair exists, and that its peak passes the gate.
- MP-3's `sigCount_locally_constant` stays an OBLIGATION, with the regular set now: no prominence on the threshold, no tie between candidate values, and the boundary case of B3. `catastrophe_set_null` stays CITED.
- Status 2026-11-24: on lists, `sigCount_locally_constant` PROVED (S74b) for the barcode's gated count under any cut set: `PathPersistence.gatedCount_eventually_eq`, with `isLow_iff_of_sameOrder` (S74a) for the pairing. Its curve form waits on S67's correspondence being carried through a perturbation.
- Status 2026-11-25: ties need no regular set for the barcode. Every list has one bar multiset, read in any level-compatible order (S75a, `PathPersistence.LevelCompatible.bars_eq`), and through any refinement of its order (S75b). An inserted value between its neighbours adds only a zero-length bar (S76a), so two admissible lists of one curve give one peak barcode (S76b, `peakBarcode_eq`). The code's tie rule disagrees with both neighbouring lists (S75c, `BARS.tie_rule`).

### B6. Features built from the above

These need no new proof beyond being well defined. Each is NEW as a definition.

- **A level between two feature heights**, with its unique crossing on a monotone stretch (SP-2): half-rise points, rise widths, widths at any fraction, asymmetry ratios.
- **A tangent at a feature point and the intersection of two tangents.** Well defined when the slopes differ; at a steepest point of a strictly monotone stretch the slope is nonzero.
- **An integral of f·xʲ between two feature points** (A3): area, centroid, second-moment width.

### B7. Whole-curve sums

NEW.

| | Statement |
|---|---|
| B7.1 | Total variation is the sum of \|fᵢ₊₁ − fᵢ\| over consecutive candidates (from O2.3) |
| B7.2 | On a cubic span of width h with end values a, b of f″: ∫(f″)² = h(a² + ab + b²)/3 |
| B7.3 | ∫\|f″\| = h(\|a\| + \|b\|)/2 when a and b share a sign, and h(a² + b²)/(2(\|a\| + \|b\|)) otherwise |

Status 2026-11-24: B7.1 to B7.3 PROVED (S54): `eVariationOn_eq_sum` in `Enthymemata/Spline/FeatureCounts.lean`; `integral_sq_linear`, `integral_abs_linear_same_sign`, `integral_abs_linear_opp_sign` in `Enthymemata/Spline/Features.lean`.

### B8. Invariance

NEW. One equivariance lemma for g(x) = a·f((x − x₀)/s) + b with a, s > 0, and its corollaries:

| Change of axes | What is preserved |
|---|---|
| Any increasing map of x | Critical values, prominence, the gate, total variation |
| Affine in x and in y separately | Also the candidate set (mapped), widths (scaled by s), inflections and their kinds, the sign of Δ |
| One shared unit | Also geometric curvature and arc length |

These are the statements that keep the engine free of any application's units. They fail in code wherever a tolerance is absolute.

Status 2026-11-24: the lemma PROVED (S54) with three corollaries, local maxima, slopes and the inflection's kind: `isLocalMax_affine_iff`, `hasDerivAt_affine`, `kind_affine` in `Enthymemata/Spline/Features.lean`; the enumeration contract's invariance is S53's `closeContract_affine`. Prominence and the gate wait on B3; total variation, widths, curvature and arc length are not yet stated.

Status 2026-11-25: total variation, widths, arc length and curvature PROVED (S90) in `Enthymemata/Spline/AffineInvariance.lean`: `eVariationOn_affine` and `eVariationOn_comp_monotone`, `levelWidth_affine` at the level mapped with the curve, and with one shared unit `arcLength_affine` and `curvature_affine`, the last two stated on the derivative's values. S122 joins them on `g`: `affine_second_deriv` gives `g′` near `x₀ + s·u` and `g″ = f″/s` there as `HasDerivAt` facts (`AffineSecondDerivative.lean`). Prominence and the gate are S72.

### B9. Counts

| | Statement | Status |
|---|---|---|
| | `count_of_mean_unconstrained (m n k)`: any three counts are attainable by two curves and their mean | PROVED (S51c) in `Enthymemata/Spline/CountUnconstrained.lean`, with curves of the carrier of degree 2 and order 1 |
| | `peakCount_unstable`: a sup-norm perturbation of any size can add any number of peaks | PROVED (S51b), for strict maxima and any continuous curve |
| | The gated count is sandwiched between gated counts at θ ± 2δ under a δ perturbation | OBLIGATION, downstream of D1, and subject to B3 |

## Layer C: pooling over draws

| | Statement | Status |
|---|---|---|
| C1 | A readout affine in the curve commutes with the posterior mean, and its conditional mean given the knots is exact | PROVED (S59a): `integral_affine_readout`, `condExp_readout` |
| C1′ | A readout that commutes with every two-point average is midpoint-affine | PROVED (S59b) with continuity: such a readout is affine (`commutes_with_averages_iff`) |
| C2 | Var f(x) = Var(conditional mean) + E(conditional variance) | PROVED (S59c) as the instance `readout_total_variance`. This is `FitSd` (`BarsEnsemble.cs:560`) |
| C3 | Argmax, count and width do not commute with averaging | See below |
| C4 | Intensity and coverage | See below |
| C5 | A count of one in every draw does not imply a unimodal location posterior | PROVED (S92e) on two draws of weight ½: `twoAtoms_spec` in `Enthymemata/BARS/PooledFields.lean`; the measure form of λ's additivity is `intensity_lintegral_union` (S92f) |
| C6 | f′(x) and f″(x) are affine in β, so C1 and C2 apply with derivative design rows | PROVED (S59a): `condExp_readout` takes any rows fixed by the knots. `ConditionalVariance` already takes any rows (`BarsEnsemble.cs:974`) |

- **C3, the witnesses.**
  - Argmax: f = −a(x − u)², g = −b(x − v)². The mean peaks at (au + bv)/(a + b), which is not (u + v)/2 when a ≠ b and u ≠ v. PROVED (`isMaxOn_mean_parabolas_iff`, `parabola_argmax_eq_midpoint_iff`).
  - Count: MP-2 (`mp2F`, `mp2G`) and MP-2′ (tilted corners), both PROVED.
  - Width: `levelWidth_not_affine` and `fwhm_of_mean_ne_mean_of_fwhm`, both PROVED; the second on two tents of half-base 1 and 2. The branch-relative form with ℓ = h − ρ(h − c) is PROVED (S93) on the same two tents as curves of the carrier, with c = 0 from S69's death level: `branchWidth_mean_ne` in `Enthymemata/BARS/BranchWidth.lean` (ledger step 5).
- **C4, as coded** (`PeakCounts`, `CoveredGridPoints`). S123 restates S92a and S92b on draws carrying S70's coded set: the mean count is the mean `significantPeakCount` (`GatedEnsemble.lean`).
  - λ at a grid cell is the mean number of significant peaks whose location is nearest that cell. Summed over the grid it equals the mean count exactly, since each peak lands in one cell. PROVED (S92a): `sum_binValue`.
  - λ is additive over disjoint sets (`peak_intensity_additive`, MP-4). PROVED (S92a, S92f): `intensity_union`, `intensity_window`, and the measure form `intensity_lintegral_union`.
  - π at a grid point is the probability that the point lies in some significant span, counted once per draw, so 0 ≤ π ≤ 1. PROVED (S92b): `coverage_mem`.
  - Binning moves a location by at most half a cell. PROVED (S92c): `cellOf_dist`; it is the only approximation in the pooled fields.
  - A fixed-K vector of peaks has no canonical labelling when the count varies (`fixedK_readout_ill_posed`). PROVED (S92d) as two theorems: the component-wise mean depends on the labelling (`fixedK_labelling`), and with counts that vary no K fits every draw (`fixedK_no_common_count`).
- **`PeakModes`** reads the pooled fields, and nested modes share one span. It is a summary of λ and π, with no per-draw statement to prove.

## Layer D: stability

| | Statement | Status |
|---|---|---|
| D1 | `diagram_stability`: the diagram moves no further in bottleneck distance than the curve in sup-norm | AXIOM, restated (S66) beside the old form in `Enthymemata/StabilityOnDomain.lean`: `diagram_stability_on` on any domain type, with tameness and the sup over the domain; `peak_stability` reads peaks through `−f`, the both-closed barcode, not a cut end; reviewed and accepted as a restatement, the old form stays. `Tame` is opaque, so neither form applies to a concrete curve inside Lean. On lists, PROVED with no axiom (S77): `PathPersistence.barMultiset_stable`, every cut set, zero-length bars matched too |
| D2 | `stability_event_subset`, `confidence_pushforward` | PROVED |
| D3 | The gated-count sandwich of B9 | OBLIGATION |
| D4 | A band on f gives no band on f′; features of f′ need a band on f′ itself | PROVED (S49c): `no_band_on_derivative` |
| D5 | `landscape_stable` | Concrete form PROVED (S100, `PersistenceLandscape.lean`): the landscapes of two bar multisets split as in `peakBarcode_stable` are within ε (`landscape_close`), and so are those of two admissible curves within ε on the window, with the window's minimum as floor (`curveLandscape_close`), with confidence and ensemble forms. `landscape_stable` over the opaque types keeps its `sorry`; whether it is retired is the user's decision |

- **D1 needs three repairs.**
  - A tameness hypothesis, which B1's finiteness results discharge for a curve.
  - The sup-norm over the domain window, not the line.
  - A statement of which sets it reads. The docstring says sublevel; peaks are superlevel features, so the readout applies it to −f.
- **D4 and C6 together** are how derivative features get a guarantee: the band on f′ comes from the posterior of f′, through C6.
- **A bound on f′ from f** exists inside one spline space with knot gaps bounded below (a Markov-type inequality, CITED). BARS has no gap rule, so the brief does not lean on it.

## Layer E: the model and the sampler

The obligations ledger left the sampler out. This is the map, taken from [BARS.md](../../../docs/Maths/Regression/BARS.md); I did not re-read the move code in this pass.

| | Statement | Status |
|---|---|---|
| E1 | Given k, the knots are the order statistics of k uniforms: density k! on the ordered simplex. The target is log p(k) + log k! + the marginal, so p(k) is the count law | PROVED (S60a): `volume_orderedSimplex`, `count_marginal` |
| E2 | The Normal marginal's scale satisfies a = ‖ỹ − Zβ̂‖² + bᵀG⁻¹b/(m + 1), so a > 0 unless ỹ = 0 | PROVED (S60b): `unitInfo_scale_eq`, `unitInfo_scale_pos_iff` |
| E3 | The birth and death ratios multiply to one: −log(k + 1) − log q(ξ*∣ξ) and +log(k + 1) + log q(ξ*∣ξ) | PROVED (S62a): `birthDeath_mul_swap` |
| E4 | Each move pair satisfies detailed balance | PROVED (S62a): `birthDeath_detailed_balance` |
| E5 | The DMGK schedule gives b_k p(k) = d_{k+1} p(k + 1) | PROVED (S61): `birth_mul_eq_death_mul` |
| E6 | Setting the target to −∞ off an admissible set keeps each pair reversible for the restricted target | PROVED (S62d): `moveKernel_eq_zero_of_target_zero`, with balance needing no positivity |
| E7 | Under the support gate the count law is p(k)s(k)/Z, with s(k) the chance that k uniform knots pass | PROVED (S60c): `restricted_count_marginal`; `CountLawTests` checks it by sampling |
| E8 | A mixture of reversible kernels with a common target is reversible for it | PROVED (S62e) for constant weights; with state-dependent selection the weights enter the ratio (S62b, `offKernel_detailed_balance`) |

CITED, no Lean target: the Gaussian integral behind the marginal, the stepping-stone identity of tempering, the almost-sure ergodic theorem, posterior contraction, and the approximation rate of splines. Proved since: the swap acceptance and the scan's stationarity (S98, `TemperingScan.lean`), and geometric convergence of a chain on a finite candidate set under a minorization (S99a and S99b, `Convergence.lean`). The scan's own convergence is S99c (`ProductScan.lean`): the product step with any list of exchanges, and the even-odd schedules, on a finite candidate set under `ReachHyp` on every rung, each over its own family. S98d's scan, the rungs' lifted steps composed in index order, is the same kernel (S108, `ComposedLifts.lean`). At a candidate set under the gate, S97, S99b, S99c, S102f, S105c and S106h hold through `gateFamily_downClosed` (S109, `GateChain.lean`). S99a holds in Meyn and Tweedie's form, for any minorizing measure (`convergence_minorize`). Draw averages converge to their target means in mean square at rate `1/n` from S99a's conclusion, at S99b's chain and at the scan (S102, `MeanSquare.lean`), and that error is the expected square of the draw average's error (S107, `PathLaw.lean`). Theorem 12.21 holds as a probability on the path law (S115, `PathChebyshev.lean`), and a real eigenvalue `λ ≠ 1` keeps `|λ|ᵗ` of the distance to the target, with no reversibility (S119, `EigenLowerBound.lean`). For a reversible chain with positive target, the largest Poincaré constant `c*` exists and `1 − c*` is the largest eigenvalue on the functions of mean zero (S116, `SpectralGap.lean`). A bottleneck bound `φ` gives the Poincaré constant `φ²/2` (S117, `BottleneckLower.lean`), the lower half of Theorem 13.10. A Poincaré constant `c₂` of `P²`'s flow bounds the squared distance to `μ` from `x` by `(1 − c₂)ᵗ·(1/μ(x) − 1)`, and S99b's chain has `c₂ = q₀·min(q₀, σ)/(|C| + 1)` from its stay at `∅` (S118, `TwoStepMixing.lean`), the content of Theorem 12.4. On a measurable space, a minorization `δ·ν ≤ κʳ(x, ·)` gives `|κⁿ(x, B) − π(B)| ≤ (1 − δ)^⌊n/r⌋`, and a level that falls to an atom with probability at least `ε` gives one with `δ = εᴷ` and `r = K`; the gate bounds that level by `(Σ_i wᵢ)/c − m` (S114, `MeasurableConvergence.lean`), Meyn and Tweedie's Theorem 16.2.4. The engine's kernel as a measurable object, the posterior's invariance and `ε` stay premises. The scan of rungs that each contract their functions of mean zero by `ρᵢ` contracts `L²(Π)`'s by the largest `ρᵢ`, so `(Σ_y |Kⁿ(x, y) − Π(y)|)² ≤ ρ²ⁿ·(1/Π(x) − 1)` through the reversed scan, and the stationary mean-square error of `t` draws is at most `(1 + ρ)/(1 − ρ)·Var/t` (S120, `ScanRate.lean`); at S99c's scan that runs, each rung contracts by S118d's rate, so (c) and (d) hold there (`ReachHyp.scan_tv_sq_le`, `ReachHyp.scan_mse_le_rate`). The Gaussian integral behind the marginal holds without the integral: at the unit-information prior `y` is Gaussian with covariance `σ²·(I + m·H)`, `H` a symmetric projection of trace `p`, with inverse `I − (m/(m + 1))·H`, determinant `(m + 1)ᵖ` and quadratic form E2's scale (S121, `UnitInfoMarginal.lean`); the density waits on Mathlib. S99b's chain has the Poincaré constant `q₀/(2·|C|)`, `q₀` the least flow of a removal, from canonical paths through `∅` (S105c, `CanonicalPaths.lean`). With a Poincaré constant `c` of a reversible chain, the share of `t` stationary draws in an event `E` is within mean square `2·μ(E)·μ(Eᶜ)/(c·t)` of `μ(E)`, and the asymptotic variance is at most `(2/c − 1)·Var`. At S99b's chain that share is within `|C|/(q₀·t)` (S106, `PoincareVariance.lean`).

## Order of work

This extends the ledger's six steps and keeps their order.

1. Land the revised per-polynomial statements with the name fix, O1 and the two-parabola witness.
2. Build the carrier with A1 to A3, and prove O2 on f, f′ and f″.
3. Prove B4, B5 and B7, which need only the carrier.
4. Build the merge-tree foundation, settle B3, and state O3 with B2.5 and B2.6.
5. Restrict the non-commutation witnesses to the carrier, and add the measure carrier for C1 to C6.
6. Repair D1, then derive the sandwich.
7. Build the B-spline bridge (A4 to A8) and state the sampler instances (E).

## Decisions owed

- **Which prominence is the specification** for a peak with no higher ground on one side, and at the boundary: the coded one, with its instability stated, or persistence.
- **The boundary policy**, interior only or boundary included, which O3 already names as an axis.
- **Whether the B-spline bridge is in scope.** Without it Lean certifies curves; with it Lean certifies what `EvaluateBasis` returns.
- **The degree to run** when curvature extrema are wanted.

## Reading list

Citations are from memory; confirm editions before acquiring.

| Source | Needed for | Held |
|---|---|---|
| de Boor, *A Practical Guide to Splines* | A4, A5, A6, A8, variation diminishing, knot insertion | Not on the textbook shelf |
| Schumaker, *Spline Functions: Basic Theory* | Zeros of splines, sign-change counts, the Markov-type inequality | Not on the shelf |
| Piegl and Tiller, *The NURBS Book* | The derivative algorithm beside A2.2, which the code already cites | Not on the shelf |
| Cohen-Steiner, Edelsbrunner and Harer (2007), stability of persistence diagrams | D1's exact hypotheses | Read against the source (Main Theorem, §§2 and 3): a triangulable space, continuous tame functions (finitely many homological critical values, finite-dimensional sublevel homology in every degree), ℤ/2 coefficients, diagrams in the extended plane. `Tame` in `StabilityOnDomain.lean` stands for the whole set. Re-read with its mathematics on 2026-11-25 from the markdown copy of the 2005 version: the Main Theorem is d_B(D(f), D(g)) ≤ ‖f − g‖∞, and S77 and S78 are its unfolded form; see [the literature notes](../../../issues/lean/free-knot-spline-literature.md) |
| Edelsbrunner and Harer, *Computational Topology* | Elder rule and extended persistence, for the B3 decision | Not on the shelf |
| Dey and Wang, *Computational Topology for Data Analysis* | Merge trees, stability | On the shelf (`DeyWang2021`) |
| Fasy et al. (2014), confidence sets for persistence diagrams | D2's prior art | Not held; listed to acquire in [literature-followup.md](literature-followup.md). Its significance rule, a point farther than the level-α bottleneck bound from the diagonal, was read on 2026-11-25 from Wasserman (2016) and Chazal and Michel (2021), held as markdown: in lengths it is the gate at 2ε of S79 and S80 |
| Green (1995); DiMatteo, Genovese and Kass (2001) | E1, E3 to E5 | Held as markdown in the BARS compendium. Re-checked on 2026-11-25: the rows match the papers as stated; see [the literature notes](../../../issues/lean/free-knot-spline-literature.md). `DmgkSchedule`'s flow comparison is S101c (`dmgk_flow_le_const`). With S103e (`form_level_mono`) the two schedules' forms are ordered on the functions of the knot count, and `level_witness` shows that such an order stops there; the two schedules' kernels are not built in Lean |
| Denison, Mallick and Smith (1998) | The uniform birth | Not checked |
| Tierney (1998), Metropolis–Hastings kernels on general state spaces | E4, E6, E8 in measure-theoretic form | Held as markdown and read in full on 2026-11-25. E4 and E6 are the two conditions of its theorem, with Green's kernel as its third special case. E8 is § 4 for constant weights; state-dependent selection goes inside the proposal, as S62b has it. Its ordering of the two mixture constructions is S101b (`mixture_flow_le_mixed`), and the maximality of the usual acceptance in § 3 is S101a (`flow_le_offKernel`). Their variance side, a Poincaré constant passing from the smaller flow to the larger, is S103d (`poincare_offKernel`, `poincare_mixed`); see [the literature notes](../../../issues/lean/free-knot-spline-literature.md) |
| Liang et al. (2008); Kass and Wasserman (1995) | E2 and the unit-information prior | Liang held; Kass and Wasserman not checked |
| Gasser and Kneip (1995); Kneip and Gasser (1992) | Prior art for a pooled intensity of feature locations | Not checked |
| Yuan, Chen and Zhou (2013), adaptive B-spline knot selection | That a spline space determines its knots, and the inclusion under knot birth | Held as markdown in `bibliotecha/compendia/splines`, errata in `compendia/batch/errata copy.md` (`yuan_2013_adaptive_bspline_knot_selection`). Lemma A1 PROVED as S126c (`inKnotSpace_subset_iff`, `Spline/KnotLaw.lean`); Lemma 1 is false as printed (`lemma1_printed_fails`) and its corrected reading is S126e (`combo_mem_span_of_refines`); see [the knot identification brief](../../../issues/lean/knot-identification-and-innovation-statements-brief.md) |
| Dadi, Aziznejad and Unser (2020), matched splines and compound-Poisson innovations | The knot prior as a Poisson process, its second moments, the truncated-power form | Held as markdown in `bibliotecha/compendia/splines`, errata in `compendia/batch/errata copy.md` (`dadi_unser_2020_matched_splines`). Proposition 2's content PROVED as S129 (`second_moment_fixed_count`, `poisson_mixture_second_moment` in `Enthymemata/BARS/PoissonKnots.lean`); its proof's claim of equality in law is false (erratum 9), stated as `compound_poisson_not_gaussian`; (8) at `L = Dᵐ` PROVED as S127 (`eval_eq_truncPow_form`) |

## Not verified

- Nothing was compiled and `lake build` was not run. Mathlib names were checked for existence in the local checkout only.
- B3 is from reading `SplineExtrema`; no test was run.
- The numerical checks of A4 and A5 used a standalone script, not the project's code.
- [BARS.md](../../../docs/Maths/Regression/BARS.md) was read in full to line 320 and by headings after that. `SplineTarget`, `KnotMoves` and `KnotBirthDensity` were not re-read in this pass.
- `fable-BARS-multipeak-lemmas.md` was read by headings. Its sufficiency premise (BARS-S) is not covered here.
- The three `bgp-*` notes in this folder are not BARS and were not read.
