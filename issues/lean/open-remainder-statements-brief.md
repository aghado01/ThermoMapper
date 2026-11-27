# The open remainder: statements S130 to S135

Posed 2026-11-26 at the user's direction ("ok queue 'em up"), after the [follow-ups brief](follow-ups-and-levin-peres-statements-brief.md) and the [knot identification brief](knot-identification-and-innovation-statements-brief.md) closed. Each statement takes up a part that a stage report left open and named. The reports hold the detail of what each lacks.

## Why

Five parts were left open by design, each with a reason on record. Four of them now have a route. The fifth waits on Mathlib for one lemma and can be reduced to it.

## The statements

**S130. The gated count against the peak-count bound** (S123's half with S79; stage 12 report of the follow-ups brief). S70's coded count gates at θ times each draw's own range. S79's lower half gates bar lengths at a fixed level.
- **(a) The range moves by at most 2ε.** For two value lists, or two curves on a window, within ε of each other: |range(f) − range(g₀)| ≤ 2·ε.
- **(b) The coded count is a bar count.** `significantPeakCount f θ` is the number of bars longer than θ·range(f), in each convention for which S70d and S74 give it.
- **(c) The link.** For f within ε of g₀: the gated count of f at θ is at least the number of g₀'s bars longer than θ·(range(g₀) + 2ε) + 2ε. *The route:* (b), then S79's lower half at the gate θ·range(f), then (a) and the count's monotonicity in the gate.
- **(d) On an ensemble.** For `gatedEnsemble` with every draw within ε of g₀, the mean gated count is at least (c)'s count.
- **Witness.** A list with one bar well above the gate, kept at every draw within ε.
- If (b) holds in one convention only, land (c) and (d) there and say what the other lacks.

**S131. A B-spline's truncated-power coordinates** (S128c). For knots t_i < ⋯ < t_{i+m}, with w_k = (t_{i+m} − t_i)/∏_{l≠k} (t_{i+k} − t_{i+l}).
- **(a) The divided difference annihilates.** Σ_k w_k·p(t_{i+k}) = 0 for every polynomial p of degree below m.
- **(b) The forward form.** `bspline t m i x` = (−1)ᵐ·Σ_k w_k·(x − t_{i+k})₊^{m−1}, in S128b's forward convention.
- **(c) The jumps.** The (m − 1)-th derivative of the B-spline jumps by (−1)ᵐ·(m − 1)!·w_k at t_{i+k}, which is not zero. With S126: a B-spline on distinct knots has every one of its m + 1 knots active.
- **Witness.** The hat function: jumps 1, −2, 1 of the slope.

**S132. The finite case of S114, and a witness that is not degenerate** (S114d; stage 10 report).
- **(a) The matrix as a kernel.** For a stochastic matrix P with nonnegative entries on a finite type with the discrete σ-algebra, x ↦ Σ_y P(x, y)·δ_y is a Markov kernel.
- **(b) Powers agree.** `kpow` of that kernel at (x, {y}) is Pⁿ(x, y).
- **(c) Sets against sums.** For two probability vectors, Σ_y |p(y) − q(y)| = 2·(p(B) − q(B)) at B = {p > q}, and no set does better.
- **(d) S99a recovered.** From `kpow_dist_le`: under Pʳ(x, y) ≥ δ·ν(y) for every x and y, Σ_y |Pⁿ(x, y) − μ(y)| ≤ 2·(1 − δ)^⌊n/r⌋ for the stationary μ.
- **(e) A witness for S114c with ε < 1.** The two-state kernel of S104 as a measurable kernel, level the state's value, o = 0: the hypotheses of `atom_dist_le` hold with ε = min(b, 1 − a) and K = 1.

**S133. Theorem 4.61 at an interior knot of full multiplicity** (S124b's remainder; its report in the follow-ups brief). The proposed route avoids the count that fell one short: split the basis at the knot.
- **(a) The basis splits.** On clamped knots with an interior knot ξ of multiplicity m, the B-splines whose knots end at ξ vanish from ξ on, and those whose knots start at ξ vanish before ξ.
- **(b) Each side is a clamped family.** A B-spline depends on its own m + 1 knots only, so each side's functions are the B-splines of the clamped sequence on [lo, ξ] or on [ξ, hi].
- **(c) The matrix is block diagonal.** For sites strictly increasing, each in its support: the sites of the left side lie below ξ and the others at or above it, so the collocation determinant is the product of the two sides' determinants.
- **(d) The theorem.** By induction on the number of interior knots of full multiplicity, with `h461_clamped_mult` on each side: `h461` for clamped knots at every interior multiplicity up to m. Then `fullRank_iff_greedy` there with no premise, and the forms with a site at `hi`.
- **Witness.** A cubic basis with ξ = ½ of multiplicity 4, two sides of four functions each, with a site at ½ itself.
- If the induction outgrows the stage, land (a) to (c) and the theorem at one such knot.

**S134. The density of E2's marginal** (S121c; stage 12 report). Mathlib has no density for a Gaussian vector. The route builds the one needed.
- **(a) An explicit square root.** With H the projection of S121b and c = √(m + 1) − 1: (I + c·H)² = I + m·H and det(I + c·H) = (m + 1)^{p/2}. So A = σ·(I + c·H) has A·Aᵀ = σ²·(I + m·H).
- **(b) The standard vector.** n independent standard normal coordinates have density (2π)^{−n/2}·e^{−‖x‖²/2} with respect to Lebesgue measure on ℝⁿ.
- **(c) A linear image.** If η has density q and A is invertible, A·η has density q(A⁻¹y)/|det A|.
- **(d) The same law.** A·η and S121a's y are both Gaussian, centred, with one covariance, so they have one law.
- **(e) The density.** y has density (2πσ²)^{−n/2}·(m + 1)^{−p/2}·exp(−a/(2σ²)), a the scale of S121b.
- **Witness.** One column and two sites, S121's witness, with the density written out.
- If Mathlib lacks (b) or (c) in a usable form, land (a) and (d), prove (e) from (b) and (c) as named hypotheses, and name the missing lemma.

**S135. S129b under the hypotheses as posed** (S129's follow-up). The K pairs (A_k, τ_k) mutually independent, and each amplitude independent of its location, give the mutual independence of all 2K variables that `second_moment_fixed_count` assumes. So S129b holds under the posed hypotheses.

*Checked outside Lean* (`full_mult_split.py`, seed 20261201). Over 254 clamped sequences of orders 2 to 4 with one interior knot of full multiplicity: each side's functions vanish on the other side exactly, equal the B-splines of their own clamped sequence exactly, and the collocation determinant is the product of the two sides' to 3·10⁻¹⁷. That each factor is nonzero is `h461_clamped_mult`, not a finding of the sweep. S134a over 200 projections of rank one, to 7·10⁻¹⁵. S131's jumps are the ones the sweep at S127 read from S128's weights, to 4·10⁻¹³.

## Scope and order

- **Stages,** each ending in its commits, a report entry here, and one terse message to the supervising session naming both.
  1. S130.
  2. S131 and S135.
  3. S132.
  4. S133.
  5. S134.
- **Where a fallback is written,** land the rest, state what the part lacks, and go on. A part that turns out false is returned with its counterexample and the corrected form.
- **A witness for every statement,** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability.
- **Placement.** Beside the modules each statement extends, named by what it states.
- **Left alone:** `src/`, `tests/`, `docs/`, the Lemma modules, and the statements of existing modules.

## Done

- S130 to S135 proved without `sorry`, each with its witness, or a part returned with a counterexample and the corrected form proved. Any part left open is named with what it lacks.
  - **Met 2026-11-27** (stage 1 to 5 reports). S130 to S135 are proved with witnesses. S130b holds with both ends cut; the closed convention's failure is worked out in the stage 1 report. S133 went by the proposed split with no fallback, and S134 needed no named hypotheses. No part is left open.
- A report appended here, one entry per stage, each ending in a **Methods** section, with an **In progress** entry kept current while work is open. The two earlier briefs' "left" lines are updated where a part closes.

## Working rules

Those of the [free-knot spline statements brief](free-knot-spline-statements-brief.md#working-rules).

## Report

### In progress

Updated 2026-11-27, after stage 5. All five stages are done: S130 (with both ends cut) and S131 to S135 are proved, each with its witness; their reports are below. Nothing is building.

### 2026-11-27 — Stage 1: S130 proved, (b) with both ends cut

**Landed:** `2dc4a130`, and the commit that adds this entry.

**Per statement.** `BARS/GatedCountBound.lean` holds 6 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-s130.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| (a) | proved before | `range_close` on lists and `peakRange_close` on curves, both in `PeakBarcodeStability.lean`: `|range f − range g₀| ≤ 2ε`. |
| (b), both ends cut | proved | `significantPeakCount_eq`. For an injective list with positive range and `θ > 0`, the code's count is the number of bars with both ends cut of length at least `θ·range f`, plus `endPeakCount f θ`. That term counts the ends that are strict local maxima and pass the gate with both ends closed. `significantPeakCount_eq_of_ends`: with neither end a peak, the code's count is the cut bar count. `barCount_le_significantPeakCount`: it is never less than the cut bar count. |
| (b), both ends closed | fails | Worked by hand, not stated in Lean; see below. |
| (c) | proved | `significantPeakCount_ge`. For an injective `f` of positive range within `ε` of `g₀`, and `θ > 0`, the gated count of `f` is at least the number of `g₀`'s cut bars of length at least `θ·(range g₀ + 2ε) + 2ε`. |
| (d) | proved | `gated_meanCount_ge`: on `gatedEnsemble` over a grid of distinct points, with every draw injective, of positive range and within `ε` of `g₀`, the mean count is at least (c)'s count. |
| The witness | proved | `gated_bound_witness`. The cut bar of `(0, 10, 9)` has length `1`, above the gate `θ·(10 + 2ε) + 2ε = 0.71` at `θ = 1/20`, `ε = 1/10`. So every injective list within `1/10` of it has a gated count of at least one. |

**What the closed convention lacks.** The code reads an interior peak with both ends cut (S70a, S70d). The closed convention reads the same peak with both ends closed, and the closed prominence can be larger (S70c). The two counts then part.
- *Example:* take `(1, 5, 0, 10)` at `θ = 0.45`, range `10`, gate `4.5`. The interior peak `5` has coded prominence `5 − max(1, 0) = 4`, below the gate. Its closed prominence is `5`, since it merges with `10`'s component at level `0`.
- *The two counts:* the code counts only the end peak `10`, so its count is `1`. The closed bar count is `2`, from the bar that never dies and the bar of length `5`.

So no closed-convention identity holds, and (c) and (d) are stated with both ends cut, as the brief allows. The cut identity needs the end correction `endPeakCount`. The lower bound in (c) needs none, since that term is nonnegative.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 6, as above.
- Clean-archive verify on `2dc4a130`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**(b).** S70d (`mem_significantPeaks`) reads the code's set as the interior peaks passing with both ends cut, together with the end peaks passing with both ends closed. Split that set by whether a vertex is an end.
- *The interior part* is the cut-convention gated count. An interior vertex that passes a positive gate is a peak, since a non-peak has prominence zero (`prominence_eq_zero`, S68c).
- *The ends* are `endPeakCount`.

The gated count is the bar count at `θ·range f` (`barCount_eq_gatedCount`).

**(c).** S79b on lists (`barCount_relative`), applied from `g₀` to `f` at the relative gate, gives `N(g₀; θ·range g₀ + 2ε(1 + θ)) ≤ N(f; θ·range f)`. Here `θ·range g₀ + 2ε(1 + θ) = θ·(range g₀ + 2ε) + 2ε`. Then (b)'s lower bound applies.

**(d).** The weights are nonnegative and sum to `1`, so the weighted mean of counts each at least `K` is at least `K` (`gated_meanCount`).

**The witness.** The range of a list within `1/10` of `(0, 10, 9)` is within `1/5` of `10` (`range_close`), so it is positive. The gate is `0.071·range(0, 10, 9)`, and at that gate the bar count is the gated count. Only the middle vertex passes, with cut prominence `1` (`global_max_cut`).

### 2026-11-27 — Stage 2: S131 and S135 proved

**Landed:** `53ab3061`, and the commit that adds this entry.

**Per statement.** `Spline/BSplineCoordinates.lean` and `BARS/PairIndependence.lean` hold 15 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-s131-s135.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| S131 (a) | proved | `divDiff_poly_eq_zero`: on distinct nodes, the divided difference of order `n ≥ 1` of a polynomial of degree below `n` is zero. `sum_bsplineWeight_poly`: `Σ_k w_k·p(t_{i+k}) = 0` for degree below `m`, with `w_k = bsplineWeight t m i k`. |
| S131 (b) | proved | `bspline_eq_forward`: `bspline t m i x = (−1)ᵐ·Σ_k w_k·(x − t_{i+k})₊^{m−1}`, in S128b's forward convention. |
| S131 (c) | proved | `bsplinePiece t m i j = (−1)ᵐ·Σ_{k ≤ j} w_k·(X − t_{i+k})^{m−1}`. `bspline_eq_piece`: the B-spline is this piece on `[t_{i+j}, t_{i+j+1})`. `bsplinePiece_jump`: at `t_{i+j}` the `(m − 1)`-th derivative jumps by `(−1)ᵐ·(m − 1)!·w_j`; left of `t_i` the piece is zero. `bsplineWeight_ne_zero`: every weight is nonzero. `bspline_knot_active`, the link with S126: a curve in the space with knot law `ν` whose pieces on the two sides of `t_{i+j}` are the B-spline's has `ν(t_{i+j}) ≠ 0`. So all `m + 1` knots are active. |
| S131's witness | proved | `hat_jumps`: on `0, 1, 2` the weights are `1, −2, 1`. These are the slope's jumps, since `(−1)²·1! = 1`. |
| S135 | proved | `iIndepFun_sumElim_of_pairs`: the pairs `(A_k, τ_k)` mutually independent and `A_k` independent of `τ_k` for each `k` give `iIndepFun (Sum.elim A τ)`, all `2K` variables. No measurability hypothesis is needed. `second_moment_fixed_count_pairs`: S129b under the hypotheses as posed. |
| S135's witness | proved | `pairs_witness`: one pair on `ℝ × ℝ` under `rademacher ⊗ ν`, the coordinates as amplitude and location, meets both hypotheses. |

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 15, as above.
- Clean-archive verify on `53ab3061`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**S131 (a)**, by induction on the order.
- *Order 1:* the two terms cancel.
- *The step:* write `p = (X − y_a)·q + p(y_a)`, with `q = p /ₘ (X − y_a)` of degree one less (`modByMonic_add_div`, `natDegree_divByMonic`).
  - *The linear part:* Leibniz's rule (`divDiff_mul_linear`) at `x = y_a` reduces it to the divided difference of `q` on the nodes after the first, zero by the induction.
  - *The constant part:* the recurrence (`divDiff_succ`) writes it as a difference of two zeros.

**S131 (b).** S128a gives backward powers `(t_{i+k} − x)₊^{m−1}`. Each is `(−1)^{m−1}·((x − t_{i+k})^{m−1} − (x − t_{i+k})₊^{m−1})` (`pow_eq_tpowF_add`), and the polynomial part `Σ_k w_k·(x − t_{i+k})^{m−1}` vanishes by (a).

**S131 (c).** On `[t_{i+j}, t_{i+j+1})` the forward power of index `k` is `(x − t_{i+k})^{m−1}` for `k ≤ j` and `0` for `k > j` (`tpowF_of_nonneg`, `tpowF_of_neg`). So the forward form is `bsplinePiece j` there.
- *The jump:* consecutive pieces differ by `(−1)ᵐ·w_j·(X − t_{i+j})^{m−1}`, whose `(m − 1)`-th derivative is the constant `(−1)ᵐ·(m − 1)!·w_j`.
- *Activeness:* if the knot law were zero at `t_{i+j}`, the two pieces would be equal (`piece_eq_of_knotLaw_zero`, S126). Then the jump would be zero, against a nonzero weight.

**S135**, through the measure characterization of independence (`iIndepFun_iff_measure_inter_preimage_eq_mul`). Take a finite set `S` of the `2K` indices with measurable sets.
- *Grouping:* the event is the intersection over `k` of the pair events `(A_k, τ_k)⁻¹(s_k × u_k)`, where `s_k`, `u_k` is the set attached to `A_k`, `τ_k` if it is in `S`, and `univ` otherwise.
- *Factoring:* the pairs' independence factors the event over `k`, and independence within each pair factors each pair event.
- *The `univ` factors* are `1`. The products split along `S = S.toLeft ⊔ S.toRight` (`prod_disjSum`, `prod_ite_mem`).

### 2026-11-27 — Stage 3: S132 proved

**Landed:** `964eda95`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/MatrixKernel.lean` holds 12 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-s132.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| S132 (a) | proved | `vecMeasure p = Σ_y p(y)·δ_y` and `matKernel P = x ↦ vecMeasure (P x)`. `isMarkovKernel_matKernel`: if the entries are nonnegative and the rows sum to 1, the result is a Markov kernel. Supporting: `vecMeasure_singleton`; `measure_eq_sum`, which says that on a finite discrete space a measure of a set is the sum of its point masses; `vecMeasure_isProb`. |
| S132 (b) | proved | `kpow_matKernel`: `kpow (matKernel P) n x {y} = Pⁿ(x, y)`. |
| S132 (c) | proved | `tv_eq_twice_best`: for two vectors of equal total, `Σ_y \|p(y) − q(y)\| = 2·Σ_{y : q(y) < p(y)} (p(y) − q(y))`. For every finite set `A`, `Σ_{y ∈ A} (p(y) − q(y))` is at most that excess. This is (c) for probability vectors and more. |
| S132 (d) | proved | `matKernel_invariant`: a stationary probability vector gives an invariant measure. `convergence_of_kpow`: under `δ·ν(y) ≤ Pʳ(x, y)` for every `x` and `y`, `Σ_y \|Pⁿ(x, y) − μ(y)\| ≤ 2·(1 − δ)^⌊n/r⌋`. This is S99a's bound, now derived from `kpow_dist_le`. |
| S132 (d)'s witness | proved | `convergence_witness`: `!![¾, ¼; ¼, ¾]` with `ν = μ = (½, ½)`, `δ = ½` and `r = 1`. The bound is `2·(½)ⁿ`. |
| S132 (e) | proved | `twoState_atom`: S104's `twoKernel a b` as `matKernel`, with level the state's value and `o = 0`. The level is zero exactly at `0`, and from state 1 one step reaches level 0 with mass `b`. State 0 stays with mass `1 − a`, the level is at most `K = 1`, and `twoLaw a b` is invariant. Both masses are at least `ε = min(b, 1 − a)`. |
| S132 (e) with S114c | proved | `twoState_half`: at `a = b = ½`, `atom_dist_le` gives `\|κⁿ(x, B) − π(B)\| ≤ (½)ⁿ` for every set `B`, with `ε = ½ < 1`. |

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 12, as above.
- Clean-archive verify on `964eda95`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** the root `Enthymemata.lean` does not elaborate at `964eda95`, and the cause is outside this stage.
- `ReversibleJump/RedrawRung.lean:43` and `ReversibleJump/ScanRate.lean:343` both declare `ReversibleJump.redraw_stationary`. ScanRate's comes from S120 (`e49d695d`).
- Importing both fails with "environment already contains". Builds by module name and the clean-archive verify by name do not import both, so they pass.
- The fix renames ScanRate's lemma, which states stationarity for one rung of the product scan, and its one use at line 391. That is a change to an existing module's statement, so it is left for a decision.

#### Methods

**S132 (a).** `vecMeasure p` is a finite sum of scaled Dirac masses, and its mass at `{y}` keeps the one term at `y` (`sum_eq_single`). On a discrete space every map is measurable (`Measurable.of_discrete`). For total mass 1: `measure_eq_sum` writes `m B` as the sum of `m {y}` over the points of `B` (`sum_measure_singleton`). At `B = univ` this is `Σ_y p(y) = 1`, passed through `ofReal_sum_of_nonneg`.

**S132 (b)**, by induction on `n`.
- `κⁿ⁺¹(x, {y})` is the integral of `κⁿ(·, {y})` against `κ(x, ·)` (`kpow_succ`, `Kernel.comp_apply'`).
- Against `vecMeasure (P x)` that integral splits over the sum (`lintegral_finsetSum_measure`, `lintegral_smul_measure`, `lintegral_dirac`). The result is `Σ_z P(x, z)·Pⁿ(z, y) = Pⁿ⁺¹(x, y)` (`pow_succ'`, `Matrix.mul_apply`).
- The entries of `Pⁿ` are nonnegative (`matPow_nonneg`), so `ofReal` passes through the sum.

**S132 (c).** Split the states at `{q < p}`.
- The two parts of `Σ (p − q)` add to `0`, so the part off `{q < p}` is minus the part on it.
- On `{q < p}`, `|p − q| = p − q`. Off it, `|p − q| = q − p`. So the total is twice the part on `{q < p}`.
- For a finite set `A`, dropping `A`'s terms off `{q < p}` (each `≤ 0`) and enlarging to all of `{q < p}` (each term positive) only increases the sum.

**S132 (d).**
- *Invariance:* on a discrete space two measures agree if they agree at every singleton (`Measure.ext_iff_singleton`). At `{y}` the bind is `Σ_x μ(x)·P(x, y) = μ(y)`.
- *Minorization as measures:* compare at any `B` through `measure_eq_sum`, point by point, using the entrywise bound.
- *The bound:* `kpow_dist_le` gives `|κⁿ(x, B) − μ(B)| ≤ (1 − δ)^⌊n/r⌋` for every `B`. Take `B = {y : μ(y) < Pⁿ(x, y)}`.
- *From sets to sums:* by (b), the real values of `κⁿ(x, B)` and `μ(B)` are sums over `B`. The rows of `Pⁿ` sum to 1 (`matPow_row_sum`), so (c) makes this set's excess half of `Σ_y |Pⁿ(x, y) − μ(y)|`.

**S132 (e).**
- From state 1, the set at level 0 is `{0}`, with mass `b`. At 0 the kernel stays with mass `1 − a`. Both are at least `min(b, 1 − a)`.
- Invariance is S104's reversibility (`twoLaw_reversible.stationary`), passed through (d)'s invariance lemma.
- At `a = b = ½` the law is a probability vector, so `atom_dist_le` applies with `K = 1`.

### 2026-11-27 — Stage 4: S133 proved, the induction closed

**Landed:** `d5081b5d`, and the commit that adds this entry.

**Per statement.** `Spline/FullMultiplicity.lean` holds 19 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-s133.lean`). No `sorry`, no axiom. The route the brief proposed went through as written, and the fallback was not needed.

| | Status | What it states |
|---|---|---|
| S133 (a) | proved | Let `ξ = t_j = t_{j+m−1}`. `bspline_left_vanish`: a B-spline of index below `j` is zero from `ξ` on. `bspline_right_vanish`: one of index from `j` on is zero before `ξ`. |
| S133 (b) | proved | `bspline_shift_congr`: a B-spline depends on its own `m + 1` knots only, at any shift of index. `clampedKnots_left`: the knots `t_{min(k, j+m−1)}` are clamped on `[lo, ξ]` with `j` functions. `clampedKnots_right`: the knots `t_{k+j}` are clamped on `[ξ, hi]` with `n − j` functions. Each needs a gap, `t_{j−1} < ξ` and `ξ < t_{j+m}` respectively. `bspline_left_eq` and `bspline_right_eq`: each side's functions are the B-splines of its own sequence. `clamped_right_eq`: on the right side this holds for the clamped basis too, at `hi`. |
| S133 (c) | proved | `det_split_of_lower_zero`: if the functions of index below `j` vanish at the sites from `j` on, the determinant is the product of the two diagonal blocks'. `collocation_det_split`: the collocation determinant is the left knots' determinant at the first `j` sites times the right knots' at the others. It needs only sites in their supports, not that they increase. `clamped_det_split`: the same with the last support closed at `hi`; the right factor is then the right knots' clamped basis. |
| S133 (d) | proved | `h461_clamped_full`: `h461` on clamped knots of order `m ≥ 2` at every interior multiplicity, with no premise on the multiplicities. `fullRank_iff_greedy_clamped_full`: the greedy check with no premise. With a site at `hi`: `h461_clampedBasis_full` and `fullRank_iff_greedy_clampedLR_full`. |
| S133's witness | proved | `schoenberg_whitney_nonsingular_full`: cubic knots on `[0, 1]` with `½` of multiplicity four, two sides of four functions each. The sites are `0, ⅛, ¼, ⅜, ½, ⅝, ¾, ⅞`; the fifth support is closed at `½`, so a site sits at `½` itself. `cubicKnotsFull_not_mult`: S124b's premise fails on these knots. `schoenberg_whitney_nonsingular_full_hi`: the same basis closed at `1`, with the last site at `1`. |

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 19, as above.
- Clean-archive verify on `d5081b5d`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**S133 (a).** Both are `bspline_eq_zero_of_not_mem`, which says a B-spline vanishes off `[t_k, t_{k+m})`.
- *Left side:* for `k < j`, `t_{k+m} ≤ t_{j+m−1} = ξ`, so `[t_k, t_{k+m})` lies below `ξ`.
- *Right side:* for `k ≥ j`, `t_k ≥ t_j = ξ`.

**S133 (b).**
- *Locality*, by induction on the order along the recurrence. The order-1 indicator and each weight `w_{i,m}` read only `t_i` and `t_{i+m}`. So two sequences that agree, after a shift by `j`, on `t_i, …, t_{i+m}` give the same B-spline.
- *The left knots:* they agree with `t` up to `t_{j+m−1}` and stay at `ξ` after it.
  - Clamping at `lo` is `t`'s.
  - Clamping at `ξ` holds because indices from `j` to `j + m − 1` all carry `ξ`.
  - The interior knots `t_m, …, t_{j−1}` lie below `ξ` because `t_{j−1} < ξ`.
- *The right knots:* they are `t` shifted by `j`. They start with `m` copies of `ξ` and end at `hi`. Their interior knots lie above `ξ` because `ξ < t_{j+m}`.
- *Where the gaps come from:* both follow from the sites. A site in support `k` forces `t_k < t_{k+m}`, so applying this at `k = j − 1` and `k = j` gives the two gaps.
- *Multiplicity above `m`:* such a knot leaves some support empty, so it admits no sites, and there the theorem holds vacuously.
- *The clamped basis on the right:* at `hi` both sides are the last unit vector (`clamped_at_hi'`). Elsewhere, both are B-splines.

**S133 (c).**
- *Block form:* reorder `Fin n` as `Fin j ⊕ Fin (n − j)` (`finSumFinEquiv`); this leaves the determinant unchanged (`det_submatrix_equiv_self`). Write the matrix in blocks (`fromBlocks_toBlocks`). The lower-left block is zero by hypothesis, so `det_fromBlocks_zero₂₁` gives the product.
- *For the collocation matrix:* a site `s_i` with `i ≥ j` satisfies `s_i ≥ t_i ≥ ξ`. By (a), the left functions vanish there. The diagonal blocks are each side's own B-splines by (b).
- *For the clamped matrix:* a site at `hi` meets the left functions as zero entries of the last unit vector, since `k < j < n − 1`. The left sites lie below `ξ < hi`, where the clamped functions are the B-splines.

**S133 (d)**, by strong induction on `n`, which measures the same thing as the brief's count of knots of full multiplicity.
- *No such knot:* S124b's premise holds, and `h461_clamped_mult` (or `h461_clampedBasis_mult`) applies.
- *Otherwise:* split at one such knot `t_j = t_{j+m−1}` with `m ≤ j` and `j + m ≤ n`. The two sides have `j < n` and `n − j < n` functions, and (c) factors the determinant. Each factor is nonzero by the induction:
  - The sites carry over: the left ones are a prefix, the right ones a shift. Their support conditions are `t`'s conditions read through (b).
  - With a site at `hi`, the left factor is a B-spline matrix, closed by the B-spline form just proved. The right factor goes to the induction.
- *The greedy forms* are S124c's argument with `h461_clamped_full` or `h461_clampedBasis_full` in place of the bounded-multiplicity theorem.

### 2026-11-27 — Stage 5: S134 proved, with no named hypotheses

**Landed:** `d9c7c733`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/UnitInfoDensity.lean` holds 23 theorems and two definitions, `sqrtCov` and `unitInfoDensity`. All 23 rest on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-s134.lean`). No `sorry`, no axiom. Mathlib states neither (b) nor (c) as a lemma, but both follow from what it holds. So the fallback's named hypotheses were not needed. The statements take `σ² > 0` and `m > −1`, which covers the brief's `m > 0`.

| | Status | What it states |
|---|---|---|
| S134 (a) | proved | `sqrtFactor_sq`: `(I + c·H)² = I + m·H` for `c = √(m + 1) − 1` and `m ≥ −1`. `sqrtFactor_det`: `det(I + c·H) = (√(m + 1))ᵖ`. With `A = sqrtCov Z σ² m = σ·(I + c·H)`: `sqrtCov_mul_transpose` gives `A·Aᵀ = σ²·(I + m·H)`, and `sqrtCov_det` gives `det A = σⁿ·(√(m + 1))ᵖ`. `sqrtCov_transpose`: `A` is symmetric. |
| S134 (b) | proved | `pi_gaussianReal_eq_withDensity`: `n` independent standard normals have density `Π_i φ(x_i)` against Lebesgue measure. `pi_gaussianReal_density`: that density is `(2π)^{−n/2}·exp(−x·x/2)`. |
| S134 (c) | proved | `map_mulVec_withDensity`: if `det A ≠ 0` and `q` is measurable, then under `x ↦ A·x` Lebesgue measure with density `q` goes to Lebesgue measure with density `q(A⁻¹y)/\|det A\|`. |
| S134 (d) | proved | `gaussian_law_eq`: two random vectors in `ℝ^ι`, on any probability spaces, have one law if both laws are Gaussian with one mean and one matrix of coordinate covariances. `variance_dual`: `Var[L∘X] = Σ_k Σ_l L(e_k)·L(e_l)·cov(X_k, X_l)`. The stage applies (d) to `A·η` and S121a's `y`. |
| S134 (e) | proved | `density_of_unitInfo_cov`: a centred Gaussian vector of covariance `σ²·(I + m·H)` has density `unitInfoDensity`, which is `(2πσ²)^{−n/2}·(m + 1)^{−p/2}·exp(−a/(2σ²))` with `a = yᵀy − (m/(m + 1))·bᵀG⁻¹b`. `unitInfo_density`: under S121a's hypotheses, `y = Zβ + ε` has that density. |
| (e)'s supporting lemmas | proved | `sqrtCov_quadratic`: `(A⁻¹y)·(A⁻¹y) = a/σ²`. `isGaussian_pi_gaussianReal`, `integral_pi_gaussianReal`, `covariance_pi_gaussianReal`: the standard vector is a centred Gaussian vector of covariance `I`. `mulVec_pi_gaussianReal`: `A·η` is a centred Gaussian vector of covariance `A·Aᵀ`. Also `prod_gaussianPDFReal` and `covariance_sum_mul_sum`. |
| (e)'s hypotheses | satisfiable | `sqrtCov_gaussian`: `A·η` meets all three hypotheses of `density_of_unitInfo_cov`, for every `Z` with `G` invertible, `σ² ≥ 0` and `m ≥ −1`. |
| S134's witness | proved | `unitInfoDensity_witness`: at `Z = (1, 1)ᵀ` the density is `(2πσ²)^{−1}·(m + 1)^{−1/2}·exp(−(y₀² + y₁² − (m/(m + 1))·(y₀ + y₁)²/2)/(2σ²))`. `unitInfo_density_witness`: the law of `A·η` at this `Z` is Lebesgue measure with that density. |

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 23, as above.
- Clean-archive verify on `821f0c83`, which holds `d9c7c733` and the rename below: root build (4023 jobs), axioms and meta-CI exit 0, no `sorryAx`. This verify builds the root `Enthymemata`, not only the module. The verifies of stages 1 to 4 built their modules by name and did not cover the root.

**The root build, repaired** (the stage 3 follow-up, decided by the supervising session):
- `821f0c83` renames ScanRate's `redraw_stationary` to `redrawFam_stationary`, with its one use. RedrawRung's lemma, the earlier, keeps the name.
- The root had not elaborated since `e49d695d` (S120). From that commit on, `RedrawRung` (`51523194`) and `ScanRate` both declared `ReversibleJump.redraw_stationary`.
- The root's only other output is two existing `sorry` warnings, at `CumulativeField/Local.lean:52` and `Stability.lean:85`. They are outside this brief.

**Follow-ups:**
- `UnitInfoMarginal.lean`'s module docstring still says that S121c is left. That module was left alone, as an existing one.

#### Methods

**S134 (a).**
- *The square:* `H² = H`, so `(I + c·H)² = I + (2c + c²)·H`. Since `c + 1 = √(m + 1)`, `2c + c² = (c + 1)² − 1 = m` (`Real.sq_sqrt`).
- *The determinant:* S121b's `det(I + m·H) = (m + 1)ᵖ` with `c` in place of `m` gives `(c + 1)ᵖ`.
- *The product:* `H` is symmetric (`hatMat_symm`), so `A` is too, and `A·Aᵀ = A² = σ²·(I + m·H)`.

**S134 (b).** Lebesgue measure on `ℝ^ι` is the product of the coordinate measures. So `Measure.pi_eq` reduces the identity to boxes `Π_i s_i`.
- *On a box,* the density's integral is that of `Π_i 1_{s_i}φ(x_i)`. That product is integrable because each factor is (`Integrable.fintype_prod`).
- *Factoring:* its Bochner integral factors (`integral_fintype_prod_eq_prod`), and each factor is `gaussianReal(s_i)` (`gaussianReal_apply_eq_integral`).
- *Lebesgue and Bochner integrals* agree through `ofReal` for a nonnegative integrable function (`ofReal_integral_eq_lintegral_ofReal`).

**S134 (c).**
- *The scaling:* Lebesgue measure pushed through `x ↦ Ax` is `|det A|⁻¹` times itself (`map_linearMap_addHaar_pi_eq_smul_addHaar`).
- *The density:* rewrite `∫_B q(A⁻¹y)/|det A| dy` as an integral against the pushed measure, scaled back (`lintegral_map`, `lintegral_smul_measure`). The result is `∫_{A⁻¹B} q(x) dx`, the image measure of `B`.

**S134 (d).**
- *Determination:* finite measures with one characteristic function on the dual are equal (`Measure.ext_of_charFunDual`). For a Gaussian law, that function is `exp(i·E[L∘X] − Var[L∘X]/2)` (`HasGaussianLaw.charFunDual_map_eq`).
- *The mean* passes through `L` (`integral_comp_comm`).
- *The variance:* write `L x = Σ_k L(e_k)·x_k` (`pi_eq_sum_univ'`). The variance is then the double sum of covariances (`variance_fun_sum`, `covariance_const_mul_left/right`). The coordinates are square-integrable because they are Gaussian (`HasGaussianLaw.eval`, `memLp_two`).
- So the mean and the covariances fix the characteristic function, and with it the law.

**S134 (e).**
- *The standard vector `η`:*
  - *Gaussian:* its image in Euclidean space is `stdGaussian` (`map_pi_eq_stdGaussian`), which is Gaussian, so `η` is too (`isGaussian_map_equiv_iff`).
  - *Covariance `I`:* `stdGaussian` is `multivariateGaussian 0 I`, whose coordinate covariances are `I` (`covariance_eval_multivariateGaussian`). They pull back through the measurable equivalence (`covariance_map_equiv`).
  - *Centred:* the mean, coordinate by coordinate, is the standard normal's (`eval_integral`, `integral_eval`).
- *`A·η`:* a continuous linear image of a Gaussian vector is Gaussian (`HasGaussianLaw.map_fun`). Its mean is `A` times `η`'s. Its covariances are bilinear in the rows of `A` (`covariance_fun_sum_left/right`), so they are `(A·Aᵀ)_{ij} = σ²·(I + m·H)_{ij}` by (a).
- *The law:* by (d), `y` and `A·η` have one law. By (b) and (c), that law has density `|det A|⁻¹·Π_i φ((A⁻¹y)_i) = |det A|⁻¹·(2π)^{−n/2}·exp(−(A⁻¹y)·(A⁻¹y)/2)`.
- *The quadratic form:* `(A⁻¹y)·(A⁻¹y) = yᵀ(A·Aᵀ)⁻¹y`. By S121b's inverse, `(σ²·(I + m·H))⁻¹ = σ⁻²·(I − (m/(m + 1))·H)`, so the form is `a/σ²` (`unitInfo_quadratic`).
- *The constant:* with `det A = σⁿ·(√(m + 1))ᵖ`, the density is the posed one.
