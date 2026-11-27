# The recorded follow-ups, then the rest of Levin and Peres: statements S107 to S125

Posed 2026-11-26 at the user's direction ("follow ups then levin in peres"). It follows the [Dirichlet form and Poincaré brief](dirichlet-form-and-poincare-statements-brief.md), closed the same day. Part 1 takes up what the earlier reports left as follow-ups. Part 2 poses what that brief listed under "Assumed, and not posed" from Levin and Peres. S114 and S120 stand apart, for the reasons given at each. Part 3 poses four rows of stage 1's ledger.

## Why

- **Follow-ups are scattered over seven reports.** Some were closed by later statements and never marked. Stage 1 is a ledger that says which are open.
- **S102 is on a matrix expression.** Its path form (S102d) is open, so no statement yet says that the bound is on an expected square, and Theorem 12.21 cannot be stated as a probability.
- **Two kernels stand for one scan.** S98d composes the rungs' lifted steps; S99c uses the product kernel. Their identity is not proved.
- **The gate is joined to the chain in prose.** `gateFamily_downClosed` is the seam; no statement instantiates S99b at a candidate set under the gate.
- **The Dirichlet brief stopped short of four results** of the source: the gap as an eigenvalue, the lower half of the bottleneck theorem, and the two comparisons of mixing time with relaxation time.
- **Knots in ℝ** rest on Roberts and Rosenthal's Theorem 4 as a cited premise. The convergence theorem itself is S99a's argument on a measurable space.

## Sources

Paths are under `D:\aghado01\bibliotecha\codices`.

| Source | Where | For |
|---|---|---|
| Levin and Peres, § 12.2: Theorems 12.4 and 12.5 with their proofs | `Levin2019/levin_ch12_…`, lines 80 to 160 | S118, S119 |
| § 12.7: Theorem 12.21 and its proof | `levin_ch12_…`, lines 486 to 575 | S115 |
| § 13.2.1: Lemma 13.7, Remark 13.8 | `levin_ch13_…`, lines 91 to 115 | S116 |
| § 13.2.3: the lower bound of Theorem 13.10, Lemma 13.11 | `levin_ch13_…`, lines 165 to 223 | S117 |
| Meyn and Tweedie, Theorem 16.2.4 | `MeynTweedie2005/meyn_tweedie_ch16_…`, line 384 | S114 |
| Schumaker, Lemmas 4.51 and 4.52, Theorem 4.53 and its proof | `Schumaker2007/Schumaker_Ch04_…`, lines 1378 to 1438 | S112 |
| Schumaker, Theorem S.2 | `Schumaker2007/Schumaker_Ch14_…`, lines 43 to 53 | S113 |

## The setting

In Lean, beside what the two earlier briefs list: `MeanSquare.lean` (`moment2`, `mseMatrix`, `mse_le`, `MixingBound`), `ProductScan.lean` (`prodKernel`, `prodScanKernel`, `rungKernel`, `converges_of_reach`, `scan_converges`), `TemperingScan.lean` (`liftRung`, `compList`, `scanKernel`), `GateFamily.lean` (`gateFamily`, `gateFamily_downClosed`), `KnotInsertion.lean` (`knot_insertion`, `Gate`, `gate_removeAt`, `gate_knotFree`), `Spline/ZeroCount.lean` and `Spline/Rolle.lean` (`Theorem453`, `rolle450`, `theorem453_simple_of_rolle`), `PeakCountGate.lean` (`peakCount_upper_fails`), and the Dirichlet brief's four modules (`Poincare`, `flow`, `dirichletForm`, `RevChain`, `SolvesPoisson`, `variance_le_paths`, `canonPath`).

## Part 1: the follow-ups

**The ledger** (stage 1; no Lean). One table in the report: every follow-up bullet in the reports of the free-knot, spline-space, noise-law, peak-prominence, barcode, scan and Dirichlet briefs, with its state now. The states are: closed, with the statement or commit that closed it; open and posed here, with its number; open and not posed, with one line on what it would take and whether it is Lean work, code work, a wait on Mathlib or the user's decision. The supervising session poses from the last group after the user has read it.

**S107. The path form of S102** (S102d). P a stochastic matrix with nonnegative entries on a finite type. For n ≥ 1 and a start x, a path is ω : Fin n → X with weight W_x(ω) = [ω₀ = x]·∏_{i+1<n} P(ωᵢ, ωᵢ₊₁).
- **(a) A law.** The weights are nonnegative and sum to one.
- **(b) One time.** Σ_ω W_x(ω)·φ(ω_s) = Σ_y Pˢ(x, y)·φ(y).
- **(c) Two times.** For s ≤ t: Σ_ω W_x(ω)·φ(ω_s)·ψ(ω_t) = Σ_y Pˢ(x, y)·φ(y)·Σ_z Pᵗ⁻ˢ(y, z)·ψ(z).
- **(d) The path form.** Σ_ω W_x(ω)·((1/n)·Σ_i g(ωᵢ) − μ(g))² = `mseMatrix P μ g x n`. So `mseMatrix` is nonnegative, and `mse_le`, `scan_mse_le` and `RevChain.stationary_mse_le` bound an expected square.
- **(e) The shift.** For a function Φ of the last t states of a path of length r + t: Σ_ω W_x(ω)·Φ = Σ_y Pʳ(x, y)·Σ_{ω′} W_y(ω′)·Φ(ω′), ω′ of length t. So S106g's expression is the expected square of the average over the times r, …, r + t − 1.
- **Witness.** `iidMatrix`: every path from x of length n has weight 2^{−(n−1)}.

**S108. The product kernel is the composed lifts.** `compList` of the rungs' lifted steps `liftRung i (k i)`, taken in the order of `Fin L`, equals `prodKernel k`; and in any other order, if cheap. So `scanKernel π k pairs = prodScanKernel π k pairs`, and S98d and S99c are about one kernel.

**S109. The gate's family as an instance.** `gateFamily` lives in `Finset ℝ`; `ReachHyp` asks for a finite type of candidates. Let `cand` be a finite set of knot locations, C its subtype, and F the sets of candidates whose knot set passes the gate.
- **(a)** F is `DownClosed`, and contains ∅ when the knot-free configuration passes the gate.
- **(b)** A target positive exactly on F, a death move that proposes each knot and a birth move that proposes each candidate whose addition passes the gate give `ReachHyp`. Bundle the consequences at the gate: S97, S99b, S102f, S105c and S106h.
- **(c)** The same on every rung of S99c, all rungs over F.
- **Witness.** Data sites, weights and candidates for which F is neither everything nor ∅ alone.

**S110. A reference rung.** A rung that redraws: k(s, t) = ν(t), ν its normalized target.
- **(a)** It is stochastic and reversible for ν.
- **(b)** In `prodScanKernel`, let every rung be either under `ReachHyp` with its `rungKernel` or a redraw with ∅ in its support. Then S99c's conclusion holds: the scan converges to the normalized product target from every configuration of positive weight, at `scan_converges`'s rate.
- **Witness.** Two rungs, one of each kind.

**S111. S79d with closed ends.** The upper half of S79a fails with no end cut as well. As the stage 9 report records it: for 0 < a ≤ ε, the zigzag (−a, a, −a, a, −a) and the flat curve lie within ε on [0, 4], and with both ends closed the zigzag's count at gate 2a exceeds the flat curve's count at 2a − 2ε, 2 against 1.

**S112. Theorem 4.53 at repeated knots.** `Theorem453 m μ` for every multiplicity with 1 ≤ μ ≤ m.
- **(a) The step for a continuous spline.** If every multiplicity is below m, the spline is continuous and S82's Rolle step applies. So `Theorem453 (m − 1) μ` gives `Theorem453 m μ` there. The derivative's space keeps the multiplicities, so a knot of multiplicity m − 1 is a full one at order m − 1: the step alone reaches simple knots only, which is `theorem453_simple_of_rolle`.
- **(b) Knots of full multiplicity.** Lemma 4.51 splits a knot of multiplicity m into a simple one and one of multiplicity m − 1 without losing zeros, and Lemma 4.52 does it at every such knot. With (a) and the base case at order 1 this is the theorem at every multiplicity.
- **(c)** With (b), restate without the premise each result the stage 9 report lists as resting on `Theorem453`.
- If (b) does not close, land (a) as the conditional step, say what Lemma 4.51 lacks, and leave the theorem at simple knots.

**S113. Knot insertion at an existing knot** (Theorem S.2 in full). `knot_insertion` with z equal to an existing knot, raising its multiplicity, up to multiplicity m. Then `gate_removeAt` for lowering a multiplicity, if the identity gives it.

## Part 2: Levin and Peres

Every statement is on a Poincaré constant or an eigenpair given as a hypothesis, as in the Dirichlet brief. `RevChain P μ` is that brief's setting.

**S115. Theorem 12.21 as a probability** (needs S107). Under S106d's hypotheses, for η > 0, a burn-in r and t ≥ 1, let D be the paths of length r + t from x on which |(1/t)·Σ_{i<t} h(ω_{r+i}) − μ(h)| ≥ η.
- **(a) Chebyshev for the path law.** W_x{|Z| ≥ η} ≤ Σ_ω W_x(ω)·Z(ω)²/η².
- **(b) The bound.** W_x(D) ≤ 2·Var_μ(h)/(c·t·η²) + ½·Σ_y |Pʳ(x, y) − μ(y)|. *The route:* by S107e, W_x(D) = Σ_y Pʳ(x, y)·p(y) with 0 ≤ p ≤ 1 the same probability without burn-in from y; the stationary average of p is bounded by (a) with S106d.
- **(c) The source's form** (12.29). If ½·Σ_y |Pʳ(x, y) − μ(y)| ≤ ε/2 and t ≥ 4·Var_μ(h)/(η²·ε·c), then W_x(D) ≤ ε.
- **(d) Instance** at S99b's chain.

**S116. The gap is an eigenvalue** (Lemma 13.7, Remark 13.8). `RevChain P μ` with μ positive everywhere and at least two states.
- **(a)** The Poincaré constants of P's flow have a largest element c*, and some f with μ(f) = 0 and ‖f‖ = 1 has ℰ(f) = c*.
- **(b)** Pf = (1 − c*)·f. *The route:* ℰ(u) − c*·‖u‖² is nonnegative on the functions of mean zero and vanishes at f, so its two-function form vanishes at (f, u) for every such u.
- **(c)** Every g ≠ 0 with Pg = λ·g and λ ≠ 1 has μ(g) = 0 and λ ≤ 1 − c*. So 1 − c* is the largest eigenvalue of P on the functions of mean zero, the source's λ₂.
- **(d)** c* > 0 exactly when every g with Pg = g is constant.
- **Witness.** The two-state kernel: c* = a + b, with the eigenvalue 1 − a − b.

**S117. The lower half of the bottleneck theorem** (Theorem 13.10, Lemma 13.11). Q a symmetric flow with Σ_y Q(x, y) ≤ μ(x), μ a probability vector, and φ ≥ 0 with φ·μ(S) ≤ Q(S, Sᶜ) for every set S of mass at most ½.
- **(a) Lemma 13.11.** For ψ ≥ 0 whose positive set has mass at most ½: (φ²/2)·‖ψ‖² ≤ ℰ_Q(ψ). *The route:* Σ_{x,y} Q(x, y)·|ψ(x)² − ψ(y)²| is at least 2·φ·‖ψ‖² by summing the flows out of the level sets of ψ², and at most √(2·ℰ(ψ))·2·‖ψ‖ by the Cauchy–Schwarz inequality. The level sets by an integral over the level or by induction on the values: the chip's choice.
- **(b) Parts.** For any level M, with f₊ and f₋ the positive and negative parts of f − M: ℰ(f₊) + ℰ(f₋) ≤ ℰ(f).
- **(c) The constant.** φ²/2 is a Poincaré constant of (Q, μ), by (a) and (b) at a median of f. This replaces the source's use of an eigenfunction. With S104: the largest constant lies between φ²/2 and 2·φ at the best φ.
- **Witness.** The two-state kernel, with both sides computed.
- If the level sets outgrow the stage, land (b) and (c) from (a) as a hypothesis, and say what (a) lacks.

**S118. Mixing from the two-step constant** (the content of Theorem 12.4). `RevChain P μ`.
- **(a) Contraction.** ℰ of P²'s flow is ‖u‖² − ‖Pu‖². So if c₂ is a Poincaré constant of P²'s flow, ‖Pᵗu‖² ≤ (1 − c₂)ᵗ·‖u‖² for μ(u) = 0.
- **(b) The bound.** For x of positive mass and every t: (Σ_y |Pᵗ(x, y) − μ(y)|)² ≤ (1 − c₂)ᵗ·(1/μ(x) − 1). *The route:* Pᵗ(x, y)/μ(y) − 1 is Pᵗ applied to the function that is 1/μ(x) − 1 at x and −1 elsewhere, which has mean zero and squared norm 1/μ(x) − 1.
- **(c) From stays.** If P(x, x) ≥ a ≥ 0 at every state of positive mass and c is a Poincaré constant of P's flow, then 2·a·c is one of P²'s. A lazy chain has a = ½.
- **(d) From one stay,** if it closes: for S99b's chain with q₀ as in S105c and σ = K(∅, ∅) > 0, q₀·min(q₀, σ)/(|C| + 1) is a Poincaré constant of K²'s flow. *The route:* S105b on K²'s flow, with paths of two-step edges through ∅ and a stay at ∅ where the parity needs it.
- **(e) Instance.** At S99b's chain, (b) with (d): a rate that is polynomial in |C|, where S99b's δ is a product of 2·|C| + 1 step probabilities, at the price of the start's mass.
- **Witness.** The two-state kernel: c₂ = 1 − (1 − a − b)², with (b) attained when a = b.

**S119. An eigenvalue bounds mixing from below** (the content of Theorem 12.5). P a stochastic matrix with nonnegative entries and μ a stationary probability vector. No reversibility.
- **(a)** If Pf = λ·f with λ ≠ 1, then μ(f) = 0.
- **(b)** If also f ≠ 0, then |λ|ᵗ ≤ Σ_y |Pᵗ(x, y) − μ(y)| at any x where |f| is largest.
- **(c)** Under `MixingBound P μ A r ρ` with μ zero off A and f not zero on A: |λ|ʳ ≤ ρ.
- **(d)** With S116: (1 − c*)ᵗ ≤ max_x Σ_y |Pᵗ(x, y) − μ(y)|. No bound on mixing beats the gap.
- **Witness.** The two-state kernel, with (b) attained when a = b.
- *Why it matters.* It holds for the scan, which is not reversible, at each of its real eigenvalues.

## Part 3: from the ledger

Posed 2026-11-26, after the user read stage 1's ledger ("Yes, pose the four"). The other open rows of the ledger stay unposed.

**S121. E2's marginal at the unit-information prior** (ledger: "the Gaussian convolution behind E2's marginal"). Z an n × p design with G = ZᵀZ invertible, σ² > 0, m > 0, β Gaussian with mean zero and covariance m·σ²·G⁻¹, and ε Gaussian with mean zero and covariance σ²·I, jointly Gaussian and uncorrelated.
- **(a) The law.** y = Zβ + ε is Gaussian (`BASS.gaussian_linear_response`) with mean zero and covariance σ²·(I + m·H), H = Z·G⁻¹·Zᵀ.
- **(b) The algebra.** H is a symmetric projection of trace p. So (I + m·H)·(I − (m/(m + 1))·H) = I and det(I + m·H) = (m + 1)ᵖ. The quadratic form of the inverse at y is E2's scale, yᵀy − (m/(m + 1))·bᵀG⁻¹b with b = Zᵀy, which `unitInfo_scale_eq` already rewrites.
- **(c) The density,** if Mathlib gives the density of a nondegenerate Gaussian vector: it is (2πσ²)^{−n/2}·(m + 1)^{−p/2}·exp(−a/(2σ²)) with a the scale of (b). If it does not, say what is missing and leave (a) and (b).
- **Witness.** One column and two sites, with H, the inverse and the determinant written out.
- *Why it matters.* The theory brief lists "the Gaussian integral behind the marginal" as cited with no Lean target. (a) and (b) are that integral's content without the integral.

**S122. The second derivative under the affine map, as one statement** (ledger: "g″ as one statement"). For f with `HasDerivAt f f₁ u` near u and `HasDerivAt f′ f₂ u`, and g(x) = s·f((x − x₀)/s) + b with s > 0: g′(x₀ + s·u) = f₁ and g″(x₀ + s·u) = f₂/s as `HasDerivAt` facts, so the curvature of g at x₀ + s·u is the curvature of f at u divided by s. This is `hasDerivAt_affine_unit` and `curvature_affine` joined on g. *Witness:* a parabola.

**S123. S92 on S70's set** (ledger). An `Ensemble` whose `peaks i` is draw i's set of gated peaks from S70. S92's statements at it: additivity, the window's intensity as the mean number of gated peaks, the binned values, and the coverage. If cheap, with S79's lower half: where every draw lies in the band of S80, the mean gated count at gate g is at least the reference's count at g + 2ε.

**S124. Theorem 4.61 at every order** (ledger: "Theorem 4.61 itself"; Schumaker Theorems 4.56 and 4.61, `Schumaker_Ch04_…`, lines 1462 to 1472 and 1550 on). The premise `h461` of `fullRank_of_selection` and `fullRank_iff_greedy` for the B-splines of order m: sites strictly increasing, each in its B-spline's support, give a nonsingular collocation matrix.
- **(a) Simple interior knots,** the engine's case, with the clamped ends: from `theorem453_simple_of_rolle` through Theorem 4.56's count, n − 1 zeros at most for a combination of n B-splines that vanishes on no interval. This part does not wait on S112b.
- **(b) Repeated knots,** after S112b, if it lands.
- **(c)** `fullRank_iff_greedy` with no premise for the clamped basis of every order, at the multiplicities (a) and (b) reach. `h461_hat` stays as the order-2 instance.
- **Witness.** A cubic basis with a site outside its B-spline's support, and the determinant zero.
- If Theorem 4.56 outgrows the stage, land what it needs as named lemmas and say what is left.

**S125. Lemmas 4.51 and 4.52** (posed 2026-11-26 on the user's word, "Pose it", after stage 5 left S112b on `Lemma452` as a premise; Schumaker, `Schumaker_Ch04_…`, lines 1378 to 1412, with Definitions 4.45 to 4.47 at lines 1271 to 1330).
- **A corrected reading.** The source's formula for s_δ is off by (m − 1)! in its first term and in the corrections, so (4.123) fails in the constant term at order 3 and above. The form to prove is the one below. It is not in the codex's `errata.md`.
- **(a) The expansion at a knot.** Near a break ξ a curve of the carrier is p_L + Σ_{i<m} cᵢ·(x − ξ)₊ⁱ/i!, with cᵢ the jump of the i-th derivative at ξ.
- **(b) Lemma 4.51's curve.** For δ > 0 below the distance to the previous break: s_δ = p_L + c₀·(x − ξ + δ)₊^{m−1}/δ^{m−1} + Σ_{i=1}^{m−1} (cᵢ − δ^{−i}·c₀·(m − 1)!/(m − i − 1)!)·(x − ξ)₊ⁱ/i!, as a `PiecewisePoly` with breaks at ξ − δ and ξ. It equals s off (ξ − δ, ξ), which is (4.123), and lies in the space with multiplicity 1 at ξ − δ and m − 1 at ξ. The mirrored curve has its simple knot at ξ + δ.
- **(c) The sandwich** (4.124), with an explicit threshold in place of the source's limit. On [ξ − δ, ξ], s_δ − p_L = c₀·((x − ξ + δ)/δ)^{m−1}. For δ ≤ min(1, |c₀|/Σ_{i≥1} |cᵢ|/i!), s_δ lies between p_L and p_R there. When c₀ = 0 the curve is already continuous at ξ and s itself serves.
- **(d) Lemma 4.52's count.** Splitting every knot of multiplicity m, to the side the source's rule picks at an isolated zero, loses no zeros: `zeroCount` of s is at most that of s_δ, with the total multiplicity kept.
- **(e) The premise discharged.** `Lemma452 m` for every m ≥ 2. So `theorem453_of_lemma452` gives Theorem 4.53 at every multiplicity with no premise, S112c restates the results that rested on `Theorem453`, and S124b holds with no premise.
- **Witness.** Order 3 with one triple knot: s_δ written out, with (4.123) checked in the constant term, where the source's form fails.
- If (d) outgrows the stage, land (a) to (c), which is Lemma 4.51 in full, and say what (d) lacks.
- *Checked outside Lean* (`lemma451_check.py`, seed 20261129): over 2000 cases at orders 2 to 6, the corrected s_δ equals s to the right of ξ, is continuous at ξ, and meets the sandwich at (c)'s threshold to rounding; the source's form misses (4.123) at every order from 3.

## Part 4: the two that were left

Posed 2026-11-26 on the user's word ("S124a and S125d"), after the brief closed to its fallbacks. Each takes up what a stage report named as lacking; the reports of stages 13, 14 and 15 hold the detail.

**S124a and S124c, the remainder** (stage 16; Schumaker, Theorem 4.61 and its proof, `Schumaker_Ch04_…`, from line 1550). On the clamped basis of order m with simple interior knots.
- **(a) The curve.** A block's draw Σ_{i=l}^{r} cᵢNᵢ as the explicit combination of `clampedCurve`s, whose pieces are the `bsplinePoly`s on every span.
- **(b) The ends take their share.** Where the block's draw is zero up to t_l with l ≥ m, the left end counts l. With 0 < l < m, the block's B-splines vanish at lo to order at least l, by induction through `derivative_bsplinePoly`. On the right the mirror holds, with n − 1 − r.
- **(c) The count on a block.** A block draw with c_l ≠ 0 that vanishes on no span inside has at most r − l zeros between its ends. This is Theorem 4.53's n − 1 less (b).
- **(d) The case split.** l the first nonzero coefficient, r the first index after it at which the draw vanishes on a span; `local_independence` zeroes the coefficients there; the case t_l = y_l apart.
- **(e) Theorem 4.61 and the premise.** Sites strictly increasing, each meeting `InSupport` as it stands, give a nonsingular collocation matrix: `h461` for the clamped basis. So `fullRank_iff_greedy` holds there with no premise.
- **Witness.** The clamped cubic basis with one interior knot and five sites, one in each support, with the determinant nonzero; beside stage 13's site outside its support.
- Each part that closes lands as a named lemma. If one does not, say what it lacks and stop there.

**S125d and S125e, with what hangs on them** (stage 17; Schumaker, Lemma 4.52 and its proof, lines 1408 to 1424).
- **(a) The mirrored curve,** with its simple knot at ξ + δ, and its membership, as `splitCurve` has them.
- **(b) One δ.** Below the gaps to the neighbouring breaks, S125c's threshold, and the distance from ξ to the other roots of the two pieces, so the window holds no zero of s but possibly ξ.
- **(c) The count at ξ.** The split curve's zeros at ξ and inside the window are at least what s counts at ξ under Definition 4.47. The side follows the source: where s(ξ+) = 0 the simple knot moves to ξ − δ; where s(ξ−) = 0, to ξ + δ.
- **(d) Localization.** The terms of `zeroCount` away from the window are unchanged.
- **(e) `Lemma452 m` for every m ≥ 2,** by induction over the knots of full multiplicity. Then `theorem453_of_lemma452` with no premise, S112c, and S124b.
- **If (c) is false as `zeroCount` is defined,** return the curve that shows it and the corrected premise, with `theorem453_of_lemma452` re-proved from it.
- Each part that closes lands as a named lemma. If one does not, say what it lacks and stop there.

## Apart: S114 and S120

**S114. Convergence on a measurable space** (knots in ℝ; Meyn and Tweedie, Theorem 16.2.4). Worked last, because it alone needs measures and kernels. κ a Markov kernel on a measurable space E, κⁿ its n-fold composition, ν a probability measure.
- **(a) Oscillation.** If δ·ν ≤ κ(x, ·) for every x, 0 ≤ δ ≤ 1, then for measurable f with a ≤ f ≤ b: ∫ f dκ(x, ·) − ∫ f dκ(y, ·) ≤ (1 − δ)·(b − a).
- **(b) Convergence.** If δ·ν ≤ κʳ(x, ·) for every x, r ≥ 1, then |κⁿ(x, B) − κⁿ(y, B)| ≤ (1 − δ)^⌊n/r⌋ for every measurable B, and |κⁿ(x, B) − π(B)| ≤ (1 − δ)^⌊n/r⌋ for a probability π invariant under κ.
- **(c) An atom.** A point o with {o} measurable, a measurable level k : E → ℕ that is zero exactly at o and at most K, and ε > 0 with κ(x, {k = k(x) − 1}) ≥ ε where k(x) ≥ 1 and κ(o, {o}) ≥ ε. Then κᴷ(x, {o}) ≥ εᴷ for every x, and (b) holds with the point mass at o, δ = εᴷ and r = K.
- **(d) The finite case.** A stochastic matrix as a kernel on a finite type recovers S99a at A all states, if cheap.
- **(e) The gate bounds the count.** Where the clamped basis sums to one at every site, a configuration passing `Gate … c` with c > 0 has at most (Σ_i wᵢ)/c basis functions. So K exists without a cap in the prior.
- **What stays a premise for the engine,** named and not proved: its kernel as a measurable object on the union of the knot spaces; invariance of the posterior, which is Green's detailed balance there; and ε, a lower bound on the probability of an accepted death over the admissible configurations, a compactness argument on the ratio of marginal likelihoods.
- If the kernel calculus outgrows the stage, land (a) and (c)'s counting, and say what (b) lacks.

**S120. The scan's rate in L²** (proposed by the supervising session; commissioned 2026-11-26 on the user's word, "Yes, commission it"). Rungs `RevChain (k i) (μ i)`, each with a rate ρᵢ: ‖kᵢu‖ ≤ ρᵢ·‖u‖ for μᵢ(u) = 0, which S118a supplies. Π the product target, K = `prodScanKernel` with any list of exchanges, ρ the largest ρᵢ.
- **(a) Tensorization.** ‖(⊗kᵢ)u‖_Π ≤ ρ·‖u‖_Π for Π(u) = 0.
- **(b) The scan.** An exchange is reversible for Π (S98a), so it contracts L²(Π) and keeps the mean. So ‖Ku‖_Π ≤ ρ·‖u‖_Π for Π(u) = 0, and the same for the reversed scan.
- **(c)** (Σ_y |Kⁿ(x, y) − Π(y)|)² ≤ ρ²ⁿ·(1/Π(x) − 1), through the reversed scan.
- **(d) Draw averages.** |γ_k| ≤ ρᵏ·‖f‖², so the stationary mean-square error of t draws is at most (1 + ρ)/(1 − ρ)·Var_Π(h)/t.
- *What it says.* The scan that runs is at least as fast as its slowest rung alone, with a rate in the Dirichlet brief's terms, where S99c's δ is exponentially small. It does not say that the ladder helps; that needs a decomposition theorem that is not held.

*Checked outside Lean.* A seeded sweep (`lp_leftovers.py`, seed 20261128) over 495 chains, birth and death chains on the subsets of three candidates and random reversible chains on 3 to 5 states: S117c, with the gap at least 3.1 times φ²/2 where φ > 0; S118b for t up to 14; S118c; S118d, loose by a factor of at least 228; S119b at every eigenvalue; S115b by enumerating paths for t up to 4 and burn-ins 0, 1 and 3. Over 131 scans of two rungs on two candidates, each rung over its own family: the scan's second singular value in L²(Π) is at most ρ, attained to rounding, and S120c holds for n up to 8. S107d was checked in the sweep recorded at S102.

## Assumed, and not posed

- **The engine's kernel on knots in ℝ** as a Lean object, with the three premises S114 names.
- **That the ladder helps.** S120 bounds the scan by its slowest rung. A statement that hot rungs speed the cold one is not posed and has no source held.
- **Complex eigenvalues** in S119.
- **The remaining chapters of Levin and Peres held** (9, 10, 17, 18, 20) are not used; chapter 15 belongs with the clustering work.

## Scope and order

- **Stages,** each ending in its commits, a report entry here, and one terse message to the supervising session naming both.
  1. The ledger.
  2. S107 and S108.
  3. S109 and S110.
  4. S111 and S113.
  5. S112.
  6. S115 and S119.
  7. S116.
  8. S117.
  9. S118.
  10. S114.
  11. S120.
  12. S121, S122 and S123.
  13. S124a, after stage 5. S124b after stage 14.
  14. S125, then S112c and S124b with no premise.
  15. S124a and S124c (added 2026-11-26 at the stage 13 review): Theorem 4.61 on the clamped basis at simple interior knots, then `fullRank_iff_greedy` there with no premise. Fallback: land local linear independence and the count on a block as named lemmas, and say what the case split lacks.
  16. S124a and S124c, the remainder (Part 4).
  17. S125d and S125e, then S112c and S124b (Part 4).
- **Where a part is marked "if it closes"** or a stage's fallback is given, land the rest, state what the part lacks, and go on.
- **A witness for every statement,** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability.
- **Placement.** Sampler statements in new modules under `Enthymemata/ReversibleJump/`, spline statements beside the modules they extend, named by what they state.
- **Left alone:** `src/`, `tests/`, `docs/`, the Lemma modules, `Stability.lean`, and the statements of existing modules. S112c and S113 add restated forms beside the old ones.

## Done

- Part 4: `h461` for the clamped basis at simple interior knots and `Lemma452 m` for every m ≥ 2, each proved without `sorry`, or stopped at a named lemma with what the next part lacks.
  - **Met 2026-11-26** (stage 16 and 17 reports): `h461_clamped`, and `fullRank_iff_greedy` there with no premise (stage 16, with a site at `hi` by its closer: `h461_clampedBasis`, `fullRank_iff_greedy_clampedLR`); `lemma452` for every m ≥ 2, so Theorem 4.53 at every multiplicity with no premise (stage 17). S124b, at repeated interior knots of multiplicity at most m − 1, proved after the stage 17 review (S124b report); interior knots of full multiplicity m are left.
- The ledger is in the report.
  - **Met 2026-11-26** (stage 1 report).
- S121 to S125 proved without `sorry`, each with its witness, or a part left open and named with what it lacks.
  - **Met 2026-11-26 to the fallbacks for S121 to S123 and S125** (stage 12 and 14 reports). Proved with witnesses: S121a and b, S122, S123, and S125a to c, which is Lemma 4.51 in full in its corrected reading; `Lemma452`'s conclusion witnessed at order 2. Left and named: S121c, since Mathlib has no Gaussian-vector density; S123's half with S79; S124b at interior knots of full multiplicity m (S124b report). **S124b met 2026-11-26 at interior multiplicities at most m − 1** (S124b report). **S124a and S124c met 2026-11-26** (stage 16 report): Theorem 4.61 on the clamped basis at simple interior knots, and `fullRank_iff_greedy` there with no premise. **S125d and S125e met 2026-11-26** (stage 17 report): Lemma 4.52 for every m ≥ 2, and Theorem 4.53 at every multiplicity with no premise.
- S107 to S120 proved without `sorry`, each with its witness, or a part returned with a counterexample and the corrected form proved. Any part left open is named with what it lacks.
  - **Met 2026-11-26** (stage 2 to 11 reports). Proved with witnesses: S107 to S111, S113, S115 to S120, S112a, and S114a to c and e; S109b's general constructor at stage 14. No counterexample arose; S117's median route and S118's two-step route both closed. Left and named: S114d, marked "if cheap". **S112b and S112c met 2026-11-26** (stage 17 report): `Lemma452` proved, and `derivCurve_zeroCount_le'` with no premise.
- A report appended here, one entry per stage, each ending in a **Methods** section, with an **In progress** entry kept current while work is open. The theory brief's cited list is updated where a statement closes an item.
  - **Met 2026-11-26.** Seventeen stage entries, the stage 11 and 16 closers, and the S124b entry below. The theory brief's cited list and its A8, B1.6, C4 and S90 rows were updated at stages 2 to 17.

## Working rules

Those of the [free-knot spline statements brief](free-knot-spline-statements-brief.md#working-rules).

## Report

### In progress

Updated 2026-11-26, after S124b. All seventeen stages, the stage 11 and 16 closers, and S124b have reports below. S124b is proved at interior multiplicities at most m − 1. The clamped design with a site at `hi` is covered (the stage 16 closer). Part 4 is done to its fallback: `h461` for the clamped basis at simple interior knots (stage 16), and `Lemma452 m` for every m ≥ 2 with Theorem 4.53 at every multiplicity (stage 17). Left, each named with what it lacks: S124b at interior knots of full multiplicity m, since proved as S133 (open-remainder brief, stage 4); S114d, marked "if cheap", since proved as S132 (open-remainder brief, stage 3); S123's half with S79 is S130, proved with both ends cut (open-remainder brief, stage 1); S121c, since proved as S134 (open-remainder brief, stage 5) without waiting on Mathlib.

- **Building:** nothing. Part 4 is done to its fallback.

### 2026-11-26 — Stage 1: the follow-up ledger

**Landed:** the commit that adds this entry. No Lean.

**Summary.** 68 follow-up items across the seven briefs. The noise-law brief's follow-up queue is included, since its report answers it, and the free-knot stage 2 bullet on scope counts as its two items.
- 37 are closed: 32 by a later statement or commit, and 5 by a decision or a scope note.
- 10 are open and posed here, as S107, S108, S109c, S111, S112, S113 and S115. Some of them repeat one another.
- 21 are open and not posed: 11 are Lean work, 3 are code work, 6 are promotion reviews for the user's decision, and 1 waits on a derivation or on Mathlib.

**The ledger.**

| Brief, entry | Follow-up | State |
|---|---|---|
| Free-knot, stages 1 to 5 | Promotion review of each stage's modules (five bullets) | Open, not posed. Each module needs the README's checks and a semantic review before it moves to `Lemmas/`; the user's decision. None of these modules has moved. |
| Free-knot, stage 1 | The code is not touched; the docstring's contracts stand | Closed: a record, nothing owed. |
| Free-knot, stages 2 and 3 | One strict predicate, moved to a shared module when O3 or S56 lands (two bullets) | Open, not posed. Both have landed (S56; O3 on lists through S68 and S69). `BARS.IsStrictLocalMax` (`BARS/CountInstability.lean`) and `BAMRS.IsStrictLocalMaxOn` (`BAMRS/MultiAffine.lean`) are still separate. Unifying them is Lean work that changes existing modules, so it also needs the user's word. |
| Free-knot, stage 2 | S59d as a statement about a regular conditional law | Open, not posed. Lean work on Mathlib's conditional kernels (`condDistrib`); whether it is wanted is the user's decision. |
| Free-knot, stage 2 | The Gaussian convolution behind E2's marginal | Partly closed. The noise-law brief's S14/S4 (`BASS.gaussian_linear_response`, `78a1f4e`) gives `Zβ + ε` a Gaussian law for any jointly Gaussian `(β, ε)`. E2's marginal at the unit-information prior is not instantiated from it: small Lean work. |
| Free-knot, stage 3 | S53 next | Closed: S53, stage 4. |
| Free-knot, stage 4 | Theorem 4.53's proof (Theorem 4.50, Lemmas 4.51 and 4.52) | Partly closed: S81 at order 1; S82 and S83 at simple knots (`theorem453_simple_of_rolle`). Multiplicities are posed as S112. |
| Free-knot, stage 4 | B8's remaining rows | Closed. Prominence and the gate by the peak-prominence brief (S67 to S74); total variation, widths, arc length and curvature by S90. |
| Free-knot, stage 4 | B4.1 at a break, with one-sided third derivatives | Closed: S91 (`inflection_kind_at_break`). |
| Free-knot, stage 4 | The code's absolute y-side tolerances (`SplineExtrema.cs`) | Open, not posed: code work in `src/`. |
| Free-knot, stage 5 | `tensorExpansion` as an instance of `cellExpansion` | Closed: S89 (`tensorExpansion_eq_cellExpansion`). |
| Free-knot, stage 5 | Continuity across edges, an agreement order for `BoxSurface` | Closed: S86b (`continuous_tensorDraw`), S88 (`AgreeAxis`, `agreeAxis_of_contDiff`), and S87's edge step at the barcode brief's stage 9. |
| Free-knot, stage 5 | A cell's Bernstein coefficients from its tensor expansion | Closed: S87 (`bernCoeff`, `tensor_eq_bernsteinForm₂`), used by S94b. |
| Free-knot, stage 6 | Semantic review of the restated axiom, then replacement of the old forms | Closed by decision. The restatement was reviewed and accepted, and the old form stays (theory brief, D1). |
| Free-knot, stage 6 | The surface band | Closed: S86a (`band_le₂`). |
| Free-knot, stage 6 | Discharging the premise for the clamped B-spline basis | Closed: S85d (`clamped_premise`), with S85e for smoothness. |
| Free-knot, stage 6 | Tameness for a curve | Open, not posed. `Tame` is opaque; discharging it needs the diagram of a curve defined, and then S53's finiteness. Lean work. On lists, S77 already proves stability with no axiom. |
| Free-knot, closers | Stability for a cut set | Closed: S77 (`PathPersistence.barMultiset_stable`, every cut set). |
| Free-knot, closers | Theorem 4.53 at order 1 | Closed: S81. |
| Free-knot, closers | Closer 2's witness as a concrete relative reduction | Open, not posed: Lean work, only if a statement comes to need it. |
| Free-knot, closers | The change of basis to Bernstein coefficients for a `BoxSurface` | Closed: S87, with S94b (`cell_test`) reading a cell's coefficients. |
| Free-knot, closers | Agreement of order r ≥ 1 from smoothness | Closed: S88 (`agreeAxis_of_contDiff`). |
| Spline-space | Promotion review of the three modules | Closed: promoted in `f0cc4e22` (`Lemmas/Spline/DesignRank.lean`, `TrigonometricBSpline.lean`, `FreeKnotSteps.lean`). |
| Spline-space | Theorem 4.61 itself | Partly closed. Order 2 is the noise-law brief's S16 (`h461_hat`, `Lemmas/Spline/HatDesignRank.lean`). General order is open, not posed. It needs Theorem 4.56's zero count at order m, which S112 brings within reach: Lean work. |
| Spline-space | S9's optional bounded-variation form | Open, not posed: Lean work, on demand. |
| Spline-space | S8's null space as the full solution set | Open, not posed: ODE uniqueness from Mathlib, Lean work, on demand. |
| Noise-law, queue and report | S16 (two bullets) | Closed: `h461_hat`, promoted in `9cf612b`. |
| Noise-law, queue | S10c | Partly closed: the jointly circular pair (`Lemmas/TimeFrequency/LogPowerCovariance.lean`, `DilogKernel.lean`). The log-power covariance of a noncircular pair is open, not posed. It needs a derivation or a numerical qualification, and the multivariate Gaussian it would rest on is not in Mathlib. |
| Noise-law, queue and report | S11 and S15, Isserlis's rule (two bullets) | Closed: `6c08cfc` (`gaussian_four_projections`, `covariance_gaussian_powers`, `variance_gaussian_quadForm`). |
| Noise-law, queue | S12 | Closed: `Lemmas/TimeFrequency/ExponentialMaximum.lean`. |
| Noise-law, queue | S14/S4 | Closed: `78a1f4e` (`BASS.gaussian_marginal_response`). |
| Noise-law, report | Clean-archive verification | Closed: the coordinator's replay, `artifacts/verify-lean-6c08cfc/` and `verify-lean-1313d60/`. |
| Peak-prominence | Ties | Closed as scope. The code's tie rule stays outside Lean (the barcode brief's list); S75c shows that it disagrees with both neighbouring lists. |
| Peak-prominence | The code against the model | Open, not posed: a test in `tests/` comparing `SignificantPeaks` with the model on random lists. Code work. |
| Peak-prominence | MP-3 on curves | Closed: S79c (`sigCount_locally_constant` on curves). |
| Peak-prominence | S73 composed with S48b | Closed: closer 4 (`gatedCount_insert_cubic`). |
| Peak-prominence | Promotion review of the three modules | Open, not posed, as for the free-knot modules. |
| Barcode, stage 1 | Decisions asked for | Closed: decided at S77 (the held route) and S84 (`BasisPremise` in an axiom-free module). |
| Barcode, stage 1 | The code's tie rule | Closed as scope: outside Lean. |
| Barcode, stage 2 | S78 to S80 | Closed: stage 3. |
| Barcode, stage 3 | S79d's counterexample in Lean | Closed: stage 9. |
| Barcode, stage 3 | The code's count at an end maximum | Closed as scope: outside Lean. |
| Barcode, stage 4 | S82 itself | Closed: stage 9. |
| Barcode, stage 4 | Theorem 4.53 with multiple knots | Posed: S112. |
| Barcode, stage 5 | S86b | Closed: stage 6. |
| Barcode, stage 6 | S85e | Closed: stage 9 (`Spline/BSplineSmooth.lean`). |
| Barcode, stage 6 | `EvaluateBasis` against S85 | Open, not posed: a test in `tests/`. Code work. |
| Barcode, stage 7 | S87's edge step on a C¹ surface | Closed: stage 9. |
| Barcode, stage 8 | g″ as one statement | Open, not posed: a `HasDerivAt` chain beside `curvature_affine` in `Spline/AffineInvariance.lean`. Small Lean work. |
| Barcode, stage 8 | S92 on S70's set | Open, not posed: an `Ensemble` built from each draw's gated peaks (S70). Small Lean work. |
| Barcode, stage 8 | The closers stage | Closed: stage 9. |
| Barcode, stage 9 | S79d with closed ends | Posed: S111. |
| Barcode, stage 9 | Theorem 4.53 at general multiplicities | Posed: S112. |
| Barcode, stage 9 | S87's second partial | Closed: S94a (`partial₁_eq`). |
| Barcode, stage 11 | S95a at a repeated knot | Posed: S113. |
| Scan, stage 1 | The product kernel equals the composed lifts | Posed: S108. |
| Scan, stage 2 | S99c, then L rungs and the even-odd pair | Closed: the closers (`scan_converges`, `evenOdd_converges`, `stochasticEvenOdd_converges`; `f968e90d`). |
| Scan, closers | The gate instance of S99c | Posed: S109c. |
| Scan, closers | The identity with S98d's composed lifts | Posed: S108. |
| Scan, stage 6 | S102d | Posed: S107. |
| Dirichlet, stage 3 | Theorem 12.21 as a probability, after S102d | Posed: S115. |

The barcode brief's stage 10 and the Dirichlet brief's stages 1 and 2 recorded no follow-ups.

**Open and not posed, by what it would take.**
- *Lean work:*
  - One strict predicate.
  - S59d as a conditional law.
  - E2's marginal from S14/S4.
  - Tameness for a curve.
  - Closer 2's witness.
  - Theorem 4.61 at general order.
  - S9's bounded-variation form.
  - S8's null space.
  - g″ as one statement.
  - S92 on S70's set.

  The strict predicate also needs the user's decision, since it changes existing modules.
- *Code work:* the y-side tolerances in `SplineExtrema.cs`; `SignificantPeaks` against the model; `EvaluateBasis` against S85.
- *The user's decision:* the promotion reviews of the free-knot and peak-prominence modules.
- *A derivation, or Mathlib's multivariate Gaussian:* the noncircular log-power covariance.

#### Methods

Every `**Follow-ups:**` block in the reports of the seven briefs was read, with the noise-law brief's follow-up queue. Each bullet was checked against later report entries and the theory brief's rows, and against the Lean tree: `rg` for the declarations it names, and `lean/Lemmas/` for promotions. A bullet is closed only where a named declaration or commit meets it. A bullet met in part is listed with both halves.

### 2026-11-26 — Stage 2: S107 and S108 proved

**Landed:** `9e5516d8`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/PathLaw.lean` holds 22 theorems and `ComposedLifts.lean` 8. 27 print `propext`, `Classical.choice` and `Quot.sound`, and `snoc_zero'`, `snoc_mk_lt` and `snoc_mk_last` print `propext` alone (`artifacts/follow-ups/axioms-stage2.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| The setting | | `pathWeight P x ω` for `ω : Fin (m + 1) → X` is `[ω₀ = x]·∏_{i<m} P(ωᵢ, ωᵢ₊₁)`. A path of length `n` has `n = m + 1`, so `n ≥ 1` is built in. |
| S107a | proved | `pathWeight_nonneg`, `sum_pathWeight`. |
| S107b | proved | `path_one_time`. |
| S107c | proved | `path_two_time`, for `s ≤ t ≤ m`. |
| S107d | proved | `path_mse`: `Σ_ω W_x(ω)·((1/n)·Σᵢ g(ωᵢ) − μ(g))² = mseMatrix P μ g x n`. `mseMatrix_nonneg`. The bounds on an expected square: `path_mse_le` from S102c, `path_scan_mse_le` from S102f at the scan, and `path_stationary_mse_le` from S106d. |
| S107e | proved | `path_shift`, for a function of the last `k + 1` states of a path of length `r + k + 1`. `path_burnin_mse`: so S106g's expression is the expected square of the error of the average over the times `r, …, r + k`. |
| S107's witness | proved | `iid_pathWeight`: under `iidMatrix`, every path of length `m + 1` from `x` weighs `2^{−m}`. |
| S108 | proved | `partProd k s`: the rungs in `s` step by `k`, and the others stay. `compList_lifts`: lifts on a list of distinct rungs compose to `partProd` on its set. `compList_lifts_perm`: on all rungs, each once, in any order, they compose to the product kernel. `compList_lifts_finRange` is the order of `Fin L`. `scanKernel_eq`: `scanKernel π k pairs = prodScanKernel π k pairs`. Supporting: `idK_pi`, `partProd_empty`, `comp_lift_partProd`. |
| S108's witness | proved | `lifts_two_orders`: on two rungs, both orders give the product kernel. |

**Changes from the posed form.**
- *Lengths.* A path of length `n` is written with `n = m + 1`. In (e) the time window is `r, …, r + k`, so its length `t` is `k + 1`.
- *S108's "any order"* is every list in which each rung appears exactly once.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 30, as above.
- Clean-archive verify on `9e5516d8`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none. With S108, S99c's convergence and S102f's bound at the scan are statements about S98d's `scanKernel` as well.

#### Methods

**The path law.** A path of length `m + 2` is a path of length `m + 1` with a last state appended (`Fin.snocEquiv`). Its weight is the shorter path's weight times `P(ω_m, z)` (`pathWeight_snoc`), so a sum over paths splits off the last state (`sum_paths_succ`).
- (a) is induction on `m`, since rows sum to one.
- (c) is induction on `m`, in three cases.
  - When `t ≤ m`, the last state is summed out by its row.
  - When `t = m + 1 > s`, the sum over the last state applies `P` to `ψ`. The case `t = m` with `Pψ` in place of `ψ` then gives `Pᵗ⁻ˢ` through `matPow_succ_sum`.
  - When `s = t = m + 1`, the same holds with `P(φψ)`.
- (b) is (c) at `s = t` with `ψ = 1`.

**(d)** The constants average to `μ(g)`, so the average's error is `(1/n)·Σᵢ ḡ(ωᵢ)`. Its square is `(1/n²)·Σ_{i,j} ḡ(ωᵢ)·ḡ(ω_j)`. By (c) at `(min, max)`, the expectation of each term is S102's `moment2`. Sums over `Fin n` become sums over `range n`.

**(e)** By induction on the tail's length.
- For a tail of one state it is (b) at time `r`, with paths of one state.
- A longer tail ends in the whole path's last state (`tail_snoc`), so splitting that state off splits the tail's too. The induction applies to the function of the shorter tail that sums the last state against its row, and `sum_paths_succ` folds the result back.

With (d) inside the sum and S106's `moment2_shift`, the expected square is `Σ_y Pʳ(x, y)·mseMatrix(y, t)`, which is S106g's expression.

**S108.** `liftRung i k x y` is `k(xᵢ, yᵢ)` when `y` agrees with `x` off rung `i`, and `0` otherwise. So composing it with `partProd k s`, with `i ∉ s`, sums the intermediate configuration over its value at rung `i` only (`sum_agree'`). On rung `i` the factor of `partProd` is `idK`, which picks `zᵢ`; every other rung keeps its factor. The result is `partProd k (insert i s)`. `compList` of the empty list is `idK`, which is the product of the rungs' `idK`s. Induction along a list of distinct rungs gives `partProd` on its set, and on all rungs that is `prodKernel`, in any order.

### 2026-11-26 — Stage 3: S109 and S110 proved

**Landed:** `51523194`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/GateChain.lean` holds 21 theorems and `RedrawRung.lean` 6. All 27 print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage3.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| The setting | | The candidates are the subtype of a finite set `cand` of knot locations. `locs S` is a configuration's knot set in `ℝ`. `gateCands cand lo hi m s x wt c` is the set of configurations whose knot set is in `gateFamily`. |
| S109a | proved | `gateCands_downClosed`, from `gateFamily_downClosed`. `empty_mem_gateCands`: `∅` is in the family when the knot-free configuration passes the gate. |
| S109b | proved | `gate_reachHyp`: a target positive exactly on the family meets `ReachHyp` with these moves. `gateSelect` selects each move with probability `1/3`. In `gatePropose`, the death proposes each configuration with one knot removed and the birth each with one candidate added, each with weight `2^{−|cand|}`. `gate_stay`: the chain stays at `∅` with probability at least `1/3`. The bundle at the gate: `gate_aperiodic` (S97c), `gate_converges` (S99b), `gate_mse_le` (S102f), `gate_exists_poincare` (S105c, given `|cand| ≥ 1`) and `gate_share` (S106h, with `q₀` from S105c). |
| S109c | proved | `gate_scan_converges`: S99c with every rung over the gate's family. Each rung has its own target positive exactly on it, and the rate is `r = |cand| + 1`. |
| S109's witness | proved | `gate_witness`. The candidates are `{1/4, 1/2}`, the sites `1/8` and `3/8` with unit weights, order `1` on `[0, 1]`, and the gate at `1`. The family holds `∅` and `{1/4}` and not `{1/2}`, so it is neither every configuration nor `∅` alone. `gate_quarter` and `not_gate_half` compute the two gates. |
| S110a | proved | `redraw π s t = π(t)/Σπ`. `redraw_stochastic`, `redraw_reversible` for `ν = π/Σπ`, `redraw_stationary` for `π`, `redraw_nonneg`. |
| S110b | proved | `mixed_converges`, with `mixKernel red …`: the rungs in `red` redraw, and the others move by their `rungKernel`. Each rung outside `red` is under `ReachHyp`, with an involutive reverse, a positive stay at `∅` and `∅` admitted. Each rung in `red` has `π(∅) > 0`. The scan then converges to the normalized product target from every configuration of positive weight, with `r = |C| + 1`, `scan_converges`'s rate. |
| S110's witness | proved | `redraw_witness`: rung `0` is S97's two-point chain, and rung `1` redraws from its target. |

**Changes from the posed form.**
- *The birth proposes every addition*, not only those that pass the gate. `ReachHyp` asks positivity only for the additions inside the family. A proposal outside it is rejected, since the target is zero there.
- *S105c's bundle asks `|cand| ≥ 1`*, as `ReachHyp.exists_poincare` does.
- *S110b's hypotheses are per rung.* A finite set `red` names the redraws.
- *S109b was posed for any death and birth moves that propose as described*, while `gate_reachHyp` is one concrete pair, `gateSelect` and `gatePropose`, the satisfiability witness. The general constructor, `gate_reachHyp_of`, landed at stage 14 (`f63dc76f`): any moves meeting `ReachHyp`'s move fields on `gateCands`, with the target positive exactly there.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 27, as above.
- Clean-archive verify on `51523194`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**S109a.** A configuration's knot set is its image under the subtype's embedding. Images keep inclusion, so `gateFamily_downClosed` carries over.

**S109b.**
- *Proposals.* There are `2^{|cand|}` configurations, so proposals of weight `2^{−|cand|}` sum to at most one from any configuration. `S.erase z` and `insert z S` have the sizes the two moves ask for.
- *The stay.* `moveKernel_self_ge` bounds it below by `1 − Σ_j w_j·Σ_t q_j(∅, t) ≥ 1 − 2/3`.
- *The bundle.* Each statement is the general one at this `ReachHyp`, with the stay and `∅ ∈ F`.

**The witness.** At order `1` the clamped basis is the indicator of each span `[u_j, u_{j+1})`, since the sites lie below `hi = 1`.
- The knot sequence of `{a}` is `0, a, 1`, because the only element of a singleton is its least.
- `{1/4}`: the spans `[0, 1/4)` and `[1/4, 1)` hold one site each.
- `∅`: the span `[0, 1)` holds both.
- `{1/2}`: `[1/2, 1)` holds none, so the gate at `1` fails there.

**S110a.** The rows of `redraw` are `ν`, which sums to one. `ν(s)·ν(t)` is symmetric. `Σ_s π(s)·π(t)/Σπ = π(t)`.

**S110b.** S99c's route with a different step. From a configuration of positive weight, every rung's state is admitted. The product step sends rung `i` to `dropOne` of its state if `i ∉ red`, which `ReachHyp.dropOne_pos` makes positive. It sends rung `i` to `∅` if `i ∈ red`, which has probability `ν(∅) > 0`. Some outcome of the exchanges has positive mass and permutes the rungs (`prodScan_step`), so every rung of the result has at most one knot fewer than some rung before. `reach_empty` then gives `P^(|C|+1)(x, (∅, …, ∅)) > 0`, and `converges_of_reach` finishes with the point mass there. The product target is stationary because every rung's kernel is stationary for its own target.

### 2026-11-26 — Stage 4: S111 and S113 proved

**Landed:** `640053d0`, and the commit that adds this entry.

**Per statement.** `Enthymemata/PeakCountClosedEnds.lean` holds 16 theorems and `Spline/KnotInsertionRepeated.lean` 14. 29 print `propext`, `Classical.choice` and `Quot.sound`, and `noCut_sub` prints `propext` and `Quot.sound` (`artifacts/follow-ups/axioms-stage4.lean`). No `sorry`, no axiom. Existing statements are unchanged. S113's forms stand beside S95's.

| | Status | What it states |
|---|---|---|
| S111 | proved | `peakCount_upper_fails_closed`. For `0 < a ≤ ε`, the flat curve and the zigzag through `−a, a, −a, a, −a` lie within `ε` on `[0, 4]`. With both ends closed, `N(H; 2a) = 2` and `N(0; 2a − 2ε) = 1`, so `N(H; 2a) ≤ N(0; 2a − 2ε)` fails. Supporting: `zigzag_bars_closed` and `zigzag_peakCount_closed`; `flat_bars_closed` and `flat_peakCount_closed` (at every gate `t ≤ 0`); the death levels `twin_open_death₀` to `twin_open_death₄` and `flat_open_death₀`, `flat_open_death₁`; `zigzag_range`. |
| S113, the identity | proved | `knot_insertion_le`: with `t_ℓ ≤ z < t_{ℓ+1}`, so `z` may be the existing knot `t_ℓ`, at every order `m ≥ 1`, `N_j = α_j·N̂_j + (1 − α_{j+1})·N̂_{j+1}`. Supporting: `insertKnot_mono`, `boehm_eq_one_le`, `boehm_eq_mid_le`, `boehm_A_le`, `boehm_C_le`, `knot_insertion_one_le`, `boehm_anti_le`, `boehm_sum_ge_le`. On the clamped basis: `clamped_insertion_le`, `gate_insert_le`. |
| S113, lowering a multiplicity | proved | `gate_removeAt_le`: removing the interior knot at index `p` of a clamped configuration keeps it clamped and keeps the gate whenever `u_p < u_{p+1}`. That covers the last copy of a repeated knot, and any knot of multiplicity one. There is no `DistinctInterior`. `gate_knotFree_le`: so the knot-free configuration passes the gate whenever any clamped configuration does, at every multiplicity. |
| S113's witness | proved | `repeated_witness`. `1` is the knot at index `2` of `linearWithKnot`, so inserting it there meets `t_ℓ ≤ z < t_{ℓ+1}` with equality. The doubled sequence `0, 0, 1, 1, 2, 2` is clamped of order `2` on `[0, 2]`, with its last copy of `1` below `hi`. |

**Changes from the posed form.**
- *S113 has no multiplicity bound.* The identity holds for `t_ℓ ≤ z < t_{ℓ+1}` whatever the multiplicity, so it covers "up to multiplicity `m`" and beyond. Above `m` the B-splines with too many equal knots vanish, and the identity holds trivially there.
- *Removal is of the last copy* of a repeated knot. Removing any copy gives the same sequence, since `removeAt u p = removeAt u (p + 1)` when `u_p = u_{p+1}`.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 30, as above.
- Clean-archive verify on `640053d0`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**S111.** The bars are read through regular refinements, as at S79d.
- *The zigzag.* With no cut, the refinement `(1, 5, 2, 4, 0)` gives these deaths.
  - The global maximum at index `1` never dies.
  - The peak at `3` binds only to the left, and its floor there is the value at `2`.
  - The ends and the valley die where they are born.

  So the positive bars are `(a, none)` and `(a, −a)`, both of length `2a`; the bar that never dies has the range `2a`.
- *The flat curve.* Its two-point list `(0, 0)` is a tie, resolved by `(0, 1)`. Index `1` never dies, and index `0` dies at birth. Its one positive bar has length the range, `0`, and passes every gate `t ≤ 0`, in particular `2a − 2ε`.

**S113.** S95a's induction, with the weights allowed to meet `t_ℓ`.
- *Weights.* The weight formula holds as before, also when `t_j = z`, where both sides are zero.
- *The second identity* holds as before, since its denominators are `t_{k+m} − t_k` and `t_{k+m} − z`, both positive.
- *The first identity* `ω_k·α_k = β_k·ω̂_k` fails as functions only when `t_k = z` and `k + m = ℓ + 1`. There `N̂_{k,m}` is supported on `[t̂_k, t̂_{k+m}) = [z, z)`, which is empty. The inserted sequence is monotone (`insertKnot_mono`), so `N̂_{k,m}` is zero there.
- *The induction* uses the first identity only multiplied by `N̂_{k,m}`, so `linear_combination` closes as before.
- *The gate.* The clamped form, the mass bound and the removal follow S95d's proofs with the weak inequality. Removal at `p` re-inserts `u_p` after index `p − 1`, which needs `u_{p−1} ≤ u_p < u_{p+1}`; the first holds by monotonicity. In the knot-free reduction the last interior knot always lies below `hi`.

### 2026-11-26 — Stage 5: S112a proved; (b) proved from Lemma 4.52 as a premise, by the fallback

**Landed:** `d83d1dc9`, and the commit that adds this entry.

**Per statement.** `Spline/ZeroCountMultiple.lean` holds 4 theorems and the definition `Lemma452`. All 4 print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage5.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| S112a | proved | `theorem453_step`: for `2 ≤ m` and `μ ≤ m − 1` everywhere, `Theorem453 (m − 1) μ` gives `Theorem453 m μ`. `theorem453_simple_via_step`: from S81's base case the step reaches simple knots at every order, which is S83 again. |
| S112b | proved, conditional | `Lemma452 m` is Schumaker's Lemma 4.52 as a named premise. It sends a nonzero spline with multiplicities in `[1, m]` to a nonzero one with multiplicities in `[1, m − 1]`, the same total multiplicity, and at least as many zeros. `theorem453_of_lemma452`: with it at every order `m ≥ 2`, `Theorem453 m μ` holds for every `μ` with values in `[1, m]`. Lemma 4.52 itself is open; what it lacks is below. |
| S112c | open | Waits on (b). Nothing is restated, and the results resting on `Theorem453` stand as the barcode brief's stage 9 report lists them. |
| S112's witness | proved | `step_witness`: the step at order `2` with simple knots, from S81. |

**What Lemma 4.51 and Lemma 4.52 lack.** Three pieces, none formalized here.
1. *Lemma 4.51's spline.* Near the `m`-tuple knot `ξ`, write `s = p_L + Σ_{i<m} c_i·(x − ξ)₊^i/i!`. Then `s_δ = p_L + c₀·(x − ξ + δ)₊^{m−1}/((m − 1)!·δ^{m−1}) + Σ_{i≥1} (c_i − δ^{−i}·c₀/(m − i − 1)!)·(x − ξ)₊^i/i!`. Building it needs three things in Lean:
   - the truncated-power expansion of a `PiecewisePoly` at a knot, that is, the jumps `c_i` of its derivatives;
   - the new curve as a `PiecewisePoly` with breaks at `ξ − δ` and `ξ`;
   - its membership in the space with multiplicities `1` and `m − 1` (`AgreeMult` at both knots).
2. *Lemma 4.51's sandwich (4.124)*, `p_L ≤ s_δ ≤ p_R` on `[ξ − δ, ξ]` for small `δ`. This is a limit argument as `δ → 0`, on `D₊s_δ(ξ−)`.
3. *Lemma 4.52's count*, `Z(s_δ) = Z(s)` under Definitions 4.45 to 4.47. Each `m`-tuple knot is split to the side the source's rule picks at an isolated zero, with the interval and end cases. This is the bulk. `zeroCount` sums over isolated zeros, interval starts and the left end, and each term at `ξ` must be matched with the terms of `s_δ` near `ξ`.

**Changes from the posed form.**
- *(a)'s bound on `μ` holds at every point*, not only at breaks. `Theorem453` quantifies over every curve, so the multiplicity function is global.
- *(b) takes multiplicity functions with values in `[1, m]` at every point.* At order `1` that makes `μ ≡ 1`, which is S81, with no congruence of `zeroCount` under a change of `μ` off the breaks.
- *(b)'s premise asks `Z(s) ≤ Z(s_δ)`.* Schumaker has equality.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 4, as above.
- Clean-archive verify on `d83d1dc9`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:**
- *Lemma 4.52*, by the three pieces above. With it, (b) holds with no premise, and (c) can restate each result that rests on `Theorem453`.

#### Methods

**(a)** With `μ_b + 1 ≤ m` at every break, `AgreeMult m μ` gives agreement of order `0` (`agreeOrder_of_agreeMult`), so the spline is continuous. S82's `zeroCount_le_derivCurve`, which holds for any `μ`, bounds `Z_m(g)` by `Z_{m−1}(D₊g) + 1`. The derivative lies in the space of order `m − 1` with multiplicities `min(m − 1, μ) = μ` (`InSpace.derivCurve`), and has the same breaks.
- If the derivative is not identically zero, the premise at order `m − 1` gives `Z_{m−1}(D₊g) ≤ (m − 1) + K − 1`, so `Z_m(g) ≤ m + K − 1`.
- If it is, `g` is a nonzero constant (`eval_eq_of_derivCurve_zero`), which has no zeros.

**The step's reach.** The derivative's space keeps `μ`. So the step at order `m` with `μ = m − 1` asks for Theorem 4.53 at a full knot of order `m − 1`. Iterated down to order `1`, the multiplicities must be `1`.

**(b)** By induction on `m`. At order `1`, `μ ≡ 1`, which is S81. At order `m + 1`, Lemma 4.52 gives `g'` with multiplicities in `[1, m]`, the same `K` and at least as many zeros. The induction hypothesis at order `m` holds for those multiplicities, and the step gives `Z(g) ≤ Z(g') ≤ (m + 1) + K − 1`.

### 2026-11-26 — Stage 6: S115 and S119a to c proved; S119d with S116 at stage 7

**Landed:** `869d6814`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/PathChebyshev.lean` holds 5 theorems and `EigenLowerBound.lean` 9. All 14 print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage6.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| S115a | proved | `chebyshev_weights`: for nonnegative weights, `W{|Z| ≥ η} ≤ Σ_ω W(ω)·Z(ω)²/η²`. |
| S115b | proved | `RevChain.far_prob_le`. Under S106d's hypotheses, with `farEvent` the indicator that a path's average of `h` is `η` or more from `μ(h)`: for a burn-in `r` and `t = k + 1` states, `W_x(D) ≤ 2·Var_μ(h)/(c·t·η²) + ½·Σ_y |Pʳ(x, y) − μ(y)|`. Supporting: `sum_mul_le_half_tv`, `Σ_y v(y)·p(y) ≤ ½·Σ_y |v(y)|` when `Σ v = 0` and `0 ≤ p ≤ 1`. |
| S115c | proved | `RevChain.far_prob_le_eps`, (12.29): if `½·Σ_y |Pʳ(x, y) − μ(y)| ≤ ε/2` and `t ≥ 4·Var_μ(h)/(η²·ε·c)`, then `W_x(D) ≤ ε`. |
| S115d | proved | `ReachHyp.far_prob_le`, at S99b's chain with `|C| ≥ 1`, `q₀` as in S105c and an event `E`, from an admitted start. The bound is `4·|C|·μ(E)·μ(Eᶜ)/(q₀·t·η²) + (1 − δ)^⌊r/(2·|C| + 1)⌋`. |
| S119a | proved | `eigen_mean_zero`: with `μ` stationary, an eigenfunction for `λ ≠ 1` has mean zero. Supporting: `mean_mulVec_of_stationary`. |
| S119b | proved | `eigen_lower`: `|λ|ᵗ ≤ Σ_y |Pᵗ(x, y) − μ(y)|` at a state where `|f|` is largest. `exists_eigen_lower` gives such a state for a nonzero `f`. Supporting: `mulVec_pow_eigen`, `eigen_expand`. |
| S119c | proved | `eigen_le_rate`: under `MixingBound P μ A r ρ`, with `μ` stationary and zero off `A` and `f` not zero on `A`, `|λ|ʳ ≤ ρ`. |
| S119d | stage 7 | It needs S116's eigenpair, so it lands with S116. |
| S119's witness | proved | `eigen_witness`: the two-state kernel with `a = b`. `(1, −1)` is an eigenfunction for `1 − 2a`, and from state `0` the distance to `(½, ½)` after `t` steps is exactly `|1 − 2a|ᵗ`, so (b) holds with equality. Supporting: `two_pow_entries`. |

**Changes from the posed form.**
- *S115's paths have length `r + k + 1`*, with the average over the times `r, …, r + k`, so `t = k + 1`.
- *S119 asks no nonnegativity of `P`* in (a) and (b). (c) takes it from `MixingBound`.
- *S119d moves to stage 7*, where S116 supplies the eigenpair.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 14, as above.
- Clean-archive verify on `869d6814`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none beyond S119d at stage 7.

#### Methods

**S115a.** `1[|Z| ≥ η]·η² ≤ Z²` term by term, and the weights are nonnegative.

**S115b.**
- By S107e, `W_x(D) = Σ_y Pʳ(x, y)·p(y)`, where `p(y)` is the same probability without burn-in, from `y`. Its values lie in `[0, 1]`, since the weights sum to one.
- Split `Pʳ(x, ·) = μ + (Pʳ(x, ·) − μ)`. The second part has total zero, so it moves `p` by at most half its mass: `v·p ≤ max(v, 0)` term by term, and `Σ max(v, 0) = ½·Σ |v|` when `Σ v = 0`.
- The first part is `Σ_y μ(y)·p(y)`. Chebyshev at each `y` bounds it by the stationary expected square over `η²`, which S107d and S106d bound by `2·Var_μ(h)/(c·t)`.

**S115c.** `t ≥ 4V/(η²εc)` gives `2V/(c·t·η²) ≤ ε/2`.

**S115d.** S106h's instance with S115b. `MixingBound` gives `Σ_y |Pʳ(x, y) − μ(y)| ≤ 2·(1 − δ)^⌊r/(2|C| + 1)⌋`. `c = q₀/(2·|C|)` turns `2·Var/c` into `4·|C|·μ(E)·μ(Eᶜ)/q₀`.

**S119.**
- *(a)* `μ(Pf) = μ(f)` by stationarity, and `μ(Pf) = λ·μ(f)`.
- *(b)* `Pᵗf = λᵗf`, so `λᵗ·f(x) = Σ_y Pᵗ(x, y)·f(y) = Σ_y (Pᵗ(x, y) − μ(y))·f(y)`, using `μ(f) = 0`. With `|f(y)| ≤ |f(x)|`, divide by `|f(x)| > 0`.
- *(c)* Take `x ∈ A` where `|f|` is largest on `A`. For `y ∉ A`, both `Pᵗ(x, y)` and `μ(y)` are zero, so (b)'s bound holds with the maximum over `A`, and `MixingBound` gives `|λ|ᵗ ≤ 2·ρ^⌊t/r⌋`. At `t = r·n`, `(|λ|ʳ)ⁿ ≤ 2·ρⁿ` for every `n`. If `|λ|ʳ > ρ > 0`, the ratio's powers are unbounded (`pow_unbounded_of_one_lt`); if `ρ = 0`, `n = 1` gives `|λ|ʳ ≤ 0`.
- *The witness.* `Pᵗ(0, 0) = (1 + (1 − 2a)ᵗ)/2` and `Pᵗ(0, 1) = (1 − (1 − 2a)ᵗ)/2`, by induction.

### 2026-11-26 — Stage 7: S116 and S119d proved

**Landed:** `26554793`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/SpectralGap.lean` holds 15 theorems. All print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage7.lean`). No `sorry`, no axiom. The setting is `RevChain P μ` with `μ` positive everywhere and two distinct states.

| | Status | What it states |
|---|---|---|
| S116a | proved | `RevChain.exists_gap`: the Poincaré constants of `P`'s flow have a greatest element `c*` (`IsGreatest`), and some `f` with `μ(f) = 0` and `‖f‖ = 1` has `ℰ(f) = c*`. Supporting: `unitSphere_compact`, `unitSphere_nonempty`, `continuous_form`, `form_mul_left`. |
| S116b | proved | `RevChain.gap_eigen`, for any Poincaré constant `c`: a mean-zero `f` with `ℰ(f) = c·‖f‖²` has `Pf = (1 − c)·f`. At `c*` that is the minimizer of (a). |
| S116c | proved | `RevChain.eigen_le_gap`: every nonzero `g` with `Pg = λg` and `λ ≠ 1` has `μ(g) = 0` and `λ ≤ 1 − c` for every Poincaré constant `c`. With (b), `1 − c*` is the largest eigenvalue of `P` on the functions of mean zero, the source's `λ₂`. |
| S116d | proved | `RevChain.gap_pos_iff`: for the greatest `c*`, `c* > 0` exactly when every `g` with `Pg = g` is constant. |
| S119d | proved | `RevChain.gap_lower`: there is a state `x` with `(1 − c*)ᵗ ≤ Σ_y |Pᵗ(x, y) − μ(y)|` at every `t`. Supporting: `eigen_lower_of_mean`, S119b with mean zero in place of `λ ≠ 1`. |
| S116's witness | proved | `two_gap`: for the two-state kernel the greatest Poincaré constant is `a + b`, and `P` multiplies the functions of mean zero by `1 − (a + b)`. |

**Changes from the posed form.**
- *(b) and (c) hold for every Poincaré constant `c`*, not only `c*`.
- *(d) is stated for any `c` that is greatest.* (a) shows that one exists.
- *S119d holds from one state at every `t`*, which is stronger than the maximum over states at each `t`. It uses S119b with mean zero instead of `λ ≠ 1`, so it also covers `c* = 0`.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 15, as above.
- Clean-archive verify on `26554793`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**(a)** The mean-zero functions of unit norm form a compact set.
- It is closed, as the preimage of two points under continuous maps.
- It is bounded, since `μ(x)·f(x)² ≤ ‖f‖² = 1` gives `|f(x)| ≤ √(1/μ(x))`.
- It is nonempty: `1_{x₁}/μ(x₁) − 1_{x₂}/μ(x₂)`, scaled to unit norm, has mean zero.

The form is continuous, so it attains its minimum `c*` there (`IsCompact.exists_isMinOn`).
- *`c*` is a Poincaré constant.* For any `g`, centre it to `w`. If `‖w‖ = 0` both sides vanish. Otherwise `w/‖w‖` is in the set, and the form scales by the square: `c*·‖w‖² ≤ ℰ(w) = ℰ(g)`.
- *It is the greatest.* Any Poincaré constant `c` gives `c = c·Var(f) ≤ ℰ(f) = c*`.

**(b)** Write `q(v) = ℰ(v) − c·‖v‖²`. The Poincaré inequality gives `q ≥ 0` on mean-zero `v`, and `q(f) = 0`.
- For mean-zero `u` and real `s`, `q(f − s·u) = −2s·B + s²·q(u) ≥ 0`, with `B = ℰ(f, u) − c·⟨f, u⟩`. This uses `form_sub_smul` and `wInner_lin`.
- At `s = B/(q(u) + 1)`, this gives `−B²·(q(u) + 2)/(q(u) + 1)² ≥ 0`, so `B = 0`.
- By S103a, `B = ⟨f − Pf − c·f, u⟩`. The residual `R = f − Pf − c·f` has mean zero, since `μ(Pf) = μ(f) = 0`. So `u = 1_x − μ(x)` gives `μ(x)·R(x) = 0`, and `μ(x) > 0` gives `R(x) = 0`.

**(c)** `μ(g) = 0` is S119a. `ℰ(g) = ‖g‖² − ⟨g, Pg⟩ = (1 − λ)·‖g‖²` and `Var(g) = ‖g‖² > 0`, so `c ≤ 1 − λ`.

**(d)**
- *If `c* > 0`:* `Pg = g` gives `ℰ(g) = 0`, so `Var(g) = 0`. By S103b, `Var(g) = ½·Σ (g(x) − g(y))²·μ(x)·μ(y)` with every `μ` positive, so `g` is constant.
- *Conversely:* if `c* = 0`, the minimizer of (a) has `Pf = f` by (b). It is then constant with mean zero, so `f = 0`, against `‖f‖ = 1`.

**S119d.** The minimizer of (a) is an eigenfunction for `1 − c*` with mean zero. S119b's computation needs only the mean: at a state where `|f|` is largest, `|1 − c*|ᵗ ≤ Σ_y |Pᵗ(x, y) − μ(y)|`, and `(1 − c*)ᵗ ≤ |1 − c*|ᵗ`.

**The witness.** `(a + b)·Var(f) = ℰ(f)` at every `f` (S104), so any Poincaré `c` satisfies `c ≤ a + b` at `f = (1, 0)`, whose variance is positive. The eigenvalue is S106's `two_mulVec_centered`.

### 2026-11-26 — Stage 8: S117 proved, the level sets included

**Landed:** `b66f069f`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/BottleneckLower.lean` holds 9 theorems. All print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage8.lean`). No `sorry`, no axiom. The stage's fallback was not needed.

| | Status | What it states |
|---|---|---|
| The level sets | proved | `coarea_ge`: for `g ≥ 0` whose positive set has mass at most `½`, `2·φ·Σ_x μ(x)·g(x) ≤ Σ_{x,y} Q(x, y)·|g(x) − g(y)|`. It needs a symmetric `Q` and `μ ≥ 0`. Supporting: `sum_abs_ind`, `Σ_{x,y} Q(x, y)·|1_S(x) − 1_S(y)| = 2·Q(S, Sᶜ)`. |
| S117a | proved | `lemma1311`, Lemma 13.11: for `ψ ≥ 0` whose positive set has mass at most `½`, `(φ²/2)·‖ψ‖² ≤ ℰ_Q(ψ)`. Supporting: `weighted_cs`, the weighted Cauchy–Schwarz inequality. |
| S117b | proved | `form_parts`: with `f₊ = max(f − M, 0)` and `f₋ = max(M − f, 0)`, `ℰ(f₊) + ℰ(f₋) ≤ ℰ(f)`, for any level `M` and `Q ≥ 0`. |
| S117c | proved | `bottleneck_poincare`: `φ²/2` is a Poincaré constant of `(Q, μ)`. Supporting: `exists_median`. `bottleneck_sandwich` adds S104: if the bound is attained at a set of positive mass at most `½`, every Poincaré constant is at most `2·φ`, so the largest lies in `[φ²/2, 2·φ]`. |
| S117's witness | proved | `bottleneck_lower_witness`: the two-state kernel with `0 < a ≤ b ≤ 1`. `φ = b` bounds every set of mass at most `½`, with equality at `{1}`, and the largest Poincaré constant `a + b` (`two_gap`) lies in `[b²/2, 2b]`. |

**Changes from the posed form.**
- *The level sets are done by induction on the size of the positive set*, the brief's second option. There is no integral over the level.
- *(b) asks only `Q ≥ 0`*; (a) and (c) ask also a symmetric `Q` with `Σ_y Q(x, y) ≤ μ(x)`, as posed.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 9, as above.
- Clean-archive verify on `b66f069f`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**The level sets.** By induction on the size of the positive set `S` of `g`. Let `v > 0` be the least positive value of `g`, taken at `x₀`, and let `h = g − v·1_S`.
- *`h` is smaller.* `h ≥ 0`, and its positive set lies in `S` without `x₀`, so it is smaller and still has mass at most `½`.
- *The pairs split.* For every pair, `|g(x) − g(y)| = |h(x) − h(y)| + v·|1_S(x) − 1_S(y)|`, in each of the four cases of membership.
- *The induction closes.* The first part is at least `2·φ·Σ μ·h` by induction. The second is `v·2·Q(S, Sᶜ) ≥ 2·φ·v·μ(S)`. And `Σ μ·g = Σ μ·h + v·μ(S)`.

**(a)** Apply the level sets to `g = ψ²`, which has the same positive set: `2·φ·‖ψ‖² ≤ Σ Q·|ψ(x)² − ψ(y)²| = Σ Q·|ψ(x) − ψ(y)|·(ψ(x) + ψ(y))`. Cauchy–Schwarz bounds the square of the right side by `Σ Q·(ψ(x) − ψ(y))² · Σ Q·(ψ(x) + ψ(y))² ≤ 2ℰ(ψ)·4‖ψ‖²`, using `(s + t)² ≤ 2s² + 2t²`, symmetry and `Σ_y Q(x, y) ≤ μ(x)`. So `4φ²‖ψ‖⁴ ≤ 8ℰ(ψ)‖ψ‖²`. No square root is taken.

**(b)** Pointwise, `(u⁺ − v⁺)² + (u⁻ − v⁻)² ≤ (u − v)²`, since `u − v = (u⁺ − v⁺) − (u⁻ − v⁻)` and `(u⁺ − v⁺)·(u⁻ − v⁻) ≤ 0`. It is checked in the four sign cases, and summed against `Q ≥ 0`.

**The median.** `M` is the least value `v` of `f` with `μ{f ≤ v} ≥ ½`, so `μ{f > M} ≤ ½`. If `μ{f < M} > ½`, the largest value below `M` would qualify, against the choice of `M`.

**(c)** `f₊` and `f₋` are positive exactly on `{f > M}` and `{f < M}`, so (a) applies to each, and (b) adds them. `‖f₊‖² + ‖f₋‖² = Σ μ·(f − M)² = Var(f) + (μ(f) − M)² ≥ Var(f)`.

**The sandwich.** S104b at the set where `φ·μ(S₀) = Q(S₀, S₀ᶜ)`: `c·μ(S₀) ≤ 2·Q(S₀, S₀ᶜ) = 2·φ·μ(S₀)`.

**The witness.** With `a ≤ b`, the sets of mass at most `½` are `∅`, `{1}`, and `{0}` when `a = b`. `Q({1}, {0}) = ab/(a + b) = b·μ{1}`.

### 2026-11-26 — Stage 9: S118 proved, (d) included

**Landed:** `7dce7a35`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/TwoStepMixing.lean` holds 23 theorems. All print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage9.lean`). No `sorry`, no axiom. (d)'s fallback was not needed.

| | Status | What it states |
|---|---|---|
| S118a | proved | `RevChain.form_sq`: the form of `P²`'s flow is `‖u‖² − ‖Pu‖²`. `RevChain.contract`: if `c₂` is a Poincaré constant of `P²`'s flow, `‖Pᵗu‖² ≤ (1 − c₂)ᵗ·‖u‖²` for `μ(u) = 0`. Supporting: `RevChain.pow`, that `Pᵗ` is reversible for `μ`, and `RevChain.contract_one`. |
| S118b | proved | `RevChain.tv_sq_le`: for `μ(x) > 0` and every `t`, `(Σ_y |Pᵗ(x, y) − μ(y)|)² ≤ (1 − c₂)ᵗ·(1/μ(x) − 1)`. |
| S118c | proved | `RevChain.two_step_of_stays`: if `P(x, x) ≥ a ≥ 0` at every state of positive mass and `c` is a Poincaré constant of `P`'s flow, `2·a·c` is one of `P²`'s. `RevChain.two_step_lazy`: at `a = ½`, `c` itself. |
| S118d | proved | `ReachHyp.two_step_poincare`: at S99b's chain with `q₀` as in S105c and `σ = K(∅, ∅) > 0`, `q₀·min(q₀, σ)/(|C| + 1)` is a Poincaré constant of `K²`'s flow. `pair_poincare` holds it on any reversible chain whose mass lies on a down-closed family. Supporting: `stayPath`, `stayPath_edge`, `stayPath_card`, `stayPath_flow`, `pairPath`, `pairPath_count_le`, `pairPath_flow`. |
| S118e | proved | `ReachHyp.one_stay_rate`, (b) with (d): from every admitted start `s`, `(Σ_t |Kⁿ(s, t) − μ(t)|)² ≤ (1 − q₀·min(q₀, σ)/(|C| + 1))ⁿ·(1/μ(s) − 1)`. `ReachHyp.two_step_rate` is the same on any given `c₂`. |
| S118's witnesses | proved | `two_step_witness`: for the two-state kernel, `1 − (1 − a − b)²` is a Poincaré constant of `P²`'s flow, with equality at every function. At `a = b`, (b) holds with equality from state `0`: both sides are `(1 − 2a)^{2t}`. `one_stay_witness`: at the two-point chain (d)'s hypotheses hold together, so `K²`'s flow has a positive constant there. |

**Changes from the posed form.**
- *(d) is proved on any reversible chain whose mass lies on a down-closed family* (`pair_poincare`), then applied at S99b's chain.
- *The constant keeps the posed `|C| + 1`.* The two-step paths have at most `|C|` edges, so for `|C| ≥ 1` the same argument gives `q₀·min(q₀, σ)/|C|`. That form is not stated in Lean.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 23, as above.
- Clean-archive verify on `7dce7a35`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**(a)** `Pᵗ` is reversible for `μ`, by induction on `t`. S103a for `P²` gives `ℰ₂(u) = ‖u‖² − ⟨u, P(Pu)⟩`, and self-adjointness turns the second term into `‖Pu‖²`.
- *One step.* For `μ(v) = 0` the Poincaré inequality reads `c₂·‖v‖² ≤ ‖v‖² − ‖Pv‖²`, so `‖Pv‖² ≤ (1 − c₂)·‖v‖²`.
- *The induction.* `P` keeps the mean zero, since `μ` is stationary. If `‖u‖ = 0`, every power keeps it zero, since `‖Pv‖ ≤ ‖v‖` (S106a). Otherwise the step at `u` shows `1 − c₂ ≥ 0`, which the induction needs.

**(b)** Let `g = 1_x/μ(x) − 1`. It has mean zero and `‖g‖² = 1/μ(x) − 1`.
- By reversibility of `Pᵗ`, `Pᵗ(x, y) − μ(y) = μ(y)·(Pᵗg)(y)`.
- So `Σ_y |Pᵗ(x, y) − μ(y)| = Σ_y μ(y)·|(Pᵗg)(y)|`. The weighted Cauchy–Schwarz inequality with `Σ μ = 1` bounds its square by `‖Pᵗg‖²`, and (a) bounds that.

**(c)** For `x ≠ y` with `μ(x) > 0` and `P(x, y) > 0`, reversibility gives `μ(y) > 0`. The terms `z = x` and `z = y` of `P²(x, y) = Σ_z P(x, z)·P(z, y)` give `P²(x, y) ≥ (P(x, x) + P(y, y))·P(x, y) ≥ 2a·P(x, y)`. So off the diagonal `P²`'s flow is at least `2a` times `P`'s, and S103c orders the forms.

**(d)** S105b with paths of `K²`'s edges.
- *The paths.* `stayPath s t` is S105's canonical path from `s` down to `∅` and up to `t`, with one step at `∅` when `|s| + |t|` is odd, so its length is even. `pairPath s t` takes every other state.
- *Each edge carries enough flow.* A step of `stayPath` is a removal from a subset of `s`, an addition into a subset of `t`, or the stay. Between sets of `F` a removal carries flow at least `q₀`, and so does an addition, by symmetry of the flow. A two-step edge `a → b → c` has `K²`-flow at least `μ(a)·K(a, b)·K(b, c)`:
  - with no stay, `Q(a, b)·K(b, c) ≥ q₀·Q(b, c) ≥ q₀²`, since `μ(b) ≤ 1`;
  - with the stay first, `σ·Q(∅, c) ≥ σ·q₀`;
  - with the stay second, `Q(a, ∅)·σ ≥ q₀·σ`.

  The stay is a single step, so an edge cannot hold it twice.
- *No edge occurs twice on a path.* Along `stayPath` the sizes fall by one to `0`, hold at most once, then rise by one. So the sizes at the two ends of a two-step edge fix its place: a falling pair lies on the way down, a rising pair on the way up, and an equal pair only at the bottom. This is `omega` over the size of each state.
- *The load.* A path has at most `|C| + 1` edges. Let `m = q₀·min(q₀, σ)`. An edge used by some pair of positive mass carries `K²`-flow at least `m`, and its load is at most `(|C| + 1)·Σ_{s,t} μ(s)·μ(t) = |C| + 1 ≤ (|C| + 1)/m·Q₂(e)`. An edge no such pair uses carries no load. S105b gives the constant `m/(|C| + 1)`.

**(e)** (b) with (d)'s constant.

**The witnesses.** On functions of mean zero the two-state kernel multiplies by `1 − a − b` (S106). So with `w` the centred `f`, `ℰ₂(f) = ‖w‖² − (1 − a − b)²·‖w‖² = (1 − (1 − a − b)²)·Var(f)`. At `a = b`, S119's witness gives the distance `|1 − 2a|ᵗ` from state `0`, and `μ(0) = ½`. At the two-point chain, S105c's `q₀` exists and the stay at `∅` is positive (S97c).

### 2026-11-26 — Stage 10: S114 proved, (d) left

**Landed:** `07ba4f12`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/MeasurableConvergence.lean` holds 23 theorems on Mathlib's `Kernel`, `∘ₖ` and `Kernel.Invariant`. All print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage10.lean`). No `sorry`, no axiom. The stage's fallback was not needed.

| | Status | What it states |
|---|---|---|
| The powers | proved | `kpow κ n`, with `κ⁰ = id` and `κⁿ⁺¹ = κⁿ ∘ₖ κ`, is Markov. `kpow_add`: `κᵐ⁺ⁿ = κᵐ ∘ₖ κⁿ`. `kpow_toReal_add`: `κᵐ⁺ⁿ(x, B) = ∫ κᵐ(z, B) dκⁿ(x, dz)`. |
| S114a | proved | `osc_le`: for probability measures `μ₁`, `μ₂` with `δ·ν ≤ μ₁` and `δ·ν ≤ μ₂`, `ν` a probability, and measurable `f` with `a ≤ f ≤ b`: `∫ f dμ₁ − ∫ f dμ₂ ≤ (1 − δ)·(b − a)`. At `μ₁ = κ(x, ·)` and `μ₂ = κ(y, ·)` it is the posed form. Supporting: `minor_lintegral`, `minor_integral`. |
| S114b | proved | `kpow_osc_le`: if `δ·ν ≤ κʳ(x, ·)` at every `x`, then `|κⁿ(x, B) − κⁿ(y, B)| ≤ (1 − δ)^⌊n/r⌋` for every measurable `B`. `kpow_dist_le`: the same with `π(B)` in place of `κⁿ(y, B)`, for a probability `π` invariant under `κ`. Supporting: `kpow_osc_step`, `lintegral_kpow_invariant`. |
| S114c | proved | `atom_kpow`: `κᴷ(x, {o}) ≥ εᴷ` from every `x`. `atom_minor`: `εᴷ·δ_o ≤ κᴷ(x, ·)`. `atom_osc_le`, `atom_dist_le`: (b) with `δ = εᴷ` and `r = K`. Supporting: `atom_reach`, `n` steps reach the level `k(x) − n` with probability at least `εⁿ`. |
| S114d | left | Marked "if cheap". See below. |
| S114e | proved | `Spline.clamped_sum_one`: the clamped basis sums to one on `[lo, hi]`. `Spline.gate_count_le`: with the sites in `[lo, hi]`, a configuration passing `Gate … c` with `c > 0` has at most `(Σ_i wᵢ)/c` basis functions. `Spline.gateFamily_card_le`: a configuration of the gate family holds at most `(Σ_i wᵢ)/c − m` knots, so (c)'s `K` exists with no cap in the prior. |
| S114's witnesses | proved | `const_witness`: on `Fin 2`, the kernel that moves to `0` from every state meets (c)'s hypotheses with `k = val`, `ε = 1` and `K = 1`; `δ_0` is invariant, and (c) gives `κⁿ(x, B) = δ_0(B)` for `n ≥ 1`. `Spline.gate_count_witness`: the order-one basis with one site at `½`, weight 1 and `c = 1` passes the gate, and (e)'s bound `1 ≤ 1/1` is attained. |

**Changes from the posed form.**
- *(a) is stated for any two probability measures above `δ·ν`.* `δ ≤ 1` is not assumed; a minorization of a probability measure forces it.
- *(b) holds at every `r`*, `r = 0` included, where the bound is 1.
- *(c) drops two hypotheses.* `{o}` is measurable because it is `k⁻¹(0)`, and `ε > 0` is not used.
- *(e) proves its premise.* The posed "where the clamped basis sums to one at every site" becomes "where the sites lie in `[lo, hi]`", by `clamped_sum_one`.

**S114d, left.** It needs `P` as a kernel on a finite type, `x ↦ Σ_y P(x, y)·δ_y`. Then `κⁿ(x, {y}) = Pⁿ(x, y)` by an induction through integrals against sums of point masses. Finally, S99a's form needs a sum over states, `Σ_y |Pⁿ(x, y) − μ(y)| = 2·max_B (Pⁿ(x, B) − μ(B))`, where (b) bounds sets. S99a already holds on finite types. On the brief's "if cheap", this is not cheap.

**What stays a premise for the engine,** as posed, named and not proved:
- its kernel as a measurable object on the union of the knot spaces;
- invariance of the posterior, Green's detailed balance there;
- `ε`, a lower bound on the probability of an accepted death over the admissible configurations.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 23, as above.
- Clean-archive verify on `07ba4f12`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** S114d, if wanted: the matrix kernel and the identity `κⁿ(x, {y}) = Pⁿ(x, y)`, then the sum over states from the bound on sets.

#### Methods

**(a)** Shift `f` both ways: `g = f − a` and `h = b − f` lie in `[0, b − a]`.
- *The minorization passes to integrals.* `δ·∫ g dν = ∫ g d(δ·ν) ≤ ∫ g dμ` for `g ≥ 0`, by monotonicity of the lower integral in the measure. In real numbers this needs `g` bounded, so the lower integral is finite.
- *The step.* `δ·(∫ f dν − a) ≤ ∫ f dμ₂ − a` and `δ·(b − ∫ f dν) ≤ b − ∫ f dμ₁`. Adding them gives `∫ f dμ₁ − ∫ f dμ₂ ≤ (1 − δ)·(b − a)`, and `∫ f dν` cancels. No residual measure `(μ − δ·ν)/(1 − δ)` is formed.

**(b)** Let `fₙ(z) = κⁿ(z, B)`, with values in `[0, 1]`.
- *One block.* `κⁿ⁺ʳ(x, B) = ∫ fₙ dκʳ(x, ·)`. If `fₙ` varies by at most `c`, take `a = inf fₙ` and `b = a + c`; then (a) bounds the variation of `fₙ₊ᵣ` by `(1 − δ)·c`.
- *The blocks.* Write `n = s + q·r` with `s = n mod r`. `fₛ` varies by at most 1, and each of the `q` blocks multiplies the bound by `1 − δ`.
- *The limit.* Invariance passes to powers: `∫ κⁿ(z, B) dπ(z) = π(B)`, by induction through `π.bind κ = π`. So `π(B)` is an average of `fₙ`, within `(1 − δ)^q` of `fₙ(x)`.

**(c)** By induction on `n`: from `x`, `n` steps reach `{k = k(x) − n}` with probability at least `εⁿ`, with ℕ's truncated subtraction.
- *The first step.* It lands in `{k = k(x) − 1}` with probability at least `ε`. Where `k(x) = 0` that set is `{o}`, and the stay gives `ε`.
- *The rest.* From `z` in that set, `{k = k(x) − (n + 1)} = {k = k(z) − n}`, so the induction applies at `z`.
- *At `n = K`.* `k(x) − K = 0` and the set is `{o}`. On a measurable `B`, `εᴷ·δ_o(B)` is `εᴷ` if `o ∈ B` and `0` otherwise, and `κᴷ(x, B) ≥ κᴷ(x, {o})`.

**(e)** Below `hi`, the clamped basis is the B-spline basis, which sums to one there (S85c). At `hi`, it is the last span's polynomials, which sum to the polynomial 1. Summing the gate over the `n` basis functions: `n·c ≤ Σ_j Σ_i wᵢ·N_j(xᵢ) = Σ_i wᵢ·Σ_j N_j(xᵢ) = Σ_i wᵢ`. The gate family's configurations have clamped knots (`knotSeq_clamped`) and `m + |ξ|` basis functions.

### 2026-11-26 — Stage 11: S120 proved

**Landed:** `e49d695d`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/ScanRate.lean` holds 40 theorems. All print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage11.lean`). No `sorry`, no axiom. Rates are carried in the square: a rung's hypothesis is `‖kᵢf‖² ≤ ρᵢ²·‖f‖²` for `μᵢ(f) = 0`, S118a's form at `t = 1`.

| | Status | What it states |
|---|---|---|
| Kernel algebra | proved | `mulVec_comp`, `comp_assoc'`, `idK_comp`, `compList_append`. `contract_of_stationary`: a nonnegative stochastic kernel that keeps `μ` contracts `L²(μ)`. `adjoint_comp`, `adjoint_compList`, `adjoint_pow`: `T`-adjoints of compositions, lists of reversible kernels and powers. |
| S120a | proved | `prodKernel_contract`: rungs `RevChain (k i) (μ i)` with rates `ρᵢ ≤ ρ ≤ 1` give `‖(⊗kᵢ)u‖² ≤ ρ²·‖u‖²` for `Π(u) = 0`. Supporting: `lift_step`, for one rung `‖Kᵢv‖² ≤ (1 − ρᵢ²)·‖Eᵢv‖² + ρᵢ²·‖v‖²` for every `v`, `Eᵢ` the redraw of rung `i` from `μᵢ`; `partProd_contract`, the same with `Eₛ` for the rungs in any set `s`; `partProd_comm_lift`, `redraw_idem`, `redraw_pyth`, `revChain_liftRung`. |
| S120b | proved | `scan_contract`: `‖Ku‖² ≤ ρ²·‖u‖²` for `Π(u) = 0`, `K` = `prodScanKernel` with any list of exchanges. `revScanKernel` is the exchanges in reverse order, then the product step; `revScan_contract` is the same bound for it. `scan_adjoint`: `Π(x)·K(x, y) = Π(y)·K*(y, x)`, `K*` the reversed scan. |
| S120c | proved | `scan_tv_sq_le`: for `Π(x) > 0`, `(Σ_y |Kⁿ(x, y) − Π(y)|)² ≤ ρ²ⁿ·(1/Π(x) − 1)`. |
| S120d | proved | `scan_autocov_le`: `|γ_j| ≤ ρʲ·Var_Π(h)`. `scan_mse_le_rate`: for `ρ < 1` and `t ≥ 1`, the stationary mean-square error of `t` draws is at most `(1 + ρ)/(1 − ρ)·Var_Π(h)/t`. Supporting: `geom_double_sum_le`, `Σ_{s,u<t} ρ^|s−u| ≤ t·(1 + ρ)/(1 − ρ)`. |
| S120's witnesses | proved | `two_rate`: the two-state kernel contracts its functions of mean zero by `|1 − a − b|`, with equality. `scan_witness`: two such rungs meet (b)'s hypotheses with `ρ = |1 − a − b|`, for every list of exchanges. |

**Changes from the posed form.**
- *The rates are bounded by 1.* `ρ ≤ 1` is assumed. A larger `ρ` says nothing, since `K` contracts `L²(Π)` anyway.
- *(d) names the theorem `scan_mse_le_rate`*, since `scan_mse_le` is S102's.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 40, as above.
- Clean-archive verify on `e49d695d`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**(a)** Write `Kₛ` for the rungs in `s` stepping, `Eₛ` for their redraw from `μ`, and `R = ρ²`. The claim is `‖Kₛu‖² ≤ (1 − R)·‖Eₛu‖² + R·‖u‖²` for every `u`. At `s` = every rung, `Eₛu` is the constant `Π(u) = 0`, which gives (a).
- *One rung, `lift_step`.* Split `v = m + w` with `m = Eᵢv`.
  - `Kᵢm = m`, since `m` does not see rung `i`, and `Eᵢw = 0`, since `Eᵢ` is idempotent.
  - Self-adjointness gives `⟨m, Kᵢw⟩ = ⟨Kᵢm, w⟩ = ⟨m, w⟩ = ⟨v, Eᵢw⟩ = 0`, so `‖Kᵢv‖² = ‖m‖² + ‖Kᵢw‖²` and `‖v‖² = ‖m‖² + ‖w‖²`.
  - *No fibers are parametrized.* `Eᵢ` keeps `Π`, so `‖Kᵢw‖² = Σ_x Π(x)·Eᵢ[(Kᵢw)²](x)`. Here `Eᵢ[(Kᵢw)²](x) = ‖kᵢf_x‖²_{μᵢ}` with `f_x(b) = w(x with b at i)`, and `μᵢ(f_x) = Eᵢw(x) = 0`. So the rung's rate applies at each `x`, and `Eᵢ` folds the sum back to `ρᵢ²·‖w‖²`.
- *The induction over `s`.* `K_{s∪i} = Kᵢ ∘ Kₛ` (S108), and `Eᵢ` commutes with `Kₛ` and with `Eₛ` for `i ∉ s`. Both orders are `partProd` of the family with `Eᵢ`'s kernel at `i`, through `compList` of lifts.
  - Write `a = ‖EᵢEₛu‖²`, `b = ‖Eᵢu‖²`, `c = ‖Eₛu‖²`, `d = ‖u‖²` and `r = ρᵢ²`. One rung and the claim at `Eᵢu` and at `u` bound the left side by `(1 − r)·((1 − R)·a + R·b) + r·((1 − R)·c + R·d)`.
  - *Pythagoras for `Eᵢ`.* `c − a = ‖Eₛ(u − Eᵢu)‖² ≤ ‖u − Eᵢu‖² = d − b`, since `Eₛ` keeps `Π` and so contracts.
  - What is left is `r·(1 − R)·(c − a) ≤ (1 − r)·R·(d − b)`, which holds since `r ≤ R`.

**(b)** `K = (⊗kᵢ)·X`, `X` the exchanges in order. `X` keeps `Π`, so it keeps the mean zero, and it contracts `L²(Π)`. So `‖Ku‖² ≤ R·‖Xu‖² ≤ R·‖u‖²`. The reversed scan is `X*·(⊗kᵢ)`, with `X*` the exchanges reversed: `‖X*(⊗kᵢ)u‖² ≤ ‖(⊗kᵢ)u‖² ≤ R·‖u‖²`. Each exchange and the product step are reversible for `Π` (S98a, and `Π(x)·Πᵢkᵢ(xᵢ, yᵢ) = Πᵢ μᵢ(xᵢ)·kᵢ(xᵢ, yᵢ)`). So the adjoint of the scan is the reversed scan, and the relation passes to powers.

**(c)** S118b's route, through the reversed scan.
- `g = 1_x/Π(x) − 1` has mean zero and `‖g‖² = 1/Π(x) − 1`.
- The adjoint relation at `n` and the rows of `K*ⁿ` summing to one give `Kⁿ(x, y) − Π(y) = Π(y)·(K*ⁿg)(y)`.
- The weighted Cauchy–Schwarz inequality bounds the square of the sum by `‖K*ⁿg‖²`, and (b) for the reversed scan, `n` times, bounds that by `Rⁿ·‖g‖²`.

**(d)** For `f = h − Π(h)`, `γ_j = ⟨f, Kʲf⟩` and `‖Kʲf‖² ≤ Rʲ·‖f‖²`. Cauchy–Schwarz gives `γ_j² ≤ (ρʲ·‖f‖²)²`. The stationary mean-square error is `Σ_{s,u<t} γ_|s−u|/t²` (S106d's `stationary_mse`, which holds for any stationary kernel).
- `Σ_{s<t} ρ^(t−s) ≤ ρ/(1 − ρ)`, by induction on `t`.
- Adding the last row and column, the double sum grows by `2·ρ/(1 − ρ) + 1 = (1 + ρ)/(1 − ρ)` at each step.

**The witnesses.** On functions of mean zero the two-state kernel multiplies by `1 − a − b` (S106), so its rate is `|1 − a − b| ≤ 1`, with equality.

### 2026-11-26 — Stage 12: S121, S122 and S123 proved, with S121c and S123's S79 half left

**Landed:** `c9308d26`, and the commit that adds this entry.

**Per statement.** 17 theorems over three modules, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage12.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| S121a | proved | `unitInfo_law` (`ReversibleJump/UnitInfoMarginal.lean`): with `β` and `ε` Gaussian, independent and centred, `β` of covariance `m·σ²·G⁻¹` and `ε` of covariance `σ²·I`, `y = Zβ + ε` is Gaussian, centred, of covariance `σ²·(I + m·H)`. It is `BASS.gaussian_marginal_response` at `Ω = I` and `τ = 1/m`. |
| S121b | proved | `hatMat_symm`, `hatMat_idem`, `hatMat_trace`: `H = Z·G⁻¹·Zᵀ` is a symmetric projection of trace `p`. `unitInfo_inverse`: `(I + m·H)·(I − (m/(m + 1))·H) = I`. `unitInfo_det`: `det(I + m·H) = (m + 1)ᵖ`. `unitInfo_quadratic`: `yᵀ(I − (m/(m + 1))·H)y = yᵀy − (m/(m + 1))·bᵀG⁻¹b`, E2's scale, which `unitInfo_scale_eq` rewrites further. |
| S121c | left | Mathlib defines `multivariateGaussian` on `EuclideanSpace ℝ ι` (`Probability/Distributions/Gaussian/Multivariate.lean`) but holds no density for it. What is missing: the density of a nondegenerate Gaussian vector against Lebesgue measure, `(2π)^{−n/2}·det(S)^{−1/2}·exp(−½·yᵀS⁻¹y)`, and the identification of a `HasGaussianLaw` vector of given mean and covariance with that measure. With both, (a) and (b) give the posed density at once. |
| S121's witness | proved | `unitInfo_witness`: one column and two sites, `Z = (1, 1)ᵀ`. Then `G = 2`, `H = ½·𝟙𝟙ᵀ` and `det(I + m·H) = m + 1`, and the inverse has diagonal `(m + 2)/(2(m + 1))` and off-diagonal `−m/(2(m + 1))`. |
| S122 | proved | `Spline.affine_second_deriv` (`Spline/AffineSecondDerivative.lean`). Take `f` with derivative `f′(v)` at every `v` near `u`, `f′` with derivative `f₂` at `u`, and `g(x) = s·f((x − x₀)/s) + b` with `s > 0`. Near `x₀ + s·u`, `g` has derivative `f′((x − x₀)/s)`. That derivative has derivative `f₂/s` at `x₀ + s·u` and equals `f′(u)` there. The curvature is divided by `s`. |
| S122's witness | proved | `affine_second_deriv_witness`: the parabola `f(v) = v²`, where `g″ = 2/s`. |
| S123 | proved | `BARS.gatedEnsemble` (`BARS/GatedEnsemble.lean`): S92's ensemble with draw `i`'s peaks S70's `significantPeaks (f i) θ` on a grid `x`. With the grid's points distinct: `gated_meanCount`, the mean count is `Σ_i wᵢ·significantPeakCount (f i) θ`; `gated_intensity_union`; `gated_intensity_window`, a window holding the grid has intensity the mean gated count; `gated_sum_binValue`, the cells of the grid's points carry values summing to it; `gated_coverage_mem`. |
| S123, with S79's lower half | left | Marked "if cheap". See below. |
| S123's witness | proved | `gated_witness`: two draws of weight ½ on the grid `0, …, 4`, S75c's twin list (two gated peaks at `9/10`) and its tie broken (one). The mean gated count and the intensity of `[0, 4]` are both `3/2`. |

**Changes from the posed form.**
- *S121a takes `β` and `ε` independent*, as `gaussian_marginal_response` does. For a jointly Gaussian pair, uncorrelated is independent.
- *S123's spans are the draws' reported spans.* S92b holds for any spans, so S70's span level is not threaded through.

**S123's half with S79, left.** S70's coded count gates relative to each draw's own range, `θ·range(fᵢ)`. S79's sandwich gates bar lengths at a fixed gate. Joining them needs two things: the coded count as a bar count, which S70d and S74 give only per convention; and a bound on how far the range moves inside S80's band, which moves the relative gate by up to `2ε·θ`. Not cheap.

**Gates:**
- `lake build` by name on the three modules with the linter set: no warnings.
- `#print axioms` on all 17, as above.
- Clean-archive verify on `c9308d26`: the build by module name, axioms and meta-CI exit 0, no `sorryAx`. *Corrected 2026-11-27:* that build did not cover the root `Enthymemata`, and the root did not elaborate at `c9308d26`. It had not elaborated since `e49d695d` (S120), from which `RedrawRung` (`51523194`) and `ScanRate` both declared `ReversibleJump.redraw_stationary`. Repaired at `821f0c83`, which renames ScanRate's lemma `redrawFam_stationary`.

**Follow-ups:**
- S121c, when Mathlib gives a Gaussian vector's density.
- S123's half with S79, as above.

#### Methods

**S121a.** The covariance hypotheses are `gaussian_marginal_response`'s at `Ω = I` and `τ = m⁻¹`: `(σ²·(m⁻¹)⁻¹)·(Zᵀ·I⁻¹·Z)⁻¹ = (m·σ²)·G⁻¹`, and its conclusion `σ²·(I + (m⁻¹)⁻¹·Z·(ZᵀZ)⁻¹·Zᵀ)` is `σ²·(I + m·H)`. `inv_inv` holds at `m = 0` too.

**S121b.**
- *Symmetry.* `Hᵀ = Z·(G⁻¹)ᵀ·Zᵀ`, with `(G⁻¹)ᵀ = (Gᵀ)⁻¹ = G⁻¹`.
- *Projection.* `H·H = Z·(G⁻¹·G)·G⁻¹·Zᵀ = H`.
- *Trace.* `tr(Z·(G⁻¹Zᵀ)) = tr(G⁻¹·ZᵀZ) = tr(I) = p`.
- *Inverse.* `(I + m·H)(I − c·H) = I + (m − c − m·c)·H`, by `H² = H`, and `m − c − m·c = 0` at `c = m/(m + 1)`.
- *Determinant.* Sylvester's identity, `det(I + A·B) = det(I + B·A)` (`Matrix.det_one_add_mul_comm`), with `A = m·Z` and `B = G⁻¹Zᵀ`, gives `det(I_p + m·I_p) = (m + 1)ᵖ`.
- *Quadratic form.* `yᵀHy = (Zᵀy)ᵀG⁻¹(Zᵀy)`, by moving `Z` across the dot product.

**S122.** The map `x ↦ (x − x₀)/s` is continuous and sends `x₀ + s·u` to `u`, so "near `u`" pulls back to "near `x₀ + s·u`". At each such `x`, `hasDerivAt_affine_unit` gives `g′(x) = f′((x − x₀)/s)`. The chain rule gives the second derivative `f₂·(1/s)`, and `curvature_affine` divides the curvature by `s`.

**S123.** On distinct grid points, a draw's located peaks number its coded count (`card_image_of_injective`). A window holding the grid holds every peak, so S92a's window statement gives the mean gated count. The cells of the grid's points hold every peak's cell, so S92a's binned sum does too.

### 2026-11-26 — Stage 13: Theorem 4.56 on the clamped basis proved; S124a and S124c open

**Landed:** `f4032895`, and the commit that adds this entry.

**Per statement.** `Spline/ClampedZeroCount.lean` holds 6 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage13.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| Theorem 4.56 | proved | `theorem456_clamped`: on clamped knots of order `m ≥ 2` with simple interior knots, a draw `Σ βᵢNᵢ` that vanishes on no subinterval of `[lo, hi]` has at most `n − 1` zeros in `[lo, hi]`. This is Theorem 4.56 on the engine's basis, with no premise. Supporting: `draw_piece_ne_zero`, `draw_leftPiece_ne_zero`, `draw_mem_isolatedZeros`: a zero in `[lo, hi]` of a curve that vanishes on no subinterval and has its breaks inside `(lo, hi)` is an isolated zero. |
| Theorem 4.56's witness | proved | `theorem456_clamped_witness`: the clamped cubic basis with the interior knot `½` meets the hypotheses at the draw with all coefficients one, the constant 1. |
| S124's witness | proved | `schoenberg_whitney_witness`: on that basis the first B-spline is zero on `[½, 1)`. So the sites `½ < 5/8 < 3/4 < 7/8 < 15/16`, the first outside its B-spline's support `[0, ½)`, give a zero column and a zero determinant. |
| S124a | open | The premise `h461` at simple interior knots; Theorem 4.56 is its ingredient, not the statement. Stage 15. |
| S124b | waits | On S112b, at stage 14. |
| S124c | open | Stage 15. See below. |

**Changes from the posed form.**
- *(a) is stated on the clamped basis*, the engine's case, rather than on a general sequence `y₁ ≤ ⋯ ≤ y_{n+m}`. The count is over `[lo, hi]` and Theorem 4.53 gives it directly, since `n = m + K`.

**What S124c lacks.** Schumaker's proof of Theorem 4.61 takes `l` the first nonzero coefficient and `r` the first index after it at which the draw vanishes on a span. The block `l, …, r` then has `r − l + 1` zeros, against Theorem 4.56. Four pieces are missing:
- *Local linear independence.* If a draw vanishes on a nonempty span, the `m` coefficients active there are zero. It follows from (a) on the span's B-splines, but is not stated.
- *(a) on a block.* `Σ_{i=l}^{r} cᵢNᵢ` is a draw of the full basis with coefficients zero off `[l, r]`. It vanishes on `[lo, y_l]` and on `[y_{r+m}, hi]`. Each end interval must be shown to take `m` from Theorem 4.53's count, through `intervalMult` and `leftEndMult`, leaving `r − l` for the zeros between.
- *The closed right end* does not arise (correction at the stage 13 review). `h461` quantifies over sites that satisfy `InSupport`, so every site lies left of its support's right end. `InSupport` stays as it is.
- *The case split itself*, with the case `t_l = y_l`, which forces `y_l = ⋯ = y_{l+m−1}` and `c_l·N_l(t_l) ≠ 0`.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 6, as above.
- Clean-archive verify on `f4032895`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** S124a and S124c, as stage 15, with the three pieces above.

#### Methods

**(a)** The draw's curve is a curve of the space of order `m` with simple knots (S85e at agreement order `m − 2`, `drawCurveSmooth_inSpace`). Its breaks are among the interior knots, at most `n − m` of them. So Theorem 4.53 for simple knots (`theorem453_simple_of_rolle`) bounds its `zeroCount` by `m + (n − m) − 1 = n − 1`. A zero `z ∈ [lo, hi]` is an isolated zero:
- *The piece at `z` is nonzero.* Below `hi` there is an interval `(z, z + δ)` inside `[lo, hi]` with no break, on which the curve is that piece, and the draw is not zero throughout it. At `hi`, which is not a break, the piece is the one in force just to the left.
- *The piece to the left is nonzero.* At a break, which lies inside `(lo, hi)`, the same argument runs to the left. Off the breaks it is the piece at `z`.
- *Its multiplicity is positive.* `isolatedMult` is at least the root multiplicity of the piece at `z`, which is positive since the piece is nonzero and vanishes at `z`.

So the zeros number at most `isolatedZeros.card ≤ isolatedPart ≤ zeroCount ≤ n − 1`.

**The witnesses.** The clamped basis sums to one on `[lo, hi]` (`clamped_sum_one`, S114e), so the draw with all coefficients one is 1. The first cubic B-spline has support `[t₀, t₄) = [0, ½)` (`bspline_nonneg_support`), and its column vanishes at every site in `[½, 1)`.

### 2026-11-26 — Stage 14: S125a to c proved, Lemma 4.51 in full; `Lemma452`'s conclusion witnessed at order 2; S125d left by the fallback

**Landed:** `94c6b816`, `f63dc76f`, and the commit that adds this entry.

**Per statement.** `Spline/KnotSplitting.lean` holds 14 theorems. `f63dc76f` also adds `gate_reachHyp_of` to `ReversibleJump/GateChain.lean`, the general constructor owed from the stage 3 review. Over both modules, all 36 declarations print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage14.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| S125a | proved | `knot_expansion`: if `p_R − p_L` has degree below `m`, then `p_R(x) − p_L(x) = Σ_{i<m} cᵢ·(x − ξ)ⁱ/i!`, `cᵢ = p_R⁽ⁱ⁾(ξ) − p_L⁽ⁱ⁾(ξ)`. |
| S125b | proved | `splitCurve`: `g` with breaks at `ξ − δ` and `ξ` added and its piece on `[ξ − δ, ξ)` replaced by `splitPiece`, `p_L + c₀·((x − ξ + δ)/δ)^{m−1}`. `splitCurve_eval_eq`, (4.123): for `m ≥ 2` and no break of `g` in `[ξ − δ, ξ)`, it equals `g` off `(ξ − δ, ξ)`. `splitCurve_inSpace`: if `g` lies in the space of order `m` with multiplicities `μ` and `ξ` is a break with `μ ξ = m`, it lies in the space with multiplicity `1` at `ξ − δ`, `m − 1` at `ξ` and `μ` elsewhere (`splitMult`). `splitCurve_sum_mult`: with `ξ − δ` not a break, `Σμ` is kept. Supporting: `piece_eq_leftPiece`, `iterate_derivative_power_eval`, `iterate_derivative_add'`. |
| S125c | proved | `splitPiece_between`: for `0 < δ ≤ 1` and `δ·Σ_{1≤i<m} |cᵢ|/i! ≤ |c₀|`, `p_L + c₀·((x − ξ + δ)/δ)^{m−1}` lies between `p_L` and `p_R` on `[ξ − δ, ξ]`. |
| S125d | left | By the stage's fallback. See below. |
| S125e | waits | On S125d. So do S112c and S124b. |
| S125's witnesses | proved | `split_witness`: order 3, a triple knot at `0`, `p_L = 0` and `p_R = 1 + x + x²`. The corrected piece `((x + δ)/δ)²` takes `p_R`'s value `1` at `0`, while the source's form gives `c₀·δ²/(2!·δ²) = ½` and fails (4.123) in the constant term. `jumpCurve`, `split_inSpace_witness`: that curve lies in the space of order 3 with a triple knot at `0`, and every split of it in the split space. |
| `Lemma452`'s conclusion at order 2 | proved | `lemma452_witness`, asked at the stage 5 review. Take the jump through zero `jumpTwo`: `−1` left of `0`, `1` from `0`, a double knot at `0`, multiplicity `2` there and `1` elsewhere. Its split at `δ = 1` is continuous with simple knots at `−1` and `0`, keeps the total multiplicity `2`, and counts at least as many zeros. `jumpTwo_zeroCount_le`: the jump curve counts at most one zero. The split piece `2x + 1` has an isolated zero at `−½`. The conventions of the count do not make the premise's form false here. |
| S109b, any moves | proved | `gate_reachHyp_of`: selection weights and proposals that meet `ReachHyp`'s move fields on `gateCands`, with the target positive exactly there, meet `ReachHyp`. `gate_reachHyp` is its instance at `gateSelect` and `gatePropose`. |

**Changes from the posed form.**
- *The curve is `g` with one piece replaced.* To the right of `ξ`, the brief's corrected formula equals `p_R`, by (a) and the binomial expansion of `((x − ξ + δ)/δ)^{m−1}`. So the two descriptions are one curve. That identity is not stated in Lean, since the construction does not need it.
- *The mirrored curve*, with its simple knot at `ξ + δ`, is not built. Only (d) needs it, at a zero the source's rule approaches from the right.
- *(c)'s threshold avoids a division:* `δ ≤ 1` and `δ·Σ_{1≤i<m} |cᵢ|/i! ≤ |c₀|`. When every higher jump is zero, any `δ ≤ 1` serves. "Between" is `min ≤ · ≤ max`, for either sign of `c₀`.

**What S125d lacks.** Splitting every `m`-tuple knot loses no zeros: `zeroCount m μ` of `s` is at most that of the split curve, with `Σμ` kept. Four pieces are missing:
- *One `δ` below every threshold:* the gaps to the neighbouring breaks, (c)'s threshold, and the distance from `ξ` to the other roots of `p_L` and `p_R`, so that the window holds no zero of `s` except possibly `ξ`.
- *The count at `ξ`.* `s` takes `isolatedMult (p_L, p_R)` there, Definition 4.47's rule of parity and sign, or a zero interval's start. The split curve is continuous at `ξ` and takes its zeros at `ξ` and inside `[ξ − δ, ξ]`. The comparison needs the cofactor signs of `p_L`, `p_R` and the split piece at `ξ`, the sandwich, and the source's side rule, with the mirrored curve where the rule picks the right. The order-2 witness is this comparison at one jump.
- *Localization.* The terms of `zeroCount` away from the window agree, since the pieces do: `isolatedPart`, the interval starts and `leftEndMult` restricted to the breaks and zeros outside `[ξ − δ, ξ]`.
- *The induction over the `m`-tuple knots*, which `splitCurve_inSpace` and `splitCurve_sum_mult` carry.

With (d), `Lemma452 m` holds for every `m ≥ 2` (S125e). Then `theorem453_of_lemma452` gives Theorem 4.53 at every multiplicity, S112c restates the results that rested on `Theorem453`, and S124b follows.

**Gates:**
- `lake build` by name on both modules with the linter set: no warnings.
- `#print axioms` on all 36, as above.
- Clean-archive verify: `94c6b816` exit 0; `f63dc76f`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** S125d, as above; then S125e, S112c and S124b.

#### Methods

**(a)** `p_R − p_L` has degree below `m`, so it is its own Taylor polynomial at `ξ`. Its value at `x` is `Σ_{i<m} aᵢ·(x − ξ)ⁱ` with `aᵢ` the `i`-th Hasse derivative at `ξ`, which is `cᵢ/i!` (`taylor_eval`, `eval_eq_sum_range'`, `taylor_coeff`, `factorial_smul_hasseDeriv`).

**(b)**
- *Constancy between breaks.* The replaced window `[ξ − δ, ξ)` is bounded by two of the new breaks. Inside it both pieces are the split piece; across either end a break intervenes.
- *(4.123).* Off the open window only `x = ξ − δ` carries the new piece. There it is `p_L(ξ − δ) + c₀·0^{m−1} = p_L(ξ − δ)`, and `g`'s piece at `ξ − δ` is `p_L`, since `g` has no break in `[ξ − δ, ξ)`.
- *The space.* The split piece has degree at most `m − 1`.
  - At `ξ − δ`, the split piece less `p_L` is `c₀·δ^{1−m}·(X − (ξ − δ))^{m−1}`. Its derivatives below order `m − 1` vanish at `ξ − δ` (`iterate_derivative_X_sub_pow`), which is agreement at multiplicity 1.
  - At `ξ`, multiplicity `m − 1` asks only the value: `p_L(ξ) + c₀ = p_R(ξ)`.
  - Elsewhere both pieces are `g`'s, or both the split piece.
- *Total multiplicity.* `ξ` stays a break, with `m − 1` in place of `m`, and `ξ − δ` joins with `1`.

**(c)** Put `u = ξ − x ∈ [0, δ]`. Then `θ = ((x − ξ + δ)/δ)^{m−1} = (1 − u/δ)^{m−1}` lies in `[0, 1 − u/δ]`, since `m − 1 ≥ 1`.
- By (a), `p_R − p_L = c₀ + e` with `|e| ≤ Σ |cᵢ|·uⁱ/i! ≤ u·Σ |cᵢ|/i! ≤ u·|c₀|/δ`. This uses `uⁱ ≤ u` for `u ≤ 1` and the threshold.
- For `c₀ ≥ 0`: `0 ≤ c₀·θ ≤ c₀ − c₀·u/δ ≤ c₀ + e`. The case `c₀ < 0` is the mirror.
- So `s_δ − p_L = c₀·θ` lies between `0` and `p_R − p_L`.

**`Lemma452`'s witness.**
- *The jump curve.* Its pieces are the nonzero constants `−1` and `1`, so `zeroSupport ⊆ {0}`, every root multiplicity is `0`, and the one term of `isolatedPart` is at most `0 + 1`. No piece is zero, so no interval starts and `leftEndMult = 0`.
- *The split curve.* `c₀ = 2`, so the split piece on `[−1, 0)` is `−1 + 2·(x + 1) = 2x + 1`. It is nonzero and vanishes at `−½`, which is not a break. So `−½` is an isolated zero, and `zeroCount ≥ isolatedZeros.card ≥ 1`.
- *The multiplicities.* `splitMult` is `1` at `−1`, `1` at `0` and `1` elsewhere, inside `[1, m − 1]` as `Lemma452` asks.

**The other witnesses.** `(δ⁻¹·δ)² = 1 = p_R(0)`, while the source's constant term is `c₀·δ²/(2δ²) = ½`. The triple-knot curve's agreement condition is vacuous at order 3, and it has no break in `[−δ, 0)`.

### 2026-11-26 — The stage 11 closer: S120 at the scan that runs

**Landed:** `cfc89fda`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/ScanRate.lean` gains 7 theorems, 47 in all, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage11b.lean`). Clean-archive verify on `cfc89fda`: build, axioms and meta-CI exit 0, no `sorryAx`.

| | Status | What it states |
|---|---|---|
| The scaling | proved | `acceptProb_smul`, `moveKernel_smul`: a nonzero scaling of the target leaves the acceptance and the move kernel unchanged. `prodTarget_div`, `prodScan_div`: scaling each rung's target leaves the exchanges unchanged, and so the scan. |
| Each rung's rate | proved | `rung_rate`: a rung of S99c's scan under `ReachHyp`, with an involutive reverse, `∅` admitted, a stay `σᵢ` and `q₀ᵢ` as in S105c, contracts its functions of mean zero by `1 − q₀ᵢ·min(q₀ᵢ, σᵢ)/(|C| + 1)` in the square: S118d, then S118a at one step. |
| (c) at the scan | proved | `ReachHyp.scan_tv_sq_le`: for `prodScanKernel π (rungKernel π w q rev) pairs`, any `ρ ≤ 1` with `ρ²` at least every rung's rate, and an admitted start: `(Σ_y |Kⁿ(x, y) − Π(y)|)² ≤ ρ²ⁿ·(1/Π(x) − 1)`, `Π` the normalized product target. |
| (d) at the scan | proved | `ReachHyp.scan_mse_le_rate`: the same with `ρ < 1` bounds the stationary mean-square error of `t ≥ 1` draws by `(1 + ρ)/(1 − ρ)·Var_Π(h)/t`. |

**Changes from the review's form.** *The rate is any `ρ` with `ρ²` at least every rung's rate*, rather than "the largest of those rates". The least such `ρ` is the square root of the largest, so this is the same statement without a square root.

#### Methods

S99c's scan is written on `π` and S120 on the normalized targets `π i/Σπ i`. `acceptProb` is a ratio of the target, so a nonzero factor cancels. The product of the normalized targets is a constant `Π_i (Σπ i)⁻¹` times the product of the `π i`, so the exchanges, as move kernels on the product target, are unchanged. The rung kernels are `moveKernel (π i) …`, already written on `π i`. With the scan rewritten on the normalized targets, S120c and S120d apply. The rung hypothesis comes from S118d's Poincaré constant for `K²` through `RevChain.contract_one`.

### 2026-11-26 — Stage 15: local linear independence proved; S124a and S124c left by the fallback

**Landed:** `ddc4a172`, and the commit that adds this entry.

**Per statement.** `Spline/LocalIndependence.lean` holds 4 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage15.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| Local linear independence | proved | `local_independence`: on a nonempty span `k` and order `j ≥ 1`, if `Σ_{i<N} βᵢ·P_{j,i}` vanishes as a polynomial, with `β` zero from `N` on, then `βᵢ = 0` for every B-spline active on the span, `k + 1 − j ≤ i ≤ k`. Monotone knots, not only clamped ones. Supporting: `bsplinePoly_eq_zero_of_inactive`, the inactive pieces vanish; `sum_bsplinePoly_active`, the active pieces of order `j + 1` sum to one when `j ≤ k`. |
| The witness | proved | `local_independence_witness`: on the clamped cubic knots, a combination vanishing on `[0, ½)` has its first four coefficients zero. |
| The count on a block | left | See below. |
| The case split, S124a, S124c | left | They wait on the count on a block. |

**What the count on a block lacks.** For a block `l, …, r` of a draw on clamped knots with simple interior knots, Schumaker's proof needs at most `r − l` zeros in `(t_l, t_{r+m})`. Through the block draw's curve, Theorem 4.53 bounds its `zeroCount` by `n − 1`. The block's ends must take the rest:
- *On the left with `l ≥ m`*, the curve is zero up to `t_l`, so `leftEndMult = m + (l − m) = l`. This needs the piece at `t_l` nonzero, which local linear independence gives, and the count of interior knots before `t_l`.
- *On the left with `0 < l < m`*, the block's B-splines vanish at `lo` to order at least `l`, so `isolatedPart` holds a root of multiplicity at least `l` at `lo`. The vanishing order of a B-spline at a repeated end knot is not stated; it follows from `derivative_bsplinePoly` by induction. A site `s_l` lies strictly right of `lo`, since `l ≥ 1` makes the support open there.
- *On the right with `r + m ≤ n − 1`*, the zero interval from `t_{r+m}` has no later nonzero piece. Its `intervalMult` is the open-ended branch `m + Σ_{c > t_{r+m}} μ c = n − 1 − r`. At the right end the mirror of the left holds.
- *No other zero interval* lies inside, by the choice of `r`, and the sites are isolated zeros, as in stage 13.

The total is then at least `(r − l + 1) + l + (n − 1 − r) = n`, against `n − 1`. The curve should be the explicit `combo` of `clampedCurve`s, whose pieces are the `bsplinePoly`s on every span. `drawCurveSmooth`'s chosen curves agree with them only on `[lo, hi]`.

**What the case split lacks**, beyond the count: taking `l` the first nonzero coefficient and `r` the first index after it at which the draw vanishes on a span; then local linear independence for `c_{r+1} = ⋯ = c_{r+m−1} = 0`; and the case `t_l = y_l`. With the case split, `fullRank_iff_greedy` holds for the clamped basis at simple interior knots with no premise, by `h461`.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 4, as above.
- Clean-archive verify on `ddc4a172`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** the count on a block, as above, then the case split, S124a and S124c.

#### Methods

**Local linear independence**, by induction on `j`.
- *Order 1.* The pieces are the indicators of their spans, so the sum is `β_k`.
- *The step.* The derivative of `Σ βᵢ·P_{j+1,i}` is `j·Σ γᵢ·P_{j,i}` with `γᵢ = (βᵢ − β_{i−1})/(t_{i+j} − t_i)` (A4, `derivative_sum_bsplinePoly`). It vanishes, so the induction gives `γᵢ = 0` on the B-splines of order `j` active on the span. There `t_{i+j} − t_i ≥ t_{k+1} − t_k > 0`, so `βᵢ = β_{i−1}`.
  - *Near the start*, `k + 1 ≤ j`: the index `0` is active, `β₀ = 0`, and the chain gives `βᵢ = 0` up to `k`.
  - *Otherwise* the coefficients active at order `j + 1`, `k − j ≤ i ≤ k`, are all `β_{k−j}`. The combination is `β_{k−j}` times the sum of the active pieces, which is `1` (S85c on `[t_k, t_{k+1})`), the inactive pieces being zero. So `β_{k−j} = 0`.

### 2026-11-26 — Stage 16: Theorem 4.61 on the clamped basis proved; S124a and S124c closed

**Landed:** `e9b32233`, and the commit that adds this entry.

**Per statement.** `Spline/SchoenbergWhitney.lean` holds 28 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage16.lean`). No `sorry`, no axiom. The setting is clamped knots of order `m ≥ 2` with simple interior knots, `t_j < t_{j+1}` for `m ≤ j ≤ n − 2`.

| | Status | What it states |
|---|---|---|
| (a) The curve | proved | `clampedDraw t m n β`, the `combo` of the `clampedCurve`s with weights `βᵢ`. `clampedDraw_piece`: its piece on a span `k`, `m − 1 ≤ k ≤ n − 1`, is `drawPiece β k = Σ βᵢ·P_{m,i,k}`. The variants `_low` and `_high` give the pieces left of `t_m` and from `hi` on. `clampedDraw_breaks`: the breaks are the interior knots. `clampedDraw_inSpace`: the draw lies in the space with multiplicity 1 at every break. `clampedDraw_eval`: on `[lo, hi]` the draw is `Σ βᵢ·clamped_i`. |
| (b) The ends | proved | `dvd_bsplinePoly_lo`: on the first span, `(X − lo)^{i+j−m}` divides `P_{j,i,m−1}`. `dvd_bsplinePoly_hi`: on the last span, `(X − hi)^{n−1−i}` divides `P_{j,i,n−1}`. Hence `le_rootMultiplicity_lo`: a draw with `βᵢ = 0` below `l` has a root of order at least `l` at `lo`, where its first piece is nonzero. `le_rootMultiplicity_hi`: zero above `r` gives order at least `n − 1 − r` at `hi`. |
| (c) The count on a block | proved | `block_count`: a draw with `βᵢ = 0` outside `l..r`, whose pieces on the spans from `l` to `r + m − 1` are nonzero, has at most `r − l` zeros in `(t_l, t_{r+m})`. |
| (d), (e) Theorem 4.61 | proved | `h461_clamped`, the premise `h461` for the clamped basis. Sites strictly increasing, each meeting `InSupport` as it stands, give a nonsingular collocation matrix of the B-splines. The left end of support `j` is closed when `t_j = t_{j+m−1}`. |
| S124c | proved | `fullRank_iff_greedy_clamped`: for the B-splines on strictly increasing sites, full column rank holds exactly when the greedy check succeeds, with no premise. `fullRank_iff_greedy_clampedBasis`: the same for the clamped basis on sites other than `hi`. |
| The witness | proved | `schoenberg_whitney_nonsingular`: the clamped cubic basis with interior knot `½` and sites `0 < ¼ < ½ < ¾ < 7/8`, one in each support. The first site sits at the closed end `0`. The determinant is nonzero. It stands beside stage 13's `schoenberg_whitney_witness`, where a site outside its support gives a zero determinant. |
| S124b | waits | On S125d, at stage 17. |

Supporting lemmas:
- spans: `span_nonempty`, `spanIdx_eq`, `knots_strict`, `exists_span_left`;
- draw pieces: `drawPiece_eq_zero_out`, `clampedDraw_leftPiece`, `PiecewisePoly.leftPiece_eq_of_gap`, `PiecewisePoly.sum_weight_le_isolatedPart`;
- the closed left end: `bspline_ne_zero_left`, `bspline_at_lo`, `bspline_zero_at_lo`, `closed_eq_zero`.

**The clamped basis at `hi`.** `fullRank_iff_greedy` asks that each basis function be nonzero only inside its support as `InSupport` has it. The clamped basis's last function is `1` at `hi`, where `InSupport` is open. So the theorem is stated for the B-splines, which equal the clamped basis below `hi`. This loses nothing for `h461`: sites that are strictly increasing and meet `InSupport` all lie below `hi`. The one case not covered is the greedy check for a clamped design with a site at `hi`. It would need the last support closed on the right, and stage 13's review kept `InSupport` as it is.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 28, as above.
- Clean-archive verify on `e9b32233`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** S124b, at stage 17 with S125d.

#### Methods

**The curve.** `clampedCurve i` is the `PiecewisePoly` with breaks at the interior knots and piece `P_{m,i,k}` on span `k`. The draw is their `combo`:
- its piece is the weighted sum of their pieces, span by span;
- its breaks are the union of theirs;
- it lies in the space because each curve agrees to order `m − 2` at simple knots (`agreeOrder_combo`).

Simple interior knots make every span from `m − 1` to `n − 1` nonempty (`span_nonempty`), so `spanIdx` reads the span off any point in it (`spanIdx_eq`). On `[lo, hi]` the draw evaluates to the combination of the clamped basis. Its left piece at a point `z` in `(t_k, t_{k+1}]` is `drawPiece β k` (`clampedDraw_leftPiece`).

**The ends**, by induction on the order `j` through the recurrence `P_{j+1,i} = ω_{i,j}·P_{j,i} + (1 − ω_{i+1,j})·P_{j,i+1}` (`bsplinePoly_succ_succ`), not through the derivative as Part 4 suggested.
- *On the first span*, `t_i = lo` for `i ≤ m − 1`, so the weight `ω_{i,j}` carries a factor `X − lo`. Each step adds one to the exponent of the first term. The second term inherits `(X − lo)^{i+1+j−m}` from the induction.
- *The base*, order 1: the piece is `1` at `i = m − 1`, where the exponent is `0`, and zero elsewhere. Inactive indices give zero pieces (`bsplinePoly_eq_zero_of_inactive`).
- *On the last span* the mirror holds, with `t_{i+j} = hi` and the factor `X − hi` in `1 − ω_{i+1,j}`.

A draw with `βᵢ = 0` for `i < l` has first piece `Σ_{i ≥ l} βᵢ·P_{m,i,m−1}`, divisible by `(X − lo)^l`. Where that piece is nonzero, its root multiplicity at `lo` is at least `l`.

**The count on a block.** Let `γ` be zero outside `l..r`, with nonzero pieces on the spans from `l` to `r + m − 1`, and let `Z` be zeros in `(t_l, t_{r+m})`. Theorem 4.53 at simple knots (`theorem453_simple_of_rolle`) bounds the draw's `zeroCount m 1` by `n − 1`, the space's dimension being `m` plus `n − m` interior knots, less one. Into that count go:
- *The sites:* each `z ∈ Z` is an isolated zero. Both pieces at `z` are nonzero, since `z` lies inside the block's spans, so it weighs at least `1` in `isolatedPart` (`sum_weight_le_isolatedPart`).
- *The left end, `0 < l < m`:* `lo < t_l`, so `lo` is not in `Z`. The first piece is nonzero with a root of order `l` at `lo`, and `lo` adds `l` to `isolatedPart`.
- *The left end, `l ≥ m`:* the draw's pieces vanish left of `t_l` (`drawPiece_eq_zero_out`). The piece at `lowPoint` is zero, the first nonzero break is `t_l`, and `leftEndMult = m + (l − m) = l`.
- *The right end, `r + m ≥ n`, `r < n − 1`:* the last piece has a root of order `n − 1 − r` at `hi`, again in `isolatedPart`.
- *The right end, `r + m ≤ n − 1`:* the break `t_{r+m}` has a nonzero left piece and a zero piece. Its `intervalMult` takes the open-ended branch `m + Σ_{c > t_{r+m}} 1 = n − 1 − r`.

The total is `#Z + l + (n − 1 − r) ≤ n − 1`, so `#Z ≤ r − l`. The ending splits on the two end cases and closes each by `omega`.

**The case split.** Suppose the determinant is zero. Then there is `c ≠ 0` with `Mc = 0` (`Matrix.exists_mulVec_eq_zero_iff`); read `c` on `ℕ` as `β`.
- *`l`*, the first index with `β_l ≠ 0`. Its site lies strictly right of `t_l`. Otherwise its support is closed at `t_l`, which forces `l = 0` (`closed_eq_zero`). Then the site is `lo`, where only `N₀` is nonzero and equals `1`, so the site's row gives `β₀ = 0`.
- *`r`*, the first `j ≥ l` with `j + m ≤ n − 1` and the draw zero on span `j + m`, or else `j = n − 1`. In the first case `local_independence` on span `r + m` gives `βᵢ = 0` for `r < i ≤ r + m`.
- *The block* `γ`, `β` cut to `i ≤ r`. Its pieces on spans up to `r + m − 1` equal the draw's. They are nonzero on spans from `l` to `l + m − 1` by `local_independence`, since `β_l ≠ 0` is active there. Beyond that they are nonzero by the minimality of `r`.
- *The sites* `l..r` are `r − l + 1` distinct zeros of `γ`'s draw in `(t_l, t_{r+m})`: each row of `Mc = 0` is the draw at its site, and on the block's sites `γ` and `β` give the same sum.

`block_count` allows at most `r − l` zeros, a contradiction.

**`fullRank_iff_greedy` with no premise.** Apply it with:
- `φ j = N_j`, `ℓ j = t_j`, `u j = t_{j+m}`, and `closed j` meaning `t_j = t_{j+m−1}`;
- monotone ends from the knots;
- the closed-end condition from monotonicity;
- support of the nonzero values from `bspline_nonneg_support` and `bspline_ne_zero_left`;
- `h461` from `h461_clamped`.

The clamped-basis form rewrites the design entrywise off `hi`.

### 2026-11-26 — Stage 17: Lemma 4.52 proved for every m ≥ 2, so Theorem 4.53 holds at every multiplicity; S125d, S125e and S112c closed; S124b left

**Landed:** `5c1678ce`, and the commit that adds this entry.

**Per statement.** `Spline/SplitCount.lean` holds 51 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-stage17.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| S125d (a), the mirrored curve | proved | `splitCurveR`: `g` with its piece on `[ξ, ξ + δ)` replaced by `splitPieceR = p_R − c₀·((ξ + δ − x)/δ)^{m−1}`, with a break at `ξ + δ`. `splitCurveR_inSpace`: if `g` lies in the space and has no break in `(ξ, ξ + δ]`, the mirrored curve lies in the space with multiplicity `1` at `ξ + δ`, `m − 1` at `ξ` and `μ` elsewhere (`splitMultR`). `splitCurveR_sum_mult`: `Σμ` is kept. |
| S125d (b), one δ | proved | `WindowFree g ξ δ`: `0 < δ`, and every point of the zero support other than `ξ` lies farther than `δ` from `ξ`. That point set covers the breaks and the roots of every nonzero piece. `exists_delta`: a window-free `δ` that is also below the distance to a given `x₀ ≠ ξ` and below `|c₀|/(|p_L′(ξ)| + |p_R′(ξ)| + 1)` when the jump `c₀` is nonzero. At such `δ` the split piece's slope at `ξ` has the sign of `c₀` (`mul_pos_of_dominant`). |
| S125d (c), the count at ξ | proved | `zeroCount_le_splitCurve`, where `p_L(ξ) ≠ 0`, and `zeroCount_le_splitCurveR`, where `p_L(ξ) = 0`: at a window-free `δ`, `zeroCount m μ` of `g` is at most that of the split curve with `splitMult` or `splitMultR`. This is the source's side rule. Where `s(ξ+) = 0` and `s(ξ−) ≠ 0` the simple knot goes to `ξ − δ`; where `s(ξ−) = 0`, to `ξ + δ`. When neither value is zero it goes to `ξ − δ`; when both are, the jump is zero and either side serves. (c) holds as `zeroCount` is defined. No counterexample arose and the premise stands as posed. |
| S125d (d), localization | proved | `zeroCount_le_of_local`, for two curves that agree, in their pieces and the pieces just left, off a closed window `K`. Suppose `K` holds no point of the first curve's zero support but `ξ`, and that three comparisons hold: the window's points count at least what the first curve counts at `ξ`; every zero interval of the first starts one of the second that counts at least as much; the left end counts at least as much. Then the second counts at least as many zeros. Supporting lemmas: `intervalMult_eq_of_right` and `intervalMult_eq_of_upto`, where intervals agree to the right of their start or up to their end; `leftEndMult_le_of`; `sum_filter_insert_split`, the multiplicity sums across the split. |
| S125e | proved | `split_one_knot`: one knot of full multiplicity split, with nonzero kept, `Σμ` kept and no zeros lost. `lemma452 : Lemma452 m` for every `m ≥ 2`, by induction on the number of knots of full multiplicity. `theorem453`: `theorem453_of_lemma452` with no premise, Theorem 4.53 for every `μ` with values in `[1, m]`. `zeroCount_le_of_inSpace`: the bound for every nonzero member of any space, where `μ` need only lie in `[1, m]` at the breaks, as `InSpace` has it. Supporting: `zeroCount_congr_mult` and `InSpace.congr_mult`, since the count and the membership read `μ` only at the breaks. |
| S112c | proved | `derivCurve_zeroCount_le'`: `derivCurve_zeroCount_le` with its `Theorem453` premise dropped. It was the one result still resting on `Theorem453` at repeated knots, by the barcode brief's stage 9 report. The cubic results already had premise-free forms. |
| The witness | proved | `theorem453_witness`: Theorem 4.53 at `jumpTwo`, whose double knot is outside the simple-knot form's reach: at most `2 + 2 − 1 = 3` zeros. |
| S124b | left | See below. |

**What S124b lacks.** S124b is Theorem 4.61 on the clamped basis at repeated interior knots. Theorem 4.53 at every multiplicity is now in hand (`zeroCount_le_of_inSpace`). Stage 16's construction, however, assumes simple interior knots throughout. Four pieces are needed:
- *The draw in the space with the knot multiplicities.* At a break of multiplicity `μ_b ≤ m − 1` the clamped curves agree to order `m − 1 − μ_b`. `clampedCurve_agreeOrder` gives one order for all breaks, which reaches only the smallest such order. So `AgreeMult` needs a version for each break. `Σμ = n − m` then makes Theorem 4.53's bound `n − 1`, as at simple knots.
- *Empty spans.* `span_nonempty`, `spanIdx_eq` and the piece lemmas hold on the nonempty spans only. The case split's `r` must range over the nonempty spans.
- *The ends with multiplicities.* On the left, `leftEndMult = m + Σ_{c < t_l} μ c` still counts `l`. On the right, the open-ended interval from `t_{r+m}` counts the knots strictly beyond its value. When later knots share that value, this is less than `n − 1 − r`, so the choice of `r` must follow Schumaker's proof at repeated knots.
- *The supports' closed ends.* An interior knot of multiplicity `m − 1` closes no support. Only the first support is closed, as in `closed_eq_zero`, but its proof uses simple knots.

**Changes from the posed form.**
- *(c) needs no sandwich.* Two facts carry the count at `ξ`:
  - where the jump is nonzero, the split piece's slope at `ξ` has the jump's sign, which gives a simple root where the piece vanishes at `ξ`;
  - at a jump through zero, the endpoint values on the window give a root by the intermediate value theorem.

  S125c's sandwich is not used.
- *(b)'s window* is the distance from `ξ` to the rest of the zero support, which holds every break and every root of every nonzero piece. It is not only the roots of `p_L` and `p_R`.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 51, as above.
- Clean-archive verify on `5c1678ce`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** S124b, as above.

#### Methods

**The count at ξ, split to the left** (`p_L(ξ) ≠ 0`). Write `q` for the split piece, `c₀ = p_R(ξ) − p_L(ξ)`, and `r_L`, `r_R` for the root multiplicities at `ξ`. Since `p_L(ξ) ≠ 0`, `r_L = 0` and `cof(p_L, ξ) = p_L(ξ)`. `g`'s term at `ξ` is `isolatedMult(p_L, p_R)` when both pieces are nonzero.
- *`p_R(ξ) = 0`, `p_R ≠ 0`.* `c₀ = −p_L(ξ) ≠ 0`, `q(ξ) = 0`, and `q′(ξ) = p_L′(ξ) + c₀(m − 1)/δ`, which `δ` makes of the sign of `c₀`. So `q` has a simple root at `ξ` with cofactor `q′(ξ)` (`simple_root`). The split curve's term at `ξ` is `ruleMult(max(1, r_R), −q′(ξ)·cof(p_R))`, and `g`'s is `ruleMult(max(0, r_R), p_L(ξ)·cof(p_R))`. Here `r_R ≥ 1`, and `−q′(ξ)·p_L(ξ) = c₀·q′(ξ) > 0`, so the sign tests agree and the terms are equal.
- *`p_R(ξ) ≠ 0`.* `g`'s term is `ruleMult(0, p_L(ξ)·p_R(ξ))`: `1` at a jump through zero, `0` otherwise. At a jump through zero, `p_L` has no root on `[ξ − δ, ξ]` by window-freeness, so `p_L(ξ − δ)` has the sign of `p_L(ξ)`. Then `q(ξ − δ) = p_L(ξ − δ)` and `q(ξ) = p_R(ξ)` have opposite signs, and `q` has a root strictly inside the window. That root is no break, so it is an isolated zero of weight at least `1`.

**The count at ξ, split to the right** (`p_L(ξ) = 0`). Here `c₀ = p_R(ξ)`, the mirrored piece `q` has `q(ξ) = p_L(ξ) = 0`, and `q′(ξ) = p_R′(ξ) + c₀(m − 1)/δ`.
- *`p_R(ξ) ≠ 0`.* `q` has a simple root with cofactor of the sign of `p_R(ξ) = cof(p_R, ξ)`. Both terms are `ruleMult(r_L, (−1)^{r_L}·cof(p_L)·(·))` with the same sign, since `r_L ≥ 1` absorbs the `max`.
- *`p_R(ξ) = 0`.* The jump is zero, `q = p_R`, and nothing changes at `ξ`.

**Why the side rule matters**, worked by hand, not stated in Lean. Take order 2 with `p_L = a(x − ξ)`, `p_R(ξ) = c₀` and `a·c₀ < 0`. Then `s` touches zero at `ξ` without changing sign, and Definition 4.45 counts `2`. Splitting to the left gives `q = a(x − ξ) + c₀(x − ξ + δ)/δ`. Its values are `−aδ` at `ξ − δ` and `c₀` at `ξ`, of the same sign, so the window holds no zero and two are lost. The split to the right keeps the root at `ξ`.

**Localization.** Off the window the two curves have the same pieces and the same pieces just left (`leftPiece_eq_of_agree`). So:
- *The isolated part:* the terms at the points of `g`'s zero support other than `ξ` agree. These and the window's points are disjoint, and any finite set's terms sum to at most the isolated part (`sum_le_isolatedPart`).
- *A zero interval starting at a break `p` of `g`:*
  - *The left split.* Since `p_L ≠ 0`, an interval from `p < ξ` ends at a nonzero break before the window, by `leftPiece_eq_zero_of_run`, and agrees up to its end. Intervals from `p > ξ` agree to the right. At `p = ξ`, the piece just left becomes `q`, whose side sign `−q′(ξ)` matches `p_L(ξ)`.
  - *The right split.* An interval from `p < ξ` either ends before `ξ`, or ends at `ξ` where the cofactors of `q` and `p_R` agree in sign, or runs through the window. It runs through only when `p_R = 0`, so `q = 0`; then the window's knots `ξ` at `m − 1` and `ξ + δ` at `1` replace `ξ` at `m`, and the sum is kept (`sum_filter_insert_split`). At `p = ξ` with `p_R = 0`, the new knot `ξ + δ` joins the interval, adding `1` to its sum, and `ruleMult` grows (`ruleMult_le_of_lt`).
- *The left end:* split by whether its first nonzero break lies before `ξ`, at `ξ`, or after it, by the same three cases.

**Lemma 4.52.** By induction on the number of breaks with `μ = m`:
- Each step picks one, takes `δ` from `exists_delta` with `x₀` a point where `g` is nonzero, and splits by the side rule. The new knot has multiplicity `1 < m` and `ξ` has `m − 1`, so the count drops by one.
- *The split curve stays nonzero:* it equals `g` off the window, and `x₀` lies outside unless `x₀ = ξ`. In the right split that case uses `ξ + δ`, where the curve is `p_R(ξ + δ) ≠ 0`.
- *At the end*, the multiplicities off the breaks are set to `1`; the count, the membership and `Σμ` do not change (`zeroCount_congr_mult`, `InSpace.congr_mult`).

### 2026-11-26 — The stage 16 closer: the clamped design with a site at `hi`

**Landed:** `8caad7e5`, and the commit that adds this entry.

**Per statement.** `Spline/ClampedDesign.lean` holds 9 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-closer16.lean`). No `sorry`, no axiom. No existing statement changes. The setting is that of stage 16: clamped knots of order `m ≥ 2` with simple interior knots.

| | Status | What it states |
|---|---|---|
| The predicate | stated | `InSupportLR closedL closedR ℓ u j x`: `x` is in support `j`, its left end closed where `closedL j` holds and its right end closed where `closedR j` holds. `InSupport` is the case with every right end open. For the clamped basis the right end is closed for the last function only, `(j : ℕ) = n − 1`, where `u (n − 1) = t_{n−1+m} = hi`. |
| The greedy check, generic | proved | `fullRank_iff_greedy_LR`: `fullRank_iff_greedy` for `InSupportLR`. It needs the right ends' closedness to carry forward, `μ ≤ i → u μ = u i → closedR μ → closedR i`, in mirror to the left. Re-proved on S7's lemmas through `inSupportLR_of_det_ne_zero`, `exists_selection_of_fullRank_LR` and `fullRank_of_selection_LR`; the lemmas in `DesignRank.lean` are untouched. |
| (a) | proved | `h461_clampedBasis`: strictly increasing sites, each in its support with the last allowed at `hi`, give a nonsingular collocation matrix `clamped t m n j (s i)`. `clamped_at_hi`: at `hi` the clamped basis is the last unit vector. |
| (b) | proved | `fullRank_iff_greedy_clampedLR`: the clamped design on strictly increasing sites has full column rank exactly when the greedy check with `InSupportLR` succeeds, with no premise. The sites need no bound. Off `[lo, hi]` every clamped function is zero, so `hφ` holds everywhere. |
| The witness | proved | `schoenberg_whitney_nonsingular_hi`: the clamped cubic basis with interior knot `½` and sites `0 < ¼ < ½ < ¾ < 1`, the last at `hi = 1`: the determinant is nonzero. Stage 16's witness had its last site at `7/8`. |

Supporting: `null_combination_false`, `h461_clamped`'s case split on the first `n'` sites, for a combination zero from `n'` on.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 9, as above.
- Clean-archive verify on `8caad7e5`: build, axioms and meta-CI exit 0, no `sorryAx`.

#### Methods

**The generic check.** The proof of S7b runs as before on the left end. On the right, suppose site `i` lies beyond its support: `u_i ≤ t_i`, and `t_i ≠ u_i` where `closedR i` holds. Then every row from `i` on vanishes on every column up to `i`. A nonzero entry at row `ν ≥ i` and column `μ ≤ i` would give `t_ν < u_μ`, which is false since `u_μ ≤ u_i ≤ t_i ≤ t_ν`. Or it would give `t_ν = u_μ` with `closedR μ`, which forces `u_μ = u_i = t_i`, so `closedR i` by the forward rule, against `t_i ≠ u_i`. So the determinant is zero (`det_eq_zero_of_right`). The rest of S7 carries over unchanged.

**`clamped_at_hi`.** At `hi` the clamped function `j` is the last span's piece `P_{m,j,n−1}(hi)`:
- for `j < n − 1`, `(X − hi)^{n−1−j}` divides that piece (stage 16's `dvd_bsplinePoly_hi`), so it is `0`;
- for `j = n − 1`, the last span's pieces sum to `1` (`sum_bsplinePoly_last`), so it is `1`.

**(a).**
- *No site at `hi`.* All sites lie below `hi`, where the clamped basis is the B-splines, and `InSupportLR` reduces to `InSupport`. So `h461_clamped` applies.
- *A site at `hi`.* That site's row is the last unit vector, so a null combination has `c_{n−1} = 0`. The other `n − 1` sites lie below `hi`, where their rows are B-spline rows. `null_combination_false` with `n' = n − 1` runs `h461_clamped`'s case split with `r` capped at `n − 2`. When the draw vanishes on no span from `l` on, the block is `l..n−2`. Its sites are `n − 1 − l` zeros in `(t_l, t_{n−2+m}) = (t_l, hi)`, while `block_count` allows `n − 2 − l`. The right end takes the root at `hi` of order `1` that `c_{n−1} = 0` leaves. This is the supervisor's route.

**(b).** `fullRank_iff_greedy_LR` with `φ = clamped`, closed left ends where `t_j = t_{j+m−1}`, and the right end closed for the last function only:
- *Closed right ends carry forward:* a closed right end at `μ ≤ i` means `μ = n − 1`, so `i = n − 1`.
- *Support:* a nonzero value at `hi` is the last function's, by `clamped_at_hi`. It lies in support since `t_{n−1} < t_n = hi = t_{n−1+m}`. Elsewhere the clamped function is the B-spline, as at stage 16.
- *`h461`:* is (a).

### 2026-11-26 — S124b: Theorem 4.61 at repeated interior knots of multiplicity at most m − 1

Started on the user's word ("go") after the stage 17 review, which had sent S124b to the user.

**Landed:** `51ac74c1`, and the commit that adds this entry.

**Per statement.** `Spline/RepeatedKnots.lean` holds 27 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-s124b.lean`). No `sorry`, no axiom. The setting is clamped knots of order `m ≥ 2` with no `m` equal interior knots: `hmult`, `t_j < t_{j+m−1}` whenever `m ≤ j` and `j + m ≤ n`. Under it every member is continuous. Stage 16's simple interior knots are a special case.

| | Status | What it states |
|---|---|---|
| (a) The curve | proved | `knotMult b`, the number of interior indices `j ∈ [m, n)` with `t_j = b`. `clampedCurve_agreeMult`: each member's curve meets `AgreeMult` with these multiplicities; at a knot of multiplicity `μ`, the derivatives of the orders `j` with `j + μ < m` agree. `clampedDraw_inSpace_mult`: the draw lies in the space with them. `sum_knotMult`: they sum to `n − m`, so Theorem 4.53's bound is `n − 1`, as at simple knots. `knotMult_le`: each is at most `m − 1`. |
| (b) The ends | proved | `dvd_bsplinePoly_lo'`, `dvd_bsplinePoly_hi'`, `le_rootMultiplicity_lo'`, `le_rootMultiplicity_hi'`, `bspline_at_lo'`, `bspline_zero_at_lo'` and `clamped_at_hi'`: stage 16's lemmas at the ends with no condition on the interior knots. The first and last spans are nonempty by `ClampedKnots.inner` (`span_first`, `span_last`). `closed_eq_zero'`: under `hmult`, only the first support is closed at its left end. |
| (c) The count on a block | proved | `block_count_mult`. Let `β` vanish off `[l, r]`, with the draw's pieces nonzero on the nonempty spans from `l` to `r + m − 1`, and the span `r + m` nonempty when it is interior. Let `l₀` be the first index of `t_l`'s run. The zeros strictly between `t_l` and `t_{r+m}` number at most `r − l` where `l < m`, and at most `r − l₀` where `l ≥ m`. |
| (d) The case split | proved | `null_combination_false_mult`, on the first `n'` sites, `n − 1 ≤ n' ≤ n`. |
| (e) Theorem 4.61 and the premise | proved | `h461_clamped_mult`: `h461` under `hmult`. `fullRank_iff_greedy_clamped_mult`: the greedy check for the B-splines with no premise. With a site at `hi`: `h461_clampedBasis_mult` and `fullRank_iff_greedy_clampedLR_mult`, the stage 16 closer's forms under `hmult`. |
| The witness | proved | `schoenberg_whitney_nonsingular_double`: the clamped cubic basis on `[0, 1]` with the interior knot `½` doubled, and the sites `0 < ⅛ < ¼ < ⅜ < ⅝ < ¾`, one in each support. The determinant is nonzero. `cubicKnotsDouble_not_simple`: stage 16's `hsimple` fails on these knots. |
| Full multiplicity `m` inside | left | See below. |

**What is left: an interior knot of multiplicity `m`.** There a member is discontinuous and its support closes on the left at an interior knot. A site may then sit at that closed end, which is a break. The block's left-end interval counts `l₀` and ends at `t_l`, but Definition 4.46 does not add the root of the piece to the right of the interval's end. So the site at `t_l` goes uncounted and the count falls one short of `n`. A route would split the case at such a site, or count that root. Neither is built. This is reasoned by hand; no curve in Lean shows the shortfall.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 27, as above.
- Clean-archive verify on `51ac74c1`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** interior knots of full multiplicity `m`, as above, if wanted.

#### Methods

**The members' smoothness knot by knot.** `clampedCurve_agreeOrder`'s proof already works one break at a time. At a break `b`, let `k` be the span left of `b` and `K = spanIdx b` the last index with `t_K = b`. The knots `t_{k+1}, …, t_K` all equal `b`, and `iterate_derivative_bsplinePoly_jump_eq` matches the two sides' derivatives up to order `r` when `K − k + 1 + r ≤ m`. The interior indices with value `b` are exactly `k + 1, …, K`, so `knotMult b = K − k`. `AgreeMult`'s condition `j + knotMult b < m` is then the jump lemma's. A combination inherits it (`agreeMult_combo`).

**The multiplicities.**
- *Their sum:* the interior knots are the image of `[m, n)` under `t`, and their fibres partition `[m, n)` (`card_eq_sum_card_image`).
- *Their bound:* a run of `m` equal interior knots would give `t_a = t_{a+m−1}` with `a + m ≤ n`, against `hmult`.
- *Sums over the breaks below or above a value* count the interior indices there (`sum_knotMult_filter`).

**The count on a block.** Theorem 4.53 at the multiplicities (stage 17's `zeroCount_le_of_inSpace`) bounds the draw's count by `n − 1`. First, `t_l < t_{r+m}`:
- for `l ≥ m`, equality would make `t_l = t_{l+m−1}` with `l + m ≤ n` when `r + m < n`, against `hmult`;
- when `r + m ≥ n`, it would set an interior knot equal to `hi`.

The count then takes:
- *The sites and the roots at the ends,* as at stage 16. The spans that `spanIdx_spec` and `exists_span_left` find are nonempty, so the pieces there are covered by the block's hypothesis.
- *The left end, `l ≥ m`.* The first nonzero break is `t_l`. Its piece is `Q_K` for `K = spanIdx t_l ≥ l`, and `K ≤ r + m − 1` since `t_K = t_l < t_{r+m}`. Every break below `t_l` has its span below `l`. So `leftEndMult = m + Σ_{c < t_l} μ c = m + #{j ∈ [m, n) : t_j < t_l} = l₀`. At simple knots `l₀ = l`; at a repeated `t_l` it is the start of the run, so the left end alone undercounts.
- *The right end, `r + m ≤ n − 1`.* The span `r + m` is nonempty, so `t_{r+m}` is the last of its run. The open-ended interval from it counts `m + #{j ∈ [m, n) : t_j > t_{r+m}} = m + (n − 1 − (r + m)) = n − 1 − r`.

**The case split.**
- `r` is the first `j ≥ l` at which the draw vanishes on a nonempty span `j + m`, or else `n' − 1`. Local linear independence on that span zeroes `β_{r+1}, …, β_{r+m}`. The block's pieces are nonzero on the nonempty spans up to `r + m − 1`, by local independence near `l` and by the minimality of `r` beyond.
- Where `l ≥ m`, take the sites from `l₀`. Each lies strictly right of `t_{l₀} = t_l`, since `closed_eq_zero'` closes no interior support. Rows vanish at every site, so these are `r − l₀ + 1` zeros against `block_count_mult`'s `r − l₀`.
- Where `l < m` the sites run from `l` as at stage 16, with the root of order `l` at `lo` making up the count.

The forms with a site at `hi` take `n' = n − 1` after `clamped_at_hi'` zeroes the last coefficient, as in the stage 16 closer.
