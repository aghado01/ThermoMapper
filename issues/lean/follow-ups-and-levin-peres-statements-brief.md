# The recorded follow-ups, then the rest of Levin and Peres: statements S107 to S119

Posed 2026-11-26 at the user's direction ("follow ups then levin in peres"). It follows the [Dirichlet form and Poincaré brief](dirichlet-form-and-poincare-statements-brief.md), closed the same day. Part 1 takes up what the earlier reports left as follow-ups. Part 2 poses what that brief listed under "Assumed, and not posed" from Levin and Peres. S114 and S120 stand apart, for the reasons given at each.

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

## Apart: S114 and S120

**S114. Convergence on a measurable space** (knots in ℝ; Meyn and Tweedie, Theorem 16.2.4). Worked last, because it alone needs measures and kernels. κ a Markov kernel on a measurable space E, κⁿ its n-fold composition, ν a probability measure.
- **(a) Oscillation.** If δ·ν ≤ κ(x, ·) for every x, 0 ≤ δ ≤ 1, then for measurable f with a ≤ f ≤ b: ∫ f dκ(x, ·) − ∫ f dκ(y, ·) ≤ (1 − δ)·(b − a).
- **(b) Convergence.** If δ·ν ≤ κʳ(x, ·) for every x, r ≥ 1, then |κⁿ(x, B) − κⁿ(y, B)| ≤ (1 − δ)^⌊n/r⌋ for every measurable B, and |κⁿ(x, B) − π(B)| ≤ (1 − δ)^⌊n/r⌋ for a probability π invariant under κ.
- **(c) An atom.** A point o with {o} measurable, a measurable level k : E → ℕ that is zero exactly at o and at most K, and ε > 0 with κ(x, {k = k(x) − 1}) ≥ ε where k(x) ≥ 1 and κ(o, {o}) ≥ ε. Then κᴷ(x, {o}) ≥ εᴷ for every x, and (b) holds with the point mass at o, δ = εᴷ and r = K.
- **(d) The finite case.** A stochastic matrix as a kernel on a finite type recovers S99a at A all states, if cheap.
- **(e) The gate bounds the count.** Where the clamped basis sums to one at every site, a configuration passing `Gate … c` with c > 0 has at most (Σ_i wᵢ)/c basis functions. So K exists without a cap in the prior.
- **What stays a premise for the engine,** named and not proved: its kernel as a measurable object on the union of the knot spaces; invariance of the posterior, which is Green's detailed balance there; and ε, a lower bound on the probability of an accepted death over the admissible configurations, a compactness argument on the ratio of marginal likelihoods.
- If the kernel calculus outgrows the stage, land (a) and (c)'s counting, and say what (b) lacks.

**S120. The scan's rate in L²** (proposed by the supervising session; **not commissioned** until the user says so). Rungs `RevChain (k i) (μ i)`, each with a rate ρᵢ: ‖kᵢu‖ ≤ ρᵢ·‖u‖ for μᵢ(u) = 0, which S118a supplies. Π the product target, K = `prodScanKernel` with any list of exchanges, ρ the largest ρᵢ.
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
- **S120 is not started** without the supervising session's word.
- **Where a part is marked "if it closes"** or a stage's fallback is given, land the rest, state what the part lacks, and go on.
- **A witness for every statement,** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability.
- **Placement.** Sampler statements in new modules under `Enthymemata/ReversibleJump/`, spline statements beside the modules they extend, named by what they state.
- **Left alone:** `src/`, `tests/`, `docs/`, the Lemma modules, `Stability.lean`, and the statements of existing modules. S112c and S113 add restated forms beside the old ones.

## Done

- The ledger is in the report.
- S107 to S119 proved without `sorry`, each with its witness, or a part returned with a counterexample and the corrected form proved. Any part left open is named with what it lacks.
- A report appended here, one entry per stage, each ending in a **Methods** section, with an **In progress** entry kept current while work is open. The theory brief's cited list is updated where a statement closes an item.

## Working rules

Those of the [free-knot spline statements brief](free-knot-spline-statements-brief.md#working-rules).

## Report

### In progress

Posed 2026-11-26. Nothing started.
