# The run's kernel, convergence, the landscape and the acceptance: statements S98 to S101

Posed 2026-11-25, after the sources in `D:\aghado01\bibliotecha` were read against the BARS rows ([the literature notes](free-knot-spline-literature.md), "The bibliotecha compendia"). It follows the [barcode stability and spline bridge brief](barcode-stability-and-spline-bridge-statements-brief.md), whose S95 to S97 it builds on, and is taken up after that brief's stage 11.

## Why

- **The kernel the engine runs is not the kernel that is proved.** S62 proves one chain's reversible-jump kernel reversible for its target, and E8 covers a mixture with constant weights. `BarsEnsemble` runs a ladder of tempered chains with state exchanges between adjacent rungs, by default on the deterministic even-odd schedule. That scan is a composition of kernels. It is not a mixture and not reversible, and no statement covers it.
- **Convergence is cited, not proved.** The theory brief lists "ergodicity and mixing" and "the swap acceptance of tempering" as cited with no Lean target. With S62 and S97 the finite form is within reach.
- **D5 is open.** `landscape_stable` in `Stability.lean` is a `sorry` over opaque types. S75's bar multiset gives the landscape something concrete to be defined on.
- **A claim in the code has no proof on record.** `DmgkSchedule`'s docstring compares the birth and death flow under the prior-aware schedule with the constant schedule's.

## Sources

All held as markdown; paths are under `D:\aghado01\bibliotecha`. Source errata are marked inline and listed in each folder's `errata.md`: use the corrected readings.

| Source | Where | For |
|---|---|---|
| Aldous and Fill, *Reversible Markov Chains and Random Walks on Graphs* | `codices/Aldous2002`: § 11.3.3 (`aldous_ch11_…`, lines 276 to 306), § 11.2.1 and § 11.4.1, § 2.1 | S98a, S99, S101a |
| Levin and Peres, *Markov Chains and Mixing Times* | `codices/Levin2019`, chapter 4, § 4.3 (Theorem 4.9) | S99a |
| Roberts and Rosenthal (2004) | `compendia/mh-mc-mcmc/Roberts2004`, § 2.2 | S98c |
| Tierney (1998) | `compendia/mh-mc-mcmc/Tierney_1998_metropolis_hastings`, § 2 case 2, § 3, § 4 | S98a, S101 |
| Chazal and Michel (2021) | `compendia/persistence/chazal_michel_2021`, § 5.4 and Proposition 1 of § 5.7 | S100 |

## The setting

- **In Lean.** `ReversibleJump/MovePairs.lean`: `acceptProb`, `moveFlow`, `moveFlow_eq_min`, `offKernel`, `moveKernel`, with detailed balance, row sums and stationarity. `ReversibleJump/Irreducible.lean` (S96, S97): `kernelMatrix`, `ReachHyp`, `ReachHyp.irreducible`, `ReachHyp.aperiodic`. `ReversibleJump/CountSchedule.lean` (S61): `birthProb`, `deathProb`, `birth_mul_eq_death_mul`. `BarMultiset.lean`, `BarStability.lean`, `PeakBarcodeStability.lean`: `barMultiset`, `BarClose`, `peakBarcode`, `peakBarcode_stable`, `confidence_peakMatching`. `BARS/PooledFields.lean`: `Ensemble`.
- **In the engine** (`src/maths/samplers/rjmcmc/ParallelTempering.cs`, `TemperingLadder.cs`). A ladder of chains at inverse temperatures 1 = b₀ > b₁ > …, each with its own tempered target. In a scan every rung takes a step that leaves its own target invariant: a reversible-jump move, optional blocks, or at a reference rung an independent draw. Then the pairs the schedule names attempt a Metropolis exchange of states. The schedules are deterministic even-odd (the even pairs on even scans, the odd pairs on odd ones), stochastic even-odd (a fair coin each scan), and sequential.

## The statements

Finite state types throughout. A kernel K is *stationary* for nonnegative weights Π when Σₓ Π(x)·K(x, y) = Π(y) for every y, and *reversible* when Π(x)·K(x, y) = Π(y)·K(y, x).

**S98. A scan with exchanges is stationary for the product target.** L rungs with targets πᵢ ≥ 0 on a state type S, and Π(x) = ∏ᵢ πᵢ(xᵢ) on the configurations x of all rungs.
- **(a) The exchange.** The kernel that swaps the states of rungs i and j with probability min(1, Π(x′)/Π(x)), x′ the swapped configuration, and otherwise stays, is reversible for Π. It is S62's kernel with one move that is its own reverse and proposes x′ with probability one. Where Π(x) > 0 the ratio is πᵢ(xⱼ)·πⱼ(xᵢ)/(πᵢ(xᵢ)·πⱼ(xⱼ)), Aldous and Fill's acceptance.
- **(b) A rung's step.** A kernel on S that is stationary for πᵢ, acting on coordinate i alone, is stationary for Π; reversible if it was.
- **(c) Composition and mixture.** A composition of kernels stationary for Π is stationary for Π, and so is a mixture with constant weights. *Witness:* two reversible kernels whose composition is not reversible.
- **(d) The scan.** Every rung steps, then any list of exchanges: stationary for Π. So is the deterministic even-odd pair of scans, the stochastic even-odd mixture and the sequential scan. If cheap, show that all rungs stepping at once, the product kernel, is the composition of the rungs' steps in any order.
- *Why it matters.* It is the statement about the kernel that runs. It also closes "the swap acceptance of tempering".

**S99. Convergence on a finite candidate set.**
- **(a) The convergence theorem** (Levin and Peres, Theorem 4.9, by its proof). Let P be a stochastic matrix with a stationary probability vector μ, let A be a set of states that P does not leave, and suppose P^r(x, y) ≥ δ·μ(y) for every x in A and every y, with r ≥ 1 and 0 < δ ≤ 1. Then Σ_y |Pⁿ(x, y) − μ(y)| ≤ 2·(1 − δ)^⌊n/r⌋ for every x in A and every n. No reversibility is assumed.
- **(b) One chain.** Under S97's `ReachHyp` with a positive stay at ∅, on a finite candidate set C: there is δ > 0 with which (a) holds for the kernel, the normalized target, the admitted family and r = 2·|C| + 1. So the chain converges to its restricted target from every admitted start.
- **(c) The scan.** For two rungs, each under `ReachHyp` with a positive stay at ∅, with families that may differ: some power of S98d's scan is positive on the product of the two families, so by (a) the scan converges to the normalized product target. *The route:* each scan removes a knot from every nonempty rung with positive probability whatever the exchanges do, so every configuration reaches the knot-free one; the reversed scan does the same; and Π(x)·K(x, y) = Π(y)·K*(y, x) for the reversed word K* of reversible factors carries the second fact to "the knot-free configuration reaches everything". For L rungs and for the even-odd pair of scans if it closes.
- *Why it matters.* With (b) "ergodicity and mixing" is a theorem for the finite model. (c) is that theorem for the kernel that runs.

**S100. The persistence landscape and its stability** (D5).
- **(a) The definition.** The tent of a bar born at b and dying at d ≤ b is Λ(t) = max(0, min(b − t, t − d)). For a bar that never dies take a floor c for d. The k-th landscape of a bar multiset at t is the k-th largest tent value, and 0 when there are fewer than k bars. The source drops the bars that never die; give that form too.
- **(b) Order.** 0 ≤ λ_{k+1}(t) ≤ λ_k(t), and λ_k(t) is at most half the longest bar.
- **(c) Stability on multisets.** If two bar multisets split as in `peakBarcode_stable`, the matched parts related by `BarClose ε` and every unmatched bar of length at most 2ε, and the floors differ by at most ε, then |λ_k(t) − λ′_k(t)| ≤ ε for every k and t. *The route:* a tent moves by at most ε when its birth and death do, an unmatched bar's tent is at most ε everywhere, and the k-th largest of a list is stable under both.
- **(d) On curves.** Two admissible curves within ε on the window have landscapes within ε, with the curve's minimum on the window as the floor, and in the form without the bars that never die.
- **(e) Confidence and averaging.** On the band event of S80 the draw's landscape is within ε of the reference's, so that holds with probability at least 1 − α. On a finite weighted ensemble (S92's `Ensemble`) whose draws all lie in the band, the weighted mean landscape is within ε of the reference's.
- **Witnesses.** A multiset whose second landscape is not zero, with its values; and tightness of (c): one bar of length 2ε against the empty multiset differs by exactly ε.
- *Why it matters.* Bar multisets cannot be averaged across draws; landscapes can, with a bound. `Stability.lean` stays as it is: this is the concrete form of its `landscape_stable`, and whether that `sorry` is retired is the user's decision.

**S101. The acceptance and the flows.**
- **(a) The usual acceptance is the largest** (Aldous and Fill, Lemma 11.1, first half; Tierney § 3). On S62's model, any acceptance a with values in [0, 1] that balances every move pair, π(s)·w_j(s)·q_j(s, t)·a_j(s, t) = π(t)·w_{j′}(t)·q_{j′}(t, s)·a_{j′}(t, s), has flow at most `moveFlow`. So `offKernel`'s flow dominates every such kernel's off the diagonal.
- **(b) One kernel on the mixed proposal against a mixture of kernels** (Tierney § 4). For nonnegative weights and masses, Σ βᵢ·min(aᵢ, bᵢ) ≤ min(Σ βᵢaᵢ, Σ βᵢbᵢ). So the flow of the kernel built on Σ βᵢQᵢ is at least that of Σ βᵢPᵢ. *Witness:* a strict case.
- **(c) The schedule's flows** (`DmgkSchedule`'s docstring). With S61's `birthProb` and `deathProb` at constant c ≥ 0, count-prior values p(k), p(k + 1) > 0 written p_k and p_{k+1}, and forward and reverse factors A_f, A_r ≥ 0 for the likelihood and proposal density: the birth and death flow is c·min(p_k, p_{k+1})·min(A_f, A_r). Under the constant schedule b = d = c it is c·min(p_k·A_f, p_{k+1}·A_r). The first is at most the second, with equality when A_f = A_r. *Witness:* a strict case.
- *Why it matters.* (c) is a claim the code makes. (a) and (b) say the engine's acceptance and its use of the whole birth density in the ratio are the dominant choices; the variance half of Peskun's theorem is not posed.

**S102. Draw averages converge in mean square at rate 1/n** (posed 2026-11-26; Meyn and Tweedie, Theorems 17.0.1 and 17.1.7, are the general form, held in `codices/MeynTweedie2005`, chapter 17; Aldous and Fill, Theorem 2.1). The readout estimates a posterior probability by the share of draws in an event. S59 and S80 take the posterior as given; this is the statement that the share converges to it.
- **The setting.** P a stochastic matrix on a finite type, μ a stationary probability vector, A a set P does not leave, and the conclusion of S99a as the hypothesis: Σ_y |Pᵏ(x, y) − μ(y)| ≤ 2·ρ^⌊k/r⌋ for every x in A and every k, with r ≥ 1 and 0 ≤ ρ < 1. A function g with |g| ≤ G, and ḡ = g − μ(g).
- **(a) One time.** |Σ_y Pᵏ(x, y)·g(y) − μ(g)| ≤ 2·G·ρ^⌊k/r⌋ for x in A.
- **(b) Two times.** For s ≤ t the two-time moment from x, M(s, t) = Σ_y Pˢ(x, y)·ḡ(y)·Σ_z Pᵗ⁻ˢ(y, z)·ḡ(z), has |M(s, t)| ≤ 4·G²·ρ^⌊(t−s)/r⌋.
- **(c) The average.** The mean-square error of the average of the first n states from x in A, (1/n²)·Σ_{s,t<n} M(min(s, t), max(s, t)), is at most 8·G²·r/((1 − ρ)·n).
- **(d) The path form.** With the law of the first n states from x given by the products of the kernel's entries along a path, the expectation of (the average of g along the path − μ(g))² is (c)'s expression. If it outgrows the stage, say so and leave (c) on the matrix form.
- **(e) The asymptotic variance.** The stationary autocovariances γ_k = Σ_x μ(x)·ḡ(x)·Σ_z Pᵏ(x, z)·ḡ(z) satisfy |γ_k| ≤ 4·G²·ρ^⌊k/r⌋, given μ zero off A. So γ₀ + 2·Σ_{k≥1} γ_k, Meyn and Tweedie's (17.3), converges absolutely and is at most 8·G²·r/(1 − ρ) in size.
- **(f) Instances.** The chain of S99b, with ρ = 1 − δ and r = 2·|C| + 1, and the scan of S99c once it lands. For an indicator, G = 1: the share of n draws in an event is within mean-square 8·r/(δ·n) of the event's probability under the target.
- **Witness.** A two-state chain with its mean-square error computed, against the bound.
- *Checked outside Lean.* A seeded sweep over 500 chains of 2 to 4 states, 400 with r = 1 and 100 that need r = 2: the bounds of S99a, (b) and (c) hold to rounding, the matrix form of (c) equals the sum over paths to 5·10⁻¹⁵, and the mean-square error is at most a third of its bound.
- *Why it matters.* It is the first statement that connects the draws to the posterior they are read for. It is in mean square, from any admitted start, with the start's bias inside the bound. The almost-sure form is not posed.

## Assumed, and not posed

- **A fixed ladder.** During burn-in the ladder adapts and can be resized. The statements are for a fixed ladder.
- **S97's assumptions** carry over to S99: the count prior's support an initial segment, a birth density positive at every location, and the support gate alone.
- **A reference rung** takes an independent draw each scan. S98 covers it as a kernel stationary for its target. S99c is posed for rungs under `ReachHyp`; a rung that redraws reaches its whole support at once, and that case is left as a remark.
- **Not posed:** the variance half of Peskun's theorem, which needs the fundamental matrix; the almost-sure ergodic theorem, which needs a measure on paths; knots in ℝ, where Roberts and Rosenthal's Theorem 4 stays a cited premise; the stepping-stone identity.

## Scope and order

- **Stages,** each ending in its commits, a report entry here, and one terse message to the supervising session naming both.
  1. S98.
  2. S99, which needs S98 for (c) and S97 for (b) and (c).
  3. S100, independent of the others.
  4. S101, independent of the others.
  5. The closers, as the In progress entry lists them: the scan on the product kernel, S99a for any minorizing measure, and S99c.
  6. S102, posed after stage 4. It needs S99a's conclusion only; its instance at the scan needs S99c.
- **If S99c outgrows its stage,** land (a) and (b), state what (c) lacks, and go on. The same for S98d's product-kernel identity.
- **A witness for every statement,** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability.
- **Placement.** S98, S99 and S101 in new modules under `Enthymemata/ReversibleJump/`; S100 beside `PeakBarcodeStability.lean`. Name modules by what they state.
- **Left alone:** `src/`, `tests/`, `docs/`, the Lemma modules, `Stability.lean`, `StabilityOnDomain.lean`, and the statements of `MovePairs.lean` and `Irreducible.lean`.

## Done

- S98 to S101 proved without `sorry`, each with its witness, or a part returned with a counterexample and the corrected form proved. Any part left open is named with what it lacks.
  - **Met 2026-11-26** (stage 1 to 4 and closers reports): all proved. S99c holds for rungs each over its own family, for any list of exchanges and for the deterministic and stochastic even-odd schedules. Nothing is left open.
- S102 proved without `sorry`, with its witness and its instance at S99b's chain; (d) proved or named as open.
  - **Met 2026-11-26** (stage 6 report): proved, with its witness and its instances at S99b's chain and at S99c's scan; (d) named as open, with what it lacks.
- A report appended here, one entry per stage, each ending in a **Methods** section, with an **In progress** entry kept current while work is open. The theory brief's statuses are updated for D5 and for the cited items that close.
  - **Met for stages 1 to 5, 2026-11-26.** The theory brief was updated with stage 4 and with the closers.

## Working rules

Those of the [free-knot spline statements brief](free-knot-spline-statements-brief.md#working-rules).

## Report

### In progress

Updated 2026-11-26, after stage 6. S98 to S102 are proved and reported below, S99c in the closers entry; S102d, the path form, is open, with what it lacks in the stage 6 report. Added with stage 2, at the supervisor's request: S97c's instance at the two-point chain (`twoPoint_stay`, `twoPoint_aperiodic`), and the gate's family closed under subsets (`gateFamily_downClosed`), the seam between S95 and S97.

- **Building:** nothing. The brief's six stages are done.

### 2026-11-25 — Stage 1: S98 proved

**Landed:** `a5c219c9` (S98), and the commit that adds this entry.

**Per statement.** `ReversibleJump/TemperingScan.lean` holds 27 declarations, all printing `propext`, `Classical.choice` and `Quot.sound` (the list is `artifacts/scan-convergence/axioms-stage1.lean`). No `sorry`, no axiom. `MovePairs.lean` is unchanged.

| | Status | What it states |
|---|---|---|
| S98a | proved | `exchangeKernel π i j`: S62's `moveKernel` for the product target `prodTarget π`, `Π(x) = ∏ᵢ πᵢ(xᵢ)`, with one move (`Unit`, its own reverse) of weight 1 that proposes `swapConfig i j x` with probability one. `exchange_reversible`, `exchange_stochastic`, `exchange_stationary`. `exchange_accept`: for `i ≠ j` and `Π(x) > 0`, the acceptance is `min(1, πᵢ(xⱼ)·πⱼ(xᵢ)/(πᵢ(xᵢ)·πⱼ(xⱼ)))`. |
| S98b | proved | `liftRung i k`: the step `k` on rung `i`, the other rungs fixed. `liftRung_stationary`: stationary for `Π` when `k` is for `πᵢ`; `liftRung_reversible` likewise; `liftRung_stochastic`. |
| S98c | proved | `Stationary.comp` (composition), `stationary_compList` (a list in order), `stationary_mix` (a mixture with weights summing to one); `Stochastic.comp`, `stochastic_compList`. Witness `comp_not_reversible`: for the uniform weights on three states, the transpositions `(0 1)` and `(1 2)` give reversible kernels whose composition, a 3-cycle, is not reversible. |
| S98d | proved | `scanKernel π k pairs`: every rung steps in index order, then the exchanges of the list in order. `scan_stationary`: stationary for `Π` when each step is for its target. `evenOdd_stationary` (the even scan then the odd), `stochasticEvenOdd_stationary` (a fair coin between them), `sequential_stationary` (all adjacent pairs in order), over `adjPairs` and `seqPairs`. Instance `scan_instance`: two rungs on a two-point space with targets `(1, 2)` and `(2, 1)`, where the scan is stationary and the exchange from `(0, 1)` is accepted with probability `min(1, 4) = 1`. |

**Changes from the posed form.**
- Kernels are functions `X → X → ℝ` on a finite type, `Stationary`, `Reversible` and `Stochastic` stated for any weights. Rung steps need only stationarity, so a reference rung that redraws is covered.
- *The product-kernel identity* (all rungs stepping at once as the composition of the rungs' steps) is not stated; S98d does not need it.
- An exchange with `i = j` proposes the configuration itself and is allowed; `exchange_accept` is stated for `i ≠ j`.

**Gates:**
- `lean` while drafting; `lake build` by name with the linter set: no warnings. The root `Enthymemata` builds; its two `sorry` warnings are `Stability.lean`'s and `CumulativeField/Local.lean`'s, as before.
- `#print axioms` on all 27 declarations, as above.
- Clean-archive verify on `a5c219c9`: build exit 0, axioms exit 0, meta-CI exit 0, no `sorryAx`.

**Follow-ups:**
- *The product kernel:* `compList` of the lifted steps equals `∏ᵢ kᵢ(xᵢ, yᵢ)`, in any order, if a statement asks for it.

#### Methods

**S98a.** The exchange is S62's kernel for `Π` with one move, its own reverse, so detailed balance is `moveKernel_detailed_balance` and stationarity follows from the row sums. Its proposal from `x` is the swapped configuration `x′`, and from `x′` it is `x` again, the swap being an involution. So the acceptance is `min(1, Π(x′)/Π(x))`. Splitting each product at rungs `i` and `j` leaves the same remaining factor on both sides, nonzero where `Π(x) > 0`, and it cancels.

**S98b.** The configurations `x` with `K(x, y) ≠ 0` agree with `y` off rung `i`, so they are `y` updated at `i`, one for each state `s`. The sum over `x` becomes a sum over `s`. `Π(y updated at i to s) = πᵢ(s)·∏_{l≠i} πₗ(yₗ)`, so the sum is `∏_{l≠i} πₗ(yₗ)·Σₛ πᵢ(s)·k(s, yᵢ) = ∏_{l≠i} πₗ(yₗ)·πᵢ(yᵢ) = Π(y)`. Detailed balance on rung `i`, multiplied by the common factor `∏_{l≠i} πₗ(xₗ)`, gives the lifted one.

**S98c.** `Σₓ Π(x) Σ_y K₁(x, y) K₂(y, z) = Σ_y (Σₓ Π(x) K₁(x, y)) K₂(y, z) = Σ_y Π(y) K₂(y, z) = Π(z)`, and a list composes by induction. For a mixture, `Σₓ Π(x) Σ βₘ Kₘ(x, y) = Σ βₘ Π(y) = Π(y)`. The witness: permutation kernels are symmetric exactly when the permutation is an involution, and the product of two transpositions sharing a point is a 3-cycle.

**S98d.** The scan is a list composition of lifted steps followed by a list composition of exchanges, each stationary for `Π` by (a) and (b), so it is stationary by (c). The even-odd pair is a composition of two scans, and the stochastic schedule a mixture of them with weights `½`.

### 2026-11-26 — Stage 2: S99a and S99b proved; S99c open; S97c's instance and the gate family's closure added

**Landed:** `3f1be216` (S99a, S99b, the two additions), and the commit that adds this entry.

**Per statement.** `ReversibleJump/Convergence.lean` and `Spline/GateFamily.lean` hold 18 declarations, all printing `propext`, `Classical.choice` and `Quot.sound` (the list is `artifacts/scan-convergence/axioms-stage2.lean`). No `sorry`, no axiom. `MovePairs.lean` and `Irreducible.lean` keep their statements.

| | Status | What it states |
|---|---|---|
| S99a | proved | `convergence`: `P` a nonnegative matrix with rows summing to one, `μ` a stationary probability vector, `A` a set `P` does not leave (`P(x, y) ≠ 0 → y ∈ A` for `x ∈ A`), `P^r(x, y) ≥ δ·μ(y)` on `A` with `r ≥ 1`, `δ > 0`. Then `Σ_y |Pⁿ(x, y) − μ(y)| ≤ 2·(1 − δ)^⌊n/r⌋` for `x ∈ A` and every `n`. Supporting: `matPow_row_sum`, `matPow_stationary`, `matPow_closed`. |
| S99b | proved | `ReachHyp.converges`: under `ReachHyp`, an involutive reverse, a positive stay at `∅` and `∅` admitted, there is `δ > 0` with the bound of (a) for `kernelMatrix`, the normalized target `π/Σπ`, the admitted family and `r = 2·|C| + 1`. |
| S99c | **open** | See below. |
| Addition 1 | proved | `moveKernel_self_ge`: a state stays with probability at least `1 − Σ_j w_j(s)·Σ_u q_j(s, u)`. `twoPoint_stay`: the two-point chain of S97's witness stays at `∅` with probability at least `½`. `twoPoint_aperiodic` (S97c there) and `twoPoint_converges` (S99b there). |
| Addition 2 | proved | `knotSeq lo hi m ξ`: the clamped sequence of order `m` on `[lo, hi]` with interior knots `ξ` in increasing order; `knotSeq_clamped`, `knotSeq_distinct`. `removeAt_knotSeq`: removing the `i`-th smallest location is removing the knot at index `m + i`. `gate_erase`, and `gateFamily_downClosed`: for candidate locations inside `(lo, hi)`, the family of subsets that pass the gate at level `c` is closed under subsets, so it meets `ReachHyp.down`. |

**Changes from the posed form.**
- *S99a* drops `δ ≤ 1`: the proof does not use it, and the minorization forces it when `A` is nonempty.
- *S99b* adds an involutive reverse, which S62's stationarity asks for (`ReachHyp` names only `rev d = b`, `rev b = d`), and asks `∅` admitted, so that the target has positive mass to normalize. A family closed under subsets is nonempty exactly when `∅` is in it.

**S99c, what it lacks.** For two rungs under `ReachHyp`, the route is:
1. *Down.* From every configuration of admitted states, the scan reaches `(∅, ∅)` with positive probability in at most `|C|` scans, and then stays there. Each scan removes a knot from every nonempty rung, or stays at `∅` at an empty one, and the exchange then either stays or swaps, one of the two with positive mass. Swapping keeps the multiset of counts, so the total count falls each scan. This needs the scan's positivity through `liftRung` of S97's kernel, and the exchange's row mass split between staying and swapping.
2. *Up, by time reversal.* With every factor reversible for `Π`, `Π(x)·K(x, y) = Π(y)·K*(y, x)`, where `K*` composes the factors in reverse order, and likewise for powers. `K*` is the reversed scan, to which step 1 applies, so `(∅, ∅)` reaches every admitted configuration under `K`.
3. *(a).* With both, a power of the scan is positive on the product of the families, the product family is not left, and (a) applies with the normalized product target.

None of the three is formalized here. Each is routine but long. Step 1 is a positivity argument through three kernels. Step 2 is the adjoint identity for a composition, by induction on the list of factors and then on the power.

**Gates:**
- `lean` while drafting; `lake build` by name with the linter set: no warnings in the two modules. The root `Enthymemata` builds; its two `sorry` warnings are `Stability.lean`'s and `CumulativeField/Local.lean`'s, as before.
- `#print axioms` on all 18 declarations, as above.
- Clean-archive verify on `3f1be216`: build exit 0, axioms exit 0, meta-CI exit 0, no `sorryAx`.

**Follow-ups:**
- *S99c,* by the route above, then for `L` rungs and the even-odd pair of scans.

#### Methods

**S99a** (Levin and Peres's proof, written without the auxiliary chain). For `x ∈ A` and `n ≥ r`, write `P^r(x, ·) = δμ + R` with `R ≥ 0` and `Σ R = 1 − δ`. Then `Pⁿ(x, y) − μ(y) = Σ_z R(z)·(P^{n−r}(z, y) − μ(y))`: the `δμ` part reproduces `δμ(y)` by stationarity of `μ` under `P^{n−r}`, and `Σ_z R(z)·μ(y) = (1 − δ)μ(y)`. `R(z) = 0` off `A`, since `P^r(x, z) = 0` there and `R ≥ 0`. So `Σ_y |Pⁿ(x, y) − μ(y)| ≤ Σ_z R(z) Σ_y |P^{n−r}(z, y) − μ(y)| ≤ (1 − δ)·2(1 − δ)^⌊(n−r)/r⌋`, by strong induction on `n`. Below `r` the bound is `Σ Pⁿ + Σ μ = 2`.

**S99b.** The kernel's rows sum to one and its entries are nonnegative (`ReachHyp`). The normalized target is stationary by S62. The admitted family is not left, since the kernel never enters a state of zero target off the diagonal. By S97c, `P^r(s, t) > 0` for admitted `s, t` once `r ≥ |s| + |t|`, which `r = 2·|C| + 1` ensures. `δ` is the least of `P^r(s, t)·Σπ/π(t)` over the finitely many admitted pairs, positive. For `t` not admitted, `μ(t) = 0` and the minorization is trivial.

**Addition 1.** The stay is `1 − Σ_{u≠s} P(s, u)`, and each off-diagonal entry is at most the selection times the proposal. From `∅` no death is proposed, since no set lies strictly below `∅`. The birth carries selection `½` times proposals of total at most one.

**Addition 2.** The sorted enumeration of `ξ` without its `i`-th element is the sorted enumeration of `ξ` with the indices from `i` on shifted by one. That shifted map is strictly increasing into `ξ ∖ {z}`, so it is that set's enumeration by uniqueness (`orderEmbOfFin_unique`). Hence removing the location is `removeAt` at index `m + i` of the clamped sequence, and S95d's `gate_removeAt` keeps the gate. For `η ⊆ ξ`, the locations of `ξ ∖ η` are removed one at a time, by induction on `|ξ ∖ η|`.

### 2026-11-26 — Stage 3: S100 proved

**Landed:** `67c379f6` (S100), and the commit that adds this entry.

**Per statement.** `PersistenceLandscape.lean` holds 33 declarations, all printing `propext`, `Classical.choice` and `Quot.sound` (`artifacts/scan-convergence/axioms-stage3.lean`). No `sorry`, no axiom. `Stability.lean` is unchanged.

| | Status | What it states |
|---|---|---|
| S100a | proved | `tent c x t = max(0, min(b − t, t − d))`, the floor `c` standing for the death of a bar that never dies. `kth M k`, counted from `0`: the largest element with at least `k + 1` elements at or above it, else `0`; `le_kth_iff` characterizes it (`v > 0`: `v ≤ kth M k` iff at least `k + 1` elements are `≥ v`), `kth_eq_zero_of_card_le` gives `0` past the size. `landscape B c k t`, and `landscapeFinite` without the bars that never die. `landscape_eq_zero`. |
| S100b | proved | `landscape_nonneg`, `landscape_anti` (`λ_{k+1} ≤ λ_k`), `landscape_le` (every landscape at most `L` when every bar is at most `2L`). |
| S100c | proved | `landscape_close`, `landscapeFinite_close`, on `kth_close` and `tent_close`. |
| S100d | proved | `peakFloor`, with `peakFloor_min`: it is the minimum on the window, attained. `curveLandscape_close`, `curveLandscapeFinite_close`. |
| S100e | proved | `confidence_landscape` on S80's band event; `ensemble_landscape_close` for S92's `Ensemble`. |
| Witnesses | proved | `landscape_second`: bars `(2, 0)` and `(3, 1)` at `t = 3/2` give `λ₀ = λ₁ = ½`. `landscape_tight`: one bar of length `2ε` against none meets the hypotheses of (c) and differs by exactly `ε`. |

**Changes from the posed form.** Landscapes are counted from `0`: the brief's `λ_k` is `landscape B c (k − 1)`. (c) adds `0 ≤ ε`, which the curve forms derive from the band.

**Gates:** `lake build` by name with the linter set: no warnings. `#print axioms` on all 33. Clean-archive verify on `67c379f6`: build exit 0, axioms exit 0, meta-CI exit 0, no `sorryAx`.

#### Methods

**Order statistic.** `kth` folds `max` from `0` over the distinct elements `u` with `#{m ≥ u} ≥ k + 1`. For `v > 0`, `v ≤ kth` gives such a `u ≥ v`, whose count bounds that of `v`; conversely the least element `≥ v` has the same count as `v` and lies at or above `v`. Monotonicity in `k` and the bound by an upper bound of the elements follow from the fold. **Stability.** For `M = M₁ + M₂`, `N = N₁ + N₂` with `M₁, N₁` matched within `ε` and unmatched elements at most `ε`: if `v = kth N k − ε > 0`, the `k + 1` elements of `N` at or above `kth N k` all lie in `N₁`, and their partners are `≥ v`, so `kth M k ≥ v`; by symmetry `|kth M k − kth N k| ≤ ε`. A tent is 1-Lipschitz in birth and death jointly (`|max − max| ≤ |·|`, `|min − min| ≤ max`), and a bar of length at most `2ε` has a tent at most `ε`. **Curves.** `peakBarcode_stable` gives the split; the floors are within `ε` since both minima are read on a common refinement (`IsRefinement.inf'_eq`). The minimum is attained at a list point and bounds every window value through the monotone piece containing it. **Averaging.** `Σwᵢλ⁽ⁱ⁾ − λ = Σwᵢ(λ⁽ⁱ⁾ − λ)` with `Σwᵢ = 1`, `wᵢ ≥ 0`.

### 2026-11-26 — Stage 4: S101 proved

**Landed:** `3c4fd385` (S101), and the commit that adds this entry and the theory brief's statuses.

**Per statement.** `ReversibleJump/FlowOrder.lean` holds 18 declarations, all printing `propext`, `Classical.choice` and `Quot.sound` (`artifacts/scan-convergence/axioms-stage4.lean`). No `sorry`, no axiom. `MovePairs.lean` and `CountSchedule.lean` are unchanged.

| | Status | What it states |
|---|---|---|
| S101a | proved | `Balances`: the brief's balance of an acceptance `a` over every move pair. `flow_le_moveFlow`: for `a ≤ 1` that balances, `π(s)·w_j(s)·q_j(s, t)·a_j(s, t) ≤ moveFlow`. `flow_le_offKernel`, summed over the moves; `offKernelWith_le`, the entries at a state of positive target. `usual_balances`: the usual acceptance is in the class, so it attains the bound. `barker_balances`, `barker_le_one`: Barker's acceptance is in it too. |
| S101b | proved | `sum_mul_min_le`. `mixture_flow_eq`: the mixture `Σ βᵢPᵢ`, S62's model with constant weights `βᵢ` and each move its own reverse, has flow `Σ βᵢ·min(π(s)Qᵢ(s, t), π(t)Qᵢ(t, s))`. `mixed_flow_eq`: the kernel on `Σ βᵢQᵢ`, one move of weight one, has flow `min(π(s)·Σ βᵢQᵢ(s, t), π(t)·Σ βᵢQᵢ(t, s))`. `mixture_flow_le_mixed`. |
| S101c | proved | `dmgk_flow`: `c·min(p_k, p_{k+1})·min(A_f, A_r)`. `const_flow`: `c·min(p_k·A_f, p_{k+1}·A_r)`. `dmgk_flow_le_const`, and `dmgk_flow_eq_const` at `A_f = A_r`. |
| Witnesses | proved | `barker_flow_half`: two states, target, selection and proposal all one; Barker's flow is `½` against `1`. `sum_mul_min_strict`: `0` against `½`. `mixed_flow_strict`: two one-way proposals, each always rejected alone; the mixture's flow is `0`, the mixed proposal's `½`. `dmgk_flow_strict`: `c = 1`, `p_0 = 1`, `p_1 = 2`, `A_f = 2`, `A_r = 1` give `1` against `2`. |

**Changes from the posed form.**
- *S101a* asks only `a ≤ 1`: the bound does not use `0 ≤ a`.
- *S101b.* The weights need not sum to one for the comparison; a move of weight zero carries no flow on either side.
- *S101c* states each flow as the lesser of the forward mass `p_k·b_k·A_f` and the reverse mass `p_{k+1}·d_{k+1}·A_r`, the form `moveFlow_eq_min` gives a birth–death pair, with `A` the docstring's likelihood times proposal density. `dmgk_flow` needs no sign on `A_f`, `A_r`; `dmgk_flow_eq_const` needs only `A ≥ 0`.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 18.
- Clean-archive verify on `3c4fd385`: build exit 0, axioms exit 0, meta-CI exit 0, no `sorryAx`.

#### Methods

**S101a** (Aldous and Fill, Lemma 11.1, first half; Tierney § 3). Write `F = π(s)w_j(s)q_j(s, t)` and `R = π(t)w_{j′}(t)q_{j′}(t, s)`, both nonnegative. With `a ≤ 1`, `F·a ≤ F`; balance gives `F·a = R·a′ ≤ R`. So `F·a ≤ min(F, R)`, which is `moveFlow` by S62b. Summing over moves bounds the kernel; dividing by `π(s) > 0` bounds its entries. The usual acceptance balances by `moveFlow_pair`. Barker's `a = R/(F + R)` balances because `F·R/(F + R)` is symmetric in `F` and `R`, and it lies in `[0, 1]`.

**S101b** (Tierney § 4). Each term `βᵢ·min(aᵢ, bᵢ)` is at most `βᵢaᵢ` and at most `βᵢbᵢ`. For the mixture, a constant weight factors out of both masses, so `moveFlow_eq_min` gives `βᵢ·min(π(s)Qᵢ(s, t), π(t)Qᵢ(t, s))` for each move. For the mixed proposal, one move of weight one gives the lesser of the two summed masses. The inequality is the termwise bound applied to those masses.

**S101c** (`DmgkSchedule`'s docstring). S61's schedule gives `p_k·b_k = c·min(p_k, p_{k+1}) = p_{k+1}·d_{k+1}`, the identity of S61b with both sides unfolded. So both masses carry the factor `c·min(p_k, p_{k+1})`, and the flow is that factor times `min(A_f, A_r)`. Under `b = d = c` the flow is `c·min(p_k·A_f, p_{k+1}·A_r)`. For nonnegative factors `min(p_k, p_{k+1})·min(A_f, A_r)` is at most `p_k·A_f` and at most `p_{k+1}·A_r`, so the first flow is at most the second. At `A_f = A_r = A` both are `c·min(p_k, p_{k+1})·A`.

### 2026-11-26 — Stage 5, the closers: the scan on the product kernel, S99a for any minorizing measure, S99c proved

**Landed:**
- `2921933d`: the product kernel, and a first S99c, reworked below.
- `d39cf4cc`: S99a for any minorizing measure.
- `f968e90d`: Meyn and Tweedie's form, and S99c reworked for rungs with their own families.
- The commit that adds this entry.

**Per statement.** `ReversibleJump/ProductScan.lean` holds 39 theorems and `Convergence.lean` gains four, 13 in all. All 52 print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/scan-convergence/axioms-closers.lean`). No `sorry`, no axiom. `MovePairs.lean` and `Irreducible.lean` keep their statements; S98d's `scanKernel` and S99a's `convergence` are unchanged.

| | Status | What it states |
|---|---|---|
| Closer 1 | proved | `prodKernel k x y = ∏ᵢ kᵢ(xᵢ, yᵢ)`, the rungs stepping at once. `prodKernel_stationary`: stationary for `Π` when each `kᵢ` is for `πᵢ`. `prodKernel_stochastic`. `prodKernel_pos_iff`: an entry is positive exactly when every rung's entry is. `prodScanKernel π k pairs`, the product step followed by the exchanges of the list: `prodScan_stationary` by `Stationary.comp` for every list, `prodScan_stochastic`, `prodScan_single`. |
| Closer 2 | proved | `convergence_minorize`, Meyn and Tweedie's Theorem 16.2.4 as stated: `P^r(x, y) ≥ ν(y)` on `A` with `ν` of total mass `δ > 0` gives `2·(1 − δ)^⌊n/r⌋`, given `μ` zero off `A`. It rests on `convergence_doeblin`, the same with `δ·ν` and `ν` summing to one. `doeblin_witness`, `doeblin_converges`. |
| S99c | proved | `scan_converges` for any list of exchanges, `evenOdd_converges`, `stochasticEvenOdd_converges`, and `twoScan_converges`. The hypotheses: `ReachHyp` on every rung, each over its own admitted family; involutive reverses; positive stays at `∅`; `∅` admitted on every rung. The conclusion: S99a's bound, for the normalized product target, from every configuration with every rung admitted, with `r = |C| + 1`. |
| Instances | proved | `twoRung_converges`. `mixedFamily_converges`: rung `0` is the two-point chain and rung `1` admits `∅` only, so the exchange out of `(s, ∅)` with `s ≠ ∅` is rejected with certainty. `threeRung_evenOdd_converges`. |
| Supporting | proved | `exchange_support`, `exchanges_support`, `exchange_swap_pos`, `prodScan_step`, `scan_step`, `dropOne`, `reach_empty`, `converges_of_reach`, `converges_of_step`, `Stationary.eq_zero_of_target_zero`, `Stationary.pos_of_pos`. |

**Changes from the posed form and from the stage 2 route.**
- *S99c is posed on the product kernel*, as the supervisor directed, and not on S98d's `scanKernel`, which composes the rungs' lifts in index order. The two are the same kernel, since lifts on different rungs compose to the product. That identity is not formalized here.
- *S99c takes the down half and a point mass*, the supervisor's route from Meyn and Tweedie's Theorem 16.2.4. There is no up half and no time reversal. One scan drops a knot on every rung, and the exchanges only permute the rungs, so `(∅, …, ∅)` is reached in `|C| + 1` scans, and the point mass there minorizes. `r = |C| + 1`, against S99b's `2·|C| + 1`.
- *Each rung has its own family*, with exchanges that may be rejected with certainty. The step goes through whichever outcome of the exchanges has positive mass. The landing configuration is admitted by stationarity, not because the swap is admitted. The first form, at `2921933d`, asked one family for all rungs and forced every swap; it is replaced.
- *S99a for any minorizing measure asks `μ` zero off `A`.* With `ν = δ·μ`, `δ > 0` and `A` nonempty the minorization implies it. Without it the bound fails, since a second closed class can carry `μ`. No sign on `ν` is used.
- *The gate instance* through the subtype of the candidate set is not built. S99c did not need it.

**Gates:**
- `lake build` by name with the linter set: no warnings in the two modules. The root `Enthymemata` builds; its two `sorry` warnings are `Stability.lean`'s and `CumulativeField/Local.lean`'s, as before.
- `#print axioms` on all 52, as above.
- Clean-archive verify of both modules on `f968e90d`: build exit 0, axioms exit 0, meta-CI exit 0, no `sorryAx`. The intermediate `d39cf4cc` verified the same way.

**Follow-ups:**
- *The gate instance of S99c*, through the subtype of the candidate set, if wanted.
- *The identity* of the product kernel with S98d's composed lifts, if wanted.

#### Methods

**The product kernel.** `Σ_x ∏ᵢ πᵢ(xᵢ)·∏ᵢ kᵢ(xᵢ, yᵢ) = Σ_x ∏ᵢ πᵢ(xᵢ)kᵢ(xᵢ, yᵢ) = ∏ᵢ Σ_s πᵢ(s)kᵢ(s, yᵢ) = ∏ᵢ πᵢ(yᵢ)`: a sum over configurations of products is the product over rungs of sums (`Fintype.prod_sum`). Row sums go the same way. A product of nonnegative factors is positive exactly when every factor is.

**Exchanges stay or swap.** An exchange's off-diagonal entry is its proposal times its acceptance, and the proposal is the swapped configuration alone. So a positive entry is a stay or a swap, and along a list the positive entries compose permutations of the rungs. The list's row sums to one, so from any configuration some outcome has positive mass.

**One scan down.** `dropOne s` removes one knot and leaves `∅` as it is. Under `ReachHyp`, `s → dropOne s` is a death or the stay at `∅` on each rung. So the product step reaches the dropped configuration with positive probability (`prodKernel_pos_iff`), and some outcome of the exchanges follows. The landing configuration is admitted, because a stationary kernel never steps from positive to zero target. Each of its rungs has at most one knot fewer than some rung before. So `|C| + 1` scans reach `(∅, …, ∅)` from every admitted configuration: `P^(|C|+1)(x, ∅) > 0`. For the even-odd pair the odd scan's step follows the even scan's; for the fair coin, half the even scan's entry bounds the mixture's.

**The assembly** (Meyn and Tweedie, Theorem 16.2.4, with a point mass). `δ` is the least of `P^N(x, ∅)` over admitted `x`, so `P^N(x, y) ≥ δ·[y = ∅]`, and `convergence_doeblin` applies with `ν` the point mass. The normalized target is stationary. The admitted configurations are those of positive target, which the kernel never leaves (`Π(x) > 0`, `Π(y) = 0` and `Σ_x Π(x)P(x, y) = Π(y)` force `P(x, y) = 0`), and `μ` vanishes off them.

**S99a for any minorizing measure.** `v = P^{n−r}(x, ·) − μ` sums to zero and vanishes off `A`. So `Pⁿ(x, y) − μ(y) = Σ_z v(z)·(P^r(z, y) − δν(y))`; the `δν` term drops because `Σ v = 0`. For `z ∈ A` the factor `P^r(z, y) − δν(y)` is nonnegative with row sum `1 − δ`, and off `A`, `v(z) = 0`. So `Σ_y |Pⁿ(x, y) − μ(y)| ≤ (1 − δ)·Σ_z |v(z)|`, and strong induction on `n` gives the bound, with `2` below `r`. Meyn and Tweedie's form divides `ν` by its mass `δ`. The witness's rows `(½, ½)` and `(1, 0)` have stationary vector `(⅔, ⅓)`. The first column gives `ν = (1, 0)` and `δ = ½` at `r = 1`, while `P(1, 1) = 0 < δ·⅓` for every `δ > 0`.

### 2026-11-26 — Stage 6: S102 proved; (d), the path form, open

**Landed:** `828ba83e` (S102), and the commit that adds this entry.

**Per statement.** `ReversibleJump/MeanSquare.lean` holds 28 theorems, all printing `propext`, `Classical.choice` and `Quot.sound` (`artifacts/scan-convergence/axioms-s102.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| The setting | | `MixingBound P μ A r ρ`, S99a's conclusion as the hypothesis. `P` is nonnegative with rows summing to one; `μ ≥ 0` sums to one; `A` is not left; `1 ≤ r` and `0 ≤ ρ < 1`; and `Σ_y |Pᵏ(x, y) − μ(y)| ≤ 2·ρ^⌊k/r⌋` for `x ∈ A`. `mean μ g = μ(g)` and `centered μ g = ḡ`. |
| S102a | proved | `one_time`. |
| S102b | proved | `moment2`, `moment2_le`, for every `s` and `t`. |
| S102c | proved | `mseMatrix`, `mse_le`: `|mseMatrix| ≤ 8·G²·r/((1 − ρ)·n)`, `n = 0` included, where both sides are `0`. Supporting: `sum_pow_div_le`, `Σ_{d<m} ρ^⌊d/r⌋ ≤ r/(1 − ρ)`, and `sum_dist_le`, the same summed over the second time, at most twice that. |
| S102d | **open** | See below. |
| S102e | proved | `autocov`, `autocov_le`, `autocov_summable`, `asymptotic_variance_le`. |
| S102f | proved | At S99b's chain: `ReachHyp.mixingBound` (`ρ = 1 − δ`, `r = 2·|C| + 1`), `ReachHyp.mse_le`, and `ReachHyp.share_mse_le`, for an indicator `8·r/(δ·n)`. At S99c's scan: `scan_mixingBound` (`r = |C| + 1`) and `scan_mse_le`. |
| Witness | proved | `iid_witness`: two states redrawn uniformly at every step, `r = 1`, `ρ = 0`, `g` the indicator of the first state. The mean-square error is exactly `1/(4n)`, against the bound `8/n`. Supporting: `iid_mixingBound`, `iid_moment`, `iid_mse`. |

**Changes from the posed form.**
- *`μ` is not asked to be stationary.* (a) to (e) use only `μ ≥ 0`, `Σ μ = 1` and the bound, so S99a's conclusion is the whole hypothesis.
- *(b) holds for every `s` and `t`*, with `t − s` truncated at `0`. For `s ≤ t` it is the posed form.
- *(e)* is stated as `|γ₀ + 2·Σ_{k≥0} γ_{k+1}| ≤ 8·G²·r/(1 − ρ)`, together with the absolute summability of `γ`.
- *(f)* derives `δ ≤ 1` from the bound at `k = r` at an admitted start (`∅`, or `(∅, …, ∅)` for the scan). So `ρ = 1 − δ` lies in `[0, 1)`.

**S102d, what it lacks.** Three pieces:
1. The law of the first `n` states from `x`, as weights `[ω₀ = x]·∏ᵢ P(ωᵢ, ωᵢ₊₁)` on `Fin n → X`.
2. Its two-time marginal: `Σ_ω w(ω)·f(ω_s)·h(ω_t) = Σ_y Pˢ(x, y)·f(y)·Σ_z Pᵗ⁻ˢ(y, z)·h(z)` for `s ≤ t < n`.
3. The expansion of `(average − μ(g))²` into the double sum of two-time moments, which is (c)'s expression.

The route for 2: split off the first state with `Fin.consEquiv` and induct on `s`. Summing out the states after `t` uses rows that sum to one. None of it is formalized here. The matrix form carries (c), and the supervisor's sweep checked the identity to `5·10⁻¹⁵`.

**Gates:**
- `lake build` by name with the linter set: no warnings. The root `Enthymemata` builds; its two `sorry` warnings are `Stability.lean`'s and `CumulativeField/Local.lean`'s, as before.
- `#print axioms` on all 28, as above.
- Clean-archive verify on `828ba83e`: build exit 0, axioms exit 0, meta-CI exit 0, no `sorryAx`.

**Follow-ups:**
- *S102d*, by the route above.

#### Methods

**(a)** `Σ_y Pᵏ(x, y)·g(y) − μ(g) = Σ_y (Pᵏ(x, y) − μ(y))·g(y)`, which is at most `G` times the total-variation bound.

**(b)** The rows of `Pᵗ⁻ˢ` sum to one, so the inner sum `Σ_z Pᵗ⁻ˢ(y, z)·ḡ(z)` is `Σ_z Pᵗ⁻ˢ(y, z)·g(z) − μ(g)`. For `y` reached from `x` with positive probability, `y ∈ A`, and (a) bounds the inner sum by `2·G·ρ^⌊(t−s)/r⌋`. Since `|μ(g)| ≤ G`, `|ḡ| ≤ 2G`. Summing against `Pˢ(x, ·)` gives `4·G²·ρ^⌊(t−s)/r⌋`.

**(c)** The double sum is at most `4G²·Σ_s Σ_t ρ^⌊|t−s|/r⌋`. For fixed `s`, split `t ≤ s` from `t > s` and reindex each side by the gap. Each side is at most `Σ_d ρ^⌊d/r⌋ ≤ r/(1 − ρ)`, since each block of `r` consecutive gaps contributes `r·ρ^q`. So the double sum is at most `8G²·r·n/(1 − ρ)`, and dividing by `n²` gives the bound.

**(e)** As in (b), with `μ` in place of `Pˢ(x, ·)`; `μ` vanishes off `A`. The series is dominated by `4G²·ρ^⌊k/r⌋`, which is summable with sum at most `4G²·r/(1 − ρ)`. And `|γ₀| + 2·Σ_{k≥1} |γ_k| ≤ 2·4G²·Σ_{k≥0} ρ^⌊k/r⌋`.

**(f)** S99b's and S99c's conclusions are the bound with `ρ = 1 − δ`. The admitted set is not left, since the kernel never enters a state of zero target. At `k = r` the bound at an admitted start gives `0 ≤ 2·(1 − δ)`, so `δ ≤ 1`.

**The witness.** `Pᵏ = P` for `k ≥ 1`, so states at different times are independent and their centered moment vanishes; at equal times it is `ḡ² = ¼`. The double sum is `n/4`, and the error is `1/(4n)`.
