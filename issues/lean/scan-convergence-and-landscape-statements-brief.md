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
- **If S99c outgrows its stage,** land (a) and (b), state what (c) lacks, and go on. The same for S98d's product-kernel identity.
- **A witness for every statement,** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability.
- **Placement.** S98, S99 and S101 in new modules under `Enthymemata/ReversibleJump/`; S100 beside `PeakBarcodeStability.lean`. Name modules by what they state.
- **Left alone:** `src/`, `tests/`, `docs/`, the Lemma modules, `Stability.lean`, `StabilityOnDomain.lean`, and the statements of `MovePairs.lean` and `Irreducible.lean`.

## Done

- S98 to S101 proved without `sorry`, each with its witness, or a part returned with a counterexample and the corrected form proved. Any part left open is named with what it lacks.
- A report appended here, one entry per stage, each ending in a **Methods** section, with an **In progress** entry kept current while work is open. The theory brief's statuses are updated for D5 and for the cited items that close.

## Working rules

Those of the [free-knot spline statements brief](free-knot-spline-statements-brief.md#working-rules).

## Report

### In progress

Posed 2026-11-25. Not started: it follows stage 11 of the barcode stability and spline bridge brief.
