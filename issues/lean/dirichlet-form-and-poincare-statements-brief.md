# The Dirichlet form, the bottleneck, canonical paths and draw averages with a Poincaré constant: statements S103 to S106

Posed 2026-11-26 at the user's direction ("Pose all four"), after chapters 12 and 13 of Levin and Peres in `D:\aghado01\bibliotecha\codices\Levin2019` were read against the sampler's statements ([the literature notes](free-knot-spline-literature.md), "Levin and Peres, beyond Theorem 4.9"). It follows the [scan brief](scan-convergence-and-landscape-statements-brief.md), whose S101 and S102 it builds on.

## Why

- **S101 orders flows and stops there.** The flow π(x)·K(x, y) is the weight of the kernel's Dirichlet form, so an order of flows is an order of forms, and a Poincaré constant passes from the smaller to the larger. That is the comparison of variances S101 left out, in a form that needs no fundamental matrix.
- **A claim in the code is half proved.** `DmgkSchedule`'s docstring says the prior-aware schedule "does not speed dimension mixing". S101c orders the birth and death flows. The schedule hands the unused mass to relocation, so the two kernels' forms are not ordered; they are ordered on the functions of the knot count.
- **S99's rate is exponentially small in the number of candidates.** Its δ is a product of step probabilities along a path of 2·|C| + 1 steps. The paths of S96 give a constant that is linear in |C|.
- **S102's bound is in the wrong terms.** 8·G²·r/((1 − ρ)·n) carries the sup norm, r = 2·|C| + 1 and 1 − ρ = δ. With a Poincaré constant c the bound is 2·Var/(c·n), and the asymptotic variance is at most (2/c − 1)·Var.
- **The ladder's reason has no statement.** Two regions joined by little flow make every Poincaré constant small whatever the moves, and put a floor under the variance of a share.

## Sources

Held as markdown under `D:\aghado01\bibliotecha\codices\Levin2019`, with no errata file.

| Source | Where | For |
|---|---|---|
| Levin and Peres, § 13.2.1: Lemma 13.6, Lemma 13.7, Remarks 13.8 and 13.9 | `levin_ch13_…`, lines 63 to 115 | S103, and why the statements are on a Poincaré constant |
| § 13.2.2: Theorem 13.10 and the proof of its upper bound | lines 117 to 163 | S104 |
| § 13.3: Lemma 13.18 and Remark 13.19 | lines 299 to 323 | S103c |
| § 13.4: Theorem 13.20, Corollary 13.21 and their proofs | lines 325 to 379 | S105 |
| § 12.7: Theorem 12.21, Lemma 12.22 with (12.31), and the proofs | `levin_ch12_…`, lines 470 to 575 | S106 |

## The setting

- **In Lean.** `ReversibleJump/TemperingScan.lean`: `Stationary`, `Reversible`, `Stochastic`. `MovePairs.lean`: `offKernel`, `moveKernel` and its detailed balance. `FlowOrder.lean` (S101): `Balances`, `offKernelWith`, `flow_le_offKernel`, `mixture_flow_le_mixed`, `dmgk_flow_le_const`. `Irreducible.lean` (S96, S97): `kernelMatrix`, `ReachHyp`, `RemoveStep`, `AddStep`, `steps_joined`, `ReachHyp.death_pos`, `ReachHyp.birth_pos`. `MeanSquare.lean` (S102): `MixingBound`, `mean`, `centered`, `moment2`, `mseMatrix`, `autocov`, `one_time`, `ReachHyp.mixingBound`.
- **Vocabulary.** X is a finite type. A *flow* is a nonnegative Q on pairs of states; a kernel K with weights μ has the flow Q(x, y) = μ(x)·K(x, y), symmetric when K is reversible for μ. The *Dirichlet form* of a flow is ℰ_Q(f) = ½·Σ_{x,y} (f(x) − f(y))²·Q(x, y). For a probability vector μ, ⟨u, v⟩ = Σ_x μ(x)·u(x)·v(x), ‖u‖² = ⟨u, u⟩ and Var_μ(f) = ‖f‖² − μ(f)². A **Poincaré constant** of (Q, μ) is a c ≥ 0 with c·Var_μ(f) ≤ ℰ_Q(f) for every f.
- **Why a Poincaré constant and not the gap.** By Lemma 13.7 and Remark 13.8 the spectral gap 1 − λ₂ is the largest Poincaré constant. Proving that needs the spectral decomposition of a kernel that is self-adjoint in the weighted inner product. Each of the four statements is used through the inequality alone, so each is posed on it, and each proof below runs without eigenvalues.

## The statements

**S103. The flows are a Dirichlet form** (Lemma 13.6, Remarks 13.8 and 13.9, § 13.3).
- **(a) The form of a kernel.** For K stochastic and reversible for nonnegative weights μ, with Q its flow: ℰ_Q(f) = Σ_x μ(x)·f(x)² − Σ_{x,y} μ(x)·K(x, y)·f(x)·f(y), which is ⟨(I − K)f, f⟩. The two-function form too: ½·Σ_{x,y} (u(x) − u(y))·(v(x) − v(y))·Q(x, y) = ⟨(I − K)u, v⟩, symmetric in u and v.
- **(b) The variance is a form.** For a probability vector μ, Var_μ(f) = ½·Σ_{x,y} (f(x) − f(y))²·μ(x)·μ(y): the form of the kernel that draws afresh from μ. And ℰ_Q(f + a) = ℰ_Q(f) for a constant a, and 0 ≤ ℰ_Q(f).
- **(c) Order.** If Q(x, y) ≤ Q′(x, y) for every x ≠ y, then ℰ_Q(f) ≤ ℰ_{Q′}(f) for every f, and every Poincaré constant of (Q, μ) is one of (Q′, μ).
- **(d) At S101.** Under S101a's hypotheses, a Poincaré constant for the flow of the kernel with any balancing acceptance at most one is a Poincaré constant for `offKernel`'s flow. Under S101b's, one for the mixture of kernels is one for the kernel on the mixed proposal.
- **(e) The schedule.** Let ℓ assign every state a level. If Q(x, y) ≤ Q′(x, y) whenever ℓ(x) ≠ ℓ(y), then ℰ_Q(φ∘ℓ) ≤ ℰ_{Q′}(φ∘ℓ) for every φ. So a constant that serves (Q, μ) on the functions of the level serves (Q′, μ) on them. *Witness:* two flows of stochastic kernels reversible for one target, ordered across the levels, and a function with ℰ_Q(f) > ℰ_{Q′}(f).
- *Why it matters.* (d) is the variance side of S101a and S101b. (e) with `dmgk_flow_le_const` is the docstring's claim in full: with the level the knot count, Q the prior-aware schedule's flow and Q′ the constant schedule's, the order holds on the functions of the count, and the witness shows it stops there.

**S104. A bottleneck bounds every Poincaré constant** (Theorem 13.10, the upper half). For a set S of states write Q(S, Sᶜ) = Σ_{x∈S, y∉S} Q(x, y) and μ(S) = Σ_{x∈S} μ(x).
- **(a) The indicator.** Var_μ(1_S) = μ(S)·μ(Sᶜ), and ℰ_Q(1_S) = ½·(Q(S, Sᶜ) + Q(Sᶜ, S)), which is Q(S, Sᶜ) for a symmetric flow.
- **(b) The bound.** If c is a Poincaré constant of (Q, μ) with Q symmetric, then c·μ(S)·μ(Sᶜ) ≤ Q(S, Sᶜ) for every S. In the source's form: when μ(S) ≤ ½, c·μ(S) ≤ 2·Q(S, Sᶜ).
- **Witness.** The two-state kernel with K(0, 1) = a and K(1, 0) = b, 0 < a, b ≤ 1: a + b is a Poincaré constant, and (b) holds with equality at S = {0}.
- *Why it matters.* The bound is on the target and the flow between two regions, whatever moves carry it. A tempered rung flattens the target and so raises the ratio; that is what the ladder is for.

**S105. A Poincaré constant from paths** (Theorem 13.20 with the comparison kernel that draws afresh from μ; Corollary 13.21). A *path* from x to y is a list of states z₀ = x, z₁, …, z_m = y; its edges are the ordered pairs (zᵢ, zᵢ₊₁) and m is its length. The representation is the chip's choice: the proof uses the telescoping sum along the path.
- **(a) One path.** (f(y) − f(x))² ≤ m·Σ_{i<m} (f(zᵢ₊₁) − f(zᵢ))².
- **(b) The theorem.** Let Q be a flow, μ a probability vector, and Γ_xy a path from x to y for every pair x ≠ y of states of positive mass. Let B ≥ 0 satisfy, for every ordered pair e of states, Σ_{x,y} μ(x)·μ(y)·|Γ_xy|·N_e(Γ_xy) ≤ B·Q(e), where N_e counts the occurrences of e among the path's edges. Then Var_μ(f) ≤ B·ℰ_Q(f) for every f. So for B > 0, 1/B is a Poincaré constant. Neither symmetry of Q nor stationarity of μ is used.
- **(c) Through the knot-free configuration.** Under `ReachHyp` with an involutive reverse and ∅ ∈ F, on a finite candidate set C, take K = `kernelMatrix π w q rev`, μ = π/Σπ and Q(s, t) = μ(s)·K(s, t). If q₀ > 0 is at most Q(s, s.erase x) for every s in F and x in s, then q₀·Var_μ(f) ≤ 2·|C|·ℰ_Q(f) for every f. Such a q₀ exists, so the chain has a positive Poincaré constant. *The route:* `steps_joined` joins s to t by |s| + |t| ≤ 2·|C| removals and additions inside F, so every load is at most 2·|C|; by reversibility an addition carries the flow of its removal.
- **(d) The same paths, counted** (not in the source; it is (b) with the loads counted). If it closes: with ↑u the members of F that contain u, if θ > 0 satisfies θ·μ(↑u) ≤ Q(u, u.erase x) for every nonempty u in F and x in u, then θ·Var_μ(f) ≤ 2·|C|·ℰ_Q(f). A removal out of u is used only by the paths that start above u, and an addition into u only by those that end above u. (c) is the case θ = q₀.
- **Witness.** For (b), the two-state kernel of S104 with its two one-edge paths: B = 1/(a + b), so (b) returns S104's constant and is attained.
- *Why it matters.* (c) is a rate for the chain that S99b only shows to converge. (d) reads as S104 does, a flow against a mass, and brackets the constant between two ratios of that kind.

**S106. Draw averages with a Poincaré constant** (Lemma 12.22 with (12.31), Theorem 12.21, and the Poisson equation).
- **The setting.** P a stochastic matrix with nonnegative entries, reversible for a probability vector μ. A function h with |h| ≤ G, f = h − μ(h) as S102's `centered`, and γ_k = ⟨f, Pᵏf⟩, S102's `autocov`. A *solution of the Poisson equation* is a g with g(x) − Σ_y P(x, y)·g(y) = f(x) at every state x of positive mass. Write σ² = 2·⟨f, g⟩ − ‖f‖².
- **Provenance.** The source proves (12.31) by eigenfunctions. The route here is the Poisson equation, which needs none. Parts (b), (c), (e) and (g) are not in the source: they were derived for this brief and checked by the sweep below.
- **(a) Symmetry and contraction.** ⟨u, Pv⟩ = ⟨Pu, v⟩, ‖Pu‖² ≤ ‖u‖², and ℰ(u) ≤ 2·Var_μ(u). So a Poincaré constant is at most 2 unless every function has variance zero.
- **(b) The identity.** For every t, Σ_{s,u<t} γ_{|s−u|} = t·σ² − 2·⟨g, Pg⟩ + 2·⟨g, P^{t+1}g⟩. And γ₀ + 2·Σ_{k=1}^{n} γ_k = σ² − 2·⟨f, P^{n+1}g⟩ for every n.
- **(c) With no constant.** ‖f‖² ≤ 2·⟨f, g⟩, so σ² ≥ 0; and for t ≥ 1, Σ_{s,u<t} γ_{|s−u|} ≤ (t − 1)·σ² + ‖f‖², with equality at t = 1. *The route:* the differences ⟨g, Pʲg⟩ − ⟨g, P^{j+1}g⟩ pair off from j = 2 into terms that are nonnegative by (a) and S103b, and the one at j = 1 is ⟨f, g⟩ − ‖f‖².
- **(d) With a Poincaré constant c > 0** of P's flow and μ. ⟨f, g⟩ ≤ ‖f‖²/c, so σ² ≤ (2/c − 1)·‖f‖²; and Σ_{s,u<t} γ_{|s−u|} ≤ 2·t·‖f‖²/c, which is (12.31). So the mean-square error of the average of t draws of the stationary chain is at most 2·Var_μ(h)/(c·t).
- **(e) A floor.** σ² ≥ ‖f‖²·(2·‖f‖²/ℰ(f) − 1) when ℰ(f) > 0, by the Cauchy–Schwarz inequality for the two-function form. At h = 1_S: σ² ≥ μ(S)·μ(Sᶜ)·(2·μ(S)·μ(Sᶜ)/Q(S, Sᶜ) − 1).
- **(f) A solution exists, and σ² is S102e's variance.** Under S102's `MixingBound` on a set A with μ zero off A, g(x) = Σ_{k≥0} Σ_y Pᵏ(x, y)·f(y) converges for x in A and solves the Poisson equation, and with it σ² = γ₀ + 2·Σ_{k≥1} γ_k. So under both hypotheses the asymptotic variance is at most (2/c − 1)·Var_μ(h), where S102e gave 8·G²·r/(1 − ρ). If it closes, a solution from c > 0 alone when μ is positive everywhere: I − P is injective on the functions of mean zero.
- **(g) From a start, after a burn-in.** Under (d)'s hypotheses, for any state x, r ≥ 0 and t ≥ 1, the mean-square error of the average of the states at times r, …, r + t − 1 from x, in S102's matrix form (1/t²)·Σ_{s,u<t} `moment2` at the times r + min(s, u) and r + max(s, u), is at most 2·Var_μ(h)/(c·t) + 4·G²·Σ_y |Pʳ(x, y) − μ(y)|. Under `MixingBound` with x in A the last term is at most 8·G²·ρ^⌊r/r₀⌋, r₀ the bound's step. This is Theorem 12.21 in mean square.
- **(h) Instance.** S99b's chain, with (f) from `ReachHyp.mixingBound` and c = q₀/(2·|C|) from S105c. For an event E, the share of t stationary draws in E is within mean square 4·|C|·μ(E)·(1 − μ(E))/(q₀·t), at most |C|/(q₀·t), of μ(E), and from an admitted start after a burn-in r within that plus 8·(1 − δ)^⌊r/(2·|C| + 1)⌋.
- **Witness.** The two-state kernel of S104: g = f/(a + b), γ_k = ‖f‖²·(1 − a − b)ᵏ and σ² = (2/(a + b) − 1)·‖f‖², so (d)'s bound on σ² and (e)'s floor are both attained.
- *Why it matters.* S102 says the share converges; this says at what cost, in the variance of the event and one constant of the chain. (e) is the other side: where S104's ratio is small the share's variance is large, whatever the estimator's length. It holds for the reversible single chain. The deterministic even-odd scan is not reversible (S98c), and S102 stays its statement.

*Checked outside Lean.* Two seeded sweeps over birth and death chains on the subsets of three candidates, each with a random family closed under subsets and a random target. Over 293 chains: (b) of S105 with the paths through ∅, attained; the bound of S105c; S104 over every set; (12.31) for t up to 12. Over 291 chains, on the forms as posed here: S103e; S104 at the largest constant; S105d, with the largest constant never below 6 = 2·|C| times the bound, so the factor 2·|C| was not needed on these chains; both identities of S106b to 3·10⁻¹³; S106c, attained at t = 1; S106d; S106e, attained to rounding, also at indicators; the series of S106f solving the equation to 2·10⁻¹³; S106g at burn-ins 0, 1, 4 and 9. The two-state equalities hold to 7·10⁻¹⁶ over 200 kernels.

## Assumed, and not posed

- **The gap as an eigenvalue.** That the largest Poincaré constant is 1 − λ₂ (Lemma 13.7) is not posed. It needs the spectral decomposition in the weighted inner product.
- **The lower half of Theorem 13.10,** Φ²/2 ≤ γ. S105 is the lower bound this chain needs.
- **Mixing time against relaxation time** (Theorems 12.4 and 12.5), which need the absolute gap.
- **Theorem 12.21 as a probability.** Its Chebyshev step needs a law on paths, which is S102d, open. (g) is its mean-square form.
- **The scan.** S106 is for a reversible kernel. No form for the scan through a symmetrized kernel is posed.
- **The schedule's two kernels as Lean objects.** S103e is for any two flows with a level. The prior-aware and constant schedules on `Finset C` with their relocation moves are not built.

## Scope and order

- **Stages,** each ending in its commits, a report entry here, and one terse message to the supervising session naming both.
  1. S103 and S104.
  2. S105.
  3. S106, which needs S103a and, for (h), S105c.
- **If S105c's explicit paths outgrow the stage,** land (a) and (b), state what (c) lacks, and go on; S106h then takes its constant as a hypothesis. The same for S106f's existence and for the parts marked "if it closes".
- **A witness for every statement,** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability: a positive Poincaré constant is discharged by S105c and by the two-state witness, and a solution of the Poisson equation by S106f and by the witness.
- **Placement.** New modules under `Enthymemata/ReversibleJump/`, named by what they state. Reuse `Stationary`, `Reversible`, `Stochastic`, `mean`, `centered`, `autocov`, `moment2` and `MixingBound` as they are.
- **Left alone:** `src/`, `tests/`, `docs/`, the Lemma modules, and the statements of `MovePairs.lean`, `Irreducible.lean`, `FlowOrder.lean`, `Convergence.lean`, `TemperingScan.lean` and `MeanSquare.lean`.

## Done

- S103 to S106 proved without `sorry`, each with its witness, or a part returned with a counterexample and the corrected form proved. Any part left open is named with what it lacks.
  - **Met 2026-11-26** (stage 1 to 3 reports): S103 to S106 proved, each with its witness, S105d and S106f's closing part included. No counterexample arose. Nothing is left open.
- A report appended here, one entry per stage, each ending in a **Methods** section, with an **In progress** entry kept current while work is open. The theory brief's cited list is updated where a statement closes an item.
  - **Met 2026-11-26.** Three entries below. The theory brief's Tierney and Green rows and its cited list were updated at stages 1 to 3.

## Working rules

Those of the [free-knot spline statements brief](free-knot-spline-statements-brief.md#working-rules).

## Report

### In progress

Updated 2026-11-26, after stage 3. S103 to S106 are proved and reported below, S105d and S106f's closing part included.

- **Building:** nothing. The brief's three stages are done.

### 2026-11-26 — Stage 1: S103 and S104 proved

**Landed:** `fe7f7438`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/DirichletForm.lean` holds 20 theorems and `Bottleneck.lean` 21. All 41 print `propext`, `Classical.choice` and `Quot.sound` (`artifacts/dirichlet-form/axioms-stage1.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| The setting | | `dirichletForm Q f`, `dirichletPair Q u v`, `wInner μ u v`, and `variance μ f = ‖f‖² − μ(f)²` with S102's `mean`. `Poincare Q μ c`: `0 ≤ c` and `c·Var_μ(f) ≤ ℰ_Q(f)` for every `f`. `flow μ K x y = μ(x)·K(x, y)`. |
| S103a | proved | `form_kernel`: `ℰ(f) = Σ_x μ(x)·f(x)² − Σ_{x,y} μ(x)·K(x, y)·f(x)·f(y)`. `pair_kernel`: the two-function form is `⟨(I − K)u, v⟩`. `pair_comm` and `kernel_selfAdjoint`: it is symmetric in `u` and `v`. Supporting: `dirichletPair_eq`, the two-function form of any symmetric flow. |
| S103b | proved | `variance_eq_form`: `Var_μ(f)` is the form of the flow `μ(x)·μ(y)`. `form_add_const`, `form_nonneg`, `variance_nonneg`. |
| S103c | proved | `form_mono`: flows ordered off the diagonal order the forms. `Poincare.mono`: a constant of the smaller flow is one of the larger. |
| S103d | proved | `poincare_offKernel` at S101a and `poincare_mixed` at S101b. |
| S103e | proved | `form_level_mono`, `level_poincare_mono`. `level_witness`, below. |
| S104a | proved | `variance_ind`: `Var_μ(1_S) = μ(S)·μ(Sᶜ)`. `form_ind`: `ℰ_Q(1_S) = ½·(Q(S, Sᶜ) + Q(Sᶜ, S))`. `form_ind_symm`: `Q(S, Sᶜ)` for a symmetric flow. |
| S104b | proved | `Poincare.cut_le`: `c·μ(S)·μ(Sᶜ) ≤ Q(S, Sᶜ)`. `Poincare.mass_le`: `c·μ(S) ≤ 2·Q(S, Sᶜ)` when `μ(S) ≤ ½`. |
| Witnesses | proved | `level_witness` for S103e: three states with the uniform target, levels `{0, 1}` and `{2}`. Both kernels are stochastic, with nonnegative entries, and reversible. The smaller flow is `1/6` within the level and `1/12` across it; the larger is `1/6` across it and `0` within. The indicator of state `1` has form `1/6` under the smaller flow and `0` under the larger. `bottleneck_witness` for S104: the two-state kernel with `0 < a, b ≤ 1`, `twoKernel a b` and its target `twoLaw a b = (b, a)/(a + b)`. `a + b` is a Poincaré constant (`two_poincare`), and `two_poincare_eq` gives `(a + b)·Var(f) = ℰ(f)` at every `f`. So (b) holds with equality at `S = {0}`. |

**Changes from the posed form.**
- *S103a asks no sign on `μ`.* Reversibility and row sums carry it.
- *S103b asks `Σμ = 1` only.* Nonnegativity of the form asks `Q ≥ 0` off the diagonal only.
- *S103d is stated with weights `κ·π`, `κ ≥ 0`, and any variance weights `ν`.* The order of the flows does not involve `ν`. `κ = 1/Σπ` with `ν = π/Σπ` is the normalized case. The off-diagonal kernel `offKernelWith` stands for the kernel with its stays, since the diagonal does not enter a form.
- *S104b asks `μ ≥ 0` only in the source's form*, for `μ(S) ≥ 0`.

**Gates:**
- `lake build` by name with the linter set: no warnings in the two modules.
- `#print axioms` on all 41, as above.
- Clean-archive verify on `fe7f7438`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**S103a.** Expanding `(u(x) − u(y))·(v(x) − v(y))` gives four sums. For a symmetric flow, exchanging `x` and `y` turns the sum with `u(y)·v(y)` into the one with `u(x)·v(x)`, and the sum with `u(x)·v(y)` into the one with `u(y)·v(x)`. So the form is `Σ_x (Σ_y Q(x, y))·u(x)·v(x) − Σ_{x,y} Q(x, y)·u(y)·v(x)`. A reversible kernel's flow is symmetric, and for a stochastic kernel its row at `x` sums to `μ(x)`. That is `⟨(I − K)u, v⟩`.

**S103b.** The flow `μ(x)·μ(y)` is symmetric, with row sums `μ(x)` when `Σμ = 1`. Its cross term is `(Σ_x μ(x)·f(x))²`, the product of two sums distributed. Constants cancel in every difference. Each term of the form is a square times a weight, and the diagonal terms vanish.

**S103c and S103e.** Term by term. On the diagonal, or within a level, the difference is zero; elsewhere a square multiplies the ordered weights.

**S103d.** S101a's `flow_le_offKernel` and S101b's `mixture_flow_le_mixed` order the flows with weights `π` at every pair. Multiplying by `κ ≥ 0` keeps the order, and S103c passes the constant.

**S104a.** `(1_S(x) − 1_S(y))²` is one exactly when one of `x`, `y` lies in `S`. Splitting both sums over `S` and `Sᶜ` leaves `Q(S, Sᶜ) + Q(Sᶜ, S)`, and for a symmetric flow the two are equal by exchanging the sums. `1_S² = 1_S`, so `‖1_S‖² = μ(1_S) = μ(S)` and `Var = μ(S) − μ(S)² = μ(S)·μ(Sᶜ)`.

**S104b.** The Poincaré inequality at `1_S`, with (a). When `μ(S) ≤ ½`, `μ(Sᶜ) = 1 − μ(S) ≥ ½`.

**The two-state witness.** With `μ = (b, a)/(a + b)`, `Var(f) = ab/(a + b)²·(f(0) − f(1))²` and `ℰ(f) = ab/(a + b)·(f(0) − f(1))²`. So `(a + b)·Var = ℰ` at every `f`, and at `f = 1_{0}` that is (b) with equality.

### 2026-11-26 — Stage 2: S105 proved, (d) included

**Landed:** `02f5422f`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/CanonicalPaths.lean` holds 29 theorems, all printing `propext`, `Classical.choice` and `Quot.sound` (`artifacts/dirichlet-form/axioms-stage2.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| The setting | | `StatePath X`: a length `len` and states `pt 0, …, pt len`, with edges `(pt i, pt (i + 1))` for `i < len`. `StatePath.count γ e` is `N_e(γ)`. |
| S105a | proved | `path_sq_le`. Supporting: `sum_edges`, a sum along a path's edges is `Σ_e N_e·h(e)`. |
| S105b | proved | `variance_le_paths`, as posed. `paths_poincare`: for `B > 0`, `1/B` is a Poincaré constant. |
| S105c | proved | `ReachHyp.q0_poincare`: `q₀·Var_μ(f) ≤ 2·|C|·ℰ_Q(f)`. `ReachHyp.exists_q0`: the least flow of a removal inside `F` is such a `q₀`. `ReachHyp.q0_poincare_const`: `q₀/(2·|C|)` is a Poincaré constant. `ReachHyp.exists_poincare`: a positive one, given `|C| ≥ 1`. On an abstract chain, `canon_poincare_q0`. |
| S105d | proved | `canon_poincare` on any down-closed family that carries all of `μ` and any nonnegative symmetric flow. `ReachHyp.up_poincare` at S99b's chain, with `ReachHyp.flow_facts` supplying those hypotheses. (c) is its case `θ = q₀`, since `μ(↑u) ≤ 1`. |
| Paths | proved | `canonPath s t`: down from `s` to `∅` by `dropOne`, then up to `t` along the reverse of `t`'s way down, of length `|s| + |t|`. `canonPath_edge`: each edge is a removal `(u, dropOne u)` with `u ⊆ s` and `|u| + i = |s|`, or an addition `(dropOne v, v)` with `v ⊆ t` and `|v| + |s| = i + 1`. `canonPath_count_le`: no edge occurs twice. `canonPath_count_pos`. |
| Witness | proved | `paths_witness`: the two-state kernel of S104 with one-edge paths (`directPath`). Each edge `(x, y)` with `x ≠ y` carries load `μ(x)·μ(y) = B·Q(x, y)` for `B = 1/(a + b)`, and the diagonal carries none. (b) returns `a + b`, attained by `two_poincare_eq`. |

**Changes from the posed form.**
- *(b) asks no sign on `Q` or `B`.* A pair with `x = y` or of zero mass contributes nothing to the variance, and its path only adds load.
- *(d)'s `μ(↑u)` is `upMass μ u`*, the mass of all sets containing `u`. `μ` vanishes off `F`, so it is the mass of the members of `F` above `u`. The posed "nonempty `u`" is automatic, since `x ∈ u`.
- *(c)'s positive constant asks `|C| ≥ 1`.* With no candidates, `q₀/(2·|C|)` is `0` under Lean's division, and is still a Poincaré constant.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 29, as above.
- Clean-archive verify on `02f5422f`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**(a)** `f(z_m) − f(z_0) = Σ_{i<m} (f(zᵢ₊₁) − f(zᵢ))`, and the square of a sum of `m` terms is at most `m` times the sum of their squares (Mathlib's `sq_sum_le_card_mul_sum_sq`).

**(b)** By S103b, `2·Var = Σ_{x,y} (f(x) − f(y))²·μ(x)·μ(y)`. By (a) each term is at most `μ(x)·μ(y)·|Γ_xy|·Σ_e N_e(Γ_xy)·(f(e₂) − f(e₁))²`. A term with `x = y` or a zero mass vanishes, and its bound is nonnegative. Exchanging the sums gives `Σ_e (f(e₂) − f(e₁))²·load(e) ≤ B·Σ_e (f(e₁) − f(e₂))²·Q(e) = 2B·ℰ_Q(f)`.

**Canonical paths.** `dropOne` removes one knot, the one `Classical.choice` picks. So the down half visits sets of sizes `|s|, |s| − 1, …, 0`, each a subset of `s`, and the up half sizes `1, …, |t|`, each a subset of `t`. Sizes fall along a removal and rise along an addition, so no edge is both, and an edge's sizes fix its index. So no edge occurs twice.

**(d)** Fix an edge `e`. Suppose it is a removal `(u, dropOne u)` with `u` nonempty. The paths that use it start at some `s ⊇ u`, use it once, and have length at most `2·|C|`, so its load is at most `2·|C|·Σ_{s⊇u} μ(s)·Σ_t μ(t) = 2·|C|·μ(↑u)`. If `u ∈ F`, then `dropOne u = u.erase x` for some `x ∈ u`, and the hypothesis gives `θ·μ(↑u) ≤ Q(e)`. If `u ∉ F`, then by down-closure no superset of `u` has mass. An addition `(dropOne v, v)` is used only by paths ending at some `t ⊇ v`, and the same bound follows through `Q`'s symmetry. Every other edge carries nothing. So every load is at most `(2·|C|/θ)·Q(e)`, and (b) gives the bound.

**(c)** `μ(↑u) ≤ 1`. The flows `Q(s, s.erase x)`, `s ∈ F`, `x ∈ s`, are finitely many and positive: `π > 0` on `F`, and a death inside `F` has positive probability (`ReachHyp.death_pos`). The least of them is `q₀`. The chain's flow is nonnegative and, by detailed balance, symmetric; `μ = π/Σπ` vanishes off `F`.

**The witness.** The one-edge paths load `(0, 1)` and `(1, 0)` with `μ(0)·μ(1) = ab/(a + b)²`. That equals `B·Q(0, 1) = (1/(a + b))·(b/(a + b))·a`, and likewise `B·Q(1, 0)`.

### 2026-11-26 — Stage 3: S106 proved, every part

**Landed:** `6a364387`, and the commit that adds this entry.

**Per statement.** `ReversibleJump/PoincareVariance.lean` holds 71 theorems, all printing `propext`, `Classical.choice` and `Quot.sound` (`artifacts/dirichlet-form/axioms-stage3.lean`). No `sorry`, no axiom. Parts (b), (c), (e) and (g), derived for this brief, hold as posed; no counterexample arose.

| | Status | What it states |
|---|---|---|
| The setting | | `RevChain P μ`: `P` with nonnegative entries and rows summing to one, reversible for `μ ≥ 0` with `Σμ = 1`. `SolvesPoisson P μ f g`: `g(x) − (Pg)(x) = f(x)` wherever `μ(x) > 0`. `sigma2 μ f g = 2⟨f, g⟩ − ‖f‖²`. `statSum P μ h t = Σ_{s,u<t} γ_{|s−u|}`, with S102's `autocov`. Throughout, `f = centered μ h`. |
| S106a | proved | `RevChain.selfAdj`, `RevChain.selfAdj_pow`: `⟨u, Pᵏv⟩ = ⟨Pᵏu, v⟩`. `norm_mulVec_le`: `‖Pu‖² ≤ ‖u‖²`. `form_le_two_var`: `ℰ(u) ≤ 2·Var_μ(u)`. `poincare_le_two`: `c ≤ 2` once some function has positive variance. |
| S106b | proved | `RevChain.statSum_eq`: `Σ_{s,u<t} γ_{|s−u|} = t·σ² − 2⟨g, Pg⟩ + 2⟨g, Pᵗ⁺¹g⟩`. `RevChain.autocov_partial`: `γ₀ + 2·Σ_{k=1}^{n} γ_k = σ² − 2⟨f, Pⁿ⁺¹g⟩`. |
| S106c | proved | `sigma2_nonneg`. `statSum_le`: at most `(t − 1)·σ² + ‖f‖²` for `t ≥ 1`. `statSum_one`: equality at `t = 1`. |
| S106d | proved | `inner_fg_le`: `c·⟨f, g⟩ ≤ ‖f‖²`. `sigma2_le`: `σ² ≤ (2/c − 1)·‖f‖²`. `statSum_le_poincare`: (12.31), `Σ_{s,u<t} γ_{|s−u|} ≤ 2·t·‖f‖²/c` at every `t`. `stationary_mse`: from a start drawn from `μ`, S102's `mseMatrix` averages to `statSum/t²`. `stationary_mse_le`: so at most `2·Var_μ(h)/(c·t)`. |
| S106e | proved | `sigma2_floor`. `sigma2_floor_ind` at `h = 1_S`. |
| S106f | proved | `poissonSeries_solves`: under `MixingBound` on `A`, with `μ` zero off `A`, the series solves the equation. `poissonSeries_sigma2`: with it, `σ² = γ₀ + 2·Σ_{k≥0} γ_{k+1}`, S102e's quantity. `asymptotic_variance_le_poincare`: that quantity is at most `(2/c − 1)·Var_μ(h)`. The part marked "if it closes" closes: `RevChain.exists_poisson` gives a solution for every `f` of mean zero from `c > 0` alone when `μ > 0` everywhere. |
| S106g | proved | `burnin_mse_le`: at most `2·Var_μ(h)/(c·t) + 4·G²·Σ_y |Pʳ(x, y) − μ(y)|`. `burnin_mse_le_mixing`: under `MixingBound` from `x ∈ A`, the last term is at most `8·G²·ρ^⌊r/r₀⌋`. Supporting: `moment2_shift`, `stationary_moment2`, `abs_moment2_le`, `burnin_le`. |
| S106h | proved | `ReachHyp.revChain`. `ReachHyp.share_poincare`, for `|C| ≥ 1` and `q₀` as in S105c. The stationary share of `t` draws in `E` is within mean square `4·|C|·μ(E)·μ(Eᶜ)/(q₀·t)` of `μ(E)`, and that is at most `|C|/(q₀·t)`. From an admitted start after a burn-in `r`, the share is within that plus `8·(1 − δ)^⌊r/(2·|C| + 1)⌋`. |
| Witness | proved | The two-state kernel (`two_revChain`). `two_mulVec_centered`: `P` multiplies functions of mean zero by `1 − a − b`. `two_autocov`: `γ_k = (1 − a − b)ᵏ·‖f‖²`. `two_poisson`: `g = f/(a + b)` solves the equation. `two_sigma2`: `σ² = (2/(a + b) − 1)·‖f‖²`, which is (d)'s bound at the Poincaré constant `a + b` of S104. `two_floor`: (e)'s floor is attained. |

**Changes from the posed form.**
- *(d)'s stationary mean-square error is stated in S102's terms*, as `Σ_x μ(x)·mseMatrix(x, t)`. `stationary_mse` shows that it is `statSum/t²`.
- *(h) takes `|C| ≥ 1`*, so that `q₀/(2·|C|)` is positive. It takes `q₀` as a hypothesis, which S105c's `ReachHyp.exists_q0` discharges. Its event is any set `E` of states, through `ind E`.
- *(f)'s solution is required only at states of positive mass*, as posed. The series is defined everywhere, and is a solution on `A`.

**Gates:**
- `lake build` by name with the linter set: no warnings. The root `Enthymemata` builds, with only the known `sorry` warnings in `Stability.lean` and `CumulativeField/Local.lean`.
- `#print axioms` on all 71, as above.
- Clean-archive verify on `6a364387`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none. Theorem 12.21 as a probability still waits on S102d, as the brief records.

#### Methods

**(a)** Reversibility exchanges the two sums in `Σ_{x,y} μ(x)·P(x, y)·u(x)·v(y)`, and powers follow by induction. For the contraction, Jensen's inequality on the row `P(x, ·)`, `(Σ_y P(x, y)·v(y))² ≤ Σ_y P(x, y)·v(y)²`, comes from `Σ_y P(x, y)·(v(y) − m)² ≥ 0`. Stationarity then sums `μ(x)·P(x, y)` over `x` to `μ(y)`. For the form, `ℰ` ignores constants, so take `w = u − μ(u)`. Then `0 ≤ ‖w + Pw‖²` and the contraction give `−⟨w, Pw⟩ ≤ ‖w‖²`, and `ℰ(w) = ‖w‖² − ⟨w, Pw⟩` by S103a.

**(b)** A weighted inner product sees only states of positive mass, so `f` may be replaced by `g − Pg` in either slot. Write `a_k = ⟨f, Pᵏg⟩` and `b_k = ⟨g, Pᵏg⟩`. By (a), `γ_k = ⟨Pᵏf, f⟩ = a_k − a_{k+1}` and `a_k = b_k − b_{k+1}`, and `σ² = 2a₀ − γ₀ = a₀ + a₁`. The partial sum telescopes to `σ² − 2a_{n+1}`. Adding time `t` to the double sum adds `γ₀ + 2·Σ_{j<t} γ_{j+1}`, and induction gives `t·σ² − 2b₁ + 2b_{t+1}`.

**(c)** `σ² = a₀ + a₁ = b₀ − b₂ = ‖g‖² − ‖Pg‖² ≥ 0`. By (b) the bound is `b_{t+1} ≤ b₂ = ‖Pg‖²` for `t ≥ 1`. An even power gives `b_{2m} = ‖Pᵐg‖²`, which does not increase with `m`. An odd power gives `b_{2m+1} = ⟨v, Pv⟩` with `v = Pᵐg`, at most `‖v‖²` because `ℰ(v) ≥ 0` (S103a, S103b). This is the brief's pairing.

**(d)** `ℰ(g) = ⟨(I − P)g, g⟩ = ⟨f, g⟩`. Since `μ(f) = 0`, `⟨f, g⟩ = ⟨f, w⟩` with `w = g − μ(g)`. Then `0 ≤ ‖f − c·w‖²` and `c·‖w‖² = c·Var(g) ≤ ℰ(g) = ⟨f, g⟩` give `2c·⟨f, g⟩ ≤ ‖f‖² + c·⟨f, g⟩`, with no square root taken. (12.31) follows from (c) and `c·‖f‖² ≤ 2·‖f‖²`, which is (a) at `h`. With `A = ⟨f, g⟩` and `F = ‖f‖²`: `c·Σ ≤ c·(t − 1)·(2A − F) + c·F ≤ 2·(t − 1)·F − (t − 2)·c·F ≤ 2·t·F`. From a start drawn from `μ`, `Pˢ(x, ·)` averages against `μ` to `μ`, so S102's `moment2` averages to `γ_{u−s}`.

**(e)** `ℰ(g − λf) ≥ 0` expands to `⟨f, g⟩ − 2λ·‖f‖² + λ²·ℰ(f)`, since `ℰ(g, f) = ⟨(I − P)g, f⟩ = ‖f‖²`. Taking `λ = ‖f‖²/ℰ(f)` gives `⟨f, g⟩ ≥ ‖f‖⁴/ℰ(f)`. At `1_S`, S104a gives `‖f‖² = μ(S)·μ(Sᶜ)` and `ℰ(f) = Q(S, Sᶜ)`.

**(f)** For `x ∈ A`, `|(Pᵏf)(x)| ≤ 2G·ρ^⌊k/r₀⌋` by S102's `centered_time`, which is summable. In `(Pg)(x) = Σ_y P(x, y)·Σ_k (Pᵏf)(y)`, a row entry is nonzero only toward `A`. So the finite sum passes inside the series, and gives `Σ_k (Pᵏ⁺¹f)(x) = g(x) − f(x)`. In the same way `⟨f, g⟩ = Σ_k γ_k`, so `σ² = 2·Σ_k γ_k − γ₀ = γ₀ + 2·Σ_{k≥1} γ_k`.

With `μ > 0` everywhere, the map `u ↦ u − Pu + μ(u)` is linear on a finite-dimensional space, and injective. Suppose `u − Pu + μ(u) = 0`. Applying `μ` gives `μ(u) = 0`, since `μ(Pu) = μ(u)` by stationarity. So `Pu = u`, `ℰ(u) = 0` and `c·Var(u) ≤ 0`, and `μ > 0` forces `u = 0`. So the map is onto. A preimage of `f` has mean `μ(f) = 0`, so it solves the equation everywhere.

**(g)** `M_x(r + a, r + b) = Σ_w Pʳ(x, w)·M_w(a, b)` (`moment2_shift`), and `Σ_w μ(w)·M_w(a, b) = γ_{b−a}`. So each term is `γ_{b−a} + Σ_w (Pʳ(x, w) − μ(w))·M_w(a, b)`, with `|M_w| ≤ 4G²` because `|f| ≤ 2G` and the rows of `Pᵏ` sum to one. Summing over the `t²` pairs, dividing by `t²` and applying (d) gives the bound.

**(h)** S99b's chain is a `RevChain` under `μ = π/Σπ`. S102f's `ReachHyp.mixingBound` gives (f)'s hypotheses with `A = F`, `r₀ = 2·|C| + 1` and `ρ = 1 − δ`, and S105c gives `c = q₀/(2·|C|)`. At `h = 1_E`, `G = 1` and `Var = μ(E)·μ(Eᶜ) ≤ ¼`.

**The witness.** A function `f` of mean zero has `b·f(0) + a·f(1) = 0`, so `Pf = (1 − a − b)·f`. Then `(I − P)(f/(a + b)) = f`, `γ_k = (1 − a − b)ᵏ·‖f‖²` and `⟨f, g⟩ = ‖f‖²/(a + b)`. By S104, `ℰ(f) = (a + b)·‖f‖²`.
