# 5. Did history at the deployed strength reduce held-back loss?

At each eligible crossing, freeze the present-only prediction and the prediction using history before revealing the same masked contrast \(Y_t\). For the [slice 3](03-reliability-and-forgetting-brief.md) witness the predictions are \(0\) and \(s_t R_t\), with \(R_t\in\{-1,1\}\). The recorded gain is \(D_t=Y_t^2-(Y_t-s_tR_t)^2=2s_tR_tY_t-s_t^2\). Positive gain favors history. In an application with a nonzero present-only prediction, score the two issued predictions directly.

1. Use a filtration with a pre-outcome stage containing past scores, the visible input, cue, model randomness, strength and bet. Follow it by the outcome stage revealing \(Y_t\). Pose the composite null \(\mathbb E[D_t\mid\mathcal F_t^-]\le0\) almost surely at each step. Allow \(s_t\ge0\) and the bet \(\lambda_t\ge0\) to depend on pre-outcome information. For \(|Y_t|\le M\) with known \(M>0\), derive \(D_t\ge-(2Ms_t+s_t^2)\). Show the bound is attained by \(R_tY_t=-M\).
2. Starting from one, multiply capital by \(1+\lambda_tD_t\). Require \(\lambda_t(2Ms_t+s_t^2)\le1\). Prove nonnegativity, integrability and the supermartingale inequality on the outcome filtration by conditioning first at the pre-outcome stage. Each factor is bounded by two. At zero strength the increment is zero. Derive the single-run bound \(\Pr(\exists t:K_t\ge1/\delta)\le\delta\) for \(0<\delta<1\) by a nonnegative-supermartingale maximal inequality or finite-horizon stopping and passage to the union. The product-uniform input of the repository's conformal Ville theorem is a different hypothesis.
3. At \(M=1,p=13/25\) in the binary witness, exhibit opposite expected gain signs for \(s=1/5\) and \(s=1/25\). Show how to test for harm by taking forgetting as the challenger and reversing the paired difference with a corresponding valid downside bound. A crossing of the first threshold supplies evidence against the specified no-gain null. A choice among several strengths after seeing outcomes requires a separately justified procedure.

**Acceptance.** Provide the theorem for predictable strengths and bets, the finite control, and the precise reveal order. The null permits temporal dependence. If overlapping windows expose any target samples to the predictor, the resulting score measures a different prediction task. [Betting for bounded observations](https://arxiv.org/abs/2010.09686)

## Report (Lean chip, 2026-11-23)

All three parts are proved without `sorry`, with a witness. No posing was false.

**Module.** `lean/Enthymemata/TimeFrequency/SequentialGain.lean`, namespace `TimeFrequency.Crossing`. It imports `CrossingReliability` (slices 1–4) and Mathlib's optional stopping. The TimeFrequency barrel imports it.

**Checks.** Every closed result prints `[propext, Classical.choice, Quot.sound]` (13 results, two of them added after review). The module builds without a warning from the committed sources, and meta-CI marks it `PROOF-CLOSED`.

### Per part
- **The reveal order.** `Bets 𝒢 ℋ λ D B` records the posed filtration.
  - 𝒢 is the outcome filtration, and ℋₜ is the pre-outcome stage before the t-th outcome, with 𝒢ₜ ≤ ℋₜ ≤ 𝒢ₜ₊₁. ℋₜ holds past scores, the visible input, the cue, model randomness, the strength and the bet.
  - The bet λₜ ≥ 0 is ℋₜ-measurable, and the gain Dₜ is 𝒢ₜ₊₁-measurable and integrable.
  - |Dₜ| ≤ Bₜ and λₜBₜ ≤ 1.
  - Nothing else about the joint law is assumed, so the null allows temporal dependence.
- **Part 1.**
  - `pairedGain s R Y = Y² − (Y − sR)²`. `pairedGain_bound` gives |D| ≤ 2Ms + s², hence D ≥ −(2Ms + s²), for |Y| ≤ M, R² = 1 and s ≥ 0.
  - `pairedGain_attained` gives equality at RY = −M.
  - `bets_pairedGain` instantiates `Bets` with Bₜ = 2Msₜ + sₜ²:
    - the strength sₜ, the cue Rₜ and the bet are fixed at the pre-outcome stage;
    - Yₜ is revealed at the next outcome;
    - λₜ(2Msₜ + sₜ²) ≤ 1.
  - **Change from the posed form:** the strengths are bounded, sₜ ≤ S for some S. This makes Dₜ integrable, so the conditional mean in the null exists; for unbounded strengths the null is not defined.
- **Part 2.**
  - `capital λ D` is K₀ = 1, Kₜ₊₁ = Kₜ(1 + λₜDₜ).
  - `factor_mem`: each factor lies in [0, 2]. `capital_bounds`: 0 ≤ Kₜ ≤ 2ᵗ.
  - `capital_zero_strength`: at sₜ = 0 the step leaves the capital unchanged.
  - `capital_supermartingale`: under the composite null 𝔼[Dₜ | ℋₜ] ≤ 0 a.s. at each step, K is a supermartingale on 𝒢. Adaptedness and integrability are part of the conclusion.
  - `capital_ville_horizon` gives P(∃ t ≤ n, Kₜ ≥ c) ≤ 1/c. `capital_ville` gives P(∃ t, Kₜ ≥ 1/δ) ≤ δ for every δ > 0, which covers the posed 0 < δ < 1.
  - The repository's conformal `ville` assumes a product-uniform input and is not used here.
- **Part 3.**
  - `gain_signs`: at M = 1 and p = 13/25, `gain` is −3/125 at s = 1/5 and 1/625 at s = 1/25. That is the expected paired gain of the binary witness, by slice 3's `cue_gain` and `paired_loss`.
  - `bets_neg`: the harm test takes forgetting as the challenger and bets on −Dₜ. It uses the same bound, since |−Dₜ| = |Dₜ|, and its null is 𝔼[Dₜ | ℋₜ] ≥ 0. A crossing of 1/δ by the first capital is evidence against "no gain", and by the second against "no harm".
  - Choosing among several strengths after seeing outcomes is outside both theorems: the strength and the bet must be ℋₜ-measurable.
- **Witnesses.**
  - `bets_witness` uses a one-point space with the trivial filtration, s = 1/2, R = 1, Y = 0, M = 1 and λ = 4/5. Then D = −1/4, B = 5/4 and λB = 1, and the null holds, so every hypothesis is met with the bet at its bound. Nothing in it is random.
  - `two_point_witness`, added at the coordinating session's request, ties `gain_signs` to the null. The space is Bool with P(true) = 13/25 (`agreeLaw`), with RY = +1 on true and −1 on false. The crossing is revealed at step one (`revealOnce`: trivial before, everything after), and the gain is zero afterwards (`witnessGain`).
    - At s = 1/5 and bet 1, every hypothesis of `Bets` holds, and so does the null. At step 0 the information is trivial, so the conditional mean is the mean −3/125 (`witness_mean`, which equals slice 3's `gain 1 (13/25) s`). The capital after one step takes two values, 34/25 and 14/25.
    - At s = 1/25 the null fails: the conditional mean is 1/625 > 0.
- **Trivial cases.**
  - Zero strength gives a zero increment.
  - λ ≡ 0 gives K ≡ 1. The event {1 ≥ 1/δ} is then empty for δ < 1 and the whole space for δ ≥ 1, where the bound reads 1 ≤ δ.
  - The bet constraint at its bound gives factors in [0, 2], with 0 attained when Dₜ = −Bₜ.
- **Acceptance notes.** The theorem is for predictable strengths and bets, with a finite-horizon control and the reveal order above. If overlapping windows expose target samples to the predictor, Yₜ is not revealed only at 𝒢ₜ₊₁, so the null concerns a different prediction task.

### Methods

**Bounds.** With R = ±1, |RY| ≤ M, so D = 2s(RY) − s² ∈ [−2Ms − s², 2Ms − s²] ⊂ [−B, B]. The lower end is attained at RY = −M. Under λB ≤ 1 each factor 1 + λD lies in [0, 2], so 0 ≤ Kₜ ≤ 2ᵗ by induction. Kₜ is 𝒢ₜ-measurable because λₜ is ℋₜ ≤ 𝒢ₜ₊₁-measurable and Dₜ is 𝒢ₜ₊₁-measurable.

**The supermartingale step, conditioning first at the pre-outcome stage.**
- Write Kₜ₊₁ = Kₜ + (Kₜλₜ)Dₜ.
- Kₜ is 𝒢ₜ ≤ ℋₜ-measurable, so 𝔼[Kₜ | ℋₜ] = Kₜ.
- Kₜλₜ is bounded and ℋₜ-measurable, so it pulls out: 𝔼[(Kₜλₜ)Dₜ | ℋₜ] = Kₜλₜ·𝔼[Dₜ | ℋₜ] ≤ 0 a.s., since Kₜλₜ ≥ 0.
- Hence 𝔼[Kₜ₊₁ | ℋₜ] ≤ Kₜ a.s. The tower property for 𝒢ₜ ≤ ℋₜ and monotonicity of conditional expectation give 𝔼[Kₜ₊₁ | 𝒢ₜ] = 𝔼[𝔼[Kₜ₊₁ | ℋₜ] | 𝒢ₜ] ≤ 𝔼[Kₜ | 𝒢ₜ] = Kₜ.

**Ville's inequality.**
- Let π be the first time in [0, n] at which K reaches [c, ∞), or n if it does not. π is a bounded stopping time of 𝒢.
- −K is a submartingale, so optional stopping between 0 and π gives 𝔼[K_π] ≤ 𝔼[K₀] = 1.
- On {∃ t ≤ n, Kₜ ≥ c}, K_π ≥ c, and K_π ≥ 0. So Markov's inequality gives c·P(∃ t ≤ n, Kₜ ≥ c) ≤ 1.
- The events increase with n, and their union is {∃ t, Kₜ ≥ c}. Continuity from below with c = 1/δ gives the anytime bound.
