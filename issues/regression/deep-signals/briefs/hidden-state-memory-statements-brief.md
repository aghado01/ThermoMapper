# Hidden-state memory and lookahead statements: a Lean brief

Date: 2026-11-22. Status: **posed at the user's request on 2026-11-22** ("ok draft the lean statement briefs and send them to lean chip"). Drafted by the coordinating session. Two siblings were posed the same day: [random-cluster link statements](random-cluster-link-statements-brief.md) and [support-change recovery statements](support-change-recovery-statements-brief.md). This brief comes first of the three.

## Why

Two questions of the audio line are open in quantitative form: what a forecast loses when its history is cut to the last k steps, and what it gains from waiting L steps before it commits. Murphy and Godsill (Carmi 2014, chapter 14) put a two-state Markov chain through time on the on/off indicator of each frequency band and learn its transition probabilities per band. In that model both questions have exact answers in two numbers computed from the four transition probabilities, and the answers hold for every observation sequence and every likelihood. The scalar linear-Gaussian chain, chapter 8's setting, has the same structure with one number.

[Slice 3 of the crossing work](history-conditioned-audio/03-reliability-and-forgetting-brief.md) found that age alone supplies no forgetting half-life. Here a specified transition law supplies one, so a half-life becomes a property of a fitted band, and the same constants price latency.

The derivations are the coordinating session's. A seeded random sweep and a brute-force conditioning check found no violation of any formula below. Nothing is formal. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **Carmi 2014,** markdown under `D:\aghado01\bibliotecha\codices\Carmi2014`:
  - `carmi_ch14_structured_sparse_bayesian_modelling_for_audio_restoration.md`: §14.5 for the chain prior on the indicators, (14.26)–(14.27); §14.6 for learning p00 and p11 per band, (14.51)–(14.56); Figure 14.6 for the example chain p00 = 0.95, p11 = 0.5.
  - `carmi_ch08_optimization_viewpoint_on_kalman_smoothing.md`: (8.4) and (8.6) for the smoothing objective, (8.8)–(8.9) for its block-tridiagonal matrix, §8.2.5 for the filter and smoother as elimination and back-substitution. S27 is the scalar steady-state case of that matrix.
- **Bishop 2006,** chapter 13, under `D:\aghado01\bibliotecha\codices\Bishop2006`, for the forward–backward and Kalman–Rauch conventions wherever one needs fixing.
- **By name.** S23 is the 2×2 case of Birkhoff's contraction coefficient for positive matrices in Hilbert's projective metric, tanh(Δ/4) with Δ the projective diameter. The direct proof is short. Use Mathlib's general theorem if it holds one.
- **Existing modules to read first:** the `MemoryDepth*` family and `CrossingReliability` under `lean/Enthymemata/TimeFrequency`. Say in the report where a statement here repeats, extends or contradicts one of theirs.

## The statements

Numbering continues from S22. Each is the coordinating session's posing. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions for S23–S26.** A hidden state X_t ∈ {0, 1} with p_ij = P(X_{t+1} = j | X_t = i), so p01 = 1 − p00 and p10 = 1 − p11. All four lie in (0, 1) unless a statement says otherwise. Observation t enters through two weights g_t(0), g_t(1) > 0, arbitrary and free to change with t. Beliefs are carried as log-odds ℓ = log(π(1)/π(0)), and λ_t = log(g_t(1)/g_t(0)).

- prediction map: f(ℓ) = log((p01 + p11·e^ℓ)/(p00 + p10·e^ℓ))
- backward map: h(m) = log((p10 + p11·e^m)/(p00 + p01·e^m))
- Δ = |log(p00·p11/(p01·p10))|
- τ = |√(p00·p11) − √(p01·p10)| / (√(p00·p11) + √(p01·p10))
- λ₂ = p00 + p11 − 1 = p00·p11 − p01·p10, the chain's second eigenvalue

**S23. Both maps contract by τ and have a range of length Δ.**
- f′(ℓ) = λ₂·e^ℓ/((p01 + p11·e^ℓ)·(p00 + p10·e^ℓ)), and |f(a) − f(b)| ≤ τ·|a − b| for all real a and b. The same bound holds for h.
- τ is the exact Lipschitz constant: |f′| equals τ at ℓ* = ½·log(p00·p01/(p10·p11)), and |h′| equals τ at m* = ½·log(p00·p10/(p01·p11)).
- f takes values between log(p01/p00) and log(p11/p10), and h between log(p10/p00) and log(p11/p01), strictly when λ₂ ≠ 0. Each interval has length Δ. At λ₂ = 0 both maps are constant and Δ = τ = 0.
- τ = tanh(Δ/4), so τ < 1.
- |λ₂| ≤ τ, with equality exactly when p00 = p11 or λ₂ = 0. At the stationary log-odds log(p01/p10), f′ = λ₂: with no data the chain forgets at its own rate.

**S24. The filter is this recursion, and it forgets at rate τ.**
- *Conditioning.* Take a prior with log-odds ℓ₀ on X₀, the chain, and weights g_1, …, g_n. Give a state path x_0, …, x_t the weight π₀(x_0)·Π_{s=1..t} p_{x_{s−1} x_s}·g_s(x_s). Let ℓ_t be the log of the total weight of paths ending in 1 over the total weight of paths ending in 0. Then ℓ_t = f(ℓ_{t−1}) + λ_t. This is the statement that the recursion is conditioning; it is a finite-sum identity.
- *Forgetting.* Run the recursion from two real starts a and b over the same λ_1, …, λ_k, with k ≥ 1. The results differ by at most τ^k·|a − b| and by at most Δ·τ^(k−1). The second bound is free of the starts. So a filter restarted k steps back from any prior agrees with the full-history filter within Δ·τ^(k−1) on every observation sequence, and their forecasts f(ℓ_k) of the next state agree within Δ·τ^k.
- *In probabilities and in loss.* With σ the logistic function, |σ(a) − σ(b)| ≤ |a − b|/4, and the Kullback–Leibler divergence from Bernoulli σ(a) to Bernoulli σ(b) is at most (a − b)²/8. So cutting the history to k steps moves the posterior probability by at most Δ·τ^(k−1)/4 and costs at most Δ²·τ^(2(k−1))/8 nats of expected log loss on the state.
- *Check values.* Figure 14.6's chain, p00 = 0.95 and p11 = 0.5, has λ₂ = 0.45, τ ≈ 0.6268, Δ = log 19 ≈ 2.944 and Δ·τ⁹ ≈ 0.0440.

**S25. The rate is sharp, and a zero transition breaks it.**
- Under the constant sequence λ_t = ℓ* − f(ℓ*), the point ℓ* is fixed and the k-step map has derivative f′(ℓ*)^k there, of absolute value τ^k. So τ^k is the exact worst-case Lipschitz constant of the k-step map, and no bound C·ρ^k with ρ < τ holds for all sequences and starts. Data can slow forgetting from the chain's own rate |λ₂| to τ and no further.
- Take p00 = 1, p01 = 0, and p10, p11 in (0, 1). Then f(ℓ) = ℓ + log p11 − log(1 + p10·e^ℓ) and f′(ℓ) = 1/(1 + p10·e^ℓ), which tends to 1 as ℓ → −∞. For every k and every ε > 0 there are two starts and one observation sequence after which the two posterior probabilities σ(ℓ_k) differ by at least 1 − ε. So S24 needs all four transition probabilities positive.

**S26. Lookahead obeys the same two constants.**
- *Conditioning.* The posterior log-odds of X_t given observations 1, …, t + L equal ℓ_t + b_t, where b_{t+L} = 0 and b_s = h(b_{s+1} + λ_{s+1}) for t ≤ s < t + L. State it with path weights as in S24.
- For L ≥ 1, b_t lies in the range interval of h from S23, between log(p10/p00) and log(p11/p01). Lookahead of any length changes the filtered log-odds by an amount in that interval. For Figure 14.6's chain the interval runs from about −0.642 to about 2.303.
- For 1 ≤ L ≤ L′ and every observation sequence, the backward terms for L and for L′ differ by at most Δ·τ^(L−1). The value of waiting beyond L steps decays at the rate at which the past is forgotten.
- The mirror of S25's first bullet holds with h and m*.

**S27. The scalar linear-Gaussian chain: one constant for both.** Conventions: x_{t+1} = a·x_t + w_t and y_t = x_t + v_t, with independent centred Gaussian noises of variances q > 0 and r > 0, and a any real number.
- *Steady state.* The equation Π = a²·Π·r/(Π + r) + q has exactly one positive root Π. Put K = Π/(Π + r), P = (1 − K)·Π and C = a·(1 − K). Π is the predicted variance, P the filtered variance, K the gain.
- *One constant.* a·P/Π = a·r/(Π + r) = C. The left side is the smoother's backward gain; C is the filter's coefficient on its own previous estimate. Also C² = (1 − q/Π)·(1 − K), so |C| < 1 for every a, including |a| ≥ 1.
- *The posterior covariance.* For n ≥ 0 let J be the symmetric tridiagonal matrix on indices 0, …, n with J_tt = 1/r + (1/Π if t = 0, else 1/q) + (a²/q if t < n, else 0) and J_{t,t+1} = −a/q. It is the precision of x_0, …, x_n given y_0, …, y_n when x_0 has prior variance Π, the scalar case of (8.8)–(8.9). Then J is invertible and
  (J⁻¹)_{s,t} = C^|t−s| · S_{n−max(s,t)}, with S_L = P − (Π − P)·Σ_{j=1..L} C^(2j).
- *Reading.* S_L is the variance of a state after L steps of lookahead. The L-th step buys exactly C^(2L)·(Π − P). The limit is S_∞ = P − C²·(Π − P)/(1 − C²), and S_L − S_∞ = C^(2(L+1))·(Π − P)/(1 − C²). The last column gives P·C^k between the present state and the state k steps back, so an observation k steps old has weight K·C^k in the present estimate. Past and future enter through powers of the same C.
- *The Gaussian form,* if Mathlib's Gaussian conditioning makes it workable: J⁻¹ is the conditional covariance in the model above. Otherwise the matrix identity is the statement and the reading stays prose.
- *Edges.* At q = 0 the equation has no positive root when |a| ≤ 1; when |a| > 1 the root is r·(a² − 1) and C = 1/a. For a ≠ 0, |C| < |a|: here data only shortens memory, while in S23 data can lengthen it up to τ. Put that contrast in the report's methods.

## Scope and order

- **Order:** S23, S24, S25, S26, then S27. S23–S26 are one chain. S27 is independent of them. All five are required.
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability and give an instance that meets it. Rational instances for the chain: p00 = p11 = 4/5 gives τ = 3/5 = λ₂; p00 = 9/25 and p11 = 25/169 give τ = 11/21 against |λ₂| = 2079/4225.
- **Placement** in the harness's stages as before; name modules by what they state.
- **For a later brief:** chains with more than two states (Birkhoff's coefficient with Δ the projective diameter of the transition matrix), vector states in S27, forecasts of the next observation as a mixture over the state, and every claim about transition probabilities fitted to recordings.
- **Left alone:** `src/`, `tests/`, `docs/`.

## Done

- S23–S27 proved without `sorry`, each with its witness, or returned with a counterexample and the corrected form proved.
- A report appended to this brief: per statement, the module, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proofs concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads.
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.

## Report (Lean chip, 2026-11-22)

All five statements are proved without `sorry`, each with a witness. No posing was false. Every closed result prints `[propext, Classical.choice, Quot.sound]`: 3 in PathSums, 19 in LogOddsMaps, 25 in FilterForgetting, 15 in Lookahead and 20 in ScalarKalman (counts after the correction below). The meta-CI ledger marks all five files `PROOF-CLOSED`. The build is lint-clean, and the imports are scoped. The modules live in `lean/Enthymemata/HiddenState/`, behind the barrel `Enthymemata/HiddenState.lean`, with a candidate note at `lean/Protolemmata/HiddenState/hidden-state-memory-lemmas.md`.

**Relation to existing modules.** The `MemoryDepth*` family and `CrossingReliability` estimate memory depth from data and price a cue's squared loss; nothing in them assumes a transition law. S23–S27 extend that line: given a fitted law, they supply the forgetting rate that age alone could not. Nothing here repeats or contradicts a statement of theirs.

### Per statement

**S23 — `LogOddsMaps.lean`.** Status: proved.
- **One map for both directions.** f and h are written as one map, `mob A B C D ℓ = log((A + B·e^ℓ)/(C + D·e^ℓ))`, with f = mob p01 p11 p00 p10 (`predict`) and h = mob p10 p11 p00 p01 (`backward`). τ and Δ are `rate` and `diam`. Every bullet is proved for the generic map first and then restated in p00 and p11, with p01 = 1 − p00 and p10 = 1 − p11 built in (`ChainParams`).
- **Changes from the posed form:**
  - The ranges are stated as strict min/max bounds between the two endpoints, because the sign of λ₂ decides their order.
  - "τ is attained" is stated as ∃ d, `HasDerivAt f d ℓ*` ∧ |d| = τ. The critical point is `critical = log(√(AC)/√(BD))`, shown equal to ½·log(p00·p01/(p10·p11)) for f and to ½·log(p00·p10/(p01·p11)) for h.
  - The constant case is `constant_of_secondEigenvalue_eq_zero`.
- **Witnesses:**
  - p00 = p11 = 4/5 gives τ = 3/5 = λ₂, the equality case.
  - p00 = 9/25, p11 = 25/169 gives τ = 11/21 > |λ₂| = 2079/4225.
  - Figure 14.6's chain has Δ = log 19.

**S24 — `PathSums.lean` and `FilterForgetting.lean`.** Status: proved.
- **Conditioning (`log_endMass`).**
  - The prior and the observations are positive site weights `w s : Fin 2 → ℝ`: the prior is `w 0`, and g_s is `w s` for s ≥ 1. A path's weight is the product of its site weights and its transitions, as posed.
  - ℓ₀ and λ_s are the weights' log-odds (`logOdds`).
- **Forgetting:**
  - `abs_filt_sub_le_pow` gives τ^k·|a − b|.
  - `abs_filt_sub_le_diam` gives Δ·τ^k after k + 1 steps; this is the posed Δ·τ^(k−1), reindexed.
  - `restart_forgetting` is the restarted filter. It runs on a shifted evidence sequence through the identity `filt_add`.
  - `abs_forecast_sub_le` gives Δ·τ^k for every k ≥ 0. The case k = 0 follows from the range alone.
- **Probabilities and loss:**
  - `abs_sigmoid_sub_le` uses Mathlib's `Real.sigmoid`.
  - `bernoulliKL p q` is KL(Bern p ‖ Bern q), and `bernoulliKL_sigmoid_le` bounds it.
  - `bernoulliKL_eq_excess_logLoss` proves the "nats of expected log loss" reading: KL equals the excess expected log loss of predicting with q when p is the truth.
  - `restart_sigmoid` and `restart_bernoulliKL` give Δ·τ^k/4 and Δ²·τ^(2k)/8 for a cut to k + 1 steps.
- **Check values (`fig146_check`), as interval bounds:**
  - λ₂ = 0.45 exactly.
  - Δ = log 19, with log 19 ∈ (2.9441, 2.9445).
  - τ = (√19 − 1)/(√19 + 1) ∈ (0.62678, 0.62679).
  - Δ·τ⁹ ∈ (0.0439, 0.0440). The true value is 0.043964.

**S25 — `FilterForgetting.lean`.** Status: proved.
- **The fixed point and its derivative.** Under λ = ℓ* − f(ℓ*) (`sharpLam`), ℓ* is fixed (`filt_sharp_fixed`). The k-step map has derivative d^k at ℓ*, with |d| = τ (`filt_sharp_hasDerivAt`).
- **Sharpness.** It is formalized for 0 ≤ ρ < τ; a negative ρ makes C·ρ^k change sign and is no rate.
  - `rate_sharp` produces one pair of starts that beats C·ρ^k at some k, for every C.
  - `no_faster_lipschitz` refutes the Lipschitz bound C·ρ^k·|a − b|.
  - `no_faster_bound` refutes the start-free bound C·ρ^k on runs of k + 1 steps, the range of `abs_filt_sub_le_diam`.
  - At ρ = τ that start-free bound holds with C = Δ (`succ_bound_at_rate`), so the refutation is sharp.
  - Witness: `no_faster_bound_witness`.
- **The zero transition.** p10 = 1 − p11 by the row convention.
  - `predict_zeroTransition` gives the formula, `hasDerivAt_predict_zeroTransition` gives f′ = 1/(1 + p10·e^ℓ), and `tendsto_deriv_zeroTransition` gives the limit 1.
  - `zeroTransition_no_forgetting` gives, for every k and ε > 0, starts a and b and a constant sequence with |σ(ℓ_k^a) − σ(ℓ_k^b)| ≥ 1 − ε.
- **Witnesses:**
  - p00 = p11 = 4/5 with ρ = 1/2 < 3/5.
  - p11 = 1/2 with k = 10 and ε = 1/100.

**S26 — `Lookahead.lean`.** Status: proved.
- **The backward term.** `backTerm lam b t L` carries a general terminal value b; lookahead is the case b = 0.
- **Conditioning (`log_smoothMass`).** `smoothMass` sums the path weights through sites 0, …, t + L with state j at site t, and its log-odds are ℓ_t + b_t.
- **The range.** `backTerm_mem_Icc` places b_t in the closed range of h in all cases; `backTerm_mem_range` makes it strict when λ₂ ≠ 0.
- **Figure 14.6's interval (`fig146_lookahead_interval`):** log(10/19) ∈ (−0.6422, −0.6418) and log 10 ∈ (2.3024, 2.3027).
- **The gain of waiting (`abs_lookahead_sub_le`).** It is stated for L + 1 ≤ L′ + 1, the posed 1 ≤ L ≤ L′ reindexed.
- **The mirror of S25, over terminal values,** with m* (`mStar`), λ = m* − h(m*) (`backLam`) and b* = h(m*) (`bStar`): `back_sharp_fixed`, `back_sharp_hasDerivAt`, `back_rate_sharp`, `no_faster_back_bound` and `no_faster_back_lipschitz`.
  - `no_faster_back_bound` is stated on backward terms of L + 1 steps, the range of `abs_backTerm_sub_le_diam`.
  - At ρ = τ that bound holds with C = Δ (`back_succ_bound_at_rate`).
- **Beyond the posing:** `lookahead_gain_sharp`. For 0 ≤ ρ < τ and every C there are an L and an evidence sequence on which one more step of lookahead moves b₀ by more than C·ρ^L. So the gain of waiting itself decays at rate exactly τ.

**S27 — `ScalarKalman.lean`.** Status: proved. In Lean Π is written `pv`.
- **The steady state.**
  - `existsUnique_steady` proves exactly one positive root, given in closed form by `steadyVar`.
  - The definitions are K = `gain`, P = `filtVar` and C = `coef`.
  - `coef_eq`, `coef_sq` and `abs_coef_lt_one` prove the "one constant" bullet.
- **The posterior covariance.**
  - `precision` is J, and its entries match the posing (`precisionEntry_diag`, `precisionEntry_succ`, `precisionEntry_symm`).
  - `postCov` is X, with C^|t−s| written as C^(max − min) over ℕ.
  - `precision_mul_postCov` proves J·X = 1; `inv_precision` and `isUnit_precision` follow.
- **The Gaussian form (added 2026-11-23).** It is proved in `lean/Enthymemata/HiddenState/GaussianConditioning.lean`, which the `HiddenState` barrel imports. Its 15 closed results, shared with S35, print the standard axioms.
  - `ChainModel` is the model: x_{t+1} = a·x_t + w_t and y_t = x_t + v_t on steps 0, …, n, with x_0 ~ N(0, Π), w_t ~ N(0, q) and v_t ~ N(0, r), and the 2n + 2 inputs independent.
  - `ChainModel.condCov`: at the steady state, E[(x_s − E[x_s | y])(x_t − E[x_t | y]) | y] = (J⁻¹)_{st} almost surely, where y is the σ-algebra of y_0, …, y_n.
  - `ChainModel.condExp_x`: E[x_s | y] = Σ_u (J⁻¹)_{su}·y_u/r.
  - **Changes from the posed form.**
    - x_0 is centred; the posing leaves its mean open, and a prior mean shifts E[x | y] but not the conditional covariance.
    - Random variables are measurable functions.
    - The statement is at the steady state Π, the posing's own prior variance, where J⁻¹ = X is already known.
  - **Witness.** `chainModel_witness` builds the model for every n at a = 1, q = 1, r = 2, Π = 2, on the product of the inputs' laws. `chainModel_witness_condCov` gives the conditional covariance there.
- **Readings:**
  - `lookVar_sub_succ`: step L buys C^(2L)·(Π − P).
  - `lookVar_sub_limit` and `tendsto_lookVar`: S_L − S_∞ = C^(2(L+1))·(Π − P)/(1 − C²).
  - `postCov_last_row`: the last row is P·C^k.
  - `observation_weight`: (J⁻¹)_{n,n−k}/r = K·C^k.
- **Edges:**
  - `no_positive_root_of_q_zero`.
  - `root_of_q_zero` adds that r·(a² − 1) is the only positive root, beyond the posing.
  - `abs_coef_lt_abs` holds for every Π > 0, steady or not; the posing implied only the steady state.
- **Witnesses:**
  - a = 1, q = 1, r = 2 gives Π = 2, K = 1/2, P = 1 and C = 1/2, a unit-root chain with |C| < 1. `inv_precision_witness` instantiates the inverse for every n.
  - a = 2, q = 0 gives C = 1/2.

### Correction after review

The coordinating session's review of 02946ef found two faults, both now fixed.

- **A stale build.** After FilterForgetting, Lookahead and the barrel had been built, I added three `#print axioms` lines to the end of `PathSums.lean`. The edit changed no declaration, but the committed PathSums and its two dependents had not been compiled as committed, and `lake build Enthymemata.HiddenState --no-build` failed on PathSums. HiddenState has now been rebuilt from the committed sources. `--no-build` exits 0, all five modules print only the standard axioms, and meta-CI passes.
- **Two vacuous wrappers.** As committed, `no_faster_bound` and `no_faster_back_bound` quantified over every k (or L) including 0. There the gap is |a − b|, which no constant bounds, so both held for every ρ, including ρ ≥ τ, and said nothing about sharpness.
  - Both are now stated on the posed bound's own range: runs of k + 1 steps against C·ρ^k, as in `abs_filt_sub_le_diam`, and backward terms of L + 1 steps, as in `abs_backTerm_sub_le_diam`.
  - Both are proved from `rate_sharp` and `back_rate_sharp`.
  - Each restated form is false at ρ = τ: `succ_bound_at_rate` and `back_succ_bound_at_rate` give the bound with C = Δ.
  - The Lipschitz forms and `lookahead_gain_sharp` were already genuine and are unchanged.

### Methods

**One Möbius map and its contraction.** Write u = e^ℓ, so mob is ℓ ↦ log of a linear-fractional function of u.
- **The derivative.** The quotient rule gives mob′(ℓ) = (BC − AD)·u/((A + Bu)(C + Du)).
- **The bound.** Everything rests on the identity (A + Bu)(C + Du) − (√(BC) + √(AD))²·u = (√(AC) − √(BD)·u)². It uses √(BC)·√(AD) = √(AC)·√(BD), and Lean closes it with `linear_combination` over the four square-root squares.
  - Since BC − AD = (√(BC) − √(AD))(√(BC) + √(AD)), it gives |mob′| ≤ τ.
  - Equality holds exactly at u* = √(AC)/√(BD), which is ℓ*.
- **The Lipschitz bound.** The one-dimensional mean value theorem (`Convex.norm_image_sub_le_of_norm_hasDerivWithin_le`) turns the derivative bound into |mob a − mob b| ≤ τ·|a − b|.
- **The range.** The differences (A + Bu)/(C + Du) − A/C = u(BC − AD)/(C(C + Du)) and B/D − (A + Bu)/(C + Du) = (BC − AD)/(D(C + Du)) carry the sign of BC − AD. So mob lies strictly between log(A/C) and log(B/D), an interval of length |log(BC/(AD))| = Δ.
- **τ = tanh(Δ/4).** With s = √(BC) and t = √(AD), Δ/4 = |log(s/t)|/2, and tanh y = (e^{2y} − 1)/(e^{2y} + 1). Hence τ = |s − t|/(s + t) < 1.
- **|λ₂| ≤ τ.** For the chain A + C = B + D = 1. Cauchy–Schwarz in the form (√B√C + √A√D)² + (√B√A − √D√C)² = (B + D)(A + C) = 1 gives (s + t)² ≤ 1, hence |λ₂| = |s − t|(s + t) ≤ |s − t|/(s + t) = τ.
  - Equality, apart from λ₂ = 0, forces √(BA) = √(DC). With the row sums, B(1 − C) = (1 − B)C, so B = C: p11 = p00.
  - At the stationary log-odds u = A/D, A + B·u = u and C + D·u = 1, so mob′ = λ₂.

**Path sums are matrix products.** For any finite state space and any commutative semiring, write the path weight as ∏_s w_s(x_s) · ∏_s M_{s+1}(x_s, x_{s+1}).
- **The forward identity.** Summed against v(x_n), the path weight equals Σ_j α_n(j)·v(j). Here α_0 = w_0 and α_{s+1}(j) = (Σ_i α_s(i)·M_{s+1}(i, j))·w_{s+1}(j).
  - The proof is an induction on n. It splits the first state off through `Fin.consEquiv`, folds the first step into a new first site weight, and shifts the step index (`shiftW`).
- **The meeting identity.** Σ_j α_{t+L}(j)·v(j) = Σ_i α_t(i)·β_{t,L}(i), where β_{t,L+1}(i) = Σ_j M_{t+1}(i, j)·w_{t+1}(j)·β_{t+1,L}(j). It follows by induction on L.
- **Marginals.** Multiplying site t's weight by c multiplies every path weight by c(x_t). This marking leaves α unchanged below t and β unchanged above t. The smoothing marginal is therefore α_t(j)·β_{t,L}(j).
- **Conditioning steps.**
  - Forward: dividing numerator and denominator of α_{t+1}(1)/α_{t+1}(0) by α_t(0) leaves (p01 + p11·e^ℓ)/(p00 + p10·e^ℓ) times g(1)/g(0), so ℓ_{t+1} = f(ℓ_t) + λ_{t+1}.
  - Backward: β_s(1)/β_s(0) = (p10 + p11·e^m)/(p00 + p01·e^m) with e^m = (β_{s+1}(1)·g(1))/(β_{s+1}(0)·g(0)), so b_s = h(b_{s+1} + λ_{s+1}).

**Forgetting, restarts and loss.**
- **Forgetting.** The evidence cancels in the difference of two runs, so k contractions give τ^k·|a − b|. Bounding the first step by the range instead gives Δ·τ^(k−1), free of the starts.
- **Restarts.** A restart is a second start on the shifted sequence, by filt(m + k) = filt_{shift m}(filt(m), k).
- **The logistic bound.** σ′ = σ(1 − σ) = 1/4 − (σ − 1/2)² ≤ 1/4.
- **KL as a Bregman divergence.** With the softplus A(θ) = log(1 + e^θ), log σ(θ) = θ − A(θ) and log(1 − σ(θ)) = −A(θ). Hence KL(σ(a) ‖ σ(b)) = A(b) − A(a) − σ(a)(b − a), the Bregman divergence of A.
- **The (a − b)²/8 bound.** Set D(y) = A(y) − A(a) − σ(a)(y − a) − (y − a)²/8. Then D(a) = 0 and D′(y) = σ(y) − σ(a) − (y − a)/4. The 1/4-Lipschitz bound makes D′ ≤ 0 right of a and D′ ≥ 0 left of a. The mean value theorem on [a, b] or [b, a] then gives D(b) ≤ 0.
- **Numerics.** Mathlib's bounds 0.6931471803 < log 2 < 0.6931471808 carry everything. The integer inequalities used are:
  - 2^1699 < 19^400 and 19^125 < 2^531 for log 19;
  - 2^13287 < 10^4000 and 10^500 < 2^1661 for log 10;
  - 2^25·10^27 < 19^27 and 19^68 < 2^63·10^68 for log 1.9.

  `norm_num` decides them, with the exponentiation threshold raised for the larger exponents.
  - The rational bounds 4.3588 < √19 < 4.3589 bound τ = (√19 − 1)/(√19 + 1), and monotonicity of x⁹ bounds Δ·τ⁹.

**Sharpness and its mirror.**
- **The shifted map.** F(ℓ) = f(ℓ) + ℓ* − f(ℓ*) fixes ℓ*, and |F′(ℓ*)| = τ. The chain rule at a fixed point (`HasDerivAt.iterate`) gives the k-step derivative (F′(ℓ*))^k.
- **A uniform lower bound.**
  - mob′ is continuous, so for ρ' = (ρ + τ)/2 there is a δ-ball around ℓ* on which |mob′| > ρ'. On that ball the mean value theorem gives |F(x) − F(y)| ≥ ρ'·|x − y|.
  - F maps the ball into itself: |F(x) − ℓ*| = |f(x) − f(ℓ*)| ≤ τ·|x − ℓ*|.
  - By induction, |F^k(ℓ* + δ) − F^k(ℓ* − δ)| ≥ 2δ·ρ'^k.
  - Finally C·ρ^k = C·(ρ/ρ')^k·ρ'^k, and (ρ/ρ')^k → 0.
- **The start-free form on k + 1 steps** reduces to `rate_sharp`.
  - First raise ρ to ρ₁ = max(ρ, τ/2) > 0; a bound with ρ implies one with ρ₁, since the constant is non-negative.
  - Then fold the first step into the constant: a bound C·ρ₁^k on runs of k + 1 steps gives |run_k(a) − run_k(b)| ≤ max(|a − b|, C/ρ₁)·ρ₁^k for every k, including k = 0.
  - That contradicts `rate_sharp` at the constant max(|a − b|, C/ρ₁).
  - The backward form is the same argument through `back_rate_sharp`.
- **The mirror.** The backward map G(z) = h(z + c), with c = m* − h(m*), is conjugate to the forward map by T(z) = z + c: G^k(z) + c = F_h^k(z + c), where F_h(y) = h(y) + c. The same lower bound therefore holds around b* = h(m*).
- **Sharpness of the gain itself.** Perturb only the farthest evidence, so the two lookahead terms are G^L(0) and G^L(z), with z = h(y₀) ≠ 0.
  - Such a y₀ exists because h is injective when λ₂ ≠ 0: the Möbius cross-difference (BC − AD)(u − v) vanishes only at u = v. λ₂ ≠ 0 follows from τ > ρ ≥ 0.
  - After j steps both terms are within δ of b*, because |G^j x − b*| ≤ τ^j·|x − b*|.
  - κ = |G^j(0) − G^j(z)| > 0 by injectivity, and the expansion gives a gain ≥ κ·ρ'^n at L = j + n.
- **The zero transition.** State 0 is absorbing, f(ℓ) = ℓ + log p11 − log(1 + p10·e^ℓ) ≤ ℓ, and f(ℓ) ≥ log p11 − log(1 + p10) for ℓ ≥ 0.
  - Constant evidence Λ = M − log(p11/(1 + p10)) keeps the run from b = M above M.
  - The start a = −M − kΛ stays below a + kΛ = −M.
  - The bounds σ(x) ≤ e^x and σ(x) ≥ 1 − e^{−x}, with e^{−M} ≤ ε/2, give a gap ≥ 1 − ε.

**The scalar Kalman chain.**
- **The steady state.** For Π > 0, the fixed-point equation is equivalent to Π² + (r − a²r − q)Π − qr = 0.
  - The constant term is −qr < 0, so the product of the roots is negative and exactly one root is positive.
  - Uniqueness in Lean: two positive roots x ≠ y would give x + y = −b and then xy = −qr < 0.
- **Three relations.** Every identity used below follows from 1/P = 1/r + 1/Π, Π = a²P + q and C = aP/Π:
  - aC = 1 − q/Π;
  - d₀C = a/q for the first diagonal d₀ = 1/r + 1/Π + a²/q;
  - dC = a/q + (a/q)C² for the interior diagonal d = 1/r + 1/q + a²/q.

  C² = (1 − q/Π)(1 − K) then follows. Both factors lie in [0, 1), and the second is strictly below 1, so |C| < 1 for every a.
- **J·X = I.** A tridiagonal row meets a column in three terms, d_s·X_{s,t} − (a/q)(X_{s−1,t} + X_{s+1,t}), with boundary terms dropped.
  - Above the diagonal the three terms share the factor C^e·S_{n−t}, and the remainder is the row's identity (d₀C − a/q, or dC − a/q − (a/q)C²).
  - Below the diagonal, write S_{m+1} = S_m − (Π − P)·C^(2m+2) and S_{m−1} = S_m + (Π − P)·C^(2m). The (Π − P) terms cancel, and again only the row identity remains. The last row also needs CΠ = aP.
  - On the diagonal, W(m) = d₀·S_{m+1} − (a/q)·C·S_m and V(m) = d·S_{m+1} − (a/q)·C·(S_{m+1} + S_m) are constant in m: each step reduces to a row identity times (Π − P)·C^(2m+3). Their base values are 1.
  - The corner gives P(1/r + 1/q − (a/q)C) = P/r + P/Π = 1.
  - A right inverse of a square matrix is its inverse (`Matrix.inv_eq_right_inv`).
- **Readings.**
  - S_L − S_∞ follows by induction, and the limit from C^(2L) → 0.
  - The last row is P·C^k, and P/r = K turns it into the weight K·C^k, which matches the steady-state filter x̂_t = C·x̂_{t−1} + K·y_t.
- **The Gaussian form.** The inputs Z = (x_0, w_0, …, w_{n−1}, v_0, …, v_n) are independent centred Gaussians with variances (Π, q, …, q, r, …, r).
  - **Linear combinations.** Every variable below is a combination Σ c_i·Z_i, and cov(Σ αZ, Σ βZ) = Σ α_i·β_i·d_i. By the recursion, x_s has coefficient a^{s−k} on each state input k ≤ s.
  - **Q.** Put Q_i = e_i/d_i − (a/q)·e_{i+1} − v_i/r, with e_0 = x_0 and e_k = w_{k−1} = x_k − a·x_{k−1}. The tridiagonal row identity gives Q = Jx − y/r pointwise.
  - **Q is uncorrelated with y.** cov(Q_i, y_u) = a^{u−i}·[i ≤ u] − a·a^{u−i−1}·[i < u] − [i = u] = 0.
  - **The residual.** ξ = J⁻¹Q = x − J⁻¹y/r, using J⁻¹J = I, so ξ is uncorrelated with y. (ξ, y) is Gaussian as a linear image of Z, so ξ is independent of y (`HasGaussianLaw.indepFun_of_covariance_eval`).
  - **Its covariance** needs no second identity: cov(ξ_s, ξ_t) = cov(ξ_s, y_t − v_t) = −cov(ξ_s, v_t) = (J⁻¹)_{st}, since ξ_s carries −(J⁻¹)_{st}/r on v_t.
  - **Conditioning.** E[x_s | y] = E[ξ_s | y] + (J⁻¹y)_s/r = (J⁻¹y)_s/r. This holds because ξ_s is centred and independent of σ(y) (`condExp_indep_eq`), and (J⁻¹y)/r is σ(y)-measurable. So x_s − E[x_s | y] = ξ_s almost surely, and E[ξ_s·ξ_t | y] = E[ξ_s·ξ_t] = (J⁻¹)_{st}.
  - **The witness** realizes the inputs as the coordinates of a product of Gaussian laws, whose coordinates are independent (`iIndepFun_pi`).
- **The contrast with S23.** In the Gaussian chain C = a·r/(Π + r), so |C| < |a| for any positive Π: observations only shorten the memory the dynamics carry, and even an unstable a gives a stable filter, |C| < 1. In the two-state chain the forgetting rate under data ranges up to τ ≥ |λ₂|, and S25 shows τ is attained. There, observations can lengthen memory beyond the chain's own rate |λ₂|, up to tanh(Δ/4), and no further.
