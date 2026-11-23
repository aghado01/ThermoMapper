# 6. Does a stated continuation probability agree with the held-back audio?

Use one eligible crossing selected by visible data. Define \(B_t=\mathbf1\{R_tY_t>0\}\), counting zero contrast as disagreement. Issue \(p_t\in[0,1]\) for that event before hearing the held-back band. This question applies to any teacher that issues an observable probability, including a GP or a posterior average over unlabeled partitions. A point prediction alone does not specify \(p_t\).

1. Under \(\Pr(B_t=1\mid\mathcal F_t^-)=p_t\), introduce a uniform \(U_t\) independent of the pre-outcome information and the outcome jointly. Take \(V_t=(1-p_t)U_t\) on failure and \(V_t=1-p_t+p_t U_t\) on success. Prove the conditional uniform law, including \(p_t=0,1\). At each new step let the past include earlier outcomes and jitters. Derive the joint product-uniform law at every finite horizon by conditional iteration. Exhibit the measurable prefix map required by the repository theorem.
2. Apply §M-2's `ville` with nonnegative bets on past transformed values whose uniform integrals are at most one. At threshold \(1/\delta\) the single-run false-alarm probability is at most \(\delta\). Reuse the one-step weighted interval calculation in `sum_mul_wPitCdf` where convenient. The new work connects an issued, potentially changing forecast to that theorem's joint-law premise. [Lean declarations](../../../../../lean/Enthymemata/ConformalValidity.lean) · [Randomized predictive transforms](https://arxiv.org/abs/1106.1638)
3. On independent crossings with true agreement \(13/25\) and a constant forecast \(9/10\), prove \(\Pr(V_t\le1/10)=12/25\). The observed agreement bits and transformed scores each form an exchangeable stream in this control. Their ordering can pass an exchangeability test while the transformed values put too much mass in the lowest tenth.

**Acceptance.** Return the conditional and prefix laws, the instantiated anytime conclusion, and the exact stationary control. State which features the forecast may read and which inputs the chosen betting theorem permits. Compare the null with the [conversation-rank alarm](../conformal-audio/05-conversation-alarm-brief.md).

## Report (Lean chip, 2026-11-23)

All three parts are proved without `sorry`, each with a witness. No posing was false.

**Module.** `lean/Enthymemata/TimeFrequency/ContinuationForecast.lean`, namespace `TimeFrequency.Crossing`. It imports `ConformalValidity` for `Conformal.ville`, `Conformal.clamp_add` and `Conformal.mul_unitClamp_div`. The TimeFrequency barrel imports it.

**Checks.** Every closed result prints `[propext, Classical.choice, Quot.sound]` (8 results). The module builds without a warning from the committed sources, and meta-CI marks it `PROOF-CLOSED`.

### Per part
- **Conventions.**
  - `unif` is Lebesgue measure on [0, 1].
  - `pitValue p b u` is the randomized transform: (1 − p)u on disagreement, 1 − p + pu on agreement.
  - The agreement indicator `agree` counts B = 1{RY > 0}, so zero contrast counts as disagreement upstream.
  - The information at step t is a σ-algebra ℋₜ. "P(B = 1 | ℋₜ) = pₜ" is the conditional expectation of `agree B` given ℋₜ, equal to pₜ almost surely.
- **Part 1, the conditional law.** `pit_cond_uniform` gives P(A ∩ {V ≤ x}) = P(A)·clamp(x) for every A ∈ ℋ, under three hypotheses:
  - p is ℋ-measurable with values in [0, 1], p = 0 and p = 1 included;
  - P(B = 1 | ℋ) = p;
  - U is uniform and independent of ℋ ⊔ σ(B), that is, of the pre-outcome information and the outcome jointly.

  `pit_cond_law` extends it from half-lines to Borel sets.
- **Part 1, the prefix law.** `ForecastProcess` collects the hypotheses at every step, together with `past`: each earlier transformed value Vₛ, s < t, is ℋₜ-measurable. Earlier outcomes and jitters may enter ℋₜ freely.
  - `pit_joint_uniform`: the prefix map ω ↦ (V₀, …, V_{n−1}) has the product uniform law at every horizon n.
  - `measurable_pitSeq`: the prefix map is measurable.

  These are exactly the premises `hp` and `hlaw` of `Conformal.ville`.
- **Part 2.** `forecast_ville` gives P(∃ n, capital ≥ 1/δ) ≤ δ:
  - the bets fₙ are nonnegative, measurable in (past values, current value), and integrate to at most one under `unif`;
  - `Conformal.capital` is the product of the bets on the past transformed values.
- **What the forecast may read.** pₜ must be ℋₜ-measurable. ℋₜ may hold the visible input, the earlier outcomes, the earlier jitters and the earlier transformed values. It may not hold the current outcome Bₜ or the current jitter Uₜ, which must be independent of ℋₜ ⊔ σ(Bₜ).
- **What the betting theorem permits.** Each bet reads only the earlier transformed values (the history argument of fₙ). This is the input the joint-law premise covers. A bet that read the raw outcomes or the forecasts directly would need a different theorem.
- **Part 3.** `lowest_tenth`: with P(B = 1) = 13/25, a uniform jitter independent of B, and the constant forecast 9/10, P(V ≤ 1/10) = 12/25.
  - Only disagreements reach [0, 1/10]: V = U/10 there.
  - An agreement gives V = 1/10 + 9U/10, which is ≤ 1/10 only at U = 0.
- **Exchangeability in the control.** On independent crossings the agreement bits are i.i.d. Bernoulli(13/25), and the transformed values are i.i.d. too: each Vₜ is a fixed function of (Bₜ, Uₜ), and the pairs are i.i.d. Both streams are exchangeable, so a test of exchangeability on their ordering has no power here. Uniformity fails: the lowest tenth holds 12/25 of the mass instead of 1/10. This is prose: i.i.d. implies exchangeable is standard and is not restated in Lean.
- **Comparison with the conversation-rank alarm.** That alarm's null is exchangeability of whole conversations. A rank of the new conversation among the calibration ones is uniform under it, whatever the forecast. Here the null is calibration of an issued, possibly changing forecast given the information it was issued from. The randomized transform is uniform under that null, and the anytime alarm tests it. The control is a calibration failure that leaves exchangeability intact: the rank alarm cannot see it, and the PIT alarm can.
- **Witnesses.**
  - `forecast_witness` meets every hypothesis of `ForecastProcess`, the nontrivial `past` included, so the joint law and the alarm are not vacuous. It uses ℕ → ℝ with independent uniform coordinates w, the agreement Bₜ = 1{w₂ₜ ≤ 13/25}, the jitter Uₜ = w₂ₜ₊₁, the constant forecast 13/25 and ℋₜ = σ(wᵢ : i < 2t).
  - `lowest_tenth_witness`: the product Bernoulli(13/25) ⊗ `unif` on Bool × ℝ meets the hypotheses of the control.
- **Trivial cases.**
  - At p = 0 the transform is U on disagreement, and agreement has conditional probability 0.
  - At p = 1 the transform is U on agreement.
  - `one_step` covers both endpoints.

### Methods

**One step.**
- Given p, the transform maps a uniform U affinely: onto [0, 1 − p] on disagreement, and onto [1 − p, 1] on agreement.
- Its CDF at x is clamp(x/(1 − p)) on disagreement and clamp((x − (1 − p))/p) on agreement, for p ∈ (0, 1).
- Weighted by the conditional probabilities 1 − p and p: (1 − p)·clamp(x/(1 − p)) = max(0, min(1 − p, x)) and p·clamp((x − 1 + p)/p) = max(0, min(p, x − (1 − p))).
- Their sum is max(0, min(1, x)) = clamp(x). This is §M-2's weighted interval calculation, `Conformal.clamp_add` with Q = 1 − p and b = p.
- At p = 0 and p = 1 one term carries all the weight and is itself clamp(x).

**The conditional law.**
- Fix A ∈ ℋ. The vector W = (p, B, 1_A) is ℋ ⊔ σ(B)-measurable, so U is independent of W, and the law of (W, U) is the product law(W) ⊗ unif.
- The event A ∩ {V ≤ x} is a measurable set of (W, U). Its probability is ∫ 1_A·G(p, B) dP, with G(q, β) = unif{v : pitValue(q, β, v) ≤ x} the section measure, measurable in q.
- Splitting on B: ∫ 1_A G(p, B) = ∫ 1_A G(p, 1)·1{B=1} + ∫ 1_A G(p, 0)·(1 − 1{B=1}).
- Calibration enters through the tower property and pulling out the bounded ℋ-measurable weight: ∫ g·1{B=1} = ∫ g·𝔼[1{B=1} | ℋ] = ∫ g·p.
- The integrand becomes 1_A·(pG(p, 1) + (1 − p)G(p, 0)) = 1_A·clamp(x) by the one-step identity.
- From half-lines to Borel sets: the finite measures S ↦ P(A ∩ {V ∈ S}) and P(A)·unif(S) agree on every (−∞, x], so they are equal.

**The prefix law.**
- By induction on n, P(⋂_{i<n} {Vᵢ ∈ Sᵢ}) = ∏_{i<n} unif(Sᵢ). The prefix event is in ℋₙ because the earlier transformed values are, so the conditional law at step n factors off the last coordinate.
- Boxes generate the product σ-algebra, so `Measure.pi_eq` identifies the prefix law with the product uniform law. Ville's theorem then applies verbatim.

**The witness.**
- Coordinates of an infinite product are independent, so σ-algebras generated by disjoint index sets are independent.
- The agreement bit reads coordinate 2t, which is independent of the coordinates below 2t. Its conditional expectation is therefore its mean, unif[0, 13/25] = 13/25.
- The jitter reads coordinate 2t + 1, which is independent of the coordinates up to 2t, and those carry ℋₜ and Bₜ.
- The earlier transformed values read coordinates below 2t.

**The control.**
- By independence the law of (B, U) is a product, so P(V ≤ 1/10) = P(B = 0)·unif{U/10 ≤ 1/10} + P(B = 1)·unif{1/10 + 9U/10 ≤ 1/10} = 12/25·1 + 13/25·0.
