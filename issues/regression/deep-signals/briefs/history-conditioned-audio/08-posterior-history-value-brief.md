# 8. What is the value of hearing one more crossing before choosing a history weight?

Fix an acoustic gap \(\Delta\) and let \(Z=RY\). For the predictions \(0\) and \(sR\), the expected gain from using history is \(2s a_\Delta-s^2\), where \(a_\Delta=\mathbb E[Z\mid\Delta]\). Thus \(a_\Delta\) is the unconstrained optimal coefficient, and a deployed \(s>0\) helps when \(a_\Delta>s/2\). This target is observable after unmasking. With varying contrast magnitudes, sign agreement alone cannot determine it. [Reliability and forgetting](03-reliability-and-forgetting-brief.md)

1. Start with \(Z\in\{-1,1\}\) in the fixed-gap population. Give a predictive model initial mean \(a_0\in[-1,1]\) and evidence weight \(\kappa>0\). At time \(n\), issue probability \((1+a_n)/2\) for \(Z_{n+1}=1\). After observing it, set \(a_{n+1}=((\kappa+n)a_n+Z_{n+1})/(\kappa+n+1)\). Construct the prefix laws from those probabilities. Under this law prove \(a_n\) is a bounded martingale and \(a_n=(\kappa a_0+\sum_{i=1}^n Z_i)/(\kappa+n)\). This is an explicit choice of predictive update.
2. Prove a decision consequence. Compare \(\kappa=5\) and \(50\) with \(a_0=1/25\), so both teachers issue \(13/25\) today. After hearing one more crossing, choose either \(s=1/5\) or zero for a **subsequent** crossing. Before observing anything further, zero is optimal among these two actions. With \(\kappa=5\) a positive observation moves the mean to \(1/5\) and a negative one to \(-2/15\). With \(\kappa=50\) even a positive observation moves it only to \(1/17\). Prove that the ex ante value of adapting once, measured in held-back squared-loss units against the best fixed choice, is \(13/625\) for the first update and zero for the second.
3. To claim a martingale posterior, realize the coherent law on infinite binary sequences and identify its target. Use bounded martingale convergence and the running-sum identity to show \(a_n\) and the empirical mean of \(Z\) have the same almost-sure limit \(A_\infty\), with \(\mathbb E[A_\infty\mid\mathcal F_n]=a_n\). The conditional law of \(A_\infty\) is the model's posterior for the long-run signed alignment at that gap. Report the finite decision theorem independently if the infinite-law construction remains open. [Fong, Holmes & Walker](https://arxiv.org/abs/2103.15671)

**Acceptance.** Return the two predictive laws, their common first forecast, and their distinct optimal next decisions and expected gains. Identify which results are finite and which require the limiting law. A discounting rule or a claim about a drifting real speaker requires a specified replacement update and a target appropriate to that regime.

## Report (Lean chip, 2026-11-23)

Parts 1 and 2 are proved without `sorry`, with their numbers checked. Part 3, the law on infinite sequences, is returned open as the slice allows. No posing was false.

**Module.** `lean/Enthymemata/TimeFrequency/PosteriorHistoryValue.lean`, namespace `TimeFrequency.Crossing`. It needs only Mathlib, and the TimeFrequency barrel imports it.

**Checks.** Every closed result prints `[propext, Classical.choice, Quot.sound]` (9 results). The module builds without a warning from the committed sources, and meta-CI marks it `PROOF-CLOSED`.

### Per part
- **Part 1, finite.**
  - `postMean κ a₀ z n` is the posed update, with Z_{n+1} the sequence entry `z n`.
  - `postMean_closed`: aₙ = (κa₀ + Σ_{i<n} Zᵢ)/(κ + n). `postMean_mem`: aₙ ∈ [−1, 1] when a₀ and the signs are.
  - `prefixLaw κ a₀ n b` is the law of the first n agreement bits, built from the issued probabilities: the product of (1 + Zᵢaᵢ)/2.
  - `prefixLaw_nonneg`, `prefixLaw_snoc` (consistency: the law of n + 1 extends the law of n by the issued probability of the last sign) and `sum_prefixLaw` (mass one) make it a coherent family of prefix laws.
  - `martingale_step` and `martingale_prefix`: averaging a_{n+1} against the law of the next sign given the first n gives aₙ. This is the martingale property, and aₙ is bounded by `postMean_mem`.
  - This is the explicit predictive update chosen in the slice.
- **Part 2, finite.** `decision_values` gives each of the posed numbers:
  - at a₀ = 1/25 both teachers issue (1 + a₀)/2 = 13/25;
  - before the next crossing, the gain of s = 1/5 is −3/125 < 0, so zero is the better of the two actions;
  - one crossing moves κ = 5 to 1/5 (agreement) or −2/15 (disagreement), and κ = 50 to 1/17 or 1/51.
  - At κ = 5 the posterior gain of s = 1/5 is 1/25 > 0 after agreement and negative after disagreement. At κ = 50 it is negative either way.
  - `adaptValue` is the ex ante value of adapting once against the best fixed choice: 𝔼[max(0, gain after one crossing)] − max(0, gain now), in held-back squared-loss units. It is 13/625 = (13/25)·(1/25) for κ = 5 and 0 for κ = 50.
  - `nextGain_eq` identifies the gain 2sa − s² as the expected paired gain when 𝔼[Z] = a.
- **The two predictive laws.** They share the first forecast 13/25. They differ after one crossing: κ = 5 adapts to s = 1/5 after an agreement, and κ = 50 stays at zero. Their expected gains from adapting once are 13/625 and 0.
- **Part 3, open.** Three steps are missing:
  1. Realize the coherent law on {−1, 1}^ℕ from the prefix laws: Ionescu-Tulcea, or Kolmogorov extension of `prefixLaw`. Mathlib's `ProbabilityTheory.Kernel.traj` is the likely route.
  2. Apply Doob's convergence theorem to the bounded martingale aₙ under that law, to get A_∞.
  3. Pass to the limit in the running-sum identity: the empirical mean (Σ Zᵢ)/n − aₙ = O(1/n), so both have the limit A_∞. Then 𝔼[A_∞ | 𝓕ₙ] = aₙ by uniform integrability.

  Steps 2 and 3 are routine once step 1 exists. Step 1 is the cost. The finite decision theorem above does not depend on it.
- **Finite versus limiting.**
  - Finite: the closed form, the bounds, the prefix laws, the martingale property at every finite horizon, and the decision values.
  - Need the limiting law: the existence of A_∞, its identification with the limiting empirical mean, and its reading as the posterior of the long-run signed alignment.
- **Trivial cases.**
  - κ → ∞ freezes aₙ at a₀; at κ = 50 one crossing moves it by at most 1/51.
  - a₀ = ±1 with agreeing signs keeps aₙ = ±1.
  - At s = 0 the gain is zero for every a.

### Methods

**Closed form.** By induction, (κ + n + 1)a_{n+1} = (κ + n)aₙ + Z_{n+1} = κa₀ + Σ_{i≤n} Zᵢ. Since each |Zᵢ| ≤ 1 and |a₀| ≤ 1, the numerator lies in [−(κ + n), κ + n], so aₙ ∈ [−1, 1].

**Prefix laws.**
- The law of the first n bits is ∏_{i<n} (1 + Zᵢaᵢ)/2, where aᵢ reads only Z₁, …, Z_{i−1}. Appending a bit multiplies by (1 ± aₙ)/2, whose two values sum to 1. That gives consistency, and mass one by induction over the split of (Fin (n + 1) → Bool) into a last bit and an initial tuple.
- The martingale step is the identity ((1 + a)/2)·((κ + n)a + 1)/(κ + n + 1) + ((1 − a)/2)·((κ + n)a − 1)/(κ + n + 1) = a. The predictive mean of Z_{n+1} is (1 + a) − 1 = a.

**Decision.**
- With the paired gain 2sZ − s² and 𝔼[Z] = a, the expected gain of s is 2sa − s².
- Comparing s = 1/5 with zero, the better action has gain max(0, (2/5)a − 1/25), positive exactly when a > 1/10.
- The ex ante value of one more crossing is the expectation of that maximum under the predictive law of the next sign, minus its value now.
- At κ = 5, a₁ = 1/5 > 1/10 with probability 13/25, giving (13/25)·(1/25) = 13/625. At κ = 50 both posteriors are below 1/10, giving 0.
