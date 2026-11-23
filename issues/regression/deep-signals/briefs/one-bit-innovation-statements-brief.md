# One-bit innovation statements: a Lean brief

Date: 2026-11-22. Status: **posed at the user's request on 2026-11-22** ("then pose corrected chapter 2 lemma and the sign-bit identity posed as a small Lean briefs and send them to lean chip's queue"). Drafted by the coordinating session. Sibling posed with it: [off-model decoding statements](off-model-decoding-statements-brief.md), which comes first. Both queue behind S23–S33.

## Why

Chapter 12 of Carmi 2014 (Shamaiah and Vikalo) tracks a state from one bit per observation. The receiver sends each sensor its prediction and that prediction's variance, and the sensor returns the sign of its standardised innovation. The chapter states no theorem. Two exact facts sit underneath it:

- **The price of a bit.** The sign of a centred Gaussian carries 2/π of its variance, so a one-bit observation buys 2/π of the variance reduction of the real-valued one.
- **The price of the loop.** The bit is worth that much only when its threshold sits at the receiver's prediction. A threshold placed a standard deviations away is worth a closed-form fraction F(a), which falls to zero.

For the audio line this puts bits per observation beside history depth and lookahead (S24, S26, S27) as a third quantity with an exact small-model answer. It is also the exact form of the reason to quantise against the model's own prediction.

The derivations are the coordinating session's. A simulation of 600,000 draws agreed with every formula below to within its sampling error. Nothing is formal. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **The module the last bullet is written against:** [lean/Enthymemata/HiddenState/ScalarKalman.lean](../../../../lean/Enthymemata/HiddenState/ScalarKalman.lean), with `gain` and `filtVar`. In its symbols the observation is y = x + v with noise variance r, the prior variance is `pv` (Π), and `filtVar` = Π − Π²/(Π + r).
- **Carmi 2014,** `D:\aghado01\bibliotecha\codices\Carmi2014\carmi_ch12_estimation_of_time_varying_sparse_signals_in_sensor_networks.md`: (12.5)–(12.7) for the prediction sent to the sensor and the quantised innovation returned, (12.8)–(12.10) for how the receiver uses it. Two corrections to read it by: the noise term in (12.6) is the measurement noise covariance, and σ_l is a variance, so (12.7) divides by its square root.
- **By name, not held:** the sign-of-innovation Kalman filter (Ribeiro, Giannakis and Roumeliotis 2006, the chapter's reference [1]) and the Kalman-like particle filter (Sukhavasi and Hassibi 2009, reference [3]). The quantiser thresholds in the check values are Max's (1960), from memory.
- **Mathlib:** the Gaussian integrals on a half-line and `gaussianReal`. Use whatever it holds.

## The statement

Numbering continues from S34. The posing is the coordinating session's. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions.** φ(x) = exp(−x²/2)/√(2π) and Φ(a) is its integral from −∞ to a. Z is a centred Gaussian with variance s² > 0. A threshold at a standard deviations splits the line into Z ≤ a·s and Z > a·s. The fraction of variance a partition explains is the variance of the conditional mean of Z given its cell, divided by s².

**S35. One bit of a Gaussian innovation.**
- *Half-line moments.* The integral of x·φ(x) from a to ∞ is φ(a), and from −∞ to a it is −φ(a). At a = 0 this gives E[Z; Z > 0] = s/√(2π), E[Z | Z > 0] = s·√(2/π) and E|Z| = s·√(2/π).
- *The sign.* The conditional mean of Z given its sign is ±s·√(2/π), and the mean squared error of that predictor is s²·(1 − 2/π). The sign explains the fraction 2/π of the variance.
- *A general threshold.* With the threshold at a standard deviations the fraction explained is F(a) = φ(a)²/(Φ(a)·(1 − Φ(a))).
  - F(0) = 2/π, F is even, and F(a) → 0 as |a| → ∞.
  - If cheap: F(a) < 2/π for every a ≠ 0, so the centre is the best single threshold.
  - Check values: F(1/2) ≈ 0.5810, F(1) ≈ 0.4386, F(2) ≈ 0.1311, F(3) ≈ 0.0146.
- *Several cells,* if cheap. For thresholds a_1 < … < a_{m−1}, with a_0 = −∞ and a_m = +∞, the fraction explained is the sum over cells of (φ(a_{i−1}) − φ(a_i))²/(Φ(a_i) − Φ(a_{i−1})), where φ(±∞) = 0. Check value: thresholds −0.9816, 0 and 0.9816 give about 0.8825.
- *The filter update,* in S27's symbols. Let x be Gaussian with mean x̂ and variance Π, and y = x + v with v an independent centred Gaussian of variance r. The innovation y − x̂ has variance Π + r. Given only the bit b = sign(y − x̂):
  - the conditional mean of x is x̂ + b·√(2/π)·Π/√(Π + r);
  - the conditional variance is Π − (2/π)·Π²/(Π + r) for either value of b. Against `filtVar` = Π − Π²/(Π + r), the bit buys 2/π of the reduction;
  - with the threshold a standard deviations off centre, the expected conditional variance is Π − F(a)·Π²/(Π + r).
  - The route: x − x̂ = (Π/(Π + r))·(y − x̂) + ξ, with ξ centred, independent of y − x̂ and of variance Π − Π²/(Π + r). State it with Gaussian random variables if Mathlib makes that workable. Otherwise the integral identities are the statement and this bullet is their algebraic corollary: Π − Π²/(Π + r) + (Π/(Π + r))²·(Π + r)·(1 − F(a)) = Π − F(a)·Π²/(Π + r).
  - Check value on S27's witness (Π = 2, r = 2): one bit leaves 2 − 2/π ≈ 1.3634, the full observation leaves 1.
- *Scope of exactness.* The update is exact for one step from a Gaussian prior. Given the bit, x is no longer Gaussian, so repeating the formula step after step is an approximation. Say so in the report's methods. If cheap, prove the non-Gaussianity by a nonzero third central moment of Z given its sign.

## Scope and order

- **Order:** after S34. The half-line moments, the sign, F with its three listed properties, and the filter update are required. The two bullets marked "if cheap" are returned with what was reached if they are not.
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability and give an instance that meets it.
- **Placement** in the harness's stages as before, beside `ScalarKalman` under `HiddenState`; name the module by what it states.
- **For a later brief:**
  - the repeated formula as a recursion in its own right, Π ↦ a²·(Π − (2/π)·Π²/(Π + r)) + q, which has a positive fixed point exactly when a²·(1 − 2/π) < 1 (the coordinating session's algebra, unchecked beyond that), against S27, where every a has one;
  - several bits per step, and the comparison with the data-rate bound of log₂|a| bits per step for an unstable scalar system (the data-rate theorem, by name and from memory);
  - the two-state chain of S23–S26 observed through one bit.
- **Left alone:** `src/`, `tests/`, `docs/`.

## Done

- S35 proved without `sorry`, with its witnesses, or returned with a counterexample and the corrected form proved.
- A report appended to this brief: the module, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proof concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example a step count of zero, or unbounded starts).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.
