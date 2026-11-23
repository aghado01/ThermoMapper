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

## Report (Lean chip, 2026-11-22)

All four required bullets are proved without `sorry`, each with a witness. No posing was false.

**Module and checks.**
- The proofs are in `lean/Enthymemata/HiddenState/OneBitInnovation.lean`, beside `ScalarKalman`, in namespace `HiddenState`. The `HiddenState` barrel imports it.
- All 21 closed results print `[propext, Classical.choice, Quot.sound]`.
- The build is lint-clean from the committed sources (`--no-build` exits 0), and the meta-CI ledger marks the file `PROOF-CLOSED`.

**The optional bullets.**
- **Third central moment:** proved (`sign_third_moment`).
- **Several cells:** proved (added 2026-11-23). `cell_moment` gives the moment of a cell. `four_cell_eq` sums the four cell shares (∫_C x·φ)²/∫_C φ for thresholds −b, 0, b into the posed formula. `four_cell_check` puts the fraction for b = 0.9816 within 5·10⁻⁵ of 0.8825; the true value is 0.882518.
- **F(a) < 2/π for a ≠ 0:** proved (added 2026-11-23). `bitFraction_lt` gives the strict bound, `bitFraction_lt_zero` and `bitFraction_le_zero` say the centre is the best single threshold, and `bitFraction_lt_witness` instantiates it at a = 1.
- **The additions** are in `lean/Enthymemata/HiddenState/BitFractionValues.lean`, imported by the `HiddenState` barrel. Its 15 closed results print the standard axioms.

**Changes from the posed form.**
- **Densities, then random variables.** The first statements are integrals against `gdens v x = exp(−x²/(2v))/√(2πv)`, the density of a centred Gaussian with variance v, rather than about Mathlib's `gaussianReal` measure. φ is `stdDens = gdens 1`, Φ is `stdCdf`, and F is `bitFraction`.
- **The fraction explained** is written as Σ_cells (∫_cell x·p)²/(∫_cell p). This is the variance of the conditional mean given the cell, because the mean of Z is zero.
- **Half-line moments and the sign** are stated at variance s², as posed:
  - `halfLine_moments`;
  - `sign_conditional_means`;
  - `sign_explained`, the fraction 2/π;
  - `sign_mse`, s²(1 − 2/π).
  - **Beyond the posing:** `sign_conditional_variance` shows the conditional variance is s²(1 − 2/π) given *either* sign. This is the "for either value of b" in the filter bullet.
- **The general threshold** is stated on the standardised scale, where its fraction is read; s cancels from that fraction.
  - `threshold_explained` gives F(a), and `threshold_mse` gives the remaining error 1 − F(a).
  - `bitFraction_zero`, `bitFraction_neg`, `tendsto_bitFraction_atTop` and `tendsto_bitFraction_atBot` give the three posed properties of F.
- **The F check values** (added 2026-11-23). `bitFraction_check` puts F(½), F(1), F(2) and F(3) within 5·10⁻⁵ of the posed 0.5810, 0.4386, 0.1311 and 0.0146, so each posed value is correct to its last digit. The true values are 0.580992, 0.438629, 0.131115 and 0.014570.
- **The filter update** is the brief's algebraic corollary of the identities above, and is now also proved with Gaussian random variables (added 2026-11-23).
  - The random-variable form is in `lean/Enthymemata/HiddenState/GaussianConditioning.lean`. `BitModel` is x ~ N(x̂, Π) and v ~ N(0, r), independent, observed through y = x + v.
  - `BitModel.route`: the residual ξ = (x − x̂) − K·(y − x̂) is independent of the innovation, centred, of variance `filtVar` = Π − Π²/(Π + r), and the innovation is N(0, Π + r).
  - `BitModel.cond_pos` and `BitModel.cond_neg`: each bit has probability ½. Given it, x has conditional mean x̂ ± √(2/π)·Π/√(Π + r) and conditional variance Π − (2/π)·Π²/(Π + r).
  - The bit is conditioned on as an event, through Mathlib's conditional measure P[|y − x̂ > 0] (or < 0). Random variables are measurable functions.
  - Witnesses: `bitModel_witness` on ℝ × ℝ under a product of standard Gaussians, and `bitModel_witness_mean` there.
  - `bit_mean_gain` covers the mean.
  - `bit_conditional_variance` covers the variance, for any F: 2/π for the sign, and F(a) in expectation for a threshold at a.
  - `bit_buys_reduction` shows the bit buys 2/π of the reduction, against `filtVar`.
  - `bit_check` covers Π = r = 2: one bit leaves 2 − 2/π ∈ (1.3633, 1.3634), and `filtVar 2 2 = 1`.
- **Witnesses:** `sign_witness` (s = 1) and `bit_conditional_variance_witness` (Π = r = 2). The threshold statements hold for every real a, so their hypotheses are trivially satisfiable.

### Methods

**Half-line moments by antiderivative.** The density p = `gdens v` satisfies p′(x) = −(x/v)·p(x). So x·p is the derivative of −v·p, and p → 0 at ±∞.
- **First moments.** The improper fundamental theorem on a half-line (`integral_Ioi_of_hasDerivAt_of_tendsto` and its `Iic` twin) gives ∫_c^∞ x·p = v·p(c) and ∫_{−∞}^c x·p = −v·p(c).
- **Integrability and decay** come from Mathlib's `integrable_rpow_mul_exp_neg_mul_sq` and `rpow_mul_exp_neg_mul_sq_isLittleO_exp_neg`.
- **Half-masses.** The masses of the half-lines are ½, from `integral_gaussian_Ioi` and the reflection x ↦ −x.
- **Second and third moments** use the same route with antiderivatives:
  - −v·x·p has derivative (x² − v)·p, which gives ∫_0^∞ x²·p = v/2;
  - −v(x² + 2v)·p has derivative x³·p, which gives ∫_0^∞ x³·p = 2v²·p(0).
- **At v = s².** v·p(0) = s/√(2π), and s·√(2/π) = 2s/√(2π).

**The sign.** The conditional means are ±2s/√(2π) = ±s√(2/π). Each half carries mass ½ and moment ±s/√(2π), so the variance of the conditional mean is 2·(½)·(s²·2/π) = (2/π)·s².
- **The squared error.** Each half has second moment s²/2, and ∫(x − m)²p = M₂ − 2m·M₁ + m²·M₀ by linearity. With m = M₁/M₀ this is M₂ − M₁²/M₀ per half, s²(1 − 2/π) in total.
- **The conditional variance** given either sign is M₂/M₀ − m² = s² − (2/π)·s².

**A threshold at a.** The cells (−∞, a] and (a, ∞) have masses Φ(a) and 1 − Φ(a), and moments −φ(a) and φ(a). So the explained variance is φ²/Φ + φ²/(1 − Φ) = φ²/(Φ(1 − Φ)) = F(a). The second moments of the two cells sum to 1, so the remaining error is 1 − F(a).
- **F(0) = 2/π** because φ(0)² = 1/(2π) and Φ(0) = ½.
- **F is even** because φ is even and Φ(−a) = 1 − Φ(a), by reflection.
- **F(a) → 0 as a → ∞.** For a ≥ 0, Φ(a) ≥ ½. The tail 1 − Φ(a) is at least ∫_a^{a+1} φ ≥ φ(a + 1), since φ decreases on [0, ∞). So F(a) ≤ 2φ(a)²/φ(a + 1) = 2·exp(−(a − 1)²/2 + 1)/√(2π), which tends to 0. Evenness gives a → −∞.
- **Positivity.** Φ(a) ∈ (0, 1) because φ > 0 on every interval.

**F through one integral.** Put I(a) = ∫_0^a e^{−x²/2}. Then Φ(a) = ½ + I(a)/√(2π), so Φ(1 − Φ) = (π/2 − I²)/(2π) and φ² = e^{−a²}/(2π). Hence F(a) = e^{−a²}/(π/2 − I(a)²), and π/2 − I² > 0 because Φ ∈ (0, 1).

**F(a) < 2/π away from the centre.** F(a) < 2/π is G(a) > 0 for G = Φ(1 − Φ) − (π/2)φ². G(0) = 0. With φ′ = −aφ, G′ = φ·H for H = 1 − 2Φ + π·a·φ, and H′ = φ·(π − 2 − πa²). Take a > 0 and a₁ = √(1 − 2/π). H(0) = 0, H rises strictly on [0, a₁] and falls strictly on [a₁, ∞).
- **If H(a) ≥ 0,** then H > 0 on (0, a). Below a₁ it has risen from H(0) = 0; above a₁ it is still falling towards H(a) ≥ 0. So G rises strictly on [0, a] and G(a) > G(0) = 0.
- **If H(a) < 0,** then a > a₁, since H > 0 on (0, a₁]. H < H(a) < 0 beyond a, so G falls strictly on [a, ∞). Every G(t) ≥ −(π/2)φ(t)², which tends to 0, so G(a + 1) ≥ 0, and G(a) > G(a + 1) ≥ 0.
- **Negative a** follows by evenness. No closed form for the turning point of H is needed, only the sign of H′ on each side of a₁. The same inequality reads I(a)² < (π/2)(1 − e^{−a²}), the bound obtained by enclosing the square [0, a]² in the quarter disc of radius a√2.

**Certified values.** For t ≥ 0 the Taylor polynomials of e^{−t} alternate around it: the remainder R_n(t) = e^{−t} − Σ_{k≤n} (−t)^k/k! satisfies R_n′ = −R_{n−1} and R_n(0) = 0. So (−1)^{n+1}R_n is monotone from 0 by induction, and even degrees bound e^{−t} above while odd degrees bound it below.
- **I(a)** is bounded by integrating these bounds at t = x²/2 term by term: I(a) lies between Σ_{k≤n} (−1)^k a^{2k+1}/((2k+1)·2^k·k!) at consecutive n.
- **Each F value** follows from interval monotonicity of e^{−a²}/(π/2 − I²). The inputs are π ∈ (3.141592, 3.141593) and e^{−k} between powers of the nine-digit bounds on e. The degrees used are n = 2/3, 4/5, 10/11 and 18/19 for a = ½, 1, 2, 3. The final comparisons are exact rational arithmetic.
- **The four cells.** With thresholds −b, 0, b, the cell moments are ∓φ(b) on the outer cells and ±(φ(0) − φ(b)) on the inner ones, and the masses are 1 − Φ(b) and Φ(b) − ½ twice each. The fraction is 2·(φ(b)²/(1 − Φ(b)) + (φ(0) − φ(b))²/(Φ(b) − ½)). Each of the four quantities is bounded through e^{−b²/2} (degrees 10/11), I(b) (degrees 6/7) and √(2π) ∈ [2.506628, 2.506629].

**The filter update.** The algebra is the brief's corollary. Its route: x − x̂ = (Π/(Π + r))·(y − x̂) + ξ, where ξ is independent of the innovation and has variance Π − Π²/(Π + r).
- **The mean.** The innovation's conditional mean ±√(Π + r)·√(2/π), times Π/(Π + r), gives ±√(2/π)·Π/√(Π + r).
- **The variance.** The innovation's conditional variance (Π + r)(1 − F), times (Π/(Π + r))², plus ξ's variance, gives Π − F·Π²/(Π + r).
- **The bit's share.** Against `filtVar` = Π − Π²/(Π + r), the bit's reduction is (2/π)·Π²/(Π + r), a share 2/π of the full reduction.

**The update with random variables.** Put u = x − x̂, e = u + v (the innovation) and ξ = u − K·e, with K = Π/(Π + r).
- **Independence.** (u, v) is Gaussian as an independent pair, so (ξ, e) is Gaussian as its image under a linear map. cov(ξ, e) = (1 − K)·Π − K·r = 0, so ξ and e are independent (`HasGaussianLaw.indepFun_of_covariance_eq_zero`).
- **Moments.** E ξ = 0 and Var ξ = (1 − K)²·Π + K²·r = Πr/(Π + r). The innovation is N(0, Π + r), from its mean and variance.
- **The event.** On {e > 0}, which has probability ½, every integral of a function of e is a half-line integral against `gdens (Π + r)`. Products g(e)·F(ξ) integrate to products of integrals, by independence.
- **The mean.** E[x | e > 0] = x̂ + K·E[e | e > 0] + E ξ = x̂ + K·√(Π + r)·√(2/π).
- **The variance.** With x − m = K(e − μ) + ξ, the conditional second moment is K²·(Π + r)(1 − 2/π) + 0 + Var ξ = Π − (2/π)·Π²/(Π + r).
- **The other bit** follows from the reflected model x ↦ 2x̂ − x, v ↦ −v. It keeps the laws and the independence and turns e into −e.

**Scope of exactness.** The update is exact for one step from a Gaussian prior. After it, x given the bit is a mixture of shifted half-Gaussians, not a Gaussian.
- **The witness.** For a standard Z given Z > 0, the third central moment is computed from ∫_0^∞ x^k·φ for k = 0, …, 3 (½, φ(0), ½, 2φ(0)), with m = 2φ(0) = √(2/π). It equals √(2/π)·(4/π − 1) ≈ 0.218, which is nonzero because π < 4.
- **What follows.** Repeating the one-step formula over several steps is an approximation, not an exact filter.
