# Slice 2 — information about log-power in one reading

**Question.** How much does one power reading say about the logarithm of the power, and how much is lost by taking the logarithm of the reading?

**Source.** The observation model of [slice 1](01-log-power-update-brief.md) (Ogunfunmi et al. 2015, chapter 9), and the log-spectral distortion measure of McLoughlin (2009), §3.3.2, (3.7), which compares spectra in decibels.

**Conventions.** G has the gamma law with shape M > 0 and rate 1; at M = 1 it is the unit exponential. The reading is T = v·G with v > 0, and ρ = log v. The log-likelihood is ℓ(ρ) = −M·ρ − T·e^(−ρ) up to a constant, the data term of slice 1. Check first what Mathlib holds for the gamma law's moments and for Γ′ as an integral, choose the route from that, and say what you found.

1. **Score and information.** The score is ∂ℓ/∂ρ = T·e^(−ρ) − M = G − M. It has mean 0 and variance M, and the expected curvature E[T·e^(−ρ)] is M. None of the three depends on v. So one reading carries information M about ρ, and the reading's part of slice 1's curvature has expectation M at the true ρ.
2. **The logarithm of the reading.** log T = ρ + log G, so log T − E[log G] is an unbiased estimate of ρ with variance Var(log G), free of v. Prove Cov(log G, G) = 1, that is E[G·log G] − M·E[log G] = 1. With part 1 and the Cauchy–Schwarz inequality this gives Var(log G) ≥ 1/M. Required at M = 1, where E[log G] = Γ′(1) = −γ and E[G·log G] = Γ′(2) = 1 − γ; general M if the moments are within reach. Strictness follows at M = 1 from part 3; prove it directly if cheap.
3. **Reach: the exact value at one channel.** For independent unit exponentials G₁ and G₂, E[(log G₁ − log G₂)²] = π²/3. Hence Var(log G) = π²/6, and the logarithm of one reading has efficiency 6/π² ≈ 0.608.
   - A route that checked numerically: G₁/G₂ has density 1/(1 + r)² on r > 0. The integral of log² r/(1 + r)² over r > 0 is twice its value on (0, 1) by r ↦ 1/r. On (0, 1) expand 1/(1 + r)² = Σ_{k≥1} (−1)^(k+1)·k·r^(k−1) and use ∫₀¹ r^(k−1)·log² r dr = 2/k³, which leaves 2·Σ (−1)^(k+1)/k² = π²/6.
   - If the integral does not close, return everything else with ∫₀¹ log² r/(1 + r)² dr = π²/6 as the single named hypothesis.
   - Reading for the report: in decibels the squared distance between two raw periodograms of one spectrum has mean 2·(π²/6)·(10/ln 10)² ≈ 62.05 dB² at every frequency, 7.88 dB rms. A log-spectral comparison of unaveraged spectra cannot read below that floor.

**Acceptance.** Parts 1 and 2 proved on an explicit probability space where G is random, with the unit exponential as the instance. Part 3 proved or returned as the stated reduction. Report which Mathlib results carried the gamma integrals.

**Suggested module.** `lean/Enthymemata/TimeFrequency/PowerReadingInformation.lean`.

**For a later brief.** Averaging k readings before the logarithm: the sum is a gamma of shape k·M and the variance becomes ψ′(k·M), below 1 dB² for the two-estimate distance first at 39 frames. Averaging in a compressed domain y^λ, whose efficiency is λ²/(Γ(1 + 2λ)/Γ(1 + λ)² − 1): 0.95 at λ = 0.6 and 0.82 at λ = 0.3.

## Report (Lean chip, 2026-11-24)

Parts 1 and 2 are proved without `sorry` for every channel count `M > 0`, not only at `M = 1`. Strictness `Var(log G) > 1/M` is also proved directly, for every `M`. Part 3, the reach item, does not close. It is returned as an exact reduction that is itself proved; the reduction is not the one the brief named (details below).

**Module.** `lean/Enthymemata/TimeFrequency/PowerReadingInformation.lean`, namespace `TimeFrequency.PowerReadingInformation`. It imports only scoped Mathlib modules: the exponential and gamma distributions, the complex Gamma derivative, the real-from-complex derivative, and `Γ′` at the positive integers. The TimeFrequency barrel imports it.

**Checks.** All 20 results print `[propext, Classical.choice, Quot.sound]`. The TimeFrequency build has 0 warnings, and meta-CI marks the module `PROOF-CLOSED`. Meta-CI as a whole reports FAIL on this tree, but only because of import-closure violations in other sessions' untracked `Enthymemata/BARS/` and `Enthymemata/ReversibleJump/` modules, which this slice does not touch.

**What Mathlib holds, and the route taken.**
- **Present in Mathlib:**
  - the gamma law as a probability measure: `gammaMeasure`, `isProbabilityMeasure_gammaMeasure`, and its distribution function;
  - the unit exponential as `expMeasure 1 = gammaMeasure 1 1`, true by definition;
  - `Real.Gamma_eq_integral`, `Real.GammaIntegral_convergent`, `Real.Gamma_add_one`;
  - `Γ′` as an integral, but only for the complex Gamma integral (`Complex.hasDerivAt_GammaIntegral`);
  - `Real.hasDerivAt_Gamma_one` (`Γ′(1) = −γ`), `Real.hasDerivAt_Gamma_nat`, the complex `digamma` with `digamma_one`, and `ζ(2) = π²/6` (`hasSum_zeta_two`).
- **Absent:** the gamma law's moments, a real `Γ′` integral, the trigamma function, and `Γ″`.
- **The route.**
  - Expectations are taken against `gammaMeasure M 1` through its density (`integral_gammaLaw`, `integrable_gammaLaw`).
  - Moments come from `Gamma_eq_integral`.
  - The real `Γ′` integral is transferred from the complex one (`hasDerivAt_Gamma_integral`).
  - `Γ′(M + 1) = Γ(M) + MΓ′(M)` comes from differentiating `Γ(s + 1) = sΓ(s)` (`deriv_Gamma_succ`).

### Changes from the posed form
- **The space.** It is `(ℝ, gammaLaw M)` with `G` the identity. `gammaLaw_one` identifies `gammaLaw 1` with Mathlib's unit exponential.
- **Part 2 is general.** It holds at every `M > 0`, with `E[log G] = ψ(M) = Γ′(M)/Γ(M)`. The posed `M = 1` values are the instance `unit_moments`.
- **Part 3, the reduction.**
  - It is not the brief's named integral. The proved reduction is: at `M = 1`, `Var(log G) = ∫₀^∞ e^{−x} log² x dx − γ²`. So `Var(log G) = π²/6` holds exactly when `∫₀^∞ e^{−x} log² x dx = γ² + π²/6`, which is `Γ″(1) = γ² + π²/6`, or `ψ′(1) = ζ(2)`.
  - The brief's route is not formalized. It runs: two independent exponentials, then the ratio density `1/(1 + r)²`, then the series on `(0, 1)`.
  - The `62.05 dB²` reading follows from `Var(log G) = π²/6` and is not formalized either.

### Results
- **Part 1.**
  - `score_at_truth`: for the reading `T = vx`, at `ρ = log v`, the derivative of `ℓ(r) = −Mr − T e^{−r}` is `x − M`, and the derivative of the score is `−x`.
  - `score_mean`: `E[G − M] = 0`.
  - `score_var`: `E[(G − M)²] = M`.
  - `curvature_mean`: `E[T e^{−ρ}] = M`, for every `v > 0`.
  - Since `T e^{−ρ} = G` exactly (`reading_at_truth`), none of the three depends on `v`, and one reading carries information `M` about `ρ`.
- **Part 2.**
  - `log_estimate_unbiased`: `E[log T − E log G] = log v`.
  - `log_estimate_var`: its mean squared error is `Var(log G)`, free of `v`.
  - `mean_log`, `mean_mul_log`: `E[log G] = Γ′(M)/Γ(M)` and `E[G log G] = Γ′(M + 1)/Γ(M)`.
  - `log_cov`, `log_cov_centred`: `E[G log G] − M·E[log G] = 1`, and in centred form `Cov(log G, G) = 1`.
  - `log_var_excess`: `Var(log G) − 1/M = E[(log G − ψ(M) − (G − M)/M)²]`.
  - `log_var_gt`: `Var(log G) > 1/M`.
  - `unit_moments`: at `M = 1`, `E[log G] = Γ′(1) = −γ` and `E[G log G] = Γ′(2) = 1 − γ`.
  - `unit_log_var_gt`: at `M = 1`, `Var(log G) > 1`.
- **Part 3.** `unit_log_var_reduction` is the reduction described above.
- **Satisfiability.** The only hypothesis is `M > 0`, met by `M = 1`, the unit exponential. Every statement is about an actual random `G` on a probability space.
- **Trivial case.** At `M = 1` the efficiency bound reads `Var(log G) > 1 = 1/Var(G)`. The coordinator's numerical value `π²/6 ≈ 1.645` agrees with it.

### Methods

**Expectations.**
- The gamma law is `volume.withDensity(gammaPDF M 1)`. So `E[g(G)] = ∫ pdf·g`.
- The density vanishes on `x < 0`, so the integral is over `[0, ∞)`, which has the same integral as `(0, ∞)`.
- There the density is `x^{M−1}e^{−x}/Γ(M)`, so `E[g(G)] = Γ(M)⁻¹∫₀^∞ x^{M−1}e^{−x}g(x) dx`.
- Integrability transfers the same way: integrability of the weighted function on `(0, ∞)` gives integrability under the law.
- With `x^{M−1}·x^k = x^{(M+k)−1}`, the moments are `E[Gᵏ] = Γ(M + k)/Γ(M)`. So `E[G] = M` and `E[G²] = M(M + 1)`.

**Score.**
- `T e^{−log v} = vG/v = G`, so the score is `G − M` and the curvature is `G`.
- Then `E[(G − M)²] = Γ(M + 2)/Γ(M) − 2M² + M² = M`.

**Integrability of the logarithms.** For `x > 0` and `ε > 0`, `|log x| ≤ (x^ε + x^{−ε})/ε`. This comes from `log y ≤ y^ε/ε`, applied to `x` when `x ≥ 1` and to `1/x` when `x < 1`. So:
- `x^{M−1}e^{−x}|log x|` is dominated by two gamma integrands of shapes `M ± ε`, with `ε = M/2`;
- `log² x` is dominated by shapes `M ± 2ε`, with `ε = M/4`, using `(a + b)² ≤ 2a² + 2b²`;
- `G log G` is the shape `M + 1` case.

**`Γ′` as an integral.**
- For real `s > 0`, take the real part of the complex derivative of the Gamma integral at `↑s`.
- `Re Γ(↑x) = Γ(x)` near `s`, and the complex integrand is the real one cast to `ℂ` (`(↑t)^{↑s−1} = ↑(t^{s−1})` for `t ≥ 0`).
- So `Γ′(s) = ∫₀^∞ x^{s−1}e^{−x} log x dx`.
- `Γ(s + 1) = sΓ(s)` on a neighbourhood of `M > 0`. Differentiating both sides gives `Γ′(M + 1) = Γ(M) + MΓ′(M)`.

**Covariance.** `E[G log G] − M·E[log G] = (Γ(M) + MΓ′(M))/Γ(M) − MΓ′(M)/Γ(M) = 1`. Equivalently it is an integration by parts against `d(x^M e^{−x}) = −(x − M)x^{M−1}e^{−x} dx`.

**The bound.**
- Expand `E[(a − b/M)²]`, with `a = log G − ψ` and `b = G − M`. It is `Var(log G) − (2/M)·Cov + Var(G)/M² = Var(log G) − 1/M`.
- So the excess is a mean square, and `Var(log G) ≥ 1/M`. This is the Cauchy–Schwarz step written out.
- **Strictness.**
  - On `(0, e^{ψ−1})`, `log x < ψ − 1` and `(x − M)/M > −1`, so `a − b/M < −x/M < 0`.
  - The square is therefore positive on an interval to which the law gives positive mass, since the density is positive there.
  - Hence the mean square is positive.

**One channel.** `Γ(1) = 1`, `Γ′(1) = −γ`, and `Γ′(2) = Γ(1) + Γ′(1) = 1 − γ`. Then `Var(log G) = E[log² G] − γ² = ∫₀^∞ e^{−x} log² x dx − γ²`.

### Addendum: the exact value at one channel (Lean chip, 2026-11-24)

This was returned on f3d2d916, to close by the ratio route. It is closed without `sorry`:
- `unit_log_var`: `Var(log G) = π²/6` at `M = 1`;
- `unit_log_sq_integral`: `∫₀^∞ e^{−x}·log²x dx = γ² + π²/6`, which is `Γ″(1)`;
- `unit_efficiency`: the efficiency of one reading's logarithm is `6/π² < 1`.

No link needed a named hypothesis.

**Checks.** The module now has 30 results (10 new), all printing `[propext, Classical.choice, Quot.sound]`. The TimeFrequency build has 0 warnings, and meta-CI marks the module `PROOF-CLOSED` and passes.

**The chain.** Each link is a separate lemma.
1. `doubling`: `∫∫_{(0,∞)²} e^{−x−y}(log x − log y)² = 2·Var(log G)`. It is written as an iterated integral, `∫_y e^{−y} ∫_x e^{−x}(log x − log y)²`.
2. `double_eq_ratio`: that iterated integral is `∫₀^∞ log²r/(1 + r)² dr`.
3. `ratio_fold`: `∫₀^∞ log²r/(1 + r)² dr = 2·∫₀^∞ u²e^{−u}/(1 + e^{−u})² du`.
4. `series_value`: `∫₀^∞ u²e^{−u}/(1 + e^{−u})² du = π²/6`.

So `2·Var = 2·π²/6`.

**Changes from the posed route.**
- **Link 3.** It is taken to `u = −log r` instead of to `(0, 1)`. Both pieces `(0, 1)` and `(1, ∞)` become the same `u`-integral, by `r = e^{−u}` and `r = e^{u}`.
- **Link 4.** It is therefore a series on `(0, ∞)`, whose termwise integrals are scaled Gamma integrals, `∫₀^∞ u²e^{−nu} du = 2/n³`. This replaces `∫₀¹ r^{k−1}log²r dr = 2/k³`.
- The posed unit-interval statement `∫₀¹ log²r/(1 + r)² dr = π²/6` is the `(0, 1)` half of `ratio_fold` together with `series_value` (`ratio_Ioo`). It is not stated as a separate theorem.

**Methods.**
- **Doubling.**
  - Expand `(log x − log y)²`. The inner integral is `A + 2γ·log y + log²y`, where `A = ∫ e^{−x}log²x`, `∫ e^{−x}log x = −γ` (from `Γ′(1)`) and `∫ e^{−x} = 1`.
  - The outer integral gives `2A − 2γ²`.
  - `unit_log_var_reduction` identifies `A − γ²` with `Var(log G)`.
  - The integrability is that of the `s = 1` gamma weights already in the module.
- **Ratio.**
  - For fixed `y > 0`, substitute `x = r·y` on `(0, ∞)` (`integral_comp_mul_left_Ioi`). Since `log(ry) − log y = log r`, this gives `∫_x e^{−x}(log x − log y)² = y·∫_r e^{−ry}log²r`.
  - With the outer `e^{−y}` the integrand is `y·e^{−(1+r)y}·log²r`, so the iterated integral is swapped by `integral_integral_swap`.
  - Product integrability comes from `integrable_prod_iff'`. For each `r` the slice is a Gamma integrand. The slice norms integrate to `log²r/(1 + r)²`, which is integrable by link 3's change of variables.
  - `∫₀^∞ y·e^{−(1+r)y} dy = Γ(2)/(1 + r)² = 1/(1 + r)²` (`integral_rpow_mul_exp_neg_mul_Ioi`).
- **Fold.**
  - `(0, ∞) = (0, 1) ∪ [1, ∞)`. On `(1, ∞)` the change of variables `r = e^u` (`integral_image_eq_integral_abs_deriv_smul`) gives `e^u·u²/(1 + e^u)²`, and on `(0, 1)` the change `r = e^{−u}` gives `e^{−u}·u²/(1 + e^{−u})²`.
  - These are the same function, since `e^u/(1 + e^u)² = e^{−u}/(1 + e^{−u})²`.
  - The same change of variables carries integrability (`integrableOn_image_iff_integrableOn_abs_deriv_smul`), with `u²e^{−u}/(1 + e^{−u})² ≤ u²e^{−u}`.
- **Series.**
  - For `0 < z < 1`, `Σ_n n(−z)ⁿ = −z/(1 + z)²` (`hasSum_coe_mul_geometric_of_norm_lt_one`). At `z = e^{−u}` this gives `u²e^{−u}/(1 + e^{−u})² = Σ_n (−1)^{n+1}·n·u²·e^{−nu}`.
  - Termwise, `∫ u²e^{−nu} = 2/n³`. So the terms integrate to `(−1)^{n+1}·2/n²` and their norms to `2/n²`, a summable sequence. `integral_tsum_of_summable_integral_norm` then exchanges sum and integral.
  - `Σ (−1)^{n+1}·2/n² = 2·Σ 1/n² − 4·Σ_{n even} 1/n² = 2·π²/6 − 4·π²/24 = π²/6`. This uses `hasSum_zeta_two`, with the even terms reindexed by `k ↦ 2k` (`Function.Injective.hasSum_iff`).
- **Corollaries.** `Γ″(1) = A = Var + γ² = γ² + π²/6`. The efficiency is `(1/M)/Var = 6/π²`, and `6/π² < 1` because `π > 3`.
