# Slice 4 — a state that moves toward a target

**Question.** A hidden state moves a fixed fraction of the way toward a target at every frame. How far does it get in a short segment, how early can the target be read off its path, and how long is it remembered once it is observed in noise?

**Source.** Ogunfunmi et al. (2015), chapter 6 (Deng and Togneri), the hidden dynamic model (6.8): z(k+1) = Φ_s·z(k) + (I − Φ_s)·T_s + w(k), with Φ_s diagonal and T_s the target of phone regime s. The coefficient range comes from chapter 10 (Paliwal and Schwerin), §10.1: modulation frequencies from 1 to 16 Hz carry speech, most of all 4 Hz.

**Conventions.** One coordinate within one regime, in S27's symbols: x_{t+1} = a·x_t + (1 − a)·u + w_t, with coefficient 0 < a < 1 and target u. Put κ = −log a. Parts 1 to 3 are about the path without noise unless they say otherwise.

1. **Centring.** e_t = x_t − u satisfies e_{t+1} = a·e_t + w_t, the state equation of S27. Without noise x_t = u + a^t·(x_0 − u). With noise x_t = u + a^t·(x_0 − u) + Σ_{s<t} a^(t−1−s)·w_s.
2. **Reach.**
   - After n frames x_n = a^n·x_0 + (1 − a^n)·u.
   - Let the target alternate between +u and −u, n frames each. There is exactly one path that repeats with that period. Its segments end at ±u·(1 − a^n)/(1 + a^n) = ±u·tanh(n·κ/2). The reach (1 − a^n)/(1 + a^n) increases strictly in n and tends to 1.
   - So that periodic path reaches a fraction θ ∈ (0, 1) of its target exactly when a^n ≤ (1 − θ)/(1 + θ).
3. **Reading the target early.**
   - With a known, two samples k ≥ 1 frames apart give the target: u = (x_k − a^k·x_0)/(1 − a^k). If each sample is in error by at most η, the value so computed is in error by at most η·(1 + a^k)/(1 − a^k) = η·coth(k·κ/2), and that is attained.
   - With a unknown, three successive samples with x_1 ≠ x_0 give both: a = (x_2 − x_1)/(x_1 − x_0) and u = x_2 − (x_2 − x_1)²/(x_2 − 2·x_1 + x_0), which is Aitken's extrapolation. State it as identifiability: two triples (a, u, x_0) and (a′, u′, x_0′) with a ≠ 1 whose paths agree at frames 0, 1 and 2, with x_1 ≠ x_0, are equal. When x_0 = u the path is constant, the target is known and a is not determined.
4. **The coefficient range.** f ↦ exp(−2π·f·Δt) is strictly decreasing, so corner frequencies in [f_lo, f_hi] correspond exactly to coefficients in [exp(−2π·f_hi·Δt), exp(−2π·f_lo·Δt)]. Check values at a 10 ms step, as intervals: 16 Hz gives a in (0.365, 0.367), 4 Hz gives (0.777, 0.779), 1 Hz gives (0.939, 0.940). At the 4 Hz value the reach of part 2 with eight frames per segment is about 0.764 and the one-frame error factor of part 3 is about 8.0; the factor is about 2.15 at 16 Hz and 31.8 at 1 Hz. State these as intervals if cheap.
5. **Memory under observation.** With y_t = x_t + v_t, the centred chain is S27 with 0 < a < 1. Cite its results in `ScalarKalman.lean` to state that the filter's coefficient C satisfies 0 < C < a, so an observation k frames old has weight K·C^k and the estimate forgets faster than the state moves. Instance: a = 1/2, q = 7/8, r = 1 gives Π = 1, K = 1/2, P = 1/2 and C = 1/4.

**Acceptance.** Parts 1 to 3 and 5 proved, with the uniqueness in part 2 and the attainment in part 3. Part 4 proved with its check values. Check the trivial cases: n = 0 gives reach 0, and a path that starts at its target stays there.

**Suggested module.** A sibling of [ScalarKalman.lean](../../../../../lean/Enthymemata/HiddenState/ScalarKalman.lean), for example `TargetDirectedState.lean`.

**For a later brief.** The target as a second, constant state, which needs the vector form of S27. Targets that switch with a hidden regime, joining this slice to S23–S26. The target read from n noisy samples by least squares. The hidden dynamic model without process noise as a piecewise-affine generator in the sense of S41, one piece per sequence of regimes and durations.

## Report (Lean chip, 2026-11-24)

All five parts are proved without `sorry`, including the uniqueness in part 2, the attainment in part 3, and part 4's check values and derived values as intervals. No posed statement was false. Part 5 holds for every `a > 0`, which is weaker than the posed `0 < a < 1`.

**Module.** `lean/Enthymemata/HiddenState/TargetDirectedState.lean`, namespace `HiddenState.TargetDirectedState`, a sibling of `ScalarKalman.lean`, whose results it cites. It also imports Mathlib's hyperbolic functions, exponential bounds and `π` bounds. The HiddenState barrel imports it.

**Checks.** All 25 results print `[propext, Classical.choice, Quot.sound]`. The HiddenState build has 0 warnings, and meta-CI marks the module `PROOF-CLOSED`. Meta-CI as a whole reports FAIL on this tree, but only because of one import-closure violation in another session's `Enthymemata.Spline.PiecewisePoly`.

### Changes from the posed form
- **The path.** `path a u x₀ w` is the recursion `x_{t+1} = a·x_t + (1 − a)·u + w_t`, and the noiseless path takes `w = 0`.
- **Two samples.** They are taken at frames `0` and `k`; by shifting time this covers any pair `k` apart. `coth(kκ/2)` is stated as `1/tanh(kκ/2)`, since Mathlib has no real `coth`.
- **Part 5.** `0 < C < a` holds for every `a > 0`. The hypothesis `a < 1` is not used.
- **Part 4.** The derived values are intervals that contain the posed approximations:
  - the reach is in `(0.761, 0.766)`, against the posed `≈ 0.764`;
  - the one-frame error factor is in `(2.149, 2.160)`, `(7.96, 8.05)` and `(31.7, 32.4)`, against the posed `2.15`, `8.0` and `31.8`.

### Results
- **Part 1.**
  - `centred_step`: `e_{t+1} = a·e_t + w_t`, which is S27's state equation.
  - `path_closed`: `x_t = u + aᵗ(x₀ − u) + Σ_{s<t} a^{t−1−s} w_s`.
  - `path_noiseless`: without noise, `x_t = u + aᵗ(x₀ − u)`.
  - `path_at_target`: a path that starts at its target stays there.
- **Part 2.**
  - `reach_after`: `x_n = aⁿx₀ + (1 − aⁿ)u`.
  - `periodic_unique`: for `n ≥ 1`, exactly one start makes the alternating `±u` path repeat with period `2n`.
  - `periodic_ends`: its segments end at `±u·(1 − aⁿ)/(1 + aⁿ)`.
  - `reach_eq_tanh`: `(1 − aⁿ)/(1 + aⁿ) = tanh(nκ/2)`.
  - `reach_strictMono`, `tendsto_reach`: the reach increases strictly in `n` and tends to `1`.
  - `reach_zero`: at `n = 0` the reach is `0`.
  - `reach_ge_iff`: the reach is at least `θ` exactly when `aⁿ ≤ (1 − θ)/(1 + θ)`, for every `θ > −1`.
- **Part 3.**
  - `target_from_two`: `u = (x_k − aᵏx₀)/(1 − aᵏ)`.
  - `target_error`: samples in error by at most `η` give `u` within `η(1 + aᵏ)/(1 − aᵏ)`.
  - `target_error_attained`: `e₀ = −η`, `e_k = η` attain it.
  - `error_factor_eq`: the factor equals `1/tanh(kκ/2) = coth(kκ/2)`.
  - `aitken`: `a = (x₂ − x₁)/(x₁ − x₀)` and `u = x₂ − (x₂ − x₁)²/(x₂ − 2x₁ + x₀)`, for `a ≠ 1` and `x₁ ≠ x₀`.
  - `identifiable`: with `a ≠ 1` and `x₁ ≠ x₀`, agreement at frames `0`, `1`, `2` forces `(a, u, x₀) = (a′, u′, x₀′)`.
  - `constant_path`: when `x₀ = u` every `a` gives the same constant path, so `a` is not determined.
- **Part 4.**
  - `coefOf_strictAnti`: `f ↦ exp(−2πfΔt)` is strictly decreasing.
  - `coef_range_iff`: `f ∈ [f_lo, f_hi]` exactly when `coefOf f ∈ [coefOf f_hi, coefOf f_lo]`.
  - `coef_range_onto`: every coefficient in that interval comes from a frequency in `[f_lo, f_hi]`, namely `f = −log a/(2πΔt)`.
  - `coef_values`: at `Δt = 0.01`, 16 Hz gives `(0.365, 0.367)`, 4 Hz gives `(0.777, 0.779)` and 1 Hz gives `(0.939, 0.940)`.
  - `derived_values`: the intervals listed under the changes above.
- **Part 5.**
  - `memory_under_observation`: for `a > 0`, `q > 0`, `r > 0`, at S27's steady state, `0 < C < a`. S27's `inv_precision` makes the posterior covariance the inverse of the precision, and an observation `k` frames old has weight `K·Cᵏ` (`observation_weight`).
  - `memory_instance`: `a = 1/2`, `q = 7/8`, `r = 1` gives `Π = 1`, `K = 1/2`, `P = 1/2`, `C = 1/4`.
- **Satisfiability.** Every hypothesis set has an instance: the part 4 coefficients for parts 2 and 3, and `memory_instance` for part 5.
- **Trivial cases.** `reach_zero` gives reach `0` at `n = 0`, and `path_at_target` keeps a path that starts at its target there.

### Methods

**Closed form.**
- Induction on `t`. Multiplying the sum by `a` raises each power by one, and the new term enters with `a⁰`.
- Centring removes the target because `a·u + (1 − a)·u = u`.

**The periodic path.**
- Write `ρ = aⁿ ∈ (0, 1)`. One period maps the start `x` to `ρ²x − (1 − ρ)²u`, an affine map of slope `ρ² < 1`, so it has exactly one fixed point.
- Cancelling `1 − ρ ≠ 0` from `(1 − ρ²)x = −(1 − ρ)²u` gives `x = −u(1 − ρ)/(1 + ρ)`.
- One segment then carries `−ρ̃u` to `ρ̃u`, with `ρ̃ = (1 − ρ)/(1 + ρ)`.
- With `y = nκ/2`, `aⁿ = e^{−2y}`, so `(1 − e^{−2y})/(1 + e^{−2y}) = tanh y`.
- `ρ̃ = 2/(1 + ρ) − 1` increases as `ρ = aⁿ` decreases, and tends to `1` as `aⁿ → 0`.
- `θ ≤ ρ̃` clears to `ρ(1 + θ) ≤ 1 − θ`.

**Reading the target.**
- The noiseless relation `x_k = aᵏx₀ + (1 − aᵏ)u` solves for `u`.
- The error of the estimate is `(e_k − aᵏe₀)/(1 − aᵏ)`. The triangle inequality bounds it, and opposite signs attain the bound.
- Three samples: `x₂ − x₁ = a(x₁ − x₀)` gives `a`, and `x₂ − 2x₁ + x₀ = (a − 1)(x₁ − x₀)` together with `x₂ − u = a²(x₀ − u)` gives Aitken's form.
- For identifiability, the two paths agree at frames `0`, `1`, `2`, which gives `(a − a′)(x₁ − x₀) = 0`; then `(1 − a)(u − u′) = 0`.

**The coefficient range.**
- `exp` is strictly increasing, so `f ↦ exp(−2πfΔt)` reverses order, and `−log a/(2πΔt)` inverts it.
- **Check values.** `π ∈ (3.141592, 3.141593)` brackets each exponent `x = 2πfΔt`. Then:
  - at 16 Hz, `e^x = e·e^{x−1}`, with `e` bracketed to nine digits and `1 + y ≤ e^y ≤ 1 + y + y²` for `|y| ≤ 1`;
  - at 4 Hz, the partial sum of the series to `x³/3!` is a lower bound, and `exp_bound'` with four terms an upper bound;
  - at 1 Hz, the quadratic lower bound and the three-term upper bound.
- `e^{−x} = (e^x)⁻¹` turns brackets on `e^x` into brackets on `a`.
- **Derived values.** `(1 + a)/(1 − a)` is increasing in `a`, and `(1 − a⁸)/(1 + a⁸)` decreasing. So the brackets on `a` carry to brackets on both.

**Memory.**
- S27 gives `C = a·r/(Π + r)`, positive for `a > 0`, and `|C| < |a|` (`abs_coef_lt_abs`). So `0 < C < a`.
- `inv_precision` holds at the steady root `Π`, which satisfies S27's fixed-point equation (`steady_iff`, `steadyVar_quadratic`). `observation_weight` reads the last row of the inverse as `K·Cᵏ`.
- An old observation's weight therefore decays like `Cᵏ`, faster than the state's own memory `aᵏ`.
