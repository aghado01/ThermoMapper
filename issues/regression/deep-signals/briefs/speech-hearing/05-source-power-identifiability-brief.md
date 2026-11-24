# Slice 5 — which source powers a covariance determines

**Question.** Several sources add at one time-frequency point, each with a known spatial covariance and an unknown power. How many of the powers does the covariance of the mixture determine?

**Source.** Ogunfunmi et al. (2015), chapter 9, §9.5.1, (9.58)–(9.63): the mixture is x = Σ_i z⁽ⁱ⁾, each z⁽ⁱ⁾ complex Gaussian with covariance v_i·R_i, so the mixture's covariance is R_x = Σ_i v_i·R_i. In that local model the covariance is the whole law, so what it leaves undetermined no statistic at the point can recover.

**Conventions.** M ≥ 1 channels. Sources i range over a finite set I. Each R_i is a Hermitian M×M complex matrix. Powers are real, v : I → ℝ, and Φ(v) = Σ_i v_i·R_i.

1. **The count.** Φ is linear over ℝ, and it is injective exactly when the R_i are linearly independent over ℝ. The Hermitian M×M matrices embed linearly and injectively in ℝ^(M²), through the diagonal and the real and imaginary parts above it. So injectivity forces |I| ≤ M².
2. **Positive powers.** When Φ is not injective, no vector of strictly positive powers is determined: for every v with all v_i > 0 there is v′ ≠ v with all v′_i > 0 and Φ(v′) = Φ(v). With one channel and two or more sources of positive covariance r_i, only Σ v_i·r_i is determined. Witness: r = (1, 1) with powers (1, 1) and (2, 0).
3. **The count is attained.** The M² rank-one matrices h·hᴴ, with h running over the e_j, the e_j + e_k and the e_j + i·e_k for j < k, are linearly independent over ℝ. Required at M = 2, four sources on two channels. A general M is a reach item.
4. **A uniform line array.** Let h(φ) have entries e^(i·m·φ) for m = 0, …, M − 1 and R(φ) = h(φ)·h(φ)ᴴ, whose (m, n) entry is e^(i·(m−n)·φ).
   - Φ(v) is determined by the lags c_k = Σ_i v_i·e^(i·k·φ_i) for k = 0, …, M − 1, with c_0 real. So whatever the angles, the matrices R(φ_i) span a real space of dimension at most 2M − 1, and at most 2M − 1 powers are determined. Required for general M.
   - For 2M − 1 angles that are distinct modulo 2π the matrices are independent over ℝ, so 2M − 1 is attained. Route: the lags and their conjugates give Σ_i v_i·z_i^k = 0 for |k| ≤ M − 1 with z_i = e^(i·φ_i); multiply by z_i^(M−1) and use the Vandermonde determinant. Required at M = 2 with the angles 0, π/2 and π. A general M is a reach item.
   - Few active sources. If every 2k of the R_i are linearly independent over ℝ, then two power vectors with at most k nonzero entries each and the same image under Φ are equal. On the line array with any finite set of distinct candidate angles this gives k ≤ M − 1.
   - That is sharp, with nonnegative powers. Unit powers on the M angles 2π·j/M, and unit powers on those angles shifted by π/M, both give the covariance M·I. Required at M = 2: the angles {0, π} against {π/2, 3π/2}, both giving 2·I. A general M is a reach item; it needs only that the M-th roots of unity sum to zero in every power from 1 to M − 1.

**Acceptance.** Parts 1 and 2 proved for general M. Parts 3 and 4 proved at M = 2 with their witnesses, and the lag bound and the sparse lemma in general. Check the trivial cases: one source of nonzero covariance is always determined, and at M = 1 the line-array count 2M − 1 is 1.

**For the report.** One channel yields one number per time-frequency point, so two talkers in single-channel audio are separated only through structure across points: a prior over spectra, or links between fragments. A line array of M microphones resolves 2M − 1 powers at known directions and M − 1 active sources among arbitrarily many candidate directions.

**Suggested module.** `lean/Enthymemata/TimeFrequency/SourcePowerIdentifiability.lean`.

**For a later brief.** Recovery of few active sources in noise, where the independence of every 2k matrices is replaced by a quantitative bound in the manner of Foucart and Rauhut. Fourth-order statistics, which leave the Gaussian local model. Unknown spatial covariances estimated jointly with the powers.

## Report (Lean chip, 2026-11-24)

The required parts are proved without `sorry`:
- parts 1 and 2 for general `M`;
- part 3 at `M = 2`;
- part 4's lag bound and the sparse lemma for general `M`;
- part 4's attainment, the `k = M − 1 = 1` instance and the sharpness witness at `M = 2`.

The general-`M` reach items are not attempted:
- part 3's `M²` family;
- the Vandermonde independence of `2M − 1` array covariances;
- the roots-of-unity sharpness.

No posed statement was false.

**Module.** `lean/Enthymemata/TimeFrequency/SourcePowerIdentifiability.lean`, namespace `TimeFrequency.SourcePowerIdentifiability`. It imports only scoped Mathlib modules: Hermitian matrices, finite dimension, trigonometric values and matrix notation. The TimeFrequency barrel imports it.

**Checks.** All 19 results print `[propext, Classical.choice, Quot.sound]`. The TimeFrequency build has 0 warnings, meta-CI marks the module `PROOF-CLOSED`, and meta-CI passes.

### Changes from the posed form
- **`Φ`.** `mix C` is Mathlib's `Fintype.linearCombination ℝ C`, so `Φ(v) = Σ_i v_i·C_i` with real powers acting on complex matrices.
- **Distinct angles.** "Distinct modulo `2π`" is stated as injectivity of `i ↦ e^{iφ_i}`.
- **"Every `2k` independent".** It is stated as: every finset of at most `2k` sources has an independent subfamily. Sparsity is a bound on the number of nonzero entries.
- **The line array.** It is defined as `R(φ) = h(φ)·h(φ)ᴴ`, with `(m, n)` entry `e^{i(m−n)φ}` (`arrayCov_apply`).

### Results
- **Part 1.**
  - `mix_injective_iff`: `Φ` is injective exactly when the `R_i` are linearly independent over `ℝ`.
  - `herCoords_eq_zero`: the coordinates `herCoords` are injective on Hermitian matrices. They take real parts on and above the diagonal, and the imaginary parts of the entries above it.
  - `card_le_sq`: for Hermitian `R_i`, independence forces `|I| ≤ M²`.
  - `single_source_determined`: one source of nonzero covariance is always determined.
- **Part 2.**
  - `positive_not_determined`: if `Φ` is not injective, every strictly positive `v` has a strictly positive `v′ ≠ v` with `Φ(v′) = Φ(v)`.
  - `one_channel_not_injective`: on one channel, two or more Hermitian sources never give an injective `Φ`.
  - `one_channel_value`: on one channel `Φ(v)` is the number `Σ_i v_i·r_i`.
  - `one_channel_witness`: `r = (1, 1)` with powers `(1, 1)` and `(2, 0)`.
- **Part 3.** `count_attained_two`: the rank-one matrices of `e₀`, `e₁`, `e₀ + e₁` and `e₀ + i·e₁` are Hermitian and independent over `ℝ`. So `M² = 4` is attained on two channels.
- **Part 4, the line array.**
  - `lags_determine`, `mix_eq_zero_of_lag`: `Φ(v)` is determined by the real lag coordinates `Re c₀, …, Re c_{M−1}, Im c₁, …, Im c_{M−1}`, where `c_k = Σ_i v_i e^{ikφ_i}` (`lagMap`).
  - `lag_bound`: so whatever the angles, independent array covariances number at most `2M − 1`.
  - `lag_bound_one`: at `M = 1` the count is `1`.
  - `array_two_attained`: the angles `0`, `π/2`, `π` give three independent matrices at `M = 2`.
  - `sparse_unique`: if every `2k` of the `R_i` are independent, two power vectors with at most `k` nonzero entries each and the same image are equal.
  - `array_two_sparse_injective`, `array_two_pairs`: at `M = 2`, every two array covariances at distinct angles are independent.
  - `array_two_sparse`: so one active source among any finite set of distinct candidate angles is determined, which is `k = M − 1 = 1`.
  - `array_two_sharp`: `k = M = 2` fails with nonnegative powers. Unit powers at `{0, π}` and at `{π/2, 3π/2}` both give `2·1`.
- **Trivial cases.** One source of nonzero covariance is determined (`single_source_determined`), and at `M = 1` the line-array count is `1` (`lag_bound_one`).
- **For the report.** One channel gives one real number per time-frequency point (`one_channel_value`). So two talkers in single-channel audio are not separated by the point's covariance (`one_channel_not_injective`, `positive_not_determined`); separation must come from structure across points. That last inference is a reading of the model, not a theorem. A line array of `M` microphones determines at most `2M − 1` powers at known directions (proved). At `M = 2` it determines one active source among arbitrarily many candidate directions (proved). For general `M`, the same `M − 1` reading rests on the unattempted Vandermonde step.

### Methods

**Injectivity.**
- `Φ` is the linear combination map, and Mathlib identifies linear independence with injectivity of that map.
- `herCoords` is `ℝ`-linear. On a Hermitian matrix it vanishes only at zero:
  - real and imaginary parts above the diagonal vanish;
  - the diagonal is real;
  - the entries below the diagonal are conjugates.
- A real combination of Hermitian matrices is Hermitian, so independence transfers to the images in `ℝ^{M×M}`. Independent vectors there number at most `M²`.

**Positive powers.**
- A nonzero `d` with `Φ(d) = 0` gives `v′ = v + εd`.
- Take `ε = min_i v_i/(1 + Σ|d_i|)`. Then `ε|d_i| < min v ≤ v_i`, so `v′ > 0`; and `v′ ≠ v` because `εd ≠ 0`.
- On one channel the Hermitian `1 × 1` matrices have real dimension `1`, so two sources are dependent.

**The count at two channels.** The four matrices are `diag(1, 0)`, `diag(0, 1)`, the all-ones matrix and `[[1, −i], [i, 1]]`. The entries `(0,0)`, `(1,1)` and the real and imaginary parts of `(0,1)` force every coefficient to vanish.

**Lags.**
- `Φ(v)_{mn} = Σ_i v_i e^{i(m−n)φ_i}`. This is `c_{m−n}` for `m ≥ n`, and `conj c_{n−m}` for `m < n` because the powers are real.
- `c₀` is real. So the real lag coordinates, `M + (M − 1)` real numbers, carry `Φ`.
- The lag map is `ℝ`-linear, and its kernel lies in `Φ`'s. An injective `Φ` therefore makes it injective, and the finrank bound gives `|I| ≤ 2M − 1`.

**Attained at two channels.** `R(φ) = [[1, e^{−iφ}], [e^{iφ}, 1]]`. At `0`, `π/2`, `π` the `(1,0)` entries are `1`, `i`, `−1`. With the `(0,0)` entry this gives `g₀ + g₁ + g₂ = 0`, `g₀ − g₂ = 0` and `g₁ = 0`.

**Sparsity.**
- The difference of two `k`-sparse vectors is supported on at most `2k` sources, and `Φ` sends it to `0`.
- Restricted to that support, `Φ`'s sum is a combination of an independent subfamily, so every coefficient vanishes. The restriction uses a sum over a finset's subtype, extended by zero (`sum_extend`).
- At `M = 2`, a support `{a, b}` gives `w_a + w_b = 0` and `w_a e^{iφ_a} + w_b e^{iφ_b} = 0`, so `w_a(e^{iφ_a} − e^{iφ_b}) = 0`. A support of one or no source is immediate.

**Sharpness.** `e^{iπ} = −1` and `e^{±iπ/2} = ±i`, so the off-diagonal entries cancel in both pairs and the diagonal sums to `2`.
