# Slice 1 — the log-power update in closed form

**Question.** One power reading at a time-frequency point is combined with prior terms on the logarithm of the power. Where is the maximizer, how sharp is it, and how far does the reading move it?

**Source.** Ogunfunmi et al. (2015), chapter 9, §9.5.2.2, (9.91)–(9.96). With M channels and a known spatial covariance R, the reading is T = xᴴR⁻¹x, and its log-likelihood in ρ = log v is −M·ρ − T·e^(−ρ) up to a constant. The chapter's update of ρ maximizes that term plus one quadratic term per mixture component, weighted by the component's responsibility. With one component this is the log-posterior itself; with several it is the surrogate of the EM step.

**Conventions.** T > 0. M > 0 is real (the channel count). Components k range over a finite set, with weights p_k ≥ 0, means μ_k and variances σ_k² > 0. Put A = Σ p_k/σ_k² and require A > 0. Put B = Σ p_k·μ_k/σ_k², c = (B − M)/A and μ̄ = B/A. The objective is

Q(ρ) = −T·e^(−ρ) − M·ρ − Σ_k p_k·(ρ − μ_k)²/(2σ_k²).

1. **The maximizer.** Q is strictly concave and has exactly one stationary point ρ̂, its unique global maximizer. It satisfies ρ̂ > c, and w = ρ̂ − c is the unique positive solution of w·e^w = (T/A)·e^(−c). Equivalently log T = log A + ρ̂ + log(ρ̂ − c). If Mathlib holds no Lambert function, define W on z ≥ 0 as the inverse of w ↦ w·e^w on w ≥ 0, and state ρ̂ = c + W((T/A)·e^(−c)). With one component and one channel this reads ρ̂ = μ − σ² + W(σ²·T·e^(σ² − μ)).
2. **The chapter's equation, corrected.** With α = log(T/A) and u = α − ρ̂, the stationarity condition is e^u + u + β = 0 with β = c − α, and that equation has exactly one real root. The printed (9.95) has β = α·(−M + Σ p_k·μ_k²/σ_k²)/A; the page matches the codex, so the slip is in the source. Witness that the printed form is not the stationary point: one component, M = 1, μ = 0, σ² = 1, T = e. Then α = 1, the corrected β is −2, the printed β is −1, whose root u = 0 puts ρ at 1, where Q′(1) = −1.
3. **Between the two estimates.** ρ̂ lies between the likelihood's own maximizer log(T/M) and the prior mean μ̄. It lies strictly between them when they differ and equals both when they agree.
4. **Sharpness.** −Q″(ρ̂) = A·(1 + w) = A + T·e^(−ρ̂). The prior contributes A and the reading contributes A·w.
5. **Response to the reading.** With the prior terms fixed, ρ̂ is strictly increasing in T, and for T < T′ it moves by less than the reading does: 0 < ρ̂(T′) − ρ̂(T) < log T′ − log T. Replacing T by T·e^δ and every μ_k by μ_k + δ moves ρ̂ by exactly δ. If cheap: the derivative of ρ̂ in log T is w/(1 + w), so the reading has gain w/(1 + w) and the prior mean has gain 1/(1 + w).
6. **Witnesses.**
   - One component, M = 1, μ = 0, σ² = 1, T = 2e: c = −1, w = 2, ρ̂ = 1, curvature 3. The two estimates are 1 + log 2 and 0.
   - Two components, M = 2, p = (1/2, 1/2), μ = (0, 2), σ² = (1, 1/3), T = 4·e^(5/2): A = 2, B = 3, c = 1/2, w = 2, ρ̂ = 5/2, curvature 6. The two estimates are 5/2 + log 2 and 3/2.

**Acceptance.** Parts 1 to 4 and 6 proved, part 5 at least in its inequality form. State where each hypothesis is used (A > 0, T > 0). Check the trivial cases: when log(T/M) = μ̄ the update returns that common value with w = M/A.

**Suggested module.** `lean/Enthymemata/TimeFrequency/LogPowerUpdate.lean`.

**For a later brief.** The chapter's starting value and Newton steps for the equation of part 2, with an error bound after two steps. The update as one step of a recursion over frames, where the previous ρ̂ supplies the next prior mean.

## Report (Lean chip, 2026-11-24)

All six parts are proved without `sorry`, including the derivative form of part 5. The chapter's (9.95) is false as printed. The corrected equation is proved, and the erratum witness is a theorem.

**Module.** `lean/Enthymemata/TimeFrequency/LogPowerUpdate.lean`, namespace `TimeFrequency.LogPowerUpdate`. It imports only scoped Mathlib modules: real `exp` and `log` derivatives, the mean value and inverse-function theorems, the intermediate value theorem, convexity from derivatives, and Lipschitz maps. The TimeFrequency barrel imports it.

**Checks.** All 19 results print `[propext, Classical.choice, Quot.sound]`. The TimeFrequency build has 0 warnings, and meta-CI marks the module `PROOF-CLOSED`.

### Changes from the posed form
- **Lambert W.** Mathlib holds no Lambert function. `lambertW` is defined on `z ≥ 0` as the inverse of `w ↦ w e^w` on `w ≥ 0`: existence by the intermediate value theorem on `[0, z]`, uniqueness by strict monotonicity. It is set to `0` for `z < 0`, where no statement uses it. The update is `update P T M = c + W((T/A)e^{−c})`.
- **Components.** A `Prior` over a finite index type has weights `p_k ≥ 0`, means `μ_k` and variances `σ_k² > 0`, with `A`, `B`, `C`, `c = shift M` and `μ̄ = center`. `M` is any real.
- **Part 2.** The printed (9.95) is a slip in the source. It is reported as a corrected reading, below.
- **Other parts.** No other statement changed.

### Results
- **Part 1, the maximizer.**
  - `dQ_strictAnti`, `Q_strictConcave`: `Q′(ρ) = T e^{−ρ} − M − (Aρ − B)` is strictly decreasing, so `Q` is strictly concave on `ℝ`.
  - `excess_spec`: `w = ρ̂ − c > 0`, `w e^w = (T/A)e^{−c}`, and `w` is the only positive solution.
  - `update_stationary`, `stationary_unique`: `ρ̂` is a stationary point, and the only one.
  - `update_max`: every `ρ ≠ ρ̂` has `Q(ρ) < Q(ρ̂)`.
  - `update_log`: `log T = log A + ρ̂ + log(ρ̂ − c)`.
  - `single_update`: with one component of weight one and `M = 1`, `ρ̂ = μ − σ² + W(σ² T e^{σ² − μ})`.
- **Part 2, the chapter's equation corrected.**
  - `stationary_iff_root`: `Q′(ρ) = 0` exactly when `e^u + u + β = 0`, where `u = α − ρ`, `α = log(T/A)` and `β = c − α`.
  - `root_existsUnique`: for every real `β`, this equation has exactly one real root.
  - `printed_slip` is the corrected reading of (9.95). The printed constant `β = α(−M + Σ p_k μ_k²/σ_k²)/A` is not `c − α`.
    - Take one component, `M = 1`, `μ = 0`, `σ² = 1` and `T = e`.
    - Then `α = 1`, the corrected `β` is `−2`, and the printed `β` is `−1`.
    - The printed equation's root is `u = 0`, which puts `ρ` at `1`. There `Q′(1) = −1`, so `ρ = 1` is not the update.
- **Part 3, between the two estimates.** `update_between` takes `M > 0`.
  - If `log(T/M) = μ̄`, then `ρ̂ = μ̄` and `w = M/A`.
  - If `μ̄ < log(T/M)`, then `μ̄ < ρ̂ < log(T/M)`.
  - If `log(T/M) < μ̄`, then `log(T/M) < ρ̂ < μ̄`.
- **Part 4, sharpness.** `update_curvature`: `Q′` has derivative `−A(1 + w)` at `ρ̂`, and `A(1 + w) = A + T e^{−ρ̂}`.
- **Part 5, response to the reading.**
  - `update_response`: for `0 < T < T′`, `0 < ρ̂(T′) − ρ̂(T) < log T′ − log T`.
  - `update_move`: `update (P.move δ) (T e^δ) M = update P T M + δ`.
  - `update_gain`: as a function of `s = log T`, `ρ̂` has derivative `w/(1 + w)`. So the reading has gain `w/(1 + w)` and the prior mean gain `1/(1 + w)`.
- **Part 6, witnesses.**
  - `witness_one`: one component, `M = 1`, `μ = 0`, `σ² = 1`, `T = 2e`. Then `c = −1`, `w = 2`, `ρ̂ = 1`, curvature `3`, and the estimates are `1 + log 2` and `0`.
  - `witness_two`: `p = (1/2, 1/2)`, `μ = (0, 2)`, `σ² = (1, 1/3)`, `M = 2`, `T = 4e^{5/2}`. Then `A = 2`, `B = 3`, `c = 1/2`, `w = 2`, `ρ̂ = 5/2`, curvature `6`, and the estimates are `5/2 + log 2` and `3/2`.
- **Where each hypothesis is used.**
  - `A > 0`:
    - defines `c` and `μ̄`;
    - makes `(T/A)e^{−c}` positive, hence `w > 0`;
    - makes `Q′` strictly decreasing, which gives uniqueness, the maximum and strict concavity;
    - lets the root form be multiplied through by `A`.
  - `T > 0`: makes `w > 0`, so the update is a stationary point at all, and gives the log form. Strict concavity needs only `T ≥ 0`.
  - `M > 0`: only in part 3, where `log(T/M)` is the likelihood's own maximizer.
  - `σ_k² > 0`: only in expanding the quadratic terms into `Aρ²/2 − Bρ + C/2`.
  - Every hypothesis set is met by the two witnesses.
- **Trivial cases.**
  - With one component, `single_update` gives the posed closed form, and `witness_one` is an instance.
  - When the two estimates agree, `update_between` returns the common value with `w = M/A`. This is the posed check.

### Methods

**The objective.**
- Expanding the quadratic terms gives `Q(ρ) = −T e^{−ρ} − Mρ − (Aρ²/2 − Bρ + C/2)`.
- So `Q′(ρ) = T e^{−ρ} − M − Aρ + B = T e^{−ρ} − A(ρ − c)`, and `Q″ = −T e^{−ρ} − A < 0`.

**The closed form.**
- Stationarity reads `T e^{−ρ} = A(ρ − c)`. The left side is positive, so `ρ > c`.
- With `w = ρ − c` this becomes `w e^w = (T/A)e^{−c}`, which `W` inverts.
- `Q′` is strictly decreasing, so the stationary point is unique. The mean value theorem then gives `Q(ρ) − Q(ρ̂) = Q′(ξ)(ρ − ρ̂) < 0`, since `Q′(ξ)` has the sign of `ρ̂ − ξ`.
- Strict concavity follows from the strictly decreasing derivative.
- Taking logarithms of `T = A w e^{ρ̂}` gives the log form.

**The root form.**
- Dividing stationarity by `A` and writing `e^{α−ρ} = (T/A)e^{−ρ}` gives `e^u = ρ − c = α − u − c`.
- `u ↦ e^u + u + β` is strictly increasing. It is negative at `−|β| − 1` and nonnegative at `|β|`, so it has exactly one root.

**Between.**
- Write `L(ρ) = T e^{−ρ} − M`. It is strictly decreasing and vanishes at `log(T/M)`.
- Stationarity is `L(ρ̂) = A(ρ̂ − μ̄)`. So `ρ̂ − μ̄` and `log(T/M) − ρ̂` have the same sign.
- Trichotomy of `ρ̂` against `μ̄` then places `ρ̂` in each case.

**Curvature.** `−Q″(ρ̂) = A + T e^{−ρ̂}`, and stationarity replaces `T e^{−ρ̂}` by `Aw`.

**Response.**
- Write `φ(ρ) = ρ + log(ρ − c)`, so that `log T − log A = φ(ρ̂)`. `φ` is strictly increasing on `(c, ∞)`, so `ρ̂` increases with `T`.
- The difference `log T′ − log T = (ρ̂′ − ρ̂) + log((ρ̂′ − c)/(ρ̂ − c))` exceeds `ρ̂′ − ρ̂`, because the logarithm is positive.
- A common shift adds `Aδ` to `B` and `δ` to `c`, and leaves `(T e^δ/A)e^{−c−δ}` unchanged.

**The gain.**
- The response bound makes `s ↦ ρ̂(e^s)` 1-Lipschitz, hence continuous.
- `log A + φ` is a left inverse of it, with derivative `1 + 1/w ≠ 0`.
- The inverse-function theorem then gives the derivative `(1 + 1/w)⁻¹ = w/(1 + w)`.

**Witnesses.** Each witness's `W` argument is `2e²`, and uniqueness gives `W(2e²) = 2`.
