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
