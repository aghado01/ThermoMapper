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
