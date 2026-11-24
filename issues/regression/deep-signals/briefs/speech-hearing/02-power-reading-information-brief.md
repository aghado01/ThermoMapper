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
