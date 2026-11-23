# Support structure under the Fourier transform: lemmas

These are the candidate statements for [the support-structure brief](../../../issues/regression/deep-signals/briefs/support-structure-fourier-statements-brief.md), sharpened for Lean. The coordinating session posed S39–S40 on 2026-11-23 from Foucart and Rauhut 2013, chapter 12. The brief's report records each change from the posed form and the proofs' methods.

## S39. Two bases cannot both be sparse

`Enthymemata/TimeFrequency/FourierUncertainty.lean` and `FourierComb.lean`. Status: proof-closed on the standard axioms, not yet promoted.

- 1 ≤ μ₁·μ₂·‖x‖₀·‖z‖₀ for x = A·z, z = B·x, with entry bounds μ₁ and μ₂. The matrix form gives 1 ≤ μ²·‖x‖₀·‖z‖₀ and ‖x‖₀ + ‖z‖₀ ≥ 2/μ. Unitary matrices meet the hypothesis, with N·μ² ≥ 1.
- For the Fourier pair, ‖x‖₀·‖𝓕x‖₀ ≥ N and ‖x‖₀ + ‖𝓕x‖₀ ≥ 2√N.
- The comb has 𝓕c = n·c and attains both bounds. Off the comb, 𝓕c vanishes.
- Separation holds below 1/μ, and below √N for the Fourier pair. The comb shows √N cannot be included.

## S40. The fourth moment of a random time sample is an additive energy

`Enthymemata/TimeFrequency/SampleEnergy.lean` and `AdditiveEnergyCounts.lean`. Status: proof-closed on the standard axioms, not yet promoted.

- 𝔼|f|² = Σ|x|² and 𝔼|f|⁴ = Σ_{a+b=c+d} x(a)x(b)conj(x(c))conj(x(d)). For a flat spectrum, 𝔼|f|⁴ = E[S]/s².
- 2s² − s ≤ E[S] ≤ s³. A Sidon set gives 2s² − s, and a coset gives s³.
- An arithmetic progression with room gives 3E[S] = 2s³ + s, and so does an interval with 2s − 1 ≤ N.
- On a coset, |f|² is a pulse train of height s at N/s times.
