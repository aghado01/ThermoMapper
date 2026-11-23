# Sampling-set kernels: lemmas

These are the candidate statements for [the sampling-set kernel brief](../../../issues/regression/deep-signals/briefs/sampling-set-kernel-statements-brief.md), sharpened for Lean. The coordinating session posed S43–S45 on 2026-11-23 from Foucart and Rauhut 2013, chapter 12. The brief's report records each change from the posed form and the proofs' methods.

## S43. Fourier samples on an arbitrary set

`Enthymemata/TimeFrequency/FourierSampleRecovery.lean`. Status: proof-closed on the standard axioms, not yet promoted.

- If 2s·(N − |T|) < N, vectors with at most s nonzeros are determined by their transforms on T.
- The comb attains equality, 2s·(N − |T|) = N, with two distinct vectors that agree on T.
- If s < √N/2 and |T| ≥ N − √N, the hypothesis holds.

## S44. Every Hadamard sampling set misses a sparse vector

`Enthymemata/TimeFrequency/HadamardCosets.lean` and `HadamardLowerBound.lean`. Status: proof-closed on the standard axioms, not yet promoted.

- Subgroups: G⊥ is a subgroup, 1̂_G = |G|·1_{G⊥}, |G|·|G⊥| = 2ⁿ and (G⊥)⊥ = G.
- If b + H misses T, the vector χ_b·1_{H⊥} is nonzero, has N/|H| nonzeros, and its transform vanishes on T.
- Lemma 12.5: a coset b + H inside Λ with |H| ≥ n/(8 log₂(1/κ)). The book's induction (12.24) needs a monotonicity condition, carried here.
- Theorem 12.8 and Corollary 12.9: ‖x‖₀ ≤ 16|T|/n, and |T| ≥ s·n/8 for unique recovery.
- Scope: the range of |T| is nonempty only for n ≥ 6, and the bound beats the trivial |T| + 1 exactly when n ≥ 16.

## S45. The energy of a flat spectrum at random times

`Enthymemata/TimeFrequency/RandomTimeEnergy.lean`. Status: proof-closed on the standard axioms, not yet promoted.

- Y = (1/m)·Σ|f(tₗ)|² has mean 1 and variance (E[S]/s² − 1)/m.
- Chebyshev: P(|Y − 1| ≥ τ) ≤ (E[S]/s² − 1)/(m τ²).
- The variance is ((2s² + 1)/(3s) − 1)/m for an interval and (1 − 1/s)/m for a Sidon set.
