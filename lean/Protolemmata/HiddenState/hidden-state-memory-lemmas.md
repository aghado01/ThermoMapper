# Hidden-state memory and lookahead lemmas

Candidate statements for [the hidden-state memory brief](../../../issues/regression/deep-signals/briefs/hidden-state-memory-statements-brief.md), as sharpened for Lean. The coordinating session posed S23–S27 on 2026-11-22 from Carmi 2014, chapters 14 and 8. The brief's report carries each change from the posed form and the proofs' methods.

All five are proof-closed in `Enthymemata/HiddenState/`, on the standard axioms. None is promoted yet.

## S23. Both log-odds maps contract by τ = tanh(Δ/4)

`LogOddsMaps.lean`. Both maps are one map, `mob A B C D ℓ = log((A + B·e^ℓ)/(C + D·e^ℓ))`, with f = mob p01 p11 p00 p10 and h = mob p10 p11 p00 p01.

- The derivative; `|mob′| ≤ τ`, with equality at ℓ* (or m*).
- The open range between log(A/C) and log(B/D), of length Δ; at λ₂ = 0 both maps are constant and Δ = τ = 0.
- τ = tanh(Δ/4) < 1.
- |λ₂| ≤ τ, with equality exactly when p00 = p11 or λ₂ = 0; f′ = λ₂ at log(p01/p10).

## S24, S25. The filter forgets at rate τ, and τ is sharp

`PathSums.lean` holds the generic path-sum identities. `FilterForgetting.lean` holds the rest.

- Conditioning is the recursion ℓ_t = f(ℓ_{t−1}) + λ_t.
- Forgetting is bounded by τ^k·|a − b| and by Δ·τ^(k−1). The same bounds cover restarts and forecasts.
- In probability the cost is Δ·τ^(k−1)/4; in Kullback–Leibler loss it is Δ²·τ^(2(k−1))/8.
- Figure 14.6 check values, as interval bounds.
- Sharpness at ℓ* for 0 ≤ ρ < τ, in both the start-free form and the Lipschitz form.
- A zero transition (p00 = 1) breaks forgetting.

## S26. Lookahead obeys the same two constants

`Lookahead.lean`.

- The smoothing posterior is ℓ_t + b_t.
- b_t lies in the range of h.
- Lookahead L and L′ differ by at most Δ·τ^(L−1).
- The mirror of S25 holds at m*, over terminal values.
- Beyond the brief: the gain of one more step is not O(ρ^L) for any ρ < τ.

## S27. The scalar linear-Gaussian chain

`ScalarKalman.lean`.

- The steady state has a unique positive root.
- C = a·P/Π, C² = (1 − q/Π)(1 − K), and |C| < 1.
- J⁻¹ = C^|t−s|·S_{n−max(s,t)}.
- The lookahead increments, the limit S_∞, the last row P·C^k, and the observation weights K·C^k.
- The edges at q = 0, and |C| < |a|.
- The Gaussian-conditioning form: J⁻¹ is the conditional covariance of x_0, …, x_n given y_0, …, y_n, in `GaussianConditioning.lean`.
