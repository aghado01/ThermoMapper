# Isometry with high probability lemmas

These are the candidate statements for [the isometry-probability brief](../../../issues/regression/deep-signals/briefs/isometry-probability-statements-brief.md), sharpened for Lean. The coordinating session posed S42 on 2026-11-23. The brief's report records each change from the posed form and the proofs' methods.

## S42. From concentration for one vector to the isometry condition

`Enthymemata/GenerativePrior/IsometryProbability.lean`, `ChiSquareTail.lean` and `GaussianRows.lean`. Status: proof-closed on the standard axioms, not yet promoted.

- `Concentrates μ A c m`: the strict event {t‖x‖² < |‖A_ω x‖² − ‖x‖²|} has measure at most 2·exp(−c·t²·m), for every x and every t in (0, 1).
- One subspace with a finite ρ-net, 0 ≤ ρ < 1/2: the bad event at level t/(1 − 2ρ) has measure at most 2·|U|·exp(−c·t²·m).
- The ball of a space of dimension s has a ρ-net with at most (1 + 2/ρ)^s points.
- With ρ₀ = 2/(e^{7/2} − 1): the bound 2·exp(−(3c/4)·δ²·m + (7/2)·s) for one subspace, 2P times that exponential for P subspaces, and 2P⁴·exp(−(3c/4)·δ²·m + 14k) for the generator, with the row counts that bring each below ε.
- The chi-square tail 2·exp(−m(t²/4 − t³/6)) ≤ 2·exp(−m·t²/12).
- Gaussian rows concentrate with (1/12, m), so 16/δ² · (14k + 4 ln P + ln(2/ε)) rows give the condition with probability at least 1 − ε.
