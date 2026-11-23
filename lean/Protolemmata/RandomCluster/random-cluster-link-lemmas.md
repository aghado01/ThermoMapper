# Random-cluster link lemmas

Candidate statements for [the random-cluster link brief](../../../issues/regression/deep-signals/briefs/random-cluster-link-statements-brief.md), as sharpened for Lean. The coordinating session posed S28–S32 on 2026-11-22. The brief's report carries each change from the posed form and the proofs' methods.

All five are proved on the standard axioms. They sit in `Lemmas/` as siblings of `RandomCluster.lean`, as the brief directs.

## S28. Opening one pair

`RandomClusterOpening.lean`.

- The cluster count is kept when x and y are joined, and drops by one otherwise.
- (1 − p)·W(ω⁺) = p·W(ω) when joined, and q·(1 − p)·W(ω⁺) = p·W(ω) when not.
- The conditional opening probability is p or ρ(p, q).
- Tools for the later statements: the pairing of each configuration with its opening, and the q ≥ 1 conditional bounds.

## S29, S30. One link and many links across a cut

`RandomClusterCut.lean`.

- **One link:**
  - it is open with probability ρ;
  - it is independent of every event that ignores it;
  - co-membership on one side is unchanged;
  - across, co-membership is P°(i ↔ x)·ρ·P°(y ↔ j);
  - along a path, it is the product of the link values.
- **The cut bound** for q ≥ 1, with its pe form 1 − e^{−βW} and the lower bound ρ.
- **Sharpness** on `Fin 2`.
- **Independence of two sides** with nothing across them, from the side product rule `W(a ⊔ b)·W(⊥) = W(a)·W(b)`.

## S31. Temperature and the cluster weight

`RandomClusterTemperature.lean`.

- The link value in β.
- Thresholds, and the half-point log(1 + q).
- The two-link criterion J_a/J_b ≥ R(q, ε).
- R > 1, and R decreases in q.
- Interval check values.
- The cut-graph window.
- The optional limits of R as q → 0 and q → ∞ are not formalized.

## S32. Symmetry

`RandomClusterSymmetry.lean`.

- Events and their images under an invariant permutation have equal probability.
- An invariant permutation is a cut-graph automorphism for β ≥ 0.
- On `ZMod n`, translations act on every cut graph.
