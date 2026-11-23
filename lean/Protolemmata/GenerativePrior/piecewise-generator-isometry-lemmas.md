# Piecewise generator isometry lemmas

These are the candidate statements for [the piecewise-generator brief](../../../issues/regression/deep-signals/briefs/piecewise-generator-isometry-statements-brief.md), sharpened for Lean. The coordinating session posed S41 on 2026-11-23. The brief's report records each change from the posed form and the proofs' methods.

## S41. A generator with many linear pieces

`Enthymemata/GenerativePrior/PiecewiseIsometry.lean` and `ReluPieces.lean`. Status: proof-closed on the standard axioms, not yet promoted.

- The isometry on the four-fold spans of a covering family gives `RangeRestrictedIsometry`, directly or through nets.
- A lower bound on the pair spans gives the one-sided bound, separation and stability.
- P pieces of dimension at most k give at most P⁴ four-fold spans (dimension at most 4k) and P² pair spans (dimension at most 2k).
- In ℝ⁴ the pair spans do not give the two-sided condition: the ratio (1 + τ²)/(4τ²) is unbounded.
- One ReLU layer with nonzero rows is covered by the masked maps of its strict patterns. A zero row has no cells.
- Open: depth.
