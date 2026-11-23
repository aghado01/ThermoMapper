# Measurement-row isometry lemmas

These are the candidate statements for [the measurement-row isometry brief](../../../issues/regression/deep-signals/briefs/measurement-row-isometry-statements-brief.md), sharpened for Lean. The coordinating session posed S36–S38 on 2026-11-23 from Foucart and Rauhut 2013. The brief's report records each change from the posed form and the proofs' methods.

## S36. From a net to the whole subspace

`Enthymemata/GenerativePrior/IsometryFromNet.lean`. Status: proof-closed on the standard axioms, not yet promoted.

- A bound t on a ρ-net, 0 ≤ ρ < 1/2, gives |b(x, x)| ≤ (t/(1 − 2ρ))·‖x‖² and |b(x, y)| ≤ (t/(1 − 2ρ))·‖x‖·‖y‖ for a symmetric form.
- The same for ⟨Ax, Ay⟩ − ⟨x, y⟩, and `RangeRestrictedIsometry A G (t/(1 − 2ρ))` for a generator with range in one finite-dimensional subspace.
- No constant below 1/(1 − ρ)² can serve. At ρ = 1/√2 in the plane, no constant serves at all.

## S37. Whitened rows act as the projector onto the row space

`Enthymemata/GenerativePrior/WhitenedRows.lean`. Status: proof-closed on the standard axioms, not yet promoted.

- With orthonormal rows, W*∘W is the projection P onto (ker W)ᗮ, ‖Wx‖ = ‖Px‖ and ⟨Wx, Wy⟩ = ⟨Px, y⟩.
- Whitening keeps the kernel, and any two whitenings agree. Every map has one.
- On a finite set, the least ε under one scale is (b − a)/(b + a).

## S38. The frame bound

`Enthymemata/GenerativePrior/FrameBound.lean`. Status: proof-closed on the standard axioms, not yet promoted.

- L ≥ N/m. Equality forces tightness, and a tight frame of unit vectors has constant N/m.
