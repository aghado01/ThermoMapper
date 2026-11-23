# Partial-support recovery lemmas

Candidate statements for [the support-change recovery brief](../../../issues/regression/deep-signals/briefs/support-change-recovery-statements-brief.md), as sharpened for Lean. The coordinating session posed S33 on 2026-11-22 from Carmi 2014 §11.4.2, which cites Vaswani and Lu, Modified-CS, Proposition 1. The brief's report carries each change from the posed form and the proof's methods.

## S33. Recovery with a partly known support

**Status:** proof-closed on the standard axioms in `Enthymemata/PartialSupportRecovery.lean`; not yet promoted.

- **Uniqueness.** If every |T| + 2|Δ| columns are independent, x is the unique minimizer of |supp β \ T| subject to A·β = A·x.
- **Counting.** |T| + 2|Δ| = |N| + |Δ| + |Δe|. This is at most 2|N| exactly when |Δ| + |Δe| ≤ |N|, and with T = ∅ it is 2|N|.
- **Tightness.** A matrix whose kernel is spanned by the all-ones vector has every m − 1 columns independent, yet for every split of the indices into T, Δ and Δe it admits β ≠ x at the same objective value.
- **The sequence.** Solving the program at each step with T the previous support returns every x_t, when each step's requirement counts |N_t| plus the support change.
