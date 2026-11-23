# Off-model decoding lemmas

These are the candidate statements for [the off-model decoding brief](../../../issues/regression/deep-signals/briefs/off-model-decoding-statements-brief.md), sharpened for Lean. The coordinating session posed S34 on 2026-11-22 as a correction of Carmi 2014, chapter 2, Lemma 3. The brief's report records each change from the posed form and the proof's methods.

## S34. Decoding a signal that lies off the model

**Status:** proof-closed on the standard axioms, in `Enthymemata/TimeFrequency/OffModelDecoding.lean`. It is not yet promoted.

- **The triangle inequality** for the sign-quotient `distance`.
- **The corrected bound:** `distance x xd ≤ distance x c + (2·(η + l2 (M x − M c)) + δ)/k`, for every c ∈ C.
  - With x ∈ C it reduces to `residual_error`.
  - With an off-model constant K the error is at most (1 + 2K/k)·distance x c + (2η + δ)/k.
- **The printed bound** (1/k)·l2 (M x − M c) **fails.** On two samples and one measurement the error is √(2509/2500) against a printed bound of 3/5.
- **The constant 2 is the best one.** For every κ < 2 some instance has an error above distance x c + (κ/k)·l2 (M x − M c).
- **The constants of M on the model do not bound the off-model error,** even when M is an isometry on C.
