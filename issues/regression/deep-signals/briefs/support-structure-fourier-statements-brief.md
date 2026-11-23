# Support structure under the Fourier transform: a Lean brief

Date: 2026-11-23. Status: **posed at the user's request on 2026-11-23** (asked "Pose the small exact statements from this dive as Lean briefs for the chip?", the user answered "Yes, pose them"). Drafted by the coordinating session after a reading of Foucart and Rauhut 2013. Sibling posed with it: [measurement-row isometry statements](measurement-row-isometry-statements-brief.md). This brief comes second.

## Why

Two exact facts say when a set of frequencies is hard to observe in time, and both turn on the additive structure of the set.

The first is the uncertainty principle for a pair of bases (Elad and Bruckstein; Donoho and Stark for the Fourier pair): a vector cannot be sparse in both. Its extremal case is the comb, which is its own Fourier transform. The comb shows what a fixed sampling lattice cannot do: all the frequencies off the comb, n² − n of them, carry no trace of a vector with n nonzeros. The same principle gives unique separation of a part sparse in time from a part sparse in frequency, up to the comb's threshold.

The second is the coordinating session's. Sample a signal with a flat spectrum on a set S at a uniformly random time. The fourth moment of the sample is the additive energy of S divided by |S|². It ranges from about 2 for a set with no additive structure to |S| for a coset of a subgroup, and an arithmetic progression sits at about 2|S|/3. A harmonic stack is an arithmetic progression of frequencies, so one random time sample of its power has a variance that grows with the number of harmonics. This is the exact form of the 1/s that slows concentration for structured sampling (Foucart and Rauhut, Exercise 12.8), and the comb is its extreme.

Every statement was checked numerically by the coordinating session: S39 on the Fourier matrix for N up to 25 and on random sparse vectors, S40 exactly on ZMod N for N up to 16, with random sets that wrap around. Nothing is formal. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **Existing Lean to read first:**
  - [FullGridHann.lean](../../../../lean/Enthymemata/TimeFrequency/FullGridHann.lean) uses `ZMod.dft` and `ZMod.stdAddChar` and proves `dft_correlation`, the transform of a correlation as a squared modulus. The fourth moment of S40 is the squared norm of that correlation, so the lemma may shorten the proof.
  - [PartialSupportRecovery.lean](../../../../lean/Enthymemata/PartialSupportRecovery.lean) defines `vsupp` for real vectors. S39 needs supports of complex vectors; reuse or generalise, and say which.
- **Mathlib:** `Finset.addEnergy` with the notation `E[s]` in `Mathlib.Combinatorics.Additive.Energy`; `ZMod.dft` in `Mathlib.Analysis.Fourier.ZMod`. Check whether the Fourier uncertainty inequality is already there before proving it.
- **Foucart and Rauhut 2013,** `D:\aghado01\bibliotecha\codices\Foucart2013\foucart_ch12_random_sampling_in_bounded_orthonormal_systems_converted.md`:
  - §12.2: Theorem 12.2 with its proof, Corollary 12.3, Proposition 12.4 and the paragraph after it on sampling off the comb.
  - Exercises 12.3 (separation) and 12.8 (concentration for one sparse vector).
  - `errata.md` in the same folder lists the source errata. None touches these statements.

## The statements

Numbering continues from S38 of the sibling brief. The posing is the coordinating session's. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions.** N ≥ 1. Vectors are complex functions on a finite index type of size N, or on ZMod N where the Fourier transform is meant. ‖x‖₀ is the number of indices where x is nonzero. 𝓕 is `ZMod.dft`, the transform without normalisation; a statement about supports is the same for the normalised transform N^(−1/2)·𝓕. χ is `ZMod.stdAddChar`. 𝔼ₜ is the average over t in ZMod N.

**S39. Two bases cannot both be sparse.**
- *Product and sum.* Let M be an invertible N×N complex matrix and μ a real with |M k l| ≤ μ and |M⁻¹ k l| ≤ μ for all k and l. If x = M·z and z ≠ 0, then 1 ≤ μ²·‖x‖₀·‖z‖₀ and ‖x‖₀ + ‖z‖₀ ≥ 2/μ. A unitary M with entries bounded by μ meets the hypothesis, since its inverse is its conjugate transpose.
- *The Fourier pair.* For x : ZMod N → ℂ nonzero, ‖x‖₀·‖𝓕 x‖₀ ≥ N and ‖x‖₀ + ‖𝓕 x‖₀ ≥ 2·√N.
- *The comb attains both.* Let N = n² with n ≥ 1 and c the indicator of the multiples of n in ZMod N. Then 𝓕 c = n·c, and ‖c‖₀ = ‖𝓕 c‖₀ = n.
- *Samples off the comb see nothing.* With N = n², n ≥ 2, and T the set of k in ZMod N that are not multiples of n, a set of n² − n frequencies: 𝓕 c vanishes on T. Hence there are distinct u and v, each with at most ⌈n/2⌉ nonzeros, with 𝓕 u = 𝓕 v on T.
- *Separation.* With M and μ as in the first bullet, if x + M·z = x′ + M·z′ with ‖x‖₀ + ‖z‖₀ < 1/μ and ‖x′‖₀ + ‖z′‖₀ < 1/μ, then x = x′ and z = z′. For the normalised Fourier transform the threshold is √N. It cannot be raised to "≤ √N": for N = n², the pairs (c, 0) and (0, c) both represent c, each with ‖·‖₀ sum equal to n.
- *A real witness.* For the 4×4 Hadamard matrix scaled by 1/2, μ = 1/2, and z = (1, 1, 0, 0) maps to (1, 0, 1, 0): the product bound holds with equality.
- *Satisfiability.* A unitary N×N matrix has an entry of modulus at least 1/√N, so the hypothesis of the first bullet forces μ ≥ 1/√N for unitary M; the Fourier and Hadamard matrices attain it. Record this beside the first bullet.

**S40. The fourth moment of a random time sample is an additive energy.**
- *Moments.* Let x : ZMod N → ℂ and f(t) = Σₖ x(k)·χ(k·t). Then 𝔼ₜ |f(t)|² = Σₖ |x(k)|², and 𝔼ₜ |f(t)|⁴ = Σ x(a)·x(b)·conj(x(c))·conj(x(d)), the sum over all a, b, c, d in ZMod N with a + b = c + d.
- *Flat spectrum.* Let S be a nonempty finite set of frequencies in ZMod N with s elements and x = s^(−1/2) on S and 0 elsewhere. Then 𝔼ₜ |f(t)|² = 1 and 𝔼ₜ |f(t)|⁴ = E[S]/s², with E[S] = `Finset.addEnergy S S`. So |f(t)|² at a uniformly random time has mean 1 and variance E[S]/s² − 1.
- *Range.* 2s² − s ≤ E[S] ≤ s³, so 2 − 1/s ≤ 𝔼ₜ |f(t)|⁴ ≤ s.
- *No additive structure.* If a + b = c + d with a, b, c, d in S forces {a, b} = {c, d}, then E[S] = 2s² − s. Witness: {0, 1, 3, 7} in ZMod 16.
- *An interval.* If S = {0, 1, …, s − 1} with 2s − 1 ≤ N, then E[S] = (2s³ + s)/3, so 𝔼ₜ |f(t)|⁴ = (2s² + 1)/(3s). The hypothesis 2s − 1 ≤ N is needed: S = ZMod 4 has E[S] = 64, where the formula gives 44.
- *A coset.* If S is a coset of a subgroup of ZMod N with s elements, then E[S] = s³ and 𝔼ₜ |f(t)|⁴ = s. The comb of S39 is this case.
- *Arithmetic progressions (if cheap).* For S = {a + i·d : 0 ≤ i < s} with i·d ≠ 0 in ZMod N for 0 < i ≤ 2s − 2, E[S] = (2s³ + s)/3.
- *The coset's pulse train (if cheap).* For S a coset with s elements, |f(t)|² equals s on N/s of the times and 0 on the rest.

## Scope and order

- **Order:** after S36–S38 of the sibling brief; S39, then S40. Every bullet is required except the two marked "if cheap".
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability and give an instance that meets it. The bounds of the *Range* bullet must come with sets that attain each end.
- **Placement** in the harness's stages as before, beside the other `ZMod` Fourier modules of `TimeFrequency`; name each module by what it states.
- **For a later brief:**
  - recovery of every s-sparse vector with s < √N/2 from any N − √N Fourier samples, and the comb as its threshold (Exercise 12.4);
  - the Hadamard form: any sampling set misses a sparse vector supported on a coset (the book's Theorem 12.8);
  - how the variance of S40 sets the number of random time samples, and the probabilistic statements (Theorem 12.12, Exercise 12.8);
  - a harmonic stack with decaying weights in place of the flat spectrum.
- **Left alone:** `src/`, `tests/`, `docs/`.

## Done

- S39 and S40 proved without `sorry`, with their witnesses, or returned with a counterexample and the corrected form proved.
- A report appended to this brief: the modules, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proofs concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example N = 1, s = 1, or n = 1 for the comb).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.
