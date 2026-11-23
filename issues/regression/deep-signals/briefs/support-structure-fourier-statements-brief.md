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

## Report (Lean chip, 2026-11-23)

Both statements are proved without `sorry`, including both "if cheap" bullets, each with a witness. No posing was false.

**Modules.** Four modules sit in `lean/Enthymemata/TimeFrequency/`, beside `FullGridHann`, and the `TimeFrequency` barrel imports them.
- S39 is in `FourierUncertainty.lean` (the uncertainty principle and separation) and `FourierComb.lean` (the comb), in namespace `TimeFrequency.Uncertainty`.
- S40 is in `SampleEnergy.lean` (the moments) and `AdditiveEnergyCounts.lean` (the energy counts), in namespace `TimeFrequency.SampleEnergy`.
- The candidate note is `lean/Protolemmata/TimeFrequency/support-structure-fourier-lemmas.md`.

**Checks.** Every closed result prints `[propext, Classical.choice, Quot.sound]`: 8 in FourierUncertainty, 7 in FourierComb, 6 in SampleEnergy and 13 in AdditiveEnergyCounts. The build compiles from the committed sources (`--no-build` exits 0), and the meta-CI ledger marks the four files `PROOF-CLOSED`. Correction: this build was not lint-clean. A flexible `simp` in `AdditiveEnergyCounts.lean` was cleared with the S43–S45 commit. Mathlib holds no Fourier uncertainty inequality, so it is proved here. `FullGridHann.dft_correlation` was not needed.

### Per statement

**S39.**
- **‖·‖₀** is the new `l0 x`, the number of indices where x is nonzero, for values in any type with zero. It generalises `SupportRecovery.vsupp`, which is left unchanged.
- **Product and sum.**
  - `uncertainty_core` proves the bound with separate entry bounds μ₁ for A and μ₂ for B, beyond the posing.
  - `uncertainty_matrix` is the posed form, with Mathlib's inverse and `IsUnit M.det`.
  - `unitary_meets` is the unitary remark.
  - `unitary_entry_bound` is the satisfiability note, written N·μ² ≥ 1.
- **The Fourier pair.** `uncertainty_dft` is as posed, with 𝓕 = `ZMod.dft`.
- **The comb.**
  - N = n² is `ZMod (n ^ 2)` with n ≥ 1, and `comb n j` is 1 when n ∣ j.val.
  - `dft_comb`, `l0_comb` and `l0_dft_comb` give the comb's transform and supports, and `comb_attains` gives both equalities.
- **Samples off the comb.** `comb_off_samples` holds for every n ≥ 1, wider than the posed n ≥ 2.
  - It gives the count n² − n, the vanishing of 𝓕c off the comb, and the pair u, v.
  - u is c on its first (n + 1)/2 = ⌈n/2⌉ teeth, and v is −c on the rest.
- **Separation.**
  - `separation_matrix` is as posed.
  - `separation_dft` is stated with the unnormalised 𝓕 and threshold √N. It is equivalent to the posed normalised form, because rescaling z does not change its support.
  - `separation_dft_sharp` gives two representations of c with support sum n = √N: (c, 0), and (0, c/n), the unnormalised counterpart of the posed (0, c).
- **Witnesses.**
  - `hadamard_witness` is as posed: μ = 1/2, the matrix is its own inverse, and 1 = (1/2)²·2·2.
  - `uncertainty_dft_witness`: the comb at n = 2.

**S40.**
- **Moments.**
  - `synth x t` is f(t), and the mean over t is (Σₜ)/N.
  - `mean_sq` and `mean_fourth` hold, the latter as Σ_m |conv(m)|².
  - `mean_fourth_quad` is the posed quadruple sum, parametrized by d = a + b − c.
- **Flat spectrum.** `flat S` is s^(−1/2) on S. `flat_mean_sq` and `flat_mean_fourth` are as posed, and `flat_variance` writes the variance of |f|² as (Σₜ(|f|² − 1)²)/N.
- **Range.** `le_addEnergy_trivial`, `addEnergy_le_cube` and `flat_fourth_range` are as posed.
  - The lower end is attained by a Sidon set (`addEnergy_sidon`, `sidon_witness`).
  - The upper end is attained by any coset, for instance S = ZMod 4 (`interval_needs_room`).
- **No additive structure.** `addEnergy_sidon` takes the posed hypothesis. `sidon_witness` gives E[{0, 1, 3, 7}] = 28 in `ZMod 16`.
- **An interval.**
  - `addEnergy_interval` states 3·E[S] = 2s³ + s, the exact form of (2s³ + s)/3, for S the image of {0, …, s − 1} in `ZMod N` with 2s − 1 ≤ N.
  - `flat_fourth_interval` gives (2s² + 1)/(3s).
  - `interval_needs_room` gives E = 64, against the formula's 44, for S = ZMod 4.
- **A coset.** `addEnergy_coset` and `flat_fourth_coset` take S with x ∈ S ↔ x − g ∈ H for an `AddSubgroup` H. The comb's support, the multiples of n, is such a subgroup. `flat_fourth_comb`, added with the S43–S45 commit, states it: the multiples of n in ZMod (n²) are the subgroup generated by n, so the flat spectrum on the comb's teeth has fourth moment n.
- **Arithmetic progressions (if cheap): proved.** `addEnergy_ap` is as posed. The interval is its special case a = 0, d = 1.
- **The coset's pulse train (if cheap): proved.** `flat_coset_pulse` shows |f(t)|² ∈ {0, s} at every t, and #{t : |f(t)|² = s}·s = N.

### Methods

**One sup-norm argument for the uncertainty principle.** Let x = Az and z = Bx with |A| ≤ μ₁ and |B| ≤ μ₂ entrywise. Pick k₀ where |z| is largest, with value m > 0.
- Every |x_i| = |Σ_k A_ik z_k| ≤ μ₁·‖z‖₀·m, since only ‖z‖₀ terms are nonzero.
- Then m = |Σ_i B_{k₀i} x_i| ≤ μ₂·‖x‖₀·μ₁·‖z‖₀·m, and dividing by m gives 1 ≤ μ₁μ₂‖x‖₀‖z‖₀.
- The sum bound is AM–GM: (p + q)² ≥ 4pq ≥ 4/μ².
- **The Fourier pair.** 𝓕 has unit-modulus entries and 𝓕⁻¹ has entries of modulus 1/N, so the product is at least N.
- **Unitary matrices.** M⁻¹ = M*, with the same entry moduli. A unit column has Σ_k |M_kl|² = 1 ≤ N·μ².

**Separation** applies the sum bound to w = z′ − z, with Mw = x − x′. Since ‖x − x′‖₀ ≤ ‖x‖₀ + ‖x′‖₀, a nonzero w would give 2/μ ≤ ‖x‖₀ + ‖z‖₀ + ‖x′‖₀ + ‖z′‖₀ < 2/μ.

**The comb.** The multiples of n in ZMod (n²) are the images of m < n, injectively. Writing (n·m)·k as an integer cast, χ(−nmk) = e^{−2πi·m·k/n} = ωᵐ with ω = e^{−2πi·k/n}.
- **The root sum.** ωⁿ = 1. ω = 1 exactly when n ∣ k (`Complex.exp_eq_one_iff`). So Σ_{m<n} ωᵐ is n or (ωⁿ − 1)/(ω − 1) = 0, and 𝓕c = n·c.
- **Off the comb,** 𝓕c vanishes. The halves u and v of the comb satisfy u − v = c, so 𝓕u = 𝓕v there.

**Moments.** Orthogonality Σₜ χ(bt) = N·[b = 0] is Mathlib's `AddChar.sum_mulShift` for the primitive `stdAddChar`.
- **The second moment.** Expanding |f|² = Σ_{k,l} x_k·conj(x_l)·χ((k − l)t) gives Σₜ |f|² = N·Σ|x|².
- **The square.** f(t)² = Σ_m conv(m)·χ(mt), by reindexing b ↦ a + b. The second moment of f² is the fourth moment of f, so 𝔼|f|⁴ = Σ_m |conv(m)|². Expanding the square and reindexing m = a + b gives the quadruple sum.
- **A flat spectrum.** conv(m) = r(m)/s, with r(m) = #{(a, b) ∈ S² : a + b = m}. So 𝔼|f|⁴ = Σ_m r(m)²/s² = E[S]/s², by `Finset.addEnergy_eq_sum_sq`.

**Energy counts.**
- **Upper bound.** A quadruple is fixed by (a, b, c), so E ≤ s³.
- **Lower bound.** The trivial quadruples (a, b, a, b) and (a, b, b, a) number s² + s² − s, overlapping on a = b. A Sidon set has no others.
- **A coset.** It is closed under a + b − c, so every (a, b, c) ∈ S³ completes, and E = s³.
- **An arithmetic progression.** φ(i) = a + i·d satisfies φ(i) + φ(j) = φ(k) + φ(l) iff i + j = k + l. Otherwise ((i + j) − (k + l))·d = 0 with a difference in (0, 2s − 2]. So the count moves to ℕ.
- **The count in ℕ.** There E[{0, …, s − 1}] = Σ_m r(m)², and r(m) = min(m, s − 1) + 1 − (m + 1 − s) counts the integers in an interval. Splitting at m = s and reflecting the upper half gives Σ_{k<s} (k + 1)² + Σ_{k<s} k², which induction shows is (2s³ + s)/3.
- **The pulse train.** |f|² ≤ (Σ|x|)² = s pointwise. On a coset, 𝔼|f|² = 1 and 𝔼|f|⁴ = s, so Σₜ |f|²(s − |f|²) = sN − sN = 0 with nonnegative terms. Hence |f|² ∈ {0, s}, and the mean 1 counts N/s times at height s.
