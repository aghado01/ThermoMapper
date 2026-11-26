I've mounted the Foucart2013 volume and read all of it, including the errata list. I'm starting with chapter 9, then chapters 7–8 and chapter 12, applying the corrected readings as I go.

Chapter 9 and the tool chapters are read and journaled; I'm now in chapter 12, at the lower bounds for structured sampling.

Chapter 12 is read and journaled, and chapter 14 (random signals, fixed dictionaries) is nearly done; chapters 6, 2 and 13 are next, then numeric checks.

Reading is done (chapters 2, 6, 13, 14 by statements plus notes). I'm journaling those and then running numeric checks on the statements I intend to carry forward.

The default Python lacks numpy; the 3.12.6 install has numpy and scipy, so I'm running the checks there.

Checks all passed, including a toy test of my reading of the whitening result. Journaling the checks and inferences, then the coverage audit and the report.

## Foucart 2013 dive

**My reading-list note was wrong on one point.** Chapter 12 is not the theory behind the whitening result in probe G4. It is the theory of the opposite regime, and the difference matters for the design.

### What I read
- **Whole:** `errata.md`, chapter 9 (except §9.4), §7.4–7.5, and chapter 12 §12.1–12.2 plus everything from its Notes onward.
- **By statement only:** chapters 2, 6, 8, 13, 14 and §12.3–12.6. Their long proofs are unread.
- **Not read:** Appendix A.
- **Missing from the corpus:** Appendix C (the covering-number statement Prop. C.3 that the net argument cites), and chapters 4, 5, 10.

### The concentration and covering tools, with constants

| Step | Statement |
|---|---|
| One vector (Lemma 9.8, Ex. 9.2) | P(\|‖Ax‖²/m − ‖x‖²\| ≥ t‖x‖²) ≤ 2exp(−c̃t²m); Gaussian or ±1 entries give 2exp(−m(t²/4 − t³/6)), so c̃ = 1/12 on (0,1) |
| One subspace (Thm 9.9, Remark 9.10a) | any s-dimensional subspace: P(‖A*A − Id‖ ≥ δ) ≤ 2exp(−(3c̃/4)δ²m + (7/2)s) |
| Many subspaces (Thm 9.11) | union bound; the count of subspaces enters only through its logarithm |
| Gaussian, one subspace (Thm 9.26) | singular values of A/√m within 1 ± (√(s/m) + t), each tail ≤ exp(−mt²/2) |
| Lower bound only (Thm 9.21, Gordon) | P(inf over T of ‖Ax‖ ≤ E_m − width(T) − t) ≤ exp(−t²/2) |

**What this gives for a ReLU generator (my derivation, a candidate).** With the piece count from S22, the Gaussian theorems give these row counts at failure probability 0.01:

| Code dim, widths | Two-sided ε = 0.2 | Two-sided ε = 0.5 | Lower bound, constant ½ | Lower bound, any constant |
|---|---|---|---|---|
| k = 2, one layer of 64 | 15,510 | 2,797 | 485 | 121 |
| k = 4, two layers of 64 | 43,365 | 7,821 | 1,136 | 284 |

- The two-sided isometry that the descent theorems assume costs far more rows than our probes have samples.
- The one-sided lower bound, which is all that uniqueness and the stability bound in `residual_error` use, is within reach.

### Chapter 12 and the whitening result

- **Whitening is a projector.** Whitening a fixed set of rows by their Gram gives the orthogonal projector onto their row space. It keeps the kernel, so identifiability is unchanged; only conditioning changes.
- **Its distortion is a spread of energy fractions.** A projector's distortion on secants is the spread of how much of each secant's energy lies inside the row space. A row space that contains the signals is a near-isometry on them for that reason alone.
- **Toy test, predictions fixed before the run, all four held.** Raw overlapping windowed rows gave distortion 0.97, whitened 0.096, Gaussian at the same count 0.33. G4 read 0.99, 0.17 and 0.29. Fourier rows on the signals' band gave 0.024; the same number off the band gave 0.9996.
- **So G4 is the matched regime.** The cost there is the linear dimension of the span the signals occupy. Chapter 12 is the incoherent regime, where rows are sampled at random from a system spread evenly over the sparsity basis, with these counts:
  - one fixed subspace (Thm 12.12): m ≥ (8/3)K²δ⁻² s ln(2s/ε);
  - one fixed sparse vector (Thm 12.20): m ≥ CK² s ln N ln(1/ε);
  - all sparse vectors (Thm 12.31): m ≥ CK²δ⁻² s ln⁴N.
- **What a fixed lattice cannot do.**
  - A comb of √N spikes is its own Fourier transform, so N − √N structured frequency samples cannot tell it from zero.
  - Any Hadamard sampling set of size m misses a vector with at most 16m/log₂N nonzeros.
  - A fixed matrix is never an isometry on an arbitrary point set (Remark 9.37); random column signs repair that.

### Other results that bear on the audio problem

- **Harmonic stacks are the hard case for random time sampling (mine, checked exactly).** For a flat spectrum on a support S of size s, the fourth moment of a random time sample is E(S)/s², with E(S) the additive energy. An arithmetic progression gives (2s² + 1)/(3s); an unstructured support gives 2 − 1/s. The per-sample variance is about 2s/3 for a harmonic stack, so the 1/(K²s) in Exercise 12.8 is attained.
- **Fixed dictionary, random signal (chapter 14).** With coherence ≤ c/ln N, and random support and signs, ℓ1 recovers from m ≥ Cs ln N on a tight frame. The authors warn that tests on random sparse signals say little about organised supports.
- **Preconditioning.** Reweighting rows and changing the sampling density brings the Legendre constant from √(2N−1) to a bounded one without changing the kernel. The book states √3; my grid check gives √2.
- **Structured maps with theorems (stated in the Notes, not proved there).** A random filter followed by regular decimation, and a Gabor system with a random window, both have m ≥ Cδ⁻² s ln²s ln²N.
- **Chapter 2.** Theorem 2.13 is our S33 with empty T. Prony's method (Thm 2.15) recovers s spikes from 2s Fourier coefficients.

### Lean candidates, not posed
1. The deterministic net step of Thm 9.9: a bound t on a ρ-net gives ‖B‖ ≤ t/(1 − 2ρ).
2. Thm 12.2 (‖x‖₀ + ‖z‖₀ ≥ 2√N/K), the comb as its witness, and the separation uniqueness that follows.
3. The fourth-moment identity with additive energy and its two extreme values.
4. Whitened rows act as the row-space projector with the same kernel.
5. ‖A‖² ≥ N/m, with equality exactly for tight frames.

### Where things are
- **Journal:** `D:\aghado01\bibliotecha\codices\Foucart2013\.doc-dive\20261123_181513`, entries N001–N011.
- **Check scripts:** `C:\Users\azrie\AppData\Local\Temp\claude\6b380889b4cf6b3a\d2557d22-3f0d-4e21-91f1-dea8a4234519\scratchpad\check_foucart.py` and `C:\Users\azrie\AppData\Local\Temp\claude\6b380889b4cf6b3a\d2557d22-3f0d-4e21-91f1-dea8a4234519\scratchpad\check_foucart2.py`.
- **Conversion remarks (files untouched):** three exercise items are promoted to headings (9.10, 2.11, 6.25), and the erratum note N059 sits above Remark 9.5 instead of below it.
- **Reading worth adding:** Appendix C and chapter 4 of this book.
