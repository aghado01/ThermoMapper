# Sampling-set kernels: a Lean brief

Date: 2026-11-23. Status: **posed at the user's request on 2026-11-23** ("lets queue those follow ups next"). Drafted by the coordinating session. It follows [support structure under the Fourier transform](support-structure-fourier-statements-brief.md) (S39–S40), whose later-brief list named it. Siblings posed with it: [piecewise generator isometry statements](piecewise-generator-isometry-statements-brief.md) and [isometry with high probability](isometry-probability-statements-brief.md). This brief comes last of the three.

## Why

S39 showed one sampling set that fails: the frequencies off the comb. Three statements complete the picture of what a set of samples can and cannot determine.

- **S43** turns the uncertainty principle into a recovery statement for an arbitrary set of Fourier samples, with the comb as its exact threshold.
- **S44** is the Hadamard counterpart from Foucart and Rauhut §12.2: every sampling set, structured or not, misses a sparse vector supported on a coset. Its count is what puts ln N, where Gaussian rows need ln(N/s), into the number of samples for a bounded orthonormal system.
- **S45** is the positive side for random times: the variance of the sampled energy of a flat spectrum is the additive energy of S40 divided by the number of samples, so a harmonic stack needs about 2s/3 times the samples of an unstructured support for the same spread.

S43 and S45 are the coordinating session's. S43 was checked by brute force for N up to 9, S44's first two bullets on every subgroup of (ℤ/2)ⁿ for n up to 4. The combinatorial lemma and the theorem of S44 are the book's and were not checked numerically: their content begins at sizes no enumeration reaches. Nothing is formal. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **Existing Lean to read first:** the S39 and S40 modules of the sibling brief, for the support count, the Fourier uncertainty inequality, the comb and the fourth moment.
- **Mathlib:** `AddChar` and its orthogonality lemmas for the characters of (ℤ/2)ⁿ; `ProbabilityTheory.IndepFun.variance_sum` and Chebyshev's inequality `meas_ge_le_variance_div_sq` for S45. Confirm the names before relying on them.
- **Foucart and Rauhut 2013,** `D:\aghado01\bibliotecha\codices\Foucart2013\foucart_ch12_random_sampling_in_bounded_orthonormal_systems_converted.md`:
  - §12.2: Lemma 12.5 with its proof, Remark 12.6, Proposition 12.7, Theorem 12.8, Corollary 12.9;
  - Exercises 12.4 and 12.8.
  - `errata.md` in the same folder lists the source errata. None is recorded against these statements; read the proof of Lemma 12.5 critically all the same.

## The statements

Numbering continues from S42. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions.** As in S39 and S40: N ≥ 1, ‖x‖₀ counts nonzeros, 𝓕 is `ZMod.dft`. For S44 the group is Γ = (ℤ/2)ⁿ with N = 2ⁿ elements, χ_j(t) = (−1)^(j·t) are its characters, and x̂(j) = Σₜ x(t)·χ_j(t) is the Hadamard transform without normalisation.

**S43. Fourier samples on an arbitrary set.**
- *Uniqueness.* Let T be a set of frequencies in ZMod N and s a natural number with 2s·(N − |T|) < N. If u and v each have at most s nonzeros and 𝓕 u = 𝓕 v on T, then u = v.
- *The comb is the threshold.* For N = n² with n even, T the non-multiples of n and s = n/2, the product 2s·(N − |T|) equals N, and the vectors u and v of S39 are distinct with 𝓕 u = 𝓕 v on T. So "<" cannot be relaxed to "≤".
- *The square-root form.* If s < √N/2 and |T| ≥ N − √N, the hypothesis of the first bullet holds.

**S44. Every Hadamard sampling set misses a sparse vector.**
- *Subgroups.* For a subgroup G of Γ put G⊥ = {λ : χ_λ(g) = 1 for all g in G}. Then G⊥ is a subgroup, the transform of the indicator of G is |G| times the indicator of G⊥, |G|·|G⊥| = 2ⁿ, and (G⊥)⊥ = G.
- *The kernel vector of a coset.* Let T be a set of frequencies, H a subgroup and b an element with b + H disjoint from T. Then x(k) = χ_b(k) on H⊥ and 0 elsewhere is nonzero, has exactly N/|H| nonzeros, and x̂ vanishes on T.
- *A coset inside every set* (the book's Lemma 12.5). Let Λ be a nonempty subset of Γ and κ = |Λ|/N with log₂(1/κ) ≥ 10·N^(−3/4). Then some coset b + H of a subgroup H lies in Λ with |H| ≥ n/(8·log₂(1/κ)).
- *The theorem* (Theorem 12.8). Let T have m elements with 10·ln 2·N^(1/4) ≤ m ≤ N/2. Then some nonzero x has x̂ = 0 on T and ‖x‖₀ ≤ 16m/n.
- *The count* (Corollary 12.9). Under the same bounds on m, if no two distinct vectors with at most s nonzeros have transforms that agree on T, then m ≥ s·n/8.
- *Where the theorem says something.* A nonzero vector in the kernel of m linear conditions with at most m + 1 nonzeros always exists. Under the hypothesis on m, the bound 16m/n is below m + 1 only when n ≥ 16, and the hypothesis on m is satisfiable only when N^(3/4) ≥ 20·ln 2, that is n ≥ 6. Record both beside the theorem, and give a satisfying instance.

**S45. The energy of a flat spectrum at random times.**
- *Variance.* Let S be a set of s ≥ 1 frequencies in ZMod N, f the flat-spectrum signal of S40, and t₁, …, t_m independent and uniform on ZMod N. Put Y = (1/m)·Σₗ |f(tₗ)|². Then Y has mean 1 and variance (E[S]/s² − 1)/m.
- *Chebyshev.* For τ > 0, the probability that |Y − 1| ≥ τ is at most (E[S]/s² − 1)/(m·τ²).
- *Two supports.* For an interval S with 2s − 1 ≤ N the variance is ((2s² + 1)/(3s) − 1)/m. For a set with all pairwise sums distinct it is (1 − 1/s)/m.
- *Reading (prose in the report, no proof needed).* Y is ‖Ã x‖² for the random sampling matrix of the Fourier system and the flat vector x on S. Compare the factor 1/s in the exponent of the book's Exercise 12.8.

## Scope and order

- **Order:** after S41 and S42. Within this brief: S43, then S45, then S44. S43, S45 and the first two bullets of S44 are required. The lemma, the theorem and the count of S44 are required unless the induction of Lemma 12.5 proves long; then return the rest first and report what remains.
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability and give an instance that meets it. For the lemma of S44 note that a single point is a coset of the trivial subgroup, so the conclusion is trivial whenever n/(8·log₂(1/κ)) ≤ 1.
- **Placement** beside the S39 and S40 modules; name each module by what it states.
- **For a later brief:** the same statements for a general finite abelian group; a lower bound on the spread of Y to match Chebyshev's upper bound; the exponential concentration of Exercise 12.8.
- **Left alone:** `src/`, `tests/`, `docs/`.

## Done

- S43–S45 proved without `sorry`, with their witnesses, or returned with a counterexample and the corrected form proved; any bullet left open is named with what it lacks.
- A report appended to this brief: the modules, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proofs concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example s = 0, T everything, n = 0, or a subgroup of one element).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.
