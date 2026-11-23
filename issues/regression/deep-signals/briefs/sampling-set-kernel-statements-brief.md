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

## Report (Lean chip, 2026-11-23)

S43, S44 and S45 are proved without `sorry`, each with a witness. No posing was false. The book's proof of Lemma 12.5 has a gap in its induction, which the proof here closes. The lemma stands as stated (see S44).

**Modules.** All sit in `lean/Enthymemata/TimeFrequency/` beside the S39 and S40 modules, and the barrel imports them.
- `FourierSampleRecovery.lean` (namespace `TimeFrequency.Uncertainty`) holds S43.
- `RandomTimeEnergy.lean` (namespace `TimeFrequency.SampleEnergy`) holds S45.
- `HadamardCosets.lean` (namespace `TimeFrequency.Hadamard`) holds the first two bullets of S44.
- `HadamardLowerBound.lean` holds the lemma, the theorem, the count and the scope bullet of S44.
- The candidate note is `lean/Protolemmata/TimeFrequency/sampling-set-kernel-lemmas.md`.

**Checks.** Every closed result prints `[propext, Classical.choice, Quot.sound]`: 4 in FourierSampleRecovery, 7 in RandomTimeEnergy, 7 in HadamardCosets and 13 in HadamardLowerBound. The TimeFrequency tree builds without a warning from the committed sources (`--no-build` exits 0), and meta-CI marks the four files `PROOF-CLOSED`.

**A lint finding in an earlier module, cleared in the same commit.** `AdditiveEnergyCounts.lean` (S40) had a flexible `simp … at hp ⊢; exact hp`. It is now `simpa … using hp`. The S40 report called its build lint-clean, which was wrong for that line.

**An addition to S40, at the coordinating session's request.** `flat_fourth_comb` in `AdditiveEnergyCounts.lean` shows that the multiples of n in ZMod (n²) are the subgroup generated by n. So `flat_fourth_coset` applies, and the flat spectrum on the comb's teeth has fourth moment n. The proof writes a multiple k·n through its integer representative: the value of k·n in ZMod (n²) is k·n mod n², which n divides.

### Per bullet

**S43.**
- *Uniqueness.* `dft_samples_unique` is as posed, with T a `Finset (ZMod N)`.
- *The comb is the threshold.* `dft_samples_comb_sharp` is as posed: for even n, 2·(n/2)·(n² − |T|) = n², and two distinct vectors with at most n/2 nonzeros agree on T. They are the vectors of S39's `comb_off_samples`, since ⌈n/2⌉ = n/2 for even n.
- *The square-root form.* `dft_samples_sqrt` is as posed.
- *Witnesses.* `dft_samples_witness` gives two instances.
  - ZMod 9 with T the seven frequencies other than 0 and 1, and s = 2: 8 < 9.
  - ZMod 16 with the twelve frequencies from 4 on, and s = 1, for the square-root form.

  The comb bullet holds for every even n ≥ 2.
- *Trivial cases.*
  - s = 0: the hypothesis reads 0 < N, and both vectors are 0.
  - T everything: the hypothesis holds for every s, and the bullet says 𝓕 is injective.

**S45.**
- *Conventions.* The times are t : Fin m → Ω → ZMod N, each with law `uniformOn Set.univ`, the uniform law on ZMod N with its discrete σ-algebra. They are mutually independent (`iIndepFun`), and m ≥ 1. `sampledEnergy S t` is Y. The proofs use only pairwise independence.
- *Variance.* `sampledEnergy_mean` gives 𝔼Y = 1, and `sampledEnergy_variance` gives Var Y = (E[S]/s² − 1)/m. Both are as posed.
- *Chebyshev.* `sampledEnergy_chebyshev` is as posed, as a measure bound (`ENNReal.ofReal`).
- *Two supports.*
  - `sampledEnergy_variance_interval` gives ((2s² + 1)/(3s) − 1)/m for S = {0, …, s − 1} with s ≥ 1 and 2s − 1 ≤ N.
  - `sampledEnergy_variance_sidon` gives (1 − 1/s)/m when a + b = c + d in S forces {a, b} = {c, d}.
- *Witnesses.*
  - `uniform_times_witness`: the coordinates of the product of m uniform laws meet every hypothesis.
  - `sidon_seven`: {0, 1, 3} in ZMod 7 meets the Sidon hypothesis.

  The interval bullet needs only 2s − 1 ≤ N.
- *Reading.*
  - Let Ã = m^{−1/2}·(χ(k·tₗ))_{l,k} be the random sampling matrix of the Fourier system on ZMod N (constant K = 1), and let x be the flat vector s^{−1/2}·1_S. Then Y = ‖Ãx‖², with 𝔼Y = ‖x‖² = 1.
  - The exact variance runs from (1 − 1/s)/m for a Sidon support to (s − 1)/m for a coset, where E[S] = s³. An interval sits at ((2s² + 1)/(3s) − 1)/m ≈ (2s/3)/m.
  - For the same Chebyshev spread, a harmonic stack therefore needs about (2s/3)/(1 − 1/s) ≈ 2s/3 times the samples of an unstructured support.
  - Exercise 12.8's Bernstein bound for s-sparse x has exponent (m/(K²s))·(t²/2)/(1 + t/3). Its variance scale s/m is the worst case over supports: the coset end of the range above, not the Sidon end.

**S44.**
- *Conventions.* Γ = `Fin n → ZMod 2`, with dot j t = Σᵢ jᵢtᵢ in ZMod 2, `chi j t = (−1)^(j·t)` in ℂ, and `had x j = Σₜ x(t)·χ_j(t)`. `size G` counts a subgroup, and `l0` is S39's support count.
- *Subgroups.*
  - `perp G` is {λ : λ·g = 0 for all g ∈ G}. `mem_perp_iff_chi` shows it is the posed {λ : χ_λ(g) = 1 for all g ∈ G}.
  - `had_ind` is the posed transform of the indicator.
  - `card_mul_card_perp` gives |G|·|G⊥| = 2ⁿ and (G⊥)⊥ = G.
  - `had_had` gives x̂̂ = N·x.
- *The kernel vector of a coset.* `coset_kernel` is as posed. "b + H disjoint from T" reads ∀ h ∈ H, b + h ∉ T. The count of nonzeros is |H⊥| = 2ⁿ/|H|, an exact division.
  - `coset_witness`: H = {0}, b = 0, T the three nonzero frequencies of (ℤ/2)². This is the one-element-subgroup case the brief names, where the vector is the constant 1.
- *A coset inside every set (Lemma 12.5).* `coset_in_dense` is as posed, with log₂ as `logb 2` and N^(−3/4) as a real power.
  - **A gap in the book's induction for (12.24).** The step substitutes the lower bound for |Λ_{j−1}| into x ↦ x(x − 2^{j−1})/(N − 2^{j−1}), but this map increases only for x ≥ 2^{j−2}. The bound (12.24) itself is true, trivially so when its right side is not positive.
  - `iterate` proves κ^{2^j}(1 − T_j) ≤ |Λ_j|/N under T_j < 1. Here T_j is the book's (2^{j−1}/N)·Σ_{ℓ<j} κ^{−2^ℓ}, written as the recursion T_{j+1} = 2T_j + 2^jκ^{−2^j}/N.
  - The monotonicity condition at each earlier step follows from T_j < 1, and T_p < 1 is what the book's final estimate shows. So the lemma's proof goes through with the condition carried.
- *The theorem (12.8).* `hadamard_kernel_sparse` is as posed, with the range of m written `SampleRange n m`: 10·ln 2·N^{1/4} ≤ m ≤ N/2.
- *The count (12.9).* `hadamard_sample_count` is as posed: if no two distinct vectors with at most s nonzeros have transforms that agree on T, then s·n/8 ≤ |T|.
- *Where the theorem says something.*
  - `kernel_vector_trivial`: a nonzero x with x̂ = 0 on T and at most |T| + 1 nonzeros exists whenever |T| < N. This is the dimension count, and it needs |T| < N: for T = Γ the transform is injective.
  - `sampleRange_needs_six`: the range of m is nonempty only for n ≥ 6.
  - `bound_below_iff`: in the range, 16m/n < m + 1 exactly when n ≥ 16. For 6 ≤ n ≤ 15 the range forces m ≥ 15, and then 16m/n ≥ m + 1.
  - `sampleRange_instances`: (n, m) = (6, 20) and (16, 111), the second at the smallest n where the theorem beats the trivial count.
  - `hadamard_witness`: a set of 111 frequencies in (ℤ/2)¹⁶ meets the hypotheses of the theorem and the count. Through the theorem's reduction it also meets those of the lemma, with Λ the complement. The count's uniqueness hypothesis holds trivially at s = 0.
- *Trivial cases.*
  - With a one-element subgroup the coset bullet gives the constant vector with N nonzeros.
  - When n/(8·log₂(1/κ)) ≤ 1 the lemma is met by H = {0}. Its proof takes that branch first.

### Methods

**S43.**
- If u ≠ v, then w = u − v has at most 2s nonzeros, and 𝓕w vanishes on T, so ‖𝓕w‖₀ ≤ N − |T|.
- S39's uncertainty principle ‖w‖₀·‖𝓕w‖₀ ≥ N then contradicts 2s(N − |T|) < N.
- Sharpness is S39's comb: off the multiples of n, 𝓕 of the comb vanishes. The comb splits into two vectors of n/2 teeth each, and n·n = N.
- The square-root form is arithmetic: N − |T| ≤ √N and 2s < √N give 2s(N − |T|) < N.

**S45.**
- For a uniform time, 𝔼g(t) = N^{−1}Σₖg(k): the law's integral is a finite sum with weights 1/N.
- With Xₗ = |f(tₗ)|², S40 gives 𝔼Xₗ = 1 and 𝔼(Xₗ − 1)² = E[S]/s² − 1. Each Xₗ is bounded, so it is in L².
- Independence passes to the Xₗ. Var(Σₗ Xₗ) = Σₗ Var Xₗ, and Var(Y) = m^{−2}·m·Var X₁.
- Chebyshev's inequality is Mathlib's `meas_ge_le_variance_div_sq` at the mean 1.
- The two supports substitute S40's values: E[S] = (2s³ + s)/3 for an interval, and 2s² − s for a Sidon set.

**S44, subgroups.**
- The character sum over a subgroup is |G| on G⊥ and 0 off it. Off G⊥, some g₀ ∈ G has χ_λ(g₀) = −1, and the shift g ↦ g + g₀ permutes G, so the sum equals its own negative.
- This gives the transform of 1_G, and with G = Γ the orthogonality Σ_j χ_j(w) = N·[w = 0]. Then x̂̂ = N·x, because each element of (ℤ/2)ⁿ is its own inverse.
- Transforming 1_G twice gives N·1_G = |G|·|G⊥|·1_{(G⊥)⊥}. Evaluating at 0 gives |G||G⊥| = N, and comparing supports gives (G⊥)⊥ = G.
- For the coset vector, χ_b·χ_j = χ_{b+j}, so x̂(j) = |H⊥|·[b + j ∈ (H⊥)⊥ = H].
- For j ∈ T, b + j ∈ H would put j = b + (b + j) in b + H.

**S44, Lemma 12.5.** The construction keeps a set L and a subgroup K with L + K ⊆ Λ.
- One step picks γ ∉ K and passes to L' = L ∩ (γ + L) and K' = K ∪ (γ + K).
  - K' is a subgroup of twice the size.
  - L' + K' ⊆ Λ, since a + (k + γ) = (a + γ) + k with a + γ ∈ L.
- Averaging chooses γ:
  - Σ_γ |L ∩ (γ + L)| = |L|², each a ∈ L pairing with every b ∈ L through γ = a + b.
  - The terms with γ ∈ K add up to at most |K|·|L|.
  - So some γ ∉ K has (N − |K|)·|L'| ≥ |L|² − |K|·|L|.
- In x = |L|/N and e = |K|/N this reads x' ≥ x(x − e), using x' ≥ 0 and e ≤ 1.
- **The corrected induction.** Put A = κ^{2^j}, ε_j = 2^jκ^{−2^j}/N, so that e = Aε_j. If x ≥ y := A(1 − T_j) and y ≥ e/2, then x(x − e) ≥ y(y − e), since (x − y)(x + y − e) ≥ 0. Moreover y(y − e) − A²(1 − T_{j+1}) = A²(T_j² + ε_jT_j) ≥ 0. The condition y ≥ e/2 is 1 − T_j ≥ ε_j/2, which T_{j+1} = 2T_j + ε_j < 1 implies.
- **Choice of p and the final count.**
  - Take p minimal with r := n/(8 log₂(1/κ)) ≤ 2^p; the case r ≤ 1 is H = {0}.
  - By induction T_p ≤ p·2^{p−1}·u^{2^{p−1}}/N with u = 1/κ.
  - u^{2^{p−1}} = 2^{log₂(1/κ)·2^{p−1}} < 2^{n/8}, by 2^{p−1} < r.
  - 1/log₂(1/κ) ≤ N^{3/4}/10 gives p·2^{p−1} < n·r ≤ n²·2^{3n/4}/80. The same chain gives p ≤ n, so every step has |K| < N.
  - Hence T_p < (n²/80)·2^{7n/8}/2^n ≤ 1, by n² ≤ 80·2^{n/8}.
  - That last inequality is n¹⁶ ≤ 80⁸·2ⁿ: checked for n ≤ 32, then carried up by (k + 1)¹⁶ ≤ 2k¹⁶ for k ≥ 32, from (1 + 1/k)¹⁶ ≤ e^{1/2} < 2. Its margin is smallest near n = 23.
- With T_p < 1 the bound gives |L_p| > 0. Any b ∈ L_p and H = K_p work, with |H| = 2^p ≥ r.

**S44, Theorem 12.8 and Corollary 12.9.**
- Take Λ = Γ \ T and x = m/N ∈ (0, 1/2], so κ = 1 − x.
- From ln y ≤ y − 1, log₂(1/κ) ≥ x/ln 2 ≥ 10N^{−3/4}.
- Concavity of ln between 1 and 1/2, with 1 − x = (1 − 2x)·1 + 2x·(1/2), gives log₂(1/κ) ≤ 2x.
- The lemma's coset b + H misses T, so the coset vector has x̂ = 0 on T and N/|H| ≤ 8 log₂(1/κ)·N/n ≤ 16m/n nonzeros.
- For the count: a vector with fewer than 2s nonzeros splits as u − v with at most s nonzeros each. If the kernel vector had fewer than 2s, then u and v would agree on T, so u = v and x = 0. Hence 2s ≤ 16m/n.
- The scope facts are arithmetic with q = 2^{n/4}, so q⁴ = N.
  - A nonempty range forces 20 ln 2 ≤ q³. For n ≤ 5 this would need q¹² ≥ 13.8⁴ > 32³ ≥ q¹².
  - For n ≥ 6, q ≥ 2.8 gives m ≥ 19. So m(16 − n) ≥ n for n ≤ 15, that is, 16m/n ≥ m + 1.
