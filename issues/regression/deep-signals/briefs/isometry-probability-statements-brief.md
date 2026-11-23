# Isometry with high probability: a Lean brief

Date: 2026-11-23. Status: **posed at the user's request on 2026-11-23** ("lets queue those follow ups next"). Drafted by the coordinating session. It follows [measurement-row isometry statements](measurement-row-isometry-statements-brief.md) (S36–S38) and [piecewise generator isometry statements](piecewise-generator-isometry-statements-brief.md) (S41), and uses both. Sibling posed with them: [sampling-set kernels](sampling-set-kernel-statements-brief.md).

## Why

S36 and S41 are deterministic: a bound on a net gives the isometry on a subspace, and the isometry on the spans of four pieces gives the condition of S19. This brief adds the probability. Foucart and Rauhut prove their Theorems 9.9 and 9.11 for any random matrix that satisfies one concentration inequality for a single vector, and Remark 9.10(a) notes that the argument holds on any subspace. S42 states that route for a random linear map, carries it to a generator with P pieces, and ends in a row count with every constant explicit. Its last part shows that Gaussian rows satisfy the concentration inequality, so the hypothesis is not empty.

The row count this gives is large. For a code of dimension 4 behind two layers of 64 units, an isometry constant of 0.2 at failure probability 0.01 asks for about 72,800 Gaussian rows. Having the count exact is the point: it says the two-sided condition is far out of reach at the sizes of our probes, by the theorem's own arithmetic.

The carry-through to the generator and the row count are the coordinating session's. The chi-square bound was checked against exact tails for m from 1 to 1000, and the arithmetic of the constants was checked numerically. Nothing is formal. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **Existing Lean to read first:**
  - [IsometryFromNet.lean](../../../../lean/Enthymemata/GenerativePrior/IsometryFromNet.lean) for `IsBallNet` and `isometry_of_net`, and the S41 module once it exists.
  - [GaussianWeightMoment.lean](../../../../lean/Enthymemata/GenerativePrior/GaussianWeightMoment.lean) and [GaussianConditioning.lean](../../../../lean/Enthymemata/HiddenState/GaussianConditioning.lean), which already work with Gaussian laws in the harness. Take their conventions for a Gaussian variable where they fit.
  - `BgpCovering.lean` and `BassContractionCover.lean` hold covering arguments; check them before proving the net count.
- **Foucart and Rauhut 2013,** `D:\aghado01\bibliotecha\codices\Foucart2013\foucart_ch09_sparse_recovery_with_random_matrices_converted.md`:
  - sections "Concentration Inequality" and "Proof of the RIP": Lemma 9.8, Theorem 9.9 with its proof, Remark 9.10, (9.15), Theorem 9.11;
  - Exercise 9.2 for the Gaussian constant.
  - **Corrected reading** (`errata.md`, entries N061 and N068): the concentration event must be strict. As printed with "≥", the inequality fails at x = 0. The statements below use the strict event.
  - The net count is the book's Proposition C.3, in an appendix the folder does not hold. Its proof is the standard volume comparison: a maximal ρ-separated subset of the ball is a ρ-net, and balls of radius ρ/2 about its points are disjoint inside the ball of radius 1 + ρ/2.

## The statements

Numbering continues from S41. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions.** (Ω, μ) is a probability space and A assigns to each ω a linear map A_ω : E → F between real inner product spaces. For reals c̃ > 0 and m > 0, say A concentrates with (c̃, m) when for every x in E and every t in (0, 1),

μ{ω : |‖A_ω x‖² − ‖x‖²| > t·‖x‖²} ≤ 2·exp(−c̃·t²·m).

Probabilities of sets not known to be measurable are outer measures; say where measurability is needed.

**S42. From concentration for one vector to the isometry condition.**
- *One subspace, given a net.* Let A concentrate with (c̃, m), V be a subspace of finite dimension, U a finite ρ-net of the ball of V with 0 ≤ ρ < 1/2, and t in (0, 1). Then μ{ω : some x in V has |‖A_ω x‖² − ‖x‖²| > (t/(1 − 2ρ))·‖x‖²} ≤ 2·|U|·exp(−c̃·t²·m).
- *Nets with the volume count.* The ball of a real inner product space of dimension s has, for every ρ > 0, a finite ρ-net with at most (1 + 2/ρ)^s points.
- *The book's constants.* With ρ₀ = 2/(e^(7/2) − 1): ln(1 + 2/ρ₀) = 7/2 and (1 − 2ρ₀)² ≥ 3/4. Hence if A concentrates with (c̃, m), V has dimension at most s and δ is in (0, 1), then μ{ω : some x in V has |‖A_ω x‖² − ‖x‖²| > δ·‖x‖²} ≤ 2·exp(−(3c̃/4)·δ²·m + (7/2)·s). This is at most ε whenever m ≥ (2/(3c̃))·δ⁻²·(7s + 2·ln(2/ε)).
- *Many subspaces.* For a finite family of P subspaces, each of dimension at most d, the probability that some member has some x with |‖A_ω x‖² − ‖x‖²| > δ·‖x‖² is at most 2·P·exp(−(3c̃/4)·δ²·m + (7/2)·d).
- *The generator.* Let a family of P subspaces of E, each of dimension at most k, cover G in the sense of S41. If A concentrates with (c̃, m) and δ is in (0, 1), then μ{ω : `RangeRestrictedIsometry A_ω G δ` fails} ≤ 2·P⁴·exp(−(3c̃/4)·δ²·m + 14k). This is at most ε whenever m ≥ (4/(3c̃·δ²))·(14k + 4·ln P + ln(2/ε)).
- *A chi-square tail.* Let Z₁, …, Z_m be independent standard normal variables and t in (0, 1). Then μ{|(1/m)·Σ Zₗ² − 1| > t} ≤ 2·exp(−m·(t²/4 − t³/6)) ≤ 2·exp(−m·t²/12).
- *Gaussian rows concentrate.* Let g₁, …, g_m be independent standard Gaussian vectors of E = ℝⁿ and A_ω x = m^(−1/2)·(⟨gₗ(ω), x⟩)ₗ. Then A concentrates with (1/12, m). With the fifth bullet: `RangeRestrictedIsometry A_ω G δ` holds off a set of probability at most ε whenever m ≥ (16/δ²)·(14k + 4·ln P + ln(2/ε)).

## Scope and order

- **Order:** after S41. The bullets are in dependency order. The first five are required. The chi-square tail is required. The last bullet is required if the harness's Gaussian conventions make the reduction to the chi-square tail direct; otherwise return it with a statement of what is missing.
- **If the net count proves long,** close the third, fourth and fifth bullets with the count as a hypothesis first, then return to it.
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability. A point mass on an isometry concentrates for a trivial reason; the Gaussian bullet is the witness that matters, so say plainly which bullets rest on the trivial witness alone if it stays open. Check the row-count bullets at one numeric instance: k = 4, ln P = 8·ln(16e), δ = 1/5, ε = 1/100 and c̃ = 1/12 give a threshold of about 72,808.5, so 72,809 rows suffice.
- **Placement** beside `IsometryFromNet` in `GenerativePrior`; name each module by what it states.
- **For a later brief:**
  - the Gaussian route through Gordon's comparison (the book's Theorems 9.21 and 9.26), which gives smaller counts and the one-sided bound;
  - subgaussian rows (Lemma 9.8) and rows sampled from a bounded orthonormal system (Theorem 12.12, which needs a matrix Bernstein inequality).
- **Left alone:** `src/`, `tests/`, `docs/`.

## Done

- S42 proved without `sorry`, with its witnesses, or returned with a counterexample and the corrected form proved; any bullet left open is named with what it lacks.
- A report appended to this brief: the modules, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proofs concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example s = 0, P = 1, or a bound that exceeds 1).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.

## Report (Lean chip, 2026-11-23)

Every bullet is proved without `sorry`, the Gaussian bullet included, each with a witness. No posing was false.

**Modules.** All three sit in `lean/Enthymemata/GenerativePrior/`, in namespace `GenerativePrior`, and the barrel imports them.
- `IsometryProbability.lean` holds the first five bullets. It imports `PiecewiseIsometry` (S41) and `BassContractionCover` (the volume count).
- `ChiSquareTail.lean` holds the chi-square tail. It needs only Mathlib.
- `GaussianRows.lean` holds the Gaussian bullet and the end-to-end witness.
- The candidate note is `lean/Protolemmata/GenerativePrior/isometry-probability-lemmas.md`.

**Checks.** Every closed result prints `[propext, Classical.choice, Quot.sound]`: 10 in IsometryProbability, 5 in ChiSquareTail and 5 in GaussianRows. The GenerativePrior tree builds without a warning from the committed sources (`--no-build` exits 0), and meta-CI marks the three files `PROOF-CLOSED`.

**Lint findings in earlier modules, cleared in the same commit.** The standard linter flagged these lines when they were built. The S41 report called its build lint-clean, which was wrong.
- `PiecewiseIsometry.lean` (S41): two flexible `simp` calls in `pair_defect` and `pair_spans_not_enough`. Each is replaced by the `simp only` set it used.
- `ReluPieces.lean` (S41) and `GaussianConditioning.lean` (the S27 Gaussian form): `dense_offHyperplanes` and `hasGaussianLaw_lin_pair` took `Fintype` instances their statements do not use. They now take `Finite`, which every caller's `Fintype` supplies.

### Per bullet
- **Conventions.** `Concentrates μ A c m` is the posed notion with the strict event t‖x‖² < |‖A_ω x‖² − ‖x‖²|, per errata N061/N068. Probabilities are outer measures throughout. No bullet before the Gaussian one needs measurability. The Gaussian bullet needs each gₗ measurable, which its law already requires.
- **One subspace, given a net.** `subspaceBad_le` is as posed. `subspaceBad A V δ` is the event that some x in V has δ‖x‖² < |‖A_ω x‖² − ‖x‖²|.
- **Nets with the volume count.** `exists_ballNet_card` is as posed, for every finite-dimensional real inner product space. It is applied to each subspace as a space in its own right.
- **The book's constants.**
  - `rho0_facts` gives 0 < ρ₀ < 1/2, ln(1 + 2/ρ₀) = 7/2 and (1 − 2ρ₀)² ≥ 3/4.
  - `subspaceBad_le_exp` is the posed bound. It takes c ≥ 0 and m ≥ 0, weaker than the posed c̃ > 0 and m > 0.
  - `subspace_rows` is the row count.
- **Many subspaces.** `family_bad_le` is as posed, over a finite index type.
- **The generator.** `generator_bad_le` is as posed, with P the size of the index type. `generator_rows` adds P ≥ 1; with P = 0 the bound is 0 and there is nothing to prove.
  - `row_count_instance` gives a threshold below 72,809 at k = 4, ln P = 8·ln(16e), δ = 1/5, ε = 1/100 and c̃ = 1/12.
- **A chi-square tail.** `chi_square_tail` is as posed, with μ a probability measure and both inequalities in one statement. `chi_square_witness` shows that the coordinates of m copies of N(0, 1) meet its hypotheses.
- **Gaussian rows concentrate.**
  - `gaussRows_concentrates` is as posed, on any finite-dimensional real inner product space E with Mathlib's `stdGaussian E`, so ℝⁿ is the case E = `EuclideanSpace ℝ (Fin n)`. The rows are independent, measurable and each has law `stdGaussian E`.
  - `gaussRows_rric` is the posed row count m ≥ (16/δ²)(14k + 4 ln P + ln(2/ε)), with P ≥ 1.
  - `stdGaussian_inner_law` (⟨x, g⟩ is N(0, ‖x‖²)) is the step that makes the reduction direct.
- **Witnesses.**
  - `concentrates_id` is the trivial one: an isometry for every ω concentrates with any (c, m).
  - The Gaussian witness is the one that matters, and it is closed. `gaussRows_witness` shows that the coordinates of a product of m copies of `stdGaussian E` meet every hypothesis of `gaussRows_concentrates`, so no bullet rests on the trivial witness alone.
  - `gaussRows_rric_witness` runs end to end. It takes 1400 Gaussian rows on ℝ⁴ and the four-piece generator of S41 (P = 4, k = 1, δ = 1/2). The condition of S19 fails with probability at most 1/2. The threshold there is 64·(14 + 5 ln 4) ≈ 1339.6.
- **Trivial cases.**
  - With s = 0, the bound for one subspace is 2·exp(−(3c/4)δ²m). It does not vanish, though the event is empty.
  - With m = 0, every bound exceeds 1.
  - With P = 1 and k = 0, the generator bound is 2·exp(−(3c/4)δ²m).
  - None of these is claimed sharp.

### Methods

**From one vector to a subspace.**
- Put b_ω(u, v) = ⟨A_ω u, A_ω v⟩ − ⟨u, v⟩, a symmetric form on V.
- S36's net extension says that if |b_ω(u, u)| ≤ t‖u‖² at every point u of a ρ-net U of the ball of V, with 0 ≤ ρ < 1/2, then |b_ω(x, x)| ≤ (t/(1 − 2ρ))‖x‖² on all of V.
- Contrapositively, the bad event at level t/(1 − 2ρ) lies inside the union over u ∈ U of the single-vector events at level t.
- Subadditivity of the outer measure and the concentration hypothesis give 2|U|·exp(−c t² m).
- Strictness matters at u = 0: the strict event is empty there, while the printed "≥" event is everything.

**The net count.**
- A ρ-separated subset of the unit ball has its ρ/2-balls disjoint inside the ball of radius 1 + ρ/2. The volume comparison already in the harness for BASS bounds its size by ((1 + ρ/2)/(ρ/2))^s = (1 + 2/ρ)^s.
- `Nat.findGreatest` picks a separated subset of maximal size under that bound. Maximality makes it a ρ-net: a point at distance more than ρ from all of it could be added.

**Constants.**
- With ρ₀ = 2/(e^{7/2} − 1), 1 + 2/ρ₀ = e^{7/2} exactly, so |U| ≤ e^{7s/2}.
- From e^{7/2} ≥ 32 (the bounds on e), ρ₀ ≤ 2/31 and (1 − 2ρ₀)² ≥ (27/31)² > 3/4.
- Taking t = δ(1 − 2ρ₀) in the first bullet gives 2·exp(−(3c/4)δ²m + (7/2)s).
- The union bound over P subspaces multiplies by P.

**The generator.**
- By S41, the condition of S19 holds when every four-fold span of the cover, each of dimension at most 4k, is δ-isometric.
- There are at most P⁴ index quadruples, so the failure probability is at most 2P⁴·exp(−(3c/4)δ²m + 14k).
- Taking logarithms, this is at most ε exactly when m ≥ (4/(3cδ²))(14k + 4 ln P + ln(2/ε)).
- At c = 1/12 the factor is 16/δ².

**The chi-square tail (Chernoff).**
- For a standard normal Z and λ < 1/2, E exp(λZ²) = (1 − 2λ)^{−1/2}. This is the Gaussian integral ∫exp(−(1/2 − λ)x²)dx = √(π/(1/2 − λ)) against the density's √(2π).
- Independence turns the m.g.f. of S = Σ Zₗ² into the m-th power. The same integrals give integrability of exp(λS).
- Upper tail: Markov at λ = t/(2(1 + t)) gives P(S ≥ m(1 + t)) ≤ exp(−(m/2)(t − ln(1 + t))). Then ln(1 + t) ≤ t − t²/2 + t³/3 gives exp(−m(t²/4 − t³/6)).
- Lower tail: λ = −t/(2(1 − t)) gives exp(−(m/2)(−t − ln(1 − t))). Then ln(1 − t) ≤ −t − t²/2 gives exp(−m t²/4), which is the stronger of the two.
- Both logarithm bounds come from monotonicity of the difference, whose derivative has a sign on [0, 1).
- The two tails cover the strict two-sided event, and t³/6 ≤ t²/6 on (0, 1) gives the second inequality.

**Gaussian rows.**
- For a standard Gaussian vector g of E, the map y ↦ ⟨x, y⟩ is a continuous linear functional, so its image law is Gaussian on ℝ.
- Mathlib gives the mean 0 and variance ‖x‖² of a functional under `stdGaussian`, and the norm of ⟨x, ·⟩ is ‖x‖. Hence ⟨x, g⟩ ~ N(0, ‖x‖²).
- For x ≠ 0, Zₗ = ⟨x, gₗ⟩/‖x‖ are independent N(0, 1), since independence passes through measurable maps.
- ‖A_ω x‖² − ‖x‖² = ‖x‖²((1/m)Σ Zₗ² − 1), so the concentration event is exactly the chi-square event, and its probability is at most 2·exp(−t²m/12).
- For x = 0 the strict event is empty.
- Concentration with (1/12, m) then feeds the generator bullet directly.
