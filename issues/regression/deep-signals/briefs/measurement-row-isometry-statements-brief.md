# Measurement-row isometry statements: a Lean brief

Date: 2026-11-23. Status: **posed at the user's request on 2026-11-23** (asked "Pose the small exact statements from this dive as Lean briefs for the chip?", the user answered "Yes, pose them"). Drafted by the coordinating session after a reading of Foucart and Rauhut 2013. Sibling posed with it: [support structure under the Fourier transform](support-structure-fourier-statements-brief.md). Both queue behind whatever the chip already holds.

## Why

S19 states what the range restricted isometry condition buys. Nothing in the harness says where the condition comes from. The route in the literature has one deterministic step and one probabilistic step: a bound checked on a finite net of a subspace's unit ball extends to the whole subspace, and a concentration inequality supplies the bound on the net. S36 is the deterministic step, in the form Foucart and Rauhut use to prove their Theorem 9.9, carried through to `RangeRestrictedIsometry` for a generator whose range lies in one subspace.

Probe G4 measured that whitening a one-window map by its row Gram took its distortion on secants from 0.99 to 0.17 at 240 rows, below the Gaussian reading of 0.29. S37 states what whitening is: the orthogonal projector onto the row space, with the kernel of the raw map. The distortion of a whitened map is then the spread of the fraction of each vector's energy inside the row space. S38 is the frame bound that turns the condition of the book's Theorem 14.1 into a count of rows.

The symmetric-form statement of S36 follows the book's proof. The carry-through to S19, the limits on the constant, S37 and the scale arithmetic are the coordinating session's. Each statement was checked numerically: S36 on polar-grid nets in the plane, S37 and S38 on random matrices. Nothing is formal. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **Existing Lean to read first:** [IsometryCondition.lean](../../../../lean/Enthymemata/GenerativePrior/IsometryCondition.lean), for `RangeRestrictedIsometry` and its symbols (`A : E →ₗ[ℝ] F`, `G : X → E`, real inner product spaces). S36 and S37 take these symbols.
- **Foucart and Rauhut 2013,** `D:\aghado01\bibliotecha\codices\Foucart2013`:
  - `foucart_ch09_sparse_recovery_with_random_matrices_converted.md`, section "Proof of the RIP": Theorem 9.9, its proof, and Remark 9.10(a), which notes that the proof holds on any subspace. The covering bound it cites, Proposition C.3, is in an appendix that the folder does not hold; S36 takes the net as a hypothesis and needs no covering bound.
  - `foucart_ch12_random_sampling_in_bounded_orthonormal_systems_converted.md`, Notes, "Further Examples of Bounded Orthonormal Systems": the preconditioning remark, that B = DA with D invertible has the null space of A.
  - `foucart_ch14_recovery_of_random_signals_using_deterministic_matrices_converted.md`, the remarks after Theorem 14.1: (14.3)–(14.5).
  - `errata.md` in the same folder lists the source errata. None touches these three statements.

## The statements

Numbering continues from S35. The posing is the coordinating session's. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions.** E, F and F′ are real inner product spaces, E of finite dimension. The ball of E is its closed unit ball. A set U inside the ball is a ρ-net when every x in the ball has some u in U with ‖x − u‖ ≤ ρ.

**S36. From a net to the whole subspace.**
- *Symmetric forms.* Let b be a symmetric bilinear form on E, U a ρ-net with 0 ≤ ρ < 1/2, and t ≥ 0. If |b(u, u)| ≤ t for every u in U, then |b(x, x)| ≤ (t/(1 − 2ρ))·‖x‖² and |b(x, y)| ≤ (t/(1 − 2ρ))·‖x‖·‖y‖ for all x and y in E.
- *Isometry.* Let A : E → F be linear. If |‖A u‖² − ‖u‖²| ≤ t for every u in U, then with δ = t/(1 − 2ρ), |‖A x‖² − ‖x‖²| ≤ δ·‖x‖² and |⟨A x, A y⟩ − ⟨x, y⟩| ≤ δ·‖x‖·‖y‖ for all x and y in E.
- *The condition of S19 on one subspace.* Let A : E′ → F be linear on a real inner product space E′, V a subspace of E′ of finite dimension, and G : X → E′ a map with every G x in V. If U is a ρ-net of the ball of V with ρ < 1/2 and |‖A u‖² − ‖u‖²| ≤ t on U, then `RangeRestrictedIsometry A G (t/(1 − 2ρ))`.
- *Some loss is necessary.* For E of dimension at least 1 and 0 < ρ < 1/2, the ball of radius 1 − ρ is a ρ-net, and the form b(x, y) = ⟨x, y⟩ has |b(u, u)| ≤ (1 − ρ)² on it while b(x, x) = 1 at a unit vector. So no constant below 1/(1 − ρ)² can stand in place of 1/(1 − 2ρ). Whether 1/(1 − 2ρ) is the best constant is open to the coordinating session; a sharper constant proved is a result.
- *No constant at ρ = 1/√2 (if cheap).* In the plane, the two coordinate axes inside the ball form a (1/√2)-net, and b(x, y) = (x₁y₂ + x₂y₁)/2 vanishes on it with b(x, x) = 1/2 at (1/√2, 1/√2). So for ρ = 1/√2 the first bullet fails with every constant.

**S37. Whitened rows act as the projector onto the row space.**
- *Orthonormal rows.* Let W : E → F′ be linear with W∘W* the identity of F′. Then P = W*∘W is the orthogonal projection of E onto the orthogonal complement of ker W, and ‖W x‖ = ‖P x‖ and ⟨W x, W y⟩ = ⟨P x, y⟩ for all x and y.
- *Whitening keeps the kernel.* Let A : E → F be linear and W = M∘A with M linear and injective on the range of A. Then ker W = ker A. Call such a W with orthonormal rows a whitening of A. Any two whitenings W₁ and W₂ of A have ‖W₁ x‖ = ‖W₂ x‖ and ⟨W₁ x, W₁ y⟩ = ⟨W₂ x, W₂ y⟩: both are given by the projection onto the orthogonal complement of ker A.
- *Existence (if cheap).* Every A has a whitening. One construction takes the eigenvectors of A∘A* with positive eigenvalue and scales each by the inverse square root of its eigenvalue.
- *Scale arithmetic.* For reals 0 ≤ a ≤ b with 0 < b, and 0 ≤ ε < 1: there is g > 0 with (1 − ε)·g ≤ a and b ≤ (1 + ε)·g exactly when b − a ≤ ε·(b + a).
- *Distortion on a finite set.* Let W be a whitening of A with projection P, and S a finite nonempty set of nonzero vectors of E. Put a and b for the least and greatest value of ‖P v‖²/‖v‖² over S, and suppose b > 0. Then for 0 ≤ ε < 1, some g > 0 has (1 − ε)·g·‖v‖² ≤ ‖W v‖² ≤ (1 + ε)·g·‖v‖² for every v in S exactly when ε ≥ (b − a)/(b + a). If S lies in the orthogonal complement of ker A, then ε = 0 serves with g = 1. If S meets ker A, then no ε < 1 serves.
- *A witness.* In ℝ³ take A with rows e₁, e₁, e₂ and S = {e₁, e₂}. The raw rows give ‖A e₁‖² = 2 and ‖A e₂‖² = 1, so their least ε under one scale is 1/3. A whitening has rows e₁, e₂ and gives ε = 0.

**S38. The frame bound.**
- *The bound.* Let a₁, …, a_N be unit vectors of a real inner product space of dimension m ≥ 1. If Σⱼ ⟨aⱼ, y⟩² ≤ L·‖y‖² for every y, then L ≥ N/m.
- *Equality is tightness.* If the hypothesis holds with L = N/m, then Σⱼ ⟨aⱼ, y⟩² = (N/m)·‖y‖² for every y. Conversely, unit vectors with Σⱼ ⟨aⱼ, y⟩² = c·‖y‖² for every y have c = N/m.
- *Witnesses.* In ℝ⁴ the standard basis together with the four rows of the Hadamard matrix scaled by 1/2 are 8 unit vectors with L = 2 = N/m. In ℝ² the vectors e₁, e₁, e₂ need L = 2, above N/m = 3/2.

## Scope and order

- **Order:** S36, then S37, then S38. Every bullet is required except the two marked "if cheap".
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability and give an instance that meets it. For S36 give a finite net as an instance: on the real line the set {−1, −1/2, 0, 1/2, 1} is a (1/4)-net.
- **Placement.** S36 belongs beside `IsometryCondition` in `GenerativePrior`, in its symbols. Place S37 and S38 in the harness's stages as before and name each module by what it states.
- **For a later brief:**
  - the generator with many linear pieces: four codes land in a span of four pieces, so the condition on at most P⁴ spans of dimension at most 4k gives `RangeRestrictedIsometry`, with P counted by `region_bound`;
  - the probabilistic step for Gaussian rows and the row counts it gives;
  - the best constant in S36 and the largest ρ for which some constant exists;
  - the inner-product form of the distortion in S37.
- **Left alone:** `src/`, `tests/`, `docs/`.

## Done

- S36–S38 proved without `sorry`, with their witnesses, or returned with a counterexample and the corrected form proved.
- A report appended to this brief: the modules, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proofs concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example a space of dimension zero, an empty net, or ρ = 0).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.
