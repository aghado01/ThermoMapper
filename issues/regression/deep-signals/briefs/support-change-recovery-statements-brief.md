# Support-change recovery statements: a Lean brief

Date: 2026-11-22. Status: **posed at the user's request on 2026-11-22** ("ok draft the lean statement briefs and send them to lean chip"). Drafted by the coordinating session. Siblings posed the same day: [hidden-state memory and lookahead statements](hidden-state-memory-statements-brief.md) and [random-cluster link statements](random-cluster-link-statements-brief.md). This brief comes last of the three and is the smallest.

## Why

Vaswani and Lu (Carmi 2014, chapter 11) reconstruct a sequence of sparse signals causally, using the previous support as partial knowledge of the present one. The chapter's one noise-free claim is a counting statement: the columns that must be independent number the size of the support plus the size of its change, where the classical condition asks for twice the support. For fragments of sound that persist from one block to the next, this is the exact sense in which a causal reconstruction pays for change and not for size. The chapter cites the claim without proof and without a tightness statement.

The tightness witness and the sequence form are the coordinating session's. The witness was checked by direct computation. Nothing is formal. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **Carmi 2014,** `D:\aghado01\bibliotecha\codices\Carmi2014\carmi_ch11_recursive_reconstruction_of_sparse_signal_sequences.md`:
  - §11.2.2: the classical condition, every 2s columns independent.
  - §11.4.2: the program that minimizes the number of nonzero entries outside T subject to the data, and the claim that it recovers x when every |T| + 2|Δ| columns are independent. The chapter attributes it to its reference [17], Proposition 1 (Vaswani and Lu, *Modified-CS: modifying compressive sensing for problems with partially known support*, IEEE Trans. Signal Process. 58(9), 2010).
  - §11.6.1, Theorem 1, is the condition for the ℓ1 program (11.10). It is outside this brief.
- **Existing Lean to check first:** whether `lean/` already holds a notion of the support of a vector or of sparse kernel vectors, and reuse it if so. `UnpairedModels.support_unique_iff` under `lean/Enthymemata/TimeFrequency` concerns a different uniqueness.

## The statement

Numbering continues from S32. The posing is the coordinating session's. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions.** A is a real matrix whose columns are indexed by a finite type. supp v is the set of indices where v is nonzero. "Every r columns are independent" means that no nonzero v with A·v = 0 has |supp v| ≤ r. x is a vector with support N, T is any index set, Δ = N \ T is what T misses, and Δe = T \ N is what T has in excess.

**S33. Recovery with a partly known support.**
- *Uniqueness.* If every |T| + 2|Δ| columns of A are independent, then every β with A·β = A·x and |supp β \ T| ≤ |Δ| equals x. So x is the unique minimizer of |supp β \ T| subject to A·β = A·x.
- *Counting.* |T| + 2|Δ| = |N| + |Δ| + |Δe|. This is at most 2|N| exactly when |Δ| + |Δe| ≤ |N|. With T empty it is the classical condition on 2|N| columns.
- *Tightness.* For all k, d ≥ 0 with k + 2d ≥ 1 and every e ≤ k, there are a matrix with k + 2d columns, every k + 2d − 1 of them independent, and x and T with |T| = k, |Δ| = d and |Δe| = e, for which some β ≠ x has A·β = A·x and |supp β \ T| = |Δ|. A witness with m = k + 2d: the columns e_1, …, e_{m−1} and −(e_1 + … + e_{m−1}), whose kernel is spanned by the all-ones vector. Split the m indices into T of size k, Δ of size d and d further indices. Take x equal to one on Δ and on all but e indices of T and zero elsewhere, and β = x minus the all-ones vector. Then β is supported on the e excess indices of T and on the d further indices.
- *A sequence.* Let x_0, x_1, … have supports N_t, with measurements A_t·x_t. Suppose x_0 is known, and for each t ≥ 1 every |N_t| + |N_t \ N_{t−1}| + |N_{t−1} \ N_t| columns of A_t are independent. Then solving the program at each t, with T the support of the previous solution, returns x_t at every t. The requirement at each step counts the change of support.

## Scope and order

- **Order:** after S23–S32. The four bullets are required.
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability and give an instance that meets it.
- **Placement** in the harness's stages as before; name the module by what it states.
- **For a later brief:** noise, the ℓ1 program and its conditions, support estimation by thresholding, and whether any matrix of ours meets the hypothesis.
- **Left alone:** `src/`, `tests/`, `docs/`.

## Done

- S33 proved without `sorry`, with its witness, or returned with a counterexample and the corrected form proved.
- A report appended to this brief: the module, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proof concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads.
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.

## Report (Lean chip, 2026-11-22)

**Module:** `lean/Enthymemata/PartialSupportRecovery.lean`, namespace `SupportRecovery`, imported by the `Enthymemata` barrel. **Status:** all four bullets proved without `sorry`, each with a witness; no posing was false. **Axioms:** all 10 closed results print `[propext, Classical.choice, Quot.sound]`. The build is lint-clean, and the meta-CI ledger marks the file `PROOF-CLOSED`. No notion of vector support or sparse kernel vectors existed in `lean/` to reuse, so the module defines `vsupp` and `ColumnsIndependent`.

**Changes from the posed form.**
- **Conventions.**
  - `vsupp v` is the support as a `Finset`.
  - `ColumnsIndependent A r` is the posed "every r columns are independent". The column type is any finite type with decidable equality; the row type is arbitrary.
- **Uniqueness.** `recovery_unique` is stated as posed, with Δ = `vsupp x \ T`. `recovery_isUniqueMin` states the minimizer claim through `IsProgramSolution A y T β`: β fits the data, and |supp β \ T| is at most that of every fit. It proves x is a solution and every solution equals x.
- **Counting.** `recovery_count` proves all three parts as posed.
- **Tightness.** `recovery_tight` uses the posed matrix: column j₀ is −(e₁ + ⋯) and every other column j is e_j, with rows indexed by the columns other than j₀ (`tightMatrix`). Two details differ from the posed construction:
  - the special column is index 0 rather than the last;
  - the index layout is T = {i < k}, excess Δe = {i < e}, Δ = {k ≤ i < k + d}, and the d further indices are {i ≥ k + d}.

  The posed x and β follow: x = 1 on N = {e ≤ i < k + d}, and β = x − 1.
- **The sequence.** `recovery_sequence` takes any sequence `sol` with `sol 0 = x₀` that solves the program at each step t + 1, with T the support of `sol t`. The matrices A_t may have different row types. `recovery_sequence_solvable` adds that such solutions exist, because x_{t+1} itself solves step t + 1.
- **Witnesses:**
  - the identity matrix has every set of columns independent (`identity_independent`), which instantiates uniqueness and the sequence;
  - `recovery_tight_witness` is the instance k = 2, d = 1, e = 1: four columns, every three independent.
  - **Added after review: an underdetermined instance.** The identity witness makes recovery trivial, so `recovery_unique_underdetermined` instantiates `recovery_unique` on `tightMatrix 0` instead. That matrix has three rows and four columns, with every three columns independent. With T = {0} and x = (1, 1, 0, 0), |T| + 2|Δ| = 3 = m − 1, so every fit β with |supp β \ T| ≤ 1 equals x. The theorem therefore has an instance with fewer measurements than unknowns, and `ColumnsIndependent.mono` lowers the count where needed. The module now has 11 closed results, all on the standard axioms.

### Methods

**Uniqueness is a support count.** Let v = β − x. Then A·v = 0. An index where v is nonzero lies in T, or outside T where β or x is nonzero. So supp v ⊆ T ∪ (supp β \ T) ∪ (supp x \ T), and |supp v| ≤ |T| + |supp β \ T| + |Δ| ≤ |T| + 2|Δ|. The hypothesis then forces v = 0.

x is feasible with |supp x \ T| = |Δ|. Every feasible β with a value at most |Δ| equals x, so a minimizer has value at most |Δ| and is x. This is the whole of Vaswani and Lu's Proposition 1 in the noise-free case.

**Counting** is two partitions. |T| = |T ∩ N| + |Δe| and |N| = |N ∩ T| + |Δ|, so |T| + 2|Δ| = |N| + |Δ| + |Δe|. The bound "≤ 2|N|" is then |Δ| + |Δe| ≤ |N|, and T = ∅ returns the classical 2|N|.

**Tightness** puts all of the slack in the kernel.
- **The kernel.** With the posed columns, (A·v)_r = v_r − v_{j₀}, so the kernel is exactly the constant vectors. A nonzero kernel vector therefore has full support m, and every m − 1 columns are independent.
- **The example.** Lay out T, Δ and the d further indices as above. x is 1 on Δ and on k − e indices of T. β = x − 1 differs from x by a kernel vector, so A·β = A·x and β ≠ x.
- **The count.** β vanishes exactly where x = 1, so supp β \ T is the d further indices and |supp β \ T| = |Δ|. The hypothesis on |T| + 2|Δ| = m columns therefore cannot be weakened to m − 1.
- **Sizes in Lean.** They are computed as filters on `Fin m` through `Fin.card_filter_val_lt` and set differences.

**The sequence** is induction with T_t = supp x_{t−1}. At step t + 1 the program's T is supp x_t by the induction hypothesis. The counting identity turns the posed per-step requirement into the uniqueness hypothesis |T| + 2|Δ| with Δ = N_{t+1} \ N_t. Any minimizer is then x_{t+1}.

The requirement at each step is |N_t| plus the support change in both directions. A persistent support pays only for its change, against the classical 2|N_t|.
