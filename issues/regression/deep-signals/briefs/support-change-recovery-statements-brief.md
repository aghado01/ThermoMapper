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
