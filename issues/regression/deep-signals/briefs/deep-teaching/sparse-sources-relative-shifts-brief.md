# Sparse sources shifted against each other: product models, and the hull of a budget

Posed 2026-11-25. Queued for the Lean chip the same day at the user's request (asked "Queue the sparse-sources brief for the Lean chip?", the user answered "Yes, queue it").

**Question.** [Unpaired linear views](unpaired-linear-views-brief.md), part 6, took two sources mixed into one channel, with shifts of one source against the other as the views, and showed that a pair of subspace models is identified or has recoverable signals, never both. That brief named unions of subspaces as the smallest class that escapes, on the ground that part 6 puts Y × Y in the hull only because a subspace is closed under sums. Does that class escape? Take each source to occupy few cells of a time-frequency grid, with shifts in time. What is the hull, is the model identified, and is any view injective on it?

**Answers posed for proof.**

- It does not escape. For any product X₁ × X₂ of sets, with no linearity, every view has the image X₁ + X₂. Identification then forces X₁ = X₂ = X₁ + X₂, an injective view forces X₁ and X₂ to meet in 0 at most, and both force the zero model. An identified model that is closed under scalars is a subspace, so it is one of the linear brief's.
- A part of the signal that the shifts fix can be moved between the sources: (u, −u) is in every kernel when every shift fixes u. On a time-frequency grid these u are the stationary vectors, constant in time in each band. For any views at all, a nonempty identified model has no injective view once the views share a nonzero kernel vector.
- For sources of at most k₁ and k₂ occupied cells, the hull depends on k = k₁ + k₂ alone and contains every pair whose occupied cells total at most k. The model is identified only when both budgets are full. No view is injective once both budgets are at least 1. For n > 4·k² time steps the hull is exactly the pairs of total budget k plus the stationary antidiagonal. So the shifts settle how many cells are occupied in all and never which source occupies them.

**Source.** Every statement here is the coordinating session's, worked by hand and then checked by enumeration (table below). No literature was consulted for this brief. The frame is that of Tachella, Chen and Davies ([arXiv 2203.12513v2](https://arxiv.org/abs/2203.12513v2)), through the linear brief.

**Conventions.** `hull` of [UnpairedModels.lean](../../../../../lean/Enthymemata/TimeFrequency/UnpairedModels.lean), `views` and `add_iInf_ker_subset` of [UnpairedLinearViews.lean](../../../../../lean/Enthymemata/TimeFrequency/UnpairedLinearViews.lean), `shiftedSum`, `zero_model_witness` and `hull_cyclic` of [SharedKernelViews.lean](../../../../../lean/Enthymemata/TimeFrequency/SharedKernelViews.lean). A model is a set of pairs, a set of W × W, and the view of a linear T is `shiftedSum T`, (s₁, s₂) ↦ s₁ + T s₂. A model is *identified* when its hull is itself. Sums of sets are sets of sums. From part 2 on:

- The cells are ZMod n × φ with n ≥ 1 time steps and φ a finite nonempty set of bands; W is the functions from cells to a field K, and N = n·|φ| is the number of cells. With one band this is the setting of `hull_cyclic`, up to relabelling.
- The time shift τ_j, for j in ZMod n, is (τ_j v)(t, f) = v(t + j, f). The views are A_j = `shiftedSum` τ_j for every j in ZMod n.
- card v is the number of cells where v is not 0, written as in `sparse_unique` of [SourcePowerIdentifiability.lean](../../../../../lean/Enthymemata/TimeFrequency/SourcePowerIdentifiability.lean). Σ_k is the set of v with card v ≤ k, and T_k is the set of pairs p with card p.1 + card p.2 ≤ k.
- v is *stationary* when v(t, f) = v(0, f) for every cell. The stationary antidiagonal is the set of pairs (u, −u) with u stationary.
- H_k is the set of pairs p with card (p.1 + τ_j p.2) ≤ k for every j.

1. **Product models of sets.** W is a module over a ring, T_j : W → W is linear for j in J, X₁ and X₂ are any sets of W, and the views are `shiftedSum` (T j). Assume T_j maps X₂ onto X₂ for every j.
   - Every view maps X₁ × X₂ onto X₁ + X₂. So the hull of X₁ × X₂ is the set of p with p.1 + T_j p.2 ∈ X₁ + X₂ for every j, and two product models with one sum, each with its second factor so mapped, have one hull.
   - (X₁ + X₂) × {0} lies in the hull. If T_j also maps X₁ into X₁ for every j, so does {0} × (X₁ + X₂).
   - Let X₁ and X₂ be nonempty and T_j map X₁ into X₁ for every j. If the model is identified, then X₁ = X₂, 0 ∈ X₁ and X₁ + X₁ = X₁. If X₁ is moreover closed under scalars, it is the carrier of a submodule.
   - If 0 ∈ X₁, 0 ∈ X₂ and some view is injective on X₁ × X₂, then every point of X₁ ∩ X₂ is 0. This needs T_j onto X₂ for that j alone.
   - So a nonempty identified model with an injective view, under the hypotheses of the third bullet, is {0} × {0}.
2. **What no model escapes.**
   - For any linear views A_j on any V and any set S of V: if some ν ≠ 0 lies in every kernel, S is nonempty and the hull of S is S, then no view is injective on S. This is `add_iInf_ker_subset`: s and s + ν are both in S and share every image.
   - For the views `shiftedSum` (T j): if T_j u = u for every j, then (u, −u) is in every kernel. If some T_j is the identity, the common kernel is exactly the set of such (u, −u).
   - On the cells, u is fixed by every time shift exactly when it is stationary. So the common kernel of the views A_j is the stationary antidiagonal, which is not zero, and under all time shifts no nonempty model of pairs, product or not, is identified with an injective view.
3. **Sparse models.**
   - τ_j maps Σ_k onto Σ_k, and Σ_a + Σ_b = Σ_(a+b).
   - Every A_j maps Σ_k₁ × Σ_k₂ onto Σ_k and maps T_k onto Σ_k, with k = k₁ + k₂. So the hull of Σ_k₁ × Σ_k₂ is the hull of T_k and is H_k, and it contains T_k, which contains Σ_k₁ × Σ_k₂.
   - Σ_k₁ × Σ_k₂ is identified exactly when N ≤ k₁ and N ≤ k₂.
   - A separating shift: for finite sets S₁, S₂ of cells with |S₁|·|S₂| < n, some j has no cell (t, f) in S₁ with (t + j, f) in S₂. The pairs of a cell of S₁ and a cell of S₂ in one band number at most |S₁|·|S₂|, and each pair meets under exactly one shift.
   - Hence, if card p.1 · card p.2 < n, some j has card (p.1 + τ_j p.2) = card p.1 + card p.2, and a p in H_k with card p.1 · card p.2 < n is in T_k.
   - For k₁ ≥ 1, k₂ ≥ 1 and every j, A_j is not injective on Σ_k₁ × Σ_k₂: a single occupied cell can be handed to the other source. With e_c the indicator of the cell c and c′ = (c.1 + j, c.2), the pairs (e_c, 0) and (0, e_c′) have one image.
4. **The exact hull.**
   - Near-stationarity, for every n and k: if p ∈ H_k, some stationary c has n·card (p.2 − c) ≤ 2·k·(n − 1), and the same holds for p.1. For i ≠ 0, card (p.2 − τ_i p.2) ≤ 2·k, since the views j and j + i of p differ by τ_j (p.2 − τ_i p.2). Summed over i this counts, band by band, the ordered pairs of times where p.2 differs, which is at least n times the number of cells off the band's most frequent value.
   - If n > 4·k², then H_k is the set of sums t + a with t in T_k and a in the stationary antidiagonal. (⊇) is part 3's containment with part 2's kernel. For (⊆) at k ≥ 1, the case k = 0 being the kernel: by the first bullet write p.1 = c₁ + u and p.2 = c₂ + w with c₁, c₂ stationary and card u, card w ≤ 2·k − 1. If c₁ + c₂ were not 0 in some band, that band would hold at least n − (4·k − 2) > k occupied cells of every view. So c₂ = −c₁, each view of p is u + τ_j w, and since card u · card w < n the separating shift gives card u + card w ≤ k.

**Checked before posing.** Exact arithmetic over the fields of 2, 3 and 5 elements, every set computed from its definition by enumeration; spaces, sizes and gates fixed before the first run, and seed 20261130 for the random draws of G1. All seven gates passed on the first run.

| Gate | Claim | Size |
| --- | --- | --- |
| G1 | Part 1, all five bullets, and part 2's "never both" | 1,138,995 models: every pair of shift-invariant sets for 3, 4 and 5 time steps and for 2 steps in 2 bands over 2 elements; sampled pairs over 3 elements; 12,000 draws with X₁ arbitrary. 440 identified, 14,429 with an injective view, none both |
| G2 | Part 2: the common kernel is the stationary antidiagonal | 36 spaces |
| G3 | Part 3, first two bullets | 19 spaces, every pair of budgets |
| G4 | Part 3, the other bullets: the hull from its definition is H_k, holds T_k, is identified only at full budgets, is T_k where card p.1 · card p.2 < n, and no view is injective; the separating shift | 669 budget pairs; 8,020 pairs of supports |
| G5 | Part 4, near-stationarity, at every n and k | 36 spaces: up to 12 cells over 2 elements, 7 over 3, 4 over 5 |
| G6 | T_k plus the antidiagonal lies in H_k always; equality when n > 4·k² | the same 36 spaces; 49 instances of the equality, 13 of them at k = 1 |
| G7 | Part 4's second bullet at k = 2, one band, n = 17, 18 and 20 over 2 elements, among the pairs within 3 cells of a constant, which by the first bullet hold all of H_2 | 2.8, 3.9 and 7.3 million pairs; 1,192, 1,334 and 1,642 members, the count of T_2 plus the antidiagonal |

The bound n > 4·k² is what the argument reaches, not what the enumeration found. Equality held in every enumerated case with n ≥ 3·k − 1, and failed at n = 2·k for each k from 2 to 5 (one band, 2 elements). At n = 4 with one band and k = 2 the pair p.1 = (1, 1, 0, 0), p.2 = (−1, 0, −1, 0) is in H_2 over any field, every view having 2 occupied cells, while every pair (p.1 − c, p.2 + c) with c constant has at least 4 occupied cells in total; this one was checked by hand. Limits of the check: no real-valued case was run, the arguments being free of the field; and for k ≥ 2 the equality was checked only in G7, which rests on part 4's first bullet.

**Acceptance.** Part 1 and part 2's first two bullets over any ring and module, for arbitrary sets, the first bullet of part 2 for arbitrary linear views. Part 2's third bullet and part 3 on the cells, for any field, n ≥ 1 and φ finite and nonempty. Attempt and report: both bullets of part 4, and whether the bound n > 4·k² can be brought down toward the observed one. Read each hypothesis set for satisfiability and give an instance:

- Part 1, third bullet: X₁ = X₂ = W is identified under any views; a proper instance is the constants under all cyclic shifts with n invertible in K, by `hull_cyclic`.
- Part 1, fifth bullet: the setting of `zero_model_witness`, T in {id, −id} over 2 ≠ 0.
- Part 2, first bullet: the same constants model, whose views share the kernel vector (1, −1) and are not injective on it.
- Part 4, second bullet: k = 1 and n = 5.

**For the report.** Say plainly what this settles and what it leaves.

- It settles: the dichotomy of the linear brief's part 6 is not about subspaces. Any product of source models, sparse or not, is identified only when both sources have one model closed under sums, and then no view separates them; among models closed under scalars the identified ones are subspaces. This corrects the linear brief's remark that unions of subspaces escape.
- It settles: a stationary part of the signal cannot be given to either source by time shifts, whatever the model.
- It settles, for sparse sources: with the one view s₁ + s₂ the hull holds (u, −u) for every u; with all time shifts and n > 4·k² it shrinks to the pairs of total budget k and the stationary antidiagonal. The linear brief's hull was Y × Y plus the line through (1, −1), each source free in the whole mixture model; here the two sources share one budget. The shifts count the occupied cells. They do not say whose a cell is, and no view does.
- It leaves: the sharp bound in part 4. Identification within a chosen class of models, which is a question about the map from (X₁, X₂) to X₁ + X₂ and not about the hull. Models of pairs that are not products, as when the sources avoid each other's cells; a shift of one source against the other does not keep such a model. Laws as against sets.

**Suggested module.** `Enthymemata/TimeFrequency/ShiftedSourceModels.lean`, importing `SharedKernelViews`.

**Working rules.** Those of the [speech and hearing sequence](../speech-hearing/README.md): the report is appended to this brief, lists each change from the posed form, and ends in a **Methods** section; no file under `docs/` is touched; each step ends with a fresh-eyes review; a result whose hypotheses cannot hold is reported as such, not as proved.

**For a later brief.** None of these is worked. Whether a source model X is determined by X + X inside a named class, such as unions of coordinate subspaces over a family of patterns. Whether the law of one source is determined by the law of a sum of two independent copies. A model of pairs with a coupling between the sources, and which symmetries it keeps.
