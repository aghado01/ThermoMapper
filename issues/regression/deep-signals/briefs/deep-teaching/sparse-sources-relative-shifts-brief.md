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

**For a later brief.** None of these is worked. Whether a source model X is determined by X + X inside a named class, such as unions of coordinate subspaces over a family of patterns. Whether the law of one source is determined by the law of a sum of two independent copies. (Posed 2026-11-25 in [the law of one source from the law of a sum of two](source-law-from-mixture-law-brief.md), which finds that it depends on the group the amplitudes add in.) A model of pairs with a coupling between the sources, and which symmetries it keeps.

## Report (Lean chip, 2026-11-25)

Everything posed is proved without `sorry`: parts 1 to 3, and both bullets of part 4, which were attempt-and-report. No statement failed as posed, and no link needed a named hypothesis. The exact hull is also proved under a weaker bound than `n > 4·k²`, though it does not come down to the observed one.

**Checks.**
- New module `Enthymemata/TimeFrequency/ShiftedSourceModels.lean`, in the TimeFrequency barrel, with 63 results.
- The barrel builds with 0 warnings, and meta-CI passes and marks the module `PROOF-CLOSED`.

**Axioms, as printed.** No result uses `sorryAx` or any axiom outside the standard three.
- **19 results print `[propext, Quot.sound]`:**
  - `image_prod`, `mem_hull_prod`, `hull_eq_of_sum_eq`;
  - `sum_zero_subset_hull`, `zero_sum_subset_hull`;
  - `identified_prod`, `identified_submodule`, `inter_zero_of_injective`, `identified_injective_zero`, `univ_identified`;
  - `antidiag_mem_ker`;
  - `tshift_apply`, `tshift_zero_apply`, `tshift_zero`, `tshift_tshift`, `tshift_one`;
  - `fixed_iff_stationary`, `view_add_antidiag`, `constants_shift_le`.
- **44 results print `[propext, Classical.choice, Quot.sound]`:**
  - `not_injective_of_common_kernel`, `mem_common_kernel_iff`, `cells_common_kernel`, `cells_never_both`;
  - `mem_supp`, `cnt_eq_sum`, `cnt_zero`, `cnt_eq_zero`, `cnt_le_card`, `cnt_one`, `cnt_neg`, `cnt_add_le`, `cnt_sub_le`, `cnt_add_of_disjoint`, `cnt_tshift`;
  - `tshift_image_sparse`, `sparse_add`, `image_sparse_prod`, `image_pairBudget`;
  - `hull_of_images`, `hull_sparse_prod`, `hull_pairBudget`, `sparse_prod_subset`, `pairBudget_subset`;
  - `sparse_identified_iff`, `separating_shift`, `view_cnt_of_lt`, `mem_pairBudget_of_lt`, `sparse_not_injective`;
  - `cnt_sub_tshift_le`, `exists_stationary_le`, `near_stationary_snd`, `swap_mem_viewBudget`, `near_stationary_fst`;
  - `budget_arith`, `band_card_le`;
  - `pairBudget_add_antidiag_subset`, `viewBudget_zero`, `viewBudget_subset_of_lt`, `exact_hull_of_lt`, `exact_hull`;
  - `constants_identified`, `constants_not_injective`, `zero_witness_sets`.

**Instances for the hypothesis sets.**
- **Part 1, third bullet.**
  - `univ_identified`: `W × W` is identified under any views.
  - `constants_identified`: a proper instance. Over `ZMod n → K` with `n` invertible, the constants of both sources are identified under all cyclic shifts, through `hull_cyclic`.
- **Part 1, fifth bullet.** `zero_witness_sets`: under `T ∈ {id, −id}` over `2 ≠ 0`, the model `{0} × {0}` is identified and the view `s₁ + s₂` is injective on it.
- **Part 2, first bullet.** `constants_not_injective`: the same constants model. Its views share `(1, −1)` and none is injective on it.
- **Part 4, second bullet.** At `k = 1`, `n = 5` meets `n > 4·k²`. The sharper hypotheses of `exact_hull_of_lt` already hold at `k = 1`, `n = 4`.
- **Others.**
  - `sparse_not_injective` needs only `k₁, k₂ ≥ 1` and one band.
  - The exact hull at `k = 0` (`viewBudget_zero`) holds for every `n ≥ 1`.

**Results by part.**
1. **Product models of sets.** `K` is any ring, `W` any module, and the sets are arbitrary.
   - `image_prod` gives the image `X₁ + X₂`, `mem_hull_prod` the hull, and `hull_eq_of_sum_eq` equal hulls for equal sums.
   - `sum_zero_subset_hull` and `zero_sum_subset_hull`: `(X₁ + X₂) × {0}` and `{0} × (X₁ + X₂)` lie in the hull.
   - `identified_prod`: an identified product has `X₁ = X₂`, `0 ∈ X₁` and `X₁ + X₁ = X₁`. `identified_submodule`: if `X₁` is also closed under scalars, it is the carrier of a submodule.
   - `inter_zero_of_injective`: an injective view gives `X₁ ∩ X₂ ⊆ {0}`. It uses `T_j` onto `X₂` for that `j` alone.
   - `identified_injective_zero`: both together give `X₁ = X₂ = {0}`.
2. **What no model escapes.**
   - `not_injective_of_common_kernel`: for any linear views, any ring and any nonempty identified set, a shared nonzero kernel vector rules out an injective view.
   - `antidiag_mem_ker`: `(u, −u)` is in every kernel when every `T_j` fixes `u`.
   - `mem_common_kernel_iff`: with an identity among the views, the common kernel is exactly the fixed antidiagonal.
   - **On the cells.**
     - `fixed_iff_stationary`: a signal is fixed by every time shift exactly when it is stationary.
     - `cells_common_kernel`: the common kernel is the stationary antidiagonal.
     - `cells_never_both`: under all time shifts, no nonempty model of pairs is identified with an injective view.
3. **Sparse models.** `K` is any field, `n ≥ 1`, and `φ` finite. Here `card v` is `cnt`, `Σ_k` is `sparse`, `T_k` is `pairBudget`, and `H_k` is `viewBudget`.
   - `tshift_image_sparse`: `τ_j` maps `Σ_k` onto `Σ_k`. `sparse_add`: `Σ_a + Σ_b = Σ_(a+b)`.
   - `image_sparse_prod` and `image_pairBudget`: every view maps `Σ_k₁ × Σ_k₂` and `T_k` onto `Σ_k`.
   - `hull_sparse_prod` and `hull_pairBudget`: both hulls are `H_k`. `sparse_prod_subset` and `pairBudget_subset` give `Σ_k₁ × Σ_k₂ ⊆ T_k ⊆ H_k`.
   - `sparse_identified_iff`: the model is identified exactly when `N ≤ k₁` and `N ≤ k₂`, with `N = n·|φ|`.
   - `separating_shift`: for `|S₁|·|S₂| < n` some shift sends no cell of `S₁` into `S₂`.
   - `view_cnt_of_lt` and `mem_pairBudget_of_lt`: when `card p.1 · card p.2 < n`, some view has `card p.1 + card p.2` cells, so a pair of `H_k` lies in `T_k`.
   - `sparse_not_injective`: no view is injective for `k₁, k₂ ≥ 1`.
4. **The exact hull.**
   - **Near-stationarity.**
     - `cnt_sub_tshift_le`: `card (p.2 − τ_i p.2) ≤ 2·k` for every `i`.
     - `exists_stationary_le`: the double count, `n·card (x − c) ≤ Σ_i card (x − τ_i x)` for some stationary `c`.
     - `near_stationary_snd` and `near_stationary_fst`: `n·card (p.i − c) ≤ 2·k·(n − 1)`, for every `n` and `k`.
   - **The exact hull.**
     - `viewBudget_zero`: at `k = 0`, `H_0` is the stationary antidiagonal.
     - `exact_hull_of_lt`: for `k ≥ 1` with `n > k + 2·(2k − 1) = 5k − 2` and `n > (2k − 1)²`, `H_k = T_k + {(u, −u) : u stationary}`.
     - `exact_hull`: this equality as posed, for `n > 4·k²`.
     - `pairBudget_add_antidiag_subset`: the `(⊇)` half, at every `n` and `k`.

**Lowering the bound (attempt and report).**
- The argument needs only `n > 5k − 2`, for the band count, and `n > (2k − 1)²`, for the separating shift, so `n > 4·k²` is not needed. The thresholds are:

  | `k` | posed `n > 4·k²` | proved | observed |
  | --- | --- | --- | --- |
  | 1 | `n ≥ 5` | `n ≥ 4` | `n ≥ 2` |
  | 2 | `n ≥ 17` | `n ≥ 10` | `n ≥ 5` |
  | 3 | `n ≥ 37` | `n ≥ 26` | `n ≥ 8` |

- The bound stays quadratic. Near-stationarity bounds each source's off-stationary part by `2k − 1` cells, and the separating shift needs the product of the two below `n`.
- Reaching the linear `3k − 1` needs a different step. Two candidates:
  - a separating shift that counts only same-band pairs, `Σ_f |u_f|·|w_f| < n`;
  - a sharper joint bound on `card u + card w`.

  Neither is attempted here.

**Changes from the posed form.**
- **Generality.**
  - Part 1 and part 2's first two bullets hold over any ring, for arbitrary sets and views, as posed.
  - `cells_common_kernel` and `cells_never_both` do not need `n ≥ 1`. The latter needs a nonempty `φ`.
- **Decidable equality.** `card`, and so part 3 and part 4, carry a `DecidableEq K` instance, which every field has classically. The statements do not otherwise restrict `K`.
- **Part 1, fourth bullet.** The proof hands `x ∈ X₁ ∩ X₂` across as `(x, 0)` against `(0, y)` with `T_j y = x`. Sets need not be closed under negation, so `(−x, y)` is not used.
- **Part 3, the separating shift.** It counts all pairs of `S₁ × S₂`, not only same-band pairs. The bound is the same, `|S₁|·|S₂|`.
- **Part 4, first bullet.** `c` takes in each band the value at the time whose value disagrees with the fewest others, rather than the most frequent value. This avoids multiplicities and gives the same bound.
- **Part 4, second bullet.** It is proved under the weaker pair of bounds above, with `n > 4·k²` as a corollary. The case `k = 0` holds at every `n ≥ 1`.

**What this settles.**
- **The dichotomy of the linear brief's part 6 is not about subspaces.** Any product of source models, sparse or not, is identified only when the two sources share one model closed under sums, and then no view separates them. Among models closed under scalars, the identified ones are subspaces. This corrects the linear brief's remark that unions of subspaces escape.
- **Time shifts cannot assign a stationary part to either source**, whatever the model: the common kernel of the time-shifted views is the stationary antidiagonal.
- **For sparse sources the shifts count occupied cells but never assign them.**
  - The hull of `Σ_k₁ × Σ_k₂` depends on `k = k₁ + k₂` alone and contains every pair of total budget `k`.
  - It is identified only at full budgets, and no view is injective once both budgets are at least `1`.
  - With all time shifts and `n > max(5k − 2, (2k − 1)²)`, in particular `n > 4·k²`, the hull is exactly the pairs of total budget `k` plus the stationary antidiagonal.
  - The two sources share one budget, where the linear brief's subspace sources were each free in the whole mixture model.

**What it leaves.**
- The sharp bound in part 4, observed near `3k − 1`, against the proved quadratic.
- Identification within a chosen class of models: whether `X` is determined by `X + X`.
- Models of pairs that are not products.
- Laws as against sets.

**Methods.**
- **Products.**
  - `(a, b) ↦ a + T_j b` maps `X₁ × X₂` onto `X₁ + T_j(X₂) = X₁ + X₂`. Since the hull is `{p : ∀ j, A_j p ∈ A_j(S)}`, it depends on `X₁ + X₂` alone.
  - `(z, 0)` has every view `z`, and `(0, z)` has view `T_j z`. With `T_j X₁ ⊆ X₁` and `T_j X₂ = X₂`, `T_j z` stays in `X₁ + X₂`.
  - **Identified.** Take `a ∈ X₁` and `b ∈ X₂`. The pairs `(a + b, 0)` and `(0, a + b)` give `0 ∈ X₂` and `0 ∈ X₁`. Then `X₁ ⊆ X₁ + X₂ ⊆ X₂` and back, so `X₁ = X₂ = X₁ + X₁`. With scalars, `0`, sums and scalar multiples make `X₁` a submodule carrier.
  - **Injective.** For `x = T_j y ∈ X₁ ∩ X₂`, the pairs `(x, 0)` and `(0, y)` have one image, so `x = 0`.
- **Common kernel.**
  - For `s ∈ S`, `s + ν ∈ S + ⨅ ker ⊆ hull S = S` (`add_iInf_ker_subset`), and `s ≠ s + ν` share every image.
  - `u + T_j(−u) = 0` when `T_j u = u`. Conversely, the identity view gives `p.2 = −p.1`, and every other view then gives `T_j p.1 = p.1`.
  - On the cells, `(τ_t u)(0, f) = u(t, f)`, so fixed by all shifts means stationary.
- **Counts.**
  - `supp (x + y) ⊆ supp x ∪ supp y`, with equality when the supports are disjoint. `τ_j` permutes cells, so it keeps `card`.
  - **`Σ_a + Σ_b ⊇ Σ_(a+b)`.** Restrict `z` to a set `A` of `min(a, card z)` of its cells, and put the rest in the other summand.
  - **The hull of `Σ_k₁ × Σ_k₂`.** It has the images `Σ_k₁ + τ_j Σ_k₂ = Σ_k`, the same as those of `T_k`: `(z, 0)` reaches every `z`, and `card (p.1 + τ_j p.2) ≤ card p.1 + card p.2`.
  - **Identified only at full budgets.** `(1, −1)` has every view `0`, so it lies in the hull. If the model is identified, then `N = card 1 ≤ k₁` and `N ≤ k₂`. Conversely, budgets of at least `N` make `Σ_k` everything.
  - **Separating shift.** The shifts that meet are the differences `c′.1 − c.1` over `S₁ × S₂`. There are at most `|S₁|·|S₂| < n = |ZMod n|` of them, so some `j` is free, and at that `j` the supports are disjoint.
  - **Not injective.** `τ_j e_(j,f) = e_(0,f)`, so `(e_(0,f), 0)` and `(0, e_(j,f))` share view `j`.
- **Near-stationarity.**
  - The views `0` and `i` differ by `p.2 − τ_i p.2`, so that difference has at most `2k` cells.
  - **Double count.** Let `D` be the number of cells `(t, f)` and times `t′` with `x(t, f) ≠ x(t′, f)`.
    - Over `t′ = t + i`, `D = Σ_i card (x − τ_i x)`.
    - Over bands, `D = Σ_f Σ_t d_f(t)`, where `d_f(t)` counts the times whose value differs from `x(t, f)`. Then `Σ_t d_f(t) ≥ n·min_t d_f(t)`.
    - The stationary `c` taking at each band the value at a minimizing time has `card (x − c) = Σ_f min_t d_f(t)`.
    - Since the `i = 0` term vanishes, `D ≤ 2k(n − 1)`.
  - The first source follows by symmetry: `(p.2, p.1) ∈ H_k` because `p.2 + τ_j p.1 = τ_j(p.1 + τ_{−j} p.2)`.
- **Exact hull.**
  - Write `u = p.1 − c₁` and `w = p.2 − c₂`. From `n·card ≤ 2k(n − 1)` with `k, n ≥ 1`, each has at most `2k − 1` cells.
  - **The stationary parts cancel.** Suppose `c₁ + c₂ ≠ 0` in some band `f`. Every time where `u` and `w` both vanish is a nonzero cell of view `0` in that band. So `n ≤ k + card u + card w ≤ k + 2(2k − 1) < n`, a contradiction. Hence `c₂ = −c₁`.
  - **The rest.** `(c₁, −c₁)` is in the common kernel, so `(u, w)` has the views of `p` and lies in `H_k`. `card u · card w ≤ (2k − 1)² < n`, so the separating shift puts it in `T_k`, and `p = (u, w) + (c₁, −c₁)`.
  - **At `k = 0`.** All views vanish, so `p` is in the common kernel.
  - **`n > 4·k²`.** With `k = m + 1`, `4(m + 1)² > 5m + 3` and `4(m + 1)² > (2m + 1)²`.
