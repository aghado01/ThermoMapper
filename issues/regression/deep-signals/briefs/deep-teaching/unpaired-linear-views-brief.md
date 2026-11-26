# Unpaired linear views: the count, and symmetries that add nothing

Posed 2026-11-25. Queued for the Lean chip the same day at the user's request (asked "Queue this brief for the Lean chip?", the user answered "Yes, queue it").

**Question.** A model X is seen only through views A_j, and the record of which observations share a signal is lost. [Phaseless slice 6](../phaseless-audio/06-unpaired-model-identification-brief.md) settled this for a finite dictionary: the `hull` is the largest support with the same image sets. Take the views linear and the model a subspace, or any set, of a vector space. How many measurements per view does identification need, exactly? And when one operator A is seen through the symmetries T_g of the model, as the views A ∘ T_g, which symmetries add a view that carries anything?

**Answers posed for proof.**

- A subspace of dimension k in dimension n, seen through G views of rank at most m that are each injective on it, has a hull of dimension at least n − G·(m − k). Identification needs G·(m − k) ≥ n − k, and coordinate masks attain the bound for every n, k, m and G.
- Views with one kernel N carry what one of them carries: the hull of S is S + N. A ∘ T has the kernel of A whenever A ∘ T = S′ ∘ A for some S′ that is injective on the range of A. The sum of sources under any reordering of the sources, and a convolution under shift, are instances.
- Differing kernels are not enough. Three instances fail in three ways: an exchange of two sources at unequal gains, a two-sample mask whose spacing shares a factor with the period, and two sources shifted against each other.

**Source.** Tachella, Chen and Davies, *Sensing Theorems for Unsupervised Learning in Linear Inverse Problems* ([arXiv 2203.12513v2](https://arxiv.org/abs/2203.12513v2)), in `codex-scientiae/supellex-private/gauntlet/signal-processing/2203.12513v2/2203.12513v2-tex/arxiv.tex`. Their statements, by TeX label: `prop:simple` (one operator leaves its kernel free), `prop: necessary multA` (the stacked views must have rank n, so m ≥ n/G; from Chen, Tachella and Davies 2021), `theo: multiple op` (for a bounded set of box-counting dimension k and almost every family, m > k + n/G suffices), `theo: badAs` (the views A ∘ T_g share a kernel exactly when A is equivariant). Part 4's second bullet is `theo: badAs`. The exact count for subspaces, the mask formula, the instances of part 5 and all of part 6 are the coordinating session's, checked numerically before posing (table below). Only statements of the paper were read, not its proofs.

**Conventions.** `hull`, `Private`, `subset_hull`, `hull_images`, `compatible_subset_hull` and `support_unique_iff` of [UnpairedModels.lean](../../../../../lean/Enthymemata/TimeFrequency/UnpairedModels.lean), with the dictionary C taken to be the vector space V and the view M j taken to be the linear map A j. K is a field, A j : V →ₗ[K] W j for j in J, and X is a subspace of V. Wherever a dimension appears V is finite-dimensional and J is finite; n = finrank V, k = finrank X, G = |J|. Write `linearHull A X` for ⨅ j, X ⊔ ker (A j). For a set S and a subspace N, S + N is the set of sums. X is *identified* when its hull is X, and *unique* when it is the only set with its image sets, the left side of `support_unique_iff`.

1. **The hull of linear views.**
   - For any set S, v ∈ hull A S exactly when for every j some x ∈ S has v − x ∈ ker (A j). So hull A S = ⋂_j (S + ker (A j)).
   - For a subspace X, hull A X is the carrier of `linearHull A X` (`Submodule.comap_map_eq`).
   - For a subspace X, every x ∈ X is `Private` exactly when some view is injective on X, that is `Disjoint X (ker (A j))` for some j. With `support_unique_iff`: X is unique exactly when it is identified and some view is injective on it.
   - The common kernel ⨅ j, ker (A j) lies in `linearHull A X`, and S + ⨅ j, ker (A j) ⊆ hull A S for any set S. This is the rank condition of `prop: necessary multA` in this setting.
2. **The count.**
   - One piece: finrank (X ⊔ ker A) + finrank (range A) = finrank V + finrank (map A X).
   - Intersections: for subspaces U_j, finrank V + Σ_j finrank U_j ≤ finrank (⨅ j, U_j) + G·finrank V.
   - Hence n + Σ_j finrank (map (A j) X) ≤ finrank (linearHull A X) + Σ_j finrank (range (A j)), for any views.
   - Views injective on X, each of rank at most m: n + G·k ≤ finrank (linearHull A X) + G·m. If X is also identified, n − k ≤ G·(m − k).
   - For the report, as arithmetic: with G ≥ 1 and k ≤ m, the condition n − k ≤ G·(m − k) follows from the source's m > k + n/G and gives the source's m ≥ n/G.
3. **Masks attain it.** V = ι → K with ι finite. Write `supported T` for the vectors that vanish off T, and `mask S` for restriction to the coordinates in S.
   - ker (mask S) = supported Sᶜ; supported T ⊔ supported U = supported (T ∪ U); an infimum of supported subspaces is supported on the intersection; finrank (supported T) = |T|.
   - `linearHull` of the masks S_j at supported T is supported (T ∪ (⋃_j S_j)ᶜ), of dimension n − |(⋃_j S_j) \ T|. So supported T is identified exactly when every coordinate outside T is kept by some mask.
   - For every k ≤ m ≤ n and every G there are G masks of exactly m coordinates, each containing a set T of k coordinates, whose hull at supported T has dimension max(k, n − G·(m − k)). One choice: order the n − k outside coordinates, and let mask j add the block of m − k of them starting at min(j·(m − k), n − m).
4. **One kernel.**
   - If J is nonempty and every view has kernel N, then hull A S = S + N for every set S, and `linearHull A X` = X ⊔ N.
   - If A ∘ T = S′ ∘ A with S′ injective on range A, then ker (A ∘ T) = ker A. Conversely, for T bijective and ker (A ∘ T) = ker A, there is a linear equivalence of range A with itself that carries A v to A (T v).
   - What one kernel costs: X ⊔ N = X exactly when N ≤ X. For a nonempty bounded set S of a real normed space and N ≠ ⊥, S + N ≠ S. So an operator with a kernel, seen only through symmetries it is equivariant under, identifies no nonempty bounded model, whatever the model's dimension.
5. **Instances.**
   - *Sum of sources.* V = ι → W for a finite set ι of sources, Σ the sum over sources, T_σ reindexing by a permutation σ, B any linear map on W. Then (B ∘ Σ) ∘ T_σ = B ∘ Σ, so under any family of reorderings the hull of S is S + ker (B ∘ Σ). With two sources, (s₁ + d, s₂ − d) is in the hull whenever (s₁, s₂) ∈ S, for every d.
   - *Unequal gains.* V = W × W with W ≠ 0, A (s₁, s₂) = a·s₁ + b·s₂. Then ker (A ∘ swap) = ker A exactly when a² = b², and for a² ≠ b² the two kernels are disjoint. Yet for d = finrank W and any subspace X on which both A and A ∘ swap are injective, 2·k ≤ finrank (linearHull {A, A ∘ swap} X), by part 2 with n = 2·d, G = 2, m = d. So no nonzero such model is identified; a swap-invariant X on which A is injective is the case of interest.
   - *Convolution.* V = ZMod n → K, τ the cyclic shift (τ v) i = v (i + 1), C the map of `Matrix.circulant h`. Then C ∘ τ^j = τ^j ∘ C (`Matrix.circulant_mul_comm`; τ is itself a circulant), every C ∘ τ^j has the kernel of C, and under all shifts the hull of S is S + ker C.
   - *A mask under shift.* V = ZMod n → K, X the constants, A = mask {a, a + d}, and the views A ∘ τ^j for all j. Then `linearHull` = {v | ∀ i, v (i + d) = v i}. At d = 1 the model is identified with m = 2 = k + 1. For n even and d = 2 the indicator of the even residues is in the hull and is not constant, although the count of part 2 holds (n·1 ≥ n − 1). In general the hull has dimension gcd(d, n) (`ZMod.addOrderOf_coe`), which also reads n at d = 0, a one-sample mask.
6. **Two sources shifted against each other.** V = W × W, model X₁ × X₂ (`Submodule.prod`), views A_j (s₁, s₂) = s₁ + T_j s₂, where each T_j maps X₁ into X₁ and X₂ onto X₂. Write Y = X₁ ⊔ X₂.
   - Y × Y ≤ `linearHull A (X₁ × X₂)`: the sum forgets which source owned what.
   - If the model is identified, X₁ = X₂.
   - If some view is injective on the model, X₁ and X₂ are disjoint.
   - So a model that is identified, with some view injective on it, has X₁ = X₂ = ⊥.
   - Under all cyclic shifts the hull is exact: W = ZMod n → K with n invertible in K, T_j = τ^j for every j, X₁ and X₂ shift-invariant. Then `linearHull A (X₁ × X₂)` = (Y × Y) ⊔ span {(1, −1)}, where 1 is the constant vector. For (⊆): if s₁ + τ^j s₂ ∈ Y for all j, each τ^j s₂ − s₂ is in Y, so is their average, and that average is the mean of s₂ times 1, minus s₂.

**Checked before posing.** Seed 20261129, relative rank tolerance 1e-9, sizes and gates fixed before the first run, every dimension computed from the definition of the hull. All seven gates passed on the first run.

| Gate | Claim | Size |
| --- | --- | --- |
| G1 | Part 2, one piece and the count, with rank-deficient views and views vanishing on part of X | 400 draws, n ≤ 16, G ≤ 5 |
| G2 | Part 2, injective views: the lower bound and the necessary condition | 300 generic draws, 156 identified |
| G3 | Part 3: mask formula and criterion; block masks attain max(k, n − G·(m − k)) | 300 draws; all 1314 cases with n ≤ 9, G ≤ 5 |
| G4 | Circulant views under all shifts have one kernel; hull = X + ker C | 40 trials, n = 6, 8, 9, 12 |
| G5 | Sum of three sources under all reorderings; gains with the exchange: kernels, and 2·k ≤ dim hull | 20 and 60 trials; dim hull = 2·k in all 60 |
| G6 | Constants under a two-sample mask: dim hull = gcd(d, n) | 598 cases, n = 2 to 24 |
| G7 | Part 6 with X₁, X₂ spanned by real Fourier modes: exact hull; identified exactly when X₁ = X₂ holds the constants; never identified and injective together | 300 trials, n = 5, 6, 8, 9, 12 |

An earlier run (seed 20261128, 600 draws) found the hull of a subspace under generic views of m rows to have dimension exactly max(k, n − G·(m − k)); 187 of those draws were identified below the source's sufficient condition.

**Acceptance.** Parts 1 and 2 for any field, with part 1's first and last bullets for arbitrary sets and without finiteness. Part 3 for every finite ι. Part 4's first and third bullets and the forward half of its second. Part 5 as stated, with the even-residue example at every even n ≥ 4. Part 6's first four bullets for any module W. Attempt and report: the converse in part 4, the dimension gcd(d, n) in part 5, the exact hull in part 6. Read each hypothesis set for satisfiability and give an instance:

- Part 2's injective views: the source's example `ex: 1d line`, the constants of K³ under the three two-coordinate masks, identified with G·(m − k) = 3 ≥ 2 = n − k.
- Part 6's fourth bullet: the views T ∈ {id, −id} over a field of characteristic not 2 identify the zero model and are injective on it, so its hypotheses hold and the conclusion is the only case.
- Trivial cases of the count: with no views the hull is V and it reads n ≤ n; at X = ⊥ it follows from rank and nullity of the stacked views; at m = k every piece is V, so views of rank k that are injective on X add nothing.

**For the report.** Say plainly what this settles and what it leaves.

- It settles, for a mono mixture of two talkers: the exchange of the talkers adds no view (part 5, sum of sources); at unequal levels the kernels differ and the count still fails; a time-invariant channel is invisible to shift symmetry, while a gap can be seen through when its spacing allows, shown here for one model only (part 5, a mask under shift); and for linear source models the mixture gives an identified model or recoverable signals, never both (part 6).
- It leaves: equality for almost every family, checked numerically only; models that are not subspaces (unions of subspaces, bounded sets of low dimension), which are the source's theorems and are where part 6 stops applying, since Y × Y is in the hull only because a subspace is closed under sums; and laws as against sets. Independence of two sources is a property of their law, which image sets cannot see. `simplex_injective_iff` in the conventions' module is the finite criterion for laws, and `sparse_unique` in [SourcePowerIdentifiability.lean](../../../../../lean/Enthymemata/TimeFrequency/SourcePowerIdentifiability.lean) is the kind of statement that survives outside subspaces: a mixing map that is not injective is injective on the vectors with few nonzero entries.

**Suggested modules.** Parts 1 to 3 in `Enthymemata/TimeFrequency/UnpairedLinearViews.lean`, importing `UnpairedModels`. Parts 4 to 6 beside it, for example `SharedKernelViews.lean`.

**Working rules.** Those of the [speech and hearing sequence](../speech-hearing/README.md): the report is appended to this brief, lists each change from the posed form, and ends in a **Methods** section; no file under `docs/` is touched; each step ends with a fresh-eyes review; a result whose hypotheses cannot hold is reported as such, not as proved.

**For a later brief.** Equality for almost every family of views. Unions of subspaces as source models under relative shifts: the smallest model class that escapes part 6. (Posed 2026-11-25 in [sparse sources shifted against each other](sparse-sources-relative-shifts-brief.md), which finds that this class does not escape: the dichotomy of part 6 holds for any product of sets.) Laws under relative shifts, where independence enters. Operators equivariant up to a modulation, such as a choice of Fourier rows. A mask of more than two samples under shift, where the spacing condition becomes a condition on a difference set.

## Report (Lean chip, 2026-11-25)

Everything posed is proved without `sorry`, including all three attempt-and-report items. No statement failed as posed, and no link needed a named hypothesis.

**Checks.**
- Two new modules:
  - `Enthymemata/TimeFrequency/UnpairedLinearViews.lean`, parts 1 to 3, 34 results.
  - `Enthymemata/TimeFrequency/SharedKernelViews.lean`, parts 4 to 6, 44 results.
- Every result's axioms are within the standard three. 63 print `[propext, Classical.choice, Quot.sound]` and 15 print `[propext, Quot.sound]`: 2 in `UnpairedLinearViews` and 13 in `SharedKernelViews`.
- Both modules are in the TimeFrequency barrel. Its build has 0 warnings, including the lake-only linters on `Fintype` and `DecidableEq` binders.
- Meta-CI passes and marks both modules `PROOF-CLOSED`.

**Instances for the hypothesis sets.**
- **Part 2's injective views.** `constants_three_masks`: the constants of `K³` under the masks `{0,1}`, `{1,2}`, `{0,2}` are identified, each mask is injective on them with rank 2, `k = 1` and `n = 3`. So `G·(m − k) = 3 ≥ 2 = n − k`.
- **Part 6's fourth bullet.** `zero_model_witness`: over `2 ≠ 0`, the views `s₁ + s₂` and `s₁ − s₂` meet both mapping conditions on `⊥ × ⊥`, identify it, and are injective on it.
- **Trivial cases of the count.**
  - `linearHull_of_isEmpty`: with no views the hull is `V`, and the count reads `n ≤ n`.
  - `piece_eq_top`: a view injective on `X` with rank at most `finrank X` has `X ⊔ ker A = ⊤`. So at `m = k` every piece is `V`.
  - At `X = ⊥` the count reads `n ≤ finrank (⨅ ker) + Σ rank`, which is rank and nullity of the stacked views. It is an instance of `count` and is not stated separately.
- **Other hypothesis sets.** Each is met by a proved instance:
  - masks: `masks_attain`;
  - one kernel: `hull_reorderings` and `hull_convolution`;
  - shifted sources: `hull_cyclic` at `X₁ = X₂ = ⊥`;
  - the gcd: `pair_two_not_identified` at `n = 4`.

**Results by part.**

1. **The hull of linear views.** Here `K` is any ring and `J` any type.
   - `mem_hull_iff` and `hull_eq_iInter` give `hull A S = ⋂_j (S + ker A_j)` for any set `S`.
   - `hull_eq_linearHull` shows the hull of a subspace is the carrier of `⨅_j X ⊔ ker A_j`.
   - `private_iff` and `all_private_iff`: every point of `X` is private exactly when some view is injective on `X`.
   - `unique_iff`: `X` is unique exactly when it is identified and some view is injective on it.
   - `iInf_ker_le` and `add_iInf_ker_subset`: the rank condition, for any set and without finiteness.
2. **The count.** Here `K` is any field and `V` is finite-dimensional.
   - `one_piece`, `finrank_iInf` and `count`, the last for arbitrary views.
   - `count_injective`: `n + G·k ≤ finrank (hull) + G·m`.
   - `identified_count`: both `n + G·k ≤ k + G·m` and `n − k ≤ G·(m − k)` in `ℕ`.
   - `source_conditions`: with `G ≥ 1`, `m > k + n/G` gives `n − k ≤ G·(m − k)`, and that gives `m ≥ n/G`.
3. **Masks.**
   - `ker_mask`, `supported_sup`, `iInf_supported` and `finrank_supported` give the four facts.
   - `linearHull_masks`: the hull of the masks at `supported T` is `supported (T ∪ (⋃_j S_j)ᶜ)`.
   - `finrank_linearHull_masks`: its dimension is `n − |(⋃_j S_j) \ T|`.
   - `masks_identified_iff`: `supported T` is identified exactly when every coordinate outside `T` is kept by some mask.
   - `masks_attain`: for every `k ≤ m ≤ n` and every `G`, the posed block masks (`blockMask`) contain `T = firstCoords` and have exactly `m` coordinates each, and their hull has dimension `max k (n − G·(m − k))`.
4. **One kernel.**
   - `hull_of_shared_kernel` and `linearHull_of_shared_kernel` give `S + N` and `X ⊔ N`.
   - `ker_comp_of_intertwine` is the forward half: `A ∘ T = R ∘ A` with `R` injective on the range gives `ker (A ∘ T) = ker A`.
   - `intertwiner_of_ker_eq` is the converse. It gives the self-equivalence of `range A` that carries `A v` to `A (T v)`.
   - `hull_of_equivariant` packages the forward half for a family of symmetries.
   - `sup_eq_self_iff`.
   - `add_ne_self_of_bounded`: `S + N ≠ S` for nonempty bounded `S` in a real normed space and `N ≠ ⊥`.
   - `shared_kernel_not_identified`: under views of one nonzero kernel no nonempty bounded model is identified.
5. **Instances.**
   - **Sum of sources.**
     - `sum_reorder`: `(B ∘ Σ) ∘ T_σ = B ∘ Σ`.
     - `hull_reorderings`: the hull is `S + ker (B ∘ Σ)`.
     - `two_sources_shift`: `(s₁ + d, s₂ − d)` is in the hull, for every family of reorderings and every `d`.
   - **Unequal gains.**
     - `gains_ker_eq_iff`: `ker (A ∘ swap) = ker A ↔ a² = b²`, for `W` nontrivial.
     - `gains_disjoint`: the kernels are disjoint for `a² ≠ b²`.
     - `gains_count`: `2·k ≤ finrank (hull)` when both views are injective on `X`.
     - `gains_not_identified`: such an `X` that is identified is `⊥`.
   - **Convolution.**
     - `circ_shift`: `C ∘ τ^j = τ^j ∘ C`.
     - `ker_circ_shift`: every `C ∘ τ^j` has the kernel of `C`.
     - `hull_convolution`: under all shifts the hull is `S + ker C`.
   - **A mask under shift.**
     - `mem_linearHull_pair`: the hull of the constants is `{v | ∀ i, v (i + d) = v i}`.
     - `pair_one_identified`: at `d = 1` the constants are identified.
     - `pair_two_not_identified`: for every even `n ≥ 2`, the even-residue indicator is in the hull at `d = 2` and is not constant.
     - `pair_views_hypotheses`: each view is injective on the constants and of rank at most 2, so part 2's hypotheses hold with `G·(m − k) = n ≥ n − 1`.
     - `finrank_linearHull_pair` (attempted, proved): the hull has dimension `gcd(d, n)`, which is `n` at `d = 0`.
6. **Two sources shifted against each other.** Here `K` is any ring and `W` any module.
   - `sq_le_linearHull`: `Y × Y` lies in the hull.
   - `identified_eq`: if the model is identified, `X₁ = X₂`.
   - `disjoint_of_injective`: if some view is injective on the model, `X₁` and `X₂` are disjoint.
   - `identified_injective_bot`: if both hold, `X₁ = X₂ = ⊥`.
   - `hull_cyclic` (attempted, proved): for `W = ZMod n → K` with `(n : K) ≠ 0` and shift-invariant `X₁`, `X₂`, the hull of `X₁ × X₂` under all cyclic shifts is `(Y × Y) ⊔ span {(1, −1)}`.

**Changes from the posed form.**
- **Generality.**
  - Parts 1 and 6 and the first two bullets of part 4 hold over any ring, not only a field.
  - `finrank_supported` and `masks_identified_iff` need only `Finite` index types.
  - `masks_attain` is stated on `ι = Fin n`. Any finite `ι` is a relabelling of it, and the general mask lemmas hold for every finite `ι`.
- **Part 2's arithmetic.** It does not need `k ≤ m`.
- **Part 4's converse.** It needs `T` only surjective, not bijective. Only `range (A ∘ T) = range A` uses `T`.
- **Nonempty families.**
  - `hull_of_shared_kernel` and `hull_reorderings` need `J` nonempty: with no views the hull is `V`, not `S + N`.
  - `two_sources_shift` holds for every `J`.
- **Convolution.** `circ_shift` is proved by reindexing the circulant sum (`Equiv.sum_comp`), not through `Matrix.circulant_mul_comm`. The shifts are indexed by `j ∈ ZMod n`, with `τ^j v = v(· + j)`.
- **The even-residue example.** It holds at every even `n ≥ 2`. At `n = 2`, `d = 2 ≡ 0` and the mask has one sample.
- **The gcd.** It is reached through Bezout (`Nat.gcd_eq_gcd_ab`), not `ZMod.addOrderOf_coe`.
- **Part 6's exact hull.** It assumes `(n : K) ≠ 0` and shift invariance as `τ^j X ≤ X` for all `j`. That `τ^j` maps `X₂` onto `X₂` is derived (`shift_map_eq`).

**What this settles, for a mono mixture of two talkers.**
- **The exchange of the talkers adds no view.** Every reordering of the sources has the kernel of the sum, so the hull of any set is `S + ker (B ∘ Σ)`.
- **At unequal levels the kernels differ and the count still fails.** The two views see disjoint kernels, yet `2·k ≤ dim hull`, so no nonzero model is identified.
- **A time-invariant channel is invisible to shift symmetry.** A convolution commutes with every shift, so its hull is `S + ker C`.
- **A gap can be seen through when its spacing allows.** This is shown for one model only, the constants. The hull is the functions of period `gcd(d, n)`, so a two-sample mask identifies the constants exactly when `gcd(d, n) = 1`.
- **For linear source models the mixture gives an identified model or recoverable signals, never both.** Under shifts that keep both models, the sum puts `Y × Y` in the hull. So identification forces `X₁ = X₂`, injectivity forces `X₁ ⊓ X₂ = ⊥`, and both together force the zero model. Under all cyclic shifts the hull is exactly `(Y × Y) ⊔ span {(1, −1)}`.

**What it leaves.**
- **Equality for almost every family of views.** The numeric run found `dim hull = max(k, n − G·(m − k))` for generic views. Here equality is proved only for the block masks.
- **Models that are not subspaces.** This covers unions of subspaces and bounded sets of low dimension, which are the source's theorems. Part 6 stops applying there, since `Y × Y` is in the hull only because a subspace is closed under sums.
- **Laws as against sets.** Image sets cannot see independence of the two sources.

**Methods.**
- **Hull as a sum of kernels.**
  - `A_j v ∈ A_j(S)` exactly when `v − x ∈ ker A_j` for some `x ∈ S`. So `hull A S = ⋂_j (S + ker A_j)`.
  - For a subspace, `A_j v ∈ A_j(X)` is `v ∈ comap A_j (map A_j X) = X ⊔ ker A_j` (`Submodule.comap_map_eq`).
  - Privacy at `x ∈ X` through `A_j` is the condition `X ∩ ker A_j = 0` translated by `x`. It is therefore the same for every `x` and holds at `x = 0` exactly when the view is injective on `X`.
  - Uniqueness is `support_unique_iff` with these two readings.
- **The count.**
  - **One piece.** Restrict `A` to `P = X ⊔ ker A`. Its range is `map A P = map A X`, and its kernel is `ker A`, since `ker A ≤ P`. So `dim P = dim map A X + dim ker A`, and rank and nullity of `A` give `dim P + rank A = n + dim map A X`.
  - **Intersections.** Induct over a finset with `dim (U ⊓ R) + dim (U ⊔ R) = dim U + dim R` and `dim (U ⊔ R) ≤ n`.
  - **The count.** Summing one piece over `j` and substituting into the intersection bound with `U_j = X ⊔ ker A_j` gives `count`.
  - **Injective views.** Here `dim map A_j X = k`, from `X ⊓ ker A_j = 0`, and `rank A_j ≤ m`.
  - **Identified.** The hull is `X`. The truncated form uses `k = dim map ≤ rank ≤ m` when `J` is nonempty.
- **Masks.**
  - `ker (mask S) = supported Sᶜ`.
  - Splitting `v` by the indicator of `T` gives `supported T ⊔ supported U = supported (T ∪ U)`.
  - The infimum is `supported` on the coordinates in every `T_j`.
  - `mask` is surjective, so rank and nullity give `dim supported T = |T|`.
  - So the hull is `supported (⋂_j (T ∪ S_jᶜ)) = supported (T ∪ (⋃ S_j)ᶜ)`.
  - Supports are injective by testing `Pi.single i 1`, which gives the identification criterion.
  - **Block masks.** A coordinate `k ≤ i < n` lies in a block `[k + o_j, m + o_j)`, `o_j = min(j(m − k), n − m)`, exactly when `i < k + min(n − k, G(m − k))`.
    - Given such an `i`, take `j = ⌊(i − k)/(m − k)⌋`. If `j(m − k) > n − m`, the capped last block `[n − (m − k), n)` still contains `i`.
    - Conversely, the blocks end before `n` and before `k + G(m − k)`.
    - The hull's support is then `[0, k) ∪ [k + c, n)` with `c = min(n − k, G(m − k))`. Its size `n − c` is `max(k, n − G(m − k))`.
- **One kernel.**
  - Equal kernels make every term of `⋂_j (S + ker A_j)` the same.
  - **Forward.** `R(Av) = 0 = R(A0)` with `R` injective on the range gives `Av = 0`.
  - **Converse.** Compose `range A ≅ V/ker A = V/ker (A∘T) ≅ range (A∘T) = range A`. The last equality is where surjectivity of `T` enters. On `A v` the composite reads `A (T v)`.
  - **Bounded sets.** With `u ∈ N` nonzero and `s ∈ S`, every `s + t u` is in `S + N = S`. At `t = (R + ‖s‖ + 1)/‖u‖` this contradicts `‖·‖ ≤ R` on `S`, since `‖t u‖ ≤ ‖s + t u‖ + ‖s‖`.
- **Instances.**
  - **Reorderings.** `Σ_i v(σ i) = Σ_i v i`.
  - **Gains.**
    - `(a² − b²) s₁ = a(a s₁ + b s₂) − b(b s₁ + a s₂)`, and the same with `s₂`, so for `a² ≠ b²` the kernels are disjoint.
    - The kernel of `A` is nonzero, by `(b w, −a w)` or `(0, w)`. So disjoint kernels cannot be equal.
    - For `a² = b²`, `b = ±a` makes `A ∘ swap = ±A`.
    - The count with `n = 2d`, `G = 2` and `m = d` gives `2k ≤ dim hull`.
  - **Convolution.** `Σ_k h(i − k) v(k + j) = Σ_k h(i + j − k) v(k)`, by `k ↦ k + j`. A shift is injective, so it serves as the intertwiner `R`.
  - **The mask under shift.**
    - `v ∈ constants ⊔ ker (mask S ∘ τ^j)` exactly when `v(· + j)` is constant on `S`. For `S = {a, a + d}` and all `j`, this is `v(i + d) = v(i)` for every `i`.
    - **Period `d` equals period `g = gcd(d, n)`.** Bezout gives `g ≡ d·x (mod n)`, and `g ∣ d` gives the converse. Each follows by iterating the period, `v(x + q·e) = v(x)`.
    - Functions of period `g` on `ZMod n`, with `g ∣ n`, are linearly equivalent to `Fin g → K`. One direction restricts to `r < g`. The other reads `w(i mod g)`, which is well defined because `(i + g) mod n mod g = i mod g`. So the dimension is `g`.
    - **At `d = 1`.** Induction on `i.val` gives `v i = v 0`.
    - **At `d = 2` and `n` even.** `(i + 2) mod n` has the parity of `i`.
- **Two sources shifted.**
  - **`Y × Y` in the hull.** For `(y, y′) ∈ Y × Y`, `z = y + T_j y′ ∈ Y`, because `T_j` maps `X₁` into `X₁` and `X₂` onto `X₂`. Write `z = x₁ + T_j x₂` with `x_i ∈ X_i`. Then `(y, y′)` and `(x₁, x₂)` have the same image under view `j`.
  - **Identified.** The diagonal `(y, y)` of `Y × Y` gives `Y ≤ X₁` and `Y ≤ X₂`.
  - **Injective.** For `x ∈ X₁ ⊓ X₂`, write `x = T_j x₂` with `x₂ ∈ X₂`. Then `(−x, x₂)` is in the model and in `ker` of view `j`, so `x = 0`.
  - **Exact hull under all cyclic shifts.**
    - `(1, −1)` is in every kernel.
    - For `p` in the hull, `p₁ + τ^j p₂ ∈ Y` for all `j`, so `τ^j p₂ − p₂ ∈ Y`.
    - Average over `j`: `Σ_j τ^j p₂ = (Σ_i p₂ i)·1`. So `μ·1 − p₂ ∈ Y`, with `μ = n⁻¹ Σ_i p₂ i`.
    - Then `p = (p₁ + p₂ + (μ1 − p₂), −(μ1 − p₂)) + (−μ)(1, −1)`, where `p₁ + p₂ ∈ Y` is the `j = 0` view.
