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

**For a later brief.** Equality for almost every family of views. Unions of subspaces as source models under relative shifts: the smallest model class that escapes part 6. Laws under relative shifts, where independence enters. Operators equivariant up to a modulation, such as a choice of Fourier rows. A mask of more than two samples under shift, where the spacing condition becomes a condition on a difference set.
