# Piecewise generator isometry statements: a Lean brief

Date: 2026-11-23. Status: **posed at the user's request on 2026-11-23** ("lets queue those follow ups next"). Drafted by the coordinating session. It follows [measurement-row isometry statements](measurement-row-isometry-statements-brief.md) (S36–S38), whose later-brief list named it. Siblings posed with it: [isometry with high probability](isometry-probability-statements-brief.md) and [sampling-set kernels](sampling-set-kernel-statements-brief.md).

## Why

S36 gives `RangeRestrictedIsometry` for a generator whose range lies in one subspace. A ReLU generator's range lies in a union of subspaces, one for each linear piece. S41 says which subspaces must carry the isometry and how many there are. The two-sided condition of S19 needs the spans of four pieces. The one-sided bound that uniqueness and stability use needs only the spans of two. The difference is a factor of two in dimension and a square in the count, and it decides how many measurement rows a probabilistic statement will ask for.

The posing is the coordinating session's. The witness that pair spans do not suffice and the claim about cell closures were checked numerically. Nothing is formal. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **Existing Lean to read first:**
  - [IsometryCondition.lean](../../../../lean/Enthymemata/GenerativePrior/IsometryCondition.lean): `RangeRestrictedIsometry`.
  - [IsometryFromNet.lean](../../../../lean/Enthymemata/GenerativePrior/IsometryFromNet.lean): `QuadBound`, `QuadBound.bilin`, `isoForm`, `IsBallNet`, `isometry_of_net`, `rric_of_net`.
  - [SignPatterns.lean](../../../../lean/Enthymemata/GenerativePrior/SignPatterns.lean): `signCell`, `strictPatterns`, `region_bound`, `relu_eq_masked_linear`, `no_regions_of_zero_row`.
- **Hand and Voroninski,** arXiv 1705.07576, for the condition itself, as cited in the S17–S22 brief, [generative-prior-statements-brief.md](generative-prior-statements-brief.md).

## The statements

Numbering continues from S40. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions.** E and F are real inner product spaces, A : E → F is linear and G : X → E is any map, as in `RangeRestrictedIsometry`. A family of subspaces V i, i in ι, covers G when every G x lies in some V i. A pair span is V i ⊔ V j, and a four-fold span is V i₁ ⊔ V i₂ ⊔ V i₃ ⊔ V i₄.

**S41. A generator with many linear pieces.**
- *Two-sided.* Let the family V cover G. If |‖A w‖² − ‖w‖²| ≤ δ·‖w‖² for every w in every four-fold span, then `RangeRestrictedIsometry A G δ`.
- *With nets.* Let the family V cover G with every four-fold span of finite dimension. If every four-fold span W has a ρ-net U of its ball, ρ < 1/2, with |‖A u‖² − ‖u‖²| ≤ t on U, then `RangeRestrictedIsometry A G (t/(1 − 2ρ))`.
- *One-sided.* Let the family V cover G and c > 0. If c·‖w‖ ≤ ‖A w‖ for every w in every pair span, then c·‖G x₁ − G x₂‖ ≤ ‖A (G x₁) − A (G x₂)‖ for all codes. So A∘G separates what G separates, and for every z in F, ‖G x₁ − G x₂‖ ≤ (‖A (G x₁) − z‖ + ‖A (G x₂) − z‖)/c.
- *Counting.* For a family of P subspaces, each of dimension at most k, there are at most P⁴ four-fold spans, each of dimension at most 4k, and at most P² pair spans, each of dimension at most 2k.
- *Pair spans do not give the two-sided condition.* For 0 < τ ≤ 1 put c = (1 − τ²)/(1 + τ²) and s = 2τ/(1 + τ²). In ℝ⁴ take the lines through d₁ = e₁, d₂ = c·e₁ + s·e₂, d₃ = e₃, d₄ = c·e₃ + s·e₄, the generator G on four codes with G i = dᵢ, and the map A with A e₁ = e₁, A e₂ = e₂, A e₃ = e₃ and A e₄ = (3/5)·e₂ + (4/5)·e₄. Then:
  - on every pair span, |‖A w‖² − ‖w‖²| ≤ (3/5)·s²·‖w‖²;
  - `RangeRestrictedIsometry A G ε` fails for every ε < (3/5)·(1 + c)/2, at the secants d₁ − d₂ and d₃ − d₄;
  - on ℝ⁴, |‖A w‖² − ‖w‖²| ≤ (3/5)·‖w‖², so the first bullet gives `RangeRestrictedIsometry A G (3/5)`.

  The ratio of the constant the condition needs to the constant on pair spans is (1 + τ²)/(4τ²), unbounded as τ → 0. At τ = 1/3 the two constants are 27/50 and 27/125.
- *One ReLU layer.* Let aᵢ, i in a finite ι with n elements, be nonzero linear functionals on E of finite dimension k, L x = (max 0 (aᵢ x))ᵢ the layer, and M_s the masked linear map of `relu_eq_masked_linear` for a strict pattern s. Then:
  - L x = M_s x for every x in the closure of `signCell` s;
  - every x of E lies in the closure of some sign cell;
  - so the range of L lies in the union of the ranges of the M_s over the strict patterns: at most 2·Σ_{j<k} C(n − 1, j) subspaces, each of dimension at most k.

  State what happens with a zero row, which has no cells (`no_regions_of_zero_row`) and contributes a zero output.
- *Depth (if cheap).* For a composition of d such layers with widths n₁, …, n_d on a code space of dimension k, the range lies in a union of at most Π 2·Σ_{j<k} C(nᵢ − 1, j) subspaces, each of dimension at most k.

## Scope and order

- **Order:** after S36–S40 and the `rric_of_net` instance already requested. Every bullet is required except the one marked "if cheap".
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability. The pair-span family is the witness for the first, third and fourth bullets as well: say so where it instantiates them.
- **Placement** beside `IsometryFromNet` in `GenerativePrior`, in its symbols. The ReLU bullets extend `SignPatterns` or sit in a sibling that imports it.
- **For a later brief:** biases; the weight distribution condition on the same pieces; a generator whose pieces are not all of one dimension.
- **Left alone:** `src/`, `tests/`, `docs/`.

## Done

- S41 proved without `sorry`, with its witnesses, or returned with a counterexample and the corrected form proved.
- A report appended to this brief: the modules, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proofs concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example an empty family, a single piece, or k = 0).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.

## Report (Lean chip, 2026-11-23)

Every required bullet is proved without `sorry`, each with a witness. No posing was false. The depth bullet ("if cheap") is returned open; see below.

**Modules.** Both sit in `lean/Enthymemata/GenerativePrior/`, in namespace `GenerativePrior`, and the barrel imports them.
- `PiecewiseIsometry.lean` holds the first five bullets, beside `IsometryFromNet` and in its symbols.
- `ReluPieces.lean` imports `SignPatterns` and holds the ReLU bullet.
- The candidate note is `lean/Protolemmata/GenerativePrior/piecewise-generator-isometry-lemmas.md`.

**Checks.** Every closed result prints `[propext, Classical.choice, Quot.sound]`: 10 in PiecewiseIsometry and 5 in ReluPieces. The build compiles from the committed sources (`--no-build` exits 0), and meta-CI marks both files `PROOF-CLOSED`. Correction: this build was not lint-clean. Two flexible `simp` calls in `PiecewiseIsometry.lean` and an unused `Fintype` in `dense_offHyperplanes` were cleared with S42's commit.

### Per bullet
- **Conventions.** `fourSpan V i₁ i₂ i₃ i₄`, `pairSpan V i j` and `Covers V G` are the posed notions.
- **Two-sided.** `rric_of_fourSpans` is as posed.
- **With nets.** `rric_of_fourSpan_nets` is as posed. Finite dimension of each four-fold span and the existence of its net are hypotheses, per span.
- **One-sided.** `lower_of_pairSpans`, `separates_of_pairSpans` and `stable_of_pairSpans` are as posed.
- **Counting.** `count_spans` counts the distinct spans as the image of ι⁴ (and ι²). Each V i is finite-dimensional with dimension at most k.
- **Pair spans do not give the two-sided condition.** `pair_spans_not_enough` holds for every τ > 0, wider than the posed 0 < τ ≤ 1.
  - It gives the pair-span bound (3/5)s².
  - It shows the failure for every ε < (3/5)(1 + c)/2, at the secants d₁ − d₂ and d₃ − d₄.
  - It gives `RangeRestrictedIsometry … (3/5)` through the first bullet.
  - `pair_ratio` gives the ratio (1 + τ²)/(4τ²) and the values 27/50 and 27/125 at τ = 1/3.
- **Witnesses.**
  - `piece_family_witness` instantiates the first, third and fourth bullets on the pair-span family at τ = 1/3: the two-sided condition with 3/5, the one-sided bound with c = √(2/5), and four-fold spans of dimension at most 4.
  - `fourSpan_nets_witness` instantiates the net bullet with V = ⊤ on ℝ, the five-point net and A = √(5/4)·I.
- **One ReLU layer.**
  - `maskedMap A s` is the posed M_s.
  - `relu_eq_masked_closure` is L = M_s on the closure of the sign cell.
  - `mem_closure_signCell`: with every row nonzero, every x lies in the closure of a nonempty cell.
  - `relu_range_cover`: the range is covered by the strict patterns, with the region bound and dimension at most k. The bound takes a row index, as `region_bound` does; with no rows and k = 0 the bound would fail.
  - `relu_cover_witness`: the coordinate rows of the plane.
- **A zero row.** `zero_row_facts` shows:
  - there are no strict cells, so the strict-pattern cover says nothing;
  - the zero row's output is always 0;
  - the closed cells of all 2ⁿ patterns still cover the range, with L x = M_s x for s = {i | 0 < aᵢ x}.

  Dropping the zero rows restores the count for the others.
- **Depth (if cheap): open.** The proof needs each layer's arrangement restricted to the range of the previous piece, a subspace of dimension at most k. The region bound would be applied there, and the bounds multiplied through the composition. That restriction of `strictPatterns` to a subspace is not in the harness, and building it is not cheap. The one-layer statement is complete.

### Methods

**Four-fold spans suffice.** For codes x₁, …, x₄ in pieces i₁, …, i₄, both secants G x₁ − G x₂ and G x₃ − G x₄ lie in the four-fold span W. On W, the diagonal bound |b(w, w)| ≤ δ‖w‖² for the symmetric form b(u, v) = ⟨Au, Av⟩ − ⟨u, v⟩ polarizes to |b(u, v)| ≤ δ‖u‖‖v‖ (`QuadBound.bilin` on W). That is the condition. With nets, S36's `isometry_of_net` on each W supplies the diagonal bound.

**Pair spans suffice for one side.** A single secant lies in a pair span, so c‖G x₁ − G x₂‖ ≤ ‖A(G x₁ − G x₂)‖. Separation and stability follow, the latter from the triangle inequality through any z.

**Counting.** Spans are indexed by ι⁴ and ι², and dim(U ⊔ W) ≤ dim U + dim W.

**The ℝ⁴ example.** The shear's defect is ‖Ax‖² − ‖x‖² = (6/5)·x₂x₄, with polar form (3/5)(x₂y₄ + x₄y₂).
- **Pair spans.** On every pair span except span{d₂, d₄}, x₂x₄ = 0. There w = αd₂ + βd₄ has x₂ = αs and x₄ = βs, with d₂ ⊥ d₄ unit. So the defect (6/5)αβs² is at most (3/5)s²(α² + β²) = (3/5)s²‖w‖².
- **The failure.** For the secants u = d₁ − d₂ and v = d₃ − d₄, the polar form is (3/5)s². Also ‖u‖‖v‖ = 2(1 − c) and s² = (1 − c)(1 + c), so the condition needs ε ≥ (3/5)(1 + c)/2.
- **On all of ℝ⁴,** |(6/5)x₂x₄| ≤ (3/5)(x₂² + x₄²) ≤ (3/5)‖x‖².

**One ReLU layer.** The closed cell {aᵢ ≥ 0 on s, ≤ 0 off s} is closed and contains the open cell, so it contains its closure, and there max(0, aᵢx) equals the masked row.
- **Density.** With nonzero rows, each kernel is a proper subspace and so has empty interior (`Submodule.eq_top_of_nonempty_interior'`). The complement of the hyperplanes is a finite intersection of open dense sets, hence dense (Baire).
- **The cover.** Every point off the hyperplanes lies in the cell of its own sign pattern. The closure of the finite union of cells is the union of their closures, so every x lies in the closure of a nonempty cell. The number of nonempty cells is `strictPatterns_bound`.
- **A zero row** kills every strict cell, and its output is identically 0.
