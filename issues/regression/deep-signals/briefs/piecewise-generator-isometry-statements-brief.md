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
