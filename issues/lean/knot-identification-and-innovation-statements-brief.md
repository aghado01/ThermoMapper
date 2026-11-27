# The knots of a spline space, truncated powers and the prior as a process: statements S126 to S129

Posed 2026-11-26 at the user's direction ("Pose all four"), after two papers in `D:\aghado01\bibliotecha\compendia\batch` were read against the spline statements ([the literature notes](free-knot-spline-literature.md), "Batch 261127"). It follows the [follow-ups brief](follow-ups-and-levin-peres-statements-brief.md).

## Why

- **Two knot configurations are two models, and nothing says so.** The sampler's state is a knot set. That its spline space determines the knot set, with multiplicities, is Yuan, Chen and Zhou's Lemma A1. Lean has knot insertion at one knot (S95, S113) and no statement about spaces.
- **The expansion at a knot stops at one knot.** S125a writes a curve near one break in truncated powers. The global form, and the count of a space's coordinates, are not stated.
- **Lean's B-spline is a recurrence.** The sources define it as a divided difference of truncated powers, or as a differenced Green's function. The two are not joined.
- **The prior on knots is a process, and has no statement.** Under the Poisson count prior with uniform locations the knots are Poisson points. Dadi, Aziznejad and Unser's innovation model gives that law, its second moments, and its relation to the smoothing prior.

## Sources

Paths are under `D:\aghado01\bibliotecha\compendia\splines`, where both papers were moved from `compendia\batch` after this brief was posed. Errata are marked inline in each paper and listed in `compendia\batch\errata copy.md`, which still covers them; use the corrected readings.

| Source | Where | For |
|---|---|---|
| Yuan, Chen and Zhou (2013), § 2.3: Lemma 1, Theorem 1; Appendix A, properties 1 to 5; Appendix C: Lemma A1 and the proof of Theorem 1 | `yuan_2013_adaptive_bspline_knot_selection` | S126 |
| Dadi, Aziznejad and Unser (2020), § II.A and § II.B: compound-Poisson innovations and (4), (7); § III: (8), the B-spline β = L_d{ρ}, Proposition 2 | `dadi_unser_2020_matched_splines` | S127, S128, S129 |
| Schumaker, Lemma 4.51's expansion and the B-spline's definition | `codices/Schumaker2007/Schumaker_Ch04_…` | S127, S128 |

## The setting

In Lean: `Spline/PiecewisePoly.lean` (`PiecewisePoly`, `AgreeMult`, `InSpace`), `Spline/KnotSplitting.lean` (`knot_expansion`, `valueJump`), `Spline/KnotInsertion.lean` and `KnotInsertionRepeated.lean` (`insertKnot`, `boehm`, `knot_insertion_le`, `boehm_mem_Icc`), `Spline/BSplineSmooth.lean` (`bsplinePoly`, `derivative_bsplinePoly`, `clampedCurve`), `MeasurableConvergence.lean` (`clamped_sum_one`), `ActiveSubspace/DirectionMoves.lean` (`poisson_count_ratio`).

## The statements

**S126. Nested spaces, and the space identifies its knots** (Yuan, Chen and Zhou: Appendix A, property 5; Lemma A1; Lemma 1 and Theorem 1 in their corrected reading). A *knot law* is a ν : ℝ → ℕ, zero off a finite set, with values at most m. A curve lies in the space of order m with knots ν when its pieces have degree below m and it agrees across every point b to orders 0, …, m − 1 − ν(b). Where ν(b) = 0 that makes the two pieces at b equal.
- **(a) Nested.** If ν ≤ ν′ at every point, the space with ν lies in the space with ν′.
- **(b) An exact member.** For 1 ≤ k ≤ m, the curve that is 0 left of ξ and (x − ξ)^{m−k} from ξ on lies in the space with ν(ξ) = k, and in no space with ν′(ξ) < k.
- **(c) Lemma A1.** The space with ν lies in the space with ν′ exactly when ν ≤ ν′. The source's proof ends with a strict inequality where it shows the weak one (erratum 9).
- **(d) On the bases.** By `knot_insertion_le`, each B-spline on a sequence is a combination, with weights in [0, 1], of two on the sequence with one knot inserted. So after finitely many insertions every B-spline on the first sequence lies in the span of those on the last.
- **(e) The corrected Lemma 1.** A finite selection of B-splines, each on a sequence that the common refinement u_B refines: every combination of them lies in the span of the B-splines on u_B. That is all Theorem 1's proof uses. *Witness that Lemma 1 fails as printed:* on the clamped cubic knots with no interior knot, the first basis function is (1 − x)³ on [0, 1), and no multiple of it is the constant 1, which every clamped basis reproduces (`clamped_sum_one`).
- *Why it matters.* (c) is the statement that the sampler's states index distinct models. (a) and (d) are the birth move's inclusion.

**S127. The truncated-power form** (Dadi, Aziznejad and Unser, (8) at L = Dᵐ; Schumaker's expansion in Lemma 4.51). A curve f in the space of order m ≥ 1 with multiplicities μ, breaks b₁ < ⋯ < b_K, leftmost piece p.
- **(a) The form.** f(x) = p(x) + Σ_{b ≤ x} Σ_{i=m−μ(b)}^{m−1} c_{b,i}·(x − b)ⁱ/i!, with c_{b,i} the jump of the i-th derivative at b. At simple knots there is one term per break, c_b·(x − b)^{m−1}/(m − 1)!. *The route:* `knot_expansion` at each break, from the left.
- **(b) The converse.** Every such sum, with p of degree below m, is the evaluation of a curve in that space.
- **(c) Coordinates.** If the sum vanishes at every x then p = 0 and every c is zero. So the space on K simple knots has the m + K coordinates (p, c), which is Theorem 4.53's bound plus one.
- **(d) A knot with no jump goes.** If every c_{b,i} at b is zero, f lies in the space without b. With S126b, the truncated power is the exact member.
- **(e) The reading as an innovation.** The (m − 1)-th derivative of the pieces is a step function that jumps by c_b at b, and the m-th derivative of every piece is zero. That is Dᵐf = Σ c_b·δ_b in the only form that needs no distributions.
- **Witness.** One knot at order 2: p = 0 and c = 1 give (x − b)₊.

**S128. The B-spline as a divided difference of truncated powers** (Schumaker's definition; Dadi, Aziznejad and Unser's β = L_d{ρ} at L = Dᵐ).
- **(a) The identity.** For knots t_i < ⋯ < t_{i+m} and m ≥ 1: `bspline t m i x` = (t_{i+m} − t_i)·Σ_{k=0}^{m} (t_{i+k} − x)₊^{m−1}/∏_{l≠k} (t_{i+k} − t_{i+l}), with (y − x)₊⁰ read as 1 for y > x and 0 otherwise, the half-open convention.
- **(b) On a grid.** With t_k = k·h: `bspline` = Σ_{k=0}^{m} (−1)ᵏ·C(m, k)·(x − k·h)₊^{m−1}/((m − 1)!·h^{m−1}), with (x − kh)₊⁰ read as 1 for x ≥ kh. This is the m-th difference of the Green's function of Dᵐ, the paper's β up to the factor h^{m−1}.
- **(c) With S127,** if cheap: the truncated-power coordinates of a B-spline are these weights.
- **Witness.** The hat function at m = 2 on 0, 1, 2.
- If the general identity outgrows the stage, land (b), and (a) at orders up to 4, and say what the induction lacks.

**S129. The prior's knots as Poisson points, and second moments** (Dadi, Aziznejad and Unser, § II.A, § III.A, Propositions 1 and 2, with erratum 9). Write P_Λ(n) = e^{−Λ}·Λⁿ/n!.
- **(a) Splitting.** P_Λ(j + k)·C(j + k, j)·pʲ·(1 − p)ᵏ = P_{Λp}(j)·P_{Λ(1−p)}(k), and the same over r cells with the multinomial coefficient. So a Poisson number of points, each placed independently, has independent Poisson counts in disjoint cells. Under the Poisson count prior with uniform knots, the count in a part of the window of relative length p is Poisson with mean Λ·p.
- **(b) Second moments at a fixed count.** K pairs (A_k, τ_k), mutually independent, each amplitude independent of its location, with E A_k = 0 and E A_k² = σ², the locations of one law. For bounded measurable g and g′: E[(Σ_k A_k·g(τ_k))·(Σ_k A_k·g′(τ_k))] = K·σ²·E[g(τ)·g′(τ)].
- **(c) Proposition 2's content.** Mixing (b) over a Poisson count of mean n·T, with σ² = σ_w²/n and uniform locations on [0, T]: the second moment is σ_w²·∫₀ᵀ g·g′, the same at every n. If cheap, at g = ρ(t − ·) and g′ = ρ(u − ·) with ρ the truncated power: the covariance of the jump process at t and u, written out at m = 1 as σ_w²·min(t, u).
- **(d) Erratum 9 as a statement.** For y > 0 and n ≥ 1, n·(e^{−y/n} − 1) > −y. So the compound-Poisson variable of rate n with Gaussian amplitudes of variance σ²/n does not have the Gaussian's characteristic function at any ξ ≠ 0; and it has mass at least e^{−n} at zero. The laws agree in two moments and not in law.
- *What it says.* The free-knot prior with independent jumps has the smoothing prior's covariance at every rate, and is not that prior.
- *Assumed.* The support gate restricts the prior to the gate's family; (a) is for the prior before the gate. BARS's coefficient prior is the unit-information prior on B-spline coefficients, not independent jumps: (b) to (d) are about the innovation model, which shares the knot law and not the coefficient law.

*Checked outside Lean* (`spline_papers_check.py`, seed 20261130, and `s127_recheck.py`). S128a against the recurrence at orders 1 to 5 on random distinct knots, to 10⁻¹¹, and S128b to 5·10⁻¹⁴. S127a on 400 combinations of B-splines with well-separated simple knots, the jumps read from S128's weights, to 4·10⁻¹³. S129a in both forms to 6·10⁻¹⁷. S129b by full enumeration of discrete laws at K up to 3, to 10⁻¹⁵. S129d over 400 pairs.

## Assumed, and not posed

- **Fourier transforms.** Yuan, Chen and Zhou's (A.2) and its erratum, and the paper's frequency responses, need integrals of exponentials that no statement here asks for.
- **Operators other than Dᵐ.** The matched splines of a general rational operator are Schumaker's L-splines; not posed.
- **The limit in law** of the compound-Poisson processes as the rate grows. S129 stops at second moments.
- **The Lasso and the pruning rule** of the first paper, with its errata 5 and 6: methods, not statements about splines.

## Scope and order

- **Stages,** each ending in its commits, a report entry here, and one terse message to the supervising session naming both.
  1. S126.
  2. S127.
  3. S129.
  4. S128.
- **Where a fallback is written,** land the rest, state what the part lacks, and go on. A part that turns out false is returned with its counterexample and the corrected form.
- **A witness for every statement,** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability.
- **Placement.** Spline statements beside the modules they extend under `Enthymemata/Spline/`; S129 in a new module under `Enthymemata/ReversibleJump/` or `Enthymemata/BARS/`, named by what it states.
- **Left alone:** `src/`, `tests/`, `docs/`, the Lemma modules, and the statements of existing modules.

## Done

- S126 to S129 proved without `sorry`, each with its witness, or a part returned with a counterexample and the corrected form proved. Any part left open is named with what it lacks.
  - **Met 2026-11-26** (stage 1 to 4 reports). S126, S127 and S129 in full; S128 (a) at every order and (b), with (c), marked "if cheap", not built. Yuan's Lemma 1 returned with its counterexample (`lemma1_printed_fails`) and the corrected form proved (S126e); erratum 9 stated as `compound_poisson_not_gaussian`.
- A report appended here, one entry per stage, each ending in a **Methods** section, with an **In progress** entry kept current while work is open. The theory brief's cited list and reading list are updated where a statement closes or adds an item.
  - **Met 2026-11-26.** Four stage entries below. The theory brief's reading list gains Yuan, Chen and Zhou (stage 1) and Dadi, Aziznejad and Unser (stage 3).

## Working rules

Those of the [free-knot spline statements brief](free-knot-spline-statements-brief.md#working-rules).

## Report

### In progress

Updated 2026-11-26, after stage 4. S126 to S129 are proved; their reports are below. Left: S128c, marked "if cheap", since proved as S131 (open-remainder brief, stage 2); S129b holds under its posed hypotheses by S135.

- **Building:** nothing. The brief's four stages are done.

### 2026-11-26 — Stage 1: S126 proved

**Landed:** `bdacc9de`, and the commit that adds this entry.

**Per statement.** `Spline/KnotLaw.lean` holds 12 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-s126.lean`). No `sorry`, no axiom. No existing statement changes.

| | Status | What it states |
|---|---|---|
| The setting | stated | `IsKnotLaw m ν`: `ν` is zero off a finite set and at most `m`. `InKnotSpace f m ν`: the pieces have degree below `m`, and `AgreeMult m ν` holds at every point, the breaks playing no part. `piece_eq_of_knotLaw_zero`: where `ν b = 0` the two pieces at `b` are equal. `InSpace.inKnotSpace`: a member of `InSpace m μ` lies in the space whose knot law is `μ` on its breaks and `0` off them. |
| (a) | proved | `InKnotSpace.mono`: if `ν ≤ ν′` everywhere, the space with `ν` lies in the space with `ν′`. |
| (b) | proved | `truncPow ξ p`: `0` left of `ξ` and `(x − ξ)^p` from `ξ` on. For `1 ≤ k ≤ m`: `truncPow_inKnotSpace`, `(x − ξ)₊^{m−k}` lies in the space with `knotAt ξ k`, which is `k` at `ξ` and `0` elsewhere. `truncPow_not_inKnotSpace`: it lies in no space with `ν′(ξ) < k`. `isKnotLaw_knotAt`: that law is a knot law. |
| (c) | proved | `inKnotSpace_subset_iff`, Lemma A1: for a knot law `ν` of order `m`, the space with `ν` lies in the space with `ν′` exactly when `ν ≤ ν′` everywhere. It shows the weak inequality, which is what the source's proof establishes (erratum 9). |
| (d) | proved | `Refines t u`: `u` is reached from `t` by finitely many insertions `t_ℓ ≤ z < t_{ℓ+1}` into monotone sequences. `bspline_mem_span_of_refines`: every B-spline on `t` lies in the span of the B-splines on `u`. |
| (e) | proved | `combo_mem_span_of_refines`, the corrected Lemma 1: any combination of a finite selection of B-splines, each on a sequence that `u` refines, lies in the span of the B-splines on `u`. |
| Witnesses | proved | `refines_witness`: the clamped cubic knots with `½` inserted refine those with no interior knot, and the first basis lies in the span of the second. `lemma1_printed_fails`: on the clamped cubic knots with no interior knot, the basis reproduces `1` on `[0, 1)`. The first B-spline is `1` at `0` and `⅛` at `½`, so no multiple of it is the constant `1`. |

**Changes from the posed form.**
- *(c) needs only `ν ≤ m`.* The finiteness in `IsKnotLaw` is not used, and `ν′` needs nothing.
- *The refinement relation* is stated as `Refines` by insertions. The source's "u_B refines each sequence" is read as reachability by Boehm insertions, which is how (d) uses it.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 12, as above.
- Clean-archive verify on `bdacc9de`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**The pieces where `ν` is zero.** If `ν b = 0`, agreement covers the orders `0` to `m − 1`. The difference of the two pieces has degree below `m`, so it is its own Taylor polynomial at `b` (`knot_expansion`). Every coefficient is a jump of a derivative, and every jump is zero. So the pieces have the same values everywhere and are equal.

**(b).** The truncated power is `0` on the left and `(X − ξ)^{m−k}` from `ξ` on.
- *In the space:* the derivatives of orders `j < m − k` of `(X − ξ)^{m−k}` vanish at `ξ` (`iterate_derivative_X_sub_pow`), and agreement with `ν(ξ) = k` asks for exactly the orders `j + k < m`. Elsewhere the two pieces are equal.
- *In no smaller space:* with `ν′(ξ) < k`, agreement would ask for the order `m − k` too. There the right piece's derivative is `(m − k)! ≠ 0` and the left's is `0`.

**(c).** One direction is (a). For the other, suppose `ν(ξ) > ν′(ξ)`. Then `1 ≤ ν(ξ) ≤ m`, and `(x − ξ)₊^{m−ν(ξ)}` lies in the space with `knotAt ξ (ν ξ) ≤ ν`, so in the space with `ν` by (a). By (b) it lies in no space with `ν′`.

**(d), (e).** By induction on `Refines`. One insertion writes `N_j = α_j·N̂_j + (1 − α_{j+1})·N̂_{j+1}` as functions (`knot_insertion_le`), and a span is closed under such combinations. A finite combination of members of a span lies in it (`Submodule.sum_mem`).

**The witness.** The basis reproduces `1` by `sum_bspline_Ico`. The values `1` and `⅛` of the first B-spline are computed from the recurrence by `norm_num`. If `c·N₀ = 1` on `[0, 1)`, then `c = 1` from `x = 0` and `c/8 = 1` from `x = ½`.

### 2026-11-26 — Stage 2: S127 proved

**Landed:** `de23efbc`, and the commit that adds this entry.

**Per statement.** `Spline/TruncatedPowerForm.lean` holds 13 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-s127.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| (a) The form | proved | `eval_eq_truncPow_form`: a curve in the space of order `m` with multiplicities `μ` is its leftmost piece (the piece at `lowPoint`) plus `Σ_{b ≤ x} Σ_{i=m−μ(b)}^{m−1} c_{b,i}·(x − b)ⁱ/i!`, where `c_{b,i} = derivJump b i` is the jump of the `i`-th derivative at `b`. `eval_eq_truncPow_form_simple`: at simple knots there is one term per break, `c_{b,m−1}·(x − b)^{m−1}/(m − 1)!`. Supporting: `piece_eq_telescope`, by which the piece at `x` is the leftmost piece plus the jumps of the pieces at the breaks up to `x`, for any curve; `derivJump_eq_zero`. |
| (b) The converse | proved | `truncCurve m μ B p c`: breaks `B`, leftmost piece `p`, and jump coefficients `c b i` for `m − μ b ≤ i < m`. `truncCurve_eval`: it evaluates to the sum. `truncCurve_inSpace`: with `p` of degree below `m` and `μ` in `[1, m]` on `B`, it lies in the space. |
| (c) Coordinates | proved | `truncPow_coords`: if the sum vanishes at every `x`, then `p = 0` and every `c b i` is zero. So on `K` simple knots the space has the `m + K` coordinates `(p, c)`, one more than Theorem 4.53's bound. |
| (d) A knot with no jump goes | proved | `piece_eq_leftPiece_of_jumps_zero`: zero jumps of every order below `m` make the two pieces at `b` equal. `eraseBreak`, `eraseBreak_inSpace`: removing `b` from the breaks keeps the pieces and the membership. With S126b, `(x − ξ)₊^{m−k}` is the exact member at a knot of multiplicity `k`. |
| (e) The innovation | proved | `innovation`: the `m`-th derivative of every piece is zero, and the `(m − 1)`-th is a constant. At each point it jumps by `c_{b,m−1}`, as a constant polynomial. |
| The witness | proved | `truncPow_witness`: at order 2 with one knot, `p = 0` and `c = 1`, the curve lies in the space with a simple knot and evaluates to `max (x − b) 0 = (x − b)₊`. |

**Changes from the posed form.**
- *(c) holds for any `p`.* It is stated for any polynomial `p`, of any degree.
- *(e)'s step function* is stated piece by piece: the `(m − 1)`-th derivative of each piece is a constant, and the jump between the two pieces at `b` is `c_{b,m−1}`.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 13, as above.
- Clean-archive verify on `de23efbc`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** none.

#### Methods

**(a).** By induction on the number of breaks at or below `x`. With none, the piece is the leftmost one (`piece_eq_lowPoint`). Otherwise let `b` be the largest such break:
- the piece at `x` is the piece at `b`;
- the piece just left of `b` is the piece at `leftStart b`, whose breaks at or below it are the others.

So the pieces telescope (`piece_eq_telescope`). Each jump `piece b − leftPiece b` has degree below `m` and is its own Taylor polynomial at `b` (`knot_expansion`), with the jumps of the derivatives as coefficients. `AgreeMult` zeroes those of the orders `i` with `i + μ b < m` (`derivJump_eq_zero`), leaving `m − μ(b) ≤ i < m`.

**(b).** The curve's piece at `x` is `p` plus the shifted sums of the breaks up to `x`, constant between breaks, of degree below `m`. At a point `b`:
- if `b` is a break, the piece at `b` is the piece just left of it plus `Σ_{i ≥ m−μ(b)} dᵢ·(X − b)ⁱ`, whose derivatives of the orders below `m − μ(b)` vanish at `b` (`eval_iterate_derivative_shifted`);
- otherwise the two pieces are equal.

**(c).** By strong induction on the break set:
- *Left of the first break* the sum is `p`, which then has infinitely many roots and is zero.
- *On `[b₀, b₁)`*, between the first break and the next, the sum is `Q = Σᵢ c_{b₀,i}/i!·(X − b₀)ⁱ`. It has infinitely many roots, so it is zero. Its `i`-th derivative at `b₀` is `c_{b₀,i}` (`eval_iterate_derivative_shifted_self`), so every `c_{b₀,i}` is zero.
- *The remaining breaks:* `b₀`'s terms are then zero everywhere, and the induction applies to the other breaks.

**(d).** With every jump at `b` zero, the two pieces at `b` agree by the Taylor argument of S126.
- *The curve without `b`:* its pieces stay constant across `b`.
- *Agreement:* at a point beyond `b`, it is checked from `b` itself, where `f`'s agreement applies. At `b` the two sides are one piece.

**(e).** A polynomial of degree below `m` has zero `m`-th derivative and a constant `(m − 1)`-th derivative (`natDegree_iterate_derivative`). The difference of the two constants at `b` is the jump of the `(m − 1)`-th derivative there.

### 2026-11-26 — Stage 3: S129 proved

**Landed:** `8174d3ab`, and the commit that adds this entry.

**Per statement.** `BARS/PoissonKnots.lean` holds 12 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-s129.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| The setting | proved | `poissonP Λ n = e^{−Λ}·Λⁿ/n!`. `hasSum_poissonP`: these probabilities sum to `1`. `hasSum_mul_poissonP`: their mean is `Λ`. |
| (a) Splitting | proved | `poisson_split`: `P_Λ(j + k)·C(j + k, j)·pʲ·(1 − p)ᵏ = P_{Λp}(j)·P_{Λ(1−p)}(k)`. `poisson_split_multinomial`: the same over `r` cells whose shares sum to `1`, with the multinomial coefficient. `poisson_thinning`: summed over `k`, the count in a cell of share `p` is Poisson of mean `Λ·p`. |
| (b) Second moments at a fixed count | proved | `second_moment_fixed_count`. Take `K` amplitudes `A_k` and locations `τ_k`, all `2K` mutually independent (`iIndepFun (Sum.elim A τ)`), with `A_k ∈ L²`, `E A_k = 0`, `E A_k² = σ²`, and every location of law `ν`. For measurable `g`, `g′` bounded by `C`: `E[(Σ A_k·g(τ_k))·(Σ A_k·g′(τ_k))] = K·σ²·∫ g·g′ dν`. `second_moment_witness`: Rademacher amplitudes and locations of any probability law `ν`, as the coordinates of a product space, meet every hypothesis with `σ² = 1`, at every `K`. |
| (c) Proposition 2's content | proved | `poisson_mixture_second_moment`: mix `K·(σ_w²/n)·(I/T)` over a Poisson count of mean `n·T`, where `I = ∫₀ᵀ g·g′` and `I/T` is (b)'s `∫ g·g′ dν` for uniform locations. The result is `σ_w²·I` at every rate `n`. `jump_covariance_order_one`: at `m = 1`, with `ρ(x) = 1` for `x ≥ 0`, `∫₀ᵀ ρ(t − s)·ρ(u − s) ds = min(t, u)` for `0 ≤ t ≤ T`, `0 ≤ u`. So the covariance is `σ_w²·min(t, u)`. |
| (d) Erratum 9 | proved | `erratum9_ineq`: `n·(e^{−y/n} − 1) > −y` for `y > 0` and real `n > 0`. `compound_poisson_not_gaussian`: at every `ξ ≠ 0`, `exp(n·(e^{−σ²ξ²/(2n)} − 1)) > exp(−σ²ξ²/2)`, and the probability of no jump is `P_n(0) = e^{−n} > 0`. |

**Changes from the posed form.**
- *(b)'s independence* is assumed of all `2K` variables at once. The brief states it as the pairs mutually independent and each amplitude independent of its location. The two hypotheses are equivalent, but the equivalence is not proved here.
- *(c) is the mixture in series form.* The second moment at each count comes from (b), and is not tied to a random count on one probability space; the Poisson weights carry the mixing. The uniform law's `∫ g·g′ dν = I/T` is written in, not derived.
- *(d) compares the two characteristic functions in closed form.* The compound-Poisson characteristic function `exp(n·(φ_A − 1))` is the standard formula and is not derived in Lean. The mass at zero is stated as `P_n(0)`, the probability that no jump occurs.
- *(d)'s `n`* is any positive real, not only `n ≥ 1`.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 12, as above.
- Clean-archive verify on `8174d3ab`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** the equivalence of the two independence hypotheses in (b), if wanted.

#### Methods

**(a)** is algebra:
- `e^{−Λ} = e^{−Λp}·e^{−Λ(1−p)}`, and `C(j + k, j)·j!·k! = (j + k)!` (`Nat.add_choose_mul_factorial_mul_factorial`).
- Over `r` cells: `e^{−Λ} = Π e^{−Λpᵢ}` since `Σ pᵢ = 1`, `Λ^{Σnᵢ}·Π pᵢ^{nᵢ} = Π (Λpᵢ)^{nᵢ}`, and the multinomial coefficient times `Π nᵢ!` is `(Σ nᵢ)!` (`Nat.multinomial_spec`).
- *Thinning* multiplies the splitting identity by `Σ_k P_{Λ(1−p)}(k) = 1`, which is the exponential series (`NormedSpace.expSeries_div_hasSum_exp`).
- *The mean* shifts the index: `(n + 1)·P_Λ(n + 1) = Λ·P_Λ(n)`.

**(b).** Expand the product into `Σ_k Σ_l E[A_k·g(τ_k)·A_l·g′(τ_l)]`. Every term is integrable: `A_k·A_l` is integrable by Hölder at `(2, 2)` (`MemLp.integrable_mul`), and the rest is bounded.
- *For `k ≠ l`:* `A_k` is independent of the tuple `(τ_k, A_l, τ_l)` (`iIndepFun.indepFun_finset` on disjoint index sets), so of any measurable function of it. The term is `E[A_k]·E[…] = 0` (`IndepFun.integral_fun_mul_eq_mul_integral`, which needs only measurability).
- *For `k = l`:* `A_k²` is independent of `g(τ_k)·g′(τ_k)`, so the term is `σ²·E[g(τ_k)·g′(τ_k)] = σ²·∫ g·g′ dν` (`integral_map`).
- Summing gives `K·σ²·∫ g·g′ dν`.

*The witness* is the product measure of `K` Rademacher laws and `K` copies of `ν`, whose coordinates are mutually independent (`iIndepFun_pi`). Each coordinate has its factor as law (`measurePreserving_eval`). The Rademacher law has mean `0` and second moment `1`, and is bounded by `1` almost everywhere, hence in `L²` (`MemLp.of_bound`).

**(c).** `Σ_K P_{nT}(K)·K = n·T`, so the mixture is `n·T·(σ_w²/n)·(I/T) = σ_w²·I`. At `m = 1` the integrand is the indicator of `(−∞, min(t, u)]`. Its integral over `(0, T]` is the length of `(0, min(t, u)]`.

**(d).** Strictly, `e^z > 1 + z` for `z ≠ 0` (`Real.add_one_lt_exp`); at `z = −y/n`, multiply by `n`. The two exponents are then ordered, and `exp` is strictly increasing.

### 2026-11-26 — Stage 4: S128 proved, (a) at every order and (b); (c) not built

**Landed:** `f5deeeae`, and the commit that adds this entry.

**Per statement.** `Spline/DividedDifference.lean` holds 14 theorems, all on `propext`, `Classical.choice` and `Quot.sound` (`artifacts/follow-ups/axioms-s128.lean`). No `sorry`, no axiom.

| | Status | What it states |
|---|---|---|
| Divided differences | proved | `divDiff y f a n = Σ_{k ≤ n} f_{a+k}/nodeProd y a n k`, where `nodeProd` is `Π_{l ≠ k} (y_{a+k} − y_{a+l})` with the factor `l = k` read as `1`. `divDiff_succ`: on distinct nodes, `[y_a..y_{a+n+1}] f = ([y_{a+1}..y_{a+n+1}] f − [y_a..y_{a+n}] f)/(y_{a+n+1} − y_a)`. `divDiff_mul_linear`, Leibniz's rule with a linear factor: `[y_a..y_{a+n+1}]((· − x)·f) = (y_a − x)·[y_a..y_{a+n+1}] f + [y_{a+1}..y_{a+n+1}] f`. |
| (a) The identity | proved | `bspline_eq_divDiff`. At every order `m ≥ 1`, for knots `t_i < ⋯ < t_{i+m}`: `bspline t m i x = (t_{i+m} − t_i)·Σ_{k=0}^{m} (t_{i+k} − x)₊^{m−1}/Π_{l≠k} (t_{i+k} − t_{i+l})`. Here `tpow z 0` is `1` for `z > 0` and `0` otherwise, the half-open convention. |
| (b) On a grid | proved | `bspline_grid`: with `t_k = k·h`, `h > 0`, `m ≥ 1`: `bspline = Σ_{k=0}^{m} (−1)ᵏ·C(m, k)·(x − k·h)₊^{m−1}/((m − 1)!·h^{m−1})`, where `tpowF z 0` is `1` for `z ≥ 0`. Supporting: `nodeProd_grid`, the grid node product `h^m·(−1)^{m−k}·k!·(m − k)!`; `pow_eq_tpowF_add`, `zᵖ = (z)₊ᵖ + (−1)ᵖ·(−z)₊ᵖ` under the two conventions; `sum_choose_pow_eq_zero`, the `m`-th difference of `(x − k·h)^p` vanishing for `p < m`. |
| (c) With S127 | not built | Marked "if cheap". The jumps of the `(m − 1)`-th derivative of a B-spline at its knots are the divided-difference weights times `(t_{i+m} − t_i)·(m − 1)!`. This would join `derivJump` to `nodeProd` through S127's coordinates, but it is not stated. |
| The witness | proved | `hat_witness`: the hat function on `0, 1, 2` is `½` at `½` and at `3/2` by the recurrence, and the grid form gives the same values. |

**Changes from the posed form.**
- *(a) is stated with an `if`-guarded node product:* `Π_{l ≤ m} (if l = k then 1 else t_{i+k} − t_{i+l})`, the posed `Π_{l≠k}`.
- *(a)'s hypothesis* is the strict order of `t_i, …, t_{i+m}` only, not of the whole sequence.
- *The fallback was not needed.* (a) holds at every order, not only up to 4.

**Gates:**
- `lake build` by name with the linter set: no warnings.
- `#print axioms` on all 14, as above.
- Clean-archive verify on `f5deeeae`: build, axioms and meta-CI exit 0, no `sorryAx`.

**Follow-ups:** (c), if wanted.

#### Methods

**The two identities of divided differences**, coefficient by coefficient. Peeling the last node gives `W_{n+1}(k) = W_n(k)·(y_k − y_{n+1})` for `k ≤ n`; peeling the first gives `W_{n+1}(k + 1) = W′_n(k)·(y_{k+1} − y_0)` (`nodeProd_succ_last`, `nodeProd_succ_first`).
- *The recurrence.* For `1 ≤ k ≤ n`, `1/W′ − 1/W″ = ((y_k − y_0) − (y_k − y_{n+1}))/W_{n+1} = (y_{n+1} − y_0)/W_{n+1}`. The end coefficients `k = 0` and `k = n + 1` take one side each.
- *Leibniz.* Split `y_k − x = (y_k − y_0) + (y_0 − x)`. The first part cancels the factor `l = 0` of every node product but the one at `k = 0`, where it vanishes.

**(a)**, by induction on the order.
- *Order 1:* the two-term sum is `[x < t_{i+1}] − [x < t_i]`, which is the indicator of `[t_i, t_{i+1})`.
- *The step:* the recurrence gives `N_{i,m+1} = (x − t_i)·[t_i..t_{i+m}]φ + (t_{i+m+1} − x)·[t_{i+1}..t_{i+m+1}]φ`, with `φ = (· − x)₊^{m−1}`. Since `(z)₊^m = z·(z)₊^{m−1}` (`tpow_succ`), Leibniz and the recurrence of divided differences turn `(t_{i+m+1} − t_i)·[t_i..t_{i+m+1}]((· − x)·φ)` into the same expression.

**(b).** (a) at `t_k = k·h` writes the B-spline with backward powers `(kh − x)₊^{m−1}` and node products `h^m·(−1)^{m−k}·k!·(m − k)!`. Two steps turn it into the posed form:
- each backward power is `(−1)^{m−1}·((x − kh)^{m−1} − (x − kh)₊^{m−1})`;
- the polynomial part sums to zero. That is the vanishing `m`-th forward difference of a polynomial of degree below `m` (`fwdDiff_iter_pow_eq_zero_of_lt`, `fwdDiff_iter_eq_sum_shift`), at the shift `−x/h`.

The remaining signs `(−1)ᵏ`, `(−1)^{m−k}` and `(−1)^{m−1}` are split by parity. Inconsistent cases fall to the relation `(−1)^{m−1}·(−1) = (−1)ᵏ·(−1)^{m−k}`.
