# BAMRS: the surface statements in Lean

Status: index, 2026-11-24. The statements are posed in `issues/lean/free-knot-spline-statements-brief.md` (Part 3, and S60c, S60d, S65 from Part 4); its report holds the changes from the posed forms and the methods. This note lists where each surface statement lives in Lean, and its form. Namespace `BAMRS`. Points are `Fin d → ℝ`; the brief's two-variable statements are at `d = 2`.

| Statement | Module | Lean form |
|---|---|---|
| S56a | `Enthymemata/BAMRS/MultiAffine.lean` | `IsMultiAffine g` (affine in each coordinate, the others fixed); `multiAffine_exists_vertex_max`, `multiAffine_exists_vertex_min` on `Icc L U` |
| S56b | same | `CellwiseMultiAffine B f` (on every box whose sides hold no break of the axis sets `B i` in their interiors, `f` is multi-affine); `strictLocalMaxOn_mem_breaks`: a strict local extremum relative to `Icc Lo Hi`, whose ends are breaks, has every coordinate at a break |
| S56c | same | `weak_max_fills_line`: `1 − |T − ½|`, weak maxima along `T = ½`, none strict |
| S56d | same | `bilinear_critical_iff`, `bilinear_about_critical`, `bilinear_saddle` |
| S57a | `Enthymemata/BAMRS/CubicRidge.lean` | `discrimPoly A B C = B² − 4AC`; `natDegree_discrimPoly_le` |
| S57b | same | `ridgePt`, `valleyPt`; `quadOf_eq_zero_iff_branches`, `secondDeriv_ridge`, `ridge_isStrictLocalMax`, `valley_isStrictLocalMin` |
| S57c | same | `ridgeBranch`; `hasDerivAt_ridgeBranch`, slope `−∂_θ∂_T f / ∂²_T f` |
| S57d to S57f | same | `fold_identity`, `discrimPoly_sign_split`, `root_not_fold` |
| S57g | same | `interiorStationary`; `interiorStationary_ncard_eventually`, `exceptional_finite` |
| S60c, S60d | `Enthymemata/ReversibleJump/TargetForm.lean` (namespace `ReversibleJump`) | `restricted_count_marginal_prod`, `count_law_product_iff`; `wholeStateLaw_eq`, `partialRedrawLaw_eq`, `rejection_schemes_differ` |
| S65 | `Enthymemata/ReversibleJump/CornerMass.lean` | `integral_corner`, `integral_corner_prod`, `prod_corner_const` |

S55 and S58 take the surface carrier the supervising session steered on 2026-11-24: a box partition in `Fin d → ℝ`, each cell a finite tensor expansion over an arbitrary family of polynomial factors.
