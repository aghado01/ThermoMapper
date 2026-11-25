import Enthymemata.BAMRS.BernsteinCoefficients
import Enthymemata.BAMRS.SmoothAgreement
import Enthymemata.BAMRS.TensorDraw
import Mathlib.Analysis.Calculus.Deriv.Pi

/-!
# S87's edge step

Statement S87 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, the step
`enclosure_partial₀` left to its caller: on a subdivision whose half-open cells each lie in one cell
of a `BoxSurface` agreeing to order 1 along axis 0 and continuous along axis 1, the surface's first
partial, read from the cell in force, is on every closed cell the first partial of the cell inside
(`partial₀_eq`). The right edge is agreement along axis 0; on the top edge the two cells agree in
value along the edge, so their polynomials in `x₀` are one (`cellPoly₀_top`) and so are their
derivatives; the corner combines the two.

* `hasDerivAt_restrict₀`: that partial is the derivative of the restriction along axis 0.
* `enclosure_partial₀_of_agree`, `enclosure_critical_of_agree`: so the kept cells hold every zero
  of the partial in the box, every point where the restriction along axis 0 is stationary among
  them, and so every critical point of the surface. Stated from `AgreeAxis`, it
  does not wait on S85e; a bicubic draw at simple knots agrees to order 2 along both axes.
* `tensorDraw_cubic_agreeAxis`: the bicubic tensor draw over the clamped cubic basis with one
  interior knot agrees to order 2 along both axes (S85e with S88), so it meets the edge step.
* `bernCoeff_halves`, `enclosure_tensor_halves`: `enclosure_tensor` on two cells that share an
  edge, `y₀ − 3/4` on `[0, ½] × [0, 1]` and `[½, 1] × [0, 1]` read through `bernCoeff`.
-/

open Set Finset Polynomial

namespace BAMRS

namespace BoxSurface

variable {κ : Type*} (S : BoxSurface 2 κ)

/-- The polynomial in `x₀` of the cell `cd`, at the height `x₁ = s`. -/
noncomputable def cellPoly₀ (cd : Finset (Fin 2 → κ) × ((Fin 2 → κ) → ℝ)) (s : ℝ) : ℝ[X] :=
  ∑ α ∈ cd.1, C (cd.2 α * (S.factor 1 (α 1)).eval s) * S.factor 0 (α 0)

theorem axisPoly_zero (y : Fin 2 → ℝ) : S.axisPoly 0 y = S.cellPoly₀ (S.cell y) (y 1) := by
  unfold axisPoly cellPoly₀
  refine Finset.sum_congr rfl fun α _ => ?_
  rw [show (univ.erase (0 : Fin 2)) = {1} by decide, Finset.prod_singleton]

theorem axisPoly_one_eval (y : Fin 2 → ℝ) (s : ℝ) :
    (S.axisPoly 1 y).eval s = (S.cellPoly₀ (S.cell y) s).eval (y 0) := by
  unfold axisPoly cellPoly₀
  rw [eval_finsetSum, eval_finsetSum]
  refine Finset.sum_congr rfl fun α _ => ?_
  rw [show (univ.erase (1 : Fin 2)) = {0} by decide, Finset.prod_singleton]
  simp only [eval_mul, eval_C]
  ring

theorem eval_derivative_cellPoly₀ (cd : Finset (Fin 2 → κ) × ((Fin 2 → κ) → ℝ)) (s t : ℝ) :
    (derivative (S.cellPoly₀ cd s)).eval t = ∑ α ∈ cd.1, cd.2 α *
      (derivative (S.factor 0 (α 0))).eval t * (S.factor 1 (α 1)).eval s := by
  unfold cellPoly₀
  rw [derivative_sum, eval_finsetSum]
  refine Finset.sum_congr rfl fun α _ => ?_
  rw [derivative_C_mul, eval_mul, eval_C]
  ring

/-- A point below `b` with no break of `B` between, at or above `a < b`. -/
theorem exists_gap_below (B : Finset ℝ) {a b : ℝ} (hab : a < b) :
    ∃ x ∈ Ico a b, ∀ c ∈ B, c ≤ x ∨ b ≤ c := by
  obtain ⟨x, hx, hgap⟩ :=
    (⟨B, fun _ => 0, fun _ _ _ _ => rfl⟩ : Spline.PiecewisePoly).exists_gap_left b
  exact ⟨max x a, ⟨le_max_right _ _, max_lt hx hab⟩,
    fun c hc => (hgap c hc).imp (fun h => h.trans (le_max_left _ _)) id⟩

/-- A point above `a` with no break of `B` between, at or below `b > a`. -/
theorem exists_gap_above (B : Finset ℝ) {a b : ℝ} (hab : a < b) :
    ∃ e, a < e ∧ e ≤ b ∧ ∀ c ∈ B, c ≤ a ∨ e ≤ c := by
  obtain ⟨e, he, hgap⟩ :=
    (⟨B, fun _ => 0, fun _ _ _ _ => rfl⟩ : Spline.PiecewisePoly).exists_gap_right a
  exact ⟨min e b, lt_min he hab, min_le_right _ _,
    fun c hc => (hgap c hc).imp id fun h => (min_le_left _ _).trans h⟩

/-- **The top edge.** If the surface is continuous along axis 1, then at a point `y` of the top edge
`x₁ = d₁` of a closed cell whose half-open part lies in the cell at `z`, the cell in force at `y`
and the cell at `z` have one polynomial in `x₀` at the height `d₁`. -/
theorem cellPoly₀_top (h1 : S.AgreeAxis 1 0) {c₀ d₀ c₁ d₁ : ℝ} (hc₁ : c₁ < d₁)
    (z : Fin 2 → ℝ)
    (hcell : ∀ w : Fin 2 → ℝ, w 0 ∈ Ico c₀ d₀ → w 1 ∈ Ico c₁ d₁ → S.cell w = S.cell z)
    (y : Fin 2 → ℝ) (hy0 : y 0 ∈ Ico c₀ d₀) (hy1 : y 1 = d₁) :
    S.cellPoly₀ (S.cell y) d₁ = S.cellPoly₀ (S.cell z) d₁ := by
  obtain ⟨x₁, hx₁, hgap₁⟩ := exists_gap_below (S.breaks 1) hc₁
  obtain ⟨e, hye, hed, hgap₀⟩ := exists_gap_above (S.breaks 0) hy0.2
  refine eq_of_infinite_eval_eq _ _ ((Set.Ico_infinite hye).mono fun t ht => ?_)
  have hw : S.cell (Function.update y 0 t) = S.cell y := by
    refine S.cell_eq _ _ fun i c hc => ?_
    fin_cases i
    · simp only [Fin.zero_eta, Fin.isValue, Function.update_self]
      constructor
      · intro h; exact h.trans ht.1
      · intro h
        rcases hgap₀ c hc with h' | h'
        · exact h'
        · exact absurd (h'.trans h) (not_le.2 ht.2)
    · simp only [Fin.mk_one, Fin.isValue, ne_eq, one_ne_zero, not_false_eq_true,
        Function.update_of_ne]
  have hu1 : (Function.update y 0 t) 1 = d₁ := by
    rw [Function.update_of_ne (by decide)]; exact hy1
  have := h1 (Function.update y 0 t) x₁ (by rw [hu1]; exact hx₁.2)
    (fun c hc => by rw [hu1]; exact hgap₁ c hc) 0 le_rfl
  simp only [Function.iterate_zero, id] at this
  rw [axisPoly_one_eval, axisPoly_one_eval, hw, hu1, hcell _ (by
      rw [Function.update_of_ne (by decide), Function.update_self]
      exact ⟨hy0.1.trans ht.1, ht.2.trans_le hed⟩) (by
      rw [Function.update_self]; exact hx₁)] at this
  simp only [Function.update_of_ne (show (0 : Fin 2) ≠ 1 by decide), Function.update_self]
    at this
  exact this.symm

/-- **S87's edge step.** Under agreement of order 1 along axis 0 and continuity along axis 1, at
every point of a closed cell whose half-open part lies in the cell at `z`, the first partial of the
cell in force is that of the cell at `z`. -/
theorem partial₀_eq (h0 : S.AgreeAxis 0 1) (h1 : S.AgreeAxis 1 0) {c₀ d₀ c₁ d₁ : ℝ}
    (hc₀ : c₀ < d₀) (hc₁ : c₁ < d₁) (z : Fin 2 → ℝ)
    (hcell : ∀ w : Fin 2 → ℝ, w 0 ∈ Ico c₀ d₀ → w 1 ∈ Ico c₁ d₁ → S.cell w = S.cell z)
    (y : Fin 2 → ℝ) (hy0 : y 0 ∈ Icc c₀ d₀) (hy1 : y 1 ∈ Icc c₁ d₁) :
    (derivative (S.axisPoly 0 y)).eval (y 0) = ∑ α ∈ (S.cell z).1, (S.cell z).2 α *
      (derivative (S.factor 0 (α 0))).eval (y 0) * (S.factor 1 (α 1)).eval (y 1) := by
  rw [← S.eval_derivative_cellPoly₀]
  have key : ∀ w : Fin 2 → ℝ, w 0 ∈ Ico c₀ d₀ → w 1 ∈ Icc c₁ d₁ →
      S.cellPoly₀ (S.cell w) (w 1) = S.cellPoly₀ (S.cell z) (w 1) := by
    intro w hw0 hw1
    rcases hw1.2.lt_or_eq with h | h
    · rw [hcell w hw0 ⟨hw1.1, h⟩]
    · rw [h]
      exact S.cellPoly₀_top h1 hc₁ z hcell w hw0 h
  rcases hy0.2.lt_or_eq with hlt | heq
  · rw [S.axisPoly_zero, key y ⟨hy0.1, hlt⟩ hy1]
  · obtain ⟨x, hx, hgap⟩ := exists_gap_below (S.breaks 0) hc₀
    have := h0 y x (by rw [heq]; exact hx.2) (fun c hc => by rw [heq]; exact hgap c hc) 1 le_rfl
    simp only [Function.iterate_one] at this
    have hu1 : (Function.update y 0 x) 1 = y 1 := Function.update_of_ne (by decide) _ _
    have hu0 : (Function.update y 0 x) 0 ∈ Ico c₀ d₀ := by rw [Function.update_self]; exact hx
    rw [← this, S.axisPoly_zero, key (Function.update y 0 x) hu0 (by rw [hu1]; exact hy1), hu1]

/-- The first partial, read from the cell in force, is the derivative of the restriction along
axis 0, under agreement of order 1 along that axis. -/
theorem hasDerivAt_restrict₀ (h0 : S.AgreeAxis 0 1) (y : Fin 2 → ℝ) :
    HasDerivAt (fun t => S.eval (Function.update y 0 t))
      ((derivative (S.axisPoly 0 y)).eval (y 0)) (y 0) := by
  have h := (S.restrictAxis 0 y).hasDerivAt_eval (S.restrictAxis_agreeOrder h0 y) (y 0)
  rw [show (fun t => S.eval (Function.update y 0 t)) = (S.restrictAxis 0 y).eval from
    funext fun t => (S.restrictAxis_eval 0 y t).symm]
  convert h using 1
  change _ = (derivative (S.axisPoly 0 (Function.update y 0 (y 0)))).eval (y 0)
  rw [Function.update_eq_self]

/-- **S87 with its edge step.** If on a subdivision covering a box each half-open cell lies in the
cell of the surface at `z k`, the surface agrees to order 1 along axis 0 and is continuous along
axis 1, and the factors have degree at most `n + 1` on axis 0 and `m` on axis 1, then every point
of the box at which the restriction along axis 0 is stationary lies in a cell whose Bernstein
coefficients for the first partial do not share a strict sign. -/
theorem enclosure_partial₀_of_agree {ι : Type*} {n m : ℕ}
    (hdeg₀ : ∀ k, (S.factor 0 k).natDegree ≤ n + 1) (hdeg₁ : ∀ k, (S.factor 1 k).natDegree ≤ m)
    (h0 : S.AgreeAxis 0 1) (h1 : S.AgreeAxis 1 0) {box : Set (Fin 2 → ℝ)} (z : ι → Fin 2 → ℝ)
    (c₀ d₀ c₁ d₁ : ι → ℝ) (h₀ : ∀ k, c₀ k < d₀ k) (h₁ : ∀ k, c₁ k < d₁ k)
    (hcell : ∀ k, ∀ w : Fin 2 → ℝ, w 0 ∈ Ico (c₀ k) (d₀ k) → w 1 ∈ Ico (c₁ k) (d₁ k) →
      S.cell w = S.cell (z k))
    (hcover : box ⊆ ⋃ k, {y | y 0 ∈ Icc (c₀ k) (d₀ k) ∧ y 1 ∈ Icc (c₁ k) (d₁ k)}) :
    ∀ y ∈ box, HasDerivAt (fun t => S.eval (Function.update y 0 t)) 0 (y 0) →
      ∃ k, ¬ ((∀ (i : Fin (n + 1)) (j : Fin (m + 1)), 0 <
        ∑ α ∈ (S.cell (z k)).1, (S.cell (z k)).2 α *
          bernCoeff (derivative (S.factor 0 (α 0))) (c₀ k) (d₀ k) n i *
          bernCoeff (S.factor 1 (α 1)) (c₁ k) (d₁ k) m j) ∨
        ∀ (i : Fin (n + 1)) (j : Fin (m + 1)), ∑ α ∈ (S.cell (z k)).1, (S.cell (z k)).2 α *
          bernCoeff (derivative (S.factor 0 (α 0))) (c₀ k) (d₀ k) n i *
          bernCoeff (S.factor 1 (α 1)) (c₁ k) (d₁ k) m j < 0) ∧
      y ∈ {y | y 0 ∈ Icc (c₀ k) (d₀ k) ∧ y 1 ∈ Icc (c₁ k) (d₁ k)} := by
  intro y hy hstat
  refine enclosure_partial₀ S hdeg₀ hdeg₁ (F := fun y => (derivative (S.axisPoly 0 y)).eval (y 0))
    z c₀ d₀ c₁ d₁ h₀ h₁ (fun k w hw0 hw1 => ?_) hcover y hy
    (hstat.unique (S.hasDerivAt_restrict₀ h0 y)).symm
  exact S.partial₀_eq h0 h1 (h₀ k) (h₁ k) (z k) (hcell k) w hw0 hw1

/-- **S87 at the critical points.** Under the hypotheses of `enclosure_partial₀_of_agree`, every
critical point of the surface in the box, a point where its derivative is zero, lies in a cell whose
Bernstein coefficients for the first partial do not share a strict sign: the restriction along
axis 0 is stationary there. -/
theorem enclosure_critical_of_agree {ι : Type*} {n m : ℕ}
    (hdeg₀ : ∀ k, (S.factor 0 k).natDegree ≤ n + 1) (hdeg₁ : ∀ k, (S.factor 1 k).natDegree ≤ m)
    (h0 : S.AgreeAxis 0 1) (h1 : S.AgreeAxis 1 0) {box : Set (Fin 2 → ℝ)} (z : ι → Fin 2 → ℝ)
    (c₀ d₀ c₁ d₁ : ι → ℝ) (h₀ : ∀ k, c₀ k < d₀ k) (h₁ : ∀ k, c₁ k < d₁ k)
    (hcell : ∀ k, ∀ w : Fin 2 → ℝ, w 0 ∈ Ico (c₀ k) (d₀ k) → w 1 ∈ Ico (c₁ k) (d₁ k) →
      S.cell w = S.cell (z k))
    (hcover : box ⊆ ⋃ k, {y | y 0 ∈ Icc (c₀ k) (d₀ k) ∧ y 1 ∈ Icc (c₁ k) (d₁ k)}) :
    ∀ y ∈ box, HasFDerivAt S.eval (0 : (Fin 2 → ℝ) →L[ℝ] ℝ) y →
      ∃ k, ¬ ((∀ (i : Fin (n + 1)) (j : Fin (m + 1)), 0 <
        ∑ α ∈ (S.cell (z k)).1, (S.cell (z k)).2 α *
          bernCoeff (derivative (S.factor 0 (α 0))) (c₀ k) (d₀ k) n i *
          bernCoeff (S.factor 1 (α 1)) (c₁ k) (d₁ k) m j) ∨
        ∀ (i : Fin (n + 1)) (j : Fin (m + 1)), ∑ α ∈ (S.cell (z k)).1, (S.cell (z k)).2 α *
          bernCoeff (derivative (S.factor 0 (α 0))) (c₀ k) (d₀ k) n i *
          bernCoeff (S.factor 1 (α 1)) (c₁ k) (d₁ k) m j < 0) ∧
      y ∈ {y | y 0 ∈ Icc (c₀ k) (d₀ k) ∧ y 1 ∈ Icc (c₁ k) (d₁ k)} := by
  intro y hy hcrit
  refine S.enclosure_partial₀_of_agree hdeg₀ hdeg₁ h0 h1 z c₀ d₀ c₁ d₁ h₀ h₁ hcell hcover y hy ?_
  have hc : HasFDerivAt S.eval (0 : (Fin 2 → ℝ) →L[ℝ] ℝ) (Function.update y 0 (y 0)) := by
    rwa [Function.update_eq_self]
  have := hc.comp_hasDerivAt (y 0) (hasDerivAt_update y 0 (y 0))
  simpa [Function.comp_def] using this

end BoxSurface

/-- **The edge step's instance.** The bicubic tensor draw over the clamped cubic basis with the
interior knot `½` on each axis agrees to order 2 along both axes, for every coefficient array: its
members are twice continuously differentiable (S85e), so the draw is (S88). -/
theorem tensorDraw_cubic_agreeAxis (β : Fin 5 → Fin 5 → ℝ) (i : Fin 2) :
    (tensorDraw (fun i : Fin 5 => Spline.clampedCurve Spline.cubicKnots 4 5 i)
      (fun i : Fin 5 => Spline.clampedCurve Spline.cubicKnots 4 5 i) 3 3 β).AgreeAxis i 2 := by
  have hd : ∀ i : Fin 5, (Spline.clampedCurve Spline.cubicKnots 4 5 i).DegreeLE 3 := fun i =>
    (Spline.clampedCurve_spec Spline.clampedKnots_cubicKnots i).2.1
  have hc : ∀ i : Fin 5, ContDiff ℝ 2 (Spline.clampedCurve Spline.cubicKnots 4 5 i).eval :=
    fun i => Spline.PiecewisePoly.contDiff_eval 2 _
      (Spline.clampedCurve_agreeOrder Spline.clampedKnots_cubicKnots 2
        (fun j h1 h2 => by omega) i)
  refine BoxSurface.agreeAxis_of_contDiff _ ?_ i
  rw [show (tensorDraw (fun i : Fin 5 => Spline.clampedCurve Spline.cubicKnots 4 5 i)
      (fun i : Fin 5 => Spline.clampedCurve Spline.cubicKnots 4 5 i) 3 3 β).eval =
      fun z => ∑ j, ∑ l, β j l * (Spline.clampedCurve Spline.cubicKnots 4 5 j).eval (z 0) *
        (Spline.clampedCurve Spline.cubicKnots 4 5 l).eval (z 1) from
    funext (tensorDraw_eval hd hd β)]
  refine ContDiff.sum fun j _ => ContDiff.sum fun l _ => ?_
  exact (contDiff_const.mul ((hc j).comp (contDiff_apply ℝ ℝ 0))).mul
    ((hc l).comp (contDiff_apply ℝ ℝ 1))

/-! ### `enclosure_tensor` on two cells sharing an edge -/

/-- The Bernstein coefficients of `x − 3/4` on `[0, ½]` and `[½, 1]`, and of `1` on `[0, 1]`. -/
theorem bernCoeff_halves :
    bernCoeff (X - C (3 / 4)) 0 (1 / 2) 1 0 = -3 / 4 ∧
      bernCoeff (X - C (3 / 4)) 0 (1 / 2) 1 1 = -1 / 4 ∧
      bernCoeff (X - C (3 / 4)) (1 / 2) 1 1 0 = -1 / 4 ∧
      bernCoeff (X - C (3 / 4)) (1 / 2) 1 1 1 = 1 / 4 ∧ bernCoeff (C 1) 0 1 0 0 = 1 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;>
    simp [bernCoeff, Finset.sum_range_succ, coeff_X, coeff_C] <;> norm_num

/-- **S87's witness on two cells sharing an edge.** `y₀ − 3/4`, the tensor sum of the one term
`(x − 3/4)·1`, on `[0, ½] × [0, 1]` and `[½, 1] × [0, 1]`: read through `bernCoeff`, the left cell's
coefficients are all negative, so it is discarded, and the zero `(3/4, 0)` lies in a kept cell, the
right one. -/
theorem enclosure_tensor_halves :
    (∀ (i : Fin 2) (j : Fin 1), (1 : ℝ) * bernCoeff (X - C (3 / 4)) 0 (1 / 2) 1 i *
      bernCoeff (C 1) 0 1 0 j < 0) ∧
    ∃ k : Fin 2, ¬ ((∀ (i : Fin 2) (j : Fin 1), 0 < ∑ _α ∈ ({()} : Finset Unit), (1 : ℝ) *
        bernCoeff (X - C (3 / 4)) (![0, 1 / 2] k) (![1 / 2, 1] k) 1 i *
        bernCoeff (C 1) ((fun _ => 0 : Fin 2 → ℝ) k) ((fun _ => 1 : Fin 2 → ℝ) k) 0 j) ∨
      ∀ (i : Fin 2) (j : Fin 1), ∑ _α ∈ ({()} : Finset Unit), (1 : ℝ) *
        bernCoeff (X - C (3 / 4)) (![0, 1 / 2] k) (![1 / 2, 1] k) 1 i *
        bernCoeff (C 1) ((fun _ => 0 : Fin 2 → ℝ) k) ((fun _ => 1 : Fin 2 → ℝ) k) 0 j < 0) ∧
      (![3 / 4, 0] : Fin 2 → ℝ) ∈ {y : Fin 2 → ℝ | y 0 ∈ Set.Icc (![0, 1 / 2] k) (![1 / 2, 1] k) ∧
        y 1 ∈ Set.Icc ((fun _ => 0 : Fin 2 → ℝ) k) ((fun _ => 1 : Fin 2 → ℝ) k)} := by
  obtain ⟨b0, b1, -, -, bq⟩ := bernCoeff_halves
  refine ⟨fun i j => ?_, ?_⟩
  · fin_cases i <;> fin_cases j
    · change (1 : ℝ) * bernCoeff (X - C (3 / 4)) 0 (1 / 2) 1 0 * bernCoeff (C 1) 0 1 0 0 < 0
      rw [b0, bq]; norm_num
    · change (1 : ℝ) * bernCoeff (X - C (3 / 4)) 0 (1 / 2) 1 1 * bernCoeff (C 1) 0 1 0 0 < 0
      rw [b1, bq]; norm_num
  refine enclosure_tensor (F := fun y => y 0 - 3 / 4)
    (box := {y | y 0 ∈ Set.Icc 0 1 ∧ y 1 ∈ Set.Icc 0 1}) ![0, 1 / 2] ![1 / 2, 1]
    (fun _ => 0) (fun _ => 1) (fun k => by fin_cases k <;> norm_num) (fun _ => one_pos)
    (fun _ => {()}) (fun _ _ => 1) (fun _ _ => X - C (3 / 4)) (fun _ _ => C 1) (n := 1) (m := 0)
    (fun _ _ _ => natDegree_X_sub_C_le _) (fun _ _ _ => by simp)
    (fun k y _ _ => by simp) (fun y hy => ?_) ![3 / 4, 0] ⟨by norm_num, by norm_num⟩
    (by norm_num)
  rcases le_or_gt (y 0) (1 / 2) with h | h
  · exact mem_iUnion.2 ⟨0, ⟨⟨hy.1.1, h⟩, hy.2⟩⟩
  · exact mem_iUnion.2 ⟨1, ⟨⟨h.le, hy.1.2⟩, hy.2⟩⟩

end BAMRS
