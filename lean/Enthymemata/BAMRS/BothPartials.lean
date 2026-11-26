import Enthymemata.BAMRS.EdgeStep

/-!
# Both discard tests on a surface (S94)

Statement S94 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`. An engine
discards a cell of a subdivision when either partial's Bernstein coefficients share a strict sign.

* `partial₁_eq`, `hasDerivAt_restrict₁` (S94a): the second partial across edges, the counterpart of
  `partial₀_eq` with the axes exchanged.
* `cell_test` and `test₀_of_stationary`, `test₁_of_stationary` (S94b): every closed cell that
  contains a point where the restriction along an axis is stationary passes that axis's test, not
  only one such cell.
* `both_tests_of_critical` (S94c): under agreement of order 1 along both axes, every critical point
  in the box lies in a cell, and every cell containing it passes both tests, so discarding on either
  strict sign loses no critical point.
* `tensorDraw_cubic_both` (S94d): the bicubic draw meets (c)'s hypotheses.
* `quarters_tests` (S94e): `(x − 3/4)² + (y − 1/4)²` on the four quarter cells of `[0, 1]²`, where
  the second test discards a cell the first keeps.
-/

open Set Finset Polynomial

namespace BAMRS

/-- A coefficient array shares a strict sign. -/
def StrictSign {a b : ℕ} (β : Fin a → Fin b → ℝ) : Prop :=
  (∀ i j, 0 < β i j) ∨ ∀ i j, β i j < 0

/-- **One cell's test.** If on a closed cell a function is a finite sum of products `a·P(x)·Q(y)` of
degrees at most `n` and `m`, and it vanishes at a point of the cell, the cell's Bernstein
coefficients do not share a strict sign. -/
theorem cell_test {τ : Type*} {F : (Fin 2 → ℝ) → ℝ} {c₀ d₀ c₁ d₁ : ℝ} (h₀ : c₀ < d₀)
    (h₁ : c₁ < d₁) (T : Finset τ) (a : τ → ℝ) (P Q : τ → ℝ[X]) {n m : ℕ}
    (hP : ∀ α ∈ T, (P α).natDegree ≤ n) (hQ : ∀ α ∈ T, (Q α).natDegree ≤ m)
    (hF : ∀ y : Fin 2 → ℝ, y 0 ∈ Icc c₀ d₀ → y 1 ∈ Icc c₁ d₁ →
      F y = ∑ α ∈ T, a α * (P α).eval (y 0) * (Q α).eval (y 1))
    {y : Fin 2 → ℝ} (hy0 : y 0 ∈ Icc c₀ d₀) (hy1 : y 1 ∈ Icc c₁ d₁) (hy : F y = 0) :
    ¬ StrictSign (fun (i : Fin (n + 1)) (j : Fin (m + 1)) =>
      ∑ α ∈ T, a α * bernCoeff (P α) c₀ d₀ n i * bernCoeff (Q α) c₁ d₁ m j) := by
  intro hsign
  refine no_zero_on_cell₂ h₀ h₁ n m _ (fun s t => ?_) hsign y hy0 hy1 hy
  have hs : c₀ + (d₀ - c₀) * s ∈ Icc c₀ d₀ :=
    ⟨by nlinarith [s.2.1, h₀], by nlinarith [s.2.2, h₀]⟩
  have ht : c₁ + (d₁ - c₁) * t ∈ Icc c₁ d₁ :=
    ⟨by nlinarith [t.2.1, h₁], by nlinarith [t.2.2, h₁]⟩
  rw [hF _ (by simpa using hs) (by simpa using ht)]
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one]
  exact tensor_eq_bernsteinForm₂ T a P Q hP hQ _ _ _ _ s t

namespace BoxSurface

variable {κ : Type*} (S : BoxSurface 2 κ)

theorem agreeAxis_mono {i : Fin 2} {r s : ℕ} (h : S.AgreeAxis i r) (hs : s ≤ r) :
    S.AgreeAxis i s :=
  fun y x hx hgap j hj => h y x hx hgap j (hj.trans hs)

/-! ### S94a, the second partial across edges -/

/-- The polynomial in `x₁` of the cell `cd`, at `x₀ = s`. -/
noncomputable def cellPoly₁ (cd : Finset (Fin 2 → κ) × ((Fin 2 → κ) → ℝ)) (s : ℝ) : ℝ[X] :=
  ∑ α ∈ cd.1, C (cd.2 α * (S.factor 0 (α 0)).eval s) * S.factor 1 (α 1)

theorem axisPoly_one (y : Fin 2 → ℝ) : S.axisPoly 1 y = S.cellPoly₁ (S.cell y) (y 0) := by
  unfold axisPoly cellPoly₁
  refine Finset.sum_congr rfl fun α _ => ?_
  rw [show (univ.erase (1 : Fin 2)) = {0} by decide, Finset.prod_singleton]

theorem axisPoly_zero_eval (y : Fin 2 → ℝ) (s : ℝ) :
    (S.axisPoly 0 y).eval s = (S.cellPoly₁ (S.cell y) s).eval (y 1) := by
  unfold axisPoly cellPoly₁
  rw [eval_finsetSum, eval_finsetSum]
  refine Finset.sum_congr rfl fun α _ => ?_
  rw [show (univ.erase (0 : Fin 2)) = {1} by decide, Finset.prod_singleton]
  simp only [eval_mul, eval_C]
  ring

theorem eval_derivative_cellPoly₁ (cd : Finset (Fin 2 → κ) × ((Fin 2 → κ) → ℝ)) (s t : ℝ) :
    (derivative (S.cellPoly₁ cd s)).eval t = ∑ α ∈ cd.1, cd.2 α *
      (S.factor 0 (α 0)).eval s * (derivative (S.factor 1 (α 1))).eval t := by
  unfold cellPoly₁
  rw [derivative_sum, eval_finsetSum]
  refine Finset.sum_congr rfl fun α _ => ?_
  rw [derivative_C_mul, eval_mul, eval_C]

/-- **The right edge.** If the surface is continuous along axis 0, then at a point `y` of the right
edge `x₀ = d₀` of a closed cell whose half-open part lies in the cell at `z`, the cell in force at
`y` and the cell at `z` have one polynomial in `x₁` at `x₀ = d₀`. -/
theorem cellPoly₁_right (h0 : S.AgreeAxis 0 0) {c₀ d₀ c₁ d₁ : ℝ} (hc₀ : c₀ < d₀)
    (z : Fin 2 → ℝ)
    (hcell : ∀ w : Fin 2 → ℝ, w 0 ∈ Ico c₀ d₀ → w 1 ∈ Ico c₁ d₁ → S.cell w = S.cell z)
    (y : Fin 2 → ℝ) (hy1 : y 1 ∈ Ico c₁ d₁) (hy0 : y 0 = d₀) :
    S.cellPoly₁ (S.cell y) d₀ = S.cellPoly₁ (S.cell z) d₀ := by
  obtain ⟨x₀, hx₀, hgap₀⟩ := exists_gap_below (S.breaks 0) hc₀
  obtain ⟨e, hye, hed, hgap₁⟩ := exists_gap_above (S.breaks 1) hy1.2
  refine eq_of_infinite_eval_eq _ _ ((Set.Ico_infinite hye).mono fun t ht => ?_)
  have hw : S.cell (Function.update y 1 t) = S.cell y := by
    refine S.cell_eq _ _ fun i c hc => ?_
    fin_cases i
    · simp only [Fin.zero_eta, Fin.isValue, ne_eq, zero_ne_one, not_false_eq_true,
        Function.update_of_ne]
    · simp only [Fin.mk_one, Fin.isValue, Function.update_self]
      constructor
      · intro h; exact h.trans ht.1
      · intro h
        rcases hgap₁ c hc with h' | h'
        · exact h'
        · exact absurd (h'.trans h) (not_le.2 ht.2)
  have hu0 : (Function.update y 1 t) 0 = d₀ := by
    rw [Function.update_of_ne (by decide)]; exact hy0
  have := h0 (Function.update y 1 t) x₀ (by rw [hu0]; exact hx₀.2)
    (fun c hc => by rw [hu0]; exact hgap₀ c hc) 0 le_rfl
  simp only [Function.iterate_zero, id] at this
  rw [axisPoly_zero_eval, axisPoly_zero_eval, hw, hu0, hcell _ (by
      rw [Function.update_self]; exact hx₀) (by
      rw [Function.update_of_ne (by decide), Function.update_self]
      exact ⟨hy1.1.trans ht.1, ht.2.trans_le hed⟩)] at this
  simp only [Function.update_of_ne (show (1 : Fin 2) ≠ 0 by decide), Function.update_self]
    at this
  exact this.symm

/-- **S94a.** Under agreement of order 1 along axis 1 and continuity along axis 0, at every point of
a closed cell whose half-open part lies in the cell at `z`, the second partial of the cell in force
is that of the cell at `z`. -/
theorem partial₁_eq (h1 : S.AgreeAxis 1 1) (h0 : S.AgreeAxis 0 0) {c₀ d₀ c₁ d₁ : ℝ}
    (hc₀ : c₀ < d₀) (hc₁ : c₁ < d₁) (z : Fin 2 → ℝ)
    (hcell : ∀ w : Fin 2 → ℝ, w 0 ∈ Ico c₀ d₀ → w 1 ∈ Ico c₁ d₁ → S.cell w = S.cell z)
    (y : Fin 2 → ℝ) (hy0 : y 0 ∈ Icc c₀ d₀) (hy1 : y 1 ∈ Icc c₁ d₁) :
    (derivative (S.axisPoly 1 y)).eval (y 1) = ∑ α ∈ (S.cell z).1, (S.cell z).2 α *
      (S.factor 0 (α 0)).eval (y 0) * (derivative (S.factor 1 (α 1))).eval (y 1) := by
  rw [← S.eval_derivative_cellPoly₁]
  have key : ∀ w : Fin 2 → ℝ, w 1 ∈ Ico c₁ d₁ → w 0 ∈ Icc c₀ d₀ →
      S.cellPoly₁ (S.cell w) (w 0) = S.cellPoly₁ (S.cell z) (w 0) := by
    intro w hw1 hw0
    rcases hw0.2.lt_or_eq with h | h
    · rw [hcell w ⟨hw0.1, h⟩ hw1]
    · rw [h]
      exact S.cellPoly₁_right h0 hc₀ z hcell w hw1 h
  rcases hy1.2.lt_or_eq with hlt | heq
  · rw [S.axisPoly_one, key y ⟨hy1.1, hlt⟩ hy0]
  · obtain ⟨x, hx, hgap⟩ := exists_gap_below (S.breaks 1) hc₁
    have := h1 y x (by rw [heq]; exact hx.2) (fun c hc => by rw [heq]; exact hgap c hc) 1 le_rfl
    simp only [Function.iterate_one] at this
    have hu0 : (Function.update y 1 x) 0 = y 0 := Function.update_of_ne (by decide) _ _
    have hu1 : (Function.update y 1 x) 1 ∈ Ico c₁ d₁ := by rw [Function.update_self]; exact hx
    rw [← this, S.axisPoly_one, key (Function.update y 1 x) hu1 (by rw [hu0]; exact hy0), hu0]

/-- The second partial, read from the cell in force, is the derivative of the restriction along
axis 1, under agreement of order 1 along that axis. -/
theorem hasDerivAt_restrict₁ (h1 : S.AgreeAxis 1 1) (y : Fin 2 → ℝ) :
    HasDerivAt (fun t => S.eval (Function.update y 1 t))
      ((derivative (S.axisPoly 1 y)).eval (y 1)) (y 1) := by
  have h := (S.restrictAxis 1 y).hasDerivAt_eval (S.restrictAxis_agreeOrder h1 y) (y 1)
  rw [show (fun t => S.eval (Function.update y 1 t)) = (S.restrictAxis 1 y).eval from
    funext fun t => (S.restrictAxis_eval 1 y t).symm]
  convert h using 1
  change _ = (derivative (S.axisPoly 1 (Function.update y 1 (y 1)))).eval (y 1)
  rw [Function.update_eq_self]

/-! ### S94b, the test at every cell -/

/-- The first partial's Bernstein coefficients of the cell at `z` on `[c₀, d₀] × [c₁, d₁]`. -/
noncomputable def coeff₀ (z : Fin 2 → ℝ) (c₀ d₀ c₁ d₁ : ℝ) (n m : ℕ) (i : Fin (n + 1))
    (j : Fin (m + 1)) : ℝ :=
  ∑ α ∈ (S.cell z).1, (S.cell z).2 α * bernCoeff (derivative (S.factor 0 (α 0))) c₀ d₀ n i *
    bernCoeff (S.factor 1 (α 1)) c₁ d₁ m j

/-- The second partial's Bernstein coefficients of the cell at `z` on `[c₀, d₀] × [c₁, d₁]`. -/
noncomputable def coeff₁ (z : Fin 2 → ℝ) (c₀ d₀ c₁ d₁ : ℝ) (n m : ℕ) (i : Fin (n + 1))
    (j : Fin (m + 1)) : ℝ :=
  ∑ α ∈ (S.cell z).1, (S.cell z).2 α * bernCoeff (S.factor 0 (α 0)) c₀ d₀ n i *
    bernCoeff (derivative (S.factor 1 (α 1))) c₁ d₁ m j

/-- **S94b, the first test.** If the terms in force have degree at most `n + 1` in `x₀` and `m` in
`x₁`, every closed cell whose half-open part lies in the cell at `z` and that contains a point where
the restriction along axis 0 is stationary passes the first test. -/
theorem test₀_of_stationary (h0 : S.AgreeAxis 0 1) (h1 : S.AgreeAxis 1 0) {n m : ℕ}
    (hdeg₀ : ∀ x : Fin 2 → ℝ, ∀ α ∈ (S.cell x).1, (S.factor 0 (α 0)).natDegree ≤ n + 1)
    (hdeg₁ : ∀ x : Fin 2 → ℝ, ∀ α ∈ (S.cell x).1, (S.factor 1 (α 1)).natDegree ≤ m)
    {c₀ d₀ c₁ d₁ : ℝ} (hc₀ : c₀ < d₀) (hc₁ : c₁ < d₁) (z : Fin 2 → ℝ)
    (hcell : ∀ w : Fin 2 → ℝ, w 0 ∈ Ico c₀ d₀ → w 1 ∈ Ico c₁ d₁ → S.cell w = S.cell z)
    {y : Fin 2 → ℝ} (hy0 : y 0 ∈ Icc c₀ d₀) (hy1 : y 1 ∈ Icc c₁ d₁)
    (hstat : HasDerivAt (fun t => S.eval (Function.update y 0 t)) 0 (y 0)) :
    ¬ StrictSign (S.coeff₀ z c₀ d₀ c₁ d₁ n m) :=
  cell_test (F := fun w => (derivative (S.axisPoly 0 w)).eval (w 0)) hc₀ hc₁ (S.cell z).1
    (S.cell z).2 (fun α => derivative (S.factor 0 (α 0))) (fun α => S.factor 1 (α 1))
    (fun α hα => (natDegree_derivative_le _).trans (by have := hdeg₀ z α hα; omega))
    (fun α hα => hdeg₁ z α hα) (fun w hw0 hw1 => S.partial₀_eq h0 h1 hc₀ hc₁ z hcell w hw0 hw1)
    hy0 hy1 (hstat.unique (S.hasDerivAt_restrict₀ h0 y)).symm

/-- **S94b, the second test.** If the terms in force have degree at most `n` in `x₀` and `m + 1` in
`x₁`, every closed cell whose half-open part lies in the cell at `z` and that contains a point where
the restriction along axis 1 is stationary passes the second test. -/
theorem test₁_of_stationary (h1 : S.AgreeAxis 1 1) (h0 : S.AgreeAxis 0 0) {n m : ℕ}
    (hdeg₀ : ∀ x : Fin 2 → ℝ, ∀ α ∈ (S.cell x).1, (S.factor 0 (α 0)).natDegree ≤ n)
    (hdeg₁ : ∀ x : Fin 2 → ℝ, ∀ α ∈ (S.cell x).1, (S.factor 1 (α 1)).natDegree ≤ m + 1)
    {c₀ d₀ c₁ d₁ : ℝ} (hc₀ : c₀ < d₀) (hc₁ : c₁ < d₁) (z : Fin 2 → ℝ)
    (hcell : ∀ w : Fin 2 → ℝ, w 0 ∈ Ico c₀ d₀ → w 1 ∈ Ico c₁ d₁ → S.cell w = S.cell z)
    {y : Fin 2 → ℝ} (hy0 : y 0 ∈ Icc c₀ d₀) (hy1 : y 1 ∈ Icc c₁ d₁)
    (hstat : HasDerivAt (fun t => S.eval (Function.update y 1 t)) 0 (y 1)) :
    ¬ StrictSign (S.coeff₁ z c₀ d₀ c₁ d₁ n m) :=
  cell_test (F := fun w => (derivative (S.axisPoly 1 w)).eval (w 1)) hc₀ hc₁ (S.cell z).1
    (S.cell z).2 (fun α => S.factor 0 (α 0)) (fun α => derivative (S.factor 1 (α 1)))
    (fun α hα => hdeg₀ z α hα)
    (fun α hα => (natDegree_derivative_le _).trans (by have := hdeg₁ z α hα; omega))
    (fun w hw0 hw1 => S.partial₁_eq h1 h0 hc₀ hc₁ z hcell w hw0 hw1)
    hy0 hy1 (hstat.unique (S.hasDerivAt_restrict₁ h1 y)).symm

/-! ### S94c, both tests at a critical point -/

/-- A critical point is stationary along each axis. -/
theorem hasDerivAt_update_of_critical {y : Fin 2 → ℝ}
    (hcrit : HasFDerivAt S.eval (0 : (Fin 2 → ℝ) →L[ℝ] ℝ) y) (i : Fin 2) :
    HasDerivAt (fun t => S.eval (Function.update y i t)) 0 (y i) := by
  have hc : HasFDerivAt S.eval (0 : (Fin 2 → ℝ) →L[ℝ] ℝ) (Function.update y i (y i)) := by
    rwa [Function.update_eq_self]
  have := hc.comp_hasDerivAt (y i) (hasDerivAt_update y i (y i))
  simpa [Function.comp_def] using this

/-- **S94c.** Under agreement of order 1 along both axes, with the terms in force of degree at most
`n + 1` in `x₀` and `m + 1` in `x₁`, on a subdivision covering the box whose half-open cells each
lie in one cell of the surface: every critical point in the box lies in a cell, and every cell that
contains it passes both tests. Discarding a cell on either strict sign loses no critical point. -/
theorem both_tests_of_critical (h0 : S.AgreeAxis 0 1) (h1 : S.AgreeAxis 1 1) {n m : ℕ}
    (hdeg₀ : ∀ x : Fin 2 → ℝ, ∀ α ∈ (S.cell x).1, (S.factor 0 (α 0)).natDegree ≤ n + 1)
    (hdeg₁ : ∀ x : Fin 2 → ℝ, ∀ α ∈ (S.cell x).1, (S.factor 1 (α 1)).natDegree ≤ m + 1)
    {ι : Type*} {box : Set (Fin 2 → ℝ)} (z : ι → Fin 2 → ℝ) (c₀ d₀ c₁ d₁ : ι → ℝ)
    (h₀ : ∀ k, c₀ k < d₀ k) (h₁ : ∀ k, c₁ k < d₁ k)
    (hcell : ∀ k, ∀ w : Fin 2 → ℝ, w 0 ∈ Ico (c₀ k) (d₀ k) → w 1 ∈ Ico (c₁ k) (d₁ k) →
      S.cell w = S.cell (z k))
    (hcover : box ⊆ ⋃ k, {y | y 0 ∈ Icc (c₀ k) (d₀ k) ∧ y 1 ∈ Icc (c₁ k) (d₁ k)}) :
    ∀ y ∈ box, HasFDerivAt S.eval (0 : (Fin 2 → ℝ) →L[ℝ] ℝ) y →
      (∃ k, y 0 ∈ Icc (c₀ k) (d₀ k) ∧ y 1 ∈ Icc (c₁ k) (d₁ k)) ∧
      ∀ k, y 0 ∈ Icc (c₀ k) (d₀ k) → y 1 ∈ Icc (c₁ k) (d₁ k) →
        ¬ StrictSign (S.coeff₀ (z k) (c₀ k) (d₀ k) (c₁ k) (d₁ k) n (m + 1)) ∧
        ¬ StrictSign (S.coeff₁ (z k) (c₀ k) (d₀ k) (c₁ k) (d₁ k) (n + 1) m) := by
  intro y hy hcrit
  refine ⟨mem_iUnion.1 (hcover hy), fun k hy0 hy1 => ⟨?_, ?_⟩⟩
  · exact S.test₀_of_stationary h0 (S.agreeAxis_mono h1 (Nat.zero_le 1)) hdeg₀ hdeg₁ (h₀ k)
      (h₁ k) (z k) (hcell k) hy0 hy1 (S.hasDerivAt_update_of_critical hcrit 0)
  · exact S.test₁_of_stationary h1 (S.agreeAxis_mono h0 (Nat.zero_le 1)) hdeg₀ hdeg₁ (h₀ k)
      (h₁ k) (z k) (hcell k) hy0 hy1 (S.hasDerivAt_update_of_critical hcrit 1)

end BoxSurface

/-! ### S94d, the bicubic draw -/

/-- **S94d.** The bicubic draw over the clamped cubic basis with the interior knot `½` on each axis
meets the hypotheses of `both_tests_of_critical` with `n = m = 2`: agreement of order 1 along both
axes, and its terms of degree at most 3 on each axis. -/
theorem tensorDraw_cubic_both (β : Fin 5 → Fin 5 → ℝ) :
    let S := tensorDraw (fun i : Fin 5 => Spline.clampedCurve Spline.cubicKnots 4 5 i)
      (fun i : Fin 5 => Spline.clampedCurve Spline.cubicKnots 4 5 i) 3 3 β
    S.AgreeAxis 0 1 ∧ S.AgreeAxis 1 1 ∧
      (∀ x : Fin 2 → ℝ, ∀ α ∈ (S.cell x).1, (S.factor 0 (α 0)).natDegree ≤ 2 + 1) ∧
      ∀ x : Fin 2 → ℝ, ∀ α ∈ (S.cell x).1, (S.factor 1 (α 1)).natDegree ≤ 2 + 1 := by
  intro S
  have hdeg : ∀ (i : Fin 2) (x : Fin 2 → ℝ), ∀ α ∈ (S.cell x).1,
      (S.factor i (α i)).natDegree ≤ 2 + 1 := fun i x α hα => by
    obtain ⟨⟨a, b⟩, hab, rfl⟩ := Finset.mem_image.1 hα
    simp only [Finset.mem_product, Finset.mem_range] at hab
    fin_cases i <;>
      simp only [S, tensorDraw, monomial₂, natDegree_X_pow, Matrix.cons_val_zero,
        Matrix.cons_val_one, Fin.zero_eta, Fin.mk_one, Fin.isValue] <;> omega
  exact ⟨(S.agreeAxis_mono (tensorDraw_cubic_agreeAxis β 0) (by norm_num)),
    (S.agreeAxis_mono (tensorDraw_cubic_agreeAxis β 1) (by norm_num)), hdeg 0, hdeg 1⟩

/-! ### S94e, a witness where the second test does the work -/

theorem bernCoeff_X_sub_C (c d r : ℝ) :
    bernCoeff (X - C r) c d 1 0 = c - r ∧ bernCoeff (X - C r) c d 1 1 = d - r := by
  constructor <;> simp [bernCoeff, Finset.sum_range_succ, coeff_X, coeff_C]

theorem bernCoeff_one (c d : ℝ) : bernCoeff 1 c d 0 0 = 1 := by
  simp [bernCoeff]

/-- The lower and upper ends of the halves of `[0, 1]`. -/
noncomputable def halfLo : Fin 2 → ℝ := ![0, 1 / 2]
noncomputable def halfHi : Fin 2 → ℝ := ![1 / 2, 1]

/-- The first partial of `(x − 3/4)² + (y − 1/4)²`, `2(x − 3/4)`, read through `bernCoeff` on the
quarter cell `k`. -/
noncomputable def quarterCoeff₀ (k : Fin 2 × Fin 2) (i : Fin 2) (j : Fin 1) : ℝ :=
  2 * bernCoeff (X - C (3 / 4)) (halfLo k.1) (halfHi k.1) 1 i *
    bernCoeff (C 1) (halfLo k.2) (halfHi k.2) 0 j

/-- The second partial, `2(y − 1/4)`, read through `bernCoeff` on the quarter cell `k`. -/
noncomputable def quarterCoeff₁ (k : Fin 2 × Fin 2) (i : Fin 1) (j : Fin 2) : ℝ :=
  2 * bernCoeff (C 1) (halfLo k.1) (halfHi k.1) 0 i *
    bernCoeff (X - C (1 / 4)) (halfLo k.2) (halfHi k.2) 1 j

/-- **S94e.** For `(x − 3/4)² + (y − 1/4)²` on the four quarter cells of `[0, 1]²`, the first test
keeps exactly the right cells and the second exactly the bottom cells, so `[½, 1] × [½, 1]` is kept
by the first and discarded by the second; the one cell left, `[½, 1] × [0, ½]`, holds the critical
point `(3/4, 1/4)`, where both partials vanish. -/
theorem quarters_tests :
    (∀ k, ¬ StrictSign (quarterCoeff₀ k) ↔ k.1 = 1) ∧
      (∀ k, ¬ StrictSign (quarterCoeff₁ k) ↔ k.2 = 0) ∧
      (∀ k, (¬ StrictSign (quarterCoeff₀ k) ∧ ¬ StrictSign (quarterCoeff₁ k)) ↔ k = (1, 0)) ∧
      (3 / 4 : ℝ) ∈ Icc (halfLo 1) (halfHi 1) ∧ (1 / 4 : ℝ) ∈ Icc (halfLo 0) (halfHi 0) ∧
      2 * ((3 / 4 : ℝ) - 3 / 4) = 0 ∧ 2 * ((1 / 4 : ℝ) - 1 / 4) = 0 := by
  have h0 : ∀ k : Fin 2 × Fin 2, ¬ StrictSign (quarterCoeff₀ k) ↔ k.1 = 1 := by
    intro k
    obtain ⟨a, b⟩ := k
    fin_cases a <;> fin_cases b <;>
      simp [StrictSign, quarterCoeff₀, halfLo, halfHi, bernCoeff_X_sub_C, bernCoeff_one,
        Fin.forall_fin_two] <;> norm_num
  have h1 : ∀ k : Fin 2 × Fin 2, ¬ StrictSign (quarterCoeff₁ k) ↔ k.2 = 0 := by
    intro k
    obtain ⟨a, b⟩ := k
    fin_cases a <;> fin_cases b <;>
      simp [StrictSign, quarterCoeff₁, halfLo, halfHi, bernCoeff_X_sub_C, bernCoeff_one,
        Fin.forall_fin_two] <;> norm_num
  refine ⟨h0, h1, fun k => ?_, ?_, ?_, by ring, by ring⟩
  · rw [h0, h1]
    obtain ⟨a, b⟩ := k
    simp [Prod.ext_iff]
  · simp [halfLo, halfHi]; norm_num
  · simp [halfLo, halfHi]; norm_num

end BAMRS
