import Enthymemata.BAMRS.TensorBand
import Enthymemata.BAMRS.SurfaceCarrier
import Enthymemata.Spline.BSplineSmooth

/-!
# A tensor draw is a surface of the carrier (S86b)

Statement S86b of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`: the
surface `Σ βⱼₗ Bⱼ(x) Cₗ(y)` over two families of curves of the carrier is a `BoxSurface` on their
two break sets over the monomial factors (`tensorDraw`, `tensorDraw_eval`), continuous when the
members' curves are (`continuous_tensorDraw`), so S55, S58 and `AgreeAxis` apply to a BAMRS draw
(`tensorDraw_agreeAxis_zero`). `tensorDraw_cubic` is the instance at the clamped cubic basis with
one interior knot on each axis, whose members are continuous by S85e's first rung.
-/

open Set Finset Polynomial

namespace BAMRS

/-- On one side of every break, a curve keeps its piece. -/
theorem piece_eq_of_same_side (f : Spline.PiecewisePoly) {y z : ℝ}
    (h : ∀ b ∈ f.breaks, b ≤ y ↔ b ≤ z) : f.piece z = f.piece y := by
  rcases le_total y z with hyz | hzy
  · exact f.piece_eq y z hyz fun b hb => by
      by_cases hby : b ≤ y
      · exact Or.inl hby
      · exact Or.inr (lt_of_not_ge fun hbz => hby ((h b hb).2 hbz))
  · exact (f.piece_eq z y hzy fun b hb => by
      by_cases hbz : b ≤ z
      · exact Or.inl hbz
      · exact Or.inr (lt_of_not_ge fun hby => hbz ((h b hb).1 hby))).symm

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

/-- The monomials `X^k`, the factors of every axis. -/
noncomputable def monomial₂ : Fin 2 → ℕ → ℝ[X] := fun _ k => X ^ k

/-- The exponent pairs up to `(p, q)`, as maps on the two axes. -/
noncomputable def exponents (p q : ℕ) : Finset (Fin 2 → ℕ) :=
  (range (p + 1) ×ˢ range (q + 1)).image fun ab => ![ab.1, ab.2]

theorem exponents_injective :
    Function.Injective fun ab : ℕ × ℕ => (![ab.1, ab.2] : Fin 2 → ℕ) := by
  intro a b h
  have h0 := congrFun h 0
  have h1 := congrFun h 1
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one] at h0 h1
  exact Prod.ext h0 h1

/-- **S86b, the tensor draw** over curves `c` on the first axis, of degree at most `p`, and `e` on
the second, of degree at most `q`: on each cell the monomial expansion of `Σ βⱼₗ Pⱼ(x) Qₗ(y)`, with
`Pⱼ`, `Qₗ` the pieces in force. -/
noncomputable def tensorDraw (c : ι → Spline.PiecewisePoly) (e : κ → Spline.PiecewisePoly)
    (p q : ℕ) (β : ι → κ → ℝ) : BoxSurface 2 ℕ where
  breaks := ![univ.biUnion fun j => (c j).breaks, univ.biUnion fun l => (e l).breaks]
  factor := monomial₂
  cell z := (exponents p q, fun α => ∑ j, ∑ l, β j l * ((c j).piece (z 0)).coeff (α 0) *
    ((e l).piece (z 1)).coeff (α 1))
  cell_eq y z h := by
    have h0 : ∀ j, (c j).piece (z 0) = (c j).piece (y 0) := fun j =>
      piece_eq_of_same_side _ fun b hb => h 0 b (mem_biUnion.2 ⟨j, mem_univ _, hb⟩)
    have h1 : ∀ l, (e l).piece (z 1) = (e l).piece (y 1) := fun l =>
      piece_eq_of_same_side _ fun b hb => h 1 b (mem_biUnion.2 ⟨l, mem_univ _, hb⟩)
    simp only [h0, h1]

/-- **S86b.** The tensor draw is `Σ βⱼₗ cⱼ(x) eₗ(y)`. -/
theorem tensorDraw_eval {c : ι → Spline.PiecewisePoly} {e : κ → Spline.PiecewisePoly} {p q : ℕ}
    (hc : ∀ j, (c j).DegreeLE p) (he : ∀ l, (e l).DegreeLE q) (β : ι → κ → ℝ)
    (z : Fin 2 → ℝ) :
    (tensorDraw c e p q β).eval z = ∑ j, ∑ l, β j l * (c j).eval (z 0) * (e l).eval (z 1) := by
  have hprod : ∀ j l, (c j).eval (z 0) * (e l).eval (z 1) = ∑ α ∈ exponents p q,
      ((c j).piece (z 0)).coeff (α 0) * ((e l).piece (z 1)).coeff (α 1) *
        ∏ i, (monomial₂ i (α i)).eval (z i) := by
    intro j l
    simp only [exponents]
    rw [sum_image exponents_injective.injOn, sum_product]
    simp only [Fin.prod_univ_two, monomial₂, Matrix.cons_val_zero, Matrix.cons_val_one, eval_pow,
      eval_X, Spline.PiecewisePoly.eval]
    rw [eval_eq_sum_range' (n := p + 1) (by have := hc j (z 0); omega) (z 0),
      eval_eq_sum_range' (n := q + 1) (by have := he l (z 1); omega) (z 1), Finset.sum_mul]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun b _ => ?_
    ring
  simp only [BoxSurface.eval, tensorDraw, cellExpansion]
  symm
  calc ∑ j, ∑ l, β j l * (c j).eval (z 0) * (e l).eval (z 1)
      = ∑ j, ∑ l, ∑ α ∈ exponents p q, β j l * (((c j).piece (z 0)).coeff (α 0) *
          ((e l).piece (z 1)).coeff (α 1) * ∏ i, (monomial₂ i (α i)).eval (z i)) :=
        Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun l _ => by
          rw [mul_assoc, hprod, Finset.mul_sum]
    _ = ∑ j, ∑ α ∈ exponents p q, ∑ l, β j l * (((c j).piece (z 0)).coeff (α 0) *
          ((e l).piece (z 1)).coeff (α 1) * ∏ i, (monomial₂ i (α i)).eval (z i)) :=
        Finset.sum_congr rfl fun j _ => Finset.sum_comm
    _ = ∑ α ∈ exponents p q, ∑ j, ∑ l, β j l * (((c j).piece (z 0)).coeff (α 0) *
          ((e l).piece (z 1)).coeff (α 1) * ∏ i, (monomial₂ i (α i)).eval (z i)) :=
        Finset.sum_comm
    _ = _ := Finset.sum_congr rfl fun α _ => by
        rw [Finset.sum_mul]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [Finset.sum_mul]
        exact Finset.sum_congr rfl fun l _ => by ring

/-- **S86b, continuity.** With continuous members, the tensor draw is continuous. -/
theorem continuous_tensorDraw {c : ι → Spline.PiecewisePoly} {e : κ → Spline.PiecewisePoly}
    {p q : ℕ} (hc : ∀ j, (c j).DegreeLE p) (he : ∀ l, (e l).DegreeLE q)
    (hc0 : ∀ j, (c j).AgreeOrder 0) (he0 : ∀ l, (e l).AgreeOrder 0) (β : ι → κ → ℝ) :
    Continuous (tensorDraw c e p q β).eval := by
  have : (tensorDraw c e p q β).eval =
      fun z => ∑ j, ∑ l, β j l * (c j).eval (z 0) * (e l).eval (z 1) :=
    funext (tensorDraw_eval hc he β)
  rw [this]
  refine continuous_finsetSum _ fun j _ => continuous_finsetSum _ fun l _ => ?_
  exact (continuous_const.mul (((c j).continuous_eval (hc0 j)).comp (continuous_apply 0))).mul
    (((e l).continuous_eval (he0 l)).comp (continuous_apply 1))

/-- **S86b, `AgreeAxis`.** A continuous tensor draw agrees to order 0 along both axes, so S55's
and S58's restrictions apply to it as curves. -/
theorem tensorDraw_agreeAxis_zero {c : ι → Spline.PiecewisePoly} {e : κ → Spline.PiecewisePoly}
    {p q : ℕ} (hc : ∀ j, (c j).DegreeLE p) (he : ∀ l, (e l).DegreeLE q)
    (hc0 : ∀ j, (c j).AgreeOrder 0) (he0 : ∀ l, (e l).AgreeOrder 0) (β : ι → κ → ℝ)
    (i : Fin 2) : (tensorDraw c e p q β).AgreeAxis i 0 :=
  BoxSurface.agreeAxis_zero_of_continuous _ (continuous_tensorDraw hc he hc0 he0 β) i

/-! ### Witness -/

/-- The line `x` as a curve of the carrier with no breaks. -/
noncomputable def lineCurve : Spline.PiecewisePoly := ⟨∅, fun _ => X, fun _ _ _ _ => rfl⟩

/-- **S86b's witness:** `x·y`, the tensor draw of one line on each axis with coefficient one, is
`x·y` and agrees to order 0 along both axes. -/
theorem tensorDraw_line (z : Fin 2 → ℝ) (i : Fin 2) :
    (tensorDraw (fun _ : Fin 1 => lineCurve) (fun _ : Fin 1 => lineCurve) 1 1 fun _ _ => 1).eval z =
        z 0 * z 1 ∧
      (tensorDraw (fun _ : Fin 1 => lineCurve) (fun _ : Fin 1 => lineCurve) 1 1
        fun _ _ => 1).AgreeAxis i 0 := by
  have hd : ∀ _ : Fin 1, lineCurve.DegreeLE 1 := fun _ _ => natDegree_X_le
  have ha : ∀ _ : Fin 1, lineCurve.AgreeOrder 0 := fun _ _ _ _ _ _ _ => rfl
  refine ⟨?_, tensorDraw_agreeAxis_zero hd hd ha ha _ i⟩
  rw [tensorDraw_eval hd hd]
  simp [lineCurve, Spline.PiecewisePoly.eval]

/-- **S86b at the clamped cubic basis.** The bicubic tensor draw over the clamped cubic basis with
the interior knot `½` on each axis is continuous for every coefficient array, and agrees to order 0
along both axes. -/
theorem tensorDraw_cubic (β : Fin 5 → Fin 5 → ℝ) :
    Continuous (tensorDraw (fun i : Fin 5 => Spline.clampedCurve Spline.cubicKnots 4 5 i)
        (fun i : Fin 5 => Spline.clampedCurve Spline.cubicKnots 4 5 i) 3 3 β).eval ∧
      ∀ i, (tensorDraw (fun i : Fin 5 => Spline.clampedCurve Spline.cubicKnots 4 5 i)
        (fun i : Fin 5 => Spline.clampedCurve Spline.cubicKnots 4 5 i) 3 3 β).AgreeAxis i 0 := by
  have hd : ∀ i : Fin 5, (Spline.clampedCurve Spline.cubicKnots 4 5 i).DegreeLE 3 := fun i =>
    (Spline.clampedCurve_spec Spline.clampedKnots_cubicKnots i).2.1
  have ha : ∀ i : Fin 5, (Spline.clampedCurve Spline.cubicKnots 4 5 i).AgreeOrder 0 := fun i =>
    Spline.clampedCurve_agreeOrder_zero Spline.clampedKnots_cubicKnots (fun j h1 h2 => by omega) i
  exact ⟨continuous_tensorDraw hd hd ha ha β, tensorDraw_agreeAxis_zero hd hd ha ha β⟩

end BAMRS
