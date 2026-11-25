import Enthymemata.BAMRS.SurfaceCarrier
import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas

/-!
# Agreement of order r from smoothness (S88)

Statement S88 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`.

* `Spline.PiecewisePoly.agreeOrder_of_contDiff`: a curve of the carrier whose value is `r` times
  continuously differentiable agrees to order `r` at its breaks: the `j`-th derivative of the value
  is continuous, and on either side of a break it is the `j`-th derivative of the piece in force.
* `BAMRS.BoxSurface.agreeAxis_of_contDiff` (S88): an `r` times continuously differentiable
  `BoxSurface` satisfies `AgreeAxis i r` on every axis, through its restrictions to the axis lines.
  `agreeAxis_zero_of_continuous` is the case `r = 0`.
-/

open Set Polynomial Filter Topology

namespace Spline.PiecewisePoly

/-- The iterated derivative of a polynomial's value is the value of its iterated derivative. -/
theorem iteratedDeriv_eval (P : ℝ[X]) (j : ℕ) :
    iteratedDeriv j (fun x => P.eval x) = fun x => (derivative^[j] P).eval x := by
  induction j generalizing P with
  | zero => simp
  | succ j ih =>
    rw [iteratedDeriv_succ', show deriv (fun x => P.eval x) = fun x => (derivative P).eval x from
      funext fun x => Polynomial.deriv P, ih, Function.iterate_succ_apply]

/-- Where a function equals a polynomial on an open interval, its iterated derivatives there are
the polynomial's, and they extend to the closure when continuous. -/
theorem iteratedDeriv_eq_of_eqOn {g : ℝ → ℝ} {P : ℝ[X]} {a b : ℝ} (hab : a < b) (j : ℕ)
    (heq : EqOn g (fun x => P.eval x) (Ioo a b)) (hcont : Continuous (iteratedDeriv j g)) :
    EqOn (iteratedDeriv j g) (fun x => (derivative^[j] P).eval x) (Icc a b) := by
  have hin : EqOn (iteratedDeriv j g) (fun x => (derivative^[j] P).eval x) (Ioo a b) :=
    fun x hx => by
      rw [Filter.EventuallyEq.iteratedDeriv_eq j (f := g) (g := fun x => P.eval x)
        (eventually_of_mem (isOpen_Ioo.mem_nhds hx) heq), iteratedDeriv_eval]
  have := hin.closure hcont (derivative^[j] P).continuous
  rwa [closure_Ioo hab.ne] at this

variable (f : PiecewisePoly)

/-- **A smooth curve agrees to its order of smoothness.** If the value of a curve of the carrier is
`r` times continuously differentiable, the curve agrees to order `r` at every point. -/
theorem agreeOrder_of_contDiff {r : ℕ} (h : ContDiff ℝ r f.eval) : f.AgreeOrder r := by
  intro x b hxb hgap j hj
  have hcont : Continuous (iteratedDeriv j f.eval) :=
    h.continuous_iteratedDeriv j (by exact_mod_cast hj)
  -- the left side: the piece at `x` is in force on `[x, b)`
  have hL : EqOn f.eval (fun t => (f.piece x).eval t) (Ioo x b) := fun t ht => by
    change (f.piece t).eval t = _
    rw [f.piece_eq_of_gap hgap ht.1.le ht.2]
  -- the right side: the piece at `b` is in force on `[b, b')`
  obtain ⟨b', hbb', hgap'⟩ := f.exists_gap_right b
  have hR : EqOn f.eval (fun t => (f.piece b).eval t) (Ioo b b') := fun t ht => by
    change (f.piece t).eval t = _
    rw [f.piece_eq b t ht.1.le fun c hc => (hgap' c hc).imp id fun h => ht.2.trans_le h]
  have e1 := iteratedDeriv_eq_of_eqOn hxb j hL hcont ⟨hxb.le, le_rfl⟩
  have e2 := iteratedDeriv_eq_of_eqOn hbb' j hR hcont ⟨le_rfl, hbb'.le⟩
  exact e1.symm.trans e2

end Spline.PiecewisePoly

namespace BAMRS.BoxSurface

variable {d : ℕ} {κ : Type*} (S : BoxSurface d κ)

/-- **S88.** If a `BoxSurface`'s value is `r` times continuously differentiable, it agrees to order
`r` along every axis. -/
theorem agreeAxis_of_contDiff {r : ℕ} (h : ContDiff ℝ r S.eval) (i : Fin d) : S.AgreeAxis i r := by
  intro y x hx hgap j hj
  have hc : ContDiff ℝ r (S.restrictAxis i y).eval := by
    have : (S.restrictAxis i y).eval = fun t => S.eval (Function.update y i t) :=
      funext (S.restrictAxis_eval i y)
    rw [this]
    have hu : ContDiff ℝ r fun t : ℝ => Function.update y i t := by
      refine contDiff_pi.2 fun j => ?_
      by_cases hj : j = i
      · subst hj
        simp only [Function.update_self]
        exact contDiff_id
      · simpa [Function.update_of_ne hj] using contDiff_const
    exact h.comp hu
  have := (S.restrictAxis i y).agreeOrder_of_contDiff hc x (y i) hx hgap j hj
  change (derivative^[j] (S.axisPoly i (Function.update y i x))).eval (y i) =
    (derivative^[j] (S.axisPoly i (Function.update y i (y i)))).eval (y i) at this
  rwa [Function.update_eq_self] at this

end BAMRS.BoxSurface
