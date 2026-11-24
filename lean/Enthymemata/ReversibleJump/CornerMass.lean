import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.MeasureTheory.Integral.Pi
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

/-!
# The corner mass (S65)

Statement S65 of `issues/lean/free-knot-spline-statements-brief.md`, the divisor in item 2 of the
BAMRS brief. A clamped boundary B-spline of degree `p` equals `(1 − x/h)ᵖ` on its first interval,
of width `h`: Schumaker, *Spline Functions: Basic Theory*, Theorem 4.13, (4.19), for an `m`-fold
end knot (`m = p + 1`; his `Qᵢᵐ` normalized to `Nᵢᵐ`). That identity belongs to the B-spline
bridge and is not stated here. Its integral there is `h/(p + 1)`, which is his Theorem 4.23,
(4.40), `∫ Nᵢᵐ = (y_{i+m} − yᵢ)/m`, at the corner. Over a product of axes the corner column's
integral is `Πₐ hₐ/(pₐ + 1)`. The mass of every column, not only the corner's, is (4.40) itself
and is owed to the bridge.

* `integral_corner`: `∫₀ʰ (1 − x/h)ᵖ dx = h/(p + 1)` for `h > 0`.
* `integral_corner_prod`: over `Πₐ (0, hₐ]`, `∫ Πₐ (1 − xₐ/hₐ)^{pₐ} = Πₐ hₐ/(pₐ + 1)`.
* `prod_corner_const`: with one degree on `d` axes the divisor is `(p + 1)^d`: 16 for a bicubic,
  64 for cubics at `d = 3`, 8 for degree 1 at `d = 3`.
-/

open MeasureTheory Set Finset

namespace ReversibleJump

/-- **S65a.** `∫₀ʰ (1 − x/h)ᵖ dx = h/(p + 1)` for `h > 0`. -/
theorem integral_corner {h : ℝ} (hh : 0 < h) (p : ℕ) :
    ∫ x in (0 : ℝ)..h, (1 - x / h) ^ p = h / (p + 1) := by
  have hfun : (fun x : ℝ => (1 - x / h) ^ p) = fun x => (h⁻¹) ^ p * (h - x) ^ p := by
    funext x
    rw [← mul_pow]
    congr 1
    field_simp
  rw [hfun, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_comp_sub_left (fun x => x ^ p) h, sub_self, sub_zero, integral_pow,
    zero_pow (Nat.succ_ne_zero p), sub_zero, inv_pow, pow_succ]
  field_simp

/-- **S65b.** The corner column's integral over a product of axes. -/
theorem integral_corner_prod {ι : Type*} [Fintype ι] (h : ι → ℝ) (hh : ∀ a, 0 < h a)
    (p : ι → ℕ) :
    ∫ x, ∏ a, (1 - x a / h a) ^ p a ∂(Measure.pi fun a => volume.restrict (Ioc 0 (h a))) =
      ∏ a, h a / (p a + 1) := by
  rw [integral_fintype_prod_eq_prod (f := fun a t => (1 - t / h a) ^ p a)]
  refine prod_congr rfl fun a _ => ?_
  rw [← intervalIntegral.integral_of_le (hh a).le]
  exact integral_corner (hh a) (p a)

/-- **S65c.** With one degree `p` on `d` axes the divisor is `(p + 1)^d`. -/
theorem prod_corner_const (d p : ℕ) (h : Fin d → ℝ) :
    ∏ a, h a / (p + 1) = (∏ a, h a) / ((p : ℝ) + 1) ^ d := by
  rw [prod_div_distrib, prod_const, card_univ, Fintype.card_fin]

/-! ### Witnesses -/

/-- The linear corner, `∫₀² (1 − x/2) dx = 1`. -/
example : ∫ x in (0 : ℝ)..2, (1 - x / 2) ^ 1 = 1 := by
  rw [integral_corner two_pos]; norm_num

/-- The bicubic corner on the square of side `1/2`: `(1/2)·(1/2)/16`. -/
example : ∫ x, ∏ a : Fin 2, (1 - x a / (1 / 2)) ^ 3
    ∂(Measure.pi fun _ => volume.restrict (Ioc (0 : ℝ) (1 / 2))) = 1 / 64 := by
  rw [integral_corner_prod (fun _ => 1 / 2) (fun _ => by norm_num) (fun _ => 3)]
  norm_num [Fin.prod_univ_two]

/-- The three divisors the BAMRS brief quotes. -/
example : ((3 : ℕ) + 1 : ℝ) ^ 2 = 16 ∧ ((3 : ℕ) + 1 : ℝ) ^ 3 = 64 ∧ ((1 : ℕ) + 1 : ℝ) ^ 3 = 8 := by
  norm_num

/-- The BAMRS brief's admission arithmetic, as quoted: at `m = 500`, first knots at `0.1` on both
axes give mass `0.3125`, and `0.2` by `0.4` give `2.5`; at `m = 1000`, `d = 3`, intervals of `0.3`
give `0.421875`. -/
example : (500 : ℝ) * (0.1 * 0.1) / 16 = 0.3125 ∧ (500 : ℝ) * (0.2 * 0.4) / 16 = 2.5 ∧
    (1000 : ℝ) * (0.3 * 0.3 * 0.3) / 64 = 0.421875 := by
  norm_num

end ReversibleJump
