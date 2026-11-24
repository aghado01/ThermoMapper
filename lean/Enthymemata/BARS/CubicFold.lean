import Mathlib.Algebra.QuadraticDiscriminant
import Mathlib.Analysis.Calculus.Deriv.Polynomial
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Order.Filter.Extr
import Mathlib.Tactic.ComputeDegree
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Topology.Order.LocalExtr

/-!
# The cubic normal form and the fold (S48)

Statement S48 of `issues/lean/free-knot-spline-statements-brief.md` (B5.1 to B5.3, B4.2). A cubic
span is written by its derivative, `f′(u) = A·u² + B·u + C` with `A ≠ 0`:
`f = cubicOf A B C d`, `f′ = quadOf A B C`. With `Δ = B² − 4AC` (Mathlib's `discrim`) and the
inflection `u* = −B/(2A)` (`vertex`):

* `cubicOf_normal_form`: `f(u) = f(u*) + m·(u − u*) + (A/3)·(u − u*)³` with
  `m = f′(u*) = −Δ/(4A)` (`quadOf_vertex`). This is Cardano's depressed cubic.
* `quadOf_eq_zero_iff`, `cubicOf_root_gap`: for `Δ ≥ 0` the roots of `f′` are `u* ± √Δ/(2|A|)`,
  and `f` differs between them by `Δ^{3/2}/(6A²)`; the left value is the higher exactly when
  `A > 0`.
* `quadOf_ne_zero`, `abs_quadOf_ge`, `abs_quadOf_vertex`: for `Δ < 0`, `f′` has no root and
  `|f′|` is least at `u*`, where it is `|Δ|/(4|A|)`.
* `quadOf_vertex_mul`: `f′(u*)·(A/3) = −Δ/12`. With `f‴ = 2A`, the sign of `Δ` decides the kind of
  the inflection: `steepest_of_discrim_pos` (`|f′|` has a local maximum at `u*`) and
  `flattest_of_discrim_neg` (`|f′|` has its global minimum there, a shoulder).
* `eval_eq_cubicOf`, `derivative_eval_eq_quadOf`: every polynomial of degree at most three is a
  `cubicOf` of its coefficients, so the results apply to the cubic spans of a spline.

The identity `A·f′(u) = (A·u + B/2)² − Δ/4` carries (c) and (d) without dividing by `A`.
-/

open Filter Topology

namespace BARS

/-- The cubic `d + C·u + (B/2)·u² + (A/3)·u³`, written by its derivative. -/
noncomputable def cubicOf (A B C d u : ℝ) : ℝ := d + C * u + B / 2 * u ^ 2 + A / 3 * u ^ 3

/-- The derivative `A·u² + B·u + C`. -/
def quadOf (A B C u : ℝ) : ℝ := A * u ^ 2 + B * u + C

/-- The inflection of the cubic, the vertex of its derivative. -/
noncomputable def vertex (A B : ℝ) : ℝ := -B / (2 * A)

/-- Half the distance between the two critical points. -/
noncomputable def halfGap (A B C : ℝ) : ℝ := Real.sqrt (discrim A B C) / (2 * |A|)

theorem hasDerivAt_cubicOf (A B C d u : ℝ) : HasDerivAt (cubicOf A B C d) (quadOf A B C u) u := by
  have h := ((((hasDerivAt_id' u).const_mul C).const_add d).add
    ((hasDerivAt_pow 2 u).const_mul (B / 2))).add ((hasDerivAt_pow 3 u).const_mul (A / 3))
  exact h.congr_deriv (by norm_num [quadOf]; ring)

/-- Every polynomial of degree at most three is a `cubicOf` of its coefficients. -/
theorem eval_eq_cubicOf (p : Polynomial ℝ) (hp : p.natDegree ≤ 3) (u : ℝ) :
    p.eval u = cubicOf (3 * p.coeff 3) (2 * p.coeff 2) (p.coeff 1) (p.coeff 0) u := by
  rw [p.eval_eq_sum_range' (n := 4) (by omega)]
  simp [Finset.sum_range_succ, cubicOf]

/-- And its derivative is the matching `quadOf`. -/
theorem derivative_eval_eq_quadOf (p : Polynomial ℝ) (hp : p.natDegree ≤ 3) (u : ℝ) :
    (Polynomial.derivative p).eval u = quadOf (3 * p.coeff 3) (2 * p.coeff 2) (p.coeff 1) u := by
  have hd : (Polynomial.derivative p).natDegree < 3 := by
    have := Polynomial.natDegree_derivative_le p
    omega
  rw [(Polynomial.derivative p).eval_eq_sum_range' hd]
  simp [Finset.sum_range_succ, Polynomial.coeff_derivative, quadOf]
  ring

/-- The identity behind (c) and (d): `A·f′(u) = (A·u + B/2)² − Δ/4`. -/
theorem mul_quadOf (A B C u : ℝ) :
    A * quadOf A B C u = (A * u + B / 2) ^ 2 - discrim A B C / 4 := by
  simp only [quadOf, discrim]; ring

/-- `m = f′(u*) = −Δ/(4A)`. -/
theorem quadOf_vertex {A : ℝ} (hA : A ≠ 0) (B C : ℝ) :
    quadOf A B C (vertex A B) = -discrim A B C / (4 * A) := by
  simp only [quadOf, vertex, discrim]
  field_simp
  ring

/-- **S48a.** The normal form about the inflection. -/
theorem cubicOf_normal_form {A : ℝ} (hA : A ≠ 0) (B C d u : ℝ) :
    cubicOf A B C d u = cubicOf A B C d (vertex A B) + quadOf A B C (vertex A B) * (u - vertex A B)
      + A / 3 * (u - vertex A B) ^ 3 := by
  simp only [cubicOf, quadOf, vertex]
  field_simp
  ring

/-- **S48b, the roots.** For `Δ ≥ 0` the critical points are `u* ± √Δ/(2|A|)`. -/
theorem quadOf_eq_zero_iff {A : ℝ} (hA : A ≠ 0) {B C : ℝ} (hΔ : 0 ≤ discrim A B C) (u : ℝ) :
    quadOf A B C u = 0 ↔
      u = vertex A B - halfGap A B C ∨ u = vertex A B + halfGap A B C := by
  have hs : discrim A B C = Real.sqrt (discrim A B C) * Real.sqrt (discrim A B C) :=
    (Real.mul_self_sqrt hΔ).symm
  rw [show quadOf A B C u = A * (u * u) + B * u + C by simp only [quadOf]; ring,
    quadratic_eq_zero_iff hA hs u]
  set s := Real.sqrt (discrim A B C)
  rcases lt_or_gt_of_ne hA with h | h
  · have e1 : (-B + s) / (2 * A) = vertex A B - halfGap A B C := by
      simp only [vertex, halfGap, abs_of_neg h]; field_simp; ring
    have e2 : (-B - s) / (2 * A) = vertex A B + halfGap A B C := by
      simp only [vertex, halfGap, abs_of_neg h]; field_simp; ring
    rw [e1, e2]
  · have e1 : (-B + s) / (2 * A) = vertex A B + halfGap A B C := by
      simp only [vertex, halfGap, abs_of_pos h]; field_simp; ring
    have e2 : (-B - s) / (2 * A) = vertex A B - halfGap A B C := by
      simp only [vertex, halfGap, abs_of_pos h]; field_simp; ring
    rw [e1, e2, or_comm]

/-- For `Δ > 0` the two critical points are distinct. -/
theorem halfGap_pos {A B C : ℝ} (hA : A ≠ 0) (hΔ : 0 < discrim A B C) : 0 < halfGap A B C :=
  div_pos (Real.sqrt_pos.2 hΔ) (mul_pos two_pos (abs_pos.2 hA))

/-- **S48b, the gap.** The values at the two critical points differ by `Δ·√Δ/(6A·|A|)`, left
minus right; positive when `A > 0`. -/
theorem cubicOf_root_gap {A : ℝ} (hA : A ≠ 0) {B C : ℝ} (hΔ : 0 ≤ discrim A B C) (d : ℝ) :
    cubicOf A B C d (vertex A B - halfGap A B C) - cubicOf A B C d (vertex A B + halfGap A B C) =
      discrim A B C * Real.sqrt (discrim A B C) / (6 * A * |A|) := by
  rw [cubicOf_normal_form hA B C d (vertex A B - halfGap A B C),
    cubicOf_normal_form hA B C d (vertex A B + halfGap A B C), quadOf_vertex hA]
  have hs : Real.sqrt (discrim A B C) ^ 2 = discrim A B C := Real.sq_sqrt hΔ
  have ha : |A| ^ 2 = A ^ 2 := sq_abs A
  have hA' : |A| ≠ 0 := abs_ne_zero.mpr hA
  simp only [halfGap]
  set s := Real.sqrt (discrim A B C)
  set D := discrim A B C
  field_simp
  rw [← hs]
  linear_combination (48 : ℝ) * s ^ 3 * ha

/-- The gap in absolute value, `Δ^{3/2}/(6A²)`. -/
theorem abs_cubicOf_root_gap {A : ℝ} (hA : A ≠ 0) {B C : ℝ} (hΔ : 0 ≤ discrim A B C) (d : ℝ) :
    |cubicOf A B C d (vertex A B - halfGap A B C) - cubicOf A B C d (vertex A B + halfGap A B C)| =
      discrim A B C * Real.sqrt (discrim A B C) / (6 * A ^ 2) := by
  rw [cubicOf_root_gap hA hΔ, abs_div, abs_of_nonneg (mul_nonneg hΔ (Real.sqrt_nonneg _)),
    abs_mul, abs_mul, abs_abs, abs_of_pos (by norm_num : (0 : ℝ) < 6), mul_assoc, ← sq, sq_abs]

/-- **S48c.** For `Δ < 0` the derivative has no root. -/
theorem quadOf_ne_zero {A B C : ℝ} (hΔ : discrim A B C < 0) (u : ℝ) : quadOf A B C u ≠ 0 := by
  intro h
  have := mul_quadOf A B C u
  rw [h, mul_zero] at this
  nlinarith [sq_nonneg (A * u + B / 2)]

/-- **S48c.** For `Δ < 0`, `|f′| ≥ |Δ|/(4|A|)` everywhere. -/
theorem abs_quadOf_ge {A B C : ℝ} (hA : A ≠ 0) (hΔ : discrim A B C < 0) (u : ℝ) :
    |discrim A B C| / (4 * |A|) ≤ |quadOf A B C u| := by
  have hApos : 0 < |A| := abs_pos.mpr hA
  have hprod : |A| * |quadOf A B C u| = (A * u + B / 2) ^ 2 - discrim A B C / 4 := by
    rw [← abs_mul, mul_quadOf, abs_of_nonneg (by nlinarith [sq_nonneg (A * u + B / 2)])]
  rw [div_le_iff₀ (by positivity), abs_of_neg hΔ]
  nlinarith [sq_nonneg (A * u + B / 2)]

/-- **S48c.** The least value is taken at the inflection. -/
theorem abs_quadOf_vertex {A : ℝ} (hA : A ≠ 0) (B C : ℝ) :
    |quadOf A B C (vertex A B)| = |discrim A B C| / (4 * |A|) := by
  rw [quadOf_vertex hA, abs_div, abs_neg, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 4)]

/-- **S48d.** `f′(u*)·(A/3) = −Δ/12`. -/
theorem quadOf_vertex_mul {A : ℝ} (hA : A ≠ 0) (B C : ℝ) :
    quadOf A B C (vertex A B) * (A / 3) = -discrim A B C / 12 := by
  rw [quadOf_vertex hA]
  field_simp
  ring

/-- **S48d, `Δ > 0`.** The inflection is a steepest point: `|f′|` has a local maximum there. -/
theorem steepest_of_discrim_pos {A B C : ℝ} (hA : A ≠ 0) (hΔ : 0 < discrim A B C) :
    IsLocalMax (fun u => |quadOf A B C u|) (vertex A B) := by
  have hApos : 0 < |A| := abs_pos.mpr hA
  have hv : A * vertex A B + B / 2 = 0 := by simp only [vertex]; field_simp; ring
  have hcont : Continuous fun u => (A * u + B / 2) ^ 2 := by fun_prop
  have hev : ∀ᶠ u in 𝓝 (vertex A B), (A * u + B / 2) ^ 2 < discrim A B C / 4 :=
    hcont.continuousAt.eventually_lt continuousAt_const (by rw [hv]; linarith)
  filter_upwards [hev] with u hu
  have hq : ∀ x, |A| * |quadOf A B C x| = |(A * x + B / 2) ^ 2 - discrim A B C / 4| := fun x => by
    rw [← abs_mul, mul_quadOf]
  have h1 := hq u
  have h2 := hq (vertex A B)
  rw [hv, show (0 : ℝ) ^ 2 - discrim A B C / 4 = -(discrim A B C / 4) by ring, abs_neg,
    abs_of_pos (show 0 < discrim A B C / 4 by linarith)] at h2
  rw [abs_of_nonpos (show (A * u + B / 2) ^ 2 - discrim A B C / 4 ≤ 0 by linarith)] at h1
  refine le_of_mul_le_mul_left ?_ hApos
  rw [h1, h2]
  nlinarith [sq_nonneg (A * u + B / 2)]

/-- **S48d, `Δ < 0`.** The inflection is a flattest point, a shoulder: `|f′|` has its global
minimum there. -/
theorem flattest_of_discrim_neg {A B C : ℝ} (hA : A ≠ 0) (hΔ : discrim A B C < 0) :
    IsMinOn (fun u => |quadOf A B C u|) Set.univ (vertex A B) :=
  isMinOn_univ_iff.mpr fun u => by rw [abs_quadOf_vertex hA]; exact abs_quadOf_ge hA hΔ u

/-! ### Witnesses -/

/-- `Δ > 0` with `A > 0`: `f′ = u² − 1` has `Δ = 4`, roots `±1`, and `f(−1) − f(1) = 4/3`. -/
example : (quadOf 1 0 (-1) (-1) = 0 ∧ quadOf 1 0 (-1) 1 = 0) ∧
    cubicOf 1 0 (-1) 0 (vertex 1 0 - halfGap 1 0 (-1)) -
      cubicOf 1 0 (-1) 0 (vertex 1 0 + halfGap 1 0 (-1)) = 4 / 3 := by
  have hΔ : discrim (1 : ℝ) 0 (-1) = 4 := by norm_num [discrim]
  have hs : Real.sqrt (discrim (1 : ℝ) 0 (-1)) = 2 := by
    rw [hΔ, show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  refine ⟨⟨by norm_num [quadOf], by norm_num [quadOf]⟩, ?_⟩
  rw [cubicOf_root_gap one_ne_zero (by rw [hΔ]; norm_num), hs, hΔ]
  norm_num

/-- The two critical points of `u² − 1` are distinct. -/
example : 0 < halfGap 1 0 (-1) := halfGap_pos one_ne_zero (by norm_num [discrim])

/-- `Δ > 0` with `A < 0`: `f′ = −u² + 1` is steepest at its inflection `0`. -/
example : IsLocalMax (fun u => |quadOf (-1) 0 1 u|) (vertex (-1) 0) :=
  steepest_of_discrim_pos (by norm_num) (by norm_num [discrim])

/-- `Δ < 0`: `f′ = u² + 1` has `Δ = −4`, no root, and least `|f′| = 1` at `0`. -/
example : (∀ u, quadOf 1 0 1 u ≠ 0) ∧ IsMinOn (fun u => |quadOf 1 0 1 u|) Set.univ (vertex 1 0) ∧
    |quadOf 1 0 1 (vertex 1 0)| = 1 := by
  have hΔ : discrim (1 : ℝ) 0 1 = -4 := by norm_num [discrim]
  refine ⟨quadOf_ne_zero (by rw [hΔ]; norm_num), flattest_of_discrim_neg one_ne_zero
    (by rw [hΔ]; norm_num), ?_⟩
  rw [abs_quadOf_vertex one_ne_zero, hΔ]
  norm_num

/-- The bridge on `x³ − 3x`, a polynomial of degree three. -/
example (u : ℝ) :
    (Polynomial.X ^ 3 - Polynomial.C 3 * Polynomial.X : Polynomial ℝ).eval u =
      cubicOf 3 0 (-3) 0 u := by
  rw [eval_eq_cubicOf _ (by compute_degree!)]
  simp [Polynomial.coeff_X, Polynomial.coeff_X_pow]

end BARS
