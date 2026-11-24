import Enthymemata.BARS
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Order.Interval.Set.OrdConnected

/-!
# Reading the derivative (S49)

Statement S49 of `issues/lean/free-knot-spline-statements-brief.md` (D4).

* `monotoneOn_iff_derivative_nonneg`: for a polynomial and `a < b`, `f` is nondecreasing on
  `[a, b]` exactly when `f′ ≥ 0` there. The converse is added in posing: the share of draws that
  pass the sign test is the posterior probability of monotonicity only if the test is exact.
  `antitoneOn_iff_derivative_nonpos` is the dual.
* `strictMonoOn_or_strictAntiOn_of_no_critical`: no interior critical point gives strict
  monotonicity; `cube_witness`: `(T − ½)³` is strictly increasing on `[0, 1]` with a stationary
  point inside, so the condition is sufficient and not necessary.
* `no_band_on_derivative`: a band on `f` gives no band on `f′`. For every `ε > 0` and every `M`,
  `ε·sin(Mx/ε)` stays within `ε` of zero and has slope `M` at `0`; `sin(nx)/n` is the brief's
  instance.
-/

open Set Filter Topology

namespace BARS

/-- **S49a.** A polynomial is nondecreasing on `[a, b]`, `a < b`, exactly when its derivative is
nonnegative there. -/
theorem monotoneOn_iff_derivative_nonneg (p : Polynomial ℝ) {a b : ℝ} (hab : a < b) :
    MonotoneOn (fun x => p.eval x) (Icc a b) ↔
      ∀ x ∈ Icc a b, 0 ≤ (Polynomial.derivative p).eval x := by
  constructor
  · intro hmono x hx
    by_contra hneg
    push Not at hneg
    have hev : ∀ᶠ y in 𝓝 x, (Polynomial.derivative p).eval y < 0 :=
      (Polynomial.derivative p).continuous.continuousAt.eventually_lt continuousAt_const hneg
    obtain ⟨δ, hδ, hball⟩ := Metric.eventually_nhds_iff.1 hev
    set c := max a (x - δ / 2) with hc_def
    set d := min b (x + δ / 2) with hd_def
    have hc1 : a ≤ c := le_max_left _ _
    have hc2 : x - δ / 2 ≤ c := le_max_right _ _
    have hd1 : d ≤ b := min_le_left _ _
    have hd2 : d ≤ x + δ / 2 := min_le_right _ _
    have hcd : c < d :=
      max_lt (lt_min hab (by linarith [hx.1])) (lt_min (by linarith [hx.2]) (by linarith))
    have hanti : StrictAntiOn (fun y => p.eval y) (Icc c d) :=
      strictAntiOn_of_derivative_neg p fun y hy => hball (by
        rw [Real.dist_eq, abs_lt]
        constructor <;> linarith [hy.1, hy.2])
    have hcab : c ∈ Icc a b := ⟨hc1, hcd.le.trans hd1⟩
    have hdab : d ∈ Icc a b := ⟨hc1.trans hcd.le, hd1⟩
    have h1 := hmono hcab hdab hcd.le
    have h2 := hanti ⟨le_refl c, hcd.le⟩ ⟨hcd.le, le_refl d⟩ hcd
    simp only at h1 h2
    linarith
  · intro h
    exact monotoneOn_of_deriv_nonneg (convex_Icc a b) p.continuousOn
      p.differentiable.differentiableOn fun x hx => by
        rw [interior_Icc] at hx
        simpa [Polynomial.deriv] using h x (Ioo_subset_Icc_self hx)

/-- **S49a**, the dual: nonincreasing exactly when the derivative is nonpositive. -/
theorem antitoneOn_iff_derivative_nonpos (p : Polynomial ℝ) {a b : ℝ} (hab : a < b) :
    AntitoneOn (fun x => p.eval x) (Icc a b) ↔
      ∀ x ∈ Icc a b, (Polynomial.derivative p).eval x ≤ 0 := by
  have h := monotoneOn_iff_derivative_nonneg (-p) hab
  simp only [Polynomial.eval_neg, Polynomial.derivative_neg, neg_nonneg] at h
  rw [← h]
  constructor
  · intro ha x hx y hy hxy
    exact neg_le_neg (ha hx hy hxy)
  · intro hm x hx y hy hxy
    exact neg_le_neg_iff.1 (hm hx hy hxy)

/-- **S49b.** No critical point inside `[a, b]` makes a polynomial strictly monotone on it: the
derivative keeps one sign by the intermediate value theorem. -/
theorem strictMonoOn_or_strictAntiOn_of_no_critical (p : Polynomial ℝ) {a b : ℝ}
    (h : ∀ x ∈ Ioo a b, (Polynomial.derivative p).eval x ≠ 0) :
    StrictMonoOn (fun x => p.eval x) (Icc a b) ∨ StrictAntiOn (fun x => p.eval x) (Icc a b) := by
  set q := Polynomial.derivative p
  by_cases hpos : ∃ x ∈ Ioo a b, 0 < q.eval x
  · obtain ⟨x, hx, hqx⟩ := hpos
    left
    refine strictMonoOn_of_derivative_pos p fun y hy => ?_
    by_contra hle
    push Not at hle
    have hneg : q.eval y < 0 := lt_of_le_of_ne hle (h y hy)
    have hsub : uIcc x y ⊆ Ioo a b := ordConnected_Ioo.uIcc_subset hx hy
    obtain ⟨z, hz, hqz⟩ := intermediate_value_uIcc (q.continuous.continuousOn)
      (Set.mem_uIcc.2 (Or.inr ⟨hneg.le, hqx.le⟩) : (0 : ℝ) ∈ uIcc (q.eval x) (q.eval y))
    exact h z (hsub hz) hqz
  · right
    push Not at hpos
    exact strictAntiOn_of_derivative_neg p fun y hy => lt_of_le_of_ne (hpos y hy) (h y hy)

/-- **S49b.** `(T − ½)³` is strictly increasing on `[0, 1]`, and its derivative vanishes at `½`,
inside the span. So the condition of `strictMonoOn_or_strictAntiOn_of_no_critical` is not
necessary. -/
theorem cube_witness :
    StrictMonoOn (fun x => ((Polynomial.X - Polynomial.C (1 / 2 : ℝ)) ^ 3).eval x) (Icc 0 1) ∧
      (Polynomial.derivative ((Polynomial.X - Polynomial.C (1 / 2 : ℝ)) ^ 3)).eval (1 / 2) = 0 ∧
      (1 / 2 : ℝ) ∈ Ioo 0 1 := by
  refine ⟨fun x _ y _ hxy => ?_, by simp [Polynomial.derivative_pow], by norm_num⟩
  simp only [Polynomial.eval_pow, Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C]
  exact Odd.strictMono_pow (by decide) (by linarith)

/-- **S49c.** A band on `f` gives no band on `f′`: for every `ε > 0` and every slope `M`, some
smooth curve stays within `ε` of zero and has slope `M` at `0`. -/
theorem no_band_on_derivative {ε : ℝ} (hε : 0 < ε) (M : ℝ) :
    ∃ g : ℝ → ℝ, (∀ x, |g x| ≤ ε) ∧ HasDerivAt g M 0 := by
  refine ⟨fun x => ε * Real.sin (M / ε * x), fun x => ?_, ?_⟩
  · rw [abs_mul, abs_of_pos hε]
    exact mul_le_of_le_one_right hε.le (Real.abs_sin_le_one _)
  · have h := ((Real.hasDerivAt_sin (M / ε * 0)).comp (0 : ℝ)
      ((hasDerivAt_id (0 : ℝ)).const_mul (M / ε))).const_mul ε
    refine h.congr_deriv ?_
    simp only [mul_zero, Real.cos_zero, one_mul, mul_one]
    field_simp

/-! ### Witnesses -/

/-- S49a on `x³ + x`, whose derivative `3x² + 1` is positive. -/
example : MonotoneOn (fun x => (Polynomial.X ^ 3 + Polynomial.X : Polynomial ℝ).eval x)
    (Icc (-1) 1) :=
  (monotoneOn_iff_derivative_nonneg _ (by norm_num)).2 fun x _ => by
    have h : (Polynomial.derivative (Polynomial.X ^ 3 + Polynomial.X : Polynomial ℝ)).eval x =
        3 * x ^ 2 + 1 := by
      simp only [Polynomial.derivative_add, Polynomial.derivative_X_pow, Polynomial.derivative_X,
        Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow,
        Polynomial.eval_X, Polynomial.eval_one]
      norm_num
    rw [h]
    positivity

/-- S49a's dual on `−x`. -/
example : AntitoneOn (fun x => (-Polynomial.X : Polynomial ℝ).eval x) (Icc 0 1) :=
  (antitoneOn_iff_derivative_nonpos _ (by norm_num)).2 fun x _ => by simp

/-- S49b's sufficient condition on `x²` over `[1, 2]`. -/
example : StrictMonoOn (fun x => (Polynomial.X ^ 2 : Polynomial ℝ).eval x) (Icc 1 2) ∨
    StrictAntiOn (fun x => (Polynomial.X ^ 2 : Polynomial ℝ).eval x) (Icc 1 2) :=
  strictMonoOn_or_strictAntiOn_of_no_critical _ fun x hx => by
    simp
    linarith [hx.1]

/-- The brief's instance: `sin(nx)/n` lies within `1/n` of zero and has slope `1` at `0`. -/
example (n : ℕ) (hn : 0 < n) :
    (∀ x, |Real.sin (n * x) / n| ≤ 1 / n) ∧ HasDerivAt (fun x => Real.sin (n * x) / n) 1 0 := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  refine ⟨fun x => ?_, ?_⟩
  · rw [abs_div, abs_of_pos hn']
    exact div_le_div_of_nonneg_right (Real.abs_sin_le_one _) hn'.le
  · have h := ((Real.hasDerivAt_sin ((n : ℝ) * 0)).comp (0 : ℝ)
      ((hasDerivAt_id (0 : ℝ)).const_mul (n : ℝ))).div_const (n : ℝ)
    refine h.congr_deriv ?_
    simp only [mul_zero, Real.cos_zero, one_mul, mul_one]
    field_simp

end BARS
