import Enthymemata.BARS
import Enthymemata.Spline.Enumeration
import Mathlib.Analysis.Calculus.DerivativeTest
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# Features on the carrier (S54, first part)

Statement S54 of `issues/lean/free-knot-spline-statements-brief.md` (B2.5, B2.6, B4.1, B7.2,
B7.3, B8). B4.3, B4.4 with A7, B7.1, and S46's witnesses on the carrier (S54e) are in
`Enthymemata/Spline/FeatureCounts.lean`.

* `dropLevel_mem_Ioo`, `crossing_right`, `crossing_left` (B2.5): with `ℓ = h − ρ(h − c)`,
  `0 < ρ < 1` and `c < h` given as numbers, `c < ℓ < h`; and a candidate at or below `ℓ` next to
  one above it, with no candidate between, brackets exactly one crossing, on a monotone stretch.
* `above_of_candidates_above` (B2.6): if no candidate of a stretch between two candidates is at or
  below `ℓ`, the curve stays above `ℓ` there; on a flank that runs to the window's end the span is
  clipped and no crossing exists.
* `localMax_of_secondDeriv_neg`, `steepest_of_inflection`, `flattest_of_inflection`,
  `steepest_of_inflection_carrier` (B4.1): at an inflection inside a span, `|f′|` has a local
  maximum when `f′·f‴ < 0` (a steepest point) and a local minimum when `f′·f‴ > 0` (a shoulder).
* `integral_sq_linear`, `integral_abs_linear_same_sign`, `integral_abs_linear_opp_sign` (B7.2,
  B7.3): on a cubic span of width `h`, `f″` is linear with end values `a`, `b`, and
  `∫(f″)² = h(a² + ab + b²)/3`; `∫|f″| = h(|a| + |b|)/2` when they share a sign and
  `h(a² + b²)/(2(|a| + |b|))` otherwise.
* `isLocalMax_affine_iff`, `hasDerivAt_affine`, `kind_affine` (B8): under
  `g(x) = A·f((x − x₀)/s) + B` with `A, s > 0`, local maxima correspond, slopes scale by `A/s`,
  and the sign of `f′·f‴` (the inflection's kind) is kept.
* S54e, S46's witnesses as curves of the carrier, is in `FeatureCounts.lean`.
-/

open Set Filter Topology Polynomial

namespace Spline

namespace PiecewisePoly

variable (f : PiecewisePoly)

/-! ### S54a: B2.5 and B2.6 -/

/-- **B2.5.** The drop level lies strictly between the col and the peak. -/
theorem dropLevel_mem_Ioo {h c ρ : ℝ} (hch : c < h) (hρ0 : 0 < ρ) (hρ1 : ρ < 1) :
    c < h - ρ * (h - c) ∧ h - ρ * (h - c) < h := by
  constructor <;> nlinarith

/-- **B2.5, right flank.** A candidate above `ℓ` followed by one at or below it, with none
between, form a strictly falling bracket with exactly one crossing. -/
theorem crossing_right (h0 : f.AgreeOrder 0) {lo hi y z ℓ : ℝ} (hyz : y < z) (hy : lo ≤ y)
    (hz : z ≤ hi) (hgap : ∀ x ∈ Ioo y z, x ∉ f.candidates lo hi) (hyℓ : ℓ < f.eval y)
    (hzℓ : f.eval z ≤ ℓ) :
    StrictAntiOn f.eval (Icc y z) ∧ ∃! x, x ∈ Icc y z ∧ f.eval x = ℓ := by
  have hanti : StrictAntiOn f.eval (Icc y z) :=
    (f.strictMonoOn_or_strictAntiOn_between h0 hyz hy hz hgap).resolve_left fun hm => by
      have := hm ⟨le_rfl, hyz.le⟩ ⟨hyz.le, le_rfl⟩ hyz
      linarith
  exact ⟨hanti, BARS.unique_crossing_in_antitone_bracket f.eval y z ℓ hyz.le
    (f.continuous_eval h0).continuousOn hanti hyℓ.le hzℓ⟩

/-- **B2.5, left flank.** -/
theorem crossing_left (h0 : f.AgreeOrder 0) {lo hi y z ℓ : ℝ} (hyz : y < z) (hy : lo ≤ y)
    (hz : z ≤ hi) (hgap : ∀ x ∈ Ioo y z, x ∉ f.candidates lo hi) (hyℓ : f.eval y ≤ ℓ)
    (hzℓ : ℓ < f.eval z) :
    StrictMonoOn f.eval (Icc y z) ∧ ∃! x, x ∈ Icc y z ∧ f.eval x = ℓ := by
  have hmono : StrictMonoOn f.eval (Icc y z) :=
    (f.strictMonoOn_or_strictAntiOn_between h0 hyz hy hz hgap).resolve_right fun ha => by
      have := ha ⟨le_rfl, hyz.le⟩ ⟨hyz.le, le_rfl⟩ hyz
      linarith
  exact ⟨hmono, BARS.unique_crossing_in_monotone_bracket f.eval y z ℓ hyz.le
    (f.continuous_eval h0).continuousOn hmono hyℓ hzℓ.le⟩

/-- **B2.6.** Between two candidates `u ≤ v` of the window, if every candidate is above `ℓ` then
so is the curve; with `v` the window's end this is a clipped flank, with no crossing. -/
theorem above_of_candidates_above (h0 : f.AgreeOrder 0) {lo hi u v ℓ : ℝ}
    (hflat : ∀ x ∈ Ioo lo hi, derivative (f.piece x) ≠ 0) (hu : u ∈ f.candidates lo hi)
    (hv : v ∈ f.candidates lo hi) (hlo : lo ≤ u) (hhi : v ≤ hi)
    (hall : ∀ c ∈ f.candidates lo hi, u ≤ c → c ≤ v → ℓ < f.eval c) :
    ∀ x ∈ Icc u v, ℓ < f.eval x := by
  intro x hx
  have hfin := f.candidates_finite hflat
  obtain ⟨a, ⟨haC, hua, hax⟩, hamax⟩ := Set.exists_max_image
    {c | c ∈ f.candidates lo hi ∧ u ≤ c ∧ c ≤ x} id (hfin.subset fun c hc => hc.1)
    ⟨u, hu, le_rfl, hx.1⟩
  obtain ⟨b, ⟨hbC, hxb, hbv⟩, hbmin⟩ := Set.exists_min_image
    {c | c ∈ f.candidates lo hi ∧ x ≤ c ∧ c ≤ v} id (hfin.subset fun c hc => hc.1)
    ⟨v, hv, hx.2, le_rfl⟩
  rcases eq_or_lt_of_le hax with hax' | hax'
  · rw [← hax']; exact hall a haC hua (hax.trans hx.2)
  rcases eq_or_lt_of_le hxb with hxb' | hxb'
  · rw [hxb']; exact hall b hbC (hx.1.trans hxb) hbv
  have hgap : ∀ y ∈ Ioo a b, y ∉ f.candidates lo hi := fun y hy hyC => by
    rcases le_total y x with hyx | hxy
    · have := hamax y ⟨hyC, hua.trans hy.1.le, hyx⟩; simp only [id] at this; linarith [hy.1]
    · have := hbmin y ⟨hyC, hxy, hy.2.le.trans hbv⟩; simp only [id] at this; linarith [hy.2]
  have hfa := hall a haC hua (hax.trans hx.2)
  have hfb := hall b hbC (hx.1.trans hxb) hbv
  rcases f.strictMonoOn_or_strictAntiOn_between h0 (hax'.trans hxb') (hlo.trans hua)
    (hbv.trans hhi) hgap with h | h
  · have := h ⟨le_rfl, (hax'.trans hxb').le⟩ ⟨hax'.le, hxb'.le⟩ hax'; linarith
  · have := h ⟨hax'.le, hxb'.le⟩ ⟨(hax'.trans hxb').le, le_rfl⟩ hxb'; linarith

/-! ### S54b: B4.1 -/

/-- The second-derivative test for a polynomial. -/
theorem localMax_of_secondDeriv_neg (R : ℝ[X]) {x : ℝ} (h1 : (derivative R).eval x = 0)
    (h2 : (derivative^[2] R).eval x < 0) : IsLocalMax (fun y => R.eval y) x := by
  have hev : ∀ᶠ y in 𝓝 x, (derivative^[2] R).eval y < 0 :=
    (derivative^[2] R).continuous.continuousAt.eventually_lt continuousAt_const h2
  obtain ⟨δ, hδ, hball⟩ := Metric.eventually_nhds_iff.1 hev
  have hanti : StrictAntiOn (fun y => (derivative R).eval y) (Icc (x - δ / 2) (x + δ / 2)) :=
    BARS.strictAntiOn_of_derivative_neg (derivative R) fun y hy => by
      have := hball (y := y) (by rw [Real.dist_eq, abs_lt]; constructor <;> linarith [hy.1, hy.2])
      simpa [Function.iterate_succ_apply] using this
  refine isLocalMax_of_deriv_Ioo (a := x - δ / 2) (c := x + δ / 2) (by linarith) (by linarith)
    R.continuous.continuousAt R.differentiable.differentiableOn R.differentiable.differentiableOn
    (fun y hy => ?_) (fun y hy => ?_)
  · rw [Polynomial.deriv, ← h1]
    exact (hanti ⟨hy.1.le, by linarith [hy.2]⟩ ⟨by linarith, by linarith⟩ hy.2).le
  · rw [Polynomial.deriv, ← h1]
    exact (hanti ⟨by linarith, by linarith⟩ ⟨by linarith [hy.1], hy.2.le⟩ hy.1).le

/-- The second-derivative test for a polynomial, minima. -/
theorem localMin_of_secondDeriv_pos (R : ℝ[X]) {x : ℝ} (h1 : (derivative R).eval x = 0)
    (h2 : 0 < (derivative^[2] R).eval x) : IsLocalMin (fun y => R.eval y) x := by
  have hmax := localMax_of_secondDeriv_neg (-R) (x := x) (by simp [h1]) (by
    simp only [Function.iterate_succ_apply, Function.iterate_zero, id, derivative_neg,
      eval_neg] at h2 ⊢
    linarith)
  filter_upwards [hmax] with y hy
  simp only [eval_neg, neg_le_neg_iff] at hy
  exact hy

/-- **B4.1, steepest.** At an inflection of a span with `f′·f‴ < 0`, `|f′|` has a local
maximum. -/
theorem steepest_of_inflection (P : ℝ[X]) {x : ℝ} (h2 : (derivative^[2] P).eval x = 0)
    (h13 : (derivative P).eval x * (derivative^[3] P).eval x < 0) :
    IsLocalMax (fun y => |(derivative P).eval y|) x := by
  have hd1 : (derivative (derivative P)).eval x = 0 := by
    simpa [Function.iterate_succ_apply] using h2
  rcases lt_or_gt_of_ne (show (derivative P).eval x ≠ 0 from fun h => by
    rw [h, zero_mul] at h13; exact lt_irrefl _ h13) with hneg | hpos
  · -- `f′ < 0`, `f‴ > 0`: `f′` has a local minimum, and `|f′| = −f′` nearby.
    have h3 : 0 < (derivative^[2] (derivative P)).eval x := by
      have : 0 < (derivative^[3] P).eval x := by nlinarith
      simpa [Function.iterate_succ_apply] using this
    have hmin := localMin_of_secondDeriv_pos (derivative P) hd1 h3
    have hev : ∀ᶠ y in 𝓝 x, (derivative P).eval y < 0 :=
      (derivative P).continuous.continuousAt.eventually_lt continuousAt_const hneg
    filter_upwards [hmin, hev] with y hy hy'
    rw [abs_of_neg hy', abs_of_neg hneg]
    linarith
  · have h3 : (derivative^[2] (derivative P)).eval x < 0 := by
      have : (derivative^[3] P).eval x < 0 := by nlinarith
      simpa [Function.iterate_succ_apply] using this
    have hmax := localMax_of_secondDeriv_neg (derivative P) hd1 h3
    have hev : ∀ᶠ y in 𝓝 x, 0 < (derivative P).eval y :=
      continuousAt_const.eventually_lt (derivative P).continuous.continuousAt hpos
    filter_upwards [hmax, hev] with y hy hy'
    rw [abs_of_pos hy', abs_of_pos hpos]
    exact hy

/-- **B4.1, flattest.** With `f′·f‴ > 0`, `|f′|` has a local minimum: a shoulder. -/
theorem flattest_of_inflection (P : ℝ[X]) {x : ℝ} (h2 : (derivative^[2] P).eval x = 0)
    (h13 : 0 < (derivative P).eval x * (derivative^[3] P).eval x) :
    IsLocalMin (fun y => |(derivative P).eval y|) x := by
  have hd1 : (derivative (derivative P)).eval x = 0 := by
    simpa [Function.iterate_succ_apply] using h2
  rcases lt_or_gt_of_ne (show (derivative P).eval x ≠ 0 from fun h => by
    rw [h, zero_mul] at h13; exact lt_irrefl _ h13) with hneg | hpos
  · have h3 : (derivative^[2] (derivative P)).eval x < 0 := by
      have : (derivative^[3] P).eval x < 0 := by nlinarith
      simpa [Function.iterate_succ_apply] using this
    have hmax := localMax_of_secondDeriv_neg (derivative P) hd1 h3
    have hev : ∀ᶠ y in 𝓝 x, (derivative P).eval y < 0 :=
      (derivative P).continuous.continuousAt.eventually_lt continuousAt_const hneg
    filter_upwards [hmax, hev] with y hy hy'
    rw [abs_of_neg hy', abs_of_neg hneg]
    linarith
  · have h3 : 0 < (derivative^[2] (derivative P)).eval x := by
      have : 0 < (derivative^[3] P).eval x := by nlinarith
      simpa [Function.iterate_succ_apply] using this
    have hmin := localMin_of_secondDeriv_pos (derivative P) hd1 h3
    have hev : ∀ᶠ y in 𝓝 x, 0 < (derivative P).eval y :=
      continuousAt_const.eventually_lt (derivative P).continuous.continuousAt hpos
    filter_upwards [hmin, hev] with y hy hy'
    rw [abs_of_pos hy', abs_of_pos hpos]
    exact hy

/-- **B4.1** on the carrier, at an inflection inside a span. -/
theorem steepest_of_inflection_carrier {x : ℝ} (hx : x ∉ f.breaks)
    (h2 : (derivative^[2] (f.piece x)).eval x = 0)
    (h13 : (derivative (f.piece x)).eval x * (derivative^[3] (f.piece x)).eval x < 0) :
    IsLocalMax (fun y => |f.derivCurve.eval y|) x := by
  refine (steepest_of_inflection (f.piece x) h2 h13).congr ?_
  filter_upwards [f.derivCurve.eval_eventuallyEq_of_notMem hx] with y hy
  rw [hy]; rfl

/-! ### S54c: B7.2 and B7.3 -/

/-- **B7.2.** On a span of width `h` where `f″` is linear with end values `a` and `b`,
`∫(f″)² = h(a² + ab + b²)/3`. -/
theorem integral_sq_linear {a b h : ℝ} (hh : 0 < h) :
    ∫ t in (0 : ℝ)..h, (a + (b - a) / h * t) ^ 2 = h * (a ^ 2 + a * b + b ^ 2) / 3 := by
  set k := (b - a) / h
  have hG : ∀ t ∈ uIcc (0 : ℝ) h, HasDerivAt
      (fun t => a ^ 2 * t + a * k * (t * t) + k ^ 2 / 3 * (t * t * t)) ((a + k * t) ^ 2) t := by
    intro t _
    have h1 := (hasDerivAt_id' t).const_mul (a ^ 2)
    have h2 := ((hasDerivAt_id' t).mul (hasDerivAt_id' t)).const_mul (a * k)
    have h3 := (((hasDerivAt_id' t).mul (hasDerivAt_id' t)).mul (hasDerivAt_id' t)).const_mul
      (k ^ 2 / 3)
    exact ((h1.add h2).add h3).congr_deriv (by simp only [Pi.mul_apply]; ring)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hG
    ((by fun_prop : Continuous fun t => (a + k * t) ^ 2).intervalIntegrable 0 h)]
  simp only [k]
  field_simp
  ring

/-- The integral of a linear function. -/
theorem integral_linear {a k u v : ℝ} :
    ∫ t in u..v, (a + k * t) = a * (v - u) + k * (v ^ 2 - u ^ 2) / 2 := by
  have hG : ∀ t ∈ uIcc u v, HasDerivAt (fun t => a * t + k / 2 * (t * t)) (a + k * t) t := by
    intro t _
    have h1 := (hasDerivAt_id' t).const_mul a
    have h2 := ((hasDerivAt_id' t).mul (hasDerivAt_id' t)).const_mul (k / 2)
    exact (h1.add h2).congr_deriv (by ring)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hG
    ((by fun_prop : Continuous fun t => a + k * t).intervalIntegrable u v)]
  ring

/-- On `[0, h]`, `a + ((b − a)/h)·t` is a convex combination of `a` and `b`. -/
theorem linear_eq_comb {a b h t : ℝ} (hh : 0 < h) :
    a + (b - a) / h * t = ((h - t) * a + t * b) / h := by
  field_simp; ring

/-- **B7.3**, both end values nonnegative. -/
theorem integral_abs_linear_nonneg {a b h : ℝ} (hh : 0 < h) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    ∫ t in (0 : ℝ)..h, |a + (b - a) / h * t| = h * (a + b) / 2 := by
  rw [intervalIntegral.integral_congr (g := fun t => a + (b - a) / h * t) fun t ht => by
    rw [uIcc_of_le hh.le] at ht
    refine abs_of_nonneg ?_
    rw [linear_eq_comb hh]
    exact div_nonneg (by nlinarith [ht.1, ht.2]) hh.le, integral_linear]
  field_simp; ring

/-- **B7.3**, both end values nonpositive. -/
theorem integral_abs_linear_nonpos {a b h : ℝ} (hh : 0 < h) (ha : a ≤ 0) (hb : b ≤ 0) :
    ∫ t in (0 : ℝ)..h, |a + (b - a) / h * t| = h * (-a + -b) / 2 := by
  have := integral_abs_linear_nonneg (a := -a) (b := -b) hh (by linarith) (by linarith)
  rw [← this]
  refine intervalIntegral.integral_congr fun t _ => ?_
  rw [← abs_neg]; congr 1; ring

/-- **B7.3**, end values of one sign: `∫|f″| = h(|a| + |b|)/2`. -/
theorem integral_abs_linear_same_sign {a b h : ℝ} (hh : 0 < h) (hab : 0 ≤ a * b) :
    ∫ t in (0 : ℝ)..h, |a + (b - a) / h * t| = h * (|a| + |b|) / 2 := by
  rcases le_total 0 a with ha | ha <;> rcases le_total 0 b with hb | hb
  · rw [integral_abs_linear_nonneg hh ha hb, abs_of_nonneg ha, abs_of_nonneg hb]
  · rcases mul_eq_zero.1 (le_antisymm (mul_nonpos_of_nonneg_of_nonpos ha hb) hab) with h0 | h0
    · subst h0
      rw [integral_abs_linear_nonpos hh le_rfl hb, abs_zero, abs_of_nonpos hb]; ring
    · subst h0
      rw [integral_abs_linear_nonneg hh ha le_rfl, abs_zero, abs_of_nonneg ha]
  · rcases mul_eq_zero.1 (le_antisymm (mul_nonpos_of_nonpos_of_nonneg ha hb) hab) with h0 | h0
    · subst h0
      rw [integral_abs_linear_nonneg hh le_rfl hb, abs_zero, abs_of_nonneg hb]
    · subst h0
      rw [integral_abs_linear_nonpos hh ha le_rfl, abs_zero, abs_of_nonpos ha]; ring
  · rw [integral_abs_linear_nonpos hh ha hb, abs_of_nonpos ha, abs_of_nonpos hb]

/-- **B7.3**, `a > 0 > b`: the integrand vanishes at `t₀ = ha/(a − b)`. -/
theorem integral_abs_linear_pos_neg {a b h : ℝ} (hh : 0 < h) (ha : 0 < a) (hb : b < 0) :
    ∫ t in (0 : ℝ)..h, |a + (b - a) / h * t| = h * (a ^ 2 + b ^ 2) / (2 * (a - b)) := by
  have hab : 0 < a - b := by linarith
  set k := (b - a) / h with hk
  set t₀ := h * a / (a - b) with ht₀
  have hk0 : k < 0 := div_neg_of_neg_of_pos (by linarith) hh
  have hfact : ∀ t, a + k * t = k * (t - t₀) := fun t => by
    simp only [hk, ht₀]; field_simp; ring
  have ht₀0 : 0 < t₀ := div_pos (mul_pos hh ha) hab
  have ht₀h : t₀ < h := by
    rw [ht₀, div_lt_iff₀ hab]; nlinarith
  have hint : Continuous fun t => |a + k * t| := by fun_prop
  have hposI : ∀ t ∈ uIcc 0 t₀, |a + k * t| = a + k * t := fun t ht => by
    rw [uIcc_of_le ht₀0.le] at ht
    refine abs_of_nonneg ?_
    rw [hfact]
    exact mul_nonneg_of_nonpos_of_nonpos hk0.le (by linarith [ht.2])
  have hnegI : ∀ t ∈ uIcc t₀ h, |a + k * t| = -(a + k * t) := fun t ht => by
    rw [uIcc_of_le ht₀h.le] at ht
    refine abs_of_nonpos ?_
    rw [hfact]
    exact mul_nonpos_of_nonpos_of_nonneg hk0.le (by linarith [ht.1])
  rw [← intervalIntegral.integral_add_adjacent_intervals (b := t₀)
    (hint.intervalIntegrable _ _) (hint.intervalIntegrable _ _),
    intervalIntegral.integral_congr hposI, intervalIntegral.integral_congr hnegI,
    intervalIntegral.integral_neg, integral_linear, integral_linear]
  simp only [hk, ht₀]
  field_simp
  ring

/-- **B7.3**, end values of opposite signs: `∫|f″| = h(a² + b²)/(2(|a| + |b|))`. -/
theorem integral_abs_linear_opp_sign {a b h : ℝ} (hh : 0 < h) (hab : a * b < 0) :
    ∫ t in (0 : ℝ)..h, |a + (b - a) / h * t| = h * (a ^ 2 + b ^ 2) / (2 * (|a| + |b|)) := by
  rcases lt_or_gt_of_ne (show a ≠ 0 by rintro rfl; simp at hab) with ha | ha
  · have hb : 0 < b := pos_of_mul_neg_right hab ha.le
    have := integral_abs_linear_pos_neg (a := -a) (b := -b) hh (by linarith) (by linarith)
    rw [abs_of_neg ha, abs_of_pos hb]
    rw [show h * (a ^ 2 + b ^ 2) / (2 * (-a + b)) =
      h * ((-a) ^ 2 + (-b) ^ 2) / (2 * (-a - -b)) by ring_nf, ← this]
    refine intervalIntegral.integral_congr fun t _ => ?_
    rw [← abs_neg]; congr 1; ring
  · have hb : b < 0 := neg_of_mul_neg_right hab ha.le
    rw [integral_abs_linear_pos_neg hh ha hb, abs_of_pos ha, abs_of_neg hb]
    ring_nf

/-! ### S54d: B8 -/

/-- **B8.** Under `g(x) = A·f((x − x₀)/s) + B` with `A, s > 0`, local maxima correspond. -/
theorem isLocalMax_affine_iff {F : ℝ → ℝ} {A B x₀ s u : ℝ} (hA : 0 < A) (hs : 0 < s) :
    IsLocalMax (fun x => A * F ((x - x₀) / s) + B) (x₀ + s * u) ↔ IsLocalMax F u := by
  have hφ : Continuous fun x : ℝ => (x - x₀) / s := by fun_prop
  have hψ : Continuous fun v : ℝ => x₀ + s * v := by fun_prop
  have hmono : Monotone fun v : ℝ => A * v + B := fun v w h => by nlinarith
  have hmono' : Monotone fun v : ℝ => (v - B) / A := fun v w h =>
    div_le_div_of_nonneg_right (by linarith) hA.le
  have hu : (x₀ + s * u - x₀) / s = u := by field_simp; ring
  constructor
  · intro h
    have h2 := (h.comp_continuous (g := fun v : ℝ => x₀ + s * v) (b := u)
      hψ.continuousAt).comp_mono hmono'
    refine h2.congr (Eventually.of_forall fun v => ?_)
    have hv : (x₀ + s * v - x₀) / s = v := by field_simp; ring
    simp only [Function.comp, hv]
    field_simp
    ring
  · intro h
    have h1 : IsLocalMax ((fun v => A * v + B) ∘ F) ((x₀ + s * u - x₀) / s) := by
      rw [hu]; exact h.comp_mono hmono
    exact h1.comp_continuous (g := fun x : ℝ => (x - x₀) / s) hφ.continuousAt

/-- **B8.** Slopes scale by `A/s`. -/
theorem hasDerivAt_affine {F : ℝ → ℝ} {F' A B x₀ s u : ℝ} (hs : 0 < s)
    (hF : HasDerivAt F F' u) :
    HasDerivAt (fun x => A * F ((x - x₀) / s) + B) (A * (F' * (1 / s))) (x₀ + s * u) := by
  have hφ : HasDerivAt (fun x : ℝ => (x - x₀) / s) (1 / s) (x₀ + s * u) := by
    simpa using ((hasDerivAt_id (x₀ + s * u)).sub_const x₀).div_const s
  have hu : (x₀ + s * u - x₀) / s = u := by field_simp; ring
  have hF' : HasDerivAt F F' ((x₀ + s * u - x₀) / s) := by rw [hu]; exact hF
  exact ((hF'.comp (x₀ + s * u) hφ).const_mul A).add_const B

/-- **B8.** The kind of an inflection is kept: with `g′ = (A/s)·f′` and `g‴ = (A/s³)·f‴`, the
signs of `g′·g‴` and `f′·f‴` agree. -/
theorem kind_affine {A s f1 f3 : ℝ} (hA : 0 < A) (hs : 0 < s) :
    (0 < A / s * f1 * (A / s ^ 3 * f3) ↔ 0 < f1 * f3) ∧
      (A / s * f1 * (A / s ^ 3 * f3) < 0 ↔ f1 * f3 < 0) := by
  have hc : 0 < A / s * (A / s ^ 3) := by positivity
  have he : A / s * f1 * (A / s ^ 3 * f3) = (A / s * (A / s ^ 3)) * (f1 * f3) := by ring
  rw [he]
  refine ⟨⟨fun h => ?_, fun h => mul_pos hc h⟩, ⟨fun h => ?_, fun h => mul_neg_of_pos_of_neg hc h⟩⟩
  · by_contra h'
    push Not at h'
    nlinarith
  · by_contra h'
    push Not at h'
    nlinarith

end PiecewisePoly

end Spline
