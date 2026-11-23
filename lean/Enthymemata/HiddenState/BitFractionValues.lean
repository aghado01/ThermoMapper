import Enthymemata.HiddenState.OneBitInnovation
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-!
# The bit fraction: its maximum and its values (S35)

`halfGauss a = ∫_0^a e^{−x²/2}`, so `Φ(a) = 1/2 + I(a)/√(2π)` (`stdCdf_eq`) and
`F(a) = e^{−a²}/(π/2 − I(a)²)` (`bitFraction_eq`).

* `bitFraction_lt`, `bitFraction_lt_zero`: `F(a) < 2/π = F(0)` for every `a ≠ 0`, so the centre is
  the best single threshold. The gap `G = Φ(1 − Φ) − (π/2)φ²` has `G(0) = 0` and `G' = φ·H` with
  `H = 1 − 2Φ + π·a·φ`, and `H' = φ·(π − 2 − πa²)`: `H` rises then falls, so `G` rises while
  `H > 0` and then falls towards a limit `≥ 0` (`bitGap_pos`).
* `expNeg_alt`, `exp_neg_le_expNegPoly`, `expNegPoly_le_exp_neg`: the Taylor polynomials of
  `e^{−t}` alternate around it for `t ≥ 0`. Integrated (`integral_expNegPoly`), they bound `I(a)`
  (`halfGauss_le_polyInt`, `polyInt_le_halfGauss`).
* `bitFraction_check`: `F(1/2)`, `F(1)`, `F(2)`, `F(3)` lie within `5·10⁻⁵` of `0.5810`, `0.4386`,
  `0.1311`, `0.0146`.
* `cellShare`, `four_cell_check`: thresholds `−0.9816, 0, 0.9816` explain the fraction
  `Σ_C (∫_C x·φ)²/∫_C φ`, which lies within `5·10⁻⁵` of `0.8825`.
-/

open Real MeasureTheory Set Filter Topology

namespace HiddenState

/-! ### `Φ` through the integral from `0` -/

/-- `I(a) = ∫_0^a e^{−x²/2}`, so that `Φ(a) = 1/2 + I(a)/√(2π)`. -/
noncomputable def halfGauss (a : ℝ) : ℝ := ∫ x in (0 : ℝ)..a, exp (-(x ^ 2 / 2))

theorem stdDens_eq (x : ℝ) : stdDens x = exp (-(x ^ 2 / 2)) / √(2 * π) := by
  simp only [stdDens, gdens, mul_one]
  congr 2
  ring

theorem stdCdf_sub (a b : ℝ) : stdCdf b - stdCdf a = ∫ x in a..b, stdDens x :=
  intervalIntegral.integral_Iic_sub_Iic integrable_stdDens.integrableOn
    integrable_stdDens.integrableOn

theorem stdCdf_eq (a : ℝ) : stdCdf a = 1 / 2 + halfGauss a / √(2 * π) := by
  have h := stdCdf_sub 0 a
  simp only [stdDens_eq, intervalIntegral.integral_div] at h
  rw [stdCdf_zero] at h
  rw [halfGauss]
  linarith

theorem hasDerivAt_halfGauss (a : ℝ) : HasDerivAt halfGauss (exp (-(a ^ 2 / 2))) a :=
  ((by fun_prop : Continuous fun x : ℝ => exp (-(x ^ 2 / 2))).integral_hasStrictDerivAt
    0 a).hasDerivAt

theorem hasDerivAt_stdCdf (a : ℝ) : HasDerivAt stdCdf (stdDens a) a := by
  have h := ((hasDerivAt_halfGauss a).div_const (√(2 * π))).const_add (1 / 2)
  rw [← stdDens_eq] at h
  have e : stdCdf = fun x => 1 / 2 + halfGauss x / √(2 * π) := funext stdCdf_eq
  rw [e]
  exact h

theorem hasDerivAt_stdDens (x : ℝ) : HasDerivAt stdDens (-x * stdDens x) x := by
  have h := hasDerivAt_gdens one_pos x
  rw [div_one] at h
  exact h

theorem halfGauss_lt (a : ℝ) :
    0 < √(2 * π) / 2 + halfGauss a ∧ 0 < √(2 * π) / 2 - halfGauss a := by
  have hc : 0 < √(2 * π) := by positivity
  have h1 := stdCdf_pos a
  have h2 := stdCdf_lt_one a
  rw [stdCdf_eq] at h1 h2
  have e : halfGauss a / √(2 * π) * √(2 * π) = halfGauss a := div_mul_cancel₀ _ hc.ne'
  constructor <;> nlinarith

theorem halfGauss_sq_lt (a : ℝ) : halfGauss a ^ 2 < π / 2 := by
  obtain ⟨h1, h2⟩ := halfGauss_lt a
  have hc2 : √(2 * π) ^ 2 = 2 * π := Real.sq_sqrt (by positivity)
  nlinarith [mul_pos h1 h2]

theorem stdDens_sq (a : ℝ) : stdDens a ^ 2 = exp (-a ^ 2) / (2 * π) := by
  have hc2 : √(2 * π) ^ 2 = 2 * π := Real.sq_sqrt (by positivity)
  have hE : exp (-(a ^ 2 / 2)) ^ 2 = exp (-a ^ 2) := by
    rw [← exp_nat_mul]
    congr 1
    push_cast
    ring
  rw [stdDens_eq, div_pow, hE, hc2]

theorem stdCdf_mul_one_sub (a : ℝ) :
    stdCdf a * (1 - stdCdf a) = (π / 2 - halfGauss a ^ 2) / (2 * π) := by
  have hc2 : √(2 * π) ^ 2 = 2 * π := Real.sq_sqrt (by positivity)
  have e : (1 / 2 + halfGauss a / √(2 * π)) * (1 - (1 / 2 + halfGauss a / √(2 * π))) =
      1 / 4 - (halfGauss a / √(2 * π)) ^ 2 := by ring
  rw [stdCdf_eq, e, div_pow, hc2]
  field_simp
  ring

/-- `F(a) = e^{−a²}/(π/2 − I(a)²)`. -/
theorem bitFraction_eq (a : ℝ) : bitFraction a = exp (-a ^ 2) / (π / 2 - halfGauss a ^ 2) := by
  rw [bitFraction, stdDens_sq, stdCdf_mul_one_sub, div_div_div_cancel_right₀ (by positivity)]

/-! ### The centre is the best single threshold -/

/-- `G(a) = Φ(a)(1 − Φ(a)) − (π/2)·φ(a)²`: `F(a) < 2/π` exactly when `G(a) > 0`. -/
noncomputable def bitGap (a : ℝ) : ℝ := stdCdf a * (1 - stdCdf a) - π / 2 * stdDens a ^ 2

/-- `H(a) = 1 − 2Φ(a) + π·a·φ(a)`, with `G' = φ·H`. -/
noncomputable def bitSlope (a : ℝ) : ℝ := 1 - 2 * stdCdf a + π * a * stdDens a

theorem hasDerivAt_bitGap (a : ℝ) : HasDerivAt bitGap (stdDens a * bitSlope a) a := by
  have hΦ := hasDerivAt_stdCdf a
  have hφ := hasDerivAt_stdDens a
  have h := (hΦ.mul ((hasDerivAt_const a (1 : ℝ)).sub hΦ)).sub ((hφ.pow 2).const_mul (π / 2))
  refine h.congr_deriv ?_
  simp only [bitSlope, Pi.sub_apply, Nat.cast_ofNat, show (2 : ℕ) - 1 = 1 from rfl, pow_one]
  ring

theorem hasDerivAt_bitSlope (a : ℝ) :
    HasDerivAt bitSlope (stdDens a * (π - 2 - π * a ^ 2)) a := by
  have hΦ := hasDerivAt_stdCdf a
  have hφ := hasDerivAt_stdDens a
  have h := ((hasDerivAt_const a (1 : ℝ)).sub (hΦ.const_mul 2)).add
    (((hasDerivAt_id a).const_mul π).mul hφ)
  refine h.congr_deriv ?_
  simp only [id]
  ring

theorem bitGap_zero : bitGap 0 = 0 := by
  rw [bitGap, stdCdf_zero, stdDens_zero, div_pow, Real.sq_sqrt (by positivity)]
  field_simp
  ring

theorem bitSlope_zero : bitSlope 0 = 0 := by
  rw [bitSlope, stdCdf_zero]
  ring

theorem one_sub_two_div_pi_pos : 0 < 1 - 2 / π := by
  rw [sub_pos, div_lt_one pi_pos]
  linarith [pi_gt_three]

/-- `H` rises on `[0, √(1 − 2/π)]`. -/
theorem bitSlope_strictMonoOn : StrictMonoOn bitSlope (Icc 0 √(1 - 2 / π)) := by
  refine strictMonoOn_of_deriv_pos (convex_Icc _ _)
    (fun x _ => (hasDerivAt_bitSlope x).continuousAt.continuousWithinAt) fun x hx => ?_
  rw [interior_Icc] at hx
  rw [(hasDerivAt_bitSlope x).deriv]
  have h1 : x ^ 2 < 1 - 2 / π := by
    calc x ^ 2 < √(1 - 2 / π) ^ 2 := by
          exact pow_lt_pow_left₀ hx.2 hx.1.le two_ne_zero
      _ = 1 - 2 / π := Real.sq_sqrt one_sub_two_div_pi_pos.le
  have hπ : π * (1 - 2 / π) = π - 2 := by field_simp
  have h2 := mul_lt_mul_of_pos_left h1 pi_pos
  exact mul_pos (stdDens_pos x) (by linarith)

/-- `H` falls on `[√(1 − 2/π), ∞)`. -/
theorem bitSlope_strictAntiOn : StrictAntiOn bitSlope (Ici √(1 - 2 / π)) := by
  refine strictAntiOn_of_deriv_neg (convex_Ici _)
    (fun x _ => (hasDerivAt_bitSlope x).continuousAt.continuousWithinAt) fun x hx => ?_
  rw [interior_Ici] at hx
  rw [(hasDerivAt_bitSlope x).deriv]
  have h1 : 1 - 2 / π < x ^ 2 := by
    calc 1 - 2 / π = √(1 - 2 / π) ^ 2 := (Real.sq_sqrt one_sub_two_div_pi_pos.le).symm
      _ < x ^ 2 := pow_lt_pow_left₀ hx (Real.sqrt_nonneg _) two_ne_zero
  have hπ : π * (1 - 2 / π) = π - 2 := by field_simp
  have h2 := mul_lt_mul_of_pos_left h1 pi_pos
  exact mul_neg_of_pos_of_neg (stdDens_pos x) (by linarith)

/-- **S35.** For `a > 0`, `Φ(a)(1 − Φ(a)) > (π/2)·φ(a)²`. -/
theorem bitGap_pos {a : ℝ} (ha : 0 < a) : 0 < bitGap a := by
  set a₁ := √(1 - 2 / π) with ha₁
  have ha₁0 : 0 ≤ a₁ := Real.sqrt_nonneg _
  have hmono := bitSlope_strictMonoOn
  have hanti := bitSlope_strictAntiOn
  have hcont : ∀ x, ContinuousAt bitGap x := fun x => (hasDerivAt_bitGap x).continuousAt
  by_cases hH : 0 ≤ bitSlope a
  · have hpos : ∀ t ∈ Ioo 0 a, 0 < bitSlope t := by
      intro t ht
      by_cases hta : t ≤ a₁
      · have := hmono ⟨le_rfl, ha₁0⟩ ⟨ht.1.le, hta⟩ ht.1
        rwa [bitSlope_zero] at this
      · replace hta := not_le.1 hta
        have := hanti (mem_Ici.2 hta.le) (mem_Ici.2 (hta.trans ht.2).le) ht.2
        linarith
    have hG : StrictMonoOn bitGap (Icc 0 a) := by
      refine strictMonoOn_of_deriv_pos (convex_Icc _ _)
        (fun x _ => (hcont x).continuousWithinAt) fun x hx => ?_
      rw [interior_Icc] at hx
      rw [(hasDerivAt_bitGap x).deriv]
      exact mul_pos (stdDens_pos x) (hpos x hx)
    have := hG ⟨le_rfl, ha.le⟩ ⟨ha.le, le_rfl⟩ ha
    rwa [bitGap_zero] at this
  · replace hH := not_le.1 hH
    have ha1 : a₁ < a := by
      by_contra h
      replace h := not_lt.1 h
      have := hmono ⟨le_rfl, ha₁0⟩ ⟨ha.le, h⟩ ha
      rw [bitSlope_zero] at this
      linarith
    have hneg : ∀ t ∈ Ioi a, bitSlope t < 0 := fun t ht =>
      (hanti (mem_Ici.2 ha1.le) (mem_Ici.2 (ha1.trans ht).le) ht).trans hH
    have hG : StrictAntiOn bitGap (Ici a) := by
      refine strictAntiOn_of_deriv_neg (convex_Ici _)
        (fun x _ => (hcont x).continuousWithinAt) fun x hx => ?_
      rw [interior_Ici] at hx
      rw [(hasDerivAt_bitGap x).deriv]
      exact mul_neg_of_pos_of_neg (stdDens_pos x) (hneg x hx)
    have hlim : Tendsto (fun t => -(π / 2 * stdDens t ^ 2)) atTop (𝓝 0) := by
      have h0 : Tendsto stdDens atTop (𝓝 0) :=
        (tendsto_pow_mul_gdens_atTop one_pos 0).congr fun x => by simp [stdDens]
      have := ((h0.pow 2).const_mul (π / 2)).neg
      simpa using this
    have hge : 0 ≤ bitGap (a + 1) := by
      refine le_of_tendsto hlim ?_
      filter_upwards [eventually_ge_atTop (a + 1)] with t ht
      have h1 : -(π / 2 * stdDens t ^ 2) ≤ bitGap t := by
        have := mul_pos (stdCdf_pos t) (sub_pos.2 (stdCdf_lt_one t))
        simp only [bitGap]
        linarith
      exact h1.trans (hG.antitoneOn (mem_Ici.2 (by linarith)) (mem_Ici.2 (by linarith)) ht)
    have := hG (mem_Ici.2 le_rfl) (mem_Ici.2 (by linarith)) (show a < a + 1 by linarith)
    linarith

/-- **S35.** `F(a) < 2/π` for every `a ≠ 0`. -/
theorem bitFraction_lt {a : ℝ} (ha : a ≠ 0) : bitFraction a < 2 / π := by
  wlog hpos : 0 < a generalizing a
  · have hneg : 0 < -a := neg_pos.2 (lt_of_le_of_ne (not_lt.1 hpos) ha)
    have := this (neg_ne_zero.2 ha) hneg
    rwa [bitFraction_neg] at this
  have hG := bitGap_pos hpos
  have hd := mul_pos (stdCdf_pos a) (sub_pos.2 (stdCdf_lt_one a))
  rw [bitFraction, div_lt_div_iff₀ hd pi_pos]
  simp only [bitGap] at hG
  nlinarith [pi_pos]

/-- **S35.** The centre is the best single threshold: `F(a) < F(0)` for `a ≠ 0`. -/
theorem bitFraction_lt_zero {a : ℝ} (ha : a ≠ 0) : bitFraction a < bitFraction 0 := by
  rw [bitFraction_zero]
  exact bitFraction_lt ha

theorem bitFraction_le_zero (a : ℝ) : bitFraction a ≤ bitFraction 0 := by
  rcases eq_or_ne a 0 with rfl | ha
  · exact le_rfl
  · exact (bitFraction_lt_zero ha).le

/-! ### Alternating bounds on `e^{−t}` -/

/-- The degree-`n` Taylor polynomial of `e^{−t}` at `0`. -/
noncomputable def expNegPoly (n : ℕ) (t : ℝ) : ℝ :=
  ∑ k ∈ Finset.range (n + 1), (-t) ^ k / (k.factorial : ℝ)

theorem hasDerivAt_expNegPoly (n : ℕ) (t : ℝ) :
    HasDerivAt (expNegPoly (n + 1)) (-expNegPoly n t) t := by
  have e : expNegPoly (n + 1) = fun t =>
      (∑ j ∈ Finset.range (n + 1), (-t) ^ (j + 1) / ((j + 1).factorial : ℝ)) + 1 := by
    funext t
    rw [expNegPoly, Finset.sum_range_succ']
    simp
  have hterm : ∀ j ∈ Finset.range (n + 1),
      HasDerivAt (fun t : ℝ => (-t) ^ (j + 1) / ((j + 1).factorial : ℝ))
        (-((-t) ^ j / (j.factorial : ℝ))) t := by
    intro j _
    have h := ((hasDerivAt_neg t).pow (j + 1)).div_const ((j + 1).factorial : ℝ)
    refine h.congr_deriv ?_
    have h1 : (j.factorial : ℝ) ≠ 0 := by positivity
    have h2 : (j : ℝ) + 1 ≠ 0 := by positivity
    rw [Nat.factorial_succ, Nat.add_sub_cancel]
    push_cast
    field_simp
  rw [e]
  have := (HasDerivAt.fun_sum hterm).add_const 1
  refine this.congr_deriv ?_
  rw [expNegPoly, Finset.sum_neg_distrib]

/-- The Taylor remainders of `e^{−t}` alternate in sign for `t ≥ 0`. -/
theorem expNeg_alt (n : ℕ) {t : ℝ} (ht : 0 ≤ t) :
    0 ≤ (-1) ^ (n + 1) * (exp (-t) - expNegPoly n t) := by
  induction n generalizing t with
  | zero =>
    have : exp (-t) ≤ 1 := exp_le_one_iff.2 (by linarith)
    simp only [expNegPoly, zero_add, Finset.sum_range_one, pow_zero, Nat.factorial_zero,
      Nat.cast_one, div_one, pow_one]
    linarith
  | succ n ih =>
    set g : ℝ → ℝ := fun x => (-1) ^ (n + 1 + 1) * (exp (-x) - expNegPoly (n + 1) x) with hg
    have hd : ∀ x, HasDerivAt g ((-1) ^ (n + 1) * (exp (-x) - expNegPoly n x)) x := by
      intro x
      have h1 : HasDerivAt (fun x => exp (-x)) (-exp (-x)) x := by
        simpa using (hasDerivAt_neg x).exp
      have := (h1.sub (hasDerivAt_expNegPoly n x)).const_mul ((-1 : ℝ) ^ (n + 1 + 1))
      refine this.congr_deriv ?_
      ring
    have hmono : MonotoneOn g (Ici 0) :=
      monotoneOn_of_deriv_nonneg (convex_Ici 0)
        (fun x _ => (hd x).continuousAt.continuousWithinAt)
        (fun x _ => (hd x).differentiableAt.differentiableWithinAt) fun x hx => by
          rw [interior_Ici] at hx
          rw [(hd x).deriv]
          exact ih (le_of_lt hx)
    have h0 : g 0 = 0 := by
      simp [hg, expNegPoly, Finset.sum_range_succ']
    have := hmono (mem_Ici.2 le_rfl) (mem_Ici.2 ht) ht
    rw [h0] at this
    exact this

theorem exp_neg_le_expNegPoly (m : ℕ) {t : ℝ} (ht : 0 ≤ t) : exp (-t) ≤ expNegPoly (2 * m) t := by
  have h := expNeg_alt (2 * m) ht
  have e : (-1 : ℝ) ^ (2 * m + 1) = -1 := by
    rw [pow_succ, pow_mul]
    norm_num
  rw [e] at h
  linarith

theorem expNegPoly_le_exp_neg (m : ℕ) {t : ℝ} (ht : 0 ≤ t) :
    expNegPoly (2 * m + 1) t ≤ exp (-t) := by
  have h := expNeg_alt (2 * m + 1) ht
  have e : (-1 : ℝ) ^ (2 * m + 1 + 1) = 1 := by
    rw [show 2 * m + 1 + 1 = 2 * (m + 1) by ring, pow_mul]
    norm_num
  rw [e] at h
  linarith

/-! ### Bounds on `I(a)` -/

/-- `∫_0^a` of the Taylor polynomial of `e^{−x²/2}`: `Σ_k (−1)^k a^{2k+1}/((2k+1)·2^k·k!)`. -/
noncomputable def polyInt (n : ℕ) (a : ℝ) : ℝ :=
  ∑ k ∈ Finset.range (n + 1), (-1) ^ k * a ^ (2 * k + 1) / ((2 * k + 1) * 2 ^ k * (k.factorial : ℝ))

theorem continuous_expNegPoly (n : ℕ) : Continuous (expNegPoly n) := by
  unfold expNegPoly
  fun_prop

theorem integral_expNegPoly (n : ℕ) (a : ℝ) :
    ∫ x in (0 : ℝ)..a, expNegPoly n (x ^ 2 / 2) = polyInt n a := by
  simp only [expNegPoly]
  have hc : ∀ k : ℕ, Continuous fun x : ℝ => (-(x ^ 2 / 2)) ^ k / (k.factorial : ℝ) := fun k => by
    fun_prop
  rw [intervalIntegral.integral_finsetSum fun k _ => (hc k).intervalIntegrable _ _]
  refine Finset.sum_congr rfl fun k _ => ?_
  have h1 : (k.factorial : ℝ) ≠ 0 := by positivity
  have e : (fun x : ℝ => (-(x ^ 2 / 2)) ^ k / (k.factorial : ℝ)) =
      fun x => (-1 : ℝ) ^ k / (2 ^ k * (k.factorial : ℝ)) * x ^ (2 * k) := by
    funext x
    rw [neg_pow, div_pow, ← pow_mul]
    field_simp
  have h2 : (2 * (k : ℝ) + 1) ≠ 0 := by positivity
  rw [e, intervalIntegral.integral_const_mul, integral_pow]
  push_cast
  rw [zero_pow (by omega), sub_zero]
  field_simp

theorem continuous_expNegPoly_half_sq (n : ℕ) : Continuous fun x : ℝ => expNegPoly n (x ^ 2 / 2) :=
  (continuous_expNegPoly n).comp (by fun_prop)

theorem halfGauss_le_polyInt (m : ℕ) {a : ℝ} (ha : 0 ≤ a) : halfGauss a ≤ polyInt (2 * m) a := by
  rw [← integral_expNegPoly]
  unfold halfGauss
  exact intervalIntegral.integral_mono_on ha
    ((by fun_prop : Continuous fun x : ℝ => exp (-(x ^ 2 / 2))).intervalIntegrable _ _)
    ((continuous_expNegPoly_half_sq _).intervalIntegrable _ _)
    fun x _ => exp_neg_le_expNegPoly m (by positivity)

theorem polyInt_le_halfGauss (m : ℕ) {a : ℝ} (ha : 0 ≤ a) :
    polyInt (2 * m + 1) a ≤ halfGauss a := by
  rw [← integral_expNegPoly]
  unfold halfGauss
  exact intervalIntegral.integral_mono_on ha
    ((continuous_expNegPoly_half_sq _).intervalIntegrable _ _)
    ((by fun_prop : Continuous fun x : ℝ => exp (-(x ^ 2 / 2))).intervalIntegrable _ _)
    fun x _ => expNegPoly_le_exp_neg m (by positivity)

/-! ### Check values of `F` -/

/-- Interval bounds on `F(a)` from bounds on `e^{−a²}`, `I(a)` and `π`. -/
theorem bitFraction_between {a El Eu Il Iu pl pu : ℝ} (hEl : 0 ≤ El) (hE : El ≤ exp (-a ^ 2))
    (hE' : exp (-a ^ 2) ≤ Eu) (hIl : 0 ≤ Il) (hI : Il ≤ halfGauss a) (hI' : halfGauss a ≤ Iu)
    (hpl : pl ≤ π) (hpu : π ≤ pu) (hd : 0 < pl / 2 - Iu ^ 2) :
    El / (pu / 2 - Il ^ 2) ≤ bitFraction a ∧ bitFraction a ≤ Eu / (pl / 2 - Iu ^ 2) := by
  have hD := halfGauss_sq_lt a
  have hI0 : 0 ≤ halfGauss a := hIl.trans hI
  have hsq1 : Il ^ 2 ≤ halfGauss a ^ 2 := pow_le_pow_left₀ hIl hI 2
  have hsq2 : halfGauss a ^ 2 ≤ Iu ^ 2 := pow_le_pow_left₀ hI0 hI' 2
  rw [bitFraction_eq]
  constructor
  · calc El / (pu / 2 - Il ^ 2) ≤ El / (π / 2 - halfGauss a ^ 2) :=
          div_le_div_of_nonneg_left hEl (by linarith) (by linarith)
      _ ≤ exp (-a ^ 2) / (π / 2 - halfGauss a ^ 2) := div_le_div_of_nonneg_right hE (by linarith)
  · calc exp (-a ^ 2) / (π / 2 - halfGauss a ^ 2) ≤ Eu / (π / 2 - halfGauss a ^ 2) :=
          div_le_div_of_nonneg_right hE' (by linarith)
      _ ≤ Eu / (pl / 2 - Iu ^ 2) :=
          div_le_div_of_nonneg_left ((exp_pos _).le.trans hE') hd (by linarith)

/-- `e^{−k}` between powers of the nine-digit bounds on `e`. -/
theorem exp_neg_nat_between (k : ℕ) :
    (1 / 2.7182818286 : ℝ) ^ k ≤ exp (-(k : ℝ)) ∧ exp (-(k : ℝ)) ≤ (1 / 2.7182818283 : ℝ) ^ k := by
  have e : exp (-(k : ℝ)) = exp (-1) ^ k := by
    rw [← exp_nat_mul]
    ring_nf
  have h1 : 1 / 2.7182818286 < exp (-1) := by
    rw [exp_neg, inv_eq_one_div]
    exact one_div_lt_one_div_of_lt (exp_pos 1) exp_one_lt_d9
  have h2 : exp (-1) < 1 / 2.7182818283 := by
    rw [exp_neg, inv_eq_one_div]
    exact one_div_lt_one_div_of_lt (by norm_num) exp_one_gt_d9
  rw [e]
  exact ⟨pow_le_pow_left₀ (by norm_num) h1.le k, pow_le_pow_left₀ (exp_pos _).le h2.le k⟩

theorem bitFraction_check_half :
    (0.58095 : ℝ) < bitFraction (1 / 2) ∧ bitFraction (1 / 2) < 0.58105 := by
  have hE := expNegPoly_le_exp_neg 4 (t := 1 / 4) (by norm_num)
  have hE' := exp_neg_le_expNegPoly 4 (t := 1 / 4) (by norm_num)
  have hI := polyInt_le_halfGauss 1 (a := 1 / 2) (by norm_num)
  have hI' := halfGauss_le_polyInt 1 (a := 1 / 2) (by norm_num)
  rw [show -(1 / 4 : ℝ) = -(1 / 2) ^ 2 by norm_num] at hE hE'
  have h := bitFraction_between (pl := 3.141592) (pu := 3.141593)
    (by norm_num [expNegPoly, Finset.sum_range_succ, Nat.factorial]) hE hE'
    (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial]) hI hI' pi_gt_d6.le pi_lt_d6.le
    (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
  constructor
  · refine lt_of_lt_of_le ?_ h.1
    norm_num [expNegPoly, polyInt, Finset.sum_range_succ, Nat.factorial]
  · refine lt_of_le_of_lt h.2 ?_
    norm_num [expNegPoly, polyInt, Finset.sum_range_succ, Nat.factorial]

theorem bitFraction_check_nat {a : ℕ} (m : ℕ) {lo hi : ℝ}
    (hd : 0 < 3.141592 / 2 - polyInt (2 * m) a ^ 2) (hIl : 0 ≤ polyInt (2 * m + 1) a)
    (hlo : lo < (1 / 2.7182818286 : ℝ) ^ (a ^ 2) / (3.141593 / 2 - polyInt (2 * m + 1) a ^ 2))
    (hhi : (1 / 2.7182818283 : ℝ) ^ (a ^ 2) / (3.141592 / 2 - polyInt (2 * m) a ^ 2) < hi) :
    lo < bitFraction a ∧ bitFraction a < hi := by
  obtain ⟨hE, hE'⟩ := exp_neg_nat_between (a ^ 2)
  rw [show -((a ^ 2 : ℕ) : ℝ) = -(a : ℝ) ^ 2 by push_cast; ring] at hE hE'
  have h := bitFraction_between (by positivity) hE hE' hIl
    (polyInt_le_halfGauss m (Nat.cast_nonneg a)) (halfGauss_le_polyInt m (Nat.cast_nonneg a))
    pi_gt_d6.le pi_lt_d6.le hd
  exact ⟨hlo.trans_le h.1, h.2.trans_lt hhi⟩

/-- **S35, check values.** `F(1/2)`, `F(1)`, `F(2)` and `F(3)` lie within `5·10⁻⁵` of `0.5810`,
`0.4386`, `0.1311` and `0.0146`. -/
theorem bitFraction_check :
    ((0.58095 : ℝ) < bitFraction (1 / 2) ∧ bitFraction (1 / 2) < 0.58105) ∧
      ((0.43855 : ℝ) < bitFraction 1 ∧ bitFraction 1 < 0.43865) ∧
      ((0.13105 : ℝ) < bitFraction 2 ∧ bitFraction 2 < 0.13115) ∧
      ((0.01455 : ℝ) < bitFraction 3 ∧ bitFraction 3 < 0.01465) := by
  refine ⟨bitFraction_check_half, ?_, ?_, ?_⟩
  · have := bitFraction_check_nat (a := 1) 2 (lo := 0.43855) (hi := 0.43865)
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
    simpa using this
  · have := bitFraction_check_nat (a := 2) 5 (lo := 0.13105) (hi := 0.13115)
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
    simpa using this
  · have := bitFraction_check_nat (a := 3) 9 (lo := 0.01455) (hi := 0.01465)
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
      (by norm_num [polyInt, Finset.sum_range_succ, Nat.factorial])
    simpa using this

/-! ### Four cells -/

/-- The share of variance a cell's conditional mean carries, `(∫_C x·φ)²/∫_C φ = P(C)·E[Z | C]²`.
Summed over a partition, it is the variance the partition explains. -/
noncomputable def cellShare (C : Set ℝ) : ℝ :=
  (∫ x in C, x * stdDens x) ^ 2 / ∫ x in C, stdDens x

theorem integral_Ioc_stdDens {a b : ℝ} (hab : a ≤ b) :
    ∫ x in Ioc a b, stdDens x = stdCdf b - stdCdf a := by
  rw [stdCdf_sub, intervalIntegral.integral_of_le hab]

theorem integral_Ioi_stdDens (a : ℝ) : ∫ x in Ioi a, stdDens x = 1 - stdCdf a := by
  have := stdCdf_add a
  linarith

/-- **S35, several cells.** With thresholds `−b, 0, b`, the four cell shares sum to
`2·(φ(b)²/(1 − Φ(b)) + (φ(0) − φ(b))²/(Φ(b) − 1/2))`, the posed sum over cells of
`(φ(a_{i−1}) − φ(a_i))²/(Φ(a_i) − Φ(a_{i−1}))`. -/
theorem four_cell_eq {b : ℝ} (hb : 0 ≤ b) :
    cellShare (Iic (-b)) + cellShare (Ioc (-b) 0) + cellShare (Ioc 0 b) + cellShare (Ioi b) =
      2 * (stdDens b ^ 2 / (1 - stdCdf b) + (stdDens 0 - stdDens b) ^ 2 / (stdCdf b - 1 / 2)) := by
  simp only [cellShare]
  rw [integral_Iic_mul_stdDens, cell_moment (by linarith), cell_moment hb, integral_Ioi_mul_stdDens,
    integral_Ioc_stdDens (by linarith), integral_Ioc_stdDens hb, integral_Ioi_stdDens,
    show ∫ x in Iic (-b), stdDens x = stdCdf (-b) from rfl, stdDens_neg, stdCdf_neg, stdCdf_zero]
  ring

/-- Interval bounds on a quotient of nonnegative quantities. -/
theorem div_between {x y xl xu yl yu : ℝ} (hxl : 0 ≤ xl) (hx : xl ≤ x) (hx' : x ≤ xu)
    (hyl : 0 < yl) (hy : yl ≤ y) (hy' : y ≤ yu) : xl / yu ≤ x / y ∧ x / y ≤ xu / yl := by
  have hy0 : 0 < y := hyl.trans_le hy
  constructor
  · calc xl / yu ≤ xl / y := div_le_div_of_nonneg_left hxl hy0 hy'
      _ ≤ x / y := div_le_div_of_nonneg_right hx hy0.le
  · calc x / y ≤ xu / y := div_le_div_of_nonneg_right hx' hy0.le
      _ ≤ xu / yl := div_le_div_of_nonneg_left (hxl.trans (hx.trans hx')) hyl hy

/-- **S35, four cells.** Thresholds `−0.9816, 0, 0.9816` explain a fraction of the variance within
`5·10⁻⁵` of `0.8825`. -/
theorem four_cell_check :
    (0.88245 : ℝ) < cellShare (Iic (-0.9816)) + cellShare (Ioc (-0.9816) 0) +
        cellShare (Ioc 0 0.9816) + cellShare (Ioi 0.9816) ∧
      cellShare (Iic (-0.9816)) + cellShare (Ioc (-0.9816) 0) + cellShare (Ioc 0 0.9816) +
        cellShare (Ioi 0.9816) < 0.88255 := by
  rw [four_cell_eq (by norm_num)]
  set b : ℝ := 0.9816 with hb
  have hb0 : 0 ≤ b := by norm_num [hb]
  -- `√(2π)`, `e^{−b²/2}` and `I(b)` between rationals
  have hc : (2.506628 : ℝ) ≤ √(2 * π) :=
    (Real.le_sqrt (by norm_num) (by positivity)).2 (by nlinarith [pi_gt_d6])
  have hc' : √(2 * π) ≤ 2.506629 := (Real.sqrt_le_left (by norm_num)).2 (by nlinarith [pi_lt_d6])
  have hE := expNegPoly_le_exp_neg 5 (t := b ^ 2 / 2) (by positivity)
  have hE' := exp_neg_le_expNegPoly 5 (t := b ^ 2 / 2) (by positivity)
  have hI := polyInt_le_halfGauss 3 hb0
  have hI' := halfGauss_le_polyInt 3 hb0
  set E := exp (-(b ^ 2 / 2)) with hE_def
  set c := √(2 * π) with hc_def
  set I := halfGauss b with hI_def
  set El := expNegPoly (2 * 5 + 1) (b ^ 2 / 2)
  set Eu := expNegPoly (2 * 5) (b ^ 2 / 2)
  set Il := polyInt (2 * 3 + 1) b
  set Iu := polyInt (2 * 3) b
  have vEl : El = expNegPoly 11 (0.9816 ^ 2 / 2) := rfl
  have vEu : Eu = expNegPoly 10 (0.9816 ^ 2 / 2) := rfl
  have vIl : Il = polyInt 7 0.9816 := rfl
  have vIu : Iu = polyInt 6 0.9816 := rfl
  have hEl0 : 0 ≤ El := by rw [vEl]; norm_num [expNegPoly, Finset.sum_range_succ, Nat.factorial]
  have hEu1 : Eu ≤ 1 := by rw [vEu]; norm_num [expNegPoly, Finset.sum_range_succ, Nat.factorial]
  have hIl0 : 0 < Il := by rw [vIl]; norm_num [polyInt, Finset.sum_range_succ, Nat.factorial]
  have hIu : Iu / 2.506628 < 1 / 2 := by
    rw [vIu]; norm_num [polyInt, Finset.sum_range_succ, Nat.factorial]
  -- the four quantities
  have ep : stdDens b = E / c := stdDens_eq b
  have ed : stdDens 0 - stdDens b = (1 - E) / c := by
    rw [stdDens_eq, stdDens_eq]
    simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, zero_div, neg_zero,
      exp_zero]
    ring
  have eu : 1 - stdCdf b = 1 / 2 - I / c := by rw [stdCdf_eq]; ring
  have ew : stdCdf b - 1 / 2 = I / c := by rw [stdCdf_eq]; ring
  have hcl : (0 : ℝ) < 2.506628 := by norm_num
  have bp := div_between hEl0 hE hE' hcl hc hc'
  have bd := div_between (x := 1 - E) (xu := 1 - El) (sub_nonneg.2 hEu1) (by linarith)
    (by linarith) hcl hc hc'
  have bw := div_between hIl0.le hI hI' hcl hc hc'
  have bp2l := pow_le_pow_left₀ (div_nonneg hEl0 (by norm_num)) bp.1 2
  have bp2u := pow_le_pow_left₀ (div_nonneg (hEl0.trans hE) (hcl.trans_le hc).le) bp.2 2
  have bd2l := pow_le_pow_left₀ (div_nonneg (sub_nonneg.2 hEu1) (by norm_num)) bd.1 2
  have bd2u := pow_le_pow_left₀ (div_nonneg (by linarith) (hcl.trans_le hc).le) bd.2 2
  have hul : 0 < 1 / 2 - Iu / 2.506628 := by linarith
  have bP := div_between (y := 1 / 2 - I / c) (yu := 1 / 2 - Il / 2.506629) (sq_nonneg _) bp2l bp2u
    hul (by linarith [bw.2]) (by linarith [bw.1])
  have bD := div_between (sq_nonneg _) bd2l bd2u (div_pos hIl0 (by norm_num)) bw.1 bw.2
  rw [ed, ep, eu, ew]
  constructor
  · refine lt_of_lt_of_le ?_ (mul_le_mul_of_nonneg_left (add_le_add bP.1 bD.1) zero_le_two)
    rw [vEl, vEu, vIl, vIu]
    norm_num [expNegPoly, polyInt, Finset.sum_range_succ, Nat.factorial]
  · refine lt_of_le_of_lt (mul_le_mul_of_nonneg_left (add_le_add bP.2 bD.2) zero_le_two) ?_
    rw [vEl, vEu, vIl, vIu]
    norm_num [expNegPoly, polyInt, Finset.sum_range_succ, Nat.factorial]

/-! ### Witnesses -/

/-- The hypothesis `a ≠ 0` holds at `a = 1`, where `F(1) < F(0) = 2/π`. -/
theorem bitFraction_lt_witness : bitFraction 1 < bitFraction 0 := bitFraction_lt_zero one_ne_zero

/-- `bitGap_pos` at `a = 1`. -/
theorem bitGap_pos_witness : 0 < bitGap 1 := bitGap_pos one_pos

#print axioms stdCdf_eq
#print axioms bitFraction_eq
#print axioms bitGap_pos
#print axioms bitFraction_lt
#print axioms bitFraction_lt_zero
#print axioms bitFraction_le_zero
#print axioms expNeg_alt
#print axioms halfGauss_le_polyInt
#print axioms polyInt_le_halfGauss
#print axioms bitFraction_check
#print axioms four_cell_eq
#print axioms four_cell_check
#print axioms bitFraction_lt_witness
#print axioms bitGap_pos_witness

end HiddenState
