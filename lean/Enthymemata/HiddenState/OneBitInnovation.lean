import Enthymemata.HiddenState.ScalarKalman
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Analysis.Real.Pi.Bounds

/-!
# One bit of a Gaussian innovation (S35)

`gdens v` is the density of a centred Gaussian with variance `v`; `stdDens = gdens 1` is `φ`,
`stdCdf a = ∫_{−∞}^a φ` is `Φ`, and `bitFraction a = φ(a)²/(Φ(a)(1 − Φ(a)))` is `F(a)`.

* `integral_Ioi_mul_gdens`, `integral_Iic_mul_gdens`: `∫_c^∞ x·p = v·p(c)` and
  `∫_{−∞}^c x·p = −v·p(c)`.
  `halfLine_moments`: for variance `s²`, `E[Z; Z > 0] = s/√(2π)`, `E[Z | Z > 0] = s·√(2/π)` and
  `E|Z| = s·√(2/π)`.
* `sign_conditional_means`, `sign_explained`, `sign_mse`, `sign_conditional_variance`: given its
  sign, `Z` has conditional mean `±s·√(2/π)`; the sign explains `(2/π)·s²`; the predictor's mean
  squared error is `s²·(1 − 2/π)`, and so is the conditional variance given either sign.
* `threshold_explained`, `threshold_mse`: a threshold at `a` standard deviations explains `F(a)`
  of the variance and leaves `1 − F(a)` (on the standardised scale, where the fraction is read).
  `bitFraction_zero`, `bitFraction_neg`, `tendsto_bitFraction_atTop`, `tendsto_bitFraction_atBot`:
  `F(0) = 2/π`, `F` is even, and `F(a) → 0` as `|a| → ∞`.
* `cell_moment`: `∫_a^b x·φ = φ(a) − φ(b)`, the moment of a cell between two thresholds.
* `bit_mean_gain`, `bit_conditional_variance`, `bit_buys_reduction`, `bit_check`: the filter update
  as the algebraic corollary of the identities above, in `ScalarKalman`'s symbols.
* `sign_third_moment`: given `Z > 0`, the third central moment of a standard `Z` is
  `√(2/π)·(4/π − 1) ≠ 0`, so `Z` given its sign is not Gaussian.
-/

open Real MeasureTheory Set Filter Topology Asymptotics

namespace HiddenState

/-- The density of a centred Gaussian with variance `v`. -/
noncomputable def gdens (v x : ℝ) : ℝ :=
  exp (-(1 / (2 * v)) * x ^ 2) / √(2 * π * v)

/-- The standard normal density `φ`. -/
noncomputable def stdDens (x : ℝ) : ℝ := gdens 1 x

/-- The standard normal distribution function `Φ(a) = ∫_{−∞}^a φ`. -/
noncomputable def stdCdf (a : ℝ) : ℝ := ∫ x in Iic a, stdDens x

/-- `F(a) = φ(a)²/(Φ(a)·(1 − Φ(a)))`, the fraction of variance a threshold at `a` explains. -/
noncomputable def bitFraction (a : ℝ) : ℝ := stdDens a ^ 2 / (stdCdf a * (1 - stdCdf a))

variable {v : ℝ}

/-! ### The density -/

theorem gdens_pos (hv : 0 < v) (x : ℝ) : 0 < gdens v x := by
  unfold gdens
  positivity

@[simp]
theorem gdens_neg (v x : ℝ) : gdens v (-x) = gdens v x := by
  simp [gdens]

theorem gdens_abs (v x : ℝ) : gdens v |x| = gdens v x := by
  simp [gdens, sq_abs]

theorem integrable_gdens (hv : 0 < v) : Integrable (gdens v) :=
  (integrable_exp_neg_mul_sq (by positivity : 0 < 1 / (2 * v))).div_const _

theorem integral_gdens (hv : 0 < v) : ∫ x, gdens v x = 1 := by
  unfold gdens
  rw [integral_div, integral_gaussian]
  have e : π / (1 / (2 * v)) = 2 * π * v := by field_simp
  rw [e]
  exact div_self (by positivity)

theorem integral_Ioi_gdens (hv : 0 < v) : ∫ x in Ioi 0, gdens v x = 1 / 2 := by
  unfold gdens
  rw [integral_div, integral_gaussian_Ioi]
  have e : π / (1 / (2 * v)) = 2 * π * v := by field_simp
  rw [e]
  have : 0 < √(2 * π * v) := by positivity
  field_simp

theorem integral_Iic_gdens (hv : 0 < v) : ∫ x in Iic 0, gdens v x = 1 / 2 := by
  have h := integral_comp_neg_Iic 0 (gdens v)
  simp only [gdens_neg, neg_zero] at h
  rw [h, integral_Ioi_gdens hv]

theorem hasDerivAt_gdens (hv : 0 < v) (x : ℝ) :
    HasDerivAt (gdens v) (-(x / v) * gdens v x) x := by
  have h := (((hasDerivAt_pow 2 x).const_mul (-(1 / (2 * v)))).exp).div_const (√(2 * π * v))
  refine h.congr_deriv ?_
  simp only [gdens, Nat.cast_ofNat, show (2 : ℕ) - 1 = 1 from rfl, pow_one]
  field_simp

theorem continuous_gdens (hv : 0 < v) : Continuous (gdens v) :=
  continuous_iff_continuousAt.2 fun x => (hasDerivAt_gdens hv x).continuousAt

theorem tendsto_pow_mul_gdens_atTop (hv : 0 < v) (n : ℕ) :
    Tendsto (fun x => x ^ n * gdens v x) atTop (𝓝 0) := by
  have hb : 0 < 1 / (2 * v) := by positivity
  have hexp : Tendsto (fun x : ℝ => exp (-(1 / 2) * x)) atTop (𝓝 0) := by
    have := tendsto_exp_neg_atTop_nhds_zero.comp
      (tendsto_id.const_mul_atTop (show (0 : ℝ) < 1 / 2 by norm_num))
    refine this.congr fun x => ?_
    simp only [Function.comp_apply, id]
    ring_nf
  have h := (rpow_mul_exp_neg_mul_sq_isLittleO_exp_neg hb (n : ℝ)).trans_tendsto hexp
  have h2 := h.div_const (√(2 * π * v))
  rw [zero_div] at h2
  refine h2.congr fun x => ?_
  simp only [gdens, rpow_natCast]
  ring

theorem tendsto_gdens_atBot (hv : 0 < v) : Tendsto (gdens v) atBot (𝓝 0) := by
  have := (tendsto_pow_mul_gdens_atTop hv 0).comp tendsto_neg_atBot_atTop
  refine this.congr fun x => ?_
  simp

theorem integrable_mul_gdens (hv : 0 < v) : Integrable (fun x => x * gdens v x) := by
  have := (integrable_mul_exp_neg_mul_sq (by positivity : 0 < 1 / (2 * v))).div_const
    (√(2 * π * v))
  refine this.congr (Eventually.of_forall fun x => ?_)
  simp only [gdens]
  ring

theorem integrable_sq_mul_gdens (hv : 0 < v) : Integrable (fun x => x ^ 2 * gdens v x) := by
  have := (integrable_rpow_mul_exp_neg_mul_sq (by positivity : 0 < 1 / (2 * v))
    (s := 2) (by norm_num)).div_const (√(2 * π * v))
  refine this.congr (Eventually.of_forall fun x => ?_)
  simp only [gdens, rpow_two]
  ring

theorem integrable_cube_mul_gdens (hv : 0 < v) : Integrable (fun x => x ^ 3 * gdens v x) := by
  have := (integrable_rpow_mul_exp_neg_mul_sq (by positivity : 0 < 1 / (2 * v))
    (s := 3) (by norm_num)).div_const (√(2 * π * v))
  refine this.congr (Eventually.of_forall fun x => ?_)
  simp only [gdens, show (3 : ℝ) = ((3 : ℕ) : ℝ) by norm_num, rpow_natCast]
  ring

/-! ### Half-line moments -/

/-- **S35.** `∫_c^∞ x·p(x) dx = v·p(c)`. -/
theorem integral_Ioi_mul_gdens (hv : 0 < v) (c : ℝ) :
    ∫ x in Ioi c, x * gdens v x = v * gdens v c := by
  have hd : ∀ x, HasDerivAt (fun y => -(v * gdens v y)) (x * gdens v x) x := fun x => by
    refine (((hasDerivAt_gdens hv x).const_mul v).neg).congr_deriv ?_
    field_simp
  have hlim : Tendsto (fun y => -(v * gdens v y)) atTop (𝓝 0) := by
    have := ((tendsto_pow_mul_gdens_atTop hv 0).const_mul v).neg
    simpa using this
  rw [integral_Ioi_of_hasDerivAt_of_tendsto (hd c).continuousAt.continuousWithinAt
    (fun x _ => hd x) (integrable_mul_gdens hv).integrableOn hlim]
  ring

/-- **S35.** `∫_{−∞}^c x·p(x) dx = −v·p(c)`. -/
theorem integral_Iic_mul_gdens (hv : 0 < v) (c : ℝ) :
    ∫ x in Iic c, x * gdens v x = -(v * gdens v c) := by
  have hd : ∀ x, HasDerivAt (fun y => -(v * gdens v y)) (x * gdens v x) x := fun x => by
    refine (((hasDerivAt_gdens hv x).const_mul v).neg).congr_deriv ?_
    field_simp
  have hlim : Tendsto (fun y => -(v * gdens v y)) atBot (𝓝 0) := by
    have := ((tendsto_gdens_atBot hv).const_mul v).neg
    simpa using this
  rw [integral_Iic_of_hasDerivAt_of_tendsto (hd c).continuousAt.continuousWithinAt
    (fun x _ => hd x) (integrable_mul_gdens hv).integrableOn hlim]
  ring

theorem integral_Ioi_sq_mul_gdens (hv : 0 < v) : ∫ x in Ioi 0, x ^ 2 * gdens v x = v / 2 := by
  have hd : ∀ x, HasDerivAt (fun y => -(v * (y * gdens v y))) ((x ^ 2 - v) * gdens v x) x :=
    fun x => by
      refine ((((hasDerivAt_id x).mul (hasDerivAt_gdens hv x)).const_mul v).neg).congr_deriv ?_
      simp only [id]
      field_simp
      ring
  have hlim : Tendsto (fun y => -(v * (y * gdens v y))) atTop (𝓝 0) := by
    have := ((tendsto_pow_mul_gdens_atTop hv 1).const_mul v).neg
    simpa using this
  have hint : Integrable (fun x => (x ^ 2 - v) * gdens v x) := by
    have := (integrable_sq_mul_gdens hv).sub ((integrable_gdens hv).const_mul v)
    refine this.congr (Eventually.of_forall fun x => ?_)
    simp only [Pi.sub_apply]
    ring
  have h := integral_Ioi_of_hasDerivAt_of_tendsto (hd 0).continuousAt.continuousWithinAt
    (fun x _ => hd x) hint.integrableOn hlim
  have hsplit : ∫ x in Ioi 0, (x ^ 2 - v) * gdens v x =
      (∫ x in Ioi 0, x ^ 2 * gdens v x) - v * ∫ x in Ioi 0, gdens v x := by
    rw [← integral_const_mul, ← integral_sub (integrable_sq_mul_gdens hv).integrableOn
      ((integrable_gdens hv).integrableOn.const_mul v)]
    congr 1
    funext x
    ring
  rw [integral_Ioi_gdens hv] at hsplit
  simp only [zero_mul, mul_zero, neg_zero, sub_zero] at h
  linarith

theorem integral_Iic_sq_mul_gdens (hv : 0 < v) : ∫ x in Iic 0, x ^ 2 * gdens v x = v / 2 := by
  have h := integral_comp_neg_Iic 0 (fun x => x ^ 2 * gdens v x)
  simp only [gdens_neg, neg_sq, neg_zero] at h
  rw [h, integral_Ioi_sq_mul_gdens hv]

theorem integral_Ioi_cube_mul_gdens (hv : 0 < v) :
    ∫ x in Ioi 0, x ^ 3 * gdens v x = 2 * v ^ 2 * gdens v 0 := by
  have hd : ∀ x, HasDerivAt (fun y => -(v * ((y ^ 2 + 2 * v) * gdens v y))) (x ^ 3 * gdens v x)
      x := fun x => by
    have h1 : HasDerivAt (fun y => y ^ 2 + 2 * v) (2 * x) x := by
      simpa using (hasDerivAt_pow 2 x).add_const (2 * v)
    refine (((h1.mul (hasDerivAt_gdens hv x)).const_mul v).neg).congr_deriv ?_
    field_simp
    ring
  have hlim : Tendsto (fun y => -(v * ((y ^ 2 + 2 * v) * gdens v y))) atTop (𝓝 0) := by
    have := (((tendsto_pow_mul_gdens_atTop hv 2).add
      ((tendsto_pow_mul_gdens_atTop hv 0).const_mul (2 * v))).const_mul v).neg
    simp only [pow_zero, one_mul, mul_zero, add_zero, neg_zero] at this
    refine this.congr fun y => ?_
    ring
  rw [integral_Ioi_of_hasDerivAt_of_tendsto (hd 0).continuousAt.continuousWithinAt
    (fun x _ => hd x) (integrable_cube_mul_gdens hv).integrableOn hlim]
  ring

/-- The polynomial moments of a set integral against `p`. -/
theorem setIntegral_sq_sub (hv : 0 < v) (S : Set ℝ) (m : ℝ) :
    ∫ x in S, (x - m) ^ 2 * gdens v x =
      (∫ x in S, x ^ 2 * gdens v x) - 2 * m * (∫ x in S, x * gdens v x) +
        m ^ 2 * ∫ x in S, gdens v x := by
  have e : (fun x => (x - m) ^ 2 * gdens v x) =
      fun x => (x ^ 2 * gdens v x - 2 * m * (x * gdens v x)) + m ^ 2 * gdens v x := by
    funext x
    ring
  have i2 := (integrable_sq_mul_gdens hv).integrableOn (s := S)
  have i1 := ((integrable_mul_gdens hv).integrableOn (s := S)).const_mul (2 * m)
  have i0 := ((integrable_gdens hv).integrableOn (s := S)).const_mul (m ^ 2)
  rw [e, integral_add (μ := volume.restrict S)
      (f := fun x => x ^ 2 * gdens v x - 2 * m * (x * gdens v x))
      (g := fun x => m ^ 2 * gdens v x)
      (Integrable.congr (i2.sub i1) (Eventually.of_forall fun _ => rfl)) i0,
    integral_sub (μ := volume.restrict S) (f := fun x => x ^ 2 * gdens v x)
      (g := fun x => 2 * m * (x * gdens v x)) i2 i1,
    integral_const_mul, integral_const_mul]

theorem setIntegral_Iic_add_Ioi {f : ℝ → ℝ} (hf : Integrable f) (a : ℝ) :
    (∫ x in Iic a, f x) + (∫ x in Ioi a, f x) = ∫ x, f x := by
  rw [← setIntegral_union (Iic_disjoint_Ioi le_rfl) measurableSet_Ioi hf.integrableOn
    hf.integrableOn, Iic_union_Ioi, setIntegral_univ]

/-! ### The sign, at variance `s²` -/

section Sign

variable {s : ℝ}

theorem sq_mul_gdens_zero (hs : 0 < s) : s ^ 2 * gdens (s ^ 2) 0 = s / √(2 * π) := by
  unfold gdens
  rw [show (2 * π * s ^ 2) = (2 * π) * s ^ 2 by ring, Real.sqrt_mul (by positivity),
    Real.sqrt_sq hs.le]
  simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero, exp_zero]
  have : 0 < √(2 * π) := by positivity
  field_simp

theorem two_div_sqrt (hs : 0 < s) : s * √(2 / π) = 2 * (s / √(2 * π)) := by
  rw [Real.sqrt_div' 2 pi_pos.le, Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2) π]
  have h2 := Real.mul_self_sqrt (show (0 : ℝ) ≤ 2 by norm_num)
  have : 0 < √π := Real.sqrt_pos.2 pi_pos
  have : 0 < √2 := by positivity
  field_simp
  linarith

theorem sq_div_sqrt (s : ℝ) : (s / √(2 * π)) ^ 2 = s ^ 2 / (2 * π) := by
  rw [div_pow, Real.sq_sqrt (by positivity)]

/-- **S35, half-line moments.** For variance `s²`: `E[Z; Z > 0] = s/√(2π)`,
`E[Z; Z ≤ 0] = −s/√(2π)`, `E[Z | Z > 0] = s·√(2/π)` and `E|Z| = s·√(2/π)`. -/
theorem halfLine_moments (hs : 0 < s) :
    ∫ x in Ioi 0, x * gdens (s ^ 2) x = s / √(2 * π) ∧
      ∫ x in Iic 0, x * gdens (s ^ 2) x = -(s / √(2 * π)) ∧
      (∫ x in Ioi 0, x * gdens (s ^ 2) x) / (∫ x in Ioi 0, gdens (s ^ 2) x) = s * √(2 / π) ∧
      ∫ x, |x| * gdens (s ^ 2) x = s * √(2 / π) := by
  have hv : 0 < s ^ 2 := by positivity
  have h1 : ∫ x in Ioi 0, x * gdens (s ^ 2) x = s / √(2 * π) := by
    rw [integral_Ioi_mul_gdens hv, sq_mul_gdens_zero hs]
  refine ⟨h1, ?_, ?_, ?_⟩
  · rw [integral_Iic_mul_gdens hv, sq_mul_gdens_zero hs]
  · rw [h1, integral_Ioi_gdens hv, two_div_sqrt hs]
    ring
  · have h := integral_comp_abs (f := fun t => t * gdens (s ^ 2) t)
    simp only [gdens_abs] at h
    rw [h, h1, two_div_sqrt hs]

/-- **S35, the sign.** The conditional mean of `Z` given its sign is `±s·√(2/π)`. -/
theorem sign_conditional_means (hs : 0 < s) :
    (∫ x in Ioi 0, x * gdens (s ^ 2) x) / (∫ x in Ioi 0, gdens (s ^ 2) x) = s * √(2 / π) ∧
      (∫ x in Iic 0, x * gdens (s ^ 2) x) / (∫ x in Iic 0, gdens (s ^ 2) x) =
        -(s * √(2 / π)) := by
  have hv : 0 < s ^ 2 := by positivity
  refine ⟨(halfLine_moments hs).2.2.1, ?_⟩
  rw [(halfLine_moments hs).2.1, integral_Iic_gdens hv, two_div_sqrt hs]
  ring

/-- **S35, the sign explains `2/π`.** The variance of the conditional mean is `(2/π)·s²`. -/
theorem sign_explained (hs : 0 < s) :
    (∫ x in Ioi 0, x * gdens (s ^ 2) x) ^ 2 / (∫ x in Ioi 0, gdens (s ^ 2) x) +
      (∫ x in Iic 0, x * gdens (s ^ 2) x) ^ 2 / (∫ x in Iic 0, gdens (s ^ 2) x) =
        2 / π * s ^ 2 := by
  have hv : 0 < s ^ 2 := by positivity
  rw [(halfLine_moments hs).1, (halfLine_moments hs).2.1, integral_Ioi_gdens hv,
    integral_Iic_gdens hv, neg_sq, sq_div_sqrt]
  field_simp
  ring

/-- **S35.** The mean squared error of predicting `Z` by its conditional mean given the sign is
`s²·(1 − 2/π)`. -/
theorem sign_mse (hs : 0 < s) :
    (∫ x in Ioi 0, (x - s * √(2 / π)) ^ 2 * gdens (s ^ 2) x) +
      (∫ x in Iic 0, (x - -(s * √(2 / π))) ^ 2 * gdens (s ^ 2) x) = s ^ 2 * (1 - 2 / π) := by
  have hv : 0 < s ^ 2 := by positivity
  rw [setIntegral_sq_sub hv, setIntegral_sq_sub hv, integral_Ioi_sq_mul_gdens hv,
    integral_Iic_sq_mul_gdens hv, (halfLine_moments hs).1, (halfLine_moments hs).2.1,
    integral_Ioi_gdens hv, integral_Iic_gdens hv, two_div_sqrt hs]
  linear_combination (-4) * sq_div_sqrt s

/-- **S35.** Given either sign, the conditional variance of `Z` is `s²·(1 − 2/π)`. -/
theorem sign_conditional_variance (hs : 0 < s) :
    (∫ x in Ioi 0, x ^ 2 * gdens (s ^ 2) x) / (∫ x in Ioi 0, gdens (s ^ 2) x) -
        (s * √(2 / π)) ^ 2 = s ^ 2 * (1 - 2 / π) ∧
      (∫ x in Iic 0, x ^ 2 * gdens (s ^ 2) x) / (∫ x in Iic 0, gdens (s ^ 2) x) -
        (-(s * √(2 / π))) ^ 2 = s ^ 2 * (1 - 2 / π) := by
  have hv : 0 < s ^ 2 := by positivity
  rw [integral_Ioi_sq_mul_gdens hv, integral_Iic_sq_mul_gdens hv, integral_Ioi_gdens hv,
    integral_Iic_gdens hv, neg_sq, two_div_sqrt hs, mul_pow, sq_div_sqrt]
  constructor <;> field_simp

end Sign

/-! ### A general threshold, on the standardised scale -/

theorem stdDens_pos (x : ℝ) : 0 < stdDens x := gdens_pos one_pos x

theorem stdDens_neg (x : ℝ) : stdDens (-x) = stdDens x := gdens_neg 1 x

theorem stdDens_zero : stdDens 0 = 1 / √(2 * π) := by
  simp [stdDens, gdens]

theorem integrable_stdDens : Integrable stdDens := integrable_gdens one_pos

theorem stdCdf_add (a : ℝ) : stdCdf a + ∫ x in Ioi a, stdDens x = 1 := by
  rw [stdCdf, setIntegral_Iic_add_Ioi integrable_stdDens]
  exact integral_gdens one_pos

theorem stdCdf_zero : stdCdf 0 = 1 / 2 := integral_Iic_gdens one_pos

theorem setIntegral_stdDens_pos {S : Set ℝ} {b c : ℝ} (hbc : b < c) (hS : Ioc b c ⊆ S) :
    0 < ∫ x in S, stdDens x := by
  have hcont : Continuous stdDens := continuous_gdens one_pos
  have hpos : 0 < ∫ x in b..c, stdDens x :=
    intervalIntegral.intervalIntegral_pos_of_pos_on (hcont.intervalIntegrable b c)
      (fun x _ => stdDens_pos x) hbc
  rw [intervalIntegral.integral_of_le hbc.le] at hpos
  exact hpos.trans_le (setIntegral_mono_set integrable_stdDens.integrableOn
    (Eventually.of_forall fun x => (stdDens_pos x).le) (Eventually.of_forall hS))

theorem stdCdf_pos (a : ℝ) : 0 < stdCdf a :=
  setIntegral_stdDens_pos (show a - 1 < a by linarith) fun x hx => hx.2

theorem stdCdf_lt_one (a : ℝ) : stdCdf a < 1 := by
  have h := setIntegral_stdDens_pos (show a < a + 1 by linarith) (S := Ioi a) fun x hx => hx.1
  have := stdCdf_add a
  linarith

theorem stdCdf_neg (a : ℝ) : stdCdf (-a) = 1 - stdCdf a := by
  have h := integral_comp_neg_Iic (-a) stdDens
  simp only [stdDens_neg, neg_neg] at h
  have := stdCdf_add a
  rw [stdCdf, h]
  linarith

theorem integral_Iic_mul_stdDens (a : ℝ) : ∫ x in Iic a, x * stdDens x = -stdDens a := by
  simp only [stdDens]
  rw [integral_Iic_mul_gdens one_pos, one_mul]

theorem integral_Ioi_mul_stdDens (a : ℝ) : ∫ x in Ioi a, x * stdDens x = stdDens a := by
  simp only [stdDens]
  rw [integral_Ioi_mul_gdens one_pos, one_mul]

/-- **S35, a general threshold.** The variance of the conditional mean given the cell of a
threshold at `a` is `F(a) = φ(a)²/(Φ(a)(1 − Φ(a)))`. -/
theorem threshold_explained (a : ℝ) :
    (∫ x in Iic a, x * stdDens x) ^ 2 / stdCdf a +
      (∫ x in Ioi a, x * stdDens x) ^ 2 / (∫ x in Ioi a, stdDens x) = bitFraction a := by
  have h1 := stdCdf_pos a
  have h2 : 0 < 1 - stdCdf a := sub_pos.2 (stdCdf_lt_one a)
  have hR : ∫ x in Ioi a, stdDens x = 1 - stdCdf a := by
    have := stdCdf_add a
    linarith
  rw [integral_Iic_mul_stdDens, integral_Ioi_mul_stdDens, hR, bitFraction, neg_sq]
  field_simp
  ring

/-- **S35.** The threshold at `a` leaves mean squared error `1 − F(a)`. -/
theorem threshold_mse (a : ℝ) :
    (∫ x in Iic a, (x - (-stdDens a / stdCdf a)) ^ 2 * stdDens x) +
      (∫ x in Ioi a, (x - stdDens a / (1 - stdCdf a)) ^ 2 * stdDens x) = 1 - bitFraction a := by
  have h1 := stdCdf_pos a
  have h2 : 0 < 1 - stdCdf a := sub_pos.2 (stdCdf_lt_one a)
  have hR : ∫ x in Ioi a, stdDens x = 1 - stdCdf a := by
    have := stdCdf_add a
    linarith
  have hsq : (∫ x in Iic a, x ^ 2 * gdens 1 x) + (∫ x in Ioi a, x ^ 2 * gdens 1 x) = 1 := by
    have h := setIntegral_Iic_add_Ioi (integrable_sq_mul_gdens one_pos) a
    have h0 := setIntegral_Iic_add_Ioi (integrable_sq_mul_gdens one_pos) 0
    rw [integral_Iic_sq_mul_gdens one_pos, integral_Ioi_sq_mul_gdens one_pos] at h0
    linarith
  have hL := setIntegral_sq_sub one_pos (Iic a) (-stdDens a / stdCdf a)
  have hRr := setIntegral_sq_sub one_pos (Ioi a) (stdDens a / (1 - stdCdf a))
  have hm1 := integral_Iic_mul_stdDens a
  have hm2 := integral_Ioi_mul_stdDens a
  simp only [stdDens] at hL hRr hm1 hm2 hR ⊢
  have hΦ : ∫ x in Iic a, gdens 1 x = stdCdf a := rfl
  rw [hL, hRr, hm1, hm2, hR, hΦ]
  have e1 : -2 * (-gdens 1 a / stdCdf a) * -gdens 1 a + (-gdens 1 a / stdCdf a) ^ 2 * stdCdf a =
      -(gdens 1 a ^ 2 / stdCdf a) := by
    field_simp
    ring
  have e2 : -2 * (gdens 1 a / (1 - stdCdf a)) * gdens 1 a +
      (gdens 1 a / (1 - stdCdf a)) ^ 2 * (1 - stdCdf a) = -(gdens 1 a ^ 2 / (1 - stdCdf a)) := by
    field_simp
    ring
  have hF : bitFraction a = gdens 1 a ^ 2 / stdCdf a + gdens 1 a ^ 2 / (1 - stdCdf a) := by
    simp only [bitFraction, stdDens]
    field_simp
    ring
  rw [hF]
  linear_combination hsq + e1 + e2

/-- **S35.** `F(0) = 2/π`. -/
theorem bitFraction_zero : bitFraction 0 = 2 / π := by
  rw [bitFraction, stdDens_zero, stdCdf_zero, div_pow, Real.sq_sqrt (by positivity)]
  field_simp
  ring

/-- **S35.** `F` is even. -/
theorem bitFraction_neg (a : ℝ) : bitFraction (-a) = bitFraction a := by
  rw [bitFraction, bitFraction, stdDens_neg, stdCdf_neg]
  ring

theorem stdDens_antitoneOn {x y : ℝ} (hx : 0 ≤ x) (hxy : x ≤ y) : stdDens y ≤ stdDens x := by
  simp only [stdDens, gdens]
  refine div_le_div_of_nonneg_right (exp_le_exp.2 ?_) (Real.sqrt_nonneg _)
  have : x ^ 2 ≤ y ^ 2 := by nlinarith
  norm_num
  linarith

/-- For `a ≥ 0`, `1 − Φ(a) ≥ φ(a + 1)`. -/
theorem stdDens_succ_le_tail {a : ℝ} (ha : 0 ≤ a) : stdDens (a + 1) ≤ 1 - stdCdf a := by
  have hcont : Continuous stdDens := continuous_gdens one_pos
  have hint : ∫ x in a..a + 1, stdDens (a + 1) ≤ ∫ x in a..a + 1, stdDens x :=
    intervalIntegral.integral_mono_on (by linarith) intervalIntegrable_const
      (hcont.intervalIntegrable _ _) fun x hx => stdDens_antitoneOn (ha.trans hx.1) hx.2
  rw [intervalIntegral.integral_const, intervalIntegral.integral_of_le (by linarith),
    smul_eq_mul, show a + 1 - a = 1 by ring, one_mul] at hint
  have hsub := setIntegral_mono_set (s := Ioc a (a + 1)) (t := Ioi a)
    integrable_stdDens.integrableOn (Eventually.of_forall fun x => (stdDens_pos x).le)
    (Eventually.of_forall fun x hx => hx.1)
  have := stdCdf_add a
  linarith

theorem stdDens_sq_div (a : ℝ) :
    stdDens a ^ 2 / stdDens (a + 1) = exp (-(1 / 2) * (a - 1) ^ 2 + 1) / √(2 * π) := by
  simp only [stdDens, gdens, mul_one]
  have hE : exp (-(1 / 2) * a ^ 2) ^ 2 =
      exp (-(1 / 2) * (a + 1) ^ 2) * exp (-(1 / 2) * (a - 1) ^ 2 + 1) := by
    rw [← exp_nat_mul, ← exp_add]
    congr 1
    push_cast
    ring
  have hr : 0 < √(2 * π) := by positivity
  have he := exp_pos (-(1 / 2) * (a + 1) ^ 2)
  rw [div_pow, hE]
  field_simp

/-- **S35.** `F(a) → 0` as `a → ∞`. -/
theorem tendsto_bitFraction_atTop : Tendsto bitFraction atTop (𝓝 0) := by
  have hq : Tendsto (fun a : ℝ => -(1 / 2) * (a - 1) ^ 2 + 1) atTop atBot := by
    have h1 : Tendsto (fun a : ℝ => (a - 1) ^ 2) atTop atTop :=
      (tendsto_pow_atTop (by norm_num)).comp (tendsto_atTop_add_const_right _ (-1) tendsto_id
        |>.congr fun a => by simp [sub_eq_add_neg])
    exact tendsto_atBot_add_const_right _ 1 (h1.const_mul_atTop_of_neg (by norm_num))
  have hbound : Tendsto (fun a : ℝ => 2 * (exp (-(1 / 2) * (a - 1) ^ 2 + 1) / √(2 * π))) atTop
      (𝓝 0) := by
    have := ((tendsto_exp_atBot.comp hq).div_const (√(2 * π))).const_mul 2
    simpa using this
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hbound
    (Eventually.of_forall fun a => ?_) ?_
  · exact div_nonneg (sq_nonneg _) (mul_nonneg (stdCdf_pos a).le (sub_pos.2 (stdCdf_lt_one a)).le)
  · filter_upwards [eventually_ge_atTop 0] with a ha
    have hΦ : 1 / 2 ≤ stdCdf a := by
      rw [← stdCdf_zero]
      exact setIntegral_mono_set integrable_stdDens.integrableOn
        (Eventually.of_forall fun x => (stdDens_pos x).le)
        (Eventually.of_forall fun x hx => (show x ≤ a from le_trans hx ha))
    have htail := stdDens_succ_le_tail ha
    have hsucc := stdDens_pos (a + 1)
    have hprod : 1 / 2 * stdDens (a + 1) ≤ stdCdf a * (1 - stdCdf a) :=
      mul_le_mul hΦ htail hsucc.le (stdCdf_pos a).le
    calc bitFraction a = stdDens a ^ 2 / (stdCdf a * (1 - stdCdf a)) := rfl
      _ ≤ stdDens a ^ 2 / (1 / 2 * stdDens (a + 1)) :=
          div_le_div_of_nonneg_left (sq_nonneg _) (by positivity) hprod
      _ = 2 * (stdDens a ^ 2 / stdDens (a + 1)) := by field_simp
      _ = 2 * (exp (-(1 / 2) * (a - 1) ^ 2 + 1) / √(2 * π)) := by rw [stdDens_sq_div]

/-- **S35.** `F(a) → 0` as `a → −∞`. -/
theorem tendsto_bitFraction_atBot : Tendsto bitFraction atBot (𝓝 0) := by
  have := tendsto_bitFraction_atTop.comp tendsto_neg_atBot_atTop
  refine this.congr fun a => ?_
  simp [bitFraction_neg]

/-- **S35, several cells.** The moment of the cell between thresholds `a ≤ b` is `φ(a) − φ(b)`;
with the half-line moments `±φ`, the fraction explained by thresholds `a₁ < ⋯ < a_{m−1}` is the
sum over cells of `(φ(a_{i−1}) − φ(a_i))²/(Φ(a_i) − Φ(a_{i−1}))`. -/
theorem cell_moment {a b : ℝ} (hab : a ≤ b) :
    ∫ x in Ioc a b, x * stdDens x = stdDens a - stdDens b := by
  have hd : ∀ x, HasDerivAt (fun y => -stdDens y) (x * stdDens x) x := fun x => by
    refine ((hasDerivAt_gdens one_pos x).neg).congr_deriv ?_
    simp [stdDens]
  rw [← intervalIntegral.integral_of_le hab, intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun x _ => hd x) (integrable_mul_gdens one_pos).intervalIntegrable]
  ring

/-! ### The filter update, in `ScalarKalman`'s symbols -/

/-- **S35, the update's mean.** With the innovation's conditional mean `±√(Π + r)·√(2/π)` and the
regression coefficient `Π/(Π + r)`, the state's mean moves by `±√(2/π)·Π/√(Π + r)`. -/
theorem bit_mean_gain {pv r : ℝ} (hpv : 0 < pv) (hr : 0 < r) :
    pv / (pv + r) * (√(pv + r) * √(2 / π)) = √(2 / π) * pv / √(pv + r) := by
  have hs : 0 < √(pv + r) := Real.sqrt_pos.2 (by linarith)
  have h2 := Real.sq_sqrt (show 0 ≤ pv + r by linarith)
  set t := √(pv + r)
  rw [← h2]
  field_simp

/-- **S35, the update's variance.** `Π − Π²/(Π + r) + (Π/(Π + r))²·(Π + r)·(1 − F) =
Π − F·Π²/(Π + r)`: with `F = 2/π` (the sign) for either value of the bit, and with `F = F(a)` in
expectation for a threshold `a` standard deviations off centre. -/
theorem bit_conditional_variance {pv r : ℝ} (hpvr : pv + r ≠ 0) (F : ℝ) :
    pv - pv ^ 2 / (pv + r) + (pv / (pv + r)) ^ 2 * (pv + r) * (1 - F) =
      pv - F * pv ^ 2 / (pv + r) := by
  field_simp
  ring

/-- **S35.** Against `filtVar`, the bit buys `2/π` of the variance reduction. -/
theorem bit_buys_reduction {pv r : ℝ} (hpv : 0 < pv) (hr : 0 < r) :
    pv - (pv - 2 / π * pv ^ 2 / (pv + r)) = 2 / π * (pv - filtVar pv r) := by
  rw [filtVar_eq hr hpv]
  have : 0 < pv + r := by linarith
  field_simp
  ring

/-- **S35, check value on S27's witness.** `Π = r = 2`: one bit leaves `2 − 2/π ∈ (1.3633, 1.3634)`,
the full observation leaves `filtVar 2 2 = 1`. -/
theorem bit_check :
    (2 : ℝ) - 2 / π * 2 ^ 2 / (2 + 2) = 2 - 2 / π ∧ (1.3633 : ℝ) < 2 - 2 / π ∧
      2 - 2 / π < (1.3634 : ℝ) ∧ filtVar 2 2 = 1 := by
  have h1 := pi_gt_d6
  have h2 := pi_lt_d6
  refine ⟨by ring, ?_, ?_, coef_witness.2.1⟩
  · rw [show (1.3633 : ℝ) < 2 - 2 / π ↔ 2 / π < 2 - 1.3633 by constructor <;> intro h <;> linarith,
      div_lt_iff₀ pi_pos]
    nlinarith
  · rw [show 2 - 2 / π < (1.3634 : ℝ) ↔ 2 - 1.3634 < 2 / π by constructor <;> intro h <;> linarith,
      lt_div_iff₀ pi_pos]
    nlinarith

/-! ### The bit's posterior is not Gaussian -/

/-- **S35, scope of exactness.** Given `Z > 0`, a standard `Z` has third central moment
`√(2/π)·(4/π − 1) ≠ 0`, so it is not Gaussian, and repeating the one-step update is an
approximation. -/
theorem sign_third_moment :
    (∫ x in Ioi 0, (x - √(2 / π)) ^ 3 * stdDens x) / (1 / 2) = √(2 / π) * (4 / π - 1) ∧
      √(2 / π) * (4 / π - 1) ≠ 0 := by
  have hm := two_div_sqrt (s := 1) one_pos
  rw [one_mul] at hm
  have hφ0 : gdens 1 0 = 1 / √(2 * π) := by simp [gdens]
  have e : (fun x => (x - √(2 / π)) ^ 3 * stdDens x) = fun x =>
      ((x ^ 3 * gdens 1 x - 3 * √(2 / π) * (x ^ 2 * gdens 1 x)) +
        3 * √(2 / π) ^ 2 * (x * gdens 1 x)) - √(2 / π) ^ 3 * gdens 1 x := by
    funext x
    simp only [stdDens]
    ring
  have i3 := (integrable_cube_mul_gdens (v := 1) one_pos).integrableOn (s := Ioi 0)
  have i2 := (integrable_sq_mul_gdens (v := 1) one_pos).integrableOn (s := Ioi 0)
  have i1 := (integrable_mul_gdens (v := 1) one_pos).integrableOn (s := Ioi 0)
  have i0 := (integrable_gdens (v := 1) one_pos).integrableOn (s := Ioi 0)
  have hpi4 : π < 4 := by linarith [pi_lt_d2]
  constructor
  · have i2' := i2.const_mul (3 * √(2 / π))
    have i1' := i1.const_mul (3 * √(2 / π) ^ 2)
    have i0' := i0.const_mul (√(2 / π) ^ 3)
    rw [e, integral_sub (μ := volume.restrict (Ioi 0))
        (f := fun x => x ^ 3 * gdens 1 x - 3 * √(2 / π) * (x ^ 2 * gdens 1 x) +
        3 * √(2 / π) ^ 2 * (x * gdens 1 x)) (g := fun x => √(2 / π) ^ 3 * gdens 1 x)
        (Integrable.congr ((i3.sub i2').add i1') (Eventually.of_forall fun _ => rfl)) i0',
      integral_add (μ := volume.restrict (Ioi 0))
        (f := fun x => x ^ 3 * gdens 1 x - 3 * √(2 / π) * (x ^ 2 * gdens 1 x))
        (g := fun x => 3 * √(2 / π) ^ 2 * (x * gdens 1 x))
        (Integrable.congr (i3.sub i2') (Eventually.of_forall fun _ => rfl)) i1',
      integral_sub (μ := volume.restrict (Ioi 0)) (f := fun x => x ^ 3 * gdens 1 x)
        (g := fun x => 3 * √(2 / π) * (x ^ 2 * gdens 1 x)) i3 i2',
      integral_const_mul, integral_const_mul, integral_const_mul,
      integral_Ioi_cube_mul_gdens one_pos, integral_Ioi_sq_mul_gdens one_pos,
      integral_Ioi_mul_gdens one_pos, integral_Ioi_gdens one_pos, hφ0]
    have hs2 : √(2 / π) ^ 2 = 2 / π := Real.sq_sqrt (by positivity)
    have hc : 1 / √(2 * π) = √(2 / π) / 2 := by
      have := hm
      linarith [show 1 / √(2 * π) = 1 / √(2 * π) from rfl, this]
    rw [hc]
    have hs3 : √(2 / π) ^ 3 = √(2 / π) * (2 / π) := by rw [pow_succ, hs2, mul_comm]
    rw [hs3, hs2]
    field_simp
    ring
  · have : 0 < √(2 / π) := Real.sqrt_pos.2 (by positivity)
    have : 0 < 4 / π - 1 := by rw [sub_pos, one_lt_div pi_pos]; exact hpi4
    positivity

/-! ### Witnesses -/

/-- The hypotheses of the sign statements hold at `s = 1`. -/
theorem sign_witness : (∫ x in Ioi 0, x * gdens (1 ^ 2) x) / (∫ x in Ioi 0, gdens (1 ^ 2) x) =
    1 * √(2 / π) := (halfLine_moments one_pos).2.2.1

theorem bit_conditional_variance_witness :
    (2 : ℝ) - 2 ^ 2 / (2 + 2) + (2 / (2 + 2)) ^ 2 * (2 + 2) * (1 - 2 / π) =
      2 - 2 / π * 2 ^ 2 / (2 + 2) :=
  bit_conditional_variance (by norm_num) _

#print axioms integral_Ioi_mul_gdens
#print axioms integral_Iic_mul_gdens
#print axioms halfLine_moments
#print axioms sign_conditional_means
#print axioms sign_explained
#print axioms sign_mse
#print axioms sign_conditional_variance
#print axioms threshold_explained
#print axioms threshold_mse
#print axioms bitFraction_zero
#print axioms bitFraction_neg
#print axioms tendsto_bitFraction_atTop
#print axioms tendsto_bitFraction_atBot
#print axioms cell_moment
#print axioms bit_mean_gain
#print axioms bit_conditional_variance
#print axioms bit_buys_reduction
#print axioms bit_check
#print axioms sign_third_moment
#print axioms sign_witness
#print axioms bit_conditional_variance_witness

end HiddenState
