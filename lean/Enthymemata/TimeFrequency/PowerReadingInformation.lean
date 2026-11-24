import Mathlib.Probability.Distributions.Exponential
import Mathlib.Analysis.Complex.RealDeriv
import Mathlib.Analysis.SpecialFunctions.Gamma.Deriv
import Mathlib.NumberTheory.Harmonic.GammaDeriv
import Mathlib.Analysis.Calculus.Deriv.Shift
import Mathlib.NumberTheory.ZetaValues
import Mathlib.Analysis.PSeries
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.MeasureTheory.Integral.DominatedConvergence
import Mathlib.MeasureTheory.Function.JacobianOneDim
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Analysis.SpecialFunctions.Gamma.BohrMollerup
import Mathlib.Analysis.Real.Pi.Bounds

/-!
# Information about log-power in one reading (speech-hearing slice 2)

`G` has the gamma law of shape `M > 0` and rate one (`gammaLaw M`, Mathlib's `gammaMeasure M 1`;
at `M = 1` it is Mathlib's unit exponential `expMeasure 1`). The reading is `T = vG`, `ρ = log v`,
and the log-likelihood is `ℓ(ρ) = −Mρ − T e^{−ρ}`. The probability space is `(ℝ, gammaLaw M)` with
`G` the identity.

* Part 1: `score_at_truth`, `score_mean`, `score_var`, `curvature_mean`: the score is `G − M`, with
  mean `0` and variance `M`, and the expected curvature is `M`, none depending on `v`.
* Part 2: `log_reading`, `log_estimate_unbiased`, `log_estimate_var`, `log_cov`, `log_var_gt`:
  `log T − E[log G]` is unbiased for `ρ` with variance `Var(log G)`, free of `v`;
  `E[G log G] − M·E[log G] = 1`; hence `Var(log G) > 1/M`. `unit_moments` gives `E[log G] = −γ`
  and `E[G log G] = 1 − γ` at `M = 1`.
* Part 3: `unit_log_var`: `Var(log G) = π²/6` at `M = 1`, through `doubling` (2·Var is the double
  integral of `e^{−x−y}(log x − log y)²`), `double_eq_ratio` (it is `∫₀^∞ log²r/(1 + r)² dr`),
  `ratio_fold` (twice the integral of `u²e^{−u}/(1 + e^{−u})²`) and `series_value` (that is `π²/6`);
  `unit_log_sq_integral` gives `∫₀^∞ e^{−x} log² x dx = γ² + π²/6`, and `unit_efficiency` the
  efficiency `6/π² < 1`.

The gamma integrals are carried by `Real.Gamma_eq_integral`, `Real.GammaIntegral_convergent`,
`Real.Gamma_add_one` and the derivative of the complex Gamma integral
(`Complex.hasDerivAt_GammaIntegral`), with `Real.hasDerivAt_Gamma_one` for `Γ′(1) = −γ`.
-/

open MeasureTheory ProbabilityTheory Real Set Filter Topology

namespace TimeFrequency.PowerReadingInformation

noncomputable section

/-! ### The gamma law and its weight -/

/-- The law of `G`: gamma with shape `M` and rate one. -/
abbrev gammaLaw (M : ℝ) : Measure ℝ := gammaMeasure M 1

theorem gammaLaw_prob {M : ℝ} (hM : 0 < M) : IsProbabilityMeasure (gammaLaw M) :=
  isProbabilityMeasure_gammaMeasure hM one_pos

/-- At one channel `G` is Mathlib's unit exponential. -/
theorem gammaLaw_one : gammaLaw 1 = expMeasure 1 := rfl

/-- The gamma weight `x^{s−1} e^{−x}`. -/
def weight (s x : ℝ) : ℝ := x ^ (s - 1) * exp (-x)

theorem weight_nonneg (s : ℝ) {x : ℝ} (hx : 0 ≤ x) : 0 ≤ weight s x :=
  mul_nonneg (rpow_nonneg hx _) (exp_pos _).le

theorem weight_mul_rpow (s : ℝ) {x : ℝ} (hx : 0 < x) (a : ℝ) :
    weight s x * x ^ a = weight (s + a) x := by
  rw [weight, weight, show s + a - 1 = (s - 1) + a by ring, rpow_add hx]
  ring

theorem weight_mul_pow (s : ℝ) {x : ℝ} (hx : 0 < x) (k : ℕ) :
    weight s x * x ^ k = weight (s + k) x := by
  rw [← weight_mul_rpow s hx, rpow_natCast]

theorem measurable_weight (s : ℝ) : Measurable (weight s) := by
  unfold weight
  exact (measurable_id.pow_const _).mul (measurable_exp.comp measurable_neg)

theorem weight_integrableOn {s : ℝ} (hs : 0 < s) : IntegrableOn (weight s) (Ioi 0) :=
  (GammaIntegral_convergent hs).congr_fun (fun x _ => by rw [weight, mul_comm]) measurableSet_Ioi

theorem integral_weight {s : ℝ} (hs : 0 < s) : ∫ x in Ioi 0, weight s x = Gamma s := by
  rw [Gamma_eq_integral hs]
  exact setIntegral_congr_fun measurableSet_Ioi fun x _ => by rw [weight, mul_comm]

theorem pdf_eq {M x : ℝ} (hx : 0 < x) : gammaPDFReal M 1 x = weight M x / Gamma M := by
  rw [gammaPDFReal, if_pos hx.le, weight, one_rpow, one_mul]
  ring

theorem pdf_measurable (M : ℝ) : Measurable (gammaPDF M 1) :=
  (measurable_gammaPDFReal M 1).ennreal_ofReal

theorem pdf_lt_top (M : ℝ) : ∀ᵐ x ∂(volume : Measure ℝ), gammaPDF M 1 x < ⊤ :=
  ae_of_all _ fun _ => ENNReal.ofReal_lt_top

/-- **Expectations under the gamma law** are weighted integrals over `x > 0`. -/
theorem integral_gammaLaw {M : ℝ} (hM : 0 < M) (g : ℝ → ℝ) :
    ∫ x, g x ∂gammaLaw M = (∫ x in Ioi 0, weight M x * g x) / Gamma M := by
  change ∫ x, g x ∂(volume.withDensity (gammaPDF M 1)) = _
  rw [integral_withDensity_eq_integral_toReal_smul (pdf_measurable M) (pdf_lt_top M)]
  have h1 : ∀ x, (gammaPDF M 1 x).toReal • g x = gammaPDFReal M 1 x * g x := fun x => by
    rw [gammaPDF, ENNReal.toReal_ofReal (gammaPDFReal_nonneg hM one_pos x), smul_eq_mul]
  simp_rw [h1]
  rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := Ici 0) fun x hx => by
      rw [gammaPDFReal, if_neg (by simpa using hx), zero_mul],
    integral_Ici_eq_integral_Ioi, ← integral_div]
  refine setIntegral_congr_fun measurableSet_Ioi fun x hx => ?_
  change gammaPDFReal M 1 x * g x = weight M x * g x / Gamma M
  rw [pdf_eq hx]
  ring

/-- **Integrability under the gamma law** from integrability of the weighted function. -/
theorem integrable_gammaLaw {M : ℝ} (hM : 0 < M) {g : ℝ → ℝ}
    (hg : IntegrableOn (fun x => weight M x * g x) (Ioi 0)) : Integrable g (gammaLaw M) := by
  change Integrable g (volume.withDensity (gammaPDF M 1))
  rw [integrable_withDensity_iff_integrable_smul' (pdf_measurable M) (pdf_lt_top M)]
  have hIoi : IntegrableOn (fun x => (gammaPDF M 1 x).toReal • g x) (Ioi 0) :=
    IntegrableOn.congr_fun (hg.div_const (Gamma M)) (fun x hx => by
      change weight M x * g x / Gamma M = (gammaPDF M 1 x).toReal • g x
      rw [gammaPDF, ENNReal.toReal_ofReal (gammaPDFReal_nonneg hM one_pos x), smul_eq_mul,
        pdf_eq hx]
      ring) measurableSet_Ioi
  have hIci : IntegrableOn (fun x => (gammaPDF M 1 x).toReal • g x) (Ici 0) :=
    Iff.mpr integrableOn_Ici_iff_integrableOn_Ioi hIoi
  exact hIci.integrable_of_forall_notMem_eq_zero fun x hx => by
    change (gammaPDF M 1 x).toReal • g x = 0
    rw [gammaPDF, gammaPDFReal, if_neg (by simpa using hx), ENNReal.ofReal_zero,
      ENNReal.toReal_zero, zero_smul]

/-! ### Moments of `G` -/

theorem integral_weight_mul_pow {M : ℝ} (hM : 0 < M) (k : ℕ) :
    ∫ x in Ioi 0, weight M x * x ^ k = Gamma (M + k) := by
  rw [← integral_weight (by have := k.cast_nonneg (α := ℝ); linarith : 0 < M + k)]
  exact setIntegral_congr_fun measurableSet_Ioi fun x hx => weight_mul_pow M hx k

theorem integrableOn_weight_mul_pow {M : ℝ} (hM : 0 < M) (k : ℕ) :
    IntegrableOn (fun x => weight M x * x ^ k) (Ioi 0) :=
  (weight_integrableOn (by have := k.cast_nonneg (α := ℝ); linarith : 0 < M + k)).congr_fun
    (fun x hx => (weight_mul_pow M hx k).symm) measurableSet_Ioi

theorem integrable_pow {M : ℝ} (hM : 0 < M) (k : ℕ) : Integrable (fun x => x ^ k) (gammaLaw M) :=
  integrable_gammaLaw hM (integrableOn_weight_mul_pow hM k)

/-- `E[Gᵏ] = Γ(M + k)/Γ(M)`. -/
theorem moment {M : ℝ} (hM : 0 < M) (k : ℕ) :
    ∫ x, x ^ k ∂gammaLaw M = Gamma (M + k) / Gamma M := by
  rw [integral_gammaLaw hM, integral_weight_mul_pow hM]

theorem Gamma_succ {M : ℝ} (hM : 0 < M) : Gamma (M + 1) = M * Gamma M := Gamma_add_one hM.ne'

theorem Gamma_succ_succ {M : ℝ} (hM : 0 < M) : Gamma (M + 2) = (M + 1) * (M * Gamma M) := by
  rw [show M + 2 = (M + 1) + 1 by ring, Gamma_add_one (by linarith), Gamma_succ hM]

/-! ### Part 1: score and information -/

/-- At the true `ρ = log v` the reading `T = vG` gives `T e^{−ρ} = G`. -/
theorem reading_at_truth {v : ℝ} (hv : 0 < v) (x : ℝ) : v * x * exp (-log v) = x := by
  rw [exp_neg, exp_log hv]
  field_simp

/-- **The score and its derivative at the true `ρ`.** For the reading `T = vx`, the derivative of
`ℓ(r) = −Mr − T e^{−r}` at `r = log v` is `x − M`, and the derivative of the score there is `−x`. -/
theorem score_at_truth (M : ℝ) {v : ℝ} (hv : 0 < v) (x : ℝ) :
    HasDerivAt (fun r => -M * r - v * x * exp (-r)) (x - M) (log v) ∧
      HasDerivAt (fun r => v * x * exp (-r) - M) (-x) (log v) := by
  have he := (hasDerivAt_neg (log v)).exp
  constructor
  · refine (((hasDerivAt_id' (log v)).const_mul (-M)).sub (he.const_mul (v * x))).congr_deriv ?_
    linear_combination reading_at_truth hv x
  · refine ((he.const_mul (v * x)).sub_const M).congr_deriv ?_
    linear_combination (-1 : ℝ) * reading_at_truth hv x

theorem mean_G {M : ℝ} (hM : 0 < M) : ∫ x, x ∂gammaLaw M = M := by
  have h := moment hM 1
  simp only [pow_one, Nat.cast_one] at h
  rw [h, Gamma_succ hM, mul_div_assoc, div_self (Gamma_pos_of_pos hM).ne', mul_one]

/-- **The score has mean zero.** -/
theorem score_mean {M : ℝ} (hM : 0 < M) : ∫ x, (x - M) ∂gammaLaw M = 0 := by
  haveI := gammaLaw_prob hM
  have h1 : Integrable (fun x : ℝ => x) (gammaLaw M) := by simpa using integrable_pow hM 1
  rw [integral_sub h1 (integrable_const M), mean_G hM]
  simp

/-- **The score has variance `M`.** -/
theorem score_var {M : ℝ} (hM : 0 < M) : ∫ x, (x - M) ^ 2 ∂gammaLaw M = M := by
  haveI := gammaLaw_prob hM
  have hA : Integrable (fun x : ℝ => x ^ 2 - 2 * M * x ^ 1) (gammaLaw M) :=
    (integrable_pow hM 2).sub ((integrable_pow hM 1).const_mul _)
  have e : (fun x : ℝ => (x - M) ^ 2) = fun x => (x ^ 2 - 2 * M * x ^ 1) + M ^ 2 :=
    funext fun x => by ring
  have hc : ∫ _ : ℝ, M ^ 2 ∂gammaLaw M = M ^ 2 := by simp
  rw [e, integral_add hA (integrable_const _),
    integral_sub (integrable_pow hM 2) ((integrable_pow hM 1).const_mul _), integral_const_mul,
    moment hM 2, moment hM 1, hc]
  push_cast
  rw [Gamma_succ_succ hM, Gamma_succ hM]
  have hG := (Gamma_pos_of_pos hM).ne'
  field_simp
  ring

/-- **The expected curvature is `M`.** `E[T e^{−ρ}] = E[G] = M`, whatever `v`. -/
theorem curvature_mean {M v : ℝ} (hM : 0 < M) (hv : 0 < v) :
    ∫ x, v * x * exp (-log v) ∂gammaLaw M = M := by
  simp_rw [reading_at_truth hv]
  exact mean_G hM

/-! ### The logarithm under the gamma law -/

theorem abs_log_le {x : ℝ} (hx : 0 < x) {ε : ℝ} (hε : 0 < ε) :
    |log x| ≤ (x ^ ε + x ^ (-ε)) / ε := by
  have hp : 0 ≤ x ^ ε := rpow_nonneg hx.le ε
  have hn : 0 ≤ x ^ (-ε) := rpow_nonneg hx.le (-ε)
  rcases le_or_gt 1 x with h1 | h1
  · rw [abs_of_nonneg (log_nonneg h1)]
    have h := log_le_rpow_div hx.le hε
    have h' : x ^ ε / ε ≤ (x ^ ε + x ^ (-ε)) / ε := div_le_div_of_nonneg_right (by linarith) hε.le
    linarith
  · rw [abs_of_neg (log_neg hx h1), ← log_inv]
    have h := log_le_rpow_div (inv_nonneg.2 hx.le) hε
    rw [inv_rpow hx.le, ← rpow_neg hx.le] at h
    have h' : x ^ (-ε) / ε ≤ (x ^ ε + x ^ (-ε)) / ε :=
      div_le_div_of_nonneg_right (by linarith) hε.le
    linarith

theorem measurable_weight_mul {s : ℝ} {g : ℝ → ℝ} (hg : Measurable g) :
    AEStronglyMeasurable (fun x => weight s x * g x) (volume.restrict (Ioi 0)) :=
  ((measurable_weight s).mul hg).aestronglyMeasurable

theorem log_integrableOn {s : ℝ} (hs : 0 < s) :
    IntegrableOn (fun x => weight s x * log x) (Ioi 0) := by
  have hε : 0 < s / 2 := by linarith
  have hb : IntegrableOn (fun x => (weight (s + s / 2) x + weight (s + -(s / 2)) x) / (s / 2))
      (Ioi 0) :=
    ((weight_integrableOn (by linarith)).add (weight_integrableOn (by linarith))).div_const _
  refine hb.mono' (measurable_weight_mul measurable_log) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
  rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (weight_nonneg s hx.le)]
  calc weight s x * |log x| ≤ weight s x * ((x ^ (s / 2) + x ^ (-(s / 2))) / (s / 2)) :=
        mul_le_mul_of_nonneg_left (abs_log_le hx hε) (weight_nonneg s hx.le)
    _ = (weight s x * x ^ (s / 2) + weight s x * x ^ (-(s / 2))) / (s / 2) := by ring
    _ = _ := by rw [weight_mul_rpow s hx, weight_mul_rpow s hx]

theorem log_sq_integrableOn {s : ℝ} (hs : 0 < s) :
    IntegrableOn (fun x => weight s x * log x ^ 2) (Ioi 0) := by
  have hε : 0 < s / 4 := by linarith
  have hb : IntegrableOn (fun x => 2 * (weight (s + s / 4 + s / 4) x +
      weight (s + -(s / 4) + -(s / 4)) x) / (s / 4) ^ 2) (Ioi 0) :=
    (((weight_integrableOn (by linarith)).add
      (weight_integrableOn (by linarith))).const_mul 2).div_const _
  refine hb.mono' (measurable_weight_mul (measurable_log.pow_const 2)) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
  have hw := weight_nonneg s hx.le
  have ha := abs_log_le hx hε
  have hp : 0 ≤ x ^ (s / 4) := rpow_nonneg hx.le _
  have hn : 0 ≤ x ^ (-(s / 4)) := rpow_nonneg hx.le _
  rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg hw, abs_pow]
  have hsq : |log x| ^ 2 ≤ 2 * (x ^ (s / 4) * x ^ (s / 4) + x ^ (-(s / 4)) * x ^ (-(s / 4))) /
      (s / 4) ^ 2 := by
    have h1 : |log x| ^ 2 ≤ ((x ^ (s / 4) + x ^ (-(s / 4))) / (s / 4)) ^ 2 :=
      pow_le_pow_left₀ (abs_nonneg _) ha 2
    have h2 : ((x ^ (s / 4) + x ^ (-(s / 4))) / (s / 4)) ^ 2 ≤
        2 * (x ^ (s / 4) * x ^ (s / 4) + x ^ (-(s / 4)) * x ^ (-(s / 4))) / (s / 4) ^ 2 := by
      rw [div_pow]
      exact div_le_div_of_nonneg_right
        (by nlinarith [sq_nonneg (x ^ (s / 4) - x ^ (-(s / 4)))]) (by positivity)
    linarith
  calc weight s x * |log x| ^ 2
      ≤ weight s x * (2 * (x ^ (s / 4) * x ^ (s / 4) + x ^ (-(s / 4)) * x ^ (-(s / 4))) /
          (s / 4) ^ 2) := mul_le_mul_of_nonneg_left hsq hw
    _ = 2 * (weight s x * x ^ (s / 4) * x ^ (s / 4) +
          weight s x * x ^ (-(s / 4)) * x ^ (-(s / 4))) / (s / 4) ^ 2 := by ring
    _ = _ := by
      rw [weight_mul_rpow s hx, weight_mul_rpow _ hx, weight_mul_rpow s hx, weight_mul_rpow _ hx]

theorem integrable_log {M : ℝ} (hM : 0 < M) : Integrable log (gammaLaw M) :=
  integrable_gammaLaw hM (log_integrableOn hM)

theorem integrable_log_sq {M : ℝ} (hM : 0 < M) :
    Integrable (fun x => log x ^ 2) (gammaLaw M) :=
  integrable_gammaLaw hM (log_sq_integrableOn hM)

theorem integrable_mul_log {M : ℝ} (hM : 0 < M) :
    Integrable (fun x => x * log x) (gammaLaw M) := by
  refine integrable_gammaLaw hM ((log_integrableOn (by linarith : 0 < M + 1)).congr_fun
    (fun x hx => ?_) measurableSet_Ioi)
  change weight (M + 1) x * log x = weight M x * (x * log x)
  have h := weight_mul_pow M hx 1
  rw [pow_one, Nat.cast_one] at h
  rw [← mul_assoc, h]

/-- **`Γ′(s) = ∫ x^{s−1} e^{−x} log x`** for `s > 0`, from the complex Gamma integral. -/
theorem hasDerivAt_Gamma_integral {s : ℝ} (hs : 0 < s) :
    HasDerivAt Gamma (∫ x in Ioi 0, weight s x * log x) s := by
  have hc := Complex.hasDerivAt_GammaIntegral (s := (s : ℂ)) (by simpa using hs)
  have hfun : Gamma =ᶠ[𝓝 s] fun x : ℝ => (Complex.GammaIntegral (x : ℂ)).re := by
    filter_upwards [Ioi_mem_nhds hs] with x hx
    rw [← Complex.Gamma_eq_integral (by simpa using hx), Complex.Gamma_ofReal,
      Complex.ofReal_re]
  refine (hc.real_of_complex.congr_of_eventuallyEq hfun).congr_deriv ?_
  rw [← Complex.ofReal_re (∫ x in Ioi 0, weight s x * log x), ← integral_complex_ofReal]
  congr 1
  refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
  show (t : ℂ) ^ ((s : ℂ) - 1) * ((Real.log t : ℂ) * (Real.exp (-t) : ℂ)) =
    ((weight s t * log t : ℝ) : ℂ)
  rw [weight, Complex.ofReal_mul, Complex.ofReal_mul, Complex.ofReal_cpow (le_of_lt ht)]
  push_cast
  ring

/-- **`Γ′(M + 1) = Γ(M) + M Γ′(M)`.** -/
theorem deriv_Gamma_succ {M : ℝ} (hM : 0 < M) :
    deriv Gamma (M + 1) = Gamma M + M * deriv Gamma M := by
  have h1 : HasDerivAt (fun s => Gamma (s + 1)) (deriv Gamma (M + 1)) M :=
    HasDerivAt.comp_add_const M 1
      (hasDerivAt_Gamma_integral (by linarith)).differentiableAt.hasDerivAt
  have h2 : HasDerivAt (fun s => s * Gamma s) (1 * Gamma M + M * deriv Gamma M) M :=
    (hasDerivAt_id' M).mul (hasDerivAt_Gamma_integral hM).differentiableAt.hasDerivAt
  have heq : (fun s => Gamma (s + 1)) =ᶠ[𝓝 M] fun s => s * Gamma s := by
    filter_upwards [Ioi_mem_nhds hM] with s hs
    exact Gamma_add_one (mem_Ioi.1 hs).ne'
  have := h1.unique (h2.congr_of_eventuallyEq heq)
  linarith

/-- The digamma value `ψ(M) = Γ′(M)/Γ(M)`. -/
def psi (M : ℝ) : ℝ := deriv Gamma M / Gamma M

/-- `E[log G] = Γ′(M)/Γ(M)`. -/
theorem mean_log {M : ℝ} (hM : 0 < M) : ∫ x, log x ∂gammaLaw M = psi M := by
  rw [integral_gammaLaw hM, psi, (hasDerivAt_Gamma_integral hM).deriv]

theorem integral_weight_log {M : ℝ} (hM : 0 < M) :
    ∫ x in Ioi 0, weight M x * log x = psi M * Gamma M := by
  rw [psi, ← (hasDerivAt_Gamma_integral hM).deriv, div_mul_cancel₀ _ (Gamma_pos_of_pos hM).ne']

/-- `E[G log G] = Γ′(M + 1)/Γ(M)`. -/
theorem mean_mul_log {M : ℝ} (hM : 0 < M) :
    ∫ x, x * log x ∂gammaLaw M = deriv Gamma (M + 1) / Gamma M := by
  rw [integral_gammaLaw hM, (hasDerivAt_Gamma_integral (by linarith : 0 < M + 1)).deriv]
  congr 1
  refine setIntegral_congr_fun measurableSet_Ioi fun x hx => ?_
  show weight M x * (x * log x) = weight (M + 1) x * log x
  have h := weight_mul_pow M hx 1
  rw [pow_one, Nat.cast_one] at h
  rw [← mul_assoc, h]

/-! ### Part 2: the logarithm of the reading -/

theorem log_reading {v x : ℝ} (hv : 0 < v) (hx : 0 < x) : log (v * x) = log v + log x :=
  log_mul hv.ne' hx.ne'

/-- **`log T − E[log G]` is unbiased for `ρ = log v`.** -/
theorem log_estimate_unbiased {M v : ℝ} (hM : 0 < M) (hv : 0 < v) :
    ∫ x, (log (v * x) - ∫ y, log y ∂gammaLaw M) ∂gammaLaw M = log v := by
  have hG := (Gamma_pos_of_pos hM).ne'
  rw [mean_log hM, integral_gammaLaw hM]
  have e : ∫ x in Ioi 0, weight M x * (log (v * x) - psi M) =
      ∫ x in Ioi 0, ((log v - psi M) * weight M x + weight M x * log x) :=
    setIntegral_congr_fun measurableSet_Ioi fun x hx => by
      show weight M x * (log (v * x) - psi M) = (log v - psi M) * weight M x + weight M x * log x
      rw [log_reading hv hx]
      ring
  rw [e, integral_add ((weight_integrableOn hM).const_mul _) (log_integrableOn hM),
    integral_const_mul, integral_weight hM, integral_weight_log hM,
    show (log v - psi M) * Gamma M + psi M * Gamma M = log v * Gamma M by ring,
    mul_div_assoc, div_self hG, mul_one]

/-- **Its error variance is `Var(log G)`, free of `v`.** -/
theorem log_estimate_var {M v : ℝ} (hM : 0 < M) (hv : 0 < v) :
    ∫ x, (log (v * x) - ∫ y, log y ∂gammaLaw M - log v) ^ 2 ∂gammaLaw M =
      ∫ x, (log x - ∫ y, log y ∂gammaLaw M) ^ 2 ∂gammaLaw M := by
  rw [mean_log hM, integral_gammaLaw hM, integral_gammaLaw hM]
  congr 1
  refine setIntegral_congr_fun measurableSet_Ioi fun x hx => ?_
  show weight M x * (log (v * x) - psi M - log v) ^ 2 = weight M x * (log x - psi M) ^ 2
  rw [log_reading hv hx]
  ring

/-- **`Cov(log G, G) = 1`:** `E[G log G] − M·E[log G] = 1`. -/
theorem log_cov {M : ℝ} (hM : 0 < M) :
    ∫ x, x * log x ∂gammaLaw M - M * ∫ x, log x ∂gammaLaw M = 1 := by
  rw [mean_mul_log hM, mean_log hM, psi, deriv_Gamma_succ hM, add_div,
    div_self (Gamma_pos_of_pos hM).ne']
  ring

theorem integrable_id' {M : ℝ} (hM : 0 < M) : Integrable (fun x : ℝ => x) (gammaLaw M) := by
  simpa using integrable_pow hM 1

theorem integrable_log_dev_sq {M : ℝ} (hM : 0 < M) (c : ℝ) :
    Integrable (fun x => (log x - c) ^ 2) (gammaLaw M) := by
  haveI := gammaLaw_prob hM
  refine (((integrable_log_sq hM).sub ((integrable_log hM).const_mul (2 * c))).add
    (integrable_const (c ^ 2))).congr (ae_of_all _ fun x => ?_)
  change log x ^ 2 - 2 * c * log x + c ^ 2 = (log x - c) ^ 2
  ring

theorem integrable_cross {M : ℝ} (hM : 0 < M) (c : ℝ) :
    Integrable (fun x => (log x - c) * (x - M)) (gammaLaw M) := by
  haveI := gammaLaw_prob hM
  refine ((((integrable_mul_log hM).sub ((integrable_log hM).const_mul M)).sub
    ((integrable_id' hM).const_mul c)).add (integrable_const (c * M))).congr
    (ae_of_all _ fun x => ?_)
  change x * log x - M * log x - c * x + c * M = (log x - c) * (x - M)
  ring

theorem integrable_score_sq {M : ℝ} (hM : 0 < M) :
    Integrable (fun x => (x - M) ^ 2) (gammaLaw M) := by
  haveI := gammaLaw_prob hM
  refine (((integrable_pow hM 2).sub ((integrable_id' hM).const_mul (2 * M))).add
    (integrable_const (M ^ 2))).congr (ae_of_all _ fun x => ?_)
  change x ^ 2 - 2 * M * x + M ^ 2 = (x - M) ^ 2
  ring

/-- The centred covariance `E[(log G − E log G)(G − M)] = 1`. -/
theorem log_cov_centred {M : ℝ} (hM : 0 < M) :
    ∫ x, (log x - ∫ y, log y ∂gammaLaw M) * (x - M) ∂gammaLaw M = 1 := by
  haveI := gammaLaw_prob hM
  rw [mean_log hM]
  have hA : Integrable (fun x => x * log x - M * log x) (gammaLaw M) :=
    (integrable_mul_log hM).sub ((integrable_log hM).const_mul M)
  have hB : Integrable (fun x => x * log x - M * log x - psi M * x) (gammaLaw M) :=
    hA.sub ((integrable_id' hM).const_mul _)
  have e : (fun x => (log x - psi M) * (x - M)) =
      fun x => (x * log x - M * log x - psi M * x) + psi M * M := funext fun x => by ring
  have hc : ∫ _ : ℝ, psi M * M ∂gammaLaw M = psi M * M := by simp
  have hcov := log_cov hM
  rw [mean_log hM] at hcov
  rw [e, integral_add hB (integrable_const _), integral_sub hA ((integrable_id' hM).const_mul _),
    integral_sub (integrable_mul_log hM) ((integrable_log hM).const_mul M), integral_const_mul,
    integral_const_mul, mean_G hM, mean_log hM, hc]
  linarith

/-- The excess `Var(log G) − 1/M` is the mean square of `log G − E log G − (G − M)/M`. -/
theorem log_var_excess {M : ℝ} (hM : 0 < M) :
    ∫ x, (log x - ∫ y, log y ∂gammaLaw M) ^ 2 ∂gammaLaw M - 1 / M =
      ∫ x, (log x - ∫ y, log y ∂gammaLaw M - (x - M) / M) ^ 2 ∂gammaLaw M := by
  have hM0 := hM.ne'
  have hcross := log_cov_centred hM
  rw [mean_log hM] at hcross ⊢
  have ha2 := integrable_log_dev_sq hM (psi M)
  have hab := integrable_cross hM (psi M)
  have hA : Integrable (fun x => (log x - psi M) ^ 2 - 2 / M * ((log x - psi M) * (x - M)))
      (gammaLaw M) := ha2.sub (hab.const_mul _)
  have e : (fun x => (log x - psi M - (x - M) / M) ^ 2) = fun x =>
      ((log x - psi M) ^ 2 - 2 / M * ((log x - psi M) * (x - M))) + 1 / M ^ 2 * (x - M) ^ 2 :=
    funext fun x => by field_simp; ring
  rw [e, integral_add hA ((integrable_score_sq hM).const_mul _), integral_sub ha2 (hab.const_mul _),
    integral_const_mul, integral_const_mul, hcross, score_var hM]
  field_simp
  ring

/-- **The logarithm of one reading is inefficient: `Var(log G) > 1/M`.** -/
theorem log_var_gt {M : ℝ} (hM : 0 < M) :
    1 / M < ∫ x, (log x - ∫ y, log y ∂gammaLaw M) ^ 2 ∂gammaLaw M := by
  have hM0 := hM.ne'
  have hex := log_var_excess hM
  rw [mean_log hM] at hex ⊢
  suffices h : 0 < ∫ x, (log x - psi M - (x - M) / M) ^ 2 ∂gammaLaw M by linarith
  have hI : Integrable (fun x => (log x - psi M - (x - M) / M) ^ 2) (gammaLaw M) := by
    refine (((integrable_log_dev_sq hM (psi M)).sub ((integrable_cross hM (psi M)).const_mul
      (2 / M))).add ((integrable_score_sq hM).const_mul (1 / M ^ 2))).congr
      (ae_of_all _ fun x => ?_)
    change (log x - psi M) ^ 2 - 2 / M * ((log x - psi M) * (x - M)) +
      1 / M ^ 2 * (x - M) ^ 2 = (log x - psi M - (x - M) / M) ^ 2
    field_simp
    ring
  rw [integral_pos_iff_support_of_nonneg_ae (ae_of_all _ fun x => sq_nonneg _) hI]
  -- the square is positive on `(0, e^{ψ − 1})`, which has positive mass
  have hsub : Ioo 0 (exp (psi M - 1)) ⊆
      Function.support (fun x => (log x - psi M - (x - M) / M) ^ 2) := by
    intro x hx
    have hlog : log x < psi M - 1 := (log_lt_iff_lt_exp hx.1).2 hx.2
    have hxM : 0 < x / M := div_pos hx.1 hM
    have hne : log x - psi M - (x - M) / M ≠ 0 := by
      have : (x - M) / M = x / M - 1 := by field_simp
      rw [this]
      linarith
    exact Function.mem_support.2 (pow_ne_zero 2 hne)
  refine lt_of_lt_of_le ?_ (measure_mono hsub)
  change 0 < volume.withDensity (gammaPDF M 1) (Ioo 0 (exp (psi M - 1)))
  rw [withDensity_apply _ measurableSet_Ioo, lintegral_pos_iff_support (pdf_measurable M),
    Measure.restrict_apply' measurableSet_Ioo]
  have hsub2 : Ioo 0 (exp (psi M - 1)) ⊆
      Function.support (gammaPDF M 1) ∩ Ioo 0 (exp (psi M - 1)) := fun x hx =>
    ⟨Function.mem_support.2 (by
      rw [gammaPDF, ne_eq, ENNReal.ofReal_eq_zero, not_le]
      exact gammaPDFReal_pos hM one_pos hx.1), hx⟩
  refine lt_of_lt_of_le ?_ (measure_mono hsub2)
  rw [Real.volume_Ioo, sub_zero]
  exact ENNReal.ofReal_pos.2 (exp_pos _)

/-! ### One channel -/

/-- **At one channel** (the unit exponential) `E[log G] = Γ′(1) = −γ` and
`E[G log G] = Γ′(2) = 1 − γ`. -/
theorem unit_moments :
    ∫ x, log x ∂gammaLaw 1 = -eulerMascheroniConstant ∧
      ∫ x, x * log x ∂gammaLaw 1 = 1 - eulerMascheroniConstant := by
  have hd := hasDerivAt_Gamma_one.deriv
  constructor
  · rw [mean_log one_pos, psi, hd, Gamma_one, div_one]
  · rw [mean_mul_log one_pos, deriv_Gamma_succ one_pos, hd, Gamma_one]
    ring

/-- **At one channel `Var(log G) > 1`**, so the logarithm of one reading has efficiency below one;
with part 1, `Cov(log G, G) = 1` and `Var(G) = 1`. -/
theorem unit_log_var_gt : 1 < ∫ x, (log x - ∫ y, log y ∂gammaLaw 1) ^ 2 ∂gammaLaw 1 := by
  simpa using log_var_gt one_pos

/-- **The remaining reduction for part 3.** At one channel `Var(log G) = π²/6` exactly when
`∫₀^∞ e^{−x} log² x dx = γ² + π²/6`, that is `Γ″(1) = γ² + π²/6`. -/
theorem unit_log_var_reduction :
    ∫ x, (log x - ∫ y, log y ∂gammaLaw 1) ^ 2 ∂gammaLaw 1 =
      (∫ x in Ioi 0, exp (-x) * log x ^ 2) - eulerMascheroniConstant ^ 2 := by
  haveI := gammaLaw_prob one_pos
  rw [unit_moments.1]
  have e : (fun x => (log x - -eulerMascheroniConstant) ^ 2) = fun x =>
      (log x ^ 2 + 2 * eulerMascheroniConstant * log x) + eulerMascheroniConstant ^ 2 :=
    funext fun x => by ring
  have hc : ∫ _ : ℝ, eulerMascheroniConstant ^ 2 ∂gammaLaw 1 = eulerMascheroniConstant ^ 2 := by
    simp
  have hA : Integrable (fun x => log x ^ 2 + 2 * eulerMascheroniConstant * log x) (gammaLaw 1) :=
    (integrable_log_sq one_pos).add ((integrable_log one_pos).const_mul _)
  rw [e, integral_add hA (integrable_const _), integral_add (integrable_log_sq one_pos)
    ((integrable_log one_pos).const_mul _), integral_const_mul, unit_moments.1, hc,
    integral_gammaLaw one_pos, Gamma_one, div_one]
  have hw : ∫ x in Ioi 0, weight 1 x * log x ^ 2 = ∫ x in Ioi 0, exp (-x) * log x ^ 2 :=
    setIntegral_congr_fun measurableSet_Ioi fun x _ => by
      show weight 1 x * log x ^ 2 = exp (-x) * log x ^ 2
      rw [weight, sub_self, rpow_zero, one_mul]
  rw [hw]
  ring

/-! ### Part 3: the exact value at one channel -/

/-- `∫₀^∞ u² e^{−nu} du = 2/n³` for `n ≥ 1`. -/
theorem integral_sq_exp_neg_mul {n : ℕ} (hn : 0 < n) :
    ∫ u in Ioi (0 : ℝ), u ^ 2 * exp (-(n * u)) = 2 / (n : ℝ) ^ 3 := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have h := integral_rpow_mul_exp_neg_mul_Ioi (a := 3) (r := n) (by norm_num) hn'
  have hG : Gamma 3 = 2 := by
    rw [show (3 : ℝ) = (2 : ℕ) + 1 by norm_num, Gamma_nat_eq_factorial]
    norm_num
  have hcongr : ∫ u in Ioi (0 : ℝ), u ^ 2 * exp (-(n * u)) =
      ∫ u in Ioi (0 : ℝ), u ^ ((3 : ℝ) - 1) * exp (-(n * u)) :=
    setIntegral_congr_fun measurableSet_Ioi fun u _ => by
      rw [show (3 : ℝ) - 1 = 2 by norm_num, rpow_two]
  rw [hcongr, h, hG, show (3 : ℝ) = ((3 : ℕ) : ℝ) by norm_num, rpow_natCast]
  field_simp

/-- The summands `(−1)^{n+1}·n·u²·e^{−nu}` of `u²e^{−u}/(1 + e^{−u})²`. -/
def seriesTerm (n : ℕ) (u : ℝ) : ℝ := (-1) ^ (n + 1) * n * (u ^ 2 * exp (-(n * u)))

theorem seriesTerm_zero : seriesTerm 0 = fun _ => 0 := funext fun u => by simp [seriesTerm]

theorem seriesTerm_integral (n : ℕ) :
    ∫ u in Ioi (0 : ℝ), seriesTerm n u = (-1) ^ (n + 1) * (2 / (n : ℝ) ^ 2) := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp [seriesTerm_zero]
  · have hn' : (n : ℝ) ≠ 0 := by exact_mod_cast hn.ne'
    simp only [seriesTerm]
    rw [integral_const_mul, integral_sq_exp_neg_mul hn]
    field_simp

theorem seriesTerm_integrable (n : ℕ) : IntegrableOn (seriesTerm n) (Ioi 0) := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · rw [seriesTerm_zero]
    exact integrableOn_zero
  · have hn' : (0 : ℝ) < n := by exact_mod_cast hn
    refine Integrable.of_integral_ne_zero ?_
    rw [seriesTerm_integral]
    exact mul_ne_zero (pow_ne_zero _ (by norm_num)) (by positivity)

theorem seriesTerm_norm_integral (n : ℕ) :
    ∫ u in Ioi (0 : ℝ), ‖seriesTerm n u‖ = 2 / (n : ℝ) ^ 2 := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp [seriesTerm_zero]
  · have hn' : (n : ℝ) ≠ 0 := by exact_mod_cast hn.ne'
    have h : ∀ u ∈ Ioi (0 : ℝ), ‖seriesTerm n u‖ = n * (u ^ 2 * exp (-(n * u))) := fun u _ => by
      rw [seriesTerm, Real.norm_eq_abs, abs_mul, abs_mul, abs_pow, abs_neg, abs_one, one_pow,
        one_mul, abs_of_nonneg (Nat.cast_nonneg n), abs_of_nonneg (by positivity)]
    rw [setIntegral_congr_fun measurableSet_Ioi h, integral_const_mul, integral_sq_exp_neg_mul hn]
    field_simp

/-- **The power series:** `u²e^{−u}/(1 + e^{−u})² = Σ_n (−1)^{n+1}·n·u²·e^{−nu}` for `u > 0`. -/
theorem seriesTerm_hasSum {u : ℝ} (hu : 0 < u) :
    HasSum (fun n => seriesTerm n u) (u ^ 2 * (exp (-u) / (1 + exp (-u)) ^ 2)) := by
  have hz0 : 0 < exp (-u) := exp_pos _
  have hz1 : exp (-u) < 1 := exp_lt_one_iff.2 (by linarith)
  have h := hasSum_coe_mul_geometric_of_norm_lt_one (𝕜 := ℝ) (r := -exp (-u))
    (by rw [Real.norm_eq_abs, abs_neg, abs_of_pos hz0]; exact hz1)
  have h2 := h.mul_left (-u ^ 2)
  have e1 : (fun n => seriesTerm n u) =
      fun i : ℕ => -u ^ 2 * ((i : ℝ) * (-exp (-u)) ^ i) := funext fun n => by
    rw [seriesTerm, neg_pow (exp (-u)), ← exp_nat_mul, show (n : ℝ) * -u = -(n * u) by ring,
      pow_succ]
    ring
  have e2 : u ^ 2 * (exp (-u) / (1 + exp (-u)) ^ 2) =
      -u ^ 2 * (-exp (-u) / (1 - -exp (-u)) ^ 2) := by
    rw [show (1 : ℝ) - -exp (-u) = 1 + exp (-u) by ring]
    ring
  rw [e1, e2]
  exact h2

/-- **The alternating `ζ(2)`:** `Σ_n (−1)^{n+1}·2/n² = π²/6`. -/
theorem alt_zeta_two :
    HasSum (fun n : ℕ => (-1) ^ (n + 1) * (2 / (n : ℝ) ^ 2)) (π ^ 2 / 6) := by
  have hz := hasSum_zeta_two
  set g : ℕ → ℝ := fun n => if Even n then 1 / (n : ℝ) ^ 2 else 0 with hg
  have hge : HasSum g (π ^ 2 / 24) := by
    have hinj : Function.Injective (fun k : ℕ => 2 * k) := fun a b h => by simpa using h
    rw [← hinj.hasSum_iff (fun x hx => by
      simp only [hg]
      rw [if_neg]
      rintro ⟨k, hk⟩
      exact hx ⟨k, by simp only; omega⟩)]
    have : (g ∘ fun k : ℕ => 2 * k) = fun k : ℕ => 1 / 4 * (1 / (k : ℝ) ^ 2) := funext fun k => by
      simp only [Function.comp, hg, even_two_mul, if_true]
      push_cast
      rcases Nat.eq_zero_or_pos k with rfl | hk
      · simp
      · field_simp
        ring
    rw [this, show π ^ 2 / 24 = 1 / 4 * (π ^ 2 / 6) by ring]
    exact hz.mul_left (1 / 4)
  have hf := (hz.mul_left 2).sub (hge.mul_left 4)
  have e1 : (fun n : ℕ => (-1) ^ (n + 1) * (2 / (n : ℝ) ^ 2)) =
      fun n : ℕ => 2 * (1 / (n : ℝ) ^ 2) - 4 * g n := funext fun n => by
    simp only [hg]
    rcases Nat.even_or_odd n with he | ho
    · rw [if_pos he, pow_succ, he.neg_one_pow]
      ring
    · rw [if_neg (Nat.not_even_iff_odd.2 ho), pow_succ, ho.neg_one_pow]
      ring
  rw [e1, show π ^ 2 / 6 = 2 * (π ^ 2 / 6) - 4 * (π ^ 2 / 24) by ring]
  exact hf

/-- **Link 4, the series.** `∫₀^∞ u²·e^{−u}/(1 + e^{−u})² du = π²/6`. -/
theorem series_value :
    ∫ u in Ioi (0 : ℝ), u ^ 2 * (exp (-u) / (1 + exp (-u)) ^ 2) = π ^ 2 / 6 := by
  have hsumm : Summable fun n : ℕ => ∫ u in Ioi (0 : ℝ), ‖seriesTerm n u‖ := by
    simp_rw [seriesTerm_norm_integral]
    have := (summable_one_div_nat_pow (p := 2)).2 (by norm_num)
    rw [show (fun n : ℕ => 2 / (n : ℝ) ^ 2) = fun n : ℕ => 2 * (1 / (n : ℝ) ^ 2) from
      funext fun n => by ring]
    exact this.mul_left 2
  have hsum := integral_tsum_of_summable_integral_norm (μ := volume.restrict (Ioi 0))
    (F := seriesTerm) (fun n => seriesTerm_integrable n) hsumm
  have hcongr : ∫ u in Ioi (0 : ℝ), (∑' n, seriesTerm n u) =
      ∫ u in Ioi (0 : ℝ), u ^ 2 * (exp (-u) / (1 + exp (-u)) ^ 2) :=
    setIntegral_congr_fun measurableSet_Ioi fun u hu => (seriesTerm_hasSum hu).tsum_eq
  rw [← hcongr, ← hsum]
  simp_rw [seriesTerm_integral]
  exact alt_zeta_two.tsum_eq

/-! #### Link 3: the fold and the logarithmic substitution -/

/-- The ratio integrand `log² r/(1 + r)²`. -/
def ratioDens (r : ℝ) : ℝ := log r ^ 2 / (1 + r) ^ 2

/-- The series integrand `u²·e^{−u}/(1 + e^{−u})²`. -/
def logisticSq (u : ℝ) : ℝ := u ^ 2 * (exp (-u) / (1 + exp (-u)) ^ 2)

theorem logisticSq_integrableOn : IntegrableOn logisticSq (Ioi 0) := by
  refine (weight_integrableOn (s := 3) (by norm_num)).mono' ?_ ?_
  · exact (by unfold logisticSq; fun_prop : Measurable logisticSq).aestronglyMeasurable
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with u hu
    have hz := exp_pos (-u)
    rw [Real.norm_eq_abs, abs_of_nonneg (by unfold logisticSq; positivity)]
    unfold logisticSq weight
    rw [show (3 : ℝ) - 1 = 2 by norm_num, rpow_two]
    have h : exp (-u) / (1 + exp (-u)) ^ 2 ≤ exp (-u) :=
      div_le_self hz.le (by nlinarith)
    nlinarith [sq_nonneg u]

theorem image_exp_Ioi : exp '' Ioi (0 : ℝ) = Ioi 1 := by
  ext r
  constructor
  · rintro ⟨u, hu, rfl⟩
    have := exp_lt_exp.2 (mem_Ioi.1 hu)
    rwa [exp_zero] at this
  · intro hr
    exact ⟨log r, log_pos hr, exp_log (by linarith [mem_Ioi.1 hr])⟩

theorem image_exp_neg_Ioi : (fun u => exp (-u)) '' Ioi (0 : ℝ) = Ioo 0 1 := by
  ext r
  constructor
  · rintro ⟨u, hu, rfl⟩
    exact ⟨exp_pos _, exp_lt_one_iff.2 (by linarith [mem_Ioi.1 hu])⟩
  · rintro ⟨h0, h1⟩
    exact ⟨-log r, by simpa using log_neg h0 h1, by simp [exp_log h0]⟩

theorem exp_neg_injOn : Set.InjOn (fun u : ℝ => exp (-u)) (Ioi 0) :=
  fun _ _ _ _ h => neg_injective (Real.exp_injective h)

theorem logisticSq_eq_exp (u : ℝ) :
    |exp u| • ratioDens (exp u) = logisticSq u := by
  have he := exp_pos u
  rw [smul_eq_mul, abs_of_pos he, ratioDens, log_exp, logisticSq, exp_neg]
  field_simp
  ring

theorem logisticSq_eq_exp_neg (u : ℝ) :
    |exp (-u) * -1| • ratioDens (exp (-u)) = logisticSq u := by
  have he := exp_pos (-u)
  rw [smul_eq_mul, mul_neg_one, abs_neg, abs_of_pos he, ratioDens, log_exp, logisticSq, neg_sq]
  ring

theorem ratio_Ioi_one : ∫ r in Ioi 1, ratioDens r = ∫ u in Ioi 0, logisticSq u := by
  rw [← image_exp_Ioi, integral_image_eq_integral_abs_deriv_smul measurableSet_Ioi
    (fun u _ => (Real.hasDerivAt_exp u).hasDerivWithinAt) Real.exp_injective.injOn]
  exact setIntegral_congr_fun measurableSet_Ioi fun u _ => logisticSq_eq_exp u

theorem ratio_Ioo : ∫ r in Ioo 0 1, ratioDens r = ∫ u in Ioi 0, logisticSq u := by
  rw [← image_exp_neg_Ioi, integral_image_eq_integral_abs_deriv_smul measurableSet_Ioi
    (fun u _ => ((hasDerivAt_neg u).exp).hasDerivWithinAt) exp_neg_injOn]
  exact setIntegral_congr_fun measurableSet_Ioi fun u _ => logisticSq_eq_exp_neg u

theorem ratioDens_integrableOn_Ioi_one : IntegrableOn ratioDens (Ioi 1) := by
  rw [← image_exp_Ioi, integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioi
    (fun u _ => (Real.hasDerivAt_exp u).hasDerivWithinAt) Real.exp_injective.injOn]
  exact logisticSq_integrableOn.congr_fun (fun u _ => (logisticSq_eq_exp u).symm)
    measurableSet_Ioi

theorem ratioDens_integrableOn_Ioo : IntegrableOn ratioDens (Ioo 0 1) := by
  rw [← image_exp_neg_Ioi, integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioi
    (fun u _ => ((hasDerivAt_neg u).exp).hasDerivWithinAt) exp_neg_injOn]
  exact logisticSq_integrableOn.congr_fun (fun u _ => (logisticSq_eq_exp_neg u).symm)
    measurableSet_Ioi

theorem ratioDens_integrableOn : IntegrableOn ratioDens (Ioi 0) := by
  rw [← Ioo_union_Ici_eq_Ioi (show (0 : ℝ) < 1 by norm_num)]
  exact ratioDens_integrableOn_Ioo.union
    (Iff.mpr integrableOn_Ici_iff_integrableOn_Ioi ratioDens_integrableOn_Ioi_one)

/-- **Link 3.** `∫₀^∞ log²r/(1 + r)² dr = 2·∫₀^∞ u²e^{−u}/(1 + e^{−u})² du`: the pieces `(0, 1)` and
`(1, ∞)` both become the `u`-integral, by `r = e^{−u}` and `r = e^{u}`. -/
theorem ratio_fold :
    ∫ r in Ioi 0, ratioDens r = 2 * ∫ u in Ioi 0, logisticSq u := by
  have hdisj : Disjoint (Ioo (0 : ℝ) 1) (Ici 1) :=
    Set.disjoint_left.2 fun x hx hx' => by linarith [hx.2, mem_Ici.1 hx']
  have h := setIntegral_union hdisj measurableSet_Ici ratioDens_integrableOn_Ioo
    (Iff.mpr integrableOn_Ici_iff_integrableOn_Ioi ratioDens_integrableOn_Ioi_one)
  rw [Ioo_union_Ici_eq_Ioi (show (0 : ℝ) < 1 by norm_num), integral_Ici_eq_integral_Ioi] at h
  rw [h, ratio_Ioo, ratio_Ioi_one]
  ring

/-! #### Link 2: the ratio -/

theorem inner_subst {y : ℝ} (hy : 0 < y) :
    ∫ x in Ioi (0 : ℝ), exp (-x) * (log x - log y) ^ 2 =
      y * ∫ r in Ioi (0 : ℝ), exp (-(y * r)) * log r ^ 2 := by
  have h := integral_comp_mul_left_Ioi (fun x => exp (-x) * (log x - log y) ^ 2) 0 hy
  rw [mul_zero, smul_eq_mul] at h
  have hc : ∫ r in Ioi (0 : ℝ), (fun x => exp (-x) * (log x - log y) ^ 2) (y * r) =
      ∫ r in Ioi (0 : ℝ), exp (-(y * r)) * log r ^ 2 :=
    setIntegral_congr_fun measurableSet_Ioi fun r hr => by
      simp only
      rw [log_mul hy.ne' (ne_of_gt hr), add_sub_cancel_left]
  rw [hc] at h
  rw [h]
  field_simp

theorem gamma_two_scaled {r : ℝ} (hr : 0 < r) :
    ∫ y in Ioi (0 : ℝ), y * exp (-((1 + r) * y)) = 1 / (1 + r) ^ 2 := by
  have h := integral_rpow_mul_exp_neg_mul_Ioi (a := 2) (r := 1 + r) (by norm_num) (by linarith)
  rw [show (2 : ℝ) - 1 = 1 by norm_num, Gamma_two, mul_one] at h
  simp only [rpow_one] at h
  rw [h, show (2 : ℝ) = ((2 : ℕ) : ℝ) by norm_num, rpow_natCast]
  field_simp

theorem ratio_integrand_integrable {r : ℝ} (hr : 0 < r) :
    IntegrableOn (fun y => y * exp (-((1 + r) * y))) (Ioi 0) := by
  refine Integrable.of_integral_ne_zero ?_
  rw [gamma_two_scaled hr]
  positivity

theorem double_integrable :
    Integrable (Function.uncurry fun y r : ℝ => y * exp (-((1 + r) * y)) * log r ^ 2)
      ((volume.restrict (Ioi 0)).prod (volume.restrict (Ioi 0))) := by
  have hmeas : Measurable
      (Function.uncurry fun y r : ℝ => y * exp (-((1 + r) * y)) * log r ^ 2) := by
    unfold Function.uncurry
    fun_prop
  rw [integrable_prod_iff' hmeas.aestronglyMeasurable]
  constructor
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
    change Integrable (fun y => y * exp (-((1 + r) * y)) * log r ^ 2) (volume.restrict (Ioi 0))
    exact (ratio_integrand_integrable hr).mul_const _
  · refine ratioDens_integrableOn.congr_fun (fun r hr => ?_) measurableSet_Ioi
    change ratioDens r = ∫ y in Ioi 0, ‖y * exp (-((1 + r) * y)) * log r ^ 2‖
    have h : ∀ y ∈ Ioi (0 : ℝ), ‖y * exp (-((1 + r) * y)) * log r ^ 2‖ =
        y * exp (-((1 + r) * y)) * log r ^ 2 := fun y hy => by
      rw [Real.norm_eq_abs, abs_of_nonneg]
      have := mem_Ioi.1 hy
      positivity
    rw [setIntegral_congr_fun measurableSet_Ioi h, integral_mul_const, gamma_two_scaled hr,
      ratioDens]
    ring

/-- **Link 2.** The double integral `∫∫ e^{−x−y}(log x − log y)²` over `(0, ∞)²` equals
`∫₀^∞ log²r/(1 + r)² dr`: substitute `x = r·y`, swap, and use `∫₀^∞ y e^{−(1+r)y} dy = 1/(1+r)²`. -/
theorem double_eq_ratio :
    ∫ y in Ioi (0 : ℝ), exp (-y) * ∫ x in Ioi (0 : ℝ), exp (-x) * (log x - log y) ^ 2 =
      ∫ r in Ioi (0 : ℝ), ratioDens r := by
  have h1 : ∫ y in Ioi (0 : ℝ), exp (-y) * ∫ x in Ioi (0 : ℝ), exp (-x) * (log x - log y) ^ 2 =
      ∫ y in Ioi (0 : ℝ), ∫ r in Ioi (0 : ℝ), y * exp (-((1 + r) * y)) * log r ^ 2 :=
    setIntegral_congr_fun measurableSet_Ioi fun y hy => by
      rw [inner_subst hy, ← mul_assoc, ← integral_const_mul]
      congr 1
      funext r
      rw [show -((1 + r) * y) = -y + -(y * r) by ring, exp_add]
      ring
  rw [h1, integral_integral_swap double_integrable]
  refine setIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
  change ∫ y in Ioi 0, y * exp (-((1 + r) * y)) * log r ^ 2 = ratioDens r
  rw [integral_mul_const, gamma_two_scaled hr, ratioDens]
  ring

/-! #### Link 1: the doubling -/

theorem expNeg_integrableOn : IntegrableOn (fun x => exp (-x)) (Ioi 0) :=
  (weight_integrableOn (s := 1) one_pos).congr_fun (fun x _ => by
    rw [weight, sub_self, rpow_zero, one_mul]) measurableSet_Ioi

theorem expNeg_log_integrableOn : IntegrableOn (fun x => exp (-x) * log x) (Ioi 0) :=
  (log_integrableOn (s := 1) one_pos).congr_fun (fun x _ => by
    simp only [weight, sub_self, rpow_zero, one_mul]) measurableSet_Ioi

theorem expNeg_log_sq_integrableOn : IntegrableOn (fun x => exp (-x) * log x ^ 2) (Ioi 0) :=
  (log_sq_integrableOn (s := 1) one_pos).congr_fun (fun x _ => by
    simp only [weight, sub_self, rpow_zero, one_mul]) measurableSet_Ioi

theorem integral_expNeg_log : ∫ x in Ioi (0 : ℝ), exp (-x) * log x = -eulerMascheroniConstant := by
  have h := unit_moments.1
  rw [integral_gammaLaw one_pos, Gamma_one, div_one] at h
  rw [← h]
  exact setIntegral_congr_fun measurableSet_Ioi fun x _ => by
    simp only [weight, sub_self, rpow_zero, one_mul]

/-- **Link 1.** `∫∫ e^{−x−y}(log x − log y)² = 2·Var(log G)` at one channel. -/
theorem doubling :
    ∫ y in Ioi (0 : ℝ), exp (-y) * ∫ x in Ioi (0 : ℝ), exp (-x) * (log x - log y) ^ 2 =
      2 * ∫ x, (log x - ∫ y, log y ∂gammaLaw 1) ^ 2 ∂gammaLaw 1 := by
  set A := ∫ x in Ioi (0 : ℝ), exp (-x) * log x ^ 2 with hA
  set γ' := eulerMascheroniConstant with hγ
  have h0 : ∫ x in Ioi (0 : ℝ), exp (-x) = 1 := by rw [integral_exp_neg_Ioi, neg_zero, exp_zero]
  have h1 := integral_expNeg_log
  have inner : ∀ y : ℝ, ∫ x in Ioi (0 : ℝ), exp (-x) * (log x - log y) ^ 2 =
      A - 2 * log y * (-γ') + log y ^ 2 := fun y => by
    have e : (fun x => exp (-x) * (log x - log y) ^ 2) = fun x =>
        (exp (-x) * log x ^ 2 - (2 * log y) * (exp (-x) * log x)) + log y ^ 2 * exp (-x) :=
      funext fun x => by ring
    have hS : IntegrableOn (fun x => exp (-x) * log x ^ 2 - (2 * log y) * (exp (-x) * log x))
        (Ioi 0) := expNeg_log_sq_integrableOn.sub (expNeg_log_integrableOn.const_mul _)
    have hL : IntegrableOn (fun x => (2 * log y) * (exp (-x) * log x)) (Ioi 0) :=
      expNeg_log_integrableOn.const_mul _
    have hE : IntegrableOn (fun x => log y ^ 2 * exp (-x)) (Ioi 0) :=
      expNeg_integrableOn.const_mul _
    rw [e, integral_add hS hE, integral_sub expNeg_log_sq_integrableOn hL, integral_const_mul,
      integral_const_mul, h0, h1]
    ring
  simp_rw [inner]
  have e2 : (fun y => exp (-y) * (A - 2 * log y * (-γ') + log y ^ 2)) = fun y =>
      (A * exp (-y) + (2 * γ') * (exp (-y) * log y)) + exp (-y) * log y ^ 2 :=
    funext fun y => by ring
  have hE : IntegrableOn (fun y => A * exp (-y)) (Ioi 0) := expNeg_integrableOn.const_mul _
  have hL : IntegrableOn (fun y => (2 * γ') * (exp (-y) * log y)) (Ioi 0) :=
    expNeg_log_integrableOn.const_mul _
  have hS : IntegrableOn (fun y => A * exp (-y) + (2 * γ') * (exp (-y) * log y)) (Ioi 0) :=
    hE.add hL
  rw [e2, integral_add hS expNeg_log_sq_integrableOn, integral_add hE hL, integral_const_mul,
    integral_const_mul, h0, h1, unit_log_var_reduction]
  ring

/-- **The exact value at one channel:** `Var(log G) = π²/6`. -/
theorem unit_log_var :
    ∫ x, (log x - ∫ y, log y ∂gammaLaw 1) ^ 2 ∂gammaLaw 1 = π ^ 2 / 6 := by
  have h1 := doubling
  have h2 := double_eq_ratio
  have h3 := ratio_fold
  have h4 := series_value
  unfold logisticSq at h3
  linarith

/-- **`Γ″(1)` as an integral:** `∫₀^∞ e^{−x}·log²x dx = γ² + π²/6`. -/
theorem unit_log_sq_integral :
    ∫ x in Ioi (0 : ℝ), exp (-x) * log x ^ 2 = eulerMascheroniConstant ^ 2 + π ^ 2 / 6 := by
  have h := unit_log_var_reduction
  rw [unit_log_var] at h
  linarith

/-- **The efficiency of one reading's logarithm** is `(1/M)/Var(log G) = 6/π² < 1` at one
channel. -/
theorem unit_efficiency :
    1 / ∫ x, (log x - ∫ y, log y ∂gammaLaw 1) ^ 2 ∂gammaLaw 1 = 6 / π ^ 2 ∧ 6 / π ^ 2 < 1 := by
  rw [unit_log_var]
  have hpi := pi_gt_three
  refine ⟨by field_simp, ?_⟩
  rw [div_lt_one (by positivity)]
  nlinarith

#print axioms integral_gammaLaw
#print axioms integrable_gammaLaw
#print axioms moment
#print axioms score_at_truth
#print axioms score_mean
#print axioms score_var
#print axioms curvature_mean
#print axioms hasDerivAt_Gamma_integral
#print axioms deriv_Gamma_succ
#print axioms mean_log
#print axioms mean_mul_log
#print axioms log_estimate_unbiased
#print axioms log_estimate_var
#print axioms log_cov
#print axioms log_cov_centred
#print axioms log_var_excess
#print axioms log_var_gt
#print axioms unit_moments
#print axioms unit_log_var_gt
#print axioms unit_log_var_reduction
#print axioms integral_sq_exp_neg_mul
#print axioms seriesTerm_hasSum
#print axioms alt_zeta_two
#print axioms series_value
#print axioms ratio_fold
#print axioms double_eq_ratio
#print axioms doubling
#print axioms unit_log_var
#print axioms unit_log_sq_integral
#print axioms unit_efficiency

end

end TimeFrequency.PowerReadingInformation
