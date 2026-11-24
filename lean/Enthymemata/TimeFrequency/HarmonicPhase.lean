import Enthymemata.TimeFrequency.PredictiveActivityProjection
import Lemmas.TimeFrequency.Contraction
import Mathlib.Analysis.SpecialFunctions.Complex.Arg
import Mathlib.Analysis.SpecialFunctions.Complex.Log
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Normed.Group.AddCircle
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Analysis.Real.Pi.Bounds

/-!
# When does a weak fundamental put a harmonic phase teacher in the right basin?

Two bins of a 24-sample voiced block read `z₁ = a₁e^{iφ} + e₁` and `z₂ = a₂e^{i(2φ+ξ)} + e₂`, with
`|eⱼ| ≤ σⱼ < aⱼ` and `|ξ| ≤ Δ`. The teacher reads `c = arg z₁`, `γ = arg z₂` and descends
`F(t) = w₁[1 − cos(t − c)] + w₂[1 − cos(2t − γ)]`. Phase error is circular distance (`cdist`).

* Section 1, the clean landscape (`c = γ = 0`): `clean_dloss`, `clean_loss`, `clean_global_min`,
  `pi_excess`, `pi_shift`, `pi_strict_local_min`, `basin_zero`, `basin_pi`, `flat_maximum`,
  `strict_maximum`, `half_period_symmetry`.
* Section 2, the certificate: `angle_error` (a noise disk costs at most `arcsin(σ/a)` of phase),
  `single_bin_minimax` (the fundamental alone has minimax error exactly `E`), `root_near`,
  `far_root`, `gate_certifies` (the observable gate certifies the branch), `iterate_bound`,
  `teacher_error` (the finite-iterate bound), `example_improvement` (two joint steps beat `π/12`),
  `example_two_bin_lower` (the best two-reading error is `π/48`), `drift_obstruction` (with
  `Δ ≥ 2E` the two-bin minimax error is `E`), `drift_in_block` (time variation within the block).
* Section 3, the targets: `teacher_sample_error`, `student_excess`, `slip_contrast`,
  `slip_student`, `slip_fraction`.
* Section 4, the block and its bins: `bin_one_clean`, `bin_two_clean` (the clean block of length
  `N ≥ 5` reads `a₁e^{iφ}` and `a₂e^{i(2φ+ξ)}`), `bin_two_aliased` (`N = 4` fails), `bin_noise`,
  `block_readings`, `block_gate`, `block_teacher_error`, `slip_bins`, `slip_bins_phase`,
  `block_example`.
-/

open Real
open Finset hiding expect
open TimeFrequency.ContextTree.DepthEvidence (Law expect)
open TimeFrequency.PredictiveActivity (conditionalMean codeMass fiberSum projection_identity
  code_mass_pos fiber_encoded fiber_sub)

namespace TimeFrequency.HarmonicPhase

noncomputable section

/-! ### Circular distance -/

/-- The shortest circular distance between two phases, in radians. -/
def cdist (s t : ℝ) : ℝ := ‖((s - t : ℝ) : AddCircle (2 * π))‖

theorem two_pi_ne : (2 * π : ℝ) ≠ 0 := two_pi_pos.ne'

theorem cdist_nonneg (s t : ℝ) : 0 ≤ cdist s t := norm_nonneg _

theorem cdist_le_pi (s t : ℝ) : cdist s t ≤ π := by
  have h := AddCircle.norm_le_half_period (2 * π) (x := ((s - t : ℝ) : AddCircle (2 * π))) two_pi_ne
  rw [abs_of_pos two_pi_pos] at h
  unfold cdist
  linarith

theorem cdist_eq_abs {s t : ℝ} (h : |s - t| ≤ π) : cdist s t = |s - t| := by
  unfold cdist
  rw [AddCircle.norm_coe_eq_abs_iff (2 * π) two_pi_ne, abs_of_pos two_pi_pos]
  linarith

theorem cdist_le_abs (s t : ℝ) : cdist s t ≤ |s - t| := by
  rcases le_or_gt |s - t| π with h | h
  · exact (cdist_eq_abs h).le
  · exact (cdist_le_pi s t).trans h.le

theorem cdist_comm (s t : ℝ) : cdist s t = cdist t s := by
  unfold cdist
  rw [show s - t = -(t - s) by ring, AddCircle.coe_neg, norm_neg]

theorem cdist_triangle (s t u : ℝ) : cdist s u ≤ cdist s t + cdist t u := by
  unfold cdist
  rw [show s - u = (s - t) + (t - u) by ring, AddCircle.coe_add]
  exact norm_add_le _ _

theorem cdist_add_period (s t : ℝ) (k : ℤ) : cdist (s + 2 * π * k) t = cdist s t := by
  unfold cdist
  rw [AddCircle.norm_eq, AddCircle.norm_eq]
  have e : (2 * π)⁻¹ * (s + 2 * π * k - t) = (2 * π)⁻¹ * (s - t) + k := by
    field_simp
    ring
  rw [e, round_add_intCast]
  congr 1
  push_cast
  ring

theorem cdist_rep (s t : ℝ) : ∃ k : ℤ, |s - t - 2 * π * k| = cdist s t := by
  refine ⟨round ((2 * π)⁻¹ * (s - t)), ?_⟩
  unfold cdist
  rw [AddCircle.norm_eq]
  congr 1
  ring

/-- The antipodal point is `π − d` away. -/
theorem far_root (s r : ℝ) : cdist s (r + π) = π - cdist s r := by
  obtain ⟨k, hk⟩ := cdist_rep s r
  have hπ := cdist_le_pi s r
  rcases le_or_gt 0 (s - r - 2 * π * k) with h0 | h0
  · have e := cdist_add_period (s - 2 * π * k) (r + π) k
    rw [sub_add_cancel] at e
    rw [e, cdist_eq_abs, ← hk, abs_of_nonneg h0,
      abs_of_nonpos (by linarith [abs_of_nonneg h0 ▸ hk])]
    · ring
    · rw [abs_le]
      constructor <;> linarith [abs_of_nonneg h0 ▸ hk]
  · have e := cdist_add_period (s - 2 * π * (k - 1)) (r + π) (k - 1)
    push_cast at e
    rw [sub_add_cancel] at e
    rw [e, cdist_eq_abs, ← hk, abs_of_neg h0, abs_of_nonneg (by linarith [abs_of_neg h0 ▸ hk])]
    · ring
    · rw [abs_le]
      constructor <;> linarith [abs_of_neg h0 ▸ hk]

/-! ### Section 1: the clean landscape -/

/-- The teacher's phase loss. -/
def loss (w1 w2 c γ t : ℝ) : ℝ := w1 * (1 - cos (t - c)) + w2 * (1 - cos (2 * t - γ))

/-- Its derivative. -/
def dloss (w1 w2 c γ t : ℝ) : ℝ := w1 * sin (t - c) + 2 * w2 * sin (2 * t - γ)

/-- Its second derivative. -/
def ddloss (w1 w2 c γ t : ℝ) : ℝ := w1 * cos (t - c) + 4 * w2 * cos (2 * t - γ)

theorem hasDerivAt_loss (w1 w2 c γ t : ℝ) :
    HasDerivAt (loss w1 w2 c γ) (dloss w1 w2 c γ t) t := by
  have h1 : HasDerivAt (fun x => cos (x - c)) (-sin (t - c)) t := by
    simpa using ((hasDerivAt_id t).sub_const c).cos
  have h2 : HasDerivAt (fun x => cos (2 * x - γ)) (-sin (2 * t - γ) * 2) t := by
    simpa using (((hasDerivAt_id t).const_mul 2).sub_const γ).cos
  have h := ((h1.const_sub 1).const_mul w1).add ((h2.const_sub 1).const_mul w2)
  exact h.congr_deriv (by unfold dloss; ring)

theorem hasDerivAt_dloss (w1 w2 c γ t : ℝ) :
    HasDerivAt (dloss w1 w2 c γ) (ddloss w1 w2 c γ t) t := by
  have h1 : HasDerivAt (fun x => sin (x - c)) (cos (t - c)) t := by
    simpa using ((hasDerivAt_id t).sub_const c).sin
  have h2 : HasDerivAt (fun x => sin (2 * x - γ)) (cos (2 * t - γ) * 2) t := by
    simpa using (((hasDerivAt_id t).const_mul 2).sub_const γ).sin
  have h := (h1.const_mul w1).add (h2.const_mul (2 * w2))
  exact h.congr_deriv (by unfold ddloss; ring)

/-- On clean data the derivative factors as `sin t·(w₁ + 4w₂ cos t)`. -/
theorem clean_dloss (w1 w2 t : ℝ) : dloss w1 w2 0 0 t = sin t * (w1 + 4 * w2 * cos t) := by
  unfold dloss
  rw [sub_zero, sub_zero, sin_two_mul]
  ring

/-- On clean data `F(t) = (1 − cos t)(w₁ + 2w₂(1 + cos t))`. -/
theorem clean_loss (w1 w2 t : ℝ) :
    loss w1 w2 0 0 t = (1 - cos t) * (w1 + 2 * w2 * (1 + cos t)) := by
  unfold loss
  rw [sub_zero, sub_zero, cos_two_mul]
  ring

/-- **Zero is the unique global optimum modulo `2π`.** -/
theorem clean_global_min {w1 w2 : ℝ} (hw1 : 0 < w1) (hw2 : 0 ≤ w2) (t : ℝ) :
    0 ≤ loss w1 w2 0 0 t ∧ (loss w1 w2 0 0 t = 0 ↔ ∃ n : ℤ, n * (2 * π) = t) := by
  rw [clean_loss, ← cos_eq_one_iff]
  have h1 : 0 ≤ 1 - cos t := by linarith [cos_le_one t]
  have h2 : 0 < w1 + 2 * w2 * (1 + cos t) := by nlinarith [neg_one_le_cos t]
  refine ⟨mul_nonneg h1 h2.le, ?_, ?_⟩
  · intro h
    rcases mul_eq_zero.1 h with h | h
    · linarith
    · linarith
  · intro h
    rw [h]
    ring

/-- The half-period point has excess loss `2w₁`. -/
theorem pi_excess (w1 w2 : ℝ) : loss w1 w2 0 0 π - loss w1 w2 0 0 0 = 2 * w1 := by
  rw [clean_loss, clean_loss, cos_pi, cos_zero]
  ring

/-- Around the half-period point: `F(π + u) − F(π) = (1 − cos u)(2w₂(1 + cos u) − w₁)`. -/
theorem pi_shift (w1 w2 u : ℝ) :
    loss w1 w2 0 0 (π + u) - loss w1 w2 0 0 π = (1 - cos u) * (2 * w2 * (1 + cos u) - w1) := by
  rw [clean_loss, clean_loss, cos_pi, cos_add, cos_pi, sin_pi]
  ring

/-- **Below the threshold the half-period point is a strict local minimum.** For
`0 ≤ w₁ < 4w₂`, every `u` with `0 < |u| < arccos(w₁/(2w₂) − 1)` raises the loss. -/
theorem pi_strict_local_min {w1 w2 : ℝ} (hw1 : 0 ≤ w1) (hlt : w1 < 4 * w2) :
    0 < arccos (w1 / (2 * w2) - 1) ∧ ∀ u, 0 < |u| → |u| < arccos (w1 / (2 * w2) - 1) →
      loss w1 w2 0 0 π < loss w1 w2 0 0 (π + u) := by
  have hw2 : 0 < w2 := by linarith
  have hx1 : -1 ≤ w1 / (2 * w2) - 1 := by
    have : 0 ≤ w1 / (2 * w2) := by positivity
    linarith
  have hx2 : w1 / (2 * w2) - 1 < 1 := by
    rw [sub_lt_iff_lt_add, div_lt_iff₀ (by positivity)]
    linarith
  refine ⟨arccos_pos.2 hx2, fun u hu0 hu => ?_⟩
  have hε := arccos_le_pi (w1 / (2 * w2) - 1)
  have hcos : w1 / (2 * w2) - 1 < cos u := by
    rw [← cos_abs u, ← cos_arccos hx1 hx2.le]
    exact cos_lt_cos_of_nonneg_of_le_pi (abs_nonneg u) hε hu
  have hone : cos u < 1 := by
    rw [← cos_abs u, ← cos_zero]
    exact cos_lt_cos_of_nonneg_of_le_pi le_rfl (by linarith) hu0
  have hbr : 0 < 2 * w2 * (1 + cos u) - w1 := by
    have : w1 / (2 * w2) < 1 + cos u := by linarith
    rw [div_lt_iff₀ (by positivity)] at this
    linarith
  have h := pi_shift w1 w2 u
  have : 0 < (1 - cos u) * (2 * w2 * (1 + cos u) - w1) := mul_pos (by linarith) hbr
  linarith

/-- **The basin of zero.** Below the threshold, with `t_c = arccos(−w₁/(4w₂))`, the downhill
direction `−F′` points toward zero on `0 < |t| < t_c`: `t·F′(t) > 0`. -/
theorem basin_zero {w1 w2 t : ℝ} (hw1 : 0 < w1) (hlt : w1 < 4 * w2) (ht0 : 0 < |t|)
    (htc : |t| < arccos (-(w1 / (4 * w2)))) : 0 < t * dloss w1 w2 0 0 t := by
  have hw2 : 0 < w2 := by linarith
  have hx1 : -1 ≤ -(w1 / (4 * w2)) := by
    have : w1 / (4 * w2) ≤ 1 := by rw [div_le_one (by positivity)]; linarith
    linarith
  have hx2 : -(w1 / (4 * w2)) ≤ 1 := by
    have : 0 ≤ w1 / (4 * w2) := by positivity
    linarith
  have hπ := arccos_le_pi (-(w1 / (4 * w2)))
  have hcos : -(w1 / (4 * w2)) < cos t := by
    rw [← cos_abs t, ← cos_arccos hx1 hx2]
    exact cos_lt_cos_of_nonneg_of_le_pi (abs_nonneg t) hπ htc
  have hbr : 0 < w1 + 4 * w2 * cos t := by
    have h := mul_lt_mul_of_pos_left hcos (show (0 : ℝ) < 4 * w2 by positivity)
    rw [mul_neg, mul_div_cancel₀ _ (by positivity : (4 * w2 : ℝ) ≠ 0)] at h
    linarith
  rw [clean_dloss]
  have hts : 0 < t * sin t := by
    rcases lt_or_gt_of_ne (abs_pos.1 ht0) with hneg | hpos
    · have hs : sin t < 0 := sin_neg_of_neg_of_neg_pi_lt hneg (by
        have := abs_of_neg hneg ▸ htc; linarith)
      nlinarith
    · have hs : 0 < sin t := sin_pos_of_pos_of_lt_pi hpos (by
        have := abs_of_pos hpos ▸ htc; linarith)
      nlinarith
  nlinarith

/-- **The basin of the half-period point.** Below the threshold, `−F′` points toward `π` on
`t_c < t < π` and toward `−π` on `−π < t < −t_c`. -/
theorem basin_pi {w1 w2 t : ℝ} (hw1 : 0 < w1) (hlt : w1 < 4 * w2)
    (htc : arccos (-(w1 / (4 * w2))) < |t|) (htπ : |t| < π) : t * dloss w1 w2 0 0 t < 0 := by
  have hw2 : 0 < w2 := by linarith
  have hx1 : -1 ≤ -(w1 / (4 * w2)) := by
    have : w1 / (4 * w2) ≤ 1 := by rw [div_le_one (by positivity)]; linarith
    linarith
  have hx2 : -(w1 / (4 * w2)) ≤ 1 := by
    have : 0 ≤ w1 / (4 * w2) := by positivity
    linarith
  have hcos : cos t < -(w1 / (4 * w2)) := by
    rw [← cos_abs t, ← cos_arccos hx1 hx2]
    exact cos_lt_cos_of_nonneg_of_le_pi (arccos_nonneg _) htπ.le htc
  have hbr : w1 + 4 * w2 * cos t < 0 := by
    have h := mul_lt_mul_of_pos_left hcos (show (0 : ℝ) < 4 * w2 by positivity)
    rw [mul_neg, mul_div_cancel₀ _ (by positivity : (4 * w2 : ℝ) ≠ 0)] at h
    linarith
  have hpos0 : 0 < |t| := lt_of_le_of_lt (arccos_nonneg _) htc
  rw [clean_dloss]
  have hts : 0 < t * sin t := by
    rcases lt_or_gt_of_ne (abs_pos.1 hpos0) with hneg | hpos
    · have hs : sin t < 0 := sin_neg_of_neg_of_neg_pi_lt hneg (by
        have := abs_of_neg hneg ▸ htπ; linarith)
      nlinarith
    · have hs : 0 < sin t := sin_pos_of_pos_of_lt_pi hpos (by
        have := abs_of_pos hpos ▸ htπ; linarith)
      nlinarith
  nlinarith

/-- **At the threshold** `w₁ = 4w₂` the half-period point is a flat maximum:
`F(π + u) − F(π) = −2w₂(1 − cos u)²`, fourth order in `u`, and `F′ = 4w₂ sin t (1 + cos t)`. -/
theorem flat_maximum (w2 u : ℝ) :
    loss (4 * w2) w2 0 0 (π + u) - loss (4 * w2) w2 0 0 π = -(2 * w2 * (1 - cos u) ^ 2) ∧
      dloss (4 * w2) w2 0 0 u = 4 * w2 * sin u * (1 + cos u) := by
  constructor
  · rw [pi_shift]
    ring
  · rw [clean_dloss]
    ring

/-- **Above the threshold** the half-period point is a strict maximum. -/
theorem strict_maximum {w1 w2 u : ℝ} (hw2 : 0 ≤ w2) (hgt : 4 * w2 < w1) (hu : cos u ≠ 1) :
    loss w1 w2 0 0 (π + u) < loss w1 w2 0 0 π := by
  have h := pi_shift w1 w2 u
  have h1 : 0 < 1 - cos u := by
    have := cos_le_one u
    exact sub_pos.2 (lt_of_le_of_ne this hu)
  have h2 : 2 * w2 * (1 + cos u) - w1 < 0 := by nlinarith [cos_le_one u]
  have : (1 - cos u) * (2 * w2 * (1 + cos u) - w1) < 0 := mul_neg_of_pos_of_neg h1 h2
  linarith

/-- **With no fundamental the half-period shift is an exact symmetry.** -/
theorem half_period_symmetry (w2 c γ t : ℝ) : loss 0 w2 c γ (t + π) = loss 0 w2 c γ t := by
  unfold loss
  rw [show 2 * (t + π) - γ = (2 * t - γ) + (1 : ℤ) * (2 * π) by push_cast; ring,
    cos_add_int_mul_two_pi]
  ring

/-! ### Section 2: the certificate -/

theorem arg_exp_angle (θ : ℝ) :
    (Complex.arg (Complex.exp (θ * Complex.I)) : Real.Angle) = θ := by
  have h := Complex.arg_cos_add_sin_mul_I_coe_angle (θ : Real.Angle)
  rw [Real.Angle.cos_coe, Real.Angle.sin_coe] at h
  rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
  exact h

/-- **A noise disk costs at most `arcsin(σ/a)` of phase.** -/
theorem angle_error {a σ θ : ℝ} (ha : 0 < a) (hσa : σ < a) {e : ℂ} (he : ‖e‖ ≤ σ) :
    cdist (Complex.arg (a * Complex.exp (θ * Complex.I) + e)) θ ≤ arcsin (σ / a) := by
  set e' : ℂ := e * Complex.exp (-(θ * Complex.I)) with he'
  set w : ℂ := a + e' with hw
  have hrot : ‖e'‖ = ‖e‖ := by
    rw [he', norm_mul, show -((θ : ℂ) * Complex.I) = ((-θ : ℝ) : ℂ) * Complex.I by push_cast; ring,
      Complex.norm_exp_ofReal_mul_I, mul_one]
  have hz : (a : ℂ) * Complex.exp (θ * Complex.I) + e = Complex.exp (θ * Complex.I) * w := by
    rw [hw, he', mul_add, mul_comm (Complex.exp _) (e * _), mul_assoc, ← Complex.exp_add,
      neg_add_cancel, Complex.exp_zero, mul_one, mul_comm]
  have hre : a - σ ≤ w.re := by
    have h := Complex.abs_re_le_norm e'
    rw [hrot] at h
    simp only [hw, Complex.add_re, Complex.ofReal_re]
    linarith [(abs_le.1 h).1]
  have hwpos : 0 < w.re := by linarith
  have hw0 : w ≠ 0 := fun h => by rw [h, Complex.zero_re] at hwpos; exact lt_irrefl 0 hwpos
  have hang := Complex.arg_mul_coe_angle (Complex.exp_ne_zero (θ * Complex.I)) hw0
  rw [← hz, arg_exp_angle, ← Real.Angle.coe_add] at hang
  obtain ⟨k, hk⟩ := Real.Angle.angle_eq_iff_two_pi_dvd_sub.1 hang
  have harg : Complex.arg ((a : ℂ) * Complex.exp (θ * Complex.I) + e) =
      (θ + Complex.arg w) + 2 * π * k := by linarith
  rw [harg, cdist_add_period,
    cdist_eq_abs (by rw [add_sub_cancel_left]; exact Complex.abs_arg_le_pi w),
    add_sub_cancel_left]
  -- the argument of `w` is within `arcsin(σ/a)` of zero
  have hnorm : 0 < ‖w‖ := norm_pos_iff.2 hw0
  have hsq : ‖w‖ ^ 2 = w.re ^ 2 + w.im ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]
    ring
  have hsq' : ‖w - a‖ ^ 2 = (w.re - a) ^ 2 + w.im ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]
    simp only [Complex.sub_re, Complex.ofReal_re, Complex.sub_im, Complex.ofReal_im, sub_zero]
    ring
  have hwa : ‖w - a‖ ≤ σ := by
    rw [hw, add_sub_cancel_left, hrot]
    exact he
  have hσ0 : 0 ≤ σ := (norm_nonneg e).trans he
  have hkey : a * |w.im| ≤ σ * ‖w‖ := by
    have hid : (a * w.im) ^ 2 + (w.re * (w.re - a) + w.im ^ 2) ^ 2 = ‖w‖ ^ 2 * ‖w - a‖ ^ 2 := by
      rw [hsq, hsq']
      ring
    have h1 : (a * |w.im|) ^ 2 ≤ (σ * ‖w‖) ^ 2 := by
      have hb : ‖w - a‖ ^ 2 ≤ σ ^ 2 := pow_le_pow_left₀ (norm_nonneg _) hwa 2
      rw [mul_pow, sq_abs]
      nlinarith [sq_nonneg (w.re * (w.re - a) + w.im ^ 2), sq_nonneg ‖w‖]
    exact (pow_le_pow_iff_left₀ (by positivity) (by positivity) two_ne_zero).1 h1
  have hy : |w.im / ‖w‖| ≤ σ / a := by
    rw [abs_div, abs_of_pos hnorm, div_le_div_iff₀ hnorm ha]
    linarith
  rw [Complex.arg_of_re_nonneg hwpos.le, abs_le]
  constructor
  · rw [← arcsin_neg]
    exact arcsin_le_arcsin (by linarith [(abs_le.1 hy).1])
  · exact arcsin_le_arcsin (abs_le.1 hy).2

/-- A real reading `a cos θ` lies on the noise disk of radius `a sin θ` about `a e^{±iθ}`. -/
theorem common_reading_norm {a θ : ℝ} (ha : 0 ≤ a) (hθ : 0 ≤ θ) (hθπ : θ ≤ π) (s : ℝ)
    (hs : s = 1 ∨ s = -1) :
    ‖((a * cos θ : ℝ) : ℂ) - a * Complex.exp ((s * θ : ℝ) * Complex.I)‖ = a * sin θ := by
  have hsin : 0 ≤ sin θ := sin_nonneg_of_nonneg_of_le_pi hθ hθπ
  have key : ((a * cos θ : ℝ) : ℂ) - a * Complex.exp ((s * θ : ℝ) * Complex.I) =
      ((-(s * a * sin θ) : ℝ) : ℂ) * Complex.I := by
    rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
    rcases hs with rfl | rfl
    · simp only [one_mul]
      push_cast
      ring
    · simp only [neg_one_mul, cos_neg, sin_neg]
      push_cast
      ring
  rw [key, norm_mul, Complex.norm_I, mul_one, Complex.norm_real, Real.norm_eq_abs, abs_neg]
  rcases hs with rfl | rfl
  · rw [one_mul, abs_of_nonneg (mul_nonneg ha hsin)]
  · rw [show -1 * a * sin θ = -(a * sin θ) by ring, abs_neg, abs_of_nonneg (mul_nonneg ha hsin)]

/-- Two phases `±b` with a common reading: any estimate errs by at least `b` on one of them. -/
theorem split_lower {b : ℝ} (hb : 0 ≤ b) (hbπ : b ≤ π / 2) (t : ℝ) :
    b ≤ cdist t b ∨ b ≤ cdist t (-b) := by
  have h2 : cdist b (-b) = 2 * b := by
    rw [cdist_eq_abs] <;> rw [show b - -b = 2 * b by ring, abs_of_nonneg (by linarith)]
    linarith
  have htri := cdist_triangle b t (-b)
  rw [h2, cdist_comm b t] at htri
  by_contra h
  rw [not_or, not_le, not_le] at h
  linarith [h.1, h.2]

/-- **The fundamental alone.** The phase of the first bin errs by at most `E = arcsin(σ₁/a₁)` on
every admissible record, and every estimator reading only the first bin errs by at least `E` on
one of the records `φ = ±E`, whose disks share the reading `a₁ cos E`. -/
theorem single_bin_minimax {a1 σ1 : ℝ} (ha : 0 < a1) (hσ0 : 0 ≤ σ1) (hσa : σ1 < a1) :
    (∀ (φ : ℝ) (e1 : ℂ), ‖e1‖ ≤ σ1 →
      cdist (Complex.arg (a1 * Complex.exp (φ * Complex.I) + e1)) φ ≤ arcsin (σ1 / a1)) ∧
    ∀ est : ℂ → ℝ, ∃ s : ℝ, (s = 1 ∨ s = -1) ∧
      ∃ e1 : ℂ, ‖e1‖ ≤ σ1 ∧ arcsin (σ1 / a1) ≤
        cdist (est (a1 * Complex.exp ((s * arcsin (σ1 / a1) : ℝ) * Complex.I) + e1))
          (s * arcsin (σ1 / a1)) := by
  set E := arcsin (σ1 / a1) with hE
  have hq0 : 0 ≤ σ1 / a1 := div_nonneg hσ0 ha.le
  have hq1 : σ1 / a1 ≤ 1 := (div_le_one ha).2 hσa.le
  have hE0 : 0 ≤ E := arcsin_nonneg.2 hq0
  have hE2 : E ≤ π / 2 := arcsin_le_pi_div_two _
  have hsinE : a1 * sin E = σ1 := by
    rw [hE, sin_arcsin (by linarith) hq1]
    field_simp
  refine ⟨fun φ e1 he => angle_error ha hσa he, fun est => ?_⟩
  have hread : ∀ s : ℝ, (s = 1 ∨ s = -1) →
      (a1 : ℂ) * Complex.exp ((s * E : ℝ) * Complex.I) +
        (((a1 * cos E : ℝ) : ℂ) - a1 * Complex.exp ((s * E : ℝ) * Complex.I)) =
      ((a1 * cos E : ℝ) : ℂ) := fun s _ => by ring
  have hnorm : ∀ s : ℝ, (s = 1 ∨ s = -1) →
      ‖((a1 * cos E : ℝ) : ℂ) - a1 * Complex.exp ((s * E : ℝ) * Complex.I)‖ ≤ σ1 :=
    fun s hs => le_of_eq (by rw [common_reading_norm ha.le hE0 (by linarith [pi_pos]) s hs, hsinE])
  rcases split_lower hE0 hE2 (est ((a1 * cos E : ℝ) : ℂ)) with h | h
  · exact ⟨1, Or.inl rfl, _, hnorm 1 (Or.inl rfl), by
      rw [hread 1 (Or.inl rfl), one_mul]; exact h⟩
  · exact ⟨-1, Or.inr rfl, _, hnorm (-1) (Or.inr rfl), by
      rw [hread (-1) (Or.inr rfl), neg_one_mul]; exact h⟩

/-- **The second harmonic's roots.** One of `γ/2`, `γ/2 + π` is within `B = (α₂ + Δ)/2` of the
truth. -/
theorem root_near {γ φ ξ α2 Δ : ℝ} (h2 : cdist γ (2 * φ + ξ) ≤ α2) (hξ : |ξ| ≤ Δ) :
    cdist (γ / 2) φ ≤ (α2 + Δ) / 2 ∨ cdist (γ / 2 + π) φ ≤ (α2 + Δ) / 2 := by
  obtain ⟨k, hk⟩ := cdist_rep γ (2 * φ + ξ)
  have hb : |γ / 2 - φ - π * k| ≤ (α2 + Δ) / 2 := by
    have e : γ / 2 - φ - π * k = (γ - (2 * φ + ξ) - 2 * π * k) / 2 + ξ / 2 := by ring
    rw [e]
    calc |(γ - (2 * φ + ξ) - 2 * π * k) / 2 + ξ / 2|
        ≤ |(γ - (2 * φ + ξ) - 2 * π * k) / 2| + |ξ / 2| := abs_add_le _ _
      _ = |γ - (2 * φ + ξ) - 2 * π * k| / 2 + |ξ| / 2 := by
          rw [abs_div, abs_div, abs_two]
      _ ≤ _ := by rw [hk]; linarith
  rcases Int.even_or_odd' k with ⟨j, rfl | rfl⟩
  · left
    have e := cdist_add_period (γ / 2 - 2 * π * j) φ j
    rw [sub_add_cancel] at e
    rw [e]
    refine (cdist_le_abs _ _).trans ?_
    rw [show γ / 2 - 2 * π * j - φ = γ / 2 - φ - π * ((2 * j : ℤ) : ℝ) by push_cast; ring]
    exact hb
  · right
    have e := cdist_add_period (γ / 2 + π - 2 * π * (j + 1)) φ (j + 1)
    push_cast at e
    rw [sub_add_cancel] at e
    rw [e]
    refine (cdist_le_abs _ _).trans ?_
    rw [show γ / 2 + π - 2 * π * (j + 1) - φ = γ / 2 - φ - π * ((2 * j + 1 : ℤ) : ℝ) by
      push_cast; ring]
    exact hb

/-- **The observable gate certifies the branch.** Let `β` be a root of `2t = γ` no farther from
`c` than the other. If `E + B < π − d`, `d = dist(c, β)`, then `dist(β, φ) ≤ B`. -/
theorem gate_certifies {c γ φ ξ E α2 Δ β : ℝ} (h1 : cdist c φ ≤ E)
    (h2 : cdist γ (2 * φ + ξ) ≤ α2) (hξ : |ξ| ≤ Δ) (hβ : β = γ / 2 ∨ β = γ / 2 + π)
    (hgate : E + (α2 + Δ) / 2 < π - cdist c β) : cdist β φ ≤ (α2 + Δ) / 2 := by
  have hfar : cdist c (β + π) = π - cdist c β := far_root c β
  have hother : ∀ r, cdist r φ ≤ (α2 + Δ) / 2 → cdist c r < π - cdist c β := fun r hr =>
    lt_of_le_of_lt ((cdist_triangle c φ r).trans (add_le_add h1 (by rw [cdist_comm]; exact hr)))
      hgate
  have hshift : ∀ x, cdist c (x + 2 * π) = cdist c x := fun x => by
    rw [cdist_comm, show x + 2 * π = x + 2 * π * (1 : ℤ) by push_cast; ring, cdist_add_period,
      cdist_comm]
  rcases root_near h2 hξ with hr | hr <;> rcases hβ with rfl | rfl
  · exact hr
  · have h := hother _ hr
    have e : cdist c (γ / 2) = π - cdist c (γ / 2 + π) := by
      rw [← far_root c (γ / 2 + π), show γ / 2 + π + π = γ / 2 + 2 * π by ring, hshift]
    linarith
  · have h := hother _ hr
    rw [far_root] at h
    linarith
  · exact hr

/-! ### The specified iteration -/

/-- One gradient step `t − G(t)/M` toward a zero `t⋆`, with slopes between `μ` and `M`. -/
theorem step_toward {G : ℝ → ℝ} {l r ts μ M : ℝ} (hμ : 0 < μ) (hμM : μ ≤ M) (hz : G ts = 0)
    (hslope : ∀ s t, l ≤ s → s ≤ t → t ≤ r → μ * (t - s) ≤ G t - G s ∧ G t - G s ≤ M * (t - s))
    (hl : l ≤ ts) (hr : ts ≤ r) {t : ℝ} (htl : l ≤ t) (htr : t ≤ r) :
    l ≤ t - G t / M ∧ t - G t / M ≤ r ∧ |t - G t / M - ts| ≤ (1 - μ / M) * |t - ts| := by
  have hM : 0 < M := lt_of_lt_of_le hμ hμM
  rcases le_total t ts with h | h
  · obtain ⟨h1, h2⟩ := hslope t ts htl h hr
    rw [hz] at h1 h2
    have g1 : μ * (ts - t) / M ≤ -G t / M := div_le_div_of_nonneg_right (by linarith) hM.le
    have g2 : -G t / M ≤ ts - t := by rw [div_le_iff₀ hM]; nlinarith
    have g0 : 0 ≤ μ * (ts - t) / M := div_nonneg (mul_nonneg hμ.le (by linarith)) hM.le
    have e : t - G t / M = t + -G t / M := by ring
    rw [e]
    refine ⟨by linarith, by linarith, ?_⟩
    rw [abs_of_nonpos (by linarith), abs_of_nonpos (by linarith)]
    have : μ / M * (ts - t) = μ * (ts - t) / M := by ring
    nlinarith
  · obtain ⟨h1, h2⟩ := hslope ts t hl h htr
    rw [hz] at h1 h2
    have g1 : μ * (t - ts) / M ≤ G t / M := div_le_div_of_nonneg_right (by linarith) hM.le
    have g2 : G t / M ≤ t - ts := by rw [div_le_iff₀ hM]; nlinarith
    have g0 : 0 ≤ μ * (t - ts) / M := div_nonneg (mul_nonneg hμ.le (by linarith)) hM.le
    refine ⟨by linarith, by linarith, ?_⟩
    rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]
    have : μ / M * (t - ts) = μ * (t - ts) / M := by ring
    nlinarith

theorem between {c b t : ℝ} (h1 : min c b ≤ t) (h2 : t ≤ max c b) :
    |t - c| ≤ |b - c| ∧ |t - b| ≤ |b - c| := by
  rcases le_total c b with h | h
  · rw [min_eq_left h] at h1
    rw [max_eq_right h] at h2
    constructor <;> rw [abs_le, abs_of_nonneg (by linarith)] <;> constructor <;> linarith
  · rw [min_eq_right h] at h1
    rw [max_eq_left h] at h2
    constructor <;> rw [abs_le, abs_of_nonpos (by linarith)] <;> constructor <;> linarith

/-- **The finite-iterate bound.** Around a lifted root `β̃` at distance `d < π/4` from `c`, the
iterates `t_{k+1} = t_k − F′(t_k)/M` from `t₀ = c`, `M = w₁ + 4w₂`, satisfy
`|t_k − β̃| ≤ min(d, w₁ sin d/μ) + ρᵏd`, `μ = w₁ cos d + 4w₂ cos 2d`, `ρ = 1 − μ/M`. -/
theorem iterate_bound {w1 w2 c γ βr d : ℝ} (hw1 : 0 < w1) (hw2 : 0 < w2)
    (hroot : ∃ m : ℤ, 2 * βr - γ = m * (2 * π)) (hd : |βr - c| = d) (hd4 : d < π / 4) (k : ℕ) :
    |descent (dloss w1 w2 c γ) (1 / (w1 + 4 * w2)) c k - βr| ≤
      min d (w1 * sin d / (w1 * cos d + 4 * w2 * cos (2 * d))) +
        (1 - (w1 * cos d + 4 * w2 * cos (2 * d)) / (w1 + 4 * w2)) ^ k * d := by
  set M := w1 + 4 * w2 with hMdef
  set μ := w1 * cos d + 4 * w2 * cos (2 * d) with hμdef
  set G := dloss w1 w2 c γ with hGdef
  have hd0 : 0 ≤ d := hd ▸ abs_nonneg _
  have hcd : 0 < cos d := cos_pos_of_mem_Ioo ⟨by linarith [pi_pos], by linarith⟩
  have hc2d : 0 < cos (2 * d) := cos_pos_of_mem_Ioo ⟨by linarith [pi_pos], by linarith⟩
  have hμ : 0 < μ := by positivity
  have hμM : μ ≤ M := by nlinarith [cos_le_one d, cos_le_one (2 * d)]
  have hM : 0 < M := by positivity
  have hρ0 : 0 ≤ 1 - μ / M := by rw [sub_nonneg, div_le_one hM]; exact hμM
  obtain ⟨m, hm⟩ := hroot
  set l := min c βr with hl
  set r := max c βr with hr
  have hlr : l ≤ r := min_le_max
  -- curvature bounds on the arc
  have hcurv : ∀ t, l ≤ t → t ≤ r → μ ≤ ddloss w1 w2 c γ t ∧ ddloss w1 w2 c γ t ≤ M := by
    intro t ht1 ht2
    obtain ⟨b1, b2⟩ := between ht1 ht2
    rw [hd] at b1 b2
    have e2 : cos (2 * t - γ) = cos (2 * (t - βr)) := by
      rw [show 2 * t - γ = 2 * (t - βr) + m * (2 * π) by linarith]
      exact cos_add_int_mul_two_pi _ _
    have c1 : cos d ≤ cos (t - c) := by
      rw [← cos_abs (t - c)]
      exact cos_le_cos_of_nonneg_of_le_pi (abs_nonneg _) (by linarith [pi_pos]) b1
    have c2 : cos (2 * d) ≤ cos (2 * (t - βr)) := by
      rw [← cos_abs (2 * (t - βr))]
      refine cos_le_cos_of_nonneg_of_le_pi (abs_nonneg _) (by linarith [pi_pos]) ?_
      rw [abs_mul, abs_two]
      linarith
    unfold ddloss
    rw [e2]
    constructor
    · nlinarith
    · nlinarith [cos_le_one (t - c), cos_le_one (2 * (t - βr))]
  have hslope : ∀ s t, l ≤ s → s ≤ t → t ≤ r →
      μ * (t - s) ≤ G t - G s ∧ G t - G s ≤ M * (t - s) := by
    intro s t hs hst ht
    rcases hst.eq_or_lt with rfl | hlt
    · simp
    obtain ⟨ξ, hξ, hξeq⟩ := exists_hasDerivAt_eq_slope G (ddloss w1 w2 c γ) hlt
      (fun x _ => (hasDerivAt_dloss w1 w2 c γ x).continuousAt.continuousWithinAt)
      (fun x _ => hasDerivAt_dloss w1 w2 c γ x)
    have hb := hcurv ξ (by linarith [hξ.1]) (by linarith [hξ.2])
    rw [hξeq] at hb
    have hpos : 0 < t - s := by linarith
    constructor
    · have h := hb.1
      rw [le_div_iff₀ hpos] at h
      linarith
    · have h := hb.2
      rw [div_le_iff₀ hpos] at h
      linarith
  -- endpoint values
  have hGc : G c = 2 * w2 * sin (2 * (c - βr)) := by
    rw [hGdef]
    unfold dloss
    rw [sub_self, sin_zero, mul_zero, zero_add,
      show 2 * c - γ = 2 * (c - βr) + m * (2 * π) by linarith, sin_add_int_mul_two_pi]
  have hGb : G βr = w1 * sin (βr - c) := by
    rw [hGdef]
    unfold dloss
    rw [show 2 * βr - γ = 0 + m * (2 * π) by linarith, sin_add_int_mul_two_pi, sin_zero]
    ring
  have hs2d : 0 ≤ sin (2 * d) := sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith)
  have hsd : 0 ≤ sin d := sin_nonneg_of_nonneg_of_le_pi hd0 (by linarith)
  have hsigns : G l ≤ 0 ∧ 0 ≤ G r := by
    rcases le_total c βr with h | h
    · rw [hl, hr, min_eq_left h, max_eq_right h]
      rw [abs_of_nonneg (by linarith)] at hd
      rw [hGc, hGb, show c - βr = -d by linarith, hd, mul_neg, sin_neg]
      constructor <;> nlinarith
    · rw [hl, hr, min_eq_right h, max_eq_left h]
      rw [abs_of_nonpos (by linarith)] at hd
      rw [hGc, hGb, show βr - c = -d by linarith, show c - βr = d by linarith, sin_neg]
      constructor <;> nlinarith
  obtain ⟨ts, ⟨hts1, hts2⟩, hts⟩ : ∃ ts ∈ Set.Icc l r, G ts = 0 := by
    have hcont : ContinuousOn G (Set.Icc l r) := fun x _ =>
      (hasDerivAt_dloss w1 w2 c γ x).continuousAt.continuousWithinAt
    have := intermediate_value_Icc hlr hcont ⟨hsigns.1, hsigns.2⟩
    obtain ⟨ts, hts, hz⟩ := this
    exact ⟨ts, hts, hz⟩
  have hcl : l ≤ c := min_le_left _ _
  have hcr : c ≤ r := le_max_left _ _
  -- the iterates
  have hiter : ∀ k : ℕ, l ≤ descent G (1 / M) c k ∧ descent G (1 / M) c k ≤ r ∧
      |descent G (1 / M) c k - ts| ≤ (1 - μ / M) ^ k * |c - ts| := by
    intro k
    induction k with
    | zero => simp [descent, hcl, hcr]
    | succ k ih =>
      obtain ⟨h1, h2, h3⟩ := ih
      have e : descent G (1 / M) c (k + 1) =
          descent G (1 / M) c k - G (descent G (1 / M) c k) / M := by
        simp only [descent, smul_eq_mul]
        ring
      obtain ⟨g1, g2, g3⟩ := step_toward hμ hμM hts hslope hts1 hts2 h1 h2
      rw [e]
      refine ⟨g1, g2, ?_⟩
      calc _ ≤ (1 - μ / M) * |descent G (1 / M) c k - ts| := g3
        _ ≤ (1 - μ / M) * ((1 - μ / M) ^ k * |c - ts|) := mul_le_mul_of_nonneg_left h3 hρ0
        _ = (1 - μ / M) ^ (k + 1) * |c - ts| := by ring
  obtain ⟨-, -, hk⟩ := hiter k
  obtain ⟨bt1, bt2⟩ := between hts1 hts2
  rw [hd] at bt1 bt2
  have hct : |c - ts| ≤ d := by rw [abs_sub_comm]; exact bt1
  -- the root and the minimizer
  have hβts : |βr - ts| ≤ min d (w1 * sin d / μ) := by
    refine le_min (by rw [abs_sub_comm]; exact bt2) ?_
    rw [le_div_iff₀ hμ]
    have hbl : l ≤ βr := min_le_right _ _
    have hbr : βr ≤ r := le_max_right _ _
    have hGbabs : |G βr| = w1 * sin d := by
      rw [hGb]
      rcases le_total c βr with h | h
      · rw [abs_of_nonneg (by linarith)] at hd
        rw [hd, abs_of_nonneg (mul_nonneg hw1.le hsd)]
      · rw [abs_of_nonpos (by linarith)] at hd
        rw [show βr - c = -d by linarith, sin_neg, mul_neg, abs_neg,
          abs_of_nonneg (mul_nonneg hw1.le hsd)]
    rw [← hGbabs]
    rcases le_total βr ts with h | h
    · obtain ⟨s1, -⟩ := hslope βr ts hbl h hts2
      rw [hts] at s1
      have hp : 0 ≤ μ * (ts - βr) := mul_nonneg hμ.le (by linarith)
      rw [abs_of_nonpos (by linarith : βr - ts ≤ 0), abs_of_nonpos (by linarith : G βr ≤ 0)]
      linarith
    · obtain ⟨s1, -⟩ := hslope ts βr hts1 h hbr
      rw [hts] at s1
      have hp : 0 ≤ μ * (βr - ts) := mul_nonneg hμ.le (by linarith)
      rw [abs_of_nonneg (by linarith : 0 ≤ βr - ts), abs_of_nonneg (by linarith : 0 ≤ G βr)]
      linarith
  calc |descent G (1 / M) c k - βr|
      ≤ |descent G (1 / M) c k - ts| + |ts - βr| := abs_sub_le _ _ _
    _ ≤ (1 - μ / M) ^ k * d + min d (w1 * sin d / μ) := by
        refine add_le_add (hk.trans (mul_le_mul_of_nonneg_left hct (pow_nonneg hρ0 k))) ?_
        rw [abs_sub_comm]
        exact hβts
    _ = _ := by ring

/-- The root of `2t = γ` nearest to `c`. -/
def nearestRoot (c γ : ℝ) : ℝ :=
  if cdist c (γ / 2) ≤ cdist c (γ / 2 + π) then γ / 2 else γ / 2 + π

theorem nearestRoot_le (c γ : ℝ) :
    cdist c (nearestRoot c γ) ≤ cdist c (γ / 2) ∧
      cdist c (nearestRoot c γ) ≤ cdist c (γ / 2 + π) := by
  unfold nearestRoot
  split_ifs with h
  · exact ⟨le_rfl, h⟩
  · exact ⟨(not_le.1 h).le, le_rfl⟩

theorem nearestRoot_mem (c γ : ℝ) : nearestRoot c γ = γ / 2 ∨ nearestRoot c γ = γ / 2 + π := by
  unfold nearestRoot
  split_ifs
  · exact Or.inl rfl
  · exact Or.inr rfl

/-- **The teacher's error.** On an accepted record (`d < π/4`, `E + B < π − d`), the `k`-th joint
iterate from `c` errs by at most `B + min(d, w₁ sin d/μ) + ρᵏd`. -/
theorem teacher_error {w1 w2 c γ φ ξ E α2 Δ : ℝ} (hw1 : 0 < w1) (hw2 : 0 < w2)
    (h1 : cdist c φ ≤ E) (h2 : cdist γ (2 * φ + ξ) ≤ α2) (hξ : |ξ| ≤ Δ)
    (hd4 : cdist c (nearestRoot c γ) < π / 4)
    (hgate : E + (α2 + Δ) / 2 < π - cdist c (nearestRoot c γ)) (k : ℕ) :
    cdist (descent (dloss w1 w2 c γ) (1 / (w1 + 4 * w2)) c k) φ ≤
      (α2 + Δ) / 2 + min (cdist c (nearestRoot c γ)) (w1 * sin (cdist c (nearestRoot c γ)) /
        (w1 * cos (cdist c (nearestRoot c γ)) + 4 * w2 * cos (2 * cdist c (nearestRoot c γ)))) +
      (1 - (w1 * cos (cdist c (nearestRoot c γ)) + 4 * w2 * cos (2 * cdist c (nearestRoot c γ))) /
        (w1 + 4 * w2)) ^ k * cdist c (nearestRoot c γ) := by
  obtain ⟨β, hβ⟩ : ∃ β, nearestRoot c γ = β := ⟨_, rfl⟩
  have hmem : β = γ / 2 ∨ β = γ / 2 + π := hβ ▸ nearestRoot_mem c γ
  rw [hβ] at hd4 hgate ⊢
  have hcert := gate_certifies h1 h2 hξ hmem hgate
  obtain ⟨j, hj⟩ := cdist_rep c β
  obtain ⟨d, hd⟩ : ∃ d, cdist c β = d := ⟨_, rfl⟩
  rw [hd] at hd4 hgate hj ⊢
  have hdr : |(β + 2 * π * j) - c| = d := by
    rw [← hj, abs_sub_comm]
    congr 1
    ring
  have hroot : ∃ m : ℤ, 2 * (β + 2 * π * j) - γ = m * (2 * π) := by
    rcases hmem with h | h
    · exact ⟨2 * j, by rw [h]; push_cast; ring⟩
    · exact ⟨2 * j + 1, by rw [h]; push_cast; ring⟩
  have hit := iterate_bound hw1 hw2 hroot hdr hd4 k
  have hβrφ : cdist (β + 2 * π * j) φ = cdist β φ := cdist_add_period β φ j
  calc cdist (descent (dloss w1 w2 c γ) (1 / (w1 + 4 * w2)) c k) φ
      ≤ cdist (descent (dloss w1 w2 c γ) (1 / (w1 + 4 * w2)) c k) (β + 2 * π * j) +
          cdist (β + 2 * π * j) φ := cdist_triangle _ _ _
    _ ≤ |descent (dloss w1 w2 c γ) (1 / (w1 + 4 * w2)) c k - (β + 2 * π * j)| +
          (α2 + Δ) / 2 := add_le_add (cdist_le_abs _ _) (hβrφ ▸ hcert)
    _ ≤ _ := by linarith [hit]

theorem sin_le_self {x : ℝ} (hx : 0 ≤ x) : sin x ≤ x := by
  rcases hx.eq_or_lt with rfl | h
  · simp
  · exact (sin_lt h).le

/-- The example's readings: `a₁ = 1`, `a₂ = 2`. -/
def z1 (φ : ℝ) (e1 : ℂ) : ℂ := 1 * Complex.exp (φ * Complex.I) + e1
def z2 (φ ξ : ℝ) (e2 : ℂ) : ℂ := 2 * Complex.exp (((2 * φ + ξ : ℝ) : ℂ) * Complex.I) + e2

/-- **Uniform strict improvement.** With `a₁ = 1`, `a₂ = 2`, `w₁ = 1`, `w₂ = 4`, `E = π/12`,
`α₂ = Δ = π/48` and `σⱼ = aⱼ sin αⱼ`, every admissible record passes the gate, the branch root errs
by at most `π/48`, and two joint steps err by at most `π/48 + (1/8 + (9/17)²)·5π/48 < π/12`. -/
theorem example_improvement (φ ξ : ℝ) (e1 e2 : ℂ) (hξ : |ξ| ≤ π / 48)
    (he1 : ‖e1‖ ≤ sin (π / 12)) (he2 : ‖e2‖ ≤ 2 * sin (π / 48)) :
    let c := Complex.arg (z1 φ e1)
    let γ := Complex.arg (z2 φ ξ e2)
    (cdist c (nearestRoot c γ) < π / 4 ∧
      π / 12 + (π / 48 + π / 48) / 2 < π - cdist c (nearestRoot c γ)) ∧
    cdist (nearestRoot c γ) φ ≤ π / 48 ∧
    cdist (descent (dloss 1 4 c γ) (1 / (1 + 4 * 4)) c 2) φ ≤
      π / 48 + (1 / 8 + (9 / 17) ^ 2) * (5 * π / 48) ∧
    π / 48 + (1 / 8 + (9 / 17) ^ 2) * (5 * π / 48) < π / 12 := by
  intro c γ
  have hpi := pi_pos
  have hpi4 : π ≤ 4 := pi_le_four
  have hs1 : sin (π / 12) < 1 := (sin_lt (by positivity)).trans (by linarith)
  have hs2 : sin (π / 48) < 1 := (sin_lt (by positivity)).trans (by linarith)
  have hE : arcsin (sin (π / 12) / 1) = π / 12 := by
    rw [div_one, arcsin_sin (by linarith) (by linarith)]
  have hα : arcsin (2 * sin (π / 48) / 2) = π / 48 := by
    rw [mul_div_cancel_left₀ _ two_ne_zero, arcsin_sin (by linarith) (by linarith)]
  have h1 : cdist c φ ≤ π / 12 := by
    have h := angle_error (a := 1) (σ := sin (π / 12)) (θ := φ) one_pos hs1 he1
    rw [hE] at h
    simpa [c, z1] using h
  have h2 : cdist γ (2 * φ + ξ) ≤ π / 48 := by
    have h := angle_error (a := 2) (σ := 2 * sin (π / 48)) (θ := 2 * φ + ξ) two_pos
      (by linarith) he2
    rw [hα] at h
    simpa [γ, z2] using h
  -- the nearest root is within `E + B` of `c`
  have hdle : cdist c (nearestRoot c γ) ≤ 5 * π / 48 := by
    obtain ⟨n1, n2⟩ := nearestRoot_le c γ
    rcases root_near h2 hξ with hr | hr
    · have := cdist_triangle c φ (γ / 2)
      rw [cdist_comm φ] at this
      linarith
    · have := cdist_triangle c φ (γ / 2 + π)
      rw [cdist_comm φ] at this
      linarith
  have hd0 := cdist_nonneg c (nearestRoot c γ)
  have hgate : π / 12 + (π / 48 + π / 48) / 2 < π - cdist c (nearestRoot c γ) := by linarith
  have hd4 : cdist c (nearestRoot c γ) < π / 4 := by linarith
  refine ⟨⟨hd4, hgate⟩, ?_, ?_, ?_⟩
  · have h := gate_certifies h1 h2 hξ (nearestRoot_mem c γ) hgate
    linarith
  · have h := teacher_error (w1 := 1) (w2 := 4) one_pos (by norm_num) h1 h2 hξ hd4 hgate 2
    set d := cdist c (nearestRoot c γ) with hd
    have hcd : 0 < cos d := cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
    have hc2d : 1 / 2 < cos (2 * d) := by
      rw [← cos_pi_div_three]
      exact cos_lt_cos_of_nonneg_of_le_pi (by linarith) (by linarith) (by linarith)
    set μ := 1 * cos d + 4 * 4 * cos (2 * d) with hμ
    have hμ8 : 8 < μ := by rw [hμ]; nlinarith
    have hμ17 : μ ≤ 1 + 4 * 4 := by rw [hμ]; nlinarith [cos_le_one d, cos_le_one (2 * d)]
    have hρ0 : 0 ≤ 1 - μ / (1 + 4 * 4) := by
      rw [sub_nonneg, div_le_one (by norm_num)]
      exact hμ17
    have hρ : 1 - μ / (1 + 4 * 4) ≤ 9 / 17 := by
      have : 8 / 17 < μ / (1 + 4 * 4) := by
        rw [div_lt_div_iff₀ (by norm_num) (by norm_num)]
        linarith
      linarith
    have hmin : min d (1 * sin d / μ) ≤ d / 8 := by
      refine (min_le_right _ _).trans ?_
      rw [div_le_iff₀ (by linarith), one_mul]
      have := sin_le_self hd0
      nlinarith
    have hρ2 : (1 - μ / (1 + 4 * 4)) ^ 2 * d ≤ (9 / 17) ^ 2 * d :=
      mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hρ0 hρ 2) hd0
    calc _ ≤ (π / 48 + π / 48) / 2 + min d (1 * sin d / μ) +
          (1 - μ / (1 + 4 * 4)) ^ 2 * d := h
      _ ≤ π / 48 + d / 8 + (9 / 17) ^ 2 * d := by linarith
      _ ≤ _ := by nlinarith
  · nlinarith

/-- **The best achievable error with both readings is `π/48`.** The records `φ = ±π/48`,
`ξ = ∓π/48` share the readings `z₁ = cos(π/48)` and `z₂ = 2 cos(π/48)` inside the noise budgets,
so every two-reading estimator errs by at least `π/48` on one of them; the branch root attains
it. -/
theorem example_two_bin_lower (est : ℂ → ℂ → ℝ) :
    ∃ s : ℝ, (s = 1 ∨ s = -1) ∧ ∃ e1 e2 : ℂ, ‖e1‖ ≤ sin (π / 12) ∧ ‖e2‖ ≤ 2 * sin (π / 48) ∧
      |(-s) * (π / 48)| ≤ π / 48 ∧
      π / 48 ≤ cdist (est (z1 (s * (π / 48)) e1) (z2 (s * (π / 48)) ((-s) * (π / 48)) e2))
        (s * (π / 48)) := by
  have hpi := pi_pos
  have hB0 : (0 : ℝ) ≤ π / 48 := by positivity
  have hBπ : π / 48 ≤ π := by linarith
  have hsin : sin (π / 48) ≤ sin (π / 12) :=
    sin_le_sin_of_le_of_le_pi_div_two (by linarith) (by linarith) (by linarith)
  have hread1 : ∀ s : ℝ, z1 (s * (π / 48)) (((cos (π / 48) : ℝ) : ℂ) -
      1 * Complex.exp ((s * (π / 48) : ℝ) * Complex.I)) = ((cos (π / 48) : ℝ) : ℂ) := fun s => by
    unfold z1
    ring
  have hread2 : ∀ s : ℝ, (s = 1 ∨ s = -1) → z2 (s * (π / 48)) ((-s) * (π / 48))
      (((2 * cos (π / 48) : ℝ) : ℂ) - 2 * Complex.exp ((s * (π / 48) : ℝ) * Complex.I)) =
      ((2 * cos (π / 48) : ℝ) : ℂ) := fun s _ => by
    unfold z2
    rw [show 2 * (s * (π / 48)) + -s * (π / 48) = s * (π / 48) by ring]
    ring
  have hn1 : ∀ s : ℝ, (s = 1 ∨ s = -1) → ‖((cos (π / 48) : ℝ) : ℂ) -
      1 * Complex.exp ((s * (π / 48) : ℝ) * Complex.I)‖ ≤ sin (π / 12) := fun s hs => by
    have h := common_reading_norm (a := 1) zero_le_one hB0 hBπ s hs
    simp only [one_mul, Complex.ofReal_one] at h
    simp only [one_mul]
    rw [h]
    exact hsin
  have hn2 : ∀ s : ℝ, (s = 1 ∨ s = -1) → ‖((2 * cos (π / 48) : ℝ) : ℂ) -
      2 * Complex.exp ((s * (π / 48) : ℝ) * Complex.I)‖ ≤ 2 * sin (π / 48) := fun s hs => by
    have h := common_reading_norm (a := 2) zero_le_two hB0 hBπ s hs
    push_cast at h ⊢
    exact h.le
  have habs : ∀ s : ℝ, (s = 1 ∨ s = -1) → |(-s) * (π / 48)| ≤ π / 48 := fun s hs => by
    rcases hs with rfl | rfl <;> norm_num [abs_of_pos (by positivity : (0:ℝ) < π / 48)]
  rcases split_lower hB0 (by linarith) (est ((cos (π / 48) : ℝ) : ℂ) ((2 * cos (π / 48) : ℝ) : ℂ))
    with h | h
  · refine ⟨1, Or.inl rfl, _, _, hn1 1 (Or.inl rfl), hn2 1 (Or.inl rfl), habs 1 (Or.inl rfl), ?_⟩
    rw [hread1, hread2 1 (Or.inl rfl), one_mul]
    exact h
  · refine ⟨-1, Or.inr rfl, _, _, hn1 (-1) (Or.inr rfl), hn2 (-1) (Or.inr rfl),
      habs (-1) (Or.inr rfl), ?_⟩
    rw [hread1, hread2 (-1) (Or.inr rfl), neg_one_mul]
    exact h

/-- **Failure under larger drift.** With `Δ ≥ 2E`, the records `φ = ±E`, `ξ = ∓2E` give the same
first reading `a₁ cos E` and the exact second reading `a₂`, so every two-bin estimator errs by at
least `E` on one of them; the fundamental alone attains `E`. The two-bin minimax error is `E`. -/
theorem drift_obstruction {a1 a2 σ1 σ2 Δ : ℝ} (ha1 : 0 < a1) (hσ0 : 0 ≤ σ1) (hσa : σ1 < a1)
    (hσ2 : 0 ≤ σ2) (hΔ : 2 * arcsin (σ1 / a1) ≤ Δ) (est : ℂ → ℂ → ℝ) :
    ∃ s : ℝ, (s = 1 ∨ s = -1) ∧ ∃ e1 e2 : ℂ, ‖e1‖ ≤ σ1 ∧ ‖e2‖ ≤ σ2 ∧
      |(-2 * s) * arcsin (σ1 / a1)| ≤ Δ ∧
      arcsin (σ1 / a1) ≤ cdist (est (a1 * Complex.exp ((s * arcsin (σ1 / a1) : ℝ) * Complex.I) + e1)
        (a2 * Complex.exp (((2 * (s * arcsin (σ1 / a1)) + (-2 * s) * arcsin (σ1 / a1) : ℝ) : ℂ) *
          Complex.I) + e2)) (s * arcsin (σ1 / a1)) := by
  set E := arcsin (σ1 / a1) with hE
  have hq0 : 0 ≤ σ1 / a1 := div_nonneg hσ0 ha1.le
  have hq1 : σ1 / a1 ≤ 1 := (div_le_one ha1).2 hσa.le
  have hE0 : 0 ≤ E := arcsin_nonneg.2 hq0
  have hE2 : E ≤ π / 2 := arcsin_le_pi_div_two _
  have hsinE : a1 * sin E = σ1 := by
    rw [hE, sin_arcsin (by linarith) hq1]
    field_simp
  have hz2 : ∀ s : ℝ, (a2 : ℂ) * Complex.exp (((2 * (s * E) + (-2 * s) * E : ℝ) : ℂ) *
      Complex.I) + 0 = a2 := fun s => by
    rw [show 2 * (s * E) + (-2 * s) * E = (0 : ℝ) by ring]
    simp
  have hread : ∀ s : ℝ, (a1 : ℂ) * Complex.exp ((s * E : ℝ) * Complex.I) +
      (((a1 * cos E : ℝ) : ℂ) - a1 * Complex.exp ((s * E : ℝ) * Complex.I)) =
      ((a1 * cos E : ℝ) : ℂ) := fun s => by ring
  have hn : ∀ s : ℝ, (s = 1 ∨ s = -1) →
      ‖((a1 * cos E : ℝ) : ℂ) - a1 * Complex.exp ((s * E : ℝ) * Complex.I)‖ ≤ σ1 :=
    fun s hs => le_of_eq (by rw [common_reading_norm ha1.le hE0 (by linarith [pi_pos]) s hs, hsinE])
  have habs : ∀ s : ℝ, (s = 1 ∨ s = -1) → |(-2 * s) * E| ≤ Δ := fun s hs => by
    rcases hs with rfl | rfl
    · rw [show (-2 * 1) * E = -(2 * E) by ring, abs_neg, abs_of_nonneg (by linarith)]
      exact hΔ
    · rw [show (-2 * -1) * E = 2 * E by ring, abs_of_nonneg (by linarith)]
      exact hΔ
  have h0 : ‖(0 : ℂ)‖ ≤ σ2 := by rw [norm_zero]; exact hσ2
  rcases split_lower hE0 hE2 (est ((a1 * cos E : ℝ) : ℂ) (a2 : ℂ)) with h | h
  · refine ⟨1, Or.inl rfl, _, 0, hn 1 (Or.inl rfl), h0, habs 1 (Or.inl rfl), ?_⟩
    rw [hread, hz2, one_mul]
    exact h
  · refine ⟨-1, Or.inr rfl, _, 0, hn (-1) (Or.inr rfl), h0, habs (-1) (Or.inr rfl), ?_⟩
    rw [hread, hz2, neg_one_mul]
    exact h

/-- **Drift within the block.** A per-sample second-harmonic phase wobble `|vₙ| ≤ v` moves each
normalized bin by at most `2a₂v`. -/
theorem drift_in_block {a2 v : ℝ} (ha2 : 0 ≤ a2) (θ vs : ℕ → ℝ) (hv : ∀ n, |vs n| ≤ v)
    (u : ℕ → ℂ) (hu : ∀ n, ‖u n‖ = 1) :
    ‖(2 / 24 : ℂ) * ∑ n ∈ range 24,
      ((a2 * cos (θ n + vs n) - a2 * cos (θ n) : ℝ) : ℂ) * u n‖ ≤ 2 * a2 * v := by
  rw [norm_mul]
  have hsum : ‖∑ n ∈ range 24, ((a2 * cos (θ n + vs n) - a2 * cos (θ n) : ℝ) : ℂ) * u n‖ ≤
      24 * (a2 * v) := by
    refine (norm_sum_le _ _).trans ?_
    have hterm : ∀ n ∈ range 24, ‖((a2 * cos (θ n + vs n) - a2 * cos (θ n) : ℝ) : ℂ) * u n‖ ≤
        a2 * v := fun n _ => by
      rw [norm_mul, hu n, mul_one, Complex.norm_real, Real.norm_eq_abs, ← mul_sub, abs_mul,
        abs_of_nonneg ha2]
      refine mul_le_mul_of_nonneg_left ?_ ha2
      refine (abs_cos_sub_cos_le _ _).trans ?_
      rw [show θ n + vs n - θ n = vs n by ring]
      exact hv n
    refine (sum_le_sum hterm).trans ?_
    rw [sum_const, card_range, nsmul_eq_mul]
    norm_num
  have h224 : ‖(2 / 24 : ℂ)‖ = 2 / 24 := by
    rw [show (2 / 24 : ℂ) = ((2 / 24 : ℝ) : ℂ) by norm_num, Complex.norm_real,
      Real.norm_eq_abs, abs_of_pos (by norm_num)]
  rw [h224]
  linarith

/-! ### Section 3: the targets -/

/-- The signed sample at `q` synthesized from a phase `φ` and offset `ξ`. -/
def synth (a1 a2 ω q φ ξ : ℝ) : ℝ := a1 * cos (ω * q + φ) + a2 * cos (2 * ω * q + 2 * φ + ξ)

/-- **The teacher's label error.** A phase estimate within `r` of the truth, synthesized with zero
offset, errs at the query by at most `(a₁ + 2a₂)r + a₂Δ`. -/
theorem teacher_sample_error {a1 a2 ω q φ φh ξ r Δ : ℝ} (ha1 : 0 ≤ a1) (ha2 : 0 ≤ a2)
    (hr : cdist φh φ ≤ r) (hξ : |ξ| ≤ Δ) :
    |synth a1 a2 ω q φh 0 - synth a1 a2 ω q φ ξ| ≤ (a1 + 2 * a2) * r + a2 * Δ := by
  obtain ⟨k, hk⟩ := cdist_rep φh φ
  set φ' := φh - 2 * π * k with hφ'
  have e1 : cos (ω * q + φh) = cos (ω * q + φ') := by
    rw [show ω * q + φh = (ω * q + φ') + k * (2 * π) by rw [hφ']; ring,
      cos_add_int_mul_two_pi]
  have e2 : cos (2 * ω * q + 2 * φh + 0) = cos (2 * ω * q + 2 * φ') := by
    rw [show 2 * ω * q + 2 * φh + 0 = (2 * ω * q + 2 * φ') + ((2 * k : ℤ) : ℝ) * (2 * π) by
      rw [hφ']; push_cast; ring, cos_add_int_mul_two_pi]
  have hφr : |φ' - φ| ≤ r := by
    rw [hφ', show φh - 2 * π * k - φ = φh - φ - 2 * π * k by ring, hk]
    exact hr
  unfold synth
  rw [e1, e2]
  have c1 := abs_cos_sub_cos_le (ω * q + φ') (ω * q + φ)
  have c2 := abs_cos_sub_cos_le (2 * ω * q + 2 * φ') (2 * ω * q + 2 * φ + ξ)
  rw [show ω * q + φ' - (ω * q + φ) = φ' - φ by ring] at c1
  rw [show 2 * ω * q + 2 * φ' - (2 * ω * q + 2 * φ + ξ) = 2 * (φ' - φ) - ξ by ring] at c2
  have c2' : |2 * (φ' - φ) - ξ| ≤ 2 * r + Δ := by
    have b1 := abs_le.1 hφr
    have b2 := abs_le.1 hξ
    rw [abs_le]
    constructor <;> linarith [b1.1, b1.2, b2.1, b2.2]
  calc |a1 * cos (ω * q + φ') + a2 * cos (2 * ω * q + 2 * φ') -
        (a1 * cos (ω * q + φ) + a2 * cos (2 * ω * q + 2 * φ + ξ))|
      = |a1 * (cos (ω * q + φ') - cos (ω * q + φ)) +
          a2 * (cos (2 * ω * q + 2 * φ') - cos (2 * ω * q + 2 * φ + ξ))| := by
        congr 1
        ring
    _ ≤ a1 * |cos (ω * q + φ') - cos (ω * q + φ)| +
          a2 * |cos (2 * ω * q + 2 * φ') - cos (2 * ω * q + 2 * φ + ξ)| := by
        refine (abs_add_le _ _).trans ?_
        rw [abs_mul, abs_mul, abs_of_nonneg ha1, abs_of_nonneg ha2]
    _ ≤ a1 * r + a2 * (2 * r + Δ) :=
        add_le_add (mul_le_mul_of_nonneg_left (c1.trans hφr) ha1)
          (mul_le_mul_of_nonneg_left (c2.trans c2') ha2)
    _ = _ := by ring

theorem conditionalMean_abs_le {X U : Type*} [Fintype X] [DecidableEq U] (P : Law X) (f : X → U)
    (hf : Function.Surjective f) (g : X → ℝ) {b : ℝ} (hb : ∀ x, |g x| ≤ b) (u : U) :
    |conditionalMean P f g u| ≤ b := by
  have hpos := code_mass_pos P f hf u
  unfold conditionalMean
  rw [abs_div, abs_of_pos hpos, div_le_iff₀ hpos]
  unfold codeMass fiberSum
  rw [mul_sum]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun x _ => ?_)
  split_ifs
  · rw [abs_mul, abs_of_pos (P.positive x), mul_one]
    nlinarith [hb x, P.positive x]
  · simp

/-- **The student's excess.** On a finite population, a student trained on teacher labels `T`
within `b` of the clean target `Y` uniformly has excess squared risk at most `b²`:
the excess is `E[(E[T − Y | U])²]`. -/
theorem student_excess {X U : Type*} [Fintype X] [Finite U] [DecidableEq U] (P : Law X)
    (f : X → U) (hf : Function.Surjective f) (T Y : X → ℝ) {b : ℝ} (hb : ∀ x, |T x - Y x| ≤ b) :
    expect P (fun x => (Y x - conditionalMean P f T (f x)) ^ 2) -
        expect P (fun x => (Y x - conditionalMean P f Y (f x)) ^ 2) =
      expect P (fun x => (conditionalMean P f (fun x => T x - Y x) (f x)) ^ 2) ∧
    expect P (fun x => (Y x - conditionalMean P f T (f x)) ^ 2) -
        expect P (fun x => (Y x - conditionalMean P f Y (f x)) ^ 2) ≤ b ^ 2 := by
  have hid := projection_identity P f hf Y (conditionalMean P f T)
  have hlin : ∀ u, conditionalMean P f (fun x => T x - Y x) u =
      conditionalMean P f T u - conditionalMean P f Y u := by
    intro u
    unfold conditionalMean
    rw [fiber_sub, sub_div]
  have heq : expect P (fun x => (Y x - conditionalMean P f T (f x)) ^ 2) -
      expect P (fun x => (Y x - conditionalMean P f Y (f x)) ^ 2) =
      expect P (fun x => (conditionalMean P f (fun x => T x - Y x) (f x)) ^ 2) := by
    rw [hid]
    simp only [hlin]
    unfold expect
    rw [add_sub_cancel_left]
    exact sum_congr rfl fun x _ => by ring
  refine ⟨heq, ?_⟩
  rw [heq]
  have hcm : ∀ x, (conditionalMean P f (fun x => T x - Y x) (f x)) ^ 2 ≤ b ^ 2 := fun x => by
    have h := conditionalMean_abs_le P f hf (fun x => T x - Y x) hb (f x)
    have hb0 : 0 ≤ b := (abs_nonneg _).trans (hb x)
    rw [← sq_abs]
    exact pow_le_pow_left₀ (abs_nonneg _) h 2
  calc expect P (fun x => (conditionalMean P f (fun x => T x - Y x) (f x)) ^ 2)
      ≤ expect P (fun _ => b ^ 2) :=
        sum_le_sum fun x _ => mul_le_mul_of_nonneg_left (hcm x) (P.positive x).le
    _ = b ^ 2 := by unfold expect; rw [← sum_mul, P.total, one_mul]

/-- **A branch slip, the samples.** Equally likely `φ = 0, π`, zero offset, `U = x[0]`, `q = 36`:
the slipped teacher's label `x_{φ+π}[36] = a₁ cos φ + a₂` against the clean
`x_φ[36] = −a₁ cos φ + a₂`, a bias of magnitude `2a₁`, and `U` separates the two phases. The
student's excess risk is `slip_student`. -/
theorem slip_contrast (a1 a2 : ℝ) (ha1 : 0 < a1) :
    let x : ℝ → ℕ → ℝ := fun φ n => synth a1 a2 (2 * π / 24) n φ 0
    (x 0 36 = -a1 + a2 ∧ x π 36 = a1 + a2) ∧
    (x (0 + π) 36 = a1 + a2 ∧ x (π + π) 36 = -a1 + a2) ∧
    x 0 0 ≠ x π 0 ∧
    ((x (0 + π) 36 - x 0 36) ^ 2 + (x (π + π) 36 - x π 36) ^ 2) / 2 = 4 * a1 ^ 2 := by
  intro x
  have c36 : ∀ φ : ℝ, x φ 36 = a1 * cos (3 * π + φ) + a2 * cos (6 * π + 2 * φ) := by
    intro φ
    simp only [x, synth]
    push_cast
    ring_nf
  have c0 : ∀ φ : ℝ, x φ 0 = a1 * cos φ + a2 * cos (2 * φ) := by
    intro φ
    simp only [x, synth]
    push_cast
    ring_nf
  have cn : ∀ n : ℕ, ∀ y : ℝ, y = n * π → cos y = (-1) ^ n := fun n y hy => by
    rw [hy, cos_nat_mul_pi]
  have v1 : x 0 36 = -a1 + a2 := by
    rw [c36, cn 3 _ (by push_cast; ring), cn 6 _ (by push_cast; ring)]
    norm_num
  have v2 : x π 36 = a1 + a2 := by
    rw [c36, cn 4 _ (by push_cast; ring), cn 8 _ (by push_cast; ring)]
    norm_num
  have v3 : x (0 + π) 36 = a1 + a2 := by
    rw [zero_add]
    exact v2
  have v4 : x (π + π) 36 = -a1 + a2 := by
    rw [c36, cn 5 _ (by push_cast; ring), cn 10 _ (by push_cast; ring)]
    norm_num
  have v5 : x 0 0 = a1 + a2 := by
    rw [c0, cn 0 _ (by push_cast; ring), cn 0 _ (by push_cast; ring)]
    norm_num
  have v6 : x π 0 = -a1 + a2 := by
    rw [c0, cn 1 _ (by push_cast; ring), cn 2 _ (by push_cast; ring)]
    norm_num
  refine ⟨⟨v1, v2⟩, ⟨v3, v4⟩, ?_, ?_⟩
  · rw [v5, v6]
    intro h
    linarith
  · rw [v1, v2, v3, v4]
    ring

/-- A conditional mean on an injective code reads the value back. -/
theorem conditionalMean_injective {X U : Type*} [Fintype X] [DecidableEq U] (P : Law X)
    {f : X → U} (hf : Function.Injective f) (g : X → ℝ) (x : X) :
    conditionalMean P f g (f x) = g x := by
  have hx := P.positive x
  have e : ∀ h : X → ℝ, (∑ y, if f y = f x then P.mass y * h y else 0) = P.mass x * h x := by
    intro h
    rw [sum_eq_single x]
    · simp
    · intro y _ hy
      rw [if_neg fun h' => hy (hf h')]
    · intro h'
      exact absurd (mem_univ x) h'
  unfold conditionalMean codeMass fiberSum
  rw [e, e]
  field_simp

/-- The two phases of the slip contrast. -/
def phaseOf (b : Bool) : ℝ := if b then π else 0

/-- The two phases, equally likely. -/
def twoPhase : Law Bool where
  mass _ := 1 / 2
  positive _ := by norm_num
  total := by norm_num [Fintype.sum_bool]

/-- The clean block of the slip contrast. -/
def slipBlock (a1 a2 φ : ℝ) (n : ℕ) : ℝ := synth a1 a2 (2 * π / 24) n φ 0

/-- The student's input `U = x[0]`, as a code onto its range. -/
def slipInput (a1 a2 : ℝ) (b : Bool) : Set.range (fun b => slipBlock a1 a2 (phaseOf b) 0) :=
  ⟨_, b, rfl⟩

open Classical in
/-- **A branch slip, the student.** On the two-phase population, the student sees `U = x[0]` and
learns the slipped label `T = x_{φ+π}[36]`; the clean target is `Y = x_φ[36]`. Through
`student_excess` its excess squared risk is `E[(E[T − Y | U])²] = 4a₁²`, attaining the bound `b²`
with `b = 2a₁`. -/
theorem slip_student (a1 a2 : ℝ) (ha1 : 0 < a1) :
    expect twoPhase (fun b => (slipBlock a1 a2 (phaseOf b) 36 -
        conditionalMean twoPhase (slipInput a1 a2)
          (fun b => slipBlock a1 a2 (phaseOf b + π) 36) (slipInput a1 a2 b)) ^ 2) -
      expect twoPhase (fun b => (slipBlock a1 a2 (phaseOf b) 36 -
        conditionalMean twoPhase (slipInput a1 a2)
          (fun b => slipBlock a1 a2 (phaseOf b) 36) (slipInput a1 a2 b)) ^ 2) = 4 * a1 ^ 2 ∧
    ∀ b, |slipBlock a1 a2 (phaseOf b + π) 36 - slipBlock a1 a2 (phaseOf b) 36| = 2 * a1 := by
  obtain ⟨⟨v1, v2⟩, ⟨v3, v4⟩, hsep, -⟩ := slip_contrast a1 a2 ha1
  have hT : ∀ b, slipBlock a1 a2 (phaseOf b + π) 36 - slipBlock a1 a2 (phaseOf b) 36 =
      if b then -(2 * a1) else 2 * a1 := by
    intro b
    cases b
    · simp only [phaseOf, Bool.false_eq_true, if_false]
      rw [show slipBlock a1 a2 (0 + π) 36 = a1 + a2 from v3,
        show slipBlock a1 a2 0 36 = -a1 + a2 from v1]
      ring
    · simp only [phaseOf, if_true]
      rw [show slipBlock a1 a2 (π + π) 36 = -a1 + a2 from v4,
        show slipBlock a1 a2 π 36 = a1 + a2 from v2]
      ring
  have hgap : ∀ b, |slipBlock a1 a2 (phaseOf b + π) 36 - slipBlock a1 a2 (phaseOf b) 36| =
      2 * a1 := by
    intro b
    rw [hT b]
    split_ifs
    · rw [abs_neg, abs_of_pos (by linarith)]
    · rw [abs_of_pos (by linarith)]
  have hinj : Function.Injective (slipInput a1 a2) := by
    intro b b' h
    have hv : slipBlock a1 a2 (phaseOf b) 0 = slipBlock a1 a2 (phaseOf b') 0 :=
      congrArg Subtype.val h
    have hs : slipBlock a1 a2 0 0 ≠ slipBlock a1 a2 π 0 := hsep
    cases b <;> cases b'
    · rfl
    · simp only [phaseOf, Bool.false_eq_true, if_false, if_true] at hv
      exact absurd hv hs
    · simp only [phaseOf, Bool.false_eq_true, if_false, if_true] at hv
      exact absurd hv.symm hs
    · rfl
  have hsurj : Function.Surjective (slipInput a1 a2) := by
    rintro ⟨_, b, rfl⟩
    exact ⟨b, rfl⟩
  have hst := student_excess twoPhase (slipInput a1 a2) hsurj
    (fun b => slipBlock a1 a2 (phaseOf b + π) 36) (fun b => slipBlock a1 a2 (phaseOf b) 36)
    (b := 2 * a1) (fun b => (hgap b).le)
  refine ⟨?_, hgap⟩
  rw [hst.1]
  simp only [conditionalMean_injective twoPhase hinj]
  unfold expect
  rw [Fintype.sum_bool]
  simp only [twoPhase, hT, if_true, Bool.false_eq_true, if_false]
  ring

/-- **The slip leaves the power fraction unchanged.** Shifting the phase by `π` flips the
fundamental's sign and leaves the second harmonic, so each component's power, and the fraction
carried by the fundamental, is unchanged. -/
theorem slip_fraction (a1 a2 ω φ : ℝ) (n : ℕ) :
    (a1 * cos (ω * n + (φ + π))) ^ 2 = (a1 * cos (ω * n + φ)) ^ 2 ∧
      a2 * cos (2 * ω * n + 2 * (φ + π)) = a2 * cos (2 * ω * n + 2 * φ) := by
  constructor
  · rw [← add_assoc, cos_add_pi]
    ring
  · rw [show 2 * ω * n + 2 * (φ + π) = (2 * ω * n + 2 * φ) + (1 : ℤ) * (2 * π) by push_cast; ring,
      cos_add_int_mul_two_pi]

/-! ### Section 4: the block and its bins -/

/-- The `j`-th bin of an `N`-sample block, `(2/N) Σ_{q<N} x[q] e^{−ijωq}` with `ω = 2π/N`. -/
def bin (N j : ℕ) (x : ℕ → ℝ) : ℂ :=
  (2 / N : ℂ) * ∑ q ∈ range N,
    (x q : ℂ) * Complex.exp (((-(j * (2 * π / N) * q) : ℝ) : ℂ) * Complex.I)

/-- A tone at harmonic `h` of the block's fundamental `ω = 2π/N`. -/
def tone (N h : ℕ) (θ : ℝ) (q : ℕ) : ℝ := cos (h * (2 * π / N) * q + θ)

/-- The clean voiced block of length `N`: `synth` at `ω = 2π/N`. -/
def cleanBlock (N : ℕ) (a1 a2 φ ξ : ℝ) (q : ℕ) : ℝ := synth a1 a2 (2 * π / N) q φ ξ

theorem cleanBlock_eq (N : ℕ) (a1 a2 φ ξ : ℝ) :
    cleanBlock N a1 a2 φ ξ = fun q => a1 * tone N 1 φ q + a2 * tone N 2 (2 * φ + ξ) q := by
  funext q
  simp only [cleanBlock, synth, tone, Nat.cast_one, one_mul, Nat.cast_ofNat, add_assoc]

/-- **Sums of roots of unity.** `Σ_{q<N} e^{i(kωq + c)}` vanishes unless `N ∣ k`. -/
theorem root_sum_zero {N : ℕ} {k : ℤ} (hk : ¬ (N : ℤ) ∣ k) (c : ℝ) :
    ∑ q ∈ range N, Complex.exp ((((k : ℝ) * (2 * π / N) * q + c : ℝ) : ℂ) * Complex.I) = 0 := by
  rcases Nat.eq_zero_or_pos N with rfl | hN
  · simp
  have hNc : (N : ℂ) ≠ 0 := by exact_mod_cast hN.ne'
  obtain ⟨r, hr⟩ : ∃ r, r = Complex.exp ((((k : ℝ) * (2 * π / N) : ℝ) : ℂ) * Complex.I) :=
    ⟨_, rfl⟩
  have hterm : ∀ q : ℕ, Complex.exp ((((k : ℝ) * (2 * π / N) * q + c : ℝ) : ℂ) * Complex.I) =
      Complex.exp ((c : ℂ) * Complex.I) * r ^ q := by
    intro q
    rw [hr, ← Complex.exp_nat_mul, ← Complex.exp_add]
    congr 1
    push_cast
    ring
  have hrN : r ^ N = 1 := by
    rw [hr, ← Complex.exp_nat_mul]
    convert Complex.exp_int_mul_two_pi_mul_I k using 2
    push_cast
    field_simp
  have hr1 : r ≠ 1 := by
    rw [hr]
    intro h
    obtain ⟨m, hm⟩ := Complex.exp_eq_one_iff.1 h
    have him : (k : ℝ) * (2 * π / N) = m * (2 * π) := by
      simpa using congrArg Complex.im hm
    have hNr : (N : ℝ) ≠ 0 := by exact_mod_cast hN.ne'
    rw [mul_div_assoc', div_eq_iff hNr] at him
    have h4 : (k : ℝ) = N * m :=
      mul_right_cancel₀ two_pi_ne (him.trans (by ring))
    exact hk ⟨m, by exact_mod_cast h4⟩
  rw [sum_congr rfl fun q _ => hterm q, ← mul_sum, geom_sum_eq hr1, hrN, sub_self, zero_div,
    mul_zero]

/-- `Σ_{q<N} e^{i(kωq + c)} = N e^{ic}` when `N ∣ k`. -/
theorem root_sum_dvd {N : ℕ} {k : ℤ} (hk : (N : ℤ) ∣ k) (c : ℝ) :
    ∑ q ∈ range N, Complex.exp ((((k : ℝ) * (2 * π / N) * q + c : ℝ) : ℂ) * Complex.I) =
      N * Complex.exp ((c : ℂ) * Complex.I) := by
  rcases Nat.eq_zero_or_pos N with rfl | hN
  · simp
  have hNc : (N : ℂ) ≠ 0 := by exact_mod_cast hN.ne'
  obtain ⟨m, rfl⟩ := hk
  have hterm : ∀ q : ℕ,
      Complex.exp (((((N * m : ℤ) : ℝ) * (2 * π / N) * q + c : ℝ) : ℂ) * Complex.I) =
        Complex.exp ((c : ℂ) * Complex.I) := by
    intro q
    have e : (((((N * m : ℤ) : ℝ) * (2 * π / N) * q + c : ℝ) : ℂ) * Complex.I) =
        ((m * q : ℤ) : ℂ) * (2 * π * Complex.I) + (c : ℂ) * Complex.I := by
      push_cast
      field_simp
    rw [e, Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, one_mul]
  rw [sum_congr rfl fun q _ => hterm q, sum_const, card_range, nsmul_eq_mul]

theorem cos_mul_exp (θ s : ℝ) :
    (cos θ : ℂ) * Complex.exp ((s : ℂ) * Complex.I) =
      (Complex.exp (((θ + s : ℝ) : ℂ) * Complex.I) +
        Complex.exp (((-θ + s : ℝ) : ℂ) * Complex.I)) / 2 := by
  have h1 : Complex.exp (((θ + s : ℝ) : ℂ) * Complex.I) =
      Complex.exp ((θ : ℂ) * Complex.I) * Complex.exp ((s : ℂ) * Complex.I) := by
    rw [← Complex.exp_add]
    congr 1
    push_cast
    ring
  have h2 : Complex.exp (((-θ + s : ℝ) : ℂ) * Complex.I) =
      Complex.exp (-(θ : ℂ) * Complex.I) * Complex.exp ((s : ℂ) * Complex.I) := by
    rw [← Complex.exp_add]
    congr 1
    push_cast
    ring
  rw [h1, h2, ← add_mul, ← Complex.two_cos, Complex.ofReal_cos]
  ring

/-- The bin of a tone: two root-of-unity sums, at `h − j` and at `−(h + j)`. -/
theorem bin_tone (N h j : ℕ) (θ : ℝ) :
    bin N j (tone N h θ) = (1 / N : ℂ) *
      (∑ q ∈ range N,
          Complex.exp (((((h - j : ℤ) : ℝ) * (2 * π / N) * q + θ : ℝ) : ℂ) * Complex.I) +
        ∑ q ∈ range N,
          Complex.exp (((((-(h + j : ℤ) : ℤ) : ℝ) * (2 * π / N) * q + -θ : ℝ) : ℂ) *
            Complex.I)) := by
  have hq : ∀ q : ℕ,
      ((tone N h θ q : ℝ) : ℂ) * Complex.exp (((-(j * (2 * π / N) * q) : ℝ) : ℂ) * Complex.I) =
        (Complex.exp (((((h - j : ℤ) : ℝ) * (2 * π / N) * q + θ : ℝ) : ℂ) * Complex.I) +
          Complex.exp (((((-(h + j : ℤ) : ℤ) : ℝ) * (2 * π / N) * q + -θ : ℝ) : ℂ) *
            Complex.I)) / 2 := by
    intro q
    have e1 : (h * (2 * π / N) * q + θ + -(j * (2 * π / N) * q) : ℝ) =
        ((h - j : ℤ) : ℝ) * (2 * π / N) * q + θ := by
      push_cast
      ring
    have e2 : (-(h * (2 * π / N) * q + θ) + -(j * (2 * π / N) * q) : ℝ) =
        ((-(h + j : ℤ) : ℤ) : ℝ) * (2 * π / N) * q + -θ := by
      push_cast
      ring
    rw [tone, cos_mul_exp, e1, e2]
  unfold bin
  rw [sum_congr rfl fun q _ => hq q, ← sum_div, sum_add_distrib]
  ring

/-- A tone read at its own bin returns its phasor `e^{iθ}`, provided `N ∤ 2h`. -/
theorem bin_tone_self {N h : ℕ} (hN : 0 < N) (hh : ¬ (N : ℤ) ∣ 2 * h) (θ : ℝ) :
    bin N h (tone N h θ) = Complex.exp ((θ : ℂ) * Complex.I) := by
  have hNc : (N : ℂ) ≠ 0 := by exact_mod_cast hN.ne'
  have h2 : ¬ (N : ℤ) ∣ -((h : ℤ) + h) := fun hd => hh (by rw [two_mul]; exact dvd_neg.1 hd)
  rw [bin_tone, root_sum_dvd (k := (h : ℤ) - h) (by simp) θ, root_sum_zero h2 (-θ), add_zero,
    ← mul_assoc, one_div, inv_mul_cancel₀ hNc, one_mul]

/-- A tone read at another bin returns zero, provided `N ∤ h − j` and `N ∤ h + j`. -/
theorem bin_tone_other {N h j : ℕ} (h1 : ¬ (N : ℤ) ∣ ((h : ℤ) - j))
    (h2 : ¬ (N : ℤ) ∣ ((h : ℤ) + j)) (θ : ℝ) : bin N j (tone N h θ) = 0 := by
  rw [bin_tone, root_sum_zero h1, root_sum_zero (fun hd => h2 (dvd_neg.1 hd)), add_zero, mul_zero]

theorem bin_lin (N j : ℕ) (c d : ℝ) (u v : ℕ → ℝ) :
    bin N j (fun q => c * u q + d * v q) = c * bin N j u + d * bin N j v := by
  simp only [bin, mul_sum]
  rw [← sum_add_distrib]
  refine sum_congr rfl fun q _ => ?_
  push_cast
  ring

theorem bin_add (N j : ℕ) (x w : ℕ → ℝ) : bin N j (x + w) = bin N j x + bin N j w := by
  have e : x + w = fun q => 1 * x q + 1 * w q := by
    funext q
    simp
  rw [e, bin_lin]
  push_cast
  ring

theorem not_dvd_small {N : ℕ} {k : ℤ} (hk0 : k ≠ 0) (hk : |k| < N) : ¬ (N : ℤ) ∣ k :=
  fun h => hk0 (Int.eq_zero_of_abs_lt_dvd h hk)

/-- **The first bin of the clean block** is `a₁e^{iφ}` for every `N ≥ 4`. -/
theorem bin_one_clean {N : ℕ} (hN : 4 ≤ N) (a1 a2 φ ξ : ℝ) :
    bin N 1 (cleanBlock N a1 a2 φ ξ) = a1 * Complex.exp ((φ : ℂ) * Complex.I) := by
  rw [cleanBlock_eq, bin_lin,
    bin_tone_self (by omega) (not_dvd_small (by norm_num) (by norm_num; omega)),
    bin_tone_other (not_dvd_small (by norm_num) (by norm_num; omega))
      (not_dvd_small (by norm_num) (by norm_num; omega))]
  ring

/-- **The second bin of the clean block** is `a₂e^{i(2φ+ξ)}` for every `N ≥ 5`. -/
theorem bin_two_clean {N : ℕ} (hN : 5 ≤ N) (a1 a2 φ ξ : ℝ) :
    bin N 2 (cleanBlock N a1 a2 φ ξ) = a2 * Complex.exp (((2 * φ + ξ : ℝ) : ℂ) * Complex.I) := by
  rw [cleanBlock_eq, bin_lin,
    bin_tone_other (not_dvd_small (by norm_num) (by norm_num; omega))
      (not_dvd_small (by norm_num) (by norm_num; omega)),
    bin_tone_self (by omega) (not_dvd_small (by norm_num) (by norm_num; omega))]
  ring

/-- **`N = 4` aliases the second harmonic.** Its conjugate lands in the same bin, and the second
bin reads the real number `2a₂cos(2φ + ξ)`. -/
theorem bin_two_aliased (a1 a2 φ ξ : ℝ) :
    bin 4 2 (cleanBlock 4 a1 a2 φ ξ) = ((2 * a2 * cos (2 * φ + ξ) : ℝ) : ℂ) := by
  rw [cleanBlock_eq, bin_lin, bin_tone_other (by norm_num) (by norm_num), bin_tone,
    root_sum_dvd (by norm_num), root_sum_dvd (by norm_num)]
  have h := Complex.two_cos (2 * (φ : ℂ) + ξ)
  push_cast
  linear_combination (-(a2 : ℂ)) * h

/-- **Sample noise moves a bin by at most `2η`.** This is the triangle inequality; it is not
sharp. -/
theorem bin_noise {N : ℕ} (hN : 0 < N) (j : ℕ) (x w : ℕ → ℝ) {η : ℝ}
    (hw : ∀ q < N, |w q| ≤ η) : ‖bin N j (x + w) - bin N j x‖ ≤ 2 * η := by
  rw [bin_add, add_sub_cancel_left]
  unfold bin
  rw [norm_mul]
  have hNr : (0 : ℝ) < N := by exact_mod_cast hN
  have h2N : ‖(2 / N : ℂ)‖ = 2 / N := by
    rw [norm_div, Complex.norm_natCast, Complex.norm_ofNat]
  have hsum : ‖∑ q ∈ range N,
      (w q : ℂ) * Complex.exp (((-(j * (2 * π / N) * q) : ℝ) : ℂ) * Complex.I)‖ ≤ N * η := by
    refine (norm_sum_le _ _).trans ?_
    have hterm : ∀ q ∈ range N,
        ‖(w q : ℂ) * Complex.exp (((-(j * (2 * π / N) * q) : ℝ) : ℂ) * Complex.I)‖ ≤ η :=
      fun q hq => by
        rw [norm_mul, Complex.norm_exp_ofReal_mul_I, mul_one, Complex.norm_real,
          Real.norm_eq_abs]
        exact hw q (mem_range.1 hq)
    refine (sum_le_sum hterm).trans ?_
    rw [sum_const, card_range, nsmul_eq_mul]
  rw [h2N]
  calc 2 / (N : ℝ) * ‖∑ q ∈ range N,
        (w q : ℂ) * Complex.exp (((-(j * (2 * π / N) * q) : ℝ) : ℂ) * Complex.I)‖
      ≤ 2 / N * (N * η) := mul_le_mul_of_nonneg_left hsum (by positivity)
    _ = 2 * η := by field_simp

/-- **From the block to the phase readings.** If every sample of the block is within `η` of the
clean block, `N ≥ 5` and `2η < aⱼ`, then the first bin's phase is within `arcsin(2η/a₁)` of `φ`
and the second's within `arcsin(2η/a₂)` of `2φ + ξ`. -/
theorem block_readings {N : ℕ} (hN : 5 ≤ N) {a1 a2 φ ξ η : ℝ} {w : ℕ → ℝ}
    (hw : ∀ q < N, |w q| ≤ η) (ha1 : 2 * η < a1) (ha2 : 2 * η < a2) :
    cdist (Complex.arg (bin N 1 (cleanBlock N a1 a2 φ ξ + w))) φ ≤ arcsin (2 * η / a1) ∧
      cdist (Complex.arg (bin N 2 (cleanBlock N a1 a2 φ ξ + w))) (2 * φ + ξ) ≤
        arcsin (2 * η / a2) := by
  have hN0 : 0 < N := by omega
  have hη : 0 ≤ η := (abs_nonneg _).trans (hw 0 hN0)
  have hn1 := bin_noise hN0 1 (cleanBlock N a1 a2 φ ξ) w hw
  have hn2 := bin_noise hN0 2 (cleanBlock N a1 a2 φ ξ) w hw
  rw [bin_one_clean (by omega)] at hn1
  rw [bin_two_clean hN] at hn2
  constructor
  · convert angle_error (θ := φ) (by linarith) ha1 hn1 using 3
    ring
  · convert angle_error (θ := 2 * φ + ξ) (by linarith) ha2 hn2 using 3
    ring

/-- **The block discharges the gate.** With the readings taken from the block, the gate's
certificate holds with `E = arcsin(2η/a₁)` and `α₂ = arcsin(2η/a₂)`. -/
theorem block_gate {N : ℕ} (hN : 5 ≤ N) {a1 a2 φ ξ η Δ c γ β : ℝ} {w : ℕ → ℝ}
    (hw : ∀ q < N, |w q| ≤ η) (ha1 : 2 * η < a1) (ha2 : 2 * η < a2) (hξ : |ξ| ≤ Δ)
    (hc : c = Complex.arg (bin N 1 (cleanBlock N a1 a2 φ ξ + w)))
    (hγ : γ = Complex.arg (bin N 2 (cleanBlock N a1 a2 φ ξ + w)))
    (hβ : β = γ / 2 ∨ β = γ / 2 + π)
    (hgate : arcsin (2 * η / a1) + (arcsin (2 * η / a2) + Δ) / 2 < π - cdist c β) :
    cdist β φ ≤ (arcsin (2 * η / a2) + Δ) / 2 := by
  obtain ⟨h1, h2⟩ := block_readings (φ := φ) (ξ := ξ) hN hw ha1 ha2
  subst hc hγ
  exact gate_certifies h1 h2 hξ hβ hgate

/-- **The block discharges the teacher's bound.** `teacher_error` with the readings taken from the
block. -/
theorem block_teacher_error {N : ℕ} (hN : 5 ≤ N) {a1 a2 φ ξ η Δ w1 w2 c γ : ℝ} {w : ℕ → ℝ}
    (hw : ∀ q < N, |w q| ≤ η) (ha1 : 2 * η < a1) (ha2 : 2 * η < a2) (hξ : |ξ| ≤ Δ)
    (hc : c = Complex.arg (bin N 1 (cleanBlock N a1 a2 φ ξ + w)))
    (hγ : γ = Complex.arg (bin N 2 (cleanBlock N a1 a2 φ ξ + w)))
    (hw1 : 0 < w1) (hw2 : 0 < w2) (hd4 : cdist c (nearestRoot c γ) < π / 4)
    (hgate : arcsin (2 * η / a1) + (arcsin (2 * η / a2) + Δ) / 2 <
      π - cdist c (nearestRoot c γ)) (k : ℕ) :
    cdist (descent (dloss w1 w2 c γ) (1 / (w1 + 4 * w2)) c k) φ ≤
      (arcsin (2 * η / a2) + Δ) / 2 + min (cdist c (nearestRoot c γ))
        (w1 * sin (cdist c (nearestRoot c γ)) /
          (w1 * cos (cdist c (nearestRoot c γ)) + 4 * w2 * cos (2 * cdist c (nearestRoot c γ)))) +
      (1 - (w1 * cos (cdist c (nearestRoot c γ)) + 4 * w2 * cos (2 * cdist c (nearestRoot c γ))) /
        (w1 + 4 * w2)) ^ k * cdist c (nearestRoot c γ) := by
  obtain ⟨h1, h2⟩ := block_readings (φ := φ) (ξ := ξ) hN hw ha1 ha2
  subst hc hγ
  exact teacher_error hw1 hw2 h1 h2 hξ hd4 hgate k

/-- **The slip example's bins.** The 24-sample block of the slip contrast reads `a₁e^{iφ}` and
`a₂e^{2iφ}`. -/
theorem slip_bins (a1 a2 φ : ℝ) :
    bin 24 1 (slipBlock a1 a2 φ) = a1 * Complex.exp ((φ : ℂ) * Complex.I) ∧
      bin 24 2 (slipBlock a1 a2 φ) = a2 * Complex.exp (((2 * φ : ℝ) : ℂ) * Complex.I) := by
  have e : slipBlock a1 a2 φ = cleanBlock 24 a1 a2 φ 0 := by
    funext n
    simp only [slipBlock, cleanBlock, Nat.cast_ofNat]
  rw [e, bin_one_clean (by norm_num), bin_two_clean (by norm_num), add_zero]
  exact ⟨rfl, rfl⟩

/-- **The slip in the bins.** On the slip contrast's two phases the first bin reads `±a₁` and the
second `a₂`: the slip `φ ↦ φ + π` flips the first bin and leaves the second. -/
theorem slip_bins_phase (a1 a2 : ℝ) (b : Bool) :
    bin 24 1 (slipBlock a1 a2 (phaseOf b)) = ((if b then -a1 else a1 : ℝ) : ℂ) ∧
      bin 24 2 (slipBlock a1 a2 (phaseOf b)) = a2 := by
  rw [(slip_bins a1 a2 (phaseOf b)).1, (slip_bins a1 a2 (phaseOf b)).2]
  cases b <;> simp [phaseOf, Complex.exp_pi_mul_I, Complex.exp_two_pi_mul_I]

/-- **The example from the block.** A 24-sample block with `a₁ = 1`, `a₂ = 2`, `|ξ| ≤ π/48` and
every sample within `sin(π/48)` of the clean block meets `example_improvement`'s reading budgets:
two joint steps from its own bins err by less than `π/12`. -/
theorem block_example (φ ξ : ℝ) {w : ℕ → ℝ} (hw : ∀ q < 24, |w q| ≤ sin (π / 48))
    (hξ : |ξ| ≤ π / 48) :
    let c := Complex.arg (bin 24 1 (cleanBlock 24 1 2 φ ξ + w))
    let γ := Complex.arg (bin 24 2 (cleanBlock 24 1 2 φ ξ + w))
    (cdist c (nearestRoot c γ) < π / 4 ∧
      π / 12 + (π / 48 + π / 48) / 2 < π - cdist c (nearestRoot c γ)) ∧
    cdist (nearestRoot c γ) φ ≤ π / 48 ∧
    cdist (descent (dloss 1 4 c γ) (1 / (1 + 4 * 4)) c 2) φ ≤
      π / 48 + (1 / 8 + (9 / 17) ^ 2) * (5 * π / 48) ∧
    π / 48 + (1 / 8 + (9 / 17) ^ 2) * (5 * π / 48) < π / 12 := by
  intro c γ
  have hpi := pi_pos
  have hs : 2 * sin (π / 48) ≤ sin (π / 12) := by
    have h1 := sin_le_self (x := π / 48) (by positivity)
    have h2 := mul_le_sin (x := π / 12) (by positivity) (by linarith)
    have h3 : 2 / π * (π / 12) = 1 / 6 := by field_simp; ring
    linarith [pi_le_four]
  have hn1 := bin_noise (N := 24) (by norm_num) 1 (cleanBlock 24 1 2 φ ξ) w hw
  have hn2 := bin_noise (N := 24) (by norm_num) 2 (cleanBlock 24 1 2 φ ξ) w hw
  rw [bin_one_clean (by norm_num), Complex.ofReal_one] at hn1
  rw [bin_two_clean (by norm_num), Complex.ofReal_ofNat] at hn2
  have h := example_improvement φ ξ _ _ hξ (hn1.trans hs) hn2
  have hz1 : z1 φ (bin 24 1 (cleanBlock 24 1 2 φ ξ + w) - 1 * Complex.exp ((φ : ℂ) * Complex.I)) =
      bin 24 1 (cleanBlock 24 1 2 φ ξ + w) := by
    unfold z1
    ring
  have hz2 : z2 φ ξ (bin 24 2 (cleanBlock 24 1 2 φ ξ + w) -
      2 * Complex.exp (((2 * φ + ξ : ℝ) : ℂ) * Complex.I)) =
      bin 24 2 (cleanBlock 24 1 2 φ ξ + w) := by
    unfold z2
    ring
  simp only [hz1, hz2] at h
  exact h

/-! ### Section 5: like for like, the single bin from the same samples -/

/-- **The single bin from the block, upper.** On the 24-sample instance the first bin's phase is
within `arcsin(2 sin(π/48))` of `φ`, and the branch root's `π/48` is at most half of that. -/
theorem single_bin_upper (φ ξ : ℝ) {w : ℕ → ℝ} (hw : ∀ q < 24, |w q| ≤ sin (π / 48)) :
    cdist (Complex.arg (bin 24 1 (cleanBlock 24 1 2 φ ξ + w))) φ ≤ arcsin (2 * sin (π / 48)) ∧
      π / 48 ≤ arcsin (2 * sin (π / 48)) / 2 := by
  have hpi := pi_pos
  have hs0 : 0 ≤ sin (π / 48) := sin_nonneg_of_nonneg_of_le_pi (by positivity) (by linarith)
  have hsle : sin (π / 48) ≤ π / 48 := sin_le (by positivity)
  have hpi4 : π ≤ 4 := pi_le_four
  obtain ⟨h1, -⟩ := block_readings (N := 24) (by norm_num) (a1 := 1) (a2 := 2) (φ := φ) (ξ := ξ)
    hw (by linarith) (by linarith)
  rw [div_one] at h1
  refine ⟨h1, ?_⟩
  have hsin2 : sin (π / 24) ≤ 2 * sin (π / 48) := by
    rw [show π / 24 = 2 * (π / 48) by ring, sin_two_mul]
    have := cos_le_one (π / 48)
    nlinarith
  have := Real.monotone_arcsin hsin2
  rw [arcsin_sin (by linarith) (by linarith)] at this
  linarith

/-- The angle `2π·q/24` of sample `q`. -/
def ang (q : ℕ) : ℝ := 2 * π / 24 * q

/-- The sign of a real number, as a real number. -/
def sgnR (x : ℝ) : ℝ := if 0 < x then 1 else if x < 0 then -1 else 0

theorem sgnR_mul_self (x : ℝ) : sgnR x * x = |x| := by
  unfold sgnR
  split_ifs with h1 h2
  · rw [abs_of_pos h1, one_mul]
  · rw [abs_of_neg h2]
    ring
  · have : x = 0 := by linarith
    simp [this]

theorem sgnR_neg (x : ℝ) : sgnR (-x) = -sgnR x := by
  unfold sgnR
  split_ifs <;> first | rfl | linarith

theorem abs_sgnR_le (x : ℝ) : |sgnR x| ≤ 1 := by
  unfold sgnR
  split_ifs <;> norm_num

/-- The sign noise `w_q = t·sgn(sin(2πq/24))`. -/
def signNoise (t : ℝ) (q : ℕ) : ℝ := t * sgnR (sin (ang q))

/-- `κ = (1/12)·Σ_{q<24} |sin(2πq/24)|`. -/
def kappa : ℝ := 1 / 12 * ∑ q ∈ range 24, |sin (ang q)|

theorem signNoise_le {t η : ℝ} (ht : |t| ≤ η) (q : ℕ) : |signNoise t q| ≤ η := by
  rw [signNoise, abs_mul]
  calc |t| * |sgnR (sin (ang q))| ≤ |t| * 1 :=
        mul_le_mul_of_nonneg_left (abs_sgnR_le _) (abs_nonneg t)
    _ ≤ η := by rw [mul_one]; exact ht

/-- The sign noise has no cosine part: `Σ_q sgn(sin a_q)·cos a_q = 0`, by `q ↦ 24 − q`. -/
theorem sum_sgn_cos : ∑ q ∈ range 24, sgnR (sin (ang q)) * cos (ang q) = 0 := by
  refine Finset.sum_involution (fun q _ => (24 - q) % 24) ?_ ?_ ?_ ?_
  · intro q hq
    rcases Nat.eq_zero_or_pos q with rfl | hq0
    · simp [ang, sgnR]
    · have hq' : q < 24 := mem_range.1 hq
      rw [show (24 - q) % 24 = 24 - q from Nat.mod_eq_of_lt (by omega)]
      have ha : ang (24 - q) = 2 * π - ang q := by
        unfold ang
        rw [Nat.cast_sub hq'.le]
        push_cast
        ring
      rw [ha, sin_two_pi_sub, cos_two_pi_sub, sgnR_neg]
      ring
  · intro q hq hne heq
    apply hne
    have hq' := mem_range.1 hq
    have h012 : q = 0 ∨ q = 12 := by omega
    rcases h012 with rfl | rfl
    · simp [ang, sgnR]
    · have h12 : ang 12 = π := by
        unfold ang
        push_cast
        ring
      rw [h12, sin_pi]
      simp [sgnR]
  · intro q _
    exact mem_range.2 (Nat.mod_lt _ (by norm_num))
  · intro q hq
    have := mem_range.1 hq
    omega

theorem exp_neg_mul_I_real (x : ℝ) :
    Complex.exp (((-x : ℝ) : ℂ) * Complex.I) = (cos x : ℂ) - (sin x : ℂ) * Complex.I := by
  rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin, Real.cos_neg, Real.sin_neg]
  push_cast
  ring

/-- **The sign noise in the first bin:** `bin 24 1 (t·sgn(sin)) = −i·κ·t`. -/
theorem bin_signNoise (t : ℝ) : bin 24 1 (signNoise t) = -((t * kappa : ℝ) : ℂ) * Complex.I := by
  unfold bin
  rw [sum_congr rfl fun q _ => (?_ : _ = ((t * (sgnR (sin (ang q)) * cos (ang q)) : ℝ) : ℂ) -
    ((t * |sin (ang q)| : ℝ) : ℂ) * Complex.I)]
  · rw [sum_sub_distrib, ← sum_mul, ← Complex.ofReal_sum, ← Complex.ofReal_sum, ← mul_sum,
      ← mul_sum, sum_sgn_cos]
    unfold kappa
    push_cast
    ring
  · simp only [signNoise, ang, Nat.cast_one, one_mul, Nat.cast_ofNat]
    rw [exp_neg_mul_I_real, ← sgnR_mul_self (sin (2 * π / 24 * q))]
    push_cast
    ring

/-- `Σ_{q<24} sin²(2πq/24) = 12`. -/
theorem sum_sin_sq : ∑ q ∈ range 24, sin (ang q) ^ 2 = 12 := by
  have h := root_sum_zero (N := 24) (k := 2) (by decide) 0
  have hre := congrArg Complex.re h
  rw [Complex.re_sum, Complex.zero_re] at hre
  simp only [Complex.exp_ofReal_mul_I_re] at hre
  have hc : ∑ q ∈ range 24, cos (2 * ang q) = 0 := by
    rw [← hre]
    refine sum_congr rfl fun q _ => ?_
    congr 1
    unfold ang
    push_cast
    ring
  have e : ∀ q : ℕ, sin (ang q) ^ 2 = 1 / 2 - cos (2 * ang q) / 2 := fun q => by
    rw [sin_sq, cos_sq]
    ring
  have hc2 : ∑ x ∈ range 24, cos (2 * ang x) / 2 = 0 := by rw [← sum_div, hc, zero_div]
  rw [sum_congr rfl fun q _ => e q, sum_sub_distrib, hc2]
  norm_num

/-- **`1 < κ < 2`.** -/
theorem kappa_bounds : 1 < kappa ∧ kappa < 2 := by
  have hpi := pi_pos
  have hpi4 : π ≤ 4 := pi_le_four
  have hs1 : 0 < sin (ang 1) := sin_pos_of_pos_of_lt_pi (by unfold ang; positivity)
    (by unfold ang; push_cast; linarith)
  have hs1' : sin (ang 1) < 1 := (sin_le (by unfold ang; positivity)).trans_lt
    (by unfold ang; push_cast; linarith)
  have hlt : ∑ q ∈ range 24, sin (ang q) ^ 2 < ∑ q ∈ range 24, |sin (ang q)| := by
    apply sum_lt_sum
    · intro q _
      have h1 := abs_sin_le_one (ang q)
      have h0 := abs_nonneg (sin (ang q))
      rw [← sq_abs]
      nlinarith
    · exact ⟨1, by simp, by rw [abs_of_pos hs1]; nlinarith⟩
  have hlt2 : ∑ q ∈ range 24, |sin (ang q)| < ∑ q ∈ range 24, (1 : ℝ) := by
    apply sum_lt_sum
    · intro q _
      exact abs_sin_le_one _
    · exact ⟨0, by simp, by simp [ang]⟩
  rw [sum_sin_sq] at hlt
  simp only [sum_const, card_range, nsmul_eq_mul, mul_one] at hlt2
  unfold kappa
  constructor <;> push_cast at hlt2 ⊢ <;> linarith

/-- **The common reading.** With `θ = arcsin(κη/a₁)`, the block at phase `+θ` with noise
`+η·sgn(sin)` and the block at phase `−θ` with noise `−η·sgn(sin)` have the same first bin
`a₁ cos θ`, for every `a₂` and `ξ`. -/
theorem common_reading {a1 a2 ξ η : ℝ} (ha1 : 0 < a1) (hη : 0 ≤ η) (hκη : kappa * η ≤ a1) :
    bin 24 1 (cleanBlock 24 a1 a2 (arcsin (kappa * η / a1)) ξ + signNoise η) =
        ((a1 * cos (arcsin (kappa * η / a1)) : ℝ) : ℂ) ∧
      bin 24 1 (cleanBlock 24 a1 a2 (-arcsin (kappa * η / a1)) ξ + signNoise (-η)) =
        ((a1 * cos (arcsin (kappa * η / a1)) : ℝ) : ℂ) := by
  have hk := kappa_bounds
  have hx1 : kappa * η / a1 ≤ 1 := by rw [div_le_one ha1]; exact hκη
  have hx0 : -1 ≤ kappa * η / a1 := by
    have : 0 ≤ kappa * η / a1 := div_nonneg (mul_nonneg (by linarith) hη) ha1.le
    linarith
  set θ := arcsin (kappa * η / a1) with hθ
  have hsin : a1 * sin θ = kappa * η := by
    rw [hθ, sin_arcsin hx0 hx1]
    field_simp
  have hsinC : (a1 : ℂ) * Complex.sin (θ : ℂ) = (kappa : ℂ) * (η : ℂ) := by
    rw [← Complex.ofReal_sin]
    exact_mod_cast hsin
  constructor
  · rw [bin_add, bin_one_clean (by norm_num), bin_signNoise, Complex.exp_mul_I,
      ← Complex.ofReal_cos, ← Complex.ofReal_sin]
    push_cast
    linear_combination Complex.I * hsinC
  · rw [bin_add, bin_one_clean (by norm_num), bin_signNoise, Complex.exp_mul_I,
      ← Complex.ofReal_cos, ← Complex.ofReal_sin, Real.cos_neg, Real.sin_neg]
    push_cast
    linear_combination -Complex.I * hsinC

/-- **The single bin from the block, lower.** For every estimator that reads only the first bin,
some sign `s` and some noise within `η` make it err by at least `θ = arcsin(κη/a₁)` at phase
`s·θ`. -/
theorem single_bin_lower {a1 a2 ξ η : ℝ} (ha1 : 0 < a1) (hη : 0 ≤ η) (hκη : kappa * η ≤ a1)
    (est : ℂ → ℝ) :
    ∃ s : ℝ, (s = 1 ∨ s = -1) ∧ ∃ w : ℕ → ℝ, (∀ q, |w q| ≤ η) ∧
      arcsin (kappa * η / a1) ≤ cdist (est (bin 24 1 (cleanBlock 24 a1 a2
        (s * arcsin (kappa * η / a1)) ξ + w))) (s * arcsin (kappa * η / a1)) := by
  obtain ⟨h1, h2⟩ := common_reading (a2 := a2) (ξ := ξ) ha1 hη hκη
  have hk := kappa_bounds
  set θ := arcsin (kappa * η / a1) with hθ
  have hθ0 : 0 ≤ θ := arcsin_nonneg.2 (div_nonneg (mul_nonneg (by linarith) hη) ha1.le)
  have hθπ : θ ≤ π / 2 := arcsin_le_pi_div_two _
  set e := est ((a1 * cos θ : ℝ) : ℂ) with he
  have hθθ : cdist θ (-θ) = 2 * θ := by
    rw [cdist_eq_abs (by rw [show θ - -θ = 2 * θ by ring, abs_of_nonneg (by linarith)]; linarith),
      show θ - -θ = 2 * θ by ring, abs_of_nonneg (by linarith)]
  have htri := cdist_triangle θ e (-θ)
  rw [hθθ, cdist_comm θ e] at htri
  have hadm : ∀ t, |t| ≤ η → ∀ q, |signNoise t q| ≤ η := fun t ht q => signNoise_le ht q
  by_cases hc : θ ≤ cdist e θ
  · refine ⟨1, Or.inl rfl, signNoise η, hadm η (by rw [abs_of_nonneg hη]), ?_⟩
    rw [one_mul, h1]
    exact hc
  · refine ⟨-1, Or.inr rfl, signNoise (-η), hadm (-η) (by rw [abs_neg, abs_of_nonneg hη]), ?_⟩
    rw [neg_one_mul, h2]
    linarith

/-- **The comparison on the instance.** With `a₁ = 1`, `a₂ = 2` and `η = sin(π/48)`, the single
bin's guaranteed error `θ = arcsin(κ sin(π/48))` lies strictly between the branch root's `π/48` and
the single bin's upper bound `arcsin(2 sin(π/48))`, and no estimator reading only the first bin does
better than `θ` on some admissible block. -/
theorem single_bin_lower_instance (ξ : ℝ) (est : ℂ → ℝ) :
    π / 48 < arcsin (kappa * sin (π / 48)) ∧
      arcsin (kappa * sin (π / 48)) < arcsin (2 * sin (π / 48)) ∧
      ∃ s : ℝ, (s = 1 ∨ s = -1) ∧ ∃ w : ℕ → ℝ, (∀ q, |w q| ≤ sin (π / 48)) ∧
        arcsin (kappa * sin (π / 48)) ≤ cdist (est (bin 24 1 (cleanBlock 24 1 2
          (s * arcsin (kappa * sin (π / 48))) ξ + w))) (s * arcsin (kappa * sin (π / 48))) := by
  have hpi := pi_pos
  have hpi4 : π ≤ 4 := pi_le_four
  have hk := kappa_bounds
  have hs0 : 0 < sin (π / 48) := sin_pos_of_pos_of_lt_pi (by positivity) (by linarith)
  have hsle : sin (π / 48) ≤ π / 48 := sin_le (by positivity)
  have hk1 : kappa * sin (π / 48) < 2 * sin (π / 48) := by nlinarith
  have hk2 : 2 * sin (π / 48) ≤ 1 := by linarith
  refine ⟨?_, arcsin_lt_arcsin (by nlinarith) hk1 hk2, ?_⟩
  · have := arcsin_lt_arcsin (by linarith) (show sin (π / 48) < kappa * sin (π / 48) by nlinarith)
      (by linarith)
    rwa [arcsin_sin (by linarith) (by linarith)] at this
  · simpa only [div_one] using single_bin_lower (a2 := 2) (ξ := ξ) (a1 := 1) one_pos hs0.le
      (by linarith) est

theorem arcsin_two_sin_lt : arcsin (2 * sin (π / 48)) < 0.132 := by
  have hpi := pi_pos
  have hp2 : π < 3.1416 := by linarith [pi_lt_d6]
  have hsle : sin (π / 48) ≤ π / 48 := sin_le (by positivity)
  have hs0 : 0 ≤ sin (π / 48) := sin_nonneg_of_nonneg_of_le_pi (by positivity) (by linarith)
  have hsin : 2 * sin (π / 48) < sin 0.132 := by
    have := sin_gt_sub_cube (x := 0.132) (by norm_num)
    norm_num at this
    linarith
  have := arcsin_lt_arcsin (by linarith) hsin (sin_le_one _)
  rwa [arcsin_sin (by linarith [pi_gt_three]) (by linarith [pi_gt_three])] at this

/-- **The joint steps with the block's own distance.** On the instance, the root's distance from
`c` is at most `arcsin(2 sin(π/48)) + π/48`, and `k` joint steps err by at most
`π/48 + (1/8 + (9/17)ᵏ)·d`. -/
theorem block_joint_steps (φ ξ : ℝ) {w : ℕ → ℝ} (hw : ∀ q < 24, |w q| ≤ sin (π / 48))
    (hξ : |ξ| ≤ π / 48) (k : ℕ) :
    cdist (Complex.arg (bin 24 1 (cleanBlock 24 1 2 φ ξ + w)))
        (nearestRoot (Complex.arg (bin 24 1 (cleanBlock 24 1 2 φ ξ + w)))
          (Complex.arg (bin 24 2 (cleanBlock 24 1 2 φ ξ + w)))) ≤
        arcsin (2 * sin (π / 48)) + π / 48 ∧
      cdist (descent (dloss 1 4 (Complex.arg (bin 24 1 (cleanBlock 24 1 2 φ ξ + w)))
          (Complex.arg (bin 24 2 (cleanBlock 24 1 2 φ ξ + w)))) (1 / (1 + 4 * 4))
          (Complex.arg (bin 24 1 (cleanBlock 24 1 2 φ ξ + w))) k) φ ≤
        π / 48 + (1 / 8 + (9 / 17) ^ k) *
          cdist (Complex.arg (bin 24 1 (cleanBlock 24 1 2 φ ξ + w)))
            (nearestRoot (Complex.arg (bin 24 1 (cleanBlock 24 1 2 φ ξ + w)))
              (Complex.arg (bin 24 2 (cleanBlock 24 1 2 φ ξ + w)))) := by
  obtain ⟨c, hc⟩ : ∃ c, c = Complex.arg (bin 24 1 (cleanBlock 24 1 2 φ ξ + w)) := ⟨_, rfl⟩
  obtain ⟨γ, hγ⟩ : ∃ γ, γ = Complex.arg (bin 24 2 (cleanBlock 24 1 2 φ ξ + w)) := ⟨_, rfl⟩
  rw [← hc, ← hγ]
  have hpi := pi_pos
  have hp3 := pi_gt_three
  have hp2 : π < 3.1416 := by linarith [pi_lt_d6]
  have hs0 : 0 ≤ sin (π / 48) := sin_nonneg_of_nonneg_of_le_pi (by positivity) (by linarith)
  have hsle : sin (π / 48) ≤ π / 48 := sin_le (by positivity)
  obtain ⟨h1, h2⟩ := block_readings (N := 24) (by norm_num) (a1 := 1) (a2 := 2) (φ := φ) (ξ := ξ)
    hw (by linarith) (by linarith)
  have hα : arcsin (2 * sin (π / 48) / 2) = π / 48 := by
    rw [mul_div_cancel_left₀ _ two_ne_zero, arcsin_sin (by linarith) (by linarith)]
  rw [div_one, ← hc] at h1
  rw [hα, ← hγ] at h2
  have hE := arcsin_two_sin_lt
  have hd : cdist c (nearestRoot c γ) ≤ arcsin (2 * sin (π / 48)) + π / 48 := by
    rcases root_near h2 hξ with hr | hr
    · calc cdist c (nearestRoot c γ) ≤ cdist c (γ / 2) := (nearestRoot_le c γ).1
        _ ≤ cdist c φ + cdist φ (γ / 2) := cdist_triangle _ _ _
        _ ≤ _ := by rw [cdist_comm φ]; linarith
    · calc cdist c (nearestRoot c γ) ≤ cdist c (γ / 2 + π) := (nearestRoot_le c γ).2
        _ ≤ cdist c φ + cdist φ (γ / 2 + π) := cdist_triangle _ _ _
        _ ≤ _ := by rw [cdist_comm φ]; linarith
  refine ⟨hd, ?_⟩
  set d := cdist c (nearestRoot c γ) with hd_def
  have hd0 : 0 ≤ d := cdist_nonneg _ _
  have hdsmall : d < 0.2 := by linarith
  have ht := block_teacher_error (N := 24) (by norm_num) (a1 := 1) (a2 := 2) (φ := φ) (ξ := ξ)
    (η := sin (π / 48)) (Δ := π / 48) (w1 := 1) (w2 := 4) hw (by linarith) (by linarith) hξ hc hγ
    one_pos (by norm_num) (by rw [← hd_def]; linarith)
    (by rw [div_one, hα, ← hd_def]; linarith) k
  rw [hα, ← hd_def] at ht
  have hcos1 : 1 - d ^ 2 / 2 ≤ cos d := one_sub_sq_div_two_le_cos
  have hcos2 : 1 - (2 * d) ^ 2 / 2 ≤ cos (2 * d) := one_sub_sq_div_two_le_cos
  have hμ : 8 ≤ 1 * cos d + 4 * 4 * cos (2 * d) := by nlinarith
  have hμ17 : 1 * cos d + 4 * 4 * cos (2 * d) ≤ 17 := by
    have := cos_le_one d
    have := cos_le_one (2 * d)
    linarith
  have hmin : min d (1 * sin d / (1 * cos d + 4 * 4 * cos (2 * d))) ≤ d / 8 := by
    refine (min_le_right _ _).trans ?_
    rw [div_le_div_iff₀ (by linarith) (by norm_num)]
    have := sin_le hd0
    nlinarith
  have hρ0 : 0 ≤ 1 - (1 * cos d + 4 * 4 * cos (2 * d)) / (1 + 4 * 4) := by
    rw [sub_nonneg, div_le_one (by norm_num)]
    linarith
  have hρ : 1 - (1 * cos d + 4 * 4 * cos (2 * d)) / (1 + 4 * 4) ≤ 9 / 17 := by
    rw [sub_le_iff_le_add, ← sub_le_iff_le_add', le_div_iff₀ (by norm_num)]
    linarith
  have hpow := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hρ0 hρ k) hd0
  nlinarith

/-- **Where the joint steps land.** With `d ≤ arcsin(2 sin(π/48)) + π/48 < 0.1975`, two joint steps
err by less than `0.146` and three by less than `0.120`. -/
theorem block_joint_values :
    arcsin (2 * sin (π / 48)) + π / 48 < 0.1975 ∧
      π / 48 + (1 / 8 + (9 / 17) ^ 2) * 0.1975 < 0.146 ∧
      π / 48 + (1 / 8 + (9 / 17) ^ 3) * 0.1975 < 0.120 := by
  have hE := arcsin_two_sin_lt
  have hp2 : π < 3.1416 := by linarith [pi_lt_d6]
  refine ⟨by linarith, by norm_num; linarith, by norm_num; linarith⟩

#print axioms clean_dloss
#print axioms clean_loss
#print axioms clean_global_min
#print axioms pi_excess
#print axioms pi_shift
#print axioms pi_strict_local_min
#print axioms basin_zero
#print axioms basin_pi
#print axioms flat_maximum
#print axioms strict_maximum
#print axioms half_period_symmetry
#print axioms hasDerivAt_loss
#print axioms angle_error
#print axioms single_bin_minimax
#print axioms root_near
#print axioms far_root
#print axioms gate_certifies
#print axioms iterate_bound
#print axioms teacher_error
#print axioms example_improvement
#print axioms example_two_bin_lower
#print axioms drift_obstruction
#print axioms drift_in_block
#print axioms teacher_sample_error
#print axioms student_excess
#print axioms slip_contrast
#print axioms conditionalMean_injective
#print axioms slip_student
#print axioms slip_fraction
#print axioms root_sum_zero
#print axioms root_sum_dvd
#print axioms bin_tone
#print axioms bin_tone_self
#print axioms bin_tone_other
#print axioms bin_one_clean
#print axioms bin_two_clean
#print axioms bin_two_aliased
#print axioms bin_noise
#print axioms block_readings
#print axioms block_gate
#print axioms block_teacher_error
#print axioms slip_bins
#print axioms slip_bins_phase
#print axioms block_example
#print axioms single_bin_upper
#print axioms sum_sgn_cos
#print axioms bin_signNoise
#print axioms sum_sin_sq
#print axioms kappa_bounds
#print axioms common_reading
#print axioms single_bin_lower
#print axioms single_bin_lower_instance
#print axioms arcsin_two_sin_lt
#print axioms block_joint_steps
#print axioms block_joint_values

end

end TimeFrequency.HarmonicPhase
