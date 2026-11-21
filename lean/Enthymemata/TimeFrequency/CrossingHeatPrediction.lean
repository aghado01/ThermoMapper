import Enthymemata.TimeFrequency.CrossingHeatOperator
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Reindex
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.Inv

/-! # Conditioning on the two anchors of the reduced heat kernel -/

namespace TimeFrequency.Crossing
open Matrix Filter
open scoped Topology Matrix.Norms.Operator
noncomputable section

def anchorBlock (K : StarMatrix) (η : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![K 1 1 + η, K 1 2; K 2 1, K 2 2 + η]

/-- The two entries of the inverse multiply the fixed observed vector (1, -1). -/
def gp (K : StarMatrix) (η : ℝ) :=
  let B := (anchorBlock K η)⁻¹
  K 0 1 * (B 0 0 - B 0 1) + K 0 2 * (B 1 0 - B 1 1)

theorem adjugate_prediction (K : StarMatrix) (η : ℝ)
    (h₁ : K 0 1 + K 1 1 + K 1 2 = 1) (h₂ : K 0 2 + K 2 1 + K 2 2 = 1)
    (hs : K 1 2 = K 2 1) :
    gp K η = (1+η)*(K 0 1-K 0 2)/anchorMinor K η := by
  unfold gp
  simp [anchorBlock, Matrix.inv_def, Matrix.det_fin_two, Matrix.adjugate_fin_two,
    Ring.inverse_eq_inv, anchorMinor, div_eq_mul_inv, ← hs] at *
  linear_combination (K 0 1) * ((K 1 1 + η)*(K 2 2 + η)-K 1 2*K 1 2)⁻¹ * h₂ -
    (K 0 2) * ((K 1 1 + η)*(K 2 2 + η)-K 1 2*K 1 2)⁻¹ * h₁

def swapM (K : StarMatrix) := K.submatrix (Equiv.swap 1 2) (Equiv.swap 1 2)

theorem heat_swap (c g t : ℝ) :
    NormedSpace.exp ((-t) • swapM (lap c g)) = swapM (heat c g t) := by
  let e := Matrix.reindexAlgEquiv ℝ ℝ (Equiv.swap (1 : Fin 3) 2)
  have he (A : StarMatrix) : e A = swapM A := rfl
  have cont : Continuous (fun A : StarMatrix ↦ e A) := by
    simp only [he, swapM, Matrix.submatrix]
    fun_prop
  have h := NormedSpace.map_exp e cont ((-t) • lap c g)
  rw [map_smul, he, he] at h
  exact h.symm

theorem gp_swap (K : StarMatrix) (η : ℝ) : gp (swapM K) η = -gp K η := by
  simp [gp, anchorBlock, Matrix.inv_def, Matrix.det_fin_two, Matrix.adjugate_fin_two, swapM,
    Ring.inverse_eq_inv, Equiv.swap_apply_def,
    show (0 : Fin 3) ≠ 2 by decide]
  ring_nf

def decay (rate t : ℝ) := Real.exp (-t*rate)
def heatMinor (c g η t : ℝ) := minorValue (fastQuery c g (gap c g))
  (decay (slow c g) t) (decay (fast c g) t) η
def responseScale (c g η : ℝ) := (1+η)*g/(2*gap c g)
def amplitude (c g η t : ℝ) := responseScale c g η *
  (decay (slow c g) t - decay (fast c g) t) / heatMinor c g η t

theorem heat_conditioning {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (t η : ℝ) :
    (anchorBlock (heat c g t) η).det = heatMinor c g η t ∧
    gp (heat c g t) η = amplitude c g η t := by
  obtain ⟨h,h₁,h₂,hs,_,hm⟩ := spectral_entries c g (gap c g) (decay (slow c g) t)
    (decay (fast c g) t) (gap_pos hc hg).ne' (gap_sq hc hg)
  rw [heat_spectral hc hg]
  constructor
  · exact (show (anchorBlock _ η).det = _ from Matrix.det_fin_two _).trans (hm η)
  · change gp (spectralKernel c g (gap c g) (decay (slow c g) t) (decay (fast c g) t)) η = _
    rw [adjugate_prediction _ η h₁ h₂ hs, h, hm]
    unfold amplitude heatMinor responseScale
    ring

theorem minor_pos {c g η : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (hη : 0 ≤ η) (t : ℝ) :
    0 < heatMinor c g η t := by
  obtain ⟨hf,hb⟩ := projector_bounds hc hg
  have hq : 0 ≤ 2/3-fastQuery c g (gap c g) := sub_nonneg.mpr hb
  have h₁ : 0 ≤ 1-(2/3-fastQuery c g (gap c g)) := by linarith
  have h₂ : 0 ≤ 1-fastQuery c g (gap c g) := by linarith
  unfold heatMinor minorValue decay
  positivity

theorem heat_sign {c g η t : ℝ} (hc : 0 < c) (hg : 0 < g) (hη : 0 ≤ η) (ht : 0 < t) :
    0 < amplitude c g η t := by
  have hr := (eigen_rates hc hg.le).2
  have hdiff : 0 < decay (slow c g) t - decay (fast c g) t :=
    sub_pos.mpr (Real.exp_lt_exp.mpr (by nlinarith [mul_pos ht (sub_pos.mpr hr)]))
  exact div_pos (mul_pos (by unfold responseScale; have := gap_pos hc hg.le; positivity) hdiff)
    (minor_pos hc hg.le hη t)

theorem zero_heat (c g η t : ℝ) : amplitude c 0 η t = 0 ∧ amplitude c g η 0 = 0 := by
  simp [amplitude,responseScale,decay]

private theorem minor_at_zero (c g η : ℝ) : heatMinor c g η 0 = (1+η)^2 := by
  simp [heatMinor, minorValue, decay]
  ring

private theorem decay_deriv (r t : ℝ) : HasDerivAt (decay r) (-r * decay r t) t := by
  unfold decay
  convert ((hasDerivAt_id t).neg.mul_const r).exp using 1 <;> simp
  ring

theorem initial_slope {c g η : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (hη : 0 ≤ η) :
    HasDerivAt (amplitude c g η) (g/(1+η)) 0 := by
  have den : DifferentiableAt ℝ (heatMinor c g η) 0 := by
    unfold heatMinor minorValue decay
    fun_prop
  have h := (((decay_deriv (slow c g) 0).sub (decay_deriv (fast c g) 0)).const_mul
    (responseScale c g η)).div den.hasDerivAt (minor_pos hc hg hη 0).ne'
  convert h using 1 <;> try rfl
  simp [decay, minor_at_zero, responseScale, slow, fast]
  have hd := (gap_pos hc hg).ne'
  have he : 1+η ≠ 0 := by positivity
  field_simp
  ring

private theorem decay_limit {r : ℝ} (hr : 0 < r) : Tendsto (decay r) atTop (𝓝 0) := by
  have h := Real.tendsto_exp_neg_atTop_nhds_zero.comp
    ((tendsto_mul_const_atTop_of_pos hr).2 tendsto_id)
  change Tendsto (fun t : ℝ ↦ Real.exp (-t*r)) _ _
  convert h using 1
  funext t
  simp [mul_comm]

theorem minor_limit {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (η : ℝ) :
    Tendsto (heatMinor c g η) atTop (𝓝 (η*(η+2/3))) := by
  obtain ⟨hl,hf⟩ := eigen_rates hc hg
  have H : Continuous (fun x : ℝ × ℝ ↦ minorValue (fastQuery c g (gap c g)) x.1 x.2 η) := by
    unfold minorValue
    fun_prop
  have h := H.continuousAt.tendsto.comp ((decay_limit hl).prodMk_nhds (decay_limit (hl.trans hf)))
  convert h using 1
  · rfl
  · congr 1
    simp [minorValue]
    ring

theorem noisy_limit {c g η : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (hη : 0 < η) :
    Tendsto (amplitude c g η) atTop (𝓝 0) := by
  obtain ⟨hl,hf⟩ := eigen_rates hc hg
  have h := (((decay_limit hl).sub (decay_limit (hl.trans hf))).const_mul
    (responseScale c g η)).div (minor_limit hc hg η) (by positivity)
  convert h using 1 <;> first | rfl | simp

theorem noiseless_minor_identity (c g t : ℝ) :
    anchorMinor (heat c g t) 0 = (heat c g t).det * ((heat c g t)⁻¹ 0 0) := by
  let K := heat c g t
  have hd : K.det ≠ 0 := (K.isUnit_iff_isUnit_det.mp (NormedSpace.isUnit_exp _)).ne_zero
  change anchorMinor K 0 = K.det * (K⁻¹ 0 0)
  simp [Matrix.inv_def, Matrix.adjugate_fin_three, Ring.inverse_eq_inv, anchorMinor, hd]

theorem noiseless_limit {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) :
    Tendsto (amplitude c g 0) atTop (𝓝 (3*g/(2*c+g+2*gap c g))) := by
  obtain ⟨hl,hr⟩ := eigen_rates hc hg
  let f := fastQuery c g (gap c g)
  let C := responseScale c g 0
  have hf : 0 < f := (projector_bounds hc hg).1
  let Q := decay (fast c g - slow c g)
  let F := decay (fast c g)
  have hQ := decay_limit (sub_pos.mpr hr)
  have hF := decay_limit (hl.trans hr)
  have factor (t : ℝ) : F t = decay (slow c g) t * Q t := by
    unfold F Q decay
    rw [← Real.exp_add]
    congr 1
    ring
  have eqn (t : ℝ) : amplitude c g 0 t =
      C*(1-Q t)/(F t/3 + f + Q t*(2/3-f)) := by
    change C * (decay (slow c g) t - F t) / minorValue f (decay (slow c g) t) (F t) 0 = _
    have he : 0 < decay (slow c g) t := Real.exp_pos _
    have hden : minorValue f (decay (slow c g) t) (F t) 0 =
        decay (slow c g) t * (F t/3 + f + Q t*(2/3-f)) := by
      unfold minorValue
      linear_combination (2/3-f) * factor t
    rw [hden, show C*(decay (slow c g) t - F t) = decay (slow c g) t * (C*(1-Q t)) by
      linear_combination -C * factor t, mul_div_mul_left _ _ he.ne']
  have H : ContinuousAt (fun x : ℝ × ℝ ↦ C*(1-x.1)/(x.2/3 + f + x.1*(2/3-f))) (0,0) := by
    fun_prop (disch := simp [hf.ne'])
  have h := H.tendsto.comp (hQ.prodMk_nhds hF)
  have hd := (gap_pos hc hg).ne'
  have hv : C/f = 3*g/(2*c+g+2*gap c g) := by
    dsimp [C,f,responseScale,fastQuery]
    field_simp
    ring
  rw [funext eqn]
  simpa [Function.comp_def, Q, F, hv] using h

#print axioms adjugate_prediction
#print axioms heat_swap
#print axioms gp_swap
#print axioms heat_conditioning
#print axioms minor_pos
#print axioms heat_sign
#print axioms zero_heat
#print axioms initial_slope
#print axioms minor_limit
#print axioms noisy_limit
#print axioms noiseless_minor_identity
#print axioms noiseless_limit

end
end TimeFrequency.Crossing
