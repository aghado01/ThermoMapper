import Enthymemata.TimeFrequency.CrossingHeatPrediction
import Enthymemata.TimeFrequency.CrossingReliability

/-! # Certified fixed-tuning GP and harmonic predictions on the same masked recording -/

namespace TimeFrequency.Crossing
noncomputable section

/-- The exponentiated star is precisely the boundary form obtained by eliminating history. -/
theorem lap_reduced (c g z p n : ℝ) :
    let x : Fin 3 → ℝ := ![z,p,n]
    dotProduct x ((lap c g).mulVec x) = reduced c g true z p n ∧
    dotProduct x ((swapM (lap c g)).mulVec x) = reduced c g false z p n := by
  simp [dotProduct, Matrix.mulVec, Fin.sum_univ_succ, lap, swapM, Equiv.swap_apply_def,
    reduced, Matrix.cons_val_two, Matrix.vecHead, Matrix.vecTail, show (0 : Fin 3) ≠ 2 by decide]
  constructor <;> ring

/-- Rational Taylor sums bound four scalar exponentials bracketing the two eigenmodes. -/
private theorem exp_bounds :
    74505/100000 < Real.exp (-29429/100000) ∧ Real.exp (-29427/100000) < 74509/100000 ∧
    38452/100000 < Real.exp (-95573/100000) ∧ Real.exp (-95571/100000) < 38455/100000 := by
  have h (x : ℝ) (hx : |x| ≤ 1) := abs_le.mp (Real.exp_bound hx (n := 10) (by decide))
  obtain ⟨a,_⟩ := h (-29429/100000) (by norm_num)
  obtain ⟨_,b⟩ := h (-29427/100000) (by norm_num)
  obtain ⟨j,_⟩ := h (-95573/100000) (by norm_num)
  obtain ⟨_,k⟩ := h (-95571/100000) (by norm_num)
  norm_num [Finset.sum_range_succ, Nat.factorial_succ] at a b j k
  exact ⟨by linarith, by linarith, by linarith, by linarith⟩

/-- Age one and unit full-graph conductances, with diffusion time 1/4 and GP noise one. -/
def unitGP := amplitude 1 (seriesWeight 1 1) 1 (1/4)

theorem certified_amplitude : 436/10000 < unitGP ∧ unitGP < 438/10000 := by
  let d := gap 1 (1/2)
  let E := decay (slow 1 (1/2)) (1/4)
  let F := decay (fast 1 (1/2)) (1/4)
  let f := fastQuery 1 (1/2) d
  have hd := gap_pos (by norm_num : (0:ℝ) < 1) (by norm_num : (0:ℝ) ≤ 1/2)
  have hsq := gap_sq (by norm_num : (0:ℝ) < 1) (by norm_num : (0:ℝ) ≤ 1/2)
  change 0 < d at hd
  change d^2 = _ at hsq
  have dlo : 132287/100000 < d := by nlinarith
  have dhi : d < 132288/100000 := by nlinarith
  obtain ⟨a,b,j,k⟩ := exp_bounds
  have e₁ : 74505/100000 ≤ E := a.le.trans (Real.exp_le_exp.mpr
    (show -29429/100000 ≤ -(1/4)*(2*1+1/2-d) by linarith))
  have e₂ : E ≤ 74509/100000 := (Real.exp_le_exp.mpr
    (show -(1/4)*(2*1+1/2-d) ≤ -29427/100000 by linarith)).trans b.le
  have f₁ : 38452/100000 ≤ F := j.le.trans (Real.exp_le_exp.mpr
    (show -95573/100000 ≤ -(1/4)*(2*1+1/2+d) by linarith))
  have f₂ : F ≤ 38455/100000 := (Real.exp_le_exp.mpr
    (show -(1/4)*(2*1+1/2+d) ≤ -95571/100000 by linarith)).trans k.le
  have q₁ : 64829/100000 ≤ f := (le_div_iff₀ (by positivity : 0 < 6*d)).mpr (by linarith)
  have q₂ : f ≤ 64832/100000 := (div_le_iff₀ (by positivity : 0 < 6*d)).mpr (by linarith)
  let B := minorValue f E F 1
  have hb : B = 5/3 + E*(1/3+2*f) + F*(5/3-2*f) + E*F/3 := by dsimp [B,minorValue]; ring
  have bound (x y u v : ℝ) (hx : 0 ≤ x) (hu : 0 ≤ u) (hxy : x ≤ y) (huv : u ≤ v) :
      x*u ≤ y*v := mul_le_mul hxy huv hu (hx.trans hxy)
  have b₁ : 3117/1000 ≤ B := by
    rw [hb]
    linarith only [bound _ _ _ _ (by norm_num) (by norm_num) e₁
      (show 1/3+2*(64829/100000) ≤ 1/3+2*f by linarith),
      bound _ _ _ _ (by norm_num) (by norm_num) f₁
      (show 5/3-2*(64832/100000) ≤ 5/3-2*f by linarith),
      bound _ _ _ _ (by norm_num) (by norm_num) e₁ f₁]
  have b₂ : B ≤ 3121/1000 := by
    rw [hb]
    linarith only [bound _ _ _ _ (by linarith) (by linarith) e₂
      (show 1/3+2*f ≤ 1/3+2*(64832/100000) by linarith),
      bound _ _ _ _ (by linarith) (by linarith) f₂
      (show 5/3-2*f ≤ 5/3-2*(64829/100000) by linarith),
      bound _ _ _ _ (by linarith) (by linarith) e₂ f₂]
  have Bpos : 0 < B := by linarith
  have heq : unitGP = (E-F)/(2*d*B) := by
    rw [unitGP, unit_harmonic.1]
    change (1+1)*(1/2)/(2*d)*(E-F)/B = _
    ring
  rw [heq, lt_div_iff₀ (by positivity), div_lt_iff₀ (by positivity)]
  have lb := bound _ _ _ _ (by norm_num) (by norm_num) dlo.le b₁
  have ub := bound _ _ _ _ hd.le Bpos.le dhi.le b₂
  constructor <;> linarith

theorem fixed_tuning_risks :
    0 < gain 1 1 unitGP ∧ gain 1 1 unitGP < gain 1 1 (1/5) ∧
    gain 1 (13/25) (1/5) < 0 ∧ 0 < gain 1 (13/25) unitGP := by
  obtain ⟨hl,hu⟩ := certified_amplitude
  unfold gain
  have hk := mul_pos (by linarith : 0 < unitGP) (by linarith : 0 < 2/25-unitGP)
  refine ⟨?_,?_,by norm_num,?_⟩ <;> nlinarith [sq_nonneg unitGP]

def heatForecast (c g η t : ℝ) (x : Available) :=
  match endpoint x with
  | some true => gp (heat c g t) η
  | some false => gp (swapM (heat c g t)) η
  | none => gp (heat c 0 t) η

theorem forecast_on_waveform {c g γ : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (hγ : 0 < γ)
    (η t : ℝ) (r b : Bool) :
    heatForecast c g η t (recording r b γ).input = amplitude c g η t * orientation r ∧
    target γ (recording r b γ) = orientation b ∧
    heatForecast c g η t (erase (recording r b γ)).input = 0 := by
  cases r <;> simp [heatForecast, measured_endpoint _ _ hγ, erased_endpoint, gp_swap,
    (heat_conditioning hc hg t η).2, (heat_conditioning hc le_rfl t η).2, (zero_heat c g η t).1,
    orientation, target_eq _ _ hγ]

theorem gp_realized_gain {c g γ : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (hγ : 0 < γ) (p η t : ℝ) :
    average p (fun b r ↦ (target γ (recording r b γ))^2 -
      (heatForecast c g η t (recording r b γ).input - target γ (recording r b γ))^2) =
      gain 1 p (amplitude c g η t) := by
  unfold average
  simp only [(forecast_on_waveform hc hg hγ η t _ _).1, target_eq _ _ hγ]
  simp [orientation,gain]
  ring

#print axioms lap_reduced
#print axioms certified_amplitude
#print axioms fixed_tuning_risks
#print axioms forecast_on_waveform
#print axioms gp_realized_gain

end
end TimeFrequency.Crossing
