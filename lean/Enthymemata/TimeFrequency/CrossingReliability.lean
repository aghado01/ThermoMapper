import Enthymemata.TimeFrequency.CrossingHarmonic
import Mathlib.MeasureTheory.Integral.Bochner.Basic

/-! # Squared loss under a balanced, fallible historical cue -/

namespace TimeFrequency.Crossing
open MeasureTheory
noncomputable section

/-- A correct cell and a misleading cell for each of two equally frequent target signs. -/
def average (p : ℝ) (f : Bool → Bool → ℝ) :=
  (p*(f true true + f false false) + (1-p)*(f true false + f false true))/2

def gain (m p s : ℝ) := 2*m*(2*p-1)*s-s^2

/-- Conditional response laws in the four cells. Integrability is explicit for the
first two moments. Only positive-probability cells have calibrated means. -/
structure ScoringLaw where
  law : Bool → Bool → Measure ℝ
  probability : ∀ b r, IsProbabilityMeasure (law b r)
  first : ∀ b r, Integrable (fun y : ℝ ↦ y) (law b r)
  second : ∀ b r, Integrable (fun y : ℝ ↦ y^2) (law b r)

attribute [instance] ScoringLaw.probability

def cellMean (P : ScoringLaw) (b r : Bool) := ∫ y, y ∂P.law b r
def cellRisk (P : ScoringLaw) (b r : Bool) (z : ℝ) := ∫ y, (y-z)^2 ∂P.law b r
def risk (P : ScoringLaw) (p : ℝ) (f : Bool → ℝ) := average p fun b r ↦ cellRisk P b r (f r)

def calibrated (P : ScoringLaw) (p m : ℝ) :=
  ∀ b r, 0 < (if b = r then p else 1-p) → cellMean P b r = m * orientation b

private theorem cell_square (P : ScoringLaw) (b r : Bool) (z : ℝ) :
    cellRisk P b r z = cellRisk P b r 0 - 2*z*cellMean P b r + z^2 := by
  have hs (y : ℝ) : (y-z)^2 = (y^2 - (2*z)*y) + z^2 := by ring
  have hi := (P.first b r).const_mul (2*z)
  have h₂ := P.second b r
  simp only [cellRisk, cellMean, sub_zero]
  simp_rw [hs]
  have hsub : Integrable (fun y : ℝ ↦ y^2 - (2*z)*y) (P.law b r) := h₂.sub hi
  rw [integral_add hsub (integrable_const (z^2)), integral_sub h₂ hi,
    integral_const_mul, integral_const]
  simp

private theorem weighted_mean (P : ScoringLaw) {p m : ℝ} (hp : p ∈ Set.Icc 0 1)
    (hm : calibrated P p m) (b r : Bool) :
    let w := if b = r then p else 1-p
    w * cellMean P b r = w * (m * orientation b) := by
  dsimp only
  have hw : 0 ≤ (if b = r then p else 1-p) := by split <;> linarith [hp.1,hp.2]
  rcases hw.eq_or_lt with hz | h
  · rw [← hz, zero_mul, zero_mul]
  · rw [hm b r h]

theorem cue_mean (P : ScoringLaw) {p m : ℝ} (hp : p ∈ Set.Icc 0 1)
    (hm : calibrated P p m) (r : Bool) :
    p * cellMean P r r + (1-p) * cellMean P (!r) r = m*(2*p-1)*orientation r := by
  have h := weighted_mean P hp hm r r
  have k := weighted_mean P hp hm (!r) r
  cases r <;> simp only [Bool.not_true, Bool.not_false, if_true, Bool.true_eq_false,
    Bool.false_eq_true, if_false, orientation] at h k ⊢ <;> linarith

theorem risk_decomposition (P : ScoringLaw) {p m : ℝ} (hp : p ∈ Set.Icc 0 1)
    (hm : calibrated P p m) (f : Bool → ℝ) :
    let b := m*(2*p-1)
    risk P p f = risk P p (fun _ ↦ 0) - b^2 + ((f true-b)^2 + (f false+b)^2)/2 := by
  have ht := cue_mean P hp hm true
  have hf := cue_mean P hp hm false
  simp [orientation] at ht hf
  dsimp only
  unfold risk average
  dsimp only
  rw [cell_square P true true (f true), cell_square P false false (f false),
    cell_square P true false (f false), cell_square P false true (f true)]
  linear_combination -(f true)*ht - (f false)*hf

theorem pooled_excess (P : ScoringLaw) {p m : ℝ} (hp : p ∈ Set.Icc 0 1)
    (hm : calibrated P p m) (z : ℝ) :
    risk P p (fun _ ↦ z) - risk P p (fun r ↦ m*(2*p-1)*orientation r) =
      (m*(2*p-1))^2 + z^2 := by
  rw [risk_decomposition P hp hm, risk_decomposition P hp hm (fun r ↦ _ * orientation r)]
  simp [orientation]
  ring

theorem cue_gain (P : ScoringLaw) {p m : ℝ} (hp : p ∈ Set.Icc 0 1)
    (hm : calibrated P p m) (s : ℝ) :
    risk P p (fun _ ↦ 0) - risk P p (fun r ↦ s * orientation r) = gain m p s := by
  rw [risk_decomposition P hp hm (fun r ↦ _ * orientation r)]
  simp [orientation,gain]
  ring

theorem paired_loss (Y R s : ℝ) (hR : R ^ 2 = 1) : Y^2 - (Y-s*R)^2 = 2*s*(R*Y)-s^2 := by
  linear_combination -s^2*hR

theorem break_even {m s : ℝ} (hm : 0 < m) (hs : 0 < s) (p : ℝ) :
    (0 < gain m p s ↔ 1/2+s/(4*m) < p) ∧
    (gain m p s = 0 ↔ p = 1/2+s/(4*m)) ∧
    (gain m p s < 0 ↔ p < 1/2+s/(4*m)) := by
  have e : gain m p s = (4*m*s)*(p-(1/2+s/(4*m))) := by unfold gain; field_simp; ring
  rw [e]
  have hw : 0 < 4*m*s := by positivity
  simp [hw, hw.ne', mul_pos_iff_of_pos_left, mul_neg_iff, not_lt.mpr hw.le, sub_eq_zero]

theorem controls (m p s : ℝ) : gain m p 0 = 0 ∧ gain m (1/2) s = -s^2 := by
  norm_num [gain]

def bestStrength (m p cap : ℝ) := max 0 (min (m*(2*p-1)) cap)

theorem clipped_optimum {m p cap s : ℝ} (hs : s ∈ Set.Icc 0 cap) :
    gain m p s ≤ gain m p (bestStrength m p cap) := by
  have h0 := hs.1
  have h1 := hs.2
  unfold bestStrength gain
  rcases le_total (m*(2*p-1)) 0 with h | h
  · rw [min_eq_left (by linarith), max_eq_left h]
    nlinarith [mul_nonpos_of_nonpos_of_nonneg h h0, sq_nonneg s]
  · rcases le_total (m*(2*p-1)) cap with k | k
    · rw [min_eq_left k, max_eq_right h]
      nlinarith [sq_nonneg (s-m*(2*p-1))]
    · rw [min_eq_right k, max_eq_right (h0.trans h1)]
      nlinarith [mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr k), sq_nonneg (cap-s)]

theorem attainable_strength {c d s : ℝ} (hc : 0 < c) (hd : 0 < d)
    (hs : s ∈ Set.Icc 0 (strength c d)) :
    ∃ ρ ∈ Set.Icc (0:ℝ) 1, strength c (ρ*d) = s := by
  have hden : 0 < 2*c+d := by positivity
  have ht := (le_div_iff₀ hden).mp hs.2
  have h1 : s < 1 := lt_of_le_of_lt hs.2 ((div_lt_one hden).mpr (by linarith))
  have hp : 0 < d*(1-s) := mul_pos hd (sub_pos.mpr h1)
  refine ⟨2*c*s/(d*(1-s)), ⟨div_nonneg (by nlinarith [mul_nonneg hc.le hs.1]) hp.le,
    (div_le_one hp).mpr (by linarith only [ht])⟩, ?_⟩
  unfold strength
  field_simp [sub_ne_zero.mpr h1.ne']
  ring

theorem waveform_score (r b : Bool) {γ : ℝ} (hγ : 0 < γ) (c g : ℝ) :
    let x := recording r b γ
    (harmonic c g x.input - target γ x)^2 = (strength c g * orientation r - orientation b)^2 := by
  simp [harmonic, measured_endpoint r b hγ, target_eq r b hγ, mul_comm]

theorem reliability_examples :
    gain 1 1 (1/5) = 9/25 ∧ 1/2+(1/5)/(4*(1:ℝ)) = 11/20 ∧
    gain 1 (13/25) (1/5) = -3/125 ∧
    gain 1 (3/4) (strength 1 ((1/2)*(1/2))) > 0 ∧
    gain 1 (13/25) (strength 1 ((1/2)*(1/2))) < 0 := by norm_num [gain,strength]

theorem realized_gain {γ : ℝ} (hγ : 0 < γ) (p c g : ℝ) :
    average p (fun b r ↦ (target γ (recording r b γ))^2 -
      (harmonic c g (recording r b γ).input - target γ (recording r b γ))^2) =
      gain 1 p (strength c g) := by
  unfold average
  simp only [harmonic, measured_endpoint _ _ hγ, target_eq _ _ hγ,
    Option.map_some, Option.getD_some]
  simp [gain, orientation]
  ring

theorem clipped_attained {c d : ℝ} (hc : 0 < c) (hd : 0 < d) (m p : ℝ) :
    ∃ ρ ∈ Set.Icc (0:ℝ) 1, strength c (ρ*d) = bestStrength m p (strength c d) := by
  have hc' : 0 ≤ strength c d := by unfold strength; positivity
  exact attainable_strength hc hd ⟨le_max_left .., max_le hc' (min_le_right ..)⟩

theorem age_strength_range {c d : ℝ} (hc : 0 < c) (hd : 0 < d) (s : ℝ) :
    (∃ ρ ∈ Set.Icc (0:ℝ) 1, strength c (ρ*d) = s) ↔ s ∈ Set.Icc 0 (strength c d) := by
  constructor
  · rintro ⟨ρ,h,rfl⟩
    have hn := mul_nonneg h.1 hd.le
    refine ⟨div_nonneg hn (by linarith), ?_⟩
    rcases h.2.eq_or_lt with he | he
    · simp [he]
    · exact (strength_increases hc hn (by nlinarith [mul_pos (sub_pos.mpr he) hd])).le
  · exact attainable_strength hc hd

theorem present_optimal (P : ScoringLaw) {p m : ℝ} (hp : p ∈ Set.Icc 0 1)
    (hm : calibrated P p m) (z : ℝ) :
    risk P p (fun _ ↦ z) = risk P p (fun _ ↦ 0) + z^2 := by
  rw [risk_decomposition P hp hm]
  ring

theorem collapsed_code {Code : Type*} (encode : Bool → Code) (decode : Code → ℝ)
    (same : encode false = encode true) (P : ScoringLaw) {p m : ℝ} (hp : p ∈ Set.Icc 0 1)
    (hm : calibrated P p m) :
    risk P p (fun r ↦ decode (encode r)) - risk P p (fun r ↦ m*(2*p-1)*orientation r) =
      (m*(2*p-1))^2 + (decode (encode true))^2 := by
  have h : (fun r ↦ decode (encode r)) = fun _ ↦ decode (encode true) := by
    funext r
    cases r <;> simp [same]
  rw [h, pooled_excess P hp hm]

#print axioms present_optimal
#print axioms collapsed_code
#print axioms age_strength_range
#print axioms realized_gain
#print axioms clipped_attained
#print axioms cue_mean
#print axioms risk_decomposition
#print axioms pooled_excess
#print axioms cue_gain
#print axioms paired_loss
#print axioms break_even
#print axioms controls
#print axioms clipped_optimum
#print axioms attainable_strength
#print axioms waveform_score
#print axioms reliability_examples

end
end TimeFrequency.Crossing
