import Enthymemata.TimeFrequency.CrossingResolution
import Enthymemata.TimeFrequency.TwoSampleRecovery

/-!
# The size of a valid set when short windows lose a sign (conformal-audio slice 2)

The waveforms `(1, 0, 1)` and `(1, 0, −1)`, equally likely, share every singleton magnitude and both
powers of every adjacent two-sample frame, while their three-sample DC powers are `4` and `0`.

* `waveform_pair` (part 1): the shared short views and the two DC targets.
* `sign_indep_membership` (part 2): a set formed from the short views, independent calibration
  data and independent randomness has membership indicators independent of the fair sign.
* `coverage_eq_half_count` (part 2): `P(Y ∈ C) = 𝔼[card(C ∩ {0, 4})]/2` with counting measure on
  the two target values, so `1 − α` coverage needs `𝔼 card ≥ 2(1 − α)`, `1.9` at `95%`
  (`count_lower_bound`). `short_view_coverage` assembles it on the product of the fair sign and
  the calibration randomness.
* `mixture_sharp` (part 3): both values with probability `0.9`, the singleton `{4}` otherwise, has
  size `1.9` and coverage `0.95`. `extra_view` (part 3): the frequency-one powers `1` and `3`
  distinguish the signs, and a singleton covers with probability one.
-/

open MeasureTheory ProbabilityTheory
open scoped ENNReal

namespace TimeFrequency.ConformalAudio

open TimeFrequency.Crossing

noncomputable section

/-- The two waveforms: `(1, 0, 1)` on the plus sign, `(1, 0, −1)` on the minus sign. -/
def wave (s : Bool) : Fin 3 → ℝ := if s then ![1, 0, 1] else ![1, 0, -1]

/-- The held-back target: the unnormalized three-sample DC power. -/
def dcTarget (s : Bool) : ℝ := TimeFrequency.framePower (wave s) 0

/-- **Slice 2, part 1.** The two waveforms share every singleton magnitude and both powers of every
adjacent two-sample frame; their three-sample DC targets are `4` and `0`. -/
theorem waveform_pair :
    TimeFrequency.SameTwoSampleViews (wave true) (wave false) ∧ dcTarget true = 4 ∧
      dcTarget false = 0 := by
  refine ⟨(TimeFrequency.gap_witness 1 1 (by norm_num)).1, ?_, ?_⟩ <;>
    norm_num [dcTarget, wave, TimeFrequency.framePower_dc, Fin.sum_univ_three, Matrix.cons_val_two,
      Matrix.vecHead, Matrix.vecTail]

/-- The short views available to the predictor: singleton magnitudes and both powers of the two
adjacent frames. -/
def shortView (x : Fin 3 → ℝ) : (Fin 3 → ℝ) × (Fin 2 → Fin 2 → ℝ) :=
  (fun i => |x i|, fun u k => TimeFrequency.framePower ![x u.castSucc, x u.succ] k.val)

theorem shortView_eq : shortView (wave true) = shortView (wave false) := by
  obtain ⟨h1, h2⟩ := (TimeFrequency.gap_witness 1 1 (by norm_num)).1
  refine Prod.ext (funext fun i => (h1 i).symm) (funext fun u => funext fun k => ?_)
  exact (h2 u.castSucc u.succ (by simp) k).symm

/-- The fair sign. -/
def fairSign : Measure Bool := bern (1 / 2)

open Classical in
/-- The membership indicators of `0` and `4` in a set formed from the short views and `ω'` depend on
`ω'` alone, since the short views of the two waveforms agree. -/
theorem membership_factor {Ω' : Type*} (F : (Fin 3 → ℝ) × (Fin 2 → Fin 2 → ℝ) → Ω' → Set ℝ) :
    (fun ω : Bool × Ω' => (decide ((0 : ℝ) ∈ F (shortView (wave ω.1)) ω.2),
      decide ((4 : ℝ) ∈ F (shortView (wave ω.1)) ω.2))) =
      fun ω => (decide ((0 : ℝ) ∈ F (shortView (wave true)) ω.2),
        decide ((4 : ℝ) ∈ F (shortView (wave true)) ω.2)) := by
  funext ω
  rcases ω with ⟨s, ω'⟩
  cases s <;> simp only [shortView_eq]

open Classical in
/-- **Slice 2, part 2, the independence premise.** The sign is a fair coin independent of the
calibration data and algorithmic randomness `ω'`; the set is formed from the short views and `ω'`.
The membership indicators of `0` and `4` are then independent of the sign. -/
theorem sign_indep_membership {Ω' : Type*} [MeasurableSpace Ω'] (P' : Measure Ω')
    [IsProbabilityMeasure P'] (F : (Fin 3 → ℝ) × (Fin 2 → Fin 2 → ℝ) → Ω' → Set ℝ)
    (hF : ∀ v, Measurable fun ω' => (decide ((0 : ℝ) ∈ F v ω'), decide ((4 : ℝ) ∈ F v ω'))) :
    haveI : IsProbabilityMeasure fairSign := bern_isProb (by norm_num)
    (Prod.fst : Bool × Ω' → Bool) ⟂ᵢ[fairSign.prod P']
      fun ω => (decide ((0 : ℝ) ∈ F (shortView (wave ω.1)) ω.2),
        decide ((4 : ℝ) ∈ F (shortView (wave ω.1)) ω.2)) := by
  haveI : IsProbabilityMeasure fairSign := bern_isProb (by norm_num)
  rw [membership_factor]
  exact indepFun_prod (X := id) measurable_id (hF _)

variable {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω}

/-- The counting measure of `C ∩ {0, 4}`. -/
def twoCount (C : Set ℝ) : ℝ := by
  classical
  exact (if (0 : ℝ) ∈ C then 1 else 0) + (if (4 : ℝ) ∈ C then 1 else 0)

open Classical in
/-- **Slice 2, part 2.** With the sign fair and independent of the two membership indicators,
`P(Y ∈ C) = 𝔼[card(C ∩ {0, 4})]/2`, the counting measure on the two target values, whatever the
shape of `C`. -/
theorem coverage_eq_half_count [IsProbabilityMeasure P] {S : Ω → Bool} (hS : Measurable S)
    (hfair : P.real {ω | S ω = true} = 1 / 2) {C : Ω → Set ℝ}
    (hM : Measurable fun ω => (decide ((0 : ℝ) ∈ C ω), decide ((4 : ℝ) ∈ C ω)))
    (hind : S ⟂ᵢ[P] fun ω => (decide ((0 : ℝ) ∈ C ω), decide ((4 : ℝ) ∈ C ω))) :
    P.real {ω | (if S ω then (4 : ℝ) else 0) ∈ C ω} = (∫ ω, twoCount (C ω) ∂P) / 2 := by
  set M := fun ω => (decide ((0 : ℝ) ∈ C ω), decide ((4 : ℝ) ∈ C ω)) with hMdef
  have hT : MeasurableSet {ω | S ω = true} := hS (measurableSet_singleton true)
  have h0 : MeasurableSet {ω | (0 : ℝ) ∈ C ω} := by
    have e : {ω | (0 : ℝ) ∈ C ω} = M ⁻¹' ({true} ×ˢ Set.univ) := by
      ext ω
      simp only [hMdef, Set.mem_preimage, Set.mem_prod, Set.mem_singleton_iff, Set.mem_univ,
        and_true, decide_eq_true_eq, Set.mem_setOf_eq]
    rw [e]
    exact hM ((measurableSet_singleton true).prod MeasurableSet.univ)
  have h4 : MeasurableSet {ω | (4 : ℝ) ∈ C ω} := by
    have e : {ω | (4 : ℝ) ∈ C ω} = M ⁻¹' (Set.univ ×ˢ {true}) := by
      ext ω
      simp only [hMdef, Set.mem_preimage, Set.mem_prod, Set.mem_singleton_iff, Set.mem_univ,
        true_and, decide_eq_true_eq, Set.mem_setOf_eq]
    rw [e]
    exact hM (MeasurableSet.univ.prod (measurableSet_singleton true))
  have hfairR : P.real {ω | S ω = true} = 1 / 2 := hfair
  have hfalseR : P.real {ω | S ω = false} = 1 / 2 := by
    have : {ω | S ω = false} = {ω | S ω = true}ᶜ := by
      ext ω
      simp
    rw [this, measureReal_compl hT, probReal_univ, hfairR]
    norm_num
  -- independence of the sign events from the membership events
  have hi4 : P.real ({ω | S ω = true} ∩ {ω | (4 : ℝ) ∈ C ω}) =
      P.real {ω | S ω = true} * P.real {ω | (4 : ℝ) ∈ C ω} := by
    have h := hind.measure_inter_preimage_eq_mul {true} (Set.univ ×ˢ {true})
      (measurableSet_singleton _) (MeasurableSet.univ.prod (measurableSet_singleton _))
    have e1 : S ⁻¹' {true} = {ω | S ω = true} := rfl
    have e2 : M ⁻¹' (Set.univ ×ˢ {true}) = {ω | (4 : ℝ) ∈ C ω} := by
      ext ω
      simp only [hMdef, Set.mem_preimage, Set.mem_prod, Set.mem_singleton_iff, Set.mem_univ,
        true_and, decide_eq_true_eq, Set.mem_setOf_eq]
    rw [e1, e2] at h
    rw [measureReal_def, measureReal_def, measureReal_def, h, ENNReal.toReal_mul]
  have hi0 : P.real ({ω | S ω = false} ∩ {ω | (0 : ℝ) ∈ C ω}) =
      P.real {ω | S ω = false} * P.real {ω | (0 : ℝ) ∈ C ω} := by
    have h := hind.measure_inter_preimage_eq_mul {false} ({true} ×ˢ Set.univ)
      (measurableSet_singleton _) ((measurableSet_singleton _).prod MeasurableSet.univ)
    have e1 : S ⁻¹' {false} = {ω | S ω = false} := rfl
    have e2 : M ⁻¹' ({true} ×ˢ Set.univ) = {ω | (0 : ℝ) ∈ C ω} := by
      ext ω
      simp only [hMdef, Set.mem_preimage, Set.mem_prod, Set.mem_singleton_iff, Set.mem_univ,
        and_true, decide_eq_true_eq, Set.mem_setOf_eq]
    rw [e1, e2] at h
    rw [measureReal_def, measureReal_def, measureReal_def, h, ENNReal.toReal_mul]
  -- the coverage event splits by the sign
  have hsplit : {ω | (if S ω then (4 : ℝ) else 0) ∈ C ω} =
      ({ω | S ω = true} ∩ {ω | (4 : ℝ) ∈ C ω}) ∪ ({ω | S ω = false} ∩ {ω | (0 : ℝ) ∈ C ω}) := by
    ext ω
    cases h : S ω <;> simp [h]
  have hdisj : Disjoint ({ω | S ω = true} ∩ {ω | (4 : ℝ) ∈ C ω})
      ({ω | S ω = false} ∩ {ω | (0 : ℝ) ∈ C ω}) := by
    rw [Set.disjoint_left]
    intro ω h1 h2
    simp_all
  -- the expected count
  have hcount : ∫ ω, twoCount (C ω) ∂P =
      P.real {ω | (0 : ℝ) ∈ C ω} + P.real {ω | (4 : ℝ) ∈ C ω} := by
    have e : (fun ω => twoCount (C ω)) =
        fun ω => {ω | (0 : ℝ) ∈ C ω}.indicator 1 ω + {ω | (4 : ℝ) ∈ C ω}.indicator 1 ω := by
      funext ω
      simp only [twoCount, Set.indicator, Set.mem_setOf_eq, Pi.one_apply]
    rw [e, integral_add ((integrable_const 1).indicator h0) ((integrable_const 1).indicator h4),
      integral_indicator_one h0, integral_indicator_one h4]
  rw [hsplit, measureReal_union hdisj ((hS (measurableSet_singleton false)).inter h0), hi4, hi0,
    hfairR, hfalseR, hcount]
  ring

open Classical in
/-- **Slice 2, part 2, assembled.** A fair sign, independent calibration data and randomness `ω'`,
and any set formed from the short views and `ω'`: the probability that the set holds the held-back
DC target is half the expected number of target values it holds. -/
theorem short_view_coverage {Ω' : Type*} [MeasurableSpace Ω'] (P' : Measure Ω')
    [IsProbabilityMeasure P'] (F : (Fin 3 → ℝ) × (Fin 2 → Fin 2 → ℝ) → Ω' → Set ℝ)
    (hF : ∀ v, Measurable fun ω' => (decide ((0 : ℝ) ∈ F v ω'), decide ((4 : ℝ) ∈ F v ω'))) :
    (fairSign.prod P').real {ω | dcTarget ω.1 ∈ F (shortView (wave ω.1)) ω.2} =
      (∫ ω, twoCount (F (shortView (wave ω.1)) ω.2) ∂(fairSign.prod P')) / 2 := by
  haveI : IsProbabilityMeasure fairSign := bern_isProb (by norm_num)
  have hd : ∀ s, dcTarget s = if s then 4 else 0 := by
    intro s
    cases s
    · exact waveform_pair.2.2
    · exact waveform_pair.2.1
  have hM : Measurable fun ω : Bool × Ω' => (decide ((0 : ℝ) ∈ F (shortView (wave ω.1)) ω.2),
      decide ((4 : ℝ) ∈ F (shortView (wave ω.1)) ω.2)) := by
    rw [membership_factor]
    exact (hF _).comp measurable_snd
  have hfair : (fairSign.prod P').real {ω : Bool × Ω' | ω.1 = true} = 1 / 2 := by
    have e : {ω : Bool × Ω' | ω.1 = true} = {true} ×ˢ Set.univ := by
      ext ω
      simp
    rw [e, measureReal_prod_prod, probReal_univ, mul_one, fairSign, bern_real_true (by norm_num)]
  simp only [hd]
  exact coverage_eq_half_count measurable_fst hfair hM (sign_indep_membership P' F hF)

/-- **Slice 2, part 2, the bound.** Coverage `1 − α` needs at least `2(1 − α)` accepted target
values on average; at `95%` that is `1.9`. -/
theorem count_lower_bound {cov size α : ℝ} (hcov : cov = size / 2) (hα : 1 - α ≤ cov) :
    2 * (1 - α) ≤ size ∧ (2 * (1 - 0.05) : ℝ) = 1.9 := by
  constructor
  · linarith
  · norm_num

/-- **Slice 2, part 3, sharpness.** A fair sign independent of a coin of mean `0.9`; on heads both
values, on tails the singleton `{4}`. The expected count is `1.9` and the coverage `0.95`. -/
theorem mixture_sharp :
    let Q : Measure (Bool × Bool) := (bern (1 / 2)).prod (bern (9 / 10))
    let C : Bool × Bool → Set ℝ := fun ω => if ω.2 then {0, 4} else {4}
    ∫ ω, twoCount (C ω) ∂Q = 1.9 ∧
      Q.real {ω | (if ω.1 then (4 : ℝ) else 0) ∈ C ω} = 0.95 := by
  intro Q C
  haveI := bern_isProb (p := 1 / 2) (by norm_num)
  haveI := bern_isProb (p := 9 / 10) (by norm_num)
  have hc : ∀ ω : Bool × Bool, twoCount (C ω) = if ω.2 then 2 else 1 := by
    intro ω
    rcases ω with ⟨a, b⟩
    cases b <;> norm_num [twoCount, C]
  constructor
  · have e : (fun ω => twoCount (C ω)) = fun ω : Bool × Bool =>
        1 + ({ω : Bool × Bool | ω.2 = true}).indicator 1 ω := by
      funext ω
      rw [hc]
      rcases ω with ⟨a, b⟩
      cases b <;> simp [Set.indicator]
      norm_num
    have hm : MeasurableSet {ω : Bool × Bool | ω.2 = true} :=
      measurableSet_eq_fun measurable_snd measurable_const
    rw [e, integral_add (integrable_const 1) ((integrable_const 1).indicator hm),
      integral_const, probReal_univ, one_smul, integral_indicator_one hm]
    have hs : {ω : Bool × Bool | ω.2 = true} = Set.univ ×ˢ {true} := by
      ext ω
      simp
    rw [hs, measureReal_prod_prod, probReal_univ, one_mul, bern_real_true (by norm_num)]
    norm_num
  · have hs : {ω : Bool × Bool | (if ω.1 then (4 : ℝ) else 0) ∈ C ω} = ({false} ×ˢ {false})ᶜ := by
      ext ω
      rcases ω with ⟨a, b⟩
      cases a <;> cases b <;> norm_num [C]
    rw [hs, measureReal_compl ((measurableSet_singleton _).prod (measurableSet_singleton _)),
      probReal_univ, measureReal_prod_prod, bern_real_false (by norm_num),
      bern_real_false (by norm_num)]
    norm_num

/-- **Slice 2, part 3, the extra view.** The unnormalized frequency-one power of the three-point
DFT is `1` on `(1, 0, 1)` and `3` on `(1, 0, −1)`; reading it, the singleton
`{4}` or `{0}` covers the held-back DC target with probability one. -/
theorem extra_view :
    TimeFrequency.framePower (wave true) 1 = 1 ∧ TimeFrequency.framePower (wave false) 1 = 3 ∧
      ∀ s : Bool, dcTarget s ∈
        ({if TimeFrequency.framePower (wave s) 1 = 1 then (4 : ℝ) else 0} : Set ℝ) := by
  have hc : Real.cos (4 * Real.pi / 3) = -1 / 2 := by
    have : 4 * Real.pi / 3 = Real.pi / 3 + Real.pi := by ring
    rw [this, Real.cos_add_pi, Real.cos_pi_div_three]
    norm_num
  have hsn : Real.sin (4 * Real.pi / 3) ^ 2 = 3 / 4 := by
    have := Real.sin_sq_add_cos_sq (4 * Real.pi / 3)
    rw [hc] at this
    linarith
  have key : ∀ c : ℝ, TimeFrequency.framePower ![1, 0, c] 1 = 1 - c + c ^ 2 := by
    intro c
    have hv : (2 : Fin 3).val = 2 := rfl
    have e : -(2 * (Real.pi : ℂ) * (((1 : ℕ) : ℂ) * (((2 : Fin 3).val : ℕ) : ℂ) / ((3 : ℕ) : ℂ)) *
        Complex.I) = ((-(4 * Real.pi / 3) : ℝ) : ℂ) * Complex.I := by
      rw [hv]
      push_cast
      ring
    have hD : TimeFrequency.frameDFT ![1, 0, c] 1 =
        1 + (c : ℂ) * Complex.exp (((-(4 * Real.pi / 3) : ℝ) : ℂ) * Complex.I) := by
      simp only [TimeFrequency.frameDFT, Fin.sum_univ_three]
      rw [e]
      simp
    rw [TimeFrequency.framePower, hD, Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin,
      Real.cos_neg, Real.sin_neg, hc]
    generalize Real.sin (4 * Real.pi / 3) = sn at hsn ⊢
    rw [Complex.normSq_apply]
    simp
    linear_combination c ^ 2 * hsn
  have p1 : TimeFrequency.framePower (wave true) 1 = 1 := by
    rw [show wave true = ![1, 0, 1] from rfl, key]
    norm_num
  have p3 : TimeFrequency.framePower (wave false) 1 = 3 := by
    rw [show wave false = ![1, 0, -1] from rfl, key]
    norm_num
  refine ⟨p1, p3, fun s => ?_⟩
  cases s
  · rw [p3, (waveform_pair).2.2]
    norm_num
  · rw [p1, (waveform_pair).2.1]
    simp

#print axioms waveform_pair
#print axioms shortView_eq
#print axioms membership_factor
#print axioms sign_indep_membership
#print axioms coverage_eq_half_count
#print axioms short_view_coverage
#print axioms count_lower_bound
#print axioms mixture_sharp
#print axioms extra_view

end

end TimeFrequency.ConformalAudio
