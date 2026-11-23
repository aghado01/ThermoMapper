import Enthymemata.ConformalValidity
import Mathlib.MeasureTheory.Function.ConditionalExpectation.PullOut
import Mathlib.Probability.ConditionalExpectation
import Mathlib.Probability.Independence.Basic
import Mathlib.Probability.Independence.InfinitePi

/-!
# Does a stated continuation probability agree with the held-back audio? (slice 6)

A teacher issues `p ∈ [0, 1]` for the agreement event `B = 1{RY > 0}` before the held-back band is
heard. With a uniform jitter `U` independent of the pre-outcome information and the outcome, the
randomized transform is `V = (1 − p)U` on disagreement and `V = 1 − p + pU` on agreement.

* `one_step`: `p·P(V ≤ x | B = 1) + (1 − p)·P(V ≤ x | B = 0) = clamp(x)`, by the weighted
  interval calculation `Conformal.clamp_add` of §M-2, including `p = 0, 1`.
* `pit_cond_uniform`: if `P(B = 1 | ℋ) = p` and `U` is independent of `ℋ ⊔ σ(B)`, then
  `P(A ∩ {V ≤ x}) = P(A)·clamp(x)` for every `A ∈ ℋ`: `V` is uniform given `ℋ`.
* `pit_joint_uniform`: when each step's pre-outcome information holds the earlier transformed
  values, the prefix `(V₀, …, V_{n−1})` has the product uniform law at every horizon, which is the
  joint-law premise of `Conformal.ville`. `forecast_ville` is the anytime alarm.
* `lowest_tenth`: true agreement `13/25` under a constant forecast `9/10` puts mass `12/25` in
  `{V ≤ 1/10}`.
-/

open MeasureTheory ProbabilityTheory
open scoped ENNReal

namespace TimeFrequency.Crossing

noncomputable section

/-- The uniform law on `[0, 1]`. -/
abbrev unif : Measure ℝ := volume.restrict (Set.Icc 0 1)

instance : IsProbabilityMeasure unif :=
  ⟨by rw [Measure.restrict_apply_univ, Real.volume_Icc]; norm_num⟩

/-- The randomized transform: `(1 − p)u` on disagreement, `1 − p + pu` on agreement. -/
def pitValue (q : ℝ) (b : Bool) (v : ℝ) : ℝ := if b then 1 - q + q * v else (1 - q) * v

theorem measurable_pitValue :
    Measurable fun z : ℝ × Bool × ℝ => pitValue z.1 z.2.1 z.2.2 := by
  unfold pitValue
  refine Measurable.ite ?_ (by fun_prop) (by fun_prop)
  exact (measurableSet_singleton true).preimage (measurable_fst.comp measurable_snd)

theorem unif_real_Iic (y : ℝ) : unif.real (Set.Iic y) = Conformal.unitClamp y := by
  rw [measureReal_restrict_apply measurableSet_Iic]
  unfold Conformal.unitClamp
  rcases lt_or_ge y 0 with h | h
  · have e : Set.Iic y ∩ Set.Icc 0 1 = ∅ := by
      ext v
      simp only [Set.mem_inter_iff, Set.mem_Iic, Set.mem_Icc, Set.mem_empty_iff_false,
        iff_false, not_and]
      intro hv h0
      linarith
    rw [e, measureReal_empty, min_eq_right (by linarith), max_eq_left h.le]
  · rcases le_or_gt y 1 with h1 | h1
    · have e : Set.Iic y ∩ Set.Icc 0 1 = Set.Icc 0 y := by
        ext v
        simp only [Set.mem_inter_iff, Set.mem_Iic, Set.mem_Icc]
        constructor
        · rintro ⟨hv, h0, -⟩
          exact ⟨h0, hv⟩
        · rintro ⟨h0, hv⟩
          exact ⟨hv, h0, hv.trans h1⟩
      rw [e, Real.volume_real_Icc_of_le h, sub_zero, min_eq_right h1, max_eq_right h]
    · have e : Set.Iic y ∩ Set.Icc 0 1 = Set.Icc 0 1 := by
        ext v
        simp only [Set.mem_inter_iff, Set.mem_Iic, Set.mem_Icc]
        constructor
        · rintro ⟨-, h0, h1'⟩
          exact ⟨h0, h1'⟩
        · rintro ⟨h0, h1'⟩
          exact ⟨by linarith, h0, h1'⟩
      rw [e, Real.volume_real_Icc_of_le zero_le_one, sub_zero, min_eq_left h1.le,
        max_eq_right zero_le_one]

theorem unif_real_affine (a c x : ℝ) (hc : 0 < c) :
    unif.real {v | a + c * v ≤ x} = Conformal.unitClamp ((x - a) / c) := by
  have e : {v : ℝ | a + c * v ≤ x} = Set.Iic ((x - a) / c) := by
    ext v
    simp only [Set.mem_setOf_eq, Set.mem_Iic, le_div_iff₀ hc]
    constructor <;> intro h <;> linarith
  rw [e, unif_real_Iic]

/-- **Slice 6, one step.** For `p ∈ [0, 1]`,
`p·P(V ≤ x | B = 1) + (1 − p)·P(V ≤ x | B = 0) = clamp(x)`. -/
theorem one_step {q : ℝ} (hq : q ∈ Set.Icc (0 : ℝ) 1) (x : ℝ) :
    q * unif.real {v | pitValue q true v ≤ x} + (1 - q) * unif.real {v | pitValue q false v ≤ x} =
      Conformal.unitClamp x := by
  simp only [pitValue, if_true, Bool.false_eq_true, if_false]
  rcases eq_or_lt_of_le hq.1 with h0 | h0
  · subst h0
    have e : {v : ℝ | (1 - 0) * v ≤ x} = {v | 0 + 1 * v ≤ x} := by ext v; simp
    rw [e, unif_real_affine 0 1 x one_pos]
    simp
  rcases eq_or_lt_of_le hq.2 with h1 | h1
  · subst h1
    have e : {v : ℝ | 1 - 1 + 1 * v ≤ x} = {v | 0 + 1 * v ≤ x} := by ext v; simp
    rw [e, unif_real_affine 0 1 x one_pos]
    simp
  have e : {v : ℝ | (1 - q) * v ≤ x} = {v | 0 + (1 - q) * v ≤ x} := by ext v; simp
  rw [e, unif_real_affine _ _ x h0, unif_real_affine _ _ x (by linarith),
    Conformal.mul_unitClamp_div h0, Conformal.mul_unitClamp_div (by linarith), sub_zero,
    add_comm, Conformal.clamp_add (by linarith) h0.le]
  unfold Conformal.unitClamp
  congr 2
  ring

variable {Ω : Type*} [m0 : MeasurableSpace Ω] {P : Measure Ω}

/-- The agreement indicator as a real number. -/
def agree (b : Bool) : ℝ := if b then 1 else 0

/-- **Slice 6, part 1, the conditional law.** If `P(B = 1 | ℋ) = p` and the jitter `U` is uniform
and independent of `ℋ ⊔ σ(B)`, then for every `A ∈ ℋ`, `P(A ∩ {V ≤ x}) = P(A)·clamp(x)`. -/
theorem pit_cond_uniform [IsProbabilityMeasure P] (ℋ : ℕ → MeasurableSpace Ω) (t : ℕ)
    (hℋ : ℋ t ≤ m0) {p : Ω → ℝ} (hpm : Measurable[ℋ t] p) (hp : ∀ ω, p ω ∈ Set.Icc (0 : ℝ) 1)
    {b : Ω → Bool}
    (hb : Measurable b) {u : Ω → ℝ} (hu : Measurable u) (hlaw : P.map u = unif)
    (hcal : P[fun ω => agree (b ω) | ℋ t] =ᵐ[P] p)
    (hind : Indep (ℋ t ⊔ MeasurableSpace.comap b inferInstance)
      (MeasurableSpace.comap u inferInstance) P)
    {A : Set Ω} (hA : MeasurableSet[ℋ t] A) (x : ℝ) :
    P.real (A ∩ {ω | pitValue (p ω) (b ω) (u ω) ≤ x}) = P.real A * Conformal.unitClamp x := by
  have h𝒢m : ℋ t ⊔ MeasurableSpace.comap b inferInstance ≤ m0 := sup_le hℋ hb.comap_le
  set W : Ω → ℝ × Bool × ℝ := fun ω => (p ω, b ω, A.indicator (fun _ => (1 : ℝ)) ω) with hWdef
  have hWm : Measurable[ℋ t ⊔ MeasurableSpace.comap b inferInstance] W := by
    refine (hpm.mono le_sup_left le_rfl).prodMk ((comap_measurable b).mono le_sup_right le_rfl
      |>.prodMk ((measurable_const.indicator hA).mono le_sup_left le_rfl))
  have hW : Measurable W := hWm.mono h𝒢m le_rfl
  have hindW : W ⟂ᵢ[P] u :=
    (IndepFun_iff_Indep W u P).2 (indep_of_indep_of_le_left hind hWm.comap_le)
  have hprod := (indepFun_iff_map_prod_eq_prod_map_map hW.aemeasurable hu.aemeasurable).1 hindW
  rw [hlaw] at hprod
  -- the event through `(W, u)`
  set S : Set ((ℝ × Bool × ℝ) × ℝ) := {z | z.1.2.2 = 1 ∧ pitValue z.1.1 z.1.2.1 z.2 ≤ x}
    with hSdef
  have hS : MeasurableSet S := by
    have h1 : MeasurableSet {z : (ℝ × Bool × ℝ) × ℝ | z.1.2.2 = 1} :=
      (measurableSet_singleton (1 : ℝ)).preimage
        (show Measurable fun z : (ℝ × Bool × ℝ) × ℝ => z.1.2.2 by fun_prop)
    have h2 : MeasurableSet {z : (ℝ × Bool × ℝ) × ℝ | pitValue z.1.1 z.1.2.1 z.2 ≤ x} :=
      measurableSet_le (measurable_pitValue.comp
        (show Measurable fun z : (ℝ × Bool × ℝ) × ℝ => (z.1.1, z.1.2.1, z.2) by fun_prop))
        measurable_const
    exact h1.inter h2
  have hevent : A ∩ {ω | pitValue (p ω) (b ω) (u ω) ≤ x} = (fun ω => (W ω, u ω)) ⁻¹' S := by
    ext ω
    simp only [Set.mem_inter_iff, Set.mem_setOf_eq, Set.mem_preimage, hSdef, hWdef]
    by_cases hω : ω ∈ A
    · simp [hω]
    · simp [hω]
  -- the slice measure as a function of `w`
  set G : ℝ → Bool → ℝ := fun q β => unif.real {v | pitValue q β v ≤ x} with hGdef
  have hslice : ∀ w : ℝ × Bool × ℝ,
      unif (Prod.mk w ⁻¹' S) = ENNReal.ofReal (if w.2.2 = 1 then G w.1 w.2.1 else 0) := by
    intro w
    by_cases hw : w.2.2 = 1
    · have e : Prod.mk w ⁻¹' S = {v | pitValue w.1 w.2.1 v ≤ x} := by
        ext v
        simp [hSdef, hw]
      rw [e, if_pos hw, hGdef, ofReal_measureReal (measure_ne_top _ _)]
    · have e : Prod.mk w ⁻¹' S = ∅ := by
        ext v
        simp [hSdef, hw]
      rw [e, if_neg hw, measure_empty, ENNReal.ofReal_zero]
  have hmeasP : P (A ∩ {ω | pitValue (p ω) (b ω) (u ω) ≤ x}) =
      ∫⁻ ω, ENNReal.ofReal (A.indicator (fun ω => G (p ω) (b ω)) ω) ∂P := by
    rw [hevent, ← Measure.map_apply (hW.prodMk hu) hS, hprod, Measure.prod_apply hS,
      lintegral_map _ hW]
    · refine lintegral_congr fun ω => ?_
      rw [hslice]
      congr 1
      by_cases hω : ω ∈ A <;> simp [hWdef, hω]
    · exact measurable_measure_prodMk_left hS
  -- the real integral
  have hGm : ∀ β, Measurable fun q => G q β := fun β => by
    have hT : MeasurableSet {z : ℝ × ℝ | pitValue z.1 β z.2 ≤ x} :=
      measurableSet_le (measurable_pitValue.comp
        (show Measurable fun z : ℝ × ℝ => (z.1, β, z.2) by fun_prop)) measurable_const
    exact (measurable_measure_prodMk_left (ν := unif) hT).ennreal_toReal
  have hG01 : ∀ q β, 0 ≤ G q β ∧ G q β ≤ 1 := fun q β =>
    ⟨measureReal_nonneg, measureReal_le_one⟩
  -- calibration extended to bounded `ℋ`-measurable weights
  have hext : ∀ g : Ω → ℝ, StronglyMeasurable[ℋ t] g → (∀ ω, |g ω| ≤ 1) →
      ∫ ω, (g * fun ω => agree (b ω)) ω ∂P = ∫ ω, (g * p) ω ∂P := by
    intro g hg hgb
    have hagree : Integrable (fun ω => agree (b ω)) P := by
      refine Integrable.of_bound
        ((Measurable.of_discrete (f := agree)).comp hb).aestronglyMeasurable 1
        (ae_of_all _ fun ω => ?_)
      unfold agree; split_ifs <;> simp
    have hprodi : Integrable (g * fun ω => agree (b ω)) P := by
      refine Integrable.of_bound ((hg.mono hℋ).aestronglyMeasurable.mul hagree.1) 1
        (ae_of_all _ fun ω => ?_)
      rw [Pi.mul_apply, Real.norm_eq_abs, abs_mul]
      have : |agree (b ω)| ≤ 1 := by unfold agree; split_ifs <;> simp
      nlinarith [abs_nonneg (g ω), abs_nonneg (agree (b ω)), hgb ω]
    have e1 := integral_condExp (μ := P) (f := g * fun ω => agree (b ω)) hℋ
    have e2 := condExp_mul_of_stronglyMeasurable_left hg hprodi hagree
    rw [← e1, integral_congr_ae e2]
    refine integral_congr_ae ?_
    filter_upwards [hcal] with ω h
    simp only [Pi.mul_apply, h]
  have hp0 : Measurable p := hpm.mono hℋ le_rfl
  have hbint : ∀ f : Ω → ℝ, Measurable f → (∀ ω, |f ω| ≤ 1) → Integrable f P := fun f hf hfb =>
    Integrable.of_bound hf.aestronglyMeasurable 1 (ae_of_all _ fun ω => by
      rw [Real.norm_eq_abs]; exact hfb ω)
  have hagm : Measurable fun ω => agree (b ω) := (Measurable.of_discrete (f := agree)).comp hb
  have hag01 : ∀ ω, 0 ≤ agree (b ω) ∧ agree (b ω) ≤ 1 := fun ω => by
    unfold agree; split_ifs <;> norm_num
  have hGpb : Measurable fun ω => G (p ω) (b ω) := by
    have e : (fun ω => G (p ω) (b ω)) =
        fun ω => if b ω = true then G (p ω) true else G (p ω) false := by
      funext ω
      cases b ω <;> rfl
    rw [e]
    exact Measurable.ite ((measurableSet_singleton true).preimage hb) ((hGm true).comp hp0)
      ((hGm false).comp hp0)
  set g1 : Ω → ℝ := A.indicator (fun ω => G (p ω) true) with hg1
  set g0 : Ω → ℝ := A.indicator (fun ω => G (p ω) false) with hg0
  have hg1ℋ : Measurable[ℋ t] g1 := ((hGm true).comp hpm).indicator hA
  have hg0ℋ : Measurable[ℋ t] g0 := ((hGm false).comp hpm).indicator hA
  have hg1b : ∀ ω, 0 ≤ g1 ω ∧ g1 ω ≤ 1 := fun ω => by
    by_cases hω : ω ∈ A
    · simp only [hg1, Set.indicator_of_mem hω]; exact hG01 _ _
    · simp [hg1, hω]
  have hg0b : ∀ ω, 0 ≤ g0 ω ∧ g0 ω ≤ 1 := fun ω => by
    by_cases hω : ω ∈ A
    · simp only [hg0, Set.indicator_of_mem hω]; exact hG01 _ _
    · simp [hg0, hω]
  have habs : ∀ {f : Ω → ℝ}, (∀ ω, 0 ≤ f ω ∧ f ω ≤ 1) → ∀ ω, |f ω| ≤ 1 := fun hf ω => by
    rw [abs_le]; constructor <;> linarith [(hf ω).1, (hf ω).2]
  have hg1i := hbint g1 (hg1ℋ.mono hℋ le_rfl) (habs hg1b)
  have hg0i := hbint g0 (hg0ℋ.mono hℋ le_rfl) (habs hg0b)
  have hmul01 : ∀ {f k : Ω → ℝ}, (∀ ω, 0 ≤ f ω ∧ f ω ≤ 1) → (∀ ω, 0 ≤ k ω ∧ k ω ≤ 1) →
      ∀ ω, |f ω * k ω| ≤ 1 := fun hf hk ω => by
    rw [abs_le]
    constructor <;> nlinarith [(hf ω).1, (hf ω).2, (hk ω).1, (hk ω).2]
  have hg1a := hbint _ ((hg1ℋ.mono hℋ le_rfl).mul hagm) (hmul01 hg1b hag01)
  have hg0a := hbint _ ((hg0ℋ.mono hℋ le_rfl).mul hagm) (hmul01 hg0b hag01)
  have hpp : ∀ ω, 0 ≤ p ω ∧ p ω ≤ 1 := fun ω => hp ω
  have hg1p := hbint _ ((hg1ℋ.mono hℋ le_rfl).mul hp0) (hmul01 hg1b hpp)
  have hg0p := hbint _ ((hg0ℋ.mono hℋ le_rfl).mul hp0) (hmul01 hg0b hpp)
  have hnn : 0 ≤ᵐ[P] fun ω => A.indicator (fun ω => G (p ω) (b ω)) ω :=
    ae_of_all _ fun ω => Set.indicator_nonneg (fun ω _ => (hG01 _ _).1) ω
  have key : P.real (A ∩ {ω | pitValue (p ω) (b ω) (u ω) ≤ x}) =
      ∫ ω, A.indicator (fun ω => G (p ω) (b ω)) ω ∂P := by
    rw [measureReal_def, hmeasP, integral_eq_lintegral_of_nonneg_ae hnn
      (hGpb.indicator (hℋ _ hA)).aestronglyMeasurable]
  have hsplit : (fun ω => A.indicator (fun ω => G (p ω) (b ω)) ω) =
      (g1 * fun ω => agree (b ω)) + (g0 - g0 * fun ω => agree (b ω)) := by
    funext ω
    by_cases hω : ω ∈ A <;> cases hbω : b ω <;> simp [hg1, hg0, hω, hbω, agree]
  have hfinal : g1 * p + (g0 - g0 * p) = A.indicator (fun _ => Conformal.unitClamp x) := by
    funext ω
    simp only [Pi.add_apply, Pi.sub_apply, Pi.mul_apply]
    by_cases hω : ω ∈ A
    · simp only [hg1, hg0, Set.indicator_of_mem hω]
      rw [← one_step (hp ω) x]
      simp only [hGdef]
      ring
    · simp [hg1, hg0, hω]
  rw [key, hsplit]
  change ∫ ω, ((g1 * fun ω => agree (b ω)) + (g0 - g0 * fun ω => agree (b ω))) ω ∂P = _
  rw [integral_add' hg1a (hg0i.sub hg0a), integral_sub' hg0i hg0a,
    hext g1 hg1ℋ.stronglyMeasurable (habs hg1b), hext g0 hg0ℋ.stronglyMeasurable (habs hg0b),
    ← integral_sub' hg0i hg0p, ← integral_add' hg1p (hg0i.sub hg0p), hfinal,
    integral_indicator_const _ (hℋ _ hA), smul_eq_mul]


/-- The transformed value at step `t`. -/
def pitSeq (p : ℕ → Ω → ℝ) (b : ℕ → Ω → Bool) (u : ℕ → Ω → ℝ) (t : ℕ) (ω : Ω) : ℝ :=
  pitValue (p t ω) (b t ω) (u t ω)

/-- A forecasting process. At step `t` the pre-outcome information `ℋ t` holds the forecast `p t`
and every earlier transformed value; the forecast is calibrated given `ℋ t`; the jitter is uniform
and independent of `ℋ t` and the outcome jointly. -/
structure ForecastProcess (P : Measure Ω) (ℋ : ℕ → MeasurableSpace Ω) (p : ℕ → Ω → ℝ)
    (b : ℕ → Ω → Bool) (u : ℕ → Ω → ℝ) : Prop where
  le : ∀ t, ℋ t ≤ m0
  p_meas : ∀ t, Measurable[ℋ t] (p t)
  p_mem : ∀ t ω, p t ω ∈ Set.Icc (0 : ℝ) 1
  b_meas : ∀ t, Measurable (b t)
  u_meas : ∀ t, Measurable (u t)
  u_law : ∀ t, P.map (u t) = unif
  calibrated : ∀ t, P[fun ω => agree (b t ω) | ℋ t] =ᵐ[P] p t
  jitter : ∀ t, Indep (ℋ t ⊔ MeasurableSpace.comap (b t) inferInstance)
    (MeasurableSpace.comap (u t) inferInstance) P
  past : ∀ s t, s < t → Measurable[ℋ t] (pitSeq p b u s)

variable {ℋ : ℕ → MeasurableSpace Ω} {p : ℕ → Ω → ℝ} {b : ℕ → Ω → Bool} {u : ℕ → Ω → ℝ}

theorem measurable_pitSeq (h : ForecastProcess P ℋ p b u) (t : ℕ) :
    Measurable (pitSeq p b u t) :=
  measurable_pitValue.comp
    (((h.p_meas t).mono (h.le t) le_rfl).prodMk ((h.b_meas t).prodMk (h.u_meas t)))

/-- The conditional law on Borel sets: `P(A ∩ {V_t ∈ S}) = P(A)·unif(S)` for `A ∈ ℋ t`. -/
theorem pit_cond_law [IsProbabilityMeasure P] (h : ForecastProcess P ℋ p b u) (t : ℕ)
    {A : Set Ω} (hA : MeasurableSet[ℋ t] A) {S : Set ℝ} (hS : MeasurableSet S) :
    P (A ∩ pitSeq p b u t ⁻¹' S) = P A * unif S := by
  have hV := measurable_pitSeq h t
  have heq : (P.restrict A).map (pitSeq p b u t) = P A • unif := by
    refine Measure.ext_of_Iic _ _ fun x => ?_
    have hc : P.real (A ∩ pitSeq p b u t ⁻¹' Set.Iic x) = P.real A * Conformal.unitClamp x :=
      pit_cond_uniform ℋ t (h.le t) (h.p_meas t) (h.p_mem t) (h.b_meas t) (h.u_meas t)
        (h.u_law t) (h.calibrated t) (h.jitter t) hA x
    rw [Measure.map_apply hV measurableSet_Iic, Measure.restrict_apply (hV measurableSet_Iic),
      Measure.smul_apply, smul_eq_mul, Set.inter_comm,
      ← ofReal_measureReal (measure_ne_top P _), hc, ENNReal.ofReal_mul measureReal_nonneg,
      ofReal_measureReal (measure_ne_top P _), ← unif_real_Iic,
      ofReal_measureReal (measure_ne_top _ _)]
  have := congrArg (fun μ : Measure ℝ => μ S) heq
  rwa [Measure.map_apply hV hS, Measure.restrict_apply (hV hS), Measure.smul_apply, smul_eq_mul,
    Set.inter_comm] at this

theorem pit_prefix_law [IsProbabilityMeasure P] (h : ForecastProcess P ℋ p b u) (s : ℕ → Set ℝ)
    (hs : ∀ i, MeasurableSet (s i)) :
    ∀ n, P (⋂ i ∈ Finset.range n, pitSeq p b u i ⁻¹' s i) = ∏ i ∈ Finset.range n, unif (s i)
  | 0 => by simp
  | n + 1 => by
    rw [Finset.prod_range_succ, ← pit_prefix_law h s hs n]
    have hA : MeasurableSet[ℋ n] (⋂ i ∈ Finset.range n, pitSeq p b u i ⁻¹' s i) :=
      Finset.measurableSet_biInter _ fun i hi => (h.past i n (Finset.mem_range.1 hi)) (hs i)
    have e : (⋂ i ∈ Finset.range (n + 1), pitSeq p b u i ⁻¹' s i) =
        (⋂ i ∈ Finset.range n, pitSeq p b u i ⁻¹' s i) ∩ pitSeq p b u n ⁻¹' s n := by
      rw [Finset.range_add_one, Finset.set_biInter_insert, Set.inter_comm]
    rw [e, pit_cond_law h n hA (hs n)]

/-- **Slice 6, part 1, the prefix law.** At every horizon the prefix of transformed values has the
product uniform law: the measurable prefix map `ω ↦ (V₀, …, V_{n−1})` meets the joint-law premise
of `Conformal.ville`. -/
theorem pit_joint_uniform [IsProbabilityMeasure P] (h : ForecastProcess P ℋ p b u) (n : ℕ) :
    P.map (fun ω (i : Fin n) => pitSeq p b u i ω) = Measure.pi fun _ => unif := by
  have hφ : Measurable fun ω (i : Fin n) => pitSeq p b u i ω :=
    measurable_pi_lambda _ fun i => measurable_pitSeq h i
  symm
  refine Measure.pi_eq fun s hs => ?_
  rw [Measure.map_apply hφ (MeasurableSet.univ_pi hs)]
  set s' : ℕ → Set ℝ := fun i => if hi : i < n then s ⟨i, hi⟩ else Set.univ with hs'def
  have hs' : ∀ i, MeasurableSet (s' i) := fun i => by
    simp only [hs'def]
    split_ifs
    exacts [hs _, MeasurableSet.univ]
  have e1 : (fun ω (i : Fin n) => pitSeq p b u i ω) ⁻¹' Set.univ.pi s =
      ⋂ i ∈ Finset.range n, pitSeq p b u i ⁻¹' s' i := by
    ext ω
    simp only [Set.mem_preimage, Set.mem_univ_pi, Set.mem_iInter, Finset.mem_range, hs'def]
    constructor
    · intro hω i hi
      simpa [hi] using hω ⟨i, hi⟩
    · intro hω i
      simpa [i.2] using hω i i.2
  have e2 : ∏ i : Fin n, unif (s i) = ∏ i ∈ Finset.range n, unif (s' i) := by
    rw [Finset.prod_range (fun i => unif (s' i))]
    refine Finset.prod_congr rfl fun i _ => ?_
    simp [hs'def, i.2]
  rw [e1, e2, pit_prefix_law h s' hs' n]

/-- The σ-algebra of one coordinate of `ℕ → ℝ`. -/
abbrev coordSigma (i : ℕ) : MeasurableSpace (ℕ → ℝ) :=
  MeasurableSpace.comap (fun ω => ω i) inferInstance

/-- Witness for parts 1–2: on `ℕ → ℝ` with independent uniform coordinates `w`, the agreement
`B_t = 1{w_{2t} ≤ 13/25}`, the jitter `U_t = w_{2t+1}`, the constant calibrated forecast `13/25`
and the information `ℋ t = σ(w_i : i < 2t)` form a forecasting process. -/
theorem forecast_witness :
    ForecastProcess (Measure.infinitePi fun _ : ℕ => unif)
      (fun t => ⨆ i ∈ Set.Iio (2 * t), coordSigma i)
      (fun _ _ => 13 / 25) (fun t ω => decide (ω (2 * t) ≤ 13 / 25))
      (fun t ω => ω (2 * t + 1)) := by
  set P := Measure.infinitePi fun _ : ℕ => unif with hP
  have hmc_le : ∀ i, coordSigma i ≤ (inferInstance : MeasurableSpace (ℕ → ℝ)) := fun i =>
    (measurable_pi_apply i).comap_le
  have hiind : iIndep coordSigma P :=
    (iIndepFun_infinitePi (P := fun _ : ℕ => unif) (X := fun _ => id)
      (fun _ => measurable_id)).iIndep
  have hdec : Measurable fun r : ℝ => decide (r ≤ 13 / 25) := by
    refine measurable_to_countable' fun β => ?_
    cases β
    · have e : (fun r : ℝ => decide (r ≤ 13 / 25)) ⁻¹' {false} = Set.Ioi (13 / 25) := by
        ext r
        simp
      rw [e]
      exact measurableSet_Ioi
    · have e : (fun r : ℝ => decide (r ≤ 13 / 25)) ⁻¹' {true} = Set.Iic (13 / 25) := by
        ext r
        simp
      rw [e]
      exact measurableSet_Iic
  have hcoord : ∀ (S : Set ℕ) (i : ℕ), i ∈ S →
      Measurable[⨆ j ∈ S, coordSigma j] (fun ω : ℕ → ℝ => ω i) := fun S i hi =>
    Measurable.of_comap_le (le_iSup₂ (f := fun j (_ : j ∈ S) => coordSigma j) i hi)
  have hsup_le : ∀ S : Set ℕ, (⨆ j ∈ S, coordSigma j) ≤ (inferInstance : MeasurableSpace (ℕ → ℝ)) :=
    fun S => iSup₂_le fun i _ => hmc_le i
  refine ⟨fun t => hsup_le _, fun t => measurable_const, fun t ω => by norm_num,
    fun t => hdec.comp (measurable_pi_apply _), fun t => measurable_pi_apply _,
    fun t => Measure.infinitePi_map_eval _ _, fun t => ?_, fun t => ?_, fun s t hst => ?_⟩
  · -- calibrated: the agreement bit is independent of the information
    have hind : Indep (⨆ j ∈ ({2 * t} : Set ℕ), coordSigma j)
        (⨆ j ∈ Set.Iio (2 * t), coordSigma j) P :=
      indep_iSup_of_disjoint hmc_le hiind (by simp)
    have hf : StronglyMeasurable[⨆ j ∈ ({2 * t} : Set ℕ), coordSigma j]
        fun ω : ℕ → ℝ => agree (decide (ω (2 * t) ≤ 13 / 25)) :=
      ((Measurable.of_discrete (f := agree)).comp
        (hdec.comp (hcoord {2 * t} (2 * t) (Set.mem_singleton _)))).stronglyMeasurable
    have hce := condExp_indep_eq (hsup_le _) (hsup_le _) hf hind
    refine hce.trans (ae_of_all _ fun ω => ?_)
    have e : (fun ω : ℕ → ℝ => agree (decide (ω (2 * t) ≤ 13 / 25))) =
        fun ω => (Set.Iic (13 / 25 : ℝ)).indicator 1 (ω (2 * t)) := by
      funext ω
      by_cases h : ω (2 * t) ≤ 13 / 25 <;> simp [agree, h]
    change ∫ ω, agree (decide (ω (2 * t) ≤ 13 / 25)) ∂P = 13 / 25
    rw [e, ← integral_map (measurable_pi_apply (2 * t)).aemeasurable
      (measurable_one.indicator measurableSet_Iic).aestronglyMeasurable, hP,
      Measure.infinitePi_map_eval, integral_indicator_one measurableSet_Iic, unif_real_Iic]
    norm_num [Conformal.unitClamp]
  · -- the jitter is independent of the information and the agreement bit
    have hind : Indep (⨆ j ∈ Set.Iic (2 * t), coordSigma j)
        (⨆ j ∈ ({2 * t + 1} : Set ℕ), coordSigma j) P :=
      indep_iSup_of_disjoint hmc_le hiind (by simp)
    refine indep_of_indep_of_le_right (indep_of_indep_of_le_left hind ?_) ?_
    · refine sup_le (iSup₂_le fun i hi =>
        le_iSup₂_of_le i (Set.mem_Iic.2 (le_of_lt (Set.mem_Iio.1 hi))) le_rfl) ?_
      exact (hdec.comp (hcoord (Set.Iic (2 * t)) (2 * t) Set.self_mem_Iic)).comap_le
    · exact (hcoord {2 * t + 1} (2 * t + 1) (Set.mem_singleton _)).comap_le
  · -- the earlier transformed values are in the information
    have h1 : 2 * s < 2 * t := by omega
    have h2 : 2 * s + 1 < 2 * t := by omega
    exact measurable_pitValue.comp (measurable_const.prodMk
      ((hdec.comp (hcoord (Set.Iio (2 * t)) (2 * s) (Set.mem_Iio.2 h1))).prodMk
        (hcoord (Set.Iio (2 * t)) (2 * s + 1) (Set.mem_Iio.2 h2))))

/-- **Slice 6, part 2, the anytime alarm.** Nonnegative bets on the past transformed values whose
uniform integrals are at most one: the capital reaches `1/δ` with probability at most `δ`. -/
theorem forecast_ville [IsProbabilityMeasure P] (h : ForecastProcess P ℋ p b u)
    {f : (n : ℕ) → (Fin n → ℝ) → ℝ → ℝ≥0∞} (hf : ∀ n, Measurable (Function.uncurry (f n)))
    (h1 : ∀ n hist, ∫⁻ x, f n hist x ∂unif ≤ 1) {δ : ℝ} (hδ : 0 < δ) :
    P {ω | ∃ n, ENNReal.ofReal (1 / δ) ≤
        Conformal.capital f n (fun i : Fin n => pitSeq p b u i ω)} ≤ ENNReal.ofReal δ := by
  have := Conformal.ville unif hf h1 P (pitSeq p b u) (measurable_pitSeq h)
    (pit_joint_uniform h) (ENNReal.ofReal (1 / δ))
  have hc : ENNReal.ofReal (1 / δ) = (ENNReal.ofReal δ)⁻¹ := by
    rw [one_div, ENNReal.ofReal_inv_of_pos hδ]
  exact this.trans_eq (by rw [hc, inv_inv])

/-- **Slice 6, part 3, the stationary control.** On a crossing with true agreement `13/25`, an
independent uniform jitter and the constant forecast `9/10`, `P(V ≤ 1/10) = 12/25`. -/
theorem lowest_tenth [IsProbabilityMeasure P] {b : Ω → Bool} {u : Ω → ℝ} (hb : Measurable b)
    (hu : Measurable u) (hagree : P {ω | b ω = true} = ENNReal.ofReal (13 / 25))
    (hlaw : P.map u = unif) (hind : b ⟂ᵢ[P] u) :
    P {ω | pitValue (9 / 10) (b ω) (u ω) ≤ 1 / 10} = ENNReal.ofReal (12 / 25) := by
  have hprod := (indepFun_iff_map_prod_eq_prod_map_map hb.aemeasurable hu.aemeasurable).1 hind
  rw [hlaw] at hprod
  set S : Set (Bool × ℝ) := {z | pitValue (9 / 10) z.1 z.2 ≤ 1 / 10} with hSdef
  have hS : MeasurableSet S :=
    measurableSet_le (measurable_pitValue.comp
      (show Measurable fun z : Bool × ℝ => ((9 / 10 : ℝ), z.1, z.2) by fun_prop)) measurable_const
  have e : {ω | pitValue (9 / 10) (b ω) (u ω) ≤ 1 / 10} = (fun ω => (b ω, u ω)) ⁻¹' S := rfl
  have htrue : unif {v | pitValue (9 / 10) true v ≤ 1 / 10} = 0 := by
    have e1 : {v : ℝ | pitValue (9 / 10) true v ≤ 1 / 10} =
        {v | (1 / 10) + (9 / 10) * v ≤ 1 / 10} := by
      ext v; simp only [pitValue, if_true, Set.mem_setOf_eq]; constructor <;> intro h <;> linarith
    rw [e1, ← ofReal_measureReal (measure_ne_top _ _), unif_real_affine _ _ _ (by norm_num)]
    simp [Conformal.unitClamp]
  have hfalse : unif {v | pitValue (9 / 10) false v ≤ 1 / 10} = 1 := by
    have e1 : {v : ℝ | pitValue (9 / 10) false v ≤ 1 / 10} = {v | 0 + (1 / 10) * v ≤ 1 / 10} := by
      ext v; simp only [pitValue, Bool.false_eq_true, if_false, Set.mem_setOf_eq]
      constructor <;> intro h <;> linarith
    rw [e1, ← ofReal_measureReal (measure_ne_top _ _), unif_real_affine _ _ _ (by norm_num)]
    norm_num [Conformal.unitClamp]
  have hlawb : (P.map b) {true} = ENNReal.ofReal (13 / 25) := by
    rw [Measure.map_apply hb (measurableSet_singleton _)]
    exact hagree
  haveI : IsProbabilityMeasure (P.map b) := Measure.isProbabilityMeasure_map hb.aemeasurable
  have hlawb' : (P.map b) {false} = ENNReal.ofReal (12 / 25) := by
    have hsum : (P.map b) {false} + (P.map b) {true} = 1 := by
      rw [← measure_union (by simp) (measurableSet_singleton _)]
      have : ({false} ∪ {true} : Set Bool) = Set.univ := by ext x; cases x <;> simp
      rw [this, measure_univ]
    rw [hlawb] at hsum
    have h1 : (1 : ℝ≥0∞) = ENNReal.ofReal (12 / 25) + ENNReal.ofReal (13 / 25) := by
      rw [← ENNReal.ofReal_add (by norm_num) (by norm_num)]; norm_num
    rw [h1] at hsum
    exact (ENNReal.add_left_inj ENNReal.ofReal_ne_top).1 hsum
  rw [e, ← Measure.map_apply (hb.prodMk hu) hS, hprod, Measure.prod_apply hS,
    lintegral_fintype]
  simp only [Fintype.univ_bool, Finset.mem_singleton, Bool.true_eq_false, not_false_eq_true,
    Finset.sum_insert, Finset.sum_singleton]
  have hs1 : Prod.mk true ⁻¹' S = {v | pitValue (9 / 10) true v ≤ 1 / 10} := rfl
  have hs0 : Prod.mk false ⁻¹' S = {v | pitValue (9 / 10) false v ≤ 1 / 10} := rfl
  rw [hs1, hs0, htrue, hfalse, hlawb, hlawb']
  simp

/-- Witness for the stationary control: on `Bool × ℝ` with the law `Bernoulli(13/25) ⊗ unif`, the
coordinates meet every hypothesis of `lowest_tenth`. -/
theorem lowest_tenth_witness :
    let Q0 : Measure Bool :=
      ENNReal.ofReal (13 / 25) • Measure.dirac true + ENNReal.ofReal (12 / 25) • Measure.dirac false
    IsProbabilityMeasure Q0 ∧ (Q0.prod unif) {z | z.1 = true} = ENNReal.ofReal (13 / 25) ∧
      (Q0.prod unif).map Prod.snd = unif ∧
      (Prod.fst : Bool × ℝ → Bool) ⟂ᵢ[Q0.prod unif] Prod.snd := by
  intro Q0
  haveI hQ0 : IsProbabilityMeasure Q0 := ⟨by
    simp only [Q0, Measure.add_apply, Measure.smul_apply, measure_univ, smul_eq_mul, mul_one]
    rw [← ENNReal.ofReal_add (by norm_num) (by norm_num)]
    norm_num⟩
  refine ⟨hQ0, ?_, ?_, ?_⟩
  · have e : {z : Bool × ℝ | z.1 = true} = {true} ×ˢ Set.univ := by
      ext z
      simp
    rw [e, Measure.prod_prod, measure_univ, mul_one]
    simp [Q0]
  · rw [Measure.map_snd_prod, measure_univ, one_smul]
  · exact indepFun_prod (X := id) (Y := id) measurable_id measurable_id

#print axioms one_step
#print axioms pit_cond_uniform
#print axioms pit_cond_law
#print axioms pit_joint_uniform
#print axioms forecast_ville
#print axioms forecast_witness
#print axioms lowest_tenth
#print axioms lowest_tenth_witness

end

end TimeFrequency.Crossing
