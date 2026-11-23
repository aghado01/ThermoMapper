import Enthymemata.TimeFrequency.CrossingReliability
import Mathlib.MeasureTheory.Function.ConditionalExpectation.PullOut
import Mathlib.MeasureTheory.Integral.Bochner.SumMeasure
import Mathlib.Probability.Martingale.OptionalStopping

/-!
# Did history at the deployed strength reduce held-back loss? (slice 5)

At each eligible crossing the present-only prediction `0` and the prediction with history `s R`
are frozen before the masked contrast `Y` is revealed; the recorded gain is
`D = Y² − (Y − sR)² = 2sRY − s²`.

* `pairedGain_bound`, `pairedGain_attained`: for `|Y| ≤ M`, `R = ±1`, `s ≥ 0`,
  `|D| ≤ 2Ms + s²`, and `D = −(2Ms + s²)` when `RY = −M`.
* `Bets`: the reveal order `𝒢ₜ ≤ ℋₜ ≤ 𝒢ₜ₊₁` (outcome stage, pre-outcome stage, next outcome),
  a bet `λₜ ≥ 0` fixed at the pre-outcome stage, `|Dₜ| ≤ Bₜ` and `λₜ·Bₜ ≤ 1`.
* `capital_supermartingale`: under the composite null `𝔼[Dₜ | ℋₜ] ≤ 0`, the capital
  `K₀ = 1`, `Kₜ₊₁ = Kₜ·(1 + λₜDₜ)` is a nonnegative supermartingale with `Kₜ ≤ 2ᵗ`.
* `capital_ville`: `P(∃ t, Kₜ ≥ 1/δ) ≤ δ`, by optional stopping at the first crossing of a finite
  horizon and a monotone union.
* `bets_neg`: the harm test bets on `−Dₜ` with the same bound. `gain_signs`: at `M = 1`,
  `p = 13/25` the expected gain is `−3/125` at `s = 1/5` and `1/625` at `s = 1/25`.
-/

open MeasureTheory
open scoped ENNReal

namespace TimeFrequency.Crossing

noncomputable section

variable {Ω : Type*} {m0 : MeasurableSpace Ω} {μ : Measure Ω}

/-- The paired gain of history over the present-only prediction `0`: `D = Y² − (Y − sR)²`. -/
def pairedGain (s R Y : ℝ) : ℝ := Y ^ 2 - (Y - s * R) ^ 2

theorem pairedGain_eq {R : ℝ} (hR : R ^ 2 = 1) (s Y : ℝ) :
    pairedGain s R Y = 2 * s * (R * Y) - s ^ 2 :=
  paired_loss Y R s hR

/-- **Slice 5, part 1.** `|D| ≤ 2Ms + s²`, so `D ≥ −(2Ms + s²)`. -/
theorem pairedGain_bound {M s R Y : ℝ} (hs : 0 ≤ s) (hR : R ^ 2 = 1) (hY : |Y| ≤ M) :
    |pairedGain s R Y| ≤ 2 * M * s + s ^ 2 ∧ -(2 * M * s + s ^ 2) ≤ pairedGain s R Y := by
  rw [pairedGain_eq hR]
  have hR1 : |R| = 1 :=
    (pow_eq_one_iff_of_nonneg (abs_nonneg R) two_ne_zero).1 ((sq_abs R).trans hR)
  have hRY : |R * Y| ≤ M := by rw [abs_mul, hR1, one_mul]; exact hY
  obtain ⟨h1, h2⟩ := abs_le.1 hRY
  have h3 := mul_le_mul_of_nonneg_left h1 hs
  have h4 := mul_le_mul_of_nonneg_left h2 hs
  refine ⟨abs_le.2 ⟨?_, ?_⟩, ?_⟩ <;> nlinarith [sq_nonneg s]

/-- **Slice 5, part 1, attained.** At `RY = −M` the gain is `−(2Ms + s²)`. -/
theorem pairedGain_attained {M s R Y : ℝ} (hR : R ^ 2 = 1) (hRY : R * Y = -M) :
    pairedGain s R Y = -(2 * M * s + s ^ 2) := by
  rw [pairedGain_eq hR, hRY]
  ring

theorem pairedGain_zero (R Y : ℝ) : pairedGain 0 R Y = 0 := by
  simp [pairedGain]

/-- The betting capital: `K₀ = 1`, `K_{t+1} = K_t·(1 + λ_t D_t)`. -/
def capital (lam D : ℕ → Ω → ℝ) : ℕ → Ω → ℝ
  | 0 => fun _ => 1
  | t + 1 => fun ω => capital lam D t ω * (1 + lam t ω * D t ω)

/-- The reveal order and the bet: `𝒢 t ≤ ℋ t ≤ 𝒢 (t + 1)`; the bet `λ_t ≥ 0` is fixed at the
pre-outcome stage `ℋ t`; the gain `D_t`, integrable, is revealed at `𝒢 (t + 1)`; `|D_t| ≤ B_t` and
`λ_t·B_t ≤ 1`. -/
structure Bets (𝒢 : Filtration ℕ m0) (ℋ : ℕ → MeasurableSpace Ω) (lam D B : ℕ → Ω → ℝ) :
    Prop where
  pre : ∀ t, 𝒢 t ≤ ℋ t
  post : ∀ t, ℋ t ≤ 𝒢 (t + 1)
  lam_meas : ∀ t, StronglyMeasurable[ℋ t] (lam t)
  D_meas : ∀ t, StronglyMeasurable[𝒢 (t + 1)] (D t)
  integrable : ∀ t, Integrable (D t) μ
  lam_nonneg : ∀ t ω, 0 ≤ lam t ω
  bound : ∀ t ω, |D t ω| ≤ B t ω
  bet : ∀ t ω, lam t ω * B t ω ≤ 1

variable {𝒢 : Filtration ℕ m0} {ℋ : ℕ → MeasurableSpace Ω} {lam D B : ℕ → Ω → ℝ}

/-- Each factor `1 + λ_t D_t` lies in `[0, 2]`. -/
theorem factor_mem (h : Bets (μ := μ) 𝒢 ℋ lam D B) (t : ℕ) (ω : Ω) :
    0 ≤ 1 + lam t ω * D t ω ∧ 1 + lam t ω * D t ω ≤ 2 := by
  have hb := abs_le.1 (h.bound t ω)
  have h1 := mul_le_mul_of_nonneg_left hb.1 (h.lam_nonneg t ω)
  have h2 := mul_le_mul_of_nonneg_left hb.2 (h.lam_nonneg t ω)
  have h3 := h.bet t ω
  constructor <;> nlinarith

theorem capital_bounds (h : Bets (μ := μ) 𝒢 ℋ lam D B) (t : ℕ) (ω : Ω) :
    0 ≤ capital lam D t ω ∧ capital lam D t ω ≤ 2 ^ t := by
  induction t with
  | zero => simp [capital]
  | succ t ih =>
    change 0 ≤ capital lam D t ω * (1 + lam t ω * D t ω) ∧
      capital lam D t ω * (1 + lam t ω * D t ω) ≤ 2 ^ (t + 1)
    obtain ⟨f0, f2⟩ := factor_mem h t ω
    refine ⟨mul_nonneg ih.1 f0, ?_⟩
    calc capital lam D t ω * (1 + lam t ω * D t ω) ≤ 2 ^ t * 2 :=
          mul_le_mul ih.2 f2 f0 (by positivity)
      _ = 2 ^ (t + 1) := by ring

theorem capital_meas (h : Bets (μ := μ) 𝒢 ℋ lam D B) (t : ℕ) :
    StronglyMeasurable[𝒢 t] (capital lam D t) := by
  induction t with
  | zero => exact stronglyMeasurable_const
  | succ t ih =>
    have hK := ih.mono (𝒢.mono (Nat.le_succ t))
    have hlam := (h.lam_meas t).mono (h.post t)
    change StronglyMeasurable[𝒢 (t + 1)] fun ω => capital lam D t ω * (1 + lam t ω * D t ω)
    exact hK.mul ((stronglyMeasurable_const (b := (1 : ℝ))).add (hlam.mul (h.D_meas t)))

theorem capital_integrable [IsFiniteMeasure μ] (h : Bets (μ := μ) 𝒢 ℋ lam D B) (t : ℕ) :
    Integrable (capital lam D t) μ := by
  refine Integrable.of_bound ((capital_meas h t).mono (𝒢.le t)).aestronglyMeasurable (2 ^ t)
    (ae_of_all _ fun ω => ?_)
  obtain ⟨h0, h2⟩ := capital_bounds h t ω
  rw [Real.norm_eq_abs, abs_of_nonneg h0]
  exact h2

/-- At zero strength the step leaves the capital unchanged. -/
theorem capital_zero_strength {s R Y : ℕ → Ω → ℝ} (t : ℕ) (ω : Ω) (hs : s t ω = 0) :
    capital lam (fun t ω => pairedGain (s t ω) (R t ω) (Y t ω)) (t + 1) ω =
      capital lam (fun t ω => pairedGain (s t ω) (R t ω) (Y t ω)) t ω := by
  change capital lam _ t ω * (1 + lam t ω * pairedGain (s t ω) (R t ω) (Y t ω)) = _
  rw [hs, pairedGain_zero]
  ring

/-- **Slice 5, part 2.** Under the composite null `𝔼[D_t | ℋ_t] ≤ 0`, the capital is a
supermartingale on the outcome filtration, by conditioning first at the pre-outcome stage. -/
theorem capital_supermartingale [IsProbabilityMeasure μ] (h : Bets (μ := μ) 𝒢 ℋ lam D B)
    (hnull : ∀ t, μ[D t | ℋ t] ≤ᵐ[μ] 0) : Supermartingale (capital lam D) 𝒢 μ := by
  refine supermartingale_nat (fun t => capital_meas h t) (fun t => capital_integrable h t)
    fun i => ?_
  have hPm : ℋ i ≤ m0 := (h.post i).trans (𝒢.le (i + 1))
  set F := capital lam D i with hFdef
  have hFℋ : StronglyMeasurable[ℋ i] F := (capital_meas h i).mono (h.pre i)
  have hFL : StronglyMeasurable[ℋ i] (F * lam i) := hFℋ.mul (h.lam_meas i)
  have hFint : Integrable F μ := capital_integrable h i
  have hFLD : Integrable ((F * lam i) * D i) μ := by
    refine Integrable.of_bound
      ((hFL.mono hPm).mul ((h.D_meas i).mono (𝒢.le _))).aestronglyMeasurable (2 ^ i)
      (ae_of_all _ fun ω => ?_)
    obtain ⟨h0, h2⟩ := capital_bounds h i ω
    obtain ⟨f0, f2⟩ := factor_mem h i ω
    have hld : |lam i ω * D i ω| ≤ 1 := by rw [abs_le]; constructor <;> linarith
    rw [Real.norm_eq_abs, Pi.mul_apply, Pi.mul_apply, mul_assoc, abs_mul, abs_of_nonneg h0]
    calc F ω * |lam i ω * D i ω| ≤ F ω * 1 := mul_le_mul_of_nonneg_left hld h0
      _ ≤ 2 ^ i := by rw [mul_one]; exact h2
  have hsplit : capital lam D (i + 1) = F + (F * lam i) * D i := by
    funext ω
    change F ω * (1 + lam i ω * D i ω) = F ω + F ω * lam i ω * D i ω
    ring
  have h1 : μ[capital lam D (i + 1) | ℋ i] ≤ᵐ[μ] F := by
    rw [hsplit]
    have e1 := condExp_add hFint hFLD (ℋ i)
    have e2 := condExp_mul_of_stronglyMeasurable_left hFL hFLD (h.integrable i)
    rw [condExp_of_stronglyMeasurable hPm hFℋ hFint] at e1
    filter_upwards [e1, e2, hnull i] with ω h1 h2 h3
    rw [h1, Pi.add_apply, h2, Pi.mul_apply, Pi.mul_apply]
    have hF0 : 0 ≤ F ω * lam i ω := mul_nonneg (capital_bounds h i ω).1 (h.lam_nonneg i ω)
    have : F ω * lam i ω * (μ[D i | ℋ i]) ω ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hF0 h3
    linarith
  have h2 := condExp_condExp_of_le (μ := μ) (f := capital lam D (i + 1)) (h.pre i) hPm
  have h3 := condExp_mono (m := 𝒢 i) integrable_condExp hFint h1
  rw [condExp_of_stronglyMeasurable (𝒢.le i) (capital_meas h i) hFint] at h3
  filter_upwards [h2, h3] with ω h2 h3
  rw [← h2]
  exact h3

/-- **Slice 5, part 2, finite horizon.** `P(∃ t ≤ n, K_t ≥ c) ≤ 1/c`. -/
theorem capital_ville_horizon [IsProbabilityMeasure μ] (h : Bets (μ := μ) 𝒢 ℋ lam D B)
    (hnull : ∀ t, μ[D t | ℋ t] ≤ᵐ[μ] 0) {c : ℝ} (hc : 0 < c) (n : ℕ) :
    μ {ω | ∃ t ≤ n, c ≤ capital lam D t ω} ≤ ENNReal.ofReal (1 / c) := by
  have hK := capital_supermartingale h hnull
  set π : Ω → ℕ∞ := fun ω => (hittingBtwn (capital lam D) (Set.Ici c) 0 n ω : ℕ) with hπdef
  have hπ : IsStoppingTime 𝒢 π :=
    hK.stronglyAdapted.adapted.isStoppingTime_hittingBtwn measurableSet_Ici
  have hbdd : ∀ ω, π ω ≤ n := fun ω => by
    have := hittingBtwn_le (u := capital lam D) (s := Set.Ici c) (n := 0) (m := n) ω
    simp only [hπdef]
    exact_mod_cast this
  have hτ : IsStoppingTime 𝒢 (fun _ : Ω => ((0 : ℕ) : ℕ∞)) := isStoppingTime_const 𝒢 0
  have hmono := hK.neg.expected_stoppedValue_mono hτ hπ (fun ω => by simp) hbdd
  have hint : Integrable (stoppedValue (capital lam D) π) μ :=
    integrable_stoppedValue ℕ hπ (capital_integrable h) hbdd
  have hstop : ∫ ω, stoppedValue (capital lam D) π ω ∂μ ≤ 1 := by
    have e0 : stoppedValue (-capital lam D) (fun _ : Ω => ((0 : ℕ) : ℕ∞)) =
        fun _ => -1 := by
      funext ω
      change -(capital lam D 0 ω) = -1
      rfl
    have e1 : stoppedValue (-capital lam D) π = fun ω => -stoppedValue (capital lam D) π ω := by
      funext ω
      rfl
    rw [e0, e1, integral_neg] at hmono
    simp only [integral_neg, integral_const, smul_eq_mul, probReal_univ, one_mul] at hmono
    linarith
  have hnonneg : 0 ≤ᵐ[μ] stoppedValue (capital lam D) π :=
    ae_of_all _ fun ω => (capital_bounds h _ ω).1
  have hmarkov := mul_meas_ge_le_integral_of_nonneg hnonneg hint c
  have hsub : {ω | ∃ t ≤ n, c ≤ capital lam D t ω} ⊆
      {ω | c ≤ stoppedValue (capital lam D) π ω} := by
    intro ω hω
    obtain ⟨t, ht, hct⟩ := hω
    exact stoppedValue_hittingBtwn_mem ⟨t, ⟨Nat.zero_le t, ht⟩, hct⟩
  calc μ {ω | ∃ t ≤ n, c ≤ capital lam D t ω}
      ≤ μ {ω | c ≤ stoppedValue (capital lam D) π ω} := measure_mono hsub
    _ = ENNReal.ofReal (μ.real {ω | c ≤ stoppedValue (capital lam D) π ω}) :=
        (ofReal_measureReal (measure_ne_top μ _)).symm
    _ ≤ ENNReal.ofReal (1 / c) := by
        refine ENNReal.ofReal_le_ofReal ?_
        rw [le_div_iff₀ hc, mul_comm]
        linarith

/-- **Slice 5, part 2.** The anytime bound `P(∃ t, K_t ≥ 1/δ) ≤ δ`. -/
theorem capital_ville [IsProbabilityMeasure μ] (h : Bets (μ := μ) 𝒢 ℋ lam D B)
    (hnull : ∀ t, μ[D t | ℋ t] ≤ᵐ[μ] 0) {δ : ℝ} (hδ : 0 < δ) :
    μ {ω | ∃ t, 1 / δ ≤ capital lam D t ω} ≤ ENNReal.ofReal δ := by
  have hunion : {ω | ∃ t, 1 / δ ≤ capital lam D t ω} =
      ⋃ n, {ω | ∃ t ≤ n, 1 / δ ≤ capital lam D t ω} := by
    ext ω
    simp only [Set.mem_setOf_eq, Set.mem_iUnion]
    exact ⟨fun ⟨t, ht⟩ => ⟨t, t, le_rfl, ht⟩, fun ⟨_, t, _, ht⟩ => ⟨t, ht⟩⟩
  have hmono : Monotone fun n => {ω | ∃ t ≤ n, 1 / δ ≤ capital lam D t ω} := by
    intro a b hab ω hω
    obtain ⟨t, ht, h'⟩ := hω
    exact ⟨t, ht.trans hab, h'⟩
  rw [hunion, hmono.measure_iUnion]
  refine iSup_le fun n => ?_
  have := capital_ville_horizon h hnull (one_div_pos.2 hδ) n
  rwa [one_div_one_div] at this

/-- **Slice 5, part 3, the harm test.** Forgetting as the challenger bets on `−D_t` with the same
bound; its null is `𝔼[D_t | ℋ_t] ≥ 0`. -/
theorem bets_neg (h : Bets (μ := μ) 𝒢 ℋ lam D B) :
    Bets (μ := μ) 𝒢 ℋ lam (fun t ω => -D t ω) B where
  pre := h.pre
  post := h.post
  lam_meas := h.lam_meas
  D_meas t := (h.D_meas t).neg
  integrable t := (h.integrable t).neg
  lam_nonneg := h.lam_nonneg
  bound t ω := by rw [abs_neg]; exact h.bound t ω
  bet := h.bet

/-- **The paired gain meets the betting conditions.** With `R_t = ±1` and `s_t ≥ 0` fixed at the
pre-outcome stage, `s_t ≤ S`, `|Y_t| ≤ M` revealed at the next outcome, and
`λ_t(2Ms_t + s_t²) ≤ 1`. -/
theorem bets_pairedGain [IsFiniteMeasure μ] {M S : ℝ} {s R Y : ℕ → Ω → ℝ}
    (hpre : ∀ t, 𝒢 t ≤ ℋ t) (hpost : ∀ t, ℋ t ≤ 𝒢 (t + 1))
    (hlam : ∀ t, StronglyMeasurable[ℋ t] (lam t)) (hsm : ∀ t, StronglyMeasurable[ℋ t] (s t))
    (hRm : ∀ t, StronglyMeasurable[ℋ t] (R t)) (hYm : ∀ t, StronglyMeasurable[𝒢 (t + 1)] (Y t))
    (hs : ∀ t ω, 0 ≤ s t ω) (hsb : ∀ t ω, s t ω ≤ S) (hR : ∀ t ω, R t ω ^ 2 = 1)
    (hY : ∀ t ω, |Y t ω| ≤ M) (hlam0 : ∀ t ω, 0 ≤ lam t ω)
    (hbet : ∀ t ω, lam t ω * (2 * M * s t ω + s t ω ^ 2) ≤ 1) :
    Bets (μ := μ) 𝒢 ℋ lam (fun t ω => pairedGain (s t ω) (R t ω) (Y t ω))
      (fun t ω => 2 * M * s t ω + s t ω ^ 2) where
  pre := hpre
  post := hpost
  lam_meas := hlam
  D_meas t := by
    have hs' := (hsm t).mono (hpost t)
    have hR' := (hRm t).mono (hpost t)
    exact ((hYm t).pow 2).sub (((hYm t).sub (hs'.mul hR')).pow 2)
  integrable t := by
    have hs' := ((hsm t).mono (hpost t)).mono (𝒢.le _)
    have hR' := ((hRm t).mono (hpost t)).mono (𝒢.le _)
    have hY' := (hYm t).mono (𝒢.le _)
    have hm := (hY'.pow 2).sub ((hY'.sub (hs'.mul hR')).pow 2)
    refine Integrable.of_bound hm.aestronglyMeasurable (2 * M * S + S ^ 2)
      (ae_of_all _ fun ω => ?_)
    rw [Real.norm_eq_abs]
    refine (pairedGain_bound (hs t ω) (hR t ω) (hY t ω)).1.trans ?_
    have hM : 0 ≤ M := (abs_nonneg _).trans (hY t ω)
    have h1 := hsb t ω
    have h0 := hs t ω
    nlinarith [mul_le_mul_of_nonneg_left h1 hM]
  lam_nonneg := hlam0
  bound t ω := (pairedGain_bound (hs t ω) (hR t ω) (hY t ω)).1
  bet := hbet

/-- **Slice 5, part 3.** At `M = 1` and reliability `p = 13/25` the expected gain of the binary
witness is `−3/125` at `s = 1/5` and `1/625` at `s = 1/25`. -/
theorem gain_signs :
    gain 1 (13 / 25) (1 / 5) = -3 / 125 ∧ gain 1 (13 / 25) (1 / 25) = 1 / 625 := by
  constructor <;> norm_num [gain]

/-- Witness: on a one-point space with the trivial filtration, the bet `λ = 4/5` on the gain of
strength `1/2` with `R = 1`, `Y = 0`, `M = 1` meets every hypothesis, including the null. -/
theorem bets_witness :
    Bets (μ := Measure.dirac ()) (Filtration.const ℕ (inferInstance : MeasurableSpace Unit) le_rfl)
      (fun _ => inferInstance) (fun _ _ => 4 / 5) (fun _ _ => pairedGain (1 / 2) 1 0)
      (fun _ _ => 2 * 1 * (1 / 2) + (1 / 2) ^ 2) ∧
    ∀ _ : ℕ, (Measure.dirac ())[fun _ : Unit => pairedGain (1 / 2) 1 0 | inferInstance]
      ≤ᵐ[Measure.dirac ()] 0 := by
  have hD : pairedGain (1 / 2) 1 0 = -1 / 4 := by norm_num [pairedGain]
  refine ⟨⟨fun _ => le_rfl, fun _ => le_rfl, fun _ => stronglyMeasurable_const,
    fun _ => stronglyMeasurable_const, fun _ => integrable_const _, fun _ _ => by norm_num,
    fun _ _ => by rw [hD]; norm_num, fun _ _ => by norm_num⟩, fun _ => ?_⟩
  rw [condExp_of_stronglyMeasurable le_rfl stronglyMeasurable_const (integrable_const _)]
  exact ae_of_all _ fun _ => by rw [hD]; norm_num

/-- The agreement law of slice 3's binary witness at reliability `13/25`. -/
def agreeLaw : Measure Bool :=
  ENNReal.ofReal (13 / 25) • Measure.dirac true + ENNReal.ofReal (12 / 25) • Measure.dirac false

instance : IsProbabilityMeasure agreeLaw :=
  ⟨by
    simp only [agreeLaw, Measure.add_apply, Measure.smul_apply, measure_univ, smul_eq_mul, mul_one]
    rw [← ENNReal.ofReal_add (by norm_num) (by norm_num)]
    norm_num⟩

theorem agreeLaw_real_true : agreeLaw.real {true} = 13 / 25 := by
  simp [agreeLaw, measureReal_def, ENNReal.toReal_ofReal (by norm_num : (0 : ℝ) ≤ 13 / 25)]

theorem agreeLaw_real_false : agreeLaw.real {false} = 12 / 25 := by
  simp [agreeLaw, measureReal_def, ENNReal.toReal_ofReal (by norm_num : (0 : ℝ) ≤ 12 / 25)]

/-- Nothing is known before the first outcome; everything after it. -/
abbrev revealSigma (t : ℕ) : MeasurableSpace Bool := if t = 0 then ⊥ else inferInstance

/-- The filtration that reveals the crossing at step one. -/
def revealOnce : Filtration ℕ (inferInstance : MeasurableSpace Bool) where
  seq := revealSigma
  mono' i j hij := by
    simp only [revealSigma]
    split_ifs with h1 h2
    · exact le_rfl
    · exact bot_le
    · exfalso
      omega
    · exact le_rfl
  le' i := by
    simp only [revealSigma]
    split_ifs
    · exact bot_le
    · exact le_rfl

theorem revealSigma_succ (t : ℕ) : revealSigma (t + 1) = (inferInstance : MeasurableSpace Bool) :=
  if_neg (Nat.succ_ne_zero t)

/-- The paired gain of strength `s` on the witness, `RY = +1` on agreement and `−1` otherwise,
revealed at step one; zero gain afterwards. -/
def witnessGain (s : ℝ) (t : ℕ) (ω : Bool) : ℝ :=
  if t = 0 then pairedGain s 1 (if ω then 1 else -1) else 0

/-- The mean gain of the witness is `gain 1 (13/25) s`, the slice 3 expected gain. -/
theorem witness_mean (s : ℝ) : ∫ ω, witnessGain s 0 ω ∂agreeLaw = gain 1 (13 / 25) s := by
  rw [integral_fintype Integrable.of_finite]
  simp only [Fintype.univ_bool, Finset.mem_singleton, Bool.true_eq_false, not_false_eq_true,
    Finset.sum_insert, Finset.sum_singleton, agreeLaw_real_true, agreeLaw_real_false, witnessGain,
    if_true, smul_eq_mul, pairedGain, gain]
  norm_num
  ring

/-- **A two-point witness tying `gain_signs` to the null.** On `Bool` with agreement `13/25`, the
crossing revealed at step one and zero gain afterwards: at `s = 1/5` with bet `1` every hypothesis
of `Bets` and the null hold (mean `−3/125`), and the capital after one step is `34/25` or `14/25`;
at `s = 1/25` the null fails (mean `1/625`). -/
theorem two_point_witness :
    Bets (μ := agreeLaw) revealOnce revealSigma (fun _ _ => 1) (witnessGain (1 / 5))
        (fun _ _ => 2 * 1 * (1 / 5) + (1 / 5) ^ 2) ∧
      (∀ t, agreeLaw[witnessGain (1 / 5) t | revealSigma t] ≤ᵐ[agreeLaw] 0) ∧
      capital (fun _ _ => 1) (witnessGain (1 / 5)) 1 true = 34 / 25 ∧
      capital (fun _ _ => 1) (witnessGain (1 / 5)) 1 false = 14 / 25 ∧
      ¬ (agreeLaw[witnessGain (1 / 25) 0 | revealSigma 0] ≤ᵐ[agreeLaw] 0) := by
  have hbound : ∀ t ω, |witnessGain (1 / 5) t ω| ≤ 2 * 1 * (1 / 5) + (1 / 5) ^ 2 := by
    intro t ω
    unfold witnessGain
    by_cases ht : t = 0
    · rw [if_pos ht]
      refine (pairedGain_bound (by norm_num) (by norm_num) ?_).1
      cases ω <;> norm_num
    · rw [if_neg ht]
      norm_num
  have hzero : ∀ s t, witnessGain s (t + 1) = 0 := fun s t => by
    funext ω
    simp [witnessGain]
  refine ⟨⟨fun _ => le_rfl, fun t => ?_, fun _ => stronglyMeasurable_const, fun t => ?_,
    fun _ => Integrable.of_finite, fun _ _ => zero_le_one, hbound, fun _ _ => by norm_num⟩,
    fun t => ?_, ?_, ?_, ?_⟩
  · change revealSigma t ≤ revealSigma (t + 1)
    rw [revealSigma_succ]
    exact revealOnce.le t
  · change StronglyMeasurable[revealSigma (t + 1)] _
    rw [revealSigma_succ]
    exact (measurable_of_finite _).stronglyMeasurable
  · rcases t with _ | t
    · change agreeLaw[witnessGain (1 / 5) 0 | ⊥] ≤ᵐ[agreeLaw] 0
      rw [condExp_bot]
      refine ae_of_all _ fun _ => ?_
      rw [witness_mean, (gain_signs).1]
      norm_num
    · rw [hzero, condExp_zero]
  · simp [capital, witnessGain, pairedGain]
    norm_num
  · simp [capital, witnessGain, pairedGain]
    norm_num
  · intro h
    change agreeLaw[witnessGain (1 / 25) 0 | ⊥] ≤ᵐ[agreeLaw] 0 at h
    rw [condExp_bot, witness_mean, (gain_signs).2] at h
    obtain ⟨_, hω⟩ := h.exists
    norm_num at hω

#print axioms pairedGain_bound
#print axioms pairedGain_attained
#print axioms capital_bounds
#print axioms capital_zero_strength
#print axioms capital_supermartingale
#print axioms capital_ville_horizon
#print axioms capital_ville
#print axioms bets_neg
#print axioms bets_pairedGain
#print axioms gain_signs
#print axioms bets_witness
#print axioms witness_mean
#print axioms two_point_witness

end

end TimeFrequency.Crossing
