import Enthymemata.ConformalValidity
import Mathlib.MeasureTheory.Function.ConditionalExpectation.PullOut
import Mathlib.Probability.ConditionalExpectation
import Mathlib.Probability.Independence.Basic

/-!
# At valid coverage, how often must a teacher admit both continuations? (slice 7)

For the signed binary witness, `Y, R ∈ {−1, 1}` with the cue `R` visible. The information `W`
holds everything used to form the set `C`, the cue among it, and `P(Y = R | W) = q`.

* `coverage_le_resolution` (part 2): `P(Y ∈ C) ≤ q(1 − b) + b` with `b = P({−1, 1} ⊆ C)`, for
  `1/2 ≤ q ≤ 1`, any sets (empty sets and intervals included).
* `resolution_lower_bound`: at coverage `γ` and `q < 1`, `b ≥ max(0, (γ − q)/(1 − q))`.
* `mixture_attains`: the cue-favoured singleton mixed with both signs by an independent coin
  attains the bound. At `q = 1` the singleton alone covers.
* `resolution_numbers` (part 3): `19/24` at `γ = 9/10`, `q = 13/25`; `2γ − 1` at `q = 1/2`.
* `marginal_insufficient`: with overall agreement `q` but a visible feature revealing which cues
  are wrong, a set covers with probability one and never admits both signs.
* `coverage_law_invariant` (part 1's lift): under a law on whole data sets invariant under the
  permutations of the units, an equivariant score accepts the test unit with probability at least
  `1 − k/|C|`; `band_coverage` specialises it to the contrast band `|Y − μ(I)| ≤ q·a(I)`.
-/

open MeasureTheory ProbabilityTheory
open scoped ENNReal

namespace TimeFrequency.Crossing

noncomputable section

variable {Ω : Type*} [m0 : MeasurableSpace Ω] {P : Measure Ω}

/-- The indicator of a proposition as a real number. -/
def ind (p : Prop) [Decidable p] : ℝ := if p then 1 else 0

/-- **Slice 7, part 2.** If `P(Y = R | W) = q` with `1/2 ≤ q ≤ 1`, and the cue `R` and the set `C`
are functions of `W`, then `P(Y ∈ C) ≤ q(1 − b) + b`, `b = P({−1, 1} ⊆ C)`. -/
theorem coverage_le_resolution [IsProbabilityMeasure P] {𝒲 : Type*} [MeasurableSpace 𝒲]
    {W : Ω → 𝒲} (hW : Measurable W) {Y : Ω → ℝ} (hY : Measurable Y)
    (hY1 : ∀ ω, Y ω = 1 ∨ Y ω = -1) {R : 𝒲 → ℝ} (hR : Measurable R)
    (hR1 : ∀ w, R w = 1 ∨ R w = -1) {C : 𝒲 → Set ℝ}
    (hCp : MeasurableSet {w | (1 : ℝ) ∈ C w}) (hCm : MeasurableSet {w | (-1 : ℝ) ∈ C w})
    {q : ℝ} (hq : q ∈ Set.Icc (1 / 2 : ℝ) 1)
    (hcal : P[fun ω => ind (Y ω = R (W ω)) | MeasurableSpace.comap W inferInstance] =ᵐ[P]
      fun _ => q) :
    P.real {ω | Y ω ∈ C (W ω)} ≤
      q * (1 - P.real {ω | (1 : ℝ) ∈ C (W ω) ∧ (-1 : ℝ) ∈ C (W ω)}) +
        P.real {ω | (1 : ℝ) ∈ C (W ω) ∧ (-1 : ℝ) ∈ C (W ω)} := by
  classical
  have hne : (-1 : ℝ) ≠ 1 := by norm_num
  have hne' : (1 : ℝ) ≠ -1 := by norm_num
  -- membership of the cue's sign and of the other sign
  set A : 𝒲 → ℝ := fun w => ind (R w ∈ C w) with hAdef
  set B : 𝒲 → ℝ := fun w => ind (-R w ∈ C w) with hBdef
  set e : Ω → ℝ := fun ω => ind (Y ω = R (W ω)) with hedef
  have hR' : ∀ w, R w = 1 ∨ R w = -1 := hR1
  have hAm : Measurable A := by
    have : A = fun w => if R w = 1 then ind ((1 : ℝ) ∈ C w) else ind ((-1 : ℝ) ∈ C w) := by
      funext w
      rcases hR' w with h | h <;> simp [hAdef, h, hne]
    rw [this]
    refine Measurable.ite ((measurableSet_singleton 1).preimage hR) ?_ ?_ <;>
      exact Measurable.ite (by assumption) measurable_const measurable_const
  have hBm : Measurable B := by
    have : B = fun w => if R w = 1 then ind ((-1 : ℝ) ∈ C w) else ind ((1 : ℝ) ∈ C w) := by
      funext w
      rcases hR' w with h | h <;> simp [hBdef, h, hne]
    rw [this]
    refine Measurable.ite ((measurableSet_singleton 1).preimage hR) ?_ ?_ <;>
      exact Measurable.ite (by assumption) measurable_const measurable_const
  have hem : Measurable e :=
    Measurable.ite (measurableSet_eq_fun hY (hR.comp hW)) measurable_const measurable_const
  have h01 : ∀ (p : Prop) [Decidable p], 0 ≤ ind p ∧ ind p ≤ 1 := fun p _ => by
    unfold ind; split_ifs <;> norm_num
  have hbint : ∀ f : Ω → ℝ, Measurable f → (∀ ω, 0 ≤ f ω ∧ f ω ≤ 1) → Integrable f P :=
    fun f hf hb => Integrable.of_bound hf.aestronglyMeasurable 1 (ae_of_all _ fun ω => by
      rw [Real.norm_eq_abs, abs_le]; constructor <;> linarith [(hb ω).1, (hb ω).2])
  -- the pull-out: `𝔼[g(W)·e] = q·𝔼[g(W)]`
  have hpull : ∀ g : 𝒲 → ℝ, Measurable g → (∀ w, 0 ≤ g w ∧ g w ≤ 1) →
      ∫ ω, g (W ω) * e ω ∂P = ∫ ω, g (W ω) * q ∂P := by
    intro g hg hgb
    have hgW : StronglyMeasurable[MeasurableSpace.comap W inferInstance] fun ω => g (W ω) :=
      (hg.comp (comap_measurable W)).stronglyMeasurable
    have hei := hbint e hem fun ω => h01 _
    have hprodi : Integrable ((fun ω => g (W ω)) * e) P :=
      hbint _ ((hg.comp hW).mul hem) fun ω => ⟨mul_nonneg (hgb _).1 (h01 _).1,
        mul_le_one₀ (hgb _).2 (h01 _).1 (h01 _).2⟩
    have e1 := integral_condExp (μ := P) (f := (fun ω => g (W ω)) * e) hW.comap_le
    have e2 := condExp_mul_of_stronglyMeasurable_left hgW hprodi hei
    change ∫ ω, ((fun ω => g (W ω)) * e) ω ∂P = _
    rw [← e1, integral_congr_ae e2]
    refine integral_congr_ae ?_
    filter_upwards [hcal] with ω h
    simp only [Pi.mul_apply, hedef] at h ⊢
    rw [h]
  -- the indicator of coverage, and the pointwise bound
  have hcov : ∀ ω, ind (Y ω ∈ C (W ω)) = A (W ω) * e ω + (B (W ω) - B (W ω) * e ω) := by
    intro ω
    rcases hY1 ω with hy | hy <;> rcases hR' (W ω) with hr | hr <;>
      by_cases h1 : (1 : ℝ) ∈ C (W ω) <;> by_cases h2 : (-1 : ℝ) ∈ C (W ω) <;>
      simp [hedef, hAdef, hBdef, ind, hy, hr, h1, h2, hne, hne']
  have hboth : ∀ w, A w * q + (B w - B w * q) ≤
      q * (1 - ind ((1 : ℝ) ∈ C w ∧ (-1 : ℝ) ∈ C w)) + ind ((1 : ℝ) ∈ C w ∧ (-1 : ℝ) ∈ C w) := by
    intro w
    obtain ⟨hq1, hq2⟩ := hq
    rcases hR' w with hr | hr <;>
      by_cases h1 : (1 : ℝ) ∈ C w <;> by_cases h2 : (-1 : ℝ) ∈ C w <;>
      simp [hAdef, hBdef, ind, hr, h1, h2] <;> linarith
  -- measurability and integrability
  have hSm : MeasurableSet {ω | Y ω ∈ C (W ω)} := by
    have e0 : {ω | Y ω ∈ C (W ω)} = {ω | Y ω = 1 ∧ (1 : ℝ) ∈ C (W ω)} ∪
        {ω | Y ω = -1 ∧ (-1 : ℝ) ∈ C (W ω)} := by
      ext ω
      rcases hY1 ω with h | h <;> simp [h, hne, hne']
    rw [e0]
    exact ((measurableSet_eq_fun hY measurable_const).inter (hW hCp)).union
      ((measurableSet_eq_fun hY measurable_const).inter (hW hCm))
  have hDm : MeasurableSet {ω | (1 : ℝ) ∈ C (W ω) ∧ (-1 : ℝ) ∈ C (W ω)} :=
    (hW hCp).inter (hW hCm)
  set D : Ω → ℝ := fun ω => ind ((1 : ℝ) ∈ C (W ω) ∧ (-1 : ℝ) ∈ C (W ω)) with hDdef
  have hDmeas : Measurable D := Measurable.ite hDm measurable_const measurable_const
  have hA01 : ∀ w, 0 ≤ A w ∧ A w ≤ 1 := fun w => h01 _
  have hB01 : ∀ w, 0 ≤ B w ∧ B w ≤ 1 := fun w => h01 _
  have hq0 : 0 ≤ q := by linarith [hq.1]
  have hq1 : q ≤ 1 := hq.2
  have hAe : Integrable (fun ω => A (W ω) * e ω) P := hbint _ ((hAm.comp hW).mul hem) fun ω =>
    ⟨mul_nonneg (hA01 _).1 (h01 _).1, mul_le_one₀ (hA01 _).2 (h01 _).1 (h01 _).2⟩
  have hBe : Integrable (fun ω => B (W ω) * e ω) P := hbint _ ((hBm.comp hW).mul hem) fun ω =>
    ⟨mul_nonneg (hB01 _).1 (h01 _).1, mul_le_one₀ (hB01 _).2 (h01 _).1 (h01 _).2⟩
  have hBi : Integrable (fun ω => B (W ω)) P := hbint _ (hBm.comp hW) fun ω => hB01 _
  have hAq : Integrable (fun ω => A (W ω) * q) P :=
    hbint _ ((hAm.comp hW).mul measurable_const) fun ω =>
      ⟨mul_nonneg (hA01 _).1 hq0, mul_le_one₀ (hA01 _).2 hq0 hq1⟩
  have hBq : Integrable (fun ω => B (W ω) * q) P :=
    hbint _ ((hBm.comp hW).mul measurable_const) fun ω =>
      ⟨mul_nonneg (hB01 _).1 hq0, mul_le_one₀ (hB01 _).2 hq0 hq1⟩
  have hDi : Integrable D P := hbint D hDmeas fun ω => h01 _
  have hBsub : Integrable (fun ω => B (W ω) - B (W ω) * e ω) P := hBi.sub hBe
  have hBsubq : Integrable (fun ω => B (W ω) - B (W ω) * q) P := hBi.sub hBq
  have h1D : Integrable (fun ω => 1 - D ω) P := (integrable_const 1).sub hDi
  have hqD : Integrable (fun ω => q * (1 - D ω)) P := h1D.const_mul q
  -- the chain
  have hreal1 : P.real {ω | Y ω ∈ C (W ω)} = ∫ ω, ind (Y ω ∈ C (W ω)) ∂P := by
    rw [← integral_indicator_one hSm]
    refine integral_congr_ae (ae_of_all _ fun ω => ?_)
    by_cases h : Y ω ∈ C (W ω) <;> simp [ind, h]
  have hrealD : P.real {ω | (1 : ℝ) ∈ C (W ω) ∧ (-1 : ℝ) ∈ C (W ω)} = ∫ ω, D ω ∂P := by
    rw [← integral_indicator_one hDm]
    refine integral_congr_ae (ae_of_all _ fun ω => ?_)
    by_cases h : (1 : ℝ) ∈ C (W ω) ∧ (-1 : ℝ) ∈ C (W ω) <;> simp [hDdef, ind, h]
  have h1 : ∫ ω, ind (Y ω ∈ C (W ω)) ∂P = ∫ ω, (A (W ω) * q + (B (W ω) - B (W ω) * q)) ∂P := by
    simp_rw [hcov]
    rw [integral_add hAe hBsub, integral_sub hBi hBe, hpull A hAm hA01, hpull B hBm hB01,
      integral_add hAq hBsubq, integral_sub hBi hBq]
  have h2 : ∫ ω, (A (W ω) * q + (B (W ω) - B (W ω) * q)) ∂P ≤
      ∫ ω, (q * (1 - D ω) + D ω) ∂P := by
    refine integral_mono (hAq.add hBsubq) (hqD.add hDi) fun ω => ?_
    have := hboth (W ω)
    simp only [hDdef]
    linarith
  have h3 : ∫ ω, (q * (1 - D ω) + D ω) ∂P = q * (1 - ∫ ω, D ω ∂P) + ∫ ω, D ω ∂P := by
    rw [integral_add hqD hDi, integral_const_mul, integral_sub (integrable_const 1) hDi,
      integral_const, probReal_univ, one_smul]
  rw [hreal1, hrealD, h1]
  linarith [h2, h3]

/-- **Slice 7, part 2, the lower bound.** At coverage `γ` and `q < 1`,
`b ≥ max(0, (γ − q)/(1 − q))`. -/
theorem resolution_lower_bound {γ q b cov : ℝ} (hq : q < 1) (hb0 : 0 ≤ b)
    (hcov : cov ≤ q * (1 - b) + b) (hγ : γ ≤ cov) : max 0 ((γ - q) / (1 - q)) ≤ b := by
  refine max_le hb0 ?_
  rw [div_le_iff₀ (by linarith [hq])]
  nlinarith [hq]

/-- **Slice 7, part 2, sharpness.** The cue-favoured singleton with probability `1 − β` and both
signs with probability `β`: coverage `q(1 − β) + β`, which equals `γ` at `β = (γ − q)/(1 − q)`. -/
theorem mixture_attains {γ q : ℝ} (hq : q < 1) :
    q * (1 - (γ - q) / (1 - q)) + (γ - q) / (1 - q) = γ := by
  have : 1 - q ≠ 0 := by linarith [hq]
  field_simp
  ring

/-- The two-point law with mass `p` on `true`. -/
def bern (p : ℝ) : Measure Bool :=
  ENNReal.ofReal p • Measure.dirac true + ENNReal.ofReal (1 - p) • Measure.dirac false

theorem bern_isProb {p : ℝ} (hp : p ∈ Set.Icc (0 : ℝ) 1) : IsProbabilityMeasure (bern p) :=
  ⟨by
    simp only [bern, Measure.add_apply, Measure.smul_apply, measure_univ, smul_eq_mul, mul_one]
    rw [← ENNReal.ofReal_add hp.1 (by linarith [hp.2])]
    norm_num⟩

theorem bern_real_true {p : ℝ} (hp : p ∈ Set.Icc (0 : ℝ) 1) : (bern p).real {true} = p := by
  simp [bern, measureReal_def, ENNReal.toReal_ofReal hp.1]

theorem bern_real_false {p : ℝ} (hp : p ∈ Set.Icc (0 : ℝ) 1) :
    (bern p).real {false} = 1 - p := by
  simp [bern, measureReal_def, ENNReal.toReal_ofReal (by linarith [hp.2] : (0 : ℝ) ≤ 1 - p)]

/-- **Slice 7, sharpness, the mixture.** On `Bool × Bool` an agreement bit of mean `q` and an
independent coin of mean `β`: with the cue `R = 1` and the set `{1}` on tails, `{−1, 1}` on heads,
the information is the coin, `P(Y = R | coin) = q`, and the set attains the bound: coverage
`q(1 − β) + β` at `b = β`. -/
theorem mixture_witness {q β : ℝ} (hq : q ∈ Set.Icc (0 : ℝ) 1) (hβ : β ∈ Set.Icc (0 : ℝ) 1) :
    let Q : Measure (Bool × Bool) := (bern q).prod (bern β)
    let Y : Bool × Bool → ℝ := fun ω => if ω.1 then 1 else -1
    let C : Bool → Set ℝ := fun w => if w then Set.univ else {1}
    Q[fun ω => ind (Y ω = 1) | MeasurableSpace.comap Prod.snd inferInstance] =ᵐ[Q]
        (fun _ => q) ∧
      Q.real {ω | Y ω ∈ C ω.2} = q * (1 - β) + β ∧
      Q.real {ω | (1 : ℝ) ∈ C ω.2 ∧ (-1 : ℝ) ∈ C ω.2} = β := by
  intro Q Y C
  haveI := bern_isProb hq
  haveI := bern_isProb hβ
  have hne : (-1 : ℝ) ≠ 1 := by norm_num
  have hind : (Prod.fst : Bool × Bool → Bool) ⟂ᵢ[Q] Prod.snd :=
    indepFun_prod (X := id) (Y := id) measurable_id measurable_id
  refine ⟨?_, ?_, ?_⟩
  · have hf : StronglyMeasurable[MeasurableSpace.comap Prod.fst inferInstance]
        fun ω : Bool × Bool => ind (Y ω = 1) :=
      ((Measurable.of_discrete (f := fun b : Bool => ind ((if b then (1 : ℝ) else -1) = 1))).comp
        (comap_measurable Prod.fst)).stronglyMeasurable
    have h := condExp_indep_eq measurable_fst.comap_le measurable_snd.comap_le hf
      ((IndepFun_iff_Indep _ _ _).1 hind)
    refine h.trans (ae_of_all _ fun ω => ?_)
    change ∫ ω, ind (Y ω = 1) ∂Q = q
    have e : (fun ω : Bool × Bool => ind (Y ω = 1)) =
        ({ω : Bool × Bool | ω.1 = true}).indicator 1 := by
      funext ω
      rcases ω with ⟨a, b⟩
      cases a <;> simp [Y, ind, Set.indicator, hne]
    have hs : {ω : Bool × Bool | ω.1 = true} = {true} ×ˢ Set.univ := by
      ext ω
      simp
    rw [e, integral_indicator_one (measurableSet_eq_fun measurable_fst measurable_const), hs,
      measureReal_prod_prod, probReal_univ, mul_one, bern_real_true hq]
  · have hs : {ω : Bool × Bool | Y ω ∈ C ω.2} = ({false} ×ˢ {false})ᶜ := by
      ext ω
      rcases ω with ⟨a, b⟩
      cases a <;> cases b <;> simp [Y, C, hne]
    rw [hs, measureReal_compl (MeasurableSet.prod (measurableSet_singleton _)
      (measurableSet_singleton _)), probReal_univ, measureReal_prod_prod, bern_real_false hq,
      bern_real_false hβ]
    ring
  · have hs : {ω : Bool × Bool | (1 : ℝ) ∈ C ω.2 ∧ (-1 : ℝ) ∈ C ω.2} = Set.univ ×ˢ {true} := by
      ext ω
      rcases ω with ⟨a, b⟩
      cases b <;> simp [C, hne]
    rw [hs, measureReal_prod_prod, probReal_univ, one_mul, bern_real_true hβ]

/-- **Slice 7, part 3.** `b ≥ 19/24` at `γ = 9/10`, `q = 13/25`; `b ≥ 2γ − 1` at `q = 1/2`. -/
theorem resolution_numbers :
    ((9 / 10 : ℝ) - 13 / 25) / (1 - 13 / 25) = 19 / 24 ∧
      ∀ γ : ℝ, (γ - 1 / 2) / (1 - 1 / 2) = 2 * γ - 1 := by
  refine ⟨by norm_num, fun γ => by ring⟩

/-- **Slice 7, marginal agreement is insufficient.** On a crossing whose cue agrees with
probability `q`, a visible feature revealing whether the cue is right lets the set `{Y}` cover with
probability one while never holding both signs: the bound needs `P(Y = R | W) = q` given
everything used to form the set, not the overall agreement. -/
theorem marginal_insufficient (q : ℝ) :
    let Q0 : Measure Bool :=
      ENNReal.ofReal q • Measure.dirac true + ENNReal.ofReal (1 - q) • Measure.dirac false
    let Y : Bool → ℝ := fun ω => if ω then 1 else -1
    let C : Bool → Set ℝ := fun ω => if ω then {1} else {-1}
    Q0 {ω | Y ω = 1} = ENNReal.ofReal q ∧ Q0 {ω | Y ω ∈ C ω} = Q0 Set.univ ∧
      Q0 {ω | (1 : ℝ) ∈ C ω ∧ (-1 : ℝ) ∈ C ω} = 0 := by
  intro Q0 Y C
  refine ⟨?_, ?_, ?_⟩
  · have e : {ω : Bool | Y ω = 1} = {true} := by
      ext ω
      cases ω <;> norm_num [Y]
    rw [e]
    simp [Q0]
  · congr 1
    ext ω
    cases ω <;> simp [Y, C]
  · have e : {ω : Bool | (1 : ℝ) ∈ C ω ∧ (-1 : ℝ) ∈ C ω} = ∅ := by
      ext ω
      cases ω <;> norm_num [C]
    rw [e, measure_empty]

/-! ### Part 1: the group-level law lift and the contrast band -/

/-- **The group-level law lift, discharged once.** Let the law `μ` of whole data sets `ι → Z` be
invariant under every permutation of the units of `C` (exchangeability given a frozen fit), and let
the acceptance event be measurable. Then an equivariant score accepts the test unit `t` with
probability at least `1 − k/|C|`: the pointwise ordering average `Conformal.coverage_orderings`,
integrated. -/
theorem coverage_law_invariant {ι Z α : Type*} [Fintype ι] [DecidableEq ι] [MeasurableSpace Z]
    [LinearOrder α] {μ : Measure (ι → Z)} [IsProbabilityMeasure μ] {C : Finset ι} {t : ι}
    (ht : t ∈ C) {S : (ι → Z) → ι → α} (hS : Conformal.Equivariant C S) (k : ℕ)
    (hinv : ∀ σ ∈ Conformal.permsOn C, μ.map (fun z => z ∘ σ) = μ)
    (hmeas : MeasurableSet {z | Conformal.Accepts k C (S z) t}) :
    1 - (k : ℝ) / C.card ≤ μ.real {z | Conformal.Accepts k C (S z) t} := by
  classical
  set A := {z | Conformal.Accepts k C (S z) t} with hAdef
  set Pm := Conformal.permsOn C with hPm
  have hperm : ∀ σ : Equiv.Perm ι, Measurable fun z : ι → Z => z ∘ σ := fun σ =>
    measurable_pi_lambda _ fun i => measurable_pi_apply (σ i)
  have hshift : ∀ σ ∈ Pm, μ.real ((fun z => z ∘ σ) ⁻¹' A) = μ.real A := fun σ hσ => by
    rw [← map_measureReal_apply (hperm σ) hmeas, hinv σ hσ]
  have hN : (0 : ℝ) < Pm.card := by
    have : (1 : Equiv.Perm ι) ∈ Pm := by simp [hPm, Conformal.permsOn]
    exact_mod_cast Finset.card_pos.2 ⟨1, this⟩
  set cnt : (ι → Z) → ℝ := fun z => ∑ σ ∈ Pm, ((fun z => z ∘ σ) ⁻¹' A).indicator 1 z with hcnt
  have hind_int : ∀ σ : Equiv.Perm ι, Integrable (((fun z => z ∘ σ) ⁻¹' A).indicator 1) μ :=
    fun σ => (integrable_const (1 : ℝ)).indicator (hperm σ hmeas)
  have hcnt_int : Integrable cnt μ := integrable_finsetSum _ fun σ _ => hind_int σ
  have hsum : (Pm.card : ℝ) * μ.real A = ∫ z, cnt z ∂μ := by
    have e1 : (Pm.card : ℝ) * μ.real A = ∑ σ ∈ Pm, μ.real ((fun z => z ∘ σ) ⁻¹' A) := by
      rw [Finset.sum_eq_card_nsmul hshift, nsmul_eq_mul]
    rw [e1]
    simp only [hcnt]
    rw [integral_finsetSum _ fun σ _ => hind_int σ]
    exact Finset.sum_congr rfl fun σ _ => (integral_indicator_one (hperm σ hmeas)).symm
  have hpt : ∀ z, (Pm.card : ℝ) * (1 - (k : ℝ) / C.card) ≤ cnt z := fun z => by
    have hc := Conformal.coverage_orderings ht hS z k
    rw [le_div_iff₀ hN] at hc
    have e : ((Pm.filter fun σ : Equiv.Perm ι => Conformal.Accepts k C (S (z ∘ σ)) t).card : ℝ) =
        cnt z := by
      rw [hcnt, Finset.card_filter, Nat.cast_sum]
      refine Finset.sum_congr rfl fun σ _ => ?_
      by_cases h : Conformal.Accepts k C (S (z ∘ σ)) t
      · simp [Set.indicator, hAdef, h]
      · simp [Set.indicator, hAdef, h]
    rw [← e]
    linarith
  have hlow := integral_mono (integrable_const ((Pm.card : ℝ) * (1 - (k : ℝ) / C.card)))
    hcnt_int hpt
  rw [integral_const, probReal_univ, one_smul, ← hsum] at hlow
  nlinarith

/-- The band score: the repository ranks larger scores as better, so the nonconformity
`|Y − μ(I)|/a(I)` enters negated, unit by unit from a frozen fit. -/
def bandScore {ι X : Type*} (m a : X → ℝ) (z : ι → X × ℝ) (i : ι) : ℝ :=
  -(|(z i).2 - m (z i).1| / a (z i).1)

/-- Inverting the score: `|Y − μ|/a ≤ q` exactly when `Y` lies in the closed band `μ ± q·a`. -/
theorem band_iff {m a y q : ℝ} (ha : 0 < a) :
    |y - m| / a ≤ q ↔ y ∈ Set.Icc (m - q * a) (m + q * a) := by
  rw [div_le_iff₀ ha, abs_le, Set.mem_Icc]
  constructor <;> rintro ⟨h1, h2⟩ <;> constructor <;> linarith

/-- The band rule, with ties: the new unit is accepted when more than `k` units of `C`, itself
included, have nonconformity at least its own. At `k = 0` it is always accepted. -/
theorem band_accepts_iff {ι X : Type*} (m a : X → ℝ) (z : ι → X × ℝ) (k : ℕ) (C : Finset ι)
    (t : ι) :
    Conformal.Accepts k C (bandScore m a z) t ↔
      k < (C.filter fun j => |(z t).2 - m (z t).1| / a (z t).1 ≤
        |(z j).2 - m (z j).1| / a (z j).1).card := by
  simp only [Conformal.Accepts, Conformal.rankLe, bandScore, neg_le_neg_iff]

theorem band_accepts_zero {ι X : Type*} (m a : X → ℝ) (z : ι → X × ℝ) {C : Finset ι} {t : ι}
    (ht : t ∈ C) : Conformal.Accepts 0 C (bandScore m a z) t := by
  rw [band_accepts_iff]
  exact Finset.card_pos.2 ⟨t, Finset.mem_filter.2 ⟨ht, le_rfl⟩⟩

/-- **Slice 7, part 1.** One visibly selected crossing per conversation, the units exchangeable
given a frozen fit `(μ, a)` with `a > 0`: the band rule covers the new conversation's selected
contrast with probability at least `1 − k/|C|`. -/
theorem band_coverage {ι X : Type*} [Fintype ι] [DecidableEq ι] [MeasurableSpace X]
    {m a : X → ℝ} (hm : Measurable m) (ha : Measurable a) {μ : Measure (ι → X × ℝ)}
    [IsProbabilityMeasure μ] {C : Finset ι} {t : ι} (ht : t ∈ C) (k : ℕ)
    (hinv : ∀ σ ∈ Conformal.permsOn C, μ.map (fun z => z ∘ σ) = μ) :
    1 - (k : ℝ) / C.card ≤ μ.real {z | Conformal.Accepts k C (bandScore m a z) t} := by
  classical
  have hS : Conformal.Equivariant C (bandScore m a) := fun _ _ _ _ => rfl
  have hscore : ∀ i, Measurable fun z : ι → X × ℝ => |(z i).2 - m (z i).1| / a (z i).1 := fun i =>
    by fun_prop
  have hmeas : MeasurableSet {z : ι → X × ℝ | Conformal.Accepts k C (bandScore m a z) t} := by
    have e : {z : ι → X × ℝ | Conformal.Accepts k C (bandScore m a z) t} =
        {z | (k : ℝ) < ∑ j ∈ C, if |(z t).2 - m (z t).1| / a (z t).1 ≤
          |(z j).2 - m (z j).1| / a (z j).1 then (1 : ℝ) else 0} := by
      ext z
      simp only [Set.mem_setOf_eq, band_accepts_iff, Finset.card_filter]
      rw [← Nat.cast_lt (α := ℝ), Nat.cast_sum]
      simp only [Nat.cast_ite, Nat.cast_one, Nat.cast_zero]
    rw [e]
    exact measurableSet_lt measurable_const (Finset.measurable_sum _ fun j _ =>
      Measurable.ite (measurableSet_le (hscore t) (hscore j)) measurable_const measurable_const)
  exact coverage_law_invariant ht hS k hinv hmeas



/-- Independent identically distributed units: the product law is invariant under every
permutation of the units. -/
theorem iid_invariant {ι Z : Type*} [Fintype ι] [MeasurableSpace Z] (ν : Measure Z)
    [IsProbabilityMeasure ν] (σ : Equiv.Perm ι) :
    (Measure.pi fun _ : ι => ν).map (fun z => z ∘ σ) = Measure.pi fun _ : ι => ν := by
  refine (Measure.pi_eq fun s hs => ?_).symm
  have hσ : Measurable fun z : ι → Z => z ∘ σ :=
    measurable_pi_lambda _ fun i => measurable_pi_apply (σ i)
  rw [Measure.map_apply hσ (MeasurableSet.univ_pi hs)]
  have e : (fun z : ι → Z => z ∘ σ) ⁻¹' Set.univ.pi s = Set.univ.pi fun j => s (σ.symm j) := by
    ext z
    simp only [Set.mem_preimage, Set.mem_univ_pi, Function.comp_apply]
    constructor
    · intro h j
      simpa using h (σ.symm j)
    · intro h i
      simpa using h (σ i)
  rw [e, Measure.pi_pi]
  exact Equiv.prod_comp σ.symm (fun i => ν (s i))

/-- **Slice 7, part 1, i.i.d. units.** For conversations drawn independently from one law, the
band rule covers the new conversation's selected contrast with probability at least
`1 − k/|C|`. -/
theorem band_coverage_iid {ι X : Type*} [Fintype ι] [MeasurableSpace X]
    {m a : X → ℝ} (hm : Measurable m) (ha : Measurable a) (ν : Measure (X × ℝ))
    [IsProbabilityMeasure ν] {C : Finset ι} {t : ι} (ht : t ∈ C) (k : ℕ) :
    1 - (k : ℝ) / C.card ≤
      (Measure.pi fun _ : ι => ν).real {z | Conformal.Accepts k C (bandScore m a z) t} := by
  classical
  exact band_coverage hm ha ht k fun σ _ => iid_invariant ν σ

/-- **Witness for part 1, not a point mass.** Three conversations, each with a uniform contrast on
`[0, 1]` (so `P(Y ≤ 1/2) = 1/2`), the fit `μ = 0`, `a = 1`, and `k = 1`: the band rule covers the
third conversation's contrast with probability at least `2/3`. -/
theorem band_coverage_uniform :
    let ν : Measure (Unit × ℝ) := (Measure.dirac ()).prod (volume.restrict (Set.Icc (0 : ℝ) 1))
    ν.real {x | x.2 ≤ 1 / 2} = 1 / 2 ∧
      1 - (1 : ℝ) / 3 ≤ (Measure.pi fun _ : Fin 3 => ν).real
        {z | Conformal.Accepts 1 Finset.univ (bandScore (fun _ => (0 : ℝ)) (fun _ => 1) z) 0} := by
  intro ν
  haveI : IsProbabilityMeasure (volume.restrict (Set.Icc (0 : ℝ) 1)) :=
    ⟨by rw [Measure.restrict_apply_univ, Real.volume_Icc]; norm_num⟩
  refine ⟨?_, ?_⟩
  · have e : {x : Unit × ℝ | x.2 ≤ 1 / 2} = Set.univ ×ˢ Set.Iic (1 / 2) := by
      ext x
      simp
    have e2 : Set.Iic (1 / 2 : ℝ) ∩ Set.Icc 0 1 = Set.Icc 0 (1 / 2) := by
      ext v
      simp only [Set.mem_inter_iff, Set.mem_Iic, Set.mem_Icc]
      constructor
      · rintro ⟨h1, h2, -⟩
        exact ⟨h2, h1⟩
      · rintro ⟨h1, h2⟩
        exact ⟨h2, h1, by linarith⟩
    rw [e, measureReal_prod_prod, probReal_univ, one_mul,
      measureReal_restrict_apply measurableSet_Iic, e2, Real.volume_real_Icc_of_le (by norm_num)]
    norm_num
  · have h := band_coverage_iid (ι := Fin 3) (m := fun _ : Unit => (0 : ℝ))
      (a := fun _ : Unit => (1 : ℝ)) measurable_const measurable_const ν
      (Finset.mem_univ (0 : Fin 3)) 1
    simpa [Finset.card_univ] using h

#print axioms coverage_le_resolution
#print axioms resolution_lower_bound
#print axioms mixture_attains
#print axioms mixture_witness
#print axioms resolution_numbers
#print axioms marginal_insufficient
#print axioms coverage_law_invariant
#print axioms band_iff
#print axioms band_accepts_zero
#print axioms band_coverage
#print axioms iid_invariant
#print axioms band_coverage_iid
#print axioms band_coverage_uniform

end

end TimeFrequency.Crossing
