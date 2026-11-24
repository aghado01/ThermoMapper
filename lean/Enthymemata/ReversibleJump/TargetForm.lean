import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.LinearAlgebra.Matrix.DotProduct
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Tactic.FieldSimp

/-!
# The target's form (S60)

Statement S60 of `issues/lean/free-knot-spline-statements-brief.md` (E1, E2, E7, and item 6 of the
BAMRS brief).

* **E1.** `volume_orderedSimplex`: the ordered simplex `0 < ξ₁ < ⋯ < ξ_k < t` has volume `t^k/k!`.
  So `k` ordered uniform knots on `(0, t)` have density `k!/t^k` (`lintegral_orderedDensity`),
  the target is `log p(k) + log k! + …`, and integrating the knots out leaves `p(k)`
  (`count_marginal`): `p` is the count law.
* **E2.** `unitInfo_scale_eq`, `unitInfo_scale_pos_iff`: the unit-information marginal's scale
  `a = ỹᵀỹ − (m/(m+1))·bᵀG⁻¹b`, with `G = ZᵀZ` and `b = Zᵀỹ`, is
  `‖ỹ − Zβ̂‖² + bᵀG⁻¹b/(m + 1)`, so `a > 0` exactly when `ỹ ≠ 0`.
* **E7.** `restricted_count_marginal`: restricting the prior to an admissible set gives the count
  vector the law `∝ p(k)·s(k)`, with `s(k)` the share of knot placements admitted at `k`; with a
  product of axes, `p(k) = Πₐ pₐ(kₐ)`. `count_law_product_iff`: on two axes the restricted law is
  a product exactly when `s` factors, so the counts are dependent after admission whenever it
  does not; `sumGate_not_factor` is a gate that does not.
* **Item 6.** `wholeStateLaw_eq`: drawing every axis and rejecting the whole state samples the
  restricted law. `partialRedrawLaw_eq`: redrawing only the refused axis samples another.
  `rejection_schemes_differ` is the finite witness.
-/

open MeasureTheory Set Matrix

namespace ReversibleJump

/-! ### E1: the ordered simplex -/

/-- `k` knots strictly increasing inside `(0, t)`. -/
def orderedSimplex (k : ℕ) (t : ℝ) : Set (Fin k → ℝ) :=
  {x | (∀ i j, i < j → x i < x j) ∧ (∀ i, 0 < x i) ∧ ∀ i, x i < t}

theorem measurableSet_orderedSimplex (k : ℕ) (t : ℝ) : MeasurableSet (orderedSimplex k t) := by
  have h1 : ∀ i j : Fin k, MeasurableSet {x : Fin k → ℝ | x i < x j} := fun i j =>
    measurableSet_lt (measurable_pi_apply i) (measurable_pi_apply j)
  have h2 : ∀ i : Fin k, MeasurableSet {x : Fin k → ℝ | 0 < x i} := fun i =>
    measurableSet_lt measurable_const (measurable_pi_apply i)
  have h3 : ∀ i : Fin k, MeasurableSet {x : Fin k → ℝ | x i < t} := fun i =>
    measurableSet_lt (measurable_pi_apply i) measurable_const
  have : orderedSimplex k t = (⋂ i, ⋂ j, ⋂ (_ : i < j), {x : Fin k → ℝ | x i < x j}) ∩
      ((⋂ i, {x : Fin k → ℝ | 0 < x i}) ∩ ⋂ i, {x : Fin k → ℝ | x i < t}) := by
    ext x; simp [orderedSimplex]
  rw [this]
  exact (MeasurableSet.iInter fun i => MeasurableSet.iInter fun j =>
    MeasurableSet.iInter fun _ => h1 i j).inter
      ((MeasurableSet.iInter h2).inter (MeasurableSet.iInter h3))

/-- The last knot and the simplex of the others below it. -/
def lastSplit (k : ℕ) (t : ℝ) : Set (ℝ × (Fin k → ℝ)) :=
  {p | 0 < p.1 ∧ p.1 < t ∧ p.2 ∈ orderedSimplex k p.1}

theorem measurableSet_lastSplit (k : ℕ) (t : ℝ) : MeasurableSet (lastSplit k t) := by
  have g1 : ∀ i j : Fin k, MeasurableSet {p : ℝ × (Fin k → ℝ) | p.2 i < p.2 j} := fun i j =>
    measurableSet_lt ((measurable_pi_apply i).comp measurable_snd)
      ((measurable_pi_apply j).comp measurable_snd)
  have g2 : ∀ i : Fin k, MeasurableSet {p : ℝ × (Fin k → ℝ) | 0 < p.2 i} := fun i =>
    measurableSet_lt measurable_const ((measurable_pi_apply i).comp measurable_snd)
  have g3 : ∀ i : Fin k, MeasurableSet {p : ℝ × (Fin k → ℝ) | p.2 i < p.1} := fun i =>
    measurableSet_lt ((measurable_pi_apply i).comp measurable_snd) measurable_fst
  have g4 : MeasurableSet {p : ℝ × (Fin k → ℝ) | 0 < p.1} :=
    measurableSet_lt measurable_const measurable_fst
  have g5 : MeasurableSet {p : ℝ × (Fin k → ℝ) | p.1 < t} :=
    measurableSet_lt measurable_fst measurable_const
  have : lastSplit k t = {p : ℝ × (Fin k → ℝ) | 0 < p.1} ∩ ({p | p.1 < t} ∩
      ((⋂ i, ⋂ j, ⋂ (_ : i < j), {p : ℝ × (Fin k → ℝ) | p.2 i < p.2 j}) ∩
        ((⋂ i, {p : ℝ × (Fin k → ℝ) | 0 < p.2 i}) ∩
          ⋂ i, {p : ℝ × (Fin k → ℝ) | p.2 i < p.1}))) := by
    ext p; simp [lastSplit, orderedSimplex]
  rw [this]
  exact g4.inter (g5.inter ((MeasurableSet.iInter fun i => MeasurableSet.iInter fun j =>
    MeasurableSet.iInter fun _ => g1 i j).inter
      ((MeasurableSet.iInter g2).inter (MeasurableSet.iInter g3))))

/-- Splitting off the last coordinate maps the `(k+1)`-simplex onto `lastSplit`. -/
theorem orderedSimplex_succ (k : ℕ) (t : ℝ) :
    orderedSimplex (k + 1) t =
      MeasurableEquiv.piFinSuccAbove (fun _ : Fin (k + 1) => ℝ) (Fin.last k) ⁻¹' lastSplit k t := by
  ext x
  simp only [orderedSimplex, lastSplit, Set.mem_preimage, Set.mem_setOf_eq,
    MeasurableEquiv.piFinSuccAbove_apply, Fin.insertNthEquiv_symm_apply, Fin.removeNth,
    Fin.succAbove_last_apply]
  constructor
  · rintro ⟨hmono, hpos, hlt⟩
    exact ⟨hpos _, hlt _, fun i j hij => hmono _ _ (Fin.castSucc_lt_castSucc_iff.2 hij),
      fun i => hpos _, fun i => hmono _ _ (Fin.castSucc_lt_last i)⟩
  · rintro ⟨hz, hzt, hmono, hpos, hlt⟩
    refine ⟨fun i j hij => ?_, fun i => ?_, fun i => ?_⟩
    · rcases Fin.eq_castSucc_or_eq_last j with ⟨j', rfl⟩ | rfl
      · rcases Fin.eq_castSucc_or_eq_last i with ⟨i', rfl⟩ | rfl
        · exact hmono _ _ (Fin.castSucc_lt_castSucc_iff.1 hij)
        · exact absurd hij (not_lt.2 (Fin.le_last _))
      · rcases Fin.eq_castSucc_or_eq_last i with ⟨i', rfl⟩ | rfl
        · exact hlt i'
        · exact absurd hij (lt_irrefl _)
    · rcases Fin.eq_castSucc_or_eq_last i with ⟨i', rfl⟩ | rfl
      · exact hpos i'
      · exact hz
    · rcases Fin.eq_castSucc_or_eq_last i with ⟨i', rfl⟩ | rfl
      · exact (hlt i').trans hzt
      · exact hzt

/-- **E1.** The ordered simplex `0 < ξ₁ < ⋯ < ξ_k < t` has volume `t^k/k!`. -/
theorem volume_orderedSimplex (k : ℕ) {t : ℝ} (ht : 0 ≤ t) :
    volume (orderedSimplex k t) = ENNReal.ofReal (t ^ k / k.factorial) := by
  induction k generalizing t with
  | zero =>
    have : orderedSimplex 0 t = univ := by
      ext x; simp [orderedSimplex]
    rw [this, MeasureTheory.volume_pi, Measure.pi_univ]
    simp
  | succ k ih =>
    have hmp := MeasureTheory.measurePreserving_piFinSuccAbove
      (fun _ : Fin (k + 1) => (volume : Measure ℝ)) (Fin.last k)
    rw [orderedSimplex_succ, MeasureTheory.volume_pi,
      hmp.measure_preimage (measurableSet_lastSplit k t).nullMeasurableSet,
      Measure.prod_apply (measurableSet_lastSplit k t)]
    have hslice : ∀ z : ℝ, (Measure.pi fun _ : Fin k => (volume : Measure ℝ))
        (Prod.mk z ⁻¹' lastSplit k t) =
          (Ioo 0 t).indicator (fun z => ENNReal.ofReal (z ^ k / k.factorial)) z := by
      intro z
      by_cases hz : z ∈ Ioo 0 t
      · rw [indicator_of_mem hz]
        have : Prod.mk z ⁻¹' lastSplit k t = orderedSimplex k z := by
          ext y; simp [lastSplit, hz.1, hz.2]
        rw [this, ← MeasureTheory.volume_pi, ih hz.1.le]
      · rw [indicator_of_notMem hz]
        have : Prod.mk z ⁻¹' lastSplit k t = ∅ := by
          ext y
          simp only [lastSplit, mem_preimage, mem_setOf_eq, mem_empty_iff_false, iff_false]
          rintro ⟨h1, h2, -⟩
          exact hz ⟨h1, h2⟩
        rw [this, measure_empty]
    simp_rw [hslice]
    rw [lintegral_indicator measurableSet_Ioo]
    have hint : IntegrableOn (fun z : ℝ => z ^ k / k.factorial) (Ioo 0 t) :=
      ((continuous_pow k).div_const _).integrableOn_Icc.mono_set Ioo_subset_Icc_self
    rw [← ofReal_integral_eq_lintegral_ofReal hint
      (ae_restrict_of_forall_mem measurableSet_Ioo fun z hz => by
        have := hz.1; positivity),
      ← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le ht,
      intervalIntegral.integral_div, integral_pow, Nat.factorial_succ]
    congr 1
    push_cast
    field_simp
    ring

/-- **E1.** On `(0, t)` the ordered uniform knots have density `k!/t^k`: it integrates to one. -/
theorem lintegral_orderedDensity (k : ℕ) {t : ℝ} (ht : 0 < t) :
    ∫⁻ _ in orderedSimplex k t, ENNReal.ofReal (k.factorial / t ^ k) = 1 := by
  rw [setLIntegral_const, volume_orderedSimplex k ht.le,
    ← ENNReal.ofReal_mul (by positivity)]
  have : (k.factorial : ℝ) / t ^ k * (t ^ k / k.factorial) = 1 := by
    have : (k.factorial : ℝ) ≠ 0 := by positivity
    field_simp
  rw [this, ENNReal.ofReal_one]

/-- **E1.** Integrating the knots out of `p(k)·k!/t^k` leaves `p(k)`: `p` is the count law. -/
theorem count_marginal (p : ℕ → ℝ) (k : ℕ) (hp : 0 ≤ p k) {t : ℝ} (ht : 0 < t) :
    ∫⁻ _ in orderedSimplex k t, ENNReal.ofReal (p k * (k.factorial / t ^ k)) =
      ENNReal.ofReal (p k) := by
  rw [show (fun _ : Fin k → ℝ => ENNReal.ofReal (p k * (k.factorial / t ^ k))) =
      fun _ => ENNReal.ofReal (p k) * ENNReal.ofReal (k.factorial / t ^ k) by
    funext _; rw [ENNReal.ofReal_mul hp], lintegral_const_mul _ measurable_const,
    lintegral_orderedDensity k ht, mul_one]

/-! ### E2: the unit-information scale -/

section Scale

variable {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq κ]

omit [DecidableEq κ] in
theorem mulVec_dotProduct_eq (Z : Matrix ι κ ℝ) (u : κ → ℝ) (v : ι → ℝ) :
    (Z *ᵥ u) ⬝ᵥ v = u ⬝ᵥ (Zᵀ *ᵥ v) := by
  rw [dotProduct_comm, dotProduct_mulVec, ← mulVec_transpose, dotProduct_comm]

theorem dotProduct_self_nonneg' {α : Type*} [Fintype α] (v : α → ℝ) : 0 ≤ v ⬝ᵥ v :=
  Finset.sum_nonneg fun i _ => mul_self_nonneg (v i)

/-- **E2.** With `G = ZᵀZ` invertible, `b = Zᵀỹ` and `β̂ = G⁻¹b`, the scale
`ỹᵀỹ − (m/(m+1))·bᵀG⁻¹b` is `‖ỹ − Zβ̂‖² + bᵀG⁻¹b/(m + 1)`, and `bᵀG⁻¹b = ‖Zβ̂‖²`. -/
theorem unitInfo_scale_eq (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) (y : ι → ℝ) {m : ℝ}
    (hm : m + 1 ≠ 0) :
    y ⬝ᵥ y - m / (m + 1) * ((Zᵀ *ᵥ y) ⬝ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y))) =
      (y - Z *ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y))) ⬝ᵥ (y - Z *ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y))) +
        (Z *ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y))) ⬝ᵥ (Z *ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y))) / (m + 1) := by
  set b := Zᵀ *ᵥ y
  set β := (Zᵀ * Z)⁻¹ *ᵥ b
  have hGb : (Zᵀ * Z) *ᵥ β = b := by
    rw [mulVec_mulVec, mul_nonsing_inv _ hG, one_mulVec]
  have hfit : (Z *ᵥ β) ⬝ᵥ (Z *ᵥ β) = β ⬝ᵥ b := by
    rw [mulVec_dotProduct_eq, mulVec_mulVec, hGb]
  have hcross : (Z *ᵥ β) ⬝ᵥ y = β ⬝ᵥ b := mulVec_dotProduct_eq Z β y
  have hquad : b ⬝ᵥ β = β ⬝ᵥ b := dotProduct_comm _ _
  rw [hfit, hquad, sub_dotProduct, dotProduct_sub, dotProduct_sub, hfit, hcross,
    dotProduct_comm y (Z *ᵥ β), hcross]
  field_simp
  ring

/-- **E2.** So, for `m ≥ 0`, the scale is positive exactly when `ỹ ≠ 0`. -/
theorem unitInfo_scale_pos_iff (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) (y : ι → ℝ) {m : ℝ}
    (hm : 0 ≤ m) :
    0 < y ⬝ᵥ y - m / (m + 1) * ((Zᵀ *ᵥ y) ⬝ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y))) ↔ y ≠ 0 := by
  have hm1 : 0 < m + 1 := by linarith
  rw [unitInfo_scale_eq Z hG y hm1.ne']
  set r := y - Z *ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y))
  set f := Z *ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y))
  have hr := dotProduct_self_nonneg' r
  have hf := dotProduct_self_nonneg' f
  constructor
  · rintro hpos rfl
    simp [r, f] at hpos
  · intro hy
    by_contra hle
    push Not at hle
    have hdiv : 0 ≤ f ⬝ᵥ f / (m + 1) := div_nonneg hf hm1.le
    have hr0 : r ⬝ᵥ r = 0 := by linarith
    have hf0 : f ⬝ᵥ f = 0 := by
      have : f ⬝ᵥ f / (m + 1) = 0 := by linarith
      rcases div_eq_zero_iff.1 this with h | h
      · exact h
      · linarith
    apply hy
    have hr' : r = 0 := dotProduct_self_eq_zero.1 hr0
    have hf' : f = 0 := dotProduct_self_eq_zero.1 hf0
    have : y = r + f := (sub_add_cancel y f).symm
    rw [this, hr', hf', add_zero]

end Scale

/-! ### E7: admission and the count law -/

section Admission

variable {K X : Type*} [Fintype X]

/-- The share of knot placements admitted at count `k`, under the placement law `u k`. -/
noncomputable def admittedShare (u : K → X → ℝ) (adm : K → X → Prop)
    [∀ k ξ, Decidable (adm k ξ)] (k : K) : ℝ :=
  ∑ ξ, u k ξ * if adm k ξ then 1 else 0

/-- **E7.** Restricting the prior `p(k)·u_k(ξ)` to the admissible states and summing out the
placements leaves `p(k)·s(k)`, before normalization. -/
theorem restricted_count_marginal (p : K → ℝ) (u : K → X → ℝ) (adm : K → X → Prop)
    [∀ k ξ, Decidable (adm k ξ)] (k : K) :
    ∑ ξ, p k * u k ξ * (if adm k ξ then 1 else 0) = p k * admittedShare u adm k := by
  simp only [admittedShare, Finset.mul_sum, mul_assoc]

/-- **E7**, the product form: with `k` a count per axis and `p(k) = Πₐ pₐ(kₐ)`. -/
theorem restricted_count_marginal_prod {A : Type*} [Fintype A] (pa : A → ℕ → ℝ)
    (u : (A → ℕ) → X → ℝ) (adm : (A → ℕ) → X → Prop) [∀ k ξ, Decidable (adm k ξ)]
    (k : A → ℕ) :
    ∑ ξ, (∏ a, pa a (k a)) * u k ξ * (if adm k ξ then 1 else 0) =
      (∏ a, pa a (k a)) * admittedShare u adm k :=
  restricted_count_marginal (fun k => ∏ a, pa a (k a)) u adm k

/-- **E7.** On two axes, the restricted count law `p₁(k₁)p₂(k₂)s(k₁, k₂)/Z` is a product law
exactly when `s` factors. -/
theorem count_law_product_iff (p₁ p₂ : ℕ → ℝ) (hp₁ : ∀ k, p₁ k ≠ 0) (hp₂ : ∀ k, p₂ k ≠ 0)
    (s : ℕ × ℕ → ℝ) {Z : ℝ} (hZ : Z ≠ 0) :
    (∃ q₁ q₂ : ℕ → ℝ, ∀ k₁ k₂, p₁ k₁ * p₂ k₂ * s (k₁, k₂) / Z = q₁ k₁ * q₂ k₂) ↔
      ∃ s₁ s₂ : ℕ → ℝ, ∀ k₁ k₂, s (k₁, k₂) = s₁ k₁ * s₂ k₂ := by
  constructor
  · rintro ⟨q₁, q₂, h⟩
    refine ⟨fun k₁ => Z * q₁ k₁ / p₁ k₁, fun k₂ => q₂ k₂ / p₂ k₂, fun k₁ k₂ => ?_⟩
    have := h k₁ k₂
    have h1 := hp₁ k₁
    have h2 := hp₂ k₂
    field_simp at this ⊢
    linear_combination this
  · rintro ⟨s₁, s₂, h⟩
    refine ⟨fun k₁ => p₁ k₁ * s₁ k₁ / Z, fun k₂ => p₂ k₂ * s₂ k₂, fun k₁ k₂ => ?_⟩
    rw [h]
    ring

/-- A gate on the total count, admitting `k₁ + k₂ ≤ 1`, does not factor. -/
theorem sumGate_not_factor :
    ¬ ∃ s₁ s₂ : ℕ → ℝ, ∀ k₁ k₂, (if k₁ + k₂ ≤ 1 then (1 : ℝ) else 0) = s₁ k₁ * s₂ k₂ := by
  rintro ⟨s₁, s₂, h⟩
  have e01 : (1 : ℝ) = s₁ 0 * s₂ 1 := by have := h 0 1; rwa [if_pos (by norm_num)] at this
  have e10 : (1 : ℝ) = s₁ 1 * s₂ 0 := by have := h 1 0; rwa [if_pos (by norm_num)] at this
  have e11 : (0 : ℝ) = s₁ 1 * s₂ 1 := by have := h 1 1; rwa [if_neg (by norm_num)] at this
  have : s₁ 1 * s₂ 0 * (s₁ 0 * s₂ 1) = s₁ 1 * s₂ 1 * (s₁ 0 * s₂ 0) := by ring
  rw [← e10, ← e01, ← e11] at this
  norm_num at this

end Admission

/-! ### Item 6: whole-state rejection against partial redraw -/

section Rejection

variable {X₁ X₂ : Type*} [Fintype X₁] [Fintype X₂]

/-- The admitted mass of a law `P` on a finite space. -/
noncomputable def admittedMass {X : Type*} [Fintype X] (P : X → ℝ) (A : X → Prop)
    [DecidablePred A] : ℝ :=
  ∑ x, P x * if A x then 1 else 0

/-- The law returned by drawing the whole state from `P₁ ⊗ P₂` until it is admitted: the
probability of `x` is the sum over the number `n` of refused rounds of
`(1 − P(A))ⁿ·P(x)·1_A(x)`. -/
noncomputable def wholeStateLaw (P₁ : X₁ → ℝ) (P₂ : X₂ → ℝ) (A : X₁ × X₂ → Prop)
    [DecidablePred A] (x : X₁ × X₂) : ℝ :=
  ∑' n : ℕ, (1 - admittedMass (fun y => P₁ y.1 * P₂ y.2) A) ^ n *
    (P₁ x.1 * P₂ x.2 * if A x then 1 else 0)

/-- The law returned by drawing the first axis once and redrawing the second until the state is
admitted: given `x₁`, a geometric number of refused redraws of `x₂`. -/
noncomputable def partialRedrawLaw (P₁ : X₁ → ℝ) (P₂ : X₂ → ℝ) (A : X₁ × X₂ → Prop)
    [DecidablePred A] (x : X₁ × X₂) : ℝ :=
  P₁ x.1 * ∑' n : ℕ, (1 - admittedMass P₂ (fun y => A (x.1, y))) ^ n *
    (P₂ x.2 * if A x then 1 else 0)

theorem tsum_geometric_mul {r c : ℝ} (h0 : 0 < r) (h1 : r ≤ 1) :
    ∑' n : ℕ, (1 - r) ^ n * c = c / r := by
  rw [tsum_mul_right, tsum_geometric_of_lt_one (by linarith) (by linarith), sub_sub_cancel,
    inv_mul_eq_div]

/-- **Item 6.** Whole-state rejection samples the restricted law `P(x)·1_A(x)/P(A)`. -/
theorem wholeStateLaw_eq (P₁ : X₁ → ℝ) (P₂ : X₂ → ℝ) (A : X₁ × X₂ → Prop) [DecidablePred A]
    (h0 : 0 < admittedMass (fun y => P₁ y.1 * P₂ y.2) A)
    (h1 : admittedMass (fun y => P₁ y.1 * P₂ y.2) A ≤ 1) (x : X₁ × X₂) :
    wholeStateLaw P₁ P₂ A x =
      P₁ x.1 * P₂ x.2 * (if A x then 1 else 0) / admittedMass (fun y => P₁ y.1 * P₂ y.2) A :=
  tsum_geometric_mul h0 h1

omit [Fintype X₁] in
/-- **Item 6.** Redrawing only the second axis samples `P₁(x₁)·P₂(x₂)·1_A(x)/P₂(A_{x₁})`. -/
theorem partialRedrawLaw_eq (P₁ : X₁ → ℝ) (P₂ : X₂ → ℝ) (A : X₁ × X₂ → Prop) [DecidablePred A]
    (x : X₁ × X₂) (h0 : 0 < admittedMass P₂ (fun y => A (x.1, y)))
    (h1 : admittedMass P₂ (fun y => A (x.1, y)) ≤ 1) :
    partialRedrawLaw P₁ P₂ A x =
      P₁ x.1 * (P₂ x.2 * (if A x then 1 else 0) / admittedMass P₂ (fun y => A (x.1, y))) := by
  rw [partialRedrawLaw, tsum_geometric_mul h0 h1]

/-- The witness: two fair binary axes and the gate that refuses `(true, true)`. -/
def refuseBoth (x : Bool × Bool) : Prop := ¬ (x.1 = true ∧ x.2 = true)

instance : DecidablePred refuseBoth := fun x => by unfold refuseBoth; infer_instance

/-- **Item 6, the witness.** Whole-state rejection gives `(true, false)` the mass `1/3`, the
restricted law's; the partial redraw gives it `1/2`. -/
theorem rejection_schemes_differ :
    wholeStateLaw (fun _ => (1 / 2 : ℝ)) (fun _ => 1 / 2) refuseBoth (true, false) = 1 / 3 ∧
      partialRedrawLaw (fun _ => (1 / 2 : ℝ)) (fun _ => 1 / 2) refuseBoth (true, false) =
        1 / 2 := by
  have hA : admittedMass (fun y : Bool × Bool => (1 / 2 : ℝ) * (1 / 2)) refuseBoth = 3 / 4 := by
    simp [admittedMass, refuseBoth, Fintype.sum_prod_type]; norm_num
  have hA2 :
      admittedMass (fun _ : Bool => (1 / 2 : ℝ)) (fun y => refuseBoth (true, y)) = 1 / 2 := by
    simp [admittedMass, refuseBoth]
  constructor
  · rw [wholeStateLaw_eq _ _ _ (by rw [hA]; norm_num) (by rw [hA]; norm_num), hA]
    simp [refuseBoth]; norm_num
  · rw [partialRedrawLaw_eq _ _ _ _ (by rw [hA2]; norm_num) (by rw [hA2]; norm_num), hA2]
    simp [refuseBoth]

/-! ### Witnesses for E1, E2 and E7 -/

/-- E1 at `k = 2`, `t = 1`: the triangle `0 < ξ₁ < ξ₂ < 1` has area `1/2`. -/
example : volume (orderedSimplex 2 1) = ENNReal.ofReal (1 / 2) := by
  rw [volume_orderedSimplex 2 zero_le_one]; norm_num [Nat.factorial]

/-- E2 on one observation and one constant column: `Z = (1)`, `ỹ = (2)`, `m = 1`: the residual is
zero, `bᵀG⁻¹b = 4`, and the scale `4 − 4/2 = 2` is positive. -/
example : 0 < ![(2 : ℝ)] ⬝ᵥ ![2] - 1 / (1 + 1) * ((!![(1 : ℝ)]ᵀ *ᵥ ![2]) ⬝ᵥ
    ((!![(1 : ℝ)]ᵀ * !![1])⁻¹ *ᵥ (!![(1 : ℝ)]ᵀ *ᵥ ![2]))) :=
  (unitInfo_scale_pos_iff !![(1 : ℝ)] (by rw [Matrix.det_fin_one]; simp [Matrix.mul_apply]) ![2]
    zero_le_one).2 (by
    intro h; have := congrFun h 0; norm_num at this)

/-- E7 with positive axis laws and the sum gate: the restricted count law is not a product. -/
example : ¬ ∃ q₁ q₂ : ℕ → ℝ, ∀ k₁ k₂, (1 / 2 : ℝ) ^ k₁ * (1 / 3) ^ k₂ *
    (if k₁ + k₂ ≤ 1 then 1 else 0) / 2 = q₁ k₁ * q₂ k₂ := by
  rw [count_law_product_iff (fun k => (1 / 2 : ℝ) ^ k) (fun k => (1 / 3 : ℝ) ^ k)
    (fun _ => by positivity) (fun _ => by positivity) (fun k => if k.1 + k.2 ≤ 1 then 1 else 0)
    two_ne_zero]
  exact sumGate_not_factor

end Rejection

end ReversibleJump
