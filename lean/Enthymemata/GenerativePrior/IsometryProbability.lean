import Enthymemata.GenerativePrior.PiecewiseIsometry
import Enthymemata.BassContractionCover
import Mathlib.Analysis.Complex.ExponentialBounds

/-!
# From concentration for one vector to the isometry condition (S42)

Foucart and Rauhut 2013, Theorems 9.9 and 9.11 with Remark 9.10(a), read with the strict event of
errata N061/N068. A random linear map `A_ω` *concentrates* with `(c, m)` when for every `x` and
`t ∈ (0, 1)`, `μ{|‖A_ω x‖² − ‖x‖²| > t‖x‖²} ≤ 2·exp(−c·t²·m)` (outer measure throughout).

* `subspaceBad_le`: on a subspace with a finite `ρ`-net `U`, the isometry at `t/(1 − 2ρ)` fails with
  probability at most `2·|U|·exp(−c·t²·m)`.
* `exists_ballNet_card`: the ball of an `s`-dimensional space has a `ρ`-net of at most
  `(1 + 2/ρ)^s` points.
* `rho0_facts`, `subspaceBad_le_exp`, `subspace_rows`: with `ρ₀ = 2/(e^{7/2} − 1)`, failure at `δ`
  has probability at most `2·exp(−(3c/4)δ²m + (7/2)s)`, at most `ε` once
  `m ≥ (2/(3c))δ⁻²(7s + 2 ln(2/ε))`.
* `family_bad_le`: `P` subspaces of dimension `≤ d`: `2P·exp(−(3c/4)δ²m + (7/2)d)`.
* `generator_bad_le`, `generator_rows`, `row_count_instance`: a generator covered by `P` pieces of
  dimension `≤ k` fails the condition of S19 with probability at most
  `2P⁴·exp(−(3c/4)δ²m + 14k)`, at most `ε` once `m ≥ (4/(3cδ²))(14k + 4 ln P + ln(2/ε))`; at
  `k = 4`, `ln P = 8 ln(16e)`, `δ = 1/5`, `ε = 1/100`, `c = 1/12` the threshold is below `72809`.
-/

open RealInnerProductSpace Module MeasureTheory Real
open scoped ENNReal

namespace GenerativePrior

variable {Ω X ι E F : Type*} [MeasurableSpace Ω] [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [NormedAddCommGroup F] [InnerProductSpace ℝ F]

/-- `A` concentrates with `(c, m)`: for every `x` and `t ∈ (0, 1)`,
`μ{|‖A_ω x‖² − ‖x‖²| > t‖x‖²} ≤ 2·exp(−c·t²·m)`. -/
def Concentrates (μ : Measure Ω) (A : Ω → E →ₗ[ℝ] F) (c m : ℝ) : Prop :=
  ∀ x : E, ∀ t : ℝ, 0 < t → t < 1 →
    μ {ω | t * ‖x‖ ^ 2 < |‖A ω x‖ ^ 2 - ‖x‖ ^ 2|} ≤ ENNReal.ofReal (2 * exp (-(c * t ^ 2 * m)))

/-- The event that the isometry at level `δ` fails somewhere on `V`. -/
def subspaceBad (A : Ω → E →ₗ[ℝ] F) (V : Submodule ℝ E) (δ : ℝ) : Set Ω :=
  {ω | ∃ x ∈ V, δ * ‖x‖ ^ 2 < |‖A ω x‖ ^ 2 - ‖x‖ ^ 2|}

omit [MeasurableSpace Ω] in
theorem subspaceBad_subset {A : Ω → E →ₗ[ℝ] F} {V : Submodule ℝ E} [FiniteDimensional ℝ V]
    {U : Finset V} {ρ t : ℝ} (hU : IsBallNet (U : Set V) ρ) (hρ0 : 0 ≤ ρ) (hρ : ρ < 1 / 2)
    (ht : 0 ≤ t) :
    subspaceBad A V (t / (1 - 2 * ρ)) ⊆
      ⋃ u ∈ U, {ω | t * ‖(u : E)‖ ^ 2 < |‖A ω u‖ ^ 2 - ‖(u : E)‖ ^ 2|} := by
  intro ω hω
  by_contra hno
  simp only [Set.mem_iUnion, Set.mem_setOf_eq, exists_prop, not_exists, not_and, not_lt] at hno
  obtain ⟨x, hxV, hx⟩ := hω
  have hAU : ∀ u ∈ (U : Set V), |‖(A ω ∘ₗ V.subtype) u‖ ^ 2 - ‖u‖ ^ 2| ≤ t := by
    intro u hu
    have h1 := hno u hu
    have hn : ‖u‖ ≤ 1 := mem_closedBall_zero_iff.1 (hU.1 hu)
    have hn2 : ‖(u : E)‖ ^ 2 ≤ 1 := by
      have : ‖(u : E)‖ = ‖u‖ := rfl
      rw [this]
      nlinarith [norm_nonneg u]
    simp only [LinearMap.comp_apply, Submodule.subtype_apply]
    calc |‖A ω u‖ ^ 2 - ‖u‖ ^ 2| = |‖A ω u‖ ^ 2 - ‖(u : E)‖ ^ 2| := rfl
      _ ≤ t * ‖(u : E)‖ ^ 2 := h1
      _ ≤ t := by nlinarith
  have := (isometry_of_net (A ω ∘ₗ V.subtype) hU hρ0 hρ ht hAU).1 ⟨x, hxV⟩
  simp only [LinearMap.comp_apply, Submodule.subtype_apply] at this
  have e : ‖(⟨x, hxV⟩ : V)‖ = ‖x‖ := rfl
  rw [e] at this
  linarith

/-- **S42, one subspace, given a net.** -/
theorem subspaceBad_le {μ : Measure Ω} {A : Ω → E →ₗ[ℝ] F} {c m : ℝ} (hA : Concentrates μ A c m)
    (V : Submodule ℝ E) [FiniteDimensional ℝ V] {U : Finset V} {ρ t : ℝ}
    (hU : IsBallNet (U : Set V) ρ) (hρ0 : 0 ≤ ρ) (hρ : ρ < 1 / 2) (ht0 : 0 < t) (ht1 : t < 1) :
    μ (subspaceBad A V (t / (1 - 2 * ρ))) ≤
      ENNReal.ofReal (2 * U.card * exp (-(c * t ^ 2 * m))) := by
  calc μ (subspaceBad A V (t / (1 - 2 * ρ)))
      ≤ μ (⋃ u ∈ U, {ω | t * ‖(u : E)‖ ^ 2 < |‖A ω u‖ ^ 2 - ‖(u : E)‖ ^ 2|}) :=
        measure_mono (subspaceBad_subset hU hρ0 hρ ht0.le)
    _ ≤ ∑ u ∈ U, μ {ω | t * ‖(u : E)‖ ^ 2 < |‖A ω u‖ ^ 2 - ‖(u : E)‖ ^ 2|} :=
        measure_biUnion_finset_le U _
    _ ≤ ∑ _u ∈ U, ENNReal.ofReal (2 * exp (-(c * t ^ 2 * m))) :=
        Finset.sum_le_sum fun u _ => hA u t ht0 ht1
    _ = ENNReal.ofReal (2 * U.card * exp (-(c * t ^ 2 * m))) := by
        rw [Finset.sum_const, nsmul_eq_mul, ← ENNReal.ofReal_natCast,
          ← ENNReal.ofReal_mul (Nat.cast_nonneg _)]
        congr 1
        ring

/-- **S42, nets with the volume count.** -/
theorem exists_ballNet_card [FiniteDimensional ℝ E] {ρ : ℝ} (hρ : 0 < ρ) :
    ∃ U : Finset E, IsBallNet (U : Set E) ρ ∧ (U.card : ℝ) ≤ (1 + 2 / ρ) ^ finrank ℝ E := by
  classical
  set P : ℕ → Prop := fun n => ∃ C : Finset E, C.card = n ∧ (∀ x ∈ C, ‖x‖ ≤ 1) ∧
    ∀ x ∈ C, ∀ y ∈ C, x ≠ y → ρ < dist x y with hP
  have hbound : ∀ C : Finset E, (∀ x ∈ C, ‖x‖ ≤ 1) →
      (∀ x ∈ C, ∀ y ∈ C, x ≠ y → ρ < dist x y) → (C.card : ℝ) ≤ (1 + 2 / ρ) ^ finrank ℝ E := by
    intro C h1 h2
    have := BASS.card_le_of_pairwise_dist C 0 hρ zero_le_one h2
      (fun x hx => by rw [dist_zero_right]; exact h1 x hx)
    simpa using this
  set B := ⌊(1 + 2 / ρ) ^ finrank ℝ E⌋₊ with hB
  have hP0 : P 0 := ⟨∅, rfl, by simp, by simp⟩
  obtain ⟨C, hcard, h1, h2⟩ := Nat.findGreatest_spec (P := P) (Nat.zero_le B) hP0
  refine ⟨C, ⟨fun x hx => mem_closedBall_zero_iff.2 (h1 x hx), fun x hx => ?_⟩, hbound C h1 h2⟩
  by_contra hno
  simp only [not_exists, not_and, not_le] at hno
  have hxC : x ∉ C := fun hxC => by
    have := hno x hxC
    simp at this
    linarith
  have hPn : P (Nat.findGreatest P B + 1) := by
    refine ⟨insert x C, by rw [Finset.card_insert_of_notMem hxC, hcard], fun y hy => ?_,
      fun y hy z hz hyz => ?_⟩
    · rcases Finset.mem_insert.1 hy with hyx | hy'
      · rw [hyx]
        exact mem_closedBall_zero_iff.1 hx
      · exact h1 y hy'
    · rcases Finset.mem_insert.1 hy with hyx | hy' <;> rcases Finset.mem_insert.1 hz with hzx | hz'
      · exact absurd (hyx.trans hzx.symm) hyz
      · rw [hyx, dist_eq_norm]
        exact hno z hz'
      · rw [hzx, dist_comm, dist_eq_norm]
        exact hno y hy'
      · exact h2 y hy' z hz' hyz
  have hle : Nat.findGreatest P B + 1 ≤ B := by
    obtain ⟨C', hc', h1', h2'⟩ := hPn
    have := hbound C' h1' h2'
    rw [hc'] at this
    exact Nat.le_floor this
  exact Nat.findGreatest_is_greatest (Nat.lt_succ_self _) hle hPn

/-! ### The book's constants -/

/-- `ρ₀ = 2/(e^{7/2} − 1)`. -/
noncomputable def rho0 : ℝ := 2 / (exp (7 / 2) - 1)

theorem exp_seven_halves_ge : 32 ≤ exp (7 / 2) := by
  have h1 := exp_one_gt_d9
  have h2 := quadratic_le_exp_of_nonneg (show (0 : ℝ) ≤ 1 / 2 by norm_num)
  have e : exp (7 / 2) = exp 1 ^ 3 * exp (1 / 2) := by
    rw [← exp_nat_mul, ← exp_add]
    norm_num
  rw [e]
  have h3 : (2.7182818283 : ℝ) ^ 3 ≤ exp 1 ^ 3 := pow_le_pow_left₀ (by norm_num) h1.le 3
  nlinarith [exp_pos (1 / 2 : ℝ)]

/-- **S42, the book's constants.** `0 < ρ₀ < 1/2`, `ln(1 + 2/ρ₀) = 7/2` and `(1 − 2ρ₀)² ≥ 3/4`. -/
theorem rho0_facts :
    0 < rho0 ∧ rho0 < 1 / 2 ∧ log (1 + 2 / rho0) = 7 / 2 ∧ 3 / 4 ≤ (1 - 2 * rho0) ^ 2 := by
  have he := exp_seven_halves_ge
  have hpos : 0 < exp (7 / 2) - 1 := by linarith
  have hr : rho0 ≤ 2 / 31 := by
    unfold rho0
    rw [div_le_div_iff₀ hpos (by norm_num)]
    linarith
  have hr0 : 0 < rho0 := div_pos two_pos hpos
  refine ⟨hr0, by linarith, ?_, by nlinarith⟩
  have : 1 + 2 / rho0 = exp (7 / 2) := by
    unfold rho0
    field_simp
    ring
  rw [this, log_exp]

/-- **S42, one subspace of dimension at most `s`.** -/
theorem subspaceBad_le_exp {μ : Measure Ω} {A : Ω → E →ₗ[ℝ] F} {c m : ℝ} (hc : 0 ≤ c)
    (hm : 0 ≤ m) (hA : Concentrates μ A c m) (V : Submodule ℝ E) [FiniteDimensional ℝ V] {s : ℕ}
    (hs : finrank ℝ V ≤ s) {δ : ℝ} (hδ0 : 0 < δ) (hδ1 : δ < 1) :
    μ (subspaceBad A V δ) ≤ ENNReal.ofReal (2 * exp (-(3 * c / 4) * δ ^ 2 * m + 7 / 2 * s)) := by
  obtain ⟨hr0, hr, hlog, hsq⟩ := rho0_facts
  obtain ⟨U, hU, hcard⟩ := exists_ballNet_card (E := V) hr0
  have h12 : 0 < 1 - 2 * rho0 := by linarith
  set t := δ * (1 - 2 * rho0) with ht
  have ht0 : 0 < t := mul_pos hδ0 h12
  have ht1 : t < 1 := by
    have : 1 - 2 * rho0 ≤ 1 := by linarith
    nlinarith
  have hδt : t / (1 - 2 * rho0) = δ := by rw [ht]; field_simp
  have h := subspaceBad_le hA V hU hr0.le hr ht0 ht1
  rw [hδt] at h
  refine h.trans (ENNReal.ofReal_le_ofReal ?_)
  have hexp : (1 + 2 / rho0) = exp (7 / 2) := by rw [← hlog, exp_log (by positivity)]
  have hcard' : (U.card : ℝ) ≤ exp (7 / 2 * s) := by
    calc (U.card : ℝ) ≤ (1 + 2 / rho0) ^ finrank ℝ V := hcard
      _ = exp (7 / 2 * finrank ℝ V) := by rw [hexp, ← exp_nat_mul]; ring_nf
      _ ≤ exp (7 / 2 * s) := exp_le_exp.2 (by
          have : (finrank ℝ V : ℝ) ≤ s := by exact_mod_cast hs
          linarith)
  have hk : exp (-(c * t ^ 2 * m)) ≤ exp (-(3 * c / 4) * δ ^ 2 * m) := by
    refine exp_le_exp.2 ?_
    have : 3 / 4 * δ ^ 2 ≤ t ^ 2 := by
      rw [ht, mul_pow]
      nlinarith [sq_nonneg δ]
    nlinarith [mul_le_mul_of_nonneg_left this (mul_nonneg hc hm)]
  calc 2 * (U.card : ℝ) * exp (-(c * t ^ 2 * m))
      ≤ 2 * exp (7 / 2 * s) * exp (-(3 * c / 4) * δ ^ 2 * m) := by
        gcongr
    _ = 2 * exp (-(3 * c / 4) * δ ^ 2 * m + 7 / 2 * s) := by rw [mul_assoc, ← exp_add]; ring_nf

/-- **S42, the row count for one subspace.** -/
theorem subspace_rows {c m δ ε : ℝ} {s : ℕ} (hc : 0 < c) (hδ0 : 0 < δ) (hε0 : 0 < ε)
    (hm : 2 / (3 * c) * δ⁻¹ ^ 2 * (7 * s + 2 * log (2 / ε)) ≤ m) :
    2 * exp (-(3 * c / 4) * δ ^ 2 * m + 7 / 2 * s) ≤ ε := by
  have hkey : 7 / 2 * s + log (2 / ε) ≤ 3 * c / 4 * δ ^ 2 * m := by
    have h := mul_le_mul_of_nonneg_left hm (show 0 ≤ 3 * c / 4 * δ ^ 2 by positivity)
    have e : 3 * c / 4 * δ ^ 2 * (2 / (3 * c) * δ⁻¹ ^ 2 * (7 * s + 2 * log (2 / ε))) =
        7 / 2 * s + log (2 / ε) := by
      field_simp
      ring
    linarith
  have : exp (-(3 * c / 4) * δ ^ 2 * m + 7 / 2 * s) ≤ exp (-log (2 / ε)) :=
    exp_le_exp.2 (by linarith)
  rw [exp_neg, exp_log (by positivity), inv_div] at this
  linarith

/-- **S42, many subspaces.** -/
theorem family_bad_le [Fintype ι] {μ : Measure Ω} {A : Ω → E →ₗ[ℝ] F} {c m : ℝ} (hc : 0 ≤ c)
    (hm : 0 ≤ m) (hA : Concentrates μ A c m) (V : ι → Submodule ℝ E)
    [∀ i, FiniteDimensional ℝ (V i)] {d : ℕ} (hd : ∀ i, finrank ℝ (V i) ≤ d) {δ : ℝ}
    (hδ0 : 0 < δ) (hδ1 : δ < 1) :
    μ (⋃ i, subspaceBad A (V i) δ) ≤
      ENNReal.ofReal (2 * Fintype.card ι * exp (-(3 * c / 4) * δ ^ 2 * m + 7 / 2 * d)) := by
  calc μ (⋃ i, subspaceBad A (V i) δ) ≤ ∑ i, μ (subspaceBad A (V i) δ) :=
        measure_iUnion_fintype_le μ _
    _ ≤ ∑ _i : ι, ENNReal.ofReal (2 * exp (-(3 * c / 4) * δ ^ 2 * m + 7 / 2 * d)) :=
        Finset.sum_le_sum fun i _ => subspaceBad_le_exp hc hm hA (V i) (hd i) hδ0 hδ1
    _ = _ := by
        rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, ← ENNReal.ofReal_natCast,
          ← ENNReal.ofReal_mul (Nat.cast_nonneg _)]
        congr 1
        ring

/-- **S42, the generator.** A generator covered by `P` pieces of dimension at most `k` fails the
condition of S19 with probability at most `2P⁴·exp(−(3c/4)δ²m + 14k)`. -/
theorem generator_bad_le [Fintype ι] {μ : Measure Ω} {A : Ω → E →ₗ[ℝ] F} {c m : ℝ} (hc : 0 ≤ c)
    (hm : 0 ≤ m) (hA : Concentrates μ A c m) (V : ι → Submodule ℝ E)
    [∀ i, FiniteDimensional ℝ (V i)] {k : ℕ} (hk : ∀ i, finrank ℝ (V i) ≤ k) {G : X → E}
    (hG : Covers V G) {δ : ℝ} (hδ0 : 0 < δ) (hδ1 : δ < 1) :
    μ {ω | ¬ RangeRestrictedIsometry (A ω) G δ} ≤
      ENNReal.ofReal (2 * Fintype.card ι ^ 4 * exp (-(3 * c / 4) * δ ^ 2 * m + 14 * k)) := by
  have hsub : {ω | ¬ RangeRestrictedIsometry (A ω) G δ} ⊆
      ⋃ q : ι × ι × ι × ι, subspaceBad A (fourSpan V q.1 q.2.1 q.2.2.1 q.2.2.2) δ := by
    intro ω hω
    by_contra hno
    simp only [Set.mem_iUnion, not_exists] at hno
    apply hω
    refine rric_of_fourSpans V hG fun i₁ i₂ i₃ i₄ w hw => ?_
    have := hno (i₁, i₂, i₃, i₄)
    simp only [subspaceBad, Set.mem_setOf_eq, not_exists, not_and, not_lt] at this
    exact this w hw
  have hdim := (count_spans V hk).2.1
  haveI hfin : ∀ q : ι × ι × ι × ι, FiniteDimensional ℝ (fourSpan V q.1 q.2.1 q.2.2.1 q.2.2.2) :=
    fun q => by
      unfold fourSpan
      infer_instance
  have hfam := family_bad_le (ι := ι × ι × ι × ι) hc hm hA
    (fun q => fourSpan V q.1 q.2.1 q.2.2.1 q.2.2.2) (d := 4 * k)
    (fun q => hdim q.1 q.2.1 q.2.2.1 q.2.2.2) hδ0 hδ1
  have e : 2 * (Fintype.card (ι × ι × ι × ι) : ℝ) *
        exp (-(3 * c / 4) * δ ^ 2 * m + 7 / 2 * ((4 * k : ℕ) : ℝ)) =
      2 * (Fintype.card ι : ℝ) ^ 4 * exp (-(3 * c / 4) * δ ^ 2 * m + 14 * k) := by
    simp only [Fintype.card_prod]
    push_cast
    ring_nf
  rw [e] at hfam
  exact (measure_mono hsub).trans hfam

/-- **S42, the row count for the generator.** -/
theorem generator_rows {c m δ ε : ℝ} {k P : ℕ} (hc : 0 < c) (hδ0 : 0 < δ) (hε0 : 0 < ε)
    (hP : 1 ≤ P) (hm : 4 / (3 * c * δ ^ 2) * (14 * k + 4 * log P + log (2 / ε)) ≤ m) :
    2 * (P : ℝ) ^ 4 * exp (-(3 * c / 4) * δ ^ 2 * m + 14 * k) ≤ ε := by
  have hP0 : (0 : ℝ) < P := by exact_mod_cast hP
  have hkey : 14 * k + 4 * log P + log (2 / ε) ≤ 3 * c / 4 * δ ^ 2 * m := by
    have h := mul_le_mul_of_nonneg_left hm (show 0 ≤ 3 * c / 4 * δ ^ 2 by positivity)
    have e : 3 * c / 4 * δ ^ 2 * (4 / (3 * c * δ ^ 2) * (14 * k + 4 * log P + log (2 / ε))) =
        14 * k + 4 * log P + log (2 / ε) := by
      field_simp
    linarith
  have h1 : exp (-(3 * c / 4) * δ ^ 2 * m + 14 * k) ≤ exp (-(4 * log P) - log (2 / ε)) :=
    exp_le_exp.2 (by linarith)
  have h2 : exp (-(4 * log P) - log (2 / ε)) = (P : ℝ)⁻¹ ^ 4 * (ε / 2) := by
    rw [show (4 : ℝ) * log P = log ((P : ℝ) ^ 4) by rw [log_pow]; norm_num, sub_eq_add_neg,
      exp_add, exp_neg, exp_neg, exp_log (by positivity), exp_log (by positivity), inv_div,
      inv_pow]
  rw [h2] at h1
  have : (P : ℝ) ^ 4 * ((P : ℝ)⁻¹ ^ 4 * (ε / 2)) = ε / 2 := by field_simp
  nlinarith [pow_pos hP0 4]

/-- **S42, the numeric instance.** At `k = 4`, `ln P = 8·ln(16e)`, `δ = 1/5`, `ε = 1/100` and
`c = 1/12` the row threshold is below `72809`. -/
theorem row_count_instance :
    4 / (3 * (1 / 12) * (1 / 5) ^ 2) * (14 * 4 + 4 * (8 * log (16 * exp 1)) + log (2 / (1 / 100)))
      < 72809 := by
  have hl2 := log_two_lt_d9
  have h16 : log (16 * exp 1) = 4 * log 2 + 1 := by
    rw [log_mul (by norm_num) (exp_pos 1).ne', log_exp,
      show (16 : ℝ) = 2 ^ 4 by norm_num, log_pow]
    push_cast
    ring
  have h200 : log (2 / (1 / 100)) < 5.2984 := by
    rw [show (2 : ℝ) / (1 / 100) = 200 by norm_num, log_lt_iff_lt_exp (by norm_num)]
    have e : exp 5.2984 = exp 1 ^ 5 * exp 0.2984 := by
      rw [← exp_nat_mul, ← exp_add]
      norm_num
    rw [e]
    have h1 : (2.7182818283 : ℝ) ^ 5 ≤ exp 1 ^ 5 :=
      pow_le_pow_left₀ (by norm_num) exp_one_gt_d9.le 5
    have h2 := sum_le_exp_of_nonneg (show (0 : ℝ) ≤ 0.2984 by norm_num) 5
    simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at h2
    norm_num at h2
    nlinarith [exp_pos (0.2984 : ℝ)]
  rw [h16]
  nlinarith

/-- The trivial witness: a map that is an isometry for every `ω` concentrates with any `(c, m)`,
for any measure, because its events are empty. -/
theorem concentrates_id (μ : Measure Ω) (c m : ℝ) :
    Concentrates μ (fun _ : Ω => (LinearMap.id : E →ₗ[ℝ] E)) c m := by
  intro x t ht0 _
  have : {ω : Ω | t * ‖x‖ ^ 2 < |‖(LinearMap.id : E →ₗ[ℝ] E) x‖ ^ 2 - ‖x‖ ^ 2|} = ∅ := by
    ext ω
    simp only [LinearMap.id_apply, sub_self, abs_zero, Set.mem_setOf_eq, Set.mem_empty_iff_false,
      iff_false, not_lt]
    positivity
  rw [this, measure_empty]
  exact zero_le

#print axioms subspaceBad_le
#print axioms concentrates_id
#print axioms exists_ballNet_card
#print axioms rho0_facts
#print axioms subspaceBad_le_exp
#print axioms subspace_rows
#print axioms family_bad_le
#print axioms generator_bad_le
#print axioms generator_rows
#print axioms row_count_instance

end GenerativePrior
