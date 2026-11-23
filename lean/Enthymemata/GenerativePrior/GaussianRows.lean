import Enthymemata.GenerativePrior.IsometryProbability
import Enthymemata.GenerativePrior.ChiSquareTail
import Mathlib.Probability.Distributions.Gaussian.Multivariate

/-!
# Gaussian rows concentrate (S42)

For independent standard Gaussian vectors `g₁, …, g_m` of `E`, the map
`A_ω x = m^(−1/2)·(⟨gₗ(ω), x⟩)ₗ` concentrates with `(1/12, m)` (`gaussRows_concentrates`), so the
condition of S19 holds off a set of probability at most `ε` once
`m ≥ (16/δ²)(14k + 4 ln P + ln(2/ε))` (`gaussRows_rric`).

* `stdGaussian_inner_law`: `⟨x, g⟩` is `N(0, ‖x‖²)` for a standard Gaussian vector `g`.
* `gaussRows_witness`: independent standard Gaussian vectors exist, as the coordinates of a product.
* `gaussRows_rric_witness`: `1400` rows on `ℝ⁴` and the four-piece generator of S41, end to end.
-/

open RealInnerProductSpace Module MeasureTheory ProbabilityTheory Real
open scoped NNReal ENNReal

namespace GenerativePrior

variable {Ω E : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [NormedAddCommGroup E]
  [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E]

/-- `⟨x, g⟩` for a standard Gaussian vector `g` is `N(0, ‖x‖²)`. -/
theorem stdGaussian_inner_law (x : E) :
    (stdGaussian E).map (fun y => ⟪x, y⟫) = gaussianReal 0 (‖x‖ ^ 2).toNNReal := by
  have hL : (fun y => ⟪x, y⟫) = (innerSL ℝ x : E → ℝ) := by
    funext y
    simp
  rw [hL, IsGaussian.eq_gaussianReal ((stdGaussian E).map (innerSL ℝ x)) inferInstance]
  congr 1
  · rw [integral_map (innerSL ℝ x).continuous.aemeasurable (by fun_prop)]
    simpa using integral_strongDual_stdGaussian (E := E) (innerSL ℝ x)
  · rw [variance_map measurable_id.aemeasurable (innerSL ℝ x).continuous.aemeasurable]
    have := variance_dual_stdGaussian (E := E) (innerSL ℝ x)
    rw [innerSL_apply_norm] at this
    simpa using this

/-- The Gaussian rows map `A_ω x = m^(−1/2)·(⟨gₗ(ω), x⟩)ₗ`. -/
noncomputable def gaussRows (m : ℕ) (g : Fin m → Ω → E) (ω : Ω) :
    E →ₗ[ℝ] EuclideanSpace ℝ (Fin m) where
  toFun x := WithLp.toLp 2 fun l => (√(m : ℝ))⁻¹ * ⟪g l ω, x⟫
  map_add' x y := by
    ext l
    simp [inner_add_right]
    ring
  map_smul' c x := by
    ext l
    simp [inner_smul_right]
    ring

omit [MeasurableSpace Ω] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] in
theorem norm_gaussRows_sq {m : ℕ} (hm : 0 < m) (g : Fin m → Ω → E) (ω : Ω) (x : E) :
    ‖gaussRows m g ω x‖ ^ 2 = (1 / (m : ℝ)) * ∑ l, ⟪x, g l ω⟫ ^ 2 := by
  have hmR : (0 : ℝ) < m := by exact_mod_cast hm
  rw [EuclideanSpace.real_norm_sq_eq, Finset.mul_sum]
  refine Finset.sum_congr rfl fun l _ => ?_
  simp only [gaussRows, LinearMap.coe_mk, AddHom.coe_mk, PiLp.toLp_apply]
  rw [mul_pow, inv_pow, Real.sq_sqrt hmR.le, real_inner_comm]
  ring

/-- **S42, Gaussian rows concentrate** with `(1/12, m)`. -/
theorem gaussRows_concentrates [IsProbabilityMeasure μ] {m : ℕ} (hm : 0 < m)
    {g : Fin m → Ω → E} (hmeas : ∀ l, Measurable (g l))
    (hlaw : ∀ l, HasLaw (g l) (stdGaussian E) μ) (hind : iIndepFun g μ) :
    Concentrates μ (gaussRows m g) (1 / 12) m := by
  intro x t ht0 ht1
  by_cases hx : x = 0
  · have : {ω | t * ‖x‖ ^ 2 < |‖gaussRows m g ω x‖ ^ 2 - ‖x‖ ^ 2|} = ∅ := by
      ext ω
      simp [hx]
    rw [this, measure_empty]
    exact zero_le
  have hxn : 0 < ‖x‖ := norm_pos_iff.2 hx
  set Z : Fin m → Ω → ℝ := fun l ω => ‖x‖⁻¹ * ⟪x, g l ω⟫ with hZ
  have hZm : ∀ l, Measurable (Z l) := fun l => by
    have : Measurable fun y : E => ‖x‖⁻¹ * ⟪x, y⟫ := by fun_prop
    exact this.comp (hmeas l)
  have hZlaw : ∀ l, HasLaw (Z l) (gaussianReal 0 1) μ := by
    intro l
    have h1 : HasLaw (fun ω => ⟪x, g l ω⟫) (gaussianReal 0 (‖x‖ ^ 2).toNNReal) μ :=
      HasLaw.comp ⟨by fun_prop, stdGaussian_inner_law x⟩ (hlaw l)
    have h2 := gaussianReal_const_mul h1 ‖x‖⁻¹
    convert h2 using 2
    · simp
    · ext
      simp only [NNReal.coe_one, NNReal.coe_mul, NNReal.coe_mk]
      rw [Real.coe_toNNReal _ (sq_nonneg _)]
      field_simp
  have hZind : iIndepFun Z μ :=
    hind.comp (fun _ y => ‖x‖⁻¹ * ⟪x, y⟫) (fun _ => by fun_prop)
  have hevent : {ω | t * ‖x‖ ^ 2 < |‖gaussRows m g ω x‖ ^ 2 - ‖x‖ ^ 2|} =
      {ω | t < |(1 / (m : ℝ)) * ∑ l, Z l ω ^ 2 - 1|} := by
    ext ω
    simp only [Set.mem_setOf_eq, norm_gaussRows_sq hm]
    have hx2 : 0 < ‖x‖ ^ 2 := by positivity
    have e : (1 / (m : ℝ)) * ∑ l, ⟪x, g l ω⟫ ^ 2 - ‖x‖ ^ 2 =
        ‖x‖ ^ 2 * ((1 / (m : ℝ)) * ∑ l, Z l ω ^ 2 - 1) := by
      simp only [hZ, mul_pow, inv_pow, ← Finset.mul_sum]
      field_simp
    rw [e, abs_mul, abs_of_pos hx2, mul_comm t, mul_lt_mul_iff_right₀ hx2]
  rw [hevent, ← ofReal_measureReal (measure_ne_top μ _)]
  refine ENNReal.ofReal_le_ofReal ?_
  have h := chi_square_tail hm hZm hZlaw hZind ht0 ht1
  calc μ.real {ω | t < |(1 / (m : ℝ)) * ∑ l, Z l ω ^ 2 - 1|}
      ≤ 2 * exp (-(m * t ^ 2 / 12)) := h.1.trans h.2
    _ = 2 * exp (-(1 / 12 * t ^ 2 * m)) := by ring_nf

/-- **S42, Gaussian rows and the generator.** With `m ≥ (16/δ²)(14k + 4 ln P + ln(2/ε))` Gaussian
rows, `RangeRestrictedIsometry A_ω G δ` fails with probability at most `ε`. -/
theorem gaussRows_rric [IsProbabilityMeasure μ] {m : ℕ} (hm : 0 < m) {g : Fin m → Ω → E}
    (hmeas : ∀ l, Measurable (g l)) (hlaw : ∀ l, HasLaw (g l) (stdGaussian E) μ)
    (hind : iIndepFun g μ) {ι X : Type*} [Fintype ι] (V : ι → Submodule ℝ E)
    [∀ i, FiniteDimensional ℝ (V i)] {k : ℕ} (hk : ∀ i, finrank ℝ (V i) ≤ k) {G : X → E}
    (hG : Covers V G) {δ ε : ℝ} (hδ0 : 0 < δ) (hδ1 : δ < 1) (hε0 : 0 < ε)
    (hP : 1 ≤ Fintype.card ι)
    (hrows : 16 / δ ^ 2 * (14 * k + 4 * log (Fintype.card ι) + log (2 / ε)) ≤ m) :
    μ {ω | ¬ RangeRestrictedIsometry (gaussRows m g ω) G δ} ≤ ENNReal.ofReal ε := by
  have h := generator_bad_le (by norm_num) (Nat.cast_nonneg m)
    (gaussRows_concentrates hm hmeas hlaw hind) V hk hG hδ0 hδ1
  refine h.trans (ENNReal.ofReal_le_ofReal ?_)
  refine generator_rows (c := 1 / 12) (by norm_num) hδ0 hε0 hP ?_
  have e : 4 / (3 * (1 / 12) * δ ^ 2) = 16 / δ ^ 2 := by
    field_simp
    ring
  rw [e]
  exact hrows

omit [FiniteDimensional ℝ E] in
/-- Independent standard Gaussian vectors exist: the coordinates of the product of `m` copies of
`stdGaussian E`. -/
theorem gaussRows_witness [FiniteDimensional ℝ E] (m : ℕ) :
    let P := Measure.pi fun _ : Fin m => stdGaussian E
    (∀ l, Measurable (fun z : Fin m → E => z l)) ∧
      (∀ l, HasLaw (fun z : Fin m → E => z l) (stdGaussian E) P) ∧
      iIndepFun (fun l (z : Fin m → E) => z l) P := by
  intro P
  refine ⟨fun l => measurable_pi_apply l, fun l => ⟨(measurable_pi_apply l).aemeasurable,
    (measurePreserving_eval (fun _ : Fin m => stdGaussian E) l).map_eq⟩, ?_⟩
  exact iIndepFun_pi fun _ => aemeasurable_id

/-- End to end: `1400` Gaussian rows on `ℝ⁴` give the condition of S19 at `δ = 1/2` for the
four-piece generator of S41 (`P = 4`, `k = 1`) off a set of probability at most `1/2`. -/
theorem gaussRows_rric_witness (τ : ℝ) :
    Measure.pi (fun _ : Fin 1400 => stdGaussian (EuclideanSpace ℝ (Fin 4)))
        {z | ¬ RangeRestrictedIsometry (gaussRows 1400 (fun l z => z l) z) (pieceDir τ) (1 / 2)} ≤
      ENNReal.ofReal (1 / 2) := by
  obtain ⟨hm, hl, hi⟩ := gaussRows_witness (E := EuclideanSpace ℝ (Fin 4)) 1400
  refine gaussRows_rric (by norm_num) hm hl hi (pieceLines τ) (k := 1) (fun i => ?_)
    (pieceLines_cover τ) (by norm_num) (by norm_num) (by norm_num) (by simp) ?_
  · exact (finrank_span_le_card ({pieceDir τ i} : Set _)).trans (by simp)
  · have h2 := Real.log_two_lt_d9
    have e4 : log (4 : ℝ) = 2 * log 2 := by
      rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]
      norm_num
    have e2 : log (2 / (1 / 2) : ℝ) = 2 * log 2 := by
      rw [show (2 / (1 / 2) : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]
      norm_num
    simp only [Fintype.card_fin, Nat.cast_ofNat, Nat.cast_one, e4, e2]
    norm_num
    linarith

#print axioms stdGaussian_inner_law
#print axioms gaussRows_concentrates
#print axioms gaussRows_rric
#print axioms gaussRows_witness
#print axioms gaussRows_rric_witness

end GenerativePrior
