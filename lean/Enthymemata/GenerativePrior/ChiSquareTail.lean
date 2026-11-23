import Mathlib.Probability.Distributions.Gaussian.Real
import Mathlib.Probability.Moments.Basic
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-!
# A chi-square tail (S42)

For independent standard normal `Z₁, …, Z_m` and `t ∈ (0, 1)`,
`μ{|(1/m)·Σ Zₗ² − 1| > t} ≤ 2·exp(−m(t²/4 − t³/6)) ≤ 2·exp(−m t²/12)` (`chi_square_tail`).

* `mgf_sq_gaussian`: `E exp(λZ²) = (1 − 2λ)^(−1/2)` for `λ < 1/2`, from the Gaussian integral.
* `log_one_add_le_cubic`, `log_one_sub_le_quadratic`: `log(1 + t) ≤ t − t²/2 + t³/3` and
  `log(1 − t) ≤ −t − t²/2`, by monotonicity.
* `chi_square_witness`: the coordinates of `m` copies of `N(0, 1)` meet the hypotheses.
-/

open Real MeasureTheory ProbabilityTheory
open scoped NNReal

namespace GenerativePrior

/-- `log(1 + t) ≤ t − t²/2 + t³/3` for `t ≥ 0`. -/
theorem log_one_add_le_cubic {t : ℝ} (ht : 0 ≤ t) : log (1 + t) ≤ t - t ^ 2 / 2 + t ^ 3 / 3 := by
  let f : ℝ → ℝ := fun s => s - s ^ 2 / 2 + s ^ 3 / 3 - log (1 + s)
  have hd : ∀ s, 0 ≤ s → HasDerivAt f (s ^ 3 / (1 + s)) s := by
    intro s hs
    have hs1 : (1 + s) ≠ 0 := by positivity
    have h1 : HasDerivAt (fun s => log (1 + s)) (1 / (1 + s)) s := by
      have := ((hasDerivAt_id s).const_add 1).log hs1
      simpa using this
    have h2 : HasDerivAt (fun s : ℝ => s - s ^ 2 / 2 + s ^ 3 / 3) (1 - s + s ^ 2) s := by
      have := ((hasDerivAt_id s).sub ((hasDerivAt_pow 2 s).div_const 2)).add
        ((hasDerivAt_pow 3 s).div_const 3)
      refine this.congr_deriv ?_
      norm_num
    refine (h2.sub h1).congr_deriv ?_
    rw [eq_div_iff hs1]
    field_simp
    ring
  have hmono : MonotoneOn f (Set.Ici 0) := monotoneOn_of_deriv_nonneg (convex_Ici 0)
    (fun s hs => (hd s hs).continuousAt.continuousWithinAt)
    (fun s hs => (hd s (interior_subset hs)).differentiableAt.differentiableWithinAt)
    (fun s hs => by
      rw [interior_Ici] at hs
      rw [(hd s (le_of_lt hs)).deriv]
      have : (0 : ℝ) < s := hs
      positivity)
  have := hmono (Set.mem_Ici.2 le_rfl) (Set.mem_Ici.2 ht) ht
  simp only [f, add_zero, log_one] at this
  norm_num at this
  linarith

/-- `log(1 − t) ≤ −t − t²/2` for `0 ≤ t < 1`. -/
theorem log_one_sub_le_quadratic {t : ℝ} (ht0 : 0 ≤ t) (ht1 : t < 1) :
    log (1 - t) ≤ -t - t ^ 2 / 2 := by
  let g : ℝ → ℝ := fun s => -s - s ^ 2 / 2 - log (1 - s)
  have hd : ∀ s, s < 1 → HasDerivAt g (s ^ 2 / (1 - s)) s := by
    intro s hs
    have hs1 : (1 - s) ≠ 0 := by linarith
    have h1 : HasDerivAt (fun s => log (1 - s)) (-1 / (1 - s)) s := by
      have := ((hasDerivAt_id s).const_sub 1).log hs1
      simpa using this
    have h2 : HasDerivAt (fun s : ℝ => -s - s ^ 2 / 2) (-1 - s) s := by
      have := (hasDerivAt_neg s).sub ((hasDerivAt_pow 2 s).div_const 2)
      refine this.congr_deriv ?_
      norm_num
    refine (h2.sub h1).congr_deriv ?_
    rw [eq_div_iff hs1]
    field_simp
    ring
  have hmono : MonotoneOn g (Set.Ico 0 1) := monotoneOn_of_deriv_nonneg (convex_Ico 0 1)
    (fun s hs => (hd s hs.2).continuousAt.continuousWithinAt)
    (fun s hs => (hd s (interior_subset hs).2).differentiableAt.differentiableWithinAt)
    (fun s hs => by
      rw [interior_Ico] at hs
      rw [(hd s hs.2).deriv]
      have : 0 < 1 - s := by linarith [hs.2]
      positivity)
  have := hmono ⟨le_rfl, by norm_num⟩ ⟨ht0, ht1⟩ ht0
  simp only [g, sub_zero, log_one] at this
  norm_num at this
  linarith

variable {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}

/-- `E exp(λZ²) = (1 − 2λ)^(−1/2)` for a standard normal `Z` and `λ < 1/2`. -/
theorem mgf_sq_gaussian {Z : Ω → ℝ} (hZ : HasLaw Z (gaussianReal 0 1) μ) {l : ℝ} (hl : l < 1 / 2) :
    mgf (fun ω => Z ω ^ 2) μ l = (√(1 - 2 * l))⁻¹ := by
  have hb : 0 < 1 / 2 - l := by linarith
  have hmap : ∫ ω, exp (l * Z ω ^ 2) ∂μ = ∫ x, exp (l * x ^ 2) ∂(gaussianReal 0 1) := by
    rw [← hZ.map_eq, integral_map hZ.aemeasurable (by fun_prop)]
  have e1 : (fun x => gaussianPDFReal 0 1 x • exp (l * x ^ 2)) =
      fun x => (√(2 * π))⁻¹ * exp (-(1 / 2 - l) * x ^ 2) := by
    funext x
    rw [gaussianPDFReal_def, smul_eq_mul]
    simp only [NNReal.coe_one, mul_one, sub_zero]
    rw [mul_assoc, ← exp_add]
    congr 2
    ring
  have h2 : √(π / (1 / 2 - l)) = √(2 * π) / √(1 - 2 * l) := by
    rw [show π / (1 / 2 - l) = 2 * π / (1 - 2 * l) by
        rw [div_eq_div_iff hb.ne' (by linarith)]; ring,
      Real.sqrt_div' _ (by linarith)]
  unfold mgf
  rw [hmap, integral_gaussianReal_eq_integral_smul one_ne_zero, e1, integral_const_mul,
    integral_gaussian, h2]
  have : 0 < √(2 * π) := by positivity
  field_simp

/-- `√x ^ m = exp((m/2)·log x)` for `x > 0`. -/
theorem sqrt_pow_eq_exp {x : ℝ} (hx : 0 < x) (m : ℕ) : √x ^ m = exp (m / 2 * log x) := by
  rw [← exp_log (pow_pos (Real.sqrt_pos.2 hx) m), log_pow, log_sqrt hx.le]
  ring_nf

/-- **S42, a chi-square tail.** -/
theorem chi_square_tail [IsProbabilityMeasure μ] {m : ℕ} (hm : 0 < m) {Z : Fin m → Ω → ℝ}
    (hmeas : ∀ l, Measurable (Z l)) (hlaw : ∀ l, HasLaw (Z l) (gaussianReal 0 1) μ)
    (hind : iIndepFun Z μ) {t : ℝ} (ht0 : 0 < t) (ht1 : t < 1) :
    μ.real {ω | t < |(1 / (m : ℝ)) * ∑ l, Z l ω ^ 2 - 1|} ≤
        2 * exp (-(m * (t ^ 2 / 4 - t ^ 3 / 6))) ∧
      2 * exp (-(m * (t ^ 2 / 4 - t ^ 3 / 6))) ≤ 2 * exp (-(m * t ^ 2 / 12)) := by
  have hmR : (0 : ℝ) < m := by exact_mod_cast hm
  set X : Fin m → Ω → ℝ := fun l ω => Z l ω ^ 2 with hX
  have hXm : ∀ l, Measurable (X l) := fun l => (hmeas l).pow_const 2
  have hXind : iIndepFun X μ := hind.comp (fun _ x => x ^ 2) (fun _ => measurable_id.pow_const 2)
  set S : Ω → ℝ := ∑ l, X l with hSdef
  have hS : ∀ ω, S ω = ∑ l, Z l ω ^ 2 := fun ω => by simp [hSdef, hX, Finset.sum_apply]
  have hmgfS : ∀ l' : ℝ, l' < 1 / 2 → mgf S μ l' = (√(1 - 2 * l'))⁻¹ ^ m := fun l' hl => by
    rw [hXind.mgf_sum hXm]
    simp only [hX, mgf_sq_gaussian (hlaw _) hl, Finset.prod_const, Finset.card_univ,
      Fintype.card_fin]
  have hint : ∀ l' : ℝ, l' < 1 / 2 → Integrable (fun ω => exp (l' * S ω)) μ := fun l' hl => by
    refine hXind.integrable_exp_mul_sum hXm fun l _ => Integrable.of_integral_ne_zero ?_
    have h := mgf_sq_gaussian (hlaw l) hl
    unfold mgf at h
    rw [h]
    have : 0 < √(1 - 2 * l') := Real.sqrt_pos.2 (by linarith)
    positivity
  -- the upper tail
  set lu := t / (2 * (1 + t)) with hlu
  have hlu0 : 0 ≤ lu := by positivity
  have hlu1 : lu < 1 / 2 := by
    rw [hlu, div_lt_iff₀ (by positivity)]
    linarith
  have hup := measure_ge_le_exp_mul_mgf (X := S) (m * (1 + t)) hlu0 (hint lu hlu1)
  rw [hmgfS lu hlu1] at hup
  have hup' : exp (-lu * (m * (1 + t))) * (√(1 - 2 * lu))⁻¹ ^ m ≤
      exp (-(m * (t ^ 2 / 4 - t ^ 3 / 6))) := by
    have e1 : 1 - 2 * lu = (1 + t)⁻¹ := by rw [hlu]; field_simp; ring
    have e2 : (√(1 - 2 * lu))⁻¹ = √(1 + t) := by
      rw [e1, Real.sqrt_inv, inv_inv]
    rw [e2, sqrt_pow_eq_exp (by linarith), ← exp_add]
    refine exp_le_exp.2 ?_
    have hc := log_one_add_le_cubic ht0.le
    have e3 : -lu * (m * (1 + t)) = -(m * t / 2) := by rw [hlu]; field_simp
    rw [e3]
    nlinarith [mul_le_mul_of_nonneg_left hc hmR.le]
  -- the lower tail
  set ll := t / (2 * (1 - t)) with hll
  have hll0 : 0 ≤ ll := by
    have : 0 < 1 - t := by linarith
    positivity
  have hlo := measure_le_le_exp_mul_mgf (X := S) (m * (1 - t)) (neg_nonpos.2 hll0)
    (hint (-ll) (by linarith))
  rw [hmgfS (-ll) (by linarith)] at hlo
  have hlo' : exp (- -ll * (m * (1 - t))) * (√(1 - 2 * -ll))⁻¹ ^ m ≤
      exp (-(m * (t ^ 2 / 4 - t ^ 3 / 6))) := by
    have h1t : 0 < 1 - t := by linarith
    have e1 : 1 - 2 * -ll = (1 - t)⁻¹ := by rw [hll]; field_simp; ring
    have e2 : (√(1 - 2 * -ll))⁻¹ = √(1 - t) := by
      rw [e1, Real.sqrt_inv, inv_inv]
    rw [e2, sqrt_pow_eq_exp h1t, ← exp_add]
    refine exp_le_exp.2 ?_
    have hc := log_one_sub_le_quadratic ht0.le ht1
    have e3 : - -ll * (m * (1 - t)) = m * t / 2 := by rw [hll]; field_simp
    rw [e3]
    nlinarith [mul_le_mul_of_nonneg_left hc hmR.le, pow_pos ht0 3]
  -- the event
  have hsub : {ω | t < |(1 / (m : ℝ)) * ∑ l, Z l ω ^ 2 - 1|} ⊆
      {ω | m * (1 + t) ≤ S ω} ∪ {ω | S ω ≤ m * (1 - t)} := by
    intro ω hω
    simp only [Set.mem_setOf_eq, Set.mem_union] at hω ⊢
    rw [hS ω]
    rcases lt_abs.1 hω with h | h
    · left
      have : 1 + t < (1 / (m : ℝ)) * ∑ l, Z l ω ^ 2 := by linarith
      rw [one_div, inv_mul_eq_div, lt_div_iff₀ hmR] at this
      linarith
    · right
      have : (1 / (m : ℝ)) * ∑ l, Z l ω ^ 2 < 1 - t := by linarith
      rw [one_div, inv_mul_eq_div, div_lt_iff₀ hmR] at this
      linarith
  refine ⟨?_, ?_⟩
  · calc μ.real {ω | t < |(1 / (m : ℝ)) * ∑ l, Z l ω ^ 2 - 1|}
        ≤ μ.real ({ω | m * (1 + t) ≤ S ω} ∪ {ω | S ω ≤ m * (1 - t)}) := measureReal_mono hsub
      _ ≤ μ.real {ω | m * (1 + t) ≤ S ω} + μ.real {ω | S ω ≤ m * (1 - t)} :=
          measureReal_union_le _ _
      _ ≤ 2 * exp (-(m * (t ^ 2 / 4 - t ^ 3 / 6))) := by linarith [hup.trans hup', hlo.trans hlo']
  · have : t ^ 2 / 12 ≤ t ^ 2 / 4 - t ^ 3 / 6 := by nlinarith [sq_nonneg t]
    have := mul_le_mul_of_nonneg_left this hmR.le
    gcongr
    linarith

/-- Independent standard normal variables exist: the coordinates of the product of `m` copies of
`N(0, 1)` meet every hypothesis of `chi_square_tail`. -/
theorem chi_square_witness (m : ℕ) :
    let P := Measure.pi fun _ : Fin m => gaussianReal 0 1
    (∀ l, Measurable (fun z : Fin m → ℝ => z l)) ∧
      (∀ l, HasLaw (fun z : Fin m → ℝ => z l) (gaussianReal 0 1) P) ∧
      iIndepFun (fun l (z : Fin m → ℝ) => z l) P := by
  intro P
  refine ⟨fun l => measurable_pi_apply l, fun l => ⟨(measurable_pi_apply l).aemeasurable,
    (measurePreserving_eval (fun _ : Fin m => gaussianReal 0 1) l).map_eq⟩, ?_⟩
  exact iIndepFun_pi fun _ => aemeasurable_id

#print axioms log_one_add_le_cubic
#print axioms log_one_sub_le_quadratic
#print axioms mgf_sq_gaussian
#print axioms chi_square_tail
#print axioms chi_square_witness

end GenerativePrior
