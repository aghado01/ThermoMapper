import Mathlib.MeasureTheory.Measure.CharacteristicFunction.TaylorExpansion
import Mathlib.MeasureTheory.Group.IntegralConvolution
import Mathlib.Probability.Moments.ComplexMGF
import Mathlib.Probability.Distributions.Gaussian.Real
import Mathlib.Topology.Algebra.Field
import Mathlib.Algebra.Polynomial.Roots

/-! # The law of one source from the law of a sum of two: laws on a real inner product space

Two independent sources with one law `μ` on a finite-dimensional real inner product space `E` have
a sum with law `μ ∗ μ`, whose characteristic function is the square of that of `μ`.

* If `μ ∗ μ = ν ∗ ν` and the set where the characteristic function of `μ ∗ μ` is not `0` is
  connected, then `μ = ν`: on that set the two characteristic functions are continuous with equal
  squares and agree at `0`; off it both vanish. The same holds for `m` sources, a continuous map
  from a connected set to the `m`-th roots of unity being constant. A point mass and a Gaussian law
  meet the condition.
* On `ℝ`, if `μ` gives mass one to `[−M, M]` and `μ ∗ μ = ν ∗ ν`, then so does `ν`, and `μ = ν`:
  both complex moment generating functions are entire with equal squares. On `E` the same follows
  through the images under `⟨·, t⟩`. -/

open MeasureTheory ProbabilityTheory Complex

open scoped MeasureTheory

namespace TimeFrequency.MixtureLawMeasures

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

theorem charFun_conv_self (μ : Measure E) [IsProbabilityMeasure μ] (t : E) :
    charFun (μ ∗ μ) t = charFun μ t ^ 2 := by
  rw [charFun_conv, sq]

omit [FiniteDimensional ℝ E] [BorelSpace E] in
theorem charFun_zero_prob (μ : Measure E) [IsProbabilityMeasure μ] : charFun μ 0 = 1 := by
  simp [charFun_zero]

/-- **Real amplitudes, connected frequencies**: if `μ ∗ μ = ν ∗ ν` and the set where the
characteristic function of `μ ∗ μ` is not `0` is connected, then `μ = ν`. -/
theorem eq_of_conv_self_eq {μ ν : Measure E} [IsProbabilityMeasure μ] [IsProbabilityMeasure ν]
    (h : μ ∗ μ = ν ∗ ν) (hS : IsPreconnected {t | charFun (μ ∗ μ) t ≠ 0}) : μ = ν := by
  apply Measure.ext_of_charFun
  have hf : ∀ t, charFun (μ ∗ μ) t = charFun μ t ^ 2 := charFun_conv_self μ
  have hg : ∀ t, charFun (μ ∗ μ) t = charFun ν t ^ 2 := fun t => by
    rw [h]; exact charFun_conv_self ν t
  have h0 : (0 : E) ∈ {t | charFun (μ ∗ μ) t ≠ 0} := by
    simp
  have heq : Set.EqOn (charFun μ) (charFun ν) {t | charFun (μ ∗ μ) t ≠ 0} :=
    hS.eq_of_sq_eq continuous_charFun.continuousOn continuous_charFun.continuousOn
      (fun t _ => by simp only [Pi.pow_apply]; rw [← hf, hg])
      (fun {t} ht h1 => ht (by rw [hg, h1]; ring)) h0
      (by rw [charFun_zero_prob, charFun_zero_prob])
  funext t
  by_cases ht : charFun (μ ∗ μ) t ≠ 0
  · exact heq ht
  · push Not at ht
    have h1 : charFun μ t = 0 := (pow_eq_zero_iff two_ne_zero).1 (by rw [← hf]; exact ht)
    have h2 : charFun ν t = 0 := (pow_eq_zero_iff two_ne_zero).1 (by rw [← hg]; exact ht)
    rw [h1, h2]

/-- **In particular when the characteristic function of the mixture has no zeros.** -/
theorem eq_of_conv_self_eq_of_ne_zero {μ ν : Measure E} [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] (h : μ ∗ μ = ν ∗ ν) (hne : ∀ t, charFun μ t ≠ 0) : μ = ν := by
  refine eq_of_conv_self_eq h ?_
  have : {t | charFun (μ ∗ μ) t ≠ 0} = Set.univ := by
    ext t
    simp [charFun_conv_self, hne t]
  rw [this]
  exact convex_univ.isPreconnected

/-- **Instance: a point mass on `ℝ`** meets the condition, its characteristic function having no
zeros. -/
theorem dirac_determined (x : ℝ) {ν : Measure ℝ} [IsProbabilityMeasure ν]
    (h : Measure.dirac x ∗ Measure.dirac x = ν ∗ ν) : Measure.dirac x = ν :=
  eq_of_conv_self_eq_of_ne_zero h fun t => by rw [charFun_dirac]; exact Complex.exp_ne_zero _

/-- **Instance: a Gaussian law on `ℝ`** meets the condition. -/
theorem gaussian_determined (m : ℝ) (v : NNReal) {ν : Measure ℝ} [IsProbabilityMeasure ν]
    (h : gaussianReal m v ∗ gaussianReal m v = ν ∗ ν) : gaussianReal m v = ν :=
  eq_of_conv_self_eq_of_ne_zero h fun t => by
    rw [charFun_gaussianReal]; exact Complex.exp_ne_zero _

/-! ### `m` sources -/

/-- The `m`-fold convolution `μ ∗ ⋯ ∗ μ`, with `δ_0` for `m = 0`. -/
noncomputable def convPow (μ : Measure E) : ℕ → Measure E
  | 0 => Measure.dirac 0
  | m + 1 => convPow μ m ∗ μ

instance isProbabilityMeasure_convPow (μ : Measure E) [IsProbabilityMeasure μ] (m : ℕ) :
    IsProbabilityMeasure (convPow μ m) := by
  induction m with
  | zero => unfold convPow; infer_instance
  | succ m ih => unfold convPow; infer_instance

theorem charFun_convPow (μ : Measure E) [IsProbabilityMeasure μ] (m : ℕ) (t : E) :
    charFun (convPow μ m) t = charFun μ t ^ m := by
  induction m with
  | zero => simp [convPow, charFun_dirac]
  | succ m ih => rw [convPow, charFun_conv, ih, pow_succ]

theorem isDiscrete_rootsOfUnity {m : ℕ} (hm : m ≠ 0) : IsDiscrete {z : ℂ | z ^ m = 1} := by
  refine Set.Finite.isDiscrete ((Polynomial.nthRoots m (1 : ℂ)).toFinset.finite_toSet.subset ?_)
  intro z hz
  simpa [Polynomial.mem_nthRoots (Nat.pos_of_ne_zero hm)] using hz

/-- **`m` sources, connected frequencies**: if the `m`-fold convolutions agree, `m ≥ 1`, and the
set where the characteristic function of `μ^{∗m}` is not `0` is connected, then `μ = ν`. -/
theorem eq_of_convPow_eq {μ ν : Measure E} [IsProbabilityMeasure μ] [IsProbabilityMeasure ν]
    {m : ℕ} (hm : m ≠ 0) (h : convPow μ m = convPow ν m)
    (hS : IsPreconnected {t | charFun (convPow μ m) t ≠ 0}) : μ = ν := by
  apply Measure.ext_of_charFun
  have hf : ∀ t, charFun (convPow μ m) t = charFun μ t ^ m := charFun_convPow μ m
  have hg : ∀ t, charFun (convPow μ m) t = charFun ν t ^ m := fun t => by
    rw [h]; exact charFun_convPow ν m t
  have hgne : ∀ t ∈ {t | charFun (convPow μ m) t ≠ 0}, charFun ν t ≠ 0 := fun t ht h1 =>
    ht (by rw [hg, h1, zero_pow hm])
  have h0 : (0 : E) ∈ {t | charFun (convPow μ m) t ≠ 0} := by
    simp [hf]
  have hcont : ContinuousOn (fun t => charFun μ t / charFun ν t)
      {t | charFun (convPow μ m) t ≠ 0} :=
    continuous_charFun.continuousOn.div continuous_charFun.continuousOn hgne
  have hmaps : Set.MapsTo (fun t => charFun μ t / charFun ν t) {t | charFun (convPow μ m) t ≠ 0}
      {z : ℂ | z ^ m = 1} := fun t ht => by
    simp only [Set.mem_setOf_eq, div_pow]
    rw [← hf, hg, div_self (pow_ne_zero m (hgne t ht))]
  funext t
  by_cases ht : charFun (convPow μ m) t ≠ 0
  · have := hS.constant_of_mapsTo (isDiscrete_rootsOfUnity hm) hcont hmaps ht h0
    simp only [charFun_zero_prob, div_one] at this
    exact (div_eq_one_iff_eq (hgne t ht)).1 this
  · push Not at ht
    have h1 : charFun μ t = 0 := (pow_eq_zero_iff hm).1 (by rw [← hf]; exact ht)
    have h2 : charFun ν t = 0 := (pow_eq_zero_iff hm).1 (by rw [← hg]; exact ht)
    rw [h1, h2]

/-- **Instance, `m` sources: a point mass on `ℝ`** meets the condition for every `m ≥ 1`. -/
theorem dirac_determined_convPow (x : ℝ) {ν : Measure ℝ} [IsProbabilityMeasure ν] {m : ℕ}
    (hm : m ≠ 0) (h : convPow (Measure.dirac x) m = convPow ν m) : Measure.dirac x = ν := by
  refine eq_of_convPow_eq hm h ?_
  have : {t | charFun (convPow (Measure.dirac x) m) t ≠ 0} = Set.univ := by
    ext t
    simp only [charFun_convPow, charFun_dirac, Set.mem_setOf_eq, Set.mem_univ, iff_true]
    exact pow_ne_zero m (Complex.exp_ne_zero _)
  rw [this]
  exact convex_univ.isPreconnected

/-! ### Bounded support -/

section Bounded

open Set

/-- **The convolution of two laws on `[−M, M]` lives on `[−2M, 2M]`.** -/
theorem conv_compl_Icc_eq_zero {ρ σ : Measure ℝ} [IsProbabilityMeasure ρ] [IsProbabilityMeasure σ]
    {M : ℝ} (hρ : ρ (Icc (-M) M) = 1) (hσ : σ (Icc (-M) M) = 1) :
    (ρ ∗ σ) (Icc (-(M + M)) (M + M))ᶜ = 0 := by
  rw [Measure.conv, Measure.map_apply measurable_add measurableSet_Icc.compl]
  have hbox : (ρ.prod σ) (Icc (-M) M ×ˢ Icc (-M) M) = 1 := by
    rw [Measure.prod_prod, hρ, hσ, one_mul]
  have hc := (prob_compl_eq_zero_iff (measurableSet_Icc.prod measurableSet_Icc)).2 hbox
  refine measure_mono_null ?_ hc
  intro x hx hbx
  obtain ⟨⟨h1, h2⟩, ⟨h3, h4⟩⟩ := hbx
  exact hx ⟨by linarith, by linarith⟩

theorem ae_mem_Icc {ρ : Measure ℝ} {a b : ℝ} (h : ρ (Icc a b)ᶜ = 0) :
    ∀ᵐ x ∂ρ, x ∈ Icc a b := by
  rw [ae_iff]
  exact h

/-- Mass of `ν` beyond `M` puts mass of `ν ∗ ν` beyond `2M`. -/
theorem sq_Ioi_le_conv_self (ν : Measure ℝ) [IsProbabilityMeasure ν] (M : ℝ) :
    ν (Ioi M) * ν (Ioi M) ≤ (ν ∗ ν) (Ioi (M + M)) := by
  rw [Measure.conv, Measure.map_apply measurable_add measurableSet_Ioi, ← Measure.prod_prod]
  refine measure_mono fun x hx => ?_
  obtain ⟨h1, h2⟩ := hx
  change M + M < x.1 + x.2
  exact add_lt_add h1 h2

theorem sq_Iio_le_conv_self (ν : Measure ℝ) [IsProbabilityMeasure ν] (M : ℝ) :
    ν (Iio (-M)) * ν (Iio (-M)) ≤ (ν ∗ ν) (Iio (-(M + M))) := by
  rw [Measure.conv, Measure.map_apply measurable_add measurableSet_Iio, ← Measure.prod_prod]
  refine measure_mono fun x hx => ?_
  obtain ⟨h1, h2⟩ := hx
  change x.1 + x.2 < -(M + M)
  have h1' : x.1 < -M := h1
  have h2' : x.2 < -M := h2
  linarith

/-- **Bounded support passes to every law with the same mixture**: if `μ` gives mass one to
`[−M, M]` and `μ ∗ μ = ν ∗ ν`, so does `ν`. -/
theorem bounded_of_conv_self_eq {μ ν : Measure ℝ} [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] {M : ℝ} (hμ : μ (Icc (-M) M) = 1) (h : μ ∗ μ = ν ∗ ν) :
    ν (Icc (-M) M) = 1 := by
  have h0 := conv_compl_Icc_eq_zero hμ hμ
  have hI : (ν ∗ ν) (Ioi (M + M)) = 0 := by
    rw [← h]
    refine measure_mono_null ?_ h0
    intro x hx hx'
    exact (not_lt.2 hx'.2) hx
  have hJ : (ν ∗ ν) (Iio (-(M + M))) = 0 := by
    rw [← h]
    refine measure_mono_null ?_ h0
    intro x hx hx'
    exact (not_lt.2 hx'.1) hx
  have h1 : ν (Ioi M) = 0 := by
    have := sq_Ioi_le_conv_self ν M
    rwa [hI, nonpos_iff_eq_zero, mul_self_eq_zero] at this
  have h2 : ν (Iio (-M)) = 0 := by
    have := sq_Iio_le_conv_self ν M
    rwa [hJ, nonpos_iff_eq_zero, mul_self_eq_zero] at this
  rw [← prob_compl_eq_zero_iff measurableSet_Icc]
  refine measure_mono_null (fun x hx => ?_) (measure_union_null h2 h1)
  simp only [mem_compl_iff, mem_Icc, not_and_or, not_le] at hx
  exact hx

theorem integrable_cexp_of_ae_mem_Icc {ρ : Measure ℝ} [IsFiniteMeasure ρ] {M : ℝ}
    (h : ∀ᵐ x ∂ρ, x ∈ Icc (-M) M) (z : ℂ) : Integrable (fun x : ℝ => cexp (z * x)) ρ := by
  refine Integrable.of_bound (by fun_prop) (Real.exp (|z.re| * M)) ?_
  filter_upwards [h] with x hx
  rw [Complex.norm_exp]
  simp only [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, mul_zero, sub_zero]
  refine Real.exp_le_exp.2 ?_
  calc z.re * x ≤ |z.re * x| := le_abs_self _
    _ = |z.re| * |x| := abs_mul _ _
    _ ≤ |z.re| * M := mul_le_mul_of_nonneg_left (abs_le.2 hx) (abs_nonneg _)

/-- **A law on `[−M, M]` has an entire complex moment generating function.** -/
theorem analyticOnNhd_complexMGF_of_bounded {ρ : Measure ℝ} [IsProbabilityMeasure ρ] {M : ℝ}
    (h : ρ (Icc (-M) M) = 1) : AnalyticOnNhd ℂ (complexMGF id ρ) univ := by
  have hset : integrableExpSet id ρ = univ := by
    ext t
    simp only [mem_univ, iff_true]
    exact integrable_exp_mul_of_mem_Icc aemeasurable_id
      (ae_mem_Icc ((prob_compl_eq_zero_iff measurableSet_Icc).2 h))
  simpa [hset] using analyticOnNhd_complexMGF (X := id) (μ := ρ)

/-- **The complex moment generating function of a convolution is the product.** -/
theorem complexMGF_conv {ρ σ : Measure ℝ} [IsProbabilityMeasure ρ] [IsProbabilityMeasure σ]
    {M : ℝ} (hρ : ρ (Icc (-M) M) = 1) (hσ : σ (Icc (-M) M) = 1) (z : ℂ) :
    complexMGF id (ρ ∗ σ) z = complexMGF id ρ z * complexMGF id σ z := by
  simp only [complexMGF, id_eq]
  rw [integral_conv (integrable_cexp_of_ae_mem_Icc (ae_mem_Icc (conv_compl_Icc_eq_zero hρ hσ)) z)]
  simp_rw [Complex.ofReal_add, mul_add, Complex.exp_add, integral_const_mul, integral_mul_const]

theorem complexMGF_zero_prob (ρ : Measure ℝ) [IsProbabilityMeasure ρ] : complexMGF id ρ 0 = 1 := by
  simp [complexMGF]

/-- **Bounded support on `ℝ`**: if `μ` gives mass one to `[−M, M]` and `μ ∗ μ = ν ∗ ν`, then `ν`
gives mass one to `[−M, M]` and `μ = ν`. Both complex moment generating functions are entire with
equal squares, and of two entire functions with product `0` one is `0`. -/
theorem eq_of_conv_self_eq_of_bounded {μ ν : Measure ℝ} [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] {M : ℝ} (hμ : μ (Icc (-M) M) = 1) (h : μ ∗ μ = ν ∗ ν) :
    ν (Icc (-M) M) = 1 ∧ μ = ν := by
  have hν := bounded_of_conv_self_eq hμ h
  refine ⟨hν, Measure.ext_of_complexMGF_id_eq ?_⟩
  have hf := analyticOnNhd_complexMGF_of_bounded hμ
  have hg := analyticOnNhd_complexMGF_of_bounded hν
  have hsq : ∀ z, complexMGF id μ z * complexMGF id μ z =
      complexMGF id ν z * complexMGF id ν z := fun z => by
    rw [← complexMGF_conv hμ hμ, ← complexMGF_conv hν hν, h]
  rcases (hf.sub hg).eq_zero_or_eq_zero_of_mul_eq_zero (hf.add hg)
      (fun z _ => by simp only [Pi.sub_apply, Pi.add_apply]; linear_combination hsq z)
      isPreconnected_univ with h1 | h1
  · funext z
    exact sub_eq_zero.1 (h1 z (mem_univ _))
  · exfalso
    have := h1 0 (mem_univ _)
    simp only [Pi.add_apply, complexMGF_zero_prob] at this
    norm_num at this

/-- **Instance: a point mass on `ℝ` has bounded support.** -/
theorem dirac_bounded (x : ℝ) : Measure.dirac x (Icc (-|x|) |x|) = 1 :=
  Measure.dirac_apply_of_mem (abs_le.1 le_rfl)

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [BorelSpace E] in
/-- **Instance: a point mass on `E` gives mass one to a closed ball.** -/
theorem dirac_ball (x : E) : Measure.dirac x (Metric.closedBall 0 ‖x‖) = 1 :=
  Measure.dirac_apply_of_mem (mem_closedBall_zero_iff.2 le_rfl)

omit [FiniteDimensional ℝ E] in
theorem charFun_eq_charFun_map_inner (ρ : Measure E) [IsProbabilityMeasure ρ] (t : E) :
    charFun ρ t = charFun (ρ.map (innerSL ℝ t)) 1 := by
  rw [charFun_apply, charFun_apply, integral_map (innerSL ℝ t).continuous.aemeasurable
    (by fun_prop)]
  congr 1
  funext x
  simp [real_inner_comm]

/-- **Bounded support on `E`**, through the one-dimensional images under `⟨t, ·⟩`: if `μ` gives mass
one to the closed ball of radius `M` and `μ ∗ μ = ν ∗ ν`, then `μ = ν`. -/
theorem eq_of_conv_self_eq_of_ball {μ ν : Measure E} [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] {M : ℝ} (hμ : μ (Metric.closedBall 0 M) = 1) (h : μ ∗ μ = ν ∗ ν) :
    μ = ν := by
  apply Measure.ext_of_charFun
  funext t
  have hL : Measurable (innerSL ℝ t) := (innerSL ℝ t).continuous.measurable
  haveI : IsProbabilityMeasure (μ.map (innerSL ℝ t)) :=
    Measure.isProbabilityMeasure_map hL.aemeasurable
  haveI : IsProbabilityMeasure (ν.map (innerSL ℝ t)) :=
    Measure.isProbabilityMeasure_map hL.aemeasurable
  have hconv : μ.map (innerSL ℝ t) ∗ μ.map (innerSL ℝ t) =
      ν.map (innerSL ℝ t) ∗ ν.map (innerSL ℝ t) := by
    rw [← Measure.map_conv_continuousLinearMap, ← Measure.map_conv_continuousLinearMap, h]
  have hbd : μ.map (innerSL ℝ t) (Icc (-(‖t‖ * M)) (‖t‖ * M)) = 1 := by
    rw [Measure.map_apply hL measurableSet_Icc]
    refine le_antisymm prob_le_one ?_
    rw [← hμ]
    refine measure_mono fun x hx => ?_
    have h1 : |inner ℝ t x| ≤ ‖t‖ * M := (abs_real_inner_le_norm t x).trans
      (mul_le_mul_of_nonneg_left (mem_closedBall_zero_iff.1 hx) (norm_nonneg t))
    exact abs_le.1 (by simpa using h1)
  rw [charFun_eq_charFun_map_inner μ, charFun_eq_charFun_map_inner ν,
    (eq_of_conv_self_eq_of_bounded hbd hconv).2]

end Bounded

#print axioms charFun_conv_self
#print axioms charFun_zero_prob
#print axioms eq_of_conv_self_eq
#print axioms eq_of_conv_self_eq_of_ne_zero
#print axioms dirac_determined
#print axioms gaussian_determined
#print axioms isProbabilityMeasure_convPow
#print axioms charFun_convPow
#print axioms isDiscrete_rootsOfUnity
#print axioms eq_of_convPow_eq
#print axioms dirac_determined_convPow
#print axioms conv_compl_Icc_eq_zero
#print axioms ae_mem_Icc
#print axioms sq_Ioi_le_conv_self
#print axioms sq_Iio_le_conv_self
#print axioms bounded_of_conv_self_eq
#print axioms integrable_cexp_of_ae_mem_Icc
#print axioms analyticOnNhd_complexMGF_of_bounded
#print axioms complexMGF_conv
#print axioms complexMGF_zero_prob
#print axioms eq_of_conv_self_eq_of_bounded
#print axioms dirac_bounded
#print axioms dirac_ball
#print axioms charFun_eq_charFun_map_inner
#print axioms eq_of_conv_self_eq_of_ball

end TimeFrequency.MixtureLawMeasures
