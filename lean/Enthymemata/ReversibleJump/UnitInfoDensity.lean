import Enthymemata.ReversibleJump.UnitInfoMarginal
import Mathlib.Probability.Distributions.Gaussian.Multivariate

/-!
# The density of E2's marginal (S134)

Statement S134 of `issues/lean/open-remainder-statements-brief.md`, S121c. Mathlib holds no density
for a Gaussian vector, so the one needed is built from an explicit square root of the covariance.

* `sqrtFactor_sq`, `sqrtFactor_det`, `sqrtCov`, `sqrtCov_mul_transpose`, `sqrtCov_det` (a): with
  `c = √(m + 1) − 1`, `(I + c·H)² = I + m·H` and `det(I + c·H) = (√(m + 1))ᵖ`, so
  `A = σ·(I + c·H)` has `A·Aᵀ = σ²·(I + m·H)`.
* `pi_gaussianReal_eq_withDensity` (b): `n` independent standard normal coordinates have the
  product density against Lebesgue measure.
* `map_mulVec_withDensity` (c): `A·η` has density `q(A⁻¹y)/|det A|`.
* `variance_dual`, `gaussian_law_eq` (d): a Gaussian law on `ℝ^ι` is fixed by its mean and the
  covariances of its coordinates.
* `isGaussian_pi_gaussianReal`, `integral_pi_gaussianReal`, `covariance_pi_gaussianReal`,
  `covariance_sum_mul_sum`, `mulVec_pi_gaussianReal`, `sqrtCov_gaussian`: the standard vector is a
  centred Gaussian vector of covariance `I`, so `A·η` is one of covariance `σ²·(I + m·H)`.
* `gaussianPDFReal_std`, `prod_gaussianPDFReal`, `pi_gaussianReal_density`, `sqrtCov_quadratic`,
  `unitInfoDensity`, `density_of_unitInfo_cov`, `unitInfo_density` (e): `y` has density
  `(2πσ²)^{−n/2}·(m + 1)^{−p/2}·exp(−a/(2σ²))`.
* `unitInfoDensity_witness`, `unitInfo_density_witness`: one column and two sites, the density
  written out, and `A·η` carrying it.
-/

open Matrix MeasureTheory ProbabilityTheory Finset Real
open scoped ENNReal

namespace ReversibleJump

variable {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq ι] [DecidableEq κ]

/-! ### (a): an explicit square root -/

/-- **S134 (a).** With `H` the projection of S121b and `c = √(m + 1) − 1`,
`(I + c·H)² = I + m·H`. -/
theorem sqrtFactor_sq (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) {m : ℝ} (hm : 0 ≤ m + 1) :
    (1 + (√(m + 1) - 1) • hatMat Z) * (1 + (√(m + 1) - 1) • hatMat Z) = 1 + m • hatMat Z := by
  have hH := hatMat_idem Z hG
  have hc : (√(m + 1) - 1) + (√(m + 1) - 1) + (√(m + 1) - 1) * (√(m + 1) - 1) = m := by
    linear_combination Real.sq_sqrt hm
  calc (1 + (√(m + 1) - 1) • hatMat Z) * (1 + (√(m + 1) - 1) • hatMat Z) =
        1 + ((√(m + 1) - 1) + (√(m + 1) - 1) + (√(m + 1) - 1) * (√(m + 1) - 1)) • hatMat Z := by
        simp only [add_mul, mul_add, Matrix.one_mul, Matrix.mul_one, smul_mul_smul_comm, hH]
        module
    _ = 1 + m • hatMat Z := by rw [hc]

/-- **S134 (a).** `det(I + c·H) = (√(m + 1))ᵖ`, that is `(m + 1)^{p/2}`. -/
theorem sqrtFactor_det (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) (m : ℝ) :
    (1 + (√(m + 1) - 1) • hatMat Z).det = √(m + 1) ^ Fintype.card κ := by
  rw [unitInfo_det Z hG, sub_add_cancel]

/-- The square root `A = σ·(I + (√(m + 1) − 1)·H)` of `σ²·(I + m·H)`. -/
noncomputable def sqrtCov (Z : Matrix ι κ ℝ) (σ2 m : ℝ) : Matrix ι ι ℝ :=
  √σ2 • (1 + (√(m + 1) - 1) • hatMat Z)

/-- `A` is symmetric. -/
theorem sqrtCov_transpose (Z : Matrix ι κ ℝ) (σ2 m : ℝ) : (sqrtCov Z σ2 m)ᵀ = sqrtCov Z σ2 m := by
  unfold sqrtCov
  rw [transpose_smul, transpose_add, transpose_one, transpose_smul, hatMat_symm]

/-- **S134 (a).** `A·Aᵀ = σ²·(I + m·H)`. -/
theorem sqrtCov_mul_transpose (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) {σ2 m : ℝ}
    (hσ : 0 ≤ σ2) (hm : 0 ≤ m + 1) :
    sqrtCov Z σ2 m * (sqrtCov Z σ2 m)ᵀ = σ2 • (1 + m • hatMat Z) := by
  rw [sqrtCov_transpose]
  unfold sqrtCov
  rw [smul_mul_smul_comm, sqrtFactor_sq Z hG hm, Real.mul_self_sqrt hσ]

/-- **S134 (a).** `det A = σⁿ·(√(m + 1))ᵖ`. -/
theorem sqrtCov_det (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) (σ2 m : ℝ) :
    (sqrtCov Z σ2 m).det = √σ2 ^ Fintype.card ι * √(m + 1) ^ Fintype.card κ := by
  unfold sqrtCov
  rw [det_smul, sqrtFactor_det Z hG]

/-! ### (b): the standard vector -/

omit [DecidableEq ι] in
/-- **S134 (b).** `n` independent standard normal coordinates have density `Π_i φ(x_i)` against
Lebesgue measure on `ℝ^ι`, `φ` the standard normal density. -/
theorem pi_gaussianReal_eq_withDensity :
    Measure.pi (fun _ : ι => gaussianReal 0 1) =
      volume.withDensity (fun x : ι → ℝ => ENNReal.ofReal (∏ i, gaussianPDFReal 0 1 (x i))) := by
  refine Measure.pi_eq fun s hs => ?_
  have hS := MeasurableSet.univ_pi hs
  have hind : ∀ x : ι → ℝ, (Set.univ.pi s).indicator
      (fun x => ENNReal.ofReal (∏ i, gaussianPDFReal 0 1 (x i))) x =
      ENNReal.ofReal (∏ i, (s i).indicator (gaussianPDFReal 0 1) (x i)) := fun x => by
    by_cases hx : x ∈ Set.univ.pi s
    · rw [Set.indicator_of_mem hx]
      exact congrArg ENNReal.ofReal
        (prod_congr rfl fun i _ => (Set.indicator_of_mem (hx i (Set.mem_univ i)) _).symm)
    · rw [Set.indicator_of_notMem hx]
      obtain ⟨i, hi⟩ : ∃ i, x i ∉ s i := by simpa [Set.mem_univ_pi] using hx
      rw [prod_eq_zero (mem_univ i) (Set.indicator_of_notMem hi _), ENNReal.ofReal_zero]
  have hnn : ∀ i y, 0 ≤ (s i).indicator (gaussianPDFReal 0 1) y := fun i y =>
    Set.indicator_nonneg (fun z _ => gaussianPDFReal_nonneg 0 1 z) y
  have hint : Integrable (fun x : ι → ℝ => ∏ i, (s i).indicator (gaussianPDFReal 0 1) (x i))
      (Measure.pi fun _ => volume) :=
    Integrable.fintype_prod fun i => (integrable_gaussianPDFReal 0 1).indicator (hs i)
  rw [withDensity_apply _ hS, ← lintegral_indicator hS]
  simp_rw [hind]
  rw [volume_pi, ← ofReal_integral_eq_lintegral_ofReal hint
      (Filter.Eventually.of_forall fun x => prod_nonneg fun i _ => hnn i (x i)),
    integral_fintype_prod_eq_prod,
    ENNReal.ofReal_prod_of_nonneg fun i _ => integral_nonneg (hnn i)]
  refine prod_congr rfl fun i _ => ?_
  rw [gaussianReal_apply_eq_integral 0 one_ne_zero, integral_indicator (hs i)]

/-! ### (c): a linear image -/

/-- **S134 (c).** If `η` has density `q` against Lebesgue measure and `A` is invertible, `A·η` has
density `q(A⁻¹y)/|det A|`. -/
theorem map_mulVec_withDensity {A : Matrix ι ι ℝ} (hA : A.det ≠ 0) {q : (ι → ℝ) → ℝ≥0∞}
    (hq : Measurable q) :
    (volume.withDensity q).map (fun x => A *ᵥ x) =
      volume.withDensity (fun y => ENNReal.ofReal |A.det|⁻¹ * q (A⁻¹ *ᵥ y)) := by
  have hAu : IsUnit A.det := isUnit_iff_ne_zero.2 hA
  have hmeas : Measurable (fun x : ι → ℝ => A *ᵥ x) :=
    (continuous_const.matrix_mulVec continuous_id).measurable
  have hmeas' : Measurable (fun y : ι → ℝ => A⁻¹ *ᵥ y) :=
    (continuous_const.matrix_mulVec continuous_id).measurable
  set c : ℝ≥0∞ := ENNReal.ofReal |A.det|⁻¹ with hc
  have hc0 : c ≠ 0 := by
    rw [hc, ne_eq, ENNReal.ofReal_eq_zero, not_le]
    exact inv_pos.2 (abs_pos.2 hA)
  have hctop : c ≠ ∞ := ENNReal.ofReal_ne_top
  have hmap : volume.map (fun x : ι → ℝ => A *ᵥ x) = c • (volume : Measure (ι → ℝ)) := by
    have h := Measure.map_linearMap_addHaar_pi_eq_smul_addHaar
      (f := Matrix.toLin' A) (by rwa [LinearMap.det_toLin']) (volume : Measure (ι → ℝ))
    have hcoe : ⇑(Matrix.toLin' A) = fun x => A *ᵥ x := funext fun x => Matrix.toLin'_apply A x
    rw [LinearMap.det_toLin', abs_inv, hcoe] at h
    exact h
  ext B hB
  rw [Measure.map_apply hmeas hB, withDensity_apply _ (hmeas hB), withDensity_apply _ hB,
    ← lintegral_indicator hB]
  have hG : Measurable (B.indicator fun y => c * q (A⁻¹ *ᵥ y)) :=
    (measurable_const.mul (hq.comp hmeas')).indicator hB
  have key : ∫⁻ y, B.indicator (fun y => c * q (A⁻¹ *ᵥ y)) y =
      c⁻¹ * ∫⁻ x, B.indicator (fun y => c * q (A⁻¹ *ᵥ y)) (A *ᵥ x) := by
    rw [← lintegral_map hG hmeas, hmap, lintegral_smul_measure, smul_eq_mul, ← mul_assoc,
      ENNReal.inv_mul_cancel hc0 hctop, one_mul]
  have hGA : ∀ x, B.indicator (fun y => c * q (A⁻¹ *ᵥ y)) (A *ᵥ x) =
      ((fun x => A *ᵥ x) ⁻¹' B).indicator (fun x => c * q x) x := fun x => by
    simp only [Set.indicator, Set.mem_preimage, mulVec_mulVec, nonsing_inv_mul _ hAu, one_mulVec]
    rfl
  rw [key]
  simp_rw [hGA]
  rw [lintegral_indicator (hmeas hB), lintegral_const_mul _ hq, ← mul_assoc,
    ENNReal.inv_mul_cancel hc0 hctop, one_mul]

/-! ### (d): a Gaussian law is fixed by its mean and covariances -/

/-- The variance of a linear form of a vector with square-integrable coordinates. -/
theorem variance_dual {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω} [IsFiniteMeasure P]
    {X : Ω → ι → ℝ} (hX : ∀ k, MemLp (fun ω => X ω k) 2 P) (L : StrongDual ℝ (ι → ℝ)) :
    Var[L ∘ X; P] = ∑ k, ∑ l, L (Pi.single k 1) * L (Pi.single l 1) *
      cov[fun ω => X ω k, fun ω => X ω l; P] := by
  have hL : L ∘ X = fun ω => ∑ k, L (Pi.single k 1) * X ω k := by
    funext ω
    simp only [Function.comp_apply]
    conv_lhs => rw [pi_eq_sum_univ' (X ω)]
    rw [map_sum]
    exact sum_congr rfl fun k _ => by rw [map_smul, smul_eq_mul, mul_comm]
  rw [hL, variance_fun_sum fun k => (hX k).const_mul _]
  refine sum_congr rfl fun k _ => sum_congr rfl fun l _ => ?_
  rw [covariance_const_mul_left, covariance_const_mul_right, mul_assoc]

omit [DecidableEq ι] in
/-- **S134 (d).** Two random vectors in `ℝ^ι` with Gaussian laws, one mean and one covariance of
their coordinates have one law. -/
theorem gaussian_law_eq {Ω Ω' : Type*} [MeasurableSpace Ω] [MeasurableSpace Ω'] {P : Measure Ω}
    {P' : Measure Ω'} {X : Ω → ι → ℝ} {Y : Ω' → ι → ℝ} (hX : HasGaussianLaw X P)
    (hY : HasGaussianLaw Y P') (hmean : ∫ ω, X ω ∂P = ∫ ω, Y ω ∂P')
    (hcov : ∀ k l, cov[fun ω => X ω k, fun ω => X ω l; P] =
      cov[fun ω => Y ω k, fun ω => Y ω l; P']) :
    P.map X = P'.map Y := by
  classical
  haveI := hX.isProbabilityMeasure
  haveI := hY.isProbabilityMeasure
  haveI : IsProbabilityMeasure (P.map X) := Measure.isProbabilityMeasure_map hX.aemeasurable
  haveI : IsProbabilityMeasure (P'.map Y) := Measure.isProbabilityMeasure_map hY.aemeasurable
  have hXk : ∀ k, MemLp (fun ω => X ω k) 2 P := fun k =>
    (HasGaussianLaw.eval (X := fun k ω => X ω k) hX k).memLp_two
  have hYk : ∀ k, MemLp (fun ω => Y ω k) 2 P' := fun k =>
    (HasGaussianLaw.eval (X := fun k ω => Y ω k) hY k).memLp_two
  refine Measure.ext_of_charFunDual (funext fun L => ?_)
  have hm : ∫ ω, (L ∘ X) ω ∂P = ∫ ω, (L ∘ Y) ω ∂P' := by
    simp only [Function.comp_apply]
    rw [L.integral_comp_comm hX.integrable, L.integral_comp_comm hY.integrable, hmean]
  rw [hX.charFunDual_map_eq L, hY.charFunDual_map_eq L, variance_dual hXk, variance_dual hYk, hm]
  simp_rw [hcov]

/-! ### The standard vector as a Gaussian vector -/

omit [DecidableEq ι] in
/-- The product of standard normals on `ℝ^ι` is Gaussian. -/
theorem isGaussian_pi_gaussianReal : IsGaussian (Measure.pi fun _ : ι => gaussianReal 0 1) := by
  have h : (Measure.pi fun _ : ι => gaussianReal 0 1).map (EuclideanSpace.equiv ι ℝ).symm =
      stdGaussian (EuclideanSpace ℝ ι) := map_pi_eq_stdGaussian
  have : IsGaussian ((Measure.pi fun _ : ι => gaussianReal 0 1).map
      (EuclideanSpace.equiv ι ℝ).symm) := by
    rw [h]; infer_instance
  exact (isGaussian_map_equiv_iff _).1 this

omit [DecidableEq ι] in
/-- The standard vector is centred. -/
theorem integral_pi_gaussianReal : ∫ x, x ∂(Measure.pi fun _ : ι => gaussianReal 0 1) = 0 := by
  funext k
  rw [eval_integral (fun i => integrable_eval IsGaussian.integrable_id) k, integral_eval,
    integral_id_gaussianReal]
  rfl

/-- The standard vector's coordinates are uncorrelated with unit variance. -/
theorem covariance_pi_gaussianReal (k l : ι) :
    cov[fun x : ι → ℝ => x k, fun x => x l; Measure.pi fun _ => gaussianReal 0 1] =
      (1 : Matrix ι ι ℝ) k l := by
  have h : (Measure.pi fun _ : ι => gaussianReal 0 1).map (MeasurableEquiv.toLp 2 (ι → ℝ)) =
      multivariateGaussian 0 1 := by
    rw [multivariateGaussian_zero_one, MeasurableEquiv.coe_toLp]
    exact map_pi_eq_stdGaussian
  have h2 := covariance_eval_multivariateGaussian (μ := (0 : EuclideanSpace ℝ ι))
    Matrix.PosSemidef.one k l
  rw [← h, covariance_map_equiv] at h2
  exact h2

omit [DecidableEq ι] in
/-- The covariance of two linear forms of a vector with square-integrable coordinates. -/
theorem covariance_sum_mul_sum {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω}
    [IsFiniteMeasure P] {X : Ω → ι → ℝ} (hX : ∀ k, MemLp (fun ω => X ω k) 2 P) (a b : ι → ℝ) :
    cov[fun ω => ∑ k, a k * X ω k, fun ω => ∑ l, b l * X ω l; P] =
      ∑ k, ∑ l, a k * b l * cov[fun ω => X ω k, fun ω => X ω l; P] := by
  have hb : MemLp (fun ω => ∑ l, b l * X ω l) 2 P :=
    memLp_finsetSum _ fun l _ => (hX l).const_mul _
  rw [covariance_fun_sum_left (fun k => (hX k).const_mul (a k)) hb]
  refine sum_congr rfl fun k _ => ?_
  rw [covariance_const_mul_left, covariance_fun_sum_right (fun l => (hX l).const_mul (b l)) (hX k),
    mul_sum]
  refine sum_congr rfl fun l _ => ?_
  rw [covariance_const_mul_right, ← mul_assoc]

omit [DecidableEq ι] in
/-- `A·η` for the standard vector `η` is Gaussian, centred, of covariance `A·Aᵀ`. -/
theorem mulVec_pi_gaussianReal (A : Matrix ι ι ℝ) :
    HasGaussianLaw (fun x => A *ᵥ x) (Measure.pi fun _ : ι => gaussianReal 0 1) ∧
      ∫ x, A *ᵥ x ∂(Measure.pi fun _ : ι => gaussianReal 0 1) = 0 ∧
      ∀ i j, cov[fun x => (A *ᵥ x) i, fun x => (A *ᵥ x) j;
        Measure.pi fun _ : ι => gaussianReal 0 1] = (A * Aᵀ) i j := by
  classical
  haveI := isGaussian_pi_gaussianReal (ι := ι)
  set L : (ι → ℝ) →L[ℝ] ι → ℝ := LinearMap.toContinuousLinearMap (Matrix.toLin' A) with hL
  have hLx : ∀ x, L x = A *ᵥ x := fun x => by simp [hL, Matrix.toLin'_apply]
  refine ⟨?_, ?_, fun i j => ?_⟩
  · have h := (IsGaussian.hasGaussianLaw_id
      (μ := Measure.pi fun _ : ι => gaussianReal 0 1)).map_fun L
    simp only [id, hLx] at h
    exact h
  · have h := L.integral_comp_comm (μ := Measure.pi fun _ : ι => gaussianReal 0 1) (φ := id)
      IsGaussian.integrable_id
    simp only [id, hLx] at h
    rw [h, integral_pi_gaussianReal, mulVec_zero]
  · have hX : ∀ k, MemLp (fun x : ι → ℝ => x k) 2 (Measure.pi fun _ : ι => gaussianReal 0 1) :=
      fun k => (HasGaussianLaw.eval (X := fun k (x : ι → ℝ) => x k)
        IsGaussian.hasGaussianLaw_id k).memLp_two
    simp only [mulVec, dotProduct]
    rw [covariance_sum_mul_sum hX]
    simp [covariance_pi_gaussianReal, Matrix.one_apply, Matrix.mul_apply]

/-- **S134 (e)'s hypotheses are met.** `A·η`, with `A` the square root of (a), is a centred Gaussian
vector of covariance `σ²·(I + m·H)`. -/
theorem sqrtCov_gaussian (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) {σ2 m : ℝ} (hσ : 0 ≤ σ2)
    (hm : 0 ≤ m + 1) :
    HasGaussianLaw (fun x => sqrtCov Z σ2 m *ᵥ x) (Measure.pi fun _ : ι => gaussianReal 0 1) ∧
      ∫ x, sqrtCov Z σ2 m *ᵥ x ∂(Measure.pi fun _ : ι => gaussianReal 0 1) = 0 ∧
      ∀ i j, cov[fun x => (sqrtCov Z σ2 m *ᵥ x) i, fun x => (sqrtCov Z σ2 m *ᵥ x) j;
        Measure.pi fun _ : ι => gaussianReal 0 1] = (σ2 • (1 + m • hatMat Z)) i j := by
  obtain ⟨h1, h2, h3⟩ := mulVec_pi_gaussianReal (sqrtCov Z σ2 m)
  exact ⟨h1, h2, fun i j => by rw [h3, sqrtCov_mul_transpose Z hG hσ hm]⟩

/-! ### (e): the density -/

/-- The standard normal density, `φ(x) = (2π)^{−1/2}·exp(−x²/2)`. -/
theorem gaussianPDFReal_std (x : ℝ) :
    gaussianPDFReal 0 1 x = (√(2 * π))⁻¹ * rexp (-(x * x) / 2) := by
  rw [gaussianPDFReal, NNReal.coe_one, mul_one, sub_zero, mul_one, sq]

omit [DecidableEq ι] in
/-- `Π_i φ(u_i) = (2π)^{−n/2}·exp(−u·u/2)`. -/
theorem prod_gaussianPDFReal (u : ι → ℝ) :
    ∏ i, gaussianPDFReal 0 1 (u i) = (√(2 * π))⁻¹ ^ Fintype.card ι * rexp (-(u ⬝ᵥ u) / 2) := by
  simp only [gaussianPDFReal_std]
  rw [prod_mul_distrib, prod_const, card_univ, ← Real.exp_sum, neg_div, dotProduct, sum_div,
    ← sum_neg_distrib]
  congr 2
  exact sum_congr rfl fun i _ => by ring

/-- The quadratic form through `A⁻¹` is `a/σ²`, `a` the scale of S121b. -/
theorem sqrtCov_quadratic (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) {σ2 m : ℝ} (hσ : 0 < σ2)
    (hm : 0 < m + 1) (y : ι → ℝ) :
    ((sqrtCov Z σ2 m)⁻¹ *ᵥ y) ⬝ᵥ ((sqrtCov Z σ2 m)⁻¹ *ᵥ y) =
      σ2⁻¹ * (y ⬝ᵥ y - m / (m + 1) * ((Zᵀ *ᵥ y) ⬝ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y)))) := by
  set A := sqrtCov Z σ2 m with hA
  have hAA : (A * Aᵀ)⁻¹ = σ2⁻¹ • (1 - (m / (m + 1)) • hatMat Z) := by
    rw [hA, sqrtCov_mul_transpose Z hG hσ.le hm.le]
    refine Matrix.inv_eq_right_inv ?_
    rw [smul_mul_smul_comm, unitInfo_inverse Z hG hm.ne', mul_inv_cancel₀ hσ.ne', one_smul]
  have hT : (A⁻¹)ᵀ * A⁻¹ = (A * Aᵀ)⁻¹ := by
    rw [Matrix.mul_inv_rev, Matrix.transpose_nonsing_inv]
  calc (A⁻¹ *ᵥ y) ⬝ᵥ (A⁻¹ *ᵥ y) = y ⬝ᵥ (((A⁻¹)ᵀ * A⁻¹) *ᵥ y) := by
        rw [← mulVec_mulVec, dotProduct_mulVec, ← mulVec_transpose, dotProduct_comm]
    _ = σ2⁻¹ * (y ⬝ᵥ ((1 - (m / (m + 1)) • hatMat Z) *ᵥ y)) := by
        rw [hT, hAA, smul_mulVec, dotProduct_smul, smul_eq_mul]
    _ = _ := by rw [unitInfo_quadratic]

/-- E2's marginal density, `(2πσ²)^{−n/2}·(m + 1)^{−p/2}·exp(−a/(2σ²))`, with
`a = yᵀy − (m/(m + 1))·bᵀG⁻¹b` and `b = Zᵀy` the scale of S121b. -/
noncomputable def unitInfoDensity (Z : Matrix ι κ ℝ) (σ2 m : ℝ) (y : ι → ℝ) : ℝ :=
  (√(2 * π * σ2))⁻¹ ^ Fintype.card ι * (√(m + 1))⁻¹ ^ Fintype.card κ *
    rexp (-(y ⬝ᵥ y - m / (m + 1) * ((Zᵀ *ᵥ y) ⬝ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y)))) / (2 * σ2))

/-- **S134 (e), the density from the covariance.** A centred Gaussian vector in `ℝ^ι` of
covariance `σ²·(I + m·H)`, with `σ² > 0` and `m > −1`, has the density `unitInfoDensity`. -/
theorem density_of_unitInfo_cov (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) {σ2 m : ℝ}
    (hσ : 0 < σ2) (hm : 0 < m + 1) {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω}
    {Y : Ω → ι → ℝ} (hY : HasGaussianLaw Y P) (hY0 : ∫ ω, Y ω ∂P = 0)
    (hYc : ∀ i j, cov[fun ω => Y ω i, fun ω => Y ω j; P] = (σ2 • (1 + m • hatMat Z)) i j) :
    P.map Y = volume.withDensity (fun y => ENNReal.ofReal (unitInfoDensity Z σ2 m y)) := by
  set A := sqrtCov Z σ2 m with hA
  have hdetA : A.det = √σ2 ^ Fintype.card ι * √(m + 1) ^ Fintype.card κ := sqrtCov_det Z hG σ2 m
  have hdpos : 0 < A.det := by
    rw [hdetA]
    exact mul_pos (pow_pos (Real.sqrt_pos.2 hσ) _) (pow_pos (Real.sqrt_pos.2 hm) _)
  obtain ⟨h1, h2, h3⟩ := sqrtCov_gaussian Z hG hσ.le hm.le
  have hlaw : P.map Y = (Measure.pi fun _ : ι => gaussianReal 0 1).map (fun x => A *ᵥ x) :=
    gaussian_law_eq hY h1 (by rw [hY0, h2]) fun i j => by rw [hYc, h3]
  have hq : Measurable fun x : ι → ℝ => ENNReal.ofReal (∏ i, gaussianPDFReal 0 1 (x i)) :=
    (Finset.measurable_prod _ fun i _ =>
      (measurable_gaussianPDFReal 0 1).comp (measurable_pi_apply i)).ennreal_ofReal
  rw [hlaw, pi_gaussianReal_eq_withDensity, map_mulVec_withDensity hdpos.ne' hq]
  congr 1
  funext y
  rw [← ENNReal.ofReal_mul (inv_nonneg.2 (abs_nonneg _)), prod_gaussianPDFReal,
    sqrtCov_quadratic Z hG hσ hm y, abs_of_pos hdpos, hdetA, unitInfoDensity,
    Real.sqrt_mul (by positivity : (0 : ℝ) ≤ 2 * π)]
  congr 1
  have hσ0 : σ2 ≠ 0 := hσ.ne'
  rw [show -(σ2⁻¹ * (y ⬝ᵥ y - m / (m + 1) * ((Zᵀ *ᵥ y) ⬝ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y))))) / 2 =
      -(y ⬝ᵥ y - m / (m + 1) * ((Zᵀ *ᵥ y) ⬝ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y)))) / (2 * σ2) by
    field_simp]
  ring

/-- **S134 (e).** Under S121a's hypotheses, with `σ² > 0` and `m > −1`, `y = Zβ + ε` has density
`(2πσ²)^{−n/2}·(m + 1)^{−p/2}·exp(−a/(2σ²))` against Lebesgue measure. -/
theorem unitInfo_density {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} {β : Ω → κ → ℝ}
    {ε : Ω → ι → ℝ} (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) {σ2 m : ℝ} (hσ : 0 < σ2)
    (hm : 0 < m + 1) (hβ : HasGaussianLaw β μ) (hε : HasGaussianLaw ε μ) (hind : IndepFun β ε μ)
    (mβ : ∫ ω, β ω ∂μ = 0) (mε : ∫ ω, ε ω ∂μ = 0)
    (cβ : ∀ a b, cov[fun ω ↦ β ω a, fun ω ↦ β ω b; μ] = ((m * σ2) • (Zᵀ * Z)⁻¹) a b)
    (cε : ∀ i j, cov[fun ω ↦ ε ω i, fun ω ↦ ε ω j; μ] = (σ2 • (1 : Matrix ι ι ℝ)) i j) :
    μ.map (fun ω ↦ Z *ᵥ β ω + ε ω) =
      volume.withDensity (fun y => ENNReal.ofReal (unitInfoDensity Z σ2 m y)) := by
  obtain ⟨h1, h2, h3⟩ := unitInfo_law Z σ2 m hβ hε hind mβ mε cβ cε
  exact density_of_unitInfo_cov Z hG hσ hm h1 h2 h3

omit [DecidableEq ι] in
/-- **S134 (b)**, written out: the density is `(2π)^{−n/2}·exp(−x·x/2)`. -/
theorem pi_gaussianReal_density :
    Measure.pi (fun _ : ι => gaussianReal 0 1) =
      volume.withDensity (fun x : ι → ℝ =>
        ENNReal.ofReal ((√(2 * π))⁻¹ ^ Fintype.card ι * rexp (-(x ⬝ᵥ x) / 2))) := by
  rw [pi_gaussianReal_eq_withDensity]
  simp_rw [prod_gaussianPDFReal]

/-! ### The witness -/

/-- **S134's witness.** One column and two sites, `Z = (1, 1)ᵀ`, as in S121's witness: the density
is `(2πσ²)^{−1}·(m + 1)^{−1/2}·exp(−(y₀² + y₁² − (m/(m + 1))·(y₀ + y₁)²/2)/(2σ²))`. -/
theorem unitInfoDensity_witness (σ2 m : ℝ) (y : Fin 2 → ℝ) :
    unitInfoDensity (fun _ _ => 1 : Matrix (Fin 2) (Fin 1) ℝ) σ2 m y =
      (√(2 * π * σ2))⁻¹ ^ 2 * (√(m + 1))⁻¹ *
        rexp (-(y 0 ^ 2 + y 1 ^ 2 - m / (m + 1) * ((y 0 + y 1) ^ 2 / 2)) / (2 * σ2)) := by
  set Z : Matrix (Fin 2) (Fin 1) ℝ := fun _ _ => 1 with hZ
  have hGi : (Zᵀ * Z)⁻¹ = (fun _ _ => 1 / 2 : Matrix (Fin 1) (Fin 1) ℝ) := by
    have hG : Zᵀ * Z = (fun _ _ => 2 : Matrix (Fin 1) (Fin 1) ℝ) := by
      ext i j
      simp [hZ, Matrix.mul_apply]
    rw [hG]
    refine Matrix.inv_eq_left_inv ?_
    ext i j
    fin_cases i; fin_cases j
    simp [Matrix.mul_apply]
  rw [unitInfoDensity, hGi, Fintype.card_fin, Fintype.card_fin, pow_one]
  congr 3
  simp [hZ, dotProduct, mulVec, Fin.sum_univ_two, transpose_apply]
  ring

/-- **S134's witness through the chain.** At `Z = (1, 1)ᵀ`, `A·η` for the standard vector `η` meets
(e)'s hypotheses, and its law has the density written out. -/
theorem unitInfo_density_witness {σ2 m : ℝ} (hσ : 0 < σ2) (hm : 0 < m + 1) :
    (Measure.pi fun _ : Fin 2 => gaussianReal 0 1).map
        (fun x => sqrtCov (fun _ _ => 1 : Matrix (Fin 2) (Fin 1) ℝ) σ2 m *ᵥ x) =
      volume.withDensity (fun y => ENNReal.ofReal ((√(2 * π * σ2))⁻¹ ^ 2 * (√(m + 1))⁻¹ *
        rexp (-(y 0 ^ 2 + y 1 ^ 2 - m / (m + 1) * ((y 0 + y 1) ^ 2 / 2)) / (2 * σ2)))) := by
  set Z : Matrix (Fin 2) (Fin 1) ℝ := fun _ _ => 1 with hZ
  have hG : IsUnit (Zᵀ * Z).det := by
    have h : Zᵀ * Z = (fun _ _ => 2 : Matrix (Fin 1) (Fin 1) ℝ) := by
      ext i j
      simp [hZ, Matrix.mul_apply]
    rw [h, Matrix.det_unique]
    norm_num
  obtain ⟨h1, h2, h3⟩ := sqrtCov_gaussian Z hG hσ.le hm.le
  rw [density_of_unitInfo_cov Z hG hσ hm h1 h2 h3]
  simp_rw [hZ, unitInfoDensity_witness]

end ReversibleJump
