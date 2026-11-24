import Mathlib.Analysis.Normed.Affine.AddTorsor
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.MeasureTheory.Function.ConditionalExpectation.PullOut
import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap
import Mathlib.Probability.CondVar
import Mathlib.Probability.ProbabilityMassFunction.Constructions

/-!
# The readout rule (S59)

Statement S59 of `issues/lean/free-knot-spline-statements-brief.md` (C1, C1′, C2, C6): which
readouts may be taken on the pooled posterior and which must be taken per draw.

* `integral_affine_readout` (C1): a readout `c + L` with `L` continuous and linear in the curve
  commutes with the posterior mean.
* `condExp_readout`, `integral_readout_eq_integral_condMean` (C1 with C6): given the knots, a
  sub-σ-algebra `m`, a readout `Σᵢ aᵢβᵢ` whose rows `aᵢ` are fixed by the knots and bounded has
  conditional mean `Σᵢ aᵢ·E[βᵢ | m]`, exactly, and its posterior mean is the mean of those. The
  rows are the basis values for the fit, their derivatives for `f′` and `f″` (C6), integrals
  over an axis, or differences of rows for a contrast.
* `commutes_with_averages_iff` (C1′): a continuous readout commutes with every two-point average
  exactly when it is affine. So every other readout is taken on the draw.
* `readout_total_variance` (C2): the law of total variance, `integral_condVar_add_variance_condExp`,
  for any readout; the spread has the same two terms for every affine readout.
* `integral_quadForm_readout` (S59d): for a quadratic readout `βᵀQβ`, the mean is
  `β̄ᵀQβ̄ + tr(Q·Cov β)`. Applied under the conditional law of `β` given the knots, it is the
  conditional mean `β̄ᵀQβ̄ + tr(Q·Cov(β | ξ))`.
-/

open MeasureTheory ProbabilityTheory Matrix
open scoped ProbabilityTheory

namespace ReversibleJump

variable {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω}

/-- **S59a (C1).** An affine readout of the curve commutes with the posterior mean. -/
theorem integral_affine_readout {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [CompleteSpace E] [IsProbabilityMeasure μ] (L : E →L[ℝ] ℝ) (c : ℝ) {F : Ω → E}
    (hF : Integrable F μ) :
    ∫ ω, (c + L (F ω)) ∂μ = c + L (∫ ω, F ω ∂μ) := by
  rw [integral_add (integrable_const c) (L.integrable_comp hF), integral_const,
    L.integral_comp_comm hF]
  simp

/-- **S59a (C1 with C6).** Given the knots, the conditional mean of a readout whose rows are fixed
by the knots is the readout of the conditional means. -/
theorem condExp_readout {m : MeasurableSpace Ω} (hm : m ≤ mΩ) [IsFiniteMeasure μ] {ι : Type*}
    [Fintype ι] (a β : ι → Ω → ℝ) (ha : ∀ i, StronglyMeasurable[m] (a i))
    (hbound : ∀ i, ∃ C, ∀ ω, |a i ω| ≤ C) (hβ : ∀ i, Integrable (β i) μ) :
    μ[fun ω => ∑ i, a i ω * β i ω | m] =ᵐ[μ] fun ω => ∑ i, a i ω * μ[β i | m] ω := by
  have hint : ∀ i, Integrable (a i * β i) μ := fun i => by
    obtain ⟨C, hC⟩ := hbound i
    exact (hβ i).bdd_mul ((ha i).mono hm).aestronglyMeasurable
      (ae_of_all _ fun ω => by simpa [Real.norm_eq_abs] using hC ω)
  have hfun : (fun ω => ∑ i, a i ω * β i ω) = ∑ i, a i * β i := by
    funext ω; simp [Finset.sum_apply]
  have hsum := condExp_finsetSum (μ := μ) (m := m) (s := Finset.univ) (f := fun i => a i * β i)
    fun i _ => hint i
  have hpull : ∀ i, μ[a i * β i | m] =ᵐ[μ] a i * μ[β i | m] := fun i => by
    obtain ⟨C, hC⟩ := hbound i
    exact condExp_stronglyMeasurable_mul_of_bound hm (ha i) (hβ i) C
      (ae_of_all _ fun ω => by simpa [Real.norm_eq_abs] using hC ω)
  rw [hfun]
  filter_upwards [hsum, ae_all_iff.2 hpull] with ω h1 h2
  rw [h1, Finset.sum_apply]
  exact Finset.sum_congr rfl fun i _ => by rw [h2 i]; rfl

/-- **S59a (C1).** The posterior mean of such a readout is the mean of its conditional means. -/
theorem integral_readout_eq_integral_condMean {m : MeasurableSpace Ω} (hm : m ≤ mΩ)
    [IsFiniteMeasure μ] {ι : Type*} [Fintype ι] (a β : ι → Ω → ℝ)
    (ha : ∀ i, StronglyMeasurable[m] (a i)) (hbound : ∀ i, ∃ C, ∀ ω, |a i ω| ≤ C)
    (hβ : ∀ i, Integrable (β i) μ) :
    ∫ ω, ∑ i, a i ω * β i ω ∂μ = ∫ ω, ∑ i, a i ω * μ[β i | m] ω ∂μ := by
  rw [← integral_condExp hm]
  exact integral_congr_ae (condExp_readout hm a β ha hbound hβ)

/-- **S59b (C1′).** A continuous readout commutes with every two-point average exactly when it is
affine. -/
theorem commutes_with_averages_iff {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (R : E → ℝ) (hR : Continuous R) :
    (∀ f g, R ((1 / 2 : ℝ) • (f + g)) = (R f + R g) / 2) ↔ ∃ A : E →ᵃ[ℝ] ℝ, ⇑A = R := by
  have hmid : ∀ f g : E, midpoint ℝ f g = (1 / 2 : ℝ) • (f + g) := fun f g => by
    rw [midpoint_eq_smul_add, invOf_eq_inv, one_div]
  have hmidR : ∀ x y : ℝ, midpoint ℝ x y = (x + y) / 2 := fun x y => by
    rw [midpoint_eq_smul_add, invOf_eq_inv, smul_eq_mul]; ring
  constructor
  · intro h
    refine ⟨AffineMap.ofMapMidpoint R (fun x y => ?_) hR, rfl⟩
    rw [hmid, hmidR, h]
  · rintro ⟨A, rfl⟩ f g
    rw [← hmid, A.map_midpoint, hmidR]

/-- **S59c (C2).** The law of total variance for a readout: the spread is the mean of the
conditional variances given the knots plus the variance of the conditional means. -/
theorem readout_total_variance {m : MeasurableSpace Ω} (hm : m ≤ mΩ) [IsProbabilityMeasure μ]
    {X : Ω → ℝ} (hX : MemLp X 2 μ) :
    μ[Var[X; μ | m]] + Var[μ[X | m]; μ] = Var[X; μ] :=
  integral_condVar_add_variance_condExp hm hX

/-! ### The quadratic readout (S59d) -/

section Quadratic

variable {n : Type*} [Fintype n]

/-- The mean vector. -/
noncomputable def meanVec (μ : Measure Ω) (β : Ω → n → ℝ) : n → ℝ := fun p => ∫ ω, β ω p ∂μ

/-- The covariance matrix, `E[βₚβ_q] − β̄ₚβ̄_q`. -/
noncomputable def covMatrix (μ : Measure Ω) (β : Ω → n → ℝ) : Matrix n n ℝ :=
  fun p q => ∫ ω, β ω p * β ω q ∂μ - meanVec μ β p * meanVec μ β q

theorem dotProduct_mulVec_eq_sum' (Q : Matrix n n ℝ) (x : n → ℝ) :
    x ⬝ᵥ (Q *ᵥ x) = ∑ p, ∑ q, Q p q * (x p * x q) := by
  simp only [dotProduct, mulVec, Finset.mul_sum]
  refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => ?_
  ring

/-- **S59d.** The mean of a quadratic readout is `β̄ᵀQβ̄ + tr(Q·Cov β)`. -/
theorem integral_quadForm_readout (Q : Matrix n n ℝ) (β : Ω → n → ℝ)
    (h2 : ∀ p q, Integrable (fun ω => β ω p * β ω q) μ) :
    ∫ ω, β ω ⬝ᵥ (Q *ᵥ β ω) ∂μ =
      meanVec μ β ⬝ᵥ (Q *ᵥ meanVec μ β) + (Q * covMatrix μ β).trace := by
  simp_rw [dotProduct_mulVec_eq_sum']
  rw [integral_finsetSum _ fun p _ => integrable_finsetSum _ fun q _ => (h2 p q).const_mul _]
  simp_rw [integral_finsetSum _ fun q _ => (h2 _ q).const_mul _, integral_const_mul]
  simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, covMatrix]
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun q _ => ?_
  have hsym : ∫ ω, β ω q * β ω p ∂μ = ∫ ω, β ω p * β ω q ∂μ :=
    integral_congr_ae (ae_of_all _ fun ω => mul_comm _ _)
  rw [hsym]
  ring

end Quadratic

/-! ### Witnesses

The law is a fair coin on `Bool`; a curve is its values at three sample points. -/

/-- A fair coin. -/
noncomputable abbrev coin : Measure Bool :=
  (PMF.ofFintype (fun _ => 2⁻¹)
    (by rw [Fintype.sum_bool]; exact ENNReal.inv_two_add_inv_two)).toMeasure

/-- Two equally likely curves sampled at three points. -/
def twoCurves (ω : Bool) : Fin 3 → ℝ := ![if ω then 1 else 3, 2, 0]

/-- C1: reading the first sample commutes with the mean. -/
example : ∫ ω, ((1 : ℝ) + ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0
      (twoCurves ω)) ∂coin =
    1 + ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0 (∫ ω, twoCurves ω ∂coin) :=
  integral_affine_readout _ 1 Integrable.of_finite

/-- C1 with C6: knots carrying no information (`m = ⊥`) and constant rows. -/
example : coin[fun ω => ∑ i : Fin 3, (1 : ℝ) * twoCurves ω i | ⊥] =ᵐ[coin]
    fun ω => ∑ i : Fin 3, (1 : ℝ) * coin[fun ω => twoCurves ω i | ⊥] ω :=
  condExp_readout bot_le (fun _ _ => 1) (fun i ω => twoCurves ω i)
    (fun _ => stronglyMeasurable_const) (fun _ => ⟨1, fun _ => by norm_num⟩)
    (fun _ => Integrable.of_finite)

/-- C1′'s converse direction on a linear readout of `ℝ²`. -/
example : ∀ f g : Fin 2 → ℝ, (fun v : Fin 2 → ℝ => v 0 + 2 * v 1) ((1 / 2 : ℝ) • (f + g)) =
    ((fun v : Fin 2 → ℝ => v 0 + 2 * v 1) f + (fun v : Fin 2 → ℝ => v 0 + 2 * v 1) g) / 2 :=
  (commutes_with_averages_iff (fun v : Fin 2 → ℝ => v 0 + 2 * v 1) (by fun_prop)).2
    ⟨(LinearMap.proj 0 + 2 • LinearMap.proj 1 : (Fin 2 → ℝ) →ₗ[ℝ] ℝ).toAffineMap, by
      funext v; simp⟩

/-- C2's hypotheses on the coin. -/
example : coin[Var[fun _ => (1 : ℝ); coin | ⊥]] + Var[coin[fun _ => (1 : ℝ) | ⊥]; coin] =
    Var[fun _ => (1 : ℝ); coin] :=
  readout_total_variance bot_le (memLp_const 1)

/-- S59d on the coin with `β = ±1` and `Q = 1`. -/
example : ∫ ω, ![if ω then (1 : ℝ) else -1] ⬝ᵥ ((1 : Matrix (Fin 1) (Fin 1) ℝ) *ᵥ
      ![if ω then (1 : ℝ) else -1]) ∂coin =
    meanVec coin (fun ω => ![if ω then (1 : ℝ) else -1]) ⬝ᵥ ((1 : Matrix (Fin 1) (Fin 1) ℝ) *ᵥ
      meanVec coin (fun ω => ![if ω then (1 : ℝ) else -1])) +
    ((1 : Matrix (Fin 1) (Fin 1) ℝ) *
      covMatrix coin (fun ω => ![if ω then (1 : ℝ) else -1])).trace :=
  integral_quadForm_readout _ _ fun _ _ => Integrable.of_finite

end ReversibleJump
