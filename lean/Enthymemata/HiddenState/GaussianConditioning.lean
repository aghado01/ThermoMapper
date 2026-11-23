import Enthymemata.HiddenState.OneBitInnovation
import Mathlib.Probability.ConditionalExpectation
import Mathlib.Probability.ConditionalProbability
import Mathlib.Probability.Distributions.Gaussian.HasGaussianLaw.Independence
import Mathlib.Probability.Independence.Integration

/-!
# Gaussian conditioning for the filter (S27, S35)

The forms of S27 and S35 stated with Gaussian random variables.

* `BitModel`: `x ~ N(x̂, Π)` and `v ~ N(0, r)` independent, observed through `y = x + v`. The
  innovation is `innov = y − x̂` and the residual is `resid = (x − x̂) − K·(y − x̂)`, with
  `K = Π/(Π + r)`.
* `BitModel.route`: the residual is independent of the innovation, centred, of variance
  `filtVar Π r = Π − Π²/(Π + r)`, and the innovation is `N(0, Π + r)`.
* `BitModel.cond_pos`, `BitModel.cond_neg`: given the bit `y − x̂ > 0` (or `< 0`), which has
  probability `1/2`, `x` has conditional mean `x̂ ± √(2/π)·Π/√(Π + r)` and conditional variance
  `Π − (2/π)·Π²/(Π + r)`.
* `ChainModel`: S27's chain `x_{t+1} = a·x_t + w_t`, `y_t = x_t + v_t` on steps `0, …, n`, with
  `x_0 ~ N(0, Π)`, `w_t ~ N(0, q)`, `v_t ~ N(0, r)` independent. `lin`, `wsum`,
  `covariance_lin_lin`: every variable is a linear combination of these inputs, and covariances are
  read off the coefficients.
* `ChainModel.lin_coefQ`, `wsum_coefQ_coefY`: `Q = Jx − y/r` is a combination of the inputs that is
  uncorrelated with every observation. So the residual `ξ = J⁻¹Q = x − J⁻¹y/r` is independent of
  `y` (`ChainModel.indep_resid_obs`), with `cov(ξ_s, ξ_t) = (J⁻¹)_{st}` (`ChainModel.cov_resid`).
* `ChainModel.condExp_x`, `ChainModel.condCov`: at the steady state, `E[x_s | y] = (J⁻¹y)_s/r` and
  the conditional covariance of `x` given `y` is `J⁻¹`, almost surely.
-/

open Real MeasureTheory ProbabilityTheory Set
open scoped NNReal

namespace HiddenState

variable {Ω : Type*} {mΩ : MeasurableSpace Ω} {P : Measure Ω} [IsProbabilityMeasure P]

/-! ### Real Gaussians through `gdens` -/

theorem gaussianPDFReal_eq_gdens {v : ℝ} (hv : 0 < v) (y : ℝ) :
    gaussianPDFReal 0 v.toNNReal y = gdens v y := by
  rw [gaussianPDFReal, Real.coe_toNNReal _ hv.le, gdens, inv_mul_eq_div, sub_zero]
  congr 2
  ring

theorem setIntegral_gaussianReal {v : ℝ} (hv : 0 < v) {A : Set ℝ} (hA : MeasurableSet A)
    (g : ℝ → ℝ) : ∫ y in A, g y ∂gaussianReal 0 v.toNNReal = ∫ y in A, g y * gdens v y := by
  rw [← integral_indicator hA, ← integral_indicator hA,
    integral_gaussianReal_eq_integral_smul (Real.toNNReal_pos.2 hv).ne']
  congr 1
  funext y
  by_cases hy : y ∈ A <;> simp [hy, gaussianPDFReal_eq_gdens hv, mul_comm]

omit [IsProbabilityMeasure P] in
/-- Set integrals of a function of a centred Gaussian `e`, over a preimage under `e`. -/
theorem setIntegral_comp_gaussian {e : Ω → ℝ} {v : ℝ} (hv : 0 < v)
    (he : HasLaw e (gaussianReal 0 v.toNNReal) P) {A : Set ℝ} (hA : MeasurableSet A) {g : ℝ → ℝ}
    (hg : Measurable g) : ∫ ω in e ⁻¹' A, g (e ω) ∂P = ∫ y in A, g y * gdens v y := by
  rw [← setIntegral_map hA hg.aestronglyMeasurable he.aemeasurable, he.map_eq,
    setIntegral_gaussianReal hv hA]

/-- `cov` of two linear combinations of uncorrelated variables. -/
theorem covariance_lin {u w : Ω → ℝ} (hu : MemLp u 2 P) (hw : MemLp w 2 P)
    (huw : cov[u, w; P] = 0) (a b c d : ℝ) :
    cov[fun ω => a * u ω + b * w ω, fun ω => c * u ω + d * w ω; P] =
      a * c * Var[u; P] + b * d * Var[w; P] := by
  have h1 : (fun ω => a * u ω + b * w ω) = (fun ω => a * u ω) + fun ω => b * w ω := rfl
  have h2 : (fun ω => c * u ω + d * w ω) = (fun ω => c * u ω) + fun ω => d * w ω := rfl
  rw [h1, h2, covariance_add_left (hu.const_mul a) (hw.const_mul b)
      ((hu.const_mul c).add (hw.const_mul d)),
    covariance_add_right (hu.const_mul a) (hu.const_mul c) (hw.const_mul d),
    covariance_add_right (hw.const_mul b) (hu.const_mul c) (hw.const_mul d)]
  simp only [covariance_const_mul_left, covariance_const_mul_right]
  rw [covariance_self hu.1.aemeasurable, covariance_self hw.1.aemeasurable, covariance_comm w u,
    huw]
  ring

omit [IsProbabilityMeasure P] in
theorem integral_cond_eq (S : Set Ω) (f : Ω → ℝ) :
    (P[|S])[f] = (P.real S)⁻¹ * ∫ ω in S, f ω ∂P := by
  rw [ProbabilityTheory.cond, integral_smul_measure, ENNReal.toReal_inv, smul_eq_mul,
    measureReal_def]

/-! ### The one-bit update -/

/-- The innovation `y − x̂`, with `y = x + v`. -/
def innov (x v : Ω → ℝ) (xh : ℝ) : Ω → ℝ := fun ω => x ω + v ω - xh

/-- The residual `ξ = (x − x̂) − K·(y − x̂)`, with `K = Π/(Π + r)`. -/
noncomputable def resid (x v : Ω → ℝ) (xh pv r : ℝ) : Ω → ℝ :=
  fun ω => x ω - xh - gain pv r * innov x v xh ω

/-- The one-step model of S35: `x ~ N(x̂, Π)` and `v ~ N(0, r)`, independent, observed through
`y = x + v`. -/
structure BitModel (P : Measure Ω) (x v : Ω → ℝ) (xh pv r : ℝ) : Prop where
  pv_pos : 0 < pv
  r_pos : 0 < r
  measurable_x : Measurable x
  measurable_v : Measurable v
  law_x : HasLaw x (gaussianReal xh pv.toNNReal) P
  law_v : HasLaw v (gaussianReal 0 r.toNNReal) P
  indep : x ⟂ᵢ[P] v

variable {x v : Ω → ℝ} {xh pv r : ℝ}

theorem sub_eq_gain_add_resid (ω : Ω) :
    x ω - xh = gain pv r * innov x v xh ω + resid x v xh pv r ω := by
  simp only [resid]
  ring

/-- **S35, the route, with random variables.** `x − x̂ = K·(y − x̂) + ξ`, where `ξ` is independent
of the innovation `y − x̂`, centred, and of variance `Π − Π²/(Π + r)`; the innovation is
`N(0, Π + r)`. -/
theorem BitModel.route (h : BitModel P x v xh pv r) :
    resid x v xh pv r ⟂ᵢ[P] innov x v xh ∧ P[resid x v xh pv r] = 0 ∧
      Var[resid x v xh pv r; P] = filtVar pv r ∧
      HasLaw (innov x v xh) (gaussianReal 0 (pv + r).toNNReal) P := by
  obtain ⟨hpv, hr, hxm, hvm, hx, hv, hxv⟩ := h
  have hpr : pv + r ≠ 0 := by positivity
  set k := gain pv r with hk
  set u : Ω → ℝ := fun ω => x ω - xh with hu_def
  have hu : HasLaw u (gaussianReal 0 pv.toNNReal) P := by
    have := gaussianReal_sub_const hx xh
    rwa [sub_self] at this
  have huv : u ⟂ᵢ[P] v := hxv.comp (measurable_id.sub_const xh) measurable_id
  have hG : HasGaussianLaw (fun ω => (u ω, v ω)) P :=
    IndepFun.hasGaussianLaw hu.hasGaussianLaw hv.hasGaussianLaw huv
  have mu : MemLp u 2 P := hu.hasGaussianLaw.memLp_two
  have mv : MemLp v 2 P := hv.hasGaussianLaw.memLp_two
  have Vu : Var[u; P] = pv := by
    rw [hu.variance_eq, variance_id_gaussianReal, Real.coe_toNNReal _ hpv.le]
  have Vv : Var[v; P] = r := by
    rw [hv.variance_eq, variance_id_gaussianReal, Real.coe_toNNReal _ hr.le]
  have Eu : P[u] = 0 := by rw [hu.integral_eq, integral_id_gaussianReal]
  have Ev : P[v] = 0 := by rw [hv.integral_eq, integral_id_gaussianReal]
  have cuv : cov[u, v; P] = 0 := huv.covariance_eq_zero mu mv
  have he : innov x v xh = fun ω => 1 * u ω + 1 * v ω := by
    funext ω
    simp only [innov, hu_def]
    ring
  have hξ : resid x v xh pv r = fun ω => (1 - k) * u ω + (-k) * v ω := by
    funext ω
    simp only [resid, innov, hu_def, hk]
    ring
  have iu := mu.integrable one_le_two
  have iv := mv.integrable one_le_two
  have hpair : HasGaussianLaw (fun ω => (resid x v xh pv r ω, innov x v xh ω)) P := by
    let L : ℝ × ℝ →L[ℝ] ℝ × ℝ :=
      ((1 - k) • ContinuousLinearMap.fst ℝ ℝ ℝ + (-k) • ContinuousLinearMap.snd ℝ ℝ ℝ).prod
        (ContinuousLinearMap.fst ℝ ℝ ℝ + ContinuousLinearMap.snd ℝ ℝ ℝ)
    refine (hG.map_fun L).congr (ae_of_all _ fun ω => ?_)
    rw [hξ, he]
    simp [L]
  have hcov : cov[resid x v xh pv r, innov x v xh; P] = 0 := by
    rw [hξ, he, covariance_lin mu mv cuv, Vu, Vv, hk, gain]
    field_simp
    ring
  have hmξ : MemLp (fun ω => (1 - k) * u ω + (-k) * v ω) 2 P :=
    (mu.const_mul _).add (mv.const_mul _)
  have hme : MemLp (fun ω => 1 * u ω + 1 * v ω) 2 P := (mu.const_mul _).add (mv.const_mul _)
  refine ⟨hpair.indepFun_of_covariance_eq_zero hcov, ?_, ?_, ?_⟩
  · rw [hξ, integral_add (iu.const_mul _) (iv.const_mul _), integral_const_mul, integral_const_mul,
      Eu, Ev]
    ring
  · rw [hξ, ← covariance_self hmξ.1.aemeasurable, covariance_lin mu mv cuv, Vu, Vv,
      filtVar_eq hr hpv, hk, gain]
    field_simp
    ring
  · have hGe : HasGaussianLaw (innov x v xh) P := hpair.snd
    refine ⟨hGe.aemeasurable, ?_⟩
    rw [hGe.map_eq_gaussianReal]
    have hE : P[innov x v xh] = 0 := by
      rw [he, integral_add (iu.const_mul _) (iv.const_mul _), integral_const_mul,
        integral_const_mul, Eu, Ev]
      ring
    have hV : Var[innov x v xh; P] = pv + r := by
      rw [he, ← covariance_self hme.1.aemeasurable, covariance_lin mu mv cuv, Vu, Vv]
      ring
    rw [hE, hV]

omit [IsProbabilityMeasure P] in
theorem BitModel.measurable_innov (h : BitModel P x v xh pv r) : Measurable (innov x v xh) :=
  (h.measurable_x.add h.measurable_v).sub_const xh

omit [IsProbabilityMeasure P] in
theorem BitModel.measurable_resid (h : BitModel P x v xh pv r) :
    Measurable (resid x v xh pv r) :=
  (h.measurable_x.sub_const xh).sub (h.measurable_innov.const_mul _)

omit [IsProbabilityMeasure P] in
theorem BitModel.memLp_x (h : BitModel P x v xh pv r) : MemLp x 2 P :=
  h.law_x.hasGaussianLaw.memLp_two

theorem BitModel.memLp_innov (h : BitModel P x v xh pv r) : MemLp (innov x v xh) 2 P :=
  h.route.2.2.2.hasGaussianLaw.memLp_two

theorem BitModel.memLp_resid (h : BitModel P x v xh pv r) : MemLp (resid x v xh pv r) 2 P :=
  ((h.memLp_x.sub (memLp_const xh)).sub (h.memLp_innov.const_mul _))

/-- **S35, the bit with random variables.** Given `y − x̂ > 0`, which has probability `1/2`, `x`
has conditional mean `x̂ + √(2/π)·Π/√(Π + r)` and conditional variance `Π − (2/π)·Π²/(Π + r)`. -/
theorem BitModel.cond_pos (h : BitModel P x v xh pv r) :
    P.real (innov x v xh ⁻¹' Ioi 0) = 1 / 2 ∧
      (P[|innov x v xh ⁻¹' Ioi 0])[x] = xh + √(2 / π) * pv / √(pv + r) ∧
      (P[|innov x v xh ⁻¹' Ioi 0])[fun ω => (x ω - (xh + √(2 / π) * pv / √(pv + r))) ^ 2] =
        pv - 2 / π * pv ^ 2 / (pv + r) := by
  obtain ⟨hind, hmean, hvar, hlaw⟩ := h.route
  have hpv := h.pv_pos
  have hr := h.r_pos
  have hem := h.measurable_innov
  have hξm := h.measurable_resid
  set e := innov x v xh with he_def
  set ξ := resid x v xh pv r with hξ_def
  set k := gain pv r with hk
  set S := e ⁻¹' Ioi 0 with hS_def
  have hS : MeasurableSet S := hem measurableSet_Ioi
  set s := √(pv + r) with hs_def
  have hs : 0 < s := Real.sqrt_pos.2 (by linarith)
  have hs2 : s ^ 2 = pv + r := Real.sq_sqrt (by linarith)
  have hlaw' : HasLaw e (gaussianReal 0 (s ^ 2).toNNReal) P := by rwa [hs2]
  have T : ∀ g : ℝ → ℝ, Measurable g →
      ∫ ω in S, g (e ω) ∂P = ∫ y in Ioi 0, g y * gdens (s ^ 2) y :=
    fun g hg => setIntegral_comp_gaussian (by positivity) hlaw' measurableSet_Ioi hg
  have hmass : P.real S = 1 / 2 := by
    have := T (fun _ => 1) measurable_const
    simp only [one_mul, setIntegral_const, smul_eq_mul, mul_one] at this
    rw [this, integral_Ioi_gdens (by positivity)]
  have hmom : ∫ ω in S, e ω ∂P = s / √(2 * π) := by
    have := T id measurable_id
    simp only [id] at this
    rw [this]
    exact (halfLine_moments hs).1
  set μ := s * √(2 / π) with hμ
  have hμ' : μ = 2 * (s / √(2 * π)) := two_div_sqrt hs
  have hsq : ∫ ω in S, (e ω - μ) ^ 2 ∂P = s ^ 2 / 2 * (1 - 2 / π) := by
    rw [T (fun y => (y - μ) ^ 2) (by fun_prop),
      setIntegral_sq_sub (by positivity) (Ioi 0) μ, integral_Ioi_sq_mul_gdens (by positivity),
      (halfLine_moments hs).1, integral_Ioi_gdens (by positivity), hμ']
    have h2 := sq_div_sqrt s
    have hπ : π ≠ 0 := pi_ne_zero
    field_simp at h2 ⊢
    linear_combination (-2) * h2
  -- independence of the residual and the innovation
  have hprod : ∀ g F : ℝ → ℝ, Measurable g → Measurable F →
      ∫ ω in S, g (e ω) * F (ξ ω) ∂P = (∫ ω in S, g (e ω) ∂P) * ∫ ω, F (ξ ω) ∂P := by
    intro g F hg hF
    have hgi : Measurable ((Ioi (0 : ℝ)).indicator g) := hg.indicator measurableSet_Ioi
    have hi : ((Ioi (0 : ℝ)).indicator g ∘ e) ⟂ᵢ[P] (F ∘ ξ) := hind.symm.comp hgi hF
    have := hi.integral_mul_eq_mul_integral (hgi.comp hem).aestronglyMeasurable
      (hF.comp hξm).aestronglyMeasurable
    rw [← integral_indicator hS, ← integral_indicator hS]
    have e1 : S.indicator (fun ω => g (e ω) * F (ξ ω)) =
        ((Ioi (0 : ℝ)).indicator g ∘ e) * (F ∘ ξ) := by
      funext ω
      by_cases hω : 0 < e ω
      · have h1 : ω ∈ S := hω
        have h2 : e ω ∈ Ioi (0 : ℝ) := hω
        simp [h1, h2]
      · have h1 : ω ∉ S := hω
        have h2 : e ω ∉ Ioi (0 : ℝ) := hω
        simp [h1, h2]
    have e2 : S.indicator (fun ω => g (e ω)) = (Ioi (0 : ℝ)).indicator g ∘ e := by
      funext ω
      by_cases hω : 0 < e ω
      · have h1 : ω ∈ S := hω
        have h2 : e ω ∈ Ioi (0 : ℝ) := hω
        simp [h1, h2]
      · have h1 : ω ∉ S := hω
        have h2 : e ω ∉ Ioi (0 : ℝ) := hω
        simp [h1, h2]
    rw [e1, e2]
    exact this
  have hξS : ∫ ω in S, ξ ω ∂P = 0 := by
    have := hprod (fun _ => 1) id measurable_const measurable_id
    simp only [one_mul, id] at this
    rw [this, hmean, mul_zero]
  have hξ2 : ∫ ω in S, ξ ω ^ 2 ∂P = 1 / 2 * filtVar pv r := by
    have := hprod (fun _ => 1) (fun z => z ^ 2) measurable_const (by fun_prop)
    simp only [one_mul] at this
    rw [this, setIntegral_const, smul_eq_mul, mul_one, hmass,
      ← variance_of_integral_eq_zero hξm.aemeasurable hmean, hvar]
  have hcross : ∫ ω in S, (e ω - μ) * ξ ω ∂P = 0 := by
    have := hprod (fun y => y - μ) id (by fun_prop) measurable_id
    simp only [id] at this
    rw [this, hmean, mul_zero]
  -- integrability on `S`
  have ie : Integrable e P := h.memLp_innov.integrable one_le_two
  have iξ : Integrable ξ P := h.memLp_resid.integrable one_le_two
  have ie2 : Integrable (fun ω => (e ω - μ) ^ 2) P :=
    (h.memLp_innov.sub (memLp_const μ)).integrable_sq
  have iξ2 : Integrable (fun ω => ξ ω ^ 2) P := h.memLp_resid.integrable_sq
  have ieξ : Integrable (fun ω => (e ω - μ) * ξ ω) P :=
    (h.memLp_innov.sub (memLp_const μ)).integrable_mul h.memLp_resid
  have hx_eq : ∀ ω, x ω = xh + k * e ω + ξ ω := fun ω => by
    have := sub_eq_gain_add_resid (x := x) (v := v) (xh := xh) (pv := pv) (r := r) ω
    linarith
  have hkey : k * μ = √(2 / π) * pv / s := by
    rw [hk, gain, hμ, ← hs2]
    field_simp
  refine ⟨hmass, ?_, ?_⟩
  · rw [integral_cond_eq, hmass]
    have e1 : ∫ ω in S, x ω ∂P = ∫ ω in S, (xh + k * e ω + ξ ω) ∂P := by
      congr 1
      funext ω
      exact hx_eq ω
    have i1 : Integrable (fun ω => xh + k * e ω) P := (integrable_const xh).add (ie.const_mul k)
    rw [e1, integral_add i1.integrableOn iξ.integrableOn,
      integral_add (integrable_const xh).integrableOn (ie.const_mul k).integrableOn,
      setIntegral_const, smul_eq_mul, integral_const_mul, hmass, hmom, hξS]
    rw [← hkey, hμ']
    ring
  · rw [integral_cond_eq, hmass]
    have e1 : ∫ ω in S, (x ω - (xh + √(2 / π) * pv / s)) ^ 2 ∂P =
        ∫ ω in S, (k ^ 2 * (e ω - μ) ^ 2 + 2 * k * ((e ω - μ) * ξ ω) + ξ ω ^ 2) ∂P := by
      congr 1
      funext ω
      rw [hx_eq ω, ← hkey]
      ring
    have i1 : Integrable (fun ω => k ^ 2 * (e ω - μ) ^ 2 + 2 * k * ((e ω - μ) * ξ ω)) P :=
      (ie2.const_mul _).add (ieξ.const_mul _)
    rw [e1, integral_add i1.integrableOn iξ2.integrableOn,
      integral_add (ie2.const_mul _).integrableOn (ieξ.const_mul _).integrableOn,
      integral_const_mul, integral_const_mul, hsq, hcross, hξ2, filtVar_eq hr hpv, hk, gain, ← hs2]
    field_simp
    linear_combination (-π) * hs2

omit [IsProbabilityMeasure P] in
/-- The reflection `x ↦ 2x̂ − x`, `v ↦ −v` keeps the model and turns the bit over. -/
theorem BitModel.reflect (h : BitModel P x v xh pv r) :
    BitModel P (fun ω => 2 * xh - x ω) (fun ω => -v ω) xh pv r where
  pv_pos := h.pv_pos
  r_pos := h.r_pos
  measurable_x := measurable_const.sub h.measurable_x
  measurable_v := h.measurable_v.neg
  law_x := by
    have := gaussianReal_const_sub h.law_x (2 * xh)
    rwa [show 2 * xh - xh = xh by ring] at this
  law_v := by
    have := gaussianReal_neg h.law_v
    rwa [neg_zero] at this
  indep := h.indep.comp (measurable_const.sub measurable_id) measurable_neg

/-- **S35, the other bit.** Given `y − x̂ < 0`, `x` has conditional mean `x̂ − √(2/π)·Π/√(Π + r)`
and the same conditional variance `Π − (2/π)·Π²/(Π + r)`. -/
theorem BitModel.cond_neg (h : BitModel P x v xh pv r) :
    P.real (innov x v xh ⁻¹' Iio 0) = 1 / 2 ∧
      (P[|innov x v xh ⁻¹' Iio 0])[x] = xh - √(2 / π) * pv / √(pv + r) ∧
      (P[|innov x v xh ⁻¹' Iio 0])[fun ω => (x ω - (xh - √(2 / π) * pv / √(pv + r))) ^ 2] =
        pv - 2 / π * pv ^ 2 / (pv + r) := by
  obtain ⟨hm, hmean, hvar⟩ := h.reflect.cond_pos
  have hset : innov (fun ω => 2 * xh - x ω) (fun ω => -v ω) xh ⁻¹' Ioi 0 =
      innov x v xh ⁻¹' Iio 0 := by
    ext ω
    simp only [innov, mem_preimage, mem_Ioi, mem_Iio]
    constructor <;> intro h <;> linarith
  rw [hset] at hm hmean hvar
  refine ⟨hm, ?_, ?_⟩
  · have ix : Integrable x P := h.memLp_x.integrable one_le_two
    rw [integral_cond_eq] at hmean ⊢
    rw [integral_sub (integrable_const _).integrableOn ix.integrableOn, setIntegral_const,
      smul_eq_mul, hm] at hmean
    rw [hm]
    norm_num at hmean ⊢
    linarith
  · rw [← hvar]
    congr 1
    funext ω
    ring

/-! ### Witnesses -/

/-- The model's hypotheses hold on `ℝ × ℝ` under the product of two standard Gaussians. -/
theorem bitModel_witness :
    BitModel ((gaussianReal 0 (1 : ℝ).toNNReal).prod (gaussianReal 0 (1 : ℝ).toNNReal))
      Prod.fst Prod.snd 0 1 1 where
  pv_pos := one_pos
  r_pos := one_pos
  measurable_x := measurable_fst
  measurable_v := measurable_snd
  law_x := ⟨measurable_fst.aemeasurable, by simp⟩
  law_v := ⟨measurable_snd.aemeasurable, by simp⟩
  indep := by
    rw [indepFun_iff_map_prod_eq_prod_map_map measurable_fst.aemeasurable
      measurable_snd.aemeasurable]
    simp

/-- On the witness, the bit `y > 0` moves the mean of `x` to `√(2/π)/√2 = 1/√π`. -/
theorem bitModel_witness_mean :
    (((gaussianReal 0 (1 : ℝ).toNNReal).prod (gaussianReal 0 (1 : ℝ).toNNReal))[|
      innov Prod.fst Prod.snd 0 ⁻¹' Ioi 0])[Prod.fst] = 0 + √(2 / π) * 1 / √(1 + 1) :=
  bitModel_witness.cond_pos.2.1

#print axioms BitModel.route
#print axioms BitModel.cond_pos
#print axioms BitModel.cond_neg
#print axioms bitModel_witness
#print axioms bitModel_witness_mean

/-! ### Linear combinations of independent Gaussian inputs -/

section Lin

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- A linear combination `Σ_i c_i·Z_i` of the inputs. -/
def lin (Z : ι → Ω → ℝ) (c : ι → ℝ) : Ω → ℝ := fun ω => ∑ i, c i * Z i ω

/-- The covariance form `Σ_i α_i·β_i·d_i` of two coefficient vectors against input variances. -/
def wsum (d α β : ι → ℝ) : ℝ := ∑ i, α i * β i * d i

omit [DecidableEq ι] in
theorem lin_add (Z : ι → Ω → ℝ) (α β : ι → ℝ) (ω : Ω) :
    lin Z (α + β) ω = lin Z α ω + lin Z β ω := by
  simp only [lin, Pi.add_apply, add_mul, Finset.sum_add_distrib]

omit [DecidableEq ι] in
theorem lin_sub (Z : ι → Ω → ℝ) (α β : ι → ℝ) (ω : Ω) :
    lin Z (α - β) ω = lin Z α ω - lin Z β ω := by
  simp only [lin, Pi.sub_apply, sub_mul, Finset.sum_sub_distrib]

omit [DecidableEq ι] in
theorem lin_zero (Z : ι → Ω → ℝ) (ω : Ω) : lin Z 0 ω = 0 := by
  simp [lin]

theorem lin_smul_single (Z : ι → Ω → ℝ) (j : ι) (c : ℝ) (ω : Ω) :
    lin Z (c • Pi.single j 1) ω = c * Z j ω := by
  simp [lin, Pi.single_apply]

omit [DecidableEq ι] in
theorem lin_sum {κ : Type*} [Fintype κ] (Z : ι → Ω → ℝ) (c : κ → ℝ) (α : κ → ι → ℝ) (ω : Ω) :
    lin Z (∑ k, c k • α k) ω = ∑ k, c k * lin Z (α k) ω := by
  simp only [lin, Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Finset.sum_mul, Finset.mul_sum,
    mul_assoc]
  exact Finset.sum_comm

omit [DecidableEq ι] in
theorem wsum_sub_left (d α α' β : ι → ℝ) : wsum d (α - α') β = wsum d α β - wsum d α' β := by
  simp only [wsum, Pi.sub_apply, sub_mul, Finset.sum_sub_distrib]

omit [DecidableEq ι] in
theorem wsum_sub_right (d α β β' : ι → ℝ) : wsum d α (β - β') = wsum d α β - wsum d α β' := by
  simp only [wsum, Pi.sub_apply, mul_sub, sub_mul, Finset.sum_sub_distrib]

omit [DecidableEq ι] in
theorem wsum_zero_left (d β : ι → ℝ) : wsum d 0 β = 0 := by
  simp [wsum]

theorem wsum_smul_single_left (d β : ι → ℝ) (j : ι) (c : ℝ) :
    wsum d (c • Pi.single j 1) β = c * β j * d j := by
  simp [wsum, Pi.single_apply]

theorem wsum_smul_single_right (d α : ι → ℝ) (j : ι) (c : ℝ) :
    wsum d α (c • Pi.single j 1) = α j * c * d j := by
  simp [wsum, Pi.single_apply]

omit [DecidableEq ι] in
theorem wsum_sum_left {κ : Type*} [Fintype κ] (d β : ι → ℝ) (c : κ → ℝ) (α : κ → ι → ℝ) :
    wsum d (∑ k, c k • α k) β = ∑ k, c k * wsum d (α k) β := by
  simp only [wsum, Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Finset.sum_mul, Finset.mul_sum,
    mul_assoc]
  exact Finset.sum_comm

omit [DecidableEq ι] in
theorem wsum_sum_right {κ : Type*} [Fintype κ] (d α : ι → ℝ) (c : κ → ℝ) (β : κ → ι → ℝ) :
    wsum d α (∑ k, c k • β k) = ∑ k, c k * wsum d α (β k) := by
  simp only [wsum, Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun i _ => ?_
  ring

omit [IsProbabilityMeasure P] [DecidableEq ι] in
theorem measurable_lin {Z : ι → Ω → ℝ} (hZ : ∀ i, Measurable (Z i)) (c : ι → ℝ) :
    Measurable (lin Z c) :=
  Finset.measurable_sum _ fun i _ => (hZ i).const_mul (c i)

omit [IsProbabilityMeasure P] [DecidableEq ι] in
theorem memLp_lin {Z : ι → Ω → ℝ} (hZ : ∀ i, MemLp (Z i) 2 P) (c : ι → ℝ) :
    MemLp (lin Z c) 2 P :=
  memLp_finsetSum _ fun i _ => (hZ i).const_mul (c i)

omit [IsProbabilityMeasure P] [DecidableEq ι] in
theorem integral_lin {Z : ι → Ω → ℝ} (hZ : ∀ i, Integrable (Z i) P) (hm : ∀ i, P[Z i] = 0)
    (c : ι → ℝ) : P[lin Z c] = 0 := by
  unfold lin
  rw [integral_finsetSum _ fun i _ => (hZ i).const_mul (c i)]
  simp [integral_const_mul, hm]

omit [DecidableEq ι] in
/-- For independent inputs, `cov(Σ αZ, Σ βZ) = Σ α_i β_i Var(Z_i)`. -/
theorem covariance_lin_lin {Z : ι → Ω → ℝ} {d : ι → ℝ} (hZ : ∀ i, MemLp (Z i) 2 P)
    (hV : ∀ i, Var[Z i; P] = d i) (hind : iIndepFun Z P) (α β : ι → ℝ) :
    cov[lin Z α, lin Z β; P] = wsum d α β := by
  unfold lin wsum
  rw [covariance_fun_sum_fun_sum (X := fun i ω => α i * Z i ω) (Y := fun j ω => β j * Z j ω)
    (fun i => (hZ i).const_mul (α i)) (fun j => (hZ j).const_mul (β j))]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.sum_eq_single i]
  · rw [covariance_const_mul_left, covariance_const_mul_right,
      covariance_self (hZ i).1.aemeasurable, hV]
    ring
  · intro j _ hji
    rw [covariance_const_mul_left, covariance_const_mul_right,
      (hind.indepFun (Ne.symm hji)).covariance_eq_zero (hZ i) (hZ j)]
    ring
  · intro h
    exact absurd (Finset.mem_univ i) h

omit [IsProbabilityMeasure P] [DecidableEq ι] in
/-- Any two finite families of linear combinations of a Gaussian vector are jointly Gaussian. -/
theorem hasGaussianLaw_lin_pair {Z : ι → Ω → ℝ} (hZG : HasGaussianLaw (fun ω => (Z · ω)) P)
    {m m' : Type*} [Finite m] [Finite m'] (A : m → ι → ℝ) (B : m' → ι → ℝ) :
    HasGaussianLaw (fun ω => (fun s => lin Z (A s) ω, fun u => lin Z (B u) ω)) P := by
  have := Fintype.ofFinite m
  have := Fintype.ofFinite m'
  let L : (ι → ℝ) →ₗ[ℝ] (m → ℝ) × (m' → ℝ) :=
    (Matrix.mulVecLin (Matrix.of A)).prod (Matrix.mulVecLin (Matrix.of B))
  refine (hZG.map_fun (LinearMap.toContinuousLinearMap L)).congr (ae_of_all _ fun ω => ?_)
  refine Prod.ext (funext fun s => ?_) (funext fun u => ?_) <;>
    simp [L, lin, Matrix.mulVec, dotProduct]

end Lin

/-! ### The posterior covariance of the scalar chain (S27) -/

section Chain

variable {a q r pv : ℝ} {n : ℕ} {x w v : ℕ → Ω → ℝ}

/-- The input index on steps `0, …, n`: `inl k` is `x_0` for `k = 0` and `w_{k−1}` otherwise, and
`inr t` is `v_t`. -/
abbrev NoiseIdx (n : ℕ) := Fin (n + 1) ⊕ Fin (n + 1)

/-- The independent Gaussian inputs of S27 on steps `0, …, n`. -/
def chainNoise (x w v : ℕ → Ω → ℝ) (n : ℕ) : NoiseIdx n → Ω → ℝ :=
  Sum.elim (fun k => if (k : ℕ) = 0 then x 0 else w ((k : ℕ) - 1)) fun t => v t

/-- The variance of the `k`-th state input: `Π` for `x_0`, `q` for `w_{k−1}`. -/
def stateVar (q pv : ℝ) (k : ℕ) : ℝ := if k = 0 then pv else q

/-- The variances of the inputs. -/
def noiseVar (q r pv : ℝ) (n : ℕ) : NoiseIdx n → ℝ :=
  Sum.elim (fun k => stateVar q pv k) fun _ => r

/-- The observations `y_t = x_t + v_t`, `t ≤ n`, as one random vector. -/
def obsVec (x v : ℕ → Ω → ℝ) (n : ℕ) : Ω → Fin (n + 1) → ℝ := fun ω t => x t ω + v t ω

/-- **S27, the model.** `x_{t+1} = a·x_t + w_t` and `y_t = x_t + v_t` on steps `0, …, n`, with
`x_0 ~ N(0, Π)`, `w_t ~ N(0, q)` and `v_t ~ N(0, r)`, all independent. -/
structure ChainModel (P : Measure Ω) (a q r pv : ℝ) (n : ℕ) (x w v : ℕ → Ω → ℝ) : Prop where
  q_pos : 0 < q
  r_pos : 0 < r
  pv_pos : 0 < pv
  step : ∀ t ω, x (t + 1) ω = a * x t ω + w t ω
  measurable_x0 : Measurable (x 0)
  measurable_w : ∀ t < n, Measurable (w t)
  measurable_v : ∀ t ≤ n, Measurable (v t)
  law_x0 : HasLaw (x 0) (gaussianReal 0 pv.toNNReal) P
  law_w : ∀ t < n, HasLaw (w t) (gaussianReal 0 q.toNNReal) P
  law_v : ∀ t ≤ n, HasLaw (v t) (gaussianReal 0 r.toNNReal) P
  indep : iIndepFun (chainNoise x w v n) P

omit [IsProbabilityMeasure P] in
theorem ChainModel.noise_law (h : ChainModel P a q r pv n x w v) (i : NoiseIdx n) :
    HasLaw (chainNoise x w v n i) (gaussianReal 0 (noiseVar q r pv n i).toNNReal) P := by
  rcases i with k | t
  · by_cases hk : (k : ℕ) = 0
    · simp only [chainNoise, noiseVar, stateVar, Sum.elim_inl, if_pos hk]
      exact h.law_x0
    · simp only [chainNoise, noiseVar, stateVar, Sum.elim_inl, if_neg hk]
      exact h.law_w _ (by omega)
  · simp only [chainNoise, noiseVar, Sum.elim_inr]
    exact h.law_v _ (by omega)

omit [IsProbabilityMeasure P] in
theorem ChainModel.noise_measurable (h : ChainModel P a q r pv n x w v) (i : NoiseIdx n) :
    Measurable (chainNoise x w v n i) := by
  rcases i with k | t
  · by_cases hk : (k : ℕ) = 0
    · simp only [chainNoise, Sum.elim_inl, if_pos hk]
      exact h.measurable_x0
    · simp only [chainNoise, Sum.elim_inl, if_neg hk]
      exact h.measurable_w _ (by omega)
  · exact h.measurable_v _ (by omega)

omit [IsProbabilityMeasure P] in
theorem ChainModel.noise_var_pos (h : ChainModel P a q r pv n x w v) (i : NoiseIdx n) :
    0 < noiseVar q r pv n i := by
  rcases i with k | t
  · simp only [noiseVar, stateVar, Sum.elim_inl]
    split_ifs
    · exact h.pv_pos
    · exact h.q_pos
  · exact h.r_pos

omit [IsProbabilityMeasure P] in
theorem ChainModel.noise_memLp (h : ChainModel P a q r pv n x w v) (i : NoiseIdx n) :
    MemLp (chainNoise x w v n i) 2 P :=
  (h.noise_law i).hasGaussianLaw.memLp_two

omit [IsProbabilityMeasure P] in
theorem ChainModel.noise_variance (h : ChainModel P a q r pv n x w v) (i : NoiseIdx n) :
    Var[chainNoise x w v n i; P] = noiseVar q r pv n i := by
  rw [(h.noise_law i).variance_eq, variance_id_gaussianReal,
    Real.coe_toNNReal _ (h.noise_var_pos i).le]

omit [IsProbabilityMeasure P] in
theorem ChainModel.noise_mean (h : ChainModel P a q r pv n x w v) (i : NoiseIdx n) :
    P[chainNoise x w v n i] = 0 := by
  rw [(h.noise_law i).integral_eq, integral_id_gaussianReal]

/-- The coefficients of `x_s = a^s·x_0 + Σ_{k<s} a^{s−1−k}·w_k` on the inputs. -/
noncomputable def coefX (a : ℝ) (n s : ℕ) : NoiseIdx n → ℝ :=
  Sum.elim (fun k => if (k : ℕ) ≤ s then a ^ (s - k) else 0) fun _ => 0

/-- The coefficients of `y_u = x_u + v_u`. -/
noncomputable def coefY (a : ℝ) (n : ℕ) (u : Fin (n + 1)) : NoiseIdx n → ℝ :=
  coefX a n u + Pi.single (Sum.inr u) 1

/-- The coefficients of `Q_i = e_i/d_i − (a/q)·e_{i+1} − v_i/r`, where `e_0 = x_0`,
`e_k = w_{k−1}` and `d_i` is the variance of `e_i`; `Q = Jx − y/r`. -/
noncomputable def coefQ (a q r pv : ℝ) (n : ℕ) (i : Fin (n + 1)) : NoiseIdx n → ℝ :=
  (1 / stateVar q pv i) • Pi.single (Sum.inl i) 1 -
    (if hi : (i : ℕ) < n then (a / q) • Pi.single (Sum.inl ⟨i + 1, by omega⟩) 1 else 0) -
    (1 / r) • Pi.single (Sum.inr i) 1

/-- The coefficients of the residual `ξ_s = (J⁻¹·Q)_s = x_s − (J⁻¹·y)_s/r`. -/
noncomputable def coefXi (a q r pv : ℝ) (n : ℕ) (s : Fin (n + 1)) : NoiseIdx n → ℝ :=
  ∑ i, postCov a pv r n s i • coefQ a q r pv n i

omit [IsProbabilityMeasure P] in
theorem ChainModel.x_eq_lin (h : ChainModel P a q r pv n x w v) {s : ℕ} (hs : s ≤ n) (ω : Ω) :
    x s ω = lin (chainNoise x w v n) (coefX a n s) ω := by
  induction s with
  | zero =>
    simp only [lin, coefX, Fintype.sum_sum_type, Sum.elim_inl, Sum.elim_inr, zero_mul,
      Finset.sum_const_zero, add_zero, nonpos_iff_eq_zero, chainNoise]
    rw [Finset.sum_eq_single 0]
    · simp
    · intro k _ hk
      have : (k : ℕ) ≠ 0 := fun e => hk (Fin.ext e)
      simp [this]
    · simp
  | succ s ih =>
    rw [h.step, ih (by omega)]
    have hw : w s ω = chainNoise x w v n (Sum.inl ⟨s + 1, by omega⟩) ω := by
      simp [chainNoise]
    rw [hw]
    have hc : ∀ k : Fin (n + 1), (if (k : ℕ) ≤ s + 1 then a ^ (s + 1 - k) else 0) =
        a * (if (k : ℕ) ≤ s then a ^ (s - k) else 0) +
          (if k = ⟨s + 1, by omega⟩ then 1 else 0) := by
      intro k
      by_cases h1 : (k : ℕ) ≤ s
      · have h2 : k ≠ ⟨s + 1, by omega⟩ := fun e => by
          rw [e] at h1
          simp at h1
        rw [if_pos (by omega), if_pos h1, if_neg h2, show s + 1 - (k : ℕ) = (s - k) + 1 by omega,
          pow_succ]
        ring
      · by_cases h3 : (k : ℕ) = s + 1
        · have h4 : k = ⟨s + 1, by omega⟩ := Fin.ext h3
          rw [if_pos (by omega), if_neg h1, if_pos h4, h3, Nat.sub_self, pow_zero]
          ring
        · have h4 : k ≠ ⟨s + 1, by omega⟩ := fun e => h3 (by rw [e])
          rw [if_neg (by omega), if_neg h1, if_neg h4]
          ring
    simp only [lin, coefX, Fintype.sum_sum_type, Sum.elim_inl, Sum.elim_inr, zero_mul,
      Finset.sum_const_zero, add_zero]
    simp_rw [hc, add_mul, Finset.sum_add_distrib, mul_assoc, ← Finset.mul_sum, ite_mul, one_mul,
      zero_mul, Finset.sum_ite_eq', Finset.mem_univ, if_true]

omit [IsProbabilityMeasure P] in
theorem ChainModel.obs_eq_lin (h : ChainModel P a q r pv n x w v) (u : Fin (n + 1)) (ω : Ω) :
    obsVec x v n ω u = lin (chainNoise x w v n) (coefY a n u) ω := by
  rw [coefY, lin_add, ← h.x_eq_lin u.is_le,
    show (Pi.single (Sum.inr u) (1 : ℝ) : NoiseIdx n → ℝ) = (1 : ℝ) • Pi.single (Sum.inr u) 1 from
      (one_smul ℝ _).symm, lin_smul_single]
  simp [obsVec, chainNoise]

/-- `cov(Q_i, y_u) = 0`: `Q = Jx − y/r` is uncorrelated with every observation. -/
theorem wsum_coefQ_coefY (hq : 0 < q) (hr : 0 < r) (hpv : 0 < pv) (i u : Fin (n + 1)) :
    wsum (noiseVar q r pv n) (coefQ a q r pv n i) (coefY a n u) = 0 := by
  have hd : stateVar q pv i ≠ 0 := by
    unfold stateVar
    split_ifs
    · exact hpv.ne'
    · exact hq.ne'
  have hiu : (i = u) ↔ ((i : ℕ) = u) := Fin.ext_iff
  unfold coefQ
  rw [wsum_sub_left, wsum_sub_left, wsum_smul_single_left, wsum_smul_single_left]
  by_cases hi : (i : ℕ) < n
  · rw [dif_pos hi, wsum_smul_single_left]
    simp only [coefY, coefX, noiseVar, Pi.add_apply, Sum.elim_inl, Sum.elim_inr, Pi.single_apply,
      reduceCtorEq, if_false, add_zero, zero_add, Sum.inr.injEq, hiu]
    have hs1 : stateVar q pv (i + 1) = q := by simp [stateVar]
    rw [hs1]
    split_ifs with h1 h2 h3 h4 <;> first
      | (exfalso; omega)
      | (rw [show (u : ℕ) - i = ((u : ℕ) - (i + 1)) + 1 by omega, pow_succ]; field_simp; ring)
      | (rw [show (u : ℕ) - i = 0 by omega, pow_zero]; field_simp; ring)
      | (field_simp; ring)
  · rw [dif_neg hi, wsum_zero_left]
    simp only [coefY, coefX, noiseVar, Pi.add_apply, Sum.elim_inl, Sum.elim_inr, Pi.single_apply,
      reduceCtorEq, if_false, add_zero, zero_add, Sum.inr.injEq, hiu]
    split_ifs with h1 h2 <;> first
      | (exfalso; omega)
      | (rw [show (u : ℕ) - i = 0 by omega, pow_zero]; field_simp; ring)
      | (field_simp; ring)

theorem coefQ_inr (i t : Fin (n + 1)) :
    coefQ a q r pv n i (Sum.inr t) = if t = i then -(1 / r) else 0 := by
  unfold coefQ
  by_cases hi : (i : ℕ) < n <;> by_cases ht : t = i <;> simp [hi, ht]

omit [IsProbabilityMeasure P] in
/-- `Q_i + y_i/r = (J·x)_i`. -/
theorem ChainModel.lin_coefQ (h : ChainModel P a q r pv n x w v) (i : Fin (n + 1)) (ω : Ω) :
    lin (chainNoise x w v n) (coefQ a q r pv n i) ω + obsVec x v n ω i / r =
      ∑ j : Fin (n + 1), precision a q r pv n i j * x j ω := by
  have hq := h.q_pos.ne'
  have hr := h.r_pos.ne'
  have hpv := h.pv_pos.ne'
  have hsum : ∑ j : Fin (n + 1), precision a q r pv n i j * x j ω =
      ∑ k ∈ Finset.range (n + 1), precisionEntry a q r pv n i k * x k ω := by
    rw [Finset.sum_range (fun k => precisionEntry a q r pv n i k * x k ω)]
    rfl
  rw [hsum, sum_precisionEntry_mul i.is_le]
  have hxi : chainNoise x w v n (Sum.inl i) ω =
      if (i : ℕ) = 0 then x 0 ω else x i ω - a * x ((i : ℕ) - 1) ω := by
    simp only [chainNoise, Sum.elim_inl]
    split_ifs with hi0
    · rfl
    · have := h.step ((i : ℕ) - 1) ω
      rw [show (i : ℕ) - 1 + 1 = i by omega] at this
      linarith
  have hwi : ∀ hin : (i : ℕ) < n,
      chainNoise x w v n (Sum.inl ⟨i + 1, by omega⟩) ω = x (i + 1) ω - a * x i ω := by
    intro hin
    have e : chainNoise x w v n (Sum.inl ⟨i + 1, by omega⟩) = w i := by
      simp [chainNoise]
    rw [e]
    have := h.step i ω
    linarith
  have hvi : chainNoise x w v n (Sum.inr i) ω = v i ω := rfl
  unfold coefQ
  rw [lin_sub, lin_sub, lin_smul_single, lin_smul_single, hxi, hvi]
  simp only [obsVec, diagJ, stateVar]
  by_cases hin : (i : ℕ) < n
  · rw [dif_pos hin, lin_smul_single, hwi hin, if_pos hin, if_pos hin]
    by_cases hi0 : (i : ℕ) = 0
    · rw [if_neg (show ¬ (1 ≤ (i : ℕ)) by omega)]
      simp only [hi0, if_true]
      field_simp
      ring
    · rw [if_pos (show 1 ≤ (i : ℕ) by omega)]
      simp only [hi0, if_false]
      field_simp
      ring
  · rw [dif_neg hin, lin_zero, if_neg hin, if_neg hin]
    by_cases hi0 : (i : ℕ) = 0
    · rw [if_neg (show ¬ (1 ≤ (i : ℕ)) by omega)]
      simp only [hi0, if_true]
      field_simp
      ring
    · rw [if_pos (show 1 ≤ (i : ℕ) by omega)]
      simp only [hi0, if_false]
      field_simp
      ring

/-- The residuals `ξ_s = x_s − (J⁻¹·y)_s/r`, as one random vector. -/
noncomputable def residVec (x w v : ℕ → Ω → ℝ) (a q r pv : ℝ) (n : ℕ) : Ω → Fin (n + 1) → ℝ :=
  fun ω s => lin (chainNoise x w v n) (coefXi a q r pv n s) ω

/-- The σ-algebra generated by the observations `y_0, …, y_n`. -/
abbrev obsSigma (x v : ℕ → Ω → ℝ) (n : ℕ) : MeasurableSpace Ω :=
  MeasurableSpace.comap (obsVec x v n) inferInstance

omit [IsProbabilityMeasure P] in
/-- `ξ_s = x_s − Σ_u (J⁻¹)_{su}·y_u/r`. -/
theorem ChainModel.resid_eq (h : ChainModel P a q r pv n x w v)
    (hfix : pv = a ^ 2 * pv * r / (pv + r) + q) (s : Fin (n + 1)) (ω : Ω) :
    residVec x w v a q r pv n ω s =
      x s ω - ∑ u, postCov a pv r n s u / r * obsVec x v n ω u := by
  have hCJ : postCov a pv r n * precision a q r pv n = 1 :=
    mul_eq_one_comm.1 (precision_mul_postCov h.q_pos h.r_pos h.pv_pos hfix n)
  have e : ∀ i, lin (chainNoise x w v n) (coefQ a q r pv n i) ω =
      ∑ j, precision a q r pv n i j * x j ω - obsVec x v n ω i / r := fun i => by
    have := h.lin_coefQ i ω
    linarith
  have h1 : ∑ i, postCov a pv r n s i * ∑ j, precision a q r pv n i j * x j ω = x s ω := by
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm]
    have : ∀ j : Fin (n + 1), ∑ i, postCov a pv r n s i * (precision a q r pv n i j * x j ω) =
        (postCov a pv r n * precision a q r pv n) s j * x j ω := fun j => by
      rw [Matrix.mul_apply, Finset.sum_mul]
      exact Finset.sum_congr rfl fun i _ => by ring
    simp only [this, hCJ, Matrix.one_apply, ite_mul, one_mul, zero_mul, Finset.sum_ite_eq,
      Finset.mem_univ, if_true]
  simp only [residVec, coefXi]
  rw [lin_sum]
  simp only [e, mul_sub, Finset.sum_sub_distrib, h1]
  congr 1
  exact Finset.sum_congr rfl fun u _ => by ring

/-- `cov(ξ_s, y_u) = 0`. -/
theorem ChainModel.cov_resid_obs (h : ChainModel P a q r pv n x w v) (s u : Fin (n + 1)) :
    cov[fun ω => residVec x w v a q r pv n ω s, fun ω => obsVec x v n ω u; P] = 0 := by
  have hY : (fun ω => obsVec x v n ω u) = lin (chainNoise x w v n) (coefY a n u) :=
    funext (h.obs_eq_lin u)
  rw [hY]
  change cov[lin _ (coefXi a q r pv n s), lin _ (coefY a n u); P] = 0
  rw [covariance_lin_lin h.noise_memLp h.noise_variance h.indep, coefXi, wsum_sum_left]
  simp [wsum_coefQ_coefY h.q_pos h.r_pos h.pv_pos]

/-- `cov(ξ_s, ξ_t) = (J⁻¹)_{st}`. -/
theorem ChainModel.cov_resid (h : ChainModel P a q r pv n x w v)
    (hfix : pv = a ^ 2 * pv * r / (pv + r) + q) (s t : Fin (n + 1)) :
    cov[fun ω => residVec x w v a q r pv n ω s, fun ω => residVec x w v a q r pv n ω t; P] =
      postCov a pv r n s t := by
  have hr := h.r_pos.ne'
  have ht : (fun ω => residVec x w v a q r pv n ω t) = lin (chainNoise x w v n)
      (coefY a n t - (1 : ℝ) • Pi.single (Sum.inr t) 1 -
        ∑ u, (postCov a pv r n t u / r) • coefY a n u) := by
    funext ω
    rw [h.resid_eq hfix, lin_sub, lin_sub, lin_smul_single, lin_sum]
    simp only [← h.obs_eq_lin]
    have hv : chainNoise x w v n (Sum.inr t) ω = v t ω := rfl
    rw [hv]
    simp only [obsVec]
    ring
  have h0 : ∀ u, wsum (noiseVar q r pv n) (coefXi a q r pv n s) (coefY a n u) = 0 := fun u => by
    rw [coefXi, wsum_sum_left]
    simp [wsum_coefQ_coefY h.q_pos h.r_pos h.pv_pos]
  rw [ht]
  change cov[lin _ (coefXi a q r pv n s), _; P] = _
  rw [covariance_lin_lin h.noise_memLp h.noise_variance h.indep, wsum_sub_right, wsum_sub_right,
    wsum_smul_single_right, wsum_sum_right]
  simp only [h0, mul_zero, Finset.sum_const_zero, sub_zero, zero_sub]
  simp only [coefXi, Finset.sum_apply, Pi.smul_apply, smul_eq_mul, coefQ_inr, noiseVar,
    Sum.elim_inr, mul_ite, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, if_true]
  field_simp

/-- The residuals and the observations are jointly Gaussian, hence independent. -/
theorem ChainModel.indep_resid_obs (h : ChainModel P a q r pv n x w v) :
    residVec x w v a q r pv n ⟂ᵢ[P] obsVec x v n := by
  have hZG : HasGaussianLaw (fun ω => (chainNoise x w v n · ω)) P :=
    iIndepFun.hasGaussianLaw (fun i => (h.noise_law i).hasGaussianLaw) h.indep
  have hpair : HasGaussianLaw (fun ω => (fun s => residVec x w v a q r pv n ω s,
      fun u => obsVec x v n ω u)) P :=
    (hasGaussianLaw_lin_pair hZG (coefXi a q r pv n) (coefY a n)).congr
      (ae_of_all _ fun ω => Prod.ext rfl (funext fun u => (h.obs_eq_lin u ω).symm))
  exact HasGaussianLaw.indepFun_of_covariance_eval
    (X := fun s ω => residVec x w v a q r pv n ω s) (Y := fun u ω => obsVec x v n ω u) hpair
    fun s u => h.cov_resid_obs s u

omit [IsProbabilityMeasure P] in
theorem ChainModel.measurable_x (h : ChainModel P a q r pv n x w v) (s : Fin (n + 1)) :
    Measurable (x s) := by
  have : x s = lin (chainNoise x w v n) (coefX a n s) := funext (h.x_eq_lin s.is_le)
  rw [this]
  exact measurable_lin h.noise_measurable _

omit [IsProbabilityMeasure P] in
theorem ChainModel.measurable_obsVec (h : ChainModel P a q r pv n x w v) :
    Measurable (obsVec x v n) :=
  measurable_pi_lambda _ fun u => (h.measurable_x u).add (h.measurable_v u u.is_le)

omit [IsProbabilityMeasure P] in
theorem ChainModel.measurable_residVec (h : ChainModel P a q r pv n x w v) :
    Measurable (residVec x w v a q r pv n) :=
  measurable_pi_lambda _ fun _ => measurable_lin h.noise_measurable _

/-- **S27, the Gaussian form: the posterior mean.**
`E[x_s | y_0, …, y_n] = Σ_u (J⁻¹)_{su}·y_u/r`. -/
theorem ChainModel.condExp_x (h : ChainModel P a q r pv n x w v)
    (hfix : pv = a ^ 2 * pv * r / (pv + r) + q) (s : Fin (n + 1)) :
    P[x s | obsSigma x v n] =ᵐ[P] fun ω => ∑ u, postCov a pv r n s u / r * obsVec x v n ω u := by
  have hle : obsSigma x v n ≤ mΩ := h.measurable_obsVec.comap_le
  have hleξ : MeasurableSpace.comap (residVec x w v a q r pv n) inferInstance ≤ mΩ :=
    h.measurable_residVec.comap_le
  set g : Ω → ℝ := fun ω => ∑ u, postCov a pv r n s u / r * obsVec x v n ω u with hg
  set ξ : Ω → ℝ := fun ω => residVec x w v a q r pv n ω s with hξ
  have hx : x s = ξ + g := funext fun ω => by
    simp only [Pi.add_apply, hξ, hg, h.resid_eq hfix]
    ring
  have hgm : StronglyMeasurable[obsSigma x v n] g := by
    have hY : Measurable[obsSigma x v n] (obsVec x v n) := comap_measurable _
    exact ((by fun_prop : Measurable fun y : Fin (n + 1) → ℝ =>
      ∑ u, postCov a pv r n s u / r * y u).comp hY).stronglyMeasurable
  have hξm : StronglyMeasurable[MeasurableSpace.comap (residVec x w v a q r pv n) inferInstance]
      ξ := by
    have : Measurable[MeasurableSpace.comap (residVec x w v a q r pv n) inferInstance] ξ :=
      (measurable_pi_apply s).comp (comap_measurable (residVec x w v a q r pv n))
    exact this.stronglyMeasurable
  have iξ : Integrable ξ P := (memLp_lin h.noise_memLp _).integrable one_le_two
  have ig : Integrable g P := by
    refine integrable_finsetSum _ fun u _ => Integrable.const_mul ?_ _
    have : (fun ω => obsVec x v n ω u) = lin (chainNoise x w v n) (coefY a n u) :=
      funext (h.obs_eq_lin u)
    rw [this]
    exact (memLp_lin h.noise_memLp _).integrable one_le_two
  have hξ0 : P[ξ] = 0 :=
    integral_lin (fun i => (h.noise_memLp i).integrable one_le_two) h.noise_mean _
  rw [hx]
  refine (condExp_add iξ ig _).trans ?_
  refine ((condExp_indep_eq hleξ hle hξm h.indep_resid_obs).add
    (condExp_of_stronglyMeasurable hle hgm ig).eventuallyEq).trans (Eq.eventuallyEq ?_)
  funext ω
  simp [hξ0]

/-- **S27, the Gaussian form.** `J⁻¹` is the conditional covariance of `x_0, …, x_n` given
`y_0, …, y_n`: `E[(x_s − E[x_s | y])(x_t − E[x_t | y]) | y] = (J⁻¹)_{st}` almost surely. -/
theorem ChainModel.condCov (h : ChainModel P a q r pv n x w v)
    (hfix : pv = a ^ 2 * pv * r / (pv + r) + q) (s t : Fin (n + 1)) :
    P[fun ω => (x s ω - P[x s | obsSigma x v n] ω) * (x t ω - P[x t | obsSigma x v n] ω) |
      obsSigma x v n] =ᵐ[P] fun _ => (precision a q r pv n)⁻¹ s t := by
  have hle : obsSigma x v n ≤ mΩ := h.measurable_obsVec.comap_le
  have hleξ : MeasurableSpace.comap (residVec x w v a q r pv n) inferInstance ≤ mΩ :=
    h.measurable_residVec.comap_le
  have hprod : (fun ω => (x s ω - P[x s | obsSigma x v n] ω) *
      (x t ω - P[x t | obsSigma x v n] ω)) =ᵐ[P]
      fun ω => residVec x w v a q r pv n ω s * residVec x w v a q r pv n ω t := by
    filter_upwards [h.condExp_x hfix s, h.condExp_x hfix t] with ω h1 h2
    rw [h1, h2, h.resid_eq hfix, h.resid_eq hfix]
  have hm : StronglyMeasurable[MeasurableSpace.comap (residVec x w v a q r pv n) inferInstance]
      (fun ω => residVec x w v a q r pv n ω s * residVec x w v a q r pv n ω t) := by
    have h1 : Measurable[MeasurableSpace.comap (residVec x w v a q r pv n) inferInstance]
        (residVec x w v a q r pv n) := comap_measurable _
    have : Measurable[MeasurableSpace.comap (residVec x w v a q r pv n) inferInstance]
        (fun ω => residVec x w v a q r pv n ω s * residVec x w v a q r pv n ω t) :=
      ((measurable_pi_apply s).comp h1).mul ((measurable_pi_apply t).comp h1)
    exact this.stronglyMeasurable
  refine (condExp_congr_ae hprod).trans ((condExp_indep_eq hleξ hle hm
    h.indep_resid_obs).trans (Eq.eventuallyEq ?_))
  funext ω
  have hc := h.cov_resid hfix s t
  have h0 : ∀ u, P[fun ω => residVec x w v a q r pv n ω u] = 0 := fun u =>
    integral_lin (fun i => (h.noise_memLp i).integrable one_le_two) h.noise_mean _
  rw [covariance, h0, h0] at hc
  simp only [sub_zero] at hc
  rw [hc, inv_precision h.q_pos h.r_pos h.pv_pos hfix]

/-! ### Witnesses for the chain -/

/-- The noise `w_t` read off the coordinates of `NoiseIdx n → ℝ`. -/
def chainW (n t : ℕ) : (NoiseIdx n → ℝ) → ℝ :=
  fun z => if ht : t < n then z (Sum.inl ⟨t + 1, by omega⟩) else 0

/-- The noise `v_t` read off the coordinates. -/
def chainV (n t : ℕ) : (NoiseIdx n → ℝ) → ℝ :=
  fun z => if ht : t ≤ n then z (Sum.inr ⟨t, by omega⟩) else 0

/-- The states driven by the coordinates through `x_{t+1} = a·x_t + w_t`. -/
def chainX (a : ℝ) (n : ℕ) : ℕ → (NoiseIdx n → ℝ) → ℝ
  | 0 => fun z => z (Sum.inl 0)
  | t + 1 => fun z => a * chainX a n t z + chainW n t z

theorem chainNoise_coord (a : ℝ) (n : ℕ) :
    chainNoise (chainX a n) (chainW n) (chainV n) n = fun i z => z i := by
  funext i z
  rcases i with k | t
  · by_cases hk : (k : ℕ) = 0
    · have : k = 0 := Fin.ext hk
      subst this
      simp [chainNoise, chainX]
    · simp only [chainNoise, Sum.elim_inl, if_neg hk, chainW]
      rw [dif_pos (by omega)]
      congr
      omega
  · simp [chainNoise, chainV, t.is_le]

/-- The model's hypotheses hold on `NoiseIdx n → ℝ` under the product of the input laws, at
S27's witness `a = 1`, `q = 1`, `r = 2`, `Π = 2`, which is the steady state. -/
theorem chainModel_witness (n : ℕ) :
    ChainModel (Measure.pi fun i : NoiseIdx n => gaussianReal 0 (noiseVar 1 2 2 n i).toNNReal)
      1 1 2 2 n (chainX 1 n) (chainW n) (chainV n) := by
  have hcoord : ∀ i, HasLaw (fun z : NoiseIdx n → ℝ => z i)
      (gaussianReal 0 (noiseVar 1 2 2 n i).toNNReal)
      (Measure.pi fun i : NoiseIdx n => gaussianReal 0 (noiseVar 1 2 2 n i).toNNReal) := fun i =>
    ⟨(measurable_pi_apply i).aemeasurable,
      (measurePreserving_eval (fun i : NoiseIdx n => gaussianReal 0 (noiseVar 1 2 2 n i).toNNReal)
        i).map_eq⟩
  have hc := chainNoise_coord 1 n
  have hN : ∀ i, chainNoise (chainX 1 n) (chainW n) (chainV n) n i = fun z => z i := fun i => by
    rw [hc]
  have hx0 : chainX 1 n 0 = chainNoise (chainX 1 n) (chainW n) (chainV n) n (Sum.inl 0) := by
    simp [chainNoise]
  have hw : ∀ (t : ℕ) (ht : t < n), chainW n t =
      chainNoise (chainX 1 n) (chainW n) (chainV n) n (Sum.inl ⟨t + 1, by omega⟩) := by
    intro t ht
    simp [chainNoise]
  have hv : ∀ (t : ℕ) (ht : t ≤ n), chainV n t =
      chainNoise (chainX 1 n) (chainW n) (chainV n) n (Sum.inr ⟨t, by omega⟩) := by
    intro t ht
    simp [chainNoise]
  refine ⟨one_pos, two_pos, two_pos, fun t z => rfl, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [hx0, hN]
    exact measurable_pi_apply _
  · intro t ht
    rw [hw t ht, hN]
    exact measurable_pi_apply _
  · intro t ht
    rw [hv t ht, hN]
    exact measurable_pi_apply _
  · rw [hx0, hN]
    simpa [noiseVar, stateVar] using hcoord (Sum.inl 0)
  · intro t ht
    rw [hw t ht, hN]
    have hval : noiseVar 1 2 2 n (Sum.inl ⟨t + 1, by omega⟩) = 1 := by
      simp [noiseVar, stateVar]
    have := hcoord (Sum.inl ⟨t + 1, by omega⟩)
    rw [hval] at this
    exact this
  · intro t ht
    rw [hv t ht, hN]
    simpa [noiseVar] using hcoord (Sum.inr ⟨t, by omega⟩)
  · rw [hc]
    exact iIndepFun_pi fun i => aemeasurable_id

/-- The conditional covariance on the witness, at the steady state `Π = 2`. -/
theorem chainModel_witness_condCov (n : ℕ) (s t : Fin (n + 1)) :
    let P := Measure.pi fun i : NoiseIdx n => gaussianReal 0 (noiseVar 1 2 2 n i).toNNReal
    P[fun ω => (chainX 1 n s ω - P[chainX 1 n s | obsSigma (chainX 1 n) (chainV n) n] ω) *
        (chainX 1 n t ω - P[chainX 1 n t | obsSigma (chainX 1 n) (chainV n) n] ω) |
        obsSigma (chainX 1 n) (chainV n) n] =ᵐ[P] fun _ => postCov 1 2 2 n s t := by
  intro P
  have := (chainModel_witness n).condCov steady_witness s t
  rwa [inv_precision_witness] at this

#print axioms ChainModel.resid_eq
#print axioms ChainModel.cov_resid
#print axioms ChainModel.indep_resid_obs
#print axioms ChainModel.condExp_x
#print axioms ChainModel.condCov
#print axioms chainModel_witness
#print axioms chainModel_witness_condCov

#print axioms ChainModel.x_eq_lin
#print axioms wsum_coefQ_coefY
#print axioms ChainModel.lin_coefQ

end Chain

end HiddenState
