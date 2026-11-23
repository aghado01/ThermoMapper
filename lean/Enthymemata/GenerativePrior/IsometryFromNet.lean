import Enthymemata.GenerativePrior.IsometryCondition
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.LinearAlgebra.BilinearMap
import Mathlib.Topology.Algebra.Module.FiniteDimension

/-!
# From a net to the whole subspace (S36)

Foucart and Rauhut 2013, Theorem 9.9 and Remark 9.10(a): a bound checked on a finite net of a
subspace's unit ball extends to the whole subspace, with the factor `1/(1 − 2ρ)`.

* `IsBallNet U ρ`: `U` lies in the closed unit ball and every point of the ball is within `ρ` of
  `U`. `QuadBound b c`: `|b(x, x)| ≤ c·‖x‖²` for every `x`.
* `QuadBound.bilin`: for a symmetric form, a bound on the diagonal bounds every value,
  `|b(x, y)| ≤ c·‖x‖·‖y‖` (polarization).
* `quadBound_of_net`, `bilin_bound_of_net`: if `|b(u, u)| ≤ t` on a `ρ`-net with `0 ≤ ρ < 1/2`,
  then `|b(x, x)| ≤ (t/(1 − 2ρ))·‖x‖²` and `|b(x, y)| ≤ (t/(1 − 2ρ))·‖x‖·‖y‖`.
* `isometry_of_net`: the same for `b(x, y) = ⟨Ax, Ay⟩ − ⟨x, y⟩`.
* `rric_of_net`: a generator whose range lies in one finite-dimensional subspace `V`, with the
  condition checked on a net of the ball of `V`, satisfies `RangeRestrictedIsometry` with
  constant `t/(1 − 2ρ)`.
* `net_loss_necessary`: the ball of radius `1 − ρ` is a `ρ`-net on which the inner product is at
  most `(1 − ρ)²`, so no constant below `1/(1 − ρ)²` can replace `1/(1 − 2ρ)`.
-/

open RealInnerProductSpace Metric

namespace GenerativePrior

variable {E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [NormedAddCommGroup F]
  [InnerProductSpace ℝ F]

/-- `U` is a `ρ`-net of the closed unit ball: it lies in the ball, and every point of the ball is
within `ρ` of some point of `U`. -/
def IsBallNet (U : Set E) (ρ : ℝ) : Prop :=
  U ⊆ closedBall 0 1 ∧ ∀ x ∈ closedBall (0 : E) 1, ∃ u ∈ U, ‖x - u‖ ≤ ρ

/-- `|b(x, x)| ≤ c·‖x‖²` for every `x`. -/
def QuadBound (b : LinearMap.BilinForm ℝ E) (c : ℝ) : Prop :=
  ∀ x, |b x x| ≤ c * ‖x‖ ^ 2

theorem QuadBound.mono {b : LinearMap.BilinForm ℝ E} {c c' : ℝ} (h : QuadBound b c)
    (hc : c ≤ c') : QuadBound b c' := fun x =>
  (h x).trans (mul_le_mul_of_nonneg_right hc (sq_nonneg _))

/-- Polarization: for a symmetric form, a bound on the diagonal bounds every value. -/
theorem QuadBound.bilin {b : LinearMap.BilinForm ℝ E} (hb : ∀ x y, b x y = b y x) {c : ℝ}
    (h : QuadBound b c) (x y : E) : |b x y| ≤ c * ‖x‖ * ‖y‖ := by
  have unit : ∀ x y : E, ‖x‖ = 1 → ‖y‖ = 1 → |b x y| ≤ c := by
    intro x y hx hy
    have e : 4 * b x y = b (x + y) (x + y) - b (x - y) (x - y) := by
      simp only [map_add, map_sub, LinearMap.add_apply, LinearMap.sub_apply, hb y x]
      ring
    have p : ‖x + y‖ ^ 2 + ‖x - y‖ ^ 2 = 4 := by
      rw [norm_add_sq_real, norm_sub_sq_real, hx, hy]
      ring
    have h4 : |4 * b x y| ≤ 4 * c := by
      rw [e]
      calc |b (x + y) (x + y) - b (x - y) (x - y)|
          ≤ |b (x + y) (x + y)| + |b (x - y) (x - y)| := abs_sub _ _
        _ ≤ c * ‖x + y‖ ^ 2 + c * ‖x - y‖ ^ 2 := add_le_add (h _) (h _)
        _ = 4 * c := by rw [← mul_add, p]; ring
    rw [abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 4)] at h4
    linarith
  by_cases hx : x = 0
  · simp [hx]
  by_cases hy : y = 0
  · simp [hy]
  have hx' : 0 < ‖x‖ := norm_pos_iff.2 hx
  have hy' : 0 < ‖y‖ := norm_pos_iff.2 hy
  have hu := unit (‖x‖⁻¹ • x) (‖y‖⁻¹ • y)
    (by rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hx'.ne'])
    (by rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hy'.ne'])
  simp only [map_smul, LinearMap.smul_apply, smul_eq_mul, abs_mul, abs_inv, abs_norm] at hu
  calc |b x y| = ‖x‖ * ‖y‖ * (‖y‖⁻¹ * (‖x‖⁻¹ * |b x y|)) := by field_simp
    _ ≤ ‖x‖ * ‖y‖ * c := mul_le_mul_of_nonneg_left hu (by positivity)
    _ = c * ‖x‖ * ‖y‖ := by ring

/-- One pass through the net: a diagonal bound `c` improves to `t + 2ρc`. -/
theorem QuadBound.net_step {b : LinearMap.BilinForm ℝ E} (hb : ∀ x y, b x y = b y x) {c : ℝ}
    (hc : 0 ≤ c) (h : QuadBound b c) {U : Set E} {ρ t : ℝ} (hU : IsBallNet U ρ)
    (hbU : ∀ u ∈ U, |b u u| ≤ t) : QuadBound b (t + 2 * ρ * c) := by
  intro x
  by_cases hx : x = 0
  · simp [hx]
  have hx' : 0 < ‖x‖ := norm_pos_iff.2 hx
  set x₁ := ‖x‖⁻¹ • x with hx₁
  have hx1 : ‖x₁‖ = 1 := by rw [hx₁, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hx'.ne']
  obtain ⟨u, hu, hxu⟩ := hU.2 x₁ (by rw [mem_closedBall_zero_iff, hx1])
  have hu1 : ‖u‖ ≤ 1 := mem_closedBall_zero_iff.1 (hU.1 hu)
  have e : b x₁ x₁ = b u u + b (x₁ - u) (x₁ + u) := by
    simp only [map_add, map_sub, LinearMap.sub_apply, hb u x₁]
    ring
  have h2 : ‖x₁ + u‖ ≤ 2 := (norm_add_le _ _).trans (by linarith)
  have hab : ‖x₁ - u‖ * ‖x₁ + u‖ ≤ ρ * 2 :=
    mul_le_mul hxu h2 (norm_nonneg _) ((norm_nonneg _).trans hxu)
  have h3 : |b x₁ x₁| ≤ t + 2 * ρ * c := by
    rw [e]
    calc |b u u + b (x₁ - u) (x₁ + u)| ≤ |b u u| + |b (x₁ - u) (x₁ + u)| := abs_add_le _ _
      _ ≤ t + c * ‖x₁ - u‖ * ‖x₁ + u‖ := add_le_add (hbU u hu) (h.bilin hb _ _)
      _ ≤ t + 2 * ρ * c := by nlinarith [mul_le_mul_of_nonneg_left hab hc]
  have hscale : b x x = ‖x‖ ^ 2 * b x₁ x₁ := by
    simp only [hx₁, map_smul, LinearMap.smul_apply, smul_eq_mul]
    field_simp
  rw [hscale, abs_mul, abs_of_nonneg (sq_nonneg _), mul_comm]
  exact mul_le_mul_of_nonneg_right h3 (sq_nonneg _)

/-- In finite dimension every bilinear form has some diagonal bound. -/
theorem exists_quadBound [FiniteDimensional ℝ E] (b : LinearMap.BilinForm ℝ E) :
    ∃ C, 0 ≤ C ∧ QuadBound b C := by
  let B : E →L[ℝ] E →L[ℝ] ℝ := LinearMap.toContinuousLinearMap
    ((LinearMap.toContinuousLinearMap : (E →ₗ[ℝ] ℝ) ≃ₗ[ℝ] E →L[ℝ] ℝ).toLinearMap ∘ₗ b)
  refine ⟨‖B‖, B.opNorm_nonneg, fun x => ?_⟩
  have h1 : ‖B x x‖ ≤ ‖B x‖ * ‖x‖ := (B x).le_opNorm x
  have h2 : ‖B x‖ ≤ ‖B‖ * ‖x‖ := B.le_opNorm x
  have hB : B x x = b x x := by simp [B]
  rw [hB, Real.norm_eq_abs] at h1
  nlinarith [norm_nonneg x, norm_nonneg (B x), mul_le_mul_of_nonneg_right h2 (norm_nonneg x)]

/-- **S36, symmetric forms (diagonal).** A bound `t` on a `ρ`-net, `0 ≤ ρ < 1/2`, gives
`|b(x, x)| ≤ (t/(1 − 2ρ))·‖x‖²` everywhere. -/
theorem quadBound_of_net [FiniteDimensional ℝ E] {b : LinearMap.BilinForm ℝ E}
    (hb : ∀ x y, b x y = b y x) {U : Set E} {ρ t : ℝ} (hU : IsBallNet U ρ) (hρ0 : 0 ≤ ρ)
    (hρ : ρ < 1 / 2) (ht : 0 ≤ t) (hbU : ∀ u ∈ U, |b u u| ≤ t) :
    QuadBound b (t / (1 - 2 * ρ)) := by
  obtain ⟨C, hC0, hC⟩ := exists_quadBound b
  set S := {c : ℝ | 0 ≤ c ∧ QuadBound b c} with hS
  have hne : S.Nonempty := ⟨C, hC0, hC⟩
  have hbdd : BddBelow S := ⟨0, fun c hc => hc.1⟩
  have hM0 : 0 ≤ sInf S := le_csInf hne fun c hc => hc.1
  have hMS : QuadBound b (sInf S) := by
    intro x
    by_cases hx : x = 0
    · simp [hx]
    have hx2 : 0 < ‖x‖ ^ 2 := by
      have := norm_pos_iff.2 hx
      positivity
    have : |b x x| / ‖x‖ ^ 2 ≤ sInf S :=
      le_csInf hne fun c hc => (div_le_iff₀ hx2).2 (hc.2 x)
    rwa [div_le_iff₀ hx2] at this
  have hstep := hMS.net_step hb hM0 hU hbU
  have hle : sInf S ≤ t + 2 * ρ * sInf S :=
    csInf_le hbdd ⟨by nlinarith [mul_nonneg hρ0 hM0], hstep⟩
  have h12 : 0 < 1 - 2 * ρ := by linarith
  have hM : sInf S ≤ t / (1 - 2 * ρ) := by
    rw [le_div_iff₀ h12]
    nlinarith
  exact hMS.mono hM

/-- **S36, symmetric forms (all values).** `|b(x, y)| ≤ (t/(1 − 2ρ))·‖x‖·‖y‖`. -/
theorem bilin_bound_of_net [FiniteDimensional ℝ E] {b : LinearMap.BilinForm ℝ E}
    (hb : ∀ x y, b x y = b y x) {U : Set E} {ρ t : ℝ} (hU : IsBallNet U ρ) (hρ0 : 0 ≤ ρ)
    (hρ : ρ < 1 / 2) (ht : 0 ≤ t) (hbU : ∀ u ∈ U, |b u u| ≤ t) (x y : E) :
    |b x y| ≤ t / (1 - 2 * ρ) * ‖x‖ * ‖y‖ :=
  (quadBound_of_net hb hU hρ0 hρ ht hbU).bilin hb x y

/-- The form `b_A(x, y) = ⟨Ax, Ay⟩ − ⟨x, y⟩`. -/
def isoForm (A : E →ₗ[ℝ] F) : LinearMap.BilinForm ℝ E :=
  LinearMap.mk₂ ℝ (fun x y => ⟪A x, A y⟫ - ⟪x, y⟫)
    (fun x₁ x₂ y => by simp only [map_add, inner_add_left]; ring)
    (fun c x y => by simp only [map_smul, real_inner_smul_left, smul_eq_mul]; ring)
    (fun x y₁ y₂ => by simp only [map_add, inner_add_right]; ring)
    (fun c x y => by simp only [map_smul, real_inner_smul_right, smul_eq_mul]; ring)

theorem isoForm_apply (A : E →ₗ[ℝ] F) (x y : E) : isoForm A x y = ⟪A x, A y⟫ - ⟪x, y⟫ := rfl

theorem isoForm_self (A : E →ₗ[ℝ] F) (x : E) : isoForm A x x = ‖A x‖ ^ 2 - ‖x‖ ^ 2 := by
  rw [isoForm_apply, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq]

/-- **S36, isometry.** If `|‖Au‖² − ‖u‖²| ≤ t` on a `ρ`-net, `0 ≤ ρ < 1/2`, then with
`δ = t/(1 − 2ρ)`: `|‖Ax‖² − ‖x‖²| ≤ δ·‖x‖²` and `|⟨Ax, Ay⟩ − ⟨x, y⟩| ≤ δ·‖x‖·‖y‖`. -/
theorem isometry_of_net [FiniteDimensional ℝ E] (A : E →ₗ[ℝ] F) {U : Set E} {ρ t : ℝ}
    (hU : IsBallNet U ρ) (hρ0 : 0 ≤ ρ) (hρ : ρ < 1 / 2) (ht : 0 ≤ t)
    (hAU : ∀ u ∈ U, |‖A u‖ ^ 2 - ‖u‖ ^ 2| ≤ t) :
    (∀ x, |‖A x‖ ^ 2 - ‖x‖ ^ 2| ≤ t / (1 - 2 * ρ) * ‖x‖ ^ 2) ∧
      ∀ x y, |⟪A x, A y⟫ - ⟪x, y⟫| ≤ t / (1 - 2 * ρ) * ‖x‖ * ‖y‖ := by
  have hb : ∀ x y, isoForm A x y = isoForm A y x := fun x y => by
    rw [isoForm_apply, isoForm_apply, real_inner_comm (A x), real_inner_comm x]
  have hbU : ∀ u ∈ U, |isoForm A u u| ≤ t := fun u hu => by rw [isoForm_self]; exact hAU u hu
  refine ⟨fun x => ?_, fun x y => ?_⟩
  · rw [← isoForm_self]
    exact quadBound_of_net hb hU hρ0 hρ ht hbU x
  · rw [← isoForm_apply]
    exact bilin_bound_of_net hb hU hρ0 hρ ht hbU x y

/-- **S36, the condition of S19 on one subspace.** A generator whose range lies in a
finite-dimensional subspace `V`, with the isometry checked to `t` on a `ρ`-net of the ball of `V`,
`0 ≤ ρ < 1/2`, satisfies the range restricted isometry condition with constant `t/(1 − 2ρ)`. -/
theorem rric_of_net {E' X : Type*} [NormedAddCommGroup E'] [InnerProductSpace ℝ E']
    (A : E' →ₗ[ℝ] F) (V : Submodule ℝ E') [FiniteDimensional ℝ V] (G : X → E')
    (hG : ∀ x, G x ∈ V) {U : Set V} {ρ t : ℝ} (hU : IsBallNet U ρ) (hρ0 : 0 ≤ ρ)
    (hρ : ρ < 1 / 2) (ht : 0 ≤ t) (hAU : ∀ u ∈ U, |‖A u‖ ^ 2 - ‖u‖ ^ 2| ≤ t) :
    RangeRestrictedIsometry A G (t / (1 - 2 * ρ)) := by
  have h := (isometry_of_net (A ∘ₗ V.subtype) hU hρ0 hρ ht (by simpa using hAU)).2
  intro x₁ x₂ x₃ x₄
  have := h ⟨G x₁ - G x₂, V.sub_mem (hG x₁) (hG x₂)⟩ ⟨G x₃ - G x₄, V.sub_mem (hG x₃) (hG x₄)⟩
  simpa using this

/-! ### Some loss is necessary -/

/-- The ball of radius `1 − ρ` is a `ρ`-net, for `0 ≤ ρ ≤ 1`. -/
theorem isBallNet_shrunk {ρ : ℝ} (hρ0 : 0 ≤ ρ) (hρ1 : ρ ≤ 1) :
    IsBallNet (closedBall (0 : E) (1 - ρ)) ρ := by
  refine ⟨closedBall_subset_closedBall (by linarith), fun x hx => ?_⟩
  rw [mem_closedBall_zero_iff] at hx
  by_cases h : ‖x‖ ≤ 1 - ρ
  · exact ⟨x, mem_closedBall_zero_iff.2 h, by rw [sub_self, norm_zero]; exact hρ0⟩
  · have h' : 1 - ρ < ‖x‖ := lt_of_not_ge h
    have hx0 : 0 < ‖x‖ := by linarith
    have hc0 : 0 ≤ (1 - ρ) / ‖x‖ := div_nonneg (by linarith) hx0.le
    have hc1 : (1 - ρ) / ‖x‖ ≤ 1 := (div_le_one hx0).2 h'.le
    refine ⟨((1 - ρ) / ‖x‖) • x, ?_, ?_⟩
    · rw [mem_closedBall_zero_iff, norm_smul, Real.norm_eq_abs, abs_of_nonneg hc0,
        div_mul_cancel₀ _ hx0.ne']
    · rw [show x - ((1 - ρ) / ‖x‖) • x = (1 - (1 - ρ) / ‖x‖) • x by rw [sub_smul, one_smul],
        norm_smul, Real.norm_eq_abs, abs_of_nonneg (by linarith), sub_mul, one_mul,
        div_mul_cancel₀ _ hx0.ne']
      linarith

/-- **S36, some loss is necessary.** For `0 ≤ ρ < 1`, the ball of radius `1 − ρ` is a `ρ`-net on
which the inner-product form is at most `(1 − ρ)²`, while it is `1` at a unit vector. So any
constant `K` with `|⟨x, x⟩| ≤ K·(1 − ρ)²·‖x‖²` has `K ≥ 1/(1 − ρ)²`; for `0 < ρ < 1/2` that is
strictly below `1/(1 − 2ρ)`. -/
theorem net_loss_necessary [Nontrivial E] {ρ : ℝ} (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1) :
    IsBallNet (closedBall (0 : E) (1 - ρ)) ρ ∧
      (∀ u ∈ closedBall (0 : E) (1 - ρ), |⟪u, u⟫| ≤ (1 - ρ) ^ 2) ∧
      ∀ K : ℝ, (∀ x : E, |⟪x, x⟫| ≤ K * (1 - ρ) ^ 2 * ‖x‖ ^ 2) → 1 / (1 - ρ) ^ 2 ≤ K := by
  refine ⟨isBallNet_shrunk hρ0 hρ1.le, fun u hu => ?_, fun K hK => ?_⟩
  · rw [real_inner_self_eq_norm_sq, abs_of_nonneg (sq_nonneg _)]
    rw [mem_closedBall_zero_iff] at hu
    exact pow_le_pow_left₀ (norm_nonneg u) hu 2
  · obtain ⟨x, hx⟩ := exists_norm_eq E zero_le_one
    have := hK x
    rw [real_inner_self_eq_norm_sq, hx] at this
    norm_num at this
    rw [div_le_iff₀ (by nlinarith)]
    linarith

theorem one_div_sq_lt (ρ : ℝ) (hρ0 : 0 < ρ) (hρ : ρ < 1 / 2) :
    1 / (1 - ρ) ^ 2 < 1 / (1 - 2 * ρ) :=
  one_div_lt_one_div_of_lt (by linarith) (by nlinarith)

/-! ### No constant at `ρ = 1/√2` -/

/-- The off-diagonal form `b(x, y) = (x₀y₁ + x₁y₀)/2` on the plane. -/
noncomputable def crossForm : LinearMap.BilinForm ℝ (EuclideanSpace ℝ (Fin 2)) :=
  LinearMap.mk₂ ℝ (fun x y => (x 0 * y 1 + x 1 * y 0) / 2)
    (fun x₁ x₂ y => by simp only [PiLp.add_apply]; ring)
    (fun c x y => by simp only [PiLp.smul_apply, smul_eq_mul]; ring)
    (fun x y₁ y₂ => by simp only [PiLp.add_apply]; ring)
    (fun c x y => by simp only [PiLp.smul_apply, smul_eq_mul]; ring)

theorem crossForm_apply (x y : EuclideanSpace ℝ (Fin 2)) :
    crossForm x y = (x 0 * y 1 + x 1 * y 0) / 2 := rfl

/-- The two coordinate axes inside the unit ball of the plane. -/
def planeAxes : Set (EuclideanSpace ℝ (Fin 2)) := {x | ‖x‖ ≤ 1 ∧ (x 0 = 0 ∨ x 1 = 0)}

theorem norm_sq_plane (x : EuclideanSpace ℝ (Fin 2)) : ‖x‖ ^ 2 = x 0 ^ 2 + x 1 ^ 2 := by
  rw [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_two]

theorem isBallNet_axes : IsBallNet planeAxes (1 / √2) := by
  refine ⟨fun u hu => mem_closedBall_zero_iff.2 hu.1, fun x hx => ?_⟩
  have hx1 : ‖x‖ ^ 2 ≤ 1 := by
    rw [mem_closedBall_zero_iff] at hx
    nlinarith [norm_nonneg x]
  rw [norm_sq_plane] at hx1
  have hr : (1 : ℝ) / √2 = √(1 / 2) := by rw [one_div, one_div, Real.sqrt_inv]
  have key : ∀ y : EuclideanSpace ℝ (Fin 2), ‖y‖ ^ 2 ≤ 1 / 2 → ‖y‖ ≤ 1 / √2 := fun y h => by
    rw [hr]
    exact (Real.le_sqrt (norm_nonneg _) (by norm_num)).2 h
  by_cases h : x 1 ^ 2 ≤ x 0 ^ 2
  · refine ⟨EuclideanSpace.single 0 (x 0), ⟨?_, Or.inr ?_⟩, key _ ?_⟩
    · rw [PiLp.norm_single, Real.norm_eq_abs, abs_le]
      constructor <;> nlinarith [sq_nonneg (x 1)]
    · simp
    · rw [norm_sq_plane]
      simp
      linarith
  · refine ⟨EuclideanSpace.single 1 (x 1), ⟨?_, Or.inl ?_⟩, key _ ?_⟩
    · rw [PiLp.norm_single, Real.norm_eq_abs, abs_le]
      constructor <;> nlinarith [sq_nonneg (x 0)]
    · simp
    · rw [norm_sq_plane]
      simp
      linarith

/-- **S36, no constant at `ρ = 1/√2`.** The axes inside the ball form a `(1/√2)`-net, the
symmetric form `(x₀y₁ + x₁y₀)/2` vanishes on it, and it is `1/2` at `(1/√2, 1/√2)`. So with
`t = 0` no constant `K` gives `|b(x, x)| ≤ K·t·‖x‖²`. -/
theorem no_constant_at_inv_sqrt_two :
    IsBallNet planeAxes (1 / √2) ∧ (∀ x y, crossForm x y = crossForm y x) ∧
      (∀ u ∈ planeAxes, crossForm u u = 0) ∧
      ∀ K : ℝ, ∃ x : EuclideanSpace ℝ (Fin 2), K * 0 * ‖x‖ ^ 2 < |crossForm x x| := by
  refine ⟨isBallNet_axes, fun x y => by rw [crossForm_apply, crossForm_apply]; ring,
    fun u hu => ?_, fun K => ⟨WithLp.toLp 2 ![1, 1], ?_⟩⟩
  · rw [crossForm_apply]
    rcases hu.2 with h | h <;> rw [h] <;> ring
  · rw [crossForm_apply]
    simp

/-! ### Witnesses -/

/-- On the real line `{−1, −1/2, 0, 1/2, 1}` is a `1/4`-net. -/
theorem isBallNet_five : IsBallNet ({-1, -1 / 2, 0, 1 / 2, 1} : Set ℝ) (1 / 4) := by
  refine ⟨?_, fun x hx => ?_⟩
  · intro u hu
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hu
    rw [mem_closedBall_zero_iff, Real.norm_eq_abs]
    rcases hu with rfl | rfl | rfl | rfl | rfl <;> norm_num
  · rw [mem_closedBall_zero_iff, Real.norm_eq_abs, abs_le] at hx
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff, Real.norm_eq_abs, exists_eq_or_imp,
      exists_eq_left]
    by_cases h1 : x ≤ -3 / 4
    · left; rw [abs_le]; constructor <;> linarith
    by_cases h2 : x ≤ -1 / 4
    · right; left; rw [abs_le]; constructor <;> linarith
    by_cases h3 : x ≤ 1 / 4
    · right; right; left; rw [abs_le]; constructor <;> linarith
    by_cases h4 : x ≤ 3 / 4
    · right; right; right; left; rw [abs_le]; constructor <;> linarith
    · right; right; right; right; rw [abs_le]; constructor <;> linarith

/-- The isometry hypotheses on that net hold for `A = √(5/4)·I` with `t = 1/4`, so `δ = 1/2`. -/
theorem isometry_of_net_witness :
    (∀ u ∈ ({-1, -1 / 2, 0, 1 / 2, 1} : Set ℝ),
      |‖(√(5 / 4) • LinearMap.id : ℝ →ₗ[ℝ] ℝ) u‖ ^ 2 - ‖u‖ ^ 2| ≤ 1 / 4) ∧
      ∀ x : ℝ, |‖(√(5 / 4) • LinearMap.id : ℝ →ₗ[ℝ] ℝ) x‖ ^ 2 - ‖x‖ ^ 2| ≤
        1 / 4 / (1 - 2 * (1 / 4)) * ‖x‖ ^ 2 := by
  have hU : ∀ u ∈ ({-1, -1 / 2, 0, 1 / 2, 1} : Set ℝ),
      |‖(√(5 / 4) • LinearMap.id : ℝ →ₗ[ℝ] ℝ) u‖ ^ 2 - ‖u‖ ^ 2| ≤ 1 / 4 := by
    intro u hu
    have hs : √(5 / 4 : ℝ) ^ 2 = 5 / 4 := Real.sq_sqrt (by norm_num)
    simp only [LinearMap.smul_apply, LinearMap.id_apply, smul_eq_mul, Real.norm_eq_abs, sq_abs,
      mul_pow, hs]
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hu
    rcases hu with rfl | rfl | rfl | rfl | rfl <;> norm_num [abs_le]
  exact ⟨hU, (isometry_of_net _ isBallNet_five (by norm_num) (by norm_num) (by norm_num) hU).1⟩

/-- The hypotheses of `rric_of_net` hold for `V = ⊤` in `ℝ`, the five-point net and
`A = √(5/4)·I`, which gives the range restricted isometry condition with constant `1/2` for the
identity generator. -/
theorem rric_of_net_witness :
    RangeRestrictedIsometry (√(5 / 4) • LinearMap.id : ℝ →ₗ[ℝ] ℝ) (fun x : ℝ => x) (1 / 2) := by
  have hU : IsBallNet {v : (⊤ : Submodule ℝ ℝ) | (v : ℝ) ∈ ({-1, -1 / 2, 0, 1 / 2, 1} : Set ℝ)}
      (1 / 4) := by
    obtain ⟨h1, h2⟩ := isBallNet_five
    refine ⟨fun v hv => ?_, fun x hx => ?_⟩
    · have := h1 hv
      rw [mem_closedBall_zero_iff] at this ⊢
      simpa using this
    · rw [mem_closedBall_zero_iff] at hx
      obtain ⟨u, hu, hxu⟩ := h2 (x : ℝ) (by rw [mem_closedBall_zero_iff]; simpa using hx)
      exact ⟨⟨u, Submodule.mem_top⟩, hu, by simpa using hxu⟩
  have h := rric_of_net (ρ := 1 / 4) (t := 1 / 4) (√(5 / 4) • LinearMap.id : ℝ →ₗ[ℝ] ℝ) ⊤
    (fun x : ℝ => x)
    (fun _ => Submodule.mem_top) hU (by norm_num) (by norm_num) (by norm_num)
    (fun u hu => by simpa using isometry_of_net_witness.1 (u : ℝ) hu)
  convert h using 1
  norm_num

#print axioms QuadBound.bilin
#print axioms quadBound_of_net
#print axioms bilin_bound_of_net
#print axioms isometry_of_net
#print axioms rric_of_net
#print axioms net_loss_necessary
#print axioms one_div_sq_lt
#print axioms isBallNet_axes
#print axioms no_constant_at_inv_sqrt_two
#print axioms isBallNet_five
#print axioms isometry_of_net_witness
#print axioms rric_of_net_witness

end GenerativePrior
