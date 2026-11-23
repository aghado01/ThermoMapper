import Mathlib.Analysis.InnerProductSpace.PiL2

/-!
# The frame bound (S38)

Foucart and Rauhut 2013, chapter 14, the remarks after Theorem 14.1. For unit vectors
`a₁, …, a_N` in a real inner product space of dimension `m ≥ 1`:

* `frame_bound`: if `Σⱼ ⟨aⱼ, y⟩² ≤ L·‖y‖²` for every `y`, then `L ≥ N/m`.
* `frame_tight_of_bound`: if the bound holds with `L = N/m`, then `Σⱼ ⟨aⱼ, y⟩² = (N/m)·‖y‖²` for
  every `y`. `frame_tight_constant`: conversely, a tight frame of unit vectors has constant `N/m`.
* `hadamard_frame`, `uneven_frame`: eight unit vectors in `ℝ⁴` with `L = 2 = N/m`, and
  `e₁, e₁, e₂` in `ℝ²`, which need `L = 2 > 3/2`.
-/

open RealInnerProductSpace Module

namespace GenerativePrior

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  {ι : Type*} [Fintype ι]

omit [FiniteDimensional ℝ E] in
/-- Summed over an orthonormal basis, the frame energies of unit vectors add to their count. -/
theorem sum_basis_frame {κ : Type*} [Fintype κ] (b : OrthonormalBasis κ ℝ E) (a : ι → E)
    (ha : ∀ j, ‖a j‖ = 1) : ∑ i, ∑ j, ⟪a j, b i⟫ ^ 2 = Fintype.card ι := by
  rw [Finset.sum_comm]
  simp [b.sum_sq_inner_left, ha]

/-- **S38, the bound.** `L ≥ N/m`. -/
theorem frame_bound (a : ι → E) (ha : ∀ j, ‖a j‖ = 1) (hm : 0 < finrank ℝ E) {L : ℝ}
    (hL : ∀ y, ∑ j, ⟪a j, y⟫ ^ 2 ≤ L * ‖y‖ ^ 2) :
    (Fintype.card ι : ℝ) / finrank ℝ E ≤ L := by
  set b := stdOrthonormalBasis ℝ E
  have h := sum_basis_frame b a ha
  have hle : ∑ i, ∑ j, ⟪a j, b i⟫ ^ 2 ≤ ∑ i : Fin (finrank ℝ E), L * ‖b i‖ ^ 2 :=
    Finset.sum_le_sum fun i _ => hL (b i)
  simp only [b.orthonormal.1, one_pow, mul_one, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul] at hle
  rw [h] at hle
  rw [div_le_iff₀ (by exact_mod_cast hm)]
  linarith

/-- **S38, equality is tightness.** If the bound holds with `L = N/m`, it is an equality for every
`y`. -/
theorem frame_tight_of_bound (a : ι → E) (ha : ∀ j, ‖a j‖ = 1) (hm : 0 < finrank ℝ E)
    (hL : ∀ y, ∑ j, ⟪a j, y⟫ ^ 2 ≤ (Fintype.card ι : ℝ) / finrank ℝ E * ‖y‖ ^ 2) (y : E) :
    ∑ j, ⟪a j, y⟫ ^ 2 = (Fintype.card ι : ℝ) / finrank ℝ E * ‖y‖ ^ 2 := by
  classical
  set c : ℝ := (Fintype.card ι : ℝ) / finrank ℝ E with hc
  set q : E → ℝ := fun z => c * ‖z‖ ^ 2 - ∑ j, ⟪a j, z⟫ ^ 2 with hq
  have hq0 : ∀ z, 0 ≤ q z := fun z => sub_nonneg.2 (hL z)
  suffices hy : q y = 0 by
    simp only [hq] at hy
    linarith
  by_cases hy0 : y = 0
  · simp [hq, hy0]
  have hyn : 0 < ‖y‖ := norm_pos_iff.2 hy0
  set y₁ := ‖y‖⁻¹ • y with hy₁
  have hy1 : ‖y₁‖ = 1 := by rw [hy₁, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hyn.ne']
  have hon : Orthonormal ℝ ((↑) : ({y₁} : Set E) → E) := by
    rw [orthonormal_subtype_iff_ite]
    intro v hv w hw
    rw [Set.mem_singleton_iff] at hv hw
    subst hv hw
    rw [if_pos rfl, real_inner_self_eq_norm_sq, hy1, one_pow]
  obtain ⟨u, b, hsub, hb⟩ := hon.exists_orthonormalBasis_extension
  have hcard : finrank ℝ E = Fintype.card u := finrank_eq_card_basis b.toBasis
  have hsum : ∑ i, q (b i) = 0 := by
    simp only [hq, Finset.sum_sub_distrib, b.orthonormal.1, one_pow, mul_one, Finset.sum_const,
      Finset.card_univ, nsmul_eq_mul, sum_basis_frame b a ha]
    rw [hc, ← hcard]
    field_simp
    ring
  have hmem : y₁ ∈ u := hsub (Set.mem_singleton y₁)
  have hzero := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => hq0 (b i)).1 hsum ⟨y₁, hmem⟩
    (Finset.mem_univ _)
  have hby : b ⟨y₁, hmem⟩ = y₁ := by rw [hb]
  rw [hby] at hzero
  -- scale back to `y`
  have hscale : q y = ‖y‖ ^ 2 * q y₁ := by
    have hs : ∀ j, ⟪a j, y₁⟫ ^ 2 = ‖y‖⁻¹ ^ 2 * ⟪a j, y⟫ ^ 2 := fun j => by
      rw [hy₁, real_inner_smul_right, mul_pow]
    simp only [hq, hy1, hs, ← Finset.mul_sum]
    field_simp
  rw [hscale, hzero, mul_zero]

/-- **S38, the converse.** Unit vectors with `Σⱼ ⟨aⱼ, y⟩² = c·‖y‖²` for every `y` have
`c = N/m`. -/
theorem frame_tight_constant (a : ι → E) (ha : ∀ j, ‖a j‖ = 1) (hm : 0 < finrank ℝ E) {c : ℝ}
    (hc : ∀ y, ∑ j, ⟪a j, y⟫ ^ 2 = c * ‖y‖ ^ 2) :
    c = (Fintype.card ι : ℝ) / finrank ℝ E := by
  set b := stdOrthonormalBasis ℝ E
  have h := sum_basis_frame b a ha
  simp only [hc, b.orthonormal.1, one_pow, mul_one, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul] at h
  rw [eq_div_iff (by exact_mod_cast hm.ne'), ← h]
  ring

/-! ### Witnesses -/

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] in
theorem norm_eq_one_of_sq {x : E} (h : ‖x‖ ^ 2 = 1) : ‖x‖ = 1 :=
  (pow_eq_one_iff_of_nonneg (norm_nonneg x) two_ne_zero).1 h

/-- The standard basis of `ℝ⁴` together with the rows of the `4 × 4` Hadamard matrix scaled by
`1/2`. -/
noncomputable def hadamardFrame : Fin 8 → EuclideanSpace ℝ (Fin 4) :=
  ![EuclideanSpace.single 0 1, EuclideanSpace.single 1 1, EuclideanSpace.single 2 1,
    EuclideanSpace.single 3 1, WithLp.toLp 2 ![1 / 2, 1 / 2, 1 / 2, 1 / 2],
    WithLp.toLp 2 ![1 / 2, -1 / 2, 1 / 2, -1 / 2], WithLp.toLp 2 ![1 / 2, 1 / 2, -1 / 2, -1 / 2],
    WithLp.toLp 2 ![1 / 2, -1 / 2, -1 / 2, 1 / 2]]

/-- **S38, a tight witness.** Eight unit vectors of `ℝ⁴` with `Σⱼ ⟨aⱼ, y⟩² = 2·‖y‖²`, so
`L = 2 = N/m`. -/
theorem hadamard_frame :
    (∀ j, ‖hadamardFrame j‖ = 1) ∧
      (∀ y, ∑ j, ⟪hadamardFrame j, y⟫ ^ 2 = 2 * ‖y‖ ^ 2) ∧
      ((Fintype.card (Fin 8) : ℝ) / finrank ℝ (EuclideanSpace ℝ (Fin 4)) = 2) := by
  refine ⟨fun j => norm_eq_one_of_sq ?_, fun y => ?_, by simp; norm_num⟩
  · rw [EuclideanSpace.real_norm_sq_eq]
    fin_cases j <;> simp [hadamardFrame, Fin.sum_univ_four] <;> norm_num
  · rw [EuclideanSpace.real_norm_sq_eq]
    simp [hadamardFrame, Fin.sum_univ_succ, PiLp.inner_apply]
    ring

/-- **S38, an uneven witness.** `e₁, e₁, e₂` in `ℝ²` satisfy the bound with `L = 2` and with no
smaller `L`, above `N/m = 3/2`. -/
theorem uneven_frame :
    let a : Fin 3 → EuclideanSpace ℝ (Fin 2) :=
      ![EuclideanSpace.single 0 1, EuclideanSpace.single 0 1, EuclideanSpace.single 1 1]
    (∀ j, ‖a j‖ = 1) ∧ (∀ y, ∑ j, ⟪a j, y⟫ ^ 2 ≤ 2 * ‖y‖ ^ 2) ∧
      (∀ L : ℝ, (∀ y, ∑ j, ⟪a j, y⟫ ^ 2 ≤ L * ‖y‖ ^ 2) → 2 ≤ L) ∧
      (Fintype.card (Fin 3) : ℝ) / finrank ℝ (EuclideanSpace ℝ (Fin 2)) = 3 / 2 := by
  intro a
  refine ⟨fun j => ?_, fun y => ?_, fun L hL => ?_, by simp⟩
  · fin_cases j <;> simp [a]
  · rw [EuclideanSpace.real_norm_sq_eq]
    simp [a, Fin.sum_univ_succ, EuclideanSpace.inner_single_left]
    nlinarith [sq_nonneg (y 1)]
  · have := hL (EuclideanSpace.single 0 1)
    simp [a, Fin.sum_univ_succ, EuclideanSpace.inner_single_left] at this
    linarith

#print axioms frame_bound
#print axioms frame_tight_of_bound
#print axioms frame_tight_constant
#print axioms hadamard_frame
#print axioms uneven_frame

end GenerativePrior
