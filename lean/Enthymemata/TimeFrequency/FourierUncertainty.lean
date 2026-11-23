import Mathlib.Analysis.Fourier.ZMod
import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.UnitaryGroup

/-!
# Two bases cannot both be sparse (S39)

Foucart and Rauhut 2013, §12.2 (Theorem 12.2, Corollary 12.3): the uncertainty principle for a pair
of bases (Elad and Bruckstein; Donoho and Stark for the Fourier pair), and unique separation of a
part sparse in time from a part sparse in frequency (Exercise 12.3).

* `l0 x` is `‖x‖₀`, the number of indices where `x` is nonzero. It generalises
  `SupportRecovery.vsupp` (real vectors) to vectors with values in any type with zero.
* `uncertainty_core`: if `x = A·z` and `z = B·x` with `|A| ≤ μ₁` and `|B| ≤ μ₂` entrywise and
  `z ≠ 0`, then `1 ≤ μ₁·μ₂·‖x‖₀·‖z‖₀`.
* `uncertainty_matrix`: for invertible `M` with `|M|, |M⁻¹| ≤ μ`, `1 ≤ μ²·‖Mz‖₀·‖z‖₀` and
  `‖Mz‖₀ + ‖z‖₀ ≥ 2/μ`. `unitary_meets`: a unitary `M` meets the hypothesis with its own entry
  bound. `unitary_entry_bound`: for a unitary `M` the hypothesis forces `N·μ² ≥ 1`.
* `uncertainty_dft`: for `x ≠ 0` on `ZMod N`, `‖x‖₀·‖𝓕x‖₀ ≥ N` and `‖x‖₀ + ‖𝓕x‖₀ ≥ 2√N`.
* `separation_matrix`, `separation_dft`: unique separation below `1/μ`, and below `√N` for the
  Fourier pair (in `𝓕`'s unnormalised scale, which does not change supports).
* `hadamard_witness`: the `4×4` Hadamard matrix over two, `μ = 1/2`, attains the product bound.
-/

open Finset Complex Matrix
open scoped ZMod

namespace TimeFrequency.Uncertainty

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

open Classical in
/-- `‖x‖₀`, the number of indices where `x` is nonzero. -/
noncomputable def l0 {α : Type*} [Zero α] (x : ι → α) : ℕ := #{i | x i ≠ 0}

theorem l0_pos {α : Type*} [Zero α] {x : ι → α} (hx : x ≠ 0) : 0 < l0 x := by
  classical
  obtain ⟨i, hi⟩ := Function.ne_iff.1 hx
  unfold l0
  exact Finset.card_pos.2 ⟨i, by simpa using hi⟩

theorem l0_sub_le (x y : ι → ℂ) : l0 (x - y) ≤ l0 x + l0 y := by
  classical
  unfold l0
  refine (Finset.card_le_card ?_).trans (Finset.card_union_le _ _)
  intro i hi
  simp only [Finset.mem_filter, Finset.mem_univ, true_and, Pi.sub_apply, Finset.mem_union] at hi ⊢
  by_contra h
  rw [not_or, not_not, not_not] at h
  exact hi (by rw [h.1, h.2, sub_zero])

theorem l0_smul {c : ℂ} (hc : c ≠ 0) (x : ι → ℂ) : l0 (c • x) = l0 x := by
  classical
  unfold l0
  congr 1
  ext i
  simp [hc]

/-- A weighted sum is bounded by the weight bound, the support size and the value bound. -/
theorem norm_sum_le_l0 (A w : ι → ℂ) {μ B : ℝ} (hμ : 0 ≤ μ) (hA : ∀ j, ‖A j‖ ≤ μ)
    (hB : ∀ j, ‖w j‖ ≤ B) : ‖∑ j, A j * w j‖ ≤ μ * l0 w * B := by
  classical
  calc ‖∑ j, A j * w j‖ ≤ ∑ j, ‖A j * w j‖ := norm_sum_le _ _
    _ ≤ ∑ j, (if w j ≠ 0 then μ * B else 0) := by
        refine Finset.sum_le_sum fun j _ => ?_
        split_ifs with h
        · rw [norm_mul]
          exact mul_le_mul (hA j) (hB j) (norm_nonneg _) hμ
        · rw [not_not] at h
          simp [h]
    _ = μ * l0 w * B := by
        rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul, l0]
        ring

/-- **S39, the core.** If `x = A·z` and `z = B·x`, with `|A| ≤ μ₁` and `|B| ≤ μ₂` entrywise, and
`z ≠ 0`, then `1 ≤ μ₁·μ₂·‖x‖₀·‖z‖₀`. -/
theorem uncertainty_core (x : ι → ℂ) (z : κ → ℂ) (A : ι → κ → ℂ) (B : κ → ι → ℂ) {μ₁ μ₂ : ℝ}
    (hμ₁ : 0 ≤ μ₁) (hμ₂ : 0 ≤ μ₂) (hA : ∀ i k, ‖A i k‖ ≤ μ₁) (hB : ∀ k i, ‖B k i‖ ≤ μ₂)
    (hx : ∀ i, x i = ∑ k, A i k * z k) (hz : ∀ k, z k = ∑ i, B k i * x i) (hz0 : z ≠ 0) :
    1 ≤ μ₁ * μ₂ * l0 x * l0 z := by
  obtain ⟨k₁, hk₁⟩ := Function.ne_iff.1 hz0
  have hne : (Finset.univ : Finset κ).Nonempty := ⟨k₁, Finset.mem_univ _⟩
  obtain ⟨k₀, -, hmax⟩ := Finset.exists_max_image Finset.univ (fun k => ‖z k‖) hne
  set m := ‖z k₀‖ with hm
  have hm0 : 0 < m := (norm_pos_iff.2 hk₁).trans_le (hmax k₁ (Finset.mem_univ _))
  have hxb : ∀ i, ‖x i‖ ≤ μ₁ * l0 z * m := fun i => by
    rw [hx i]
    exact norm_sum_le_l0 _ _ hμ₁ (hA i) fun k => hmax k (Finset.mem_univ _)
  have hzb : m ≤ μ₂ * l0 x * (μ₁ * l0 z * m) :=
    calc m = ‖∑ i, B k₀ i * x i‖ := by rw [hm, ← hz k₀]
      _ ≤ μ₂ * l0 x * (μ₁ * l0 z * m) := norm_sum_le_l0 _ _ hμ₂ (hB k₀) hxb
  have : m * 1 ≤ m * (μ₁ * μ₂ * l0 x * l0 z) := by linarith
  exact le_of_mul_le_mul_left this hm0

/-- From `1 ≤ μ²·p·q` to `p + q ≥ 2/μ`. -/
theorem sum_ge_of_product {μ p q : ℝ} (hμ : 0 ≤ μ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (h : 1 ≤ μ ^ 2 * p * q) : 2 / μ ≤ p + q := by
  have hμ0 : 0 < μ := by
    rcases hμ.lt_or_eq with h' | h'
    · exact h'
    · rw [← h'] at h
      norm_num at h
  rw [div_le_iff₀ hμ0]
  have h4pq : 4 * p * q ≤ (p + q) ^ 2 := by nlinarith [sq_nonneg (p - q)]
  have h4 : 4 ≤ (μ * (p + q)) ^ 2 := by
    nlinarith [mul_le_mul_of_nonneg_left h4pq (sq_nonneg μ)]
  have hnn : 0 ≤ μ * (p + q) := mul_nonneg hμ0.le (add_nonneg hp hq)
  nlinarith

/-- **S39, product and sum.** For invertible `M` with `|M k l| ≤ μ` and `|M⁻¹ k l| ≤ μ`, every
`z ≠ 0` has `1 ≤ μ²·‖Mz‖₀·‖z‖₀` and `‖Mz‖₀ + ‖z‖₀ ≥ 2/μ`. -/
theorem uncertainty_matrix [DecidableEq ι] (M : Matrix ι ι ℂ) (hM : IsUnit M.det) {μ : ℝ}
    (hμ : ∀ k l, ‖M k l‖ ≤ μ) (hμi : ∀ k l, ‖M⁻¹ k l‖ ≤ μ) {z : ι → ℂ} (hz : z ≠ 0) :
    1 ≤ μ ^ 2 * l0 (M *ᵥ z) * l0 z ∧ 2 / μ ≤ l0 (M *ᵥ z) + l0 z := by
  obtain ⟨k₁, -⟩ := Function.ne_iff.1 hz
  have hμ0 : 0 ≤ μ := (norm_nonneg _).trans (hμ k₁ k₁)
  have hzx : ∀ k, z k = ∑ i, M⁻¹ k i * (M *ᵥ z) i := fun k => by
    have : M⁻¹ *ᵥ (M *ᵥ z) = z := by rw [mulVec_mulVec, nonsing_inv_mul M hM, one_mulVec]
    rw [← congrFun this k]
    rfl
  have h := uncertainty_core (M *ᵥ z) z (fun i k => M i k) (fun k i => M⁻¹ k i) hμ0 hμ0 hμ hμi
    (fun i => rfl) hzx hz
  have h1 : 1 ≤ μ ^ 2 * l0 (M *ᵥ z) * l0 z := by
    rw [sq]
    exact h
  exact ⟨h1, sum_ge_of_product hμ0 (Nat.cast_nonneg _) (Nat.cast_nonneg _) h1⟩

/-- **S39.** A unitary `M` meets the hypothesis of `uncertainty_matrix` with its own entry bound:
its inverse is its conjugate transpose. -/
theorem unitary_meets [DecidableEq ι] {M : Matrix ι ι ℂ} (hM : M ∈ Matrix.unitaryGroup ι ℂ)
    {μ : ℝ} (hμ : ∀ k l, ‖M k l‖ ≤ μ) : IsUnit M.det ∧ ∀ k l, ‖M⁻¹ k l‖ ≤ μ := by
  have h1 : M * star M = 1 := Matrix.mem_unitaryGroup_iff.1 hM
  refine ⟨isUnit_det_of_right_inverse h1, fun k l => ?_⟩
  rw [inv_eq_right_inv h1, star_apply, norm_star]
  exact hμ l k

/-- **S39, satisfiability.** For a unitary `N×N` matrix, entries bounded by `μ` force `N·μ² ≥ 1`,
that is `μ ≥ 1/√N`. -/
theorem unitary_entry_bound [DecidableEq ι] {M : Matrix ι ι ℂ}
    (hM : M ∈ Matrix.unitaryGroup ι ℂ) {μ : ℝ} (hμ : ∀ k l, ‖M k l‖ ≤ μ) (l : ι) :
    1 ≤ Fintype.card ι * μ ^ 2 := by
  have h1 : star M * M = 1 := Matrix.mem_unitaryGroup_iff'.1 hM
  have h2 := congrFun (congrFun h1 l) l
  rw [mul_apply, one_apply_eq] at h2
  have h3 : ∑ k, ‖M k l‖ ^ 2 = 1 := by
    have e : ∀ k, (star M l k * M k l : ℂ) = ((‖M k l‖ ^ 2 : ℝ) : ℂ) := fun k => by
      rw [star_apply, RCLike.star_def, Complex.conj_mul', Complex.ofReal_pow]
    simp only [e] at h2
    exact_mod_cast h2
  have hμ0 : 0 ≤ μ := (norm_nonneg _).trans (hμ l l)
  calc (1 : ℝ) = ∑ k, ‖M k l‖ ^ 2 := h3.symm
    _ ≤ ∑ _k : ι, μ ^ 2 := Finset.sum_le_sum fun k _ =>
        pow_le_pow_left₀ (norm_nonneg _) (hμ k l) 2
    _ = Fintype.card ι * μ ^ 2 := by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]

/-- **S39, separation.** If `x + Mz = x' + Mz'` with `‖x‖₀ + ‖z‖₀ < 1/μ` and
`‖x'‖₀ + ‖z'‖₀ < 1/μ`, then `x = x'` and `z = z'`. -/
theorem separation_matrix [DecidableEq ι] (M : Matrix ι ι ℂ) (hM : IsUnit M.det) {μ : ℝ}
    (hμ : ∀ k l, ‖M k l‖ ≤ μ) (hμi : ∀ k l, ‖M⁻¹ k l‖ ≤ μ) {x x' z z' : ι → ℂ}
    (heq : x + M *ᵥ z = x' + M *ᵥ z') (h1 : (l0 x + l0 z : ℝ) < 1 / μ)
    (h2 : (l0 x' + l0 z' : ℝ) < 1 / μ) : x = x' ∧ z = z' := by
  have hzz : z = z' := by
    by_contra hne
    have hw : z' - z ≠ 0 := sub_ne_zero.2 (Ne.symm hne)
    have hMw : M *ᵥ (z' - z) = x - x' := by
      rw [mulVec_sub]
      linear_combination heq.symm
    have hb := (uncertainty_matrix M hM hμ hμi hw).2
    rw [hMw] at hb
    have s1 := l0_sub_le x x'
    have s2 := l0_sub_le z' z
    have s1' : (l0 (x - x') : ℝ) ≤ l0 x + l0 x' := by exact_mod_cast s1
    have s2' : (l0 (z' - z) : ℝ) ≤ l0 z' + l0 z := by exact_mod_cast s2
    have e : (2 : ℝ) / μ = 1 / μ + 1 / μ := by ring
    linarith
  refine ⟨?_, hzz⟩
  rw [hzz] at heq
  exact add_right_cancel heq

/-! ### The Fourier pair -/

section Fourier

variable {N : ℕ} [NeZero N]

theorem norm_stdAddChar (j : ZMod N) : ‖(ZMod.stdAddChar j : ℂ)‖ = 1 := by
  rw [ZMod.stdAddChar_apply]
  exact Circle.norm_coe _

/-- **S39, the Fourier pair.** For `x ≠ 0` on `ZMod N`, `‖x‖₀·‖𝓕x‖₀ ≥ N` and
`‖x‖₀ + ‖𝓕x‖₀ ≥ 2√N`. -/
theorem uncertainty_dft {x : ZMod N → ℂ} (hx : x ≠ 0) :
    (N : ℝ) ≤ l0 x * l0 (𝓕 x) ∧ 2 * √N ≤ l0 x + l0 (𝓕 x) := by
  have hN : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne N)
  have hcore := uncertainty_core (𝓕 x) x (fun k j => ZMod.stdAddChar (-(j * k)))
    (fun j k => (N : ℂ)⁻¹ * ZMod.stdAddChar (k * j)) zero_le_one (inv_nonneg.2 hN.le)
    (fun k j => (norm_stdAddChar _).le)
    (fun j k => by rw [norm_mul, norm_stdAddChar, mul_one, norm_inv, Complex.norm_natCast])
    (fun k => by rw [ZMod.dft_apply]; rfl)
    (fun j => by
      conv_lhs => rw [← LinearEquiv.symm_apply_apply ZMod.dft x]
      rw [ZMod.invDFT_apply, smul_eq_mul, Finset.mul_sum]
      exact Finset.sum_congr rfl fun k _ => by rw [smul_eq_mul, mul_assoc])
    hx
  have hprod : (N : ℝ) ≤ l0 x * l0 (𝓕 x) := by
    have := mul_le_mul_of_nonneg_left hcore hN.le
    field_simp at this
    linarith
  refine ⟨hprod, ?_⟩
  have hp : (0 : ℝ) ≤ l0 x := Nat.cast_nonneg _
  have hq : (0 : ℝ) ≤ l0 (𝓕 x) := Nat.cast_nonneg _
  have hs : √N ^ 2 = N := Real.sq_sqrt hN.le
  nlinarith [sq_nonneg ((l0 x : ℝ) - l0 (𝓕 x)), Real.sqrt_nonneg N,
    sq_nonneg ((l0 x : ℝ) + l0 (𝓕 x) - 2 * √N)]

/-- **S39, separation for the Fourier pair.** If `x + 𝓕z = x' + 𝓕z'` with `‖x‖₀ + ‖z‖₀ < √N` and
`‖x'‖₀ + ‖z'‖₀ < √N`, then `x = x'` and `z = z'`. -/
theorem separation_dft {x x' z z' : ZMod N → ℂ} (heq : x + 𝓕 z = x' + 𝓕 z')
    (h1 : (l0 x + l0 z : ℝ) < √N) (h2 : (l0 x' + l0 z' : ℝ) < √N) : x = x' ∧ z = z' := by
  have hzz : z = z' := by
    by_contra hne
    have hw : z' - z ≠ 0 := sub_ne_zero.2 (Ne.symm hne)
    have hFw : 𝓕 (z' - z) = x - x' := by
      rw [map_sub]
      linear_combination heq.symm
    have hb := (uncertainty_dft hw).2
    rw [hFw] at hb
    have s1' : (l0 (x - x') : ℝ) ≤ l0 x + l0 x' := by exact_mod_cast l0_sub_le x x'
    have s2' : (l0 (z' - z) : ℝ) ≤ l0 z' + l0 z := by exact_mod_cast l0_sub_le z' z
    linarith
  refine ⟨?_, hzz⟩
  rw [hzz] at heq
  exact add_right_cancel heq

end Fourier

/-! ### A real witness -/

/-- The `4×4` Hadamard matrix over two. -/
noncomputable def hadamardHalf : Matrix (Fin 4) (Fin 4) ℂ :=
  !![1 / 2, 1 / 2, 1 / 2, 1 / 2; 1 / 2, -1 / 2, 1 / 2, -1 / 2; 1 / 2, 1 / 2, -1 / 2, -1 / 2;
    1 / 2, -1 / 2, -1 / 2, 1 / 2]

theorem hadamardHalf_mul_self : hadamardHalf * hadamardHalf = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [hadamardHalf, mul_apply, Fin.sum_univ_four, one_apply] <;> norm_num

/-- **S39, a real witness.** `H/2` has `μ = 1/2` for itself and its inverse, and
`z = (1, 1, 0, 0)` maps to `(1, 0, 1, 0)`, where the product bound `1 ≤ μ²·2·2` is an equality. -/
theorem hadamard_witness :
    IsUnit hadamardHalf.det ∧ (∀ k l, ‖hadamardHalf k l‖ ≤ 1 / 2) ∧
      (∀ k l, ‖hadamardHalf⁻¹ k l‖ ≤ 1 / 2) ∧
      hadamardHalf *ᵥ ![1, 1, 0, 0] = ![1, 0, 1, 0] ∧
      l0 (hadamardHalf *ᵥ ![1, 1, 0, 0]) = 2 ∧ l0 (![1, 1, 0, 0] : Fin 4 → ℂ) = 2 ∧
      (1 / 2 : ℝ) ^ 2 * 2 * 2 = 1 := by
  have hinv : hadamardHalf⁻¹ = hadamardHalf := inv_eq_right_inv hadamardHalf_mul_self
  have hent : ∀ k l, ‖hadamardHalf k l‖ ≤ 1 / 2 := by
    intro k l
    fin_cases k <;> fin_cases l <;> simp [hadamardHalf]
  have hmul : hadamardHalf *ᵥ ![1, 1, 0, 0] = ![1, 0, 1, 0] := by
    ext i
    fin_cases i <;> simp [hadamardHalf, mulVec, dotProduct, Fin.sum_univ_four] <;> norm_num
  refine ⟨isUnit_det_of_right_inverse hadamardHalf_mul_self, hent, by rw [hinv]; exact hent,
    hmul, ?_, ?_, by norm_num⟩
  · rw [hmul, l0]
    have : (Finset.univ.filter fun i : Fin 4 => (![1, 0, 1, 0] : Fin 4 → ℂ) i ≠ 0) = {0, 2} := by
      ext i
      fin_cases i <;> simp
    rw [this]
    rfl
  · rw [l0]
    have : (Finset.univ.filter fun i : Fin 4 => (![1, 1, 0, 0] : Fin 4 → ℂ) i ≠ 0) = {0, 1} := by
      ext i
      fin_cases i <;> simp
    rw [this]
    rfl

#print axioms uncertainty_core
#print axioms uncertainty_matrix
#print axioms unitary_meets
#print axioms unitary_entry_bound
#print axioms separation_matrix
#print axioms uncertainty_dft
#print axioms separation_dft
#print axioms hadamard_witness

end TimeFrequency.Uncertainty
