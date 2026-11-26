import Enthymemata.ReversibleJump.TargetForm
import Lemmas.BassGaussianResponse

/-!
# E2's marginal at the unit-information prior (S121)

Statement S121 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`. With `G = ZᵀZ`
invertible, `β` Gaussian with covariance `m·σ²·G⁻¹` and `ε` with covariance `σ²·I`, independent and
centred: `y = Zβ + ε` is Gaussian with covariance `σ²·(I + m·H)`, `H = Z·G⁻¹·Zᵀ`. `H` is a symmetric
projection of trace `p`, so the inverse and determinant are explicit and the quadratic form of the
inverse is E2's scale. This is the content of the Gaussian integral behind the marginal, without
the integral.

* `unitInfo_law` (S121a).
* `hatMat`, `hatMat_symm`, `hatMat_idem`, `hatMat_trace`, `unitInfo_inverse`, `unitInfo_det`,
  `unitInfo_quadratic` (S121b).
* `unitInfo_witness`: one column and two sites, `H = ½·𝟙𝟙ᵀ`, the determinant `m + 1` and the
  inverse written out.

S121c, the density, is left: Mathlib defines `multivariateGaussian` but holds no density for it.
-/

open Matrix MeasureTheory ProbabilityTheory

namespace ReversibleJump

section Algebra

variable {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq ι] [DecidableEq κ]

/-- **The hat matrix** `H = Z·(ZᵀZ)⁻¹·Zᵀ`. -/
noncomputable def hatMat (Z : Matrix ι κ ℝ) : Matrix ι ι ℝ := Z * (Zᵀ * Z)⁻¹ * Zᵀ

omit [DecidableEq ι] in
/-- **S121b.** `H` is symmetric. -/
theorem hatMat_symm (Z : Matrix ι κ ℝ) : (hatMat Z)ᵀ = hatMat Z := by
  unfold hatMat
  rw [transpose_mul, transpose_mul, transpose_transpose, transpose_nonsing_inv, transpose_mul,
    transpose_transpose, Matrix.mul_assoc]

omit [DecidableEq ι] in
/-- **S121b.** `H` is a projection. -/
theorem hatMat_idem (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) :
    hatMat Z * hatMat Z = hatMat Z := by
  unfold hatMat
  calc Z * (Zᵀ * Z)⁻¹ * Zᵀ * (Z * (Zᵀ * Z)⁻¹ * Zᵀ) =
        Z * ((Zᵀ * Z)⁻¹ * (Zᵀ * Z)) * (Zᵀ * Z)⁻¹ * Zᵀ := by simp only [Matrix.mul_assoc]
    _ = Z * (Zᵀ * Z)⁻¹ * Zᵀ := by rw [nonsing_inv_mul _ hG, Matrix.mul_one]

omit [DecidableEq ι] in
/-- **S121b.** `H` has trace `p`, the number of columns. -/
theorem hatMat_trace (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) :
    (hatMat Z).trace = Fintype.card κ := by
  unfold hatMat
  rw [Matrix.mul_assoc, Matrix.trace_mul_comm, Matrix.mul_assoc, nonsing_inv_mul _ hG,
    Matrix.trace_one]

/-- **S121b, the inverse.** `(I + m·H)·(I − (m/(m + 1))·H) = I`. -/
theorem unitInfo_inverse (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) {m : ℝ} (hm : m + 1 ≠ 0) :
    (1 + m • hatMat Z) * (1 - (m / (m + 1)) • hatMat Z) = 1 := by
  have hH := hatMat_idem Z hG
  have hc : m - m / (m + 1) - m * (m / (m + 1)) = 0 := by field_simp; ring
  calc (1 + m • hatMat Z) * (1 - (m / (m + 1)) • hatMat Z) =
        1 + (m - m / (m + 1) - m * (m / (m + 1))) • hatMat Z := by
        simp only [add_mul, mul_sub, Matrix.one_mul, Matrix.mul_one, smul_mul_smul_comm, hH]
        module
    _ = 1 := by rw [hc, zero_smul, add_zero]

/-- **S121b, the determinant.** `det(I + m·H) = (m + 1)ᵖ`, by Sylvester's identity. -/
theorem unitInfo_det (Z : Matrix ι κ ℝ) (hG : IsUnit (Zᵀ * Z).det) (m : ℝ) :
    (1 + m • hatMat Z).det = (m + 1) ^ Fintype.card κ := by
  have e : m • hatMat Z = (m • Z) * ((Zᵀ * Z)⁻¹ * Zᵀ) := by
    unfold hatMat
    rw [Matrix.smul_mul, Matrix.mul_assoc]
  rw [e, Matrix.det_one_add_mul_comm, Matrix.mul_smul, Matrix.mul_assoc, nonsing_inv_mul _ hG,
    show (1 : Matrix κ κ ℝ) + m • 1 = (m + 1) • (1 : Matrix κ κ ℝ) by
      rw [add_smul, one_smul, add_comm],
    Matrix.det_smul, Matrix.det_one, mul_one]

/-- **S121b, the quadratic form.** `yᵀ(I − (m/(m + 1))·H)y = yᵀy − (m/(m + 1))·bᵀG⁻¹b` with
`b = Zᵀy`: E2's scale, which `unitInfo_scale_eq` rewrites further. -/
theorem unitInfo_quadratic (Z : Matrix ι κ ℝ) (y : ι → ℝ) (m : ℝ) :
    y ⬝ᵥ ((1 - (m / (m + 1)) • hatMat Z) *ᵥ y) =
      y ⬝ᵥ y - m / (m + 1) * ((Zᵀ *ᵥ y) ⬝ᵥ ((Zᵀ * Z)⁻¹ *ᵥ (Zᵀ *ᵥ y))) := by
  rw [Matrix.sub_mulVec, Matrix.one_mulVec, dotProduct_sub, Matrix.smul_mulVec,
    dotProduct_smul, smul_eq_mul]
  congr 2
  unfold hatMat
  rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, dotProduct_comm, mulVec_dotProduct_eq,
    dotProduct_comm]

end Algebra

/-! ### S121a: the law -/

section Law

variable {ι κ Ω : Type*} [Fintype ι] [Fintype κ] [DecidableEq ι] [DecidableEq κ]
  [MeasurableSpace Ω] {μ : Measure Ω} {β : Ω → κ → ℝ} {ε : Ω → ι → ℝ}

/-- **S121a.** With `β` and `ε` Gaussian, independent and centred, `β` of covariance `m·σ²·G⁻¹` and
`ε` of covariance `σ²·I`: `y = Zβ + ε` is Gaussian, centred, of covariance `σ²·(I + m·H)`. -/
theorem unitInfo_law (Z : Matrix ι κ ℝ) (σ2 m : ℝ) (hβ : HasGaussianLaw β μ)
    (hε : HasGaussianLaw ε μ) (hind : IndepFun β ε μ) (mβ : ∫ ω, β ω ∂μ = 0)
    (mε : ∫ ω, ε ω ∂μ = 0)
    (cβ : ∀ a b, cov[fun ω ↦ β ω a, fun ω ↦ β ω b; μ] = ((m * σ2) • (Zᵀ * Z)⁻¹) a b)
    (cε : ∀ i j, cov[fun ω ↦ ε ω i, fun ω ↦ ε ω j; μ] = (σ2 • (1 : Matrix ι ι ℝ)) i j) :
    HasGaussianLaw (fun ω ↦ Z *ᵥ β ω + ε ω) μ ∧ (∫ ω, Z *ᵥ β ω + ε ω ∂μ) = 0 ∧
      ∀ i j, cov[fun ω ↦ (Z *ᵥ β ω + ε ω) i, fun ω ↦ (Z *ᵥ β ω + ε ω) j; μ] =
        (σ2 • (1 + m • hatMat Z)) i j := by
  obtain ⟨h1, h2, h3⟩ := BASS.gaussian_marginal_response Z 1 σ2 m⁻¹ hβ hε hind mβ mε
    (fun a b => by rw [inv_inv, inv_one, Matrix.mul_one, mul_comm]; exact cβ a b) cε
  refine ⟨h1, h2, fun i j => ?_⟩
  rw [h3 i j, inv_inv, inv_one, Matrix.mul_one]
  rfl

end Law

/-! ### The witness -/

/-- **S121's witness.** One column and two sites, `Z = (1, 1)ᵀ`: `G = 2`, `H = ½·𝟙𝟙ᵀ`,
`det(I + m·H) = m + 1`, and the inverse `I − (m/(m + 1))·H` has diagonal `(m + 2)/(2(m + 1))` and
off-diagonal `−m/(2(m + 1))`. -/
theorem unitInfo_witness {m : ℝ} (hm : m + 1 ≠ 0) :
    hatMat (fun _ _ => 1 : Matrix (Fin 2) (Fin 1) ℝ) = (fun _ _ => 1 / 2) ∧
      (1 + m • hatMat (fun _ _ => 1 : Matrix (Fin 2) (Fin 1) ℝ)).det = m + 1 ∧
      (1 + m • hatMat (fun _ _ => 1 : Matrix (Fin 2) (Fin 1) ℝ)) *
          (Matrix.of fun i j : Fin 2 =>
            if i = j then (m + 2) / (2 * (m + 1)) else -m / (2 * (m + 1))) = 1 := by
  set Z : Matrix (Fin 2) (Fin 1) ℝ := fun _ _ => 1 with hZ
  have hG : Zᵀ * Z = (fun _ _ => 2 : Matrix (Fin 1) (Fin 1) ℝ) := by
    ext i j
    simp [hZ, Matrix.mul_apply]
  have hGi : (Zᵀ * Z)⁻¹ = (fun _ _ => 1 / 2 : Matrix (Fin 1) (Fin 1) ℝ) := by
    rw [hG]
    refine Matrix.inv_eq_left_inv ?_
    ext i j
    fin_cases i; fin_cases j
    simp [Matrix.mul_apply]
  have hGu : IsUnit (Zᵀ * Z).det := by
    rw [hG, Matrix.det_unique]
    norm_num
  have hH : hatMat Z = (fun _ _ => 1 / 2) := by
    unfold hatMat
    rw [hGi]
    ext i j
    simp [hZ, Matrix.mul_apply]
  refine ⟨hH, by rw [unitInfo_det Z hGu m, Fintype.card_fin, pow_one], ?_⟩
  have hinv := unitInfo_inverse Z hGu hm
  convert hinv using 2
  rw [hH]
  ext i j
  fin_cases i <;> fin_cases j <;> simp <;> field_simp <;> ring

end ReversibleJump
