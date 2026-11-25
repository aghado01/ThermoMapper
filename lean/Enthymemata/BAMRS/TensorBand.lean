import Enthymemata.Spline.BasisPremise

/-!
# The tensor premise and the surface band (S86a)

Statement S86a of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`: if two
families `B` and `C` meet `Spline.BasisPremise` on their windows, the products `Bⱼ(x)·Cₗ(y)` are
nonnegative and sum to one on the box (`tensor_nonneg`, `tensor_sum_one`), so coefficients within
`ε` give surfaces within `ε` on the box (`band_le₂`), `band_le` in two variables (S50a).
-/

open Set Finset

namespace BAMRS

variable {ι κ : Type*} [Fintype ι] [Fintype κ] {B : ι → ℝ → ℝ} {C : κ → ℝ → ℝ}
  {lox hix loy hiy : ℝ} {kx ky : Finset ℝ} {dx dy : ℕ}

/-- **S86a.** The tensor products are nonnegative on the box. -/
theorem tensor_nonneg (hB : Spline.BasisPremise B lox hix kx dx)
    (hC : Spline.BasisPremise C loy hiy ky dy) (j : ι) (l : κ) {x y : ℝ} (hx : x ∈ Icc lox hix)
    (hy : y ∈ Icc loy hiy) : 0 ≤ B j x * C l y :=
  mul_nonneg (hB.nonneg j x hx) (hC.nonneg l y hy)

/-- **S86a.** The tensor products sum to one on the box. -/
theorem tensor_sum_one (hB : Spline.BasisPremise B lox hix kx dx)
    (hC : Spline.BasisPremise C loy hiy ky dy) {x y : ℝ} (hx : x ∈ Icc lox hix)
    (hy : y ∈ Icc loy hiy) : ∑ jl : ι × κ, B jl.1 x * C jl.2 y = 1 := by
  rw [Fintype.sum_prod_type]
  simp only [← Finset.mul_sum]
  rw [← Finset.sum_mul, hB.sum_one x hx, hC.sum_one y hy, one_mul]

/-- **S86a, the surface band.** Coefficients within `ε` of each other give tensor surfaces within
`ε` of each other on the box. -/
theorem band_le₂ (hB : Spline.BasisPremise B lox hix kx dx)
    (hC : Spline.BasisPremise C loy hiy ky dy) (β γ : ι → κ → ℝ) {ε : ℝ}
    (hε : ∀ j l, |β j l - γ j l| ≤ ε) :
    ∀ x ∈ Icc lox hix, ∀ y ∈ Icc loy hiy,
      |∑ j, ∑ l, β j l * (B j x * C l y) - ∑ j, ∑ l, γ j l * (B j x * C l y)| ≤ ε := by
  intro x hx y hy
  rw [← Fintype.sum_prod_type' (f := fun j l => β j l * (B j x * C l y)),
    ← Fintype.sum_prod_type' (f := fun j l => γ j l * (B j x * C l y)), ← Finset.sum_sub_distrib]
  have : ∑ jl : ι × κ, (β jl.1 jl.2 * (B jl.1 x * C jl.2 y) - γ jl.1 jl.2 * (B jl.1 x * C jl.2 y)) =
      ∑ jl : ι × κ, B jl.1 x * C jl.2 y * (β jl.1 jl.2 - γ jl.1 jl.2) :=
    Finset.sum_congr rfl fun jl _ => by ring
  rw [this]
  exact BARS.abs_weighted_sum_le univ (fun jl : ι × κ => B jl.1 x * C jl.2 y)
    (fun jl : ι × κ => β jl.1 jl.2 - γ jl.1 jl.2) (fun jl _ => tensor_nonneg hB hC jl.1 jl.2 hx hy)
    (tensor_sum_one hB hC hx hy) fun jl _ => hε jl.1 jl.2

end BAMRS
