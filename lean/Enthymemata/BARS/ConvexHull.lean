import Mathlib.Analysis.SpecialFunctions.Bernstein
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith

/-!
# The convex-hull bound (S50)

Statement S50 of `issues/lean/free-knot-spline-statements-brief.md` (A6 is an instance).

* `weighted_sum_mem_Icc`, `weighted_sum_between`, `abs_weighted_sum_le`: nonnegative weights that
  sum to one keep `Σ wᵢcᵢ` between the least and the greatest `cᵢ`, and `|Σ wᵢcᵢ| ≤ max |cᵢ|`.
* `bernsteinForm_mem_Icc`, `bernsteinForm₂_mem_Icc`: on the unit interval the Bernstein
  polynomials of one degree are such weights (`bernstein_nonneg`, `bernstein.probability`), and
  so are the products of two such families on the unit square. A polynomial in Bernstein form
  lies between its least and its greatest coefficient on the cell.
* `bernsteinForm_ne_zero`, `bernsteinForm₂_ne_zero`, `no_zero_on_cell`: coefficients all of one
  strict sign exclude a zero from the cell.
* `not_isMaxOn_of_le_lt`, `no_global_max_on_cell`: a cell whose greatest coefficient lies below a
  value taken elsewhere holds no global maximiser.

A cell `[c, d]` is read through `t ↦ c + (d − c)·t` from the unit interval. The B-spline instance
of the absolute-value bound, which turns a coefficient band into a sup-norm band, waits for the
bridge.
-/

open Finset Set
open scoped unitInterval

namespace BARS

/-! ### Weights -/

/-- **S50a.** Nonnegative weights summing to one keep `Σ wᵢcᵢ` in any interval that holds every
`cᵢ`. -/
theorem weighted_sum_mem_Icc {ι : Type*} (s : Finset ι) (w c : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hsum : ∑ i ∈ s, w i = 1) {L U : ℝ} (hL : ∀ i ∈ s, L ≤ c i) (hU : ∀ i ∈ s, c i ≤ U) :
    L ≤ ∑ i ∈ s, w i * c i ∧ ∑ i ∈ s, w i * c i ≤ U := by
  constructor
  · calc L = ∑ i ∈ s, w i * L := by rw [← sum_mul, hsum, one_mul]
      _ ≤ ∑ i ∈ s, w i * c i :=
        sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hL i hi) (hw i hi)
  · calc ∑ i ∈ s, w i * c i ≤ ∑ i ∈ s, w i * U :=
        sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hU i hi) (hw i hi)
      _ = U := by rw [← sum_mul, hsum, one_mul]

/-- **S50a.** Between the least and the greatest value. -/
theorem weighted_sum_between {ι : Type*} (s : Finset ι) (hs : s.Nonempty) (w c : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hsum : ∑ i ∈ s, w i = 1) :
    s.inf' hs c ≤ ∑ i ∈ s, w i * c i ∧ ∑ i ∈ s, w i * c i ≤ s.sup' hs c :=
  weighted_sum_mem_Icc s w c hw hsum (fun _ hi => inf'_le _ hi) (fun _ hi => le_sup' _ hi)

/-- **S50a**, the absolute-value form: `|Σ wᵢcᵢ| ≤ M` when every `|cᵢ| ≤ M`. -/
theorem abs_weighted_sum_le {ι : Type*} (s : Finset ι) (w c : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hsum : ∑ i ∈ s, w i = 1) {M : ℝ} (hM : ∀ i ∈ s, |c i| ≤ M) :
    |∑ i ∈ s, w i * c i| ≤ M := by
  have h := weighted_sum_mem_Icc s w c hw hsum (L := -M) (U := M)
    (fun i hi => neg_le_of_abs_le (hM i hi)) (fun i hi => le_of_abs_le (hM i hi))
  exact abs_le.2 h

/-! ### Bernstein form on the unit cell -/

/-- A polynomial in Bernstein form of degree `n` on the unit interval. -/
noncomputable def bernsteinForm (n : ℕ) (β : Fin (n + 1) → ℝ) (x : I) : ℝ :=
  ∑ k : Fin (n + 1), bernstein n k x * β k

/-- A tensor-product Bernstein form of degrees `n` and `m` on the unit square. -/
noncomputable def bernsteinForm₂ (n m : ℕ) (β : Fin (n + 1) → Fin (m + 1) → ℝ) (x y : I) : ℝ :=
  ∑ p : Fin (n + 1) × Fin (m + 1), (bernstein n p.1 x * bernstein m p.2 y) * β p.1 p.2

theorem bernstein_weights_sum₂ (n m : ℕ) (x y : I) :
    ∑ p : Fin (n + 1) × Fin (m + 1), bernstein n p.1 x * bernstein m p.2 y = 1 := by
  calc ∑ p : Fin (n + 1) × Fin (m + 1), bernstein n p.1 x * bernstein m p.2 y
      = ∑ k : Fin (n + 1), ∑ l : Fin (m + 1), bernstein n k x * bernstein m l y :=
        Fintype.sum_prod_type _
    _ = (∑ k : Fin (n + 1), bernstein n k x) * ∑ l : Fin (m + 1), bernstein m l y :=
        (Fintype.sum_mul_sum _ _).symm
    _ = 1 := by rw [bernstein.probability, bernstein.probability, one_mul]

/-- **S50b.** A Bernstein form lies in any interval that holds its coefficients. -/
theorem bernsteinForm_mem_Icc (n : ℕ) (β : Fin (n + 1) → ℝ) (x : I) {L U : ℝ}
    (hL : ∀ k, L ≤ β k) (hU : ∀ k, β k ≤ U) :
    L ≤ bernsteinForm n β x ∧ bernsteinForm n β x ≤ U :=
  weighted_sum_mem_Icc univ (fun k : Fin (n + 1) => bernstein n k x) β
    (fun _ _ => bernstein_nonneg) (bernstein.probability n x) (fun k _ => hL k) (fun k _ => hU k)

/-- **S50b** on the square. -/
theorem bernsteinForm₂_mem_Icc (n m : ℕ) (β : Fin (n + 1) → Fin (m + 1) → ℝ) (x y : I)
    {L U : ℝ} (hL : ∀ k l, L ≤ β k l) (hU : ∀ k l, β k l ≤ U) :
    L ≤ bernsteinForm₂ n m β x y ∧ bernsteinForm₂ n m β x y ≤ U :=
  weighted_sum_mem_Icc univ (fun p : Fin (n + 1) × Fin (m + 1) => bernstein n p.1 x *
      bernstein m p.2 y) (fun p => β p.1 p.2)
    (fun _ _ => mul_nonneg bernstein_nonneg bernstein_nonneg) (bernstein_weights_sum₂ n m x y)
    (fun p _ => hL p.1 p.2) (fun p _ => hU p.1 p.2)

/-- **S50b**, the absolute-value form: `|f| ≤ max |β|` on the cell. -/
theorem abs_bernsteinForm_le (n : ℕ) (β : Fin (n + 1) → ℝ) (x : I) {M : ℝ}
    (hM : ∀ k, |β k| ≤ M) : |bernsteinForm n β x| ≤ M :=
  abs_weighted_sum_le univ (fun k : Fin (n + 1) => bernstein n k x) β
    (fun _ _ => bernstein_nonneg) (bernstein.probability n x) (fun k _ => hM k)

/-! ### Exclusion -/

/-- **S50c.** Coefficients all positive, or all negative, leave no zero on the cell. -/
theorem bernsteinForm_ne_zero (n : ℕ) (β : Fin (n + 1) → ℝ)
    (hβ : (∀ k, 0 < β k) ∨ ∀ k, β k < 0) (x : I) : bernsteinForm n β x ≠ 0 := by
  have hb := bernsteinForm_mem_Icc n β x (L := univ.inf' univ_nonempty β)
    (U := univ.sup' univ_nonempty β) (fun k => inf'_le _ (mem_univ k))
    (fun k => le_sup' _ (mem_univ k))
  rcases hβ with h | h
  · have : 0 < univ.inf' univ_nonempty β := (lt_inf'_iff _).2 fun k _ => h k
    linarith [hb.1]
  · have : univ.sup' univ_nonempty β < 0 := (sup'_lt_iff _).2 fun k _ => h k
    linarith [hb.2]

/-- **S50c** on the square. -/
theorem bernsteinForm₂_ne_zero (n m : ℕ) (β : Fin (n + 1) → Fin (m + 1) → ℝ)
    (hβ : (∀ k l, 0 < β k l) ∨ ∀ k l, β k l < 0) (x y : I) : bernsteinForm₂ n m β x y ≠ 0 := by
  set c : Fin (n + 1) × Fin (m + 1) → ℝ := fun p => β p.1 p.2
  have hb := bernsteinForm₂_mem_Icc n m β x y (L := univ.inf' univ_nonempty c)
    (U := univ.sup' univ_nonempty c) (fun k l => inf'_le c (mem_univ (k, l)))
    (fun k l => le_sup' c (mem_univ (k, l)))
  rcases hβ with h | h
  · have : 0 < univ.inf' univ_nonempty c := (lt_inf'_iff _).2 fun p _ => h p.1 p.2
    linarith [hb.1]
  · have : univ.sup' univ_nonempty c < 0 := (sup'_lt_iff _).2 fun p _ => h p.1 p.2
    linarith [hb.2]

/-- The point of the unit interval that `t ↦ c + (d − c)·t` sends to `x ∈ [c, d]`. -/
noncomputable def cellParam {c d x : ℝ} (hcd : c < d) (hx : x ∈ Icc c d) : I :=
  ⟨(x - c) / (d - c), div_nonneg (by linarith [hx.1]) (by linarith),
    (div_le_one (by linarith)).2 (by linarith [hx.2])⟩

theorem cellParam_spec {c d x : ℝ} (hcd : c < d) (hx : x ∈ Icc c d) :
    c + (d - c) * (cellParam hcd hx : ℝ) = x := by
  have hne : d - c ≠ 0 := (sub_pos.2 hcd).ne'
  change c + (d - c) * ((x - c) / (d - c)) = x
  rw [mul_div_cancel₀ _ hne]
  ring

/-- **S50c** on a cell `[c, d]`: if `f` is the Bernstein form of `β` in the cell's coordinate and
the coefficients share a strict sign, `f` has no zero on the cell. -/
theorem no_zero_on_cell {f : ℝ → ℝ} {c d : ℝ} (hcd : c < d) (n : ℕ) (β : Fin (n + 1) → ℝ)
    (hf : ∀ t : I, f (c + (d - c) * t) = bernsteinForm n β t)
    (hβ : (∀ k, 0 < β k) ∨ ∀ k, β k < 0) : ∀ x ∈ Icc c d, f x ≠ 0 := by
  intro x hx
  rw [← cellParam_spec hcd hx, hf]
  exact bernsteinForm_ne_zero n β hβ _

/-- A set whose values all lie below a value taken elsewhere in `D` holds no maximiser on `D`. -/
theorem not_isMaxOn_of_le_lt {α : Type*} {f : α → ℝ} {D C : Set α} {U : ℝ} {y₀ : α}
    (hC : ∀ x ∈ C, f x ≤ U) (hy₀ : y₀ ∈ D) (hU : U < f y₀) : ∀ x ∈ C, ¬ IsMaxOn f D x := by
  intro x hx hmax
  have := hmax hy₀
  have := hC x hx
  simp only [Set.mem_setOf_eq] at *
  linarith

/-- **S50c.** If the greatest coefficient of `f` on the cell `[c, d]` is below a value `f` takes
at some `y₀ ∈ D`, no point of the cell maximises `f` on `D`. -/
theorem no_global_max_on_cell {f : ℝ → ℝ} {c d : ℝ} (hcd : c < d) (n : ℕ)
    (β : Fin (n + 1) → ℝ) (hf : ∀ t : I, f (c + (d - c) * t) = bernsteinForm n β t)
    {D : Set ℝ} {y₀ : ℝ} (hy₀ : y₀ ∈ D) (hlt : univ.sup' univ_nonempty β < f y₀) :
    ∀ x ∈ Icc c d, ¬ IsMaxOn f D x := by
  refine not_isMaxOn_of_le_lt (fun x hx => ?_) hy₀ hlt
  rw [← cellParam_spec hcd hx, hf]
  exact (bernsteinForm_mem_Icc n β _ (L := univ.inf' univ_nonempty β)
    (fun k => inf'_le _ (mem_univ k)) (fun k => le_sup' _ (mem_univ k))).2

/-! ### Witnesses -/

/-- The degree-2 Bernstein form with coefficients `1, 3, 2` lies in `[1, 3]` and has no zero. -/
example (x : I) : (1 ≤ bernsteinForm 2 ![1, 3, 2] x ∧ bernsteinForm 2 ![1, 3, 2] x ≤ 3) ∧
    bernsteinForm 2 ![1, 3, 2] x ≠ 0 := by
  refine ⟨bernsteinForm_mem_Icc 2 _ x (fun k => ?_) (fun k => ?_),
    bernsteinForm_ne_zero 2 _ (Or.inl fun k => ?_) x⟩ <;> fin_cases k <;> norm_num

/-- On the square, coefficients all `−1` or `−2` exclude a zero. -/
example (x y : I) : bernsteinForm₂ 1 1 ![![-1, -2], ![-2, -1]] x y ≠ 0 :=
  bernsteinForm₂_ne_zero 1 1 _ (Or.inr fun k l => by fin_cases k <;> fin_cases l <;> norm_num) x y

/-- A cell whose coefficients stay below `1` holds no maximiser of a curve that reaches `2`
elsewhere: `f = id` on `D = [0, 2]`, read on the cell `[0, 1/2]` with coefficients `0, 1/2`. -/
example : ∀ x ∈ Icc (0 : ℝ) (1 / 2), ¬ IsMaxOn id (Icc 0 2) x := by
  refine no_global_max_on_cell (f := id) (by norm_num) 1 ![0, 1 / 2] (fun t => ?_)
    (y₀ := 2) (by norm_num) ?_
  · simp [bernsteinForm, Fin.sum_univ_two, bernstein, bernsteinPolynomial]
    ring
  · exact (sup'_lt_iff _).2 fun k _ => by fin_cases k <;> norm_num

end BARS
