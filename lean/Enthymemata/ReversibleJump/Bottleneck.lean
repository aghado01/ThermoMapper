import Enthymemata.ReversibleJump.DirichletForm

/-!
# A bottleneck bounds every Poincaré constant (S104)

Statement S104 of `issues/lean/dirichlet-form-and-poincare-statements-brief.md`, after Levin and
Peres, Theorem 13.10, the upper half. Two regions joined by little flow make every Poincaré
constant small, whatever the moves that carry the flow: the bound is on the target and the flow
between the regions alone.

* `cut`, `mass`, `ind`: `Q(S, T)`, `μ(S)` and the indicator `1_S`.
* `variance_ind`, `form_ind`, `form_ind_symm` (S104a): `Var_μ(1_S) = μ(S)·μ(Sᶜ)` and
  `ℰ_Q(1_S) = ½·(Q(S, Sᶜ) + Q(Sᶜ, S))`, which is `Q(S, Sᶜ)` for a symmetric flow.
* `Poincare.cut_le`, `Poincare.mass_le` (S104b): `c·μ(S)·μ(Sᶜ) ≤ Q(S, Sᶜ)`, and in the source's
  form `c·μ(S) ≤ 2·Q(S, Sᶜ)` when `μ(S) ≤ ½`.
* `twoKernel`, `twoLaw`, `two_poincare`, `bottleneck_witness`: the two-state kernel, for which
  `a + b` is a Poincaré constant with equality at every function, so (b) is attained at `{0}`.
-/

open Finset

namespace ReversibleJump

section Cut

variable {X : Type*} [Fintype X] [DecidableEq X] {Q : X → X → ℝ} {μ : X → ℝ} {c : ℝ}

/-- `Q(S, T) = Σ_{x∈S, y∈T} Q(x, y)`. -/
def cut (Q : X → X → ℝ) (S T : Finset X) : ℝ := ∑ x ∈ S, ∑ y ∈ T, Q x y

/-- `μ(S) = Σ_{x∈S} μ(x)`. -/
def mass (μ : X → ℝ) (S : Finset X) : ℝ := ∑ x ∈ S, μ x

/-- The indicator `1_S`. -/
def ind (S : Finset X) (x : X) : ℝ := if x ∈ S then 1 else 0

omit [Fintype X] in
theorem ind_mul_self (S : Finset X) (x : X) : ind S x * ind S x = ind S x := by
  unfold ind; split_ifs <;> norm_num

theorem sum_mul_ind (g : X → ℝ) (S : Finset X) : ∑ x, g x * ind S x = mass g S := by
  simp only [ind, mul_ite, mul_one, mul_zero, mass]
  rw [← sum_filter, filter_mem_eq_inter, univ_inter]

theorem mass_compl (hμ : ∑ x, μ x = 1) (S : Finset X) : mass μ Sᶜ = 1 - mass μ S := by
  rw [mass, mass, ← hμ, ← sum_add_sum_compl S μ]
  ring

theorem mean_ind (S : Finset X) : mean μ (ind S) = mass μ S := sum_mul_ind μ S

theorem wInner_ind (S : Finset X) : wInner μ (ind S) (ind S) = mass μ S := by
  rw [wInner, ← sum_mul_ind]
  exact sum_congr rfl fun x _ => by rw [mul_assoc, ind_mul_self]

/-- **S104a, the variance.** `Var_μ(1_S) = μ(S)·μ(Sᶜ)`. -/
theorem variance_ind (hμ : ∑ x, μ x = 1) (S : Finset X) :
    variance μ (ind S) = mass μ S * mass μ Sᶜ := by
  rw [variance, wInner_ind, mean_ind, mass_compl hμ]
  ring

/-- **S104a, the form.** `ℰ_Q(1_S) = ½·(Q(S, Sᶜ) + Q(Sᶜ, S))`. -/
theorem form_ind (Q : X → X → ℝ) (S : Finset X) :
    dirichletForm Q (ind S) = (1 / 2) * (cut Q S Sᶜ + cut Q Sᶜ S) := by
  have hrow : ∀ x, ∑ y, (ind S x - ind S y) ^ 2 * Q x y =
      if x ∈ S then ∑ y ∈ Sᶜ, Q x y else ∑ y ∈ S, Q x y := by
    intro x
    rw [← sum_add_sum_compl S]
    have hS : ∀ y ∈ S, (ind S x - ind S y) ^ 2 * Q x y = if x ∈ S then 0 else Q x y :=
      fun y hy => by by_cases hx : x ∈ S <;> simp [ind, hx, hy]
    have hSc : ∀ y ∈ Sᶜ, (ind S x - ind S y) ^ 2 * Q x y = if x ∈ S then Q x y else 0 :=
      fun y hy => by
        rw [mem_compl] at hy
        by_cases hx : x ∈ S <;> simp [ind, hx, hy]
    rw [sum_congr rfl hS, sum_congr rfl hSc]
    by_cases hx : x ∈ S <;> simp [hx]
  unfold dirichletForm cut
  congr 1
  simp only [hrow]
  rw [← sum_add_sum_compl S]
  congr 1
  · exact sum_congr rfl fun x hx => if_pos hx
  · exact sum_congr rfl fun x hx => if_neg (mem_compl.1 hx)

/-- A symmetric flow carries as much from `Sᶜ` to `S` as from `S` to `Sᶜ`. -/
theorem cut_compl_symm (hQ : ∀ x y, Q x y = Q y x) (S : Finset X) : cut Q Sᶜ S = cut Q S Sᶜ := by
  unfold cut
  rw [sum_comm]
  exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => hQ y x

/-- **S104a, a symmetric flow.** `ℰ_Q(1_S) = Q(S, Sᶜ)`. -/
theorem form_ind_symm (hQ : ∀ x y, Q x y = Q y x) (S : Finset X) :
    dirichletForm Q (ind S) = cut Q S Sᶜ := by
  rw [form_ind, cut_compl_symm hQ]
  ring

/-- **S104b** (Levin and Peres, Theorem 13.10, upper half). A Poincaré constant `c` of a symmetric
flow satisfies `c·μ(S)·μ(Sᶜ) ≤ Q(S, Sᶜ)` for every set `S`. -/
theorem Poincare.cut_le (hc : Poincare Q μ c) (hQ : ∀ x y, Q x y = Q y x) (hμ : ∑ x, μ x = 1)
    (S : Finset X) : c * (mass μ S * mass μ Sᶜ) ≤ cut Q S Sᶜ := by
  have := hc.2 (ind S)
  rwa [variance_ind hμ, form_ind_symm hQ] at this

/-- **S104b, the source's form.** When `μ(S) ≤ ½`, `c·μ(S) ≤ 2·Q(S, Sᶜ)`. -/
theorem Poincare.mass_le (hc : Poincare Q μ c) (hQ : ∀ x y, Q x y = Q y x)
    (hμ0 : ∀ x, 0 ≤ μ x) (hμ : ∑ x, μ x = 1) {S : Finset X} (hS : mass μ S ≤ 1 / 2) :
    c * mass μ S ≤ 2 * cut Q S Sᶜ := by
  have h1 := hc.cut_le hQ hμ S
  have hm : 0 ≤ mass μ S := sum_nonneg fun x _ => hμ0 x
  have hcomp : 1 / 2 ≤ mass μ Sᶜ := by rw [mass_compl hμ]; linarith
  have h2 : c * mass μ S * (1 / 2) ≤ c * mass μ S * mass μ Sᶜ :=
    mul_le_mul_of_nonneg_left hcomp (mul_nonneg hc.1 hm)
  rw [← mul_assoc] at h1
  linarith

end Cut

/-! ### The two-state kernel -/

section Two

/-- **The two-state kernel**: from `0` to `1` with probability `a`, from `1` to `0` with `b`. -/
def twoKernel (a b : ℝ) : Matrix (Fin 2) (Fin 2) ℝ := !![1 - a, a; b, 1 - b]

/-- Its target `(b, a)/(a + b)`. -/
noncomputable def twoLaw (a b : ℝ) : Fin 2 → ℝ := ![b / (a + b), a / (a + b)]

variable {a b : ℝ}

theorem twoKernel_stochastic : Stochastic (twoKernel a b) := fun x => by
  fin_cases x <;> simp [twoKernel]

theorem twoKernel_nonneg (ha : 0 ≤ a) (hb : 0 ≤ b) (ha1 : a ≤ 1) (hb1 : b ≤ 1) (x y : Fin 2) :
    0 ≤ twoKernel a b x y := by
  fin_cases x <;> fin_cases y <;> simp [twoKernel] <;> linarith

theorem twoLaw_reversible : Reversible (twoLaw a b) (twoKernel a b) := fun x y => by
  fin_cases x <;> fin_cases y <;> simp [twoLaw, twoKernel] <;> ring

theorem twoLaw_sum (hab : 0 < a + b) : ∑ x, twoLaw a b x = 1 := by
  simp [twoLaw, Fin.sum_univ_two]
  field_simp
  ring

theorem twoLaw_nonneg (ha : 0 ≤ a) (hb : 0 ≤ b) (x : Fin 2) : 0 ≤ twoLaw a b x := by
  fin_cases x
  · exact div_nonneg hb (add_nonneg ha hb)
  · exact div_nonneg ha (add_nonneg ha hb)

theorem two_variance (hab : 0 < a + b) (f : Fin 2 → ℝ) :
    variance (twoLaw a b) f = a * b / (a + b) ^ 2 * (f 0 - f 1) ^ 2 := by
  have h : a + b ≠ 0 := hab.ne'
  simp [variance, wInner, mean, twoLaw, Fin.sum_univ_two]
  field_simp
  ring

theorem two_form (hab : 0 < a + b) (f : Fin 2 → ℝ) :
    dirichletForm (flow (twoLaw a b) (twoKernel a b)) f = a * b / (a + b) * (f 0 - f 1) ^ 2 := by
  have h : a + b ≠ 0 := hab.ne'
  simp [dirichletForm, flow, twoLaw, twoKernel, Fin.sum_univ_two]
  field_simp
  ring

/-- For the two-state kernel, `(a + b)·Var(f) = ℰ(f)` at every `f`. -/
theorem two_poincare_eq (hab : 0 < a + b) (f : Fin 2 → ℝ) :
    (a + b) * variance (twoLaw a b) f = dirichletForm (flow (twoLaw a b) (twoKernel a b)) f := by
  have h : a + b ≠ 0 := hab.ne'
  rw [two_variance hab, two_form hab]
  field_simp

/-- `a + b` is a Poincaré constant of the two-state kernel. -/
theorem two_poincare (hab : 0 < a + b) :
    Poincare (flow (twoLaw a b) (twoKernel a b)) (twoLaw a b) (a + b) :=
  ⟨hab.le, fun f => (two_poincare_eq hab f).le⟩

/-- **S104's witness.** For `0 < a, b ≤ 1` the two-state kernel is stochastic with nonnegative
entries and reversible for `twoLaw a b`, `a + b` is a Poincaré constant, and (b) holds with
equality at `S = {0}`. -/
theorem bottleneck_witness (ha : 0 < a) (hb : 0 < b) (ha1 : a ≤ 1) (hb1 : b ≤ 1) :
    Stochastic (twoKernel a b) ∧ (∀ x y, 0 ≤ twoKernel a b x y) ∧
      Reversible (twoLaw a b) (twoKernel a b) ∧
      Poincare (flow (twoLaw a b) (twoKernel a b)) (twoLaw a b) (a + b) ∧
      (a + b) * (mass (twoLaw a b) {0} * mass (twoLaw a b) {0}ᶜ) =
        cut (flow (twoLaw a b) (twoKernel a b)) {0} {0}ᶜ := by
  have hab : 0 < a + b := by linarith
  refine ⟨twoKernel_stochastic, twoKernel_nonneg ha.le hb.le ha1 hb1, twoLaw_reversible,
    two_poincare hab, ?_⟩
  have := two_poincare_eq hab (ind {0})
  rwa [variance_ind (twoLaw_sum hab), form_ind_symm (flow_symm twoLaw_reversible)] at this

end Two

end ReversibleJump
