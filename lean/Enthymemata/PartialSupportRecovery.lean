import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Fintype.Fin
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Recovery with a partly known support (S33)

Vaswani and Lu, Modified-CS (IEEE TSP 58(9), 2010, Proposition 1), cited without proof in
Carmi 2014 §11.4.2. `A` is a real matrix with columns indexed by a finite type, `vsupp v` the
support of `v`, and `ColumnsIndependent A r` says that no nonzero `v` with `A·v = 0` has
`|supp v| ≤ r`. `x` has support `N`, `T` is any index set, `Δ = N \ T`, `Δe = T \ N`.

* `recovery_unique`, `recovery_isUniqueMin`: if every `|T| + 2|Δ|` columns are independent, every
  `β` with `A·β = A·x` and `|supp β \ T| ≤ |Δ|` equals `x`, so `x` is the unique minimizer of
  `|supp β \ T|` subject to `A·β = A·x`.
* `recovery_count`: `|T| + 2|Δ| = |N| + |Δ| + |Δe|`; it is at most `2|N|` exactly when
  `|Δ| + |Δe| ≤ |N|`, and with `T = ∅` it is `2|N|`.
* `recovery_tight`: for `k + 2d ≥ 1` and `e ≤ k`, a matrix with `k + 2d` columns, every `k + 2d − 1`
  of them independent, and `x`, `T` with `|T| = k`, `|Δ| = d`, `|Δe| = e`, admit `β ≠ x` with
  `A·β = A·x` and `|supp β \ T| = |Δ|`. The matrix has columns `e_1, …, e_{m−1}` and
  `−(e_1 + ⋯ + e_{m−1})`, whose kernel is spanned by the all-ones vector.
* `recovery_sequence`: solving the program at each step with `T` the previous solution's support
  returns every `x_t`, if each `A_t` has every `|N_t| + |N_t \ N_{t−1}| + |N_{t−1} \ N_t|` columns
  independent.
-/

open Finset Matrix

namespace SupportRecovery

variable {ι κ : Type*} [Fintype ι] [DecidableEq ι]

/-- The support of a vector. -/
noncomputable def vsupp (v : ι → ℝ) : Finset ι :=
  open Classical in univ.filter (fun i => v i ≠ 0)

omit [DecidableEq ι] in
theorem mem_vsupp {v : ι → ℝ} {i : ι} : i ∈ vsupp v ↔ v i ≠ 0 := by
  classical
  simp [vsupp]

/-- Every `r` columns of `A` are independent: no nonzero kernel vector has at most `r` nonzeros. -/
def ColumnsIndependent (A : Matrix κ ι ℝ) (r : ℕ) : Prop :=
  ∀ v : ι → ℝ, A *ᵥ v = 0 → (vsupp v).card ≤ r → v = 0

/-- **S33, uniqueness.** If every `|T| + 2|Δ|` columns are independent, every `β` with `A·β = A·x`
and `|supp β \ T| ≤ |Δ|` equals `x`. -/
theorem recovery_unique {A : Matrix κ ι ℝ} {x β : ι → ℝ} {T : Finset ι}
    (hA : ColumnsIndependent A (T.card + 2 * (vsupp x \ T).card)) (hβ : A *ᵥ β = A *ᵥ x)
    (hβT : (vsupp β \ T).card ≤ (vsupp x \ T).card) : β = x := by
  have hker : A *ᵥ (β - x) = 0 := by rw [mulVec_sub, hβ, sub_self]
  have hsub : vsupp (β - x) ⊆ T ∪ (vsupp β \ T) ∪ (vsupp x \ T) := by
    intro i hi
    rw [mem_vsupp, Pi.sub_apply] at hi
    simp only [mem_union, mem_sdiff, mem_vsupp]
    by_cases hT : i ∈ T
    · exact Or.inl (Or.inl hT)
    · by_cases hb : β i = 0
      · exact Or.inr ⟨fun hx => hi (by rw [hb, hx, sub_self]), hT⟩
      · exact Or.inl (Or.inr ⟨hb, hT⟩)
  have hcard : (vsupp (β - x)).card ≤ T.card + 2 * (vsupp x \ T).card := by
    calc (vsupp (β - x)).card ≤ (T ∪ (vsupp β \ T) ∪ (vsupp x \ T)).card := card_le_card hsub
      _ ≤ (T ∪ (vsupp β \ T)).card + (vsupp x \ T).card := card_union_le _ _
      _ ≤ T.card + (vsupp β \ T).card + (vsupp x \ T).card := by
          have := card_union_le T (vsupp β \ T)
          omega
      _ ≤ _ := by omega
  exact sub_eq_zero.1 (hA _ hker hcard)

/-- `β` solves the program: it fits the data and minimizes `|supp β \ T|` among all fits. -/
def IsProgramSolution (A : Matrix κ ι ℝ) (y : κ → ℝ) (T : Finset ι) (β : ι → ℝ) : Prop :=
  A *ᵥ β = y ∧ ∀ β' : ι → ℝ, A *ᵥ β' = y → (vsupp β \ T).card ≤ (vsupp β' \ T).card

/-- **S33.** `x` is the unique minimizer of `|supp β \ T|` subject to `A·β = A·x`. -/
theorem recovery_isUniqueMin {A : Matrix κ ι ℝ} {x : ι → ℝ} {T : Finset ι}
    (hA : ColumnsIndependent A (T.card + 2 * (vsupp x \ T).card)) :
    IsProgramSolution A (A *ᵥ x) T x ∧
      ∀ β, IsProgramSolution A (A *ᵥ x) T β → β = x := by
  refine ⟨⟨rfl, fun β' hβ' => ?_⟩, fun β hβ => recovery_unique hA hβ.1 (hβ.2 x rfl)⟩
  by_contra hlt
  push Not at hlt
  have := recovery_unique hA hβ' hlt.le
  subst this
  exact lt_irrefl _ hlt

omit [Fintype ι] in
/-- **S33, counting.** `|T| + 2|Δ| = |N| + |Δ| + |Δe|`; it is at most `2|N|` exactly when
`|Δ| + |Δe| ≤ |N|`; with `T = ∅` it is `2|N|`. -/
theorem recovery_count (N T : Finset ι) :
    T.card + 2 * (N \ T).card = N.card + (N \ T).card + (T \ N).card ∧
      (T.card + 2 * (N \ T).card ≤ 2 * N.card ↔ (N \ T).card + (T \ N).card ≤ N.card) ∧
      (∅ : Finset ι).card + 2 * (N \ ∅).card = 2 * N.card := by
  have h1 := card_sdiff_add_card_inter T N
  have h2 := card_sdiff_add_card_inter N T
  rw [inter_comm] at h2
  refine ⟨by omega, by omega, by simp⟩

/-! ### Tightness -/

/-- The witness matrix: column `j₀` is `−(e_1 + ⋯)`, every other column `j` is `e_j`. Rows are the
indices other than `j₀`. -/
def tightMatrix (j₀ : ι) : Matrix {j : ι // j ≠ j₀} ι ℝ :=
  fun r j => (if j = r.val then 1 else 0) - (if j = j₀ then 1 else 0)

theorem tightMatrix_mulVec (j₀ : ι) (v : ι → ℝ) (r : {j : ι // j ≠ j₀}) :
    (tightMatrix j₀ *ᵥ v) r = v r.val - v j₀ := by
  simp [tightMatrix, mulVec, dotProduct, sub_mul, sum_sub_distrib, ite_mul]

theorem tightMatrix_mulVec_eq_zero {j₀ : ι} {v : ι → ℝ} :
    tightMatrix j₀ *ᵥ v = 0 ↔ ∀ j, v j = v j₀ := by
  constructor
  · intro h j
    by_cases hj : j = j₀
    · rw [hj]
    · have := congrFun h ⟨j, hj⟩
      rw [tightMatrix_mulVec, Pi.zero_apply, sub_eq_zero] at this
      exact this
  · intro h
    funext r
    rw [tightMatrix_mulVec, Pi.zero_apply, h r.val, sub_self]

/-- Every `|ι| − 1` columns of the witness matrix are independent: its kernel vectors are
constant. -/
theorem tightMatrix_independent (j₀ : ι) :
    ColumnsIndependent (tightMatrix j₀) (Fintype.card ι - 1) := by
  intro v hv hcard
  rw [tightMatrix_mulVec_eq_zero] at hv
  by_contra hne
  have h0 : v j₀ ≠ 0 := fun h0 => hne (funext fun j => by rw [hv j, h0]; rfl)
  have hfull : vsupp v = univ := eq_univ_of_forall fun j => mem_vsupp.2 (by rw [hv j]; exact h0)
  rw [hfull, card_univ] at hcard
  have : 0 < Fintype.card ι := Fintype.card_pos_iff.2 ⟨j₀⟩
  omega

theorem card_filter_Ico_fin {m a b : ℕ} (hab : a ≤ b) (hbm : b ≤ m) :
    (univ.filter (fun i : Fin m => a ≤ (i : ℕ) ∧ (i : ℕ) < b)).card = b - a := by
  have h1 : univ.filter (fun i : Fin m => a ≤ (i : ℕ) ∧ (i : ℕ) < b) =
      univ.filter (fun i : Fin m => (i : ℕ) < b) \ univ.filter (fun i : Fin m => (i : ℕ) < a) := by
    ext i
    simp only [mem_filter, mem_univ, true_and, mem_sdiff]
    omega
  have hsub : univ.filter (fun i : Fin m => (i : ℕ) < a) ⊆
      univ.filter (fun i : Fin m => (i : ℕ) < b) := by
    intro i
    simp only [mem_filter, mem_univ, true_and]
    omega
  rw [h1, card_sdiff_of_subset hsub, Fin.card_filter_val_lt, Fin.card_filter_val_lt]
  omega

/-- **S33, tightness.** The count `|T| + 2|Δ|` cannot drop by one. -/
theorem recovery_tight (k d e : ℕ) (hm : 1 ≤ k + 2 * d) (he : e ≤ k) :
    ∃ (j₀ : Fin (k + 2 * d)) (x β : Fin (k + 2 * d) → ℝ) (T : Finset (Fin (k + 2 * d))),
      ColumnsIndependent (tightMatrix j₀) (k + 2 * d - 1) ∧
        T.card = k ∧ (vsupp x \ T).card = d ∧ (T \ vsupp x).card = e ∧
        β ≠ x ∧ tightMatrix j₀ *ᵥ β = tightMatrix j₀ *ᵥ x ∧
        (vsupp β \ T).card = (vsupp x \ T).card := by
  set m := k + 2 * d
  let x : Fin m → ℝ := fun i => if e ≤ (i : ℕ) ∧ (i : ℕ) < k + d then 1 else 0
  let β : Fin m → ℝ := fun i => x i - 1
  let T : Finset (Fin m) := univ.filter (fun i : Fin m => (i : ℕ) < k)
  have hsx : vsupp x = univ.filter (fun i : Fin m => e ≤ (i : ℕ) ∧ (i : ℕ) < k + d) := by
    ext i
    rw [mem_vsupp, mem_filter]
    simp only [x, mem_univ, true_and]
    split_ifs with h <;> simp [h]
  have hsβ : vsupp β = univ.filter (fun i : Fin m => ¬ (e ≤ (i : ℕ) ∧ (i : ℕ) < k + d)) := by
    ext i
    rw [mem_vsupp, mem_filter]
    simp only [β, x, mem_univ, true_and]
    split_ifs with h <;> simp [h]
  have hΔ : vsupp x \ T = univ.filter (fun i : Fin m => k ≤ (i : ℕ) ∧ (i : ℕ) < k + d) := by
    ext i
    simp only [hsx, T, mem_sdiff, mem_filter, mem_univ, true_and]
    omega
  have hΔe : T \ vsupp x = univ.filter (fun i : Fin m => 0 ≤ (i : ℕ) ∧ (i : ℕ) < e) := by
    ext i
    simp only [hsx, T, mem_sdiff, mem_filter, mem_univ, true_and]
    omega
  have hβT : vsupp β \ T = univ.filter (fun i : Fin m => k + d ≤ (i : ℕ) ∧ (i : ℕ) < m) := by
    ext i
    simp only [hsβ, T, mem_sdiff, mem_filter, mem_univ, true_and]
    have := i.isLt
    omega
  have hT : T.card = k := by
    rw [show T = univ.filter (fun i : Fin m => 0 ≤ (i : ℕ) ∧ (i : ℕ) < k) by
      ext i; simp [T], card_filter_Ico_fin (Nat.zero_le k) (by omega)]
    omega
  refine ⟨⟨0, by omega⟩, x, β, T, ?_, hT, ?_, ?_, ?_, ?_, ?_⟩
  · have := tightMatrix_independent (⟨0, by omega⟩ : Fin m)
    rwa [Fintype.card_fin] at this
  · rw [hΔ, card_filter_Ico_fin (by omega) (by omega)]
    omega
  · rw [hΔe, card_filter_Ico_fin (Nat.zero_le e) (by omega)]
    omega
  · intro h
    have := congrFun h ⟨0, by omega⟩
    simp only [β] at this
    linarith
  · have hone : tightMatrix (⟨0, by omega⟩ : Fin m) *ᵥ (fun _ => (1 : ℝ)) = 0 :=
      tightMatrix_mulVec_eq_zero.2 fun _ => rfl
    have hβeq : β = x - fun _ => 1 := rfl
    rw [hβeq, mulVec_sub, hone, sub_zero]
  · rw [hβT, hΔ, card_filter_Ico_fin (by omega) (le_refl m),
      card_filter_Ico_fin (by omega) (by omega)]
    omega

/-! ### A sequence -/

/-- **S33, a sequence.** If `x₀` is known and each `A_t` has every
`|N_t| + |N_t \ N_{t−1}| + |N_{t−1} \ N_t|` columns independent, then solving the program at each
step with `T` the previous solution's support returns `x_t` at every `t`. -/
theorem recovery_sequence {κ : ℕ → Type*} (A : ∀ t, Matrix (κ t) ι ℝ) (x : ℕ → ι → ℝ)
    (hA : ∀ t, ColumnsIndependent (A (t + 1))
      ((vsupp (x (t + 1))).card + (vsupp (x (t + 1)) \ vsupp (x t)).card +
        (vsupp (x t) \ vsupp (x (t + 1))).card))
    (sol : ℕ → ι → ℝ) (h0 : sol 0 = x 0)
    (hsol : ∀ t, IsProgramSolution (A (t + 1)) (A (t + 1) *ᵥ x (t + 1)) (vsupp (sol t))
      (sol (t + 1))) :
    ∀ t, sol t = x t := by
  intro t
  induction t with
  | zero => exact h0
  | succ t ih =>
    have hcount := (recovery_count (vsupp (x (t + 1))) (vsupp (x t))).1
    have hA' : ColumnsIndependent (A (t + 1))
        ((vsupp (x t)).card + 2 * (vsupp (x (t + 1)) \ vsupp (x t)).card) := by
      rw [hcount]
      exact hA t
    have hst := hsol t
    rw [ih] at hst
    exact recovery_unique hA' hst.1 (hst.2 (x (t + 1)) rfl)

/-- The solutions the sequence statement asks for exist: `x_t` itself solves each step. -/
theorem recovery_sequence_solvable {κ : ℕ → Type*} (A : ∀ t, Matrix (κ t) ι ℝ) (x : ℕ → ι → ℝ)
    (hA : ∀ t, ColumnsIndependent (A (t + 1))
      ((vsupp (x (t + 1))).card + (vsupp (x (t + 1)) \ vsupp (x t)).card +
        (vsupp (x t) \ vsupp (x (t + 1))).card)) (t : ℕ) :
    IsProgramSolution (A (t + 1)) (A (t + 1) *ᵥ x (t + 1)) (vsupp (x t)) (x (t + 1)) := by
  have hcount := (recovery_count (vsupp (x (t + 1))) (vsupp (x t))).1
  have hA' : ColumnsIndependent (A (t + 1))
      ((vsupp (x t)).card + 2 * (vsupp (x (t + 1)) \ vsupp (x t)).card) := by
    rw [hcount]
    exact hA t
  exact (recovery_isUniqueMin hA').1

/-! ### Witnesses -/

/-- The identity matrix has every set of columns independent, so the uniqueness hypothesis is
met. -/
theorem identity_independent (r : ℕ) : ColumnsIndependent (1 : Matrix ι ι ℝ) r := by
  intro v hv _
  rwa [one_mulVec] at hv

theorem recovery_unique_witness (x : ι → ℝ) (T : Finset ι) :
    ∀ β, IsProgramSolution (1 : Matrix ι ι ℝ) ((1 : Matrix ι ι ℝ) *ᵥ x) T β → β = x :=
  (recovery_isUniqueMin (identity_independent _)).2

theorem recovery_sequence_witness (x : ℕ → ι → ℝ) (sol : ℕ → ι → ℝ) (h0 : sol 0 = x 0)
    (hsol : ∀ t, IsProgramSolution (1 : Matrix ι ι ℝ) ((1 : Matrix ι ι ℝ) *ᵥ x (t + 1))
      (vsupp (sol t)) (sol (t + 1))) : ∀ t, sol t = x t :=
  recovery_sequence (κ := fun _ => ι) (fun _ => 1) x (fun _ => identity_independent _) sol h0 hsol

omit [DecidableEq ι] in
theorem ColumnsIndependent.mono {A : Matrix κ ι ℝ} {r r' : ℕ} (h : ColumnsIndependent A r)
    (hr : r' ≤ r) : ColumnsIndependent A r' :=
  fun v hv hc => h v hv (hc.trans hr)

/-- **S33, uniqueness in the underdetermined case.** Three measurements of four unknowns
(`tightMatrix 0`, every three columns independent), the known part `T = {0}` and
`x = (1, 1, 0, 0)`: `|T| + 2|Δ| = 3`, so every `β` that fits the data with
`|supp β \ T| ≤ |Δ| = 1` equals `x`. -/
theorem recovery_unique_underdetermined (β : Fin 4 → ℝ)
    (hβ : tightMatrix (0 : Fin 4) *ᵥ β = tightMatrix 0 *ᵥ ![1, 1, 0, 0])
    (hβT : (vsupp β \ {0}).card ≤ (vsupp ![(1 : ℝ), 1, 0, 0] \ {0}).card) :
    β = ![1, 1, 0, 0] := by
  have hΔ : (vsupp ![(1 : ℝ), 1, 0, 0] \ {0}).card = 1 := by
    have : vsupp ![(1 : ℝ), 1, 0, 0] \ {0} = {1} := by
      ext i
      fin_cases i <;> simp [mem_vsupp]
    rw [this, card_singleton]
  have hA : ColumnsIndependent (tightMatrix (0 : Fin 4))
      (({0} : Finset (Fin 4)).card + 2 * (vsupp ![(1 : ℝ), 1, 0, 0] \ {0}).card) := by
    have := tightMatrix_independent (0 : Fin 4)
    rw [Fintype.card_fin] at this
    exact this.mono (by rw [hΔ, card_singleton])
  exact recovery_unique hA hβ hβT

/-- The posed instance `k = 2`, `d = 1`, `e = 1`: four columns, every three independent. -/
theorem recovery_tight_witness :
    ∃ (j₀ : Fin 4) (x β : Fin 4 → ℝ) (T : Finset (Fin 4)),
      ColumnsIndependent (tightMatrix j₀) 3 ∧ T.card = 2 ∧ (vsupp x \ T).card = 1 ∧
        (T \ vsupp x).card = 1 ∧ β ≠ x ∧ tightMatrix j₀ *ᵥ β = tightMatrix j₀ *ᵥ x ∧
        (vsupp β \ T).card = (vsupp x \ T).card :=
  recovery_tight 2 1 1 (by norm_num) (by norm_num)

#print axioms recovery_unique
#print axioms recovery_isUniqueMin
#print axioms recovery_count
#print axioms tightMatrix_independent
#print axioms recovery_tight
#print axioms recovery_sequence
#print axioms recovery_sequence_solvable
#print axioms recovery_unique_witness
#print axioms recovery_sequence_witness
#print axioms recovery_tight_witness
#print axioms recovery_unique_underdetermined

end SupportRecovery
