import Enthymemata.ReversibleJump.PathLaw

/-!
# An eigenvalue bounds mixing from below (S119)

Statement S119 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, the content of
Levin and Peres, Theorem 12.5. `P` is a matrix and `μ` a stationary vector; no reversibility. A real
eigenvalue `λ ≠ 1` keeps `|λ|ᵗ` of the distance to `μ` after `t` steps from a state where its
eigenfunction is largest. So no rate of mixing beats the largest such `|λ|`. The scan, which is
not reversible, is covered at each of its real eigenvalues.

* `mean_mulVec_of_stationary`, `eigen_mean_zero` (S119a): an eigenfunction for `λ ≠ 1` has mean
  zero.
* `mulVec_pow_eigen`, `eigen_lower`, `exists_eigen_lower` (S119b): `|λ|ᵗ ≤ Σ_y |Pᵗ(x, y) − μ(y)|`
  where `|f|` is largest.
* `eigen_le_rate` (S119c): under `MixingBound P μ A r ρ`, `|λ|ʳ ≤ ρ`.
* `eigen_witness`: the two-state kernel with `a = b`, where (b) holds with equality.
-/

open Finset

namespace ReversibleJump

section Eigen

variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ} {μ : X → ℝ}

omit [DecidableEq X] in
/-- A stationary `μ` averages `Pv` as it averages `v`. -/
theorem mean_mulVec_of_stationary (hstat : ∀ y, ∑ x, μ x * P x y = μ y) (v : X → ℝ) :
    mean μ (P.mulVec v) = mean μ v := by
  simp only [mean, mulVec_eq_sum, mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun y _ => ?_
  rw [← hstat y, sum_mul]
  exact sum_congr rfl fun x _ => by ring

omit [DecidableEq X] in
/-- **S119a.** An eigenfunction for an eigenvalue other than `1` has mean zero. -/
theorem eigen_mean_zero (hstat : ∀ y, ∑ x, μ x * P x y = μ y) {f : X → ℝ} {lam : ℝ}
    (hf : P.mulVec f = lam • f) (hlam : lam ≠ 1) : mean μ f = 0 := by
  have h := mean_mulVec_of_stationary hstat f
  rw [hf] at h
  have hs : mean μ (lam • f) = lam * mean μ f := by
    simp only [mean, Pi.smul_apply, smul_eq_mul, mul_sum]
    exact sum_congr rfl fun y _ => by ring
  rw [hs] at h
  have : (lam - 1) * mean μ f = 0 := by linarith
  rcases mul_eq_zero.1 this with h1 | h1
  · exact absurd (sub_eq_zero.1 h1) hlam
  · exact h1

theorem mulVec_pow_eigen {f : X → ℝ} {lam : ℝ} (hf : P.mulVec f = lam • f) :
    ∀ t : ℕ, (P ^ t).mulVec f = lam ^ t • f
  | 0 => by simp
  | t + 1 => by
      rw [pow_succ', ← Matrix.mulVec_mulVec, mulVec_pow_eigen hf t, Matrix.mulVec_smul, hf,
        smul_smul, pow_succ]

/-- `λᵗ·f(x) = Σ_y (Pᵗ(x, y) − μ(y))·f(y)` for an eigenfunction of mean zero. -/
theorem eigen_expand (hstat : ∀ y, ∑ x, μ x * P x y = μ y) {f : X → ℝ} {lam : ℝ}
    (hf : P.mulVec f = lam • f) (hlam : lam ≠ 1) (x : X) (t : ℕ) :
    lam ^ t * f x = ∑ y, ((P ^ t) x y - μ y) * f y := by
  have h1 := congrFun (mulVec_pow_eigen hf t) x
  have h0 := eigen_mean_zero hstat hf hlam
  simp only [Pi.smul_apply, smul_eq_mul, mulVec_eq_sum] at h1
  rw [← h1]
  simp only [sub_mul, sum_sub_distrib]
  have : ∑ y, μ y * f y = 0 := h0
  rw [this, sub_zero]

/-- **S119b.** At a state where `|f|` is largest, `|λ|ᵗ ≤ Σ_y |Pᵗ(x, y) − μ(y)|`. -/
theorem eigen_lower (hstat : ∀ y, ∑ x, μ x * P x y = μ y) {f : X → ℝ} {lam : ℝ}
    (hf : P.mulVec f = lam • f) (hlam : lam ≠ 1) {x : X} (hx : ∀ y, |f y| ≤ |f x|)
    (hfx : f x ≠ 0) (t : ℕ) : |lam| ^ t ≤ ∑ y, |(P ^ t) x y - μ y| := by
  have he := eigen_expand hstat hf hlam x t
  have hpos : 0 < |f x| := abs_pos.2 hfx
  have hb : |lam| ^ t * |f x| ≤ (∑ y, |(P ^ t) x y - μ y|) * |f x| := by
    calc |lam| ^ t * |f x| = |lam ^ t * f x| := by rw [abs_mul, abs_pow]
      _ = |∑ y, ((P ^ t) x y - μ y) * f y| := by rw [he]
      _ ≤ ∑ y, |((P ^ t) x y - μ y) * f y| := abs_sum_le_sum_abs _ _
      _ ≤ ∑ y, |(P ^ t) x y - μ y| * |f x| := sum_le_sum fun y _ => by
          rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hx y) (abs_nonneg _)
      _ = (∑ y, |(P ^ t) x y - μ y|) * |f x| := (sum_mul _ _ _).symm
  exact le_of_mul_le_mul_right hb hpos

/-- **S119b, the state.** A nonzero eigenfunction for `λ ≠ 1` has a state from which
`|λ|ᵗ ≤ Σ_y |Pᵗ(x, y) − μ(y)|` at every `t`. -/
theorem exists_eigen_lower (hstat : ∀ y, ∑ x, μ x * P x y = μ y) {f : X → ℝ} {lam : ℝ}
    (hf : P.mulVec f = lam • f) (hlam : lam ≠ 1) (hne : ∃ y, f y ≠ 0) :
    ∃ x, ∀ t : ℕ, |lam| ^ t ≤ ∑ y, |(P ^ t) x y - μ y| := by
  obtain ⟨x, -, hx⟩ := exists_max_image univ (fun y => |f y|) ⟨hne.choose, mem_univ _⟩
  have hfx : f x ≠ 0 := fun h0 => by
    have := hx hne.choose (mem_univ _)
    rw [h0, abs_zero] at this
    exact hne.choose_spec (abs_nonpos_iff.1 this)
  exact ⟨x, eigen_lower hstat hf hlam (fun y => hx y (mem_univ y)) hfx⟩

/-- **S119c.** Under `MixingBound P μ A r ρ`, with `μ` zero off `A` and `f` not zero on `A`,
`|λ|ʳ ≤ ρ`. -/
theorem eigen_le_rate {A : Set X} {r : ℕ} {ρ : ℝ} (hb : MixingBound P μ A r ρ)
    (hstat : ∀ y, ∑ x, μ x * P x y = μ y) (hμA : ∀ y, y ∉ A → μ y = 0) {f : X → ℝ} {lam : ℝ}
    (hf : P.mulVec f = lam • f) (hlam : lam ≠ 1) (hne : ∃ y ∈ A, f y ≠ 0) :
    |lam| ^ r ≤ ρ := by
  classical
  set SA := univ.filter fun y => y ∈ A
  obtain ⟨y₀, hy₀A, hy₀⟩ := hne
  obtain ⟨x, hxA, hx⟩ := exists_max_image SA (fun y => |f y|)
    ⟨y₀, mem_filter.2 ⟨mem_univ _, hy₀A⟩⟩
  have hxA' : x ∈ A := (mem_filter.1 hxA).2
  have hfx : 0 < |f x| :=
    lt_of_lt_of_le (abs_pos.2 hy₀) (hx y₀ (mem_filter.2 ⟨mem_univ _, hy₀A⟩))
  have hcl := matPow_closed hb.nonneg hb.closed
  -- `|λ|ᵗ ≤ 2·ρ^⌊t/r⌋` at every `t`
  have ht : ∀ t : ℕ, |lam| ^ t ≤ 2 * ρ ^ (t / r) := by
    intro t
    have he := eigen_expand hstat hf hlam x t
    have hb' : |lam| ^ t * |f x| ≤ (∑ y, |(P ^ t) x y - μ y|) * |f x| := by
      calc |lam| ^ t * |f x| = |∑ y, ((P ^ t) x y - μ y) * f y| := by
            rw [← he, abs_mul, abs_pow]
        _ ≤ ∑ y, |((P ^ t) x y - μ y) * f y| := abs_sum_le_sum_abs _ _
        _ ≤ ∑ y, |(P ^ t) x y - μ y| * |f x| := sum_le_sum fun y _ => by
            rw [abs_mul]
            by_cases hyA : y ∈ A
            · exact mul_le_mul_of_nonneg_left (hx y (mem_filter.2 ⟨mem_univ _, hyA⟩))
                (abs_nonneg _)
            · have hP : (P ^ t) x y = 0 := by
                by_contra hne'
                exact hyA (hcl t x hxA' y hne')
              rw [hP, hμA y hyA, sub_zero, abs_zero, zero_mul, zero_mul]
        _ = (∑ y, |(P ^ t) x y - μ y|) * |f x| := (sum_mul _ _ _).symm
    exact (le_of_mul_le_mul_right hb' hfx).trans (hb.bound x hxA' t)
  have hr := hb.r_pos
  have hn : ∀ n : ℕ, (|lam| ^ r) ^ n ≤ 2 * ρ ^ n := fun n => by
    have := ht (r * n)
    rwa [pow_mul, Nat.mul_div_cancel_left n (by omega)] at this
  by_contra hlt
  push Not at hlt
  have hρ := hb.rho_nonneg
  rcases hρ.eq_or_lt with h0 | h0
  · have := hn 1
    rw [← h0] at this hlt
    simp only [pow_one, mul_zero] at this
    linarith
  · have hq : 1 < |lam| ^ r / ρ := (one_lt_div h0).2 hlt
    obtain ⟨n, hn2⟩ := pow_unbounded_of_one_lt 2 hq
    have := hn n
    rw [div_pow, lt_div_iff₀ (pow_pos h0 n)] at hn2
    linarith

end Eigen

/-! ### The witness -/

section Two

variable {a : ℝ}

theorem two_pow_entries (t : ℕ) :
    (twoKernel a a ^ t) 0 0 = (1 + (1 - 2 * a) ^ t) / 2 ∧
      (twoKernel a a ^ t) 0 1 = (1 - (1 - 2 * a) ^ t) / 2 := by
  induction t with
  | zero => simp
  | succ t ih =>
    rw [pow_succ, Matrix.mul_apply, Matrix.mul_apply, Fin.sum_univ_two, Fin.sum_univ_two, ih.1,
      ih.2]
    simp only [twoKernel, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
      Matrix.cons_val_one, Matrix.empty_val', Matrix.cons_val_fin_one]
    constructor <;> ring

/-- **S119's witness.** On the two-state kernel with `a = b`, `f = (1, −1)` is an eigenfunction for
`1 − 2a`, and from state `0` the distance to `μ = (½, ½)` after `t` steps is exactly `|1 − 2a|ᵗ`:
(b) holds with equality. -/
theorem eigen_witness (ha : 0 < a) :
    (twoKernel a a).mulVec ![1, -1] = (1 - 2 * a) • ![1, -1] ∧
      ∀ t : ℕ, ∑ y, |(twoKernel a a ^ t) 0 y - twoLaw a a y| = |1 - 2 * a| ^ t := by
  have hl : twoLaw a a = fun _ => 1 / 2 := by
    funext y
    fin_cases y <;> simp [twoLaw] <;> field_simp <;> ring
  refine ⟨?_, fun t => ?_⟩
  · funext y
    fin_cases y <;> simp [twoKernel, mulVec_eq_sum, Fin.sum_univ_two] <;> ring
  · obtain ⟨h0, h1⟩ := two_pow_entries (a := a) t
    rw [hl, Fin.sum_univ_two, h0, h1]
    have e1 : (1 + (1 - 2 * a) ^ t) / 2 - 1 / 2 = (1 - 2 * a) ^ t / 2 := by ring
    have e2 : (1 - (1 - 2 * a) ^ t) / 2 - 1 / 2 = -((1 - 2 * a) ^ t / 2) := by ring
    rw [e1, e2, abs_neg, abs_div, abs_pow]
    norm_num

end Two

end ReversibleJump
