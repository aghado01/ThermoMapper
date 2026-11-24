import Mathlib.Algebra.BigOperators.Field
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# Repeating until acceptance changes the target (S64)

Statement S64 of `issues/lean/free-knot-spline-statements-brief.md` (corrections row 7; the
preprint's Algorithm 1). A chain that records accepted states only is the original chain with
its holding mass removed and each row renormalized. If the original kernel `P` is reversible for
`π` with holding probability `h(s) < 1`, the accept-only kernel `P(s, t)/(1 − h(s))`, `t ≠ s`, is
reversible for `π(s)·(1 − h(s))`, a different law wherever `h` is not constant.

* `acceptOnly_detailed_balance`: the reweighted balance.
* `acceptOnlyKernel_row_sum`: the accept-only kernel is stochastic when `P` is.
* The witness: two states with `P(0, 1) = 1` and `P(1, 0) = ½`. Then `π ∝ (1, 2)`, and the
  accept-only chain's law is uniform.
-/

open Finset

namespace ReversibleJump

variable {S : Type*}

/-- The accept-only kernel: off the diagonal, `P(s, t)` renormalized by the non-holding mass
`1 − P(s, s)`; no holding. -/
noncomputable def acceptOnlyKernel [DecidableEq S] (P : S → S → ℝ) (s t : S) : ℝ :=
  if t = s then 0 else P s t / (1 - P s s)

/-- **S64.** If `P` satisfies detailed balance for `π` and holds with probability `h(s) < 1`, the
accept-only kernel satisfies detailed balance for `π(s)·(1 − h(s))`. -/
theorem acceptOnly_detailed_balance (π : S → ℝ) (P : S → S → ℝ) (h : S → ℝ)
    (hdb : ∀ s t, π s * P s t = π t * P t s) (hh : ∀ s, h s < 1) (s t : S) :
    (π s * (1 - h s)) * (P s t / (1 - h s)) = (π t * (1 - h t)) * (P t s / (1 - h t)) := by
  have hs : 1 - h s ≠ 0 := by linarith [hh s]
  have ht : 1 - h t ≠ 0 := by linarith [hh t]
  rw [mul_assoc, mul_div_cancel₀ _ hs, mul_assoc, mul_div_cancel₀ _ ht]
  exact hdb s t

/-- The same in the kernel's own terms, with `h(s) = P(s, s)`. -/
theorem acceptOnlyKernel_detailed_balance [DecidableEq S] (π : S → ℝ) (P : S → S → ℝ)
    (hdb : ∀ s t, π s * P s t = π t * P t s) (hh : ∀ s, P s s < 1) (s t : S) :
    (π s * (1 - P s s)) * acceptOnlyKernel P s t =
      (π t * (1 - P t t)) * acceptOnlyKernel P t s := by
  unfold acceptOnlyKernel
  by_cases hts : t = s
  · subst hts; simp
  · rw [if_neg hts, if_neg (Ne.symm hts)]
    exact acceptOnly_detailed_balance π P (fun u => P u u) hdb hh s t

/-- The accept-only kernel is stochastic when `P` is and never holds with certainty. -/
theorem acceptOnlyKernel_row_sum [Fintype S] [DecidableEq S] (P : S → S → ℝ)
    (hrow : ∀ s, ∑ t, P s t = 1) (hh : ∀ s, P s s < 1) (s : S) :
    ∑ t, acceptOnlyKernel P s t = 1 := by
  have hs : 1 - P s s ≠ 0 := by linarith [hh s]
  have hsplit : ∑ t, P s t = P s s + ∑ t ∈ univ.erase s, P s t :=
    (add_sum_erase _ _ (mem_univ s)).symm
  have hk : ∑ t, acceptOnlyKernel P s t = ∑ t ∈ univ.erase s, P s t / (1 - P s s) := by
    have h0 : acceptOnlyKernel P s s = 0 := if_pos rfl
    have h1 : ∀ t ∈ univ.erase s, acceptOnlyKernel P s t = P s t / (1 - P s s) :=
      fun t ht => if_neg (ne_of_mem_erase ht)
    rw [← add_sum_erase _ _ (mem_univ s), h0, zero_add, sum_congr rfl h1]
  rw [hk, ← sum_div, div_eq_one_iff_eq hs]
  linarith [hrow s]

/-! ### The witness -/

/-- The two-state kernel `P(0, 1) = 1`, `P(1, 0) = ½`. -/
noncomputable def twoStateP : Fin 2 → Fin 2 → ℝ := ![![0, 1], ![1 / 2, 1 / 2]]

/-- Its reversible law, `π ∝ (1, 2)`. -/
noncomputable def twoStateπ : Fin 2 → ℝ := ![1 / 3, 2 / 3]

theorem twoState_detailed_balance (s t : Fin 2) :
    twoStateπ s * twoStateP s t = twoStateπ t * twoStateP t s := by
  fin_cases s <;> fin_cases t <;> norm_num [twoStateπ, twoStateP]

/-- The accept-only kernel moves deterministically, `0 → 1 → 0`. -/
theorem twoState_acceptOnly (s t : Fin 2) :
    acceptOnlyKernel twoStateP s t = if t = s then 0 else 1 := by
  fin_cases s <;> fin_cases t <;> norm_num [acceptOnlyKernel, twoStateP]

/-- The accept-only chain is reversible for the uniform law, not for `π ∝ (1, 2)`: the original
law fails its balance at `(0, 1)`. -/
theorem twoState_acceptOnly_law :
    (∀ s t : Fin 2, (1 / 2 : ℝ) * acceptOnlyKernel twoStateP s t =
      (1 / 2) * acceptOnlyKernel twoStateP t s) ∧
    twoStateπ 0 * acceptOnlyKernel twoStateP 0 1 ≠
      twoStateπ 1 * acceptOnlyKernel twoStateP 1 0 := by
  refine ⟨fun s t => ?_, ?_⟩
  · rw [twoState_acceptOnly, twoState_acceptOnly]
    by_cases h : t = s
    · subst h; rfl
    · rw [if_neg h, if_neg (Ne.symm h)]
  · rw [twoState_acceptOnly, twoState_acceptOnly]
    norm_num [twoStateπ]

/-- The general theorem instantiated on the witness: the balancing law is `π(s)(1 − P(s, s))`,
which is `(1/3, 1/3)`. -/
example (s t : Fin 2) :
    (twoStateπ s * (1 - twoStateP s s)) * acceptOnlyKernel twoStateP s t =
      (twoStateπ t * (1 - twoStateP t t)) * acceptOnlyKernel twoStateP t s :=
  acceptOnlyKernel_detailed_balance twoStateπ twoStateP twoState_detailed_balance
    (fun u => by fin_cases u <;> norm_num [twoStateP]) s t

end ReversibleJump
