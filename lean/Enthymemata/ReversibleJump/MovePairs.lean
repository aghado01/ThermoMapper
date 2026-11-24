import Enthymemata.BassStructureChain
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-!
# A chain that selects among move pairs (S62), and the source's `k = 0` pair (S63)

Statements S62 and S63 of `issues/lean/free-knot-spline-statements-brief.md` (E3, E4, E6, E8;
corrections row 5). A reversible-jump chain selects move `j` at state `s` with probability
`w_j(s)`, proposes `t` with density `q_j(s, t)`, and accepts with

  `α_j(s, t) = min(1, π(t)·w_{j′}(t)·q_{j′}(t, s) / (π(s)·w_j(s)·q_j(s, t)))`,

where `j′` is the reverse of `j`. The selection probability enters the ratio: a mixture of
reversible kernels with state-dependent weights need not be reversible otherwise (E8 as first
written covers constant weights only).

* `moveFlow_eq_min`: the flow of move `j` from `s` to `t` is `min(π(s)w_j(s)q_j(s,t),
  π(t)w_{j′}(t)q_{j′}(t,s))`. No positivity is assumed: with Lean's `y/0 = 0` a zero forward
  mass gives a zero flow, so a zero target (E6) needs no separate form.
* `offKernel_detailed_balance`: summing the pairs over an involutive reverse gives detailed
  balance for the chain.
* `moveKernel`: the kernel with its stays: a move with nothing to propose, a rejection and the
  selection mass left over when the `w_j` sum to less than one all stay put.
  `moveKernel_detailed_balance`, `moveKernel_row_sum`, `moveKernel_nonneg`,
  `moveKernel_stationary`.
* `moveKernel_eq_zero_of_target_zero`: with the target zero off an admissible set, a proposal
  that leaves the set is rejected (E6).
* `constWeight_detailed_balance`: E8, constant weights.
* `birthDeath_mul_swap`, `birthDeath_detailed_balance`: E3 and E4 as instances of SC-1 on a
  birth–death pair.
* `kzero_pair_not_mh`: the source's `k = 0` pair is the ratio pair of no target and proposal
  (S63).
-/

open Finset

namespace ReversibleJump

section Pairs

variable {S J : Type*}

/-- `x · min(1, y/x) = min(x, y)` for `x, y ≥ 0`, the case `x = 0` included. -/
theorem mul_min_one_div {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) : x * min 1 (y / x) = min x y := by
  rcases hx.eq_or_lt with h | h
  · subst h
    simp [hy]
  · rw [mul_min_of_nonneg _ _ h.le, mul_one, mul_div_cancel₀ _ h.ne']

/-- The acceptance probability of move `j` from `s` to `t`, with selection probabilities `w`,
proposal densities `q` and reverse map `rev`. -/
noncomputable def acceptProb (π : S → ℝ) (w : J → S → ℝ) (q : J → S → S → ℝ) (rev : J → J)
    (j : J) (s t : S) : ℝ :=
  min 1 (π t * (w (rev j) t * q (rev j) t s) / (π s * (w j s * q j s t)))

/-- The probability flow of move `j` from `s` to `t` under `π`. -/
noncomputable def moveFlow (π : S → ℝ) (w : J → S → ℝ) (q : J → S → S → ℝ) (rev : J → J)
    (j : J) (s t : S) : ℝ :=
  π s * (w j s * q j s t * acceptProb π w q rev j s t)

variable {π : S → ℝ} {w : J → S → ℝ} {q : J → S → S → ℝ} {rev : J → J}

/-- **S62b, one pair.** The flow of a move is the lesser of its forward and reverse masses. -/
theorem moveFlow_eq_min (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s)
    (hq : ∀ j s t, 0 ≤ q j s t) (j : J) (s t : S) :
    moveFlow π w q rev j s t =
      min (π s * (w j s * q j s t)) (π t * (w (rev j) t * q (rev j) t s)) := by
  unfold moveFlow acceptProb
  rw [← mul_assoc]
  exact mul_min_one_div (mul_nonneg (hπ s) (mul_nonneg (hw j s) (hq j s t)))
    (mul_nonneg (hπ t) (mul_nonneg (hw (rev j) t) (hq (rev j) t s)))

/-- So a move and its reverse carry equal flows. -/
theorem moveFlow_pair (hrev : Function.Involutive rev) (hπ : ∀ s, 0 ≤ π s)
    (hw : ∀ j s, 0 ≤ w j s) (hq : ∀ j s t, 0 ≤ q j s t) (j : J) (s t : S) :
    moveFlow π w q rev j s t = moveFlow π w q rev (rev j) t s := by
  rw [moveFlow_eq_min hπ hw hq, moveFlow_eq_min hπ hw hq, hrev j, min_comm]

theorem acceptProb_nonneg (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s)
    (hq : ∀ j s t, 0 ≤ q j s t) (j : J) (s t : S) : 0 ≤ acceptProb π w q rev j s t :=
  le_min zero_le_one (div_nonneg (mul_nonneg (hπ t) (mul_nonneg (hw _ t) (hq _ t s)))
    (mul_nonneg (hπ s) (mul_nonneg (hw j s) (hq j s t))))

theorem acceptProb_le_one (j : J) (s t : S) : acceptProb π w q rev j s t ≤ 1 := min_le_left _ _

/-- **S62d.** A proposal into a state of zero target is rejected. -/
theorem acceptProb_eq_zero_of_target_zero (j : J) {s t : S} (ht : π t = 0) :
    acceptProb π w q rev j s t = 0 := by
  simp [acceptProb, ht]

variable [Fintype J]

/-- The chain's transition probability from `s` to `t ≠ s`: the sum over moves of selection,
proposal and acceptance. -/
noncomputable def offKernel (π : S → ℝ) (w : J → S → ℝ) (q : J → S → S → ℝ) (rev : J → J)
    (s t : S) : ℝ :=
  ∑ j, w j s * q j s t * acceptProb π w q rev j s t

/-- **S62b.** Summing the pairs over an involutive reverse gives detailed balance for the
chain. -/
theorem offKernel_detailed_balance (hrev : Function.Involutive rev) (hπ : ∀ s, 0 ≤ π s)
    (hw : ∀ j s, 0 ≤ w j s) (hq : ∀ j s t, 0 ≤ q j s t) (s t : S) :
    π s * offKernel π w q rev s t = π t * offKernel π w q rev t s := by
  unfold offKernel
  rw [mul_sum, mul_sum]
  calc ∑ j, π s * (w j s * q j s t * acceptProb π w q rev j s t)
      = ∑ j, moveFlow π w q rev (rev j) t s :=
        sum_congr rfl fun j _ => moveFlow_pair hrev hπ hw hq j s t
    _ = ∑ j, moveFlow π w q rev j t s :=
      Equiv.sum_comp (Function.Involutive.toPerm rev hrev) (moveFlow π w q rev · t s)

/-- **S62d.** With the target zero at `t`, no move enters `t`. -/
theorem offKernel_eq_zero_of_target_zero {s t : S} (ht : π t = 0) :
    offKernel π w q rev s t = 0 := by
  simp [offKernel, acceptProb_eq_zero_of_target_zero _ ht]

/-- **S62e (E8).** Constant selection weights: the case `w_j(s) = c_j`. -/
theorem constWeight_detailed_balance (c : J → ℝ) (hrev : Function.Involutive rev)
    (hπ : ∀ s, 0 ≤ π s) (hc : ∀ j, 0 ≤ c j) (hq : ∀ j s t, 0 ≤ q j s t) (s t : S) :
    π s * offKernel π (fun j _ => c j) q rev s t = π t * offKernel π (fun j _ => c j) q rev t s :=
  offKernel_detailed_balance hrev hπ (fun j _ => hc j) hq s t

variable [Fintype S] [DecidableEq S]

/-- **S62c.** The kernel with its stays: every mass that does not move, whether a move with
nothing to propose, a rejection, a self-proposal or selection mass left over, stays at `s`. -/
noncomputable def moveKernel (π : S → ℝ) (w : J → S → ℝ) (q : J → S → S → ℝ) (rev : J → J)
    (s t : S) : ℝ :=
  if t = s then 1 - ∑ u ∈ univ.erase s, offKernel π w q rev s u else offKernel π w q rev s t

/-- Detailed balance holds for every pair of states; a stay step is the case `s = t`, which it
does not constrain. -/
theorem moveKernel_detailed_balance (hrev : Function.Involutive rev) (hπ : ∀ s, 0 ≤ π s)
    (hw : ∀ j s, 0 ≤ w j s) (hq : ∀ j s t, 0 ≤ q j s t) (s t : S) :
    π s * moveKernel π w q rev s t = π t * moveKernel π w q rev t s := by
  unfold moveKernel
  by_cases h : t = s
  · subst h; rfl
  · rw [if_neg h, if_neg (Ne.symm h)]
    exact offKernel_detailed_balance hrev hπ hw hq s t

theorem moveKernel_row_sum (s : S) : ∑ t, moveKernel π w q rev s t = 1 := by
  have h1 : moveKernel π w q rev s s = 1 - ∑ u ∈ univ.erase s, offKernel π w q rev s u :=
    if_pos rfl
  have h2 : ∀ t ∈ univ.erase s, moveKernel π w q rev s t = offKernel π w q rev s t :=
    fun t ht => if_neg (ne_of_mem_erase ht)
  rw [← add_sum_erase _ _ (mem_univ s), h1, sum_congr rfl h2]
  ring

/-- The kernel is nonnegative when the selection probabilities sum to at most one and each
proposal is a subprobability. -/
theorem moveKernel_nonneg (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s)
    (hq : ∀ j s t, 0 ≤ q j s t) (hwsum : ∀ s, ∑ j, w j s ≤ 1)
    (hqsum : ∀ j s, ∑ t, q j s t ≤ 1) (s t : S) : 0 ≤ moveKernel π w q rev s t := by
  have hterm : ∀ j u, 0 ≤ w j s * q j s u * acceptProb π w q rev j s u := fun j u =>
    mul_nonneg (mul_nonneg (hw j s) (hq j s u)) (acceptProb_nonneg hπ hw hq j s u)
  have hoff : ∀ u, 0 ≤ offKernel π w q rev s u := fun u => sum_nonneg fun j _ => hterm j u
  unfold moveKernel
  split_ifs
  · have h1 : ∑ u ∈ univ.erase s, offKernel π w q rev s u ≤ ∑ u, offKernel π w q rev s u :=
      sum_le_sum_of_subset_of_nonneg (erase_subset _ _) fun u _ _ => hoff u
    have h2 : ∑ u, offKernel π w q rev s u ≤ ∑ j, w j s := by
      unfold offKernel
      rw [sum_comm]
      refine sum_le_sum fun j _ => ?_
      calc ∑ u, w j s * q j s u * acceptProb π w q rev j s u
          ≤ ∑ u, w j s * q j s u :=
            sum_le_sum fun u _ => mul_le_of_le_one_right (mul_nonneg (hw j s) (hq j s u))
              (acceptProb_le_one j s u)
        _ = w j s * ∑ u, q j s u := (mul_sum _ _ _).symm
        _ ≤ w j s * 1 := mul_le_mul_of_nonneg_left (hqsum j s) (hw j s)
        _ = w j s := mul_one _
    linarith [hwsum s]
  · exact hoff t

/-- A reversible kernel's target is stationary. -/
theorem moveKernel_stationary (hrev : Function.Involutive rev) (hπ : ∀ s, 0 ≤ π s)
    (hw : ∀ j s, 0 ≤ w j s) (hq : ∀ j s t, 0 ≤ q j s t) (t : S) :
    ∑ s, π s * moveKernel π w q rev s t = π t := by
  rw [sum_congr rfl fun s _ => moveKernel_detailed_balance hrev hπ hw hq s t, ← mul_sum,
    moveKernel_row_sum, mul_one]

/-- **S62d (E6).** With the target zero at `t`, the chain never moves into `t`. -/
theorem moveKernel_eq_zero_of_target_zero {s t : S} (hst : t ≠ s) (ht : π t = 0) :
    moveKernel π w q rev s t = 0 := by
  rw [moveKernel, if_neg hst, offKernel_eq_zero_of_target_zero ht]

end Pairs

/-! ### E3 and E4: a birth–death pair as an instance of SC-1

State `false` holds `k` knots and `true` holds `k + 1`, with the new knot `ξ*`. The birth is
proposed with probability `b·q(ξ*∣ξ)`, the death of `ξ*` with `d/(k + 1)`. -/

section BirthDeath

/-- The two-state target. -/
def bdTarget (πk πk1 : ℝ) : Bool → ℝ := fun s => if s then πk1 else πk

/-- The two-state proposal: birth from `false`, death from `true`. -/
noncomputable def bdProposal (b d qξ : ℝ) (k : ℕ) : Bool → Bool → ℝ := fun s t =>
  if s = t then 0 else if s then d / (k + 1) else b * qξ

/-- The birth ratio: its proposal part carries `−log(k + 1) − log q(ξ*∣ξ)`. -/
theorem bdRatio_birth (πk πk1 b d qξ : ℝ) (k : ℕ) :
    BASS.mhRatio (bdTarget πk πk1) (bdProposal b d qξ k) false true =
      πk1 * (d / (k + 1)) / (πk * (b * qξ)) := by
  simp [BASS.mhRatio, bdTarget, bdProposal]

/-- **E3.** The birth and death ratios multiply to one. -/
theorem birthDeath_mul_swap {πk πk1 b d qξ : ℝ} (k : ℕ) (hπk : πk ≠ 0) (hπk1 : πk1 ≠ 0)
    (hb : b * qξ ≠ 0) (hd : d ≠ 0) :
    BASS.mhRatio (bdTarget πk πk1) (bdProposal b d qξ k) false true *
      BASS.mhRatio (bdTarget πk πk1) (bdProposal b d qξ k) true false = 1 :=
  BASS.mhRatio_mul_swap _ _ false true hπk hπk1 (by simpa [bdProposal] using hb)
    (by simp only [bdProposal, Bool.true_eq_false, ↓reduceIte, ne_eq, div_eq_zero_iff, not_or]
        exact ⟨hd, by positivity⟩)

/-- **E4.** The birth–death pair satisfies detailed balance. -/
theorem birthDeath_detailed_balance {πk πk1 b d qξ : ℝ} (k : ℕ) (hπk : 0 < πk) (hπk1 : 0 < πk1)
    (hb : 0 < b * qξ) (hd : 0 < d) :
    bdTarget πk πk1 false * (bdProposal b d qξ k false true *
        min 1 (BASS.mhRatio (bdTarget πk πk1) (bdProposal b d qξ k) false true)) =
      bdTarget πk πk1 true * (bdProposal b d qξ k true false *
        min 1 (BASS.mhRatio (bdTarget πk πk1) (bdProposal b d qξ k) true false)) :=
  BASS.mh_detailed_balance _ _ false true hπk hπk1 (by simpa [bdProposal] using hb)
    (by simp only [bdProposal, Bool.true_eq_false, ↓reduceIte]; positivity)

end BirthDeath

/-! ### S63: the source's `k = 0` pair -/

/-- With likelihood ratio `L ≠ 0`, the source accepts the birth from `k = 0` with `b₀·L` and the
death back from `k = 1` with `1/L`. Their product is `b₀`, so for `b₀ ≠ 1` the two are the ratio
pair of no target and proposal. -/
theorem kzero_pair_not_mh {S : Type*} (s t : S) {b₀ L : ℝ} (hL : L ≠ 0) (hb₀ : b₀ ≠ 1) :
    ¬ ∃ (π : S → ℝ) (q : S → S → ℝ), π s ≠ 0 ∧ π t ≠ 0 ∧ q s t ≠ 0 ∧ q t s ≠ 0 ∧
      BASS.mhRatio π q s t = b₀ * L ∧ BASS.mhRatio π q t s = 1 / L :=
  BASS.not_isMhPair_of_mul_ne_one s t _ _ (by rwa [mul_assoc, mul_one_div_cancel hL, mul_one])

/-- The source's birth probability at `k = 0`, `b₀ = c·min(1, C^(1−γ))`, is at most `c`. -/
theorem kzero_birth_le {c C γ : ℝ} (hc : 0 ≤ c) : c * min 1 (C ^ (1 - γ)) ≤ c :=
  mul_le_of_le_one_right hc (min_le_left _ _)

/-- **S63.** At the source's `c = 0.3` the hypothesis `b₀ ≠ 1` holds, for every `C`, `γ` and
`L ≠ 0`. -/
theorem source_kzero_pair_not_mh {S : Type*} (s t : S) (C γ : ℝ) {L : ℝ} (hL : L ≠ 0) :
    ¬ ∃ (π : S → ℝ) (q : S → S → ℝ), π s ≠ 0 ∧ π t ≠ 0 ∧ q s t ≠ 0 ∧ q t s ≠ 0 ∧
      BASS.mhRatio π q s t = (0.3 * min 1 (C ^ (1 - γ))) * L ∧ BASS.mhRatio π q t s = 1 / L := by
  refine kzero_pair_not_mh s t hL (ne_of_lt ?_)
  calc (0.3 : ℝ) * min 1 (C ^ (1 - γ)) ≤ 0.3 := kzero_birth_le (by norm_num)
    _ < 1 := by norm_num

/-! ### Witnesses -/

/-- A three-state witness chain: a forward and a backward step that reverse each other, a
state-dependent selection for the backward step, and a target that vanishes at state `2`. -/
noncomputable def exTarget : Fin 3 → ℝ := ![1, 2, 0]

noncomputable def exSelect : Fin 2 → Fin 3 → ℝ := fun j s => if j = 0 then 1 / 2 else s.val / 4

noncomputable def exPropose : Fin 2 → Fin 3 → Fin 3 → ℝ := fun j s t =>
  if j = 0 then (if t = s + 1 then 1 else 0) else (if t + 1 = s then 1 else 0)

def exReverse : Fin 2 → Fin 2 := fun j => 1 - j

/-- The chain results' hypotheses hold on the witness. -/
example : (∀ s t, exTarget s * moveKernel exTarget exSelect exPropose exReverse s t =
      exTarget t * moveKernel exTarget exSelect exPropose exReverse t s) ∧
    (∀ s t, 0 ≤ moveKernel exTarget exSelect exPropose exReverse s t) := by
  have hrev : Function.Involutive exReverse := by intro j; fin_cases j <;> decide
  have hπ : ∀ s, 0 ≤ exTarget s := by intro s; fin_cases s <;> norm_num [exTarget]
  have hw : ∀ j s, 0 ≤ exSelect j s := by
    intro j s; fin_cases j <;> fin_cases s <;> norm_num [exSelect]
  have hq : ∀ j s t, 0 ≤ exPropose j s t := by
    intro j s t; simp only [exPropose]; split_ifs <;> norm_num
  refine ⟨moveKernel_detailed_balance hrev hπ hw hq, moveKernel_nonneg hπ hw hq ?_ ?_⟩
  · intro s; fin_cases s <;> norm_num [exSelect, Fin.sum_univ_two]
  · intro j s; fin_cases j <;> fin_cases s <;> simp [exPropose, Fin.sum_univ_three]

/-- E3 and E4 at `π = (1, 2)`, `b·q = 1/2`, `d = 1/3`, `k = 0`. -/
example : BASS.mhRatio (bdTarget 1 2) (bdProposal 1 (1 / 3) (1 / 2) 0) false true *
    BASS.mhRatio (bdTarget 1 2) (bdProposal 1 (1 / 3) (1 / 2) 0) true false = 1 :=
  birthDeath_mul_swap 0 one_ne_zero two_ne_zero (by norm_num) (by norm_num)

/-- S63 at `C = 10`, `γ = 1/2`, `L = 2`. -/
example (S : Type*) (s t : S) :
    ¬ ∃ (π : S → ℝ) (q : S → S → ℝ), π s ≠ 0 ∧ π t ≠ 0 ∧ q s t ≠ 0 ∧ q t s ≠ 0 ∧
      BASS.mhRatio π q s t = (0.3 * min 1 ((10 : ℝ) ^ (1 - (1 / 2 : ℝ)))) * 2 ∧
      BASS.mhRatio π q t s = 1 / 2 :=
  source_kzero_pair_not_mh s t 10 (1 / 2) two_ne_zero

end ReversibleJump
