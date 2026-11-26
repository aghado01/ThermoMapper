import Enthymemata.ReversibleJump.MovePairs
import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-!
# The sampler reaches its whole support (S96, S97)

Statements S96 and S97 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`.

* `Steps`, `steps_to_empty`, `steps_from_empty`, `steps_joined` (S96): in a family of finite sets
  closed under subsets, every member reaches `∅` by `|ξ|` removals inside the family, and any two
  members are joined inside it by `|ξ|` removals followed by `|η|` additions.
* `offKernel_pos_iff` (S97a): the off-diagonal kernel from `s` to `t` is positive exactly when some
  move has positive forward mass `π(s)·w_j(s)·q_j(s, t)` and positive reverse mass.
* `kernel_irreducible` (S97b): with the target positive exactly on a family closed under subsets,
  deaths selected and proposing every knot, and births selected and proposing every candidate that
  stays in the family, every two members `s, t` have `Pⁿ(s, t) > 0` for some `n ≤ |s| + |t|`.
* `kernel_aperiodic` (S97c): with a positive stay at `∅`, `Pⁿ(s, t) > 0` for every
  `n ≥ |s| + |t|`, so one power of the kernel is positive on the whole support.
* `twoPoint_irreducible`: a candidate set of two points with the full subset refused.
-/

open Finset

namespace ReversibleJump

/-! ### Paths of a relation -/

/-- `n` steps of the relation `R`. -/
def Steps {α : Type*} (R : α → α → Prop) : ℕ → α → α → Prop
  | 0, a, b => a = b
  | n + 1, a, c => ∃ b, R a b ∧ Steps R n b c

theorem Steps.trans {α : Type*} {R : α → α → Prop} :
    ∀ {m n : ℕ} {a b c : α}, Steps R m a b → Steps R n b c → Steps R (m + n) a c
  | 0, n, a, b, c, h₁, h₂ => by
    cases h₁
    simpa using h₂
  | m + 1, n, a, b, c, ⟨d, had, hdb⟩, h₂ => by
    rw [show m + 1 + n = (m + n) + 1 by omega]
    exact ⟨d, had, Steps.trans hdb h₂⟩

theorem Steps.mono {α : Type*} {R R' : α → α → Prop} (h : ∀ a b, R a b → R' a b) :
    ∀ {n : ℕ} {a b : α}, Steps R n a b → Steps R' n a b
  | 0, _, _, hab => hab
  | _ + 1, _, _, ⟨d, had, hdb⟩ => ⟨d, h _ _ had, Steps.mono h hdb⟩

theorem Steps.single {α : Type*} {R : α → α → Prop} {a b : α} (h : R a b) : Steps R 1 a b :=
  ⟨b, h, rfl⟩

/-! ### S96 -/

variable {C : Type*} [DecidableEq C]

/-- A family of finite sets closed under subsets. -/
def DownClosed (F : Set (Finset C)) : Prop := ∀ s ∈ F, ∀ t ⊆ s, t ∈ F

/-- A removal inside the family. -/
def RemoveStep (F : Set (Finset C)) (s t : Finset C) : Prop :=
  s ∈ F ∧ t ∈ F ∧ ∃ x ∈ s, t = s.erase x

/-- An addition inside the family. -/
def AddStep (F : Set (Finset C)) (s t : Finset C) : Prop :=
  s ∈ F ∧ t ∈ F ∧ ∃ x ∉ s, t = insert x s

/-- **S96, down to `∅`.** In a family closed under subsets every member reaches `∅` by removing one
element at a time inside the family, in `|ξ|` steps. -/
theorem steps_to_empty {F : Set (Finset C)} (hF : DownClosed F) :
    ∀ (n : ℕ) (s : Finset C), s.card = n → s ∈ F → Steps (RemoveStep F) n s ∅ := by
  intro n
  induction n with
  | zero => intro s hs _; exact card_eq_zero.1 hs
  | succ n ih =>
    intro s hs hsF
    obtain ⟨x, hx⟩ : s.Nonempty := card_pos.1 (by omega)
    have hF' : s.erase x ∈ F := hF s hsF _ (erase_subset x s)
    exact ⟨s.erase x, ⟨hsF, hF', x, hx, rfl⟩,
      ih _ (by rw [card_erase_of_mem hx]; omega) hF'⟩

/-- **S96, up from `∅`.** Every member is reached from `∅` by adding one element at a time inside
the family, in `|η|` steps. -/
theorem steps_from_empty {F : Set (Finset C)} (hF : DownClosed F) :
    ∀ (n : ℕ) (t : Finset C), t.card = n → t ∈ F → Steps (AddStep F) n ∅ t := by
  intro n
  induction n with
  | zero => intro t ht _; exact (card_eq_zero.1 ht).symm
  | succ n ih =>
    intro t ht htF
    obtain ⟨x, hx⟩ : t.Nonempty := card_pos.1 (by omega)
    have hF' : t.erase x ∈ F := hF t htF _ (erase_subset x t)
    have h := ih _ (by rw [card_erase_of_mem hx]; omega) hF'
    have hstep : AddStep F (t.erase x) t :=
      ⟨hF', htF, x, notMem_erase x t, (insert_erase hx).symm⟩
    simpa using Steps.trans h (Steps.single hstep)

/-- **S96.** Any two members `ξ, η` of a family closed under subsets are joined inside it by `|ξ|`
removals followed by `|η|` additions. -/
theorem steps_joined {F : Set (Finset C)} (hF : DownClosed F) {s t : Finset C} (hs : s ∈ F)
    (ht : t ∈ F) :
    Steps (fun a b => RemoveStep F a b ∨ AddStep F a b) (s.card + t.card) s t :=
  Steps.trans (Steps.mono (fun _ _ h => Or.inl h) (steps_to_empty hF _ s rfl hs))
    (Steps.mono (fun _ _ h => Or.inr h) (steps_from_empty hF _ t rfl ht))

/-! ### S97a, an edge carries flow exactly when both ends do -/

section Edge

variable {S J : Type*} {π : S → ℝ} {w : J → S → ℝ} {q : J → S → S → ℝ} {rev : J → J}

/-- One move's term of the off-diagonal kernel is positive exactly when its forward and reverse
masses are. -/
theorem term_pos_iff (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s) (hq : ∀ j s t, 0 ≤ q j s t)
    (j : J) (s t : S) :
    0 < w j s * q j s t * acceptProb π w q rev j s t ↔
      0 < π s * (w j s * q j s t) ∧ 0 < π t * (w (rev j) t * q (rev j) t s) := by
  have hF := mul_nonneg (hπ s) (mul_nonneg (hw j s) (hq j s t))
  have hR := mul_nonneg (hπ t) (mul_nonneg (hw (rev j) t) (hq (rev j) t s))
  have hwq := mul_nonneg (hw j s) (hq j s t)
  unfold acceptProb
  constructor
  · intro h
    have hB : 0 < min 1 (π t * (w (rev j) t * q (rev j) t s) / (π s * (w j s * q j s t))) :=
      lt_of_le_of_ne (le_min zero_le_one (div_nonneg hR hF)) fun h0 => by
        rw [← h0, mul_zero] at h; exact lt_irrefl _ h
    rcases div_pos_iff.1 (lt_min_iff.1 hB).2 with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact ⟨h2, h1⟩
    · exact absurd h1 (not_lt.2 hR)
  · rintro ⟨hFp, hRp⟩
    have hA : 0 < w j s * q j s t := lt_of_le_of_ne hwq fun h0 => by
      rw [← h0, mul_zero] at hFp; exact lt_irrefl _ hFp
    exact mul_pos hA (lt_min one_pos (div_pos hRp hFp))

variable [Fintype J]

/-- **S97a.** With `π`, `w` and `q` nonnegative, the off-diagonal kernel from `s` to `t` is
positive exactly when some move has positive forward mass `π(s)·w_j(s)·q_j(s, t)` and positive
reverse mass. -/
theorem offKernel_pos_iff (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s)
    (hq : ∀ j s t, 0 ≤ q j s t) (s t : S) :
    0 < offKernel π w q rev s t ↔
      ∃ j, 0 < π s * (w j s * q j s t) ∧ 0 < π t * (w (rev j) t * q (rev j) t s) := by
  unfold offKernel
  rw [Finset.sum_pos_iff_of_nonneg fun j _ =>
    mul_nonneg (mul_nonneg (hw j s) (hq j s t)) (acceptProb_nonneg hπ hw hq j s t)]
  simp only [mem_univ, true_and]
  exact exists_congr fun j => term_pos_iff hπ hw hq j s t

end Edge

/-! ### Powers of a nonnegative matrix -/

section Powers

variable {S : Type*} [Fintype S] [DecidableEq S] {P : Matrix S S ℝ}

theorem matPow_nonneg (hP : ∀ s t, 0 ≤ P s t) : ∀ (n : ℕ) (s t : S), 0 ≤ (P ^ n) s t
  | 0, s, t => by
    rw [pow_zero, Matrix.one_apply]
    split_ifs <;> norm_num
  | n + 1, s, t => by
    rw [pow_succ, Matrix.mul_apply]
    exact sum_nonneg fun u _ => mul_nonneg (matPow_nonneg hP n s u) (hP u t)

/-- A path through `t` bounds the power from below. -/
theorem matPow_add_ge (hP : ∀ s t, 0 ≤ P s t) (a b : ℕ) (s t u : S) :
    (P ^ a) s t * (P ^ b) t u ≤ (P ^ (a + b)) s u := by
  rw [pow_add, Matrix.mul_apply]
  exact single_le_sum (f := fun v => (P ^ a) s v * (P ^ b) v u)
    (fun v _ => mul_nonneg (matPow_nonneg hP a s v) (matPow_nonneg hP b v u)) (mem_univ t)

theorem matPow_pos_add (hP : ∀ s t, 0 ≤ P s t) {a b : ℕ} {s t u : S} (h₁ : 0 < (P ^ a) s t)
    (h₂ : 0 < (P ^ b) t u) : 0 < (P ^ (a + b)) s u :=
  (mul_pos h₁ h₂).trans_le (matPow_add_ge hP a b s t u)

theorem matPow_one_pos {s t : S} (h : 0 < P s t) : 0 < (P ^ 1) s t := by rwa [pow_one]

theorem matPow_zero_self (s : S) : 0 < (P ^ 0) s s := by
  rw [pow_zero, Matrix.one_apply_eq]; exact one_pos

end Powers

/-! ### S97b and S97c -/

section Chain

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {π : Finset C → ℝ} {w : J → Finset C → ℝ} {q : J → Finset C → Finset C → ℝ} {rev : J → J}

/-- The kernel as a matrix. -/
noncomputable def kernelMatrix (π : Finset C → ℝ) (w : J → Finset C → ℝ)
    (q : J → Finset C → Finset C → ℝ) (rev : J → J) : Matrix (Finset C) (Finset C) ℝ :=
  Matrix.of fun s t => moveKernel π w q rev s t

/-- The hypotheses of S97b: a target positive exactly on a family closed under subsets, a death
move `d` selected at every nonempty member and proposing each of its knots, and a birth move `b`,
its reverse, selected and proposing every candidate whose addition stays in the family. -/
structure ReachHyp (F : Set (Finset C)) (π : Finset C → ℝ) (w : J → Finset C → ℝ)
    (q : J → Finset C → Finset C → ℝ) (rev : J → J) (b d : J) : Prop where
  down : DownClosed F
  target_nonneg : ∀ s, 0 ≤ π s
  target_pos : ∀ s, 0 < π s ↔ s ∈ F
  w_nonneg : ∀ j s, 0 ≤ w j s
  q_nonneg : ∀ j s t, 0 ≤ q j s t
  w_sum : ∀ s, ∑ j, w j s ≤ 1
  q_sum : ∀ j s, ∑ t, q j s t ≤ 1
  rev_d : rev d = b
  rev_b : rev b = d
  death : ∀ s ∈ F, s.Nonempty → 0 < w d s ∧ ∀ x ∈ s, 0 < q d s (s.erase x)
  birth : ∀ s ∈ F, ∀ z ∉ s, insert z s ∈ F → 0 < w b s ∧ 0 < q b s (insert z s)

variable {F : Set (Finset C)} {b d : J}

theorem ReachHyp.kernel_nonneg (h : ReachHyp F π w q rev b d) (s t : Finset C) :
    0 ≤ kernelMatrix π w q rev s t :=
  moveKernel_nonneg h.target_nonneg h.w_nonneg h.q_nonneg h.w_sum h.q_sum s t

/-- A death step inside the family carries flow. -/
theorem ReachHyp.death_pos (h : ReachHyp F π w q rev b d) {s : Finset C} (hs : s ∈ F) {x : C}
    (hx : x ∈ s) : 0 < kernelMatrix π w q rev s (s.erase x) := by
  have hne : s.erase x ≠ s := fun he => notMem_erase x s (by rw [he]; exact hx)
  have hF' : s.erase x ∈ F := h.down s hs _ (erase_subset x s)
  have hd := h.death s hs ⟨x, hx⟩
  have hb := h.birth (s.erase x) hF' x (notMem_erase x s) (by rw [insert_erase hx]; exact hs)
  rw [insert_erase hx] at hb
  change 0 < moveKernel π w q rev s (s.erase x)
  rw [moveKernel, if_neg hne]
  refine (offKernel_pos_iff h.target_nonneg h.w_nonneg h.q_nonneg _ _).2 ⟨d, ?_, ?_⟩
  · exact mul_pos ((h.target_pos s).2 hs) (mul_pos hd.1 (hd.2 x hx))
  · rw [h.rev_d]
    exact mul_pos ((h.target_pos _).2 hF') (mul_pos hb.1 hb.2)

/-- A birth step inside the family carries flow. -/
theorem ReachHyp.birth_pos (h : ReachHyp F π w q rev b d) {s : Finset C} (hs : s ∈ F) {z : C}
    (hz : z ∉ s) (hzF : insert z s ∈ F) : 0 < kernelMatrix π w q rev s (insert z s) := by
  have hne : insert z s ≠ s := fun he => hz (he ▸ mem_insert_self z s)
  have hb := h.birth s hs z hz hzF
  have hd := h.death (insert z s) hzF ⟨z, mem_insert_self z s⟩
  change 0 < moveKernel π w q rev s (insert z s)
  rw [moveKernel, if_neg hne]
  refine (offKernel_pos_iff h.target_nonneg h.w_nonneg h.q_nonneg _ _).2 ⟨b, ?_, ?_⟩
  · exact mul_pos ((h.target_pos s).2 hs) (mul_pos hb.1 hb.2)
  · rw [h.rev_b]
    have := hd.2 z (mem_insert_self z s)
    rw [erase_insert hz] at this
    exact mul_pos ((h.target_pos _).2 hzF) (mul_pos hd.1 this)

/-- Every member reaches `∅` in `|s|` steps. -/
theorem ReachHyp.pow_to_empty (h : ReachHyp F π w q rev b d) :
    ∀ (n : ℕ) (s : Finset C), s.card = n → s ∈ F → 0 < (kernelMatrix π w q rev ^ n) s ∅ := by
  intro n
  induction n with
  | zero =>
    intro s hs _
    rw [card_eq_zero.1 hs]
    exact matPow_zero_self _
  | succ n ih =>
    intro s hs hsF
    obtain ⟨x, hx⟩ : s.Nonempty := card_pos.1 (by omega)
    have h1 := matPow_one_pos (h.death_pos hsF hx)
    have h2 := ih (s.erase x) (by rw [card_erase_of_mem hx]; omega)
      (h.down s hsF _ (erase_subset x s))
    have := matPow_pos_add h.kernel_nonneg h1 h2
    rwa [add_comm] at this

/-- Every member is reached from `∅` in `|t|` steps. -/
theorem ReachHyp.pow_from_empty (h : ReachHyp F π w q rev b d) :
    ∀ (n : ℕ) (t : Finset C), t.card = n → t ∈ F → 0 < (kernelMatrix π w q rev ^ n) ∅ t := by
  intro n
  induction n with
  | zero =>
    intro t ht _
    rw [card_eq_zero.1 ht]
    exact matPow_zero_self _
  | succ n ih =>
    intro t ht htF
    obtain ⟨x, hx⟩ : t.Nonempty := card_pos.1 (by omega)
    have hF' : t.erase x ∈ F := h.down t htF _ (erase_subset x t)
    have h2 := ih (t.erase x) (by rw [card_erase_of_mem hx]; omega) hF'
    have h1 := h.birth_pos hF' (notMem_erase x t) (by rw [insert_erase hx]; exact htF)
    rw [insert_erase hx] at h1
    exact matPow_pos_add h.kernel_nonneg h2 (matPow_one_pos h1)

/-- **S97b, irreducible.** For all members `s, t`, some `n ≤ |s| + |t|` has `Pⁿ(s, t) > 0`. -/
theorem ReachHyp.irreducible (h : ReachHyp F π w q rev b d) {s t : Finset C} (hs : s ∈ F)
    (ht : t ∈ F) : ∃ n ≤ s.card + t.card, 0 < (kernelMatrix π w q rev ^ n) s t :=
  ⟨s.card + t.card, le_rfl, matPow_pos_add h.kernel_nonneg (h.pow_to_empty _ s rfl hs)
    (h.pow_from_empty _ t rfl ht)⟩

/-- **S97c, aperiodic with a uniform power.** If also `∅` stays put with positive probability,
`Pⁿ(s, t) > 0` for every `n ≥ |s| + |t|`. -/
theorem ReachHyp.aperiodic (h : ReachHyp F π w q rev b d)
    (hstay : 0 < kernelMatrix π w q rev ∅ ∅) {s t : Finset C} (hs : s ∈ F) (ht : t ∈ F)
    {n : ℕ} (hn : s.card + t.card ≤ n) : 0 < (kernelMatrix π w q rev ^ n) s t := by
  have hloop : ∀ k, 0 < (kernelMatrix π w q rev ^ k) ∅ ∅ := by
    intro k
    induction k with
    | zero => exact matPow_zero_self _
    | succ k ih => exact matPow_pos_add h.kernel_nonneg ih (matPow_one_pos hstay)
  obtain ⟨k, rfl⟩ : ∃ k, n = s.card + k + t.card := ⟨n - s.card - t.card, by omega⟩
  exact matPow_pos_add h.kernel_nonneg
    (matPow_pos_add h.kernel_nonneg (h.pow_to_empty _ s rfl hs) (hloop k))
    (h.pow_from_empty _ t rfl ht)

end Chain

/-! ### The witness: two candidates, the full subset refused -/

/-- The family: every subset of `Fin 2` but the whole. -/
def twoFamily : Set (Finset (Fin 2)) := {s | s ≠ univ}

/-- The target: one on the family, zero on the whole set. -/
noncomputable def twoTarget (s : Finset (Fin 2)) : ℝ := if s = univ then 0 else 1

/-- Selection: each move with probability `½`. -/
noncomputable def twoSelect (_ : Bool) (_ : Finset (Fin 2)) : ℝ := 1 / 2

open Classical in
/-- Proposals: a death (`true`) to each subset one smaller, a birth (`false`) to each superset one
larger, each with probability `½`. -/
noncomputable def twoPropose (j : Bool) (s t : Finset (Fin 2)) : ℝ :=
  if j then (if t ⊂ s ∧ t.card + 1 = s.card then 1 / 2 else 0)
  else (if s ⊂ t ∧ s.card + 1 = t.card then 1 / 2 else 0)

theorem twoHyp : ReachHyp twoFamily twoTarget twoSelect twoPropose (fun j => !j) false true where
  down s hs t hts := fun h => hs (by rw [h] at hts; exact eq_univ_of_forall fun x => hts (by simp))
  target_nonneg s := by unfold twoTarget; split_ifs <;> norm_num
  target_pos s := by
    unfold twoTarget twoFamily
    split_ifs with h <;> simp [h]
  w_nonneg _ _ := by unfold twoSelect; norm_num
  q_nonneg j s t := by unfold twoPropose; split_ifs <;> norm_num
  w_sum s := by simp [twoSelect]
  q_sum j s := by
    classical
    have hcard : ∀ s : Finset (Fin 2),
        (univ.filter fun t : Finset (Fin 2) => t ⊂ s ∧ t.card + 1 = s.card).card ≤ 2 ∧
        (univ.filter fun t : Finset (Fin 2) => s ⊂ t ∧ s.card + 1 = t.card).card ≤ 2 := by
      decide
    cases j
    · simp only [twoPropose, Bool.false_eq_true, if_false]
      rw [← Finset.sum_filter, sum_const, nsmul_eq_mul]
      have := (hcard s).2
      have : ((univ.filter fun t : Finset (Fin 2) => s ⊂ t ∧ s.card + 1 = t.card).card : ℝ) ≤
          2 := by
        exact_mod_cast this
      linarith
    · simp only [twoPropose, if_true]
      rw [← Finset.sum_filter, sum_const, nsmul_eq_mul]
      have := (hcard s).1
      have : ((univ.filter fun t : Finset (Fin 2) => t ⊂ s ∧ t.card + 1 = s.card).card : ℝ) ≤
          2 := by
        exact_mod_cast this
      linarith
  rev_d := rfl
  rev_b := rfl
  death s _ _ := ⟨by unfold twoSelect; norm_num, fun x hx => by
    classical
    unfold twoPropose
    rw [if_pos rfl, if_pos ⟨erase_ssubset hx, card_erase_add_one hx⟩]
    norm_num⟩
  birth s _ z hz _ := ⟨by unfold twoSelect; norm_num, by
    classical
    unfold twoPropose
    rw [if_neg (by decide), if_pos ⟨ssubset_insert hz, (card_insert_of_notMem hz).symm⟩]
    norm_num⟩

/-- **S97's witness.** On two candidates with the full subset refused, the three admitted states
communicate: each reaches each in at most `|s| + |t|` steps. -/
theorem twoPoint_irreducible {s t : Finset (Fin 2)} (hs : s ∈ twoFamily) (ht : t ∈ twoFamily) :
    ∃ n ≤ s.card + t.card,
      0 < (kernelMatrix twoTarget twoSelect twoPropose (fun j => !j) ^ n) s t :=
  twoHyp.irreducible hs ht

end ReversibleJump
