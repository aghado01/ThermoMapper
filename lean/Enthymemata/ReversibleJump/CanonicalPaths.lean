import Mathlib.Algebra.Order.Chebyshev
import Enthymemata.ReversibleJump.Bottleneck

/-!
# A Poincaré constant from paths (S105)

Statement S105 of `issues/lean/dirichlet-form-and-poincare-statements-brief.md`, after Levin and
Peres, Theorem 13.20 with the comparison kernel that draws afresh from `μ`, and Corollary 13.21.
A path for every pair of states, with no edge loaded beyond its flow, bounds the variance by the
form. Through the knot-free configuration it gives S99b's chain a Poincaré constant linear in the
number of candidates, where S99's rate is exponentially small in it.

* `StatePath`, `StatePath.count`: a path `z 0, …, z m` and how often an ordered pair occurs among
  its edges.
* `path_sq_le` (S105a): `(f(z m) − f(z 0))² ≤ m·Σ_{i<m} (f(z (i+1)) − f(z i))²`.
* `variance_le_paths`, `paths_poincare` (S105b): loads at most `B·Q(e)` give
  `Var_μ(f) ≤ B·ℰ_Q(f)`. Neither symmetry of `Q` nor stationarity of `μ` is used.
* `canonPath`: down from `s` to `∅` one knot at a time, then up to `t`; `canonPath_edge`,
  `canonPath_count_le`, `canonPath_count_pos`.
* `canon_poincare`, `ReachHyp.up_poincare` (S105d): `θ·μ(↑u) ≤ Q(u, u.erase x)` gives
  `θ·Var ≤ 2·|C|·ℰ`. `canon_poincare_q0`, `ReachHyp.q0_poincare`, `ReachHyp.q0_poincare_const`,
  `ReachHyp.exists_q0`, `ReachHyp.exists_poincare` (S105c): the case `θ = q₀`, the constant
  `q₀/(2·|C|)`, and such a `q₀ > 0` exists. `ReachHyp.flow_facts`: what S105 asks of the chain.
* `directPath`, `paths_witness`: on the two-state kernel the one-edge paths return S104's constant
  `a + b`, attained.
-/

open Finset

namespace ReversibleJump

/-! ### S105a and S105b -/

/-- **A path**: its length `len` and its states `pt 0, …, pt len`; its edges are the ordered pairs
`(pt i, pt (i + 1))` for `i < len`. -/
structure StatePath (X : Type*) where
  len : ℕ
  pt : ℕ → X

section Paths

variable {X : Type*} [Fintype X] [DecidableEq X]

/-- `N_e(γ)`: how often the ordered pair `e` occurs among the edges of `γ`. -/
def StatePath.count (γ : StatePath X) (e : X × X) : ℕ :=
  ((range γ.len).filter fun i => (γ.pt i, γ.pt (i + 1)) = e).card

omit [Fintype X] [DecidableEq X] in
/-- **S105a, one path.** `(f(y) − f(x))² ≤ m·Σ_{i<m} (f(zᵢ₊₁) − f(zᵢ))²`, by the telescoping sum
along the path and the Cauchy–Schwarz inequality. -/
theorem path_sq_le (γ : StatePath X) (f : X → ℝ) :
    (f (γ.pt γ.len) - f (γ.pt 0)) ^ 2 ≤
      γ.len * ∑ i ∈ range γ.len, (f (γ.pt (i + 1)) - f (γ.pt i)) ^ 2 := by
  have ht := sum_range_sub (fun i => f (γ.pt i)) γ.len
  rw [← ht]
  have := sq_sum_le_card_mul_sum_sq (s := range γ.len)
    (f := fun i => f (γ.pt (i + 1)) - f (γ.pt i))
  simpa only [card_range] using this

/-- A sum over the edges of a path is a sum over ordered pairs weighted by their counts. -/
theorem sum_edges (γ : StatePath X) (h : X × X → ℝ) :
    ∑ i ∈ range γ.len, h (γ.pt i, γ.pt (i + 1)) = ∑ e, (γ.count e : ℝ) * h e := by
  rw [← sum_fiberwise' (range γ.len) (fun i => (γ.pt i, γ.pt (i + 1))) h]
  refine sum_congr rfl fun e _ => ?_
  rw [sum_const, nsmul_eq_mul]
  rfl

variable {μ : X → ℝ} {Q : X → X → ℝ}

/-- **S105b** (Levin and Peres, Theorem 13.20, with the comparison kernel that draws afresh from
`μ`). Let `Γ x y` be a path from `x` to `y` for every pair `x ≠ y` of states of positive mass, and
let every ordered pair `e` carry load `Σ_{x,y} μ(x)·μ(y)·|Γ_xy|·N_e(Γ_xy) ≤ B·Q(e)`. Then
`Var_μ(f) ≤ B·ℰ_Q(f)`. Neither symmetry of `Q` nor stationarity of `μ` is used. -/
theorem variance_le_paths (hμ0 : ∀ x, 0 ≤ μ x) (hμ : ∑ x, μ x = 1) (Γ : X → X → StatePath X)
    (hΓ : ∀ x y, x ≠ y → 0 < μ x → 0 < μ y →
      (Γ x y).pt 0 = x ∧ (Γ x y).pt (Γ x y).len = y)
    {B : ℝ} (hB : ∀ e : X × X,
      ∑ x, ∑ y, μ x * μ y * (Γ x y).len * (Γ x y).count e ≤ B * Q e.1 e.2)
    (f : X → ℝ) : variance μ f ≤ B * dirichletForm Q f := by
  set D : X × X → ℝ := fun e => (f e.2 - f e.1) ^ 2 with hD
  have hD0 : ∀ e, 0 ≤ D e := fun e => sq_nonneg _
  have hpair : ∀ x y, (f x - f y) ^ 2 * (μ x * μ y) ≤
      μ x * μ y * (Γ x y).len * ∑ e, ((Γ x y).count e : ℝ) * D e := by
    intro x y
    have hR : 0 ≤ μ x * μ y * (Γ x y).len * ∑ e, ((Γ x y).count e : ℝ) * D e :=
      mul_nonneg (mul_nonneg (mul_nonneg (hμ0 x) (hμ0 y)) (Nat.cast_nonneg _))
        (sum_nonneg fun e _ => mul_nonneg (Nat.cast_nonneg _) (hD0 e))
    by_cases hxy : x = y
    · subst hxy
      have : (f x - f x) ^ 2 * (μ x * μ x) = 0 := by ring
      rw [this]; exact hR
    rcases (hμ0 x).eq_or_lt with hx | hx
    · have : (f x - f y) ^ 2 * (μ x * μ y) = 0 := by rw [← hx]; ring
      rw [this]; exact hR
    rcases (hμ0 y).eq_or_lt with hy | hy
    · have : (f x - f y) ^ 2 * (μ x * μ y) = 0 := by rw [← hy]; ring
      rw [this]; exact hR
    obtain ⟨h0, h1⟩ := hΓ x y hxy hx hy
    have hpath := path_sq_le (Γ x y) f
    rw [h0, h1, sum_edges (Γ x y) D] at hpath
    calc (f x - f y) ^ 2 * (μ x * μ y) = (f y - f x) ^ 2 * (μ x * μ y) := by ring
      _ ≤ ((Γ x y).len * ∑ e, ((Γ x y).count e : ℝ) * D e) * (μ x * μ y) :=
          mul_le_mul_of_nonneg_right hpath (mul_nonneg (hμ0 x) (hμ0 y))
      _ = _ := by ring
  have hswap : ∑ x, ∑ y, μ x * μ y * (Γ x y).len * ∑ e, ((Γ x y).count e : ℝ) * D e =
      ∑ e, D e * ∑ x, ∑ y, μ x * μ y * (Γ x y).len * (Γ x y).count e := by
    calc _ = ∑ x, ∑ y, ∑ e, D e * (μ x * μ y * (Γ x y).len * (Γ x y).count e) := by
          refine sum_congr rfl fun x _ => sum_congr rfl fun y _ => ?_
          rw [mul_sum]
          exact sum_congr rfl fun e _ => by ring
      _ = ∑ x, ∑ e, ∑ y, D e * (μ x * μ y * (Γ x y).len * (Γ x y).count e) :=
          sum_congr rfl fun x _ => sum_comm
      _ = ∑ e, ∑ x, ∑ y, D e * (μ x * μ y * (Γ x y).len * (Γ x y).count e) := sum_comm
      _ = _ := sum_congr rfl fun e _ => by
          rw [mul_sum]
          exact sum_congr rfl fun x _ => by rw [mul_sum]
  have hform : ∑ e, D e * Q e.1 e.2 = ∑ x, ∑ y, (f x - f y) ^ 2 * Q x y := by
    rw [Fintype.sum_prod_type]
    exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by simp only [hD]; ring
  have hvar : variance μ f = (1 / 2) * ∑ x, ∑ y, (f x - f y) ^ 2 * (μ x * μ y) := by
    rw [variance_eq_form hμ]
    rfl
  have hmain : ∑ x, ∑ y, (f x - f y) ^ 2 * (μ x * μ y) ≤ B * ∑ x, ∑ y, (f x - f y) ^ 2 * Q x y := by
    calc _ ≤ ∑ x, ∑ y, μ x * μ y * (Γ x y).len * ∑ e, ((Γ x y).count e : ℝ) * D e :=
          sum_le_sum fun x _ => sum_le_sum fun y _ => hpair x y
      _ = ∑ e, D e * ∑ x, ∑ y, μ x * μ y * (Γ x y).len * (Γ x y).count e := hswap
      _ ≤ ∑ e, D e * (B * Q e.1 e.2) :=
          sum_le_sum fun e _ => mul_le_mul_of_nonneg_left (hB e) (hD0 e)
      _ = B * ∑ x, ∑ y, (f x - f y) ^ 2 * Q x y := by
          rw [← hform, mul_sum]
          exact sum_congr rfl fun e _ => by ring
  rw [hvar, dirichletForm]
  linarith

/-- **S105b, the constant.** For `B > 0`, `1/B` is a Poincaré constant. -/
theorem paths_poincare (hμ0 : ∀ x, 0 ≤ μ x) (hμ : ∑ x, μ x = 1) (Γ : X → X → StatePath X)
    (hΓ : ∀ x y, x ≠ y → 0 < μ x → 0 < μ y →
      (Γ x y).pt 0 = x ∧ (Γ x y).pt (Γ x y).len = y)
    {B : ℝ} (hBpos : 0 < B) (hB : ∀ e : X × X,
      ∑ x, ∑ y, μ x * μ y * (Γ x y).len * (Γ x y).count e ≤ B * Q e.1 e.2) :
    Poincare Q μ (1 / B) := by
  refine ⟨(one_div_pos.2 hBpos).le, fun f => ?_⟩
  have := variance_le_paths hμ0 hμ Γ hΓ hB f
  rw [one_div, inv_mul_le_iff₀ hBpos]
  exact this

end Paths

/-! ### Canonical paths through the knot-free configuration -/

section Canonical

variable {C : Type*} [Fintype C] [DecidableEq C]

omit [Fintype C] in
theorem dropOne_subset (s : Finset C) : dropOne s ⊆ s := by
  unfold dropOne
  split_ifs
  · exact erase_subset _ _
  · exact empty_subset _

omit [Fintype C] in
theorem iterate_dropOne_subset (s : Finset C) : ∀ k, dropOne^[k] s ⊆ s
  | 0 => Subset.refl _
  | k + 1 => by
      rw [Function.iterate_succ_apply']
      exact (dropOne_subset _).trans (iterate_dropOne_subset s k)

omit [Fintype C] in
theorem card_iterate_dropOne (s : Finset C) : ∀ k, (dropOne^[k] s).card = s.card - k
  | 0 => rfl
  | k + 1 => by
      rw [Function.iterate_succ_apply', card_dropOne, card_iterate_dropOne s k]
      omega

omit [Fintype C] in
theorem iterate_dropOne_card (s : Finset C) : dropOne^[s.card] s = ∅ := by
  rw [← card_eq_zero, card_iterate_dropOne, Nat.sub_self]

omit [Fintype C] in
theorem dropOne_eq_erase {u : Finset C} (hu : u.Nonempty) : ∃ x ∈ u, dropOne u = u.erase x := by
  refine ⟨hu.choose, hu.choose_spec, ?_⟩
  unfold dropOne
  rw [dif_pos hu]

omit [Fintype C] in
/-- A removal is never also an addition. -/
theorem not_down_up {u v : Finset C} (hv : v.Nonempty) (h1 : u = dropOne v)
    (h2 : dropOne u = v) : False := by
  have a := congrArg card h1
  have b := congrArg card h2
  rw [card_dropOne] at a b
  have := card_pos.2 hv
  omega

/-- **The canonical path** from `s` to `t`: down to `∅` one knot at a time, then up to `t` along
the reverse of `t`'s way down. Its length is `|s| + |t|`. -/
noncomputable def canonPath (s t : Finset C) : StatePath (Finset C) where
  len := s.card + t.card
  pt i := if i ≤ s.card then dropOne^[i] s else dropOne^[s.card + t.card - i] t

omit [Fintype C] in
theorem canonPath_start (s t : Finset C) : (canonPath s t).pt 0 = s := by
  simp [canonPath]

omit [Fintype C] in
theorem canonPath_up (s t : Finset C) {i : ℕ} (hi : s.card ≤ i) :
    (canonPath s t).pt i = dropOne^[s.card + t.card - i] t := by
  simp only [canonPath]
  split_ifs with h
  · have : i = s.card := le_antisymm h hi
    subst this
    rw [iterate_dropOne_card, Nat.add_sub_cancel_left, iterate_dropOne_card]
  · rfl

omit [Fintype C] in
theorem canonPath_end (s t : Finset C) : (canonPath s t).pt (canonPath s t).len = t := by
  rw [canonPath_up s t (i := (canonPath s t).len) (Nat.le_add_right s.card t.card)]
  change dropOne^[s.card + t.card - (s.card + t.card)] t = t
  rw [Nat.sub_self]
  rfl

omit [Fintype C] in
/-- Each edge of a canonical path is a removal on the way down or an addition on the way up. -/
theorem canonPath_edge (s t : Finset C) {i : ℕ} (hi : i < s.card + t.card) :
    (∃ u, u ⊆ s ∧ u.Nonempty ∧ u.card + i = s.card ∧
      ((canonPath s t).pt i, (canonPath s t).pt (i + 1)) = (u, dropOne u)) ∨
    (∃ v, v ⊆ t ∧ v.Nonempty ∧ v.card + s.card = i + 1 ∧
      ((canonPath s t).pt i, (canonPath s t).pt (i + 1)) = (dropOne v, v)) := by
  by_cases h : i < s.card
  · left
    refine ⟨dropOne^[i] s, iterate_dropOne_subset s i, ?_, ?_, ?_⟩
    · rw [← card_pos, card_iterate_dropOne]; omega
    · rw [card_iterate_dropOne]; omega
    · simp only [canonPath]
      rw [if_pos h.le, if_pos (show i + 1 ≤ s.card by omega), Function.iterate_succ_apply']
  · right
    rw [not_lt] at h
    refine ⟨dropOne^[s.card + t.card - (i + 1)] t, iterate_dropOne_subset t _, ?_, ?_, ?_⟩
    · rw [← card_pos, card_iterate_dropOne]; omega
    · rw [card_iterate_dropOne]; omega
    · rw [canonPath_up s t h, canonPath_up s t (show s.card ≤ i + 1 by omega)]
      have : s.card + t.card - i = (s.card + t.card - (i + 1)) + 1 := by omega
      rw [this, Function.iterate_succ_apply']

omit [Fintype C] in
/-- No edge occurs twice on a canonical path. -/
theorem canonPath_count_le (s t : Finset C) (e : Finset C × Finset C) :
    (canonPath s t).count e ≤ 1 := by
  rw [StatePath.count, card_le_one]
  intro i hi j hj
  rw [mem_filter, mem_range] at hi hj
  rcases canonPath_edge s t hi.1 with ⟨u, -, -, hcu, he⟩ | ⟨v, -, hv, hcv, he⟩ <;>
    rcases canonPath_edge s t hj.1 with ⟨u', -, -, hcu', he'⟩ | ⟨v', -, hv', hcv', he'⟩ <;>
    rw [hi.2] at he <;> rw [hj.2] at he' <;> have hee := he.symm.trans he'
  · have : u = u' := congrArg Prod.fst hee
    subst this; omega
  · exact (not_down_up hv' (congrArg Prod.fst hee) (congrArg Prod.snd hee)).elim
  · exact (not_down_up hv (congrArg Prod.fst hee.symm) (congrArg Prod.snd hee.symm)).elim
  · have : v = v' := congrArg Prod.snd hee
    subst this; omega

omit [Fintype C] in
/-- An edge used by the canonical path from `s` to `t` is a removal from a subset of `s` or an
addition into a subset of `t`. -/
theorem canonPath_count_pos {s t : Finset C} {e : Finset C × Finset C}
    (h : 0 < (canonPath s t).count e) :
    (e.1 ⊆ s ∧ e.1.Nonempty ∧ e.2 = dropOne e.1) ∨
      (e.2 ⊆ t ∧ e.2.Nonempty ∧ e.1 = dropOne e.2) := by
  obtain ⟨i, hi⟩ := card_pos.1 h
  rw [mem_filter, mem_range] at hi
  rcases canonPath_edge s t hi.1 with ⟨u, hus, hu, -, he⟩ | ⟨v, hvt, hv, -, he⟩
  · left; rw [hi.2] at he; subst he; exact ⟨hus, hu, rfl⟩
  · right; rw [hi.2] at he; subst he; exact ⟨hvt, hv, rfl⟩

/-- One pair's share of a load: at most `a·N` when the pair uses the edge, else nothing. -/
theorem load_term_le {a : ℝ} (ha : 0 ≤ a) {L n N : ℕ} (hL : L ≤ N) (hn : n ≤ 1) {P : Prop}
    [Decidable P] (hP : 0 < n → P) : a * L * n ≤ if P then a * N else 0 := by
  split_ifs with hp
  · calc a * L * n ≤ a * N * 1 :=
          mul_le_mul (mul_le_mul_of_nonneg_left (by exact_mod_cast hL) ha)
            (by exact_mod_cast hn) (Nat.cast_nonneg _) (mul_nonneg ha (Nat.cast_nonneg _))
      _ = a * N := mul_one _
  · have : n = 0 := by
      by_contra hne
      exact hp (hP (Nat.pos_of_ne_zero hne))
    simp [this]

variable {F : Set (Finset C)} {μ : Finset C → ℝ} {Q : Finset C → Finset C → ℝ}

/-- `μ(↑u)`: the mass of the sets that contain `u`. -/
def upMass (μ : Finset C → ℝ) (u : Finset C) : ℝ := ∑ s ∈ univ.filter (u ⊆ ·), μ s

theorem upMass_le (hμ0 : ∀ s, 0 ≤ μ s) (hμ : ∑ s, μ s = 1) (u : Finset C) : upMass μ u ≤ 1 := by
  rw [← hμ]
  exact sum_le_sum_of_subset_of_nonneg (filter_subset _ _) fun s _ _ => hμ0 s

/-- Off a down-closed family carrying all the mass, the sets above `u` carry none. -/
theorem upMass_eq_zero (hF : DownClosed F) (hμ0 : ∀ s, 0 ≤ μ s) (hμF : ∀ s, 0 < μ s → s ∈ F)
    {u : Finset C} (hu : u ∉ F) : upMass μ u = 0 := by
  refine sum_eq_zero fun s hs => ?_
  rw [mem_filter] at hs
  rcases (hμ0 s).eq_or_lt with h | h
  · exact h.symm
  · exact (hu (hF s (hμF s h) u hs.2)).elim

/-- **S105d** (S105b with the loads counted). On a down-closed family `F` that carries all the
mass, a symmetric nonnegative flow with `θ·μ(↑u) ≤ Q(u, u.erase x)` for every `u ∈ F` and `x ∈ u`
gives `θ·Var_μ(f) ≤ 2·|C|·ℰ_Q(f)`. A removal out of `u` is used only by the canonical paths that
start above `u`, and an addition into `u` only by those that end above `u`. -/
theorem canon_poincare (hF : DownClosed F) (hμ0 : ∀ s, 0 ≤ μ s) (hμ : ∑ s, μ s = 1)
    (hμF : ∀ s, 0 < μ s → s ∈ F) (hQ0 : ∀ s t, 0 ≤ Q s t) (hQ : ∀ s t, Q s t = Q t s)
    {θ : ℝ} (hθ : 0 < θ) (hup : ∀ u ∈ F, ∀ x ∈ u, θ * upMass μ u ≤ Q u (u.erase x))
    (f : Finset C → ℝ) :
    θ * variance μ f ≤ 2 * Fintype.card C * dirichletForm Q f := by
  classical
  set N : ℕ := 2 * Fintype.card C with hN
  have hlen : ∀ s t : Finset C, (canonPath s t).len ≤ N := fun s t => by
    change s.card + t.card ≤ N
    have := card_le_univ s
    have := card_le_univ t
    omega
  have hmass : ∀ (P : Finset C → Prop) [DecidablePred P],
      ∑ s, ∑ t, (if P s then μ s * μ t * N else 0) = N * ∑ s ∈ univ.filter P, μ s := by
    intro P _
    rw [sum_filter, mul_sum]
    refine sum_congr rfl fun s _ => ?_
    split_ifs
    · rw [← sum_mul, ← mul_sum, hμ]; ring
    · simp
  have hmass' : ∀ (P : Finset C → Prop) [DecidablePred P],
      ∑ s, ∑ t, (if P t then μ s * μ t * N else 0) = N * ∑ t ∈ univ.filter P, μ t := by
    intro P _
    rw [sum_comm, ← hmass P]
    exact sum_congr rfl fun t _ => sum_congr rfl fun s _ => by
      split_ifs <;> ring
  -- the bound on a used removal, and on a used addition
  have hdown : ∀ u w : Finset C, u.Nonempty → w = dropOne u → θ * upMass μ u ≤ Q u w := by
    intro u w hu hw
    by_cases huF : u ∈ F
    · obtain ⟨x, hx, hux⟩ := dropOne_eq_erase hu
      rw [hw, hux]
      exact hup u huF x hx
    · rw [upMass_eq_zero hF hμ0 hμF huF, mul_zero]
      exact hQ0 u w
  have hload : ∀ e : Finset C × Finset C, ∑ s, ∑ t, μ s * μ t * (canonPath s t).len *
      (canonPath s t).count e ≤ N / θ * Q e.1 e.2 := by
    intro e
    by_cases hP1 : e.1.Nonempty ∧ e.2 = dropOne e.1
    · have hle : ∀ s t, μ s * μ t * (canonPath s t).len * (canonPath s t).count e ≤
          if e.1 ⊆ s then μ s * μ t * N else 0 := fun s t =>
        load_term_le (mul_nonneg (hμ0 s) (hμ0 t)) (hlen s t) (canonPath_count_le s t e)
          fun hpos => by
            rcases canonPath_count_pos hpos with h | h
            · exact h.1
            · exact (not_down_up h.2.1 h.2.2 hP1.2.symm).elim
      calc _ ≤ ∑ s, ∑ t, (if e.1 ⊆ s then μ s * μ t * N else 0) :=
            sum_le_sum fun s _ => sum_le_sum fun t _ => hle s t
        _ = N * upMass μ e.1 := hmass _
        _ ≤ N / θ * Q e.1 e.2 := by
            rw [div_mul_eq_mul_div, le_div_iff₀ hθ, mul_assoc, mul_comm (upMass μ e.1) θ]
            exact mul_le_mul_of_nonneg_left (hdown e.1 e.2 hP1.1 hP1.2) (Nat.cast_nonneg _)
    by_cases hP2 : e.2.Nonempty ∧ e.1 = dropOne e.2
    · have hle : ∀ s t, μ s * μ t * (canonPath s t).len * (canonPath s t).count e ≤
          if e.2 ⊆ t then μ s * μ t * N else 0 := fun s t =>
        load_term_le (mul_nonneg (hμ0 s) (hμ0 t)) (hlen s t) (canonPath_count_le s t e)
          fun hpos => by
            rcases canonPath_count_pos hpos with h | h
            · exact (hP1 ⟨h.2.1, h.2.2⟩).elim
            · exact h.1
      calc _ ≤ ∑ s, ∑ t, (if e.2 ⊆ t then μ s * μ t * N else 0) :=
            sum_le_sum fun s _ => sum_le_sum fun t _ => hle s t
        _ = N * upMass μ e.2 := hmass' _
        _ ≤ N / θ * Q e.1 e.2 := by
            rw [div_mul_eq_mul_div, le_div_iff₀ hθ, mul_assoc, mul_comm (upMass μ e.2) θ, hQ]
            exact mul_le_mul_of_nonneg_left (hdown e.2 e.1 hP2.1 hP2.2) (Nat.cast_nonneg _)
    · have hzero : ∀ s t, (canonPath s t).count e = 0 := fun s t => by
        by_contra hne
        rcases canonPath_count_pos (Nat.pos_of_ne_zero hne) with h | h
        · exact hP1 ⟨h.2.1, h.2.2⟩
        · exact hP2 ⟨h.2.1, h.2.2⟩
      simp only [hzero, Nat.cast_zero, mul_zero, sum_const_zero]
      exact mul_nonneg (div_nonneg (Nat.cast_nonneg _) hθ.le) (hQ0 _ _)
  have hv := variance_le_paths hμ0 hμ canonPath
    (fun s t _ _ _ => ⟨canonPath_start s t, canonPath_end s t⟩) hload f
  have hN' : ((N : ℕ) : ℝ) = 2 * Fintype.card C := by rw [hN]; push_cast; ring
  rw [← hN']
  calc θ * variance μ f ≤ θ * (N / θ * dirichletForm Q f) := mul_le_mul_of_nonneg_left hv hθ.le
    _ = N * dirichletForm Q f := by field_simp

/-- **S105c on an abstract chain.** A `q₀ > 0` at most every removal's flow gives
`q₀·Var_μ(f) ≤ 2·|C|·ℰ_Q(f)`: S105d with `θ = q₀`, since `μ(↑u) ≤ 1`. -/
theorem canon_poincare_q0 (hF : DownClosed F) (hμ0 : ∀ s, 0 ≤ μ s) (hμ : ∑ s, μ s = 1)
    (hμF : ∀ s, 0 < μ s → s ∈ F) (hQ0 : ∀ s t, 0 ≤ Q s t) (hQ : ∀ s t, Q s t = Q t s)
    {q₀ : ℝ} (hq₀ : 0 < q₀) (hq : ∀ s ∈ F, ∀ x ∈ s, q₀ ≤ Q s (s.erase x)) (f : Finset C → ℝ) :
    q₀ * variance μ f ≤ 2 * Fintype.card C * dirichletForm Q f :=
  canon_poincare hF hμ0 hμ hμF hQ0 hQ hq₀ (fun u hu x hx =>
    (mul_le_of_le_one_right hq₀.le (upMass_le hμ0 hμ u)).trans (hq u hu x hx)) f

end Canonical

/-! ### S105c and S105d at S99b's chain -/

section Chain

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {π : Finset C → ℝ} {w : J → Finset C → ℝ} {q : J → Finset C → Finset C → ℝ} {rev : J → J}
  {F : Set (Finset C)} {b d : J}

/-- The facts S105 asks of S99b's chain under its normalized target `μ = π/Σπ` with the flow
`Q(s, t) = μ(s)·K(s, t)`: `μ` is a probability vector carried by `F`, and `Q` is nonnegative and
symmetric. -/
theorem ReachHyp.flow_facts (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (h0 : ∅ ∈ F) :
    (∀ s, 0 ≤ π s / ∑ u, π u) ∧ (∑ s, π s / ∑ u, π u = 1) ∧
      (∀ s, 0 < π s / ∑ u, π u → s ∈ F) ∧
      (∀ s t, 0 ≤ flow (fun s => π s / ∑ u, π u) (kernelMatrix π w q rev) s t) ∧
      (∀ s t, flow (fun s => π s / ∑ u, π u) (kernelMatrix π w q rev) s t =
        flow (fun s => π s / ∑ u, π u) (kernelMatrix π w q rev) t s) := by
  have hZ : 0 < ∑ u, π u := lt_of_lt_of_le ((h.target_pos ∅).2 h0)
    (single_le_sum (fun u _ => h.target_nonneg u) (mem_univ ∅))
  refine ⟨fun s => div_nonneg (h.target_nonneg s) hZ.le, by rw [← sum_div, div_self hZ.ne'],
    fun s hs => (h.target_pos s).1 ((div_pos_iff_of_pos_right hZ).1 hs),
    fun s t => mul_nonneg (div_nonneg (h.target_nonneg s) hZ.le) (h.kernel_nonneg s t),
    fun s t => ?_⟩
  simp only [flow, div_mul_eq_mul_div]
  congr 1
  exact moveKernel_detailed_balance hrev h.target_nonneg h.w_nonneg h.q_nonneg s t

/-- **S105d at S99b's chain.** -/
theorem ReachHyp.up_poincare (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (h0 : ∅ ∈ F) {θ : ℝ} (hθ : 0 < θ)
    (hup : ∀ u ∈ F, ∀ x ∈ u, θ * upMass (fun s => π s / ∑ v, π v) u ≤
      flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev) u (u.erase x))
    (f : Finset C → ℝ) :
    θ * variance (fun s => π s / ∑ v, π v) f ≤
      2 * Fintype.card C *
        dirichletForm (flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev)) f :=
  have hf := h.flow_facts hrev h0
  canon_poincare h.down hf.1 hf.2.1 hf.2.2.1 hf.2.2.2.1 hf.2.2.2.2 hθ hup f

/-- **S105c** (Levin and Peres, Corollary 13.21, through `∅`). Under `ReachHyp` with an involutive
reverse and `∅ ∈ F`, a `q₀ > 0` at most `Q(s, s.erase x)` for every `s ∈ F` and `x ∈ s` gives
`q₀·Var_μ(f) ≤ 2·|C|·ℰ_Q(f)`. -/
theorem ReachHyp.q0_poincare (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (h0 : ∅ ∈ F) {q₀ : ℝ} (hq₀ : 0 < q₀)
    (hq : ∀ s ∈ F, ∀ x ∈ s,
      q₀ ≤ flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev) s (s.erase x))
    (f : Finset C → ℝ) :
    q₀ * variance (fun s => π s / ∑ v, π v) f ≤
      2 * Fintype.card C *
        dirichletForm (flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev)) f :=
  have hf := h.flow_facts hrev h0
  canon_poincare_q0 h.down hf.1 hf.2.1 hf.2.2.1 hf.2.2.2.1 hf.2.2.2.2 hq₀ hq f

/-- **S105c, existence.** Such a `q₀` exists: the least flow of a removal inside `F`. -/
theorem ReachHyp.exists_q0 (h : ReachHyp F π w q rev b d) (h0 : ∅ ∈ F) :
    ∃ q₀ > 0, ∀ s ∈ F, ∀ x ∈ s,
      q₀ ≤ flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev) s (s.erase x) := by
  classical
  have hZ : 0 < ∑ u, π u := lt_of_lt_of_le ((h.target_pos ∅).2 h0)
    (single_le_sum (fun u _ => h.target_nonneg u) (mem_univ ∅))
  have hpos : ∀ s ∈ F, ∀ x ∈ s,
      0 < flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev) s (s.erase x) :=
    fun s hs x hx => mul_pos (div_pos ((h.target_pos s).2 hs) hZ) (h.death_pos hs hx)
  set T := (univ : Finset (Finset C × C)).filter fun p => p.1 ∈ F ∧ p.2 ∈ p.1
  by_cases hT : T.Nonempty
  · obtain ⟨p, hp, hmin⟩ := T.exists_min_image
      (fun p => flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev) p.1 (p.1.erase p.2)) hT
    have hp' := (mem_filter.1 hp).2
    exact ⟨_, hpos p.1 hp'.1 p.2 hp'.2, fun s hs x hx =>
      hmin (s, x) (mem_filter.2 ⟨mem_univ _, hs, hx⟩)⟩
  · exact ⟨1, one_pos, fun s hs x hx => (hT ⟨(s, x), mem_filter.2 ⟨mem_univ _, hs, hx⟩⟩).elim⟩

/-- **S105c, the constant.** `q₀/(2·|C|)` is a Poincaré constant of the chain. -/
theorem ReachHyp.q0_poincare_const (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (h0 : ∅ ∈ F) {q₀ : ℝ} (hq₀ : 0 < q₀)
    (hq : ∀ s ∈ F, ∀ x ∈ s,
      q₀ ≤ flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev) s (s.erase x)) :
    Poincare (flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev)) (fun s => π s / ∑ v, π v)
      (q₀ / (2 * Fintype.card C)) := by
  have hf := h.flow_facts hrev h0
  refine ⟨div_nonneg hq₀.le (by positivity), fun f => ?_⟩
  have hE := form_nonneg (fun s t _ => hf.2.2.2.1 s t) f
  rcases (Nat.zero_le (Fintype.card C)).eq_or_lt with hC | hC
  · rw [← hC]
    simpa using hE
  · have := h.q0_poincare hrev h0 hq₀ hq f
    have hC' : (0 : ℝ) < 2 * Fintype.card C := by positivity
    rw [div_mul_eq_mul_div, div_le_iff₀ hC']
    linarith

/-- **S105c, a positive constant.** With at least one candidate, the chain has a positive
Poincaré constant. -/
theorem ReachHyp.exists_poincare (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (h0 : ∅ ∈ F) (hC : 0 < Fintype.card C) :
    ∃ c > 0, Poincare (flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev))
      (fun s => π s / ∑ v, π v) c := by
  obtain ⟨q₀, hq₀, hq⟩ := h.exists_q0 h0
  exact ⟨_, div_pos hq₀ (by positivity), h.q0_poincare_const hrev h0 hq₀ hq⟩

end Chain

/-! ### S105b's witness -/

section Direct

variable {X : Type*} [DecidableEq X]

/-- The one-edge path from `x` to `y`, and the empty path at `x = y`. -/
def directPath (x y : X) : StatePath X :=
  if x = y then ⟨0, fun _ => x⟩ else ⟨1, fun i => if i = 0 then x else y⟩

theorem directPath_load (x y : X) (e : X × X) :
    ((directPath x y).len : ℝ) * (directPath x y).count e =
      if x ≠ y ∧ (x, y) = e then 1 else 0 := by
  by_cases hxy : x = y
  · simp [directPath, hxy, StatePath.count]
  · by_cases he : (x, y) = e
    · simp [directPath, hxy, StatePath.count, he, filter_singleton]
    · simp [directPath, hxy, StatePath.count, he]

end Direct

/-- **S105b's witness.** On the two-state kernel of S104 with `0 < a, b ≤ 1`, the one-edge paths
load each edge `(x, y)`, `x ≠ y`, with `μ(x)·μ(y)`, which is `B·Q(x, y)` for `B = 1/(a + b)`. So
(b) returns S104's constant `a + b`, and `two_poincare_eq` shows it attained. -/
theorem paths_witness {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (ha1 : a ≤ 1) (hb1 : b ≤ 1) :
    (∀ e : Fin 2 × Fin 2, ∑ x, ∑ y, twoLaw a b x * twoLaw a b y * (directPath x y).len *
        (directPath x y).count e ≤
      1 / (a + b) * flow (twoLaw a b) (twoKernel a b) e.1 e.2) ∧
    Poincare (flow (twoLaw a b) (twoKernel a b)) (twoLaw a b) (a + b) ∧
    ∀ f, (a + b) * variance (twoLaw a b) f =
      dirichletForm (flow (twoLaw a b) (twoKernel a b)) f := by
  have hab : 0 < a + b := by linarith
  have hB : ∀ e : Fin 2 × Fin 2, ∑ x, ∑ y, twoLaw a b x * twoLaw a b y * (directPath x y).len *
      (directPath x y).count e ≤ 1 / (a + b) * flow (twoLaw a b) (twoKernel a b) e.1 e.2 := by
    intro e
    simp only [mul_assoc, directPath_load]
    rcases e with ⟨i, j⟩
    have h1a : 0 ≤ 1 - a := by linarith
    have h1b : 0 ≤ 1 - b := by linarith
    fin_cases i <;> fin_cases j <;>
      simp [Fin.sum_univ_two, flow, twoLaw, twoKernel] <;> field_simp <;> nlinarith
  have hP := paths_poincare (twoLaw_nonneg ha.le hb.le) (twoLaw_sum hab) directPath
    (fun x y hxy _ _ => by simp [directPath, hxy]) (one_div_pos.2 hab) hB
  rw [one_div_one_div] at hP
  exact ⟨hB, hP, two_poincare_eq hab⟩

end ReversibleJump
