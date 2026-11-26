import Enthymemata.ReversibleJump.BottleneckLower

/-!
# Mixing from the two-step constant (S118)

Statement S118 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, the content of
Levin and Peres, Theorem 12.4, on a Poincaré constant of `P²`'s flow in place of the absolute gap.
The form of `P²` is `‖u‖² − ‖Pu‖²`, so its Poincaré constant `c₂` contracts the functions of mean
zero by `1 − c₂` per step, and the distance to `μ` from `x` follows through the function
`1_x/μ(x) − 1`.

* `RevChain.pow`, `RevChain.form_sq`, `RevChain.contract` (S118a).
* `RevChain.tv_sq_le` (S118b): `(Σ_y |Pᵗ(x, y) − μ(y)|)² ≤ (1 − c₂)ᵗ·(1/μ(x) − 1)`.
* `RevChain.two_step_of_stays`, `RevChain.two_step_lazy` (S118c): stays of at least `a` turn a
  Poincaré constant `c` of `P` into `2·a·c` for `P²`.
* `stayPath`, `pairPath`, `pairPath_count_le`, `pairPath_flow`, `pair_poincare` (S118d): the
  canonical path of S105 with one stay at `∅` where the parity needs it, taken two steps at a time.
  Each two-step edge carries `K²`-flow at least `q₀·min(q₀, σ)` and occurs at most once, so S105b
  gives `K²` the constant `q₀·min(q₀, σ)/(|C| + 1)`.
* `ReachHyp.two_step_rate`, `ReachHyp.two_step_poincare`, `ReachHyp.one_stay_rate` (S118d and e):
  S99b's chain from an admitted start, on a given `c₂` and on (d)'s.
* `two_step_witness`: the two-state kernel, `c₂ = 1 − (1 − a − b)²`, (b) attained at `a = b`.
  `one_stay_witness`: (d)'s hypotheses hold together at the two-point chain.
-/

open Finset

namespace ReversibleJump

section TwoStep

variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ} {μ : X → ℝ}

/-- `Pᵗ` is reversible for `μ` too. -/
theorem RevChain.pow (hP : RevChain P μ) : ∀ t : ℕ, RevChain (P ^ t) μ := by
  intro t
  refine ⟨matPow_nonneg hP.nonneg t, matPow_row_sum hP.row_sum t, hP.mu_nonneg, hP.mu_sum, ?_⟩
  induction t with
  | zero =>
    intro x y
    simp only [pow_zero, Matrix.one_apply]
    split_ifs with h h' h'
    · subst h; ring
    · exact absurd h.symm h'
    · exact absurd h'.symm h
    · ring
  | succ t ih =>
    intro x y
    rw [pow_succ, Matrix.mul_apply, Matrix.mul_apply, mul_sum, mul_sum]
    calc ∑ z, μ x * ((P ^ t) x z * P z y) = ∑ z, (μ z * (P ^ t) z x) * P z y :=
          sum_congr rfl fun z _ => by rw [← ih x z]; ring
      _ = ∑ z, (P ^ t) z x * (μ y * P y z) :=
          sum_congr rfl fun z _ => by rw [← hP.rev z y]; ring
      _ = μ y * ∑ z, P y z * (P ^ t) z x := by
          rw [mul_sum]; exact sum_congr rfl fun z _ => by ring
      _ = μ y * ∑ z, (P ^ t) y z * P z x := by
          congr 1
          have h1 : (P * P ^ t) y x = (P ^ t * P) y x := by rw [← pow_succ, ← pow_succ']
          simpa only [Matrix.mul_apply] using h1
      _ = ∑ z, μ y * ((P ^ t) y z * P z x) := by rw [mul_sum]

/-- **S118a, the form.** The form of `P²`'s flow is `‖u‖² − ‖Pu‖²`. -/
theorem RevChain.form_sq (hP : RevChain P μ) (u : X → ℝ) :
    dirichletForm (flow μ (P ^ 2 : Matrix X X ℝ)) u =
      wInner μ u u - wInner μ (P.mulVec u) (P.mulVec u) := by
  rw [(hP.pow 2).form_eq, sq, ← Matrix.mulVec_mulVec, hP.selfAdj u (P.mulVec u)]

/-- One step of the contraction: `‖Pv‖² ≤ (1 − c₂)·‖v‖²` for `μ(v) = 0`. -/
theorem RevChain.contract_one (hP : RevChain P μ) {c₂ : ℝ}
    (hc : Poincare (flow μ (P ^ 2 : Matrix X X ℝ)) μ c₂) {v : X → ℝ} (hv : mean μ v = 0) :
    wInner μ (P.mulVec v) (P.mulVec v) ≤ (1 - c₂) * wInner μ v v := by
  have h := hc.2 v
  rw [hP.form_sq, variance, hv] at h
  linarith

/-- **S118a, the contraction.** `‖Pᵗu‖² ≤ (1 − c₂)ᵗ·‖u‖²` for `μ(u) = 0`. -/
theorem RevChain.contract (hP : RevChain P μ) {c₂ : ℝ}
    (hc : Poincare (flow μ (P ^ 2 : Matrix X X ℝ)) μ c₂)
    {u : X → ℝ} (hu : mean μ u = 0) (t : ℕ) :
    wInner μ ((P ^ t).mulVec u) ((P ^ t).mulVec u) ≤ (1 - c₂) ^ t * wInner μ u u := by
  have hmean : ∀ s : ℕ, mean μ ((P ^ s).mulVec u) = 0 := fun s => by
    rw [mean_mulVec_of_stationary (fun y => matPow_stationary hP.stationary s y), hu]
  have hstep : ∀ s : ℕ, (P ^ (s + 1)).mulVec u = P.mulVec ((P ^ s).mulVec u) := fun s => by
    rw [pow_succ', Matrix.mulVec_mulVec]
  rcases (wInner_self_nonneg hP.mu_nonneg u).eq_or_lt with h0 | h0
  · -- `‖u‖ = 0`: every power keeps it zero
    have hz : ∀ s : ℕ, wInner μ ((P ^ s).mulVec u) ((P ^ s).mulVec u) ≤ 0 := by
      intro s
      induction s with
      | zero => simp only [pow_zero, Matrix.one_mulVec]; rw [← h0]
      | succ s ih => rw [hstep]; exact (hP.norm_mulVec_le _).trans ih
    rw [← h0, mul_zero]
    exact hz t
  · have hc1 : 0 ≤ 1 - c₂ := by
      have := hP.contract_one hc hu
      have h1 := wInner_self_nonneg hP.mu_nonneg (P.mulVec u)
      by_contra hneg
      push Not at hneg
      nlinarith
    induction t with
    | zero => simp
    | succ s ih =>
      rw [hstep, pow_succ]
      calc wInner μ (P.mulVec ((P ^ s).mulVec u)) (P.mulVec ((P ^ s).mulVec u))
          ≤ (1 - c₂) * wInner μ ((P ^ s).mulVec u) ((P ^ s).mulVec u) :=
            hP.contract_one hc (hmean s)
        _ ≤ (1 - c₂) * ((1 - c₂) ^ s * wInner μ u u) := mul_le_mul_of_nonneg_left ih hc1
        _ = (1 - c₂) ^ s * (1 - c₂) * wInner μ u u := by ring

/-- **S118b.** For `x` of positive mass and every `t`,
`(Σ_y |Pᵗ(x, y) − μ(y)|)² ≤ (1 − c₂)ᵗ·(1/μ(x) − 1)`. -/
theorem RevChain.tv_sq_le (hP : RevChain P μ) {c₂ : ℝ}
    (hc : Poincare (flow μ (P ^ 2 : Matrix X X ℝ)) μ c₂)
    {x : X} (hx : 0 < μ x) (t : ℕ) :
    (∑ y, |(P ^ t) x y - μ y|) ^ 2 ≤ (1 - c₂) ^ t * (1 / μ x - 1) := by
  set g : X → ℝ := fun z => (if z = x then 1 / μ x else 0) - 1 with hg
  have hgmean : mean μ g = 0 := by
    simp only [mean, hg, mul_sub, sum_sub_distrib, mul_ite, mul_zero, sum_ite_eq', mem_univ,
      if_true, mul_one, hP.mu_sum]
    field_simp
    ring
  have hgnorm : wInner μ g g = 1 / μ x - 1 := by
    have e : ∀ z, μ z * g z * g z = (if z = x then 1 / μ x - 2 else 0) + μ z := fun z => by
      simp only [hg]
      split_ifs with h
      · subst h; field_simp; ring
      · ring
    simp only [wInner, e, sum_add_distrib, sum_ite_eq', mem_univ, if_true, hP.mu_sum]
    ring
  -- `Pᵗ(x, y) − μ(y) = μ(y)·(Pᵗg)(y)`
  have hrev := (hP.pow t).rev
  have hpt : ∀ y, (P ^ t) x y - μ y = μ y * (P ^ t).mulVec g y := fun y => by
    simp only [mulVec_eq_sum, hg, mul_sub, sum_sub_distrib, mul_ite, mul_zero, sum_ite_eq',
      mem_univ, if_true, mul_one, matPow_row_sum hP.row_sum t y]
    have := hrev x y
    field_simp
    linarith
  have hcs := weighted_cs (univ : Finset X) (w := μ) (a := fun _ => 1)
    (b := fun y => |(P ^ t).mulVec g y|) fun y _ => hP.mu_nonneg y
  simp only [mul_one, one_pow, sq_abs, hP.mu_sum, one_mul] at hcs
  have hsum : ∑ y, |(P ^ t) x y - μ y| = ∑ y, μ y * |(P ^ t).mulVec g y| :=
    sum_congr rfl fun y _ => by rw [hpt, abs_mul, abs_of_nonneg (hP.mu_nonneg y)]
  have hnorm : ∑ y, μ y * (P ^ t).mulVec g y ^ 2 =
      wInner μ ((P ^ t).mulVec g) ((P ^ t).mulVec g) := sum_congr rfl fun y _ => by
    simp only [sq, mul_assoc]
  rw [hsum]
  calc (∑ y, μ y * |(P ^ t).mulVec g y|) ^ 2
      ≤ ∑ y, μ y * (P ^ t).mulVec g y ^ 2 := hcs
    _ = wInner μ ((P ^ t).mulVec g) ((P ^ t).mulVec g) := hnorm
    _ ≤ (1 - c₂) ^ t * wInner μ g g := hP.contract hc hgmean t
    _ = (1 - c₂) ^ t * (1 / μ x - 1) := by rw [hgnorm]

/-- **S118c, from stays.** If `P(x, x) ≥ a ≥ 0` at every state of positive mass and `c` is a
Poincaré constant of `P`'s flow, then `2·a·c` is one of `P²`'s. -/
theorem RevChain.two_step_of_stays (hP : RevChain P μ) {a : ℝ} (ha : 0 ≤ a)
    (hstay : ∀ x, 0 < μ x → a ≤ P x x) {c : ℝ} (hc : Poincare (flow μ P) μ c) :
    Poincare (flow μ (P ^ 2 : Matrix X X ℝ)) μ (2 * a * c) := by
  have hflow : ∀ x y, x ≠ y → 2 * a * flow μ P x y ≤ flow μ (P ^ 2 : Matrix X X ℝ) x y := by
    intro x y hxy
    simp only [flow, sq, Matrix.mul_apply]
    rcases (hP.mu_nonneg x).eq_or_lt with h0 | h0
    · rw [← h0]; simp
    rcases (hP.nonneg x y).eq_or_lt with h1 | h1
    · rw [← h1, mul_zero, mul_zero]
      exact mul_nonneg (hP.mu_nonneg x) (sum_nonneg fun z _ =>
        mul_nonneg (hP.nonneg x z) (hP.nonneg z y))
    have hy : 0 < μ y := by
      have := hP.rev x y
      by_contra hy
      have hy0 : μ y = 0 := le_antisymm (not_lt.1 hy) (hP.mu_nonneg y)
      rw [hy0, zero_mul] at this
      have : μ x * P x y > 0 := mul_pos h0 h1
      linarith
    have h2 : P x x * P x y + P x y * P y y ≤ ∑ z, P x z * P z y :=
      add_le_sum (fun z _ => mul_nonneg (hP.nonneg x z) (hP.nonneg z y)) (mem_univ x)
        (mem_univ y) hxy
    have h3 : 2 * a * P x y ≤ P x x * P x y + P x y * P y y := by
      nlinarith [hstay x h0, hstay y hy]
    calc 2 * a * (μ x * P x y) = μ x * (2 * a * P x y) := by ring
      _ ≤ μ x * ∑ z, P x z * P z y := mul_le_mul_of_nonneg_left (h3.trans h2) h0.le
  refine ⟨by have := hc.1; positivity, fun f => ?_⟩
  have hscale : dirichletForm (fun x y => 2 * a * flow μ P x y) f =
      2 * a * dirichletForm (flow μ P) f := by
    simp only [dirichletForm, mul_sum]
    exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring
  have hmono := form_mono (Q := fun x y => 2 * a * flow μ P x y) hflow f
  rw [hscale] at hmono
  calc 2 * a * c * variance μ f = 2 * a * (c * variance μ f) := by ring
    _ ≤ 2 * a * dirichletForm (flow μ P) f := mul_le_mul_of_nonneg_left (hc.2 f) (by positivity)
    _ ≤ _ := hmono

/-- **S118c, a lazy chain.** With stays of at least `½`, `c` itself is a Poincaré constant of
`P²`'s flow. -/
theorem RevChain.two_step_lazy (hP : RevChain P μ) (hstay : ∀ x, 0 < μ x → 1 / 2 ≤ P x x)
    {c : ℝ} (hc : Poincare (flow μ P) μ c) : Poincare (flow μ (P ^ 2 : Matrix X X ℝ)) μ c := by
  have := hP.two_step_of_stays (by norm_num) hstay hc
  rwa [show 2 * (1 / 2 : ℝ) * c = c by ring] at this

end TwoStep

/-! ### S118d: `K²`'s constant from one stay -/

section OneStay

variable {C : Type*} [Fintype C] [DecidableEq C]

omit [Fintype C] in
theorem iterate_dropOne_ge (t : Finset C) {k : ℕ} (hk : t.card ≤ k) : dropOne^[k] t = ∅ :=
  card_eq_zero.1 (by rw [card_iterate_dropOne]; omega)

omit [Fintype C] in
/-- **The canonical path with a stay**: down from `s` to `∅` one knot at a time, one step at `∅`
when `|s| + |t|` is odd, then up to `t`. Its length `|s| + |t| + ((|s| + |t|) mod 2)` is even. -/
noncomputable def stayPath (s t : Finset C) : StatePath (Finset C) where
  len := s.card + t.card + (s.card + t.card) % 2
  pt i := if i ≤ s.card then dropOne^[i] s
    else dropOne^[s.card + t.card + (s.card + t.card) % 2 - i] t

omit [Fintype C] in
theorem stayPath_up (s t : Finset C) {i : ℕ} (hi : s.card ≤ i) :
    (stayPath s t).pt i = dropOne^[(stayPath s t).len - i] t := by
  simp only [stayPath]
  split_ifs with h
  · have : i = s.card := le_antisymm h hi
    subst this
    rw [iterate_dropOne_card]
    exact (iterate_dropOne_ge t (by omega)).symm
  · rfl

omit [Fintype C] in
theorem stayPath_start (s t : Finset C) : (stayPath s t).pt 0 = s := by
  simp [stayPath]

omit [Fintype C] in
theorem stayPath_end (s t : Finset C) : (stayPath s t).pt (stayPath s t).len = t := by
  rw [stayPath_up s t (i := (stayPath s t).len)
    (by change s.card ≤ s.card + t.card + (s.card + t.card) % 2; omega), Nat.sub_self]
  rfl

omit [Fintype C] in
/-- The size of the `i`-th state: `|s| − i` on the way down, `i − |s| − p` after. -/
theorem stayPath_card (s t : Finset C) {i : ℕ} (hi : i ≤ (stayPath s t).len) :
    ((stayPath s t).pt i).card =
      if i ≤ s.card then s.card - i else i - s.card - (s.card + t.card) % 2 := by
  have hl : (stayPath s t).len = s.card + t.card + (s.card + t.card) % 2 := rfl
  split_ifs with h
  · rw [show (stayPath s t).pt i = dropOne^[i] s from if_pos h, card_iterate_dropOne]
  · rw [stayPath_up s t (by omega), card_iterate_dropOne]
    omega

omit [Fintype C] in
/-- Each step of `stayPath s t` is a removal from a subset of `s`, an addition into a subset of
`t`, or the stay at `∅`, which comes at step `|s|`. -/
theorem stayPath_edge (s t : Finset C) {i : ℕ} (hi : i < (stayPath s t).len) :
    (∃ u, u ⊆ s ∧ u.Nonempty ∧ (stayPath s t).pt i = u ∧
      (stayPath s t).pt (i + 1) = dropOne u) ∨
    (∃ v, v ⊆ t ∧ v.Nonempty ∧ (stayPath s t).pt i = dropOne v ∧
      (stayPath s t).pt (i + 1) = v) ∨
    ((stayPath s t).pt i = ∅ ∧ (stayPath s t).pt (i + 1) = ∅ ∧ i = s.card) := by
  have hl : (stayPath s t).len = s.card + t.card + (s.card + t.card) % 2 := rfl
  by_cases h : i < s.card
  · left
    refine ⟨dropOne^[i] s, iterate_dropOne_subset s i, ?_, if_pos h.le, ?_⟩
    · rw [← card_pos, card_iterate_dropOne]; omega
    · rw [show (stayPath s t).pt (i + 1) = dropOne^[i + 1] s from if_pos (by omega),
        Function.iterate_succ_apply']
  · rw [not_lt] at h
    by_cases hst : i = s.card ∧ (s.card + t.card) % 2 = 1
    · right; right
      refine ⟨?_, ?_, hst.1⟩
      · rw [stayPath_up s t h]; exact iterate_dropOne_ge t (by omega)
      · rw [stayPath_up s t (by omega)]; exact iterate_dropOne_ge t (by omega)
    · right; left
      refine ⟨dropOne^[(stayPath s t).len - (i + 1)] t, iterate_dropOne_subset t _, ?_, ?_,
        stayPath_up s t (by omega)⟩
      · rw [← card_pos, card_iterate_dropOne]; omega
      · rw [stayPath_up s t h]
        have : (stayPath s t).len - i = ((stayPath s t).len - (i + 1)) + 1 := by omega
        rw [this, Function.iterate_succ_apply']

omit [Fintype C] in
/-- **The two-step path**: every other state of `stayPath s t`, a path of `K²`'s edges. -/
noncomputable def pairPath (s t : Finset C) : StatePath (Finset C) where
  len := (stayPath s t).len / 2
  pt i := (stayPath s t).pt (2 * i)

omit [Fintype C] in
theorem pairPath_ends (s t : Finset C) :
    (pairPath s t).pt 0 = s ∧ (pairPath s t).pt (pairPath s t).len = t := by
  refine ⟨stayPath_start s t, ?_⟩
  change (stayPath s t).pt (2 * ((stayPath s t).len / 2)) = t
  have : 2 * ((stayPath s t).len / 2) = (stayPath s t).len := by
    change 2 * ((s.card + t.card + (s.card + t.card) % 2) / 2) =
      s.card + t.card + (s.card + t.card) % 2
    omega
  rw [this, stayPath_end]

omit [Fintype C] in
/-- No edge occurs twice on a two-step path: the sizes at its ends fix its place. -/
theorem pairPath_count_le (s t : Finset C) (e : Finset C × Finset C) :
    (pairPath s t).count e ≤ 1 := by
  rw [StatePath.count, card_le_one]
  intro i hi j hj
  rw [mem_filter, mem_range] at hi hj
  have hl : (stayPath s t).len = s.card + t.card + (s.card + t.card) % 2 := rfl
  have hpl : (pairPath s t).len = (stayPath s t).len / 2 := rfl
  have he := hi.2.trans hj.2.symm
  have h1 := congrArg card (congrArg Prod.fst he)
  have h2 := congrArg card (congrArg Prod.snd he)
  change ((stayPath s t).pt (2 * i)).card = ((stayPath s t).pt (2 * j)).card at h1
  change ((stayPath s t).pt (2 * (i + 1))).card = ((stayPath s t).pt (2 * (j + 1))).card at h2
  rw [stayPath_card s t (i := 2 * i) (by omega), stayPath_card s t (i := 2 * j) (by omega)] at h1
  rw [stayPath_card s t (i := 2 * (i + 1)) (by omega),
    stayPath_card s t (i := 2 * (j + 1)) (by omega)] at h2
  split_ifs at h1 h2 <;> omega

variable {F : Set (Finset C)} {K : Matrix (Finset C) (Finset C) ℝ} {μ : Finset C → ℝ} {q₀ : ℝ}

/-- Between sets of `F`, a step of `stayPath s t` other than its stay carries flow at least `q₀`.
-/
theorem stayPath_flow (hP : RevChain K μ) (hF : DownClosed F)
    (hq : ∀ s ∈ F, ∀ x ∈ s, q₀ ≤ flow μ K s (s.erase x)) {s t : Finset C} (hs : s ∈ F)
    (ht : t ∈ F) {i : ℕ} (hi : i < (stayPath s t).len) :
    ((stayPath s t).pt i = ∅ ∧ (stayPath s t).pt (i + 1) = ∅ ∧ i = s.card) ∨
      q₀ ≤ flow μ K ((stayPath s t).pt i) ((stayPath s t).pt (i + 1)) := by
  rcases stayPath_edge s t hi with ⟨u, hus, hu, h1, h2⟩ | ⟨v, hvt, hv, h1, h2⟩ | h
  · right
    obtain ⟨x, hx, hux⟩ := dropOne_eq_erase hu
    rw [h1, h2, hux]
    exact hq u (hF s hs u hus) x hx
  · right
    obtain ⟨x, hx, hvx⟩ := dropOne_eq_erase hv
    have hsym : flow μ K (dropOne v) v = flow μ K v (dropOne v) :=
      (hP.rev v (dropOne v)).symm
    rw [h1, h2, hsym, hvx]
    exact hq v (hF t ht v hvt) x hx
  · left; exact h

/-- Between sets of `F`, each edge of `pairPath s t` carries `K²`-flow at least `q₀·min(q₀, σ)`,
`σ = K(∅, ∅)`: two steps of flow at least `q₀`, or one and the stay. -/
theorem pairPath_flow (hP : RevChain K μ) (hF : DownClosed F)
    (hq : ∀ s ∈ F, ∀ x ∈ s, q₀ ≤ flow μ K s (s.erase x)) (hq₀ : 0 < q₀) (hσ : 0 ≤ K ∅ ∅)
    {s t : Finset C} (hs : s ∈ F) (ht : t ∈ F) {i : ℕ} (hi : i < (pairPath s t).len) :
    q₀ * min q₀ (K ∅ ∅) ≤ flow μ (K ^ 2 : Matrix (Finset C) (Finset C) ℝ)
      ((pairPath s t).pt i) ((pairPath s t).pt (i + 1)) := by
  have hl : (stayPath s t).len = s.card + t.card + (s.card + t.card) % 2 := rfl
  have hpl : (pairPath s t).len = (stayPath s t).len / 2 := rfl
  have hge : ∀ x y z, μ x * K x z * K z y ≤
      flow μ (K ^ 2 : Matrix (Finset C) (Finset C) ℝ) x y := fun x y z => by
    simp only [flow, sq, Matrix.mul_apply]
    rw [mul_assoc]
    exact mul_le_mul_of_nonneg_left (single_le_sum (f := fun z => K x z * K z y)
      (fun z _ => mul_nonneg (hP.nonneg x z) (hP.nonneg z y)) (mem_univ z)) (hP.mu_nonneg x)
  have hμ1 : ∀ x, μ x ≤ 1 := fun x => by
    rw [← hP.mu_sum]; exact single_le_sum (fun y _ => hP.mu_nonneg y) (mem_univ x)
  have hm1 : min q₀ (K ∅ ∅) ≤ q₀ := min_le_left _ _
  have hm2 : min q₀ (K ∅ ∅) ≤ K ∅ ∅ := min_le_right _ _
  have hm0 : 0 ≤ min q₀ (K ∅ ∅) := le_min hq₀.le hσ
  have h1 := stayPath_flow hP hF hq hs ht (i := 2 * i) (by omega)
  have h2 := stayPath_flow hP hF hq hs ht (i := 2 * i + 1) (by omega)
  change q₀ * min q₀ (K ∅ ∅) ≤ flow μ (K ^ 2 : Matrix (Finset C) (Finset C) ℝ)
    ((stayPath s t).pt (2 * i)) ((stayPath s t).pt (2 * (i + 1)))
  rw [show 2 * (i + 1) = 2 * i + 1 + 1 by ring]
  generalize (stayPath s t).pt (2 * i) = a at h1 ⊢
  generalize (stayPath s t).pt (2 * i + 1) = b at h1 h2
  generalize (stayPath s t).pt (2 * i + 1 + 1) = c at h2 ⊢
  rcases h1 with ⟨ha, hb, hi1⟩ | h1 <;> rcases h2 with ⟨hb', hc, hi2⟩ | h2
  · omega
  · subst ha hb
    calc q₀ * min q₀ (K ∅ ∅) = min q₀ (K ∅ ∅) * q₀ := mul_comm _ _
      _ ≤ K ∅ ∅ * flow μ K ∅ c := mul_le_mul hm2 h2 hq₀.le hσ
      _ = μ ∅ * K ∅ ∅ * K ∅ c := by simp only [flow]; ring
      _ ≤ _ := hge ∅ c ∅
  · subst hb' hc
    calc q₀ * min q₀ (K ∅ ∅) ≤ flow μ K a ∅ * K ∅ ∅ :=
          mul_le_mul h1 hm2 hm0 (hq₀.le.trans h1)
      _ = μ a * K a ∅ * K ∅ ∅ := by simp only [flow]
      _ ≤ _ := hge a ∅ ∅
  · have hKbc : flow μ K b c ≤ K b c := by
      simp only [flow]; exact mul_le_of_le_one_left (hP.nonneg b c) (hμ1 b)
    calc q₀ * min q₀ (K ∅ ∅) ≤ flow μ K a b * K b c :=
          mul_le_mul h1 (hm1.trans (h2.trans hKbc)) hm0 (hq₀.le.trans h1)
      _ = μ a * K a b * K b c := by simp only [flow]
      _ ≤ _ := hge a c b

/-- **S118d, on a reversible chain.** On a down-closed family `F` that carries the mass of a
reversible `K`, removal flows at least `q₀ > 0` and a stay `σ = K(∅, ∅) > 0` make
`q₀·min(q₀, σ)/(|C| + 1)` a Poincaré constant of `K²`'s flow. -/
theorem pair_poincare (hP : RevChain K μ) (hF : DownClosed F) (hμF : ∀ s, 0 < μ s → s ∈ F)
    (hq : ∀ s ∈ F, ∀ x ∈ s, q₀ ≤ flow μ K s (s.erase x)) (hq₀ : 0 < q₀) (hσ : 0 < K ∅ ∅) :
    Poincare (flow μ (K ^ 2 : Matrix (Finset C) (Finset C) ℝ)) μ
      (q₀ * min q₀ (K ∅ ∅) / (Fintype.card C + 1)) := by
  set m := q₀ * min q₀ (K ∅ ∅) with hm
  have hmpos : 0 < m := mul_pos hq₀ (lt_min hq₀ hσ)
  set N : ℝ := Fintype.card C + 1 with hN
  have hNpos : 0 < N := by positivity
  have hQ0 : ∀ x y, 0 ≤ flow μ (K ^ 2 : Matrix (Finset C) (Finset C) ℝ) x y := fun x y =>
    mul_nonneg (hP.mu_nonneg x) (matPow_nonneg hP.nonneg 2 x y)
  have hlen : ∀ s t : Finset C, ((pairPath s t).len : ℝ) ≤ N := fun s t => by
    have h1 := card_le_univ s
    have h2 := card_le_univ t
    have : (pairPath s t).len ≤ Fintype.card C + 1 := by
      change (s.card + t.card + (s.card + t.card) % 2) / 2 ≤ _
      omega
    rw [hN]; exact_mod_cast this
  have hload : ∀ e : Finset C × Finset C, ∑ s, ∑ t, μ s * μ t * (pairPath s t).len *
      (pairPath s t).count e ≤
        N / m * flow μ (K ^ 2 : Matrix (Finset C) (Finset C) ℝ) e.1 e.2 := by
    intro e
    by_cases hE : ∃ s t, 0 < μ s ∧ 0 < μ t ∧ 0 < (pairPath s t).count e
    · obtain ⟨s, t, hs, ht, hc⟩ := hE
      obtain ⟨i, hi⟩ := card_pos.1 hc
      rw [mem_filter, mem_range] at hi
      have hQe : m ≤ flow μ (K ^ 2 : Matrix (Finset C) (Finset C) ℝ) e.1 e.2 := by
        rw [← hi.2]
        exact pairPath_flow hP hF hq hq₀ hσ.le (hμF s hs) (hμF t ht) hi.1
      have hterm : ∀ s t, μ s * μ t * (pairPath s t).len * (pairPath s t).count e ≤
          μ s * μ t * N := fun s t => by
        have hc1 : ((pairPath s t).count e : ℝ) ≤ 1 := by
          exact_mod_cast pairPath_count_le s t e
        have h0 : 0 ≤ μ s * μ t := mul_nonneg (hP.mu_nonneg s) (hP.mu_nonneg t)
        calc μ s * μ t * (pairPath s t).len * (pairPath s t).count e ≤ μ s * μ t * N * 1 :=
              mul_le_mul (mul_le_mul_of_nonneg_left (hlen s t) h0) hc1 (Nat.cast_nonneg _)
                (mul_nonneg h0 hNpos.le)
          _ = μ s * μ t * N := mul_one _
      calc _ ≤ ∑ s, ∑ t, μ s * μ t * N :=
            sum_le_sum fun s _ => sum_le_sum fun t _ => hterm s t
        _ = (∑ s, μ s) * (∑ t, μ t) * N := by
            rw [sum_mul_sum, sum_mul]
            exact sum_congr rfl fun s _ => by rw [sum_mul]
        _ = N := by rw [hP.mu_sum, one_mul, one_mul]
        _ ≤ N / m * flow μ (K ^ 2 : Matrix (Finset C) (Finset C) ℝ) e.1 e.2 := by
            rw [div_mul_eq_mul_div, le_div_iff₀ hmpos]
            exact mul_le_mul_of_nonneg_left hQe hNpos.le
    · push Not at hE
      have hzero : ∀ s t, μ s * μ t * (pairPath s t).len * (pairPath s t).count e = 0 :=
        fun s t => by
          rcases (hP.mu_nonneg s).eq_or_lt with hs | hs
          · rw [← hs]; ring
          rcases (hP.mu_nonneg t).eq_or_lt with ht | ht
          · rw [← ht]; ring
          rw [Nat.le_zero.1 (hE s t hs ht), Nat.cast_zero, mul_zero]
      simp only [hzero, sum_const_zero]
      exact mul_nonneg (div_nonneg hNpos.le hmpos.le) (hQ0 _ _)
  have := paths_poincare hP.mu_nonneg hP.mu_sum pairPath
    (fun s t _ _ _ => pairPath_ends s t) (div_pos hNpos hmpos) hload
  rwa [one_div_div] at this

end OneStay

/-! ### S118e: S99b's chain, on a given two-step constant -/

section Chain

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {π : Finset C → ℝ} {w : J → Finset C → ℝ} {q : J → Finset C → Finset C → ℝ} {rev : J → J}
  {F : Set (Finset C)} {b d : J}

/-- **S118e, on a given constant.** On S99b's chain, a Poincaré constant `c₂` of `K²`'s flow gives,
from every admitted start `s`, `(Σ_t |Kⁿ(s, t) − μ(t)|)² ≤ (1 − c₂)ⁿ·(1/μ(s) − 1)`: a rate in `c₂`,
paid for by the start's mass. -/
theorem ReachHyp.two_step_rate (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (h0 : ∅ ∈ F) {c₂ : ℝ}
    (hc : Poincare (flow (fun s => π s / ∑ v, π v)
      (kernelMatrix π w q rev ^ 2 : Matrix (Finset C) (Finset C) ℝ))
      (fun s => π s / ∑ v, π v) c₂) {s : Finset C} (hs : s ∈ F) (n : ℕ) :
    (∑ t, |(kernelMatrix π w q rev ^ n) s t - π t / ∑ v, π v|) ^ 2 ≤
      (1 - c₂) ^ n * (1 / (π s / ∑ v, π v) - 1) := by
  have hP := h.revChain hrev h0
  have hZ : 0 < ∑ u, π u := lt_of_lt_of_le ((h.target_pos ∅).2 h0)
    (single_le_sum (fun u _ => h.target_nonneg u) (mem_univ ∅))
  exact hP.tv_sq_le hc (div_pos ((h.target_pos s).2 hs) hZ) n

/-- **S118d.** At S99b's chain with `q₀` as in S105c and a stay `σ = K(∅, ∅) > 0`,
`q₀·min(q₀, σ)/(|C| + 1)` is a Poincaré constant of `K²`'s flow. -/
theorem ReachHyp.two_step_poincare (h : ReachHyp F π w q rev b d)
    (hrev : Function.Involutive rev) (h0 : ∅ ∈ F) {q₀ : ℝ} (hq₀ : 0 < q₀)
    (hq : ∀ s ∈ F, ∀ x ∈ s,
      q₀ ≤ flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev) s (s.erase x))
    (hσ : 0 < kernelMatrix π w q rev ∅ ∅) :
    Poincare (flow (fun s => π s / ∑ v, π v)
      (kernelMatrix π w q rev ^ 2 : Matrix (Finset C) (Finset C) ℝ))
      (fun s => π s / ∑ v, π v)
      (q₀ * min q₀ (kernelMatrix π w q rev ∅ ∅) / (Fintype.card C + 1)) :=
  pair_poincare (h.revChain hrev h0) h.down (h.flow_facts hrev h0).2.2.1 hq hq₀ hσ

/-- **S118e.** At S99b's chain, from every admitted start `s`,
`(Σ_t |Kⁿ(s, t) − μ(t)|)² ≤ (1 − q₀·min(q₀, σ)/(|C| + 1))ⁿ·(1/μ(s) − 1)`: a rate polynomial in
`|C|`, paid for by the start's mass. -/
theorem ReachHyp.one_stay_rate (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (h0 : ∅ ∈ F) {q₀ : ℝ} (hq₀ : 0 < q₀)
    (hq : ∀ s ∈ F, ∀ x ∈ s,
      q₀ ≤ flow (fun s => π s / ∑ v, π v) (kernelMatrix π w q rev) s (s.erase x))
    (hσ : 0 < kernelMatrix π w q rev ∅ ∅) {s : Finset C} (hs : s ∈ F) (n : ℕ) :
    (∑ t, |(kernelMatrix π w q rev ^ n) s t - π t / ∑ v, π v|) ^ 2 ≤
      (1 - q₀ * min q₀ (kernelMatrix π w q rev ∅ ∅) / (Fintype.card C + 1)) ^ n *
        (1 / (π s / ∑ v, π v) - 1) :=
  h.two_step_rate hrev h0 (h.two_step_poincare hrev h0 hq₀ hq hσ) hs n

end Chain

/-! ### The witness -/

/-- **S118's witness.** For the two-state kernel `c₂ = 1 − (1 − a − b)²` is a Poincaré constant of
`P²`'s flow, with equality at every function; at `a = b` the bound of (b) is attained from state
`0`: both sides are `(1 − 2a)^{2t}`. -/
theorem two_step_witness {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (ha1 : a ≤ 1) (hb1 : b ≤ 1) :
    Poincare (flow (twoLaw a b) (twoKernel a b ^ 2 : Matrix (Fin 2) (Fin 2) ℝ)) (twoLaw a b)
        (1 - (1 - a - b) ^ 2) ∧
      ∀ t : ℕ, (∑ y, |(twoKernel a a ^ t) 0 y - twoLaw a a y|) ^ 2 =
        (1 - (1 - (1 - a - a) ^ 2)) ^ t * (1 / twoLaw a a 0 - 1) := by
  have hab : 0 < a + b := by linarith
  have hP := two_revChain ha hb ha1 hb1
  refine ⟨⟨by nlinarith, fun f => ?_⟩, fun t => ?_⟩
  · -- `ℰ₂(f) = ‖w‖² − ‖Pw‖² = (1 − (1 − a − b)²)·Var(f)` with `w` centred
    rw [← form_centered, hP.form_sq, two_mulVec_centered hab f, ← wInner_centered hP.mu_sum]
    have e : wInner (twoLaw a b) (fun x => (1 - a - b) * centered (twoLaw a b) f x)
        (fun x => (1 - a - b) * centered (twoLaw a b) f x) =
        (1 - a - b) ^ 2 * wInner (twoLaw a b) (centered (twoLaw a b) f) (centered (twoLaw a b) f) :=
      wInner_mul_left _ _ _
    rw [e]
    exact le_of_eq (by ring)
  · have h := (eigen_witness ha).2 t
    rw [h]
    have hl : twoLaw a a 0 = 1 / 2 := by simp [twoLaw]; field_simp; ring
    rw [hl]
    have e1 : (1 - (1 - (1 - a - a) ^ 2)) = (1 - 2 * a) ^ 2 := by ring
    rw [e1, ← pow_mul, pow_mul', sq_abs, ← pow_mul]
    norm_num

/-- **S118d and e's witness.** At the two-point chain the hypotheses of (d) hold together: some
`q₀ > 0` bounds the removal flows and the stay at `∅` is positive, so `K²`'s flow has a positive
Poincaré constant. -/
theorem one_stay_witness :
    ∃ c > 0, Poincare (flow (fun s => twoTarget s / ∑ v, twoTarget v)
      (kernelMatrix twoTarget twoSelect twoPropose (fun j => !j) ^ 2 :
        Matrix (Finset (Fin 2)) (Finset (Fin 2)) ℝ))
      (fun s => twoTarget s / ∑ v, twoTarget v) c := by
  have h0 : (∅ : Finset (Fin 2)) ∈ twoFamily := by
    simp only [twoFamily, Set.mem_setOf_eq]; decide
  obtain ⟨q₀, hq₀, hq⟩ := twoHyp.exists_q0 h0
  exact ⟨_, div_pos (mul_pos hq₀ (lt_min hq₀ twoPoint_stay)) (by positivity),
    twoHyp.two_step_poincare (fun j => Bool.not_not j) h0 hq₀ hq twoPoint_stay⟩

end ReversibleJump
