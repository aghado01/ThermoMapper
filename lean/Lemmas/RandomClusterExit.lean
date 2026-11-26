import Lemmas.RandomClusterCut

/-!
# Leaving a group: one pair, open sets, and the first exit (speech-hearing slice 6, parts 1 to 3)

For `q ≥ 1` and a pair `e` that an event `B` does not read, the pair is open on `B` with
conditional probability between `ρ(p_e, q)` and `p_e` (`rcProb_inter_open_bounds`), so a finite set
of pairs is all open with probability between `∏ ρ_e` and `∏ p_e` (`rcProb_openOn_bounds`).

A walk from `u ∈ S` to the outside leaves `S` for the first time across a pair `{a, b}` with `a ∈ S`
reached from `u` inside `S` (`exists_exit`). So the probability that `u` is joined to the outside is
at most `Σ_{a ∈ S} Σ_{b ∉ S} P(u reaches a inside S, {a, b} open)` for every `q > 0`
(`rcProb_leaves_le`), and each term is at most `P(u reaches a inside S)·p_ab` for `q ≥ 1`, since
reaching inside `S` does not read a pair with an end outside (`rcProb_leaves_le_exit`). Bounding
each inside probability by `1` gives the union form of the cut bound (`rcProb_leaves_le_cut`); the
gain is the weight on each cut pair.
-/

universe u

open Finset

namespace Bifiltration

variable {V : Type u}

/-! ### Part 1: one pair against an event that does not read it -/

open Classical in
/-- **One pair against an event that does not read it.** For `q ≥ 1`, `x ≠ y` and `B` unchanged by
opening `{x, y}`: `ρ(p_xy, q)·P(B) ≤ P(B, {x, y} open) ≤ p_xy·P(B)`. -/
theorem rcProb_inter_open_bounds [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 1 ≤ q) {x y : V} (hxy : x ≠ y) {B : Set (Config V)}
    (hB : ∀ ω : Config V, ¬ ω.Adj x y → (ω ∈ B ↔ openPair ω x y ∈ B)) :
    linkValue (p x y) q * rcProb hp q B ≤ rcProb hp q (B ∩ {ω | ω.Adj x y}) ∧
      rcProb hp q (B ∩ {ω | ω.Adj x y}) ≤ p x y * rcProb hp q B := by
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hZ := rcPartition_pos hp hq0
  have hp1 : 0 < 1 - p x y := sub_pos.2 (hp.lt_one x y)
  have hp0 := hp.nonneg x y
  have hden : 0 < p x y + q * (1 - p x y) := by positivity
  rw [rcProb_eq_sum_closed hp q hxy B, rcProb_eq_sum_closed hp q hxy (B ∩ {ω | ω.Adj x y}),
    mul_sum, mul_sum]
  constructor <;> refine sum_le_sum fun ω hω => ?_ <;>
    simp only [mem_filter, mem_univ, true_and] at hω
  all_goals
    have hcl : ω ∉ B ∩ {ω : Config V | ω.Adj x y} := fun h => hω h.2
    rw [Set.indicator_of_notMem hcl, zero_add]
    by_cases hb : ω ∈ B
    · have hb' := (hB ω hω).1 hb
      have hop : openPair ω x y ∈ B ∩ {ω : Config V | ω.Adj x y} := ⟨hb', openPair_adj_self hxy⟩
      rw [Set.indicator_of_mem hb, Set.indicator_of_mem hb', Set.indicator_of_mem hop]
      simp only [rcMass]
      have hW := rcWeight_nonneg hp hq0.le ω
      have hW' := rcWeight_nonneg hp hq0.le (openPair ω x y)
      first
        | (have hge := rcWeight_openPair_ge hp hq hxy hω
           rw [linkValue, ← add_div, div_mul_div_comm, div_le_div_iff₀ (mul_pos hden hZ) hZ]
           nlinarith)
        | (have hle := rcWeight_openPair_le hp hq hxy hω
           rw [← add_div, mul_div_assoc', div_le_div_iff_of_pos_right hZ]
           nlinarith)
    · have hb' : openPair ω x y ∉ B := fun h => hb ((hB ω hω).2 h)
      have hop : openPair ω x y ∉ B ∩ {ω : Config V | ω.Adj x y} := fun h => hb' h.1
      rw [Set.indicator_of_notMem hb, Set.indicator_of_notMem hb', Set.indicator_of_notMem hop]
      simp

/-! ### Part 2: open sets -/

/-- Every pair of `F` open. -/
def OpenOn (F : Finset (Sym2 V)) : Set (Config V) :=
  {ω | ∀ e ∈ F, e ∈ ω.edgeSet}

/-- Each open-pair event ignores every pair outside it. -/
theorem openOn_openPair_iff {F : Finset (Sym2 V)} {ω : Config V} {x y : V}
    (hF : s(x, y) ∉ F) : ω ∈ OpenOn F ↔ openPair ω x y ∈ OpenOn F := by
  simp only [OpenOn, Set.mem_setOf_eq]
  refine forall₂_congr fun e he => ?_
  rw [mem_edgeSet_openPair (fun h => hF (h ▸ he))]

theorem linkValue_nonneg {p q : ℝ} (hp0 : 0 ≤ p) (hp1 : p < 1) (hq : 0 ≤ q) :
    0 ≤ linkValue p q :=
  div_nonneg hp0 (by nlinarith)

/-- **Open sets.** For `q ≥ 1` and a finite set `F` of non-diagonal pairs:
`∏_{e ∈ F} ρ_e ≤ P(every pair of F open) ≤ ∏_{e ∈ F} p_e`. -/
theorem rcProb_openOn_bounds [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 1 ≤ q) (F : Finset (Sym2 V)) (hF : ∀ e ∈ F, ¬ e.IsDiag) :
    ∏ e ∈ F, linkValue (edgeParam hp e) q ≤ rcProb hp q (OpenOn F) ∧
      rcProb hp q (OpenOn F) ≤ ∏ e ∈ F, edgeParam hp e := by
  classical
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  induction F using Finset.induction_on with
  | empty =>
    have : OpenOn (∅ : Finset (Sym2 V)) = Set.univ := by ext; simp [OpenOn]
    rw [this, rcProb_univ hp hq0, prod_empty, prod_empty]
    exact ⟨le_rfl, le_rfl⟩
  | @insert e F he ih =>
    obtain ⟨ih1, ih2⟩ := ih fun e' h' => hF e' (mem_insert_of_mem h')
    induction e using Sym2.ind with
    | _ x y =>
      have hxy : x ≠ y := fun h => hF _ (mem_insert_self _ _) (Sym2.mk_isDiag_iff.2 h)
      have hset : OpenOn (insert s(x, y) F) = OpenOn F ∩ {ω | ω.Adj x y} := by
        ext ω
        simp [OpenOn, SimpleGraph.mem_edgeSet]
        tauto
      obtain ⟨h1, h2⟩ := rcProb_inter_open_bounds hp hq hxy (B := OpenOn F)
        fun ω _ => openOn_openPair_iff he
      have hρ := linkValue_nonneg (hp.nonneg x y) (hp.lt_one x y) hq0.le
      rw [prod_insert he, prod_insert he, hset, edgeParam_mk]
      constructor
      · calc linkValue (p x y) q * ∏ e ∈ F, linkValue (edgeParam hp e) q
            ≤ linkValue (p x y) q * rcProb hp q (OpenOn F) := mul_le_mul_of_nonneg_left ih1 hρ
          _ ≤ _ := h1
      · calc rcProb hp q (OpenOn F ∩ {ω | ω.Adj x y}) ≤ p x y * rcProb hp q (OpenOn F) := h2
          _ ≤ p x y * ∏ e ∈ F, edgeParam hp e := mul_le_mul_of_nonneg_left ih2 (hp.nonneg x y)

/-- **At `F` empty the bounds read `1 ≤ 1 ≤ 1`.** -/
theorem rcProb_openOn_empty [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 0 < q) : rcProb hp q (OpenOn (∅ : Finset (Sym2 V))) = 1 := by
  have : OpenOn (∅ : Finset (Sym2 V)) = Set.univ := by ext; simp [OpenOn]
  rw [this, rcProb_univ hp hq]

/-! ### Part 3: the first exit -/

/-- `u` reaches `a` inside `S`: through open pairs with both ends in `S`. -/
def ReachIn (S : Set V) (u a : V) : Set (Config V) := {ω | (ω ⊓ sideGraph S).Reachable u a}

/-- `u` is joined to some vertex outside `S`. -/
def Leaves (S : Set V) (u : V) : Set (Config V) := {ω | ∃ b, b ∉ S ∧ ω.Reachable u b}

/-- **The first exit.** An open walk from `u ∈ S` to the outside has a first step that leaves `S`;
before it the walk stays inside `S`. -/
theorem exists_exit {S : Set V} {u b : V} {ω : Config V} (hu : u ∈ S) (hb : b ∉ S)
    (h : ω.Reachable u b) :
    ∃ a ∈ S, ∃ c, c ∉ S ∧ (ω ⊓ sideGraph S).Reachable u a ∧ ω.Adj a c := by
  obtain ⟨w⟩ := h
  suffices key : ∀ v b' (w : ω.Walk v b'), b' ∉ S → v ∈ S → (ω ⊓ sideGraph S).Reachable u v →
      ∃ a ∈ S, ∃ c, c ∉ S ∧ (ω ⊓ sideGraph S).Reachable u a ∧ ω.Adj a c from
    key u b w hb hu (SimpleGraph.Reachable.refl u)
  intro v b' w
  induction w with
  | nil => intro hb' hv _; exact absurd hv hb'
  | @cons v w' _ hadj rest ih =>
    intro hb' hv hr
    by_cases hw' : w' ∈ S
    · have hin : (ω ⊓ sideGraph S).Adj v w' := ⟨hadj, hadj.ne, hv, hw'⟩
      exact ih hb' hw' (hr.trans hin.reachable)
    · exact ⟨v, hv, w', hw', hr, hadj⟩

/-- **The union bound.** -/
theorem rcProb_le_sum [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ} (hq : 0 < q)
    {ι : Type*} (s : Finset ι) {A : Set (Config V)} (B : ι → Set (Config V))
    (h : ∀ ω ∈ A, ∃ i ∈ s, ω ∈ B i) : rcProb hp q A ≤ ∑ i ∈ s, rcProb hp q (B i) := by
  classical
  simp only [rcProb]
  rw [sum_comm]
  refine sum_le_sum fun ω _ => ?_
  by_cases hA : ω ∈ A
  · obtain ⟨i, hi, hB⟩ := h ω hA
    rw [Set.indicator_of_mem hA]
    calc rcMass hp q ω = (B i).indicator (rcMass hp q) ω := (Set.indicator_of_mem hB _).symm
      _ ≤ ∑ j ∈ s, (B j).indicator (rcMass hp q) ω :=
        single_le_sum (f := fun j => (B j).indicator (rcMass hp q) ω)
          (fun j _ => Set.indicator_nonneg (fun ω _ => rcMass_nonneg hp hq ω) ω) hi
  · rw [Set.indicator_of_notMem hA]
    exact sum_nonneg fun j _ => Set.indicator_nonneg (fun ω _ => rcMass_nonneg hp hq ω) ω

/-- **First exit, for every `q > 0`.** `P(u is joined to the outside of S) ≤
Σ_{a ∈ S} Σ_{b ∉ S} P(u reaches a inside S, {a, b} open)`. -/
theorem rcProb_leaves_le [Fintype V] [DecidableEq V] {p : V → V → ℝ} (hp : IsEdgeParameter p)
    {q : ℝ} (hq : 0 < q) (S : Finset V) {u : V} (hu : u ∈ S) :
    rcProb hp q (Leaves (S : Set V) u) ≤
      ∑ a ∈ S, ∑ b ∈ Sᶜ, rcProb hp q (ReachIn (S : Set V) u a ∩ {ω | ω.Adj a b}) := by
  rw [← sum_product']
  refine rcProb_le_sum hp hq (S ×ˢ Sᶜ) (fun x => ReachIn (S : Set V) u x.1 ∩ {ω | ω.Adj x.1 x.2})
    fun ω ⟨b, hb, hr⟩ => ?_
  obtain ⟨a, ha, c, hc, hra, hac⟩ := exists_exit (S := (S : Set V)) hu hb hr
  exact ⟨(a, c), mem_product.2 ⟨ha, mem_compl.2 hc⟩, hra, hac⟩

/-- Opening a pair with an end outside `S` does not change what is open inside `S`. -/
theorem openPair_inf_sideGraph {S : Set V} {ω : Config V} {a b : V} (hb : b ∉ S) :
    openPair ω a b ⊓ sideGraph S = ω ⊓ sideGraph S := by
  ext v w
  simp only [SimpleGraph.inf_adj, openPair_adj]
  constructor
  · rintro ⟨h1 | ⟨h1, -⟩, h3⟩
    · exact ⟨h1, h3⟩
    · exfalso
      rcases Sym2.eq_iff.1 h1 with ⟨-, rfl⟩ | ⟨rfl, -⟩
      · exact hb h3.2.2
      · exact hb h3.2.1
  · rintro ⟨h1, h3⟩
    exact ⟨Or.inl h1, h3⟩

/-- **Each exit term**, for `q ≥ 1`: `P(u reaches a inside S, {a, b} open) ≤
P(u reaches a inside S)·p_ab` for `a ∈ S`, `b ∉ S`. -/
theorem rcProb_reachIn_adj_le [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 1 ≤ q) {S : Set V} {u a b : V} (ha : a ∈ S) (hb : b ∉ S) :
    rcProb hp q (ReachIn S u a ∩ {ω | ω.Adj a b}) ≤ rcProb hp q (ReachIn S u a) * p a b := by
  have hab : a ≠ b := fun h => hb (h ▸ ha)
  have := (rcProb_inter_open_bounds hp hq hab (B := ReachIn S u a) fun ω _ => by
    simp only [ReachIn, Set.mem_setOf_eq, openPair_inf_sideGraph hb]).2
  linarith [mul_comm (p a b) (rcProb hp q (ReachIn S u a))]

/-- **First exit, for `q ≥ 1`.** `P(u is joined to the outside of S) ≤
Σ_{a ∈ S} Σ_{b ∉ S} P(u reaches a inside S)·p_ab`. -/
theorem rcProb_leaves_le_exit [Fintype V] [DecidableEq V] {p : V → V → ℝ}
    (hp : IsEdgeParameter p) {q : ℝ} (hq : 1 ≤ q) (S : Finset V) {u : V} (hu : u ∈ S) :
    rcProb hp q (Leaves (S : Set V) u) ≤
      ∑ a ∈ S, ∑ b ∈ Sᶜ, rcProb hp q (ReachIn (S : Set V) u a) * p a b :=
  (rcProb_leaves_le hp (zero_lt_one.trans_le hq) S hu).trans
    (sum_le_sum fun a ha => sum_le_sum fun b hb =>
      rcProb_reachIn_adj_le hp hq (Finset.mem_coe.2 ha) (by simpa using hb))

/-- **The union form of the cut bound**: bounding each inside probability by `1`,
`P(u is joined to the outside of S) ≤ Σ_{a ∈ S} Σ_{b ∉ S} p_ab`. -/
theorem rcProb_leaves_le_cut [Fintype V] [DecidableEq V] {p : V → V → ℝ}
    (hp : IsEdgeParameter p) {q : ℝ} (hq : 1 ≤ q) (S : Finset V) {u : V} (hu : u ∈ S) :
    rcProb hp q (Leaves (S : Set V) u) ≤ ∑ a ∈ S, ∑ b ∈ Sᶜ, p a b := by
  refine (rcProb_leaves_le_exit hp hq S hu).trans (sum_le_sum fun a _ => sum_le_sum fun b _ => ?_)
  have h1 := rcProb_le_one hp (zero_lt_one.trans_le hq) (ReachIn (S : Set V) u a)
  have h0 := hp.nonneg a b
  nlinarith

/-- **At `S` the whole vertex set the exit sum is empty.** -/
theorem exit_sum_univ [Fintype V] [DecidableEq V] {p : V → V → ℝ} (hp : IsEdgeParameter p)
    {q : ℝ} (u : V) :
    ∑ a ∈ (univ : Finset V), ∑ b ∈ (univ : Finset V)ᶜ,
      rcProb hp q (ReachIn ((univ : Finset V) : Set V) u a) * p a b = 0 := by
  simp

/-- **Witness**: on two vertices with `S = {0}`, the first-exit bound is `p_01`, and the leak is the
pair's opening. -/
theorem rcProb_leaves_witness {p : Fin 2 → Fin 2 → ℝ} (hp : IsEdgeParameter p) :
    rcProb hp 1 (Leaves (({0} : Finset (Fin 2)) : Set (Fin 2)) 0) ≤ p 0 1 := by
  have h := rcProb_leaves_le_cut hp le_rfl {0} (mem_singleton_self 0)
  have hc : ({0} : Finset (Fin 2))ᶜ = {1} := by decide
  rw [hc, sum_singleton, sum_singleton] at h
  exact h

/-! ### Configurations of positive weight -/

open Classical in
/-- **A configuration of positive weight opens only pairs of positive parameter.** -/
theorem param_ne_zero_of_adj [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    {ω : Config V} (hW : rcWeight hp q ω ≠ 0) {x y : V} (h : ω.Adj x y) : p x y ≠ 0 := by
  intro h0
  apply hW
  unfold rcWeight
  rw [Finset.prod_eq_zero (i := s(x, y)) (by simp [h.ne]), zero_mul]
  simp only [edgeFactor, SimpleGraph.mem_edgeSet, h, if_true, edgeParam_mk, h0]

open Classical in
/-- **Events compared on configurations of positive weight.** -/
theorem rcProb_le_of_weight [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 0 < q) {A B : Set (Config V)} (h : ∀ ω, rcWeight hp q ω ≠ 0 → ω ∈ A → ω ∈ B) :
    rcProb hp q A ≤ rcProb hp q B := by
  refine sum_le_sum fun ω _ => ?_
  by_cases hA : ω ∈ A
  · by_cases hW : rcWeight hp q ω = 0
    · rw [Set.indicator_of_mem hA]
      have : rcMass hp q ω = 0 := by simp [rcMass, hW]
      rw [this]
      exact Set.indicator_nonneg (fun ω _ => rcMass_nonneg hp hq ω) ω
    · rw [Set.indicator_of_mem hA, Set.indicator_of_mem (h ω hW hA)]
  · rw [Set.indicator_of_notMem hA]
    exact Set.indicator_nonneg (fun ω _ => rcMass_nonneg hp hq ω) ω

open Classical in
/-- **Disjoint events add.** -/
theorem rcProb_union_of_disjoint [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) (q : ℝ)
    {A B : Set (Config V)} (h : Disjoint A B) :
    rcProb hp q (A ∪ B) = rcProb hp q A + rcProb hp q B := by
  simp only [rcProb, Set.indicator_union_of_disjoint h, sum_add_distrib]

#print axioms rcProb_inter_open_bounds
#print axioms openOn_openPair_iff
#print axioms linkValue_nonneg
#print axioms rcProb_openOn_bounds
#print axioms rcProb_openOn_empty
#print axioms exists_exit
#print axioms rcProb_le_sum
#print axioms rcProb_leaves_le
#print axioms openPair_inf_sideGraph
#print axioms rcProb_reachIn_adj_le
#print axioms rcProb_leaves_le_exit
#print axioms rcProb_leaves_le_cut
#print axioms exit_sum_univ
#print axioms rcProb_leaves_witness
#print axioms param_ne_zero_of_adj
#print axioms rcProb_le_of_weight
#print axioms rcProb_union_of_disjoint

end Bifiltration
