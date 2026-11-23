import Lemmas.RandomClusterOpening

/-!
# One link and many links across a cut of the random-cluster measure (S29, S30)

A side `S ⊆ V`; the pairs across it are `cutPairs S`.

**S30, a bound by the cut.** For `q ≥ 1`:
* `rcProb_closedOn_ge`: the pairs of any finite set `F` are all closed with probability at least
  `∏_{e ∈ F} (1 − p_e)`. Each pair, given anything about the others, is open with probability at
  most its parameter (`rcProb_inter_closed_ge`), and the bound chains over `F`.
* `rcProb_conn_le_cut`: for `i ∈ S`, `j ∉ S`, `P(i ↔ j) ≤ 1 − ∏_{cut} (1 − p_e)`, since a path
  from `i` to `j` must open a cut pair. `rcProb_conn_le_exp`: with `p = pe J β`, this is
  `1 − exp(−β·W)`, `W` the cut weight.
* `linkValue_le_rcProb_conn`: `P(x ↔ y) ≥ ρ(p_xy, q)`.
* Sharpness on `Fin 2`: equality at `q = 1` (`rcProb_conn_fin_two_one`), failure for `0 < q < 1`
  (`cut_bound_fails_fin_two`).

**S29, one link.** If the pair `{x, y}` (`x ∈ S`, `y ∉ S`) is the only pair across `S` with a
positive parameter, and `p°` is `p` with that pair set to zero (`zeroPair`):
* `rcProb_adj_one_link`: the pair is open with probability `ρ(p_xy, q)`;
* `rcProb_inter_adj_one_link`: its state is independent of every event that ignores it;
* `rcProb_conn_same_side`: inside a side, connection probabilities are those of `p°`;
* `rcProb_conn_cross`: across, `P(i ↔ j) = P°(i ↔ x)·ρ(p_xy, q)·P°(y ↔ j)`;
* `rcProb_conn_path`: along a path of links, the product of the link values.

Under `p°` nothing crosses, so the two sides are independent (`rcProb_inter_sides`): the weight of
`a ⊔ b`, `a` inside `S` and `b` outside, satisfies `W(a ⊔ b)·W(⊥) = W(a)·W(b)`
(`rcWeight_sup_sides`), because `k(a ⊔ b) + |V| = k(a) + k(b)` by the modular law for the
edge-constant functions.
-/

universe u

open Finset

namespace Bifiltration

variable {V : Type u}

/-! ### Sides -/

/-- `ω` opens no pair across `S`. -/
def NoCross (S : Set V) (ω : Config V) : Prop :=
  ∀ u v, ω.Adj u v → (u ∈ S ↔ v ∈ S)

theorem NoCross.mem_iff {S : Set V} {ω : Config V} (h : NoCross S ω) {u v : V}
    (huv : ω.Reachable u v) : u ∈ S ↔ v ∈ S := by
  obtain ⟨w⟩ := huv
  induction w with
  | nil => exact Iff.rfl
  | cons hadj _ ih => exact (h _ _ hadj).trans ih

/-- The pair `e` crosses `S`. -/
def Crosses (S : Set V) : Sym2 V → Prop :=
  Sym2.lift ⟨fun u v => ¬ (u ∈ S ↔ v ∈ S), fun _ _ => propext (not_congr Iff.comm)⟩

theorem crosses_mk {S : Set V} {u v : V} : Crosses S s(u, v) ↔ ¬ (u ∈ S ↔ v ∈ S) := by
  simp [Crosses]

theorem not_isDiag_of_crosses {S : Set V} {e : Sym2 V} (h : Crosses S e) : ¬ e.IsDiag := by
  induction e using Sym2.ind with
  | _ u v =>
    intro hd
    rw [Sym2.mk_isDiag_iff] at hd
    subst hd
    exact (crosses_mk.1 h) Iff.rfl

open Classical in
/-- The pairs across `S`. -/
noncomputable def cutPairs [Fintype V] (S : Set V) : Finset (Sym2 V) :=
  univ.filter (Crosses S)

/-- Every pair of `F` closed. -/
def ClosedOn (F : Finset (Sym2 V)) : Set (Config V) :=
  {ω | ∀ e ∈ F, e ∉ ω.edgeSet}

theorem noCross_of_closedOn [Fintype V] {S : Set V} {ω : Config V}
    (h : ω ∈ ClosedOn (cutPairs S)) : NoCross S ω := by
  classical
  intro u v huv
  by_contra hc
  exact h s(u, v) (by simp [cutPairs, crosses_mk, hc]) huv

/-! ### S30: closed pairs and the cut bound -/

/-- Each closed-pair event ignores every pair outside it. -/
theorem closedOn_openPair_iff {F : Finset (Sym2 V)} {ω : Config V} {x y : V}
    (hF : s(x, y) ∉ F) : ω ∈ ClosedOn F ↔ openPair ω x y ∈ ClosedOn F := by
  simp only [ClosedOn, Set.mem_setOf_eq]
  refine forall₂_congr fun e he => ?_
  rw [mem_edgeSet_openPair (fun h => hF (h ▸ he))]

/-- **S30.** For `q ≥ 1`, the pairs of `F` are all closed with probability at least
`∏_{e ∈ F} (1 − p_e)`. -/
theorem rcProb_closedOn_ge [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 1 ≤ q) (F : Finset (Sym2 V)) (hF : ∀ e ∈ F, ¬ e.IsDiag) :
    ∏ e ∈ F, (1 - edgeParam hp e) ≤ rcProb hp q (ClosedOn F) := by
  classical
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  induction F using Finset.induction_on with
  | empty =>
    have : ClosedOn (∅ : Finset (Sym2 V)) = Set.univ := by ext; simp [ClosedOn]
    rw [this, rcProb_univ hp hq0, prod_empty]
  | @insert e F he ih =>
    have ih' := ih fun e' h' => hF e' (mem_insert_of_mem h')
    induction e using Sym2.ind with
    | _ x y =>
      have hxy : x ≠ y := fun h => hF _ (mem_insert_self _ _) (Sym2.mk_isDiag_iff.2 h)
      have hset : ClosedOn (insert s(x, y) F) = ClosedOn F ∩ {ω | ¬ ω.Adj x y} := by
        ext ω
        simp [ClosedOn, SimpleGraph.mem_edgeSet]
        tauto
      have hstep := rcProb_inter_closed_ge hp hq hxy (B := ClosedOn F)
        fun ω _ => closedOn_openPair_iff he
      have hp1 : 0 ≤ 1 - p x y := (sub_pos.2 (hp.lt_one x y)).le
      rw [prod_insert he, hset, edgeParam_mk]
      calc (1 - p x y) * ∏ e ∈ F, (1 - edgeParam hp e) ≤ (1 - p x y) * rcProb hp q (ClosedOn F) :=
            mul_le_mul_of_nonneg_left ih' hp1
        _ ≤ _ := hstep

/-- **S30.** For `q ≥ 1`, `i ∈ S` and `j ∉ S`: `P(i ↔ j) ≤ 1 − ∏_{cut} (1 − p_e)`. -/
theorem rcProb_conn_le_cut [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 1 ≤ q) {S : Set V} {i j : V} (hi : i ∈ S) (hj : j ∉ S) :
    rcProb hp q (Conn i j) ≤ 1 - ∏ e ∈ cutPairs S, (1 - edgeParam hp e) := by
  classical
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hsub : Conn i j ⊆ (ClosedOn (cutPairs S))ᶜ := fun ω hω hcl =>
    hj (((noCross_of_closedOn hcl).mem_iff hω).1 hi)
  have h1 := rcProb_mono_set hp hq0 hsub
  have h2 := rcProb_add_compl hp hq0 (ClosedOn (cutPairs S))
  have h3 := rcProb_closedOn_ge hp hq (cutPairs S) fun e he =>
    not_isDiag_of_crosses (by simpa [cutPairs] using he)
  linarith

/-- The coupling on unordered pairs. -/
def symCoupling (J : V → V → ℝ) (hJs : ∀ i j, J i j = J j i) : Sym2 V → ℝ :=
  Sym2.lift ⟨J, hJs⟩

/-- The weight of the cut, `W = Σ_{cut} J_e`. -/
noncomputable def cutWeight [Fintype V] (J : V → V → ℝ) (hJs : ∀ i j, J i j = J j i)
    (S : Set V) : ℝ :=
  ∑ e ∈ cutPairs S, symCoupling J hJs e

/-- **S30, in temperature.** With `p = pe J β`, `β ≥ 0`: `P(i ↔ j) ≤ 1 − exp(−β·W)`. -/
theorem rcProb_conn_le_exp [Fintype V] (J : V → V → ℝ) (hJ : ∀ i j, 0 ≤ J i j)
    (hJs : ∀ i j, J i j = J j i) {β : ℝ} (hβ : 0 ≤ β) {q : ℝ} (hq : 1 ≤ q) {S : Set V} {i j : V}
    (hi : i ∈ S) (hj : j ∉ S) :
    rcProb (pe_isEdgeParameter J hJ hJs hβ) q (Conn i j) ≤
      1 - Real.exp (-(β * cutWeight J hJs S)) := by
  have h := rcProb_conn_le_cut (pe_isEdgeParameter J hJ hJs hβ) hq hi hj
  have hprod : ∏ e ∈ cutPairs S, (1 - edgeParam (pe_isEdgeParameter J hJ hJs hβ) e) =
      Real.exp (-(β * cutWeight J hJs S)) := by
    rw [cutWeight, mul_sum, ← sum_neg_distrib, Real.exp_sum]
    refine prod_congr rfl fun e _ => ?_
    induction e using Sym2.ind with
    | _ u v => simp [edgeParam_mk, pe, symCoupling]
  rwa [hprod] at h

/-- **S30, the lower bound.** For `q ≥ 1` and `x ≠ y`: `P(x ↔ y) ≥ ρ(p_xy, q)`. -/
theorem linkValue_le_rcProb_conn [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 1 ≤ q) {x y : V} (hxy : x ≠ y) : linkValue (p x y) q ≤ rcProb hp q (Conn x y) :=
  (linkValue_le_rcProb_adj hp hq hxy).trans
    (rcProb_mono_set hp (zero_lt_one.trans_le hq) fun _ h => SimpleGraph.Adj.reachable h)

/-! ### S30: sharpness on two vertices -/

theorem conn_fin_two : (Conn 0 1 : Set (Config (Fin 2))) = {ω | ω.Adj 0 1} := by
  ext ω
  simp only [Conn, Set.mem_setOf_eq]
  rcases config_fin_two ω with rfl | rfl
  · simp [SimpleGraph.reachable_bot]
  · simp only [SimpleGraph.top_adj, ne_eq, zero_ne_one, not_false_eq_true, iff_true]
    exact (SimpleGraph.top_adj 0 1).2 zero_ne_one |>.reachable

theorem cutPairs_fin_two : cutPairs ({0} : Set (Fin 2)) = {s(0, 1)} := by
  classical
  ext e
  induction e using Sym2.ind with
  | _ u v =>
    simp only [cutPairs, mem_filter, mem_univ, true_and, mem_singleton, crosses_mk,
      Set.mem_singleton_iff]
    fin_cases u <;> fin_cases v <;> simp [Sym2.eq_swap (a := (0 : Fin 2)) (b := 1)]

/-- **S30, sharpness.** At `q = 1` with one link the cut bound is an equality. -/
theorem rcProb_conn_fin_two_one {p : Fin 2 → Fin 2 → ℝ} (hp : IsEdgeParameter p) :
    rcProb hp 1 (Conn 0 1) = 1 - ∏ e ∈ cutPairs ({0} : Set (Fin 2)), (1 - edgeParam hp e) := by
  rw [conn_fin_two, rcProb_one_edge hp one_pos, cutPairs_fin_two, prod_singleton, edgeParam_mk]
  ring

/-- **S30, sharpness.** For `0 < q < 1` and a positive parameter the cut bound fails on `Fin 2`. -/
theorem cut_bound_fails_fin_two {p : Fin 2 → Fin 2 → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq0 : 0 < q) (hq1 : q < 1) (hp0 : 0 < p 0 1) :
    1 - ∏ e ∈ cutPairs ({0} : Set (Fin 2)), (1 - edgeParam hp e) < rcProb hp q (Conn 0 1) := by
  rw [conn_fin_two, rcProb_one_edge hp hq0, cutPairs_fin_two, prod_singleton, edgeParam_mk]
  have hp1 : 0 < 1 - p 0 1 := sub_pos.2 (hp.lt_one 0 1)
  have hden : 0 < p 0 1 + q * (1 - p 0 1) := by positivity
  rw [lt_div_iff₀ hden]
  nlinarith [mul_pos hp1 (sub_pos.2 hq1)]

/-! ### Two sides with nothing across -/

/-- The complete graph on `S`. -/
def sideGraph (S : Set V) : SimpleGraph V where
  Adj u v := u ≠ v ∧ u ∈ S ∧ v ∈ S
  symm := ⟨fun _ _ h => ⟨h.1.symm, h.2.2, h.2.1⟩⟩
  loopless := ⟨fun _ h => h.1 rfl⟩

theorem noCross_sup_sides {S : Set V} {a b : Config V} (ha : a ≤ sideGraph S)
    (hb : b ≤ sideGraph Sᶜ) : NoCross S (a ⊔ b) := by
  rintro u v (h | h)
  · have := ha h
    exact ⟨fun _ => this.2.2, fun _ => this.2.1⟩
  · have := hb h
    exact ⟨fun hu => absurd hu this.2.1, fun hv => absurd hv this.2.2⟩

theorem sup_sides_inf_left {S : Set V} {a b : Config V} (ha : a ≤ sideGraph S)
    (hb : b ≤ sideGraph Sᶜ) : (a ⊔ b) ⊓ sideGraph S = a := by
  ext u v
  simp only [SimpleGraph.inf_adj, SimpleGraph.sup_adj]
  constructor
  · rintro ⟨h | h, hs⟩
    · exact h
    · exact absurd hs.2.1 (hb h).2.1
  · intro h
    exact ⟨Or.inl h, ha h⟩

theorem sup_sides_inf_right {S : Set V} {a b : Config V} (ha : a ≤ sideGraph S)
    (hb : b ≤ sideGraph Sᶜ) : (a ⊔ b) ⊓ sideGraph Sᶜ = b := by
  ext u v
  simp only [SimpleGraph.inf_adj, SimpleGraph.sup_adj]
  constructor
  · rintro ⟨h | h, hs⟩
    · exact absurd (ha h).2.1 hs.2.1
    · exact h
  · intro h
    exact ⟨Or.inr h, hb h⟩

theorem inf_sides_sup {S : Set V} {ω : Config V} (h : NoCross S ω) :
    ω ⊓ sideGraph S ⊔ ω ⊓ sideGraph Sᶜ = ω := by
  ext u v
  simp only [SimpleGraph.sup_adj, SimpleGraph.inf_adj]
  constructor
  · rintro (⟨h1, _⟩ | ⟨h1, _⟩) <;> exact h1
  · intro huv
    by_cases hu : u ∈ S
    · exact Or.inl ⟨huv, huv.ne, hu, (h u v huv).1 hu⟩
    · exact Or.inr ⟨huv, huv.ne, hu, fun hv => hu ((h u v huv).2 hv)⟩

open Classical in
/-- A sum over configurations that vanishes off `NoCross S` is a double sum over the two sides. -/
theorem sum_config_eq_sum_sides [Fintype V] (S : Set V) (F : Config V → ℝ)
    (hF : ∀ ω, ¬ NoCross S ω → F ω = 0) :
    ∑ ω : Config V, F ω = ∑ a ∈ univ.filter (· ≤ sideGraph S),
      ∑ b ∈ univ.filter (· ≤ sideGraph Sᶜ), F (a ⊔ b) := by
  rw [← sum_product', ← sum_filter_of_ne (p := NoCross S)
    fun ω _ hne => by_contra fun h => hne (hF ω h)]
  refine (sum_nbij' (fun ab => ab.1 ⊔ ab.2) (fun ω => (ω ⊓ sideGraph S, ω ⊓ sideGraph Sᶜ))
    ?_ ?_ ?_ ?_ ?_).symm
  · rintro ⟨a, b⟩ hab
    simp only [mem_product, mem_filter, mem_univ, true_and] at hab
    simpa using noCross_sup_sides hab.1 hab.2
  · intro ω _
    simp
  · rintro ⟨a, b⟩ hab
    simp only [mem_product, mem_filter, mem_univ, true_and] at hab
    simp [sup_sides_inf_left hab.1 hab.2, sup_sides_inf_right hab.1 hab.2]
  · intro ω hω
    simp only [mem_filter, mem_univ, true_and] at hω
    exact inf_sides_sup hω
  · intro _ _
    rfl

theorem edgeConstant_sup (a b : SimpleGraph V) :
    edgeConstant (a ⊔ b) = edgeConstant a ⊓ edgeConstant b := by
  ext f
  simp only [Submodule.mem_inf]
  constructor
  · intro hf
    exact ⟨fun x y h => hf x y (Or.inl h), fun x y h => hf x y (Or.inr h)⟩
  · rintro ⟨ha, hb⟩ x y (h | h)
    · exact ha x y h
    · exact hb x y h

/-- Clusters of the two sides add: `k(a ⊔ b) + |V| = k(a) + k(b)`. -/
theorem componentCount_sup_sides [Fintype V] {S : Set V} {a b : Config V} (ha : a ≤ sideGraph S)
    (hb : b ≤ sideGraph Sᶜ) :
    componentCount (a ⊔ b) + Fintype.card V = componentCount a + componentCount b := by
  classical
  have htop : edgeConstant a ⊔ edgeConstant b = ⊤ := by
    refine eq_top_iff.2 fun f _ => ?_
    have hg : (fun v => if v ∈ S then 0 else f v) ∈ edgeConstant a := fun u v h => by
      have := ha h
      simp [this.2.1, this.2.2]
    have hh : (fun v => if v ∈ S then f v else 0) ∈ edgeConstant b := fun u v h => by
      have := hb h
      simp [show u ∉ S from this.2.1, show v ∉ S from this.2.2]
    have hsum : f = (fun v => if v ∈ S then 0 else f v) + (fun v => if v ∈ S then f v else 0) := by
      funext v
      by_cases hv : v ∈ S <;> simp [hv]
    rw [hsum]
    exact Submodule.add_mem_sup hg hh
  have hmod := Submodule.finrank_sup_add_finrank_inf_eq (edgeConstant a) (edgeConstant b)
  rw [htop, finrank_top, Module.finrank_fintype_fun_eq_card, ← edgeConstant_sup,
    finrank_edgeConstant, finrank_edgeConstant, finrank_edgeConstant] at hmod
  omega

/-- **The side product rule.** `W(a ⊔ b)·W(⊥) = W(a)·W(b)` for `a` inside `S` and `b` outside. -/
theorem rcWeight_sup_sides [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) (q : ℝ)
    {S : Set V} {a b : Config V} (ha : a ≤ sideGraph S) (hb : b ≤ sideGraph Sᶜ) :
    rcWeight hp q (a ⊔ b) * rcWeight hp q ⊥ = rcWeight hp q a * rcWeight hp q b := by
  classical
  have hedge : ∀ e : Sym2 V, edgeFactor hp (a ⊔ b) e * edgeFactor hp ⊥ e =
      edgeFactor hp a e * edgeFactor hp b e := fun e => by
    have hnot : ¬ (e ∈ a.edgeSet ∧ e ∈ b.edgeSet) := by
      induction e using Sym2.ind with
      | _ u v =>
        rintro ⟨h1, h2⟩
        exact (hb h2).2.1 (ha h1).2.1
    by_cases h1 : e ∈ a.edgeSet <;> by_cases h2 : e ∈ b.edgeSet <;>
      simp_all [edgeFactor, SimpleGraph.edgeSet_sup, mul_comm]
  have hk := componentCount_sup_sides ha hb
  simp only [rcWeight]
  rw [mul_mul_mul_comm, mul_mul_mul_comm (∏ e ∈ _, edgeFactor hp a e), ← prod_mul_distrib,
    ← prod_mul_distrib, ← pow_add, ← pow_add, componentCount_bot, Nat.card_eq_fintype_card, hk]
  simp only [hedge]

theorem rcWeight_ne_zero_noCross [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    {S : Set V} (hcross : ∀ i j, i ∈ S → j ∉ S → p i j = 0) {ω : Config V}
    (hW : rcWeight hp q ω ≠ 0) : NoCross S ω := by
  classical
  intro u v huv
  by_contra hc
  apply hW
  simp only [rcWeight]
  rw [prod_eq_zero (i := s(u, v)) (by simp [huv.ne]), zero_mul]
  simp only [edgeFactor, SimpleGraph.mem_edgeSet, huv, if_true, edgeParam_mk]
  by_cases hu : u ∈ S
  · exact hcross u v hu fun hv => hc ⟨fun _ => hv, fun _ => hu⟩
  · have hv : v ∈ S := by by_contra hv; exact hc ⟨fun h => absurd h hu, fun h => absurd h hv⟩
    rw [hp.symm]
    exact hcross v u hv hu

open Classical in
theorem rcProb_eq_sum_div [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) (q : ℝ)
    (A : Set (Config V)) :
    rcProb hp q A = (∑ ω : Config V, A.indicator (rcWeight hp q) ω) / rcPartition hp q := by
  classical
  simp only [rcProb, sum_div]
  refine sum_congr rfl fun ω _ => ?_
  by_cases h : ω ∈ A <;> simp [h, rcMass]

/-- **Independence of the sides.** With no positive parameter across `S`, an event read from the
inside of `S` and an event read from the outside are independent. -/
theorem rcProb_inter_sides [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 0 < q) {S : Set V} (hcross : ∀ i j, i ∈ S → j ∉ S → p i j = 0)
    {A B : Set (Config V)}
    (hA : ∀ a b, a ≤ sideGraph S → b ≤ sideGraph Sᶜ → (a ⊔ b ∈ A ↔ a ∈ A))
    (hB : ∀ a b, a ≤ sideGraph S → b ≤ sideGraph Sᶜ → (a ⊔ b ∈ B ↔ b ∈ B)) :
    rcProb hp q (A ∩ B) = rcProb hp q A * rcProb hp q B := by
  classical
  have hW0 := rcWeight_bot_pos hp hq
  -- the mass of an event that splits by sides
  have hmass : ∀ {A' B' : Set (Config V)},
      (∀ a b, a ≤ sideGraph S → b ≤ sideGraph Sᶜ → (a ⊔ b ∈ A' ↔ a ∈ A')) →
      (∀ a b, a ≤ sideGraph S → b ≤ sideGraph Sᶜ → (a ⊔ b ∈ B' ↔ b ∈ B')) →
      (∑ ω : Config V, (A' ∩ B').indicator (rcWeight hp q) ω) * rcWeight hp q ⊥ =
        (∑ a ∈ univ.filter (· ≤ sideGraph S), A'.indicator (rcWeight hp q) a) *
          ∑ b ∈ univ.filter (· ≤ sideGraph Sᶜ), B'.indicator (rcWeight hp q) b := by
    intro A' B' hA' hB'
    rw [sum_config_eq_sum_sides S _ fun ω hω => by
      by_cases h : ω ∈ A' ∩ B'
      · rw [Set.indicator_of_mem h]
        by_contra hne
        exact hω (rcWeight_ne_zero_noCross hp hcross hne)
      · exact Set.indicator_of_notMem h _]
    rw [sum_mul, sum_mul_sum]
    refine sum_congr rfl fun a ha => ?_
    rw [sum_mul]
    refine sum_congr rfl fun b hb => ?_
    simp only [mem_filter, mem_univ, true_and] at ha hb
    have hAa := hA' a b ha hb
    have hBb := hB' a b ha hb
    by_cases h1 : a ∈ A' <;> by_cases h2 : b ∈ B'
    · rw [Set.indicator_of_mem (Set.mem_inter (hAa.2 h1) (hBb.2 h2)), Set.indicator_of_mem h1,
        Set.indicator_of_mem h2]
      exact rcWeight_sup_sides hp q ha hb
    · rw [Set.indicator_of_notMem (fun h => h2 (hBb.1 h.2)), Set.indicator_of_notMem h2]
      ring
    · rw [Set.indicator_of_notMem (fun h => h1 (hAa.1 h.1)), Set.indicator_of_notMem h1]
      ring
    · rw [Set.indicator_of_notMem (fun h => h1 (hAa.1 h.1)), Set.indicator_of_notMem h1]
      ring
  have huniv : ∀ a b, a ≤ sideGraph S → b ≤ sideGraph Sᶜ →
      (a ⊔ b ∈ (Set.univ : Set (Config V)) ↔ a ∈ (Set.univ : Set (Config V))) := by simp
  have huniv' : ∀ a b, a ≤ sideGraph S → b ≤ sideGraph Sᶜ →
      (a ⊔ b ∈ (Set.univ : Set (Config V)) ↔ b ∈ (Set.univ : Set (Config V))) := by simp
  have hAB := hmass hA hB
  have hAU := hmass hA huniv'
  have hUB := hmass huniv hB
  have hUU := hmass huniv huniv'
  simp only [Set.inter_univ, Set.univ_inter] at hAU hUB hUU
  have hZ : rcPartition hp q =
      ∑ ω : Config V, (Set.univ : Set (Config V)).indicator (rcWeight hp q) ω := by
    simp [rcPartition]
  have hZpos := rcPartition_pos hp hq
  rw [rcProb_eq_sum_div, rcProb_eq_sum_div, rcProb_eq_sum_div]
  rw [div_mul_div_comm, eq_div_iff (mul_pos hZpos hZpos).ne', div_mul_eq_mul_div,
    div_eq_iff hZpos.ne']
  -- multiply through by `W(⊥)²`
  have hW2 : 0 < rcWeight hp q ⊥ * rcWeight hp q ⊥ := mul_pos hW0 hW0
  refine mul_right_cancel₀ hW2.ne' ?_
  rw [hZ]
  calc _ = ((∑ ω, (A ∩ B).indicator (rcWeight hp q) ω) * rcWeight hp q ⊥) *
        ((∑ ω, (Set.univ : Set (Config V)).indicator (rcWeight hp q) ω) * rcWeight hp q ⊥) *
        (∑ ω, (Set.univ : Set (Config V)).indicator (rcWeight hp q) ω) := by ring
    _ = ((∑ ω, A.indicator (rcWeight hp q) ω) * rcWeight hp q ⊥) *
        ((∑ ω, B.indicator (rcWeight hp q) ω) * rcWeight hp q ⊥) *
        (∑ ω, (Set.univ : Set (Config V)).indicator (rcWeight hp q) ω) := by
      rw [hAB, hUU, hAU, hUB]
      ring
    _ = _ := by ring

/-! ### S29: one link between two sides -/

open Classical in
/-- `p` with the pair `{x, y}` set to zero. -/
noncomputable def zeroPair (p : V → V → ℝ) (x y : V) : V → V → ℝ :=
  fun i j => if s(i, j) = s(x, y) then 0 else p i j

theorem zeroPair_isEdgeParameter {p : V → V → ℝ} (hp : IsEdgeParameter p) (x y : V) :
    IsEdgeParameter (zeroPair p x y) where
  nonneg i j := by
    classical
    unfold zeroPair
    split_ifs
    · exact le_rfl
    · exact hp.nonneg i j
  lt_one i j := by
    classical
    unfold zeroPair
    split_ifs
    · exact zero_lt_one
    · exact hp.lt_one i j
  symm i j := by
    classical
    unfold zeroPair
    rw [Sym2.eq_swap, hp.symm]

open Classical in
theorem edgeParam_zeroPair {p : V → V → ℝ} (hp : IsEdgeParameter p) (x y : V) (e : Sym2 V) :
    edgeParam (zeroPair_isEdgeParameter hp x y) e = if e = s(x, y) then 0 else edgeParam hp e := by
  classical
  induction e using Sym2.ind with
  | _ u v => simp [edgeParam_mk, zeroPair]

theorem rcProb_congr [Fintype V] {p p' : V → V → ℝ} (hp : IsEdgeParameter p)
    (hp' : IsEdgeParameter p') (h : p = p') (q : ℝ) (A : Set (Config V)) :
    rcProb hp q A = rcProb hp' q A := by
  subst h
  rfl

theorem indicator_eq_mul (A : Set (Config V)) (f : Config V → ℝ) (ω : Config V) :
    A.indicator f ω = A.indicator 1 ω * f ω := by
  by_cases h : ω ∈ A <;> simp [h]

/-- The one-link hypothesis: `{x, y}` is the only pair across `S` with a positive parameter. -/
def OneLink (p : V → V → ℝ) (S : Set V) (x y : V) : Prop :=
  x ∈ S ∧ y ∉ S ∧ ∀ i j, i ∈ S → j ∉ S → s(i, j) ≠ s(x, y) → p i j = 0

theorem OneLink.ne {p : V → V → ℝ} {S : Set V} {x y : V} (h : OneLink p S x y) : x ≠ y :=
  fun hxy => h.2.1 (hxy ▸ h.1)

theorem OneLink.cross_zero {p : V → V → ℝ} {S : Set V} {x y : V} (h : OneLink p S x y) :
    ∀ i j, i ∈ S → j ∉ S → zeroPair p x y i j = 0 := by
  classical
  intro i j hi hj
  unfold zeroPair
  split_ifs with he
  · rfl
  · exact h.2.2 i j hi hj he

section OneLink

variable [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ} {S : Set V} {x y : V}

include hp in
/-- The pair's factor is the only one that changes. -/
theorem rcWeight_closed_zeroPair (hxy : x ≠ y) {ω : Config V} (hω : ¬ ω.Adj x y) :
    rcWeight hp q ω = (1 - p x y) * rcWeight (zeroPair_isEdgeParameter hp x y) q ω := by
  classical
  have hmem : s(x, y) ∈ univ.filter (fun e : Sym2 V => ¬ e.IsDiag) := by simp [hxy]
  simp only [rcWeight]
  rw [← mul_prod_erase _ _ hmem,
    ← mul_prod_erase _ (edgeFactor (zeroPair_isEdgeParameter hp x y) ω) hmem]
  have hrest : ∏ e ∈ (univ.filter (fun e : Sym2 V => ¬ e.IsDiag)).erase s(x, y), edgeFactor hp ω e =
      ∏ e ∈ (univ.filter (fun e : Sym2 V => ¬ e.IsDiag)).erase s(x, y),
        edgeFactor (zeroPair_isEdgeParameter hp x y) ω e := by
    refine prod_congr rfl fun e he => ?_
    simp only [edgeFactor, edgeParam_zeroPair hp x y, if_neg (ne_of_mem_erase he)]
  have h1 : edgeFactor hp ω s(x, y) = 1 - p x y := by simp [edgeFactor, hω, edgeParam_mk]
  have h2 : edgeFactor (zeroPair_isEdgeParameter hp x y) ω s(x, y) = 1 := by
    simp [edgeFactor, hω, edgeParam_zeroPair hp x y]
  rw [hrest, h1, h2]
  ring

include hp in
theorem rcWeight_open_zeroPair (hxy : x ≠ y) (ω : Config V) :
    rcWeight (zeroPair_isEdgeParameter hp x y) q (openPair ω x y) = 0 := by
  classical
  simp only [rcWeight]
  rw [prod_eq_zero (i := s(x, y)) (by simp [hxy]), zero_mul]
  simp [edgeFactor, openPair_adj_self hxy, edgeParam_zeroPair hp x y]

include hp in
/-- **The transfer.** `q·W(ω⁺) = p_xy·W°(ω)` for every configuration `ω` without the pair. -/
theorem rcWeight_open_one_link (hq : 0 < q) (h : OneLink p S x y) {ω : Config V}
    (hω : ¬ ω.Adj x y) :
    q * rcWeight hp q (openPair ω x y) =
      p x y * rcWeight (zeroPair_isEdgeParameter hp x y) q ω := by
  have hxy := h.ne
  have hp1 : 0 < 1 - p x y := sub_pos.2 (hp.lt_one x y)
  have hT1 := rcWeight_closed_zeroPair hp (q := q) hxy hω
  by_cases hW : rcWeight (zeroPair_isEdgeParameter hp x y) q ω = 0
  · rw [hW, mul_zero]
    rw [hW, mul_zero] at hT1
    by_cases hr : ω.Reachable x y
    · have h1 := rcWeight_openPair_of_reachable hp q hxy hω hr
      rw [hT1, mul_zero] at h1
      rcases mul_eq_zero.1 h1 with h2 | h2
      · exact absurd h2 hp1.ne'
      · rw [h2, mul_zero]
    · have h1 := rcWeight_openPair_of_not_reachable hp q hxy hω hr
      rw [hT1, mul_zero] at h1
      rcases mul_eq_zero.1 h1 with h2 | h2
      · exact absurd h2 (mul_pos hq hp1).ne'
      · rw [h2, mul_zero]
  · have hnc := rcWeight_ne_zero_noCross (zeroPair_isEdgeParameter hp x y) h.cross_zero hW
    have hr : ¬ ω.Reachable x y := fun hr => h.2.1 ((hnc.mem_iff hr).1 h.1)
    have h1 := rcWeight_openPair_of_not_reachable hp q hxy hω hr
    rw [hT1] at h1
    have : (1 - p x y) * (q * rcWeight hp q (openPair ω x y)) =
        (1 - p x y) * (p x y * rcWeight (zeroPair_isEdgeParameter hp x y) q ω) := by
      linear_combination h1
    exact mul_left_cancel₀ hp1.ne' this

include hp in
open Classical in
/-- **The transfer, summed.** `q·M(A) = Σ_{ω ∌ {x,y}} (q·(1 − p)·1_A(ω) + p·1_A(ω⁺))·W°(ω)`. -/
theorem mass_one_link (hq : 0 < q) (h : OneLink p S x y) (A : Set (Config V)) :
    q * ∑ ω : Config V, A.indicator (rcWeight hp q) ω =
      ∑ ω ∈ univ.filter (fun ω : Config V => ¬ ω.Adj x y),
        (q * (1 - p x y) * A.indicator 1 ω + p x y * A.indicator 1 (openPair ω x y)) *
          rcWeight (zeroPair_isEdgeParameter hp x y) q ω := by
  rw [sum_config_eq_sum_closed h.ne, mul_sum]
  refine sum_congr rfl fun ω hω => ?_
  simp only [mem_filter, mem_univ, true_and] at hω
  rw [indicator_eq_mul A _ ω, indicator_eq_mul A _ (openPair ω x y),
    rcWeight_closed_zeroPair hp h.ne hω]
  linear_combination A.indicator 1 (openPair ω x y) * rcWeight_open_one_link hp hq h hω

include hp in
open Classical in
theorem mass_zeroPair (h : OneLink p S x y) (A : Set (Config V)) :
    ∑ ω : Config V, A.indicator (rcWeight (zeroPair_isEdgeParameter hp x y) q) ω =
      ∑ ω ∈ univ.filter (fun ω : Config V => ¬ ω.Adj x y),
        A.indicator 1 ω * rcWeight (zeroPair_isEdgeParameter hp x y) q ω := by
  rw [sum_config_eq_sum_closed h.ne]
  refine sum_congr rfl fun ω _ => ?_
  rw [indicator_eq_mul A _ ω, indicator_eq_mul A _ (openPair ω x y),
    rcWeight_open_zeroPair hp h.ne, mul_zero, add_zero]

include hp in
theorem partition_one_link (hq : 0 < q) (h : OneLink p S x y) :
    q * rcPartition hp q =
      (q * (1 - p x y) + p x y) * rcPartition (zeroPair_isEdgeParameter hp x y) q := by
  classical
  have h1 := mass_one_link hp hq h Set.univ
  have h2 := mass_zeroPair hp (q := q) h Set.univ
  simp only [Set.indicator_univ, Pi.one_apply, mul_one, one_mul] at h1 h2
  rw [rcPartition, rcPartition, h1, h2, mul_sum]

include hp in
/-- **S29.** The link is open with probability `ρ(p_xy, q)`. -/
theorem rcProb_adj_one_link (hq : 0 < q) (h : OneLink p S x y) :
    rcProb hp q {ω | ω.Adj x y} = linkValue (p x y) q := by
  classical
  have hZ := partition_one_link hp hq h
  have hp1 : 0 < 1 - p x y := sub_pos.2 (hp.lt_one x y)
  have hp0 := hp.nonneg x y
  have hM : q * ∑ ω : Config V, {ω : Config V | ω.Adj x y}.indicator (rcWeight hp q) ω =
      p x y * rcPartition (zeroPair_isEdgeParameter hp x y) q := by
    rw [mass_one_link hp hq h]
    have h2 := mass_zeroPair hp (q := q) h Set.univ
    simp only [Set.indicator_univ, Pi.one_apply, one_mul] at h2
    rw [rcPartition, h2, mul_sum]
    refine sum_congr rfl fun ω hω => ?_
    simp only [mem_filter, mem_univ, true_and] at hω
    rw [Set.indicator_of_notMem (show ω ∉ {ω : Config V | ω.Adj x y} from hω),
      Set.indicator_of_mem (show openPair ω x y ∈ {ω : Config V | ω.Adj x y} from
        openPair_adj_self h.ne)]
    simp
  have hden : 0 < p x y + q * (1 - p x y) := by positivity
  rw [rcProb_eq_sum_div, linkValue, div_eq_div_iff (rcPartition_pos hp hq).ne' hden.ne']
  refine mul_left_cancel₀ hq.ne' ?_
  linear_combination (p x y + q * (1 - p x y)) * hM - p x y * hZ

include hp in
/-- **S29.** The link's state is independent of every event that ignores it. -/
theorem rcProb_inter_adj_one_link (hq : 0 < q) (h : OneLink p S x y) {B : Set (Config V)}
    (hB : ∀ ω : Config V, ¬ ω.Adj x y → (ω ∈ B ↔ openPair ω x y ∈ B)) :
    rcProb hp q (B ∩ {ω | ω.Adj x y}) = rcProb hp q B * rcProb hp q {ω | ω.Adj x y} := by
  classical
  have hp1 : 0 < 1 - p x y := sub_pos.2 (hp.lt_one x y)
  have hp0 := hp.nonneg x y
  have hM1 : q * ∑ ω : Config V, (B ∩ {ω | ω.Adj x y}).indicator (rcWeight hp q) ω =
      p x y * ∑ ω ∈ univ.filter (fun ω : Config V => ¬ ω.Adj x y),
        B.indicator 1 ω * rcWeight (zeroPair_isEdgeParameter hp x y) q ω := by
    rw [mass_one_link hp hq h, mul_sum]
    refine sum_congr rfl fun ω hω => ?_
    simp only [mem_filter, mem_univ, true_and] at hω
    have e1 : (B ∩ {ω | ω.Adj x y}).indicator (1 : Config V → ℝ) ω = 0 :=
      Set.indicator_of_notMem (fun h' => hω h'.2) _
    have e2 : (B ∩ {ω | ω.Adj x y}).indicator (1 : Config V → ℝ) (openPair ω x y) =
        B.indicator 1 ω := by
      by_cases hb : ω ∈ B
      · rw [Set.indicator_of_mem (Set.mem_inter ((hB ω hω).1 hb)
          (show openPair ω x y ∈ {ω : Config V | ω.Adj x y} from openPair_adj_self h.ne)),
          Set.indicator_of_mem hb]
        rfl
      · rw [Set.indicator_of_notMem (fun h' => hb ((hB ω hω).2 h'.1)),
          Set.indicator_of_notMem hb]
    rw [e1, e2]
    ring
  have hM2 : q * ∑ ω : Config V, B.indicator (rcWeight hp q) ω =
      (q * (1 - p x y) + p x y) * ∑ ω ∈ univ.filter (fun ω : Config V => ¬ ω.Adj x y),
        B.indicator 1 ω * rcWeight (zeroPair_isEdgeParameter hp x y) q ω := by
    rw [mass_one_link hp hq h, mul_sum]
    refine sum_congr rfl fun ω hω => ?_
    simp only [mem_filter, mem_univ, true_and] at hω
    have e2 : B.indicator (1 : Config V → ℝ) (openPair ω x y) = B.indicator 1 ω := by
      by_cases hb : ω ∈ B
      · rw [Set.indicator_of_mem ((hB ω hω).1 hb), Set.indicator_of_mem hb]
        rfl
      · rw [Set.indicator_of_notMem (fun h' => hb ((hB ω hω).2 h')), Set.indicator_of_notMem hb]
    rw [e2]
    ring
  have hden : 0 < p x y + q * (1 - p x y) := by positivity
  have hZp := rcPartition_pos hp hq
  rw [rcProb_adj_one_link hp hq h, rcProb_eq_sum_div, rcProb_eq_sum_div, linkValue,
    div_mul_div_comm, div_eq_div_iff hZp.ne' (mul_pos hZp hden).ne']
  refine mul_left_cancel₀ hq.ne' ?_
  linear_combination (rcPartition hp q * (p x y + q * (1 - p x y))) * hM1 -
    (p x y * rcPartition hp q) * hM2

include hp in
/-- An event that the link cannot change on configurations crossing nowhere else keeps its `p°`
probability. -/
theorem rcProb_eq_zeroPair_of_invariant (hq : 0 < q) (h : OneLink p S x y) {A : Set (Config V)}
    (hA : ∀ ω : Config V, ¬ ω.Adj x y → NoCross S ω → (openPair ω x y ∈ A ↔ ω ∈ A)) :
    rcProb hp q A = rcProb (zeroPair_isEdgeParameter hp x y) q A := by
  classical
  have hp1 : 0 < 1 - p x y := sub_pos.2 (hp.lt_one x y)
  have hp0 := hp.nonneg x y
  have hZ := partition_one_link hp hq h
  have hM : q * ∑ ω : Config V, A.indicator (rcWeight hp q) ω =
      (q * (1 - p x y) + p x y) *
        ∑ ω : Config V, A.indicator (rcWeight (zeroPair_isEdgeParameter hp x y) q) ω := by
    rw [mass_one_link hp hq h, mass_zeroPair hp h, mul_sum]
    refine sum_congr rfl fun ω hω => ?_
    simp only [mem_filter, mem_univ, true_and] at hω
    by_cases hW : rcWeight (zeroPair_isEdgeParameter hp x y) q ω = 0
    · rw [hW]
      ring
    · have hnc := rcWeight_ne_zero_noCross (zeroPair_isEdgeParameter hp x y) h.cross_zero hW
      have e : A.indicator (1 : Config V → ℝ) (openPair ω x y) = A.indicator 1 ω := by
        by_cases ha : ω ∈ A
        · rw [Set.indicator_of_mem ((hA ω hω hnc).2 ha), Set.indicator_of_mem ha]
          rfl
        · rw [Set.indicator_of_notMem (fun h' => ha ((hA ω hω hnc).1 h')),
            Set.indicator_of_notMem ha]
      rw [e]
      ring
  have hden : 0 < q * (1 - p x y) + p x y := by positivity
  rw [rcProb_eq_sum_div, rcProb_eq_sum_div,
    div_eq_div_iff (rcPartition_pos hp hq).ne' (rcPartition_pos _ hq).ne']
  refine mul_left_cancel₀ (mul_pos hq hden).ne' ?_
  linear_combination (q * (1 - p x y) + p x y) *
      rcPartition (zeroPair_isEdgeParameter hp x y) q * hM -
    (q * (1 - p x y) + p x y) * (∑ ω : Config V,
      A.indicator (rcWeight (zeroPair_isEdgeParameter hp x y) q) ω) * hZ

include hp in
/-- **S29.** Inside a side, co-membership is that of `p°`: one link to another group leaves it
unchanged. -/
theorem rcProb_conn_same_side (hq : 0 < q) (h : OneLink p S x y) {i i' : V}
    (hside : i ∈ S ↔ i' ∈ S) :
    rcProb hp q (Conn i i') = rcProb (zeroPair_isEdgeParameter hp x y) q (Conn i i') := by
  refine rcProb_eq_zeroPair_of_invariant hp hq h fun ω _ hnc => ?_
  simp only [Conn, Set.mem_setOf_eq, reachable_openPair_iff]
  constructor
  · rintro (h1 | ⟨h1, h2⟩ | ⟨h1, h2⟩)
    · exact h1
    · exact absurd (hside.1 ((hnc.mem_iff h1).2 h.1)) ((hnc.mem_iff h2).not.1 h.2.1)
    · have hi : i ∉ S := fun hi => h.2.1 ((hnc.mem_iff h1).1 hi)
      exact absurd (hside.2 ((hnc.mem_iff h2).1 h.1)) hi
  · exact Or.inl

omit [Fintype V] in
theorem reachable_sup_sides_left {S : Set V} {a b : Config V} (ha : a ≤ sideGraph S)
    (hb : b ≤ sideGraph Sᶜ) {u v : V} (hu : u ∈ S) :
    (a ⊔ b).Reachable u v ↔ a.Reachable u v := by
  refine ⟨fun h => ?_, fun h => h.mono le_sup_left⟩
  obtain ⟨w⟩ := h
  revert hu
  induction w with
  | nil => exact fun _ => SimpleGraph.Reachable.refl _
  | cons hadj _ ih =>
    intro hu
    rcases hadj with h1 | h1
    · exact h1.reachable.trans (ih (ha h1).2.2)
    · exact absurd hu (hb h1).2.1

omit [Fintype V] in
theorem reachable_sup_sides_right {S : Set V} {a b : Config V} (ha : a ≤ sideGraph S)
    (hb : b ≤ sideGraph Sᶜ) {u v : V} (hu : u ∉ S) :
    (a ⊔ b).Reachable u v ↔ b.Reachable u v := by
  refine ⟨fun h => ?_, fun h => h.mono le_sup_right⟩
  obtain ⟨w⟩ := h
  revert hu
  induction w with
  | nil => exact fun _ => SimpleGraph.Reachable.refl _
  | cons hadj _ ih =>
    intro hu
    rcases hadj with h1 | h1
    · exact absurd (ha h1).2.1 hu
    · exact h1.reachable.trans (ih (hb h1).2.2)

include hp in
/-- **S29, across.** `P(i ↔ j) = P°(i ↔ x)·ρ(p_xy, q)·P°(y ↔ j)` for `i ∈ S`, `j ∉ S`. -/
theorem rcProb_conn_cross (hq : 0 < q) (h : OneLink p S x y) {i j : V} (hi : i ∈ S)
    (hj : j ∉ S) :
    rcProb hp q (Conn i j) = rcProb (zeroPair_isEdgeParameter hp x y) q (Conn i x) *
      linkValue (p x y) q * rcProb (zeroPair_isEdgeParameter hp x y) q (Conn y j) := by
  classical
  have hp1 : 0 < 1 - p x y := sub_pos.2 (hp.lt_one x y)
  have hp0 := hp.nonneg x y
  have hZ := partition_one_link hp hq h
  -- the cross event under `p` is the link times both ends under `p°`
  have hM : q * ∑ ω : Config V, (Conn i j).indicator (rcWeight hp q) ω =
      p x y * ∑ ω : Config V,
        (Conn i x ∩ Conn y j).indicator (rcWeight (zeroPair_isEdgeParameter hp x y) q) ω := by
    rw [mass_one_link hp hq h, mass_zeroPair hp h, mul_sum]
    refine sum_congr rfl fun ω hω => ?_
    simp only [mem_filter, mem_univ, true_and] at hω
    by_cases hW : rcWeight (zeroPair_isEdgeParameter hp x y) q ω = 0
    · rw [hW]
      ring
    · have hnc := rcWeight_ne_zero_noCross (zeroPair_isEdgeParameter hp x y) h.cross_zero hW
      have e1 : (Conn i j).indicator (1 : Config V → ℝ) ω = 0 :=
        Set.indicator_of_notMem (s := Conn i j) (fun hr => hj ((hnc.mem_iff hr).1 hi)) _
      have e2 : (Conn i j).indicator (1 : Config V → ℝ) (openPair ω x y) =
          (Conn i x ∩ Conn y j).indicator 1 ω := by
        have hiff : openPair ω x y ∈ Conn i j ↔ ω ∈ Conn i x ∩ Conn y j := by
          simp only [Conn, Set.mem_setOf_eq, Set.mem_inter_iff, reachable_openPair_iff]
          constructor
          · rintro (h1 | ⟨h1, h2⟩ | ⟨h1, _⟩)
            · exact absurd ((hnc.mem_iff h1).1 hi) hj
            · exact ⟨h1, h2⟩
            · exact absurd ((hnc.mem_iff h1).1 hi) h.2.1
          · exact fun hh => Or.inr (Or.inl hh)
        by_cases hc : ω ∈ Conn i x ∩ Conn y j
        · rw [Set.indicator_of_mem (hiff.2 hc), Set.indicator_of_mem hc]
          rfl
        · rw [Set.indicator_of_notMem (fun h' => hc (hiff.1 h')), Set.indicator_of_notMem hc]
      rw [e1, e2]
      ring
  -- the two ends are independent under `p°`
  have hind := rcProb_inter_sides (zeroPair_isEdgeParameter hp x y) hq h.cross_zero
    (A := Conn i x) (B := Conn y j)
    (fun a b ha hb => reachable_sup_sides_left ha hb hi)
    (fun a b ha hb => reachable_sup_sides_right ha hb h.2.1)
  have hden : 0 < p x y + q * (1 - p x y) := by positivity
  have hZ0 := rcPartition_pos (zeroPair_isEdgeParameter hp x y) hq
  rw [mul_right_comm, ← hind, rcProb_eq_sum_div, rcProb_eq_sum_div, linkValue,
    div_mul_div_comm, div_eq_div_iff (rcPartition_pos hp hq).ne' (mul_pos hZ0 hden).ne']
  refine mul_left_cancel₀ hq.ne' ?_
  linear_combination (rcPartition (zeroPair_isEdgeParameter hp x y) q *
      (p x y + q * (1 - p x y))) * hM -
    ((∑ ω : Config V, (Conn i x ∩ Conn y j).indicator
      (rcWeight (zeroPair_isEdgeParameter hp x y) q) ω) * p x y) * hZ


end OneLink

/-! ### S29: a path of links -/

/-- The path `0 – 1 – ⋯ – n` inside `Fin (N + 1)`, link `k – (k + 1)` with parameter `a k`, every
other pair zero. Vertices beyond `n` are isolated. -/
noncomputable def pathParam {N : ℕ} (a : ℕ → ℝ) (n : ℕ) (u v : Fin (N + 1)) : ℝ :=
  if (u : ℕ) + 1 = v ∧ (v : ℕ) ≤ n then a u
  else if (v : ℕ) + 1 = u ∧ (u : ℕ) ≤ n then a v else 0

theorem pathParam_isEdgeParameter {N : ℕ} {a : ℕ → ℝ} (ha0 : ∀ k, 0 ≤ a k) (ha1 : ∀ k, a k < 1)
    (n : ℕ) : IsEdgeParameter (pathParam (N := N) a n) where
  nonneg u v := by
    unfold pathParam
    split_ifs
    · exact ha0 _
    · exact ha0 _
    · exact le_rfl
  lt_one u v := by
    unfold pathParam
    split_ifs
    · exact ha1 _
    · exact ha1 _
    · exact zero_lt_one
  symm u v := by
    unfold pathParam
    split_ifs <;> first | rfl | omega

theorem conn_self_eq_univ (v : V) : (Conn v v : Set (Config V)) = Set.univ := by
  ext ω
  simp [Conn]

/-- **S29, corollary.** Along a single path of links the connection probability of the ends is the
product of the link values: co-membership decays geometrically in the number of links. -/
theorem rcProb_conn_path {N : ℕ} {a : ℕ → ℝ} (ha0 : ∀ k, 0 ≤ a k) (ha1 : ∀ k, a k < 1) {q : ℝ}
    (hq : 0 < q) {n : ℕ} (hn : n ≤ N) :
    rcProb (pathParam_isEdgeParameter (N := N) ha0 ha1 n) q (Conn 0 ⟨n, by omega⟩) =
      ∏ k ∈ range n, linkValue (a k) q := by
  induction n with
  | zero =>
    rw [prod_range_zero, show (⟨0, by omega⟩ : Fin (N + 1)) = 0 from rfl, conn_self_eq_univ,
      rcProb_univ _ hq]
  | succ n ih =>
    have hp := pathParam_isEdgeParameter (N := N) ha0 ha1 (n + 1)
    set S : Set (Fin (N + 1)) := {u | (u : ℕ) ≤ n}
    set x : Fin (N + 1) := ⟨n, by omega⟩
    set y : Fin (N + 1) := ⟨n + 1, by omega⟩
    have hlink : OneLink (pathParam a (n + 1)) S x y := by
      refine ⟨show n ≤ n from le_rfl, show ¬ (n + 1 ≤ n) by omega, fun i j hi hj hne => ?_⟩
      simp only [S, Set.mem_setOf_eq, not_le] at hi hj
      unfold pathParam
      split_ifs with h1 h2
      · exfalso
        apply hne
        have hi' : (i : ℕ) = n := by omega
        have hj' : (j : ℕ) = n + 1 := by omega
        rw [show i = x from Fin.ext hi', show j = y from Fin.ext hj']
      · omega
      · rfl
    have hzero : zeroPair (pathParam (N := N) a (n + 1)) x y = pathParam a n := by
      funext u v
      simp only [zeroPair, pathParam, Sym2.eq_iff, Fin.ext_iff, x, y]
      split_ifs <;> first | rfl | omega
    have hxy : pathParam (N := N) a (n + 1) x y = a n := by
      simp [pathParam, x, y]
    rw [rcProb_conn_cross hp hq hlink (show (0 : Fin (N + 1)) ∈ S from Nat.zero_le n)
      (show y ∉ S from show ¬ (n + 1 ≤ n) by omega), conn_self_eq_univ, rcProb_univ _ hq, mul_one,
      hxy, rcProb_congr _ (pathParam_isEdgeParameter ha0 ha1 n) hzero, ih (by omega),
      prod_range_succ]

/-! ### Witnesses -/

theorem oneLink_fin_two (p : Fin 2 → Fin 2 → ℝ) : OneLink p ({0} : Set (Fin 2)) 0 1 := by
  refine ⟨rfl, by decide, fun i j hi hj hne => ?_⟩
  simp only [Set.mem_singleton_iff] at hi hj
  subst hi
  have : j = 1 := by fin_cases j <;> simp_all
  subst this
  exact absurd rfl hne

/-- The one-link value on two vertices agrees with `rcProb_one_edge`. -/
theorem rcProb_adj_one_link_witness {p : Fin 2 → Fin 2 → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 0 < q) : rcProb hp q {ω | ω.Adj 0 1} = linkValue (p 0 1) q :=
  rcProb_adj_one_link hp hq (oneLink_fin_two p)

/-- Three links of value `ρ(1/2, q)`: `P(0 ↔ 3) = ρ(1/2, q)³`. -/
theorem rcProb_conn_path_witness {q : ℝ} (hq : 0 < q) :
    rcProb (pathParam_isEdgeParameter (N := 3) (a := fun _ => 1 / 2) (fun _ => by norm_num)
      (fun _ => by norm_num) 3) q (Conn 0 ⟨3, by omega⟩) = linkValue (1 / 2) q ^ 3 := by
  rw [rcProb_conn_path (a := fun _ => (1 : ℝ) / 2) (fun _ => by norm_num) (fun _ => by norm_num) hq
    le_rfl, prod_const, card_range]

theorem rcProb_conn_le_cut_witness {p : Fin 2 → Fin 2 → ℝ} (hp : IsEdgeParameter p) :
    rcProb hp 1 (Conn 0 1) ≤ 1 - ∏ e ∈ cutPairs ({0} : Set (Fin 2)), (1 - edgeParam hp e) :=
  rcProb_conn_le_cut hp le_rfl rfl (by decide)

#print axioms rcProb_closedOn_ge
#print axioms rcProb_conn_le_cut
#print axioms rcProb_conn_le_exp
#print axioms linkValue_le_rcProb_conn
#print axioms rcProb_conn_fin_two_one
#print axioms cut_bound_fails_fin_two
#print axioms rcWeight_sup_sides
#print axioms rcProb_inter_sides
#print axioms rcProb_adj_one_link
#print axioms rcProb_inter_adj_one_link
#print axioms rcProb_conn_same_side
#print axioms rcProb_conn_cross
#print axioms rcProb_conn_path
#print axioms oneLink_fin_two
#print axioms rcProb_adj_one_link_witness
#print axioms rcProb_conn_path_witness
#print axioms rcProb_conn_le_cut_witness

end Bifiltration
