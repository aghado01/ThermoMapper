import Lemmas.RandomCluster

/-!
# Opening one pair of the random-cluster measure (S28)

Grimmett 2006, Theorem 3.1(a) with (3.3), with a parameter per pair. `ω⁺ = openPair ω x y` is `ω`
with the pair `{x, y}` opened.

* `reachable_openPair_iff`: `u` and `v` are joined in `ω⁺` exactly when they are joined in `ω`, or
  one is joined to `x` and the other to `y`.
* `componentCount_openPair_of_reachable`, `componentCount_openPair_of_not_reachable`: the cluster
  count is unchanged when `x` and `y` are joined in `ω`, and drops by one otherwise. The proof is by
  dimension: `edgeConstant ω⁺` is `edgeConstant ω` cut by the hyperplane `f x = f y`.
* `rcWeight_openPair_of_reachable`, `rcWeight_openPair_of_not_reachable`:
  `(1 − p)·W(ω⁺) = p·W(ω)` when joined, `q·(1 − p)·W(ω⁺) = p·W(ω)` otherwise.
* `condOpen_of_reachable`, `condOpen_of_not_reachable`: given the rest of the configuration the pair
  is open with probability `p`, or with the link value `ρ(p, q) = p/(p + q·(1 − p))` (`linkValue`).

Tools for S29 and S30: `sum_config_eq_sum_closed` pairs each configuration without the pair with
its opening; `rcProb_inter_closed_ge` (for `q ≥ 1`, an event that ignores the pair keeps at least a
`1 − p` share on the pair's closing); `linkValue_le_rcProb_adj` (for `q ≥ 1`, the pair is open with
probability at least `ρ(p, q)`).
-/

universe u

open Finset

namespace Bifiltration

variable {V : Type u}

/-- The link value `ρ(p, q) = p/(p + q·(1 − p))`. -/
noncomputable def linkValue (p q : ℝ) : ℝ := p / (p + q * (1 - p))

/-- `ω` with the pair `{x, y}` opened. -/
def openPair (ω : Config V) (x y : V) : Config V :=
  ω ⊔ SimpleGraph.fromEdgeSet {s(x, y)}

theorem openPair_adj {ω : Config V} {x y u w : V} :
    (openPair ω x y).Adj u w ↔ ω.Adj u w ∨ (s(u, w) = s(x, y) ∧ u ≠ w) := by
  simp [openPair]

theorem le_openPair (ω : Config V) (x y : V) : ω ≤ openPair ω x y :=
  le_sup_left

theorem openPair_adj_self {ω : Config V} {x y : V} (hxy : x ≠ y) : (openPair ω x y).Adj x y :=
  openPair_adj.2 (Or.inr ⟨rfl, hxy⟩)

theorem mem_edgeSet_openPair {ω : Config V} {x y : V} {e : Sym2 V} (he : e ≠ s(x, y)) :
    e ∈ (openPair ω x y).edgeSet ↔ e ∈ ω.edgeSet := by
  induction e using Sym2.ind with
  | _ u w =>
    rw [SimpleGraph.mem_edgeSet, SimpleGraph.mem_edgeSet, openPair_adj]
    exact ⟨fun h => h.resolve_right fun h' => he h'.1, Or.inl⟩

/-! ### Reachability after opening a pair -/

theorem reachable_openPair_iff {ω : Config V} {x y u v : V} :
    (openPair ω x y).Reachable u v ↔
      ω.Reachable u v ∨ (ω.Reachable u x ∧ ω.Reachable y v) ∨
        (ω.Reachable u y ∧ ω.Reachable x v) := by
  constructor
  · rintro ⟨w⟩
    induction w with
    | nil => exact Or.inl (SimpleGraph.Reachable.refl _)
    | @cons a b c hadj _ ih =>
      rcases openPair_adj.1 hadj with h1 | ⟨h2, _⟩
      · have hab := h1.reachable
        rcases ih with h | ⟨h3, h4⟩ | ⟨h3, h4⟩
        · exact Or.inl (hab.trans h)
        · exact Or.inr (Or.inl ⟨hab.trans h3, h4⟩)
        · exact Or.inr (Or.inr ⟨hab.trans h3, h4⟩)
      · rcases Sym2.eq_iff.1 h2 with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
        · rcases ih with h | ⟨_, h4⟩ | ⟨_, h4⟩
          · exact Or.inr (Or.inl ⟨SimpleGraph.Reachable.refl _, h⟩)
          · exact Or.inr (Or.inl ⟨SimpleGraph.Reachable.refl _, h4⟩)
          · exact Or.inl h4
        · rcases ih with h | ⟨_, h4⟩ | ⟨_, h4⟩
          · exact Or.inr (Or.inr ⟨SimpleGraph.Reachable.refl _, h⟩)
          · exact Or.inl h4
          · exact Or.inr (Or.inr ⟨SimpleGraph.Reachable.refl _, h4⟩)
  · have hmono := fun {a b : V} (h : ω.Reachable a b) => h.mono (le_openPair ω x y)
    have hxy : (openPair ω x y).Reachable x y := by
      by_cases h : x = y
      · exact h ▸ SimpleGraph.Reachable.refl x
      · exact (openPair_adj_self h).reachable
    rintro (h | ⟨h1, h2⟩ | ⟨h1, h2⟩)
    · exact hmono h
    · exact (hmono h1).trans (hxy.trans (hmono h2))
    · exact (hmono h1).trans (hxy.symm.trans (hmono h2))

/-! ### The cluster count -/

theorem edgeConstant_antitone {a b : SimpleGraph V} (h : a ≤ b) :
    edgeConstant b ≤ edgeConstant a :=
  fun _ hf x y hxy => hf x y (h hxy)

theorem eq_of_mem_edgeConstant {G : SimpleGraph V} {f : V → ℝ} (hf : f ∈ edgeConstant G) {x y : V}
    (h : G.Reachable x y) : f x = f y := by
  obtain ⟨w⟩ := h
  induction w with
  | nil => rfl
  | cons hadj _ ih => exact (hf _ _ hadj).trans ih

/-- **S28.** When `x` and `y` are joined in `ω`, opening the pair keeps the cluster count. -/
theorem componentCount_openPair_of_reachable [Finite V] {ω : Config V} {x y : V}
    (h : ω.Reachable x y) : componentCount (openPair ω x y) = componentCount ω := by
  have heq : edgeConstant (openPair ω x y) = edgeConstant ω := by
    refine le_antisymm (edgeConstant_antitone (le_openPair ω x y)) fun f hf u w huw => ?_
    rcases openPair_adj.1 huw with h1 | ⟨h2, _⟩
    · exact hf u w h1
    · rcases Sym2.eq_iff.1 h2 with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
      · exact eq_of_mem_edgeConstant hf h
      · exact (eq_of_mem_edgeConstant hf h).symm
  rw [← finrank_edgeConstant, ← finrank_edgeConstant, heq]

/-- **S28.** When `x` and `y` are not joined in `ω`, opening the pair merges two clusters. -/
theorem componentCount_openPair_of_not_reachable [Finite V] {ω : Config V} {x y : V}
    (hxy : x ≠ y) (h : ¬ ω.Reachable x y) :
    componentCount (openPair ω x y) + 1 = componentCount ω := by
  classical
  letI := Fintype.ofFinite V
  set A := edgeConstant ω
  set ℓ : (V → ℝ) →ₗ[ℝ] ℝ :=
    LinearMap.proj (R := ℝ) (φ := fun _ : V => ℝ) x -
      LinearMap.proj (R := ℝ) (φ := fun _ : V => ℝ) y
  set H := LinearMap.ker ℓ
  have hinf : edgeConstant (openPair ω x y) = A ⊓ H := by
    ext f
    simp only [Submodule.mem_inf, H, LinearMap.mem_ker, ℓ, LinearMap.sub_apply,
      LinearMap.proj_apply, sub_eq_zero]
    constructor
    · intro hf
      exact ⟨edgeConstant_antitone (le_openPair ω x y) hf, hf x y (openPair_adj_self hxy)⟩
    · rintro ⟨hf, hfxy⟩ u w huw
      rcases openPair_adj.1 huw with h1 | ⟨h2, _⟩
      · exact hf u w h1
      · rcases Sym2.eq_iff.1 h2 with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
        · exact hfxy
        · exact hfxy.symm
  -- the hyperplane has dimension `|V| − 1`
  have hrange : LinearMap.range ℓ = ⊤ := by
    refine eq_top_iff.2 fun c _ => ⟨c • Pi.single x 1, ?_⟩
    simp [ℓ, hxy.symm]
  have hH : Module.finrank ℝ H + 1 = Fintype.card V := by
    have h1 := LinearMap.finrank_range_add_finrank_ker ℓ
    rw [hrange, finrank_top, Module.finrank_self, Module.finrank_fintype_fun_eq_card] at h1
    change 1 + Module.finrank ℝ H = Fintype.card V at h1
    omega
  have hmod := Submodule.finrank_sup_add_finrank_inf_eq A H
  have hsup : Module.finrank ℝ (A ⊔ H : Submodule ℝ (V → ℝ)) ≤ Fintype.card V := by
    rw [← Module.finrank_fintype_fun_eq_card (R := ℝ)]
    exact Submodule.finrank_le _
  -- the indicator of `x`'s cluster is in `A` but not in `H`
  have hlt : A ⊓ H < A := by
    refine lt_of_le_of_ne inf_le_left fun heq => ?_
    let f₀ : V → ℝ := fun v => if ω.Reachable x v then 1 else 0
    have hf₀ : f₀ ∈ A := fun u w huw => by
      have hiff : ω.Reachable x u ↔ ω.Reachable x w :=
        ⟨fun hu => hu.trans huw.reachable, fun hw => hw.trans huw.reachable.symm⟩
      simp only [f₀, hiff]
    have hmem : f₀ ∈ A ⊓ H := by rw [heq]; exact hf₀
    have hx : f₀ x = f₀ y := by
      have := (Submodule.mem_inf.1 hmem).2
      simpa [H, ℓ, sub_eq_zero] using this
    simp [f₀, h] at hx
  have hstrict := Submodule.finrank_lt_finrank_of_lt hlt
  rw [← finrank_edgeConstant, ← finrank_edgeConstant, hinf]
  change Module.finrank ℝ (A ⊓ H : Submodule ℝ (V → ℝ)) + 1 = Module.finrank ℝ A
  omega

/-! ### The weight -/

open Classical in
theorem edgeFactor_prod_openPair [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p)
    {ω : Config V} {x y : V} (hxy : x ≠ y) (hω : ¬ ω.Adj x y) :
    (1 - p x y) *
        ∏ e ∈ univ.filter (fun e : Sym2 V => ¬ e.IsDiag), edgeFactor hp (openPair ω x y) e =
      p x y * ∏ e ∈ univ.filter (fun e : Sym2 V => ¬ e.IsDiag), edgeFactor hp ω e := by
  have hmem : s(x, y) ∈ univ.filter (fun e : Sym2 V => ¬ e.IsDiag) := by simp [hxy]
  rw [← mul_prod_erase _ _ hmem, ← mul_prod_erase _ (edgeFactor hp ω) hmem]
  have hrest : ∏ e ∈ (univ.filter (fun e : Sym2 V => ¬ e.IsDiag)).erase s(x, y),
      edgeFactor hp (openPair ω x y) e =
      ∏ e ∈ (univ.filter (fun e : Sym2 V => ¬ e.IsDiag)).erase s(x, y), edgeFactor hp ω e := by
    refine prod_congr rfl fun e he => ?_
    simp only [edgeFactor, mem_edgeSet_openPair (ne_of_mem_erase he)]
  have hopen : edgeFactor hp (openPair ω x y) s(x, y) = p x y := by
    simp [edgeFactor, openPair_adj_self hxy, edgeParam_mk]
  have hclosed : edgeFactor hp ω s(x, y) = 1 - p x y := by
    simp [edgeFactor, hω, edgeParam_mk]
  rw [hrest, hopen, hclosed]
  ring

/-- **S28, joined.** `(1 − p_xy)·W(ω⁺) = p_xy·W(ω)`. -/
theorem rcWeight_openPair_of_reachable [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p)
    (q : ℝ) {ω : Config V} {x y : V} (hxy : x ≠ y) (hω : ¬ ω.Adj x y) (h : ω.Reachable x y) :
    (1 - p x y) * rcWeight hp q (openPair ω x y) = p x y * rcWeight hp q ω := by
  have he := edgeFactor_prod_openPair hp hxy hω
  simp only [rcWeight]
  rw [componentCount_openPair_of_reachable h, ← mul_assoc, he, mul_assoc]

/-- **S28, not joined.** `q·(1 − p_xy)·W(ω⁺) = p_xy·W(ω)`. -/
theorem rcWeight_openPair_of_not_reachable [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p)
    (q : ℝ) {ω : Config V} {x y : V} (hxy : x ≠ y) (hω : ¬ ω.Adj x y) (h : ¬ ω.Reachable x y) :
    q * (1 - p x y) * rcWeight hp q (openPair ω x y) = p x y * rcWeight hp q ω := by
  have he := edgeFactor_prod_openPair hp hxy hω
  have hk := componentCount_openPair_of_not_reachable hxy h
  simp only [rcWeight]
  rw [← hk, pow_succ]
  linear_combination q * q ^ componentCount (openPair ω x y) * he

/-- **S28, conditionally on the rest, joined.** The pair is open with probability `p_xy`. -/
theorem condOpen_of_reachable [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) (q : ℝ)
    {ω : Config V} {x y : V} (hxy : x ≠ y) (hω : ¬ ω.Adj x y) (h : ω.Reachable x y)
    (hW : 0 < rcWeight hp q ω) :
    rcWeight hp q (openPair ω x y) / (rcWeight hp q ω + rcWeight hp q (openPair ω x y)) =
      p x y := by
  have h1 := rcWeight_openPair_of_reachable hp q hxy hω h
  have hp1 : 0 < 1 - p x y := sub_pos.2 (hp.lt_one x y)
  have hW' : rcWeight hp q (openPair ω x y) = p x y * rcWeight hp q ω / (1 - p x y) := by
    rw [eq_div_iff hp1.ne']
    linarith
  have hsum : rcWeight hp q ω + rcWeight hp q (openPair ω x y) = rcWeight hp q ω / (1 - p x y) := by
    rw [hW']
    field_simp
    ring
  have hWne := hW.ne'
  rw [hsum, hW']
  field_simp

/-- **S28, conditionally on the rest, not joined.** The pair is open with probability
`ρ(p_xy, q)`. -/
theorem condOpen_of_not_reachable [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 0 < q) {ω : Config V} {x y : V} (hxy : x ≠ y) (hω : ¬ ω.Adj x y) (h : ¬ ω.Reachable x y)
    (hW : 0 < rcWeight hp q ω) :
    rcWeight hp q (openPair ω x y) / (rcWeight hp q ω + rcWeight hp q (openPair ω x y)) =
      linkValue (p x y) q := by
  have h1 := rcWeight_openPair_of_not_reachable hp q hxy hω h
  have hp0 := hp.nonneg x y
  have hp1 : 0 < 1 - p x y := sub_pos.2 (hp.lt_one x y)
  have hW' : rcWeight hp q (openPair ω x y) = p x y * rcWeight hp q ω / (q * (1 - p x y)) := by
    rw [eq_div_iff (by positivity)]
    linarith
  have hden : 0 < p x y + q * (1 - p x y) := by positivity
  have hsum : rcWeight hp q ω + rcWeight hp q (openPair ω x y) =
      rcWeight hp q ω * (p x y + q * (1 - p x y)) / (q * (1 - p x y)) := by
    rw [hW']
    field_simp
    ring
  have hWne := hW.ne'
  have hdne := hden.ne'
  rw [hsum, hW', linkValue]
  field_simp

/-! ### Pairing configurations with their openings -/

theorem openPair_sdiff {ω : Config V} {x y : V} (hω : ¬ ω.Adj x y) :
    openPair ω x y \ SimpleGraph.fromEdgeSet {s(x, y)} = ω := by
  ext u w
  simp only [openPair, SimpleGraph.sdiff_adj, SimpleGraph.sup_adj, SimpleGraph.fromEdgeSet_adj,
    Set.mem_singleton_iff]
  constructor
  · rintro ⟨h1 | h1, h2⟩
    · exact h1
    · exact absurd h1 h2
  · intro h
    refine ⟨Or.inl h, fun ⟨h2, _⟩ => ?_⟩
    rcases Sym2.eq_iff.1 h2 with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · exact hω h
    · exact hω h.symm

theorem sdiff_openPair {ω : Config V} {x y : V} (hω : ω.Adj x y) :
    openPair (ω \ SimpleGraph.fromEdgeSet {s(x, y)}) x y = ω := by
  ext u w
  simp only [openPair, SimpleGraph.sdiff_adj, SimpleGraph.sup_adj, SimpleGraph.fromEdgeSet_adj,
    Set.mem_singleton_iff]
  constructor
  · rintro (⟨h1, _⟩ | ⟨h2, _⟩)
    · exact h1
    · rcases Sym2.eq_iff.1 h2 with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
      · exact hω
      · exact hω.symm
  · intro h
    by_cases h2 : s(u, w) = s(x, y)
    · exact Or.inr ⟨h2, h.ne⟩
    · exact Or.inl ⟨h, fun h3 => h2 h3.1⟩

open Classical in
/-- Every configuration is a configuration without the pair, or its opening. -/
theorem sum_config_eq_sum_closed [Fintype V] {x y : V} (hxy : x ≠ y) (F : Config V → ℝ) :
    ∑ ω : Config V, F ω =
      ∑ ω ∈ univ.filter (fun ω : Config V => ¬ ω.Adj x y), (F ω + F (openPair ω x y)) := by
  rw [sum_add_distrib, ← sum_filter_add_sum_filter_not univ (fun ω : Config V => ¬ ω.Adj x y)]
  congr 1
  refine (sum_nbij' (fun ω => openPair ω x y) (fun ω => ω \ SimpleGraph.fromEdgeSet {s(x, y)})
    ?_ ?_ ?_ ?_ ?_).symm
  · intro ω _
    simp [openPair_adj_self hxy]
  · intro ω hω
    simp only [mem_filter, mem_univ, true_and, not_not] at hω
    simp [SimpleGraph.sdiff_adj, hxy]
  · intro ω hω
    simp only [mem_filter, mem_univ, true_and] at hω
    exact openPair_sdiff hω
  · intro ω hω
    simp only [mem_filter, mem_univ, true_and, not_not] at hω
    exact sdiff_openPair hω
  · intro _ _
    rfl

/-! ### Probability tools -/

theorem rcProb_nonneg [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ} (hq : 0 < q)
    (A : Set (Config V)) : 0 ≤ rcProb hp q A :=
  sum_nonneg fun ω _ => Set.indicator_nonneg (fun ω _ => rcMass_nonneg hp hq ω) ω

theorem rcProb_mono_set [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ} (hq : 0 < q)
    {A B : Set (Config V)} (h : A ⊆ B) : rcProb hp q A ≤ rcProb hp q B :=
  sum_le_sum fun ω _ => Set.indicator_le_indicator_of_subset h (fun ω => rcMass_nonneg hp hq ω) ω

theorem rcProb_add_compl [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 0 < q) (A : Set (Config V)) : rcProb hp q A + rcProb hp q Aᶜ = 1 := by
  rw [← rcProb_univ hp hq]
  simp only [rcProb, ← sum_add_distrib]
  refine sum_congr rfl fun ω _ => ?_
  rw [Set.indicator_univ]
  by_cases h : ω ∈ A <;> simp [h]

theorem rcProb_le_one [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ} (hq : 0 < q)
    (A : Set (Config V)) : rcProb hp q A ≤ 1 := by
  have := rcProb_add_compl hp hq A
  have := rcProb_nonneg hp hq Aᶜ
  linarith

/-- For `q ≥ 1`, opening a pair multiplies the weight by at most `p/(1 − p)`. -/
theorem rcWeight_openPair_le [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 1 ≤ q) {ω : Config V} {x y : V} (hxy : x ≠ y) (hω : ¬ ω.Adj x y) :
    (1 - p x y) * rcWeight hp q (openPair ω x y) ≤ p x y * rcWeight hp q ω := by
  by_cases h : ω.Reachable x y
  · exact (rcWeight_openPair_of_reachable hp q hxy hω h).le
  · have h1 := rcWeight_openPair_of_not_reachable hp q hxy hω h
    have hW := rcWeight_nonneg hp (zero_le_one.trans hq) (openPair ω x y)
    have hp1 : 0 ≤ 1 - p x y := (sub_pos.2 (hp.lt_one x y)).le
    nlinarith [mul_nonneg hp1 hW]

/-- For `q ≥ 1`, opening a pair multiplies the weight by at least `p/(q·(1 − p))`. -/
theorem rcWeight_openPair_ge [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 1 ≤ q) {ω : Config V} {x y : V} (hxy : x ≠ y) (hω : ¬ ω.Adj x y) :
    p x y * rcWeight hp q ω ≤ q * (1 - p x y) * rcWeight hp q (openPair ω x y) := by
  by_cases h : ω.Reachable x y
  · have h1 := rcWeight_openPair_of_reachable hp q hxy hω h
    have hW := rcWeight_nonneg hp (zero_le_one.trans hq) (openPair ω x y)
    have hp1 : 0 ≤ 1 - p x y := (sub_pos.2 (hp.lt_one x y)).le
    nlinarith [mul_nonneg hp1 hW]
  · exact (rcWeight_openPair_of_not_reachable hp q hxy hω h).ge

open Classical in
/-- The probability of an event, written over the configurations without the pair. -/
theorem rcProb_eq_sum_closed [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) (q : ℝ)
    {x y : V} (hxy : x ≠ y) (A : Set (Config V)) :
    rcProb hp q A = ∑ ω ∈ univ.filter (fun ω : Config V => ¬ ω.Adj x y),
      (A.indicator (rcMass hp q) ω + A.indicator (rcMass hp q) (openPair ω x y)) :=
  sum_config_eq_sum_closed hxy _

open Classical in
/-- **For S30.** With `q ≥ 1`, an event `B` that ignores the pair `{x, y}` keeps at least a `1 − p`
share of its probability on the pair's closing. -/
theorem rcProb_inter_closed_ge [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 1 ≤ q) {x y : V} (hxy : x ≠ y) {B : Set (Config V)}
    (hB : ∀ ω : Config V, ¬ ω.Adj x y → (ω ∈ B ↔ openPair ω x y ∈ B)) :
    (1 - p x y) * rcProb hp q B ≤ rcProb hp q (B ∩ {ω | ¬ ω.Adj x y}) := by
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hZ := rcPartition_pos hp hq0
  have hp1 : 0 ≤ 1 - p x y := (sub_pos.2 (hp.lt_one x y)).le
  have hp0 := hp.nonneg x y
  rw [rcProb_eq_sum_closed hp q hxy, rcProb_eq_sum_closed hp q hxy, mul_sum]
  refine sum_le_sum fun ω hω => ?_
  simp only [mem_filter, mem_univ, true_and] at hω
  have hcl : ω ∈ {ω : Config V | ¬ ω.Adj x y} := hω
  have hop : openPair ω x y ∉ {ω : Config V | ¬ ω.Adj x y} := by simp [openPair_adj_self hxy]
  have e1 : (B ∩ {ω : Config V | ¬ ω.Adj x y}).indicator (rcMass hp q) (openPair ω x y) = 0 :=
    Set.indicator_of_notMem (fun h => hop h.2) _
  rw [e1, add_zero]
  by_cases hb : ω ∈ B
  · have hb' := (hB ω hω).1 hb
    rw [Set.indicator_of_mem hb, Set.indicator_of_mem hb',
      Set.indicator_of_mem (Set.mem_inter hb hcl)]
    have hle := rcWeight_openPair_le hp hq hxy hω
    simp only [rcMass]
    rw [← add_div, mul_div_assoc', div_le_div_iff_of_pos_right hZ]
    nlinarith [rcWeight_nonneg hp hq0.le ω]
  · have hb' : openPair ω x y ∉ B := fun h => hb ((hB ω hω).2 h)
    have e2 : (B ∩ {ω : Config V | ¬ ω.Adj x y}).indicator (rcMass hp q) ω = 0 :=
      Set.indicator_of_notMem (fun h => hb h.1) _
    rw [Set.indicator_of_notMem hb, Set.indicator_of_notMem hb', e2]
    simp

open Classical in
/-- **For S30.** With `q ≥ 1`, the pair `{x, y}` is open with probability at least `ρ(p_xy, q)`. -/
theorem linkValue_le_rcProb_adj [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) {q : ℝ}
    (hq : 1 ≤ q) {x y : V} (hxy : x ≠ y) :
    linkValue (p x y) q ≤ rcProb hp q {ω | ω.Adj x y} := by
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hp1 : 0 < 1 - p x y := sub_pos.2 (hp.lt_one x y)
  have hp0 := hp.nonneg x y
  set a := rcProb hp q {ω | ω.Adj x y}
  have hb : rcProb hp q {ω | ω.Adj x y}ᶜ = 1 - a := by
    have := rcProb_add_compl hp hq0 {ω | ω.Adj x y}
    linarith
  -- `p·P(closed) ≤ q·(1 − p)·P(open)`
  have key : p x y * (1 - a) ≤ q * (1 - p x y) * a := by
    rw [← hb]
    simp only [a]
    rw [rcProb_eq_sum_closed hp q hxy, rcProb_eq_sum_closed hp q hxy, mul_sum, mul_sum]
    refine sum_le_sum fun ω hω => ?_
    simp only [mem_filter, mem_univ, true_and] at hω
    have h1 : ω ∈ {ω : Config V | ω.Adj x y}ᶜ := hω
    have h2 : openPair ω x y ∉ {ω : Config V | ω.Adj x y}ᶜ := by simp [openPair_adj_self hxy]
    have h3 : ω ∉ {ω : Config V | ω.Adj x y} := hω
    have h4 : openPair ω x y ∈ {ω : Config V | ω.Adj x y} := openPair_adj_self hxy
    rw [Set.indicator_of_mem h1, Set.indicator_of_notMem h2, Set.indicator_of_notMem h3,
      Set.indicator_of_mem h4, add_zero, zero_add]
    have hZ := rcPartition_pos hp hq0
    simp only [rcMass]
    rw [mul_div_assoc', mul_div_assoc', div_le_div_iff_of_pos_right hZ]
    exact rcWeight_openPair_ge hp hq hxy hω
  have hden : 0 < p x y + q * (1 - p x y) := by positivity
  rw [linkValue, div_le_iff₀ hden]
  nlinarith

/-! ### Witness -/

/-- On two vertices, `⊥` misses the pair, its endpoints are not joined, and the conditional
statement gives the one-edge value. -/
theorem condOpen_witness {p : Fin 2 → Fin 2 → ℝ} (hp : IsEdgeParameter p) {q : ℝ} (hq : 0 < q) :
    rcWeight hp q (openPair ⊥ 0 1) / (rcWeight hp q ⊥ + rcWeight hp q (openPair ⊥ 0 1)) =
      linkValue (p 0 1) q :=
  condOpen_of_not_reachable hp hq (by decide) (by simp)
    (by simp [SimpleGraph.reachable_bot]) (rcWeight_bot_pos hp hq)

#print axioms reachable_openPair_iff
#print axioms componentCount_openPair_of_reachable
#print axioms componentCount_openPair_of_not_reachable
#print axioms rcWeight_openPair_of_reachable
#print axioms rcWeight_openPair_of_not_reachable
#print axioms condOpen_of_reachable
#print axioms condOpen_of_not_reachable
#print axioms sum_config_eq_sum_closed
#print axioms rcProb_add_compl
#print axioms rcProb_inter_closed_ge
#print axioms linkValue_le_rcProb_adj
#print axioms condOpen_witness

end Bifiltration
