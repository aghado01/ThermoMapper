import Lemmas.RandomCluster
import Mathlib.Data.ZMod.Defs
import Mathlib.Data.Set.Card

/-!
# Symmetry of the random-cluster measure (S32)

A permutation `π` of `V` with `p (π i) (π j) = p i j` moves configurations by
`permConfig π ω = ω.comap π⁻¹`, an isomorphism `ω ≃g permConfig π ω`.

* `rcWeight_permConfig`: the weight is invariant, since `π` permutes the pairs, keeps their
  parameters, and an isomorphism keeps the cluster count.
* `rcProb_image`, `rcProb_conn_perm`: the probability of an event equals that of its image; in
  particular `P(π i ↔ π j) = P(i ↔ j)`.
* `connCutGraph_perm_adj`, `connCutGraph_perm_iso`: when `π` preserves `J`, it is an automorphism
  of `connCutGraph J φ β θ` at every `β ≥ 0` and `θ`.
* On `ZMod n` with `J` depending only on `i − j` (`connCutGraph_translate`): adjacency in every cut
  graph depends only on `i − j`, every vertex has the same degree, and the clusters are translates
  of one another.
-/

universe u

open Finset

namespace Bifiltration

variable {V : Type u}

/-- The image of a configuration under a permutation. -/
def permConfig (π : Equiv.Perm V) (ω : Config V) : Config V :=
  ω.comap π.symm

@[simp]
theorem permConfig_adj (π : Equiv.Perm V) (ω : Config V) {u v : V} :
    (permConfig π ω).Adj u v ↔ ω.Adj (π.symm u) (π.symm v) := by
  simp [permConfig]

theorem permConfig_symm_permConfig (π : Equiv.Perm V) (ω : Config V) :
    permConfig π.symm (permConfig π ω) = ω := by
  ext u v
  simp

theorem permConfig_permConfig_symm (π : Equiv.Perm V) (ω : Config V) :
    permConfig π (permConfig π.symm ω) = ω := by
  ext u v
  simp

/-- `permConfig π` as a bijection of configurations. -/
def permConfigEquiv (π : Equiv.Perm V) : Config V ≃ Config V where
  toFun := permConfig π
  invFun := permConfig π.symm
  left_inv := permConfig_symm_permConfig π
  right_inv := permConfig_permConfig_symm π

/-- `π` is an isomorphism from `ω` to its image. -/
def permConfigIso (π : Equiv.Perm V) (ω : Config V) : ω ≃g permConfig π ω where
  toEquiv := π
  map_rel_iff' := by simp

theorem componentCount_permConfig (π : Equiv.Perm V) (ω : Config V) :
    componentCount (permConfig π ω) = componentCount ω :=
  (Nat.card_congr (permConfigIso π ω).connectedComponentEquiv).symm

theorem reachable_permConfig_iff (π : Equiv.Perm V) (ω : Config V) {i j : V} :
    (permConfig π ω).Reachable (π i) (π j) ↔ ω.Reachable i j :=
  (permConfigIso π ω).reachable_iff

/-- The parameters are invariant under `π`. -/
def IsInvariant (π : Equiv.Perm V) (p : V → V → ℝ) : Prop :=
  ∀ i j, p (π i) (π j) = p i j

theorem edgeParam_map {p : V → V → ℝ} (hp : IsEdgeParameter p) {π : Equiv.Perm V}
    (hπ : IsInvariant π p) (e : Sym2 V) : edgeParam hp (Sym2.map π e) = edgeParam hp e := by
  induction e using Sym2.ind with
  | _ u v => simp [edgeParam_mk, hπ u v]

theorem edgeFactor_map {p : V → V → ℝ} (hp : IsEdgeParameter p) {π : Equiv.Perm V}
    (hπ : IsInvariant π p) (ω : Config V) (e : Sym2 V) :
    edgeFactor hp (permConfig π ω) (Sym2.map π e) = edgeFactor hp ω e := by
  have hmem : Sym2.map π e ∈ (permConfig π ω).edgeSet ↔ e ∈ ω.edgeSet := by
    induction e using Sym2.ind with
    | _ u v => simp
  unfold edgeFactor
  rw [edgeParam_map hp hπ]
  by_cases h : e ∈ ω.edgeSet
  · rw [if_pos (hmem.2 h), if_pos h]
  · rw [if_neg (fun h' => h (hmem.1 h')), if_neg h]

open Classical in
/-- **S32.** The weight is invariant under an invariant permutation. -/
theorem rcWeight_permConfig [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) (q : ℝ)
    {π : Equiv.Perm V} (hπ : IsInvariant π p) (ω : Config V) :
    rcWeight hp q (permConfig π ω) = rcWeight hp q ω := by
  simp only [rcWeight, componentCount_permConfig]
  congr 1
  refine (prod_nbij' (Sym2.map π) (Sym2.map π.symm) ?_ ?_ ?_ ?_ ?_).symm
  · intro e he
    induction e using Sym2.ind with
    | _ u v => simpa [Sym2.mk_isDiag_iff] using he
  · intro e he
    induction e using Sym2.ind with
    | _ u v => simpa [Sym2.mk_isDiag_iff] using he
  · intro e _
    rw [Sym2.map_map]
    simp
  · intro e _
    rw [Sym2.map_map]
    simp
  · intro e _
    exact (edgeFactor_map hp hπ ω e).symm

open Classical in
theorem rcPartition_permConfig [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) (q : ℝ)
    {π : Equiv.Perm V} (hπ : IsInvariant π p) :
    ∑ ω : Config V, rcWeight hp q (permConfig π ω) = rcPartition hp q := by
  simp only [rcWeight_permConfig hp q hπ, rcPartition]

/-- An event and an event that `π` carries onto it have the same probability. -/
theorem rcProb_eq_of_perm [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) (q : ℝ)
    {π : Equiv.Perm V} (hπ : IsInvariant π p) {A A' : Set (Config V)}
    (hAA' : ∀ ω, permConfig π ω ∈ A' ↔ ω ∈ A) : rcProb hp q A' = rcProb hp q A := by
  classical
  unfold rcProb
  rw [← (permConfigEquiv π).sum_comp]
  refine sum_congr rfl fun ω _ => ?_
  have hmass : rcMass hp q (permConfig π ω) = rcMass hp q ω := by
    simp only [rcMass, rcWeight_permConfig hp q hπ]
  change A'.indicator (rcMass hp q) (permConfig π ω) = A.indicator (rcMass hp q) ω
  by_cases h : ω ∈ A
  · rw [Set.indicator_of_mem ((hAA' ω).2 h), Set.indicator_of_mem h, hmass]
  · rw [Set.indicator_of_notMem (fun h' => h ((hAA' ω).1 h')), Set.indicator_of_notMem h]

/-- **S32.** The probability of an event equals the probability of its image under `π`. -/
theorem rcProb_image [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) (q : ℝ)
    {π : Equiv.Perm V} (hπ : IsInvariant π p) (A : Set (Config V)) :
    rcProb hp q (permConfig π '' A) = rcProb hp q A :=
  rcProb_eq_of_perm hp q hπ fun _ =>
    (permConfigEquiv π).injective.mem_set_image (f := permConfig π) |>.trans Iff.rfl

/-- **S32.** `P(π i ↔ π j) = P(i ↔ j)`. -/
theorem rcProb_conn_perm [Fintype V] {p : V → V → ℝ} (hp : IsEdgeParameter p) (q : ℝ)
    {π : Equiv.Perm V} (hπ : IsInvariant π p) (i j : V) :
    rcProb hp q (Conn (π i) (π j)) = rcProb hp q (Conn i j) :=
  rcProb_eq_of_perm hp q hπ fun ω => reachable_permConfig_iff π ω

theorem pe_invariant {J : V → V → ℝ} {π : Equiv.Perm V} (hπ : IsInvariant π J) (β : ℝ) :
    IsInvariant π (pe J β) := fun i j => by simp [pe, hπ i j]

/-- **S32.** When `π` preserves `J`, adjacency in every cut graph is invariant under `π`. -/
theorem connCutGraph_perm_adj [Fintype V] (J : V → V → ℝ) (hJ : ∀ i j, 0 ≤ J i j)
    (hJs : ∀ i j, J i j = J j i) {q : ℝ} (φ : (V → V → ℝ) → Set (Config V) → ℝ)
    (hφ : IsRandomCluster φ q) {π : Equiv.Perm V} (hπ : IsInvariant π J) {β : ℝ} (hβ : 0 ≤ β)
    (θ : ℝ) (i j : V) :
    (connCutGraph J φ β θ).Adj (π i) (π j) ↔ (connCutGraph J φ β θ).Adj i j := by
  have hp := pe_isEdgeParameter J hJ hJs hβ
  simp only [connCutGraph, hφ _ hp, rcProb_conn_perm hp q (pe_invariant hπ β), ne_eq,
    π.injective.eq_iff]

/-- **S32.** When `π` preserves `J`, it is an automorphism of the cut graph at every `β ≥ 0` and
`θ`. -/
def connCutGraph_perm_iso [Fintype V] (J : V → V → ℝ) (hJ : ∀ i j, 0 ≤ J i j)
    (hJs : ∀ i j, J i j = J j i) {q : ℝ} (φ : (V → V → ℝ) → Set (Config V) → ℝ)
    (hφ : IsRandomCluster φ q) {π : Equiv.Perm V} (hπ : IsInvariant π J) {β : ℝ} (hβ : 0 ≤ β)
    (θ : ℝ) : connCutGraph J φ β θ ≃g connCutGraph J φ β θ where
  toEquiv := π
  map_rel_iff' := connCutGraph_perm_adj J hJ hJs φ hφ hπ hβ θ _ _

/-! ### Translations on `ZMod n` -/

section Translate

variable {n : ℕ} [NeZero n]

/-- **S32, witness.** On `ZMod n` with `J` depending only on `i − j`, every translation is an
automorphism of every cut graph: adjacency depends only on `i − j`, every vertex has the same
degree, and the clusters are translates of one another. -/
theorem connCutGraph_translate (J : ZMod n → ZMod n → ℝ) (hJ : ∀ i j, 0 ≤ J i j)
    (hJs : ∀ i j, J i j = J j i) (hJt : ∀ i j c, J (i + c) (j + c) = J i j) {q : ℝ}
    (φ : (ZMod n → ZMod n → ℝ) → Set (Config (ZMod n)) → ℝ) (hφ : IsRandomCluster φ q)
    {β : ℝ} (hβ : 0 ≤ β) (θ : ℝ) :
    (∀ i j, (connCutGraph J φ β θ).Adj i j ↔ (connCutGraph J φ β θ).Adj (i - j) 0) ∧
      (∀ i, ((connCutGraph J φ β θ).neighborSet i).ncard =
        ((connCutGraph J φ β θ).neighborSet 0).ncard) ∧
      (∀ i j c, (connCutGraph J φ β θ).Reachable (i + c) (j + c) ↔
        (connCutGraph J φ β θ).Reachable i j) := by
  have htr : ∀ c : ZMod n, IsInvariant (Equiv.addRight c) J := fun c i j => hJt i j c
  have hadj := fun c => connCutGraph_perm_adj J hJ hJs φ hφ (htr c) hβ θ
  refine ⟨fun i j => ?_, fun i => ?_, fun i j c => ?_⟩
  · have := hadj (-j) i j
    simp only [Equiv.coe_addRight, add_neg_cancel] at this
    rw [← this, sub_eq_add_neg]
  · have himage : (connCutGraph J φ β θ).neighborSet i =
        (fun v => v + i) '' (connCutGraph J φ β θ).neighborSet 0 := by
      ext v
      simp only [SimpleGraph.mem_neighborSet, Set.mem_image]
      constructor
      · intro h
        refine ⟨v - i, ?_, by ring⟩
        have := hadj (-i) i v
        simp only [Equiv.coe_addRight, add_neg_cancel] at this
        rw [sub_eq_add_neg]
        exact this.2 h
      · rintro ⟨w, hw, rfl⟩
        have := hadj i 0 w
        simp only [Equiv.coe_addRight, zero_add] at this
        exact this.2 hw
    rw [himage, Set.ncard_image_of_injective _ (add_left_injective i)]
  · exact (connCutGraph_perm_iso J hJ hJs φ hφ (htr c) hβ θ).reachable_iff

/-- The nearest-neighbour ring coupling on `ZMod n`. -/
noncomputable def ringCoupling (i j : ZMod n) : ℝ :=
  if i - j = 1 ∨ j - i = 1 then 1 else 0

omit [NeZero n] in
theorem ringCoupling_props :
    (∀ i j : ZMod n, 0 ≤ ringCoupling i j) ∧ (∀ i j : ZMod n, ringCoupling i j = ringCoupling j i) ∧
      ∀ i j c : ZMod n, ringCoupling (i + c) (j + c) = ringCoupling i j := by
  refine ⟨fun i j => ?_, fun i j => ?_, fun i j c => ?_⟩
  · unfold ringCoupling
    split_ifs <;> norm_num
  · unfold ringCoupling
    split_ifs <;> first | rfl | (exfalso; tauto)
  · unfold ringCoupling
    simp only [add_sub_add_right_eq_sub]

/-- The ring coupling meets the translation witness's hypotheses. -/
theorem connCutGraph_translate_witness {q β θ : ℝ} (hβ : 0 ≤ β) (i j c : ZMod n) :
    (connCutGraph ringCoupling (randomCluster q) β θ).Reachable (i + c) (j + c) ↔
      (connCutGraph ringCoupling (randomCluster q) β θ).Reachable i j :=
  (connCutGraph_translate ringCoupling ringCoupling_props.1 ringCoupling_props.2.1
    ringCoupling_props.2.2 (randomCluster q) (isRandomCluster_randomCluster q) hβ θ).2.2 i j c

end Translate

#print axioms rcWeight_permConfig
#print axioms rcProb_image
#print axioms rcProb_conn_perm
#print axioms connCutGraph_perm_adj
#print axioms connCutGraph_translate
#print axioms connCutGraph_translate_witness

end Bifiltration
