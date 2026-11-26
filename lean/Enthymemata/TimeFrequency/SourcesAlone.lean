import Enthymemata.TimeFrequency.SharedKernelViews
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.GroupTheory.CosetCover
import Mathlib.GroupTheory.SpecificGroups.Cyclic

/-! # Where a source is alone: unions of models, periods, and two channels

* A subgroup inside the union of two subgroups is inside one of them, so a union of two
  incomparable models fixes the pair. The model in which at most one source is active is found
  from its image under the sum and separated by it when the two parts meet in `0`; its hull under
  that view is larger. Over the field of two elements three sources break this.
* Over an infinite field, and for subgroups of a cyclic group, a finite antichain of models is
  fixed by its union.
* Periodic sources on `ZMod n`: `P_d ∩ P_e = P_gcd(d, e)`, `P_d` has dimension `d`, the mixture
  fixes each source up to a part of period `gcd(d, e)`, and when `2 ≠ 0` the sum `P_d + P_e`
  contains `P_f` exactly when `f` divides `d` or `e`, so it fixes an incomparable pair of periods.
* Two channels: coherence is at most one, with equality exactly for proportional channels; for an
  invertible mixing it is one exactly when one source is silent or the two are proportional. Bleed
  between separate microphones is found in single talk and removed where `1 − g₁₂ g₂₁` allows. -/

open Set Module

namespace TimeFrequency.SourcesAlone

open UnpairedModels SharedKernelViews

/-! ### A pair fixed by covering relations -/

/-- **Two incomparable pairs, each member below a member of the other pair, are equal as unordered
pairs**, for any transitive and antisymmetric relation. -/
theorem pair_eq_of_cover {α : Type*} (r : α → α → Prop) (htrans : ∀ x y z, r x y → r y z → r x z)
    (hanti : ∀ x y, r x y → r y x → x = y) {a b a' b' : α} (hab : ¬ r a b) (hba : ¬ r b a)
    (hab' : ¬ r a' b') (hba' : ¬ r b' a') (h1 : r a a' ∨ r a b') (h2 : r b a' ∨ r b b')
    (h3 : r a' a ∨ r a' b) (h4 : r b' a ∨ r b' b) : (a = a' ∧ b = b') ∨ (a = b' ∧ b = a') := by
  rcases h1 with h1 | h1
  · rcases h3 with h3 | h3
    · have ha := hanti a a' h1 h3
      subst ha
      have hb : r b b' := h2.resolve_left hba
      have hb' : r b' b := h4.resolve_left hba'
      exact Or.inl ⟨rfl, hanti b b' hb hb'⟩
    · exact absurd (htrans a a' b h1 h3) hab
  · rcases h4 with h4 | h4
    · have ha := hanti a b' h1 h4
      subst ha
      have hb : r b a' := h2.resolve_right hba
      have hb' : r a' b := h3.resolve_left hab'
      exact Or.inr ⟨rfl, hanti b a' hb hb'⟩
    · exact absurd (htrans a b' b h1 h4) hab

/-! ### Part 2: a union shows its parts -/

section Unions

variable {G : Type*} [AddGroup G]

/-- **A subgroup inside the union of two subgroups is inside one of them.** -/
theorem le_or_le_of_subset_union {A B C : AddSubgroup G} (h : (C : Set G) ⊆ A ∪ B) :
    C ≤ A ∨ C ≤ B := by
  by_contra hc
  push Not at hc
  obtain ⟨hA, hB⟩ := hc
  obtain ⟨x, hxC, hxA⟩ := SetLike.not_le_iff_exists.1 hA
  obtain ⟨y, hyC, hyB⟩ := SetLike.not_le_iff_exists.1 hB
  have hxB : x ∈ B := (h hxC).resolve_left hxA
  have hyA : y ∈ A := (h hyC).resolve_right hyB
  rcases h (C.add_mem hxC hyC) with hs | hs
  · have := A.sub_mem (show x + y ∈ A from hs) hyA
    rw [add_sub_cancel_right] at this
    exact hxA this
  · have := B.add_mem (B.neg_mem hxB) (show x + y ∈ B from hs)
    rw [neg_add_cancel_left] at this
    exact hyB this

/-- **The same for submodules.** -/
theorem le_or_le_of_subset_union' {R M : Type*} [Ring R] [AddCommGroup M] [Module R M]
    {A B C : Submodule R M} (h : (C : Set M) ⊆ A ∪ B) : C ≤ A ∨ C ≤ B := by
  have := le_or_le_of_subset_union (A := A.toAddSubgroup) (B := B.toAddSubgroup)
    (C := C.toAddSubgroup) h
  simpa only [Submodule.toAddSubgroup_le] using this

/-- **A union of two incomparable subgroups fixes the pair.** -/
theorem pair_eq_of_union_eq {A B A' B' : AddSubgroup G} (hab : ¬ A ≤ B) (hba : ¬ B ≤ A)
    (hab' : ¬ A' ≤ B') (hba' : ¬ B' ≤ A')
    (h : (A : Set G) ∪ (B : Set G) = (A' : Set G) ∪ (B' : Set G)) :
    (A = A' ∧ B = B') ∨ (A = B' ∧ B = A') :=
  pair_eq_of_cover (· ≤ ·) (fun _ _ _ => le_trans) (fun _ _ => le_antisymm) hab hba hab' hba'
    (le_or_le_of_subset_union (h ▸ subset_union_left))
    (le_or_le_of_subset_union (h ▸ subset_union_right))
    (le_or_le_of_subset_union (h.symm ▸ subset_union_left))
    (le_or_le_of_subset_union (h.symm ▸ subset_union_right))

/-- **The same for submodules.** -/
theorem pair_eq_of_union_eq' {R M : Type*} [Ring R] [AddCommGroup M] [Module R M]
    {A B A' B' : Submodule R M} (hab : ¬ A ≤ B) (hba : ¬ B ≤ A) (hab' : ¬ A' ≤ B')
    (hba' : ¬ B' ≤ A') (h : (A : Set M) ∪ (B : Set M) = (A' : Set M) ∪ (B' : Set M)) :
    (A = A' ∧ B = B') ∨ (A = B' ∧ B = A') :=
  pair_eq_of_cover (· ≤ ·) (fun _ _ _ => le_trans) (fun _ _ => le_antisymm) hab hba hab' hba'
    (le_or_le_of_subset_union' (h ▸ subset_union_left))
    (le_or_le_of_subset_union' (h ▸ subset_union_right))
    (le_or_le_of_subset_union' (h.symm ▸ subset_union_left))
    (le_or_le_of_subset_union' (h.symm ▸ subset_union_right))

theorem eq_bot_of_le_of_inter {X Y Z : AddSubgroup G} (hY : X ≤ Y) (hZ : X ≤ Z)
    (hd : (Y : Set G) ∩ (Z : Set G) ⊆ {0}) : X = ⊥ :=
  le_antisymm (fun _ hx => hd ⟨hY hx, hZ hx⟩) bot_le

theorem pair_eq_of_bot {A B A' B' : AddSubgroup G} (hA : A = ⊥)
    (hd' : (A' : Set G) ∩ (B' : Set G) ⊆ {0})
    (h : (A : Set G) ∪ (B : Set G) = (A' : Set G) ∪ (B' : Set G)) :
    (A = A' ∧ B = B') ∨ (A = B' ∧ B = A') := by
  subst hA
  have hU : (A' : Set G) ∪ B' = B := by
    rw [← h, AddSubgroup.coe_bot, Set.union_eq_right.2 (singleton_subset_iff.2 B.zero_mem)]
  have hA'B : A' ≤ B := fun x hx => by
    have : x ∈ (B : Set G) := by rw [← hU]; exact Or.inl hx
    exact this
  have hB'B : B' ≤ B := fun x hx => by
    have : x ∈ (B : Set G) := by rw [← hU]; exact Or.inr hx
    exact this
  rcases le_or_le_of_subset_union (C := B) (A := A') (B := B') hU.symm.subset with h1 | h1
  · have e : A' = B := le_antisymm hA'B h1
    have hb : B' = ⊥ := eq_bot_of_le_of_inter (hB'B.trans h1) le_rfl hd'
    exact Or.inr ⟨hb.symm, e.symm⟩
  · have e : B' = B := le_antisymm hB'B h1
    have ha : A' = ⊥ := eq_bot_of_le_of_inter le_rfl (hA'B.trans h1) hd'
    exact Or.inl ⟨ha.symm, e.symm⟩

/-- **Subgroups meeting in `0` are fixed by their union**, as an unordered pair. -/
theorem pair_eq_of_union_eq_of_inter {A B A' B' : AddSubgroup G}
    (hd : (A : Set G) ∩ (B : Set G) ⊆ {0}) (hd' : (A' : Set G) ∩ (B' : Set G) ⊆ {0})
    (h : (A : Set G) ∪ (B : Set G) = (A' : Set G) ∪ (B' : Set G)) :
    (A = A' ∧ B = B') ∨ (A = B' ∧ B = A') := by
  have hd2 : (B : Set G) ∩ (A : Set G) ⊆ {0} := by rw [inter_comm]; exact hd
  have hd2' : (B' : Set G) ∩ (A' : Set G) ⊆ {0} := by rw [inter_comm]; exact hd'
  by_cases hA : A = ⊥
  · exact pair_eq_of_bot hA hd' h
  by_cases hB : B = ⊥
  · rcases pair_eq_of_bot hB hd' (by rw [union_comm]; exact h) with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact Or.inr ⟨h2, h1⟩
    · exact Or.inl ⟨h2, h1⟩
  by_cases hA' : A' = ⊥
  · rcases pair_eq_of_bot hA' hd h.symm with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact Or.inl ⟨h1.symm, h2.symm⟩
    · exact Or.inr ⟨h2.symm, h1.symm⟩
  by_cases hB' : B' = ⊥
  · rcases pair_eq_of_bot hB' hd (by rw [union_comm]; exact h.symm) with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact Or.inr ⟨h1.symm, h2.symm⟩
    · exact Or.inl ⟨h2.symm, h1.symm⟩
  exact pair_eq_of_union_eq (fun hle => hA (eq_bot_of_le_of_inter le_rfl hle hd))
    (fun hle => hB (eq_bot_of_le_of_inter le_rfl hle hd2))
    (fun hle => hA' (eq_bot_of_le_of_inter le_rfl hle hd'))
    (fun hle => hB' (eq_bot_of_le_of_inter le_rfl hle hd2')) h

end Unions

/-! ### The exclusive model -/

section Exclusive

variable {W : Type*} [AddCommGroup W]

/-- The exclusive model: the pairs `(x, 0)` with `x ∈ X₁` and `(0, x)` with `x ∈ X₂`. -/
def exclusive (X₁ X₂ : Set W) : Set (W × W) :=
  (fun x => (x, (0 : W))) '' X₁ ∪ (fun x => ((0 : W), x)) '' X₂

/-- The one view, the sum of the two sources. -/
def sumView (c : W × W) : W := c.1 + c.2

/-- **The sum maps the exclusive model onto `X₁ ∪ X₂`.** -/
theorem sumView_image_exclusive (X₁ X₂ : Set W) : sumView '' exclusive X₁ X₂ = X₁ ∪ X₂ := by
  ext w
  simp only [exclusive, sumView, mem_image, mem_union]
  constructor
  · rintro ⟨c, ⟨x, hx, rfl⟩ | ⟨x, hx, rfl⟩, rfl⟩
    · exact Or.inl (by simpa using hx)
    · exact Or.inr (by simpa using hx)
  · rintro (hw | hw)
    · exact ⟨(w, 0), Or.inl ⟨w, hw, rfl⟩, add_zero w⟩
    · exact ⟨(0, w), Or.inr ⟨w, hw, rfl⟩, zero_add w⟩

/-- **The sum is injective on the exclusive model exactly when `X₁` and `X₂` meet in `0` only.** -/
theorem injOn_sumView_iff (X₁ X₂ : Set W) :
    InjOn sumView (exclusive X₁ X₂) ↔ X₁ ∩ X₂ ⊆ {0} := by
  constructor
  · intro hinj x ⟨hx1, hx2⟩
    have := hinj (Or.inl ⟨x, hx1, rfl⟩) (Or.inr ⟨x, hx2, rfl⟩) (by simp [sumView])
    exact (Prod.ext_iff.1 this).1
  · intro hd c hc c' hc' hcc
    simp only [sumView] at hcc
    rcases hc with ⟨x, hx, rfl⟩ | ⟨x, hx, rfl⟩ <;> rcases hc' with ⟨y, hy, rfl⟩ | ⟨y, hy, rfl⟩
    · simp only [add_zero] at hcc; rw [hcc]
    · simp only [add_zero, zero_add] at hcc
      subst hcc
      have := hd ⟨hx, hy⟩
      rw [mem_singleton_iff] at this
      rw [this]
    · simp only [add_zero, zero_add] at hcc
      subst hcc
      have := hd ⟨hy, hx⟩
      rw [mem_singleton_iff] at this
      rw [this]
    · simp only [zero_add] at hcc; rw [hcc]

/-- **Among exclusive models of subgroups meeting in `0`, the image fixes the model up to exchanging
the sources.** -/
theorem exclusive_determined {A B A' B' : AddSubgroup W} (hd : (A : Set W) ∩ (B : Set W) ⊆ {0})
    (hd' : (A' : Set W) ∩ (B' : Set W) ⊆ {0})
    (h : sumView '' exclusive (A : Set W) B = sumView '' exclusive (A' : Set W) B') :
    (A = A' ∧ B = B') ∨ (A = B' ∧ B = A') := by
  rw [sumView_image_exclusive, sumView_image_exclusive] at h
  exact pair_eq_of_union_eq_of_inter hd hd' h

/-- **The hull of the exclusive model under the one view** is the set of pairs whose sum lies in
`X₁ ∪ X₂`. -/
theorem hull_exclusive (X₁ X₂ : Set W) :
    hull (fun _ : Unit => sumView) (exclusive X₁ X₂) = {c | c.1 + c.2 ∈ X₁ ∪ X₂} := by
  ext c
  simp only [hull, mem_setOf_eq, sumView_image_exclusive]
  exact ⟨fun h => h (), fun h _ => h⟩

/-- **…which is larger than the model** once `X₁` holds `0` and `W` a nonzero element. -/
theorem exclusive_ne_hull {X₁ X₂ : Set W} (h0 : (0 : W) ∈ X₁) {x : W} (hx0 : x ≠ 0) :
    exclusive X₁ X₂ ≠ hull (fun _ : Unit => sumView) (exclusive X₁ X₂) := by
  intro h
  have hmem : (x, -x) ∈ hull (fun _ : Unit => sumView) (exclusive X₁ X₂) := by
    rw [hull_exclusive]
    simpa using Or.inl h0
  rw [← h] at hmem
  rcases hmem with ⟨y, -, hy⟩ | ⟨y, -, hy⟩
  · exact hx0 (neg_eq_zero.1 (Prod.ext_iff.1 hy).2.symm)
  · exact hx0 (Prod.ext_iff.1 hy).1.symm

end Exclusive

/-! ### Three sources over the field of two elements -/

section Three

/-- `(ZMod 2)³`. -/
abbrev V3 := ZMod 2 × ZMod 2 × ZMod 2

theorem neg_V3 : ∀ a : V3, -a = a := by decide

/-- The subgroup with a given finite carrier closed under addition. -/
def ofFinset (S : Finset V3) (h0 : (0 : V3) ∈ S) (hadd : ∀ a ∈ S, ∀ b ∈ S, a + b ∈ S) :
    AddSubgroup V3 where
  carrier := S
  zero_mem' := h0
  add_mem' ha hb := hadd _ ha _ hb
  neg_mem' {a} ha := by
    rw [neg_V3 a]
    exact ha

theorem mem_ofFinset {S : Finset V3} {h0 hadd} {v : V3} : v ∈ ofFinset S h0 hadd ↔ v ∈ S :=
  Iff.rfl

/-- The three subgroups of order four containing `(1, 0, 0)`. -/
def H₁ : AddSubgroup V3 := ofFinset {0, (1, 0, 0), (0, 1, 0), (1, 1, 0)} (by decide) (by decide)
def H₂ : AddSubgroup V3 := ofFinset {0, (1, 0, 0), (0, 0, 1), (1, 0, 1)} (by decide) (by decide)
def H₃ : AddSubgroup V3 := ofFinset {0, (1, 0, 0), (0, 1, 1), (1, 1, 1)} (by decide) (by decide)
/-- The three subgroups of order four containing `(0, 1, 0)`. -/
def K₁ : AddSubgroup V3 := ofFinset {0, (0, 1, 0), (1, 0, 0), (1, 1, 0)} (by decide) (by decide)
def K₂ : AddSubgroup V3 := ofFinset {0, (0, 1, 0), (0, 0, 1), (0, 1, 1)} (by decide) (by decide)
def K₃ : AddSubgroup V3 := ofFinset {0, (0, 1, 0), (1, 0, 1), (1, 1, 1)} (by decide) (by decide)

/-- **Three sources break it over the field of two elements**: two different triples of pairwise
incomparable subgroups of `(ZMod 2)³` with one union. -/
theorem three_sources :
    (H₁ : Set V3) ∪ H₂ ∪ H₃ = (K₁ : Set V3) ∪ K₂ ∪ K₃ ∧
      (¬ H₁ ≤ H₂ ∧ ¬ H₂ ≤ H₁ ∧ ¬ H₁ ≤ H₃ ∧ ¬ H₃ ≤ H₁ ∧ ¬ H₂ ≤ H₃ ∧ ¬ H₃ ≤ H₂) ∧
      (¬ K₁ ≤ K₂ ∧ ¬ K₂ ≤ K₁ ∧ ¬ K₁ ≤ K₃ ∧ ¬ K₃ ≤ K₁ ∧ ¬ K₂ ≤ K₃ ∧ ¬ K₃ ≤ K₂) ∧
      (H₂ ≠ K₁ ∧ H₂ ≠ K₂ ∧ H₂ ≠ K₃) := by
  have hle : ∀ {S T : Finset V3} {h0 hadd h0' hadd'},
      ofFinset S h0 hadd ≤ ofFinset T h0' hadd' ↔ S ⊆ T := fun {S T _ _ _ _} =>
    ⟨fun h v hv => h hv, fun h v hv => h hv⟩
  have hne : ∀ {S T : Finset V3} {h0 hadd h0' hadd'}, ¬ S ⊆ T →
      ofFinset S h0 hadd ≠ ofFinset T h0' hadd' := fun {S T _ _ _ _} hST h =>
    hST (hle.1 h.le)
  refine ⟨?_, ?_, ?_, ?_⟩
  · ext v
    simp only [mem_union, SetLike.mem_coe, H₁, H₂, H₃, K₁, K₂, K₃, mem_ofFinset]
    revert v
    decide
  · simp only [H₁, H₂, H₃, hle]
    decide
  · simp only [K₁, K₂, K₃, hle]
    decide
  · refine ⟨hne (by decide), hne (by decide), hne (by decide)⟩

end Three

/-- **Instance, part 2: in `ZMod 6` the subgroups of orders `2` and `3` are incomparable**, their
orders not dividing each other. -/
theorem zmod6_instance :
    ¬ AddSubgroup.zmultiples (3 : ZMod 6) ≤ AddSubgroup.zmultiples 2 ∧
      ¬ AddSubgroup.zmultiples (2 : ZMod 6) ≤ AddSubgroup.zmultiples 3 := by
  have c3 : Nat.card (AddSubgroup.zmultiples (3 : ZMod 6)) = 2 := by
    rw [Nat.card_zmultiples, show (3 : ZMod 6) = ((3 : ℕ) : ZMod 6) from rfl,
      ZMod.addOrderOf_coe _ (by norm_num)]
    rfl
  have c2 : Nat.card (AddSubgroup.zmultiples (2 : ZMod 6)) = 3 := by
    rw [Nat.card_zmultiples, show (2 : ZMod 6) = ((2 : ℕ) : ZMod 6) from rfl,
      ZMod.addOrderOf_coe _ (by norm_num)]
    rfl
  refine ⟨fun h => ?_, fun h => ?_⟩
  · have := AddSubgroup.card_dvd_of_le h
    rw [c3, c2] at this
    norm_num at this
  · have := AddSubgroup.card_dvd_of_le h
    rw [c3, c2] at this
    norm_num at this

/-! ### Part 2, attempts: finite antichains of models -/

section Antichains

/-- **Over an infinite field a subspace inside a finite union of subspaces is inside one of
them.** -/
theorem exists_le_of_subset_iUnion {k E : Type*} [Field k] [Infinite k] [AddCommGroup E]
    [Module k E] {ι : Type*} [Finite ι] (p : ι → Submodule k E) (C : Submodule k E)
    (h : (C : Set E) ⊆ ⋃ i, (p i : Set E)) : ∃ i, C ≤ p i := by
  have hcov : ⋃ i, ((p i).comap C.subtype : Set C) = Set.univ := by
    ext x
    simp only [mem_iUnion, SetLike.mem_coe, Submodule.mem_comap, Submodule.subtype_apply,
      mem_univ, iff_true]
    simpa using h x.2
  obtain ⟨i, hi⟩ := Subspace.exists_eq_top_of_iUnion_eq_univ hcov
  refine ⟨i, fun x hx => ?_⟩
  have : (⟨x, hx⟩ : C) ∈ (p i).comap C.subtype := hi ▸ Submodule.mem_top
  exact this

/-- **A subgroup of a cyclic group inside a finite union of subgroups is inside one of them**: a
generator lies in one member. -/
theorem exists_le_of_subset_iUnion_cyclic {G : Type*} [AddGroup G] [IsAddCyclic G] {ι : Type*}
    (p : ι → AddSubgroup G) (C : AddSubgroup G) (h : (C : Set G) ⊆ ⋃ i, (p i : Set G)) :
    ∃ i, C ≤ p i := by
  obtain ⟨g, hg⟩ := IsAddCyclic.exists_generator (α := C)
  obtain ⟨i, hi⟩ := mem_iUnion.1 (h g.2)
  refine ⟨i, fun x hx => ?_⟩
  obtain ⟨m, hm⟩ := hg ⟨x, hx⟩
  have : (x : G) = m • (g : G) := by
    have := congrArg Subtype.val hm
    simpa using this.symm
  rw [this]
  exact (p i).zsmul_mem hi m

/-- **Two antichains, each member under a member of the other, are equal.** -/
theorem antichain_eq {α : Type*} [PartialOrder α] {S S' : Set α}
    (h1 : ∀ C ∈ S, ∃ A ∈ S', C ≤ A) (h2 : ∀ C ∈ S', ∃ A ∈ S, C ≤ A)
    (hS : IsAntichain (· ≤ ·) S) (hS' : IsAntichain (· ≤ ·) S') : S = S' := by
  have key : ∀ {T T' : Set α}, (∀ C ∈ T, ∃ A ∈ T', C ≤ A) → (∀ C ∈ T', ∃ A ∈ T, C ≤ A) →
      IsAntichain (· ≤ ·) T → T ⊆ T' := fun {T T'} g1 g2 hT C hC => by
    obtain ⟨A, hA, hCA⟩ := g1 C hC
    obtain ⟨B, hB, hAB⟩ := g2 A hA
    have hCB : C = B := hT.eq hC hB (hCA.trans hAB)
    subst hCB
    rwa [le_antisymm hCA hAB]
  exact Subset.antisymm (key h1 h2 hS) (key h2 h1 hS')

/-- **Over an infinite field a finite antichain of subspaces is fixed by its union.** -/
theorem subspaces_eq_of_union_eq {k E : Type*} [Field k] [Infinite k] [AddCommGroup E]
    [Module k E] {S S' : Set (Submodule k E)} (hfin : S.Finite) (hfin' : S'.Finite)
    (hS : IsAntichain (· ≤ ·) S) (hS' : IsAntichain (· ≤ ·) S')
    (h : ⋃ A ∈ S, (A : Set E) = ⋃ A ∈ S', (A : Set E)) : S = S' := by
  have cover : ∀ {T : Set (Submodule k E)}, T.Finite → ∀ C : Submodule k E,
      (C : Set E) ⊆ ⋃ A ∈ T, (A : Set E) → ∃ A ∈ T, C ≤ A := fun {T} hT C hC => by
    have : Finite T := hT.to_subtype
    rw [biUnion_eq_iUnion] at hC
    obtain ⟨⟨A, hA⟩, hCA⟩ := exists_le_of_subset_iUnion (fun A : T => A.1) C hC
    exact ⟨A, hA, hCA⟩
  refine antichain_eq (fun C hC => cover hfin' C ?_) (fun C hC => cover hfin C ?_) hS hS'
  · rw [← h]; exact subset_biUnion_of_mem (u := fun A : Submodule k E => (A : Set E)) hC
  · rw [h]; exact subset_biUnion_of_mem (u := fun A : Submodule k E => (A : Set E)) hC

/-- **In a cyclic group an antichain of subgroups is fixed by its union.** -/
theorem subgroups_eq_of_union_eq_cyclic {G : Type*} [AddGroup G] [IsAddCyclic G]
    {S S' : Set (AddSubgroup G)} (hS : IsAntichain (· ≤ ·) S) (hS' : IsAntichain (· ≤ ·) S')
    (h : ⋃ A ∈ S, (A : Set G) = ⋃ A ∈ S', (A : Set G)) : S = S' := by
  have cover : ∀ (T : Set (AddSubgroup G)) (C : AddSubgroup G),
      (C : Set G) ⊆ ⋃ A ∈ T, (A : Set G) → ∃ A ∈ T, C ≤ A := fun T C hC => by
    rw [biUnion_eq_iUnion] at hC
    obtain ⟨⟨A, hA⟩, hCA⟩ := exists_le_of_subset_iUnion_cyclic (fun A : T => A.1) C hC
    exact ⟨A, hA, hCA⟩
  refine antichain_eq (fun C hC => cover S' C ?_) (fun C hC => cover S C ?_) hS hS'
  · rw [← h]; exact subset_biUnion_of_mem (u := fun A : AddSubgroup G => (A : Set G)) hC
  · rw [h]; exact subset_biUnion_of_mem (u := fun A : AddSubgroup G => (A : Set G)) hC

end Antichains


/-! ### Part 3: periods -/

section Periods

variable {K : Type*} [Field K] {n : ℕ}

/-- `P_d`, the vectors on `ZMod n` of period `d`. -/
def per (K : Type*) [Field K] (n d : ℕ) : Submodule K (ZMod n → K) :=
  LinearMap.ker (shift (K := K) (d : ZMod n) - LinearMap.id)

theorem mem_per {d : ℕ} {v : ZMod n → K} : v ∈ per K n d ↔ ∀ i, v (i + d) = v i := by
  rw [per, LinearMap.mem_ker, LinearMap.sub_apply, LinearMap.id_apply, sub_eq_zero, funext_iff]
  rfl

omit [Field K] in
theorem zsmul_periodic {v : ZMod n → K} {e : ZMod n} (h : ∀ i, v (i + e) = v i) (z : ℤ)
    (x : ZMod n) : v (x + z • e) = v x := by
  rcases z with k | k
  · rw [Int.ofNat_eq_natCast, natCast_zsmul]
    exact iter_periodic h k x
  · have := iter_periodic h (k + 1) (x + -((k + 1) • e))
    rw [neg_add_cancel_right] at this
    rw [negSucc_zsmul]
    exact this.symm

theorem per_le_of_dvd {d f : ℕ} (h : f ∣ d) : per K n f ≤ per K n d := by
  intro v hv
  rw [mem_per] at hv ⊢
  intro i
  obtain ⟨k, rfl⟩ := h
  rw [Nat.cast_mul, mul_comm, ← nsmul_eq_mul]
  exact iter_periodic hv k i

/-- **`P_d ∩ P_e = P_gcd(d, e)`.** -/
theorem per_inf (d e : ℕ) : per K n d ⊓ per K n e = per K n (Nat.gcd d e) := by
  refine le_antisymm (fun v hv => ?_) (le_inf (per_le_of_dvd (Nat.gcd_dvd_left d e))
    (per_le_of_dvd (Nat.gcd_dvd_right d e)))
  rw [Submodule.mem_inf, mem_per, mem_per] at hv
  rw [mem_per]
  intro i
  have hb : ((Nat.gcd d e : ℕ) : ZMod n) =
      (Nat.gcdA d e : ℤ) • (d : ZMod n) + (Nat.gcdB d e : ℤ) • (e : ZMod n) := by
    have := congrArg (Int.cast : ℤ → ZMod n) (Nat.gcd_eq_gcd_ab d e)
    push_cast at this
    rw [this, zsmul_eq_mul, zsmul_eq_mul]
    ring
  rw [hb, ← add_assoc, zsmul_periodic hv.2, zsmul_periodic hv.1]

/-- **`P_d` has dimension `d`** for `d` dividing `n`: it is the image of the vectors on `ZMod d`. -/
theorem finrank_per [NeZero n] {d : ℕ} (hd : d ∣ n) : finrank K (per K n d) = d := by
  have hd0 : NeZero d := ⟨fun h => NeZero.ne n (Nat.eq_zero_of_zero_dvd (h ▸ hd))⟩
  let φ : ZMod n →+* ZMod d := ZMod.castHom hd (ZMod d)
  let L : (ZMod d → K) →ₗ[K] (ZMod n → K) := LinearMap.funLeft K K φ
  have hinj : Function.Injective L :=
    LinearMap.funLeft_injective_of_surjective _ _ _ (ZMod.ringHom_surjective φ)
  have hrange : LinearMap.range L = per K n d := by
    ext v
    rw [LinearMap.mem_range, mem_per]
    constructor
    · rintro ⟨w, rfl⟩ i
      simp only [L, LinearMap.funLeft_apply, map_add, map_natCast,
        ZMod.natCast_self, add_zero]
    · intro hv
      refine ⟨fun j => v (j.val : ZMod n), funext fun i => ?_⟩
      simp only [L, LinearMap.funLeft_apply, φ, ZMod.castHom_apply,
        ZMod.cast_eq_val, ZMod.val_natCast]
      have hi : i = ((i.val % d : ℕ) : ZMod n) + (i.val / d) • (d : ZMod n) := by
        rw [nsmul_eq_mul, ← Nat.cast_mul, ← Nat.cast_add, mul_comm, Nat.mod_add_div,
          ZMod.natCast_zmod_val]
      conv_rhs => rw [hi]
      exact (iter_periodic hv _ _).symm
  rw [← hrange, LinearMap.finrank_range_of_inj hinj, Module.finrank_fintype_fun_eq_card,
    ZMod.card]

/-- **The mixture fixes each source up to a part of period `gcd(d, e)`.** -/
theorem add_eq_add_iff {d e : ℕ} {a a' b b' : ZMod n → K} (ha : a ∈ per K n d)
    (ha' : a' ∈ per K n d) (hb : b ∈ per K n e) (hb' : b' ∈ per K n e) :
    a + b = a' + b' ↔ a - a' = b' - b ∧ a - a' ∈ per K n (Nat.gcd d e) := by
  constructor
  · intro h
    have h1 : a - a' = b' - b := by linear_combination h
    refine ⟨h1, ?_⟩
    rw [← per_inf]
    exact ⟨sub_mem ha ha', h1 ▸ sub_mem hb' hb⟩
  · rintro ⟨h1, -⟩
    linear_combination h1

/-- **The dimension of `P_d + P_e` is `d + e − gcd(d, e)`.** -/
theorem finrank_per_sup [NeZero n] {d e : ℕ} (hd : d ∣ n) (he : e ∣ n) :
    finrank K ↥(per K n d ⊔ per K n e) = d + e - Nat.gcd d e := by
  have h := Submodule.finrank_sup_add_finrank_inf_eq (per K n d) (per K n e)
  rw [per_inf, finrank_per hd, finrank_per he,
    finrank_per ((Nat.gcd_dvd_left d e).trans hd)] at h
  omega

theorem mem_per_one [NeZero n] {v : ZMod n → K} : v ∈ per K n 1 ↔ ∃ c : K, v = fun _ => c := by
  rw [mem_per]
  constructor
  · intro h
    refine ⟨v 0, funext fun i => ?_⟩
    have := iter_periodic (e := ((1 : ℕ) : ZMod n)) h i.val 0
    rwa [zero_add, Nat.cast_one, nsmul_one, ZMod.natCast_zmod_val] at this
  · rintro ⟨c, rfl⟩ i
    rfl

/-- **For coprime periods the part that cannot be assigned is a constant**: the line through
`(1, −1)` of `hull_cyclic`. -/
theorem add_eq_add_iff_coprime [NeZero n] {d e : ℕ} (hde : Nat.Coprime d e)
    {a a' b b' : ZMod n → K} (ha : a ∈ per K n d) (ha' : a' ∈ per K n d) (hb : b ∈ per K n e)
    (hb' : b' ∈ per K n e) :
    a + b = a' + b' ↔ ∃ c : K, a - a' = (fun _ => c) ∧ b - b' = fun _ => -c := by
  rw [add_eq_add_iff ha ha' hb hb', hde.gcd_eq_one, mem_per_one]
  constructor
  · rintro ⟨h1, c, hc⟩
    refine ⟨c, hc, ?_⟩
    rw [← neg_sub, ← h1, hc]
    rfl
  · rintro ⟨c, hc, hc'⟩
    refine ⟨?_, c, hc⟩
    rw [hc, ← neg_sub, hc']
    funext i
    simp

/-- The indicator of the multiples of `f`. -/
def ind (f : ℕ) (x : ZMod n) : K := if f ∣ x.val then 1 else 0

omit [Field K] in
theorem dvd_val_natCast [NeZero n] {f y : ℕ} (hf : f ∣ n) : f ∣ ((y : ZMod n)).val ↔ f ∣ y := by
  rw [ZMod.val_natCast]
  exact Nat.dvd_mod_iff hf

theorem ind_mem_per [NeZero n] {f : ℕ} (hf : f ∣ n) : ind (K := K) (n := n) f ∈ per K n f := by
  rw [mem_per]
  intro i
  have : i + (f : ZMod n) = ((i.val + f : ℕ) : ZMod n) := by
    rw [Nat.cast_add, ZMod.natCast_zmod_val]
  have hiff : f ∣ (i + (f : ZMod n)).val ↔ f ∣ i.val := by
    rw [this, dvd_val_natCast hf, Nat.dvd_add_self_right]
  simp only [ind, hiff]

/-- `(S_d − 1)(S_e − 1)` read at `0` kills `P_d + P_e`. -/
theorem delta_eq_zero {d e : ℕ} {v : ZMod n → K} (hv : v ∈ per K n d ⊔ per K n e) :
    v ((d : ZMod n) + e) - v d - v e + v 0 = 0 := by
  obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hv
  rw [mem_per] at ha hb
  have h1 : a ((d : ZMod n) + e) = a e := by rw [add_comm]; exact ha _
  have h2 : a (d : ZMod n) = a 0 := by simpa using ha 0
  have h3 : b ((d : ZMod n) + e) = b d := hb _
  have h4 : b (e : ZMod n) = b 0 := by simpa using hb 0
  simp only [Pi.add_apply]
  rw [h1, h2, h3, h4]
  ring

/-- **When `2 ≠ 0`, `P_f ≤ P_d + P_e` exactly when `f` divides `d` or `e`.** -/
theorem per_le_sup_iff [NeZero n] (h2 : (2 : K) ≠ 0) {d e f : ℕ} (hf : f ∣ n) :
    per K n f ≤ per K n d ⊔ per K n e ↔ f ∣ d ∨ f ∣ e := by
  constructor
  · intro h
    by_contra hc
    push Not at hc
    have hΔ := delta_eq_zero (h (ind_mem_per (K := K) hf))
    have hd : ind (K := K) (n := n) f (d : ZMod n) = 0 := by
      simp only [ind, dvd_val_natCast hf, hc.1, if_false]
    have he : ind (K := K) (n := n) f (e : ZMod n) = 0 := by
      simp only [ind, dvd_val_natCast hf, hc.2, if_false]
    have h0 : ind (K := K) (n := n) f 0 = 1 := by simp [ind]
    rw [hd, he, h0] at hΔ
    unfold ind at hΔ
    split_ifs at hΔ
    · apply h2; linear_combination hΔ
    · norm_num at hΔ
  · rintro (h | h)
    · exact (per_le_of_dvd h).trans le_sup_left
    · exact (per_le_of_dvd h).trans le_sup_right

/-- **When `2 ≠ 0`, the sum of two incomparable periodic models fixes the pair of periods.** -/
theorem periods_determined [NeZero n] (h2 : (2 : K) ≠ 0) {d e d' e' : ℕ} (hd : d ∣ n)
    (he : e ∣ n) (hd' : d' ∣ n) (he' : e' ∣ n) (hde : ¬ d ∣ e) (hed : ¬ e ∣ d)
    (hde' : ¬ d' ∣ e') (hed' : ¬ e' ∣ d')
    (h : per K n d ⊔ per K n e = per K n d' ⊔ per K n e') :
    (d = d' ∧ e = e') ∨ (d = e' ∧ e = d') :=
  pair_eq_of_cover (· ∣ ·) (fun _ _ _ => dvd_trans) (fun _ _ => Nat.dvd_antisymm) hde hed hde'
    hed' ((per_le_sup_iff h2 hd).1 (h ▸ le_sup_left))
    ((per_le_sup_iff h2 he).1 (h ▸ le_sup_right))
    ((per_le_sup_iff h2 hd').1 (h.symm ▸ le_sup_left))
    ((per_le_sup_iff h2 he').1 (h.symm ▸ le_sup_right))

/-- **Instance: `n = 6`, `d = 2`, `e = 3`.** The two spaces meet in the constants and the sum has
dimension `4`. -/
theorem periods_instance :
    per K 6 2 ⊓ per K 6 3 = per K 6 1 ∧ finrank K ↥(per K 6 2 ⊔ per K 6 3) = 4 := by
  refine ⟨by rw [per_inf]; rfl, ?_⟩
  rw [finrank_per_sup (by norm_num) (by norm_num)]
  rfl

end Periods

/-! ### Part 4: two channels -/

section TwoChannels

open ComplexConjugate

variable {I : Type*} [Fintype I]

/-- The coherence `|Σ x₁ conj x₂|² / (Σ |x₁|² Σ |x₂|²)` of two channels on a window. -/
noncomputable def coherence (x₁ x₂ : I → ℂ) : ℝ :=
  ‖∑ i, x₁ i * conj (x₂ i)‖ ^ 2 / ((∑ i, ‖x₁ i‖ ^ 2) * ∑ i, ‖x₂ i‖ ^ 2)

theorem inner_toLp (x₁ x₂ : I → ℂ) :
    inner ℂ (WithLp.toLp 2 x₂ : EuclideanSpace ℂ I) (WithLp.toLp 2 x₁) =
      ∑ i, x₁ i * conj (x₂ i) := by
  rw [EuclideanSpace.inner_toLp_toLp]
  rfl

theorem sq_norm_toLp (x : I → ℂ) :
    ‖(WithLp.toLp 2 x : EuclideanSpace ℂ I)‖ ^ 2 = ∑ i, ‖x i‖ ^ 2 := by
  rw [EuclideanSpace.norm_eq, Real.sq_sqrt (Finset.sum_nonneg fun i _ => sq_nonneg _)]

theorem coherence_eq (x₁ x₂ : I → ℂ) :
    coherence x₁ x₂ = ‖inner ℂ (WithLp.toLp 2 x₁ : EuclideanSpace ℂ I) (WithLp.toLp 2 x₂)‖ ^ 2 /
      (‖(WithLp.toLp 2 x₁ : EuclideanSpace ℂ I)‖ ^ 2 *
        ‖(WithLp.toLp 2 x₂ : EuclideanSpace ℂ I)‖ ^ 2) := by
  rw [coherence, sq_norm_toLp, sq_norm_toLp, ← norm_inner_symm, inner_toLp]

/-- **Coherence is at most one.** -/
theorem coherence_le_one (x₁ x₂ : I → ℂ) : coherence x₁ x₂ ≤ 1 := by
  rw [coherence_eq]
  refine div_le_one_of_le₀ ?_ (by positivity)
  rw [← mul_pow]
  exact pow_le_pow_left₀ (norm_nonneg _) (norm_inner_le_norm _ _) 2

/-- **Coherence is one exactly when the channels are proportional.** -/
theorem coherence_eq_one_iff {x₁ x₂ : I → ℂ} (h₁ : x₁ ≠ 0) (h₂ : x₂ ≠ 0) :
    coherence x₁ x₂ = 1 ↔ ∃ r : ℂ, x₂ = r • x₁ := by
  set u₁ : EuclideanSpace ℂ I := WithLp.toLp 2 x₁
  set u₂ : EuclideanSpace ℂ I := WithLp.toLp 2 x₂
  have hu₁ : u₁ ≠ 0 := fun h => h₁ (by simpa [u₁] using congrArg WithLp.ofLp h)
  have hu₂ : u₂ ≠ 0 := fun h => h₂ (by simpa [u₂] using congrArg WithLp.ofLp h)
  have hpos : 0 < ‖u₁‖ ^ 2 * ‖u₂‖ ^ 2 := by
    have := norm_pos_iff.2 hu₁
    have := norm_pos_iff.2 hu₂
    positivity
  rw [coherence_eq, div_eq_one_iff_eq hpos.ne', ← mul_pow]
  rw [pow_left_inj₀ (norm_nonneg _) (by positivity) two_ne_zero, norm_inner_eq_norm_iff hu₁ hu₂]
  constructor
  · rintro ⟨r, -, hr⟩
    exact ⟨r, by simpa [u₁, u₂] using congrArg WithLp.ofLp hr⟩
  · rintro ⟨r, hr⟩
    refine ⟨r, fun h0 => h₂ (by rw [hr, h0, zero_smul]), ?_⟩
    simp only [u₁, u₂, hr, WithLp.toLp_smul]

/-- Two channels are linearly dependent. -/
def Dependent (u v : I → ℂ) : Prop := ∃ α β : ℂ, (α ≠ 0 ∨ β ≠ 0) ∧ α • u + β • v = 0

omit [Fintype I] in
/-- **Dependence: one silent, or the two proportional.** -/
theorem dependent_iff {u v : I → ℂ} : Dependent u v ↔ u = 0 ∨ ∃ r : ℂ, v = r • u := by
  constructor
  · rintro ⟨α, β, hne, h⟩
    by_cases hβ : β = 0
    · left
      have hα : α ≠ 0 := hne.resolve_right (not_not.2 hβ)
      rw [hβ, zero_smul, add_zero] at h
      exact (smul_eq_zero.1 h).resolve_left hα
    · right
      refine ⟨-α / β, funext fun i => ?_⟩
      have := congrFun h i
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply] at this ⊢
      field_simp
      linear_combination this
  · rintro (h | ⟨r, hr⟩)
    · exact ⟨1, 0, Or.inl one_ne_zero, by rw [h, smul_zero, zero_smul, add_zero]⟩
    · exact ⟨r, -1, Or.inr (by norm_num), by rw [hr, neg_one_smul, add_neg_cancel]⟩

omit [Fintype I] in
/-- **An invertible mixing keeps dependence**: with `x_k = a₁(k) s₁ + a₂(k) s₂` and
`a₁(1) a₂(2) − a₁(2) a₂(1) ≠ 0`, the channels are dependent exactly when the sources are. -/
theorem dependent_mix {a₁₁ a₁₂ a₂₁ a₂₂ : ℂ} (hdet : a₁₁ * a₂₂ - a₁₂ * a₂₁ ≠ 0) (s₁ s₂ : I → ℂ) :
    Dependent (a₁₁ • s₁ + a₂₁ • s₂) (a₁₂ • s₁ + a₂₂ • s₂) ↔ Dependent s₁ s₂ := by
  constructor
  · rintro ⟨α, β, hne, h⟩
    refine ⟨α * a₁₁ + β * a₁₂, α * a₂₁ + β * a₂₂, ?_, funext fun i => ?_⟩
    · by_contra hc
      push Not at hc
      apply hne.elim <;> intro hx <;> apply hx <;> apply mul_left_cancel₀ hdet
      · linear_combination a₂₂ * hc.1 - a₁₂ * hc.2
      · linear_combination a₁₁ * hc.2 - a₂₁ * hc.1
    · have := congrFun h i
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply] at this ⊢
      linear_combination this
  · rintro ⟨γ, δ, hne, h⟩
    refine ⟨(γ * a₂₂ - δ * a₁₂) / (a₁₁ * a₂₂ - a₁₂ * a₂₁),
      (δ * a₁₁ - γ * a₂₁) / (a₁₁ * a₂₂ - a₁₂ * a₂₁), ?_, funext fun i => ?_⟩
    · by_contra hc
      push Not at hc
      rw [div_eq_zero_iff, div_eq_zero_iff] at hc
      have h1 := hc.1.resolve_right hdet
      have h2 := hc.2.resolve_right hdet
      apply hne.elim <;> intro hx <;> apply hx <;> apply mul_left_cancel₀ hdet
      · linear_combination a₁₁ * h1 + a₁₂ * h2
      · linear_combination a₂₁ * h1 + a₂₂ * h2
    · have := congrFun h i
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply] at this ⊢
      rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div, div_eq_zero_iff]
      left
      linear_combination (a₁₁ * a₂₂ - a₁₂ * a₂₁) * this

/-- **For nonzero channels, coherence is one exactly when one source is silent or the two are
proportional.** -/
theorem coherence_eq_one_iff_sources {a₁₁ a₁₂ a₂₁ a₂₂ : ℂ} (hdet : a₁₁ * a₂₂ - a₁₂ * a₂₁ ≠ 0)
    {s₁ s₂ : I → ℂ} (h₁ : a₁₁ • s₁ + a₂₁ • s₂ ≠ 0) (h₂ : a₁₂ • s₁ + a₂₂ • s₂ ≠ 0) :
    coherence (a₁₁ • s₁ + a₂₁ • s₂) (a₁₂ • s₁ + a₂₂ • s₂) = 1 ↔
      s₁ = 0 ∨ ∃ r : ℂ, s₂ = r • s₁ := by
  rw [coherence_eq_one_iff h₁ h₂, ← dependent_iff, ← dependent_mix hdet, dependent_iff]
  simp [h₁]

omit [Fintype I] in
/-- **The ratio in single talk is the relative transfer of the active source.** -/
theorem ratio_single_talk {a₁₁ a₁₂ a₂₁ a₂₂ : ℂ} (ha : a₁₁ ≠ 0) (s₁ : I → ℂ) :
    a₁₂ • s₁ + a₂₂ • (0 : I → ℂ) = (a₁₂ / a₁₁) • (a₁₁ • s₁ + a₂₁ • (0 : I → ℂ)) := by
  rw [smul_zero, smul_zero, add_zero, add_zero, smul_smul, div_mul_cancel₀ _ ha]

omit [Fintype I] in
/-- **For proportional sources the ratio mixes the two transfers.** -/
theorem ratio_proportional {a₁₁ a₁₂ a₂₁ a₂₂ κ : ℂ} (hden : a₁₁ + κ * a₂₁ ≠ 0) (s₁ : I → ℂ) :
    a₁₂ • s₁ + a₂₂ • (κ • s₁) =
      ((a₁₂ + κ * a₂₂) / (a₁₁ + κ * a₂₁)) • (a₁₁ • s₁ + a₂₁ • (κ • s₁)) := by
  funext i
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  field_simp

/-- **Coherence one does not certify one source**: with unmixed channels and two equal active
sources, the coherence is one. -/
theorem coherence_one_both_active :
    coherence ((1 : ℂ) • (fun _ : Fin 1 => (1 : ℂ)) + (0 : ℂ) • fun _ => 1)
      ((0 : ℂ) • (fun _ : Fin 1 => (1 : ℂ)) + (1 : ℂ) • fun _ => 1) = 1 := by
  rw [coherence_eq_one_iff (by simp [funext_iff]) (by simp [funext_iff])]
  exact ⟨1, by simp⟩

/-- **Cells with one source active lie on the union of the two lines.** -/
theorem cell_mem_union (a₁ a₂ : ℂ × ℂ) {s₁ s₂ : ℂ} (h : s₁ = 0 ∨ s₂ = 0) :
    s₁ • a₁ + s₂ • a₂ ∈
      ((ℂ ∙ a₁ : Submodule ℂ (ℂ × ℂ)) : Set (ℂ × ℂ)) ∪ (ℂ ∙ a₂ : Submodule ℂ (ℂ × ℂ)) := by
  rcases h with rfl | rfl
  · right; simpa using Submodule.smul_mem _ s₂ (Submodule.mem_span_singleton_self a₂)
  · left; simpa using Submodule.smul_mem _ s₁ (Submodule.mem_span_singleton_self a₁)

theorem not_span_le {a₁ a₂ : ℂ × ℂ} (hdet : a₁.1 * a₂.2 - a₁.2 * a₂.1 ≠ 0) :
    ¬ (ℂ ∙ a₁ : Submodule ℂ (ℂ × ℂ)) ≤ ℂ ∙ a₂ := by
  intro h
  obtain ⟨c, hc⟩ := Submodule.mem_span_singleton.1 (h (Submodule.mem_span_singleton_self a₁))
  apply hdet
  rw [← hc]
  simp only [Prod.smul_fst, Prod.smul_snd, smul_eq_mul]
  ring

/-- **The union of the two lines fixes them**, through part 2. -/
theorem lines_determined {a₁ a₂ b₁ b₂ : ℂ × ℂ} (ha : a₁.1 * a₂.2 - a₁.2 * a₂.1 ≠ 0)
    (hb : b₁.1 * b₂.2 - b₁.2 * b₂.1 ≠ 0)
    (h : ((ℂ ∙ a₁ : Submodule ℂ (ℂ × ℂ)) : Set (ℂ × ℂ)) ∪ (ℂ ∙ a₂ : Submodule ℂ (ℂ × ℂ)) =
      ((ℂ ∙ b₁ : Submodule ℂ (ℂ × ℂ)) : Set (ℂ × ℂ)) ∪ (ℂ ∙ b₂ : Submodule ℂ (ℂ × ℂ))) :
    ((ℂ ∙ a₁) = (ℂ ∙ b₁) ∧ (ℂ ∙ a₂) = (ℂ ∙ b₂)) ∨ ((ℂ ∙ a₁) = (ℂ ∙ b₂) ∧ (ℂ ∙ a₂) = (ℂ ∙ b₁)) := by
  have ha' : a₂.1 * a₁.2 - a₂.2 * a₁.1 ≠ 0 := fun h0 => ha (by linear_combination -h0)
  have hb' : b₂.1 * b₁.2 - b₂.2 * b₁.1 ≠ 0 := fun h0 => hb (by linear_combination -h0)
  exact pair_eq_of_union_eq' (not_span_le ha) (not_span_le ha') (not_span_le hb)
    (not_span_le hb') h

end TwoChannels

/-! ### Part 4: separate microphones with bleed -/

section Bleed

variable {R : Type*} [CommRing R]

/-- **In single talk of source 2 the first channel is the bleed times the second.** -/
theorem bleed_single_talk (g₁₂ g₂₁ s₂ : R) : 0 + g₁₂ * s₂ = g₁₂ * (g₂₁ * 0 + s₂) := by ring

/-- **…and the bleed is the only such factor when the second channel is not a zero divisor.** -/
theorem bleed_unique {g g₁₂ x₂ : R} (hx : x₂ ∈ nonZeroDivisors R) (h : g * x₂ = g₁₂ * x₂) :
    g = g₁₂ :=
  sub_eq_zero.1 ((mem_nonZeroDivisors_iff.1 hx).2 _ (by rw [sub_mul, h, sub_self]))

/-- **Removing the bleed leaves `(1 − g₁₂ g₂₁)` times each source.** -/
theorem bleed_identities (s₁ s₂ g₁₂ g₂₁ : R) :
    (s₁ + g₁₂ * s₂) - g₁₂ * (g₂₁ * s₁ + s₂) = (1 - g₁₂ * g₂₁) * s₁ ∧
      (g₂₁ * s₁ + s₂) - g₂₁ * (s₁ + g₁₂ * s₂) = (1 - g₁₂ * g₂₁) * s₂ :=
  ⟨by ring, by ring⟩

/-- **The pair is determined when `1 − g₁₂ g₂₁` is not a zero divisor.** -/
theorem bleed_determined {s₁ s₂ s₁' s₂' g₁₂ g₂₁ : R}
    (hD : 1 - g₁₂ * g₂₁ ∈ nonZeroDivisors R)
    (h₁ : s₁ + g₁₂ * s₂ = s₁' + g₁₂ * s₂') (h₂ : g₂₁ * s₁ + s₂ = g₂₁ * s₁' + s₂') :
    s₁ = s₁' ∧ s₂ = s₂' := by
  constructor
  · refine sub_eq_zero.1 ((mem_nonZeroDivisors_iff.1 hD).2 _ ?_)
    linear_combination h₁ - g₁₂ * h₂
  · refine sub_eq_zero.1 ((mem_nonZeroDivisors_iff.1 hD).2 _ ?_)
    linear_combination h₂ - g₂₁ * h₁

/-- **…recovered by division when it is a unit.** -/
theorem bleed_recover {g₁₂ g₂₁ : R} (hu : IsUnit (1 - g₁₂ * g₂₁)) (s₁ s₂ : R) :
    s₁ = ↑hu.unit⁻¹ * ((s₁ + g₁₂ * s₂) - g₁₂ * (g₂₁ * s₁ + s₂)) ∧
      s₂ = ↑hu.unit⁻¹ * ((g₂₁ * s₁ + s₂) - g₂₁ * (s₁ + g₁₂ * s₂)) := by
  have hw : (↑hu.unit⁻¹ : R) * (1 - g₁₂ * g₂₁) = 1 := hu.val_inv_mul
  constructor
  · linear_combination (-s₁) * hw
  · linear_combination (-s₂) * hw

/-- **When `g₁₂ g₂₁ = 1` the pair `(1, −g₂₁)` maps to `0`.** -/
theorem bleed_kernel {g₁₂ g₂₁ : R} (h : g₁₂ * g₂₁ = 1) :
    (1 : R) + g₁₂ * (-g₂₁) = 0 ∧ g₂₁ * 1 + -g₂₁ = 0 :=
  ⟨by linear_combination -h, by ring⟩

/-- **Instance: `g₁₂ = g₂₁ = 1/2` over `ℚ`.** -/
theorem bleed_instance : IsUnit (1 - (1 / 2 : ℚ) * (1 / 2)) :=
  IsUnit.mk0 _ (by norm_num)

end Bleed

#print axioms pair_eq_of_cover
#print axioms le_or_le_of_subset_union
#print axioms le_or_le_of_subset_union'
#print axioms pair_eq_of_union_eq
#print axioms pair_eq_of_union_eq'
#print axioms eq_bot_of_le_of_inter
#print axioms pair_eq_of_bot
#print axioms pair_eq_of_union_eq_of_inter
#print axioms sumView_image_exclusive
#print axioms injOn_sumView_iff
#print axioms exclusive_determined
#print axioms hull_exclusive
#print axioms exclusive_ne_hull
#print axioms neg_V3
#print axioms mem_ofFinset
#print axioms three_sources
#print axioms zmod6_instance
#print axioms exists_le_of_subset_iUnion
#print axioms exists_le_of_subset_iUnion_cyclic
#print axioms antichain_eq
#print axioms subspaces_eq_of_union_eq
#print axioms subgroups_eq_of_union_eq_cyclic
#print axioms mem_per
#print axioms zsmul_periodic
#print axioms per_le_of_dvd
#print axioms per_inf
#print axioms finrank_per
#print axioms add_eq_add_iff
#print axioms finrank_per_sup
#print axioms mem_per_one
#print axioms add_eq_add_iff_coprime
#print axioms dvd_val_natCast
#print axioms ind_mem_per
#print axioms delta_eq_zero
#print axioms per_le_sup_iff
#print axioms periods_determined
#print axioms periods_instance
#print axioms inner_toLp
#print axioms sq_norm_toLp
#print axioms coherence_eq
#print axioms coherence_le_one
#print axioms coherence_eq_one_iff
#print axioms dependent_iff
#print axioms dependent_mix
#print axioms coherence_eq_one_iff_sources
#print axioms ratio_single_talk
#print axioms ratio_proportional
#print axioms coherence_one_both_active
#print axioms cell_mem_union
#print axioms not_span_le
#print axioms lines_determined
#print axioms bleed_single_talk
#print axioms bleed_unique
#print axioms bleed_identities
#print axioms bleed_determined
#print axioms bleed_recover
#print axioms bleed_kernel
#print axioms bleed_instance

end TimeFrequency.SourcesAlone
