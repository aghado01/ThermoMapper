import Enthymemata.PathPersistence

/-!
# The bar multiset of a list (S75, S76)

Statements S75 and S76 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`,
beside `PathPersistence.lean`.

* `PathOrder.killer`, `PathOrder.bars`: the bar multiset of a list `f` in a filtration order `O`,
  relative to the cut vertices `E`. Each vertex outside `E` gives one bar, its level and the level
  of the edge that kills it, or `none` for the vertex that never dies. Bars of length zero are
  kept. The edge that kills a vertex is the one of `PathOrder.isLow_iff`, so the bars are those of
  any reduction of the boundary.
* `PathOrder.LevelCompatible`: the cut vertices come first, and a cell of higher level comes before
  a cell of lower level. `pathOrder f E` is one (`pathOrder_levelCompatible`).
* `barMultiset f E`: the bars in `pathOrder f E`; by S75a every level-compatible order gives the
  same multiset.
-/

open RelativePersistence Finset

namespace PathPersistence

/-! ### Vertices joined inside a set of cells -/

section Joined

variable {n : ℕ}

/-- The vertices `u` and `w` are joined in the set of cells `I`: every edge between them lies in
`I`. -/
def Joined (I : Set (Cell n)) (u w : Fin (n + 1)) : Prop :=
  ∀ k : Fin n, ((u : ℕ) ≤ k ∧ (k : ℕ) < w ∨ (w : ℕ) ≤ k ∧ (k : ℕ) < u) → (Sum.inr k : Cell n) ∈ I

theorem joined_refl (I : Set (Cell n)) (u : Fin (n + 1)) : Joined I u u := fun _ h => by omega

theorem Joined.symm {I : Set (Cell n)} {u w : Fin (n + 1)} (h : Joined I u w) : Joined I w u :=
  fun k hk => h k hk.symm

theorem Joined.trans {I : Set (Cell n)} {u v w : Fin (n + 1)} (h₁ : Joined I u v)
    (h₂ : Joined I v w) : Joined I u w := fun k hk => by
  by_cases h : (u : ℕ) ≤ k ∧ (k : ℕ) < v ∨ (v : ℕ) ≤ k ∧ (k : ℕ) < u
  · exact h₁ k h
  · exact h₂ k (by omega)

end Joined

namespace PathOrder

variable {n : ℕ} (O : PathOrder n)

open Classical in
/-- The edge that kills the vertex `v`, if any: the edge whose younger root it is. -/
noncomputable def killer (v : Fin (n + 1)) : Option (Fin n) :=
  if h : ∃ j, O.younger j = v then some h.choose else none

theorem killer_eq_some_iff {v : Fin (n + 1)} {j : Fin n} :
    O.killer v = some j ↔ O.younger j = v := by
  unfold killer
  constructor
  · intro h
    split_ifs at h with hex
    · cases h
      exact hex.choose_spec
  · intro h
    rw [dif_pos ⟨j, h⟩, Option.some.injEq]
    exact O.younger_injective (Exists.choose_spec (⟨j, h⟩ : ∃ j, O.younger j = v) |>.trans h.symm)

theorem killer_eq_none_iff {v : Fin (n + 1)} : O.killer v = none ↔ ∀ j, O.younger j ≠ v := by
  unfold killer
  split_ifs with h
  · exact ⟨fun h' => h'.elim, fun h' => absurd h.choose_spec (h' _)⟩
  · push Not at h
    exact ⟨fun _ => h, fun _ => rfl⟩

/-- For any reduction of the boundary, the edge `j` kills `v` exactly when it is `v`'s killer. -/
theorem killer_eq_some_iff_isLow {R U : Matrix O.Index O.Index (ZMod 2)}
    (h : IsReduction O.complex.boundary R U) {v : Fin (n + 1)} {j : Fin n} :
    O.killer v = some j ↔ IsLow R (O.vtx v) (O.edg j) := by
  rw [O.killer_eq_some_iff, O.isLow_vtx_edg_iff h]

open Classical in
/-- **The bar multiset** of `f` in the order `O`, relative to the cut vertices `E`: for each vertex
outside `E`, its level and the level of its killer, or `none` if nothing kills it. -/
noncomputable def bars (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1))) :
    Multiset (ℝ × Option ℝ) :=
  (univ.filter fun v => v ∉ E).val.map fun v => (f v, (O.killer v).map (edgeLevel f))

/-- A cell is a cut vertex. -/
def IsCutCell (E : Finset (Fin (n + 1))) (c : Cell n) : Prop := ∃ v ∈ E, c = Sum.inl v

/-- `O` is level-compatible with `f` and `E`: the cut vertices come first, and among the other
cells one of higher level comes before one of lower level. -/
def LevelCompatible (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1))) : Prop :=
  (∀ c d : Cell n, IsCutCell E c → ¬ IsCutCell E d → O.ord.lt c d) ∧
    ∀ c d : Cell n, ¬ IsCutCell E c → ¬ IsCutCell E d → level f d < level f c → O.ord.lt c d

/-! ### Roots of an initial set of cells -/

/-- `I` is an initial set of cells of `O`: every cell before a cell of `I` lies in `I`. -/
def Initial (I : Set (Cell n)) : Prop := ∀ c d : Cell n, d ∈ I → O.ord.lt c d → c ∈ I

/-- `v` is a root of `I`: the oldest vertex it is joined to in `I`. -/
def IsRoot (I : Set (Cell n)) (v : Fin (n + 1)) : Prop := ∀ w, Joined I v w → O.vtx v ≤ O.vtx w

/-- The vertices of an edge's runs come before it. -/
theorem vtx_lt_edg_of_run {j : Fin n} {w : Fin (n + 1)} (h1 : O.lo j ≤ w)
    (h2 : (w : ℕ) ≤ O.hi j) : O.vtx w < O.edg j := by
  have hhi := (O.hi_spec j).2.1
  rcases lt_trichotomy (w : ℕ) j with h | h | h
  · have hk : (w : ℕ) < n := by omega
    have e : (⟨w, hk⟩ : Fin n).castSucc = w := Fin.ext rfl
    exact e ▸ (O.vtx_castSucc_lt _).trans ((O.lo_spec j).2 ⟨w, hk⟩ h1 h)
  · have e : j.castSucc = w := Fin.ext h.symm
    exact e ▸ O.vtx_castSucc_lt j
  · rcases Nat.lt_or_ge ((j : ℕ) + 1) w with h' | h'
    · have hk : (w : ℕ) - 1 < n := by omega
      have e : (⟨w - 1, hk⟩ : Fin n).succ = w := Fin.ext (by simp only [Fin.val_succ]; omega)
      exact e ▸ (O.vtx_succ_lt _).trans
        ((O.hi_spec j).2.2 ⟨w - 1, hk⟩ (by change (j : ℕ) + 1 ≤ (w : ℕ) - 1; omega)
          (by change (w : ℕ) - 1 < O.hi j; omega))
    · have e : j.succ = w := Fin.ext (by simp only [Fin.val_succ]; omega)
      exact e ▸ O.vtx_succ_lt j

/-- A vertex comes before the edge that kills it. -/
theorem vtx_younger_lt (j : Fin n) : O.vtx (O.younger j) < O.edg j := by
  obtain ⟨h1, h2⟩ := O.roots_mem j (O.younger_eq_or j)
  exact O.vtx_lt_edg_of_run h1 h2

/-- Between two vertices, the latest edge has runs covering both. -/
theorem exists_covering_edge {a b : Fin (n + 1)} (hab : (a : ℕ) < b) :
    ∃ m : Fin n, (a : ℕ) ≤ m ∧ (m : ℕ) < b ∧ O.lo m ≤ a ∧ (b : ℕ) ≤ O.hi m := by
  classical
  have hb := b.isLt
  have hne : (univ.filter fun k : Fin n => (a : ℕ) ≤ k ∧ (k : ℕ) < b).Nonempty :=
    ⟨⟨a, by omega⟩, by simp only [mem_filter, mem_univ, true_and]; exact ⟨le_rfl, hab⟩⟩
  obtain ⟨m, hm, hmax⟩ := exists_max_image _ O.edg hne
  simp only [mem_filter, mem_univ, true_and] at hm
  have hlt : ∀ k : Fin n, (a : ℕ) ≤ k → (k : ℕ) < b → k ≠ m → O.edg k < O.edg m :=
    fun k h1 h2 hk => lt_of_le_of_ne (hmax k (mem_filter.2 ⟨mem_univ _, h1, h2⟩))
      fun e => hk (O.edg_injective e)
  refine ⟨m, hm.1, hm.2, O.lo_min ⟨hm.1, fun k h1 h2 => hlt k h1 (by omega) ?_⟩,
    O.hi_max ⟨by omega, by omega, fun k h1 h2 => hlt k (by omega) h2 ?_⟩⟩
  · rintro rfl; omega
  · rintro rfl; omega

/-- A killed vertex is no root of an initial set holding its killer: the older root is joined to
it there. -/
theorem not_isRoot_of_killed {I : Set (Cell n)} (hI : O.Initial I) {j : Fin n}
    (hj : (Sum.inr j : Cell n) ∈ I) : ¬ O.IsRoot I (O.younger j) := by
  intro hr
  obtain ⟨hy1, hy2⟩ := O.roots_mem j (O.younger_eq_or j)
  obtain ⟨ho1, ho2⟩ := O.roots_mem j (O.older_eq_or j)
  have hjoin : Joined I (O.younger j) (O.older j) := by
    intro k hk
    rcases (O.edg_le_of_run (j := j) (k := k) (by omega) (by omega)).lt_or_eq with h | h
    · exact hI _ _ hj h
    · rw [O.edg_injective h]; exact hj
  exact absurd (hr _ hjoin) (not_le.2 (O.older_lt_younger j))

/-- An edge between two vertices of an edge's left run comes before it. -/
theorem lt_of_between_left {j : Fin n} {a b : ℕ} (ha : O.lo j ≤ a) (hb : b ≤ j)
    {k : Fin n} (hk : a ≤ k ∧ (k : ℕ) < b) : O.edg k < O.edg j :=
  (O.lo_spec j).2 k (by omega) (by omega)

/-- An edge between two vertices of an edge's right run comes before it. -/
theorem lt_of_between_right {j : Fin n} {a b : ℕ} (ha : (j : ℕ) + 1 ≤ a)
    (hb : b ≤ O.hi j) {k : Fin n} (hk : a ≤ k ∧ (k : ℕ) < b) : O.edg k < O.edg j :=
  (O.hi_spec j).2.2 k (by omega) (by omega)

/-- **The union-find invariant.** A vertex that is no root of an initial set is killed by an edge
of the set: the earliest edge of the set whose runs hold the vertex and an older one. -/
theorem exists_killer_of_not_isRoot {I : Set (Cell n)} (hI : O.Initial I) {v : Fin (n + 1)}
    (hv : ¬ O.IsRoot I v) : ∃ j, (Sum.inr j : Cell n) ∈ I ∧ O.younger j = v := by
  classical
  simp only [IsRoot, not_forall, not_le] at hv
  obtain ⟨w, hjw, hwv⟩ := hv
  -- the edges of `I` whose runs hold `v` and a vertex older than `v`
  let S : Finset (Fin n) := univ.filter fun k => (Sum.inr k : Cell n) ∈ I ∧ O.lo k ≤ v ∧
    (v : ℕ) ≤ O.hi k ∧ ∃ u : Fin (n + 1), O.vtx u < O.vtx v ∧ O.lo k ≤ u ∧ (u : ℕ) ≤ O.hi k
  have memS : ∀ k, k ∈ S ↔ (Sum.inr k : Cell n) ∈ I ∧ O.lo k ≤ v ∧ (v : ℕ) ≤ O.hi k ∧
      ∃ u : Fin (n + 1), O.vtx u < O.vtx v ∧ O.lo k ≤ u ∧ (u : ℕ) ≤ O.hi k := fun k => by
    simp [S]
  -- a vertex older than `v` joined to `v` gives a member of `S` between them
  have cover : ∀ a : Fin (n + 1), Joined I a v → O.vtx a < O.vtx v → ∃ m ∈ S,
      ((a : ℕ) ≤ m ∧ (m : ℕ) < v ∨ (v : ℕ) ≤ m ∧ (m : ℕ) < a) := by
    intro a hav hold
    have hne : (a : ℕ) ≠ v := fun e => lt_irrefl _ (Fin.ext e ▸ hold)
    rcases Nat.lt_or_gt_of_ne hne with hlt | hlt
    · obtain ⟨m, h1, h2, h3, h4⟩ := O.exists_covering_edge hlt
      exact ⟨m, (memS m).2 ⟨hav m (Or.inl ⟨h1, h2⟩), by omega, h4, a, hold, h3, by omega⟩,
        Or.inl ⟨h1, h2⟩⟩
    · obtain ⟨m, h1, h2, h3, h4⟩ := O.exists_covering_edge hlt
      exact ⟨m, (memS m).2 ⟨hav m (Or.inr ⟨h1, h2⟩), h3, by omega, a, hold, by omega, h4⟩,
        Or.inr ⟨h1, h2⟩⟩
  obtain ⟨m₀, hm₀, -⟩ := cover w hjw.symm hwv
  obtain ⟨j, hjS, hjmin⟩ := exists_min_image S O.edg ⟨m₀, hm₀⟩
  obtain ⟨hjI, hlo, hhi, u, hu, hu1, hu2⟩ := (memS j).1 hjS
  refine ⟨j, hjI, ?_⟩
  have hlo' := (O.lo_spec j).1
  have hhi' := (O.hi_spec j).1
  rcases Nat.lt_or_ge (j : ℕ) v with hvj | hvj
  · -- `v` lies in the right run: it is the right root
    obtain ⟨hr1, hr2, hr3⟩ := O.right_spec j
    have hroot : O.right j = v := by
      by_contra hne
      have hlt : O.vtx (O.right j) < O.vtx v :=
        lt_of_le_of_ne (hr3 v (by omega) hhi) fun e => hne (O.vtx_injective e)
      have hjoin : Joined I (O.right j) v := fun k hk => hI _ _ hjI
        (O.lt_of_between_right (a := min (O.right j : ℕ) v) (b := max (O.right j : ℕ) v)
          (by omega) (by omega) (by omega))
      obtain ⟨m, hmS, hm⟩ := cover _ hjoin hlt
      have : O.edg m < O.edg j := O.lt_of_between_right (a := min (O.right j : ℕ) v)
        (b := max (O.right j : ℕ) v) (by omega) (by omega) (by omega)
      exact absurd (hjmin m hmS) (not_le.2 this)
    have hleft : O.vtx (O.left j) < O.vtx v := by
      rcases Nat.lt_or_ge (j : ℕ) u with hju | hju
      · exact absurd (hroot ▸ hr3 u (by omega) hu2) (not_le.2 hu)
      · exact ((O.left_spec j).2.2 u hu1 hju).trans_lt hu
    unfold younger
    rw [if_pos (hroot ▸ hleft), hroot]
  · -- `v` lies in the left run: it is the left root
    obtain ⟨hl1, hl2, hl3⟩ := O.left_spec j
    have hroot : O.left j = v := by
      by_contra hne
      have hlt : O.vtx (O.left j) < O.vtx v :=
        lt_of_le_of_ne (hl3 v hlo hvj) fun e => hne (O.vtx_injective e)
      have hjoin : Joined I (O.left j) v := fun k hk => hI _ _ hjI
        (O.lt_of_between_left (a := min (O.left j : ℕ) v) (b := max (O.left j : ℕ) v)
          (by omega) (by omega) (by omega))
      obtain ⟨m, hmS, hm⟩ := cover _ hjoin hlt
      have : O.edg m < O.edg j := O.lt_of_between_left (a := min (O.left j : ℕ) v)
        (b := max (O.left j : ℕ) v) (by omega) (by omega) (by omega)
      exact absurd (hjmin m hmS) (not_le.2 this)
    have hright : O.vtx (O.right j) < O.vtx v := by
      rcases Nat.lt_or_ge (j : ℕ) u with hju | hju
      · exact ((O.right_spec j).2.2 u (by omega) hu2).trans_lt hu
      · exact absurd (hroot ▸ hl3 u hu1 hju) (not_le.2 hu)
    unfold younger
    rw [if_neg (not_lt.2 (hroot ▸ hright).le), hroot]

/-- **The union-find invariant**, on the killer: `v` is killed inside an initial set exactly when
it is no root of the set. -/
theorem killer_mem_iff {I : Set (Cell n)} (hI : O.Initial I) (v : Fin (n + 1)) :
    (∃ j, O.killer v = some j ∧ (Sum.inr j : Cell n) ∈ I) ↔ ¬ O.IsRoot I v := by
  simp only [O.killer_eq_some_iff]
  constructor
  · rintro ⟨j, rfl, hj⟩
    exact O.not_isRoot_of_killed hI hj
  · intro h
    obtain ⟨j, hj, hy⟩ := O.exists_killer_of_not_isRoot hI h
    exact ⟨j, hy, hj⟩

/-- Every vertex is joined to a root. -/
theorem exists_root (I : Set (Cell n)) (v : Fin (n + 1)) :
    ∃ r, Joined I v r ∧ O.IsRoot I r := by
  classical
  obtain ⟨r, hr, hmin⟩ := exists_min_image (univ.filter (Joined I v)) O.vtx
    ⟨v, by simp only [mem_filter, mem_univ, true_and]; exact joined_refl I v⟩
  simp only [mem_filter, mem_univ, true_and] at hr
  exact ⟨r, hr, fun w hw => hmin w (mem_filter.2 ⟨mem_univ _, hr.trans hw⟩)⟩

/-- A vertex joined to a vertex of an initial set lies in the set. -/
theorem vtx_mem_of_joined {I : Set (Cell n)} (hI : O.Initial I) {v r : Fin (n + 1)}
    (hv : (Sum.inl v : Cell n) ∈ I) (h : Joined I v r) : (Sum.inl r : Cell n) ∈ I := by
  rcases lt_trichotomy (r : ℕ) v with hlt | heq | hgt
  · have hk : (r : ℕ) < n := by have := v.isLt; omega
    have e : (⟨r, hk⟩ : Fin n).castSucc = r := Fin.ext rfl
    have hmem := h ⟨r, hk⟩ (Or.inr ⟨le_rfl, hlt⟩)
    exact e ▸ hI _ _ hmem (O.vtx_castSucc_lt ⟨r, hk⟩)
  · rwa [Fin.ext heq]
  · have hk : (r : ℕ) - 1 < n := by have := r.isLt; omega
    have e : (⟨r - 1, hk⟩ : Fin n).succ = r := Fin.ext (by simp only [Fin.val_succ]; omega)
    have hmem := h ⟨r - 1, hk⟩ (Or.inl ⟨by change (v : ℕ) ≤ (r : ℕ) - 1; omega,
      by change (r : ℕ) - 1 < r; omega⟩)
    exact e ▸ hI _ _ hmem (O.vtx_succ_lt ⟨r - 1, hk⟩)

end PathOrder

variable {n : ℕ}

/-- The filtration order of a list is level-compatible. -/
theorem pathOrder_levelCompatible (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1))) :
    (pathOrder f E).LevelCompatible f E := by
  have hcut : ∀ c : Cell n, PathOrder.IsCutCell E c ↔ cutRank E c = 0 := by
    intro c
    rcases c with v | j
    · simp only [PathOrder.IsCutCell, cutRank, Sum.inl.injEq, exists_eq_right']
      split_ifs with h <;> simp [h]
    · simp [PathOrder.IsCutCell, cutRank]
  have hrank : ∀ c : Cell n, cutRank E c = 0 ∨ cutRank E c = 1 := by
    intro c
    rcases c with v | j
    · simp only [cutRank]
      split_ifs <;> simp
    · simp [cutRank]
  refine ⟨fun c d hc hd => ?_, fun c d hc hd hl => ?_⟩
  · change key f E c < key f E d
    rw [hcut] at hc hd
    have hd1 : cutRank E d = 1 := (hrank d).resolve_left hd
    simp only [key, Prod.Lex.toLex_lt_toLex, hc, hd1]
    exact Or.inl zero_lt_one
  · change key f E c < key f E d
    rw [hcut] at hc hd
    have hc1 : cutRank E c = 1 := (hrank c).resolve_left hc
    have hd1 : cutRank E d = 1 := (hrank d).resolve_left hd
    simp only [key, Prod.Lex.toLex_lt_toLex, hc1, hd1]
    exact Or.inr ⟨trivial, Or.inl (neg_lt_neg hl)⟩

/-- **The bar multiset** of the list `f` under the cut vertices `E`. -/
noncomputable def barMultiset (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1))) :
    Multiset (ℝ × Option ℝ) :=
  (pathOrder f E).bars f E

/-! ### S75a: every level-compatible order gives the same bars -/

section Counting

variable (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1)))

/-- The cut vertices and the cells whose level satisfies `P`. -/
def levelSet (P : ℝ → Prop) : Set (Cell n) := {c | PathOrder.IsCutCell E c ∨ P (level f c)}

variable {f E}

theorem not_isCutCell_inl {v : Fin (n + 1)} (hv : v ∉ E) :
    ¬ PathOrder.IsCutCell E (Sum.inl v : Cell n) := by
  rintro ⟨w, hw, he⟩
  exact hv (Sum.inl_injective he ▸ hw)

theorem not_isCutCell_inr (j : Fin n) : ¬ PathOrder.IsCutCell E (Sum.inr j : Cell n) := by
  rintro ⟨w, -, he⟩
  exact Sum.inr_ne_inl he

theorem mem_levelSet_inr {P : ℝ → Prop} {j : Fin n} :
    (Sum.inr j : Cell n) ∈ levelSet f E P ↔ P (edgeLevel f j) := by
  simp only [levelSet, Set.mem_setOf_eq, or_iff_right (not_isCutCell_inr j)]
  rfl

/-- A set of cells closed upward in level, with the cut vertices, is initial in every
level-compatible order. -/
theorem PathOrder.LevelCompatible.initial {O : PathOrder n} (hO : O.LevelCompatible f E)
    {P : ℝ → Prop} (hP : ∀ a b, P a → a ≤ b → P b) : O.Initial (levelSet f E P) := by
  intro c d hd hcd
  by_cases hc : PathOrder.IsCutCell E c
  · exact Or.inl hc
  refine Or.inr ?_
  by_cases hdc : PathOrder.IsCutCell E d
  · exact absurd (hO.1 d c hdc hc) (@lt_asymm _ O.ord.toPreorder _ _ hcd)
  rcases hd with hd | hd
  · exact absurd hd hdc
  by_contra hPc
  have hlt : level f c < level f d := lt_of_not_ge fun h => hPc (hP _ _ hd h)
  exact absurd (hO.2 d c hdc hc hlt) (@lt_asymm _ O.ord.toPreorder _ _ hcd)

variable (f E) in
open Classical in
/-- The vertices outside `E` at level `b`. -/
noncomputable def vertsAt (b : ℝ) : ℕ := (univ.filter fun v => v ∉ E ∧ f v = b).card

variable (f E) in
open Classical in
/-- The vertices outside `E` at level `b` in the set of cells `I`. -/
noncomputable def vertsIn (b : ℝ) (I : Set (Cell n)) : ℕ :=
  (univ.filter fun v => v ∉ E ∧ f v = b ∧ (Sum.inl v : Cell n) ∈ I).card

namespace PathOrder

variable (O : PathOrder n) (f E)

open Classical in
/-- The vertices outside `E` at level `b` that `O` kills inside `I`. -/
noncomputable def killedIn (b : ℝ) (I : Set (Cell n)) : ℕ :=
  (univ.filter fun v => v ∉ E ∧ f v = b ∧ ∃ j, O.killer v = some j ∧ (Sum.inr j : Cell n) ∈ I).card

open Classical in
/-- The roots of `I` outside `E` at level `b`. -/
noncomputable def rootsIn (b : ℝ) (I : Set (Cell n)) : ℕ :=
  (univ.filter fun v => v ∉ E ∧ f v = b ∧ (Sum.inl v : Cell n) ∈ I ∧ O.IsRoot I v).card

variable {O f E}

/-- Each vertex of `I` is a root of `I` or killed inside `I`. -/
theorem killedIn_add_rootsIn {I : Set (Cell n)} (hI : O.Initial I) (b : ℝ) :
    O.killedIn f E b I + O.rootsIn f E b I = vertsIn f E b I := by
  classical
  have hmem : ∀ v, ¬ O.IsRoot I v → (Sum.inl v : Cell n) ∈ I := fun v h => by
    obtain ⟨j, hjI, rfl⟩ := O.exists_killer_of_not_isRoot hI h
    exact hI _ _ hjI (O.vtx_younger_lt j)
  unfold vertsIn
  rw [← card_filter_add_card_filter_not (fun v => ¬ O.IsRoot I v), filter_filter,
    filter_filter]
  unfold killedIn rootsIn
  congr 2
  · refine filter_congr fun v _ => ?_
    rw [O.killer_mem_iff hI]
    exact ⟨fun ⟨a, b, c⟩ => ⟨⟨a, b, hmem v c⟩, c⟩, fun ⟨⟨a, b, _⟩, c⟩ => ⟨a, b, c⟩⟩
  · refine filter_congr fun v _ => ?_
    simp only [not_not, and_assoc]

/-- Two level-compatible orders have as many roots at each level in a set initial for both: the
map to the other order's root of the same component is injective. -/
theorem rootsIn_le {O O' : PathOrder n} (hO : O.LevelCompatible f E)
    (hO' : O'.LevelCompatible f E) {I : Set (Cell n)} (hI' : O'.Initial I) (b : ℝ) :
    O.rootsIn f E b I ≤ O'.rootsIn f E b I := by
  classical
  choose φ hφj hφr using O'.exists_root I
  unfold rootsIn
  refine card_le_card_of_injOn φ ?_ ?_
  · intro v hv
    simp only [coe_filter, mem_univ, true_and, Set.mem_setOf_eq] at hv ⊢
    obtain ⟨hvE, hvb, hvI, hvr⟩ := hv
    have hrE : φ v ∉ E := fun hrE => absurd (hvr _ (hφj v))
      (not_le.2 (hO.1 _ _ ⟨φ v, hrE, rfl⟩ (not_isCutCell_inl hvE)))
    have hle : f (φ v) ≤ f v := le_of_not_gt fun h => absurd (hvr _ (hφj v))
      (not_le.2 (hO.2 _ _ (not_isCutCell_inl hrE) (not_isCutCell_inl hvE) h))
    have hge : f v ≤ f (φ v) := le_of_not_gt fun h => absurd ((hφr v) v (hφj v).symm)
      (not_le.2 (hO'.2 _ _ (not_isCutCell_inl hvE) (not_isCutCell_inl hrE) h))
    exact ⟨hrE, le_antisymm hle hge ▸ hvb, O'.vtx_mem_of_joined hI' hvI (hφj v), hφr v⟩
  · intro v₁ hv₁ v₂ hv₂ he
    simp only [coe_filter, mem_univ, true_and, Set.mem_setOf_eq] at hv₁ hv₂
    have hj : Joined I v₁ v₂ := (hφj v₁).trans (he ▸ (hφj v₂).symm)
    exact O.vtx_injective (le_antisymm (hv₁.2.2.2 _ hj) (hv₂.2.2.2 _ hj.symm))

/-- Two level-compatible orders kill as many vertices at each level inside a set initial for
both. -/
theorem killedIn_eq {O O' : PathOrder n} (hO : O.LevelCompatible f E)
    (hO' : O'.LevelCompatible f E) {I : Set (Cell n)} (hI : O.Initial I) (hI' : O'.Initial I)
    (b : ℝ) : O.killedIn f E b I = O'.killedIn f E b I := by
  have h1 := killedIn_add_rootsIn (f := f) (E := E) hI b
  have h2 := killedIn_add_rootsIn (f := f) (E := E) hI' b
  have h3 := rootsIn_le hO hO' hI' b
  have h4 := rootsIn_le hO' hO hI b
  omega

variable (O f E)

/-- The bars at `(b, d)` are those of birth `b` killed at level `≥ d` and not at level `> d`. -/
theorem count_bars_some (b d : ℝ) :
    (O.bars f E).count (b, some d) + O.killedIn f E b (levelSet f E (d < ·)) =
      O.killedIn f E b (levelSet f E (d ≤ ·)) := by
  classical
  rw [bars, Multiset.count_map, ← Finset.filter_val, Finset.card_val, filter_filter]
  unfold killedIn
  rw [← card_union_of_disjoint]
  · congr 1
    ext v
    simp only [mem_union, mem_filter, mem_univ, true_and, mem_levelSet_inr]
    rcases O.killer v with _ | j
    · simp
    · simp only [Option.map_some, Prod.mk.injEq, Option.some.injEq, exists_eq_left']
      constructor
      · rintro (⟨h1, h2, h3⟩ | ⟨h1, h2, h3⟩)
        · exact ⟨h1, h2.symm, h3.le⟩
        · exact ⟨h1, h2, h3.le⟩
      · rintro ⟨h1, h2, h3⟩
        rcases h3.lt_or_eq with h | h
        · exact Or.inr ⟨h1, h2, h⟩
        · exact Or.inl ⟨h1, h2.symm, h⟩
  · refine disjoint_filter.2 fun v _ h1 h2 => ?_
    obtain ⟨-, -, j, hj, hjI⟩ := h2
    rw [mem_levelSet_inr] at hjI
    rw [hj] at h1
    simp only [Option.map_some, Prod.mk.injEq, Option.some.injEq] at h1
    exact absurd h1.2.2 (ne_of_lt hjI)

/-- The bars at `(b, none)` are the vertices of birth `b` killed nowhere. -/
theorem count_bars_none (b : ℝ) :
    (O.bars f E).count (b, none) + O.killedIn f E b (levelSet f E fun _ => True) =
      vertsAt f E b := by
  classical
  rw [bars, Multiset.count_map, ← Finset.filter_val, Finset.card_val, filter_filter]
  unfold killedIn vertsAt
  rw [← card_union_of_disjoint]
  · congr 1
    ext v
    simp only [mem_union, mem_filter, mem_univ, true_and, mem_levelSet_inr, and_true]
    rcases O.killer v with _ | j
    · simp [eq_comm]
    · simp [eq_comm]
  · refine disjoint_filter.2 fun v _ h1 h2 => ?_
    obtain ⟨-, -, j, hj, -⟩ := h2
    rw [hj] at h1
    simp at h1

variable {O f E}

/-- **S75a.** Any two level-compatible orders give the same bar multiset, bars of length zero
included. -/
theorem bars_eq_of_levelCompatible {O O' : PathOrder n} (hO : O.LevelCompatible f E)
    (hO' : O'.LevelCompatible f E) : O.bars f E = O'.bars f E := by
  have hle : ∀ d : ℝ, ∀ a b : ℝ, d ≤ a → a ≤ b → d ≤ b := fun _ _ _ h1 h2 => h1.trans h2
  have hlt : ∀ d : ℝ, ∀ a b : ℝ, d < a → a ≤ b → d < b := fun _ _ _ h1 h2 => h1.trans_le h2
  ext ⟨b, od⟩
  cases od with
  | none =>
    have h1 := O.count_bars_none f E b
    have h2 := O'.count_bars_none f E b
    have h3 := killedIn_eq hO hO' (hO.initial fun _ _ _ _ => trivial)
      (hO'.initial fun _ _ _ _ => trivial) b
    omega
  | some d =>
    have h1 := O.count_bars_some f E b d
    have h2 := O'.count_bars_some f E b d
    have h3 := killedIn_eq hO hO' (hO.initial (P := (d < ·)) (hlt d))
      (hO'.initial (P := (d < ·)) (hlt d)) b
    have h4 := killedIn_eq hO hO' (hO.initial (P := (d ≤ ·)) (hle d))
      (hO'.initial (P := (d ≤ ·)) (hle d)) b
    omega

end PathOrder

/-- **S75a.** The bars of any level-compatible order are the bar multiset. -/
theorem PathOrder.LevelCompatible.bars_eq {O : PathOrder n} (hO : O.LevelCompatible f E) :
    O.bars f E = barMultiset f E :=
  PathOrder.bars_eq_of_levelCompatible hO (pathOrder_levelCompatible f E)

/-- A list `h` refining the order of `f` raises the levels of cells in the same order. -/
theorem level_lt_of_refines {h : Fin (n + 1) → ℝ} (hmono : ∀ a b, f a < f b → h a < h b)
    {c d : Cell n} (hl : level f d < level f c) : level h d < level h c := by
  rcases c with v | j <;> rcases d with w | k <;>
    simp only [level, min_lt_iff, lt_min_iff] at hl ⊢
  · exact hmono _ _ hl
  · exact hl.imp (hmono _ _) (hmono _ _)
  · exact ⟨hmono _ _ hl.1, hmono _ _ hl.2⟩
  · exact ⟨hl.1.imp (hmono _ _) (hmono _ _), hl.2.imp (hmono _ _) (hmono _ _)⟩

/-- The filtration order of a refinement of `f` is level-compatible with `f`. -/
theorem levelCompatible_of_refines {h : Fin (n + 1) → ℝ} (hmono : ∀ a b, f a < f b → h a < h b) :
    (pathOrder h E).LevelCompatible f E :=
  ⟨(pathOrder_levelCompatible h E).1, fun c d hc hd hl =>
    (pathOrder_levelCompatible h E).2 c d hc hd (level_lt_of_refines hmono hl)⟩

/-- **S75b.** If `h` refines the order of `f` (`fₐ < f_b ⇒ hₐ < h_b`), the pairs of `h`, with
their levels read from `f`, are the bars of `f`. No regularity of `h` is needed; for a regular `h`
the pairs are those of the scan (`barcode_eq_scan`). -/
theorem bars_of_refines {h : Fin (n + 1) → ℝ} (hmono : ∀ a b, f a < f b → h a < h b) :
    (pathOrder h E).bars f E = barMultiset f E :=
  (levelCompatible_of_refines hmono).bars_eq

/-- **Death at or below birth.** In a level-compatible order every bar dies at a level at or
below its birth: the edge that kills a vertex comes after it, and among cells that are not cut a
later cell never has a higher level. -/
theorem PathOrder.LevelCompatible.death_le {O : PathOrder n} (hO : O.LevelCompatible f E)
    {x : ℝ × Option ℝ} (hx : x ∈ O.bars f E) {d : ℝ} (hd : x.2 = some d) : d ≤ x.1 := by
  obtain ⟨v, hv, rfl⟩ := Multiset.mem_map.1 hx
  have hvE : v ∉ E := by simpa using hv
  dsimp only at hd ⊢
  rcases hk : O.killer v with _ | j
  · rw [hk] at hd
    exact absurd hd (by simp)
  · rw [hk, Option.map_some, Option.some.injEq] at hd
    subst hd
    have hyv : O.younger j = v := (O.killer_eq_some_iff).1 hk
    have hlt : O.ord.lt (Sum.inl v) (Sum.inr j) := hyv ▸ O.vtx_younger_lt j
    by_contra hcon
    have hgt : level f (Sum.inl v : Cell n) < level f (Sum.inr j : Cell n) := lt_of_not_ge hcon
    exact @lt_asymm _ O.ord.toPreorder _ _ hlt
      (hO.2 _ _ (not_isCutCell_inr j) (not_isCutCell_inl hvE) hgt)

/-- **Death at or below birth**, for the bar multiset. -/
theorem death_le_birth {x : ℝ × Option ℝ} (hx : x ∈ barMultiset f E) {d : ℝ} (hd : x.2 = some d) :
    d ≤ x.1 :=
  (pathOrder_levelCompatible f E).death_le hx hd

end Counting

/-! ### Reading the bars through a regular refinement -/

section Refinement

variable {f h : Fin (n + 1) → ℝ} {E : Finset (Fin (n + 1))}

/-- With `h` regular and refining `f`, an edge's level in `f` is read at the vertex where it has
its level in `h`. -/
theorem edgeLevel_of_refines (hh : Function.Injective h) (hmono : ∀ a b, f a < f b → h a < h b)
    {j : Fin n} {w : Fin (n + 1)} (hw : edgeLevel h j = h w) : edgeLevel f j = f w := by
  unfold edgeLevel at hw ⊢
  rcases min_choice (h j.castSucc) (h j.succ) with hc | hc
  · have hle := min_eq_left_iff.1 hc
    rw [hc] at hw
    rw [← hh hw]
    exact min_eq_left (le_of_not_gt fun hlt => absurd (hmono _ _ hlt) (not_lt.2 hle))
  · have hle := min_eq_right_iff.1 hc
    rw [hc] at hw
    rw [← hh hw]
    exact min_eq_right (le_of_not_gt fun hlt => absurd (hmono _ _ hlt) (not_lt.2 hle))

/-- **S75b through the scan.** With `h` regular and refining `f`, and the cut vertices among the
ends, a vertex outside `E` whose scan death level in `h` is `h w` has the death level `f w` in the
bars of `f`. -/
theorem bar_of_refines_some (hh : Function.Injective h) (hmono : ∀ a b, f a < f b → h a < h b)
    (hE : ∀ v ∈ E, v = 0 ∨ v = Fin.last n) {i : Fin (n + 1)} (hi : i ∉ E) {w : Fin (n + 1)}
    (hd : deathLevel h E i = some (h w)) :
    ((pathOrder h E).killer i).map (edgeLevel f) = some (f w) := by
  have hs := barcode_eq_scan hh hE (pathOrder h E).isReduction hi
  obtain ⟨b, hb⟩ := hs.1.2 (by rw [hd]; rfl)
  obtain ⟨j, rfl, hj⟩ := hs.2 b hb
  rw [hd, Option.some.injEq] at hj
  rw [((pathOrder h E).killer_eq_some_iff_isLow (pathOrder h E).isReduction).2 hb,
    Option.map_some, edgeLevel_of_refines hh hmono hj.symm]

/-- A vertex with no scan death level in `h` never dies. -/
theorem bar_of_refines_none (hh : Function.Injective h) (hE : ∀ v ∈ E, v = 0 ∨ v = Fin.last n)
    {i : Fin (n + 1)} (hi : i ∉ E) (hd : deathLevel h E i = none) :
    (pathOrder h E).killer i = none := by
  have hs := barcode_eq_scan hh hE (pathOrder h E).isReduction hi
  rcases hk : (pathOrder h E).killer i with _ | j
  · rfl
  · have := hs.1.1
      ⟨_, ((pathOrder h E).killer_eq_some_iff_isLow (pathOrder h E).isReduction).1 hk⟩
    rw [hd] at this
    exact absurd this (by simp)

/-- A floor read at a member of the scan below every other member. -/
theorem floorL_eq_of {g : Fin (n + 1) → ℝ} {i w : Fin (n + 1)} (hw : w ∈ scanL g i)
    (hmin : ∀ v ∈ scanL g i, g w ≤ g v) : floorL g i = g w :=
  le_antisymm (floorL_le hw) (le_floorL hmin)

theorem floorR_eq_of {g : Fin (n + 1) → ℝ} {i w : Fin (n + 1)} (hw : w ∈ scanR g i)
    (hmin : ∀ v ∈ scanR g i, g w ≤ g v) : floorR g i = g w :=
  le_antisymm (floorR_le hw) (le_floorR hmin)

end Refinement

/-! ### The bar count -/

section BarCount

variable (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1)))

/-- The length of a bar: its birth less its death, and the range of the list for the bar that
never dies. -/
noncomputable def barLength (x : ℝ × Option ℝ) : ℝ :=
  match x.2 with
  | some d => x.1 - d
  | none => PathPersistence.range f

open Classical in
/-- `N_E(f; g)`: the number of bars of length at least `g`. -/
noncomputable def barCount (g : ℝ) : ℕ := (barMultiset f E).countP fun x => g ≤ barLength f x

variable {f E}

theorem barLength_some (b d : ℝ) : barLength f (b, some d) = b - d := rfl

theorem barLength_none (b : ℝ) : barLength f (b, none) = PathPersistence.range f := rfl

/-- Every bar of the bar multiset has nonnegative length. -/
theorem barLength_nonneg {x : ℝ × Option ℝ} (hx : x ∈ barMultiset f E) : 0 ≤ barLength f x := by
  obtain ⟨b, _ | d⟩ := x
  · rw [barLength_none]
    exact sub_nonneg.2 ((Finset.inf'_le _ (mem_univ 0)).trans (Finset.le_sup' _ (mem_univ 0)))
  · rw [barLength_some]
    exact sub_nonneg.2 (death_le_birth hx rfl)

/-- The length of a vertex's bar in `pathOrder f E` is its prominence. -/
theorem barLength_bar (i : Fin (n + 1)) :
    barLength f (f i, ((pathOrder f E).killer i).map (edgeLevel f)) = prominence f E i := by
  unfold prominence PathOrder.killer
  split_ifs <;> rfl

/-- The bar count at the relative gate is the gated count of S74. -/
theorem barCount_eq_gatedCount (θ : ℝ) :
    barCount f E (θ * PathPersistence.range f) = gatedCount f E θ := by
  classical
  rw [barCount, barMultiset, PathOrder.bars, Multiset.countP_map, ← Finset.filter_val,
    Finset.card_val, filter_filter, gatedCount]
  exact congrArg card (filter_congr fun i _ => by rw [barLength_bar])

end BarCount

end PathPersistence
