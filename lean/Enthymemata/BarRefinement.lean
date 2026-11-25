import Enthymemata.BarMultiset

/-!
# Refinement of a list (S76)

Statement S76 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, on the bar
multiset of `BarMultiset.lean`.

* `pathOrderBy f E r`: the filtration order with a rank `r` on the vertices breaking ties at one
  level before the index. It is level-compatible, so by S75a its bars are the bar multiset.
* `IsRefinement f g σ`: `g` holds `f` at the points `σ`, the ends kept, and is monotone on each
  stretch between consecutive points. `barMultiset_refine`: the bars of `g` are those of `f` and
  one bar of length zero for each inserted point. `barMultiset_insert` (S76a) is one inserted value.
* `IsAdmissible F lo hi x`, `positiveBars`: two admissible lists of one function give the same
  bars of positive length, `positiveBars_admissible` (S76b).

The proof counts. By S75a the number of bars at `(b, d)` is read in any level-compatible order,
and the counting of `BarMultiset.lean` reduces it to the roots of the superlevel sets. In the order
that prefers original points at ties, an inserted point is never a root, and an original point is
a root in `g` exactly when it is one in `f`.
-/

open RelativePersistence Finset

namespace PathPersistence

/-! ### The order with a tie rank -/

section OrderBy

variable {n : ℕ} (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1))) (r : Fin (n + 1) → ℕ)

/-- The tie rank of a cell: `r` on vertices, `0` on edges. -/
def cellRank : Cell n → ℕ
  | Sum.inl v => r v
  | Sum.inr _ => 0

/-- The filtration key with the tie rank before the index. -/
def keyBy (c : Cell n) : Lex (ℕ × Lex (ℝ × Lex (ℕ × Lex (ℕ × ℕ)))) :=
  toLex (cutRank E c, toLex (-level f c, toLex (kind c, toLex (cellRank r c, idx c))))

theorem keyBy_injective : Function.Injective (keyBy f E r) := by
  intro a b h
  have h3 := congrArg (fun x => (ofLex (ofLex (ofLex (ofLex x).2).2).2).2) h
  have hk := congrArg (fun x => (ofLex (ofLex (ofLex x).2).2).1) h
  simp only [keyBy, ofLex_toLex] at h3 hk
  rcases a with v | j <;> rcases b with w | k
  · have : (v : ℕ) = w := h3
    rw [Fin.ext this]
  · exact absurd hk (by simp [kind])
  · exact absurd hk (by simp [kind])
  · have : (j : ℕ) = k := h3
    rw [Fin.ext this]

/-- The filtration order of `f` with the tie rank `r`. -/
noncomputable def pathOrderBy : PathOrder n where
  ord := LinearOrder.lift' (keyBy f E r) (keyBy_injective f E r)
  left_lt j := by
    change keyBy f E r (Sum.inl j.castSucc) < keyBy f E r (Sum.inr j)
    simp only [keyBy, cutRank, level, kind, Prod.Lex.toLex_lt_toLex]
    split_ifs
    · exact Or.inl zero_lt_one
    · refine Or.inr ⟨rfl, ?_⟩
      rcases (min_le_left (f j.castSucc) (f j.succ)).lt_or_eq with h | h
      · exact Or.inl (neg_lt_neg h)
      · exact Or.inr ⟨by rw [h], Or.inl zero_lt_one⟩
  right_lt j := by
    change keyBy f E r (Sum.inl j.succ) < keyBy f E r (Sum.inr j)
    simp only [keyBy, cutRank, level, kind, Prod.Lex.toLex_lt_toLex]
    split_ifs
    · exact Or.inl zero_lt_one
    · refine Or.inr ⟨rfl, ?_⟩
      rcases (min_le_right (f j.castSucc) (f j.succ)).lt_or_eq with h | h
      · exact Or.inl (neg_lt_neg h)
      · exact Or.inr ⟨by rw [h], Or.inl zero_lt_one⟩

/-- The order with a tie rank is level-compatible. -/
theorem pathOrderBy_levelCompatible : (pathOrderBy f E r).LevelCompatible f E := by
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
  · change keyBy f E r c < keyBy f E r d
    rw [hcut] at hc hd
    have hd1 : cutRank E d = 1 := (hrank d).resolve_left hd
    simp only [keyBy, Prod.Lex.toLex_lt_toLex, hc, hd1]
    exact Or.inl zero_lt_one
  · change keyBy f E r c < keyBy f E r d
    rw [hcut] at hc hd
    have hc1 : cutRank E c = 1 := (hrank c).resolve_left hc
    have hd1 : cutRank E d = 1 := (hrank d).resolve_left hd
    simp only [keyBy, Prod.Lex.toLex_lt_toLex, hc1, hd1]
    exact Or.inr ⟨trivial, Or.inl (neg_lt_neg hl)⟩

variable {f E r}

/-- Which vertex is older in the order with a tie rank: the cut vertices, then the higher, then
the lower rank, then the lower index. -/
theorem vtxBy_lt_iff {u v : Fin (n + 1)} (hv : v ∉ E) :
    (pathOrderBy f E r).vtx u < (pathOrderBy f E r).vtx v ↔
      u ∈ E ∨ f v < f u ∨ f u = f v ∧ (r u < r v ∨ r u = r v ∧ (u : ℕ) < v) := by
  change keyBy f E r (Sum.inl u) < keyBy f E r (Sum.inl v) ↔ _
  simp only [keyBy, cutRank, level, kind, idx, cellRank, Prod.Lex.toLex_lt_toLex, if_neg hv]
  by_cases hu : u ∈ E
  · rw [if_pos hu]
    exact ⟨fun _ => Or.inl hu, fun _ => Or.inl zero_lt_one⟩
  · rw [if_neg hu]
    simp only [lt_irrefl, false_or, true_and, neg_lt_neg_iff, neg_inj, hu]

end OrderBy

/-! ### Superlevel sets as vertex conditions -/

section Above

variable {n : ℕ}

/-- Every vertex from `u` to `w` satisfies `P` at its level. -/
def Above (P : ℝ → Prop) (f : Fin (n + 1) → ℝ) (u w : Fin (n + 1)) : Prop :=
  ∀ z : Fin (n + 1), ((u : ℕ) ≤ z ∧ (z : ℕ) ≤ w ∨ (w : ℕ) ≤ z ∧ (z : ℕ) ≤ u) → P (f z)

theorem Above.symm {P : ℝ → Prop} {f : Fin (n + 1) → ℝ} {u w : Fin (n + 1)}
    (h : Above P f u w) : Above P f w u := fun z hz => h z hz.symm

theorem Above.trans {P : ℝ → Prop} {f : Fin (n + 1) → ℝ} {u v w : Fin (n + 1)}
    (h₁ : Above P f u v) (h₂ : Above P f v w) : Above P f u w := fun z hz => by
  by_cases h : (u : ℕ) ≤ z ∧ (z : ℕ) ≤ v ∨ (v : ℕ) ≤ z ∧ (z : ℕ) ≤ u
  · exact h₁ z h
  · exact h₂ z (by omega)

theorem mem_levelSet_inl {f : Fin (n + 1) → ℝ} {E : Finset (Fin (n + 1))} {P : ℝ → Prop}
    {v : Fin (n + 1)} : (Sum.inl v : Cell n) ∈ levelSet f E P ↔ v ∈ E ∨ P (f v) := by
  simp only [levelSet, Set.mem_setOf_eq, PathOrder.IsCutCell, Sum.inl.injEq, exists_eq_right']
  rfl

/-- Two distinct vertices are joined in a superlevel set exactly when every vertex between them
lies above the level. -/
theorem joined_levelSet_iff {f : Fin (n + 1) → ℝ} {E : Finset (Fin (n + 1))} {P : ℝ → Prop}
    (hP : ∀ a b, P a → a ≤ b → P b) {u w : Fin (n + 1)} (huw : u ≠ w) :
    Joined (levelSet f E P) u w ↔ Above P f u w := by
  have huw' : (u : ℕ) ≠ w := fun h => huw (Fin.ext h)
  constructor
  · intro h z hz
    rcases Nat.lt_or_ge (z : ℕ) (max (u : ℕ) w) with hlt | hge
    · have hk : (z : ℕ) < n := by have := u.isLt; have := w.isLt; omega
      have hm := mem_levelSet_inr.1 (h ⟨z, hk⟩ (by simp only; omega))
      exact hP _ _ hm (by
        have e : (⟨z, hk⟩ : Fin n).castSucc = z := Fin.ext rfl
        unfold edgeLevel; rw [e]; exact min_le_left _ _)
    · have hk : (z : ℕ) - 1 < n := by have := z.isLt; omega
      have hm := mem_levelSet_inr.1 (h ⟨z - 1, hk⟩ (by simp only; omega))
      exact hP _ _ hm (by
        have e : (⟨z - 1, hk⟩ : Fin n).succ = z := Fin.ext (by simp only [Fin.val_succ]; omega)
        unfold edgeLevel; rw [e]; exact min_le_right _ _)
  · intro h k hk
    rw [mem_levelSet_inr]
    have h1 := h k.castSucc (by simp only [Fin.val_castSucc]; omega)
    have h2 := h k.succ (by simp only [Fin.val_succ]; omega)
    unfold edgeLevel
    rcases min_choice (f k.castSucc) (f k.succ) with hc | hc <;> rw [hc] <;> assumption

/-- A vertex below the level lies in no superlevel stretch: a vertex outside `E` of the set is
above the level. -/
theorem above_self_of_mem {f : Fin (n + 1) → ℝ} {E : Finset (Fin (n + 1))} {P : ℝ → Prop}
    {v : Fin (n + 1)} (hv : v ∉ E) (hI : (Sum.inl v : Cell n) ∈ levelSet f E P) :
    Above P f v v := fun z hz => by
  rw [show z = v from Fin.ext (by omega)]
  exact (mem_levelSet_inl.1 hI).resolve_left hv

end Above

/-! ### Refinement -/

section Refinement

variable {n m : ℕ}

/-- `g` refines `f` through `σ`: `σ` is strictly increasing and keeps the two ends, `g` holds `f`
at the points of `σ`, and `g` is monotone, one way or the other, on each stretch between
consecutive points. -/
structure IsRefinement (f : Fin (n + 1) → ℝ) (g : Fin (m + 1) → ℝ)
    (σ : Fin (n + 1) → Fin (m + 1)) : Prop where
  strictMono : StrictMono σ
  map_zero : σ 0 = 0
  map_last : σ (Fin.last n) = Fin.last m
  comp : ∀ i, g (σ i) = f i
  mono : ∀ i : Fin n, MonotoneOn g (Set.Icc (σ i.castSucc) (σ i.succ)) ∨
    AntitoneOn g (Set.Icc (σ i.castSucc) (σ i.succ))

variable {f : Fin (n + 1) → ℝ} {g : Fin (m + 1) → ℝ} {σ : Fin (n + 1) → Fin (m + 1)}

/-- Each point of the finer list is a point of the coarser, or lies strictly inside a stretch. -/
theorem IsRefinement.cover (hR : IsRefinement f g σ) (z : Fin (m + 1)) :
    (∃ x, σ x = z) ∨ ∃ i : Fin n, σ i.castSucc < z ∧ z < σ i.succ := by
  classical
  have hne : (univ.filter fun x => σ x ≤ z).Nonempty :=
    ⟨0, mem_filter.2 ⟨mem_univ _, hR.map_zero ▸ Fin.zero_le z⟩⟩
  have hx := (mem_filter.1 (max'_mem _ hne)).2
  have hmax : ∀ y, σ y ≤ z → y ≤ (univ.filter fun x => σ x ≤ z).max' hne :=
    fun y hy => le_max' (univ.filter fun x => σ x ≤ z) y (mem_filter.2 ⟨mem_univ y, hy⟩)
  generalize (univ.filter fun x => σ x ≤ z).max' hne = x at hx hmax
  rcases hx.lt_or_eq with hlt | heq
  · right
    have hxl : (x : ℕ) < n := by
      by_contra h
      have : x = Fin.last n := Fin.ext (by have := x.isLt; simp only [Fin.val_last]; omega)
      rw [this, hR.map_last] at hlt
      exact absurd hlt (not_lt.2 (Fin.le_last z))
    refine ⟨⟨x, hxl⟩, by simpa [Fin.castSucc] using hlt, lt_of_not_ge fun h => ?_⟩
    have := hmax _ h
    rw [Fin.le_def] at this
    simp only [Fin.val_succ] at this
    omega
  · exact Or.inl ⟨x, heq⟩

/-- Between consecutive points, the finer list lies above the lower of their two values. -/
theorem IsRefinement.min_le (hR : IsRefinement f g σ) {i : Fin n} {z : Fin (m + 1)}
    (h1 : σ i.castSucc ≤ z) (h2 : z ≤ σ i.succ) : min (f i.castSucc) (f i.succ) ≤ g z := by
  have hl : σ i.castSucc ∈ Set.Icc (σ i.castSucc) (σ i.succ) :=
    ⟨le_rfl, hR.strictMono.monotone (Fin.castSucc_le_succ i)⟩
  have hr : σ i.succ ∈ Set.Icc (σ i.castSucc) (σ i.succ) :=
    ⟨hR.strictMono.monotone (Fin.castSucc_le_succ i), le_rfl⟩
  rcases hR.mono i with hm | hm
  · exact (min_le_left _ _).trans (hR.comp _ ▸ hm hl ⟨h1, h2⟩ h1)
  · exact (min_le_right _ _).trans (hR.comp _ ▸ hm ⟨h1, h2⟩ hr h2)

/-- **Superlevel stretches agree.** Two points of the coarser list lie in one superlevel stretch
of the finer exactly when they lie in one of the coarser. -/
theorem IsRefinement.above_iff (hR : IsRefinement f g σ) {P : ℝ → Prop}
    (hP : ∀ a b, P a → a ≤ b → P b) (x y : Fin (n + 1)) :
    Above P g (σ x) (σ y) ↔ Above P f x y := by
  have hle : ∀ a b, σ a ≤ σ b ↔ a ≤ b := fun a b => hR.strictMono.le_iff_le
  constructor
  · intro h z hz
    rw [← hR.comp z]
    apply h (σ z)
    simp only [← Fin.le_def] at hz ⊢
    rcases hz with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact Or.inl ⟨(hle _ _).2 h1, (hle _ _).2 h2⟩
    · exact Or.inr ⟨(hle _ _).2 h1, (hle _ _).2 h2⟩
  · intro h z hz
    have hz' : σ x ≤ z ∧ z ≤ σ y ∨ σ y ≤ z ∧ z ≤ σ x := by simpa only [← Fin.le_def] using hz
    rcases hR.cover z with ⟨z', rfl⟩ | ⟨i, h1, h2⟩
    · rw [hR.comp]
      apply h z'
      simp only [← Fin.le_def]
      rcases hz' with ⟨a, b⟩ | ⟨a, b⟩
      · exact Or.inl ⟨(hle _ _).1 a, (hle _ _).1 b⟩
      · exact Or.inr ⟨(hle _ _).1 a, (hle _ _).1 b⟩
    · -- `z` lies inside the stretch of `i`, whose two ends lie between `x` and `y`
      have hlt : ∀ a b, σ a < σ b ↔ a < b := fun a b => hR.strictMono.lt_iff_lt
      have key : ∀ a b, a ≤ b → σ a ≤ z → z ≤ σ b →
          (a : ℕ) ≤ i.castSucc ∧ (i.succ : ℕ) ≤ b := by
        intro a b _ ha hb
        constructor
        · have := (hlt a i.succ).1 (ha.trans_lt h2)
          rw [Fin.lt_def, Fin.val_succ] at this
          simp only [Fin.val_castSucc]; omega
        · have := (hlt i.castSucc b).1 (h1.trans_le hb)
          rw [Fin.lt_def, Fin.val_castSucc] at this
          simp only [Fin.val_succ]; omega
      have hzin : P (f i.castSucc) ∧ P (f i.succ) := by
        rcases hz' with ⟨a, b⟩ | ⟨a, b⟩
        · obtain ⟨k1, k2⟩ := key x y ((hle _ _).1 (a.trans b)) a b
          have := i.castSucc_lt_succ
          rw [Fin.lt_def] at this
          exact ⟨h _ (Or.inl ⟨k1, by omega⟩), h _ (Or.inl ⟨by omega, k2⟩)⟩
        · obtain ⟨k1, k2⟩ := key y x ((hle _ _).1 (a.trans b)) a b
          have := i.castSucc_lt_succ
          rw [Fin.lt_def] at this
          exact ⟨h _ (Or.inr ⟨k1, by omega⟩), h _ (Or.inr ⟨by omega, k2⟩)⟩
      apply hP _ _ _ (hR.min_le h1.le h2.le)
      rcases min_choice (f i.castSucc) (f i.succ) with hc | hc <;> rw [hc]
      exacts [hzin.1, hzin.2]

/-- **An inserted point leans on a coarser point:** inside a stretch, a point above the level is
joined, above the level, to an end of its stretch at least as high. -/
theorem IsRefinement.exists_above (hR : IsRefinement f g σ) {P : ℝ → Prop}
    (hP : ∀ a b, P a → a ≤ b → P b) {i : Fin n} {z : Fin (m + 1)} (h1 : σ i.castSucc < z)
    (h2 : z < σ i.succ) (hz : P (g z)) : ∃ x, Above P g z (σ x) ∧ g z ≤ g (σ x) := by
  have hl : σ i.castSucc ∈ Set.Icc (σ i.castSucc) (σ i.succ) := ⟨le_rfl, (h1.trans h2).le⟩
  have hr : σ i.succ ∈ Set.Icc (σ i.castSucc) (σ i.succ) := ⟨(h1.trans h2).le, le_rfl⟩
  have hzI : z ∈ Set.Icc (σ i.castSucc) (σ i.succ) := ⟨h1.le, h2.le⟩
  rcases hR.mono i with hm | hm
  · refine ⟨i.succ, fun w hw => ?_, hm hzI hr h2.le⟩
    have hw' : z ≤ w ∧ w ≤ σ i.succ := by
      rcases hw with ⟨a, b⟩ | ⟨a, b⟩
      · exact ⟨Fin.le_def.2 a, Fin.le_def.2 b⟩
      · exfalso; have := Fin.lt_def.1 h2; omega
    exact hP _ _ hz (hm hzI ⟨h1.le.trans hw'.1, hw'.2⟩ hw'.1)
  · refine ⟨i.castSucc, fun w hw => ?_, hm hl hzI h1.le⟩
    have hw' : σ i.castSucc ≤ w ∧ w ≤ z := by
      rcases hw with ⟨a, b⟩ | ⟨a, b⟩
      · exfalso; have := Fin.lt_def.1 h1; omega
      · exact ⟨Fin.le_def.2 a, Fin.le_def.2 b⟩
    exact hP _ _ hz (hm ⟨hw'.1, hw'.2.trans h2.le⟩ hzI hw'.2)

/-- A point strictly inside a stretch is no point of the coarser list. -/
theorem IsRefinement.ne_of_mem_stretch (hR : IsRefinement f g σ) {i : Fin n} {w : Fin (m + 1)}
    (h1 : σ i.castSucc < w) (h2 : w < σ i.succ) (y : Fin (n + 1)) : σ y ≠ w := by
  intro hy
  rcases lt_trichotomy y i.castSucc with h | h | h
  · have := hR.strictMono h
    rw [hy] at this
    exact absurd this (not_lt.2 h1.le)
  · subst h
    exact h1.ne hy
  · have : i.succ ≤ y := by
      rw [Fin.lt_def, Fin.val_castSucc] at h
      rw [Fin.le_def, Fin.val_succ]; omega
    have := hR.strictMono.monotone this
    rw [hy] at this
    exact absurd this (not_le.2 h2)

end Refinement

/-! ### Roots under refinement -/

section RootsRefine

variable {n m : ℕ} {f : Fin (n + 1) → ℝ} {g : Fin (m + 1) → ℝ} {σ : Fin (n + 1) → Fin (m + 1)}

open Classical in
/-- The tie rank preferring the points of `σ`: `0` on them, `1` on the inserted points. -/
noncomputable def originRank (σ : Fin (n + 1) → Fin (m + 1)) (y : Fin (m + 1)) : ℕ :=
  if ∃ x, σ x = y then 0 else 1

theorem originRank_self (x : Fin (n + 1)) : originRank σ (σ x) = 0 := by
  rw [originRank, if_pos ⟨x, rfl⟩]

theorem originRank_of_forall {y : Fin (m + 1)} (hy : ∀ x, σ x ≠ y) : originRank σ y = 1 := by
  rw [originRank, if_neg (fun ⟨x, hx⟩ => hy x hx)]

/-- On the points of `σ` the two orders agree. -/
theorem IsRefinement.vtx_lt_iff (hR : IsRefinement f g σ) {E : Finset (Fin (n + 1))}
    {x : Fin (n + 1)} (hx : x ∉ E) (y : Fin (n + 1)) :
    (pathOrderBy g (E.image σ) (originRank σ)).vtx (σ y) <
        (pathOrderBy g (E.image σ) (originRank σ)).vtx (σ x) ↔
      (pathOrderBy f E fun _ => 0).vtx y < (pathOrderBy f E fun _ => 0).vtx x := by
  have hxg : σ x ∉ E.image σ := by rwa [hR.strictMono.injective.mem_finset_image]
  rw [vtxBy_lt_iff hxg, vtxBy_lt_iff hx, hR.strictMono.injective.mem_finset_image, hR.comp,
    hR.comp, originRank_self, originRank_self, ← Fin.lt_def, ← Fin.lt_def,
    hR.strictMono.lt_iff_lt]

/-- **The roots agree.** A point of `f` outside `E` is a root of a superlevel set in `f` exactly
when its image is one in `g`, each read in the order that prefers original points. -/
theorem IsRefinement.isRoot_iff (hR : IsRefinement f g σ) (E : Finset (Fin (n + 1)))
    {P : ℝ → Prop} (hP : ∀ a b, P a → a ≤ b → P b) {x : Fin (n + 1)} (hx : x ∉ E) :
    (pathOrderBy g (E.image σ) (originRank σ)).IsRoot (levelSet g (E.image σ) P) (σ x) ↔
      (pathOrderBy f E fun _ => 0).IsRoot (levelSet f E P) x := by
  have hxg : σ x ∉ E.image σ := by rwa [hR.strictMono.injective.mem_finset_image]
  constructor
  · intro hroot y hj
    by_cases hyx : y = x
    · rw [hyx]
    have hjf := (joined_levelSet_iff hP (Ne.symm hyx)).1 hj
    have hjg : Joined (levelSet g (E.image σ) P) (σ x) (σ y) :=
      (joined_levelSet_iff hP (fun e => hyx (hR.strictMono.injective e).symm)).2
        ((hR.above_iff hP x y).2 hjf)
    rw [← not_lt, ← hR.vtx_lt_iff hx]
    exact not_lt.2 (hroot _ hjg)
  · intro hroot w hj
    by_cases hwx : w = σ x
    · rw [hwx]
    rw [joined_levelSet_iff hP (Ne.symm hwx)] at hj
    rcases hR.cover w with ⟨y, rfl⟩ | ⟨i, h1, h2⟩
    · have hyx : y ≠ x := fun e => hwx (congrArg σ e)
      have hjf : Joined (levelSet f E P) x y :=
        (joined_levelSet_iff hP (Ne.symm hyx)).2 ((hR.above_iff hP x y).1 hj)
      rw [← not_lt, hR.vtx_lt_iff hx]
      exact not_lt.2 (hroot _ hjf)
    · have hwr : ∀ y, σ y ≠ w := hR.ne_of_mem_stretch h1 h2
      have hPw : P (g w) := hj w (by omega)
      obtain ⟨y, hy, hle⟩ := hR.exists_above hP h1 h2 hPw
      -- `g w ≤ g (σ x)`
      have hgx : g w ≤ g (σ x) := by
        by_cases hyx : y = x
        · rwa [← hyx]
        have hjf : Joined (levelSet f E P) x y :=
          (joined_levelSet_iff hP (Ne.symm hyx)).2 ((hR.above_iff hP x y).1 (hj.trans hy))
        have := hroot y hjf
        rw [← not_lt, vtxBy_lt_iff hx] at this
        push Not at this
        calc g w ≤ g (σ y) := hle
          _ = f y := hR.comp y
          _ ≤ f x := this.2.1
          _ = g (σ x) := (hR.comp x).symm
      rw [← not_lt, vtxBy_lt_iff hxg]
      rintro (h | h | ⟨-, h | ⟨h, -⟩⟩)
      · obtain ⟨y', -, hy'⟩ := mem_image.1 h
        exact hwr y' hy'
      · exact absurd h (not_lt.2 hgx)
      · rw [originRank_of_forall hwr, originRank_self] at h
        exact absurd h (by norm_num)
      · rw [originRank_of_forall hwr, originRank_self] at h
        exact absurd h (by norm_num)

/-- An inserted point is never a root in the order that prefers original points. -/
theorem IsRefinement.not_isRoot_inserted (hR : IsRefinement f g σ) (E : Finset (Fin (n + 1)))
    {P : ℝ → Prop} (hP : ∀ a b, P a → a ≤ b → P b) {w : Fin (m + 1)} (hw : ∀ x, σ x ≠ w)
    (hPw : P (g w)) :
    ¬ (pathOrderBy g (E.image σ) (originRank σ)).IsRoot (levelSet g (E.image σ) P) w := by
  have hwE : w ∉ E.image σ := fun h => by
    obtain ⟨x, -, hx⟩ := mem_image.1 h
    exact hw x hx
  rcases hR.cover w with ⟨x, hx⟩ | ⟨i, h1, h2⟩
  · exact absurd hx (hw x)
  obtain ⟨y, hy, hle⟩ := hR.exists_above hP h1 h2 hPw
  intro hroot
  have hj : Joined (levelSet g (E.image σ) P) w (σ y) :=
    (joined_levelSet_iff hP (fun e => hw y e.symm)).2 hy
  refine absurd (hroot _ hj) (not_le.2 ((vtxBy_lt_iff hwE).2 (Or.inr ?_)))
  rcases hle.lt_or_eq with h | h
  · exact Or.inl h
  · refine Or.inr ⟨h.symm, Or.inl ?_⟩
    rw [originRank_self, originRank_of_forall hw]
    exact one_pos

end RootsRefine

/-! ### S76: the bars under refinement -/

section CountRefine

variable {n m : ℕ} {f : Fin (n + 1) → ℝ} {g : Fin (m + 1) → ℝ} {σ : Fin (n + 1) → Fin (m + 1)}

open Classical in
/-- The inserted points of `g` at level `b`. -/
noncomputable def insertedAt (g : Fin (m + 1) → ℝ) (σ : Fin (n + 1) → Fin (m + 1)) (b : ℝ) : ℕ :=
  (univ.filter fun y => (∀ x, σ x ≠ y) ∧ g y = b).card

open Classical in
/-- The vertices outside `E` at level `b` in a superlevel set number those at level `b`, or none.
-/
theorem vertsIn_levelSet (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1))) (P : ℝ → Prop)
    (b : ℝ) : vertsIn f E b (levelSet f E P) = if P b then vertsAt f E b else 0 := by
  unfold vertsIn vertsAt
  split_ifs with hb
  · refine congrArg card (filter_congr fun v _ => ?_)
    rw [mem_levelSet_inl]
    exact ⟨fun ⟨a, b, _⟩ => ⟨a, b⟩, fun ⟨a, b'⟩ => ⟨a, b', Or.inr (b' ▸ hb)⟩⟩
  · rw [card_eq_zero, filter_eq_empty_iff]
    rintro v - ⟨a, b', c⟩
    exact hb (b' ▸ (mem_levelSet_inl.1 c).resolve_left a)

/-- The vertices of `g` at level `b` are those of `f` and the inserted ones. -/
theorem IsRefinement.vertsAt_eq (hR : IsRefinement f g σ) (E : Finset (Fin (n + 1))) (b : ℝ) :
    vertsAt g (E.image σ) b = vertsAt f E b + insertedAt g σ b := by
  classical
  unfold vertsAt insertedAt
  rw [← card_filter_add_card_filter_not (s := univ.filter fun y => y ∉ E.image σ ∧ g y = b)
    (fun y => ∃ x, σ x = y), filter_filter, filter_filter]
  congr 1
  · rw [← card_image_of_injective _ hR.strictMono.injective]
    congr 1
    ext y
    constructor
    · intro hy
      obtain ⟨-, ⟨hyE, hyb⟩, x, rfl⟩ := mem_filter.1 hy
      refine mem_image.2 ⟨x, mem_filter.2 ⟨mem_univ _, fun hx => hyE (mem_image_of_mem σ hx),
        ?_⟩, rfl⟩
      rw [← hR.comp x]; exact hyb
    · intro hy
      obtain ⟨x, hx, rfl⟩ := mem_image.1 hy
      obtain ⟨-, hxE, hxb⟩ := mem_filter.1 hx
      refine mem_filter.2 ⟨mem_univ _, ⟨by rwa [hR.strictMono.injective.mem_finset_image], ?_⟩,
        x, rfl⟩
      rw [hR.comp x]; exact hxb
  · refine congrArg card (filter_congr fun y _ => ?_)
    simp only [not_exists]
    constructor
    · rintro ⟨⟨-, hyb⟩, hy⟩
      exact ⟨hy, hyb⟩
    · rintro ⟨hy, hyb⟩
      refine ⟨⟨fun h => ?_, hyb⟩, hy⟩
      obtain ⟨x, -, hx⟩ := mem_image.1 h
      exact hy x hx

/-- The roots of a superlevel set at level `b` correspond under refinement. -/
theorem IsRefinement.rootsIn_eq (hR : IsRefinement f g σ) (E : Finset (Fin (n + 1)))
    {P : ℝ → Prop} (hP : ∀ a b, P a → a ≤ b → P b) (b : ℝ) :
    (pathOrderBy g (E.image σ) (originRank σ)).rootsIn g (E.image σ) b
        (levelSet g (E.image σ) P) =
      (pathOrderBy f E fun _ => 0).rootsIn f E b (levelSet f E P) := by
  classical
  unfold PathOrder.rootsIn
  rw [← card_image_of_injective _ hR.strictMono.injective]
  congr 1
  ext v
  constructor
  · intro hv
    obtain ⟨-, hvE, hvb, hvI, hroot⟩ := mem_filter.1 hv
    have hPv : P (g v) := (mem_levelSet_inl.1 hvI).resolve_left hvE
    rcases hR.cover v with ⟨x, rfl⟩ | ⟨i, h1, h2⟩
    · have hxE : x ∉ E := fun hx => hvE (mem_image_of_mem σ hx)
      rw [hR.comp] at hvb hPv
      exact mem_image.2 ⟨x, mem_filter.2 ⟨mem_univ _, hxE, hvb, mem_levelSet_inl.2 (Or.inr hPv),
        (hR.isRoot_iff E hP hxE).1 hroot⟩, rfl⟩
    · exact absurd hroot (hR.not_isRoot_inserted E hP (hR.ne_of_mem_stretch h1 h2) hPv)
  · intro hv
    obtain ⟨x, hx, rfl⟩ := mem_image.1 hv
    obtain ⟨-, hxE, hxb, hxI, hroot⟩ := mem_filter.1 hx
    have hPx : P (f x) := (mem_levelSet_inl.1 hxI).resolve_left hxE
    rw [← hR.comp x] at hxb hPx
    exact mem_filter.2 ⟨mem_univ _, by rwa [hR.strictMono.injective.mem_finset_image], hxb,
      mem_levelSet_inl.2 (Or.inr hPx), (hR.isRoot_iff E hP hxE).2 hroot⟩

/-- **S76, refinement.** The bars of a refinement are the bars of the coarser list and one bar of
length zero at each inserted point. -/
theorem IsRefinement.barMultiset_eq (hR : IsRefinement f g σ) (E : Finset (Fin (n + 1))) :
    barMultiset g (E.image σ) = barMultiset f E +
      (univ.filter fun y => ∀ x, σ x ≠ y).val.map fun y => (g y, some (g y)) := by
  classical
  have hOg := pathOrderBy_levelCompatible g (E.image σ) (originRank σ)
  have hOf := pathOrderBy_levelCompatible f E fun _ => 0
  rw [← hOg.bars_eq, ← hOf.bars_eq]
  have hle : ∀ d : ℝ, ∀ a b : ℝ, d ≤ a → a ≤ b → d ≤ b := fun _ _ _ h1 h2 => h1.trans h2
  have hlt : ∀ d : ℝ, ∀ a b : ℝ, d < a → a ≤ b → d < b := fun _ _ _ h1 h2 => h1.trans_le h2
  have htr : ∀ a b : ℝ, True → a ≤ b → True := fun _ _ _ _ => trivial
  -- the killed vertices in each superlevel set, from the vertices and the roots
  have key : ∀ (P : ℝ → Prop) (hP : ∀ a b, P a → a ≤ b → P b) (b : ℝ),
      (pathOrderBy g (E.image σ) (originRank σ)).killedIn g (E.image σ) b
          (levelSet g (E.image σ) P) + (pathOrderBy f E fun _ => 0).rootsIn f E b (levelSet f E P)
        = vertsIn g (E.image σ) b (levelSet g (E.image σ) P) ∧
      (pathOrderBy f E fun _ => 0).killedIn f E b (levelSet f E P) +
          (pathOrderBy f E fun _ => 0).rootsIn f E b (levelSet f E P)
        = vertsIn f E b (levelSet f E P) := fun P hP b =>
    ⟨by rw [← hR.rootsIn_eq E hP b]; exact PathOrder.killedIn_add_rootsIn (hOg.initial hP) b,
      PathOrder.killedIn_add_rootsIn (hOf.initial hP) b⟩
  ext ⟨b, od⟩
  rw [Multiset.count_add, Multiset.count_map, ← Finset.filter_val, Finset.card_val,
    filter_filter]
  have hV := hR.vertsAt_eq E b
  cases od with
  | none =>
    have h0 : (univ.filter fun y => (∀ x, σ x ≠ y) ∧
        ((b, none) : ℝ × Option ℝ) = (g y, some (g y))).card = 0 := by simp
    have h1 := (pathOrderBy g (E.image σ) (originRank σ)).count_bars_none g (E.image σ) b
    have h2 := (pathOrderBy f E fun _ => 0).count_bars_none f E b
    obtain ⟨h3, h4⟩ := key (fun _ => True) htr b
    rw [vertsIn_levelSet, if_pos trivial] at h3 h4
    omega
  | some d =>
    have h1 := (pathOrderBy g (E.image σ) (originRank σ)).count_bars_some g (E.image σ) b d
    have h2 := (pathOrderBy f E fun _ => 0).count_bars_some f E b d
    obtain ⟨h3, h4⟩ := key (d < ·) (hlt d) b
    obtain ⟨h5, h6⟩ := key (d ≤ ·) (hle d) b
    rw [vertsIn_levelSet] at h3 h4 h5 h6
    have hins : (univ.filter fun y => (∀ x, σ x ≠ y) ∧
        ((b, some d) : ℝ × Option ℝ) = (g y, some (g y))).card =
          if d = b then insertedAt g σ b else 0 := by
      unfold insertedAt
      split_ifs with hdb
      · refine congrArg card (filter_congr fun y _ => ?_)
        simp only [Prod.mk.injEq, Option.some.injEq]
        constructor
        · rintro ⟨h, hb, -⟩
          exact ⟨h, hb.symm⟩
        · rintro ⟨h, hb⟩
          exact ⟨h, hb.symm, hdb.trans hb.symm⟩
      · rw [card_eq_zero, filter_eq_empty_iff]
        rintro y - ⟨-, h⟩
        simp only [Prod.mk.injEq, Option.some.injEq] at h
        exact hdb (h.2.trans h.1.symm)
    rw [hins]
    rcases lt_trichotomy d b with h | h | h
    · rw [if_pos h, if_pos h.le] at *
      rw [if_neg h.ne]
      omega
    · subst h
      rw [if_neg (lt_irrefl d), if_pos le_rfl] at *
      rw [if_pos rfl]
      omega
    · rw [if_neg (not_lt.2 h.le), if_neg (not_le.2 h)] at *
      rw [if_neg h.ne']
      omega

end CountRefine

/-! ### S76a: one inserted value -/

section Insert

variable {m : ℕ}

/-- A list that steps up at every edge of a stretch is monotone on it. -/
theorem monotoneOn_Icc_of_step {g : Fin (m + 1) → ℝ} {a b : Fin (m + 1)}
    (h : ∀ z : Fin m, a ≤ z.castSucc → z.succ ≤ b → g z.castSucc ≤ g z.succ) :
    MonotoneOn g (Set.Icc a b) := by
  intro x hx y hy hxy
  obtain ⟨k, hk⟩ : ∃ k, (y : ℕ) = x + k := ⟨y - x, by rw [Fin.le_def] at hxy; omega⟩
  induction k generalizing y with
  | zero => rw [show y = x from Fin.ext (by omega)]
  | succ k ih =>
    have hy1 : (y : ℕ) - 1 < m := by have := y.isLt; omega
    have hx1 := Fin.le_def.1 hx.1
    have hy2 := Fin.le_def.1 hy.2
    have hy' : (⟨y - 1, by omega⟩ : Fin (m + 1)) ∈ Set.Icc a b :=
      ⟨Fin.le_def.2 (by simp only; omega), Fin.le_def.2 (by simp only; omega)⟩
    refine (ih hy' (Fin.le_def.2 (by simp only; omega)) (by simp only; omega)).trans ?_
    have := h ⟨y - 1, hy1⟩ (Fin.le_def.2 (by simp only [Fin.val_castSucc]; omega))
      (Fin.le_def.2 (by simp only [Fin.val_succ]; omega))
    have e1 : (⟨y - 1, hy1⟩ : Fin m).castSucc = ⟨y - 1, by omega⟩ := Fin.ext rfl
    have e2 : (⟨y - 1, hy1⟩ : Fin m).succ = y := Fin.ext (by simp only [Fin.val_succ]; omega)
    rwa [e1, e2] at this

/-- A list that steps down at every edge of a stretch is antitone on it. -/
theorem antitoneOn_Icc_of_step {g : Fin (m + 1) → ℝ} {a b : Fin (m + 1)}
    (h : ∀ z : Fin m, a ≤ z.castSucc → z.succ ≤ b → g z.succ ≤ g z.castSucc) :
    AntitoneOn g (Set.Icc a b) := by
  have := monotoneOn_Icc_of_step (g := fun z => -g z) (a := a) (b := b)
    fun z h1 h2 => neg_le_neg (h z h1 h2)
  intro x hx y hy hxy
  exact neg_le_neg_iff.1 (this hx hy hxy)

/-- On a stretch of one step a list is monotone one way or the other. -/
theorem monoOrAnti_of_succ {g : Fin (m + 1) → ℝ} {a b : Fin (m + 1)} (hab : (b : ℕ) = a + 1) :
    MonotoneOn g (Set.Icc a b) ∨ AntitoneOn g (Set.Icc a b) := by
  have hz : ∀ z : Fin m, a ≤ z.castSucc → z.succ ≤ b → z.castSucc = a ∧ z.succ = b := by
    intro z h1 h2
    rw [Fin.le_def, Fin.val_castSucc] at h1
    rw [Fin.le_def, Fin.val_succ] at h2
    exact ⟨Fin.ext (by simp only [Fin.val_castSucc]; omega),
      Fin.ext (by simp only [Fin.val_succ]; omega)⟩
  rcases le_total (g a) (g b) with h | h
  · refine Or.inl (monotoneOn_Icc_of_step fun z h1 h2 => ?_)
    obtain ⟨e1, e2⟩ := hz z h1 h2
    rw [e1, e2]; exact h
  · refine Or.inr (antitoneOn_Icc_of_step fun z h1 h2 => ?_)
    obtain ⟨e1, e2⟩ := hz z h1 h2
    rw [e1, e2]; exact h

variable {n : ℕ}

/-- The position of a value inserted on the edge `k`, between its two ends. -/
def insertPos (k : Fin n) : Fin (n + 2) := k.succ.castSucc

theorem val_succAbove_insertPos (k : Fin n) (x : Fin (n + 1)) :
    (((insertPos k).succAbove x : Fin (n + 2)) : ℕ) =
      if (x : ℕ) ≤ k then (x : ℕ) else (x : ℕ) + 1 := by
  split_ifs with h
  · rw [Fin.succAbove_of_castSucc_lt _ _ (Fin.lt_def.2 (by simp [insertPos]; omega)),
      Fin.val_castSucc]
  · rw [Fin.succAbove_of_le_castSucc _ _ (Fin.le_def.2 (by simp [insertPos]; omega)),
      Fin.val_succ]

/-- **Inserting one value between its neighbours refines the list.** -/
theorem isRefinement_insert (f : Fin (n + 1) → ℝ) (k : Fin n) {v : ℝ}
    (hv : f k.castSucc ≤ v ∧ v ≤ f k.succ ∨ f k.succ ≤ v ∧ v ≤ f k.castSucc) :
    IsRefinement f (Fin.insertNth (insertPos k) v f) (insertPos k).succAbove := by
  have hk := k.isLt
  have hp : ((insertPos k : Fin (n + 2)) : ℕ) = k + 1 := by simp [insertPos]
  have hsa := val_succAbove_insertPos k
  refine ⟨Fin.strictMono_succAbove _, Fin.ext (by rw [hsa]; simp),
    Fin.ext (by rw [hsa]; simp only [Fin.val_last]; split_ifs <;> omega),
    fun i => Fin.insertNth_apply_succAbove _ _ _ _, fun i => ?_⟩
  have hi1 := hsa i.castSucc
  have hi2 := hsa i.succ
  simp only [Fin.val_castSucc, Fin.val_succ] at hi1 hi2
  by_cases hik : i = k
  · subst hik
    rw [if_pos le_rfl] at hi1
    rw [if_neg (by omega)] at hi2
    -- the two steps of the stretch: onto the inserted value and off it
    have hz : ∀ z : Fin (n + 1), (insertPos i).succAbove i.castSucc ≤ z.castSucc →
        z.succ ≤ (insertPos i).succAbove i.succ →
        z.castSucc = (insertPos i).succAbove i.castSucc ∧ z.succ = insertPos i ∨
          z.castSucc = insertPos i ∧ z.succ = (insertPos i).succAbove i.succ := by
      intro z h1 h2
      rw [Fin.le_def, Fin.val_castSucc, hi1] at h1
      rw [Fin.le_def, Fin.val_succ, hi2] at h2
      rcases Nat.lt_or_ge (z : ℕ) (i + 1) with h | h
      · exact Or.inl ⟨Fin.ext (by simp only [Fin.val_castSucc]; omega),
          Fin.ext (by simp only [Fin.val_succ]; omega)⟩
      · exact Or.inr ⟨Fin.ext (by simp only [Fin.val_castSucc]; omega),
          Fin.ext (by simp only [Fin.val_succ]; omega)⟩
    rcases hv with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · refine Or.inl (monotoneOn_Icc_of_step fun z hz1 hz2 => ?_)
      rcases hz z hz1 hz2 with ⟨e1, e2⟩ | ⟨e1, e2⟩ <;>
        simp only [e1, e2, Fin.insertNth_apply_succAbove, Fin.insertNth_apply_same]
      exacts [h1, h2]
    · refine Or.inr (antitoneOn_Icc_of_step fun z hz1 hz2 => ?_)
      rcases hz z hz1 hz2 with ⟨e1, e2⟩ | ⟨e1, e2⟩ <;>
        simp only [e1, e2, Fin.insertNth_apply_succAbove, Fin.insertNth_apply_same]
      exacts [h2, h1]
  · have hik' : (i : ℕ) ≠ k := fun h => hik (Fin.ext h)
    refine monoOrAnti_of_succ ?_
    rw [hi1, hi2]
    split_ifs <;> omega

/-- The cut ends: the left end if `cl`, the right end if `ch`. -/
def endCuts (n : ℕ) (cl ch : Bool) : Finset (Fin (n + 1)) :=
  (if cl then {0} else ∅) ∪ (if ch then {Fin.last n} else ∅)

/-- A refinement keeps the cut ends at the ends. -/
theorem IsRefinement.image_endCuts {f : Fin (n + 1) → ℝ} {g : Fin (m + 1) → ℝ}
    {σ : Fin (n + 1) → Fin (m + 1)} (hR : IsRefinement f g σ) (cl ch : Bool) :
    (endCuts n cl ch).image σ = endCuts m cl ch := by
  unfold endCuts
  rw [image_union]
  cases cl <;> cases ch <;> simp [hR.map_zero, hR.map_last]

/-- **S76a.** Inserting into a list one value weakly between its two neighbours keeps every bar
and adds one bar of length zero; the cut ends stay the ends. -/
theorem barMultiset_insert (f : Fin (n + 1) → ℝ) (cl ch : Bool) (k : Fin n) {v : ℝ}
    (hv : f k.castSucc ≤ v ∧ v ≤ f k.succ ∨ f k.succ ≤ v ∧ v ≤ f k.castSucc) :
    barMultiset (Fin.insertNth (insertPos k) v f) (endCuts (n + 1) cl ch) =
      barMultiset f (endCuts n cl ch) + {(v, some v)} := by
  have hR := isRefinement_insert f k hv
  rw [← hR.image_endCuts cl ch, hR.barMultiset_eq]
  congr 1
  have hins : (univ.filter fun y => ∀ x, (insertPos k).succAbove x ≠ y) = {insertPos k} := by
    ext y
    simp only [mem_filter, mem_univ, true_and, mem_singleton]
    constructor
    · intro h
      by_contra hne
      obtain ⟨x, hx⟩ := Fin.exists_succAbove_eq hne
      exact h x hx
    · rintro rfl x
      exact Fin.succAbove_ne _ _
  rw [hins]
  simp [Fin.insertNth_apply_same]

end Insert

/-! ### S76b: admissible lists -/

section Admissible

variable {n m : ℕ}

/-- An admissible list of `F` on `[lo, hi]`: points from `lo` to `hi`, strictly increasing, with
`F` monotone, one way or the other, between consecutive points. -/
structure IsAdmissible (F : ℝ → ℝ) (lo hi : ℝ) (x : Fin (n + 1) → ℝ) : Prop where
  strictMono : StrictMono x
  map_zero : x 0 = lo
  map_last : x (Fin.last n) = hi
  mono : ∀ i : Fin n, MonotoneOn F (Set.Icc (x i.castSucc) (x i.succ)) ∨
    AntitoneOn F (Set.Icc (x i.castSucc) (x i.succ))

/-- A list through all the points of an admissible list refines its values. -/
theorem IsAdmissible.isRefinement {F : ℝ → ℝ} {lo hi : ℝ} {x : Fin (n + 1) → ℝ}
    (hx : IsAdmissible F lo hi x) {z : Fin (m + 1) → ℝ} (hz : StrictMono z)
    {σ : Fin (n + 1) → Fin (m + 1)} (hσ : StrictMono σ) (hcomp : ∀ i, z (σ i) = x i)
    (h0 : σ 0 = 0) (hl : σ (Fin.last n) = Fin.last m) :
    IsRefinement (F ∘ x) (F ∘ z) σ := by
  refine ⟨hσ, h0, hl, fun i => by simp [hcomp], fun i => ?_⟩
  have hmaps : Set.MapsTo z (Set.Icc (σ i.castSucc) (σ i.succ))
      (Set.Icc (x i.castSucc) (x i.succ)) := fun w hw =>
    ⟨hcomp i.castSucc ▸ hz.monotone hw.1, hcomp i.succ ▸ hz.monotone hw.2⟩
  rcases hx.mono i with hm | hm
  · exact Or.inl (hm.comp (hz.monotone.monotoneOn _) hmaps)
  · exact Or.inr (hm.comp_MonotoneOn (hz.monotone.monotoneOn _) hmaps)

/-- Two strictly increasing lists with the same ends lie on a common one, the union of their
points. -/
theorem exists_merge {lo hi : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ} {x₂ : Fin (n₂ + 1) → ℝ}
    (h₁ : StrictMono x₁) (h₂ : StrictMono x₂) (h₁0 : x₁ 0 = lo) (h₂0 : x₂ 0 = lo)
    (h₁l : x₁ (Fin.last n₁) = hi) (h₂l : x₂ (Fin.last n₂) = hi) :
    ∃ (m : ℕ) (z : Fin (m + 1) → ℝ) (σ₁ : Fin (n₁ + 1) → Fin (m + 1))
      (σ₂ : Fin (n₂ + 1) → Fin (m + 1)), StrictMono z ∧ StrictMono σ₁ ∧ StrictMono σ₂ ∧
      (∀ i, z (σ₁ i) = x₁ i) ∧ (∀ i, z (σ₂ i) = x₂ i) ∧ σ₁ 0 = 0 ∧ σ₂ 0 = 0 ∧
      σ₁ (Fin.last n₁) = Fin.last m ∧ σ₂ (Fin.last n₂) = Fin.last m := by
  classical
  set S : Finset ℝ := univ.image x₁ ∪ univ.image x₂
  have hm₁ : ∀ i, x₁ i ∈ S := fun i => mem_union_left _ (mem_image_of_mem _ (mem_univ i))
  have hm₂ : ∀ i, x₂ i ∈ S := fun i => mem_union_right _ (mem_image_of_mem _ (mem_univ i))
  have hcard : S.card = S.card - 1 + 1 := (Nat.sub_add_cancel (card_pos.2 ⟨_, hm₁ 0⟩)).symm
  set m := S.card - 1
  set e := S.orderIsoOfFin hcard
  have hz : ∀ j, (e j : ℝ) = S.orderEmbOfFin hcard j := fun j => coe_orderIsoOfFin_apply _ _ _
  -- every point lies between `lo` and `hi`
  have hbd : ∀ y ∈ S, lo ≤ y ∧ y ≤ hi := by
    intro y hy
    rcases mem_union.1 hy with h | h <;> obtain ⟨i, -, rfl⟩ := mem_image.1 h
    · exact ⟨h₁0 ▸ h₁.monotone (Fin.zero_le i), h₁l ▸ h₁.monotone (Fin.le_last i)⟩
    · exact ⟨h₂0 ▸ h₂.monotone (Fin.zero_le i), h₂l ▸ h₂.monotone (Fin.le_last i)⟩
  have hlo : (S.orderEmbOfFin hcard ⟨0, by omega⟩ : ℝ) = lo := by
    rw [orderEmbOfFin_zero]
    exact le_antisymm (min'_le _ _ (h₁0 ▸ hm₁ 0)) (le_min' _ _ _ fun y hy => (hbd y hy).1)
  have hhi : (S.orderEmbOfFin hcard ⟨m + 1 - 1, by omega⟩ : ℝ) = hi := by
    rw [orderEmbOfFin_last hcard (by omega)]
    exact le_antisymm (max'_le _ _ _ fun y hy => (hbd y hy).2) (le_max' _ _ (h₁l ▸ hm₁ _))
  let σ₁ : Fin (n₁ + 1) → Fin (m + 1) := fun i => e.symm ⟨x₁ i, hm₁ i⟩
  let σ₂ : Fin (n₂ + 1) → Fin (m + 1) := fun i => e.symm ⟨x₂ i, hm₂ i⟩
  have hc₁ : ∀ i, S.orderEmbOfFin hcard (σ₁ i) = x₁ i := fun i => by
    rw [← hz, OrderIso.apply_symm_apply]
  have hc₂ : ∀ i, S.orderEmbOfFin hcard (σ₂ i) = x₂ i := fun i => by
    rw [← hz, OrderIso.apply_symm_apply]
  have hinj := (S.orderEmbOfFin hcard).injective
  refine ⟨m, S.orderEmbOfFin hcard, σ₁, σ₂, (S.orderEmbOfFin hcard).strictMono,
    fun a b h => e.symm.strictMono (show (⟨x₁ a, _⟩ : S) < ⟨x₁ b, _⟩ from h₁ h),
    fun a b h => e.symm.strictMono (show (⟨x₂ a, _⟩ : S) < ⟨x₂ b, _⟩ from h₂ h), hc₁, hc₂,
    hinj (by rw [hc₁, h₁0, ← hlo]; rfl), hinj (by rw [hc₂, h₂0, ← hlo]; rfl),
    hinj (by rw [hc₁, h₁l, ← hhi]; rfl), hinj (by rw [hc₂, h₂l, ← hhi]; rfl)⟩

/-- The bars of positive length, the bar that never dies among them. -/
noncomputable def positiveBars (B : Multiset (ℝ × Option ℝ)) : Multiset (ℝ × Option ℝ) :=
  B.filter fun b => b.2 ≠ some b.1

/-- **The positive bars of a list** are its bars that never die and its bars of positive length,
since every bar dies at or below its birth (`death_le_birth`). -/
theorem mem_positiveBars_iff {f : Fin (n + 1) → ℝ} {E : Finset (Fin (n + 1))}
    {x : ℝ × Option ℝ} : x ∈ positiveBars (barMultiset f E) ↔
      x ∈ barMultiset f E ∧ (x.2 = none ∨ 0 < barLength f x) := by
  unfold positiveBars
  rw [Multiset.mem_filter]
  refine and_congr_right fun hx => ?_
  obtain ⟨b, _ | d⟩ := x
  · simp
  · have := death_le_birth hx (d := d) rfl
    simp only [ne_eq, Option.some.injEq, reduceCtorEq, false_or, barLength_some, sub_pos]
    exact ⟨fun h => lt_of_le_of_ne this h, fun h => h.ne⟩

/-- Bars of length zero leave the bars of positive length as they were. -/
theorem positiveBars_add_zero {ι : Type*} (B : Multiset (ℝ × Option ℝ)) (s : Multiset ι)
    (h : ι → ℝ) : positiveBars (B + s.map fun y => (h y, some (h y))) = positiveBars B := by
  unfold positiveBars
  have h0 : (s.map fun y => (h y, some (h y))).filter (fun b => b.2 ≠ some b.1) = 0 :=
    Multiset.filter_eq_nil.2 (by simp)
  rw [Multiset.filter_add, h0, add_zero]

/-- The positive bars of a refinement are those of the coarser list. -/
theorem IsRefinement.positiveBars_eq {f : Fin (n + 1) → ℝ} {g : Fin (m + 1) → ℝ}
    {σ : Fin (n + 1) → Fin (m + 1)} (hR : IsRefinement f g σ) (cl ch : Bool) :
    positiveBars (barMultiset g (endCuts m cl ch)) = positiveBars (barMultiset f (endCuts n cl ch))
    := by
  rw [← hR.image_endCuts cl ch, hR.barMultiset_eq, positiveBars_add_zero]

/-- **S76b.** Two admissible lists of one function give the same bars of positive length. -/
theorem positiveBars_admissible {F : ℝ → ℝ} {lo hi : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ}
    {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁) (h₂ : IsAdmissible F lo hi x₂)
    (cl ch : Bool) :
    positiveBars (barMultiset (F ∘ x₁) (endCuts n₁ cl ch)) =
      positiveBars (barMultiset (F ∘ x₂) (endCuts n₂ cl ch)) := by
  obtain ⟨m, z, σ₁, σ₂, hz, hσ₁, hσ₂, hc₁, hc₂, h₁0, h₂0, h₁l, h₂l⟩ :=
    exists_merge h₁.strictMono h₂.strictMono h₁.map_zero h₂.map_zero h₁.map_last h₂.map_last
  rw [← (h₁.isRefinement hz hσ₁ hc₁ h₁0 h₁l).positiveBars_eq,
    ← (h₂.isRefinement hz hσ₂ hc₂ h₂0 h₂l).positiveBars_eq]

open Classical in
/-- **The peak barcode** of `F` on `[lo, hi]` under the cut ends: the bars of positive length of
any admissible list (S76b), or none if `F` has no admissible list. -/
noncomputable def peakBarcode (F : ℝ → ℝ) (lo hi : ℝ) (cl ch : Bool) :
    Multiset (ℝ × Option ℝ) :=
  if h : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible F lo hi x then
    positiveBars (barMultiset (F ∘ h.choose_spec.choose) (endCuts h.choose cl ch))
  else 0

/-- The peak barcode is read from any admissible list. -/
theorem peakBarcode_eq {F : ℝ → ℝ} {lo hi : ℝ} {x : Fin (n + 1) → ℝ}
    (hx : IsAdmissible F lo hi x) (cl ch : Bool) :
    peakBarcode F lo hi cl ch = positiveBars (barMultiset (F ∘ x) (endCuts n cl ch)) := by
  have h : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible F lo hi x := ⟨n, x, hx⟩
  rw [peakBarcode, dif_pos h]
  exact positiveBars_admissible h.choose_spec.choose_spec hx cl ch

end Admissible

/-! ### Witnesses -/

section Witnesses

theorem admissible_id_two : IsAdmissible (fun x : ℝ => x) 0 1 ![0, 1] where
  strictMono := Fin.strictMono_iff_lt_succ.2 fun i => by fin_cases i; simp
  map_zero := rfl
  map_last := rfl
  mono _ := Or.inl monotoneOn_id

theorem admissible_id_three : IsAdmissible (fun x : ℝ => x) 0 1 ![0, 1 / 2, 1] where
  strictMono := Fin.strictMono_iff_lt_succ.2 fun i => by
    fin_cases i
    · change (0 : ℝ) < 1 / 2; norm_num
    · change (1 / 2 : ℝ) < 1; norm_num
  map_zero := rfl
  map_last := rfl
  mono _ := Or.inl monotoneOn_id

/-- S76b on the line `x` over `[0, 1]`: the lists `(0, 1)` and `(0, 1/2, 1)` give one peak
barcode, under each choice of cut ends. -/
theorem positiveBars_id (cl ch : Bool) :
    positiveBars (barMultiset ((fun x : ℝ => x) ∘ ![0, 1]) (endCuts 1 cl ch)) =
      positiveBars (barMultiset ((fun x : ℝ => x) ∘ ![0, 1 / 2, 1]) (endCuts 2 cl ch)) :=
  positiveBars_admissible admissible_id_two admissible_id_three cl ch

/-- S76a on `(0, 10)` with `5` inserted: the hypothesis holds, so the bars gain `(5, 5)`. -/
theorem barMultiset_insert_witness (cl ch : Bool) :
    barMultiset (Fin.insertNth (insertPos (0 : Fin 1)) 5 ![(0 : ℝ), 10]) (endCuts 2 cl ch) =
      barMultiset ![(0 : ℝ), 10] (endCuts 1 cl ch) + {(5, some 5)} :=
  barMultiset_insert _ cl ch 0 (Or.inl ⟨by norm_num, by norm_num⟩)

end Witnesses

end PathPersistence
