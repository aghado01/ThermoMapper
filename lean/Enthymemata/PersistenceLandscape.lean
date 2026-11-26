import Enthymemata.PeakBarcodeStability
import Enthymemata.BARS.PooledFields

/-!
# The persistence landscape of a bar multiset and its stability (S100, D5)

Statement S100 of `issues/lean/scan-convergence-and-landscape-statements-brief.md`, after Chazal
and Michel (2021), § 5.4 and Proposition 1 of § 5.7. The concrete form of `Stability.lean`'s
`landscape_stable`, which stays as it is.

* `tent`, `kth`, `landscape`, `landscapeFinite` (S100a): the tent of a bar born at `b` and dying at
  `d` is `max(0, min(b − t, t − d))`, a bar that never dies taking the floor `c` for `d`; the
  `k`-th landscape (counted from `0`) is the `k`-th largest tent, `0` past the number of bars.
  `kth` is the order statistic, defined by its characterization: the largest value `u` with at
  least `k + 1` elements at or above it (`le_kth_iff`). The second form drops the bars that never
  die. `landscape_eq_zero`: with at most `k` bars the `k`-th landscape is `0`.
* `landscape_nonneg`, `landscape_anti`, `landscape_le` (S100b), on `kth_nonneg` and `kth_anti`.
* `kth_close`, `landscape_close`, `landscapeFinite_close` (S100c).
* `peakFloor`, the minimum on the window (`peakFloor_min`); `curveLandscape_close`,
  `curveLandscapeFinite_close` (S100d).
* `confidence_landscape`, `ensemble_landscape_close` (S100e).
* `landscape_second`, `landscape_tight`: the witnesses.
-/

open Finset

namespace PathPersistence

/-! ### S100a -/

/-- The tent of a bar at `t`: `max(0, min(b − t, t − d))`, with the floor `c` as the death of a bar
that never dies. -/
noncomputable def tent (c : ℝ) (x : ℝ × Option ℝ) (t : ℝ) : ℝ :=
  max 0 (min (x.1 - t) (t - x.2.getD c))

open Classical in
/-- The `k`-th largest value of a multiset of reals, counted from `0`, and `0` past its size: the
largest `u` of the multiset with at least `k + 1` elements at or above it. -/
noncomputable def kth (M : Multiset ℝ) (k : ℕ) : ℝ :=
  (M.toFinset.filter fun u => k + 1 ≤ M.countP (u ≤ ·)).fold max 0 id

/-- **S100a.** The `k`-th landscape of a bar multiset at `t`, with floor `c`. -/
noncomputable def landscape (B : Multiset (ℝ × Option ℝ)) (c : ℝ) (k : ℕ) (t : ℝ) : ℝ :=
  kth (B.map fun x => tent c x t) k

/-- **S100a, the source's form.** The bars that never die are dropped. -/
noncomputable def landscapeFinite (B : Multiset (ℝ × Option ℝ)) (k : ℕ) (t : ℝ) : ℝ :=
  landscape (B.filter fun x => x.2.isSome) 0 k t

theorem tent_nonneg (c : ℝ) (x : ℝ × Option ℝ) (t : ℝ) : 0 ≤ tent c x t := le_max_left _ _

theorem countP_mono {M : Multiset ℝ} {p q : ℝ → Prop} [DecidablePred p] [DecidablePred q]
    (h : ∀ x ∈ M, p x → q x) : M.countP p ≤ M.countP q := by
  induction M using Multiset.induction_on with
  | empty => simp
  | cons a s ih =>
    rw [Multiset.countP_cons, Multiset.countP_cons]
    have ih' := ih fun x hx => h x (Multiset.mem_cons_of_mem hx)
    by_cases ha : p a
    · rw [if_pos ha, if_pos (h a (Multiset.mem_cons_self a s) ha)]; omega
    · rw [if_neg ha]; split_ifs <;> omega

/-! ### S100b, order -/

theorem kth_nonneg (M : Multiset ℝ) (k : ℕ) : 0 ≤ kth M k :=
  (Finset.le_fold_max _).2 (Or.inl le_rfl)

/-- **The order statistic's characterization.** For `v > 0`, `v ≤ kth M k` exactly when at least
`k + 1` elements of `M` are at or above `v`. -/
theorem le_kth_iff (M : Multiset ℝ) (k : ℕ) {v : ℝ} (hv : 0 < v) :
    v ≤ kth M k ↔ k + 1 ≤ M.countP (v ≤ ·) := by
  classical
  unfold kth
  rw [Finset.le_fold_max]
  constructor
  · rintro (h | ⟨u, hu, hvu⟩)
    · exact absurd h (not_le.2 hv)
    · obtain ⟨-, hk⟩ := Finset.mem_filter.1 hu
      exact hk.trans (countP_mono fun x _ hux => hvu.trans hux)
  · intro hk
    right
    have hne : (M.toFinset.filter (v ≤ ·)).Nonempty := by
      by_contra hcon
      rw [Finset.not_nonempty_iff_eq_empty] at hcon
      have : M.countP (v ≤ ·) = 0 := Multiset.countP_eq_zero.2 fun x hx hvx => by
        have : x ∈ M.toFinset.filter (v ≤ ·) :=
          Finset.mem_filter.2 ⟨Multiset.mem_toFinset.2 hx, hvx⟩
        rw [hcon] at this; exact Finset.notMem_empty x this
      omega
    set u := (M.toFinset.filter (v ≤ ·)).min' hne with hu
    obtain ⟨huM, hvu⟩ := Finset.mem_filter.1 (Finset.min'_mem _ hne)
    refine ⟨u, Finset.mem_filter.2 ⟨huM, hk.trans (countP_mono fun x hx hvx =>
      Finset.min'_le _ x (Finset.mem_filter.2 ⟨Multiset.mem_toFinset.2 hx, hvx⟩))⟩, hvu⟩

/-- **S100b.** `kth M (k + 1) ≤ kth M k`. -/
theorem kth_anti (M : Multiset ℝ) (k : ℕ) : kth M (k + 1) ≤ kth M k := by
  classical
  unfold kth
  rw [Finset.fold_max_le]
  refine ⟨kth_nonneg M k, fun x hx => ?_⟩
  obtain ⟨hxM, hk⟩ := Finset.mem_filter.1 hx
  exact (Finset.le_fold_max _).2 (Or.inr ⟨x, Finset.mem_filter.2 ⟨hxM, by omega⟩, le_rfl⟩)

/-- Every element at most `a ≥ 0` bounds every order statistic. -/
theorem kth_le (M : Multiset ℝ) (k : ℕ) {a : ℝ} (ha : 0 ≤ a) (h : ∀ m ∈ M, m ≤ a) :
    kth M k ≤ a := by
  classical
  unfold kth
  rw [Finset.fold_max_le]
  exact ⟨ha, fun x hx => h x (Multiset.mem_toFinset.1 (Finset.mem_filter.1 hx).1)⟩

/-- **S100a.** Past the size of the multiset the order statistic is `0`. -/
theorem kth_eq_zero_of_card_le {M : Multiset ℝ} {k : ℕ} (h : Multiset.card M ≤ k) :
    kth M k = 0 := by
  classical
  refine le_antisymm ?_ (kth_nonneg M k)
  unfold kth
  rw [Finset.fold_max_le]
  refine ⟨le_rfl, fun x hx => absurd (Finset.mem_filter.1 hx).2 ?_⟩
  have := Multiset.countP_le_card (x ≤ ·) M
  omega

theorem landscape_nonneg (B : Multiset (ℝ × Option ℝ)) (c : ℝ) (k : ℕ) (t : ℝ) :
    0 ≤ landscape B c k t := kth_nonneg _ k

/-- **S100b.** `λ_{k+1}(t) ≤ λ_k(t)`. -/
theorem landscape_anti (B : Multiset (ℝ × Option ℝ)) (c : ℝ) (k : ℕ) (t : ℝ) :
    landscape B c (k + 1) t ≤ landscape B c k t := kth_anti _ k

/-- **S100a.** With at most `k` bars the `k`-th landscape, counted from `0`, is `0`. -/
theorem landscape_eq_zero {B : Multiset (ℝ × Option ℝ)} {k : ℕ} (h : Multiset.card B ≤ k)
    (c t : ℝ) : landscape B c k t = 0 :=
  kth_eq_zero_of_card_le (by rwa [Multiset.card_map])

/-- A tent is at most half its bar: `tent ≤ max(0, (b − d)/2)`. -/
theorem tent_le_half (c : ℝ) (x : ℝ × Option ℝ) (t : ℝ) :
    tent c x t ≤ max 0 ((x.1 - x.2.getD c) / 2) := by
  unfold tent
  refine max_le_max le_rfl ?_
  rcases le_total (x.1 - t) (t - x.2.getD c) with h | h
  · rw [min_eq_left h]; linarith
  · rw [min_eq_right h]; linarith

/-- **S100b.** Every landscape is at most half the longest bar. -/
theorem landscape_le (B : Multiset (ℝ × Option ℝ)) (c : ℝ) (k : ℕ) (t : ℝ) {L : ℝ} (hL : 0 ≤ L)
    (h : ∀ x ∈ B, x.1 - x.2.getD c ≤ 2 * L) : landscape B c k t ≤ L := by
  refine kth_le _ k hL fun m hm => ?_
  obtain ⟨x, hx, rfl⟩ := Multiset.mem_map.1 hm
  exact (tent_le_half c x t).trans (max_le hL (by linarith [h x hx]))

/-! ### S100c, stability on multisets -/

/-- One direction of the order statistics' stability. -/
theorem kth_ge_sub {M₁ M₂ N₁ N₂ : Multiset ℝ} {ε : ℝ} (hε : 0 ≤ ε)
    (hrel : Multiset.Rel (fun u u' => |u - u'| ≤ ε) M₁ N₁) (hN₂ : ∀ m ∈ N₂, m ≤ ε) (k : ℕ) :
    kth (N₁ + N₂) k - ε ≤ kth (M₁ + M₂) k := by
  classical
  by_cases hv : kth (N₁ + N₂) k - ε ≤ 0
  · exact hv.trans (kth_nonneg _ k)
  push Not at hv
  have hpos : 0 < kth (N₁ + N₂) k := by linarith
  have hcount := (le_kth_iff (N₁ + N₂) k hpos).1 le_rfl
  rw [le_kth_iff _ k hv]
  rw [Multiset.countP_add] at hcount
  have h2 : N₂.countP (kth (N₁ + N₂) k ≤ ·) = 0 :=
    Multiset.countP_eq_zero.2 fun m hm hle => by linarith [hN₂ m hm]
  have h1 : N₁.countP (kth (N₁ + N₂) k ≤ ·) ≤ M₁.countP (kth (N₁ + N₂) k - ε ≤ ·) :=
    countP_le_of_rel (Multiset.rel_flip.2 hrel) fun u' u huu hle => by
      have := (abs_le.1 huu).1; linarith
  rw [Multiset.countP_add]
  omega

/-- **The order statistics are stable.** If `M = M₁ + M₂` and `N = N₁ + N₂`, the parts `M₁` and
`N₁` matched within `ε`, and every unmatched element at most `ε`, then every order statistic moves
by at most `ε`. -/
theorem kth_close {M₁ M₂ N₁ N₂ : Multiset ℝ} {ε : ℝ} (hε : 0 ≤ ε)
    (hrel : Multiset.Rel (fun u u' => |u - u'| ≤ ε) M₁ N₁) (hM₂ : ∀ m ∈ M₂, m ≤ ε)
    (hN₂ : ∀ m ∈ N₂, m ≤ ε) (k : ℕ) : |kth (M₁ + M₂) k - kth (N₁ + N₂) k| ≤ ε := by
  have h1 := kth_ge_sub (M₂ := M₂) hε hrel hN₂ k
  have hrel' : Multiset.Rel (fun u u' => |u - u'| ≤ ε) N₁ M₁ :=
    Multiset.rel_flip.1 (hrel.mono fun a _ b _ h => (abs_sub_comm b a).trans_le h)
  have h2 := kth_ge_sub (M₂ := N₂) hε hrel' hM₂ k
  rw [abs_le]
  constructor <;> linarith

/-- Matched bars have deaths within `ε`, a bar that never dies taking its floor. -/
theorem barClose_getD {ε c c' : ℝ} {x y : ℝ × Option ℝ} (h : BarClose ε x y)
    (hc : |c - c'| ≤ ε) : |x.2.getD c - y.2.getD c'| ≤ ε := by
  obtain ⟨xb, xd⟩ := x
  obtain ⟨yb, yd⟩ := y
  obtain ⟨-, h2⟩ := h
  change Option.Rel _ xd yd at h2
  cases h2 with
  | none => simpa using hc
  | some h => simpa using h

/-- Matched bars both die or both never die. -/
theorem barClose_isSome {ε : ℝ} {x y : ℝ × Option ℝ} (h : BarClose ε x y) :
    x.2.isSome = y.2.isSome := by
  obtain ⟨xb, xd⟩ := x
  obtain ⟨yb, yd⟩ := y
  obtain ⟨-, h2⟩ := h
  change Option.Rel _ xd yd at h2
  cases h2 <;> rfl

/-- A tent moves by at most `ε` when its birth and death do. -/
theorem tent_close {ε c c' : ℝ} {x y : ℝ × Option ℝ} (hxy : BarClose ε x y) (hc : |c - c'| ≤ ε)
    (t : ℝ) : |tent c x t - tent c' y t| ≤ ε := by
  unfold tent
  have hd := barClose_getD hxy hc
  rw [max_comm 0, max_comm 0]
  refine (abs_max_sub_max_le_abs _ _ 0).trans ((abs_min_sub_min_le_max _ _ _ _).trans
    (max_le ?_ ?_))
  · rw [show x.1 - t - (y.1 - t) = x.1 - y.1 by ring]; exact hxy.1
  · rw [show t - x.2.getD c - (t - y.2.getD c') = -(x.2.getD c - y.2.getD c') by ring, abs_neg]
    exact hd

/-- A bar of length at most `2ε` has a tent at most `ε`. -/
theorem tent_le_of_short {ε c : ℝ} (hε : 0 ≤ ε) {x : ℝ × Option ℝ}
    (hx : ∃ d, x.2 = some d ∧ x.1 - d ≤ 2 * ε) (t : ℝ) : tent c x t ≤ ε := by
  obtain ⟨d, hd, hlen⟩ := hx
  refine (tent_le_half c x t).trans (max_le hε ?_)
  rw [hd, Option.getD_some]
  linarith

/-- **S100c.** If two bar multisets split as in `peakBarcode_stable`, the matched parts related by
`BarClose ε` and every unmatched bar of length at most `2ε`, and the floors differ by at most `ε`,
every landscape moves by at most `ε`. -/
theorem landscape_close {A₁ A₂ B₁ B₂ : Multiset (ℝ × Option ℝ)} {ε c c' : ℝ} (hε : 0 ≤ ε)
    (hrel : Multiset.Rel (BarClose ε) A₁ B₁)
    (hA₂ : ∀ x ∈ A₂, ∃ d, x.2 = some d ∧ x.1 - d ≤ 2 * ε)
    (hB₂ : ∀ y ∈ B₂, ∃ d, y.2 = some d ∧ y.1 - d ≤ 2 * ε) (hc : |c - c'| ≤ ε) (k : ℕ) (t : ℝ) :
    |landscape (A₁ + A₂) c k t - landscape (B₁ + B₂) c' k t| ≤ ε := by
  unfold landscape
  rw [Multiset.map_add, Multiset.map_add]
  refine kth_close hε (Multiset.rel_map.2 (hrel.mono fun x _ y _ h => tent_close h hc t)) ?_ ?_ k
  · intro m hm
    obtain ⟨x, hx, rfl⟩ := Multiset.mem_map.1 hm
    exact tent_le_of_short hε (hA₂ x hx) t
  · intro m hm
    obtain ⟨y, hy, rfl⟩ := Multiset.mem_map.1 hm
    exact tent_le_of_short hε (hB₂ y hy) t

/-- A matching that keeps the deaths keeps the filter by them. -/
theorem rel_filter_isSome {ε : ℝ} {A B : Multiset (ℝ × Option ℝ)}
    (h : Multiset.Rel (BarClose ε) A B) :
    Multiset.Rel (BarClose ε) (A.filter fun x => x.2.isSome) (B.filter fun x => x.2.isSome) := by
  induction h with
  | zero => simp
  | @cons a b as bs hab _ ih =>
    have hiff := barClose_isSome hab
    by_cases ha : a.2.isSome = true
    · have hb : b.2.isSome = true := hiff.symm.trans ha
      rw [Multiset.filter_cons_of_pos (p := fun x : ℝ × Option ℝ => x.2.isSome) _ ha,
        Multiset.filter_cons_of_pos (p := fun x : ℝ × Option ℝ => x.2.isSome) _ hb]
      exact Multiset.Rel.cons hab ih
    · have hb : ¬b.2.isSome = true := fun h => ha (hiff.trans h)
      rw [Multiset.filter_cons_of_neg (p := fun x : ℝ × Option ℝ => x.2.isSome) _ ha,
        Multiset.filter_cons_of_neg (p := fun x : ℝ × Option ℝ => x.2.isSome) _ hb]
      exact ih

/-- **S100c, the source's form.** The same bound for the landscape without the bars that never
die, with no floor. -/
theorem landscapeFinite_close {A₁ A₂ B₁ B₂ : Multiset (ℝ × Option ℝ)} {ε : ℝ} (hε : 0 ≤ ε)
    (hrel : Multiset.Rel (BarClose ε) A₁ B₁)
    (hA₂ : ∀ x ∈ A₂, ∃ d, x.2 = some d ∧ x.1 - d ≤ 2 * ε)
    (hB₂ : ∀ y ∈ B₂, ∃ d, y.2 = some d ∧ y.1 - d ≤ 2 * ε) (k : ℕ) (t : ℝ) :
    |landscapeFinite (A₁ + A₂) k t - landscapeFinite (B₁ + B₂) k t| ≤ ε := by
  unfold landscapeFinite
  rw [Multiset.filter_add, Multiset.filter_add]
  exact landscape_close hε (rel_filter_isSome hrel)
    (fun x hx => hA₂ x (Multiset.mem_of_mem_filter hx))
    (fun y hy => hB₂ y (Multiset.mem_of_mem_filter hy)) (by simpa using hε) k t

/-! ### S100d, on curves -/

section Curves

variable {n m : ℕ} {f : Fin (n + 1) → ℝ} {g : Fin (m + 1) → ℝ} {σ : Fin (n + 1) → Fin (m + 1)}

/-- A refinement keeps the minimum. -/
theorem IsRefinement.inf'_eq (hR : IsRefinement f g σ) :
    univ.inf' univ_nonempty g = univ.inf' univ_nonempty f := by
  apply le_antisymm
  · exact le_inf' _ _ fun x _ => by rw [← hR.comp x]; exact inf'_le g (mem_univ _)
  · refine le_inf' _ _ fun z _ => ?_
    rcases hR.cover z with ⟨x, rfl⟩ | ⟨i, h1, h2⟩
    · rw [hR.comp]; exact inf'_le f (mem_univ x)
    · exact (le_min (inf'_le f (mem_univ _)) (inf'_le f (mem_univ _))).trans
        (hR.min_le h1.le h2.le)

end Curves

open Classical in
/-- The minimum of a function on `[lo, hi]`, read from any admissible list (`peakFloor_eq`,
`peakFloor_min`). -/
noncomputable def peakFloor (F : ℝ → ℝ) (lo hi : ℝ) : ℝ :=
  if h : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible F lo hi x then
    univ.inf' univ_nonempty (F ∘ h.choose_spec.choose)
  else 0

theorem peakFloor_eq {F : ℝ → ℝ} {lo hi : ℝ} {n : ℕ} {x : Fin (n + 1) → ℝ}
    (hx : IsAdmissible F lo hi x) : peakFloor F lo hi = univ.inf' univ_nonempty (F ∘ x) := by
  have h : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible F lo hi x := ⟨n, x, hx⟩
  rw [peakFloor, dif_pos h]
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, -⟩ := exists_common_list h.choose_spec.choose_spec hx
  rw [← hR₁.inf'_eq, hR₂.inf'_eq]

/-- On an admissible list, every value on the window is at least the least value at the list. -/
theorem inf'_le_of_admissible {F : ℝ → ℝ} {lo hi : ℝ} {n : ℕ} {x : Fin (n + 1) → ℝ}
    (hx : IsAdmissible F lo hi x) {z : ℝ} (hz : z ∈ Set.Icc lo hi) :
    univ.inf' univ_nonempty (F ∘ x) ≤ F z := by
  classical
  have hS : (univ.filter fun j : Fin (n + 1) => x j ≤ z).Nonempty :=
    ⟨0, mem_filter.2 ⟨mem_univ _, by rw [hx.map_zero]; exact hz.1⟩⟩
  set j := (univ.filter fun j : Fin (n + 1) => x j ≤ z).max' hS with hjdef
  have hj : x j ≤ z := (mem_filter.1 (max'_mem _ hS)).2
  by_cases hjl : j = Fin.last n
  · have : z = x j := le_antisymm (by rw [hjl, hx.map_last]; exact hz.2) hj
    rw [this]
    exact inf'_le (F ∘ x) (mem_univ j)
  obtain ⟨i, hi⟩ : ∃ i : Fin n, i.castSucc = j := ⟨j.castPred hjl, Fin.castSucc_castPred j hjl⟩
  have hj' : x i.castSucc ≤ z := by rw [hi]; exact hj
  have hlt : z < x i.succ := by
    by_contra hle
    push Not at hle
    have : i.succ ≤ j := le_max' _ i.succ (mem_filter.2 ⟨mem_univ _, hle⟩)
    rw [← hi] at this
    exact absurd this (not_le.2 Fin.castSucc_lt_succ)
  have hmem : z ∈ Set.Icc (x i.castSucc) (x i.succ) := ⟨hj', hlt.le⟩
  have hl : x i.castSucc ∈ Set.Icc (x i.castSucc) (x i.succ) := ⟨le_rfl, hj'.trans hlt.le⟩
  have hr : x i.succ ∈ Set.Icc (x i.castSucc) (x i.succ) := ⟨hj'.trans hlt.le, le_rfl⟩
  rcases hx.mono i with hm | ha
  · exact (inf'_le (F ∘ x) (mem_univ i.castSucc)).trans (hm hl hmem hj')
  · exact (inf'_le (F ∘ x) (mem_univ i.succ)).trans (ha hmem hr hlt.le)

/-- **`peakFloor` is the minimum on the window:** at most every value there, and attained. -/
theorem peakFloor_min {F : ℝ → ℝ} {lo hi : ℝ} {n : ℕ} {x : Fin (n + 1) → ℝ}
    (hx : IsAdmissible F lo hi x) :
    (∀ z ∈ Set.Icc lo hi, peakFloor F lo hi ≤ F z) ∧
      ∃ z ∈ Set.Icc lo hi, F z = peakFloor F lo hi := by
  rw [peakFloor_eq hx]
  refine ⟨fun z hz => inf'_le_of_admissible hx hz, ?_⟩
  obtain ⟨i, -, hi⟩ := exists_mem_eq_inf' univ_nonempty (F ∘ x)
  refine ⟨x i, ⟨?_, ?_⟩, hi.symm⟩
  · rw [← hx.map_zero]; exact hx.strictMono.monotone (Fin.zero_le i)
  · rw [← hx.map_last]; exact hx.strictMono.monotone (Fin.le_last i)

/-- The minima of two curves within `ε` on the window differ by at most `ε`. -/
theorem peakFloor_close {F H : ℝ → ℝ} {lo hi ε : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ}
    {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁) (h₂ : IsAdmissible H lo hi x₂)
    (hε : ∀ z ∈ Set.Icc lo hi, |F z - H z| ≤ ε) :
    |peakFloor F lo hi - peakFloor H lo hi| ≤ ε := by
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, hzI⟩ := exists_common_list h₁ h₂
  rw [peakFloor_eq h₁, peakFloor_eq h₂, ← hR₁.inf'_eq, ← hR₂.inf'_eq]
  have e1 : ∀ i, (F ∘ z) i ≤ (H ∘ z) i + ε := fun i => by
    have := (abs_le.1 (hε _ (hzI i))).2
    simp only [Function.comp_apply]
    linarith
  have e2 : ∀ i, (H ∘ z) i ≤ (F ∘ z) i + ε := fun i => by
    have := (abs_le.1 (hε _ (hzI i))).1
    simp only [Function.comp_apply]
    linarith
  have := inf'_le_of_le_add e1
  have := inf'_le_of_le_add e2
  rw [abs_le]
  constructor <;> linarith

theorem window_lo {F : ℝ → ℝ} {lo hi : ℝ} {n : ℕ} {x : Fin (n + 1) → ℝ}
    (hx : IsAdmissible F lo hi x) : lo ∈ Set.Icc lo hi := by
  have := hx.strictMono.monotone (Fin.zero_le (Fin.last n))
  rw [hx.map_zero, hx.map_last] at this
  exact ⟨le_rfl, this⟩

/-- The landscape of a function on `[lo, hi]`: of its peak barcode, with its minimum as the
floor. -/
noncomputable def curveLandscape (F : ℝ → ℝ) (lo hi : ℝ) (cl ch : Bool) (k : ℕ) (t : ℝ) : ℝ :=
  landscape (peakBarcode F lo hi cl ch) (peakFloor F lo hi) k t

/-- **S100d.** Two admissible curves within `ε` on the window have landscapes within `ε`. -/
theorem curveLandscape_close {F H : ℝ → ℝ} {lo hi ε : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ}
    {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁) (h₂ : IsAdmissible H lo hi x₂)
    (hε : ∀ z ∈ Set.Icc lo hi, |F z - H z| ≤ ε) (cl ch : Bool) (k : ℕ) (t : ℝ) :
    |curveLandscape F lo hi cl ch k t - curveLandscape H lo hi cl ch k t| ≤ ε := by
  obtain ⟨A₁, A₂, B₁, B₂, hA, hB, hR, hA₂, hB₂⟩ := peakBarcode_stable h₁ h₂ hε cl ch
  have hε0 : 0 ≤ ε := (abs_nonneg _).trans (hε _ (window_lo h₁))
  unfold curveLandscape
  rw [hA, hB]
  exact landscape_close hε0 hR hA₂ hB₂ (peakFloor_close h₁ h₂ hε) k t

/-- **S100d, the source's form.** Likewise without the bars that never die. -/
theorem curveLandscapeFinite_close {F H : ℝ → ℝ} {lo hi ε : ℝ} {n₁ n₂ : ℕ}
    {x₁ : Fin (n₁ + 1) → ℝ} {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁)
    (h₂ : IsAdmissible H lo hi x₂) (hε : ∀ z ∈ Set.Icc lo hi, |F z - H z| ≤ ε) (cl ch : Bool)
    (k : ℕ) (t : ℝ) :
    |landscapeFinite (peakBarcode F lo hi cl ch) k t -
      landscapeFinite (peakBarcode H lo hi cl ch) k t| ≤ ε := by
  obtain ⟨A₁, A₂, B₁, B₂, hA, hB, hR, hA₂, hB₂⟩ := peakBarcode_stable h₁ h₂ hε cl ch
  have hε0 : 0 ≤ ε := (abs_nonneg _).trans (hε _ (window_lo h₁))
  rw [hA, hB]
  exact landscapeFinite_close hε0 hR hA₂ hB₂ k t

/-! ### S100e, confidence and averaging -/

/-- **S100e, confidence.** On S80's band event the draw's landscape is within `ε` of the
reference's, so that holds with probability at least `1 − α`. -/
theorem confidence_landscape {Ω : Type*} [MeasurableSpace Ω] (μ : MeasureTheory.Measure Ω)
    {F : Ω → ℝ → ℝ} {Fh : ℝ → ℝ} {lo hi ε α : ℝ} (cl ch : Bool)
    (hF : ∀ ω, ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible (F ω) lo hi x)
    (hFh : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible Fh lo hi x)
    (hband : ENNReal.ofReal (1 - α) ≤ μ {ω | ∀ z ∈ Set.Icc lo hi, |F ω z - Fh z| ≤ ε}) :
    ENNReal.ofReal (1 - α) ≤ μ {ω | ∀ k t,
      |curveLandscape (F ω) lo hi cl ch k t - curveLandscape Fh lo hi cl ch k t| ≤ ε} := by
  refine hband.trans (MeasureTheory.measure_mono fun ω hω k t => ?_)
  obtain ⟨n₁, x₁, h₁⟩ := hF ω
  obtain ⟨n₂, x₂, h₂⟩ := hFh
  exact curveLandscape_close h₁ h₂ hω cl ch k t

/-- **S100e, averaging.** On a finite weighted ensemble whose draws all lie within `ε` of the
reference on the window, the weighted mean landscape is within `ε` of the reference's. -/
theorem ensemble_landscape_close {M : ℕ} (E : BARS.Ensemble M) {F : Fin M → ℝ → ℝ}
    {Fh : ℝ → ℝ} {lo hi ε : ℝ} (cl ch : Bool)
    (hF : ∀ i, ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible (F i) lo hi x)
    (hFh : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible Fh lo hi x)
    (hε : ∀ i, ∀ z ∈ Set.Icc lo hi, |F i z - Fh z| ≤ ε) (k : ℕ) (t : ℝ) :
    |∑ i, E.w i * curveLandscape (F i) lo hi cl ch k t - curveLandscape Fh lo hi cl ch k t| ≤
      ε := by
  have hclose : ∀ i, |curveLandscape (F i) lo hi cl ch k t - curveLandscape Fh lo hi cl ch k t|
      ≤ ε := fun i => by
    obtain ⟨n₁, x₁, h₁⟩ := hF i
    obtain ⟨n₂, x₂, h₂⟩ := hFh
    exact curveLandscape_close h₁ h₂ (hε i) cl ch k t
  have hsplit : ∑ i, E.w i * curveLandscape (F i) lo hi cl ch k t -
      curveLandscape Fh lo hi cl ch k t = ∑ i, E.w i * (curveLandscape (F i) lo hi cl ch k t -
        curveLandscape Fh lo hi cl ch k t) := by
    simp_rw [mul_sub]
    rw [sum_sub_distrib, ← sum_mul, E.w_sum, one_mul]
  rw [hsplit]
  calc |∑ i, E.w i * (curveLandscape (F i) lo hi cl ch k t - curveLandscape Fh lo hi cl ch k t)|
      ≤ ∑ i, E.w i * |curveLandscape (F i) lo hi cl ch k t - curveLandscape Fh lo hi cl ch k t| :=
        (abs_sum_le_sum_abs _ _).trans (le_of_eq (sum_congr rfl fun i _ => by
          rw [abs_mul, abs_of_nonneg (E.w_nonneg i)]))
    _ ≤ ∑ i, E.w i * ε := sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hclose i) (E.w_nonneg i)
    _ = ε := by rw [← sum_mul, E.w_sum, one_mul]

/-! ### The witnesses -/

/-- **S100's witness, a second landscape that is not zero.** The bars `(2, 0)` and `(3, 1)` have
tents `½` and `½` at `t = 3/2`, so both their first and their second landscapes are `½` there. -/
theorem landscape_second :
    landscape {(2, some 0), (3, some 1)} 0 0 (3 / 2) = 1 / 2 ∧
      landscape {(2, some 0), (3, some 1)} 0 1 (3 / 2) = 1 / 2 := by
  have htents : ({(2, some 0), (3, some 1)} : Multiset (ℝ × Option ℝ)).map
      (fun x => tent 0 x (3 / 2)) = {1 / 2, 1 / 2} := by
    simp [tent]; norm_num
  have hle : ∀ k, kth {1 / 2, 1 / 2} k ≤ 1 / 2 := fun k =>
    kth_le _ k (by norm_num) fun m hm => by simp at hm; linarith
  have hge : ∀ k, k ≤ 1 → (1 : ℝ) / 2 ≤ kth {1 / 2, 1 / 2} k := fun k hk => by
    rw [le_kth_iff _ k (by norm_num), Multiset.countP_eq_card.2 fun x hx => by
      simp at hx; linarith]
    simp only [Multiset.insert_eq_cons, Multiset.card_cons, Multiset.card_singleton]
    omega
  unfold landscape
  rw [htents]
  exact ⟨le_antisymm (hle 0) (hge 0 (by norm_num)), le_antisymm (hle 1) (hge 1 le_rfl)⟩

/-- **S100c is tight.** One bar of length `2ε` against no bar: the hypotheses of
`landscape_close` hold, with everything unmatched, and the landscapes differ by exactly `ε` at the
bar's midpoint. -/
theorem landscape_tight {ε : ℝ} (hε : 0 < ε) :
    (∀ x ∈ ({(2 * ε, some 0)} : Multiset (ℝ × Option ℝ)), ∃ d, x.2 = some d ∧ x.1 - d ≤ 2 * ε) ∧
      landscape {(2 * ε, some 0)} 0 0 ε - landscape 0 0 0 ε = ε := by
  refine ⟨fun x hx => ⟨0, by rw [Multiset.mem_singleton.1 hx], by
    rw [Multiset.mem_singleton.1 hx]; simp⟩, ?_⟩
  have h1 : landscape {(2 * ε, some 0)} 0 0 ε = ε := by
    unfold landscape
    have ht : ({(2 * ε, some 0)} : Multiset (ℝ × Option ℝ)).map (fun x => tent 0 x ε) = {ε} := by
      simp only [Multiset.map_singleton, tent, Option.getD_some]
      rw [show 2 * ε - ε = ε by ring, sub_zero, min_self, max_eq_right hε.le]
    rw [ht]
    refine le_antisymm (kth_le _ 0 hε.le fun m hm => by simp at hm; linarith) ?_
    rw [le_kth_iff _ 0 hε, Multiset.countP_eq_card.2 fun x hx => by simp at hx; linarith]
    simp
  have h0 : landscape 0 0 0 ε = 0 := by
    unfold landscape
    exact le_antisymm (kth_le _ 0 le_rfl fun m hm => by simp at hm) (kth_nonneg _ 0)
  rw [h1, h0, sub_zero]

end PathPersistence
