import Enthymemata.BarRefinement
import Enthymemata.BarStability
import Enthymemata.Spline.FeatureCounts
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.MeasureTheory.Measure.MeasureSpace

/-!
# Stability of a curve's peak barcode, the gated count, and the confidence statement (S78 to S80)

Statements S78 to S80 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, on
the bar multiset (`BarMultiset.lean`), its refinement (`BarRefinement.lean`) and its stability on
lists (`BarStability.lean`). No stability module is imported.

* Lists: `barCount_sandwich` (S79a), `barCount_relative` (S79b) and `barCount_locally_constant`
  (S79c) for lists of one length within `ε`, every gate, zero lengths counted.
* Curves: `peakBarcode_stable` (S78), the matching of two curves' peak barcodes;
  `peakCount_sandwich` (S79a), `peakCount_relative` (S79b) and `peakCount_locally_constant`
  (S79c) for curves with admissible lists within `ε` on the window, with the lower gate positive;
  `exists_admissible`: a continuous curve of the carrier has an admissible list, flat pieces
  included.
* `confidence_peakCount`, `confidence_peakMatching` (S80): mass on a band of width `ε` around a
  curve is mass on the sandwich and on the matching.
-/

open Finset

namespace PathPersistence

variable {n : ℕ}

/-! ### Ranges and lengths under perturbation -/

theorem sup'_le_of_le_add {f h : Fin (n + 1) → ℝ} {ε : ℝ} (hfh : ∀ i, f i ≤ h i + ε) :
    univ.sup' univ_nonempty f ≤ univ.sup' univ_nonempty h + ε :=
  sup'_le _ _ fun i _ => (hfh i).trans (by linarith [le_sup' h (mem_univ i)])

theorem inf'_le_of_le_add {f h : Fin (n + 1) → ℝ} {ε : ℝ} (hfh : ∀ i, f i ≤ h i + ε) :
    univ.inf' univ_nonempty f ≤ univ.inf' univ_nonempty h + ε := by
  obtain ⟨i, -, hi⟩ := exists_mem_eq_inf' univ_nonempty h
  rw [hi]
  exact (inf'_le _ (mem_univ i)).trans (hfh i)

/-- The ranges of two lists within `ε` differ by at most `2ε`. -/
theorem range_close {f h : Fin (n + 1) → ℝ} {ε : ℝ} (hε : ∀ i, |f i - h i| ≤ ε) :
    |PathPersistence.range f - PathPersistence.range h| ≤ 2 * ε := by
  have h1 : ∀ i, f i ≤ h i + ε := fun i => by linarith [(abs_le.1 (hε i)).2]
  have h2 : ∀ i, h i ≤ f i + ε := fun i => by linarith [(abs_le.1 (hε i)).1]
  unfold PathPersistence.range
  have := sup'_le_of_le_add h1
  have := sup'_le_of_le_add h2
  have := inf'_le_of_le_add h1
  have := inf'_le_of_le_add h2
  rw [abs_le]
  constructor <;> linarith

/-- Bars within `ε` have lengths within `2ε`, the bar that never dies taking the ranges. -/
theorem barLength_close {f h : Fin (n + 1) → ℝ} {ε : ℝ} {x y : ℝ × Option ℝ}
    (hxy : BarClose ε x y) (hr : |PathPersistence.range f - PathPersistence.range h| ≤ 2 * ε) :
    |barLength f x - barLength h y| ≤ 2 * ε := by
  obtain ⟨xb, xd⟩ := x
  obtain ⟨yb, yd⟩ := y
  simp only [BarClose] at hxy
  obtain ⟨h1, h2⟩ := hxy
  cases h2 with
  | none => exact hr
  | some h2 =>
    rw [barLength_some, barLength_some]
    rw [abs_le] at h1 h2 ⊢
    constructor <;> linarith

/-- A matching carries a count to a count. -/
theorem countP_le_of_rel {α β : Type*} {r : α → β → Prop} {p : α → Prop} {q : β → Prop}
    [DecidablePred p] [DecidablePred q] {A : Multiset α} {B : Multiset β}
    (h : Multiset.Rel r A B) (hpq : ∀ x y, r x y → p x → q y) : A.countP p ≤ B.countP q := by
  induction h with
  | zero => simp
  | @cons a b as bs hab _ ih =>
    rw [Multiset.countP_cons, Multiset.countP_cons]
    by_cases ha : p a
    · rw [if_pos ha, if_pos (hpq a b hab ha)]
      omega
    · rw [if_neg ha]
      split_ifs <;> omega

/-- A larger gate counts fewer bars. -/
theorem barCount_anti (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1))) {g g' : ℝ} (h : g ≤ g') :
    barCount f E g' ≤ barCount f E g := by
  unfold barCount
  exact countP_le_of_rel (Multiset.rel_refl_of_refl_on (r := (· = ·)) fun _ _ => rfl)
    fun x y hxy hx => hxy ▸ h.trans hx

/-! ### S79 on lists -/

/-- **S79a on lists.** For lists of one length within `ε`, at every gate `g`:
`N(f; g + 2ε) ≤ N(h; g) ≤ N(f; g − 2ε)`, bars of length zero counted. -/
theorem barCount_sandwich (E : Finset (Fin (n + 1))) {f h : Fin (n + 1) → ℝ} {ε : ℝ}
    (hε : ∀ i, |f i - h i| ≤ ε) (g : ℝ) :
    barCount f E (g + 2 * ε) ≤ barCount h E g ∧ barCount h E g ≤ barCount f E (g - 2 * ε) := by
  have hrel := barMultiset_stable E hε
  have hr := range_close hε
  constructor
  · unfold barCount
    exact countP_le_of_rel hrel fun x y hxy hx => by
      have := barLength_close hxy hr
      rw [abs_le] at this
      linarith
  · unfold barCount
    exact countP_le_of_rel (Multiset.rel_flip.2 hrel) fun y x hxy hy => by
      have := barLength_close hxy hr
      rw [abs_le] at this
      linarith

/-- **S79b on lists.** At the relative gate `θ ≥ 0`:
`N(f; θ·range f + 2ε(1 + θ)) ≤ N(h; θ·range h) ≤ N(f; θ·range f − 2ε(1 + θ))`. -/
theorem barCount_relative (E : Finset (Fin (n + 1))) {f h : Fin (n + 1) → ℝ} {ε θ : ℝ}
    (hε : ∀ i, |f i - h i| ≤ ε) (hθ : 0 ≤ θ) :
    barCount f E (θ * PathPersistence.range f + 2 * ε * (1 + θ)) ≤
        barCount h E (θ * PathPersistence.range h) ∧
      barCount h E (θ * PathPersistence.range h) ≤
        barCount f E (θ * PathPersistence.range f - 2 * ε * (1 + θ)) := by
  have hr := abs_le.1 (range_close hε)
  have h1 : θ * PathPersistence.range h ≤ θ * PathPersistence.range f + 2 * ε * θ := by
    nlinarith [hr.1]
  have h2 : θ * PathPersistence.range f - 2 * ε * θ ≤ θ * PathPersistence.range h := by
    nlinarith [hr.2]
  constructor
  · exact (barCount_anti f E (by nlinarith)).trans (barCount_sandwich E hε _).1
  · exact (barCount_sandwich E hε _).2.trans (barCount_anti f E (by nlinarith))

/-- **S79c on lists.** If no bar of `f` has its length within `2ε(1 + θ)` of `θ·range f`, every
list within `ε` of `f` has the gated count of `f`. -/
theorem barCount_locally_constant (E : Finset (Fin (n + 1))) {f h : Fin (n + 1) → ℝ} {ε θ : ℝ}
    (hε : ∀ i, |f i - h i| ≤ ε) (hθ : 0 ≤ θ)
    (hgap : ∀ x ∈ barMultiset f E,
      2 * ε * (1 + θ) < |barLength f x - θ * PathPersistence.range f|) :
    barCount h E (θ * PathPersistence.range h) = barCount f E (θ * PathPersistence.range f) := by
  classical
  have hcount : ∀ t, θ * PathPersistence.range f - 2 * ε * (1 + θ) ≤ t →
      t ≤ θ * PathPersistence.range f + 2 * ε * (1 + θ) →
      barCount f E t = barCount f E (θ * PathPersistence.range f) := by
    intro t ht1 ht2
    unfold barCount
    refine Multiset.countP_congr rfl fun x hx => ?_
    rcases lt_abs.1 (hgap x hx) with h | h
    · exact propext ⟨fun _ => by linarith, fun _ => by linarith⟩
    · exact propext ⟨fun h' => by linarith, fun h' => by linarith⟩
  obtain ⟨h1, h2⟩ := barCount_relative E hε hθ
  have hε0 : 0 ≤ ε := (abs_nonneg _).trans (hε 0)
  have hδ : 0 ≤ 2 * ε * (1 + θ) := mul_nonneg (mul_nonneg (by norm_num) hε0) (by linarith)
  have e1 := hcount _ (by linarith) le_rfl
  have e2 := hcount _ le_rfl (by linarith)
  omega

/-! ### Refinements keep the range -/

section RefineRange

variable {m : ℕ} {f : Fin (n + 1) → ℝ} {g : Fin (m + 1) → ℝ} {σ : Fin (n + 1) → Fin (m + 1)}

/-- Between consecutive points, the finer list lies below the higher of their two values. -/
theorem IsRefinement.le_max (hR : IsRefinement f g σ) {i : Fin n} {z : Fin (m + 1)}
    (h1 : σ i.castSucc ≤ z) (h2 : z ≤ σ i.succ) : g z ≤ max (f i.castSucc) (f i.succ) := by
  have hl : σ i.castSucc ∈ Set.Icc (σ i.castSucc) (σ i.succ) :=
    ⟨le_rfl, hR.strictMono.monotone (Fin.castSucc_le_succ i)⟩
  have hr : σ i.succ ∈ Set.Icc (σ i.castSucc) (σ i.succ) :=
    ⟨hR.strictMono.monotone (Fin.castSucc_le_succ i), le_rfl⟩
  rcases hR.mono i with hm | hm
  · have := hm ⟨h1, h2⟩ hr h2
    rw [hR.comp] at this
    exact this.trans (le_max_right _ _)
  · have := hm hl ⟨h1, h2⟩ h1
    rw [hR.comp] at this
    exact this.trans (le_max_left _ _)

/-- **A refinement keeps the range.** -/
theorem IsRefinement.range_eq (hR : IsRefinement f g σ) :
    PathPersistence.range g = PathPersistence.range f := by
  have hsup : univ.sup' univ_nonempty g = univ.sup' univ_nonempty f := by
    apply le_antisymm
    · refine sup'_le _ _ fun z _ => ?_
      rcases hR.cover z with ⟨x, rfl⟩ | ⟨i, h1, h2⟩
      · rw [hR.comp]; exact le_sup' f (mem_univ x)
      · exact (hR.le_max h1.le h2.le).trans
          (max_le (le_sup' f (mem_univ _)) (le_sup' f (mem_univ _)))
    · exact sup'_le _ _ fun x _ => by rw [← hR.comp x]; exact le_sup' g (mem_univ _)
  have hinf : univ.inf' univ_nonempty g = univ.inf' univ_nonempty f := by
    apply le_antisymm
    · exact le_inf' _ _ fun x _ => by rw [← hR.comp x]; exact inf'_le g (mem_univ _)
    · refine le_inf' _ _ fun z _ => ?_
      rcases hR.cover z with ⟨x, rfl⟩ | ⟨i, h1, h2⟩
      · rw [hR.comp]; exact inf'_le f (mem_univ x)
      · exact (le_min (inf'_le f (mem_univ _)) (inf'_le f (mem_univ _))).trans
          (hR.min_le h1.le h2.le)
  unfold PathPersistence.range
  rw [hsup, hinf]

/-- A bar's length depends on the list only through its range. -/
theorem barLength_congr {f' : Fin (m + 1) → ℝ}
    (h : PathPersistence.range f' = PathPersistence.range f) : barLength f' = barLength f := by
  funext x
  unfold barLength
  rw [h]

end RefineRange

/-! ### Two curves on one list -/

/-- Two admissible lists, of two functions on one window, lie on a common list. -/
theorem exists_common_list {F H : ℝ → ℝ} {lo hi : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ}
    {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁) (h₂ : IsAdmissible H lo hi x₂) :
    ∃ (m : ℕ) (z : Fin (m + 1) → ℝ) (σ₁ : Fin (n₁ + 1) → Fin (m + 1))
      (σ₂ : Fin (n₂ + 1) → Fin (m + 1)), IsRefinement (F ∘ x₁) (F ∘ z) σ₁ ∧
      IsRefinement (H ∘ x₂) (H ∘ z) σ₂ ∧ ∀ i, z i ∈ Set.Icc lo hi := by
  obtain ⟨m, z, σ₁, σ₂, hz, hσ₁, hσ₂, hc₁, hc₂, h₁0, h₂0, h₁l, h₂l⟩ :=
    exists_merge h₁.strictMono h₂.strictMono h₁.map_zero h₂.map_zero h₁.map_last h₂.map_last
  refine ⟨m, z, σ₁, σ₂, h₁.isRefinement hz hσ₁ hc₁ h₁0 h₁l, h₂.isRefinement hz hσ₂ hc₂ h₂0 h₂l,
    fun i => ⟨?_, ?_⟩⟩
  · rw [← h₁.map_zero, ← hc₁, h₁0]; exact hz.monotone (Fin.zero_le i)
  · rw [← h₁.map_last, ← hc₁, h₁l]; exact hz.monotone (Fin.le_last i)

/-! ### The peak count of a curve -/

open Classical in
/-- **The peak count** `N_E(F; g)` of a function on `[lo, hi]`: the bars of positive length of
its peak barcode with length at least `g`, the bar that never dies having the range as its length,
read from any admissible list (`peakCount_eq`), or `0` without one. -/
noncomputable def peakCount (F : ℝ → ℝ) (lo hi : ℝ) (cl ch : Bool) (g : ℝ) : ℕ :=
  if h : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible F lo hi x then
    (positiveBars (barMultiset (F ∘ h.choose_spec.choose) (endCuts h.choose cl ch))).countP
      fun b => g ≤ barLength (F ∘ h.choose_spec.choose) b
  else 0

open Classical in
/-- The range of a function on `[lo, hi]`, read from any admissible list (`peakRange_eq`). -/
noncomputable def peakRange (F : ℝ → ℝ) (lo hi : ℝ) : ℝ :=
  if h : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible F lo hi x then
    PathPersistence.range (F ∘ h.choose_spec.choose)
  else 0

/-- The count through a refinement. -/
theorem IsRefinement.positiveCount_eq {m : ℕ} {f : Fin (n + 1) → ℝ} {g' : Fin (m + 1) → ℝ}
    {σ : Fin (n + 1) → Fin (m + 1)} (hR : IsRefinement f g' σ) (cl ch : Bool) (t : ℝ) :
    (positiveBars (barMultiset g' (endCuts m cl ch))).countP (fun b => t ≤ barLength g' b) =
      (positiveBars (barMultiset f (endCuts n cl ch))).countP (fun b => t ≤ barLength f b) := by
  rw [hR.positiveBars_eq, barLength_congr hR.range_eq]

/-- Two admissible lists of one function give one count. -/
theorem positiveCount_admissible {F : ℝ → ℝ} {lo hi : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ}
    {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁) (h₂ : IsAdmissible F lo hi x₂)
    (cl ch : Bool) (t : ℝ) :
    (positiveBars (barMultiset (F ∘ x₁) (endCuts n₁ cl ch))).countP
        (fun b => t ≤ barLength (F ∘ x₁) b) =
      (positiveBars (barMultiset (F ∘ x₂) (endCuts n₂ cl ch))).countP
        (fun b => t ≤ barLength (F ∘ x₂) b) := by
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, -⟩ := exists_common_list h₁ h₂
  rw [← hR₁.positiveCount_eq, ← hR₂.positiveCount_eq]

theorem peakCount_eq {F : ℝ → ℝ} {lo hi : ℝ} {x : Fin (n + 1) → ℝ} (hx : IsAdmissible F lo hi x)
    (cl ch : Bool) (t : ℝ) : peakCount F lo hi cl ch t =
      (positiveBars (barMultiset (F ∘ x) (endCuts n cl ch))).countP
        (fun b => t ≤ barLength (F ∘ x) b) := by
  have h : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible F lo hi x := ⟨n, x, hx⟩
  rw [peakCount, dif_pos h]
  exact positiveCount_admissible h.choose_spec.choose_spec hx cl ch t

theorem peakRange_eq {F : ℝ → ℝ} {lo hi : ℝ} {x : Fin (n + 1) → ℝ}
    (hx : IsAdmissible F lo hi x) : peakRange F lo hi = PathPersistence.range (F ∘ x) := by
  have h : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible F lo hi x := ⟨n, x, hx⟩
  rw [peakRange, dif_pos h]
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, -⟩ := exists_common_list h.choose_spec.choose_spec hx
  rw [← hR₁.range_eq, hR₂.range_eq]

/-- At a positive gate the bars of length zero do not count. -/
theorem countP_positiveBars (f : Fin (n + 1) → ℝ) (B : Multiset (ℝ × Option ℝ)) {t : ℝ}
    (ht : 0 < t) : (positiveBars B).countP (fun x => t ≤ barLength f x) =
      B.countP (fun x => t ≤ barLength f x) := by
  classical
  unfold positiveBars
  rw [Multiset.countP_filter]
  refine Multiset.countP_congr rfl fun x _ => propext ⟨fun h => h.1, fun h => ⟨h, fun hx => ?_⟩⟩
  obtain ⟨b, d⟩ := x
  simp only at hx
  subst hx
  rw [barLength_some, sub_self] at h
  linarith

/-- The curve's count at a positive gate is the list count on any refinement of an admissible
list. -/
theorem IsRefinement.peakCount_eq_barCount {m : ℕ} {F : ℝ → ℝ} {lo hi : ℝ}
    {x : Fin (n + 1) → ℝ} {z : Fin (m + 1) → ℝ} {σ : Fin (n + 1) → Fin (m + 1)}
    (hx : IsAdmissible F lo hi x) (hR : IsRefinement (F ∘ x) (F ∘ z) σ) (cl ch : Bool) {t : ℝ}
    (ht : 0 < t) : peakCount F lo hi cl ch t = barCount (F ∘ z) (endCuts m cl ch) t := by
  rw [peakCount_eq hx, ← hR.positiveCount_eq, countP_positiveBars _ _ ht, barCount]

/-! ### S78 -/

/-- A matching splits along two predicates: the matched pairs in both, and the elements of each
side matched outside the other. -/
theorem rel_split {α β : Type*} {r : α → β → Prop} {p : α → Prop} {q : β → Prop}
    [DecidablePred p] [DecidablePred q] {A : Multiset α} {B : Multiset β}
    (h : Multiset.Rel r A B) :
    ∃ A₁ A₂ B₁ B₂, A.filter p = A₁ + A₂ ∧ B.filter q = B₁ + B₂ ∧ Multiset.Rel r A₁ B₁ ∧
      (∀ x ∈ A₂, ∃ y, r x y ∧ ¬ q y) ∧ (∀ y ∈ B₂, ∃ x, r x y ∧ ¬ p x) := by
  induction h with
  | zero => exact ⟨0, 0, 0, 0, by simp, by simp, Multiset.Rel.zero, by simp, by simp⟩
  | @cons a b as bs hab _ ih =>
    obtain ⟨A₁, A₂, B₁, B₂, hA, hB, hR, h2, h3⟩ := ih
    by_cases ha : p a <;> by_cases hb : q b
    · refine ⟨a ::ₘ A₁, A₂, b ::ₘ B₁, B₂, ?_, ?_, hR.cons hab, h2, h3⟩
      · rw [Multiset.filter_cons_of_pos _ ha, hA, Multiset.cons_add]
      · rw [Multiset.filter_cons_of_pos _ hb, hB, Multiset.cons_add]
    · refine ⟨A₁, a ::ₘ A₂, B₁, B₂, ?_, ?_, hR, fun x hx => ?_, h3⟩
      · rw [Multiset.filter_cons_of_pos _ ha, hA, Multiset.add_cons]
      · rw [Multiset.filter_cons_of_neg _ hb, hB]
      · rcases Multiset.mem_cons.1 hx with rfl | hx
        · exact ⟨b, hab, hb⟩
        · exact h2 x hx
    · refine ⟨A₁, A₂, B₁, b ::ₘ B₂, ?_, ?_, hR, h2, fun y hy => ?_⟩
      · rw [Multiset.filter_cons_of_neg _ ha, hA]
      · rw [Multiset.filter_cons_of_pos _ hb, hB, Multiset.add_cons]
      · rcases Multiset.mem_cons.1 hy with rfl | hy
        · exact ⟨a, hab, ha⟩
        · exact h3 y hy
    · refine ⟨A₁, A₂, B₁, B₂, ?_, ?_, hR, h2, h3⟩
      · rw [Multiset.filter_cons_of_neg _ ha, hA]
      · rw [Multiset.filter_cons_of_neg _ hb, hB]

theorem BarClose.symm' {ε : ℝ} {x y : ℝ × Option ℝ} (h : BarClose ε x y) : BarClose ε y x := by
  obtain ⟨xb, xd⟩ := x
  obtain ⟨yb, yd⟩ := y
  simp only [BarClose] at h ⊢
  refine ⟨by rw [abs_sub_comm]; exact h.1, ?_⟩
  rcases h with ⟨-, h2⟩
  cases h2 with
  | none => exact Option.Rel.none
  | some h => exact Option.Rel.some (by rw [abs_sub_comm]; exact h)

/-- A bar within `ε` of a bar of length zero has length at most `2ε` and dies. -/
theorem short_of_close_zero {ε : ℝ} {x y : ℝ × Option ℝ} (hxy : BarClose ε x y)
    (hy : ¬ y.2 ≠ some y.1) : ∃ d, x.2 = some d ∧ x.1 - d ≤ 2 * ε := by
  obtain ⟨xb, xd⟩ := x
  obtain ⟨yb, yd⟩ := y
  simp only [ne_eq, not_not] at hy
  subst hy
  simp only [BarClose] at hxy
  obtain ⟨h1, h2⟩ := hxy
  cases h2 with
  | some h2 =>
    refine ⟨_, rfl, ?_⟩
    rw [abs_le] at h1 h2
    linarith

/-- **S78, stability of a curve's peak barcode.** If `F` and `H` on `[lo, hi]` have admissible
lists and `|F − H| ≤ ε` on the window, then under any cut ends their peak barcodes split into
matched parts, each bar within `ε` of its partner at both ends and the bar that never dies matched
to its counterpart, and unmatched bars, each dying with length at most `2ε`. -/
theorem peakBarcode_stable {F H : ℝ → ℝ} {lo hi ε : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ}
    {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁) (h₂ : IsAdmissible H lo hi x₂)
    (hε : ∀ z ∈ Set.Icc lo hi, |F z - H z| ≤ ε) (cl ch : Bool) :
    ∃ A₁ A₂ B₁ B₂ : Multiset (ℝ × Option ℝ),
      peakBarcode F lo hi cl ch = A₁ + A₂ ∧ peakBarcode H lo hi cl ch = B₁ + B₂ ∧
      Multiset.Rel (BarClose ε) A₁ B₁ ∧
      (∀ x ∈ A₂, ∃ d, x.2 = some d ∧ x.1 - d ≤ 2 * ε) ∧
      (∀ y ∈ B₂, ∃ d, y.2 = some d ∧ y.1 - d ≤ 2 * ε) := by
  classical
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, hzI⟩ := exists_common_list h₁ h₂
  have hrel := barMultiset_stable (endCuts m cl ch) (f := F ∘ z) (h := H ∘ z)
    fun i => hε _ (hzI i)
  obtain ⟨A₁, A₂, B₁, B₂, hA, hB, hR, hA₂, hB₂⟩ :=
    rel_split (p := fun b : ℝ × Option ℝ => b.2 ≠ some b.1)
      (q := fun b : ℝ × Option ℝ => b.2 ≠ some b.1) hrel
  refine ⟨A₁, A₂, B₁, B₂, ?_, ?_, hR, fun x hx => ?_, fun y hy => ?_⟩
  · rw [peakBarcode_eq h₁, ← hR₁.positiveBars_eq, positiveBars, hA]
  · rw [peakBarcode_eq h₂, ← hR₂.positiveBars_eq, positiveBars, hB]
  · obtain ⟨y, hxy, hy⟩ := hA₂ x hx
    exact short_of_close_zero hxy hy
  · obtain ⟨x, hxy, hx⟩ := hB₂ y hy
    exact short_of_close_zero hxy.symm' hx

/-! ### S79 on curves -/

/-- **S79a on curves.** Under S78's hypotheses, at a gate `g > 2ε`:
`N(F; g + 2ε) ≤ N(H; g) ≤ N(F; g − 2ε)`. -/
theorem peakCount_sandwich {F H : ℝ → ℝ} {lo hi ε : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ}
    {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁) (h₂ : IsAdmissible H lo hi x₂)
    (hε : ∀ z ∈ Set.Icc lo hi, |F z - H z| ≤ ε) (cl ch : Bool) {g : ℝ} (hg : 2 * ε < g) :
    peakCount F lo hi cl ch (g + 2 * ε) ≤ peakCount H lo hi cl ch g ∧
      peakCount H lo hi cl ch g ≤ peakCount F lo hi cl ch (g - 2 * ε) := by
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, hzI⟩ := exists_common_list h₁ h₂
  have hε0 : 0 ≤ ε := (abs_nonneg _).trans (hε _ (hzI 0))
  have hs := barCount_sandwich (endCuts m cl ch) (f := F ∘ z) (h := H ∘ z)
    (fun i => hε _ (hzI i)) g
  rw [hR₁.peakCount_eq_barCount h₁ cl ch (by linarith),
    hR₂.peakCount_eq_barCount h₂ cl ch (by linarith),
    hR₁.peakCount_eq_barCount h₁ cl ch (by linarith)]
  exact hs

/-- **S79a's lower half on curves**, at any gate `g > 0`: `N(F; g + 2ε) ≤ N(H; g)`. It certifies
the peaks of `H` and needs no lower gate. -/
theorem peakCount_lower {F H : ℝ → ℝ} {lo hi ε : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ}
    {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁) (h₂ : IsAdmissible H lo hi x₂)
    (hε : ∀ z ∈ Set.Icc lo hi, |F z - H z| ≤ ε) (cl ch : Bool) {g : ℝ} (hg : 0 < g) :
    peakCount F lo hi cl ch (g + 2 * ε) ≤ peakCount H lo hi cl ch g := by
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, hzI⟩ := exists_common_list h₁ h₂
  have hε0 : 0 ≤ ε := (abs_nonneg _).trans (hε _ (hzI 0))
  rw [hR₁.peakCount_eq_barCount h₁ cl ch (by linarith), hR₂.peakCount_eq_barCount h₂ cl ch hg]
  exact (barCount_sandwich (endCuts m cl ch) (f := F ∘ z) (h := H ∘ z)
    (fun i => hε _ (hzI i)) g).1

/-- The ranges of two curves within `ε` differ by at most `2ε`. -/
theorem peakRange_close {F H : ℝ → ℝ} {lo hi ε : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ}
    {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁) (h₂ : IsAdmissible H lo hi x₂)
    (hε : ∀ z ∈ Set.Icc lo hi, |F z - H z| ≤ ε) :
    |peakRange F lo hi - peakRange H lo hi| ≤ 2 * ε := by
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, hzI⟩ := exists_common_list h₁ h₂
  rw [peakRange_eq h₁, peakRange_eq h₂, ← hR₁.range_eq, ← hR₂.range_eq]
  exact range_close (f := F ∘ z) (h := H ∘ z) fun i => hε _ (hzI i)

/-- **S79b on curves.** At the relative gate `θ ≥ 0`, with the lower gate positive,
`2ε(1 + θ) < θ·range F`: `N(F; θ·range F + 2ε(1 + θ)) ≤ N(H; θ·range H) ≤
N(F; θ·range F − 2ε(1 + θ))`. -/
theorem peakCount_relative {F H : ℝ → ℝ} {lo hi ε θ : ℝ} {n₁ n₂ : ℕ} {x₁ : Fin (n₁ + 1) → ℝ}
    {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁) (h₂ : IsAdmissible H lo hi x₂)
    (hε : ∀ z ∈ Set.Icc lo hi, |F z - H z| ≤ ε) (cl ch : Bool) (hθ : 0 ≤ θ)
    (hpos : 2 * ε * (1 + θ) < θ * peakRange F lo hi) :
    peakCount F lo hi cl ch (θ * peakRange F lo hi + 2 * ε * (1 + θ)) ≤
        peakCount H lo hi cl ch (θ * peakRange H lo hi) ∧
      peakCount H lo hi cl ch (θ * peakRange H lo hi) ≤
        peakCount F lo hi cl ch (θ * peakRange F lo hi - 2 * ε * (1 + θ)) := by
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, hzI⟩ := exists_common_list h₁ h₂
  have hε0 : 0 ≤ ε := (abs_nonneg _).trans (hε _ (hzI 0))
  have hrH := abs_le.1 (peakRange_close h₁ h₂ hε)
  have hHpos : 0 < θ * peakRange H lo hi := by nlinarith
  have hs := barCount_relative (endCuts m cl ch) (f := F ∘ z) (h := H ∘ z)
    (fun i => hε _ (hzI i)) hθ
  rw [hR₁.range_eq, hR₂.range_eq, ← peakRange_eq h₁, ← peakRange_eq h₂] at hs
  rw [hR₁.peakCount_eq_barCount h₁ cl ch (by nlinarith),
    hR₂.peakCount_eq_barCount h₂ cl ch hHpos,
    hR₁.peakCount_eq_barCount h₁ cl ch (by linarith)]
  exact hs

/-- **S79b's lower half on curves**, at a relative gate with `θ·range H > 0`:
`N(F; θ·range F + 2ε(1 + θ)) ≤ N(H; θ·range H)`. -/
theorem peakCount_relative_lower {F H : ℝ → ℝ} {lo hi ε θ : ℝ} {n₁ n₂ : ℕ}
    {x₁ : Fin (n₁ + 1) → ℝ} {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁)
    (h₂ : IsAdmissible H lo hi x₂) (hε : ∀ z ∈ Set.Icc lo hi, |F z - H z| ≤ ε) (cl ch : Bool)
    (hθ : 0 ≤ θ) (hpos : 0 < θ * peakRange H lo hi) :
    peakCount F lo hi cl ch (θ * peakRange F lo hi + 2 * ε * (1 + θ)) ≤
      peakCount H lo hi cl ch (θ * peakRange H lo hi) := by
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, hzI⟩ := exists_common_list h₁ h₂
  have hε0 : 0 ≤ ε := (abs_nonneg _).trans (hε _ (hzI 0))
  have hrH := abs_le.1 (peakRange_close h₁ h₂ hε)
  have hs := barCount_relative (endCuts m cl ch) (f := F ∘ z) (h := H ∘ z)
    (fun i => hε _ (hzI i)) hθ
  rw [hR₁.range_eq, hR₂.range_eq, ← peakRange_eq h₁, ← peakRange_eq h₂] at hs
  rw [hR₁.peakCount_eq_barCount h₁ cl ch (by nlinarith),
    hR₂.peakCount_eq_barCount h₂ cl ch hpos]
  exact hs.1

/-- **S79c on curves, `sigCount_locally_constant` in sup norm.** If the lower gate is positive and
no bar of positive length of `F` has its length within `2ε(1 + θ)` of `θ·range F`, every `H` within
`ε` of `F` on the window has the gated count of `F`. Ties impose nothing. -/
theorem peakCount_locally_constant {F H : ℝ → ℝ} {lo hi ε θ : ℝ} {n₁ n₂ : ℕ}
    {x₁ : Fin (n₁ + 1) → ℝ} {x₂ : Fin (n₂ + 1) → ℝ} (h₁ : IsAdmissible F lo hi x₁)
    (h₂ : IsAdmissible H lo hi x₂) (hε : ∀ z ∈ Set.Icc lo hi, |F z - H z| ≤ ε) (cl ch : Bool)
    (hθ : 0 ≤ θ) (hpos : 2 * ε * (1 + θ) < θ * peakRange F lo hi)
    (hgap : ∀ x ∈ peakBarcode F lo hi cl ch,
      2 * ε * (1 + θ) < |barLength (F ∘ x₁) x - θ * peakRange F lo hi|) :
    peakCount H lo hi cl ch (θ * peakRange H lo hi) =
      peakCount F lo hi cl ch (θ * peakRange F lo hi) := by
  classical
  obtain ⟨m, z, σ₁, σ₂, hR₁, hR₂, hzI⟩ := exists_common_list h₁ h₂
  have hε0 : 0 ≤ ε := (abs_nonneg _).trans (hε _ (hzI 0))
  have hrH := abs_le.1 (peakRange_close h₁ h₂ hε)
  have hlc := barCount_locally_constant (endCuts m cl ch) (f := F ∘ z) (h := H ∘ z)
    (fun i => hε _ (hzI i)) hθ fun x hx => ?_
  · rw [hR₁.range_eq, hR₂.range_eq, ← peakRange_eq h₁, ← peakRange_eq h₂] at hlc
    rw [hR₂.peakCount_eq_barCount h₂ cl ch (by nlinarith),
      hR₁.peakCount_eq_barCount h₁ cl ch (by nlinarith)]
    exact hlc
  · -- a bar of the common list is a bar of positive length of `F`, or has length zero
    rw [hR₁.range_eq, ← peakRange_eq h₁, barLength_congr hR₁.range_eq]
    by_cases hx0 : x.2 ≠ some x.1
    · refine hgap x ?_
      rw [peakBarcode_eq h₁, ← hR₁.positiveBars_eq]
      exact Multiset.mem_filter.2 ⟨hx, hx0⟩
    · obtain ⟨b, d⟩ := x
      simp only [ne_eq, not_not] at hx0
      subst hx0
      rw [barLength_some, sub_self, zero_sub, abs_neg, abs_of_pos (by nlinarith)]
      exact hpos

/-! ### An admissible list of a continuous curve of the carrier -/

open Polynomial in
/-- **S78, the carrier.** A continuous curve of the carrier has an admissible list on every window,
flat pieces included: the ends, the breaks inside, and the critical points inside of the pieces
that are not flat. -/
theorem exists_admissible (f : Spline.PiecewisePoly) (h0 : f.AgreeOrder 0) {lo hi : ℝ}
    (hlh : lo ≤ hi) : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible f.eval lo hi x := by
  classical
  set T : Finset ℝ := insert lo (insert hi (f.breaks.filter (· ∈ Set.Ioo lo hi) ∪
    (f.pieceValues.filter fun P => derivative P ≠ 0).biUnion
      fun P => (derivative P).roots.toFinset.filter (· ∈ Set.Ioo lo hi)))
  have hloT : lo ∈ T := mem_insert_self _ _
  have hhiT : hi ∈ T := mem_insert_of_mem (mem_insert_self _ _)
  have hbd : ∀ y ∈ T, lo ≤ y ∧ y ≤ hi := by
    intro y hy
    rcases mem_insert.1 hy with rfl | hy
    · exact ⟨le_rfl, hlh⟩
    rcases mem_insert.1 hy with rfl | hy
    · exact ⟨hlh, le_rfl⟩
    rcases mem_union.1 hy with hy | hy
    · exact ⟨(mem_filter.1 hy).2.1.le, (mem_filter.1 hy).2.2.le⟩
    · obtain ⟨P, -, hy⟩ := mem_biUnion.1 hy
      exact ⟨(mem_filter.1 hy).2.1.le, (mem_filter.1 hy).2.2.le⟩
  have hcard : T.card = T.card - 1 + 1 := (Nat.sub_add_cancel (card_pos.2 ⟨_, hloT⟩)).symm
  set m := T.card - 1
  set x := T.orderEmbOfFin hcard
  have hmem : ∀ i, x i ∈ T := fun i => orderEmbOfFin_mem T hcard i
  -- no point of `T` lies strictly between consecutive points
  have hgapT : ∀ i : Fin m, ∀ y ∈ T, ¬ (x i.castSucc < y ∧ y < x i.succ) := by
    intro i y hy ⟨h1, h2⟩
    obtain ⟨k, hk⟩ : ∃ k, x k = y := by
      refine ⟨(T.orderIsoOfFin hcard).symm ⟨y, hy⟩, ?_⟩
      rw [← coe_orderIsoOfFin_apply, OrderIso.apply_symm_apply]
    rw [← hk] at h1 h2
    have a := x.strictMono.lt_iff_lt.1 h1
    have b := x.strictMono.lt_iff_lt.1 h2
    rw [Fin.lt_def, Fin.val_castSucc] at a
    rw [Fin.lt_def, Fin.val_succ] at b
    omega
  refine ⟨m, x, x.strictMono, ?_, ?_, fun i => ?_⟩
  · rw [show (0 : Fin (m + 1)) = ⟨0, by omega⟩ from rfl, orderEmbOfFin_zero hcard (by omega)]
    exact le_antisymm (min'_le _ _ hloT) (le_min' _ _ _ fun y hy => (hbd y hy).1)
  · rw [show (Fin.last m) = ⟨m + 1 - 1, by omega⟩ from rfl, orderEmbOfFin_last hcard (by omega)]
    exact le_antisymm (max'_le _ _ _ fun y hy => (hbd y hy).2) (le_max' _ _ hhiT)
  · -- one piece on the stretch, continuous at its right end
    set a := x i.castSucc
    set b := x i.succ
    have hab : a < b := x.strictMono Fin.castSucc_lt_succ
    have hlo : lo ≤ a := (hbd a (hmem _)).1
    have hhi : b ≤ hi := (hbd b (hmem _)).2
    have hnob : f.NoBreakBetween a b := fun c hc => by
      by_contra h
      push Not at h
      exact hgapT i c (mem_insert_of_mem (mem_insert_of_mem (mem_union_left _
        (mem_filter.2 ⟨hc, by linarith [h.1], by linarith [h.2]⟩)))) h
    set P := f.piece a
    have hpiece : ∀ y ∈ Set.Ico a b, f.piece y = P := fun y hy =>
      f.piece_eq_of_gap hnob hy.1 hy.2
    have heq : Set.EqOn f.eval (fun y => P.eval y) (Set.Icc a b) := by
      intro y hy
      rcases eq_or_lt_of_le hy.2 with hyb | hlt
      · rw [hyb]
        exact (h0 a b hab hnob 0 le_rfl).symm
      · change (f.piece y).eval y = P.eval y
        rw [hpiece y ⟨hy.1, hlt⟩]
    by_cases hP : derivative P = 0
    · -- a flat piece
      have hc : ∀ y z, P.eval y = P.eval z := is_const_of_deriv_eq_zero P.differentiable
        fun y => by rw [Polynomial.deriv, hP, eval_zero]
      exact Or.inl fun y hy z hz _ => le_of_eq (by rw [heq hy, heq hz]; exact hc y z)
    · have hnocrit : ∀ y ∈ Set.Ioo a b, (derivative P).eval y ≠ 0 := fun y hy hroot => by
        refine hgapT i y (mem_insert_of_mem (mem_insert_of_mem (mem_union_right _
          (mem_biUnion.2 ⟨P, mem_filter.2 ⟨f.piece_mem_pieceValues a, hP⟩, ?_⟩)))) hy
        exact mem_filter.2 ⟨Multiset.mem_toFinset.2 ((mem_roots hP).2 hroot),
          by linarith [hy.1], by linarith [hy.2]⟩
      rcases BARS.strictMonoOn_or_strictAntiOn_of_no_critical P hnocrit with h | h
      · exact Or.inl fun y hy z hz hyz => by
          rw [heq hy, heq hz]; exact h.monotoneOn hy hz hyz
      · exact Or.inr fun y hy z hz hyz => by
          rw [heq hy, heq hz]; exact h.antitoneOn hy hz hyz

/-! ### S80 -/

/-- **S80, the confidence statement on draws.** If a measure gives mass at least `1 − α` to the
draws within `ε` of `Fh` on the window, it gives at least that mass to the draws whose count sits in
the sandwich, at every gate `g > 2ε`. Measure monotonicity; no measurability is needed. -/
theorem confidence_peakCount {Ω : Type*} [MeasurableSpace Ω] (μ : MeasureTheory.Measure Ω)
    {F : Ω → ℝ → ℝ} {Fh : ℝ → ℝ} {lo hi ε α g : ℝ} (cl ch : Bool)
    (hF : ∀ ω, ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible (F ω) lo hi x)
    (hFh : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible Fh lo hi x) (hg : 2 * ε < g)
    (hband : ENNReal.ofReal (1 - α) ≤ μ {ω | ∀ z ∈ Set.Icc lo hi, |F ω z - Fh z| ≤ ε}) :
    ENNReal.ofReal (1 - α) ≤ μ {ω | peakCount Fh lo hi cl ch (g + 2 * ε) ≤
        peakCount (F ω) lo hi cl ch g ∧
      peakCount (F ω) lo hi cl ch g ≤ peakCount Fh lo hi cl ch (g - 2 * ε)} := by
  refine hband.trans (MeasureTheory.measure_mono fun ω hω => ?_)
  obtain ⟨n₁, x₁, h₁⟩ := hFh
  obtain ⟨n₂, x₂, h₂⟩ := hF ω
  exact peakCount_sandwich h₁ h₂ (fun z hz => by rw [abs_sub_comm]; exact hω z hz) cl ch hg

/-- **S80 for the matching.** Likewise, mass on the band is mass on the draws whose peak barcode is
matched to `Fh`'s as in S78. -/
theorem confidence_peakMatching {Ω : Type*} [MeasurableSpace Ω] (μ : MeasureTheory.Measure Ω)
    {F : Ω → ℝ → ℝ} {Fh : ℝ → ℝ} {lo hi ε α : ℝ} (cl ch : Bool)
    (hF : ∀ ω, ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible (F ω) lo hi x)
    (hFh : ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible Fh lo hi x)
    (hband : ENNReal.ofReal (1 - α) ≤ μ {ω | ∀ z ∈ Set.Icc lo hi, |F ω z - Fh z| ≤ ε}) :
    ENNReal.ofReal (1 - α) ≤ μ {ω | ∃ A₁ A₂ B₁ B₂ : Multiset (ℝ × Option ℝ),
      peakBarcode Fh lo hi cl ch = A₁ + A₂ ∧ peakBarcode (F ω) lo hi cl ch = B₁ + B₂ ∧
      Multiset.Rel (BarClose ε) A₁ B₁ ∧ (∀ x ∈ A₂, ∃ d, x.2 = some d ∧ x.1 - d ≤ 2 * ε) ∧
      (∀ y ∈ B₂, ∃ d, y.2 = some d ∧ y.1 - d ≤ 2 * ε)} := by
  refine hband.trans (MeasureTheory.measure_mono fun ω hω => ?_)
  obtain ⟨n₁, x₁, h₁⟩ := hFh
  obtain ⟨n₂, x₂, h₂⟩ := hF ω
  exact peakBarcode_stable h₁ h₂ (fun z hz => by rw [abs_sub_comm]; exact hω z hz) cl ch

/-! ### Witnesses -/

section Witnesses

/-- A function monotone on `[lo, hi]` has the admissible list `(lo, hi)`. -/
theorem admissible_of_monotoneOn {F : ℝ → ℝ} {lo hi : ℝ} (hlh : lo < hi)
    (hF : MonotoneOn F (Set.Icc lo hi)) : IsAdmissible F lo hi ![lo, hi] where
  strictMono := Fin.strictMono_iff_lt_succ.2 fun i => by fin_cases i; exact hlh
  map_zero := rfl
  map_last := rfl
  mono i := by fin_cases i; exact Or.inl hF

/-- S78's carrier part on the line `x` over `[0, 1]`. -/
theorem exists_admissible_line : ∃ n, ∃ x : Fin (n + 1) → ℝ,
    IsAdmissible (Spline.PiecewisePoly.ofPoly Polynomial.X).eval 0 1 x :=
  exists_admissible _ (Spline.PiecewisePoly.ofPoly_agreeOrder _ 0) zero_le_one

/-- S79a's instance: the line `x` and its shift by `ε` over `[0, 1]`. -/
theorem peakCount_sandwich_line {ε g : ℝ} (hε : 0 ≤ ε) (hg : 2 * ε < g) (cl ch : Bool) :
    peakCount (fun x => x) 0 1 cl ch (g + 2 * ε) ≤ peakCount (fun x => x + ε) 0 1 cl ch g ∧
      peakCount (fun x => x + ε) 0 1 cl ch g ≤ peakCount (fun x => x) 0 1 cl ch (g - 2 * ε) :=
  peakCount_sandwich (admissible_of_monotoneOn one_pos monotoneOn_id)
    (admissible_of_monotoneOn one_pos ((monotone_id.add_const ε).monotoneOn _))
    (fun z _ => by simp [abs_of_nonneg hε]) cl ch hg

/-- S80's instance: a point mass on one draw, the line, inside the band of width `0`. -/
example {g : ℝ} (hg : 0 < g) (cl ch : Bool) :=
  confidence_peakCount (MeasureTheory.Measure.dirac ()) (F := fun _ : Unit => fun x : ℝ => x)
    (Fh := fun x => x) (lo := 0) (hi := 1) (ε := 0) (α := 0) cl ch
    (fun _ => ⟨1, _, admissible_of_monotoneOn one_pos monotoneOn_id⟩)
    ⟨1, _, admissible_of_monotoneOn one_pos monotoneOn_id⟩ (by linarith) (by simp)

end Witnesses

end PathPersistence
