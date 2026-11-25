import Enthymemata.PeakBarcodeStability
import Enthymemata.BARS.TieRule

/-!
# S79's upper half needs the lower gate above `2ε` (S79d)

Statement S79d of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, the
counterexample found at stage 3, in its one-parameter form. For `0 < a ≤ ε` the flat curve and the
zigzag through `−a, a, −a, a, −a` on `[0, 4]` lie within `ε` of each other; with both ends cut,
`N(H; 2a) = 2` and `N(0; 2a − 2ε) = 0`, so the upper half `N(H; g) ≤ N(F; g − 2ε)` of
`peakCount_sandwich` fails at `g = 2a`, at every `g ∈ (0, 2ε]` as `a` ranges over `(0, ε]`. The
hypothesis `2ε < g` cannot be weakened to `2ε ≤ g`. The lower half holds at every `g > 0`
(`peakCount_lower`).

The bars of the zigzag list are read through the regular refinement `(1, 5, 2, 4, 0)` of S75c
(`twinRefine`), whose death levels are proved in `BARS/TieRule.lean`.
-/

open PathPersistence

namespace BARS

/-- The list `(−a, a, −a, a, −a)`. -/
noncomputable def zigzagList (a : ℝ) : Fin 5 → ℝ := ![-a, a, -a, a, -a]

theorem zigzag_refines {a : ℝ} (ha : 0 < a) :
    ∀ u v, zigzagList a u < zigzagList a v → twinRefine u < twinRefine v := by
  intro u v h
  fin_cases u <;> fin_cases v <;> simp [zigzagList, twinRefine] at h ⊢ <;> linarith

/-- With both ends cut, the bars of `(−a, a, −a, a, −a)` are `(a, −a)` twice and `(−a, −a)`. -/
theorem zigzag_bars {a : ℝ} (ha : 0 < a) :
    barMultiset (zigzagList a) {0, Fin.last 4} =
      {(a, some (-a)), (-a, some (-a)), (a, some (-a))} := by
  rw [← bars_of_refines (zigzag_refines ha), PathOrder.bars, filter_cutEnds,
    Finset.insert_val_of_notMem (show (1 : Fin 5) ∉ ({2, 3} : Finset (Fin 5)) by decide),
    Finset.insert_val_of_notMem (show (2 : Fin 5) ∉ ({3} : Finset (Fin 5)) by decide)]
  simp only [Finset.singleton_val, Multiset.map_cons, Multiset.map_singleton,
    bar_of_refines_some twinRefine_injective (zigzag_refines ha) cutEnds_sub (by decide)
      twin_death_one,
    bar_of_refines_some twinRefine_injective (zigzag_refines ha) cutEnds_sub (by decide)
      twin_death_two,
    bar_of_refines_some twinRefine_injective (zigzag_refines ha) cutEnds_sub (by decide)
      twin_death_three]
  simp [zigzagList]

/-- The zigzag through `(0, −a), (1, a), (2, −a), (3, a), (4, −a)`. -/
noncomputable def zigzagCurve (a x : ℝ) : ℝ :=
  if x ≤ 1 then a * (2 * x - 1) else if x ≤ 2 then a * (3 - 2 * x)
  else if x ≤ 3 then a * (2 * x - 5) else a * (7 - 2 * x)

theorem zigzagCurve_seg₁ {a x : ℝ} (hx : x ∈ Set.Icc (0 : ℝ) 1) :
    zigzagCurve a x = a * (2 * x - 1) := by
  simp [zigzagCurve, hx.2]

theorem zigzagCurve_seg₂ {a x : ℝ} (hx : x ∈ Set.Icc (1 : ℝ) 2) :
    zigzagCurve a x = a * (3 - 2 * x) := by
  unfold zigzagCurve
  split_ifs with h1 h2
  · rw [le_antisymm h1 hx.1]; ring
  · rfl
  all_goals exact absurd hx.2 h2

theorem zigzagCurve_seg₃ {a x : ℝ} (hx : x ∈ Set.Icc (2 : ℝ) 3) :
    zigzagCurve a x = a * (2 * x - 5) := by
  unfold zigzagCurve
  split_ifs with h1 h2 h3
  · linarith [hx.1]
  · rw [le_antisymm h2 hx.1]; ring
  · rfl
  · exact absurd hx.2 h3

theorem zigzagCurve_seg₄ {a x : ℝ} (hx : x ∈ Set.Icc (3 : ℝ) 4) :
    zigzagCurve a x = a * (7 - 2 * x) := by
  unfold zigzagCurve
  split_ifs with h1 h2 h3
  · linarith [hx.1]
  · linarith [hx.1]
  · rw [le_antisymm h3 hx.1]; ring
  · rfl

/-- On `[0, 4]` the zigzag stays within `a` of zero. -/
theorem zigzagCurve_abs_le {a x : ℝ} (ha : 0 < a) (hx : x ∈ Set.Icc (0 : ℝ) 4) :
    |zigzagCurve a x| ≤ a := by
  rw [abs_le]
  rcases le_or_gt x 1 with h1 | h1
  · rw [zigzagCurve_seg₁ ⟨hx.1, h1⟩]; constructor <;> nlinarith [hx.1]
  rcases le_or_gt x 2 with h2 | h2
  · rw [zigzagCurve_seg₂ ⟨h1.le, h2⟩]; constructor <;> nlinarith
  rcases le_or_gt x 3 with h3 | h3
  · rw [zigzagCurve_seg₃ ⟨h2.le, h3⟩]; constructor <;> nlinarith
  · rw [zigzagCurve_seg₄ ⟨h3.le, hx.2⟩]; constructor <;> nlinarith [hx.2]

/-- The list `0, 1, 2, 3, 4` is admissible for the zigzag. -/
theorem zigzag_admissible {a : ℝ} (ha : 0 < a) :
    IsAdmissible (zigzagCurve a) 0 4 ![0, 1, 2, 3, 4] where
  strictMono := Fin.strictMono_iff_lt_succ.2 fun i => by fin_cases i <;> simp <;> norm_num
  map_zero := rfl
  map_last := by simp
  mono i := by
    fin_cases i
    · refine Or.inl ?_
      change MonotoneOn _ (Set.Icc 0 1)
      intro x hx y hy hxy
      rw [zigzagCurve_seg₁ hx, zigzagCurve_seg₁ hy]
      nlinarith
    · refine Or.inr ?_
      change AntitoneOn _ (Set.Icc 1 2)
      intro x hx y hy hxy
      rw [zigzagCurve_seg₂ hx, zigzagCurve_seg₂ hy]
      nlinarith
    · refine Or.inl ?_
      change MonotoneOn _ (Set.Icc 2 3)
      intro x hx y hy hxy
      rw [zigzagCurve_seg₃ hx, zigzagCurve_seg₃ hy]
      nlinarith
    · refine Or.inr ?_
      change AntitoneOn _ (Set.Icc 3 4)
      intro x hx y hy hxy
      rw [zigzagCurve_seg₄ hx, zigzagCurve_seg₄ hy]
      nlinarith

theorem zigzag_comp (a : ℝ) : zigzagCurve a ∘ ![0, 1, 2, 3, 4] = zigzagList a := by
  funext i
  fin_cases i <;> norm_num [zigzagCurve, zigzagList]

/-- With both ends cut the zigzag has two peaks of length `2a`. -/
theorem zigzag_peakCount {a : ℝ} (ha : 0 < a) :
    PathPersistence.peakCount (zigzagCurve a) 0 4 true true (2 * a) = 2 := by
  rw [peakCount_eq (zigzag_admissible ha), zigzag_comp,
    show endCuts 4 true true = {0, Fin.last 4} by decide, zigzag_bars ha]
  have h1 : (some (-a) : Option ℝ) ≠ some a := by
    simp only [ne_eq, Option.some.injEq]; intro h; linarith
  simp only [positiveBars, ne_eq, Multiset.insert_eq_cons, h1, not_false_eq_true,
    Multiset.filter_cons_of_pos, not_true_eq_false, Multiset.filter_cons_of_neg,
    Multiset.filter_singleton, ↓reduceIte, two_mul, Nat.succ_eq_add_one, Nat.reduceAdd,
    barLength_some, sub_neg_eq_add, Std.le_refl, Multiset.countP_cons_of_pos, Nat.reduceEqDiff]
  rw [Multiset.countP_eq_card_filter, Multiset.filter_singleton, if_pos (by
    rw [barLength_some, sub_neg_eq_add])]
  rfl

/-- With both ends cut the flat curve has no bars. -/
theorem flat_peakCount (t : ℝ) :
    PathPersistence.peakCount (fun _ => (0 : ℝ)) 0 4 true true t = 0 := by
  rw [peakCount_eq (admissible_of_monotoneOn (by norm_num : (0 : ℝ) < 4) monotoneOn_const)]
  have : (Finset.univ.filter fun v : Fin 2 => v ∉ endCuts 1 true true) = ∅ := by decide
  simp [barMultiset, PathOrder.bars, this, positiveBars]

/-- **S79d.** The upper half of S79a on curves fails at every gate `g ∈ (0, 2ε]`: for
`0 < a ≤ ε` the flat curve and the zigzag lie within `ε` on `[0, 4]`, and with both ends cut
`N(H; 2a) = 2` exceeds `N(0; 2a − 2ε) = 0`. -/
theorem peakCount_upper_fails {a ε : ℝ} (ha : 0 < a) (haε : a ≤ ε) :
    (∀ z ∈ Set.Icc (0 : ℝ) 4, |(fun _ => (0 : ℝ)) z - zigzagCurve a z| ≤ ε) ∧
      ¬ PathPersistence.peakCount (zigzagCurve a) 0 4 true true (2 * a) ≤
        PathPersistence.peakCount (fun _ => (0 : ℝ)) 0 4 true true (2 * a - 2 * ε) := by
  refine ⟨fun z hz => ?_, ?_⟩
  · simp only [zero_sub, abs_neg]
    exact (zigzagCurve_abs_le ha hz).trans haε
  · rw [zigzag_peakCount ha, flat_peakCount]
    norm_num

end BARS
