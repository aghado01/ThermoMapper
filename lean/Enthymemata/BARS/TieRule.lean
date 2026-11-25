import Enthymemata.BarMultiset
import Enthymemata.BarStability
import Enthymemata.BARS.Prominence

/-!
# Two peaks of one height: the code and the barcode (S75c)

Statement S75c of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, on the bar
multiset of `Enthymemata/BarMultiset.lean` and the code's prominence of `Prominence.lean`.

In `(0, 5, 1, 5, 0)` with both ends cut the bars are `(5, 0)`, `(5, 1)` and `(1, 1)`, of lengths
`5`, `4` and `0` (`twin_bars`). The coded prominence of both peaks is `5`, since `ValleyFloor` stops
only at a strictly higher value (`twin_coded`). At the gate `θ = 9/10` the code counts two peaks
and the barcode one (`tie_rule`). At `(0, 5, 1, 5 + δ, 0)`, `δ > 0`, both count one
(`tie_rule_broken`). The bars are read through regular refinements (S75b).
-/

open PathPersistence Finset

namespace BARS

section TieRule

/-- The list `(0, 5, 1, 5, 0)`: two peaks of one height. -/
noncomputable def twinList : Fin 5 → ℝ := ![0, 5, 1, 5, 0]

/-- The list `(0, 5, 1, 5 + δ, 0)`: the tie broken upward on the right. -/
noncomputable def twinListUp (δ : ℝ) : Fin 5 → ℝ := ![0, 5, 1, 5 + δ, 0]

/-- A regular refinement of `twinList`. -/
noncomputable def twinRefine : Fin 5 → ℝ := ![1, 5, 2, 4, 0]

/-- A regular refinement of `twinListUp δ`. -/
noncomputable def twinRefineUp (δ : ℝ) : Fin 5 → ℝ := ![1, 5, 2, 5 + δ, 0]

theorem twinRefine_injective : Function.Injective twinRefine := by
  intro a b h
  fin_cases a <;> fin_cases b <;> simp_all [twinRefine]

theorem twinRefineUp_injective {δ : ℝ} (hδ : 0 < δ) : Function.Injective (twinRefineUp δ) := by
  intro a b h
  fin_cases a <;> fin_cases b <;> simp [twinRefineUp] at h ⊢ <;> linarith

theorem twin_refines : ∀ a b, twinList a < twinList b → twinRefine a < twinRefine b := by
  intro a b h
  fin_cases a <;> fin_cases b <;> norm_num [twinList] at h <;> norm_num [twinRefine]

theorem twinUp_refines {δ : ℝ} (hδ : 0 < δ) :
    ∀ a b, twinListUp δ a < twinListUp δ b → twinRefineUp δ a < twinRefineUp δ b := by
  intro a b h
  fin_cases a <;> fin_cases b <;> simp_all [twinListUp, twinRefineUp] <;> linarith

/-! #### The bars, through the refinements -/

theorem twin_death_one : deathLevel twinRefine {0, Fin.last 4} 1 = some (twinRefine 0) := by
  have hL : floorL twinRefine 1 = twinRefine 0 := floorL_eq_of
    (mem_scanL.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinRefine]⟩)
    (fun v hv => by
      rw [mem_scanL] at hv
      fin_cases v <;> simp_all [twinRefine])
  have hR : floorR twinRefine 1 = twinRefine 4 := floorR_eq_of
    (mem_scanR.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinRefine] <;> norm_num⟩)
    (fun v hv => by fin_cases v <;> simp [twinRefine])
  rw [deathLevel_both_cut (by decide) (by decide), hL, hR]
  simp [twinRefine]

theorem twin_death_two : deathLevel twinRefine {0, Fin.last 4} 2 = some (twinRefine 2) := by
  rw [deathLevel_both_cut (by decide) (by decide),
    floorL_eq_self (w := 1) (by decide) (by simp [twinRefine]; norm_num),
    floorR_eq_self (w := 3) (by decide) (by simp [twinRefine]; norm_num), max_self]

theorem twin_death_three : deathLevel twinRefine {0, Fin.last 4} 3 = some (twinRefine 2) := by
  have hL : floorL twinRefine 3 = twinRefine 2 := floorL_eq_of
    (mem_scanL.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinRefine]; norm_num⟩)
    (fun v hv => by
      rw [mem_scanL] at hv
      fin_cases v <;> simp_all [twinRefine, Fin.forall_fin_succ]
      all_goals norm_num at *)
  have hR : floorR twinRefine 3 = twinRefine 4 := floorR_eq_of
    (mem_scanR.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinRefine]⟩)
    (fun v hv => by fin_cases v <;> simp [twinRefine])
  rw [deathLevel_both_cut (by decide) (by decide), hL, hR]
  simp [twinRefine]

theorem twinUp_death_one {δ : ℝ} (hδ : 0 < δ) :
    deathLevel (twinRefineUp δ) {0, Fin.last 4} 1 = some (twinRefineUp δ 2) := by
  have hL : floorL (twinRefineUp δ) 1 = twinRefineUp δ 0 := floorL_eq_of
    (mem_scanL.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinRefineUp]⟩)
    (fun v hv => by
      rw [mem_scanL] at hv
      fin_cases v <;> simp_all [twinRefineUp])
  have hR : floorR (twinRefineUp δ) 1 = twinRefineUp δ 2 := floorR_eq_of
    (mem_scanR.2 ⟨by decide, fun u h1 h2 => by
      fin_cases u <;> simp_all [twinRefineUp]; norm_num⟩)
    (fun v hv => by
      rw [mem_scanR] at hv
      fin_cases v <;> simp_all [twinRefineUp, Fin.forall_fin_succ] <;> linarith)
  rw [deathLevel_both_cut (by decide) (by decide), hL, hR]
  simp [twinRefineUp]

theorem twinUp_death_two {δ : ℝ} (hδ : 0 < δ) :
    deathLevel (twinRefineUp δ) {0, Fin.last 4} 2 = some (twinRefineUp δ 2) := by
  rw [deathLevel_both_cut (by decide) (by decide),
    floorL_eq_self (w := 1) (by decide) (by simp [twinRefineUp]; norm_num),
    floorR_eq_self (w := 3) (by decide) (by simp [twinRefineUp]; linarith), max_self]

theorem twinUp_death_three {δ : ℝ} (hδ : 0 < δ) :
    deathLevel (twinRefineUp δ) {0, Fin.last 4} 3 = some (twinRefineUp δ 0) := by
  have hL : floorL (twinRefineUp δ) 3 = twinRefineUp δ 0 := floorL_eq_of
    (mem_scanL.2 ⟨by decide, fun u h1 h2 => by
      fin_cases u <;> simp_all [twinRefineUp] <;> linarith⟩)
    (fun v hv => by
      rw [mem_scanL] at hv
      fin_cases v <;> simp_all [twinRefineUp]; linarith)
  have hR : floorR (twinRefineUp δ) 3 = twinRefineUp δ 4 := floorR_eq_of
    (mem_scanR.2 ⟨by decide, fun u h1 h2 => by
      fin_cases u <;> simp_all [twinRefineUp]; linarith⟩)
    (fun v hv => by fin_cases v <;> simp [twinRefineUp]; linarith)
  rw [deathLevel_both_cut (by decide) (by decide), hL, hR]
  simp [twinRefineUp]

theorem filter_cutEnds :
    (univ.filter fun v : Fin 5 => v ∉ ({0, Fin.last 4} : Finset (Fin 5))) = {1, 2, 3} := by
  decide

/-- **S75c, the bars.** In `(0, 5, 1, 5, 0)` with both ends cut the bars are `(5, 0)`, `(1, 1)`
and `(5, 1)`: lengths `5`, `0` and `4`. -/
theorem twin_bars :
    barMultiset twinList {0, Fin.last 4} = {(5, some 0), (1, some 1), (5, some 1)} := by
  rw [← bars_of_refines twin_refines, PathOrder.bars, filter_cutEnds,
    Finset.insert_val_of_notMem (show (1 : Fin 5) ∉ ({2, 3} : Finset (Fin 5)) by decide),
    Finset.insert_val_of_notMem (show (2 : Fin 5) ∉ ({3} : Finset (Fin 5)) by decide)]
  simp only [Finset.singleton_val, Multiset.map_cons, Multiset.map_singleton,
    bar_of_refines_some twinRefine_injective twin_refines cutEnds_sub (by decide)
      twin_death_one,
    bar_of_refines_some twinRefine_injective twin_refines cutEnds_sub (by decide)
      twin_death_two,
    bar_of_refines_some twinRefine_injective twin_refines cutEnds_sub (by decide)
      twin_death_three]
  simp [twinList]

/-- The bars of `(0, 5, 1, 5 + δ, 0)` with both ends cut: `(5, 1)`, `(1, 1)` and `(5 + δ, 0)`. -/
theorem twinUp_bars {δ : ℝ} (hδ : 0 < δ) :
    barMultiset (twinListUp δ) {0, Fin.last 4} = {(5, some 1), (1, some 1), (5 + δ, some 0)} := by
  rw [← bars_of_refines (twinUp_refines hδ), PathOrder.bars, filter_cutEnds,
    Finset.insert_val_of_notMem (show (1 : Fin 5) ∉ ({2, 3} : Finset (Fin 5)) by decide),
    Finset.insert_val_of_notMem (show (2 : Fin 5) ∉ ({3} : Finset (Fin 5)) by decide)]
  simp only [Finset.singleton_val, Multiset.map_cons, Multiset.map_singleton,
    bar_of_refines_some (twinRefineUp_injective hδ) (twinUp_refines hδ) cutEnds_sub (by decide)
      (twinUp_death_one hδ),
    bar_of_refines_some (twinRefineUp_injective hδ) (twinUp_refines hδ) cutEnds_sub (by decide)
      (twinUp_death_two hδ),
    bar_of_refines_some (twinRefineUp_injective hδ) (twinUp_refines hδ) cutEnds_sub (by decide)
      (twinUp_death_three hδ)]
  simp [twinListUp]

/-! #### The code -/

theorem not_isPeak_of {n : ℕ} {f : Fin (n + 1) → ℝ} {i w : Fin (n + 1)}
    (hw : (w : ℕ) + 1 = i ∨ (w : ℕ) = i + 1) (hle : f i ≤ f w) : ¬ IsPeak f i :=
  fun hp => absurd (hp w hw) (not_lt.2 hle)

theorem twin_range : PathPersistence.range twinList = 5 := by
  rw [range_of_bounds (a := 1) (b := 0) (fun w => by fin_cases w <;> simp [twinList])
    (fun w => by fin_cases w <;> simp [twinList])]
  simp [twinList]

theorem twinUp_range {δ : ℝ} (hδ : 0 < δ) : PathPersistence.range (twinListUp δ) = 5 + δ := by
  rw [range_of_bounds (a := 3) (b := 0)
    (fun w => by fin_cases w <;> simp [twinListUp] <;> linarith)
    (fun w => by fin_cases w <;> simp [twinListUp]; linarith)]
  simp [twinListUp]

theorem twin_peaks : IsPeak twinList 1 ∧ IsPeak twinList 3 := by
  constructor <;> intro w hw <;> fin_cases w <;> simp_all [twinList]

theorem twinUp_peaks {δ : ℝ} (hδ : 0 < δ) : IsPeak (twinListUp δ) 1 ∧ IsPeak (twinListUp δ) 3 := by
  constructor <;> intro w hw <;> fin_cases w <;> simp_all [twinListUp] <;> linarith

/-- **S75c, the code.** The coded prominence of both peaks of `(0, 5, 1, 5, 0)` is `5`:
`ValleyFloor` stops only at a strictly higher value, so each peak's column runs past the other. -/
theorem twin_coded :
    codedProminence twinList 1 = ((5 : ℝ) : EReal) ∧
      codedProminence twinList 3 = ((5 : ℝ) : EReal) := by
  have hnn : ∀ v, twinList 0 ≤ twinList v := fun v => by fin_cases v <;> simp [twinList]
  have hnn' : ∀ v, twinList 4 ≤ twinList v := fun v => by fin_cases v <;> simp [twinList]
  have hL1 : floorL twinList 1 = twinList 0 := floorL_eq_of
    (mem_scanL.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinList]⟩)
    (fun v _ => hnn v)
  have hR1 : floorR twinList 1 = twinList 4 := floorR_eq_of
    (mem_scanR.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinList]⟩)
    (fun v _ => hnn' v)
  have hL3 : floorL twinList 3 = twinList 0 := floorL_eq_of
    (mem_scanL.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinList]⟩)
    (fun v _ => hnn v)
  have hR3 : floorR twinList 3 = twinList 4 := floorR_eq_of
    (mem_scanR.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinList]⟩)
    (fun v _ => hnn' v)
  rw [codedProminence_interior twin_peaks.1 (by decide) (by decide),
    codedProminence_interior twin_peaks.2 (by decide) (by decide), hL1, hR1, hL3, hR3]
  simp [twinList]

theorem twinUp_coded {δ : ℝ} (hδ : 0 < δ) :
    codedProminence (twinListUp δ) 1 = ((4 : ℝ) : EReal) ∧
      codedProminence (twinListUp δ) 3 = ((5 + δ : ℝ) : EReal) := by
  have hnn : ∀ v, twinListUp δ 0 ≤ twinListUp δ v := fun v => by
    fin_cases v <;> simp [twinListUp]; linarith
  have hnn' : ∀ v, twinListUp δ 4 ≤ twinListUp δ v := fun v => by
    fin_cases v <;> simp [twinListUp]; linarith
  have hL1 : floorL (twinListUp δ) 1 = twinListUp δ 0 := floorL_eq_of
    (mem_scanL.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinListUp]⟩)
    (fun v _ => hnn v)
  have hR1 : floorR (twinListUp δ) 1 = twinListUp δ 2 := floorR_eq_of
    (mem_scanR.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinListUp]⟩)
    (fun v hv => by
      rw [mem_scanR] at hv
      fin_cases v <;> simp_all [twinListUp, Fin.forall_fin_succ]
      all_goals linarith)
  have hL3 : floorL (twinListUp δ) 3 = twinListUp δ 0 := floorL_eq_of
    (mem_scanL.2 ⟨by decide, fun u h1 h2 => by
      fin_cases u <;> simp_all [twinListUp]
      all_goals linarith⟩)
    (fun v _ => hnn v)
  have hR3 : floorR (twinListUp δ) 3 = twinListUp δ 4 := floorR_eq_of
    (mem_scanR.2 ⟨by decide, fun u h1 h2 => by
      fin_cases u <;> simp_all [twinListUp]
      all_goals linarith⟩)
    (fun v _ => hnn' v)
  rw [codedProminence_interior (twinUp_peaks hδ).1 (by decide) (by decide),
    codedProminence_interior (twinUp_peaks hδ).2 (by decide) (by decide), hL1, hR1, hL3, hR3]
  constructor <;> congr 1 <;> simp [twinListUp]; norm_num

/-- The code's set on `(0, 5, 1, 5, 0)` at the gate `9/10`: both peaks. -/
theorem twin_significantPeaks : significantPeaks twinList (9 / 10) = {1, 3} := by
  obtain ⟨h1, h3⟩ := twin_coded
  unfold significantPeaks
  rw [if_pos (by rw [twin_range]; norm_num), twin_range]
  ext i
  simp only [mem_filter, mem_univ, true_and, mem_insert, mem_singleton]
  have hg : (((9 / 10 * 5 : ℝ)) : EReal) ≤ ((5 : ℝ) : EReal) := EReal.coe_le_coe_iff.2 (by norm_num)
  fin_cases i
  · exact iff_of_false (fun h => not_isPeak_of (w := 1) (by decide) (by simp [twinList]) h.1)
      (by decide)
  · exact iff_of_true ⟨twin_peaks.1, h1 ▸ hg⟩ (by decide)
  · exact iff_of_false (fun h => not_isPeak_of (w := 1) (by decide) (by simp [twinList]) h.1)
      (by decide)
  · exact iff_of_true ⟨twin_peaks.2, h3 ▸ hg⟩ (by decide)
  · exact iff_of_false (fun h => not_isPeak_of (w := 3) (by decide) (by simp [twinList]) h.1)
      (by decide)

/-- The code's set on `(0, 5, 1, 5 + δ, 0)` at the gate `9/10`: the higher peak alone. -/
theorem twinUp_significantPeaks {δ : ℝ} (hδ : 0 < δ) :
    significantPeaks (twinListUp δ) (9 / 10) = {3} := by
  obtain ⟨h1, h3⟩ := twinUp_coded hδ
  unfold significantPeaks
  rw [if_pos (by rw [twinUp_range hδ]; linarith), twinUp_range hδ]
  ext i
  simp only [mem_filter, mem_univ, true_and, mem_singleton]
  fin_cases i
  · exact iff_of_false (fun h => not_isPeak_of (w := 1) (by decide)
      (by simp [twinListUp]) h.1) (by decide)
  · refine iff_of_false (fun h => ?_) (by decide)
    have := h.2
    change _ ≤ codedProminence (twinListUp δ) 1 at this
    rw [h1, EReal.coe_le_coe_iff] at this
    linarith
  · exact iff_of_false (fun h => not_isPeak_of (w := 1) (by decide)
      (by simp [twinListUp]) h.1) (by decide)
  · exact iff_of_true ⟨(twinUp_peaks hδ).2, h3 ▸ EReal.coe_le_coe_iff.2 (by nlinarith)⟩
      (by decide)
  · exact iff_of_false (fun h => not_isPeak_of (w := 3) (by decide)
      (by simp [twinListUp]; linarith) h.1) (by decide)

/-- **S75c.** At two peaks of one height, both ends cut, the code counts two peaks at the gate
`9/10` and the barcode one: the bars of the peaks have lengths `5` and `4`, while the coded
prominence of each is `5`. -/
theorem tie_rule :
    significantPeakCount twinList (9 / 10) = 2 ∧
      barCount twinList {0, Fin.last 4} (9 / 10 * PathPersistence.range twinList) = 1 := by
  refine ⟨by rw [significantPeakCount, twin_significantPeaks]; decide, ?_⟩
  rw [barCount, twin_bars, twin_range]
  simp only [Multiset.insert_eq_cons, ← Multiset.cons_zero, Multiset.countP_cons,
    Multiset.countP_zero, barLength_some]
  norm_num

/-- **S75c, the tie broken.** At `(0, 5, 1, 5 + δ, 0)`, `δ > 0`, the code and the barcode both
count one peak at the gate `9/10`. -/
theorem tie_rule_broken {δ : ℝ} (hδ : 0 < δ) :
    significantPeakCount (twinListUp δ) (9 / 10) = 1 ∧
      barCount (twinListUp δ) {0, Fin.last 4}
        (9 / 10 * PathPersistence.range (twinListUp δ)) = 1 := by
  refine ⟨by rw [significantPeakCount, twinUp_significantPeaks hδ]; rfl, ?_⟩
  rw [barCount, twinUp_bars hδ, twinUp_range hδ]
  simp only [Multiset.insert_eq_cons, ← Multiset.cons_zero, Multiset.countP_cons,
    Multiset.countP_zero, barLength_some]
  split_ifs <;> first | rfl | (exfalso; linarith)

/-- **S77's instance at the tie:** the lists `(0, 5, 1, 5, 0)` and `(0, 5, 1, 5 + δ, 0)` are within
`δ`, so their bars are matched within `δ`: `(5, 0)` with `(5 + δ, 0)`, and the others to
themselves. -/
theorem twin_stable {δ : ℝ} (hδ : 0 < δ) :
    Multiset.Rel (BarClose δ) (barMultiset twinList {0, Fin.last 4})
      (barMultiset (twinListUp δ) {0, Fin.last 4}) :=
  barMultiset_stable _ fun i => by
    fin_cases i <;> simp [twinList, twinListUp, abs_of_pos hδ, hδ.le]

end TieRule

end BARS
