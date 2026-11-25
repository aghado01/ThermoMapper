import Enthymemata.PathPersistence
import Enthymemata.BARS.CubicFold
import Enthymemata.Spline.FeatureCounts
import Mathlib.Data.EReal.Operations

/-!
# What the code computes, the jump at an end, and invariance (S70 to S73)

Statements S70 to S73 of `issues/lean/peak-prominence-statements-brief.md`, on the barcode of
`Enthymemata/PathPersistence.lean`.

* `valleyFloorL`, `valleyFloorR`, `codedProminence`, `significantPeaks`, `spanLevel`: the code of
  `SignificantPeaks` and `SignificantPeakSpans` (`SplineExtrema.cs`, lines 47 to 170) on a value
  list, with `EReal` for its infinities.
* `codedProminence_eq_cut` (S70a): at an interior strict local maximum the coded prominence is the
  prominence with both ends cut. `codedProminence_zero_closed`, `codedProminence_zero_cut_far`
  and their mirrors (S70b): at an end higher than its neighbour it is the prominence with both
  ends closed, and with that end closed and the far end cut. `codedProminence_le_closed` (S70c,
  B3.2). `mem_significantPeaks` (S70d): the code's set is the union of the two conventions.
* `jump_coded`, `jump_closed`, `jump_cut`, `global_max_cut` (S71, B3.3, B3.5), with
  `jump_curves`: the two lists are the candidate lists of two curves of the carrier within `δ`.
* `prominence_affine`, `gatedCount_affine`, `prominence_rev` (S72, B3.4).
-/

open PathPersistence Finset Set

namespace BARS

section Coded

variable {n : ℕ} (f : Fin (n + 1) → ℝ)

/-- `ValleyFloor` of `SplineExtrema.cs` scanning right from `i`: the least value met before the
first strictly higher one, `fᵢ` itself excluded, and `⊤` if none is met. -/
noncomputable def valleyFloorR (i : Fin (n + 1)) : EReal :=
  ((scanR f i).erase i).inf fun v => (f v : EReal)

/-- `ValleyFloor` scanning left. -/
noncomputable def valleyFloorL (i : Fin (n + 1)) : EReal :=
  ((scanL f i).erase i).inf fun v => (f v : EReal)

open Classical in
/-- The prominence `SignificantPeaks` computes: the height less the higher of the two columns, a
column at an end of the list being `−∞`. -/
noncomputable def codedProminence (i : Fin (n + 1)) : EReal :=
  (f i : EReal) - max (if (i : ℕ) = 0 then ⊥ else valleyFloorL f i)
    (if (i : ℕ) = n then ⊥ else valleyFloorR f i)

open Classical in
/-- `SignificantPeaks`: with a positive range, the strict local maxima (an end counting when it
is higher than its neighbour) whose coded prominence reaches the gate times the range. -/
noncomputable def significantPeaks (θ : ℝ) : Finset (Fin (n + 1)) :=
  if 0 < PathPersistence.range f then
    univ.filter fun i =>
      IsPeak f i ∧ ((θ * PathPersistence.range f : ℝ) : EReal) ≤ codedProminence f i
  else ∅

/-- `SignificantPeakCount`. -/
noncomputable def significantPeakCount (θ : ℝ) : ℕ := (significantPeaks f θ).card

/-- The level of `SignificantPeakSpans`: the height less the drop fraction of the prominence. -/
noncomputable def spanLevel (ρ : ℝ) (i : Fin (n + 1)) : ℝ :=
  f i - ρ * (codedProminence f i).toReal

variable {f}

theorem valleyFloorR_eq {i : Fin (n + 1)} (hp : IsPeak f i) (hn : (i : ℕ) < n) :
    valleyFloorR f i = (floorR f i : EReal) := by
  have hw : f ⟨i + 1, by omega⟩ < f i := hp _ (Or.inr rfl)
  have hwm : (⟨i + 1, by omega⟩ : Fin (n + 1)) ∈ scanR f i :=
    mem_scanR.2 ⟨show (i : ℕ) ≤ i + 1 by omega, fun u h1 h2 => by
      have h2' : (u : ℕ) ≤ i + 1 := h2
      have : u = ⟨i + 1, by omega⟩ := Fin.ext (show (u : ℕ) = i + 1 by omega)
      rw [this]
      exact hw.le⟩
  obtain ⟨v₀, hv₀, he⟩ := Finset.exists_mem_eq_inf' ⟨i, self_mem_scanR f i⟩ f
  have hne : v₀ ≠ i := fun h => by
    have := floorR_le hwm
    rw [floorR, he, h] at this
    linarith
  refine le_antisymm ?_ (Finset.le_inf fun v hv =>
    EReal.coe_le_coe_iff.2 (floorR_le (Finset.mem_of_mem_erase hv)))
  calc ((scanR f i).erase i).inf (fun v => (f v : EReal)) ≤ (f v₀ : EReal) :=
        Finset.inf_le (Finset.mem_erase.2 ⟨hne, hv₀⟩)
    _ = (floorR f i : EReal) := by rw [floorR, he]

theorem valleyFloorL_eq {i : Fin (n + 1)} (hp : IsPeak f i) (h0 : 0 < (i : ℕ)) :
    valleyFloorL f i = (floorL f i : EReal) := by
  have hw : f ⟨i - 1, by omega⟩ < f i := hp _ (Or.inl (by simp; omega))
  have hwm : (⟨i - 1, by omega⟩ : Fin (n + 1)) ∈ scanL f i :=
    mem_scanL.2 ⟨show (i : ℕ) - 1 ≤ i by omega, fun u h1 h2 => by
      have h1' : (i : ℕ) - 1 ≤ u := h1
      have : u = ⟨i - 1, by omega⟩ := Fin.ext (show (u : ℕ) = i - 1 by omega)
      rw [this]
      exact hw.le⟩
  obtain ⟨v₀, hv₀, he⟩ := Finset.exists_mem_eq_inf' ⟨i, self_mem_scanL f i⟩ f
  have hne : v₀ ≠ i := fun h => by
    have := floorL_le hwm
    rw [floorL, he, h] at this
    linarith
  refine le_antisymm ?_ (Finset.le_inf fun v hv =>
    EReal.coe_le_coe_iff.2 (floorL_le (Finset.mem_of_mem_erase hv)))
  calc ((scanL f i).erase i).inf (fun v => (f v : EReal)) ≤ (f v₀ : EReal) :=
        Finset.inf_le (Finset.mem_erase.2 ⟨hne, hv₀⟩)
    _ = (floorL f i : EReal) := by rw [floorL, he]

theorem deathLevel_cases (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1))) (i : Fin (n + 1)) :
    (BindsL f E i → BindsR f E i → deathLevel f E i = some (max (floorL f i) (floorR f i))) ∧
    (BindsL f E i → ¬ BindsR f E i → deathLevel f E i = some (floorL f i)) ∧
    (¬ BindsL f E i → BindsR f E i → deathLevel f E i = some (floorR f i)) ∧
    (¬ BindsL f E i → ¬ BindsR f E i → deathLevel f E i = none) := by
  unfold deathLevel
  exact ⟨fun a b => by rw [if_pos a, if_pos b], fun a b => by rw [if_pos a, if_neg b],
    fun a b => by rw [if_neg a, if_pos b], fun a b => by rw [if_neg a, if_neg b]⟩

theorem coe_max' (a b : ℝ) : ((max a b : ℝ) : EReal) = max (a : EReal) (b : EReal) :=
  EReal.coe_strictMono.monotone.map_max

/-- The coded prominence of an interior strict local maximum. -/
theorem codedProminence_interior {i : Fin (n + 1)} (hp : IsPeak f i) (h0 : 0 < (i : ℕ))
    (hn : (i : ℕ) < n) :
    codedProminence f i = ((f i - max (floorL f i) (floorR f i) : ℝ) : EReal) := by
  unfold codedProminence
  rw [if_neg (by omega), if_neg (by omega), valleyFloorL_eq hp h0, valleyFloorR_eq hp hn,
    EReal.coe_sub, coe_max']

/-- The coded prominence at the left end. -/
theorem codedProminence_zero {i : Fin (n + 1)} (hp : IsPeak f i) (h0 : (i : ℕ) = 0)
    (hn : 0 < n) : codedProminence f i = ((f i - floorR f i : ℝ) : EReal) := by
  unfold codedProminence
  rw [if_pos h0, if_neg (by omega), valleyFloorR_eq hp (by omega), max_eq_right bot_le,
    EReal.coe_sub]

/-- The coded prominence at the right end. -/
theorem codedProminence_last {i : Fin (n + 1)} (hp : IsPeak f i) (hl : (i : ℕ) = n)
    (hn : 0 < n) : codedProminence f i = ((f i - floorL f i : ℝ) : EReal) := by
  unfold codedProminence
  rw [if_neg (by omega), if_pos hl, valleyFloorL_eq hp (by omega), max_eq_left bot_le,
    EReal.coe_sub]

theorem cutEnds_sub {n : ℕ} : ∀ v ∈ ({0, Fin.last n} : Finset (Fin (n + 1))),
    v = 0 ∨ v = Fin.last n := by
  intro v hv
  simpa using hv

/-- **S70a.** At an interior strict local maximum the coded prominence is the prominence with both
ends cut. -/
theorem codedProminence_eq_cut (hf : Function.Injective f) {i : Fin (n + 1)} (hp : IsPeak f i)
    (h0 : 0 < (i : ℕ)) (hn : (i : ℕ) < n) :
    codedProminence f i = (prominence f {0, Fin.last n} i : EReal) := by
  have hi : i ∉ ({0, Fin.last n} : Finset (Fin (n + 1))) := by
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
    exact ⟨fun h => by rw [h] at h0; simp at h0, fun h => by rw [h] at hn; simp at hn⟩
  rw [codedProminence_interior hp h0 hn, prominence_eq_deathLevel hf cutEnds_sub hi,
    deathLevel_both_cut h0 hn]

/-- With no higher value to its right, the right scan of `i` runs to the end. -/
theorem floorR_eq_min_of_not_reaches {i : Fin (n + 1)} (h0 : (i : ℕ) = 0)
    (hr : ¬ ReachesR f i) : floorR f i = univ.inf' univ_nonempty f := by
  refine le_antisymm (Finset.le_inf' _ _ fun v _ => floorR_le (mem_scanR.2 ⟨by omega,
    fun u hu _ => not_lt.1 fun h => hr ⟨u, hu, h⟩⟩)) (le_floorR fun v _ => Finset.inf'_le _
    (Finset.mem_univ v))

theorem range_eq_of_max {a : Fin (n + 1)} (ha : ∀ w, f w ≤ f a) :
    PathPersistence.range f = f a - univ.inf' univ_nonempty f := by
  unfold PathPersistence.range
  congr 1
  exact le_antisymm (Finset.sup'_le _ _ fun w _ => ha w) (Finset.le_sup' f (Finset.mem_univ a))

/-- **S70b, left end, both closed.** -/
theorem codedProminence_zero_closed (hf : Function.Injective f) {i : Fin (n + 1)}
    (hp : IsPeak f i) (h0 : (i : ℕ) = 0) (hn : 0 < n) :
    codedProminence f i = (prominence f ∅ i : EReal) := by
  rw [codedProminence_zero hp h0 hn,
    prominence_eq_deathLevel hf (fun v hv => absurd hv (Finset.notMem_empty v))
      (Finset.notMem_empty i)]
  have hnl : ¬ BindsL f ∅ i := by
    rw [bindsL_closed]
    rintro ⟨w, hw, -⟩
    omega
  obtain ⟨-, -, h01, h00⟩ := deathLevel_cases f ∅ i
  by_cases hr : BindsR f ∅ i
  · rw [h01 hnl hr]
  · rw [h00 hnl hr]
    rw [bindsR_closed] at hr
    change ((f i - floorR f i : ℝ) : EReal) = (PathPersistence.range f : EReal)
    rw [floorR_eq_min_of_not_reaches h0 hr, range_eq_of_max (a := i) fun w => by
      rcases eq_or_ne (w : ℕ) 0 with hw | hw
      · rw [Fin.ext (hw.trans h0.symm)]
      · exact not_lt.1 fun h => hr ⟨w, by omega, h⟩]

/-- **S70b, left end, the far end cut.** -/
theorem codedProminence_zero_cut_far (hf : Function.Injective f) {i : Fin (n + 1)}
    (hp : IsPeak f i) (h0 : (i : ℕ) = 0) (hn : 0 < n) :
    codedProminence f i = (prominence f {Fin.last n} i : EReal) := by
  have hi : i ∉ ({Fin.last n} : Finset (Fin (n + 1))) := by
    rw [Finset.mem_singleton]
    intro h
    rw [h] at h0
    simp at h0
    omega
  rw [codedProminence_zero hp h0 hn,
    prominence_eq_deathLevel hf (fun v hv => Or.inr (Finset.mem_singleton.1 hv)) hi]
  have hnl : ¬ BindsL f {Fin.last n} i := by
    rintro (⟨w, hw, -⟩ | ⟨h, -⟩) <;> omega
  have hr : BindsR f {Fin.last n} i := Or.inr ⟨by omega, Finset.mem_singleton_self _⟩
  rw [(deathLevel_cases f _ i).2.2.1 hnl hr]

/-- **S70b, right end, both closed.** -/
theorem codedProminence_last_closed (hf : Function.Injective f) {i : Fin (n + 1)}
    (hp : IsPeak f i) (hl : (i : ℕ) = n) (hn : 0 < n) :
    codedProminence f i = (prominence f ∅ i : EReal) := by
  rw [codedProminence_last hp hl hn,
    prominence_eq_deathLevel hf (fun v hv => absurd hv (Finset.notMem_empty v))
      (Finset.notMem_empty i)]
  have hnr : ¬ BindsR f ∅ i := by
    rw [bindsR_closed]
    rintro ⟨w, hw, -⟩
    have := w.isLt
    omega
  obtain ⟨-, h10, -, h00⟩ := deathLevel_cases f ∅ i
  by_cases hL : BindsL f ∅ i
  · rw [h10 hL hnr]
  · rw [h00 hL hnr]
    rw [bindsL_closed] at hL
    change ((f i - floorL f i : ℝ) : EReal) = (PathPersistence.range f : EReal)
    have hfl : floorL f i = univ.inf' univ_nonempty f :=
      le_antisymm (Finset.le_inf' _ _ fun v _ => floorL_le (mem_scanL.2 ⟨by have := v.isLt; omega,
        fun u _ hu => not_lt.1 fun h => hL ⟨u, hu, h⟩⟩)) (le_floorL fun v _ => Finset.inf'_le _
        (Finset.mem_univ v))
    rw [hfl, range_eq_of_max (a := i) fun w => by
      rcases eq_or_ne (w : ℕ) n with hw | hw
      · rw [Fin.ext (hw.trans hl.symm)]
      · exact not_lt.1 fun h => hL ⟨w, by have := w.isLt; omega, h⟩]

/-- **S70b, right end, the far end cut.** -/
theorem codedProminence_last_cut_far (hf : Function.Injective f) {i : Fin (n + 1)}
    (hp : IsPeak f i) (hl : (i : ℕ) = n) (hn : 0 < n) :
    codedProminence f i = (prominence f {0} i : EReal) := by
  have hi : i ∉ ({0} : Finset (Fin (n + 1))) := by
    rw [Finset.mem_singleton]
    intro h
    rw [h] at hl
    simp at hl
    omega
  rw [codedProminence_last hp hl hn,
    prominence_eq_deathLevel hf (fun v hv => Or.inl (Finset.mem_singleton.1 hv)) hi]
  have hnr : ¬ BindsR f {0} i := by
    rintro (⟨w, hw, -⟩ | ⟨h, -⟩)
    · have := w.isLt
      omega
    · omega
  have hL : BindsL f {0} i := Or.inr ⟨by omega, Finset.mem_singleton_self _⟩
  rw [(deathLevel_cases f _ i).2.1 hL hnr]

/-- **S70c, B3.2.** At an interior maximum the coded prominence is at most the prominence with
both ends closed, with equality when both sides reach. -/
theorem codedProminence_le_closed (hf : Function.Injective f) {i : Fin (n + 1)}
    (hp : IsPeak f i) (h0 : 0 < (i : ℕ)) (hn : (i : ℕ) < n) :
    codedProminence f i ≤ (prominence f ∅ i : EReal) ∧
      (ReachesL f i → ReachesR f i → codedProminence f i = (prominence f ∅ i : EReal)) := by
  rw [codedProminence_interior hp h0 hn,
    prominence_eq_deathLevel hf (fun v hv => absurd hv (Finset.notMem_empty v))
      (Finset.notMem_empty i)]
  have hL := floorL_le_self (f := f) i
  have hmin : univ.inf' univ_nonempty f ≤ floorL f i :=
    le_floorL fun v _ => Finset.inf'_le _ (Finset.mem_univ v)
  have hmax : f i ≤ univ.sup' univ_nonempty f := Finset.le_sup' f (Finset.mem_univ i)
  obtain ⟨h11, h10, h01, h00⟩ := deathLevel_cases f ∅ i
  refine ⟨?_, fun hl hr => by rw [h11 (bindsL_closed.2 hl) (bindsR_closed.2 hr)]⟩
  rw [EReal.coe_le_coe_iff]
  by_cases hl : ReachesL f i <;> by_cases hr : ReachesR f i
  · rw [h11 (bindsL_closed.2 hl) (bindsR_closed.2 hr)]
  · rw [h10 (bindsL_closed.2 hl) (mt bindsR_closed.1 hr)]
    change f i - max (floorL f i) (floorR f i) ≤ f i - floorL f i
    linarith [le_max_left (floorL f i) (floorR f i)]
  · rw [h01 (mt bindsL_closed.1 hl) (bindsR_closed.2 hr)]
    change f i - max (floorL f i) (floorR f i) ≤ f i - floorR f i
    linarith [le_max_right (floorL f i) (floorR f i)]
  · rw [h00 (mt bindsL_closed.1 hl) (mt bindsR_closed.1 hr)]
    change f i - max (floorL f i) (floorR f i) ≤ PathPersistence.range f
    unfold PathPersistence.range
    linarith [le_max_left (floorL f i) (floorR f i)]

/-- **S70d.** With a positive range, the code's significant peaks are the interior strict local
maxima that pass the gate with both ends cut, and the ends higher than their neighbours that pass
it with both ends closed: a union of two conventions. -/
theorem mem_significantPeaks (hf : Function.Injective f) (hn : 0 < n)
    (hr : 0 < PathPersistence.range f)
    (θ : ℝ) (i : Fin (n + 1)) :
    i ∈ significantPeaks f θ ↔ IsPeak f i ∧
      θ * PathPersistence.range f ≤
        (if 0 < (i : ℕ) ∧ (i : ℕ) < n then prominence f {0, Fin.last n} i
          else prominence f ∅ i) := by
  classical
  unfold significantPeaks
  rw [if_pos hr, Finset.mem_filter]
  simp only [Finset.mem_univ, true_and]
  refine and_congr_right fun hp => ?_
  split_ifs with h
  · rw [codedProminence_eq_cut hf hp h.1 h.2, EReal.coe_le_coe_iff]
  · rcases Nat.eq_zero_or_pos (i : ℕ) with h0 | h0
    · rw [codedProminence_zero_closed hf hp h0 hn, EReal.coe_le_coe_iff]
    · have hl : (i : ℕ) = n := by have := i.isLt; omega
      rw [codedProminence_last_closed hf hp hl hn, EReal.coe_le_coe_iff]

/-- The span level lies strictly between the column and the peak, as S54a takes it. -/
theorem spanLevel_mem_Ioo {i : Fin (n + 1)} {ρ : ℝ} (hc : 0 < (codedProminence f i).toReal)
    (hρ0 : 0 < ρ) (hρ1 : ρ < 1) :
    spanLevel f ρ i ∈ Set.Ioo (f i - (codedProminence f i).toReal) (f i) := by
  have := Spline.PiecewisePoly.dropLevel_mem_Ioo
    (h := f i) (c := f i - (codedProminence f i).toReal) (by linarith) hρ0 hρ1
  unfold spanLevel
  simpa using this

end Coded


/-! ### S71: the jump at an end, and its absence under one convention -/

section Jump

open Polynomial in
/-- The candidate values `(0, 10)`. -/
noncomputable def risingList : Fin 2 → ℝ := ![0, 10]

/-- The candidate values `(0, 10, 10 − δ)`. -/
noncomputable def turningList (δ : ℝ) : Fin 3 → ℝ := ![0, 10, 10 - δ]

/-- The candidate values `(0, 10, 9)`. -/
noncomputable def topList : Fin 3 → ℝ := ![0, 10, 9]

theorem risingList_injective : Function.Injective risingList := by
  intro a b h
  fin_cases a <;> fin_cases b <;> simp_all [risingList]

theorem turningList_injective {δ : ℝ} (h0 : 0 < δ) (h10 : δ < 10) :
    Function.Injective (turningList δ) := by
  intro a b h
  fin_cases a <;> fin_cases b <;> first | rfl | (norm_num [turningList] at h <;> linarith)

theorem topList_injective : Function.Injective topList := by
  intro a b h
  fin_cases a <;> fin_cases b <;> simp_all [topList]

theorem risingList_peak : IsPeak risingList 1 := by
  intro w hw
  fin_cases w <;> simp_all [risingList]

theorem turningList_peak {δ : ℝ} (h0 : 0 < δ) : IsPeak (turningList δ) 1 := by
  intro w hw
  fin_cases w <;> simp_all [turningList]

theorem topList_peak : IsPeak topList 1 := by
  intro w hw
  fin_cases w <;> simp_all [topList]
  norm_num

/-- The left floor of the top of any of the three lists is `0`. -/
theorem floorL_one {n : ℕ} {f : Fin (n + 2) → ℝ} (h0 : f 0 = 0) (h1 : 0 ≤ f 1)
    (hpos : ∀ v, 0 ≤ f v) : floorL f 1 = 0 := by
  refine le_antisymm ?_ (le_floorL fun v _ => hpos v)
  have hm : (0 : Fin (n + 2)) ∈ scanL f 1 := mem_scanL.2 ⟨by simp, fun u hu1 hu2 => by
    have : u = 0 := Fin.ext (by simp at hu2 ⊢; omega)
    rw [this, h0]
    exact h1⟩
  exact (floorL_le hm).trans h0.le

theorem floorR_turning {δ : ℝ} (h0 : 0 < δ) : floorR (turningList δ) 1 = 10 - δ := by
  have hm : (2 : Fin 3) ∈ scanR (turningList δ) 1 := mem_scanR.2 ⟨by simp, fun u hu1 hu2 => by
    fin_cases u <;> simp_all [turningList]
    linarith⟩
  refine le_antisymm ((floorR_le hm).trans (by simp [turningList])) (le_floorR fun v hv => ?_)
  obtain ⟨hv1, -⟩ := mem_scanR.1 hv
  fin_cases v <;> simp_all [turningList]
  linarith

theorem floorR_top : floorR topList 1 = 9 := by
  have hm : (2 : Fin 3) ∈ scanR topList 1 := mem_scanR.2 ⟨by simp, fun u hu1 hu2 => by
    fin_cases u <;> simp_all [topList]
    norm_num⟩
  refine le_antisymm ((floorR_le hm).trans (by simp [topList])) (le_floorR fun v hv => ?_)
  obtain ⟨hv1, -⟩ := mem_scanR.1 hv
  fin_cases v <;> simp_all [topList]
  norm_num

theorem range_of_bounds {n : ℕ} {f : Fin (n + 1) → ℝ} {a b : Fin (n + 1)}
    (ha : ∀ w, f w ≤ f a) (hb : ∀ w, f b ≤ f w) : PathPersistence.range f = f a - f b := by
  unfold PathPersistence.range
  congr 1
  · exact le_antisymm (Finset.sup'_le _ _ fun w _ => ha w) (Finset.le_sup' f (Finset.mem_univ a))
  · exact le_antisymm (Finset.inf'_le f (Finset.mem_univ b)) (Finset.le_inf' _ _ fun w _ => hb w)

/-- **S71a, the lists.** The coded prominence of the top is `10` in `(0, 10)` and `δ` in
`(0, 10, 10 − δ)`. -/
theorem jump_coded {δ : ℝ} (h0 : 0 < δ) (h10 : δ < 10) :
    codedProminence risingList 1 = ((10 : ℝ) : EReal) ∧
      codedProminence (turningList δ) 1 = (δ : EReal) := by
  constructor
  · rw [codedProminence_last risingList_peak rfl one_pos,
      floorL_one (by simp [risingList]) (by simp [risingList])
        (fun v => by fin_cases v <;> simp [risingList])]
    congr 1
    simp [risingList]
  · have hpos : ∀ v, 0 ≤ turningList δ v := by
      intro v
      fin_cases v <;> simp [turningList]
      linarith
    rw [codedProminence_interior (turningList_peak h0) (by simp) (by simp),
      floorL_one (by simp [turningList]) (by simp [turningList]) hpos, floorR_turning h0,
      max_eq_right (by linarith)]
    congr 1
    simp [turningList]

/-- **S71b, both ends closed.** The top's prominence is `10` in both lists. -/
theorem jump_closed {δ : ℝ} (h0 : 0 < δ) (h10 : δ < 10) :
    prominence risingList ∅ 1 = 10 ∧ prominence (turningList δ) ∅ 1 = 10 := by
  constructor
  · have := codedProminence_last_closed risingList_injective risingList_peak rfl one_pos
    rw [(jump_coded h0 h10).1] at this
    exact (EReal.coe_injective this).symm
  · rw [prominence_eq_deathLevel (turningList_injective h0 h10)
      (fun v hv => absurd hv (Finset.notMem_empty v)) (Finset.notMem_empty _)]
    have hl : ¬ BindsL (turningList δ) ∅ 1 := by
      rw [bindsL_closed]
      rintro ⟨w, hw, hgt⟩
      fin_cases w <;> simp_all [turningList]
      linarith
    have hr : ¬ BindsR (turningList δ) ∅ 1 := by
      rw [bindsR_closed]
      rintro ⟨w, hw, hgt⟩
      fin_cases w <;> simp_all [turningList]
      linarith
    rw [(deathLevel_cases _ _ _).2.2.2 hl hr]
    change PathPersistence.range (turningList δ) = 10
    have hmax : ∀ w, turningList δ w ≤ turningList δ 1 := by
      intro w
      fin_cases w <;> simp [turningList]
      linarith
    have hmin : ∀ w, turningList δ 0 ≤ turningList δ w := by
      intro w
      fin_cases w <;> simp [turningList]
      linarith
    rw [range_of_bounds hmax hmin]
    simp [turningList]

/-- **S71b, both ends cut.** In `(0, 10)` the top is a cut end, so it starts no bar of the pair;
in `(0, 10, 10 − δ)` its bar has length `δ`. -/
theorem jump_cut {δ : ℝ} (h0 : 0 < δ) (h10 : δ < 10)
    (R : Matrix (pathOrder risingList {0, Fin.last 1}).Index
      (pathOrder risingList {0, Fin.last 1}).Index (ZMod 2)) :
    ¬ RelativePersistence.FilteredComplex.IsBar (pathOrder risingList {0, Fin.last 1}).complex R
        (IsCut (f := risingList) {0, Fin.last 1}) 0 ((pathOrder risingList {0, Fin.last 1}).vtx 1) ∧
      prominence (turningList δ) {0, Fin.last 2} 1 = δ := by
  refine ⟨fun h => h.2.1 ⟨1, by simp, rfl⟩, ?_⟩
  have := codedProminence_eq_cut (turningList_injective h0 h10) (turningList_peak h0)
    (i := 1) (by simp) (by simp)
  rw [(jump_coded h0 h10).2] at this
  exact (EReal.coe_injective this).symm

/-- **S71c, B3.5.** In `(0, 10, 9)` with both ends cut, the global maximum has prominence `1`
against a range of `10`. -/
theorem global_max_cut :
    prominence topList {0, Fin.last 2} 1 = 1 ∧ PathPersistence.range topList = 10 := by
  constructor
  · rw [prominence_eq_deathLevel topList_injective cutEnds_sub (by simp),
      deathLevel_both_cut (by simp) (by simp),
      floorL_one (by simp [topList]) (by simp [topList])
        (fun v => by fin_cases v <;> simp [topList]), floorR_top]
    change topList 1 - max 0 9 = 1
    norm_num [topList]
  · rw [range_of_bounds (a := 1) (b := 0) (fun w => by fin_cases w <;> norm_num [topList])
      (fun w => by fin_cases w <;> norm_num [topList])]
    simp [topList]

open Polynomial Spline in
/-- The line `10x`, a curve of the carrier. -/
noncomputable def risingCurve : PiecewisePoly := PiecewisePoly.ofPoly (C 10 * X)

open Polynomial Spline in
/-- `10x/p` up to `p = 1 − δ/10`, then `10(1 + p − x)`: the line `10x` turned down by `δ` just
before `1`. -/
noncomputable def turningCurve (δ : ℝ) : PiecewisePoly where
  breaks := {1 - δ / 10}
  piece x := if x < 1 - δ / 10 then C (10 / (1 - δ / 10)) * X else C (10 * (2 - δ / 10)) - C 10 * X
  piece_eq x y hxy h := by
    rcases h (1 - δ / 10) (Finset.mem_singleton_self _) with h0 | h0
    · simp [not_lt.2 h0, not_lt.2 (h0.trans hxy)]
    · simp [h0, lt_of_le_of_lt hxy h0]

open Polynomial Spline in
theorem turningCurve_eval (δ x : ℝ) : (turningCurve δ).eval x =
    if x < 1 - δ / 10 then 10 / (1 - δ / 10) * x else 10 * (2 - δ / 10) - 10 * x := by
  change ((turningCurve δ).piece x).eval x = _
  simp only [turningCurve]
  split_ifs <;> simp

open Polynomial Spline in
/-- **S71a, the curves.** `(0, 10)` and `(0, 10, 10 − δ)` are the candidate lists of two
continuous curves of the carrier within `δ` of each other on `[0, 1]`. -/
theorem jump_curves {δ : ℝ} (h0 : 0 < δ) (h10 : δ < 10) :
    risingCurve.AgreeOrder 0 ∧ (turningCurve δ).AgreeOrder 0 ∧
      (∀ x ∈ Icc (0 : ℝ) 1, |risingCurve.eval x - (turningCurve δ).eval x| ≤ δ) ∧
      risingCurve.candidates 0 1 = {0, 1} ∧
      (turningCurve δ).candidates 0 1 = {0, 1 - δ / 10, 1} ∧
      risingCurve.eval 0 = risingList 0 ∧ risingCurve.eval 1 = risingList 1 ∧
      (turningCurve δ).eval 0 = turningList δ 0 ∧
      (turningCurve δ).eval (1 - δ / 10) = turningList δ 1 ∧
      (turningCurve δ).eval 1 = turningList δ 2 := by
  set p := 1 - δ / 10 with hp
  have hp0 : 0 < p := by rw [hp]; linarith
  have hp1 : p < 1 := by rw [hp]; linarith
  have hrise : ∀ x, risingCurve.eval x = 10 * x := fun x => by
    change (C 10 * X : ℝ[X]).eval x = _
    simp
  refine ⟨PiecewisePoly.ofPoly_agreeOrder _ 0, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · refine (turningCurve δ).agreeOrder_of_breaks fun b hb => ⟨b - 1, by linarith, ?_, ?_⟩
    · intro c hc
      rw [Finset.mem_singleton.1 hc, Finset.mem_singleton.1 hb]
      exact Or.inr le_rfl
    · intro j hj
      rw [Nat.le_zero.1 hj, Finset.mem_singleton.1 hb]
      simp only [turningCurve, Function.iterate_zero, id]
      rw [if_pos (by linarith), if_neg (lt_irrefl _)]
      simp only [Polynomial.eval_mul, Polynomial.eval_sub, eval_C, eval_X]
      have hne : (1 - δ / 10 : ℝ) ≠ 0 := by linarith
      have hne' : (10 - δ : ℝ) ≠ 0 := by linarith
      field_simp
      ring
  · intro x hx
    rw [hrise, turningCurve_eval]
    split_ifs with h
    · have : 10 / p * x - 10 * x = x * δ / p := by field_simp; ring
      rw [abs_sub_comm, this, abs_of_nonneg (div_nonneg (mul_nonneg hx.1 h0.le) hp0.le)]
      rw [div_le_iff₀ hp0]
      nlinarith [hx.1]
    · rw [abs_le]
      constructor <;> nlinarith [hx.2, not_lt.1 h]
  · ext x
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff]
    constructor
    · rintro (((h | h) | h) | h)
      · exact Or.inl h
      · exact Or.inr h
      · exact absurd h.1 (Finset.notMem_empty x)
      · exfalso
        have := h.2.2
        change (derivative (C 10 * X : ℝ[X])).eval x = 0 at this
        simp at this
    · rintro (h | h)
      · exact Or.inl (Or.inl (Or.inl h))
      · exact Or.inl (Or.inl (Or.inr h))
  · ext x
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff]
    constructor
    · rintro (((h | h) | h) | h)
      · exact Or.inl h
      · exact Or.inr (Or.inr h)
      · exact Or.inr (Or.inl (Finset.mem_singleton.1 h.1))
      · exfalso
        obtain ⟨-, -, hd⟩ := h
        change (derivative ((turningCurve δ).piece x)).eval x = 0 at hd
        simp only [turningCurve] at hd
        split_ifs at hd
        · simp at hd
          linarith
        · simp at hd
    · rintro (h | h | h)
      · exact Or.inl (Or.inl (Or.inl h))
      · exact Or.inl (Or.inr ⟨Finset.mem_singleton.2 h, by rw [h]; exact ⟨hp0, hp1⟩⟩)
      · exact Or.inl (Or.inl (Or.inr h))
  · rw [hrise]; simp [risingList]
  · rw [hrise]; simp [risingList]
  · rw [turningCurve_eval, if_pos hp0]; simp [turningList]
  · rw [turningCurve_eval, if_neg (lt_irrefl _)]
    simp only [turningList, Matrix.cons_val_one, Matrix.cons_val_zero]
    rw [hp]
    ring
  · rw [turningCurve_eval, if_neg (not_lt.2 hp1.le)]
    simp [turningList]
    ring

end Jump

/-! ### S72: invariance -/

section Invariance

variable {n : ℕ} {f : Fin (n + 1) → ℝ} {E : Finset (Fin (n + 1))}

theorem sameOrder_affine {a b : ℝ} (ha : 0 < a) : SameOrder f (fun i => a * f i + b) :=
  fun x y => by constructor <;> intro h <;> nlinarith

/-- **S72.** Under `g = a·f + b` with `a > 0`, every prominence is multiplied by `a`. -/
theorem prominence_affine {a b : ℝ} (ha : 0 < a) (i : Fin (n + 1)) :
    prominence (fun i => a * f i + b) E i = a * prominence f E i := by
  rw [prominence_eq_coords (sameOrder_affine ha) i, prominence_eq_coords SameOrder.rfl i]
  ring

/-- The range too. -/
theorem range_affine {a b : ℝ} (ha : 0 < a) :
    PathPersistence.range (fun i => a * f i + b) = a * PathPersistence.range f := by
  rw [range_eq_of_sameOrder (sameOrder_affine ha), range_eq_of_sameOrder SameOrder.rfl]
  ring

/-- **S72.** The gated set of the barcode is unchanged. -/
theorem gatedCount_affine {a b : ℝ} (ha : 0 < a) (θ : ℝ) :
    gatedCount (fun i => a * f i + b) E θ = gatedCount f E θ := by
  unfold gatedCount
  congr 1
  refine Finset.filter_congr fun i _ => and_congr_right fun _ => ?_
  rw [prominence_affine ha, range_affine ha, ← mul_assoc, mul_comm θ a, mul_assoc]
  exact mul_le_mul_iff_of_pos_left ha

/-- **S72.** The code's significant peaks are unchanged. -/
theorem significantPeaks_affine (hf : Function.Injective f) (hn : 0 < n)
    (hr : 0 < PathPersistence.range f) {a b : ℝ} (ha : 0 < a) (θ : ℝ) :
    significantPeaks (fun i => a * f i + b) θ = significantPeaks f θ := by
  have hg : Function.Injective fun i => a * f i + b := fun x y h => hf (by
    have : a * f x = a * f y := by linarith
    exact mul_left_cancel₀ ha.ne' this)
  have hrg : 0 < PathPersistence.range (fun i => a * f i + b) := by
    rw [range_affine ha]; positivity
  ext i
  rw [mem_significantPeaks hg hn hrg, mem_significantPeaks hf hn hr]
  have hpeak : IsPeak (fun i => a * f i + b) i ↔ IsPeak f i := by
    unfold IsPeak
    exact forall_congr' fun w => imp_congr_right fun _ => by
      constructor <;> intro h <;> nlinarith
  rw [hpeak]
  refine and_congr_right fun _ => ?_
  rw [range_affine ha]
  split_ifs <;> rw [prominence_affine ha, ← mul_assoc, mul_comm θ a, mul_assoc] <;>
    exact mul_le_mul_iff_of_pos_left ha

theorem mem_scanR_rev {i v : Fin (n + 1)} :
    v ∈ scanR (f ∘ Fin.rev) (Fin.rev i) ↔ Fin.rev v ∈ scanL f i := by
  rw [mem_scanR, mem_scanL]
  simp only [Fin.val_rev, Function.comp, Fin.rev_rev]
  have hv := v.isLt
  have hi := i.isLt
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨by omega, fun u hu1 hu2 => ?_⟩
    have := h2 (Fin.rev u) (by simp; omega) (by simp; omega)
    rwa [Fin.rev_rev] at this
  · rintro ⟨h1, h2⟩
    exact ⟨by omega, fun u hu1 hu2 => h2 (Fin.rev u) (by simp; omega) (by simp; omega)⟩

theorem mem_scanL_rev {i v : Fin (n + 1)} :
    v ∈ scanL (f ∘ Fin.rev) (Fin.rev i) ↔ Fin.rev v ∈ scanR f i := by
  rw [mem_scanL, mem_scanR]
  simp only [Fin.val_rev, Function.comp, Fin.rev_rev]
  have hv := v.isLt
  have hi := i.isLt
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨by omega, fun u hu1 hu2 => ?_⟩
    have := h2 (Fin.rev u) (by simp; omega) (by simp; omega)
    rwa [Fin.rev_rev] at this
  · rintro ⟨h1, h2⟩
    exact ⟨by omega, fun u hu1 hu2 => h2 (Fin.rev u) (by simp; omega) (by simp; omega)⟩

theorem floorR_rev (i : Fin (n + 1)) : floorR (f ∘ Fin.rev) (Fin.rev i) = floorL f i :=
  le_antisymm
    (le_floorL fun v hv => by
      have := floorR_le (mem_scanR_rev.2 (by rwa [Fin.rev_rev]) : Fin.rev v ∈ _)
      simpa using this)
    (le_floorR fun v hv => floorL_le (mem_scanR_rev.1 hv))

theorem floorL_rev (i : Fin (n + 1)) : floorL (f ∘ Fin.rev) (Fin.rev i) = floorR f i :=
  le_antisymm
    (le_floorR fun v hv => by
      have := floorL_le (mem_scanL_rev.2 (by rwa [Fin.rev_rev]) : Fin.rev v ∈ _)
      simpa using this)
    (le_floorL fun v hv => floorR_le (mem_scanL_rev.1 hv))

theorem bindsR_rev {i : Fin (n + 1)} :
    BindsR (f ∘ Fin.rev) (E.image Fin.rev) (Fin.rev i) ↔ BindsL f E i := by
  have hi := i.isLt
  unfold BindsR BindsL ReachesR ReachesL
  simp only [Function.comp, Fin.rev_rev, Fin.val_rev, Finset.mem_image]
  refine or_congr ⟨fun ⟨w, hw, h⟩ => ⟨Fin.rev w, by simp; omega, h⟩,
    fun ⟨w, hw, h⟩ => ⟨Fin.rev w, by simp; omega, by simpa using h⟩⟩ ?_
  refine and_congr (by omega) ⟨fun ⟨x, hx, he⟩ => ?_, fun h => ⟨0, h, Fin.rev_zero n⟩⟩
  rw [← Fin.rev_rev x, he, Fin.rev_last] at hx
  exact hx

theorem bindsL_rev {i : Fin (n + 1)} :
    BindsL (f ∘ Fin.rev) (E.image Fin.rev) (Fin.rev i) ↔ BindsR f E i := by
  have hi := i.isLt
  unfold BindsR BindsL ReachesR ReachesL
  simp only [Function.comp, Fin.rev_rev, Fin.val_rev, Finset.mem_image]
  refine or_congr ⟨fun ⟨w, hw, h⟩ => ⟨Fin.rev w, by simp; omega, h⟩,
    fun ⟨w, hw, h⟩ => ⟨Fin.rev w, by simp; omega, by simpa using h⟩⟩ ?_
  refine and_congr (by omega) ⟨fun ⟨x, hx, he⟩ => ?_, fun h => ⟨Fin.last n, h, Fin.rev_last n⟩⟩
  rw [← Fin.rev_rev x, he, Fin.rev_zero] at hx
  exact hx

theorem range_rev : PathPersistence.range (f ∘ Fin.rev) = PathPersistence.range f := by
  unfold PathPersistence.range
  congr 1
  · exact le_antisymm (Finset.sup'_le _ _ fun w _ => Finset.le_sup' f (Finset.mem_univ _))
      (Finset.sup'_le _ _ fun w _ => by
        have := Finset.le_sup' (f ∘ Fin.rev) (Finset.mem_univ (Fin.rev w))
        simpa using this)
  · exact le_antisymm
      (Finset.le_inf' _ _ fun w _ => by
        have := Finset.inf'_le (f ∘ Fin.rev) (Finset.mem_univ (Fin.rev w))
        simpa using this)
      (Finset.le_inf' _ _ fun w _ => Finset.inf'_le f (Finset.mem_univ _))

/-- **S72, reversal.** Reversing the list exchanges the two ends' roles and keeps every
prominence. -/
theorem prominence_rev (hf : Function.Injective f) (hE : ∀ v ∈ E, v = 0 ∨ v = Fin.last n)
    {i : Fin (n + 1)} (hi : i ∉ E) :
    prominence (f ∘ Fin.rev) (E.image Fin.rev) (Fin.rev i) = prominence f E i := by
  have hf' : Function.Injective (f ∘ Fin.rev) := hf.comp Fin.rev_injective
  have hE' : ∀ v ∈ E.image Fin.rev, v = 0 ∨ v = Fin.last n := by
    intro v hv
    obtain ⟨x, hx, rfl⟩ := Finset.mem_image.1 hv
    rcases hE x hx with rfl | rfl
    · exact Or.inr (Fin.rev_zero n)
    · exact Or.inl (Fin.rev_last n)
  have hi' : Fin.rev i ∉ E.image Fin.rev := by
    rw [Finset.mem_image]
    rintro ⟨x, hx, he⟩
    rw [Fin.rev_injective he] at hx
    exact hi hx
  rw [prominence_eq_deathLevel hf' hE' hi', prominence_eq_deathLevel hf hE hi]
  have hd : deathLevel (f ∘ Fin.rev) (E.image Fin.rev) (Fin.rev i) = deathLevel f E i := by
    obtain ⟨a11, a10, a01, a00⟩ := deathLevel_cases (f ∘ Fin.rev) (E.image Fin.rev) (Fin.rev i)
    obtain ⟨b11, b10, b01, b00⟩ := deathLevel_cases f E i
    by_cases hL : BindsL f E i <;> by_cases hR : BindsR f E i
    · rw [a11 (bindsL_rev.2 hR) (bindsR_rev.2 hL), b11 hL hR, floorL_rev, floorR_rev, max_comm]
    · rw [a01 (mt bindsL_rev.1 hR) (bindsR_rev.2 hL), b10 hL hR, floorR_rev]
    · rw [a10 (bindsL_rev.2 hR) (mt bindsR_rev.1 hL), b01 hL hR, floorL_rev]
    · rw [a00 (mt bindsL_rev.1 hR) (mt bindsR_rev.1 hL), b00 hL hR]
  rw [hd, range_rev]
  simp only [Function.comp, Fin.rev_rev]

end Invariance

/-! ### S73: a pair born on a monotone step leaves every other bar alone -/

section FoldBirth

variable {n : ℕ} (f : Fin (n + 1) → ℝ) (k : Fin n) (p v : ℝ)

/-- The list with `p, v` inserted between the positions `k` and `k + 1`. -/
noncomputable def insertPair (x : Fin (n + 3)) : ℝ :=
  if h : (x : ℕ) ≤ k then f ⟨x, by have := k.isLt; omega⟩
  else if (x : ℕ) = k + 1 then p
  else if (x : ℕ) = k + 2 then v
  else f ⟨x - 2, by have := x.isLt; omega⟩

/-- Where an old vertex goes. -/
def shiftPos (u : Fin (n + 1)) : Fin (n + 3) :=
  if (u : ℕ) ≤ k then ⟨u, by omega⟩ else ⟨u + 2, by omega⟩

variable {f k p v}

theorem val_shiftPos (u : Fin (n + 1)) :
    ((u : ℕ) ≤ k ∧ (shiftPos k u : ℕ) = u) ∨ ((k : ℕ) < u ∧ (shiftPos k u : ℕ) = u + 2) := by
  unfold shiftPos
  split_ifs with h
  · exact Or.inl ⟨h, rfl⟩
  · exact Or.inr ⟨by omega, rfl⟩

theorem insertPair_shift (u : Fin (n + 1)) : insertPair f k p v (shiftPos k u) = f u := by
  unfold insertPair
  rcases val_shiftPos (k := k) u with ⟨h1, h2⟩ | ⟨h1, h2⟩
  · rw [dif_pos (by omega)]
    congr 1
    exact Fin.ext h2
  · rw [dif_neg (by omega), if_neg (by omega), if_neg (by omega)]
    congr 1
    exact Fin.ext (by simp only [h2]; omega)

theorem insertPair_p {x : Fin (n + 3)} (hx : (x : ℕ) = k + 1) : insertPair f k p v x = p := by
  unfold insertPair
  rw [dif_neg (by omega), if_pos hx]

theorem insertPair_v {x : Fin (n + 3)} (hx : (x : ℕ) = k + 2) : insertPair f k p v x = v := by
  unfold insertPair
  rw [dif_neg (by omega), if_neg (by omega), if_pos hx]

theorem cases_insert (x : Fin (n + 3)) :
    (x : ℕ) = k + 1 ∨ (x : ℕ) = k + 2 ∨ ∃ u, shiftPos k u = x := by
  by_cases h1 : (x : ℕ) ≤ k
  · refine Or.inr (Or.inr ⟨⟨x, by have := k.isLt; omega⟩, Fin.ext ?_⟩)
    rcases val_shiftPos (k := k) ⟨x, by have := k.isLt; omega⟩ with ⟨_, h⟩ | ⟨h, -⟩
    · exact h
    · simp at h; omega
  · by_cases h2 : (x : ℕ) = k + 1
    · exact Or.inl h2
    · by_cases h3 : (x : ℕ) = k + 2
      · exact Or.inr (Or.inl h3)
      · refine Or.inr (Or.inr ⟨⟨x - 2, by have := x.isLt; omega⟩, Fin.ext ?_⟩)
        rcases val_shiftPos (k := k) ⟨x - 2, by have := x.isLt; omega⟩ with ⟨h, -⟩ | ⟨_, h⟩
        · simp at h; omega
        · simp only [h]; omega

theorem shiftPos_injective : Function.Injective (shiftPos k) := fun a b h => by
  have ha := val_shiftPos (k := k) a
  have hb := val_shiftPos (k := k) b
  have := congrArg Fin.val h
  exact Fin.ext (by omega)

variable (hk : f k.castSucc < v) (hvp : v < p) (hp : p < f k.succ)
include hk hvp hp

omit hk in
theorem shift_mem_scanR {u w : Fin (n + 1)} (hw : w ∈ scanR f u) :
    shiftPos k w ∈ scanR (insertPair f k p v) (shiftPos k u) := by
  obtain ⟨h1, h2⟩ := mem_scanR.1 hw
  have hu := val_shiftPos (k := k) u
  have hw' := val_shiftPos (k := k) w
  refine mem_scanR.2 ⟨by omega, fun x hx1 hx2 => ?_⟩
  rw [insertPair_shift]
  rcases cases_insert (k := k) x with hx | hx | ⟨y, rfl⟩
  · have := h2 k.succ (by simp; omega) (by simp; omega)
    rw [insertPair_p hx]
    linarith
  · have := h2 k.succ (by simp; omega) (by simp; omega)
    rw [insertPair_v hx]
    linarith
  · have hy := val_shiftPos (k := k) y
    rw [insertPair_shift]
    exact h2 y (by omega) (by omega)

omit hk in
theorem shift_mem_scanL {u w : Fin (n + 1)} (hw : w ∈ scanL f u) :
    shiftPos k w ∈ scanL (insertPair f k p v) (shiftPos k u) := by
  obtain ⟨h1, h2⟩ := mem_scanL.1 hw
  have hu := val_shiftPos (k := k) u
  have hw' := val_shiftPos (k := k) w
  have hku : (k : ℕ) + 1 ≤ u → (w : ℕ) ≤ k + 1 → f k.succ ≤ f u := fun h hwk => by
    rcases eq_or_lt_of_le h with h' | h'
    · rw [show k.succ = u from Fin.ext (by rw [Fin.val_succ]; omega)]
    · exact h2 k.succ (by rw [Fin.val_succ]; omega) (by rw [Fin.val_succ]; omega)
  refine mem_scanL.2 ⟨by omega, fun x hx1 hx2 => ?_⟩
  rw [insertPair_shift]
  rcases cases_insert (k := k) x with hx | hx | ⟨y, rfl⟩
  · have := hku (by omega) (by omega)
    rw [insertPair_p hx]
    linarith
  · have := hku (by omega) (by omega)
    rw [insertPair_v hx]
    linarith
  · have hy := val_shiftPos (k := k) y
    rw [insertPair_shift]
    exact h2 y (by omega) (by omega)

theorem floorR_insert (u : Fin (n + 1)) :
    floorR (insertPair f k p v) (shiftPos k u) = floorR f u := by
  have hu := val_shiftPos (k := k) u
  apply le_antisymm
  · obtain ⟨w₀, hw₀, he⟩ := Finset.exists_mem_eq_inf' ⟨u, self_mem_scanR f u⟩ f
    have := floorR_le (shift_mem_scanR hvp hp hw₀)
    rw [insertPair_shift] at this
    exact this.trans_eq he.symm
  · refine le_floorR fun x hx => ?_
    obtain ⟨hx1, hx2⟩ := mem_scanR.1 hx
    have hkm : (k : ℕ) + 1 ≤ x → (x : ℕ) ≤ k + 2 → (shiftPos k u : ℕ) < x →
        k.castSucc ∈ scanR f u := fun hy1 hy2 hy3 => mem_scanR.2 ⟨by rw [Fin.val_castSucc]; omega,
      fun z hz1 hz2 => by
        have hz := val_shiftPos (k := k) z
        rw [Fin.val_castSucc] at hz2
        have := hx2 (shiftPos k z) (by omega) (by omega)
        rwa [insertPair_shift, insertPair_shift] at this⟩
    rcases cases_insert (k := k) x with h | h | ⟨y, rfl⟩
    · have hx0 : (shiftPos k u : ℕ) < x := by
        rcases eq_or_lt_of_le hx1 with he | he
        · exfalso; omega
        · exact he
      have := floorR_le (hkm (by omega) (by omega) hx0)
      rw [insertPair_p h]
      linarith
    · have hx0 : (shiftPos k u : ℕ) < x := by
        rcases eq_or_lt_of_le hx1 with he | he
        · exfalso; omega
        · exact he
      have := floorR_le (hkm (by omega) (by omega) hx0)
      rw [insertPair_v h]
      linarith
    · have hy := val_shiftPos (k := k) y
      rw [insertPair_shift]
      refine floorR_le (mem_scanR.2 ⟨by omega, fun z hz1 hz2 => ?_⟩)
      have hz := val_shiftPos (k := k) z
      have := hx2 (shiftPos k z) (by omega) (by omega)
      rwa [insertPair_shift, insertPair_shift] at this

theorem floorL_insert (u : Fin (n + 1)) :
    floorL (insertPair f k p v) (shiftPos k u) = floorL f u := by
  have hu := val_shiftPos (k := k) u
  apply le_antisymm
  · obtain ⟨w₀, hw₀, he⟩ := Finset.exists_mem_eq_inf' ⟨u, self_mem_scanL f u⟩ f
    have := floorL_le (shift_mem_scanL hvp hp hw₀)
    rw [insertPair_shift] at this
    exact this.trans_eq he.symm
  · refine le_floorL fun x hx => ?_
    obtain ⟨hx1, hx2⟩ := mem_scanL.1 hx
    have hkm : (k : ℕ) + 1 ≤ x → (x : ℕ) ≤ k + 2 → (x : ℕ) < shiftPos k u →
        k.castSucc ∈ scanL f u := fun hy1 hy2 hy3 => by
      have hku : (k : ℕ) < u := by omega
      have hsk : f k.succ ≤ f u := by
        rcases eq_or_lt_of_le (show (k : ℕ) + 1 ≤ u by omega) with h' | h'
        · rw [show k.succ = u from Fin.ext (by rw [Fin.val_succ]; omega)]
        · have hs := val_shiftPos (k := k) k.succ
          rw [Fin.val_succ] at hs
          have := hx2 (shiftPos k k.succ) (by omega) (by omega)
          rwa [insertPair_shift, insertPair_shift] at this
      refine mem_scanL.2 ⟨by rw [Fin.val_castSucc]; omega, fun z hz1 hz2 => ?_⟩
      rw [Fin.val_castSucc] at hz1
      rcases eq_or_lt_of_le hz1 with he | he
      · rw [show z = k.castSucc from Fin.ext (by rw [Fin.val_castSucc]; omega)]
        linarith
      · have hz := val_shiftPos (k := k) z
        have := hx2 (shiftPos k z) (by omega) (by omega)
        rwa [insertPair_shift, insertPair_shift] at this
    rcases cases_insert (k := k) x with h | h | ⟨y, rfl⟩
    · have hx0 : (x : ℕ) < shiftPos k u := by
        rcases eq_or_lt_of_le hx1 with he | he
        · exfalso; omega
        · exact he
      have := floorL_le (hkm (by omega) (by omega) hx0)
      rw [insertPair_p h]
      linarith
    · have hx0 : (x : ℕ) < shiftPos k u := by
        rcases eq_or_lt_of_le hx1 with he | he
        · exfalso; omega
        · exact he
      have := floorL_le (hkm (by omega) (by omega) hx0)
      rw [insertPair_v h]
      linarith
    · have hy := val_shiftPos (k := k) y
      rw [insertPair_shift]
      refine floorL_le (mem_scanL.2 ⟨by omega, fun z hz1 hz2 => ?_⟩)
      have hz := val_shiftPos (k := k) z
      have := hx2 (shiftPos k z) (by omega) (by omega)
      rwa [insertPair_shift, insertPair_shift] at this

omit hk in
theorem reachesR_insert (u : Fin (n + 1)) :
    ReachesR (insertPair f k p v) (shiftPos k u) ↔ ReachesR f u := by
  have hu := val_shiftPos (k := k) u
  constructor
  · rintro ⟨x, hx, hgt⟩
    rw [insertPair_shift] at hgt
    rcases cases_insert (k := k) x with h | h | ⟨y, rfl⟩
    · rw [insertPair_p h] at hgt
      exact ⟨k.succ, by simp; omega, by linarith⟩
    · rw [insertPair_v h] at hgt
      exact ⟨k.succ, by simp; omega, by linarith⟩
    · have hy := val_shiftPos (k := k) y
      rw [insertPair_shift] at hgt
      exact ⟨y, by omega, hgt⟩
  · rintro ⟨w, hw, hgt⟩
    have hw' := val_shiftPos (k := k) w
    exact ⟨shiftPos k w, by omega, by rw [insertPair_shift, insertPair_shift]; exact hgt⟩

omit hk in
theorem reachesL_insert (u : Fin (n + 1)) :
    ReachesL (insertPair f k p v) (shiftPos k u) ↔ ReachesL f u := by
  have hu := val_shiftPos (k := k) u
  constructor
  · rintro ⟨x, hx, hgt⟩
    rw [insertPair_shift] at hgt
    have hlt : ∀ q, q < f k.succ → f u < q → (k : ℕ) + 1 ≤ u → ReachesL f u := by
      intro q hq hq' hu1
      rcases eq_or_lt_of_le hu1 with he | he
      · exfalso
        rw [show u = k.succ from Fin.ext (by rw [Fin.val_succ]; omega)] at hq'
        linarith
      · exact ⟨k.succ, by rw [Fin.val_succ]; omega, by linarith⟩
    rcases cases_insert (k := k) x with h | h | ⟨y, rfl⟩
    · rw [insertPair_p h] at hgt
      exact hlt p hp hgt (by omega)
    · rw [insertPair_v h] at hgt
      exact hlt v (by linarith) hgt (by omega)
    · have hy := val_shiftPos (k := k) y
      rw [insertPair_shift] at hgt
      exact ⟨y, by omega, hgt⟩
  · rintro ⟨w, hw, hgt⟩
    have hw' := val_shiftPos (k := k) w
    exact ⟨shiftPos k w, by omega, by rw [insertPair_shift, insertPair_shift]; exact hgt⟩

omit hk hvp hp in
theorem shiftPos_zero : shiftPos k (0 : Fin (n + 1)) = 0 := by
  unfold shiftPos
  rw [if_pos (by simp)]
  rfl

omit hk hvp hp in
theorem shiftPos_last : shiftPos k (Fin.last n) = Fin.last (n + 2) := by
  unfold shiftPos
  rw [if_neg (by have := k.isLt; simp only [Fin.val_last]; omega)]
  ext
  simp

theorem deathLevel_insert {E : Finset (Fin (n + 1))} (u : Fin (n + 1)) :
    deathLevel (insertPair f k p v) (E.image (shiftPos k)) (shiftPos k u) = deathLevel f E u := by
  have hu := val_shiftPos (k := k) u
  have hmem : ∀ w, shiftPos k w ∈ E.image (shiftPos k) ↔ w ∈ E := fun w =>
    ⟨fun h => by
      obtain ⟨y, hy, he⟩ := Finset.mem_image.1 h
      rwa [shiftPos_injective he] at hy, fun h => Finset.mem_image_of_mem _ h⟩
  have hbL : BindsL (insertPair f k p v) (E.image (shiftPos k)) (shiftPos k u) ↔ BindsL f E u := by
    unfold BindsL
    rw [reachesL_insert hvp hp, ← shiftPos_zero (k := k), hmem]
    exact or_congr Iff.rfl (and_congr (by omega) Iff.rfl)
  have hbR : BindsR (insertPair f k p v) (E.image (shiftPos k)) (shiftPos k u) ↔ BindsR f E u := by
    unfold BindsR
    rw [reachesR_insert hvp hp, ← shiftPos_last (k := k), hmem]
    exact or_congr Iff.rfl (and_congr (by have := u.isLt; omega) Iff.rfl)
  obtain ⟨a11, a10, a01, a00⟩ :=
    deathLevel_cases (insertPair f k p v) (E.image (shiftPos k)) (shiftPos k u)
  obtain ⟨b11, b10, b01, b00⟩ := deathLevel_cases f E u
  by_cases hL : BindsL f E u <;> by_cases hR : BindsR f E u
  · rw [a11 (hbL.2 hL) (hbR.2 hR), b11 hL hR, floorL_insert hk hvp hp, floorR_insert hk hvp hp]
  · rw [a10 (hbL.2 hL) (mt hbR.1 hR), b10 hL hR, floorL_insert hk hvp hp]
  · rw [a01 (mt hbL.1 hL) (hbR.2 hR), b01 hL hR, floorR_insert hk hvp hp]
  · rw [a00 (mt hbL.1 hL) (mt hbR.1 hR), b00 hL hR]

/-- The new peak: inserted at `k + 1`. -/
def newPeak (k : Fin n) : Fin (n + 3) := ⟨k + 1, by omega⟩

/-- **S73.** In the new list, under every `E`, the vertex of value `p` has death level `v`. -/
theorem deathLevel_newPeak (E : Finset (Fin (n + 1))) :
    deathLevel (insertPair f k p v) (E.image (shiftPos k)) (newPeak k) = some v := by
  have hgk : (insertPair f k p v) ⟨k, by omega⟩ = f k.castSucc := by
    have := insertPair_shift (f := f) (k := k) (p := p) (v := v) k.castSucc
    have hs := val_shiftPos (k := k) k.castSucc
    rw [show shiftPos k k.castSucc = ⟨k, by omega⟩ from Fin.ext (by simp at hs ⊢; omega)] at this
    exact this
  have hg3 : (insertPair f k p v) ⟨k + 3, by omega⟩ = f k.succ := by
    have := insertPair_shift (f := f) (k := k) (p := p) (v := v) k.succ
    have hs := val_shiftPos (k := k) k.succ
    rw [show shiftPos k k.succ = ⟨k + 3, by omega⟩ from Fin.ext (by simp at hs ⊢; omega)] at this
    exact this
  have hgp : (insertPair f k p v) (newPeak k) = p := insertPair_p rfl
  have hR : ReachesR (insertPair f k p v) (newPeak k) :=
    ⟨⟨k + 3, by omega⟩, by simp [newPeak], by rw [hgp, hg3]; exact hp⟩
  have hbR : BindsR (insertPair f k p v) (E.image (shiftPos k)) (newPeak k) := Or.inl hR
  have hfR : floorR (insertPair f k p v) (newPeak k) = v := by
    have hvm : (⟨k + 2, by omega⟩ : Fin (n + 3)) ∈ scanR (insertPair f k p v) (newPeak k) :=
      mem_scanR.2 ⟨by simp [newPeak], fun z hz1 hz2 => by
        rw [hgp, insertPair_v (by simp [newPeak] at hz1 hz2 ⊢; omega)]
        exact hvp.le⟩
    refine le_antisymm ((floorR_le hvm).trans_eq (insertPair_v rfl)) (le_floorR fun z hz => ?_)
    obtain ⟨hz1, hz2⟩ := mem_scanR.1 hz
    simp only [newPeak] at hz1
    rcases eq_or_lt_of_le hz1 with he | he
    · rw [show z = newPeak k from Fin.ext he.symm, hgp]
      exact hvp.le
    · rcases eq_or_lt_of_le (show (k : ℕ) + 2 ≤ z by omega) with he' | he'
      · rw [insertPair_v he'.symm]
      · exfalso
        have := hz2 ⟨k + 3, by omega⟩ (by simp [newPeak]) (by simp; omega)
        rw [hg3, hgp] at this
        linarith
  have hfL : floorL (insertPair f k p v) (newPeak k) < v := by
    have hkm : (⟨k, by omega⟩ : Fin (n + 3)) ∈ scanL (insertPair f k p v) (newPeak k) :=
      mem_scanL.2 ⟨by simp [newPeak], fun z hz1 hz2 => by
        rw [hgp, show z = ⟨k, by omega⟩ from Fin.ext (by simp [newPeak] at hz1 hz2 ⊢; omega),
          hgk]
        linarith⟩
    calc floorL (insertPair f k p v) (newPeak k) ≤
        (insertPair f k p v) ⟨k, by omega⟩ := floorL_le hkm
      _ = f k.castSucc := hgk
      _ < v := hk
  unfold deathLevel
  by_cases hbL : BindsL (insertPair f k p v) (E.image (shiftPos k)) (newPeak k)
  · rw [if_pos hbL, if_pos hbR, hfR, max_eq_right hfL.le]
  · rw [if_neg hbL, if_pos hbR, hfR]

/-- **S73, the count.** If the pair's height `p − v` is below the gate and the gate is positive,
the gated count is unchanged by the birth. -/
theorem gatedCount_insert {E : Finset (Fin (n + 1))} (hf : Function.Injective f)
    (hE : ∀ w ∈ E, w = 0 ∨ w = Fin.last n)
    (hreg : Function.Injective (insertPair f k p v)) {θ : ℝ}
    (hpv : p - v < θ * PathPersistence.range f) :
    gatedCount (insertPair f k p v) (E.image (shiftPos k)) θ = gatedCount f E θ := by
  classical
  obtain ⟨a, -, ha⟩ := exists_max_image univ f univ_nonempty
  obtain ⟨b, -, hb⟩ := exists_min_image univ f univ_nonempty
  have hlo : f b ≤ f k.castSucc := hb _ (mem_univ _)
  have hhi : f k.succ ≤ f a := ha _ (mem_univ _)
  have hval : ∀ x, f b ≤ (insertPair f k p v) x ∧ (insertPair f k p v) x ≤ f a := by
    intro x
    rcases cases_insert (k := k) x with h | h | ⟨y, rfl⟩
    · rw [insertPair_p h]
      constructor <;> linarith
    · rw [insertPair_v h]
      constructor <;> linarith
    · rw [insertPair_shift]
      exact ⟨hb y (mem_univ _), ha y (mem_univ _)⟩
  have hrange : PathPersistence.range (insertPair f k p v) = PathPersistence.range f := by
    rw [range_of_bounds (a := shiftPos k a) (b := shiftPos k b)
        (fun x => by rw [insertPair_shift]; exact (hval x).2)
        (fun x => by rw [insertPair_shift]; exact (hval x).1),
      insertPair_shift, insertPair_shift,
      range_of_bounds (fun w => ha w (mem_univ w)) (fun w => hb w (mem_univ w))]
  have hE' : ∀ x ∈ E.image (shiftPos k), x = 0 ∨ x = Fin.last (n + 2) := by
    intro x hx
    obtain ⟨y, hy, rfl⟩ := Finset.mem_image.1 hx
    rcases hE y hy with rfl | rfl
    · exact Or.inl shiftPos_zero
    · exact Or.inr shiftPos_last
  have hnot : ∀ x : Fin (n + 3), ((x : ℕ) = k + 1 ∨ (x : ℕ) = k + 2) →
      x ∉ E.image (shiftPos k) := by
    intro x hx hm
    obtain ⟨y, -, rfl⟩ := Finset.mem_image.1 hm
    have := val_shiftPos (k := k) y
    omega
  have hprom : ∀ u, u ∉ E → prominence (insertPair f k p v) (E.image (shiftPos k)) (shiftPos k u) =
      prominence f E u := by
    intro u hu
    have hu' : shiftPos k u ∉ E.image (shiftPos k) := fun h => by
      obtain ⟨y, hy, he⟩ := Finset.mem_image.1 h
      rw [shiftPos_injective he] at hy
      exact hu hy
    rw [prominence_eq_deathLevel hreg hE' hu', prominence_eq_deathLevel hf hE hu,
      deathLevel_insert hk hvp hp, hrange, insertPair_shift]
  have hpeak : prominence (insertPair f k p v) (E.image (shiftPos k)) (newPeak k) = p - v := by
    rw [prominence_eq_deathLevel hreg hE' (hnot _ (Or.inl rfl)), deathLevel_newPeak hk hvp hp]
    change (insertPair f k p v) (newPeak k) - v = p - v
    rw [insertPair_p rfl]
  have hvalley : prominence (insertPair f k p v) (E.image (shiftPos k)) ⟨k + 2, by omega⟩ = 0 := by
    refine prominence_eq_zero hreg hE' (hnot _ (Or.inr rfl)) fun hpk => ?_
    have := hpk (newPeak k) (Or.inl rfl)
    rw [insertPair_p rfl, insertPair_v rfl] at this
    linarith
  unfold gatedCount
  rw [hrange]
  have hfil : (univ.filter fun x => x ∉ E.image (shiftPos k) ∧
      θ * PathPersistence.range f ≤ prominence (insertPair f k p v) (E.image (shiftPos k)) x) =
      (univ.filter fun u => u ∉ E ∧ θ * PathPersistence.range f ≤ prominence f E u).image
        (shiftPos k) := by
    ext x
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_image]
    constructor
    · rintro ⟨hx, hge⟩
      rcases cases_insert (k := k) x with h | h | ⟨u, rfl⟩
      · rw [show x = newPeak k from Fin.ext h, hpeak] at hge
        linarith
      · rw [show x = ⟨k + 2, by omega⟩ from Fin.ext h, hvalley] at hge
        linarith
      · have hu : u ∉ E := fun h' => hx ⟨u, h', rfl⟩
        exact ⟨u, ⟨hu, by rwa [hprom u hu] at hge⟩, rfl⟩
    · rintro ⟨u, ⟨hu, hge⟩, rfl⟩
      refine ⟨fun h => ?_, by rwa [hprom u hu]⟩
      obtain ⟨y, hy, he⟩ := h
      rw [shiftPos_injective he] at hy
      exact hu hy
  rw [hfil, Finset.card_image_of_injective _ shiftPos_injective]

end FoldBirth

/-! ### S73 on a falling step, and with S48b on a cubic piece -/

section FallingStep

variable {n : ℕ} {f : Fin (n + 1) → ℝ} {k : Fin n} {v p : ℝ}

/-- Reversal keeps the death level, with the cut ends reflected. -/
theorem deathLevel_rev {E : Finset (Fin (n + 1))} (i : Fin (n + 1)) :
    deathLevel (f ∘ Fin.rev) (E.image Fin.rev) (Fin.rev i) = deathLevel f E i := by
  obtain ⟨a11, a10, a01, a00⟩ := deathLevel_cases (f ∘ Fin.rev) (E.image Fin.rev) (Fin.rev i)
  obtain ⟨b11, b10, b01, b00⟩ := deathLevel_cases f E i
  by_cases hL : BindsL f E i <;> by_cases hR : BindsR f E i
  · rw [a11 (bindsL_rev.2 hR) (bindsR_rev.2 hL), b11 hL hR, floorL_rev, floorR_rev, max_comm]
  · rw [a01 (mt bindsL_rev.1 hR) (bindsR_rev.2 hL), b10 hL hR, floorR_rev]
  · rw [a10 (bindsL_rev.2 hR) (mt bindsR_rev.1 hL), b01 hL hR, floorL_rev]
  · rw [a00 (mt bindsL_rev.1 hR) (mt bindsR_rev.1 hL), b00 hL hR]

variable (f k v p) in
/-- The list with `v, p` inserted between the positions `k` and `k + 1` of a falling step: the
rising-step insertion into the reversed list, reversed. -/
noncomputable def insertPairFall : Fin (n + 3) → ℝ :=
  insertPair (f ∘ Fin.rev) (Fin.rev k) p v ∘ Fin.rev

variable (k) in
/-- Where an old vertex goes. -/
def shiftFall (u : Fin (n + 1)) : Fin (n + 3) := Fin.rev (shiftPos (Fin.rev k) (Fin.rev u))

theorem val_shiftFall (u : Fin (n + 1)) :
    ((u : ℕ) ≤ k ∧ (shiftFall k u : ℕ) = u) ∨ ((k : ℕ) < u ∧ (shiftFall k u : ℕ) = u + 2) := by
  have h := val_shiftPos (k := Fin.rev k) (Fin.rev u)
  have hu := u.isLt
  have hk := k.isLt
  simp only [Fin.val_rev] at h
  unfold shiftFall
  rw [Fin.val_rev]
  omega

theorem insertPairFall_v : insertPairFall f k v p ⟨k + 1, by omega⟩ = v := by
  unfold insertPairFall
  have hx : ((Fin.rev (⟨k + 1, by omega⟩ : Fin (n + 3)) : Fin (n + 3)) : ℕ) =
      (Fin.rev k : ℕ) + 2 := by
    simp only [Fin.val_rev]
    have := k.isLt
    omega
  exact insertPair_v hx

theorem insertPairFall_p : insertPairFall f k v p ⟨k + 2, by omega⟩ = p := by
  unfold insertPairFall
  have hx : ((Fin.rev (⟨k + 2, by omega⟩ : Fin (n + 3)) : Fin (n + 3)) : ℕ) =
      (Fin.rev k : ℕ) + 1 := by
    simp only [Fin.val_rev]
    have := k.isLt
    omega
  exact insertPair_p hx

theorem insertPairFall_shift (u : Fin (n + 1)) : insertPairFall f k v p (shiftFall k u) = f u := by
  unfold insertPairFall shiftFall
  simp only [Function.comp, Fin.rev_rev, insertPair_shift]

/-- **S73 on a falling step.** Insert `v, p` with `f_{k+1} < v < p < f_k`: under every `E`, the
new peak of value `p` has death level `v`. -/
theorem deathLevel_newPeak_fall (hk : f k.succ < v) (hvp : v < p) (hp : p < f k.castSucc)
    (E : Finset (Fin (n + 1))) :
    deathLevel (insertPairFall f k v p)
      (((E.image Fin.rev).image (shiftPos (Fin.rev k))).image Fin.rev) ⟨k + 2, by omega⟩ =
      some v := by
  have hpos : (⟨k + 2, by omega⟩ : Fin (n + 3)) = Fin.rev (newPeak (Fin.rev k)) := by
    ext
    simp only [newPeak, Fin.val_rev]
    have := k.isLt
    omega
  rw [hpos]
  unfold insertPairFall
  rw [deathLevel_rev]
  refine deathLevel_newPeak ?_ hvp ?_ (E.image Fin.rev)
  · simpa [Function.comp, Fin.rev_castSucc] using hk
  · simpa [Function.comp, Fin.rev_succ] using hp

/-- **S73 on a falling step.** Every old vertex keeps its death level. -/
theorem deathLevel_insert_fall (hk : f k.succ < v) (hvp : v < p) (hp : p < f k.castSucc)
    {E : Finset (Fin (n + 1))} (u : Fin (n + 1)) :
    deathLevel (insertPairFall f k v p)
      (((E.image Fin.rev).image (shiftPos (Fin.rev k))).image Fin.rev) (shiftFall k u) =
      deathLevel f E u := by
  unfold insertPairFall shiftFall
  rw [deathLevel_rev, deathLevel_insert (by simpa [Function.comp, Fin.rev_castSucc] using hk) hvp
    (by simpa [Function.comp, Fin.rev_succ] using hp), deathLevel_rev]

end FallingStep

section CubicBirth

variable {n : ℕ} {f : Fin (n + 1) → ℝ} {k : Fin n}

/-- **S73 with S48b.** A pair born on a cubic piece with `A > 0` and `Δ > 0`: its peak and valley
are the cubic's values at its two critical points, their difference is `Δ√Δ/(6A²)`, and the gated
count is unchanged while that is below the gate. -/
theorem gatedCount_insert_cubic {A B C d θ : ℝ} (hA : 0 < A) (hΔ : 0 < discrim A B C)
    {E : Finset (Fin (n + 1))} (hf : Function.Injective f) (hE : ∀ w ∈ E, w = 0 ∨ w = Fin.last n)
    (hk : f k.castSucc < cubicOf A B C d (vertex A B + halfGap A B C))
    (hp : cubicOf A B C d (vertex A B - halfGap A B C) < f k.succ)
    (hreg : Function.Injective (insertPair f k (cubicOf A B C d (vertex A B - halfGap A B C))
      (cubicOf A B C d (vertex A B + halfGap A B C))))
    (hgate : discrim A B C * Real.sqrt (discrim A B C) / (6 * A ^ 2) <
      θ * PathPersistence.range f) :
    gatedCount (insertPair f k (cubicOf A B C d (vertex A B - halfGap A B C))
        (cubicOf A B C d (vertex A B + halfGap A B C))) (E.image (shiftPos k)) θ =
      gatedCount f E θ := by
  have hgap := cubicOf_root_gap hA.ne' hΔ.le d
  have h6 : 6 * A * |A| = 6 * A ^ 2 := by rw [abs_of_pos hA]; ring
  rw [h6] at hgap
  have hpos : 0 < discrim A B C * Real.sqrt (discrim A B C) / (6 * A ^ 2) := by positivity
  exact gatedCount_insert hk (by linarith) hp hf hE hreg (by rw [hgap]; exact hgate)

end CubicBirth

/-! ### The code's count is locally constant (MP-3 on lists) -/

section CodedCount

open Topology

variable {n : ℕ} {f : Fin (n + 1) → ℝ}

/-- The cut ends the code's convention uses at `i`: both inside the list, none at an end. -/
noncomputable def cutSetAt (n : ℕ) (i : Fin (n + 1)) : Finset (Fin (n + 1)) :=
  if 0 < (i : ℕ) ∧ (i : ℕ) < n then {0, Fin.last n} else ∅

theorem sameOrder_injective {g : Fin (n + 1) → ℝ} (hf : Function.Injective f)
    (h : SameOrder f g) : Function.Injective g := fun a b hab => hf (by
  rcases lt_trichotomy (f a) (f b) with hlt | heq | hgt
  · exact absurd hab ((h a b).1 hlt).ne
  · exact heq
  · exact absurd hab ((h b a).1 hgt).ne')

theorem isPeak_iff_of_sameOrder {g : Fin (n + 1) → ℝ} (h : SameOrder f g) (i : Fin (n + 1)) :
    IsPeak g i ↔ IsPeak f i :=
  forall_congr' fun w => imp_congr_right fun _ => (h w i).symm

theorem eventually_sameOrder (hf : Function.Injective f) : ∀ᶠ g in 𝓝 f, SameOrder f g := by
  have hmono : ∀ᶠ g in 𝓝 f, ∀ a b : Fin (n + 1), f a < f b → g a < g b := by
    refine Filter.eventually_all.2 fun a => Filter.eventually_all.2 fun b => ?_
    by_cases hab : f a < f b
    · exact ((continuous_apply a).continuousAt.eventually_lt
        (continuous_apply b).continuousAt hab).mono fun g hg _ => hg
    · exact Filter.Eventually.of_forall fun g h => absurd h hab
  refine hmono.mono fun g hg a b => ⟨hg a b, fun h => ?_⟩
  by_contra hn
  rcases lt_or_eq_of_le (not_lt.1 hn) with hlt | heq
  · exact lt_asymm h (hg b a hlt)
  · rw [hf heq] at h
    exact lt_irrefl _ h

/-- **MP-3 on lists, the code's count.** At a regular list of positive range where no strict local
maximum's coded prominence equals the gate times the range, `SignificantPeakCount` is locally
constant. The coded prominence is the both-cut one inside and the both-closed one at an end
(S70), written through `cutSetAt`. -/
theorem significantPeakCount_eventually_eq (hf : Function.Injective f) (hn : 0 < n)
    (hr : 0 < PathPersistence.range f) (θ : ℝ)
    (hθ : ∀ i, IsPeak f i → prominence f (cutSetAt n i) i ≠ θ * PathPersistence.range f) :
    ∀ᶠ g in 𝓝 f, significantPeakCount g θ = significantPeakCount f θ := by
  classical
  have hsame := eventually_sameOrder hf
  have hc : Continuous fun g : Fin (n + 1) → ℝ => g (argmax f) - g (argmin f) := by fun_prop
  have hpos : ∀ᶠ g in 𝓝 f, 0 < PathPersistence.range g := by
    have h0 : (fun _ : Fin (n + 1) → ℝ => (0 : ℝ)) f < f (argmax f) - f (argmin f) := by
      rw [← range_eq_of_sameOrder SameOrder.rfl]
      exact hr
    filter_upwards [hsame, continuousAt_const.eventually_lt hc.continuousAt h0] with g hg h
    rw [range_eq_of_sameOrder hg]
    exact h
  have hgate : ∀ i, ∀ᶠ g in 𝓝 f, IsPeak f i →
      (θ * (g (argmax f) - g (argmin f)) ≤
          g (promTop f (cutSetAt n i) i) - g (promBot f (cutSetAt n i) i) ↔
        θ * PathPersistence.range f ≤ prominence f (cutSetAt n i) i) := by
    intro i
    by_cases hi : IsPeak f i
    · have h1 := hθ i hi
      rw [prominence_eq_coords SameOrder.rfl i, range_eq_of_sameOrder SameOrder.rfl] at h1 ⊢
      have hc1 : Continuous fun g : Fin (n + 1) → ℝ => θ * (g (argmax f) - g (argmin f)) := by
        fun_prop
      have hc2 : Continuous fun g : Fin (n + 1) → ℝ =>
          g (promTop f (cutSetAt n i) i) - g (promBot f (cutSetAt n i) i) := by fun_prop
      rcases lt_or_gt_of_ne h1 with hlt | hgt
      · exact (hc2.continuousAt.eventually_lt hc1.continuousAt hlt).mono fun g hg _ =>
          ⟨fun h => absurd h (not_le.2 hg), fun h => absurd h (not_le.2 hlt)⟩
      · exact (hc1.continuousAt.eventually_lt hc2.continuousAt hgt).mono fun g hg _ =>
          ⟨fun _ => hgt.le, fun _ => hg.le⟩
    · exact Filter.Eventually.of_forall fun _ h => absurd h hi
  filter_upwards [hsame, hpos, Filter.eventually_all.2 hgate] with g hg hgpos hgall
  unfold significantPeakCount
  congr 1
  ext i
  rw [mem_significantPeaks (sameOrder_injective hf hg) hn hgpos, mem_significantPeaks hf hn hr,
    isPeak_iff_of_sameOrder hg]
  refine and_congr_right fun hp => ?_
  have hcut : ∀ h : Fin (n + 1) → ℝ,
      (if 0 < (i : ℕ) ∧ (i : ℕ) < n then prominence h {0, Fin.last n} i else prominence h ∅ i) =
        prominence h (cutSetAt n i) i := fun h => by
    unfold cutSetAt
    split_ifs <;> rfl
  rw [hcut, hcut, prominence_eq_coords hg, range_eq_of_sameOrder hg]
  exact hgall i hp

end CodedCount

/-! ### Witnesses -/

section Witnesses

open Topology

/-- S68b: in `(0, 10, 9)` with both ends closed the top never dies. -/
example : ¬ ∃ b, RelativePersistence.IsLow (pathOrder topList ∅).R₀
    ((pathOrder topList ∅).vtx 1) b :=
  (survives_iff_closed topList_injective (pathOrder topList ∅).isReduction 1).2
    (fun w => by fin_cases w <;> norm_num [topList])

/-- S68b: with the left end cut, every other vertex dies. -/
example : ∃ b, RelativePersistence.IsLow (pathOrder topList {0}).R₀
    ((pathOrder topList {0}).vtx 1) b :=
  dies_of_cut topList_injective ⟨0, Finset.mem_singleton_self 0⟩
    (pathOrder topList {0}).isReduction (by simp)

/-- S68c: the left end of `(0, 10, 9)` is no peak, so its prominence is zero. -/
example : prominence topList ∅ 0 = 0 :=
  prominence_eq_zero topList_injective (fun v hv => absurd hv (Finset.notMem_empty v))
    (Finset.notMem_empty _) fun h => by
      have := h 1 (Or.inr rfl)
      norm_num [topList] at this

/-- S69 on `(0, 10, 9)` with both ends cut: the top dies, at level `9`. -/
example : deathLevel topList {0, Fin.last 2} 1 = some 9 ∧
    ((∃ b, RelativePersistence.IsLow (pathOrder topList {0, Fin.last 2}).R₀
      ((pathOrder topList {0, Fin.last 2}).vtx 1) b) ↔
      (deathLevel topList {0, Fin.last 2} 1).isSome) := by
  refine ⟨?_, (barcode_eq_scan topList_injective cutEnds_sub
    (pathOrder topList {0, Fin.last 2}).isReduction (by simp)).1⟩
  rw [deathLevel_both_cut (by simp) (by simp),
    floorL_one (by simp [topList]) (by simp [topList])
      (fun v => by fin_cases v <;> simp [topList]), floorR_top]
  norm_num

/-- S74a: an affine image has the same filtration order. -/
example : pathOrder topList {0} = pathOrder (fun i => 2 * topList i + 1) {0} :=
  pathOrder_eq (sameOrder_affine two_pos)

/-- S74b: near `(0, 10, 9)`, with both ends cut, the count at the gate `½` is constant. -/
example : ∀ᶠ g in 𝓝 topList,
    gatedCount g {0, Fin.last 2} (1 / 2) = gatedCount topList {0, Fin.last 2} (1 / 2) := by
  refine gatedCount_eventually_eq topList_injective _ fun i hi => ?_
  fin_cases i
  · simp at hi
  · change prominence topList {0, Fin.last 2} 1 ≠ 1 / 2 * PathPersistence.range topList
    rw [global_max_cut.1, global_max_cut.2]
    norm_num
  · simp at hi

/-- S70c: at the top of `(0, 10, 9)` the coded prominence `1` is below the closed one. -/
example : codedProminence topList 1 ≤ (prominence topList ∅ 1 : EReal) :=
  (codedProminence_le_closed topList_injective topList_peak (by simp) (by simp)).1

/-- S70d: the top of `(0, 10, 9)` passes the gate `1/20` of the code. -/
example : (1 : Fin 3) ∈ significantPeaks topList (1 / 20) := by
  rw [mem_significantPeaks topList_injective two_pos (by rw [global_max_cut.2]; norm_num)]
  refine ⟨topList_peak, ?_⟩
  rw [if_pos ⟨by simp, by simp⟩, global_max_cut.1, global_max_cut.2]
  norm_num

/-- S72: doubling the list doubles the prominence, and reversal keeps it. -/
example : prominence (fun i => 2 * topList i + 1) {0, Fin.last 2} 1 = 2 ∧
    prominence (topList ∘ Fin.rev) (({0, Fin.last 2} : Finset (Fin 3)).image Fin.rev)
      (Fin.rev 1) = 1 := by
  refine ⟨by rw [prominence_affine two_pos, global_max_cut.1]; norm_num, ?_⟩
  exact (prominence_rev topList_injective cutEnds_sub (by simp)).trans global_max_cut.1

/-- S73: inserting `2, 1` into `(0, 3)` gives a peak of value `2` that dies at `1`. -/
example (E : Finset (Fin 2)) :
    deathLevel (insertPair ![(0 : ℝ), 3] 0 2 1) (E.image (shiftPos 0)) (newPeak 0) = some 1 :=
  deathLevel_newPeak (by simp) (by norm_num) (by simp; norm_num) E

/-- S73's count: with `2, 1` inserted into `(0, 3)` and the gate `½` (so `½·3 > 2 − 1`), the
gated count is unchanged. -/
example : gatedCount (insertPair ![(0 : ℝ), 3] 0 2 1) ((∅ : Finset (Fin 2)).image (shiftPos 0))
    (1 / 2) = gatedCount ![(0 : ℝ), 3] ∅ (1 / 2) := by
  have hf : Function.Injective ![(0 : ℝ), 3] := by
    intro a b h
    fin_cases a <;> fin_cases b <;> simp_all
  have hreg : Function.Injective (insertPair ![(0 : ℝ), 3] 0 2 1) := by
    intro a b h
    fin_cases a <;> fin_cases b <;> first | rfl | (norm_num [insertPair] at h)
  have hr : PathPersistence.range ![(0 : ℝ), 3] = 3 := by
    rw [range_of_bounds (a := 1) (b := 0) (fun w => by fin_cases w <;> norm_num)
      (fun w => by fin_cases w <;> norm_num)]
    norm_num
  refine gatedCount_insert (by simp) (by norm_num) (by simp; norm_num) hf
    (fun w hw => absurd hw (Finset.notMem_empty w)) hreg ?_
  rw [hr]
  norm_num

/-- S73 on a falling step: inserting `1, 2` into `(3, 0)` gives a peak of value `2` that dies at
`1`, under every `E`. -/
example (E : Finset (Fin 2)) :
    deathLevel (insertPairFall ![(3 : ℝ), 0] 0 1 2)
      (((E.image Fin.rev).image (shiftPos (Fin.rev 0))).image Fin.rev) ⟨0 + 2, by omega⟩ =
      some 1 :=
  deathLevel_newPeak_fall (by simp) (by norm_num) (by simp; norm_num) E

/-- S73 with S48b: the cubic `3/2 − u + u³/3` has `Δ = 4`, critical values `13/6` and `5/6`,
which lie inside the rising step `(0, 3)`, and with the gate `½` the count is unchanged. -/
example : gatedCount (insertPair ![(0 : ℝ), 3] 0 (cubicOf 1 0 (-1) (3 / 2) (vertex 1 0 -
      halfGap 1 0 (-1))) (cubicOf 1 0 (-1) (3 / 2) (vertex 1 0 + halfGap 1 0 (-1))))
    ((∅ : Finset (Fin 2)).image (shiftPos 0)) (1 / 2) = gatedCount ![(0 : ℝ), 3] ∅ (1 / 2) := by
  have hv : vertex 1 0 = 0 := by simp [vertex]
  have hs : Real.sqrt 4 = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have hh : halfGap 1 0 (-1) = 1 := by
    simp only [halfGap, discrim]
    norm_num
    rw [hs]
    norm_num
  have hpv : cubicOf 1 0 (-1) (3 / 2) (vertex 1 0 - halfGap 1 0 (-1)) = 13 / 6 ∧
      cubicOf 1 0 (-1) (3 / 2) (vertex 1 0 + halfGap 1 0 (-1)) = 5 / 6 := by
    rw [hv, hh]
    constructor <;> norm_num [cubicOf]
  have hf : Function.Injective ![(0 : ℝ), 3] := by
    intro a b h
    fin_cases a <;> fin_cases b <;> simp_all
  have hr : PathPersistence.range ![(0 : ℝ), 3] = 3 := by
    rw [range_of_bounds (a := 1) (b := 0) (fun w => by fin_cases w <;> norm_num)
      (fun w => by fin_cases w <;> norm_num)]
    norm_num
  have hreg : Function.Injective (insertPair ![(0 : ℝ), 3] 0 (13 / 6) (5 / 6)) := by
    intro a b h
    fin_cases a <;> fin_cases b <;> first | rfl | (norm_num [insertPair] at h)
  refine gatedCount_insert_cubic (A := 1) (B := 0) (C := -1) (d := 3 / 2) one_pos
    (by norm_num [discrim]) hf (fun w hw => absurd hw (Finset.notMem_empty w))
    (by rw [hpv.2]; norm_num) (by rw [hpv.1]; norm_num) (by rw [hpv.1, hpv.2]; exact hreg) ?_
  norm_num [discrim, hs, hr]

/-- Closer 1 on `(0, 10, 9)` at the gate `1/20`: its one peak has prominence `1`, not `½`, so the
code's count is constant nearby. -/
example : ∀ᶠ g in 𝓝 topList,
    significantPeakCount g (1 / 20) = significantPeakCount topList (1 / 20) := by
  refine significantPeakCount_eventually_eq topList_injective two_pos
    (by rw [global_max_cut.2]; norm_num) _ fun i hi => ?_
  fin_cases i
  · exfalso
    have := hi 1 (Or.inr rfl)
    norm_num [topList] at this
  · change prominence topList (cutSetAt 2 1) 1 ≠ 1 / 20 * PathPersistence.range topList
    rw [show cutSetAt 2 1 = {0, Fin.last 2} by simp [cutSetAt], global_max_cut.1,
      global_max_cut.2]
    norm_num
  · exfalso
    have := hi 1 (Or.inl rfl)
    norm_num [topList] at this

/-- Closer 2's hypotheses: a reduction of the relative matrix exists, from the foundation's
quotient complex. -/
example (E : Finset (Fin 3)) [DecidablePred (IsCut (f := topList) E)] :
    ∃ R' U', RelativePersistence.IsReduction
      (RelativePersistence.rel (IsCut (f := topList) E) (pathOrder topList E).complex.boundary)
      R' U' := by
  obtain ⟨R, V, g⟩ := ((pathOrder topList E).complex.quotient (K := IsCut (f := topList) E)
    (isFirstSubcomplex_cut (f := topList) (E := E)).initial).exists_gradedReduction
  exact ⟨R, V⁻¹, g.toIsReduction⟩

end Witnesses
end BARS
