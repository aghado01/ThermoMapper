import Enthymemata.PathPersistence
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
end BARS
