import Enthymemata.PeakCountGate

/-!
# S79d with both ends closed (S111)

Statement S111 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, the closed-end form
of `peakCount_upper_fails`. For `0 < a ≤ ε` the zigzag through `−a, a, −a, a, −a` and the flat curve
lie within `ε` on `[0, 4]`. With no end cut the zigzag keeps its bar that never dies and its
second peak, `N(H; 2a) = 2`. The flat curve keeps its bar that never dies, `N(0; 2a − 2ε) = 1`. So
the upper half of S79a fails with no cut as well, 2 against 1.

The bars are read through regular refinements: `(1, 5, 2, 4, 0)` for the zigzag (`twinRefine`)
and `(0, 1)` for the flat curve's two-point list, whose tie the second resolves.

* `twin_open_death₀` to `twin_open_death₄`: the death levels of `(1, 5, 2, 4, 0)` with no cut.
* `zigzag_bars_closed`, `zigzag_peakCount_closed`.
* `flat_bars_closed`, `flat_peakCount_closed`.
* `peakCount_upper_fails_closed` (S111).
-/

open PathPersistence Finset

namespace BARS

theorem twin_open_death₀ : deathLevel twinRefine ∅ 0 = some (twinRefine 0) := by
  have hL : ¬ BindsL twinRefine ∅ 0 := by
    rintro (⟨w, hw, -⟩ | ⟨h, -⟩)
    · exact absurd hw (Nat.not_lt_zero _)
    · exact absurd h (lt_irrefl _)
  have hR : BindsR twinRefine ∅ 0 := Or.inl ⟨1, by decide, by simp [twinRefine]⟩
  unfold deathLevel
  rw [if_neg hL, if_pos hR,
    floorR_eq_self (w := 1) (by decide) (by simp [twinRefine])]

theorem twin_open_death₁ : deathLevel twinRefine ∅ 1 = none := by
  have hL : ¬ BindsL twinRefine ∅ 1 := by
    rintro (⟨w, hw, hlt⟩ | ⟨-, h⟩)
    · fin_cases w <;> simp_all [twinRefine]
    · simp at h
  have hR : ¬ BindsR twinRefine ∅ 1 := by
    rintro (⟨w, hw, hlt⟩ | ⟨-, h⟩)
    · fin_cases w <;> simp_all [twinRefine] <;> norm_num at hlt
    · simp at h
  unfold deathLevel
  rw [if_neg hL, if_neg hR]

theorem twin_open_death₂ : deathLevel twinRefine ∅ 2 = some (twinRefine 2) := by
  have hL : BindsL twinRefine ∅ 2 := Or.inl ⟨1, by decide, by simp [twinRefine]; norm_num⟩
  have hR : BindsR twinRefine ∅ 2 := Or.inl ⟨3, by decide, by simp [twinRefine]; norm_num⟩
  unfold deathLevel
  rw [if_pos hL, if_pos hR,
    floorL_eq_self (w := 1) (by decide) (by simp [twinRefine]; norm_num),
    floorR_eq_self (w := 3) (by decide) (by simp [twinRefine]; norm_num), max_self]

theorem twin_open_death₃ : deathLevel twinRefine ∅ 3 = some (twinRefine 2) := by
  have hL : BindsL twinRefine ∅ 3 := Or.inl ⟨1, by decide, by simp [twinRefine]; norm_num⟩
  have hR : ¬ BindsR twinRefine ∅ 3 := by
    rintro (⟨w, hw, hlt⟩ | ⟨-, h⟩)
    · fin_cases w <;> simp_all [twinRefine]
      norm_num at hlt
    · simp at h
  have hfl : floorL twinRefine 3 = twinRefine 2 := floorL_eq_of
    (mem_scanL.2 ⟨by decide, fun u h1 h2 => by fin_cases u <;> simp_all [twinRefine]; norm_num⟩)
    (fun v hv => by
      rw [mem_scanL] at hv
      fin_cases v <;> simp_all [twinRefine, Fin.forall_fin_succ]
      all_goals norm_num at *)
  unfold deathLevel
  rw [if_pos hL, if_neg hR, hfl]

theorem twin_open_death₄ : deathLevel twinRefine ∅ 4 = some (twinRefine 4) := by
  have hL : BindsL twinRefine ∅ 4 := Or.inl ⟨3, by decide, by simp [twinRefine]⟩
  have hR : ¬ BindsR twinRefine ∅ 4 := by
    rintro (⟨w, hw, -⟩ | ⟨h, -⟩)
    · fin_cases w <;> simp at hw
    · exact absurd h (by decide)
  unfold deathLevel
  rw [if_pos hL, if_neg hR, floorL_eq_self (w := 3) (by decide) (by simp [twinRefine])]

theorem noCut_sub {n : ℕ} : ∀ v ∈ (∅ : Finset (Fin (n + 1))), v = 0 ∨ v = Fin.last n := by
  simp

/-- With no cut, the bars of `(−a, a, −a, a, −a)` are the bar that never dies at `a`, the second
peak's bar `(a, −a)`, and three bars of length zero. -/
theorem zigzag_bars_closed {a : ℝ} (ha : 0 < a) :
    barMultiset (zigzagList a) ∅ =
      {(-a, some (-a)), (a, none), (-a, some (-a)), (a, some (-a)), (-a, some (-a))} := by
  rw [← bars_of_refines (zigzag_refines ha), PathOrder.bars,
    show (univ.filter fun v : Fin 5 => v ∉ (∅ : Finset (Fin 5))) = {0, 1, 2, 3, 4} by decide,
    Finset.insert_val_of_notMem (show (0 : Fin 5) ∉ ({1, 2, 3, 4} : Finset (Fin 5)) by decide),
    Finset.insert_val_of_notMem (show (1 : Fin 5) ∉ ({2, 3, 4} : Finset (Fin 5)) by decide),
    Finset.insert_val_of_notMem (show (2 : Fin 5) ∉ ({3, 4} : Finset (Fin 5)) by decide),
    Finset.insert_val_of_notMem (show (3 : Fin 5) ∉ ({4} : Finset (Fin 5)) by decide)]
  simp only [Finset.singleton_val, Multiset.map_cons, Multiset.map_singleton,
    bar_of_refines_some twinRefine_injective (zigzag_refines ha) noCut_sub (by decide)
      twin_open_death₀,
    bar_of_refines_none twinRefine_injective noCut_sub (by decide) twin_open_death₁,
    bar_of_refines_some twinRefine_injective (zigzag_refines ha) noCut_sub (by decide)
      twin_open_death₂,
    bar_of_refines_some twinRefine_injective (zigzag_refines ha) noCut_sub (by decide)
      twin_open_death₃,
    bar_of_refines_some twinRefine_injective (zigzag_refines ha) noCut_sub (by decide)
      twin_open_death₄, Option.map_none]
  simp [zigzagList]

theorem zigzag_range {a : ℝ} (ha : 0 < a) : PathPersistence.range (zigzagList a) = 2 * a := by
  rw [range_of_bounds (a := 1) (b := 0)
    (fun w => by fin_cases w <;> simp [zigzagList] <;> linarith)
    (fun w => by fin_cases w <;> simp [zigzagList] <;> linarith)]
  simp [zigzagList]
  ring

/-- **With both ends closed the zigzag counts two bars at the gate `2a`**: the bar that never dies,
of length the range `2a`, and the second peak's bar `(a, −a)`. -/
theorem zigzag_peakCount_closed {a : ℝ} (ha : 0 < a) :
    PathPersistence.peakCount (zigzagCurve a) 0 4 false false (2 * a) = 2 := by
  rw [peakCount_eq (zigzag_admissible ha), zigzag_comp,
    show endCuts 4 false false = ∅ by decide, zigzag_bars_closed ha]
  have h1 : (some (-a) : Option ℝ) ≠ some a := by
    simp only [ne_eq, Option.some.injEq]; intro h; linarith
  have hr := zigzag_range ha
  simp only [positiveBars, Multiset.insert_eq_cons, Multiset.filter_cons, ne_eq, h1,
    not_false_eq_true, not_true_eq_false, reduceCtorEq, ↓reduceIte, Multiset.filter_singleton]
  simp [barLength, hr, two_mul, Multiset.countP_eq_card_filter, Multiset.filter_singleton]

/-- The flat curve's two-point list `(0, 0)`, refined by `(0, 1)`. -/
noncomputable def flatRefine : Fin 2 → ℝ := ![0, 1]

theorem flatRefine_injective : Function.Injective flatRefine := by
  intro a b h
  fin_cases a <;> fin_cases b <;> simp_all [flatRefine]

theorem flat_refines :
    ∀ u v, ((fun _ : ℝ => (0 : ℝ)) ∘ ![0, 4]) u < ((fun _ : ℝ => (0 : ℝ)) ∘ ![0, 4]) v →
      flatRefine u < flatRefine v := by
  intro u v h
  simp at h

theorem flat_open_death₀ : deathLevel flatRefine ∅ 0 = some (flatRefine 0) := by
  have hL : ¬ BindsL flatRefine ∅ 0 := by
    rintro (⟨w, hw, -⟩ | ⟨h, -⟩)
    · exact absurd hw (Nat.not_lt_zero _)
    · exact absurd h (lt_irrefl _)
  have hR : BindsR flatRefine ∅ 0 := Or.inl ⟨1, by decide, by simp [flatRefine]⟩
  unfold deathLevel
  rw [if_neg hL, if_pos hR, floorR_eq_self (w := 1) (by decide) (by simp [flatRefine])]

theorem flat_open_death₁ : deathLevel flatRefine ∅ 1 = none := by
  have hL : ¬ BindsL flatRefine ∅ 1 := by
    rintro (⟨w, hw, hlt⟩ | ⟨-, h⟩)
    · fin_cases w <;> simp_all [flatRefine]
      norm_num at hlt
    · simp at h
  have hR : ¬ BindsR flatRefine ∅ 1 := by
    rintro (⟨w, hw, -⟩ | ⟨h, -⟩)
    · fin_cases w <;> simp at hw
    · exact absurd h (by decide)
  unfold deathLevel
  rw [if_neg hL, if_neg hR]

/-- With no cut, the flat curve's bars are the bar that never dies and one of length zero. -/
theorem flat_bars_closed :
    barMultiset ((fun _ : ℝ => (0 : ℝ)) ∘ ![0, 4]) ∅ = {(0, some 0), (0, none)} := by
  rw [← bars_of_refines flat_refines, PathOrder.bars,
    show (univ.filter fun v : Fin 2 => v ∉ (∅ : Finset (Fin 2))) = {0, 1} by decide,
    Finset.insert_val_of_notMem (show (0 : Fin 2) ∉ ({1} : Finset (Fin 2)) by decide)]
  simp only [Finset.singleton_val, Multiset.map_cons, Multiset.map_singleton,
    bar_of_refines_some flatRefine_injective flat_refines noCut_sub (by decide) flat_open_death₀,
    bar_of_refines_none flatRefine_injective noCut_sub (by decide) flat_open_death₁,
    Option.map_none]
  simp

/-- **With both ends closed the flat curve counts its bar that never dies** at every gate `t ≤ 0`:
its length is the range, `0`. -/
theorem flat_peakCount_closed {t : ℝ} (ht : t ≤ 0) :
    PathPersistence.peakCount (fun _ => (0 : ℝ)) 0 4 false false t = 1 := by
  rw [peakCount_eq (admissible_of_monotoneOn (by norm_num : (0 : ℝ) < 4) monotoneOn_const),
    show endCuts 1 false false = ∅ by decide, flat_bars_closed]
  have hr : PathPersistence.range ((fun _ : ℝ => (0 : ℝ)) ∘ ![(0 : ℝ), 4]) = 0 := by
    rw [range_of_bounds (a := 0) (b := 0) (fun w => by simp) (fun w => by simp)]
    simp
  simp only [positiveBars, Multiset.insert_eq_cons, Multiset.filter_cons, ne_eq,
    not_true_eq_false, reduceCtorEq, not_false_eq_true, ↓reduceIte, Multiset.filter_singleton]
  simp [barLength, hr, ht, Multiset.countP_eq_card_filter, Multiset.filter_singleton]

/-- **S111.** The upper half of S79a fails with no end cut as well: for `0 < a ≤ ε` the flat
curve and the zigzag lie within `ε` on `[0, 4]`, and with both ends closed `N(H; 2a) = 2` exceeds
`N(0; 2a − 2ε) = 1`. -/
theorem peakCount_upper_fails_closed {a ε : ℝ} (ha : 0 < a) (haε : a ≤ ε) :
    (∀ z ∈ Set.Icc (0 : ℝ) 4, |(fun _ => (0 : ℝ)) z - zigzagCurve a z| ≤ ε) ∧
      PathPersistence.peakCount (zigzagCurve a) 0 4 false false (2 * a) = 2 ∧
      PathPersistence.peakCount (fun _ => (0 : ℝ)) 0 4 false false (2 * a - 2 * ε) = 1 ∧
      ¬ PathPersistence.peakCount (zigzagCurve a) 0 4 false false (2 * a) ≤
        PathPersistence.peakCount (fun _ => (0 : ℝ)) 0 4 false false (2 * a - 2 * ε) := by
  have hz := zigzag_peakCount_closed ha
  have hf := flat_peakCount_closed (t := 2 * a - 2 * ε) (by linarith)
  refine ⟨(peakCount_upper_fails ha haε).1, hz, hf, ?_⟩
  rw [hz, hf]
  norm_num

end BARS
