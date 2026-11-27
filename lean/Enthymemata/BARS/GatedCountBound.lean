import Enthymemata.BARS.GatedEnsemble
import Enthymemata.PeakBarcodeStability

/-!
# The gated count against the peak-count bound (S130)

Statement S130 of `issues/lean/open-remainder-statements-brief.md`: S123's half with S79. S70's
coded count gates at `θ` times each draw's own range; S79's lower half gates bar lengths at a fixed
level.

* (a) is `range_close` on lists and `peakRange_close` on curves.
* `endPeakCount`, `significantPeakCount_eq` (b): with both ends cut the code's count is the bar
  count at `θ·range f` plus the ends that are peaks passing the closed gate;
  `significantPeakCount_eq_of_ends`: with neither end a peak it is the bar count.
  `barCount_le_significantPeakCount`: in every case it is at least the bar count.
* `significantPeakCount_ge` (c): within `ε` of `g₀`, the gated count is at least the number of
  `g₀`'s bars with both ends cut longer than `θ·(range g₀ + 2ε) + 2ε`.
* `gated_meanCount_ge` (d): on `gatedEnsemble` with every draw within `ε`, so is the mean count.
* `gated_bound_witness`: `(0, 10, 9)`, whose cut bar of length `1` keeps every list within `1/10`
  at a count of at least one at `θ = 1/20`.
-/

open PathPersistence Finset

namespace BARS

variable {n : ℕ}

open Classical in
/-- The code's end peaks: the ends that are strict local maxima passing the gate with both ends
closed. -/
noncomputable def endPeakCount (f : Fin (n + 1) → ℝ) (θ : ℝ) : ℕ :=
  (({0, Fin.last n} : Finset (Fin (n + 1))).filter fun i =>
    IsPeak f i ∧ θ * PathPersistence.range f ≤ prominence f ∅ i).card

/-- **S130 (b), with both ends cut.** For an injective list with a positive range and `θ > 0`,
the code's count is the number of bars, with both ends cut, of length at least `θ·range f`, plus
the ends that are peaks passing the closed gate. -/
theorem significantPeakCount_eq {f : Fin (n + 1) → ℝ} (hf : Function.Injective f) (hn : 0 < n)
    (hr : 0 < PathPersistence.range f) {θ : ℝ} (hθ : 0 < θ) :
    significantPeakCount f θ =
      barCount f {0, Fin.last n} (θ * PathPersistence.range f) + endPeakCount f θ := by
  classical
  have hpos : 0 < θ * PathPersistence.range f := mul_pos hθ hr
  have hint : ∀ i : Fin (n + 1), i ∉ ({0, Fin.last n} : Finset (Fin (n + 1))) →
      0 < (i : ℕ) ∧ (i : ℕ) < n := fun i hiE => by
    refine ⟨Nat.pos_of_ne_zero fun h => hiE ?_, lt_of_le_of_ne (Nat.lt_succ_iff.1 i.isLt)
      fun h => hiE ?_⟩
    · exact mem_insert.2 (Or.inl (Fin.ext (by rw [h]; rfl)))
    · exact mem_insert.2 (Or.inr (mem_singleton.2 (Fin.ext (by rw [h]; rfl))))
  have hend : ∀ i : Fin (n + 1), i ∈ ({0, Fin.last n} : Finset (Fin (n + 1))) →
      ¬ (0 < (i : ℕ) ∧ (i : ℕ) < n) := fun i hiE => by
    rintro ⟨h1, h2⟩
    rcases mem_insert.1 hiE with h | h
    · rw [h] at h1; exact absurd h1 (lt_irrefl _)
    · rw [mem_singleton.1 h] at h2; exact absurd h2 (by simp)
  have hI : (significantPeaks f θ).filter (fun i => i ∉ ({0, Fin.last n} : Finset (Fin (n + 1)))) =
      univ.filter fun i => i ∉ ({0, Fin.last n} : Finset (Fin (n + 1))) ∧
        θ * PathPersistence.range f ≤ prominence f {0, Fin.last n} i := by
    ext i
    simp only [mem_filter, mem_univ, true_and]
    rw [mem_significantPeaks hf hn hr θ i]
    constructor
    · rintro ⟨⟨hp, hg⟩, hiE⟩
      exact ⟨hiE, by rwa [if_pos (hint i hiE)] at hg⟩
    · rintro ⟨hiE, hg⟩
      have hp : IsPeak f i := by
        by_contra hnp
        rw [prominence_eq_zero hf cutEnds_sub hiE hnp] at hg
        linarith
      exact ⟨⟨hp, by rwa [if_pos (hint i hiE)]⟩, hiE⟩
  have hE : (significantPeaks f θ).filter
      (fun i => ¬ i ∉ ({0, Fin.last n} : Finset (Fin (n + 1)))) =
      ({0, Fin.last n} : Finset (Fin (n + 1))).filter fun i =>
        IsPeak f i ∧ θ * PathPersistence.range f ≤ prominence f ∅ i := by
    ext i
    simp only [mem_filter, not_not]
    rw [mem_significantPeaks hf hn hr θ i]
    constructor
    · rintro ⟨⟨hp, hg⟩, hiE⟩
      exact ⟨hiE, hp, by rwa [if_neg (hend i hiE)] at hg⟩
    · rintro ⟨hiE, hp, hg⟩
      exact ⟨⟨hp, by rwa [if_neg (hend i hiE)]⟩, hiE⟩
  rw [barCount_eq_gatedCount, significantPeakCount, gatedCount, endPeakCount,
    ← card_filter_add_card_filter_not (s := significantPeaks f θ)
      (p := fun i => i ∉ ({0, Fin.last n} : Finset (Fin (n + 1)))), hI, hE]

/-- **S130 (b), in every case a lower bound.** The code's count is at least the cut bar count. -/
theorem barCount_le_significantPeakCount {f : Fin (n + 1) → ℝ} (hf : Function.Injective f)
    (hn : 0 < n) (hr : 0 < PathPersistence.range f) {θ : ℝ} (hθ : 0 < θ) :
    barCount f {0, Fin.last n} (θ * PathPersistence.range f) ≤ significantPeakCount f θ := by
  rw [significantPeakCount_eq hf hn hr hθ]
  exact Nat.le_add_right _ _

/-- **S130 (b), with neither end a peak**: the code's count is the cut bar count. -/
theorem significantPeakCount_eq_of_ends {f : Fin (n + 1) → ℝ} (hf : Function.Injective f)
    (hn : 0 < n) (hr : 0 < PathPersistence.range f) {θ : ℝ} (hθ : 0 < θ)
    (h0 : ¬ IsPeak f 0) (hl : ¬ IsPeak f (Fin.last n)) :
    significantPeakCount f θ = barCount f {0, Fin.last n} (θ * PathPersistence.range f) := by
  have h : endPeakCount f θ = 0 := by
    classical
    unfold endPeakCount
    rw [card_eq_zero, filter_eq_empty_iff]
    intro i hi h
    rcases mem_insert.1 hi with rfl | h'
    · exact h0 h.1
    · rw [mem_singleton.1 h'] at h; exact hl h.1
  rw [significantPeakCount_eq hf hn hr hθ, h, add_zero]

/-- **S130 (c), the link.** For an injective list `f` within `ε` of `g₀`, with a positive range and
`θ > 0`, the code's count of `f` at `θ` is at least the number of `g₀`'s bars, with both ends cut,
of length at least `θ·(range g₀ + 2ε) + 2ε`. -/
theorem significantPeakCount_ge {f g₀ : Fin (n + 1) → ℝ} {ε θ : ℝ} (hf : Function.Injective f)
    (hn : 0 < n) (hr : 0 < PathPersistence.range f) (hθ : 0 < θ) (hε : ∀ i, |f i - g₀ i| ≤ ε) :
    barCount g₀ {0, Fin.last n} (θ * (PathPersistence.range g₀ + 2 * ε) + 2 * ε) ≤
      significantPeakCount f θ := by
  have hε' : ∀ i, |g₀ i - f i| ≤ ε := fun i => by rw [abs_sub_comm]; exact hε i
  have h := (barCount_relative {0, Fin.last n} hε' hθ.le).1
  rw [show θ * (PathPersistence.range g₀ + 2 * ε) + 2 * ε =
    θ * PathPersistence.range g₀ + 2 * ε * (1 + θ) by ring]
  exact h.trans (barCount_le_significantPeakCount hf hn hr hθ)

/-- **S130 (d), on an ensemble.** On `gatedEnsemble` on a grid of distinct points, with every draw
injective, of positive range and within `ε` of `g₀`, the mean gated count is at least (c)'s
count. -/
theorem gated_meanCount_ge {M : ℕ} {w : Fin M → ℝ} {hw0 : ∀ i, 0 ≤ w i} {hw1 : ∑ i, w i = 1}
    {f : Fin M → Fin (n + 1) → ℝ} {x : Fin (n + 1) → ℝ} {θ ε : ℝ}
    {spans : Fin M → Finset (ℝ × ℝ)} {g₀ : Fin (n + 1) → ℝ} (hx : Function.Injective x)
    (hn : 0 < n) (hθ : 0 < θ) (hf : ∀ i, Function.Injective (f i))
    (hr : ∀ i, 0 < PathPersistence.range (f i)) (hε : ∀ i j, |f i j - g₀ j| ≤ ε) :
    (barCount g₀ {0, Fin.last n} (θ * (PathPersistence.range g₀ + 2 * ε) + 2 * ε) : ℝ) ≤
      (gatedEnsemble w hw0 hw1 f x θ spans).meanCount := by
  rw [gated_meanCount hx]
  calc (barCount g₀ {0, Fin.last n} (θ * (PathPersistence.range g₀ + 2 * ε) + 2 * ε) : ℝ)
      = ∑ i, w i * (barCount g₀ {0, Fin.last n}
          (θ * (PathPersistence.range g₀ + 2 * ε) + 2 * ε) : ℝ) := by
        rw [← sum_mul, hw1, one_mul]
    _ ≤ ∑ i, w i * (significantPeakCount (f i) θ : ℝ) :=
        sum_le_sum fun i _ => mul_le_mul_of_nonneg_left
          (by exact_mod_cast significantPeakCount_ge (hf i) hn (hr i) hθ (hε i)) (hw0 i)

/-- **S130's witness.** `(0, 10, 9)` has a cut bar of length `1`, above the gate
`θ·(10 + 2ε) + 2ε = 0.71` at `θ = 1/20`, `ε = 1/10`. So every injective list within `1/10` of it
has a gated count of at least one at `θ = 1/20`. -/
theorem gated_bound_witness (f : Fin 3 → ℝ) (hf : Function.Injective f)
    (hε : ∀ i, |f i - topList i| ≤ 1 / 10) : 1 ≤ significantPeakCount f (1 / 20) := by
  have hr : 0 < PathPersistence.range f := by
    have h := abs_le.1 (range_close hε)
    rw [global_max_cut.2] at h
    linarith [h.1]
  have hc := significantPeakCount_ge (θ := 1 / 20) hf (by norm_num : (0 : ℕ) < 2) hr
    (by norm_num) hε
  refine le_trans ?_ hc
  rw [global_max_cut.2, show (1 / 20 : ℝ) * (10 + 2 * (1 / 10)) + 2 * (1 / 10) =
    (71 / 1000) * PathPersistence.range topList by rw [global_max_cut.2]; norm_num,
    barCount_eq_gatedCount]
  unfold gatedCount
  rw [show (univ.filter fun i : Fin 3 => i ∉ ({0, Fin.last 2} : Finset (Fin 3)) ∧
      71 / 1000 * PathPersistence.range topList ≤ prominence topList {0, Fin.last 2} i) = {1} by
    ext i
    fin_cases i
    · simp
    · simp only [mem_filter, mem_univ, true_and, mem_singleton]
      refine iff_of_true ⟨by decide, ?_⟩ rfl
      change (71 / 1000 : ℝ) * PathPersistence.range topList ≤
        prominence topList {0, Fin.last 2} 1
      rw [global_max_cut.1, global_max_cut.2]
      norm_num
    · simp]
  rfl

end BARS
