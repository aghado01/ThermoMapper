import Mathlib.Algebra.Order.Round
import Mathlib.MeasureTheory.Integral.Lebesgue.Add
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Fin

/-!
# The pooled fields, as coded (S92)

Statement S92 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md` (C4, MP-4,
C5), on a finite ensemble: draws with nonnegative weights summing to one, each with its finite set
of gated peaks and its spans.

* `intensity_union`, `intensity_window` (S92a): λ(A), the weighted number of peaks in A, is
  additive over disjoint sets, and λ of a window holding every peak is the mean count.
  `sum_binValue`: with each peak in its nearest grid cell, the cells' values sum to the mean count.
* `coverage_mem` (S92b): π(x), the weight of the draws with x in some span, lies in [0, 1].
* `cellOf_dist` (S92c): binning moves a location by at most half a cell.
* `fixedK_labelling`, `fixedK_no_common_count` (S92d): the fixed-K readout of
  `bars-multipeak-lemmas.md`, on the ensemble: component-wise pooling depends on the labelling,
  and when the count varies there is no common K.
* `twoAtoms` (S92e, C5): two draws of weight ½ with one peak each, at −1 and 1: every count is one
  and λ has two atoms.
* `intensity_lintegral_union` (S92f): the measure form, under measurability of the counts.
-/

open Finset

namespace BARS

/-- A finite ensemble of `M` draws: weights, gated peak locations, spans. -/
structure Ensemble (M : ℕ) where
  /-- The weight of each draw. -/
  w : Fin M → ℝ
  w_nonneg : ∀ i, 0 ≤ w i
  w_sum : ∑ i, w i = 1
  /-- The locations of the gated peaks of each draw. -/
  peaks : Fin M → Finset ℝ
  /-- The spans of each draw. -/
  spans : Fin M → Finset (ℝ × ℝ)

/-- The peaks of a finite set in a union of disjoint sets are those in each. -/
theorem card_filter_union (s : Finset ℝ) {A B : Set ℝ} [DecidablePred (· ∈ A)]
    [DecidablePred (· ∈ B)] [DecidablePred (· ∈ A ∪ B)] (h : Disjoint A B) :
    (s.filter (· ∈ A ∪ B)).card = (s.filter (· ∈ A)).card + (s.filter (· ∈ B)).card := by
  rw [card_filter, card_filter, card_filter, ← sum_add_distrib]
  refine sum_congr rfl fun p _ => ?_
  by_cases hA : p ∈ A <;> by_cases hB : p ∈ B
  · exact absurd hB (Set.disjoint_left.1 h hA)
  all_goals simp [hA, hB]

namespace Ensemble

variable {M : ℕ} (E : Ensemble M)

open Classical in
/-- **λ(A)**: the weighted number of peaks located in `A`. -/
noncomputable def intensity (A : Set ℝ) : ℝ := ∑ i, E.w i * ((E.peaks i).filter (· ∈ A)).card

/-- The mean count. -/
noncomputable def meanCount : ℝ := ∑ i, E.w i * (E.peaks i).card

/-- **S92a.** λ is additive over disjoint sets. -/
theorem intensity_union {A B : Set ℝ} (h : Disjoint A B) :
    E.intensity (A ∪ B) = E.intensity A + E.intensity B := by
  classical
  unfold intensity
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← mul_add, ← Nat.cast_add]
  congr 2
  convert card_filter_union (E.peaks i) h

/-- **S92a.** λ of a window holding every peak is the mean count. -/
theorem intensity_window {W : Set ℝ} (hW : ∀ i, ∀ p ∈ E.peaks i, p ∈ W) :
    E.intensity W = E.meanCount := by
  classical
  unfold intensity meanCount
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [filter_true_of_mem fun p hp => hW i p hp]

/-- The nearest cell of the grid `x₀ + Δℤ`. -/
noncomputable def cellOf (x₀ Δ x : ℝ) : ℤ := round ((x - x₀) / Δ)

open Classical in
/-- The value of the grid cell `j`: the weighted number of peaks binned to it. -/
noncomputable def binValue (x₀ Δ : ℝ) (j : ℤ) : ℝ :=
  ∑ i, E.w i * ((E.peaks i).filter fun p => cellOf x₀ Δ p = j).card

/-- **S92a, binning.** With each peak assigned to its nearest grid cell, the values of any set of
cells holding every peak's cell sum to the mean count exactly. -/
theorem sum_binValue (x₀ Δ : ℝ) (J : Finset ℤ) (hJ : ∀ i, ∀ p ∈ E.peaks i, cellOf x₀ Δ p ∈ J) :
    ∑ j ∈ J, E.binValue x₀ Δ j = E.meanCount := by
  classical
  unfold binValue meanCount
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← Finset.mul_sum]
  congr 1
  rw [← Nat.cast_sum, card_eq_sum_card_fiberwise fun p hp => hJ i p hp]

/-- **S92c.** Binning moves a location by at most half a cell. -/
theorem cellOf_dist (x₀ : ℝ) {Δ : ℝ} (hΔ : 0 < Δ) (x : ℝ) :
    |x - (x₀ + Δ * cellOf x₀ Δ x)| ≤ Δ / 2 := by
  have h := abs_sub_round ((x - x₀) / Δ)
  have : x - (x₀ + Δ * cellOf x₀ Δ x) = Δ * ((x - x₀) / Δ - round ((x - x₀) / Δ)) := by
    unfold cellOf; field_simp; ring
  rw [this, abs_mul, abs_of_pos hΔ]
  nlinarith

open Classical in
/-- **π(x)**: the weight of the draws with `x` in some span, a draw counting once. -/
noncomputable def coverage (x : ℝ) : ℝ :=
  ∑ i, E.w i * if ∃ ab ∈ E.spans i, x ∈ Set.Icc ab.1 ab.2 then 1 else 0

/-- **S92b.** The coverage lies in `[0, 1]`. -/
theorem coverage_mem (x : ℝ) : E.coverage x ∈ Set.Icc 0 1 := by
  unfold coverage
  constructor
  · exact Finset.sum_nonneg fun i _ => mul_nonneg (E.w_nonneg i) (by split_ifs <;> norm_num)
  · calc _ ≤ ∑ i, E.w i := Finset.sum_le_sum fun i _ => by
          split_ifs
          · rw [mul_one]
          · rw [mul_zero]; exact E.w_nonneg i
      _ = 1 := E.w_sum

end Ensemble

/-! ### S92d, the fixed-K readout -/

/-- Two draws of weight ½, with peaks `{0, 1}` and `{0, 3}`. -/
noncomputable def pairEnsemble : Ensemble 2 where
  w _ := 1 / 2
  w_nonneg _ := by norm_num
  w_sum := by norm_num
  peaks i := if i = 0 then {0, 1} else {0, 3}
  spans _ := ∅

/-- **S92d, the labelling.** The component-wise pooled vector of a fixed-K readout depends on how
each draw's peaks are labelled: with both draws labelled in increasing order the pooled vector is
`(0, 2)`; with the second draw's labels exchanged it is `(3/2, 1/2)`. Each labelling enumerates
each draw's peaks. -/
theorem fixedK_labelling :
    let ℓ₁ : Fin 2 → Fin 2 → ℝ := ![![0, 1], ![0, 3]]
    let ℓ₂ : Fin 2 → Fin 2 → ℝ := ![![0, 1], ![3, 0]]
    (∀ i, Finset.univ.image (ℓ₁ i) = pairEnsemble.peaks i) ∧
      (∀ i, Finset.univ.image (ℓ₂ i) = pairEnsemble.peaks i) ∧
      (fun k => ∑ i, pairEnsemble.w i * ℓ₁ i k) ≠ fun k => ∑ i, pairEnsemble.w i * ℓ₂ i k := by
  refine ⟨fun i => ?_, fun i => ?_, fun h => ?_⟩
  · fin_cases i <;> ext x <;> simp [pairEnsemble, Fin.exists_fin_two, eq_comm]
  · fin_cases i <;> ext x <;> simp [pairEnsemble, Fin.exists_fin_two, eq_comm, or_comm]
  · have := congrFun h 0
    simp [pairEnsemble, Fin.sum_univ_two] at this

/-- **S92d, a varying count.** If two draws have different counts, no fixed K fits every draw. -/
theorem fixedK_no_common_count {M : ℕ} (E : Ensemble M) {i j : Fin M}
    (h : (E.peaks i).card ≠ (E.peaks j).card) : ¬ ∃ K, ∀ l, (E.peaks l).card = K :=
  fun ⟨_, hK⟩ => h ((hK i).trans (hK j).symm)

/-! ### S92e, C5 -/

/-- Two draws of weight ½, with one peak each, at `−1` and at `1`. -/
noncomputable def twoAtoms : Ensemble 2 where
  w _ := 1 / 2
  w_nonneg _ := by norm_num
  w_sum := by norm_num
  peaks i := if i = 0 then {-1} else {1}
  spans _ := ∅

/-- **S92e, C5.** Every draw has count one, while λ has two atoms of mass ½, at `−1` and at `1`, and
none between: a count of one in every draw does not make the location posterior unimodal. -/
theorem twoAtoms_spec :
    (∀ i, (twoAtoms.peaks i).card = 1) ∧ twoAtoms.intensity {-1} = 1 / 2 ∧
      twoAtoms.intensity {1} = 1 / 2 ∧ twoAtoms.intensity (Set.Ioo (-1) 1) = 0 := by
  refine ⟨fun i => by fin_cases i <;> simp [twoAtoms], ?_, ?_, ?_⟩ <;>
    simp [Ensemble.intensity, twoAtoms, Fin.sum_univ_two, Finset.filter_singleton] <;> norm_num

/-! ### S92f, the measure form -/

open MeasureTheory in
/-- **S92f.** For a measure on draws under which the count in `A` is measurable, the intensity
`∫ #(peaks in A)` is additive over disjoint sets. -/
theorem intensity_lintegral_union {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω)
    (peaks : Ω → Finset ℝ) {A B : Set ℝ} [DecidablePred (· ∈ A)] [DecidablePred (· ∈ B)]
    [DecidablePred (· ∈ A ∪ B)] (h : Disjoint A B)
    (hA : Measurable fun ω => (((peaks ω).filter (· ∈ A)).card : ENNReal)) :
    ∫⁻ ω, (((peaks ω).filter (· ∈ A ∪ B)).card : ENNReal) ∂μ =
      ∫⁻ ω, (((peaks ω).filter (· ∈ A)).card : ENNReal) ∂μ +
        ∫⁻ ω, (((peaks ω).filter (· ∈ B)).card : ENNReal) ∂μ := by
  rw [← lintegral_add_left hA]
  refine lintegral_congr fun ω => ?_
  rw [card_filter_union _ h, Nat.cast_add]

end BARS
