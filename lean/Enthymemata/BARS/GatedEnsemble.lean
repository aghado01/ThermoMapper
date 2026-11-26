import Enthymemata.BARS.PooledFields
import Enthymemata.BARS.TieRule

/-!
# S92 on S70's set (S123)

Statement S123 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`: the ensemble of
S92 whose draws carry the code's gated peaks, S70's `significantPeaks`, located on a grid. S92's
statements at it read in the code's terms: λ is additive, a window holding the grid has intensity
the mean gated count, the binned values sum to it, and the coverage lies in `[0, 1]`.

* `gatedEnsemble`, `gated_peaks_card`, `gated_meanCount`.
* `gated_intensity_union`, `gated_intensity_window`, `gated_sum_binValue`, `gated_coverage_mem`.
* `gated_witness`: two draws of weight ½, S75c's twin list and its tie broken: the mean gated count
  at the gate `9/10` is `3/2`.

The optional half with S79's lower bound is left; the stage report says why.
-/

open Finset

namespace BARS

/-- **S123.** `M` draws with weights `w`, draw `i` the value list `f i` on the grid `x`, its peaks
S70's gated peaks at the gate `θ` located on the grid, and its spans as reported. -/
noncomputable def gatedEnsemble {M n : ℕ} (w : Fin M → ℝ) (hw0 : ∀ i, 0 ≤ w i)
    (hw1 : ∑ i, w i = 1) (f : Fin M → Fin (n + 1) → ℝ) (x : Fin (n + 1) → ℝ) (θ : ℝ)
    (spans : Fin M → Finset (ℝ × ℝ)) : Ensemble M where
  w := w
  w_nonneg := hw0
  w_sum := hw1
  peaks i := (significantPeaks (f i) θ).image x
  spans := spans

variable {M n : ℕ} {w : Fin M → ℝ} {hw0 : ∀ i, 0 ≤ w i} {hw1 : ∑ i, w i = 1}
  {f : Fin M → Fin (n + 1) → ℝ} {x : Fin (n + 1) → ℝ} {θ : ℝ} {spans : Fin M → Finset (ℝ × ℝ)}

/-- On a grid of distinct points, a draw's peaks number its gated count. -/
theorem gated_peaks_card (hx : Function.Injective x) (i : Fin M) :
    ((gatedEnsemble w hw0 hw1 f x θ spans).peaks i).card = significantPeakCount (f i) θ :=
  card_image_of_injective _ hx

/-- **S123.** The mean count is the weighted mean of the gated counts. -/
theorem gated_meanCount (hx : Function.Injective x) :
    (gatedEnsemble w hw0 hw1 f x θ spans).meanCount =
      ∑ i, w i * significantPeakCount (f i) θ := by
  unfold Ensemble.meanCount
  exact sum_congr rfl fun i _ => by rw [gated_peaks_card hx]; rfl

/-- **S123, S92a.** λ is additive over disjoint sets. -/
theorem gated_intensity_union {A B : Set ℝ} (h : Disjoint A B) :
    (gatedEnsemble w hw0 hw1 f x θ spans).intensity (A ∪ B) =
      (gatedEnsemble w hw0 hw1 f x θ spans).intensity A +
        (gatedEnsemble w hw0 hw1 f x θ spans).intensity B :=
  Ensemble.intensity_union _ h

/-- **S123, S92a.** A window holding the grid has intensity the mean gated count. -/
theorem gated_intensity_window (hx : Function.Injective x) {W : Set ℝ} (hW : ∀ j, x j ∈ W) :
    (gatedEnsemble w hw0 hw1 f x θ spans).intensity W =
      ∑ i, w i * significantPeakCount (f i) θ := by
  rw [Ensemble.intensity_window _ fun i p hp => ?_, gated_meanCount hx]
  obtain ⟨j, -, rfl⟩ := mem_image.1 hp
  exact hW j

/-- **S123, S92a.** With each peak in its nearest cell of `x₀ + Δℤ`, the cells of the grid's points
carry values summing to the mean gated count. -/
theorem gated_sum_binValue (hx : Function.Injective x) (x₀ Δ : ℝ) :
    ∑ j ∈ univ.image (fun k => Ensemble.cellOf x₀ Δ (x k)),
        (gatedEnsemble w hw0 hw1 f x θ spans).binValue x₀ Δ j =
      ∑ i, w i * significantPeakCount (f i) θ := by
  rw [Ensemble.sum_binValue _ x₀ Δ _ fun i p hp => ?_, gated_meanCount hx]
  obtain ⟨k, -, rfl⟩ := mem_image.1 hp
  exact mem_image.2 ⟨k, mem_univ _, rfl⟩

/-- **S123, S92b.** The coverage lies in `[0, 1]`. -/
theorem gated_coverage_mem (z : ℝ) :
    (gatedEnsemble w hw0 hw1 f x θ spans).coverage z ∈ Set.Icc 0 1 :=
  Ensemble.coverage_mem _ z

/-- **S123's witness.** Two draws of weight ½ on the grid `0, …, 4`: S75c's twin list, with two
gated peaks at the gate `9/10`, and the list with the tie broken, with one. The mean gated count is
`3/2`, and so is the intensity of `[0, 4]`. -/
theorem gated_witness {δ : ℝ} (hδ : 0 < δ) :
    let E := gatedEnsemble (M := 2) (fun _ => 1 / 2) (fun _ => by norm_num)
      (by simp) ![twinList, twinListUp δ]
      (fun j : Fin 5 => (j : ℝ)) (9 / 10) (fun _ => ∅)
    E.meanCount = 3 / 2 ∧ E.intensity (Set.Icc 0 4) = 3 / 2 := by
  intro E
  have hx : Function.Injective (fun j : Fin 5 => (j : ℝ)) := fun a b h => by
    simpa [Fin.ext_iff] using h
  have hm : E.meanCount = 3 / 2 := by
    rw [gated_meanCount hx, Fin.sum_univ_two]
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one]
    rw [tie_rule.1, (tie_rule_broken hδ).1]
    norm_num
  have hW : ∀ j : Fin 5, (j : ℝ) ∈ Set.Icc (0 : ℝ) 4 := fun j =>
    ⟨by positivity, by have := j.isLt; exact_mod_cast (show (j : ℕ) ≤ 4 by omega)⟩
  refine ⟨hm, ?_⟩
  rw [gated_intensity_window hx hW, ← gated_meanCount hx]
  exact hm

end BARS
