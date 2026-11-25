import Enthymemata.BARS.Prominence

/-!
# The branch-relative width does not commute with averaging (S93)

Statement S93 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md` (C3's width,
the ledger's step 5). On two curves of the carrier, the tents of half-base 1 and 2 on `[−2, 2]`,
with their candidate list `−2, 0, 2`: the death level `c` of S69 at the top, both ends cut, is `0`
for each and for their mean, the height `h` is `1`, and at the span level `h − ρ(h − c)` with
`ρ = ½` the width of the mean is `4/3` while the mean of the widths is `3/2`
(`branchWidth_mean_ne`). `fwhm_of_mean_ne_mean_of_fwhm` is the half-maximum form, which this
reaches with `c` read from the barcode.
-/

open PathPersistence Spline.PiecewisePoly

namespace BARS

/-- The candidate list `−2, 0, 2`. -/
noncomputable def tentPoints : Fin 3 → ℝ := ![-2, 0, 2]

/-- The tents of half-base `1` and `2`, and their mean, read at `−2, 0, 2`: `(0, 1, 0)`. -/
theorem tent_on_points {w : ℝ} (hw : 1 ≤ w) (hw2 : w ≤ 2) :
    (fun i => tent w (tentPoints i)) = ![0, 1, 0] := by
  funext i
  fin_cases i
  · simp only [tentPoints, tent]
    norm_num
    rw [le_div_iff₀ (by linarith)]
    linarith
  · simp [tentPoints, tent]
  · simp only [tentPoints, tent]
    norm_num
    rw [le_div_iff₀ (by linarith)]
    linarith

theorem tentMean_on_points :
    (fun i => (tent 1 (tentPoints i) + tent 2 (tentPoints i)) / 2) = ![0, 1, 0] := by
  have h1 := congrFun (tent_on_points (w := 1) le_rfl one_le_two)
  have h2 := congrFun (tent_on_points (w := 2) one_le_two le_rfl)
  funext i
  rw [h1, h2]
  fin_cases i <;> simp

/-- **S69 at the top of `(0, 1, 0)`, both ends cut:** the death level is `0`. -/
theorem deathLevel_bump : deathLevel ![(0 : ℝ), 1, 0] {0, Fin.last 2} 1 = some 0 := by
  have hpos : ∀ v, (0 : ℝ) ≤ ![(0 : ℝ), 1, 0] v := fun v => by fin_cases v <;> simp
  have hL : floorL ![(0 : ℝ), 1, 0] 1 = 0 := floorL_one rfl (by simp) hpos
  have hm : (2 : Fin 3) ∈ scanR ![(0 : ℝ), 1, 0] 1 := mem_scanR.2 ⟨by decide, fun u h1 h2 => by
    fin_cases u <;> simp_all⟩
  have hR : floorR ![(0 : ℝ), 1, 0] 1 = 0 :=
    le_antisymm ((floorR_le hm).trans (by simp)) (le_floorR fun v _ => hpos v)
  rw [deathLevel_both_cut (by decide) (by decide), hL, hR, max_self]

/-- **S93.** On the tents of half-base 1 and 2, curves of the carrier, and their mean, with the
death level `c = 0` of S69 at the top of each candidate list and the height `h = 1`, the width at
the span level `h − ρ(h − c)`, `ρ = ½`, of the mean is not the mean of the widths. -/
theorem branchWidth_mean_ne :
    deathLevel ((tentCurve 1).eval ∘ tentPoints) {0, Fin.last 2} 1 = some 0 ∧
      deathLevel ((tentCurve 2).eval ∘ tentPoints) {0, Fin.last 2} 1 = some 0 ∧
      deathLevel ((affineComb (1 / 2) (tentCurve 1) (tentCurve 2)).eval ∘ tentPoints)
        {0, Fin.last 2} 1 = some 0 ∧
      levelWidth (affineComb (1 / 2) (tentCurve 1) (tentCurve 2)).eval (-2) 2
          (1 - 1 / 2 * (1 - 0)) ≠
        (levelWidth (tentCurve 1).eval (-2) 2 (1 - 1 / 2 * (1 - 0)) +
          levelWidth (tentCurve 2).eval (-2) 2 (1 - 1 / 2 * (1 - 0))) / 2 := by
  have e1 : (tentCurve 1).eval ∘ tentPoints = ![0, 1, 0] := by
    rw [tentCurve_eval one_pos]; exact tent_on_points le_rfl one_le_two
  have e2 : (tentCurve 2).eval ∘ tentPoints = ![0, 1, 0] := by
    rw [tentCurve_eval two_pos]; exact tent_on_points one_le_two le_rfl
  have em : (affineComb (1 / 2) (tentCurve 1) (tentCurve 2)).eval ∘ tentPoints = ![0, 1, 0] := by
    rw [affineComb_half_eval, tentCurve_eval one_pos, tentCurve_eval two_pos]
    exact tentMean_on_points
  refine ⟨by rw [e1]; exact deathLevel_bump, by rw [e2]; exact deathLevel_bump,
    by rw [em]; exact deathLevel_bump, ?_⟩
  have hl : (1 : ℝ) - 1 / 2 * (1 - 0) = 1 / 2 := by norm_num
  have w1 : levelWidth (tent 1) (-2) 2 (1 / 2) = 1 := by
    have := fwhm_tent_one
    rwa [fwhm, halfMax_eq_of_isGreatest (tent_isGreatest one_pos)] at this
  have w2 : levelWidth (tent 2) (-2) 2 (1 / 2) = 2 := by
    have := fwhm_tent_two
    rwa [fwhm, halfMax_eq_of_isGreatest (tent_isGreatest two_pos)] at this
  have wm : levelWidth (fun x => (tent 1 x + tent 2 x) / 2) (-2) 2 (1 / 2) = 4 / 3 := by
    have := fwhm_tent_mean
    rwa [fwhm, halfMax_eq_of_isGreatest tent_mean_isGreatest] at this
  rw [hl, affineComb_half_eval, tentCurve_eval one_pos, tentCurve_eval two_pos, w1, w2, wm]
  norm_num

end BARS
