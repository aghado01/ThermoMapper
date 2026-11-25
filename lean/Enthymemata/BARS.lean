import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Polynomial
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Data.Set.Card
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Topology.Algebra.Polynomial
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Order.OrderClosedExtr

/-!
# BARS — the per-polynomial readout statements

The first layer of the BARS posterior-curve readout: facts about one polynomial span, and the
witnesses that the count, width and argmax readouts do not commute with averaging. Statements
S46 and S47 of `issues/lean/free-knot-spline-statements-brief.md`, landed from the revised draft
`Protolemmata/BARS/BARS.v2.lean.md`; the superseded first statements are in
`Archeion/BARS-v1-2026-11-24/`.

* **MP-1** `local_max_is_critical` (no interval hypothesis) and `finite_local_max`.
* **SP-1** `level_set_finite`; **SP-2** `unique_crossing_in_monotone_bracket` and its antitone
  dual.
* **Widths** `superlevel_of_peak_bracket`, `peak_width_eq_bracket_roots`: on a single-peak
  bracket the superlevel set is the interval between the two shoulder crossings.
* **MP-2, MP-2′** `count_of_mean_undercounts`, `count_of_mean_overcounts`: the peak count of a
  mean is bounded in neither direction by the counts of the curves.
* **SP-3** `levelWidth_not_affine` and `fwhm_of_mean_ne_mean_of_fwhm`.
* **O1** `argmax_in_closed_form_set`, `argmaxCandidates_finite`, and the two-parabola argmax
  witness `isMaxOn_mean_parabolas_iff`.

## Contracts

* `peakCount` uses full-topology `IsLocalMax` (weak `≤`). Boundary maxima of the restricted curve
  are not counted, and a plateau makes the set infinite, where `ncard` reads `0`. It is a raw
  witness functional, not the prominence-gated readout.
* `levelWidth` is occupancy above a level, summed over every hump; it is a peak width only on a
  single-peak bracket.
* Everything here is per span. The carrier that glues spans is a later statement (S52).
-/

open Set Filter Topology

namespace BARS

/-! ### Local-extremum tools -/

/-- A point with strictly larger values immediately to its right is no local maximum. -/
theorem not_isLocalMax_of_strictMonoOn {f : ℝ → ℝ} {c d x : ℝ}
    (h : StrictMonoOn f (Icc c d)) (hx : x ∈ Ico c d) : ¬ IsLocalMax f x := by
  intro hmax
  have h1 : ∀ᶠ y in 𝓝[>] x, f y ≤ f x := hmax.filter_mono nhdsWithin_le_nhds
  have h2 : ∀ᶠ y in 𝓝[>] x, y ∈ Ioo x d := Ioo_mem_nhdsGT hx.2
  obtain ⟨y, hy1, hy2⟩ := (h1.and h2).exists
  have := h ⟨hx.1, hx.2.le⟩ ⟨hx.1.trans hy2.1.le, hy2.2.le⟩ hy2.1
  linarith

/-- A point with strictly larger values immediately to its left is no local maximum. -/
theorem not_isLocalMax_of_strictAntiOn {f : ℝ → ℝ} {c d x : ℝ}
    (h : StrictAntiOn f (Icc c d)) (hx : x ∈ Ioc c d) : ¬ IsLocalMax f x := by
  intro hmax
  have h1 : ∀ᶠ y in 𝓝[<] x, f y ≤ f x := hmax.filter_mono nhdsWithin_le_nhds
  have h2 : ∀ᶠ y in 𝓝[<] x, y ∈ Ioo c x := Ioo_mem_nhdsLT hx.1
  obtain ⟨y, hy1, hy2⟩ := (h1.and h2).exists
  have := h ⟨hy2.1.le, hy2.2.le.trans hx.2⟩ ⟨hx.1.le, hx.2⟩ hy2.2
  linarith

/-- Rising into `x` and falling out of it makes `x` a local maximum. -/
theorem isLocalMax_of_strictMonoOn_strictAntiOn {f : ℝ → ℝ} {c x d : ℝ} (hc : c < x)
    (hd : x < d) (h₀ : StrictMonoOn f (Icc c x)) (h₁ : StrictAntiOn f (Icc x d)) :
    IsLocalMax f x :=
  isLocalMax_of_mono_anti hc hd (h₀.monotoneOn.mono Ioc_subset_Icc_self)
    (h₁.antitoneOn.mono Ico_subset_Icc_self)

/-- A polynomial whose derivative is positive inside `[a, b]` is strictly increasing on it. -/
theorem strictMonoOn_of_derivative_pos (p : Polynomial ℝ) {a b : ℝ}
    (h : ∀ x ∈ Ioo a b, 0 < (Polynomial.derivative p).eval x) :
    StrictMonoOn (fun x => p.eval x) (Icc a b) :=
  strictMonoOn_of_deriv_pos (convex_Icc a b) p.continuousOn fun x hx => by
    rw [interior_Icc] at hx
    simpa [Polynomial.deriv] using h x hx

/-- A polynomial whose derivative is negative inside `[a, b]` is strictly decreasing on it. -/
theorem strictAntiOn_of_derivative_neg (p : Polynomial ℝ) {a b : ℝ}
    (h : ∀ x ∈ Ioo a b, (Polynomial.derivative p).eval x < 0) :
    StrictAntiOn (fun x => p.eval x) (Icc a b) :=
  strictAntiOn_of_deriv_neg (convex_Icc a b) p.continuousOn fun x hx => by
    rw [interior_Icc] at hx
    simpa [Polynomial.deriv] using h x hx

/-! ### Peaks (MP-1, MP-2, MP-2′) -/

/-- **MP-1** (interval-free). Fermat: a local maximiser of a polynomial is a root of its
derivative. `IsLocalMax` is two-sided, so no bracket hypothesis is needed. -/
theorem local_max_is_critical (p : Polynomial ℝ) (t : ℝ)
    (hmax : IsLocalMax (fun x => p.eval x) t) :
    (Polynomial.derivative p).eval t = 0 := by
  simpa [Polynomial.deriv] using hmax.deriv_eq_zero

/-- The local-max set of a polynomial with nonzero derivative is finite: by MP-1 it lies in the
root set of the derivative. -/
theorem finite_local_max (p : Polynomial ℝ) (hp : Polynomial.derivative p ≠ 0) (a b : ℝ) :
    {t ∈ Icc a b | IsLocalMax (fun x => p.eval x) t}.Finite :=
  (Polynomial.finite_setOf_isRoot hp).subset fun t ht => local_max_is_critical p t ht.2

/-- Number of local maxima of `f` on `[a, b]`. Meaningful only when the peak set is finite;
a plateau makes it infinite and `ncard` reads `0`. Boundary maxima of the restricted curve are
excluded by the full-topology predicate. -/
noncomputable def peakCount (f : ℝ → ℝ) (a b : ℝ) : ℕ :=
  {x ∈ Icc a b | IsLocalMax f x}.ncard

/-- Witness span for MP-2: the antiderivative of `−(X−1)(X−2)(X−3)`, which is
`9/4 − ((x − 1)(x − 3))²/4`. Its local maxima are `1` and `3`, both global, with a minimum at
`2`. -/
noncomputable def mp2F : Polynomial ℝ :=
  Polynomial.C (-(1 : ℝ) / 4) * Polynomial.X ^ 4 + Polynomial.C 2 * Polynomial.X ^ 3
    + Polynomial.C (-(11 : ℝ) / 2) * Polynomial.X ^ 2 + Polynomial.C 6 * Polynomial.X

/-- The reflection of `mp2F`: `mp2G.eval x = mp2F.eval (−x)`, with maxima `−1` and `−3`. -/
noncomputable def mp2G : Polynomial ℝ := mp2F.comp (-Polynomial.X)

theorem mp2F_eval (x : ℝ) : mp2F.eval x = 9 / 4 - ((x - 1) * (x - 3)) ^ 2 / 4 := by
  simp [mp2F]; ring

theorem mp2F_derivative_eval (x : ℝ) :
    (Polynomial.derivative mp2F).eval x = -((x - 1) * (x - 2) * (x - 3)) := by
  simp only [mp2F, Polynomial.derivative_add, Polynomial.derivative_mul, Polynomial.derivative_C,
    Polynomial.derivative_X_pow, Polynomial.derivative_X, zero_mul, zero_add,
    Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow,
    Polynomial.eval_X, Polynomial.eval_one]
  norm_num
  ring

theorem mp2G_eval (x : ℝ) : mp2G.eval x = 9 / 4 - ((x + 1) * (x + 3)) ^ 2 / 4 := by
  simp [mp2G, mp2F]; ring

theorem mp2G_derivative_eval (x : ℝ) :
    (Polynomial.derivative mp2G).eval x = -((x + 1) * (x + 2) * (x + 3)) := by
  simp only [mp2G, Polynomial.derivative_comp, Polynomial.derivative_neg, Polynomial.derivative_X,
    Polynomial.eval_mul, Polynomial.eval_neg, Polynomial.eval_one, Polynomial.eval_comp,
    Polynomial.eval_X, mp2F_derivative_eval]
  ring

/-- The local maxima of `mp2F` on `[−4, 4]` are exactly `1` and `3`. -/
theorem mp2F_peaks :
    {x ∈ Icc (-4 : ℝ) 4 | IsLocalMax (fun y => mp2F.eval y) x} = {1, 3} := by
  have hmax : ∀ x y : ℝ, (x - 1) * (x - 3) = 0 → mp2F.eval y ≤ mp2F.eval x := by
    intro x y hx
    rw [mp2F_eval, mp2F_eval, hx]
    nlinarith [sq_nonneg ((y - 1) * (y - 3))]
  have hrise : StrictMonoOn (fun y => mp2F.eval y) (Icc 2 3) :=
    strictMonoOn_of_derivative_pos mp2F fun x hx => by
      rw [mp2F_derivative_eval]
      nlinarith [mul_pos (mul_pos (sub_pos.2 (by linarith [hx.1] : (1 : ℝ) < x))
        (sub_pos.2 hx.1)) (sub_pos.2 hx.2)]
  ext x
  simp only [mem_setOf_eq, mem_insert_iff, mem_singleton_iff]
  constructor
  · rintro ⟨-, hx⟩
    have hc := local_max_is_critical mp2F x hx
    rw [mp2F_derivative_eval, neg_eq_zero] at hc
    rcases mul_eq_zero.1 hc with h | h
    · rcases mul_eq_zero.1 h with h | h
      · left; linarith
      · exact absurd hx (not_isLocalMax_of_strictMonoOn hrise ⟨by linarith, by linarith⟩)
    · right; linarith
  · rintro (rfl | rfl)
    · exact ⟨by norm_num, Eventually.of_forall fun y => hmax 1 y (by norm_num)⟩
    · exact ⟨by norm_num, Eventually.of_forall fun y => hmax 3 y (by norm_num)⟩

/-- The local maxima of `mp2G` on `[−4, 4]` are exactly `−1` and `−3`. -/
theorem mp2G_peaks :
    {x ∈ Icc (-4 : ℝ) 4 | IsLocalMax (fun y => mp2G.eval y) x} = {-1, -3} := by
  have hmax : ∀ x y : ℝ, (x + 1) * (x + 3) = 0 → mp2G.eval y ≤ mp2G.eval x := by
    intro x y hx
    rw [mp2G_eval, mp2G_eval, hx]
    nlinarith [sq_nonneg ((y + 1) * (y + 3))]
  have hfall : StrictAntiOn (fun y => mp2G.eval y) (Icc (-3) (-2)) :=
    strictAntiOn_of_derivative_neg mp2G fun x hx => by
      rw [mp2G_derivative_eval]
      nlinarith [mul_pos (mul_pos (neg_pos.2 (by linarith [hx.2] : x + 1 < 0))
        (neg_pos.2 (by linarith [hx.2] : x + 2 < 0))) (by linarith [hx.1] : (0 : ℝ) < x + 3)]
  ext x
  simp only [mem_setOf_eq, mem_insert_iff, mem_singleton_iff]
  constructor
  · rintro ⟨-, hx⟩
    have hc := local_max_is_critical mp2G x hx
    rw [mp2G_derivative_eval, neg_eq_zero] at hc
    rcases mul_eq_zero.1 hc with h | h
    · rcases mul_eq_zero.1 h with h | h
      · left; linarith
      · exact absurd hx (not_isLocalMax_of_strictAntiOn hfall ⟨by linarith, by linarith⟩)
    · right; linarith
  · rintro (rfl | rfl)
    · exact ⟨by norm_num, Eventually.of_forall fun y => hmax (-1) y (by norm_num)⟩
    · exact ⟨by norm_num, Eventually.of_forall fun y => hmax (-3) y (by norm_num)⟩

/-- The pointwise mean of `mp2F` and `mp2G` has the single local maximum `0` on `[−4, 4]`: it is
`−x²(x² + 22)/4`, with derivative `−x(x² + 11)`. -/
theorem mp2_mean_peaks :
    {x ∈ Icc (-4 : ℝ) 4 | IsLocalMax (fun y => (mp2F.eval y + mp2G.eval y) / 2) x} = {0} := by
  set q : Polynomial ℝ := Polynomial.C (1 / 2 : ℝ) * (mp2F + mp2G) with hq
  have hfun : (fun y => (mp2F.eval y + mp2G.eval y) / 2) = fun y => q.eval y := by
    funext y; simp [hq]; ring
  have hq' : ∀ x, (Polynomial.derivative q).eval x = -(x * (x ^ 2 + 11)) := by
    intro x
    simp only [hq, Polynomial.derivative_mul, Polynomial.derivative_C, zero_mul, zero_add,
      Polynomial.derivative_add, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_add,
      mp2F_derivative_eval, mp2G_derivative_eval]
    ring
  rw [hfun]
  ext x
  simp only [mem_setOf_eq, mem_singleton_iff]
  constructor
  · rintro ⟨-, hx⟩
    have hc := local_max_is_critical q x hx
    rw [hq', neg_eq_zero] at hc
    rcases mul_eq_zero.1 hc with h | h
    · exact h
    · nlinarith [sq_nonneg x]
  · rintro rfl
    refine ⟨by norm_num, Eventually.of_forall fun y => ?_⟩
    rw [← hfun]
    simp only [mp2F_eval, mp2G_eval]
    nlinarith [sq_nonneg y, sq_nonneg (y ^ 2)]

/-- **MP-2.** The peak count of the mean can undercount: two curves with two maxima each whose
pointwise mean has one. Witnessed by `mp2F` and `mp2G` on `[−4, 4]`. -/
theorem count_of_mean_undercounts :
    ∃ (f g : ℝ → ℝ) (a b : ℝ), a < b ∧
      peakCount f a b = 2 ∧ peakCount g a b = 2 ∧
      peakCount (fun x => (f x + g x) / 2) a b = 1 := by
  refine ⟨fun y => mp2F.eval y, fun y => mp2G.eval y, -4, 4, by norm_num, ?_, ?_, ?_⟩
  · rw [peakCount, mp2F_peaks, ncard_pair (by norm_num)]
  · rw [peakCount, mp2G_peaks, ncard_pair (by norm_num)]
  · change {x ∈ Icc (-4 : ℝ) 4 | IsLocalMax (fun y => (mp2F.eval y + mp2G.eval y) / 2) x}.ncard
      = 1
    rw [mp2_mean_peaks, ncard_singleton]

/-- Witness for MP-2′: a corner at `−1` tilted by `x²/4`, so no piece is flat. -/
noncomputable def cornerL (x : ℝ) : ℝ := -|x + 1| + x ^ 2 / 4

/-- The mirror of `cornerL`, with its corner at `1`. -/
noncomputable def cornerR (x : ℝ) : ℝ := -|x - 1| + x ^ 2 / 4

theorem cornerL_peaks : {x ∈ Icc (-3 : ℝ) 3 | IsLocalMax cornerL x} = {-1} := by
  have h1 : StrictAntiOn cornerL (Icc (-4) (-2)) := by
    intro u hu v hv huv
    simp only [cornerL]
    rw [abs_of_nonpos (show u + 1 ≤ 0 by linarith [hu.2]),
      abs_of_nonpos (show v + 1 ≤ 0 by linarith [hv.2])]
    nlinarith [hv.2]
  have h2 : StrictMonoOn cornerL (Icc (-2) (-1)) := by
    intro u hu v hv huv
    simp only [cornerL]
    rw [abs_of_nonpos (show u + 1 ≤ 0 by linarith [hu.2]),
      abs_of_nonpos (show v + 1 ≤ 0 by linarith [hv.2])]
    nlinarith [hu.1]
  have h3 : StrictAntiOn cornerL (Icc (-1) 2) := by
    intro u hu v hv huv
    simp only [cornerL]
    rw [abs_of_nonneg (show 0 ≤ u + 1 by linarith [hu.1]),
      abs_of_nonneg (show 0 ≤ v + 1 by linarith [hv.1])]
    nlinarith [hv.2]
  have h4 : StrictMonoOn cornerL (Icc 2 4) := by
    intro u hu v hv huv
    simp only [cornerL]
    rw [abs_of_nonneg (show 0 ≤ u + 1 by linarith [hu.1]),
      abs_of_nonneg (show 0 ≤ v + 1 by linarith [hv.1])]
    nlinarith [hu.1]
  ext x
  simp only [mem_setOf_eq, mem_singleton_iff]
  constructor
  · rintro ⟨hx, hmax⟩
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · rcases le_or_gt x (-2) with h | h
      · exact not_isLocalMax_of_strictAntiOn h1 ⟨by linarith [hx.1], h⟩ hmax
      · exact not_isLocalMax_of_strictMonoOn h2 ⟨h.le, hlt⟩ hmax
    · rcases le_or_gt x 2 with h | h
      · exact not_isLocalMax_of_strictAntiOn h3 ⟨hgt, h⟩ hmax
      · exact not_isLocalMax_of_strictMonoOn h4 ⟨h.le, by linarith [hx.2]⟩ hmax
  · rintro rfl
    exact ⟨by norm_num, isLocalMax_of_strictMonoOn_strictAntiOn (by norm_num) (by norm_num) h2 h3⟩

theorem cornerR_peaks : {x ∈ Icc (-3 : ℝ) 3 | IsLocalMax cornerR x} = {1} := by
  have h1 : StrictAntiOn cornerR (Icc (-4) (-2)) := by
    intro u hu v hv huv
    simp only [cornerR]
    rw [abs_of_nonpos (show u - 1 ≤ 0 by linarith [hu.2]),
      abs_of_nonpos (show v - 1 ≤ 0 by linarith [hv.2])]
    nlinarith [hv.2]
  have h2 : StrictMonoOn cornerR (Icc (-2) 1) := by
    intro u hu v hv huv
    simp only [cornerR]
    rw [abs_of_nonpos (show u - 1 ≤ 0 by linarith [hu.2]),
      abs_of_nonpos (show v - 1 ≤ 0 by linarith [hv.2])]
    nlinarith [hu.1]
  have h3 : StrictAntiOn cornerR (Icc 1 2) := by
    intro u hu v hv huv
    simp only [cornerR]
    rw [abs_of_nonneg (show 0 ≤ u - 1 by linarith [hu.1]),
      abs_of_nonneg (show 0 ≤ v - 1 by linarith [hv.1])]
    nlinarith [hv.2]
  have h4 : StrictMonoOn cornerR (Icc 2 4) := by
    intro u hu v hv huv
    simp only [cornerR]
    rw [abs_of_nonneg (show 0 ≤ u - 1 by linarith [hu.1]),
      abs_of_nonneg (show 0 ≤ v - 1 by linarith [hv.1])]
    nlinarith [hu.1]
  ext x
  simp only [mem_setOf_eq, mem_singleton_iff]
  constructor
  · rintro ⟨hx, hmax⟩
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · rcases le_or_gt x (-2) with h | h
      · exact not_isLocalMax_of_strictAntiOn h1 ⟨by linarith [hx.1], h⟩ hmax
      · exact not_isLocalMax_of_strictMonoOn h2 ⟨h.le, hlt⟩ hmax
    · rcases le_or_gt x 2 with h | h
      · exact not_isLocalMax_of_strictAntiOn h3 ⟨hgt, h⟩ hmax
      · exact not_isLocalMax_of_strictMonoOn h4 ⟨h.le, by linarith [hx.2]⟩ hmax
  · rintro rfl
    exact ⟨by norm_num, isLocalMax_of_strictMonoOn_strictAntiOn (by norm_num) (by norm_num) h2 h3⟩

/-- The mean of the two corners is `y + y²/4` left of `−1`, `−1 + y²/4` between the corners and
`−y + y²/4` right of `1`, so its local maxima on `[−3, 3]` are exactly the two corners. -/
theorem corner_mean_peaks :
    {x ∈ Icc (-3 : ℝ) 3 | IsLocalMax (fun y => (cornerL y + cornerR y) / 2) x} = {-1, 1} := by
  set m : ℝ → ℝ := fun y => (cornerL y + cornerR y) / 2 with hm
  have hl : ∀ y, y ≤ -1 → m y = y + y ^ 2 / 4 := by
    intro y hy
    simp only [hm, cornerL, cornerR]
    rw [abs_of_nonpos (by linarith), abs_of_nonpos (by linarith)]; ring
  have hc : ∀ y, -1 ≤ y → y ≤ 1 → m y = -1 + y ^ 2 / 4 := by
    intro y hy hy'
    simp only [hm, cornerL, cornerR]
    rw [abs_of_nonneg (by linarith), abs_of_nonpos (by linarith)]; ring
  have hr : ∀ y, 1 ≤ y → m y = -y + y ^ 2 / 4 := by
    intro y hy
    simp only [hm, cornerL, cornerR]
    rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; ring
  have h1 : StrictAntiOn m (Icc (-4) (-2)) := by
    intro u hu v hv huv
    rw [hl u (by linarith [hu.2]), hl v (by linarith [hv.2])]
    nlinarith [hv.2]
  have h2 : StrictMonoOn m (Icc (-2) (-1)) := by
    intro u hu v hv huv
    rw [hl u hu.2, hl v hv.2]
    nlinarith [hu.1]
  have h3 : StrictAntiOn m (Icc (-1) 0) := by
    intro u hu v hv huv
    rw [hc u hu.1 (by linarith [hu.2]), hc v hv.1 (by linarith [hv.2])]
    nlinarith [hv.2]
  have h4 : StrictMonoOn m (Icc 0 1) := by
    intro u hu v hv huv
    rw [hc u (by linarith [hu.1]) hu.2, hc v (by linarith [hv.1]) hv.2]
    nlinarith [hu.1]
  have h5 : StrictAntiOn m (Icc 1 2) := by
    intro u hu v hv huv
    rw [hr u hu.1, hr v hv.1]
    nlinarith [hv.2]
  have h6 : StrictMonoOn m (Icc 2 4) := by
    intro u hu v hv huv
    rw [hr u (by linarith [hu.1]), hr v (by linarith [hv.1])]
    nlinarith [hu.1]
  ext x
  simp only [mem_setOf_eq, mem_insert_iff, mem_singleton_iff]
  constructor
  · rintro ⟨hx, hmax⟩
    by_contra hne
    push Not at hne
    rcases le_or_gt x (-2) with h | h
    · exact not_isLocalMax_of_strictAntiOn h1 ⟨by linarith [hx.1], h⟩ hmax
    rcases lt_or_gt_of_ne hne.1 with hlt | hgt
    · exact not_isLocalMax_of_strictMonoOn h2 ⟨h.le, hlt⟩ hmax
    rcases le_or_gt x 0 with h' | h'
    · exact not_isLocalMax_of_strictAntiOn h3 ⟨hgt, h'⟩ hmax
    rcases lt_or_gt_of_ne hne.2 with hlt' | hgt'
    · exact not_isLocalMax_of_strictMonoOn h4 ⟨h'.le, hlt'⟩ hmax
    rcases le_or_gt x 2 with h'' | h''
    · exact not_isLocalMax_of_strictAntiOn h5 ⟨hgt', h''⟩ hmax
    · exact not_isLocalMax_of_strictMonoOn h6 ⟨h''.le, by linarith [hx.2]⟩ hmax
  · rintro (rfl | rfl)
    · exact ⟨by norm_num,
        isLocalMax_of_strictMonoOn_strictAntiOn (by norm_num) (by norm_num) h2 h3⟩
    · exact ⟨by norm_num,
        isLocalMax_of_strictMonoOn_strictAntiOn (by norm_num) (by norm_num) h4 h5⟩

/-- **MP-2′** (witness form). The overcount direction: two curves with a single maximum each
whose pointwise mean has two. With MP-2, the peak count admits no signed bound under mixing.
Witnessed by `cornerL` and `cornerR` on `[−3, 3]`. -/
theorem count_of_mean_overcounts :
    ∃ (f g : ℝ → ℝ) (a b : ℝ), a < b ∧
      peakCount f a b = 1 ∧ peakCount g a b = 1 ∧
      peakCount (fun x => (f x + g x) / 2) a b = 2 := by
  refine ⟨cornerL, cornerR, -3, 3, by norm_num, ?_, ?_, ?_⟩
  · rw [peakCount, cornerL_peaks, ncard_singleton]
  · rw [peakCount, cornerR_peaks, ncard_singleton]
  · rw [peakCount, corner_mean_peaks, ncard_pair (by norm_num)]

/-! ### Spans (SP-1, SP-2 and its dual, widths, SP-3) -/

/-- **SP-1.** The `ℓ`-level set of a polynomial other than the constant `ℓ` is finite. -/
theorem level_set_finite (p : Polynomial ℝ) (ℓ : ℝ) (hp : p ≠ Polynomial.C ℓ) (a b : ℝ) :
    {x ∈ Icc a b | p.eval x = ℓ}.Finite := by
  have h0 : p - Polynomial.C ℓ ≠ 0 := sub_ne_zero.mpr hp
  refine (Polynomial.finite_setOf_isRoot h0).subset ?_
  rintro x ⟨-, hx⟩
  simp [Polynomial.IsRoot, hx]

/-- **SP-2** (rising shoulder). A strictly increasing continuous bracket straddling `ℓ` has
exactly one crossing: the intermediate value theorem for existence, injectivity for
uniqueness. -/
theorem unique_crossing_in_monotone_bracket
    (f : ℝ → ℝ) (a b ℓ : ℝ) (hab : a ≤ b)
    (hcont : ContinuousOn f (Icc a b)) (hmono : StrictMonoOn f (Icc a b))
    (hlo : f a ≤ ℓ) (hhi : ℓ ≤ f b) :
    ∃! x, x ∈ Icc a b ∧ f x = ℓ := by
  obtain ⟨x, hx, hfx⟩ := intermediate_value_Icc hab hcont ⟨hlo, hhi⟩
  refine ⟨x, ⟨hx, hfx⟩, ?_⟩
  rintro y ⟨hy, hfy⟩
  exact hmono.injOn hy hx (hfy.trans hfx.symm)

/-- **SP-2, antitone dual** (falling shoulder). A peak's width needs both shoulders. -/
theorem unique_crossing_in_antitone_bracket
    (f : ℝ → ℝ) (a b ℓ : ℝ) (hab : a ≤ b)
    (hcont : ContinuousOn f (Icc a b)) (hanti : StrictAntiOn f (Icc a b))
    (hhi : ℓ ≤ f a) (hlo : f b ≤ ℓ) :
    ∃! x, x ∈ Icc a b ∧ f x = ℓ := by
  obtain ⟨x, hx, hfx⟩ := intermediate_value_Icc' hab hcont ⟨hlo, hhi⟩
  refine ⟨x, ⟨hx, hfx⟩, ?_⟩
  rintro y ⟨hy, hfy⟩
  exact hanti.injOn hy hx (hfy.trans hfx.symm)

/-- Measure of the superlevel set `{x ∈ [a, b] | ℓ ≤ f x}`: occupancy above `ℓ`, summed over
every hump. A peak width only on a single-peak bracket (`peak_width_eq_bracket_roots`). -/
noncomputable def levelWidth (f : ℝ → ℝ) (a b ℓ : ℝ) : ℝ :=
  (MeasureTheory.volume {x ∈ Icc a b | ℓ ≤ f x}).toReal

/-- `levelWidth` of a superlevel set that is an interval is that interval's length. -/
theorem levelWidth_eq_of_superlevel_eq {f : ℝ → ℝ} {a b ℓ c d : ℝ} (hcd : c ≤ d)
    (h : {x ∈ Icc a b | ℓ ≤ f x} = Icc c d) : levelWidth f a b ℓ = d - c := by
  rw [levelWidth, h, Real.volume_Icc, ENNReal.toReal_ofReal (sub_nonneg.mpr hcd)]

/-- On a single-peak bracket, rising on `[a, t]` and falling on `[t, b]`, the superlevel set is
exactly the interval between the shoulder crossings. Order-theoretic; no continuity is used. -/
theorem superlevel_of_peak_bracket
    (f : ℝ → ℝ) (a t b ℓ xL xR : ℝ)
    (hmono : StrictMonoOn f (Icc a t)) (hanti : StrictAntiOn f (Icc t b))
    (hxL : xL ∈ Icc a t) (hfxL : f xL = ℓ)
    (hxR : xR ∈ Icc t b) (hfxR : f xR = ℓ) :
    {x ∈ Icc a b | ℓ ≤ f x} = Icc xL xR := by
  ext x
  simp only [mem_setOf_eq, mem_Icc]
  constructor
  · rintro ⟨⟨hax, hxb⟩, hx⟩
    rcases le_total x t with hxt | hxt
    · refine ⟨?_, hxt.trans hxR.1⟩
      by_contra hlt
      push Not at hlt
      have := hmono ⟨hax, hxt⟩ hxL hlt
      linarith
    · refine ⟨hxL.2.trans hxt, ?_⟩
      by_contra hlt
      push Not at hlt
      have := hanti hxR ⟨hxt, hxb⟩ hlt
      linarith
  · rintro ⟨hLx, hxR'⟩
    refine ⟨⟨hxL.1.trans hLx, hxR'.trans hxR.2⟩, ?_⟩
    rcases le_total x t with hxt | hxt
    · rw [← hfxL]
      exact hmono.monotoneOn hxL ⟨hxL.1.trans hLx, hxt⟩ hLx
    · rw [← hfxR]
      exact hanti.antitoneOn ⟨hxt, hxR'.trans hxR.2⟩ hxR hxR'

/-- Per-peak width: on a single-peak bracket, `levelWidth` is the difference of the two shoulder
roots; the FWHM when `ℓ` is half the peak. -/
theorem peak_width_eq_bracket_roots
    (f : ℝ → ℝ) (a t b ℓ xL xR : ℝ)
    (hmono : StrictMonoOn f (Icc a t)) (hanti : StrictAntiOn f (Icc t b))
    (hxL : xL ∈ Icc a t) (hfxL : f xL = ℓ)
    (hxR : xR ∈ Icc t b) (hfxR : f xR = ℓ) :
    levelWidth f a b ℓ = xR - xL :=
  levelWidth_eq_of_superlevel_eq (hxL.2.trans hxR.1)
    (superlevel_of_peak_bracket f a t b ℓ xL xR hmono hanti hxL hfxL hxR hfxR)

/-- **SP-3a.** `levelWidth` is not affine in the curve. Constants witness it, so this certifies
non-affinity and nothing about a half-maximum width. -/
theorem levelWidth_not_affine :
    ∃ (f g : ℝ → ℝ) (a b ℓ : ℝ), a < b ∧
      levelWidth (fun x => (f x + g x) / 2) a b ℓ ≠
        (levelWidth f a b ℓ + levelWidth g a b ℓ) / 2 := by
  refine ⟨fun _ => 1, fun _ => -1, 0, 1, 0, one_pos, ?_⟩
  have h1 : levelWidth (fun _ => (1 : ℝ)) 0 1 0 = 1 - 0 :=
    levelWidth_eq_of_superlevel_eq zero_le_one (by ext x; simp)
  have h3 : levelWidth (fun x => ((fun _ => (1 : ℝ)) x + (fun _ => (-1 : ℝ)) x) / 2) 0 1 0
      = 1 - 0 :=
    levelWidth_eq_of_superlevel_eq zero_le_one (by ext x; simp)
  have h2 : levelWidth (fun _ => (-1 : ℝ)) 0 1 0 = 0 := by
    have : {x ∈ Icc (0 : ℝ) 1 | (0 : ℝ) ≤ (fun _ => (-1 : ℝ)) x} = ∅ := by ext x; norm_num
    rw [levelWidth, this, MeasureTheory.measure_empty, ENNReal.toReal_zero]
  rw [h1, h2, h3]
  norm_num

/-- Draw-relative global level: half the supremum of the curve on the window. -/
noncomputable def halfMax (f : ℝ → ℝ) (a b : ℝ) : ℝ := sSup (f '' Icc a b) / 2

/-- Global half-maximum occupancy. -/
noncomputable def fwhm (f : ℝ → ℝ) (a b : ℝ) : ℝ := levelWidth f a b (halfMax f a b)

theorem halfMax_eq_of_isGreatest {f : ℝ → ℝ} {a b M : ℝ} (h : IsGreatest (f '' Icc a b) M) :
    halfMax f a b = M / 2 := by
  rw [halfMax, h.csSup_eq]

/-- A tent of height one and half-base `w`. -/
noncomputable def tent (w x : ℝ) : ℝ := max 0 (1 - |x| / w)

theorem continuous_tent (w : ℝ) : Continuous (tent w) :=
  continuous_const.max (continuous_const.sub (continuous_abs.div_const w))

theorem tent_isGreatest {w : ℝ} (hw : 0 < w) : IsGreatest (tent w '' Icc (-2) 2) 1 := by
  refine ⟨⟨0, by norm_num, by simp [tent]⟩, ?_⟩
  rintro _ ⟨y, -, rfl⟩
  exact max_le zero_le_one (by linarith [div_nonneg (abs_nonneg y) hw.le])

theorem tent_mean_isGreatest :
    IsGreatest ((fun x => (tent 1 x + tent 2 x) / 2) '' Icc (-2) 2) 1 := by
  refine ⟨⟨0, by norm_num, by simp [tent]⟩, ?_⟩
  rintro _ ⟨y, -, rfl⟩
  have h1 : tent 1 y ≤ 1 := max_le zero_le_one (by linarith [abs_nonneg y, div_one |y|])
  have h2 : tent 2 y ≤ 1 :=
    max_le zero_le_one (by linarith [div_nonneg (abs_nonneg y) zero_le_two])
  linarith

/-- The tent of half-base 1 has half-maximum width 1 on `[−2, 2]`. -/
theorem fwhm_tent_one : fwhm (tent 1) (-2) 2 = 1 := by
  rw [fwhm, halfMax_eq_of_isGreatest (tent_isGreatest one_pos)]
  have := levelWidth_eq_of_superlevel_eq (f := tent 1) (a := -2) (b := 2) (ℓ := 1 / 2)
    (c := -1 / 2) (d := 1 / 2) (by norm_num) (by
      ext x
      simp only [mem_setOf_eq, mem_Icc, tent, div_one, le_max_iff]
      constructor
      · rintro ⟨-, h | h⟩
        · norm_num at h
        · exact ⟨by linarith [neg_abs_le x], by linarith [le_abs_self x]⟩
      · intro hx
        have : |x| ≤ 1 / 2 := abs_le.2 ⟨by linarith [hx.1], hx.2⟩
        exact ⟨⟨by linarith [hx.1], by linarith [hx.2]⟩, Or.inr (by linarith)⟩)
  rw [this]; norm_num

/-- The tent of half-base 2 has half-maximum width 2. -/
theorem fwhm_tent_two : fwhm (tent 2) (-2) 2 = 2 := by
  rw [fwhm, halfMax_eq_of_isGreatest (tent_isGreatest two_pos)]
  have := levelWidth_eq_of_superlevel_eq (f := tent 2) (a := -2) (b := 2) (ℓ := 1 / 2)
    (c := -1) (d := 1) (by norm_num) (by
      ext x
      simp only [mem_setOf_eq, mem_Icc, tent, le_max_iff]
      constructor
      · rintro ⟨-, h | h⟩
        · norm_num at h
        · exact ⟨by linarith [neg_abs_le x], by linarith [le_abs_self x]⟩
      · intro hx
        have : |x| ≤ 1 := abs_le.2 hx
        exact ⟨⟨by linarith [hx.1], by linarith [hx.2]⟩, Or.inr (by linarith)⟩)
  rw [this]; norm_num

/-- Their mean has half-maximum width 4/3. -/
theorem fwhm_tent_mean : fwhm (fun x => (tent 1 x + tent 2 x) / 2) (-2) 2 = 4 / 3 := by
  rw [fwhm, halfMax_eq_of_isGreatest tent_mean_isGreatest]
  have := levelWidth_eq_of_superlevel_eq (f := fun x => (tent 1 x + tent 2 x) / 2)
    (a := -2) (b := 2) (ℓ := 1 / 2) (c := -2 / 3) (d := 2 / 3) (by norm_num) (by
      ext x
      simp only [mem_setOf_eq, mem_Icc, tent, div_one]
      have ha := abs_nonneg x
      constructor
      · rintro ⟨-, h⟩
        suffices hle : |x| ≤ 2 / 3 from
          ⟨by linarith [neg_abs_le x], by linarith [le_abs_self x]⟩
        by_contra hlt
        push Not at hlt
        rcases le_total (1 - |x|) 0 with h1 | h1
        · rw [max_eq_left h1] at h
          have h3 : max 0 (1 - |x| / 2) ≤ 1 / 2 := max_le (by norm_num) (by linarith)
          linarith
        · rw [max_eq_right h1, max_eq_right (by linarith)] at h
          linarith
      · intro hx
        have hx' : |x| ≤ 2 / 3 := abs_le.2 ⟨by linarith [hx.1], hx.2⟩
        refine ⟨⟨by linarith [hx.1], by linarith [hx.2]⟩, ?_⟩
        rw [max_eq_right (by linarith), max_eq_right (by linarith)]
        linarith)
  rw [this]; norm_num

/-- **SP-3.** The global half-maximum width does not commute with averaging, even for
continuous single-peak curves with the level tied to each curve. Witness on `[−2, 2]`: tents
of half-base `1` and `2` have widths `1` and `2`; their mean is `1 − 3|x|/4` on `[−1, 1]`, with
width `4/3 ≠ 3/2`. -/
theorem fwhm_of_mean_ne_mean_of_fwhm :
    ∃ (f g : ℝ → ℝ) (a b : ℝ), a < b ∧
      ContinuousOn f (Icc a b) ∧ ContinuousOn g (Icc a b) ∧
      fwhm (fun x => (f x + g x) / 2) a b ≠ (fwhm f a b + fwhm g a b) / 2 := by
  refine ⟨tent 1, tent 2, -2, 2, by norm_num, (continuous_tent 1).continuousOn,
    (continuous_tent 2).continuousOn, ?_⟩
  rw [fwhm_tent_mean, fwhm_tent_one, fwhm_tent_two]
  norm_num

/-! ### The closed-span argmax (O1) -/

/-- **O1.** A maximiser of a polynomial on a closed span is an end or a root of the derivative.
No non-constant hypothesis: a constant polynomial satisfies the third disjunct everywhere. -/
theorem argmax_in_closed_form_set
    (p : Polynomial ℝ) (a b t : ℝ)
    (ht : t ∈ Icc a b)
    (hmax : IsMaxOn (fun x => p.eval x) (Icc a b) t) :
    t = a ∨ t = b ∨ (Polynomial.derivative p).eval t = 0 := by
  rcases eq_or_lt_of_le ht.1 with h | h
  · exact Or.inl h.symm
  rcases eq_or_lt_of_le ht.2 with h' | h'
  · exact Or.inr (Or.inl h')
  exact Or.inr (Or.inr (local_max_is_critical p t (hmax.isLocalMax (Icc_mem_nhds h h'))))

/-- The closed-form candidates for a maximiser on `[a, b]`: the two ends and the interior roots of
the derivative. -/
def argmaxCandidates (p : Polynomial ℝ) (a b : ℝ) : Set ℝ :=
  {a, b} ∪ {x ∈ Ioo a b | (Polynomial.derivative p).eval x = 0}

/-- Every maximiser on the closed span is a candidate. -/
theorem argmax_mem_candidates (p : Polynomial ℝ) (a b t : ℝ) (ht : t ∈ Icc a b)
    (hmax : IsMaxOn (fun x => p.eval x) (Icc a b) t) : t ∈ argmaxCandidates p a b := by
  rcases eq_or_lt_of_le ht.1 with h | h
  · exact Or.inl (Or.inl h.symm)
  rcases eq_or_lt_of_le ht.2 with h' | h'
  · exact Or.inl (Or.inr h')
  exact Or.inr ⟨⟨h, h'⟩, local_max_is_critical p t (hmax.isLocalMax (Icc_mem_nhds h h'))⟩

/-- The candidate set is finite when the derivative is not zero. -/
theorem argmaxCandidates_finite (p : Polynomial ℝ) (hp : Polynomial.derivative p ≠ 0)
    (a b : ℝ) : (argmaxCandidates p a b).Finite :=
  ((finite_singleton b).insert a).union
    ((Polynomial.finite_setOf_isRoot hp).subset fun _ hx => hx.2)

/-- The key identity behind the two-parabola witness. -/
theorem parabola_sum_identity (a b s t y : ℝ) :
    (a + b) * (a * (y - s) ^ 2 + b * (y - t) ^ 2)
      = ((a + b) * y - (a * s + b * t)) ^ 2 + a * b * (s - t) ^ 2 := by
  ring

/-- **The argmax witness** (C3). For `f = −a(x − s)²` and `g = −b(x − t)²` with `a, b > 0`, the
only maximiser of the mean `(f + g)/2` is `(as + bt)/(a + b)`. -/
theorem isMaxOn_mean_parabolas_iff {a b s t : ℝ} (ha : 0 < a) (hb : 0 < b) (x : ℝ) :
    IsMaxOn (fun y => (-a * (y - s) ^ 2 + -b * (y - t) ^ 2) / 2) univ x ↔
      x = (a * s + b * t) / (a + b) := by
  have hab : 0 < a + b := add_pos ha hb
  set m := (a * s + b * t) / (a + b) with hm_def
  have hm : (a + b) * m - (a * s + b * t) = 0 := by
    rw [hm_def, mul_div_cancel₀ _ hab.ne', sub_self]
  rw [isMaxOn_univ_iff]
  constructor
  · intro hx
    have h := hx m
    have h' : (a + b) * (a * (x - s) ^ 2 + b * (x - t) ^ 2)
        ≤ (a + b) * (a * (m - s) ^ 2 + b * (m - t) ^ 2) :=
      mul_le_mul_of_nonneg_left (by linarith) hab.le
    rw [parabola_sum_identity, parabola_sum_identity, hm] at h'
    have hsq : ((a + b) * x - (a * s + b * t)) ^ 2 = 0 :=
      le_antisymm (by nlinarith) (sq_nonneg _)
    have hlin := pow_eq_zero_iff (two_ne_zero) |>.1 hsq
    rw [hm_def, eq_div_iff hab.ne']
    linarith
  · rintro rfl y
    have h' : (a + b) * (a * (m - s) ^ 2 + b * (m - t) ^ 2)
        ≤ (a + b) * (a * (y - s) ^ 2 + b * (y - t) ^ 2) := by
      rw [parabola_sum_identity, parabola_sum_identity, hm]
      nlinarith [sq_nonneg ((a + b) * y - (a * s + b * t))]
    have := le_of_mul_le_mul_left h' hab
    linarith

/-- The mean's maximiser is the midpoint of the two maximisers exactly when the curvatures are
equal or the maximisers coincide. -/
theorem parabola_argmax_eq_midpoint_iff {a b s t : ℝ} (ha : 0 < a) (hb : 0 < b) :
    (a * s + b * t) / (a + b) = (s + t) / 2 ↔ a = b ∨ s = t := by
  rw [div_eq_div_iff (add_pos ha hb).ne' two_ne_zero]
  constructor
  · intro h
    have : (a - b) * (s - t) = 0 := by linear_combination h
    rcases mul_eq_zero.1 this with h | h
    · left; linarith
    · right; linarith
  · rintro (rfl | rfl) <;> ring

/-- So the argmax of the mean is not the mean of the argmaxes when the curvatures differ and the
maximisers differ. -/
theorem argmax_mean_ne_mean_argmax {a b s t : ℝ} (ha : 0 < a) (hb : 0 < b) (hne : a ≠ b)
    (hst : s ≠ t) (x : ℝ)
    (hx : IsMaxOn (fun y => (-a * (y - s) ^ 2 + -b * (y - t) ^ 2) / 2) univ x) :
    x ≠ (s + t) / 2 := by
  rw [(isMaxOn_mean_parabolas_iff ha hb x).1 hx]
  intro h
  rcases (parabola_argmax_eq_midpoint_iff ha hb).1 h with h | h
  · exact hne h
  · exact hst h

/-! ### Witnesses

Each `example` instantiates a result's hypotheses on a concrete object. The existential
statements (`count_of_mean_undercounts`, `count_of_mean_overcounts`, `levelWidth_not_affine`,
`fwhm_of_mean_ne_mean_of_fwhm`) carry no hypotheses; their proofs are the witnesses. -/

/-- MP-1 at the top of `−x²`. -/
example : (Polynomial.derivative (-Polynomial.X ^ 2 : Polynomial ℝ)).eval 0 = 0 :=
  local_max_is_critical _ 0 (Eventually.of_forall fun y => by simp; nlinarith [sq_nonneg y])

/-- `finite_local_max` for `x²`, whose derivative `2x` is not zero. -/
example : Set.Finite
    {t ∈ Icc (-1 : ℝ) 1 | IsLocalMax (fun x => (Polynomial.X ^ 2 : Polynomial ℝ).eval x) t} := by
  refine finite_local_max _ ?_ (-1) 1
  intro h
  have := congrArg (Polynomial.eval 1) h
  simp at this

/-- SP-1 for `x` at level `0`. -/
example : {x ∈ Icc (0 : ℝ) 1 | (Polynomial.X : Polynomial ℝ).eval x = 0}.Finite := by
  refine level_set_finite _ 0 ?_ 0 1
  intro h
  have := congrArg (Polynomial.eval 1) h
  simp at this

/-- SP-2 for the identity on `[0, 1]` at level `1/2`. -/
example : ∃! x, x ∈ Icc (0 : ℝ) 1 ∧ id x = 1 / 2 :=
  unique_crossing_in_monotone_bracket id 0 1 (1 / 2) zero_le_one continuousOn_id
    (strictMono_id.strictMonoOn _) (by norm_num) (by norm_num)

/-- The dual for `−x` on `[0, 1]` at level `−1/2`. -/
example : ∃! x, x ∈ Icc (0 : ℝ) 1 ∧ -x = -1 / 2 :=
  unique_crossing_in_antitone_bracket (fun x => -x) 0 1 (-1 / 2) zero_le_one
    continuousOn_neg (fun _ _ _ _ h => neg_lt_neg h) (by norm_num) (by norm_num)

/-- The bracket width for `−x²` on `[−1, 1]` at level `−1/4`: the crossings are `±1/2`. -/
example : levelWidth (fun x => -x ^ 2) (-1) 1 (-1 / 4) = 1 / 2 - -1 / 2 := by
  refine peak_width_eq_bracket_roots (fun x => -x ^ 2) (-1) 0 1 (-1 / 4) (-1 / 2) (1 / 2)
    ?_ ?_ (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  · intro u hu v hv huv
    simp only
    nlinarith [hv.2]
  · intro u hu v hv huv
    simp only
    nlinarith [hu.1]

/-- O1 at an end: `x` on `[0, 1]` peaks at `1`. -/
example : (1 : ℝ) = 0 ∨ (1 : ℝ) = 1 ∨
    (Polynomial.derivative (Polynomial.X : Polynomial ℝ)).eval 1 = 0 :=
  argmax_in_closed_form_set _ 0 1 1 (by norm_num) fun y hy => by simpa using hy.2

/-- The candidate set of `x³ − x` on `[−2, 2]` is finite. -/
example : (argmaxCandidates (Polynomial.X ^ 3 - Polynomial.X) (-2) 2).Finite := by
  refine argmaxCandidates_finite _ ?_ (-2) 2
  intro h
  have := congrArg (Polynomial.eval 0) h
  simp at this

/-- The two-parabola witness at `a = 1, b = 3, s = 0, t = 4`: the mean peaks at `3`, not at the
midpoint `2`. -/
example : IsMaxOn (fun y => (-1 * (y - 0) ^ 2 + -3 * (y - 4) ^ 2) / 2) univ (3 : ℝ) ∧
    (3 : ℝ) ≠ (0 + 4) / 2 := by
  refine ⟨(isMaxOn_mean_parabolas_iff one_pos (by norm_num) 3).2 (by norm_num), ?_⟩
  exact argmax_mean_ne_mean_argmax one_pos (by norm_num : (0 : ℝ) < 3) (by norm_num)
    (by norm_num) 3 ((isMaxOn_mean_parabolas_iff one_pos (by norm_num) 3).2 (by norm_num))

end BARS
