import Enthymemata.Spline.Features
import Enthymemata.Spline.ZeroCount
import Mathlib.Analysis.Convex.Deriv
import Mathlib.Topology.EMetricSpace.BoundedVariation

/-!
# Features on the carrier (S54, second part)

Statement S54 of `issues/lean/free-knot-spline-statements-brief.md`: S46's witnesses as curves of
the carrier (S54e), A7 with B4.4, B4.3, and B7.1.

* `count_of_mean_undercounts_carrier`, `count_of_mean_overcounts_carrier`,
  `fwhm_of_mean_ne_mean_of_fwhm_carrier` (S54e): the count and width witnesses of S46 as curves of
  the carrier (`ofPoly`, `cornerCurve`, `tentCurve`), each of order 0, with the mean taken by
  `affineComb ½`.
* `eval_eq_chord`, `nonneg_on_span_iff`, `ncard_zeros_on_span` (A7, B4.4 per span): on a span, a
  continuous curve of degree at most one is the chord of its end values; it is nonnegative there
  exactly when they are, and it has exactly one zero inside when they have strictly opposite signs
  and none when they share a strict sign.
* `ncard_zeros_sum_eq_signChanges`, `cubic_inflections_eq_signChanges` (B4.4): summed over a
  sorted break sequence, the zeros of `f″` of a cubic with simple knots number the sign changes in
  the sequence of its values at the breaks.
* `convexOn_of_secondDeriv_nonneg_at_breaks` (A7): if those values are nonnegative, the cubic is
  convex on the stretch.
* `eVariationOn_eq_sum` (B7.1): the total variation over sorted candidates is the sum of the
  absolute differences of consecutive values.
* `turns_count`, `localMax_eq_localMin_add_one`, `steepest_eq_flattest_add_one` (B4.3): between
  two consecutive critical points of a curve of order 2, where `f″` vanishes at finitely many
  points, the steepest points outnumber the flattest by one.
-/

open Set Filter Topology Polynomial

namespace Spline

namespace PiecewisePoly

/-! ### S54e: S46's witnesses on the carrier -/

theorem ofPoly_eval (P : ℝ[X]) : (ofPoly P).eval = fun x => P.eval x := rfl

theorem ofPoly_agreeOrder (P : ℝ[X]) (r : ℕ) : (ofPoly P).AgreeOrder r :=
  fun _ _ _ _ _ _ => rfl

theorem affineComb_half_eval (f g : PiecewisePoly) :
    (affineComb (1 / 2) f g).eval = fun x => (f.eval x + g.eval x) / 2 :=
  funext fun x => by rw [affineComb, eval_lincomb]; ring

/-- **S54e, MP-2 on the carrier.** -/
theorem count_of_mean_undercounts_carrier :
    ∃ f g : PiecewisePoly, f.AgreeOrder 0 ∧ g.AgreeOrder 0 ∧
      BARS.peakCount f.eval (-4) 4 = 2 ∧ BARS.peakCount g.eval (-4) 4 = 2 ∧
      BARS.peakCount (affineComb (1 / 2) f g).eval (-4) 4 = 1 := by
  refine ⟨ofPoly BARS.mp2F, ofPoly BARS.mp2G, ofPoly_agreeOrder _ 0, ofPoly_agreeOrder _ 0,
    ?_, ?_, ?_⟩
  · rw [ofPoly_eval, BARS.peakCount, BARS.mp2F_peaks, Set.ncard_pair (by norm_num)]
  · rw [ofPoly_eval, BARS.peakCount, BARS.mp2G_peaks, Set.ncard_pair (by norm_num)]
  · rw [affineComb_half_eval]
    change BARS.peakCount (fun x => (BARS.mp2F.eval x + BARS.mp2G.eval x) / 2) (-4) 4 = 1
    rw [BARS.peakCount, BARS.mp2_mean_peaks, Set.ncard_singleton]

/-- A corner at `c`, tilted by `x²/4`: `−|x − c| + x²/4`, one break. -/
noncomputable def cornerCurve (c : ℝ) : PiecewisePoly where
  breaks := {c}
  piece x := if x < c then X - C c + C (1 / 4) * X ^ 2 else -(X - C c) + C (1 / 4) * X ^ 2
  piece_eq x y hxy h := by
    rcases h c (Finset.mem_singleton_self c) with h0 | h0
    · simp [not_lt.2 h0, not_lt.2 (h0.trans hxy)]
    · simp [h0, lt_of_le_of_lt hxy h0]

theorem cornerCurve_eval (c : ℝ) : (cornerCurve c).eval = fun x => -|x - c| + x ^ 2 / 4 :=
  funext fun x => by
    simp only [eval, cornerCurve]
    split_ifs with h
    · rw [abs_of_neg (by linarith : x - c < 0)]
      simp only [Polynomial.eval_add, Polynomial.eval_sub, Polynomial.eval_mul, eval_X, eval_C,
        eval_pow]
      ring
    · rw [abs_of_nonneg (by linarith : 0 ≤ x - c)]
      simp only [Polynomial.eval_add, Polynomial.eval_neg, Polynomial.eval_sub,
        Polynomial.eval_mul, eval_X, eval_C, eval_pow]
      ring

theorem cornerCurve_agreeOrder (c : ℝ) : (cornerCurve c).AgreeOrder 0 := by
  refine (cornerCurve c).agreeOrder_of_breaks fun b hb => ⟨c - 1, ?_, ?_, ?_⟩
  · rw [Finset.mem_singleton.1 hb]; linarith
  · intro d hd
    rw [Finset.mem_singleton.1 hd, Finset.mem_singleton.1 hb]
    exact Or.inr le_rfl
  · intro j hj
    rw [Nat.le_zero.1 hj, Finset.mem_singleton.1 hb]
    simp [cornerCurve]

/-- **S54e, MP-2′ on the carrier.** -/
theorem count_of_mean_overcounts_carrier :
    ∃ f g : PiecewisePoly, f.AgreeOrder 0 ∧ g.AgreeOrder 0 ∧
      BARS.peakCount f.eval (-3) 3 = 1 ∧ BARS.peakCount g.eval (-3) 3 = 1 ∧
      BARS.peakCount (affineComb (1 / 2) f g).eval (-3) 3 = 2 := by
  have hL : (cornerCurve (-1)).eval = BARS.cornerL := by
    rw [cornerCurve_eval]; funext x; simp [BARS.cornerL, sub_neg_eq_add]
  have hR : (cornerCurve 1).eval = BARS.cornerR := by
    rw [cornerCurve_eval]; rfl
  refine ⟨cornerCurve (-1), cornerCurve 1, cornerCurve_agreeOrder _, cornerCurve_agreeOrder _,
    ?_, ?_, ?_⟩
  · rw [hL, BARS.peakCount, BARS.cornerL_peaks, Set.ncard_singleton]
  · rw [hR, BARS.peakCount, BARS.cornerR_peaks, Set.ncard_singleton]
  · rw [affineComb_half_eval, hL, hR, BARS.peakCount, BARS.corner_mean_peaks,
      Set.ncard_pair (by norm_num)]

/-- A tent of height one and half-base `w`, three breaks. -/
noncomputable def tentCurve (w : ℝ) : PiecewisePoly where
  breaks := {-w, 0, w}
  piece x := if x < -w then 0 else if x < 0 then C 1 + C (1 / w) * X
    else if x < w then C 1 - C (1 / w) * X else 0
  piece_eq x y hxy h := by
    have key : ∀ τ ∈ ({-w, 0, w} : Finset ℝ), (x < τ ↔ y < τ) := fun τ hτ => by
      rcases h τ hτ with h' | h'
      · exact ⟨fun hx => absurd h' (not_le.2 hx), fun hy => absurd (h'.trans hxy) (not_le.2 hy)⟩
      · exact ⟨fun _ => h', fun _ => lt_of_le_of_lt hxy h'⟩
    simp only [key (-w) (by simp), key 0 (by simp), key w (by simp)]

theorem tentCurve_eval {w : ℝ} (hw : 0 < w) : (tentCurve w).eval = BARS.tent w :=
  funext fun x => by
    simp only [eval, tentCurve, BARS.tent]
    split_ifs with h1 h2 h3
    · rw [abs_of_neg (by linarith), max_eq_left (by rw [sub_nonpos, le_div_iff₀ hw]; linarith),
        eval_zero]
    · rw [abs_of_neg h2, max_eq_right (by rw [sub_nonneg, div_le_one hw]; linarith)]
      simp only [Polynomial.eval_add, Polynomial.eval_mul, eval_C, eval_X]
      ring
    · rw [abs_of_nonneg (not_lt.1 h2), max_eq_right (by rw [sub_nonneg, div_le_one hw]; linarith)]
      simp only [Polynomial.eval_sub, Polynomial.eval_mul, eval_C, eval_X]
      ring
    · rw [abs_of_nonneg (by linarith),
        max_eq_left (by rw [sub_nonpos, le_div_iff₀ hw]; linarith), eval_zero]

theorem tentCurve_agreeOrder {w : ℝ} (hw : 0 < w) : (tentCurve w).AgreeOrder 0 := by
  have hb : ∀ c ∈ (tentCurve w).breaks, c = -w ∨ c = 0 ∨ c = w := fun c hc => by
    simpa [tentCurve] using hc
  refine (tentCurve w).agreeOrder_of_breaks fun b hbm => ?_
  rcases hb b hbm with hb' | hb' | hb' <;> rw [hb']
  · refine ⟨-w - 1, by linarith, fun c hc => ?_, fun j hj => ?_⟩
    · rcases hb c hc with hc' | hc' | hc' <;> rw [hc'] <;> right <;> linarith
    · rw [Nat.le_zero.1 hj]
      simp only [tentCurve, Function.iterate_zero, id]
      rw [if_pos (by linarith), if_neg (lt_irrefl _), if_pos (by linarith)]
      simp only [eval_zero, Polynomial.eval_add, Polynomial.eval_mul, eval_C, eval_X]
      field_simp
      ring
  · refine ⟨-w / 2, by linarith, fun c hc => ?_, fun j hj => ?_⟩
    · rcases hb c hc with hc' | hc' | hc' <;> rw [hc']
      · left; linarith
      · right; exact le_rfl
      · right; linarith
    · rw [Nat.le_zero.1 hj]
      simp only [tentCurve, Function.iterate_zero, id]
      rw [if_neg (by linarith), if_pos (by linarith), if_neg (by linarith), if_neg (lt_irrefl _),
        if_pos hw]
      simp
  · refine ⟨w / 2, by linarith, fun c hc => ?_, fun j hj => ?_⟩
    · rcases hb c hc with hc' | hc' | hc' <;> rw [hc']
      · left; linarith
      · left; linarith
      · right; exact le_rfl
    · rw [Nat.le_zero.1 hj]
      simp only [tentCurve, Function.iterate_zero, id]
      rw [if_neg (by linarith), if_neg (by linarith), if_pos (by linarith), if_neg (by linarith),
        if_neg (by linarith), if_neg (lt_irrefl _)]
      simp only [eval_zero, Polynomial.eval_sub, Polynomial.eval_mul, eval_C, eval_X]
      field_simp
      ring

/-- **S54e, SP-3 on the carrier.** -/
theorem fwhm_of_mean_ne_mean_of_fwhm_carrier :
    ∃ f g : PiecewisePoly, f.AgreeOrder 0 ∧ g.AgreeOrder 0 ∧
      BARS.fwhm (affineComb (1 / 2) f g).eval (-2) 2 ≠
        (BARS.fwhm f.eval (-2) 2 + BARS.fwhm g.eval (-2) 2) / 2 := by
  refine ⟨tentCurve 1, tentCurve 2, tentCurve_agreeOrder one_pos, tentCurve_agreeOrder two_pos, ?_⟩
  rw [affineComb_half_eval, tentCurve_eval one_pos, tentCurve_eval two_pos, BARS.fwhm_tent_mean,
    BARS.fwhm_tent_one, BARS.fwhm_tent_two]
  norm_num

/-! ### A7 and B4.4 -/

variable (g : PiecewisePoly)

/-- On a span `[t, t']` holding no break, a curve of degree at most one and order 0 is the chord
of its end values. -/
theorem eval_eq_chord (hdeg : g.DegreeLE 1) (h0 : g.AgreeOrder 0) {t t' : ℝ} (htt : t < t')
    (hgap : g.NoBreakBetween t t') {x : ℝ} (hx : x ∈ Icc t t') :
    g.eval x = g.eval t + (g.eval t' - g.eval t) / (t' - t) * (x - t) := by
  set P := g.piece t
  have hlin : ∀ y, P.eval y = P.coeff 1 * y + P.coeff 0 := fun y => by
    rw [P.eval_eq_sum_range' (n := 2) (Nat.lt_succ_of_le (hdeg t))]
    simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, pow_zero, mul_one, pow_one]
    ring
  have hon : ∀ y ∈ Icc t t', g.eval y = P.eval y := fun y hy => by
    rcases eq_or_lt_of_le hy.2 with rfl | hlt
    · exact (h0 t y htt hgap 0 le_rfl).symm
    · change (g.piece y).eval y = P.eval y
      rw [g.piece_eq_of_gap hgap hy.1 hlt]
  rw [hon x hx, hon t ⟨le_rfl, htt.le⟩, hon t' ⟨htt.le, le_rfl⟩, hlin, hlin, hlin]
  have : t' - t ≠ 0 := (sub_pos.2 htt).ne'
  field_simp
  ring

/-- **A7, per span.** It is nonnegative on the span exactly when its end values are. -/
theorem nonneg_on_span_iff (hdeg : g.DegreeLE 1) (h0 : g.AgreeOrder 0) {t t' : ℝ} (htt : t < t')
    (hgap : g.NoBreakBetween t t') :
    (∀ x ∈ Icc t t', 0 ≤ g.eval x) ↔ 0 ≤ g.eval t ∧ 0 ≤ g.eval t' := by
  constructor
  · intro h; exact ⟨h t ⟨le_rfl, htt.le⟩, h t' ⟨htt.le, le_rfl⟩⟩
  · rintro ⟨ha, hb⟩ x hx
    rw [g.eval_eq_chord hdeg h0 htt hgap hx]
    have hpos : 0 < t' - t := sub_pos.2 htt
    have : g.eval t + (g.eval t' - g.eval t) / (t' - t) * (x - t) =
        ((t' - x) * g.eval t + (x - t) * g.eval t') / (t' - t) := by
      field_simp; ring
    rw [this]
    exact div_nonneg (by nlinarith [hx.1, hx.2]) hpos.le

/-- **B4.4, per span.** With nonzero end values, the zeros inside the span are one when the end
values have opposite signs and none when they share one. -/
theorem ncard_zeros_on_span (hdeg : g.DegreeLE 1) (h0 : g.AgreeOrder 0) {t t' : ℝ}
    (htt : t < t') (hgap : g.NoBreakBetween t t') (hv : g.eval t ≠ 0) (hv' : g.eval t' ≠ 0) :
    {x | x ∈ Ioo t t' ∧ g.eval x = 0}.ncard = if g.eval t * g.eval t' < 0 then 1 else 0 := by
  set v := g.eval t
  set v' := g.eval t'
  have hpos : 0 < t' - t := sub_pos.2 htt
  have hchord : ∀ x ∈ Ioo t t', g.eval x * (t' - t) = (t' - x) * v + (x - t) * v' := fun x hx => by
    rw [g.eval_eq_chord hdeg h0 htt hgap ⟨hx.1.le, hx.2.le⟩]
    field_simp; ring
  split_ifs with hs
  · set x₀ := (t' * v - t * v') / (v - v')
    have hne : v - v' ≠ 0 := fun h => by
      have : v = v' := by linarith
      rw [this] at hs; nlinarith [mul_self_nonneg v']
    have hset : {x | x ∈ Ioo t t' ∧ g.eval x = 0} = {x₀} := by
      ext x
      simp only [mem_setOf_eq, mem_singleton_iff]
      constructor
      · rintro ⟨hx, hz⟩
        have := hchord x hx
        rw [hz, zero_mul] at this
        simp only [x₀]
        field_simp
        linarith
      · rintro rfl
        have hx₀ : x₀ ∈ Ioo t t' := by
          rcases lt_or_gt_of_ne hv with hvn | hvp
          · have hv'p : 0 < v' := by
              by_contra hle; push Not at hle; nlinarith
            constructor
            · rw [lt_div_iff_of_neg (by linarith)]; nlinarith
            · rw [div_lt_iff_of_neg (by linarith)]; nlinarith
          · have hv'n : v' < 0 := by
              by_contra hle; push Not at hle; nlinarith
            constructor
            · rw [lt_div_iff₀ (by linarith)]; nlinarith
            · rw [div_lt_iff₀ (by linarith)]; nlinarith
        refine ⟨hx₀, ?_⟩
        have h := hchord x₀ hx₀
        have hz : (t' - x₀) * v + (x₀ - t) * v' = 0 := by
          simp only [x₀]; field_simp; ring
        rw [hz] at h
        exact (mul_eq_zero.1 h).resolve_right hpos.ne'
    rw [hset, Set.ncard_singleton]
  · have hsame : 0 < v * v' := lt_of_le_of_ne (not_lt.1 hs) (Ne.symm (mul_ne_zero hv hv'))
    have hset : {x | x ∈ Ioo t t' ∧ g.eval x = 0} = ∅ := by
      ext x
      simp only [mem_setOf_eq, mem_empty_iff_false, iff_false, not_and]
      intro hx hz
      have hc := hchord x hx
      rw [hz, zero_mul] at hc
      have h1 : 0 < t' - x := sub_pos.2 hx.2
      have h2 : 0 < x - t := sub_pos.2 hx.1
      have hp : 0 < ((t' - x) * v + (x - t) * v') * v := by
        nlinarith [mul_pos h1 (mul_self_pos.2 hv), mul_pos h2 hsame]
      rw [← hc, zero_mul] at hp
      exact lt_irrefl 0 hp
    rw [hset, Set.ncard_empty]

/-- **B4.4.** Summed over a sorted sequence of breaks with nonzero values, the zeros inside the
spans number the strict sign changes of the sequence. -/
theorem ncard_zeros_sum_eq_signChanges (hdeg : g.DegreeLE 1) (h0 : g.AgreeOrder 0) {n : ℕ}
    (t : Fin (n + 1) → ℝ) (ht : StrictMono t)
    (hgap : ∀ i : Fin n, g.NoBreakBetween (t i.castSucc) (t i.succ))
    (hv : ∀ i, g.eval (t i) ≠ 0) :
    ∑ i : Fin n, {x | x ∈ Ioo (t i.castSucc) (t i.succ) ∧ g.eval x = 0}.ncard =
      (Finset.univ.filter fun i : Fin n => g.eval (t i.castSucc) * g.eval (t i.succ) < 0).card := by
  rw [Finset.card_filter]
  exact Finset.sum_congr rfl fun i _ =>
    g.ncard_zeros_on_span hdeg h0 (ht (Fin.castSucc_lt_succ (i := i))) (hgap i) (hv _) (hv _)

/-- **B4.4** for a cubic with simple knots: the inflections inside the spans number the sign
changes of `f″` at the breaks. -/
theorem cubic_inflections_eq_signChanges (f : PiecewisePoly) (hdeg : f.DegreeLE 3)
    (h2 : f.AgreeOrder 2) {n : ℕ} (t : Fin (n + 1) → ℝ) (ht : StrictMono t)
    (hgap : ∀ i : Fin n, f.NoBreakBetween (t i.castSucc) (t i.succ))
    (hv : ∀ i, f.derivCurve.derivCurve.eval (t i) ≠ 0) :
    ∑ i : Fin n,
        {x | x ∈ Ioo (t i.castSucc) (t i.succ) ∧ f.derivCurve.derivCurve.eval x = 0}.ncard =
      (Finset.univ.filter fun i : Fin n =>
        f.derivCurve.derivCurve.eval (t i.castSucc) * f.derivCurve.derivCurve.eval (t i.succ) < 0
          ).card :=
  f.derivCurve.derivCurve.ncard_zeros_sum_eq_signChanges
    (f.derivCurve.degreeLE_derivCurve (f.degreeLE_derivCurve hdeg))
    (f.derivCurve.agreeOrder_derivCurve (f.agreeOrder_derivCurve h2)) t ht hgap hv

/-- A point of a sorted sequence's range lies in one of its spans. -/
theorem exists_span_mem {n : ℕ} (t : Fin (n + 1) → ℝ) (hn : 0 < n) {x : ℝ}
    (hx : x ∈ Icc (t 0) (t (Fin.last n))) : ∃ i : Fin n, x ∈ Icc (t i.castSucc) (t i.succ) := by
  classical
  have hne : (Finset.univ.filter fun i : Fin n => t i.castSucc ≤ x).Nonempty :=
    ⟨⟨0, hn⟩, Finset.mem_filter.2 ⟨Finset.mem_univ _, by simpa using hx.1⟩⟩
  set i := (Finset.univ.filter fun i : Fin n => t i.castSucc ≤ x).max' hne
  have hi := (Finset.mem_filter.1 (Finset.max'_mem _ hne)).2
  refine ⟨i, hi, ?_⟩
  by_cases hlast : (i : ℕ) + 1 < n
  · by_contra hlt
    push Not at hlt
    have hmem : (⟨(i : ℕ) + 1, hlast⟩ : Fin n) ∈
        Finset.univ.filter fun i : Fin n => t i.castSucc ≤ x := by
      refine Finset.mem_filter.2 ⟨Finset.mem_univ _, ?_⟩
      have : (⟨(i : ℕ) + 1, hlast⟩ : Fin n).castSucc = i.succ := Fin.ext (by simp)
      rw [this]; exact hlt.le
    have := Finset.le_max' _ _ hmem
    have : (i : ℕ) + 1 ≤ i := this
    omega
  · have : i.succ = Fin.last n := Fin.ext (by simp; omega)
    rw [this]; exact hx.2

/-- **A7.** If `f″` is nonnegative at a sorted sequence of breaks covering a stretch, a cubic
with simple knots is convex on the stretch. -/
theorem convexOn_of_secondDeriv_nonneg_at_breaks (f : PiecewisePoly) (hdeg : f.DegreeLE 3)
    (h2 : f.AgreeOrder 2) {n : ℕ} (hn : 0 < n) (t : Fin (n + 1) → ℝ) (ht : StrictMono t)
    (hgap : ∀ i : Fin n, f.NoBreakBetween (t i.castSucc) (t i.succ))
    (hv : ∀ i, 0 ≤ f.derivCurve.derivCurve.eval (t i)) :
    ConvexOn ℝ (Icc (t 0) (t (Fin.last n))) f.eval := by
  have h1 : f.AgreeOrder 1 := h2.mono (by norm_num)
  have hd1 : f.derivCurve.AgreeOrder 1 := f.agreeOrder_derivCurve h2
  set g := f.derivCurve.derivCurve
  have hgdeg : g.DegreeLE 1 := f.derivCurve.degreeLE_derivCurve (f.degreeLE_derivCurve hdeg)
  have hg0 : g.AgreeOrder 0 := f.derivCurve.agreeOrder_derivCurve hd1
  have hnonneg : ∀ x ∈ Icc (t 0) (t (Fin.last n)), 0 ≤ g.eval x := fun x hx => by
    obtain ⟨i, hi⟩ := exists_span_mem t hn hx
    exact (g.nonneg_on_span_iff hgdeg hg0 (ht (Fin.castSucc_lt_succ (i := i))) (hgap i)).2
      ⟨hv _, hv _⟩ x hi
  refine convexOn_of_deriv2_nonneg (convex_Icc _ _)
    (f.continuous_eval (h2.mono (by norm_num))).continuousOn
    (fun x _ => (f.hasDerivAt_eval h1 x).differentiableAt.differentiableWithinAt)
    ?_ fun x hx => ?_
  · rw [f.deriv_eval h1]
    exact fun x _ => (f.derivCurve.hasDerivAt_eval hd1 x).differentiableAt.differentiableWithinAt
  · rw [Function.iterate_succ_apply, Function.iterate_one, f.deriv_eval h1,
      f.derivCurve.deriv_eval hd1]
    exact hnonneg x (interior_subset hx)

/-! ### B7.1 -/

theorem eVariationOn_neg (F : ℝ → ℝ) (s : Set ℝ) :
    eVariationOn (fun x => -F x) s = eVariationOn F s := by
  simp only [eVariationOn, edist_neg_neg]

/-- A strictly monotone or antitone stretch varies by the difference of its end values. -/
theorem eVariationOn_Icc_of_monotone {F : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (h : StrictMonoOn F (Icc a b) ∨ StrictAntiOn F (Icc a b)) :
    eVariationOn F (Icc a b) = ENNReal.ofReal |F b - F a| := by
  have hlow : ENNReal.ofReal |F b - F a| ≤ eVariationOn F (Icc a b) := by
    rw [← Real.dist_eq, ← edist_dist]
    exact eVariationOn.edist_le F ⟨hab, le_rfl⟩ ⟨le_rfl, hab⟩
  refine le_antisymm ?_ hlow
  rcases h with hm | ha
  · have := hm.monotoneOn.eVariationOn_le (s := Icc a b) ⟨le_rfl, hab⟩ ⟨hab, le_rfl⟩
    rw [inter_self] at this
    refine this.trans (ENNReal.ofReal_le_ofReal (le_abs_self _))
  · have hneg : MonotoneOn (fun x => -F x) (Icc a b) := fun x hx y hy hxy =>
      neg_le_neg (ha.antitoneOn hx hy hxy)
    have := hneg.eVariationOn_le (s := Icc a b) ⟨le_rfl, hab⟩ ⟨hab, le_rfl⟩
    rw [inter_self, eVariationOn_neg] at this
    refine this.trans (ENNReal.ofReal_le_ofReal ?_)
    rw [abs_sub_comm]
    exact (le_abs_self _).trans_eq' (by ring)

/-- **B7.1.** The total variation of a continuous curve over sorted candidates is the sum of the
absolute differences of consecutive values. -/
theorem eVariationOn_eq_sum (f : PiecewisePoly) (h0 : f.AgreeOrder 0) {lo hi : ℝ} :
    ∀ (n : ℕ) (c : Fin (n + 1) → ℝ), StrictMono c → lo ≤ c 0 → c (Fin.last n) ≤ hi →
      (∀ i : Fin n, ∀ x ∈ Ioo (c i.castSucc) (c i.succ), x ∉ f.candidates lo hi) →
      eVariationOn f.eval (Icc (c 0) (c (Fin.last n))) =
        ∑ i : Fin n, ENNReal.ofReal |f.eval (c i.succ) - f.eval (c i.castSucc)|
  | 0, c, _, _, _, _ => by
    simp only [Fin.last, Finset.univ_eq_empty, Finset.sum_empty]
    exact eVariationOn.subsingleton _ (by simp)
  | n + 1, c, hc, hlo, hhi, hgap => by
    have hlt : c (Fin.last n).castSucc < c (Fin.last (n + 1)) := hc (Fin.castSucc_lt_last _)
    have hfirst : c 0 ≤ c (Fin.last n).castSucc := hc.monotone (Fin.zero_le _)
    have hsplit := eVariationOn.Icc_add_Icc f.eval (s := univ) hfirst hlt.le (mem_univ _)
    simp only [univ_inter] at hsplit
    rw [← hsplit, Fin.sum_univ_castSucc]
    congr 1
    · have := eVariationOn_eq_sum f h0 n (fun i => c i.castSucc) (hc.comp Fin.strictMono_castSucc)
        hlo ((hc.monotone (Fin.le_last _)).trans hhi)
        (fun i x hx => hgap i.castSucc x hx)
      simpa only [Fin.castSucc_zero, Fin.succ_castSucc] using this
    · rw [Fin.succ_last, eVariationOn_Icc_of_monotone hlt.le]
      exact f.strictMonoOn_or_strictAntiOn_between h0 hlt
        (hlo.trans (hc.monotone (Fin.zero_le _))) hhi
        (fun x hx => hgap (Fin.last n) x (by simpa using hx))

/-! ### B4.3 -/

open scoped Classical in
/-- The turns of a function that is strictly monotone on each closed stretch between consecutive
points of a finite set `Z ⊆ (a, b)`: the local maxima at points of `Z` less the local minima equal
whether the first stretch rises less whether the last one does. `p` and `q` are the first and last
points of `Z`, or `b` and `a` when `Z` is empty. -/
theorem turns_count (φ : ℝ → ℝ) (a : ℝ) (Z : Finset ℝ) :
    ∀ b p q : ℝ, a < b → (∀ z ∈ Z, z ∈ Ioo a b) →
      (∀ x y, a ≤ x → x < y → y ≤ b → (∀ z ∈ Z, z ∉ Ioo x y) →
        StrictMonoOn φ (Icc x y) ∨ StrictAntiOn φ (Icc x y)) →
      p ∈ insert b Z → (∀ z ∈ Z, p ≤ z) → q ∈ insert a Z → (∀ z ∈ Z, z ≤ q) →
      ∑ z ∈ Z, ((if IsLocalMax φ z then 1 else 0) - (if IsLocalMin φ z then 1 else 0) : ℤ) =
        (if φ a < φ p then 1 else 0) - (if φ q < φ b then 1 else 0) := by
  refine Finset.induction_on_max Z ?_ ?_
  · intro b p q _ _ _ hp _ hq _
    obtain rfl : p = b := by simpa using hp
    obtain rfl : q = a := by simpa using hq
    simp
  intro c Z hcZ ih b p q hab hZ hmono hp hple hq hqle
  have hc := hZ c (Finset.mem_insert_self c Z)
  have hcZ' : c ∉ Z := fun h => lt_irrefl c (hcZ c h)
  have hqc : q = c := by
    have hcq := hqle c (Finset.mem_insert_self c Z)
    rcases Finset.mem_insert.1 hq with h | h
    · rw [h] at hcq; exact absurd hcq (not_le.2 hc.1)
    · rcases Finset.mem_insert.1 h with h' | h'
      · exact h'
      · exact absurd hcq (not_le.2 (hcZ q h'))
  set l := (insert a Z).max' (Finset.insert_nonempty a Z)
  have hlmem : l ∈ insert a Z := Finset.max'_mem _ _
  have hZl : ∀ z ∈ Z, z ≤ l := fun z hz => Finset.le_max' _ z (Finset.mem_insert_of_mem hz)
  have hal : a ≤ l := Finset.le_max' _ a (Finset.mem_insert_self a Z)
  have hlc : l < c := by
    rcases Finset.mem_insert.1 hlmem with h | h
    · rw [h]; exact hc.1
    · exact hcZ l h
  have hpmem : p ∈ insert c Z := by
    rcases Finset.mem_insert.1 hp with h | h
    · have := hple c (Finset.mem_insert_self c Z)
      rw [h] at this
      exact absurd this (not_le.2 hc.2)
    · exact h
  have hIH := ih c p l hc.1 (fun z hz => ⟨(hZ z (Finset.mem_insert_of_mem hz)).1, hcZ z hz⟩)
    (fun x y hax hxy hyc hgap => hmono x y hax hxy (hyc.trans hc.2.le) fun z hz => by
      rcases Finset.mem_insert.1 hz with h | h
      · rw [h]; exact fun h' => absurd h'.2 (not_lt.2 hyc)
      · exact hgap z h)
    hpmem (fun z hz => hple z (Finset.mem_insert_of_mem hz)) hlmem hZl
  rw [Finset.sum_insert hcZ', hIH, hqc]
  have hL := hmono l c hal hlc hc.2.le fun z hz => by
    rcases Finset.mem_insert.1 hz with h | h
    · rw [h]; exact fun h' => lt_irrefl _ h'.2
    · exact fun h' => not_lt.2 (hZl z h) h'.1
  have hR := hmono c b hc.1.le hc.2 le_rfl fun z hz => by
    rcases Finset.mem_insert.1 hz with h | h
    · rw [h]; exact fun h' => lt_irrefl _ h'.1
    · exact fun h' => lt_asymm (hcZ z h) h'.1
  have hnegM : ∀ {s : Set ℝ}, StrictMonoOn φ s → StrictAntiOn (fun x => -φ x) s :=
    fun h _ hx _ hy hxy => neg_lt_neg (h hx hy hxy)
  have hnegA : ∀ {s : Set ℝ}, StrictAntiOn φ s → StrictMonoOn (fun x => -φ x) s :=
    fun h _ hx _ hy hxy => neg_lt_neg (h hx hy hxy)
  have hcIoc : c ∈ Ioc l c := ⟨hlc, le_rfl⟩
  have hcIco : c ∈ Ico c b := ⟨le_rfl, hc.2⟩
  have hl₁ : l ∈ Icc l c := ⟨le_rfl, hlc.le⟩
  have hc₁ : c ∈ Icc l c := ⟨hlc.le, le_rfl⟩
  have hc₂ : c ∈ Icc c b := ⟨le_rfl, hc.2.le⟩
  have hb₂ : b ∈ Icc c b := ⟨hc.2.le, le_rfl⟩
  rcases hL with hL | hL <;> rcases hR with hR | hR
  · have h1 : ¬ IsLocalMax φ c := BARS.not_isLocalMax_of_strictMonoOn hR hcIco
    have h2 : ¬ IsLocalMin φ c := fun h =>
      BARS.not_isLocalMax_of_strictAntiOn (hnegM hL) hcIoc h.neg
    rw [if_neg h1, if_neg h2, if_pos (hL hl₁ hc₁ hlc), if_pos (hR hc₂ hb₂ hc.2)]
    ring
  · have h1 : IsLocalMax φ c := BARS.isLocalMax_of_strictMonoOn_strictAntiOn hlc hc.2 hL hR
    have h2 : ¬ IsLocalMin φ c := fun h =>
      BARS.not_isLocalMax_of_strictAntiOn (hnegM hL) hcIoc h.neg
    rw [if_pos h1, if_neg h2, if_pos (hL hl₁ hc₁ hlc), if_neg (not_lt.2 (hR hc₂ hb₂ hc.2).le)]
    ring
  · have h1 : ¬ IsLocalMax φ c := BARS.not_isLocalMax_of_strictMonoOn hR hcIco
    have h2 : IsLocalMin φ c := by
      have := (BARS.isLocalMax_of_strictMonoOn_strictAntiOn hlc hc.2 (hnegA hL) (hnegM hR)).neg
      simpa only [neg_neg] using this
    rw [if_neg h1, if_pos h2, if_neg (not_lt.2 (hL hl₁ hc₁ hlc).le), if_pos (hR hc₂ hb₂ hc.2)]
    ring
  · have h1 : ¬ IsLocalMax φ c := BARS.not_isLocalMax_of_strictAntiOn hL hcIoc
    have h2 : ¬ IsLocalMin φ c := fun h =>
      BARS.not_isLocalMax_of_strictMonoOn (hnegA hR) hcIco h.neg
    rw [if_neg h1, if_neg h2, if_neg (not_lt.2 (hL hl₁ hc₁ hlc).le),
      if_neg (not_lt.2 (hR hc₂ hb₂ hc.2).le)]
    ring

/-- **B4.3**, for a function that leaves zero at `a`, stays positive, and returns to zero at `b`,
its derivative vanishing at finitely many points between: its local maxima there outnumber its
local minima by one. -/
theorem localMax_eq_localMin_add_one {ψ ψ' : ℝ → ℝ} {a b : ℝ} (hab : a < b)
    (hψ : ∀ x, HasDerivAt ψ (ψ' x) x) (ha : ψ a = 0) (hb : ψ b = 0)
    (hpos : ∀ x ∈ Ioo a b, 0 < ψ x) (hfin : {x | x ∈ Ioo a b ∧ ψ' x = 0}.Finite) :
    {x | x ∈ Ioo a b ∧ IsLocalMax ψ x}.ncard = {x | x ∈ Ioo a b ∧ IsLocalMin ψ x}.ncard + 1 := by
  classical
  set Z := hfin.toFinset
  have hZ : ∀ z, z ∈ Z ↔ z ∈ Ioo a b ∧ ψ' z = 0 := fun z => by simp [Z]
  have hcont : Continuous ψ := continuous_iff_continuousAt.2 fun x => (hψ x).continuousAt
  have hmono : ∀ x y, a ≤ x → x < y → y ≤ b → (∀ z ∈ Z, z ∉ Ioo x y) →
      StrictMonoOn ψ (Icc x y) ∨ StrictAntiOn ψ (Icc x y) := fun x y hax hxy hyb hgap => by
    refine hcont.continuousOn.strictMonoOn_of_injOn_Icc' hxy.le fun u hu v hv huv => ?_
    have key : ∀ {u v : ℝ}, u ∈ Icc x y → v ∈ Icc x y → u < v → ψ u ≠ ψ v :=
      fun {u v} hu hv hlt heq => by
        obtain ⟨ξ, hξ, h0⟩ := exists_hasDerivAt_eq_zero hlt hcont.continuousOn heq fun t _ => hψ t
        have hξxy : ξ ∈ Ioo x y := ⟨hu.1.trans_lt hξ.1, hξ.2.trans_le hv.2⟩
        exact hgap ξ ((hZ ξ).2 ⟨⟨hax.trans_lt hξxy.1, hξxy.2.trans_le hyb⟩, h0⟩) hξxy
    by_contra hne
    rcases lt_or_gt_of_ne hne with hlt | hlt
    · exact key hu hv hlt huv
    · exact key hv hu hlt huv.symm
  obtain ⟨ξ, hξ, h0⟩ := exists_hasDerivAt_eq_zero hab hcont.continuousOn (ha.trans hb.symm)
    fun t _ => hψ t
  have hne : Z.Nonempty := ⟨ξ, (hZ ξ).2 ⟨hξ, h0⟩⟩
  have hsub : ∀ z ∈ Z, z ∈ Ioo a b := fun z hz => ((hZ z).1 hz).1
  have hturn := turns_count ψ a Z b (Z.min' hne) (Z.max' hne) hab hsub hmono
    (Finset.mem_insert_of_mem (Finset.min'_mem _ _)) (fun z hz => Finset.min'_le _ z hz)
    (Finset.mem_insert_of_mem (Finset.max'_mem _ _)) (fun z hz => Finset.le_max' _ z hz)
  rw [if_pos (show ψ a < ψ (Z.min' hne) by rw [ha]; exact hpos _ (hsub _ (Finset.min'_mem _ _))),
    if_neg (show ¬ ψ (Z.max' hne) < ψ b by
      rw [hb]; exact not_lt.2 (hpos _ (hsub _ (Finset.max'_mem _ _))).le),
    Finset.sum_sub_distrib, Finset.sum_boole, Finset.sum_boole] at hturn
  have hset : ∀ P : ℝ → Prop, (∀ x, P x → ψ' x = 0) →
      {x | x ∈ Ioo a b ∧ P x}.ncard = (Z.filter fun z => P z).card := fun P hP => by
    rw [← Set.ncard_coe_finset]
    congr 1
    ext x
    simp only [mem_setOf_eq, Finset.coe_filter, hZ]
    exact ⟨fun h => ⟨⟨h.1, hP x h.2⟩, h.2⟩, fun h => ⟨h.1.1, h.2⟩⟩
  rw [hset (IsLocalMax ψ) fun x h => h.hasDerivAt_eq_zero (hψ x),
    hset (IsLocalMin ψ) fun x h => h.hasDerivAt_eq_zero (hψ x)]
  omega

/-- **B4.3** on the carrier. Between two consecutive critical points `a < b` of a curve of order 2,
where `f″` vanishes at finitely many points, the steepest points (local maxima of `|f′|`)
outnumber the flattest (local minima of `|f′|`) by one. -/
theorem steepest_eq_flattest_add_one (f : PiecewisePoly) (h2 : f.AgreeOrder 2) {a b : ℝ}
    (hab : a < b) (ha : f.derivCurve.eval a = 0) (hb : f.derivCurve.eval b = 0)
    (hne : ∀ x ∈ Ioo a b, f.derivCurve.eval x ≠ 0)
    (hfin : {x | x ∈ Ioo a b ∧ f.derivCurve.derivCurve.eval x = 0}.Finite) :
    {x | x ∈ Ioo a b ∧ IsLocalMax (fun y => |f.derivCurve.eval y|) x}.ncard =
      {x | x ∈ Ioo a b ∧ IsLocalMin (fun y => |f.derivCurve.eval y|) x}.ncard + 1 := by
  have hd1 : f.derivCurve.AgreeOrder 1 := f.agreeOrder_derivCurve h2
  set φ := f.derivCurve.eval
  set φ' := f.derivCurve.derivCurve.eval
  have hφ : ∀ x, HasDerivAt φ (φ' x) x := f.derivCurve.hasDerivAt_eval hd1
  have hcont : Continuous φ := continuous_iff_continuousAt.2 fun x => (hφ x).continuousAt
  have hsign : (∀ x ∈ Ioo a b, 0 < φ x) ∨ (∀ x ∈ Ioo a b, φ x < 0) := by
    by_contra h
    push Not at h
    obtain ⟨⟨u, hu, hu0⟩, ⟨v, hv, hv0⟩⟩ := h
    obtain ⟨x, hx, hx0⟩ := intermediate_value_uIcc (a := u) (b := v) hcont.continuousOn
      (Set.mem_uIcc.2 (Or.inl ⟨hu0, hv0⟩))
    exact hne x (Set.ordConnected_Ioo.uIcc_subset hu hv hx) hx0
  have transfer : ∀ ψ : ℝ → ℝ, (∀ x ∈ Ioo a b, |φ x| = ψ x) →
      {x | x ∈ Ioo a b ∧ IsLocalMax (fun y => |φ y|) x} = {x | x ∈ Ioo a b ∧ IsLocalMax ψ x} ∧
      {x | x ∈ Ioo a b ∧ IsLocalMin (fun y => |φ y|) x} = {x | x ∈ Ioo a b ∧ IsLocalMin ψ x} :=
    fun ψ heq => by
      have hev : ∀ x ∈ Ioo a b, (fun y => |φ y|) =ᶠ[𝓝 x] ψ := fun x hx =>
        Filter.eventually_of_mem (isOpen_Ioo.mem_nhds hx) heq
      constructor <;> ext x <;> simp only [mem_setOf_eq]
      · exact ⟨fun h => ⟨h.1, h.2.congr (hev x h.1)⟩,
          fun h => ⟨h.1, h.2.congr (hev x h.1).symm⟩⟩
      · exact ⟨fun h => ⟨h.1, h.2.congr (hev x h.1)⟩,
          fun h => ⟨h.1, h.2.congr (hev x h.1).symm⟩⟩
  rcases hsign with hpos | hneg
  · obtain ⟨e1, e2⟩ := transfer φ fun x hx => abs_of_pos (hpos x hx)
    rw [e1, e2]
    exact localMax_eq_localMin_add_one hab hφ ha hb hpos hfin
  · obtain ⟨e1, e2⟩ := transfer (fun y => -φ y) fun x hx => abs_of_neg (hneg x hx)
    rw [e1, e2]
    refine localMax_eq_localMin_add_one (ψ' := fun y => -φ' y) hab (fun x => (hφ x).neg)
      (by rw [ha, neg_zero]) (by rw [hb, neg_zero]) (fun x hx => neg_pos.2 (hneg x hx)) ?_
    simpa only [neg_eq_zero] using hfin

/-! ### Witnesses -/

/-- A polynomial curve whose derivative never vanishes has only the window's ends as candidates. -/
theorem notMem_candidates_ofPoly {P : ℝ[X]} (hP : ∀ y, (derivative P).eval y ≠ 0) {lo hi x : ℝ}
    (hx : x ∈ Ioo lo hi) : x ∉ (ofPoly P).candidates lo hi := by
  rintro (((h | h) | h) | h)
  · rw [h] at hx; exact lt_irrefl _ hx.1
  · rw [h] at hx; exact lt_irrefl _ hx.2
  · exact Finset.notMem_empty x h.1
  · exact hP x h.2.2

theorem derivative_neg_X_ne (y : ℝ) : (derivative (-X : ℝ[X])).eval y ≠ 0 := by
  simp

/-- B2.5: `ρ = ½` between `c = 0` and `h = 1`. -/
example : (0 : ℝ) < 1 - 1 / 2 * (1 - 0) ∧ (1 : ℝ) - 1 / 2 * (1 - 0) < 1 :=
  dropLevel_mem_Ioo one_pos (by norm_num) (by norm_num)

/-- B2.5 on the falling line `−x` over `[0, 1]` at `ℓ = −½`: one crossing. -/
example : StrictAntiOn (ofPoly (-X)).eval (Icc 0 1) ∧
    ∃! x, x ∈ Icc (0 : ℝ) 1 ∧ (ofPoly (-X)).eval x = -1 / 2 :=
  crossing_right (ofPoly (-X)) (ofPoly_agreeOrder _ 0) one_pos le_rfl le_rfl
    (fun _ hx => notMem_candidates_ofPoly derivative_neg_X_ne hx) (by simp [ofPoly_eval]; norm_num)
    (by simp [ofPoly_eval]; norm_num)

/-- B2.6 on the same line at `ℓ = −2`: every candidate is above, and so is the curve. -/
example : ∀ x ∈ Icc (0 : ℝ) 1, -2 < (ofPoly (-X)).eval x :=
  above_of_candidates_above (ofPoly (-X)) (ofPoly_agreeOrder _ 0)
    (fun _ _ => by change derivative (-X : ℝ[X]) ≠ 0; simp)
    (Or.inl (Or.inl (Or.inl rfl))) (Or.inl (Or.inl (Or.inr rfl))) le_rfl le_rfl
    (fun c _ _ hc => by simp only [ofPoly_eval, eval_neg, eval_X]; linarith)

/-- B4.1 on `x³ − x` at `0` (`f′ = −1`, `f‴ = 6`): a steepest point. -/
example : IsLocalMax (fun y => |(derivative (X ^ 3 - X : ℝ[X])).eval y|) 0 :=
  steepest_of_inflection _ (by simp [Function.iterate_succ_apply'])
    (by simp [Function.iterate_succ_apply']; norm_num)

/-- B4.1 on `x³ + x` at `0` (`f′ = 1`, `f‴ = 6`): a flattest point. -/
example : IsLocalMin (fun y => |(derivative (X ^ 3 + X : ℝ[X])).eval y|) 0 :=
  flattest_of_inflection _ (by simp [Function.iterate_succ_apply'])
    (by simp [Function.iterate_succ_apply']; norm_num)

/-- B7.2 with end values `1` and `3` on a span of width `2`. -/
example : ∫ t in (0 : ℝ)..2, ((1 : ℝ) + (3 - 1) / 2 * t) ^ 2 = 2 * (1 ^ 2 + 1 * 3 + 3 ^ 2) / 3 :=
  integral_sq_linear two_pos

/-- B7.3 with end values `1` and `−1` on a span of width `2`. -/
example : ∫ t in (0 : ℝ)..2, |(1 : ℝ) + (-1 - 1) / 2 * t| =
    2 * (1 ^ 2 + (-1) ^ 2) / (2 * (|(1 : ℝ)| + |(-1 : ℝ)|)) :=
  integral_abs_linear_opp_sign two_pos (by norm_num)

/-- B8: the maximum of `−x²` at `0` moves to `3` under `x ↦ 3 + x/2`, `y ↦ 2y + 1`. -/
example : IsLocalMax (fun x => 2 * (fun v : ℝ => -v ^ 2) ((x - 3) / (1 / 2)) + 1)
    (3 + 1 / 2 * 0) :=
  (isLocalMax_affine_iff (F := fun v : ℝ => -v ^ 2) (B := 1) (x₀ := 3) (u := 0) two_pos
    (by norm_num : (0 : ℝ) < 1 / 2)).2
    (Filter.Eventually.of_forall fun y => by
      change -y ^ 2 ≤ -(0 : ℝ) ^ 2
      nlinarith [sq_nonneg y])

/-- A7, B4.4 on `x − ½` over `[0, 1]`: end values of opposite signs, one zero. -/
example : {x | x ∈ Ioo (0 : ℝ) 1 ∧ (ofPoly (X - C (1 / 2))).eval x = 0}.ncard = 1 := by
  rw [ncard_zeros_on_span (ofPoly (X - C (1 / 2))) (fun _ => natDegree_X_sub_C_le _)
    (ofPoly_agreeOrder _ 0) one_pos (fun c hc => absurd hc (Finset.notMem_empty c))
    (by simp [ofPoly_eval]) (by simp [ofPoly_eval]; norm_num)]
  simp only [ofPoly_eval, Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C]
  norm_num

/-- B7.1 on the line `x` over `[0, 1]`: variation one. -/
example : eVariationOn (ofPoly X).eval (Icc ((![0, 1] : Fin 2 → ℝ) 0) (![0, 1] (Fin.last 1))) =
    ∑ i : Fin 1, ENNReal.ofReal |(ofPoly X).eval (![0, 1] i.succ) -
      (ofPoly X).eval (![0, 1] i.castSucc)| :=
  eVariationOn_eq_sum (ofPoly X) (ofPoly_agreeOrder _ 0) (lo := 0) (hi := 1) 1 ![0, 1]
    (by intro i j hij; fin_cases i <;> fin_cases j <;> simp_all) (by simp) (by simp)
    fun i x hx => notMem_candidates_ofPoly (by simp) (by fin_cases i; simpa using hx)

/-- B4.3 on `x²/2 − x³/3` over `[0, 1]`: `f′ = x(1 − x)` vanishes at both ends and `f″ = 1 − 2x`
once between. -/
example : {x | x ∈ Ioo (0 : ℝ) 1 ∧ IsLocalMax
      (fun y => |(ofPoly (C (1 / 2) * X ^ 2 - C (1 / 3) * X ^ 3)).derivCurve.eval y|) x}.ncard =
    {x | x ∈ Ioo (0 : ℝ) 1 ∧ IsLocalMin
      (fun y => |(ofPoly (C (1 / 2) * X ^ 2 - C (1 / 3) * X ^ 3)).derivCurve.eval y|) x}.ncard
      + 1 := by
  set P : ℝ[X] := C (1 / 2) * X ^ 2 - C (1 / 3) * X ^ 3
  have hd : ∀ y, (ofPoly P).derivCurve.eval y = y * (1 - y) := fun y => by
    change (derivative P).eval y = _
    simp [P]
    ring
  have hdd : ∀ y, (ofPoly P).derivCurve.derivCurve.eval y = 1 - 2 * y := fun y => by
    change (derivative (derivative P)).eval y = _
    simp [P]
    ring
  refine steepest_eq_flattest_add_one _ (ofPoly_agreeOrder _ 2) one_pos (by rw [hd]; ring)
    (by rw [hd]; ring)
    (fun x hx => by rw [hd]; exact mul_ne_zero hx.1.ne' (sub_ne_zero.2 hx.2.ne'))
    ((Set.finite_singleton (1 / 2 : ℝ)).subset fun x hx => ?_)
  rw [mem_setOf_eq, hdd] at hx
  rw [mem_singleton_iff]
  linarith [hx.2]

end PiecewisePoly

end Spline
