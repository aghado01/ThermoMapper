import Enthymemata.BARS
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Normed.Group.Bounded
import Mathlib.Topology.ContinuousMap.Weierstrass

/-!
# Counts under averaging and perturbation (S51a, S51b)

Statement S51 of `issues/lean/free-knot-spline-statements-brief.md` (B9), its first two parts. The
raw peak count has no stability theorem and no relation to the counts of the draws; that is the
formal ground for carrying a prominence gate. S51c, `count_of_mean_unconstrained`, glues curves
and follows the carrier (S52).

* `IsStrictLocalMax`: every other point near `x` lies strictly below. A weak local maximum can
  fill a plateau, which would make any count of weak maxima trivial to inflate; the results below
  are stated for strict maxima, which implies them for weak ones.
* `count_of_mean_unbounded` (S51a): for every `N`, a strictly increasing and a strictly
  decreasing curve whose mean has `N` strict interior local maxima: `x + sin x/2`, `−x + sin x/2`.
* `peakCount_unstable` (S51b): for `f` continuous on `[a, b]`, `ε > 0` and `N`, some continuous
  `g` within `ε` of `f` on `[a, b]` has `N` distinct strict interior local maxima.
-/

open Set Filter Topology

namespace BARS

/-- A strict local maximum. -/
def IsStrictLocalMax (f : ℝ → ℝ) (x : ℝ) : Prop := ∀ᶠ y in 𝓝[≠] x, f y < f x

theorem IsStrictLocalMax.isLocalMax {f : ℝ → ℝ} {x : ℝ} (h : IsStrictLocalMax f x) :
    IsLocalMax f x := by
  filter_upwards [eventually_nhdsWithin_iff.1 h] with y hy
  by_cases hyx : y = x
  · rw [hyx]
  · exact (hy hyx).le

/-- Strictly up on `[c, x]` and strictly down on `[x, d]` give a strict local maximum. -/
theorem isStrictLocalMax_of_strictMonoOn_strictAntiOn {f : ℝ → ℝ} {c x d : ℝ} (hc : c < x)
    (hd : x < d) (h₀ : StrictMonoOn f (Icc c x)) (h₁ : StrictAntiOn f (Icc x d)) :
    IsStrictLocalMax f x := by
  filter_upwards [nhdsWithin_le_nhds (Ioo_mem_nhds hc hd), self_mem_nhdsWithin] with y hy hyx
  rcases lt_or_gt_of_ne (show y ≠ x from hyx) with h | h
  · exact h₀ ⟨hy.1.le, h.le⟩ ⟨hc.le, le_refl x⟩ h
  · exact h₁ ⟨le_refl x, hd.le⟩ ⟨h.le, hy.2.le⟩ h

/-! ### S51a -/

/-- `sin/2` has a strict local maximum at each `π/2 + 2πk`. -/
theorem half_sin_isStrictLocalMax (k : ℤ) :
    IsStrictLocalMax (fun x => Real.sin x / 2) (Real.pi / 2 + k * (2 * Real.pi)) := by
  set x := Real.pi / 2 + k * (2 * Real.pi)
  have hx : Real.sin x = 1 := Real.sin_eq_one_iff.2 ⟨k, rfl⟩
  have hpi := Real.pi_pos
  filter_upwards [nhdsWithin_le_nhds
      (Metric.ball_mem_nhds x (by positivity : (0 : ℝ) < 2 * Real.pi)),
    self_mem_nhdsWithin] with y hy hyx
  simp only [hx]
  refine div_lt_div_of_pos_right (lt_of_le_of_ne (Real.sin_le_one y) fun hy1 => hyx ?_) two_pos
  obtain ⟨m, hm⟩ := Real.sin_eq_one_iff.1 hy1
  rw [Metric.mem_ball, Real.dist_eq, ← hm] at hy
  have hdiff : Real.pi / 2 + m * (2 * Real.pi) - x = ((m - k : ℤ) : ℝ) * (2 * Real.pi) := by
    push_cast; ring
  rw [hdiff, abs_mul, abs_of_pos (by positivity : (0 : ℝ) < 2 * Real.pi)] at hy
  have h1 : |((m - k : ℤ) : ℝ)| < 1 := by
    by_contra hge
    push Not at hge
    nlinarith
  have h2 : m - k = 0 := Int.abs_lt_one_iff.1 (by exact_mod_cast h1)
  change y = x
  rw [← hm, show m = k by omega]

/-- **S51a.** For every `N`, a strictly increasing and a strictly decreasing curve whose mean has
`N` distinct strict local maxima inside `(0, 2πN)`. -/
theorem count_of_mean_unbounded (N : ℕ) :
    ∃ f g : ℝ → ℝ, StrictMono f ∧ StrictAnti g ∧
      ∃ pts : Fin N → ℝ, Function.Injective pts ∧ ∀ j, pts j ∈ Ioo 0 (2 * Real.pi * N) ∧
        IsStrictLocalMax (fun x => (f x + g x) / 2) (pts j) := by
  have hpi := Real.pi_pos
  refine ⟨fun x => x + Real.sin x / 2, fun x => -x + Real.sin x / 2, ?_, ?_,
    fun j => Real.pi / 2 + (j : ℕ) * (2 * Real.pi), ?_, fun j => ⟨⟨?_, ?_⟩, ?_⟩⟩
  · intro x y hxy
    have h := Real.abs_sin_sub_sin_le y x
    rw [abs_of_pos (sub_pos.2 hxy)] at h
    simp only
    linarith [neg_abs_le (Real.sin y - Real.sin x)]
  · intro x y hxy
    have h := Real.abs_sin_sub_sin_le y x
    rw [abs_of_pos (sub_pos.2 hxy)] at h
    simp only
    linarith [le_abs_self (Real.sin y - Real.sin x)]
  · intro i j hij
    simp only [add_right_inj, mul_eq_mul_right_iff] at hij
    rcases hij with h | h
    · exact Fin.ext (by exact_mod_cast h)
    · linarith
  · positivity
  · have hj : ((j : ℕ) : ℝ) + 1 ≤ N := by exact_mod_cast j.isLt
    nlinarith
  · have hmean : (fun x => (x + Real.sin x / 2 + (-x + Real.sin x / 2)) / 2) =
        fun x => Real.sin x / 2 := by
      funext x; ring
    rw [hmean]
    have := half_sin_isStrictLocalMax (j : ℕ)
    simpa using this

/-! ### S51b -/

/-- A tent of height one and half-width `w` at `m`. -/
noncomputable def tentAt (m w x : ℝ) : ℝ := max 0 (1 - |x - m| / w)

theorem tentAt_nonneg (m w x : ℝ) : 0 ≤ tentAt m w x := le_max_left _ _

theorem tentAt_le_one {m w x : ℝ} (hw : 0 < w) : tentAt m w x ≤ 1 :=
  max_le zero_le_one (by linarith [div_nonneg (abs_nonneg (x - m)) hw.le])

theorem tentAt_eq_zero {m w x : ℝ} (hw : 0 < w) (h : w ≤ |x - m|) : tentAt m w x = 0 :=
  max_eq_left (by rw [sub_nonpos, le_div_iff₀ hw]; linarith)

theorem tentAt_eq {m w x : ℝ} (hw : 0 < w) (h : |x - m| ≤ w) :
    tentAt m w x = 1 - |x - m| / w :=
  max_eq_right (by rw [sub_nonneg, div_le_one hw]; exact h)

theorem continuous_tentAt (m w : ℝ) : Continuous (tentAt m w) :=
  continuous_const.max (continuous_const.sub ((continuous_abs.comp
    (continuous_id.sub continuous_const)).div_const w))

/-- **S51b.** For `f` continuous on `[a, b]`, `ε > 0` and any `N`, some continuous `g` within `ε`
of `f` on `[a, b]` has `N` distinct strict local maxima inside `(a, b)`. The construction: a
polynomial `P` within `ε/2` of `f` (Weierstrass), Lipschitz on `[a, b]` with some constant `D'`,
plus `N` disjoint tents of height `ε/2` whose slopes exceed `D'`. -/
theorem peakCount_unstable (f : ℝ → ℝ) {a b ε : ℝ} (hab : a < b) (hf : ContinuousOn f (Icc a b))
    (hε : 0 < ε) (N : ℕ) :
    ∃ g : ℝ → ℝ, Continuous g ∧ (∀ x ∈ Icc a b, |g x - f x| ≤ ε) ∧
      ∃ pts : Fin N → ℝ, Function.Injective pts ∧
        ∀ j, pts j ∈ Ioo a b ∧ IsStrictLocalMax g (pts j) := by
  obtain ⟨P, hP⟩ := exists_polynomial_near_of_continuousOn a b f hf (ε / 2) (by positivity)
  obtain ⟨C₀, hC₀⟩ := (isCompact_Icc (a := a) (b := b)).exists_bound_of_continuousOn
    (Polynomial.derivative P).continuousOn
  set D' := max C₀ 0
  have hD'0 : 0 ≤ D' := le_max_right _ _
  have hlip : ∀ x ∈ Icc a b, ∀ y ∈ Icc a b, |P.eval y - P.eval x| ≤ D' * |y - x| := by
    intro x hx y hy
    have := (convex_Icc a b).norm_image_sub_le_of_norm_deriv_le (f := fun t => P.eval t)
      (fun t _ => P.differentiableAt) (fun t ht => by
        rw [Polynomial.deriv]; exact (hC₀ t ht).trans (le_max_left C₀ 0)) hx hy
    simpa [Real.norm_eq_abs] using this
  set h := ε / 2 with hh_def
  have hh : 0 < h := by positivity
  set L := (b - a) / (N + 1) with hL_def
  have hN : (0 : ℝ) < N + 1 := by positivity
  have hL : 0 < L := div_pos (sub_pos.2 hab) hN
  set w := min (L / 4) (h / (2 * (D' + 1))) with hw_def
  have hw : 0 < w := lt_min (by positivity) (by positivity)
  have hwL : w ≤ L / 4 := min_le_left _ _
  have hslope : D' < h / w := by
    rw [lt_div_iff₀ hw]
    have h1 : w ≤ h / (2 * (D' + 1)) := min_le_right _ _
    have h2 : (D' + 1) * w ≤ h / 2 := by
      calc (D' + 1) * w ≤ (D' + 1) * (h / (2 * (D' + 1))) :=
            mul_le_mul_of_nonneg_left h1 (by linarith)
        _ = h / 2 := by field_simp
    nlinarith
  set m : Fin N → ℝ := fun j => a + ((j : ℕ) + 1) * L with hm_def
  have hbL : b = a + (N + 1) * L := by rw [hL_def]; field_simp; ring
  have hm_mem : ∀ j : Fin N, a + w < m j ∧ m j + w < b := by
    intro j
    have hj : ((j : ℕ) : ℝ) + 1 ≤ N := by exact_mod_cast j.isLt
    have hj0 : (0 : ℝ) ≤ (j : ℕ) := Nat.cast_nonneg _
    constructor
    · simp only [hm_def]; nlinarith
    · simp only [hm_def]; rw [hbL]; nlinarith
  have hsep : ∀ i j : Fin N, i ≠ j → L ≤ |m i - m j| := by
    intro i j hij
    have hne : ((i : ℕ) : ℝ) ≠ (j : ℕ) := fun h => hij (Fin.ext (by exact_mod_cast h))
    have hdiff : m i - m j = (((i : ℕ) : ℝ) - (j : ℕ)) * L := by simp only [hm_def]; ring
    rw [hdiff, abs_mul, abs_of_pos hL]
    have : (1 : ℝ) ≤ |((i : ℕ) : ℝ) - (j : ℕ)| := by
      have hz : ((i : ℕ) : ℤ) - (j : ℕ) ≠ 0 := by
        intro hz; apply hne; exact_mod_cast (sub_eq_zero.1 hz)
      have := Int.one_le_abs hz
      exact_mod_cast this
    nlinarith
  set comb : ℝ → ℝ := fun x => ∑ j, tentAt (m j) w x with hcomb_def
  -- Near an apex, only that apex's tent is nonzero.
  have hnear : ∀ j : Fin N, ∀ x, |x - m j| ≤ w → comb x = 1 - |x - m j| / w := by
    intro j x hx
    simp only [hcomb_def]
    rw [Finset.sum_eq_single j (fun i _ hij => tentAt_eq_zero hw (by
        have h1 := hsep i j hij
        have h2 : |m i - m j| ≤ |x - m i| + |x - m j| := by
          calc |m i - m j| = |(x - m j) - (x - m i)| := by ring_nf
            _ ≤ |x - m j| + |x - m i| := abs_sub _ _
            _ = |x - m i| + |x - m j| := add_comm _ _
        linarith)) (fun hj => absurd (Finset.mem_univ j) hj), tentAt_eq hw hx]
  have hcomb01 : ∀ x, 0 ≤ comb x ∧ comb x ≤ 1 := by
    intro x
    refine ⟨Finset.sum_nonneg fun j _ => tentAt_nonneg _ _ _, ?_⟩
    by_cases hex : ∃ j, |x - m j| ≤ w
    · obtain ⟨j, hj⟩ := hex
      rw [hnear j x hj]
      linarith [div_nonneg (abs_nonneg (x - m j)) hw.le]
    · push Not at hex
      simp only [hcomb_def]
      rw [Finset.sum_eq_zero fun j _ => tentAt_eq_zero hw (hex j).le]
      exact zero_le_one
  set g : ℝ → ℝ := fun x => P.eval x + h * comb x with hg_def
  have hcont : Continuous g :=
    P.continuous.add (continuous_const.mul
      (continuous_finsetSum _ fun j _ => continuous_tentAt _ _))
  refine ⟨g, hcont, fun x hx => ?_, m, ?_, fun j => ⟨⟨?_, ?_⟩, ?_⟩⟩
  · have h1 := hP x hx
    have h2 := hcomb01 x
    simp only [hg_def]
    rw [show P.eval x + h * comb x - f x = (P.eval x - f x) + h * comb x by ring]
    calc |(P.eval x - f x) + h * comb x| ≤ |P.eval x - f x| + |h * comb x| := abs_add_le _ _
      _ ≤ ε / 2 + h := by
        gcongr
        rw [abs_of_nonneg (mul_nonneg hh.le h2.1)]
        nlinarith
      _ = ε := by rw [hh_def]; ring
  · intro i j hij
    have := hsep i j
    by_contra hne
    have := this hne
    rw [hij, sub_self, abs_zero] at this
    linarith
  · linarith [(hm_mem j).1]
  · linarith [(hm_mem j).2]
  · obtain ⟨hlo, hhi⟩ := hm_mem j
    have hIcc : ∀ x, m j - w ≤ x → x ≤ m j + w → x ∈ Icc a b := fun x h1 h2 =>
      ⟨by linarith, by linarith⟩
    refine isStrictLocalMax_of_strictMonoOn_strictAntiOn (c := m j - w) (d := m j + w)
      (by linarith) (by linarith) ?_ ?_
    · intro u hu v hv huv
      have hcu := hnear j u (by rw [abs_le]; constructor <;> linarith [hu.1, hu.2])
      have hcv := hnear j v (by rw [abs_le]; constructor <;> linarith [hv.1, hv.2])
      rw [abs_of_nonpos (by linarith [hu.2])] at hcu
      rw [abs_of_nonpos (by linarith [hv.2])] at hcv
      have hP' := hlip u (hIcc u hu.1 (by linarith [hu.2])) v (hIcc v hv.1 (by linarith [hv.2]))
      rw [abs_of_pos (sub_pos.2 huv)] at hP'
      have hcd : h * comb v - h * comb u = h / w * (v - u) := by
        rw [hcu, hcv]; field_simp; ring
      have hprod := mul_lt_mul_of_pos_right hslope (sub_pos.2 huv)
      simp only [hg_def]
      linarith [neg_abs_le (P.eval v - P.eval u)]
    · intro u hu v hv huv
      have hcu := hnear j u (by rw [abs_le]; constructor <;> linarith [hu.1, hu.2])
      have hcv := hnear j v (by rw [abs_le]; constructor <;> linarith [hv.1, hv.2])
      rw [abs_of_nonneg (by linarith [hu.1])] at hcu
      rw [abs_of_nonneg (by linarith [hv.1])] at hcv
      have hP' := hlip u (hIcc u (by linarith [hu.1]) hu.2) v (hIcc v (by linarith [hv.1]) hv.2)
      rw [abs_of_pos (sub_pos.2 huv)] at hP'
      have hcd : h * comb u - h * comb v = h / w * (v - u) := by
        rw [hcu, hcv]; field_simp; ring
      have hprod := mul_lt_mul_of_pos_right hslope (sub_pos.2 huv)
      simp only [hg_def]
      linarith [le_abs_self (P.eval v - P.eval u)]

/-! ### Witnesses -/

/-- S51b instantiated on `f = 0` over `[0, 1]`, with `ε = 1/10` and three maxima. -/
example : ∃ g : ℝ → ℝ, Continuous g ∧ (∀ x ∈ Icc (0 : ℝ) 1, |g x - 0| ≤ 1 / 10) ∧
    ∃ pts : Fin 3 → ℝ, Function.Injective pts ∧
      ∀ j, pts j ∈ Ioo 0 1 ∧ IsStrictLocalMax g (pts j) :=
  peakCount_unstable (fun _ => 0) zero_lt_one continuousOn_const (by norm_num) 3

/-- The tools' hypotheses on `−x²` at `0`. -/
example : IsStrictLocalMax (fun x => -x ^ 2) 0 :=
  isStrictLocalMax_of_strictMonoOn_strictAntiOn (c := -1) (d := 1) (by norm_num) (by norm_num)
    (fun u hu v hv huv => by nlinarith [hv.2])
    (fun u hu v hv huv => by nlinarith [hu.1])

end BARS
