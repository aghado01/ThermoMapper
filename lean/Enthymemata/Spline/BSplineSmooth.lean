import Enthymemata.Spline.BSplineBasis
import Enthymemata.Spline.DrawCurve

/-!
# The clamped basis is continuous (S85e, first rung)

Statement S85e of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, its first
rung: on clamped knots of order `m ≥ 2` whose interior knots have multiplicity at most `m − 1`,
each member's curve agrees to order 0 at its breaks, so the basis meets `BasisSmooth` at `r = 0`
and every statement of the carrier that asks continuous members has an instance at it.

* `jump_bsplinePoly`: at a knot `τ = t_{k+1} = ⋯ = t_{k+μ}` with `t_k < τ`, the piece on the span
  `k + μ` minus the piece on the span `k`, at `τ`, is `[i = k + μ + 1 − m] − [i = k]` for
  `m ≤ μ + 1`, and so zero at `m = μ + 1`.
* `eval_bsplinePoly_jump_eq`: it stays zero at every higher order, by the recurrence.
* `clampedCurve_agreeOrder_zero`, `clamped_smooth_zero`: the members are continuous.
* `cubicKnots`, `clamped_smooth_cubic`, `confidence_draw_cubic`: the instance at the clamped cubic
  basis with one interior knot.
-/

open Set Finset Polynomial PathPersistence

namespace Spline

variable {t : ℕ → ℝ}

/-- The recurrence's weight is `1` at the right end of its span. -/
theorem bweight_right {k m : ℕ} {τ : ℝ} (hk : t k < τ) (hm : t (k + m) = τ) :
    bweight t k m τ = 1 := by
  unfold bweight
  rw [hm, if_neg (sub_ne_zero.2 hk.ne'), div_self (sub_ne_zero.2 hk.ne')]

/-- The recurrence's weight is `0` at the left end of its span. -/
theorem bweight_left {p m : ℕ} {τ : ℝ} (hp : t p = τ) : bweight t p m τ = 0 := by
  unfold bweight
  split_ifs <;> simp [hp]

/-- **The jump of the pieces at a knot of multiplicity `μ`.** With `t_k < τ` and
`t_{k+1} = ⋯ = t_{k+μ} = τ`, for `1 ≤ m ≤ μ + 1` the piece of the B-spline of order `m` on the span
`k + μ` minus its piece on the span `k`, at `τ`, is `[i = k + μ + 1 − m] − [i = k]`. -/
theorem jump_bsplinePoly {k μ : ℕ} {τ : ℝ} (hk : t k < τ)
    (hτ : ∀ j, k + 1 ≤ j → j ≤ k + μ → t j = τ) (m : ℕ) (hm1 : 1 ≤ m) (hm : m ≤ μ + 1)
    (i : ℕ) :
    (bsplinePoly t m i (k + μ)).eval τ - (bsplinePoly t m i k).eval τ =
      (if i = k + μ + 1 - m then 1 else 0) - (if i = k then 1 else 0) := by
  induction m, hm1 using Nat.le_induction generalizing i with
  | base =>
    simp only [bsplinePoly, show k + μ + 1 - 1 = k + μ by omega]
    split_ifs <;> simp
  | succ n hn ih =>
    obtain ⟨m', rfl⟩ : ∃ m', n = m' + 1 := ⟨n - 1, by omega⟩
    have ihi := ih (by omega) i
    have ihi1 := ih (by omega) (i + 1)
    rw [show k + μ + 1 - (m' + 1) = k + μ - m' by omega] at ihi ihi1
    rw [show k + μ + 1 - (m' + 1 + 1) = k + μ - m' - 1 by omega,
      show m' + 1 + 1 = m' + 2 from rfl]
    simp only [bsplinePoly, eval_add, eval_mul, eval_sub, eval_one, eval_bweightPoly]
    have hwk : bweight t k (m' + 1) τ = 1 := bweight_right hk (hτ _ (by omega) (by omega))
    have hw0 : ∀ j, k + 1 ≤ j → j ≤ k + μ → bweight t j (m' + 1) τ = 0 :=
      fun j h1 h2 => bweight_left (hτ j h1 h2)
    have a1 : bweight t i (m' + 1) τ * (if i = k + μ - m' then (1 : ℝ) else 0) = 0 := by
      split_ifs with h
      · rw [h, hw0 _ (by omega) (by omega), zero_mul]
      · ring
    have a2 : bweight t i (m' + 1) τ * (if i = k then (1 : ℝ) else 0) =
        if i = k then 1 else 0 := by
      split_ifs with h
      · rw [h, hwk, one_mul]
      · ring
    have a3 : (1 - bweight t (i + 1) (m' + 1) τ) * (if i + 1 = k + μ - m' then (1 : ℝ) else 0) =
        if i = k + μ - m' - 1 then 1 else 0 := by
      by_cases h : i + 1 = k + μ - m'
      · rw [if_pos h, if_pos (by omega), h, hw0 _ (by omega) (by omega)]
        ring
      · rw [if_neg h, if_neg (by omega)]
        ring
    have a4 : (1 - bweight t (i + 1) (m' + 1) τ) * (if i + 1 = k then (1 : ℝ) else 0) = 0 := by
      split_ifs with h
      · rw [h, hwk]
        ring
      · ring
    linear_combination bweight t i (m' + 1) τ * ihi +
      (1 - bweight t (i + 1) (m' + 1) τ) * ihi1 + a1 - a2 + a3 - a4

/-- **No jump from order `μ + 1` on.** At a knot of multiplicity `μ`, the pieces of the B-splines of
every order `m ≥ μ + 1` on the two sides agree in value. -/
theorem eval_bsplinePoly_jump_eq {k μ : ℕ} {τ : ℝ} (hk : t k < τ)
    (hτ : ∀ j, k + 1 ≤ j → j ≤ k + μ → t j = τ) (m : ℕ) (hm : μ + 1 ≤ m) (i : ℕ) :
    (bsplinePoly t m i (k + μ)).eval τ = (bsplinePoly t m i k).eval τ := by
  induction m, hm using Nat.le_induction generalizing i with
  | base =>
    have := jump_bsplinePoly hk hτ (μ + 1) (by omega) le_rfl i
    rw [show k + μ + 1 - (μ + 1) = k by omega, sub_self] at this
    linarith
  | succ n hn ih =>
    obtain ⟨m', rfl⟩ : ∃ m', n = m' + 1 := ⟨n - 1, by omega⟩
    rw [show m' + 1 + 1 = m' + 2 from rfl]
    simp only [bsplinePoly, eval_add, eval_mul, eval_sub, eval_one, eval_bweightPoly]
    rw [ih i, ih (i + 1)]

/-- **S85e, first rung.** On clamped knots of order `m ≥ 2` whose interior knots have multiplicity
at most `m − 1`, each member's curve agrees to order 0 at its breaks: it is continuous. -/
theorem clampedCurve_agreeOrder_zero {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) (i : ℕ) :
    (clampedCurve t m n i).AgreeOrder 0 := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  intro x b hxb hgap j hj
  obtain rfl : j = 0 := by omega
  change (bsplinePoly t m i (max (m - 1) (spanIdx t n x))).eval b =
    (bsplinePoly t m i (max (m - 1) (spanIdx t n b))).eval b
  have hbrk : ∀ j ≤ n, t j ≤ x ∨ b ≤ t j := fun j hj => hgap _ (mem_knotSet (by omega))
  have hle : ∀ j ≤ n - 1, t j ≤ x → j ≤ spanIdx t n x := fun j hj h => Nat.le_findGreatest hj h
  have hmono : spanIdx t n x ≤ spanIdx t n b :=
    Nat.findGreatest_mono_left (fun k h => h.trans hxb.le) _
  rcases (max_le_max_left (m - 1) hmono).eq_or_lt with heq | hlt
  · rw [heq]
  obtain ⟨K, hK⟩ : ∃ K, spanIdx t n b = K := ⟨_, rfl⟩
  obtain ⟨k, hk⟩ : ∃ k, max (m - 1) (spanIdx t n x) = k := ⟨_, rfl⟩
  rw [hK] at hlt ⊢
  rw [hk] at hlt ⊢
  have hkm : m - 1 ≤ k := hk ▸ le_max_left _ _
  have hKm : m - 1 < K := by
    by_contra h
    rw [max_eq_left (by omega)] at hlt
    omega
  rw [max_eq_right hKm.le] at hlt ⊢
  have hKn : K ≤ n - 1 := hK ▸ Nat.findGreatest_le _
  have htK : t K ≤ b := Nat.findGreatest_of_ne_zero hK (by omega)
  have hsk : spanIdx t n x ≤ k := hk ▸ le_max_right _ _
  have hbK : t K = b := by
    rcases hbrk K (by omega) with h | h
    · exact absurd (hle K hKn h) (by omega)
    · exact le_antisymm htK h
  have hinner := hc.inner K (by omega) (by omega)
  have hlob : lo < b := hbK ▸ hinner.1
  have hkb : t k < b := by
    rcases le_or_gt (spanIdx t n x) (m - 1) with h | h
    · rw [← hk, max_eq_left h, hc.low _ (by omega)]
      exact hlob
    · rw [← hk, max_eq_right h.le]
      have hne : spanIdx t n x ≠ 0 := by omega
      have hx : t (spanIdx t n x) ≤ x :=
        Nat.findGreatest_of_ne_zero (P := fun k => t k ≤ x) (n := n - 1) rfl hne
      exact hx.trans_lt hxb
  have hτ : ∀ j, k + 1 ≤ j → j ≤ k + (K - k) → t j = b := by
    intro j h1 h2
    refine le_antisymm (hbK ▸ hc.mono (by omega)) ?_
    rcases hbrk j (by omega) with h | h
    · exact absurd (hle j (by omega) h) (by omega)
    · exact h
  have hμ : K - k + 1 ≤ m := by
    by_contra hcon
    have := hmult (k + 1) (by omega) (by omega)
    rw [hτ (k + 1) le_rfl (by omega), hτ (k + 1 + m - 1) (by omega) (by omega)] at this
    exact lt_irrefl _ this
  have := eval_bsplinePoly_jump_eq hkb hτ m hμ i
  rwa [show k + (K - k) = K by omega, eq_comm] at this

/-- **S85e, first rung, as the premise.** The clamped basis meets `BasisSmooth` at `r = 0`. -/
theorem clamped_smooth_zero {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) :
    BasisSmooth (fun i : Fin n => clamped t m n i) lo hi (knotSet t (n + m)) (m - 1) 0 :=
  fun i => ⟨clampedCurve t m n i, (clampedCurve_spec hc i).1, (clampedCurve_spec hc i).2.1,
    clampedCurve_agreeOrder_zero hc hmult i, (clampedCurve_spec hc i).2.2⟩

/-! ### The instance at the clamped cubic basis -/

/-- The knots `0, 0, 0, 0, ½, 1, 1, 1, 1`. -/
noncomputable def cubicKnots : ℕ → ℝ := fun k => if k < 4 then 0 else if k < 5 then 1 / 2 else 1

theorem clampedKnots_cubicKnots : ClampedKnots cubicKnots 4 5 0 1 := clampedKnots_cubic

/-- The clamped cubic basis with one interior knot meets `BasisSmooth` at `r = 0`. -/
theorem clamped_smooth_cubic :
    BasisSmooth (fun i : Fin 5 => clamped cubicKnots 4 5 i) 0 1 (knotSet cubicKnots 9) 3 0 :=
  clamped_smooth_zero clampedKnots_cubicKnots fun j h1 h2 => by omega

/-- **S80 at the clamped cubic basis.** `confidence_draw` with the basis's premise and its
continuity. -/
theorem confidence_draw_cubic {Ω : Type*} [MeasurableSpace Ω] (μ : MeasureTheory.Measure Ω)
    (β : Ω → Fin 5 → ℝ) (βh : Fin 5 → ℝ) {ε α g : ℝ} (cl ch : Bool) (hg : 2 * ε < g)
    (hband : ENNReal.ofReal (1 - α) ≤ μ {ω | ∀ i, |β ω i - βh i| ≤ ε}) :
    ENNReal.ofReal (1 - α) ≤ μ {ω |
      peakCount (drawCurveSmooth clamped_smooth_cubic βh).eval 0 1 cl ch (g + 2 * ε) ≤
        peakCount (drawCurveSmooth clamped_smooth_cubic (β ω)).eval 0 1 cl ch g ∧
      peakCount (drawCurveSmooth clamped_smooth_cubic (β ω)).eval 0 1 cl ch g ≤
        peakCount (drawCurveSmooth clamped_smooth_cubic βh).eval 0 1 cl ch (g - 2 * ε)} :=
  confidence_draw μ (clamped_premise clampedKnots_cubicKnots) clamped_smooth_cubic zero_le_one β βh
    cl ch hg hband

end Spline
