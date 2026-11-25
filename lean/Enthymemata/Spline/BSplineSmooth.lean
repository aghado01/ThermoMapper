import Enthymemata.Spline.BSplineBasis
import Enthymemata.Spline.DrawCurve
import Enthymemata.Spline.Rolle

/-!
# The clamped basis is smooth (S85e)

Statement S85e of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`: on clamped
knots of order `m` whose interior knots have multiplicity at most `m − 1 − r`, each member's curve
agrees to order `r` at its breaks, so the basis meets `BasisSmooth` at `r`; at simple knots,
`r = m − 2`.

* `jump_bsplinePoly`, `eval_bsplinePoly_jump_eq` (the first rung, continuity): at a knot
  `τ = t_{k+1} = ⋯ = t_{k+μ}` with `t_k < τ`, the piece on the span `k + μ` minus the piece on the
  span `k`, at `τ`, is `[i = k + μ + 1 − m] − [i = k]` for `m ≤ μ + 1`, and zero from `μ + 1` on.
* `derivative_bsplinePoly` (Theorem 4.16): on a nonempty span the derivative of the piece of order
  `j + 1` is `j·(P_{j,i}/(t_{i+j} − t_i) − P_{j,i+1}/(t_{i+1+j} − t_{i+1}))`.
* `derivative_sum_bsplinePoly` (A4): the derivative of a draw's piece has, in the basis of order
  `j`, the coefficients `j·(βᵢ − β_{i−1})/(t_{i+j} − t_i)`; on clamped knots the end terms vanish.
* `iterate_derivative_bsplinePoly_jump_eq` (Theorem 5.9's agreement): the `r`-th derivatives of
  the two pieces agree at `τ` for `m ≥ μ + 1 + r`.
* `clampedCurve_agreeOrder`, `clamped_smooth`: the members agree to order `r`; `_zero` is `r = 0`.
* Instances at the clamped cubic basis: `confidence_draw_cubic`, `clamped_smooth_cubic_two`, and
  `critical_ncard_le_cubic`, S53's bound at a cubic draw with no premise
  (`drawCurveSmooth_critical_ncard_le_of_rolle`, through S82); `clamped_smooth_cubic₂` with two
  interior knots, where the multiplicity premise is not vacuous.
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

/-! ### Theorem 4.16 on a nonempty span, and agreement of higher order -/

/-- The weight polynomial is `(t_{i+j} − t_i)⁻¹·(X − t_i)`, with `0⁻¹ = 0` on a span of length
zero. -/
theorem bweightPoly_eq (i j : ℕ) : bweightPoly t i j = C (t (i + j) - t i)⁻¹ * (X - C (t i)) := by
  unfold bweightPoly
  split_ifs with h
  · rw [h, inv_zero, C_0, zero_mul]
  · rw [one_div]

theorem bsplinePoly_succ_succ (m i k : ℕ) : bsplinePoly t (m + 2) i k =
    bweightPoly t i (m + 1) * bsplinePoly t (m + 1) i k +
      (1 - bweightPoly t (i + 1) (m + 1)) * bsplinePoly t (m + 1) (i + 1) k := rfl

/-- On a nonempty span, the piece of a B-spline whose knots `t_i ≤ ⋯ ≤ t_{i+j}` coincide is
zero. -/
theorem bsplinePoly_eq_zero_of_eq (ht : Monotone t) {k : ℕ} (hk : t k < t (k + 1)) {i j : ℕ}
    (hij : t i = t (i + j)) : bsplinePoly t j i k = 0 := by
  refine eq_zero_of_infinite_isRoot _ ((Set.Ico_infinite hk).mono fun x hx => ?_)
  rw [Set.mem_setOf_eq, IsRoot.def, eval_bsplinePoly ht hx j i]
  exact bspline_eq_zero_of_not_mem ht fun h => (h.1.trans_lt h.2).ne hij

/-- **S85e, Theorem 4.16, on a nonempty span.** For `j ≥ 1` the derivative of the piece of the
B-spline of order `j + 1` is `j·(P_{j,i}/(t_{i+j} − t_i) − P_{j,i+1}/(t_{i+1+j} − t_{i+1}))`, a
quotient by zero read as zero. -/
theorem derivative_bsplinePoly (ht : Monotone t) {k : ℕ} (hk : t k < t (k + 1)) (j : ℕ)
    (hj : 1 ≤ j) (i : ℕ) :
    derivative (bsplinePoly t (j + 1) i k) = C (j : ℝ) * (C (t (i + j) - t i)⁻¹ *
      bsplinePoly t j i k - C (t (i + 1 + j) - t (i + 1))⁻¹ * bsplinePoly t j (i + 1) k) := by
  induction j, hj using Nat.le_induction generalizing i with
  | base =>
    have hd1 : ∀ i, derivative (bsplinePoly t 1 i k) = 0 := fun i => by
      simp only [bsplinePoly]
      split_ifs <;> simp
    rw [show (1 : ℕ) + 1 = 0 + 2 from rfl, bsplinePoly_succ_succ, bweightPoly_eq, bweightPoly_eq]
    simp only [zero_add, derivative_add, derivative_mul, derivative_sub, derivative_one,
      derivative_C, derivative_X, hd1, Nat.cast_one, map_one]
    ring
  | succ j hj ih =>
    obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
    rw [show j' + 1 + 1 + 1 = (j' + 1) + 2 from rfl, bsplinePoly_succ_succ, bweightPoly_eq,
      bweightPoly_eq]
    simp only [derivative_add, derivative_mul, derivative_sub, derivative_one, derivative_C,
      derivative_X, zero_mul, zero_add, sub_zero, mul_one, zero_sub]
    rw [ih i, ih (i + 1)]
    rw [show j' + 1 + 1 = j' + 2 from rfl, bsplinePoly_succ_succ, bsplinePoly_succ_succ]
    simp only [bweightPoly_eq]
    rw [show i + (j' + 2) = i + 1 + (j' + 1) by omega,
      show i + 1 + (j' + 2) = i + 1 + 1 + (j' + 1) by omega]
    -- the coefficient of `P_{j,i+1}` vanishes, or the piece does
    have hBz : C ((t (i + 1 + (j' + 1)) - t (i + 1))⁻¹ - (t (i + 1 + (j' + 1)) - t i)⁻¹ -
        (t (i + 1 + (j' + 1)) - t i)⁻¹ * (t (i + 1 + (j' + 1)) - t (i + 1))⁻¹ *
          (t (i + 1) - t i)) * bsplinePoly t (j' + 1) (i + 1) k = 0 := by
      by_cases hG : t (i + 1 + (j' + 1)) - t (i + 1) = 0
      · rw [bsplinePoly_eq_zero_of_eq ht hk (by linarith), mul_zero]
      · have h1 : t i ≤ t (i + 1) := ht (by omega)
        have h2 : t (i + 1) ≤ t (i + 1 + (j' + 1)) := ht (by omega)
        have hA : t (i + 1 + (j' + 1)) - t i ≠ 0 := by
          intro h; apply hG; linarith
        have : (t (i + 1 + (j' + 1)) - t (i + 1))⁻¹ - (t (i + 1 + (j' + 1)) - t i)⁻¹ -
            (t (i + 1 + (j' + 1)) - t i)⁻¹ * (t (i + 1 + (j' + 1)) - t (i + 1))⁻¹ *
              (t (i + 1) - t i) = 0 := by
          field_simp
          ring
        rw [this, C_0, zero_mul]
    -- the coefficient of `P_{j,i+2}` vanishes, or the piece does
    have hDz : C ((t (i + 1 + 1 + (j' + 1)) - t (i + 1))⁻¹ -
        (t (i + 1 + 1 + (j' + 1)) - t (i + 1 + 1))⁻¹ +
        (t (i + 1 + 1 + (j' + 1)) - t (i + 1))⁻¹ * (t (i + 1 + 1 + (j' + 1)) - t (i + 1 + 1))⁻¹ *
          (t (i + 1 + 1) - t (i + 1))) * bsplinePoly t (j' + 1) (i + 1 + 1) k = 0 := by
      by_cases hD : t (i + 1 + 1 + (j' + 1)) - t (i + 1 + 1) = 0
      · rw [bsplinePoly_eq_zero_of_eq ht hk (by linarith), mul_zero]
      · have h1 : t (i + 1) ≤ t (i + 1 + 1) := ht (by omega)
        have h2 : t (i + 1 + 1) ≤ t (i + 1 + 1 + (j' + 1)) := ht (by omega)
        have hB : t (i + 1 + 1 + (j' + 1)) - t (i + 1) ≠ 0 := by
          intro h; apply hD; linarith
        have : (t (i + 1 + 1 + (j' + 1)) - t (i + 1))⁻¹ -
            (t (i + 1 + 1 + (j' + 1)) - t (i + 1 + 1))⁻¹ +
            (t (i + 1 + 1 + (j' + 1)) - t (i + 1))⁻¹ *
              (t (i + 1 + 1 + (j' + 1)) - t (i + 1 + 1))⁻¹ * (t (i + 1 + 1) - t (i + 1)) = 0 := by
          field_simp
          ring
        rw [this, C_0, zero_mul]
    simp only [map_sub, map_mul, map_add] at hBz hDz
    simp only [Nat.cast_add, Nat.cast_one, Nat.cast_ofNat, map_add, map_one, map_ofNat]
    linear_combination (C (j' : ℝ) + 1) * hBz + (C (j' : ℝ) + 1) * hDz

/-- **A4 on a nonempty span.** For coefficients `β` vanishing from index `N` on, the derivative of
the piece of `Σ_{i<N} βᵢ B_{i,j+1}` is `j·Σ_{i≤N} (βᵢ − β_{i−1})/(t_{i+j} − t_i)·P_{j,i}`, with
`β_{−1} = 0`: the derivative's coefficients in the basis of order `j`. On clamped knots the terms
`i = 0` and `i = N` have `t_{i+j} = t_i` and vanish, which is the knot vector without its end
knots. -/
theorem derivative_sum_bsplinePoly (ht : Monotone t) {k : ℕ} (hk : t k < t (k + 1)) (j : ℕ)
    (hj : 1 ≤ j) (N : ℕ) (β : ℕ → ℝ) (hβ : β N = 0) :
    derivative (∑ i ∈ Finset.range N, C (β i) * bsplinePoly t (j + 1) i k) =
      C (j : ℝ) * ∑ i ∈ Finset.range (N + 1), C ((β i - if i = 0 then 0 else β (i - 1)) *
        (t (i + j) - t i)⁻¹) * bsplinePoly t j i k := by
  simp only [derivative_sum, derivative_C_mul, derivative_bsplinePoly ht hk j hj]
  rw [Finset.mul_sum]
  have hsplit : ∀ i ∈ Finset.range (N + 1), C (j : ℝ) * (C ((β i - if i = 0 then 0 else β (i - 1)) *
      (t (i + j) - t i)⁻¹) * bsplinePoly t j i k) =
      C (j : ℝ) * (C (β i) * (C (t (i + j) - t i)⁻¹ * bsplinePoly t j i k)) -
        C (j : ℝ) * (C (if i = 0 then 0 else β (i - 1)) *
          (C (t (i + j) - t i)⁻¹ * bsplinePoly t j i k)) := fun i _ => by
    simp only [map_mul, map_sub]
    ring
  rw [Finset.sum_congr rfl hsplit, Finset.sum_sub_distrib, Finset.sum_range_succ,
    Finset.sum_range_succ', hβ]
  rw [Polynomial.C_0, if_pos rfl, Polynomial.C_0]
  simp only [zero_mul, mul_zero, add_zero]
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [if_neg (by omega), Nat.add_sub_cancel]
  ring

/-- **S85e, Theorem 5.9's agreement.** At a knot `τ = t_{k+1} = ⋯ = t_{k+μ}` between the nonempty
spans `k` and `k + μ`, the pieces of the B-splines of order `m ≥ μ + 1 + r` on the two sides agree
at `τ` in their `r`-th derivatives. -/
theorem iterate_derivative_bsplinePoly_jump_eq (ht : Monotone t) {k μ : ℕ} {τ : ℝ}
    (hk : t k < τ) (hτ : ∀ j, k + 1 ≤ j → j ≤ k + μ → t j = τ) (hμ : 1 ≤ μ)
    (hk' : t (k + μ) < t (k + μ + 1)) (r : ℕ) :
    ∀ m, μ + 1 + r ≤ m → ∀ i, (derivative^[r] (bsplinePoly t m i (k + μ))).eval τ =
      (derivative^[r] (bsplinePoly t m i k)).eval τ := by
  have hk1 : t k < t (k + 1) := by rw [hτ (k + 1) le_rfl (by omega)]; exact hk
  induction r with
  | zero =>
    intro m hm i
    exact eval_bsplinePoly_jump_eq hk hτ m (by omega) i
  | succ r ih =>
    intro m hm i
    obtain ⟨j, rfl⟩ : ∃ j, m = j + 1 := ⟨m - 1, by omega⟩
    simp only [Function.iterate_succ_apply]
    rw [derivative_bsplinePoly ht hk' j (by omega), derivative_bsplinePoly ht hk1 j (by omega)]
    simp only [iterate_derivative_C_mul, iterate_derivative_sub, eval_mul, eval_sub, eval_C]
    rw [ih j (by omega) i, ih j (by omega) (i + 1)]

/-- **S85e.** On clamped knots of order `m` whose interior knots have multiplicity at most
`m − 1 − r`, each member's curve agrees to order `r` at its breaks. -/
theorem clampedCurve_agreeOrder {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) (r : ℕ)
    (hmult : ∀ j, m ≤ j → j + (m - r) ≤ n → t j < t (j + (m - r) - 1)) (i : ℕ) :
    (clampedCurve t m n i).AgreeOrder r := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  intro x b hxb hgap j hj
  change (derivative^[j] (bsplinePoly t m i (max (m - 1) (spanIdx t n x)))).eval b =
    (derivative^[j] (bsplinePoly t m i (max (m - 1) (spanIdx t n b)))).eval b
  have hbrk : ∀ j, m ≤ j → j ≤ n - 1 → t j ≤ x ∨ b ≤ t j := fun j h1 h2 =>
    hgap _ (mem_interiorKnots h1 (by omega))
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
    rcases hbrk K (by omega) (by omega) with h | h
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
    rcases hbrk j (by omega) (by omega) with h | h
    · exact absurd (hle j (by omega) h) (by omega)
    · exact h
  have hμ : K - k + 1 + r ≤ m := by
    by_contra hcon
    have := hmult (k + 1) (by omega) (by omega)
    rw [hτ (k + 1) le_rfl (by omega)] at this
    exact absurd (this.trans_le (hbK ▸ hc.mono (by omega))) (lt_irrefl _)
  -- the span at `b` is not empty
  have hK1 : b < t (K + 1) := by
    rcases Nat.lt_or_ge (K + 1) n with h | h
    · have hlt' : Nat.findGreatest (fun k => t k ≤ b) (n - 1) < K + 1 := by
        rw [show Nat.findGreatest (fun k => t k ≤ b) (n - 1) = K from hK]
        omega
      exact lt_of_not_ge fun h' => Nat.findGreatest_is_greatest hlt' (by omega) h'
    · rw [hc.high _ h, ← hbK]
      exact hinner.2
  have := iterate_derivative_bsplinePoly_jump_eq hc.mono hkb hτ (by omega)
    (by rw [show k + (K - k) = K by omega, hbK]; exact hK1) j m (by omega) i
  rwa [show k + (K - k) = K by omega, eq_comm] at this

/-- **S85e, on the interior knots.** The members' curves change only at the interior knots, so the
clamped basis meets `BasisSmooth` at order `r` on the interior knots alone. -/
theorem clamped_smooth_interior {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) (r : ℕ)
    (hmult : ∀ j, m ≤ j → j + (m - r) ≤ n → t j < t (j + (m - r) - 1)) :
    BasisSmooth (fun i : Fin n => clamped t m n i) lo hi (interiorKnots t m n) (m - 1) r :=
  fun i => ⟨clampedCurve t m n i, subset_rfl, (clampedCurve_spec hc i).2.1,
    clampedCurve_agreeOrder hc r hmult i, (clampedCurve_spec hc i).2.2⟩

/-- **S85e, as the premise.** The clamped basis meets `BasisSmooth` at order `r` when its interior
knots have multiplicity at most `m − 1 − r`: at simple knots, `r = m − 2`. -/
theorem clamped_smooth {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) (r : ℕ)
    (hmult : ∀ j, m ≤ j → j + (m - r) ≤ n → t j < t (j + (m - r) - 1)) :
    BasisSmooth (fun i : Fin n => clamped t m n i) lo hi (knotSet t (n + m)) (m - 1) r :=
  fun i => ⟨clampedCurve t m n i, (clampedCurve_spec hc i).1, (clampedCurve_spec hc i).2.1,
    clampedCurve_agreeOrder hc r hmult i, (clampedCurve_spec hc i).2.2⟩

/-- **S85e, first rung.** On clamped knots of order `m ≥ 2` whose interior knots have multiplicity
at most `m − 1`, each member's curve agrees to order 0 at its breaks: it is continuous. -/
theorem clampedCurve_agreeOrder_zero {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) (i : ℕ) :
    (clampedCurve t m n i).AgreeOrder 0 :=
  clampedCurve_agreeOrder hc 0 (by simpa using hmult) i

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

/-- The clamped cubic basis with one interior knot meets `BasisSmooth` at `r = 2`: its draws are
twice continuously differentiable. -/
theorem clamped_smooth_cubic_two :
    BasisSmooth (fun i : Fin 5 => clamped cubicKnots 4 5 i) 0 1 (interiorKnots cubicKnots 4 5)
      3 2 :=
  clamped_smooth_interior clampedKnots_cubicKnots 2 fun j h1 h2 => by omega

/-- The knots `0, 0, 0, 0, ⅓, ⅔, 1, 1, 1, 1`: two simple interior knots, so that the multiplicity
premise of `clamped_smooth` is not vacuous. -/
noncomputable def cubicKnots₂ : ℕ → ℝ := fun k =>
  if k < 4 then 0 else if k < 5 then 1 / 3 else if k < 6 then 2 / 3 else 1

theorem clampedKnots_cubicKnots₂ : ClampedKnots cubicKnots₂ 4 6 0 1 where
  mono a b hab := by
    unfold cubicKnots₂
    split_ifs <;> first | omega | norm_num
  order_pos := by norm_num
  order_le := by norm_num
  lo_lt_hi := one_pos
  low k hk := by simp [cubicKnots₂, hk]
  high k hk := by
    simp [cubicKnots₂, show ¬ k < 4 by omega, show ¬ k < 5 by omega, show ¬ k < 6 by omega]
  inner k h1 h2 := by
    unfold cubicKnots₂
    rw [if_neg (by omega)]
    split_ifs <;> norm_num

/-- The clamped cubic basis with the simple interior knots `⅓` and `⅔` meets `BasisSmooth` at
`r = 2`; the premise reads `t₄ = ⅓ < ⅔ = t₅`. -/
theorem clamped_smooth_cubic₂ :
    BasisSmooth (fun i : Fin 6 => clamped cubicKnots₂ 4 6 i) 0 1 (knotSet cubicKnots₂ 10) 3 2 :=
  clamped_smooth clampedKnots_cubicKnots₂ 2 fun j h1 h2 => by
    obtain rfl : j = 4 := by omega
    norm_num [cubicKnots₂]

/-- **S53 with S83 at a cubic draw, with no premise.** Over cubic members agreeing to order 2, a
draw whose derivative is not identically zero has at most `#knots + 2` critical points inside its
spans that are not flat: `drawCurveSmooth_critical_ncard_le` with S82 proved. -/
theorem drawCurveSmooth_critical_ncard_le_of_rolle {ι : Type*} [Fintype ι] {B : ι → ℝ → ℝ}
    {lo hi : ℝ} {knots : Finset ℝ} (hS : BasisSmooth B lo hi knots 3 2) (β : ι → ℝ)
    (hD : ∃ x, (drawCurveSmooth hS β).derivCurve.eval x ≠ 0) :
    {x | x ∉ (drawCurveSmooth hS β).breaks ∧ derivative ((drawCurveSmooth hS β).piece x) ≠ 0 ∧
      (derivative ((drawCurveSmooth hS β).piece x)).eval x = 0}.ncard ≤
      (drawCurveSmooth hS β).breaks.card + 2 :=
  drawCurveSmooth_critical_ncard_le (fun _ hm => PiecewisePoly.rolle450 hm) hS β hD

/-- **The instance at the clamped cubic basis.** Every cubic draw with the interior knot `½` whose
derivative is not identically zero has at most `#breaks + 2` critical points off its breaks. -/
theorem critical_ncard_le_cubic (β : Fin 5 → ℝ)
    (hD : ∃ x, (drawCurveSmooth clamped_smooth_cubic_two β).derivCurve.eval x ≠ 0) :
    {x | x ∉ (drawCurveSmooth clamped_smooth_cubic_two β).breaks ∧
      derivative ((drawCurveSmooth clamped_smooth_cubic_two β).piece x) ≠ 0 ∧
      (derivative ((drawCurveSmooth clamped_smooth_cubic_two β).piece x)).eval x = 0}.ncard ≤
      (drawCurveSmooth clamped_smooth_cubic_two β).breaks.card + 2 :=
  drawCurveSmooth_critical_ncard_le_of_rolle clamped_smooth_cubic_two β hD

/-- **Theorem 4.53's `K + 2` at the cubic draw.** The draw's breaks lie among its one interior knot,
so it has at most `3` critical points off its breaks that are not flat. -/
theorem critical_ncard_le_three (β : Fin 5 → ℝ)
    (hD : ∃ x, (drawCurveSmooth clamped_smooth_cubic_two β).derivCurve.eval x ≠ 0) :
    {x | x ∉ (drawCurveSmooth clamped_smooth_cubic_two β).breaks ∧
      derivative ((drawCurveSmooth clamped_smooth_cubic_two β).piece x) ≠ 0 ∧
      (derivative ((drawCurveSmooth clamped_smooth_cubic_two β).piece x)).eval x = 0}.ncard ≤
      3 := by
  have h := critical_ncard_le_cubic β hD
  have hb : (drawCurveSmooth clamped_smooth_cubic_two β).breaks.card ≤ 1 := by
    refine (Finset.card_le_card (drawCurveSmooth_spec clamped_smooth_cubic_two β).1).trans ?_
    unfold interiorKnots
    exact card_image_le.trans (by decide)
  omega

end Spline
