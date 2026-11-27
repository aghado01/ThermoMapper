import Enthymemata.Spline.BSplineSmooth

/-!
# Local linear independence of the B-splines (S124, stage 15)

The first named lemma of stage 15's fallback in
`issues/lean/follow-ups-and-levin-peres-statements-brief.md`: on a nonempty span the pieces of the
B-splines active there are linearly independent. If a combination of the B-splines of order `j`
vanishes on the span `[t_k, t_{k+1})`, every coefficient of a B-spline active there,
`k + 1 − j ≤ i ≤ k`, is zero. This is the step of Schumaker's proof of Theorem 4.61 that turns a
draw's vanishing on a span into the vanishing of the `m` coefficients there.

* `bsplinePoly_eq_zero_of_inactive`: the piece of an inactive B-spline on the span is zero.
* `sum_bsplinePoly_active`: the active pieces sum to one on a span with `j` knots to its left.
* `local_independence`: by induction on the order, through the derivative's coefficients (A4):
  a vanishing combination has a vanishing derivative, so consecutive active coefficients agree, and
  the partition of unity, or the first coefficient near the start, makes them zero.
* `local_independence_witness`: the clamped cubic basis on the span `[0, ½)`.
-/

open Finset Polynomial

namespace Spline

variable {t : ℕ → ℝ}

/-- On a nonempty span `k`, the piece of a B-spline of order `j` not active there is zero. -/
theorem bsplinePoly_eq_zero_of_inactive (ht : Monotone t) {k : ℕ} (hk : t k < t (k + 1))
    {j i : ℕ} (hi : ¬ (k + 1 ≤ i + j ∧ i ≤ k)) : bsplinePoly t j i k = 0 := by
  refine eq_zero_of_infinite_isRoot _ ((Set.Ico_infinite hk).mono fun x hx => ?_)
  rw [Set.mem_setOf_eq, IsRoot.def, eval_bsplinePoly ht hx j i]
  refine bspline_eq_zero_of_not_mem ht fun h => hi ⟨?_, ?_⟩
  · by_contra h'
    have : t (i + j) ≤ t k := ht (by omega)
    linarith [h.2, hx.1]
  · by_contra h'
    have : t (k + 1) ≤ t i := ht (by omega)
    linarith [h.1, hx.2]

/-- On a nonempty span `k` with `j ≤ k`, the pieces of the B-splines of order `j + 1` active
there, `k − j ≤ i ≤ k`, sum to the polynomial `1`. -/
theorem sum_bsplinePoly_active (ht : Monotone t) {k : ℕ} (hk : t k < t (k + 1)) {j : ℕ}
    (hjk : j ≤ k) : ∑ i ∈ Finset.Ico (k - j) (k + 1), bsplinePoly t (j + 1) i k = 1 := by
  refine eq_of_infinite_eval_eq _ _ ((Set.Ico_infinite hk).mono fun x hx => ?_)
  simp only [Set.mem_setOf_eq, eval_finsetSum, eval_one]
  rw [sum_congr rfl fun i _ => eval_bsplinePoly ht hx (j + 1) i]
  refine sum_bspline_Ico ht (j + 1) (by omega) (k - j) (k + 1) x ?_ hx.2
  rw [show k - j + (j + 1) - 1 = k by omega]
  exact hx.1

/-- **Local linear independence** (Schumaker, Theorem 4.18, on a span). On a nonempty span `k`,
if `Σ_{i<N} βᵢ·P_{j,i}` vanishes as a polynomial, with `β` zero from `N` on, then `βᵢ = 0` for
every B-spline active on the span, `k + 1 − j ≤ i ≤ k`. -/
theorem local_independence (ht : Monotone t) {k : ℕ} (hk : t k < t (k + 1)) :
    ∀ j, 1 ≤ j → ∀ (N : ℕ) (β : ℕ → ℝ), (∀ i, N ≤ i → β i = 0) →
      ∑ i ∈ range N, C (β i) * bsplinePoly t j i k = 0 →
        ∀ i, k + 1 ≤ i + j → i ≤ k → β i = 0 := by
  intro j hj
  induction j, hj using Nat.le_induction with
  | base =>
    intro N β hβ h i hi1 hi2
    have hik : i = k := by omega
    subst hik
    by_cases hkN : i < N
    · have hs : ∑ l ∈ range N, C (β l) * bsplinePoly t 1 l i = C (β i) := by
        rw [sum_eq_single i (fun l _ hl => by simp [bsplinePoly, hl])
          (fun h' => absurd (mem_range.2 hkN) h')]
        simp [bsplinePoly]
      rw [hs, C_eq_zero] at h
      exact h
    · exact hβ i (by omega)
  | succ j hj ih =>
    intro N β hβ h i hi1 hi2
    -- the derivative's coefficients vanish on the span
    set γ : ℕ → ℝ := fun l => (β l - if l = 0 then 0 else β (l - 1)) * (t (l + j) - t l)⁻¹
      with hγ
    have hd := derivative_sum_bsplinePoly ht hk j hj N β (hβ N le_rfl)
    rw [h, derivative_zero] at hd
    have hj0 : (C (j : ℝ)) ≠ 0 := by
      rw [Ne, C_eq_zero, Nat.cast_eq_zero]; omega
    have hsum : ∑ l ∈ range (N + 1), C (γ l) * bsplinePoly t j l k = 0 := by
      have := hd.symm
      rwa [mul_eq_zero, or_iff_right hj0] at this
    have hγ0 := ih (N + 1) γ (fun l hl => by
      simp only [hγ]
      rw [hβ l (by omega), if_neg (by omega), hβ (l - 1) (by omega), sub_self, zero_mul]) hsum
    have hrel : ∀ l, k + 1 ≤ l + j → l ≤ k → β l = if l = 0 then 0 else β (l - 1) := by
      intro l hl1 hl2
      have hpos : 0 < t (l + j) - t l := by
        have h1 : t l ≤ t k := ht hl2
        have h2 : t (k + 1) ≤ t (l + j) := ht hl1
        linarith
      have := hγ0 l hl1 hl2
      simp only [hγ] at this
      rcases mul_eq_zero.1 this with h' | h'
      · linarith
      · exact absurd h' (inv_ne_zero hpos.ne')
    by_cases hkj : k + 1 ≤ j
    · -- near the start: the first coefficient vanishes, and the rest follow
      have h0 : β 0 = 0 := by have := hrel 0 (by omega) (by omega); simpa using this
      have hall : ∀ l, l ≤ k → β l = 0 := by
        intro l
        induction l with
        | zero => intro _; exact h0
        | succ l ihl =>
          intro hl
          rw [hrel (l + 1) (by omega) hl, if_neg (by omega), Nat.add_sub_cancel]
          exact ihl (by omega)
      exact hall i hi2
    · -- the active coefficients agree, and the active pieces sum to one
      push Not at hkj
      have hjk : j ≤ k := by omega
      have hconst : ∀ l, k - j ≤ l → l ≤ k → β l = β (k - j) := by
        intro l hl1 hl2
        obtain ⟨d, rfl⟩ : ∃ d, l = k - j + d := ⟨l - (k - j), by omega⟩
        induction d with
        | zero => rfl
        | succ d ihd =>
          rw [hrel (k - j + (d + 1)) (by omega) hl2, if_neg (by omega),
            show k - j + (d + 1) - 1 = k - j + d by omega]
          exact ihd (by omega) (by omega)
      -- the combination is `β_{k−j}` times the active pieces
      set M := max N (k + 1)
      have hext : ∑ l ∈ range N, C (β l) * bsplinePoly t (j + 1) l k =
          ∑ l ∈ range M, C (β l) * bsplinePoly t (j + 1) l k := by
        refine sum_subset (range_mono (le_max_left _ _)) fun l hl hlN => ?_
        rw [hβ l (by simpa using hlN), C_0, zero_mul]
      have hsplit : ∑ l ∈ range M, C (β l) * bsplinePoly t (j + 1) l k =
          ∑ l ∈ Finset.Ico (k - j) (k + 1), C (β l) * bsplinePoly t (j + 1) l k := by
        refine (sum_subset (fun l hl => mem_range.2 ?_) fun l _ hl => ?_).symm
        · have := (Finset.mem_Ico.1 hl).2; omega
        · rw [bsplinePoly_eq_zero_of_inactive ht hk fun h' => hl (Finset.mem_Ico.2 ⟨by omega,
            by omega⟩), mul_zero]
      have hfac : ∑ l ∈ Finset.Ico (k - j) (k + 1), C (β l) * bsplinePoly t (j + 1) l k =
          C (β (k - j)) := by
        rw [sum_congr rfl fun l hl => by
          rw [hconst l (Finset.mem_Ico.1 hl).1 (by have := (Finset.mem_Ico.1 hl).2; omega)],
          ← mul_sum, sum_bsplinePoly_active ht hk hjk, mul_one]
      rw [hext, hsplit, hfac, C_eq_zero] at h
      rw [hconst i (by omega) hi2]
      exact h

/-- **The witness.** On the clamped cubic knots `0, 0, 0, 0, ½, 1, 1, 1, 1`, the span `[0, ½)` is
nonempty and the four B-splines active there are the first four: a combination vanishing on it has
those four coefficients zero. -/
theorem local_independence_witness (β : ℕ → ℝ) (hβ : ∀ i, 5 ≤ i → β i = 0)
    (h : ∑ i ∈ range 5, C (β i) * bsplinePoly cubicKnots 4 i 3 = 0) :
    β 0 = 0 ∧ β 1 = 0 ∧ β 2 = 0 ∧ β 3 = 0 := by
  have hk : cubicKnots 3 < cubicKnots (3 + 1) := by norm_num [cubicKnots]
  have hl := local_independence clampedKnots_cubicKnots.mono hk 4 (by norm_num) 5 β hβ h
  exact ⟨hl 0 (by norm_num) (by norm_num), hl 1 (by norm_num) (by norm_num),
    hl 2 (by norm_num) (by norm_num), hl 3 (by norm_num) (by norm_num)⟩

end Spline
