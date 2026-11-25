import Enthymemata.Spline.ZeroCount

/-!
# The kind of an inflection at a break (S91, B4.1)

Statement S91 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`. At a point
`b` of a twice continuously differentiable cubic spline where `f″(b) = 0`:

* `inflection_kind_at_break`: with the two one-sided third derivatives of one sign, `|f′|` has a
  local maximum at `b` when `f′(b)·f‴(b) < 0` and a local minimum when `f′(b)·f‴(b) > 0`;
* `no_inflection_at_break`: with them of opposite signs, `f″` keeps one sign on both sides of `b`,
  so `b` is no inflection, which is S53e at a break.

Near `b`, on either side, `f′` is the derivative of a cubic piece whose second derivative vanishes
at `b`, so `f′(x) = f′(b) + f‴(b±)(x − b)²/2` and `f″(x) = f‴(b±)(x − b)`.
-/

open Set Filter Topology Polynomial

namespace Spline.PiecewisePoly

/-- Taylor's formula for a polynomial of degree at most 2. -/
theorem eval_quadratic {Q : ℝ[X]} (hQ : Q.natDegree ≤ 2) (x b : ℝ) :
    Q.eval x = Q.eval b + (derivative Q).eval b * (x - b) +
      (derivative (derivative Q)).eval b / 2 * (x - b) ^ 2 := by
  rw [Q.as_sum_range' 3 (by omega)]
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, ← C_mul_X_pow_eq_monomial,
    derivative_add, derivative_C_mul_X_pow, eval_add, eval_mul, eval_C, eval_pow, eval_X]
  push_cast
  ring

/-- Taylor's formula for a polynomial of degree at most 1. -/
theorem eval_linear {P : ℝ[X]} (hP : P.natDegree ≤ 1) (x b : ℝ) :
    P.eval x = P.eval b + (derivative P).eval b * (x - b) := by
  rw [P.as_sum_range' 2 (by omega)]
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, ← C_mul_X_pow_eq_monomial,
    derivative_add, derivative_C_mul_X_pow, eval_add, eval_mul, eval_C, eval_pow, eval_X]
  push_cast
  ring

variable (f : PiecewisePoly)

/-- Near a point, the piece in force: the left piece before it, the piece at it from it on. -/
theorem piece_near (b : ℝ) : ∃ b' > b, ∀ x ∈ Ioo (f.leftStart b) b',
    f.piece x = if x < b then f.leftPiece b else f.piece b := by
  obtain ⟨b', hbb', hgap'⟩ := f.exists_gap_right b
  refine ⟨b', hbb', fun x hx => ?_⟩
  split_ifs with hxb
  · exact (f.piece_eq_of_gaps (f.leftStart_lt b) (f.leftStart_gap b) hxb fun c hc =>
      ((f.leftStart_gap b) c hc).imp (fun h => h.trans hx.1.le) id).symm
  · exact f.piece_eq b x (not_lt.1 hxb) fun c hc => (hgap' c hc).imp id fun h => hx.2.trans_le h

theorem iterate_two_eval (P : ℝ[X]) (b : ℝ) :
    (derivative^[2] P).eval b = (derivative (derivative P)).eval b := by
  simp only [Function.iterate_succ_apply', Function.iterate_zero_apply]

theorem iterate_three_eval (P : ℝ[X]) (b : ℝ) :
    (derivative^[3] P).eval b = (derivative (derivative (derivative P))).eval b := by
  simp only [Function.iterate_succ_apply', Function.iterate_zero_apply]

/-- Near `b`, `f′ − f′(b)` is `f‴(b±)(x − b)²/2` on either side. -/
theorem deriv_near (hdeg : f.DegreeLE 3) (h2 : f.AgreeOrder 2) (b : ℝ)
    (hf2 : (derivative^[2] (f.piece b)).eval b = 0) : ∃ b' > b, ∀ x ∈ Ioo (f.leftStart b) b',
    f.derivCurve.eval x - f.derivCurve.eval b = (if x < b then
      (derivative^[3] (f.leftPiece b)).eval b else (derivative^[3] (f.piece b)).eval b) / 2 *
      (x - b) ^ 2 := by
  obtain ⟨b', hbb', hp⟩ := f.piece_near b
  have hag : ∀ j ≤ 2, (derivative^[j] (f.leftPiece b)).eval b =
      (derivative^[j] (f.piece b)).eval b := fun j hj =>
    h2 _ b (f.leftStart_lt b) (f.leftStart_gap b) j hj
  have h1 : (derivative (f.leftPiece b)).eval b = (derivative (f.piece b)).eval b := by
    simpa using hag 1 (by norm_num)
  have h2' : (derivative (derivative (f.leftPiece b))).eval b = 0 := by
    rw [← iterate_two_eval, hag 2 le_rfl, hf2]
  have hR2 : (derivative (derivative (f.piece b))).eval b = 0 := by rw [← iterate_two_eval, hf2]
  refine ⟨b', hbb', fun x hx => ?_⟩
  change (derivative (f.piece x)).eval x - (derivative (f.piece b)).eval b = _
  rw [hp x hx]
  split_ifs with hxb
  · rw [eval_quadratic ((natDegree_derivative_le _).trans
      (by have := hdeg (f.leftStart b); unfold leftPiece; omega)) x b, h1, h2',
      iterate_three_eval]
    ring
  · rw [eval_quadratic ((natDegree_derivative_le _).trans (by have := hdeg b; omega)) x b, hR2,
      iterate_three_eval]
    ring

/-- **S91, the kind.** On a twice continuously differentiable cubic spline, at a point `b` where
`f″(b) = 0` and the one-sided third derivatives share their sign, `|f′|` has a local maximum when
`f′(b)·f‴(b) < 0` and a local minimum when `f′(b)·f‴(b) > 0`. -/
theorem inflection_kind_at_break (hdeg : f.DegreeLE 3) (h2 : f.AgreeOrder 2) (b : ℝ)
    (hf2 : (derivative^[2] (f.piece b)).eval b = 0)
    (hsame : 0 < (derivative^[3] (f.leftPiece b)).eval b * (derivative^[3] (f.piece b)).eval b) :
    (f.derivCurve.eval b * (derivative^[3] (f.piece b)).eval b < 0 →
        IsLocalMax (fun x => |f.derivCurve.eval x|) b) ∧
      (0 < f.derivCurve.eval b * (derivative^[3] (f.piece b)).eval b →
        IsLocalMin (fun x => |f.derivCurve.eval x|) b) := by
  obtain ⟨b', hbb', hd⟩ := f.deriv_near hdeg h2 b hf2
  set d1 := f.derivCurve.eval b
  set l3 := (derivative^[3] (f.leftPiece b)).eval b
  set r3 := (derivative^[3] (f.piece b)).eval b
  -- near `b`, `f′ − f′(b)` has the sign of `r3`
  have hnear : ∀ᶠ x in 𝓝 b, 0 ≤ (f.derivCurve.eval x - d1) * r3 := by
    filter_upwards [Ioo_mem_nhds (f.leftStart_lt b) hbb'] with x hx
    rw [hd x hx]
    split_ifs
    · nlinarith [mul_nonneg hsame.le (sq_nonneg (x - b))]
    · nlinarith [mul_nonneg (sq_nonneg r3) (sq_nonneg (x - b))]
  have hcont : Continuous f.derivCurve.eval :=
    f.derivCurve.continuous_eval ((f.agreeOrder_derivCurve h2).mono (Nat.zero_le 1))
  constructor
  · intro hmax
    have hd1 : d1 ≠ 0 := fun h => by rw [h, zero_mul] at hmax; exact lt_irrefl _ hmax
    have hpos : ∀ᶠ x in 𝓝 b, 0 < d1 * f.derivCurve.eval x :=
      ((continuous_const.mul hcont).tendsto b).eventually_const_lt (by
        change 0 < d1 * d1; exact mul_self_pos.2 hd1)
    filter_upwards [hnear, hpos] with x h1 h2
    have h3 : (f.derivCurve.eval x - d1) * d1 ≤ 0 := by
      nlinarith [mul_nonneg h1 (sq_nonneg d1)]
    have h4 : |f.derivCurve.eval x| * |d1| ≤ |d1| * |d1| := by
      rw [← abs_mul, ← abs_mul, abs_of_pos (by linarith [h2]), abs_mul_self]
      nlinarith
    exact le_of_mul_le_mul_right h4 (abs_pos.2 hd1)
  · intro hmin
    have hd1 : d1 ≠ 0 := fun h => by rw [h, zero_mul] at hmin; exact lt_irrefl _ hmin
    filter_upwards [hnear] with x h1
    have h3 : 0 ≤ (f.derivCurve.eval x - d1) * d1 := by
      nlinarith [mul_nonneg h1 (sq_nonneg d1)]
    have h4 : |d1| * |d1| ≤ |f.derivCurve.eval x| * |d1| := by
      rw [← abs_mul, ← abs_mul, abs_mul_self, abs_of_pos (by nlinarith [mul_self_pos.2 hd1])]
      nlinarith
    exact le_of_mul_le_mul_right h4 (abs_pos.2 hd1)

/-- **S91, no inflection.** With the one-sided third derivatives of opposite signs, `f″` has the
sign of `f‴(b+)` on both sides of `b`, so `b` is no inflection. -/
theorem no_inflection_at_break (hdeg : f.DegreeLE 3) (h2 : f.AgreeOrder 2) (b : ℝ)
    (hf2 : (derivative^[2] (f.piece b)).eval b = 0)
    (hopp : (derivative^[3] (f.leftPiece b)).eval b * (derivative^[3] (f.piece b)).eval b < 0) :
    ∃ δ > 0, ∀ x ∈ Ioo (b - δ) (b + δ), x ≠ b →
      0 < (derivative^[3] (f.piece b)).eval b * f.derivCurve.derivCurve.eval x := by
  obtain ⟨b', hbb', hp⟩ := f.piece_near b
  have hag2' : (derivative^[2] (f.leftPiece b)).eval b = (derivative^[2] (f.piece b)).eval b :=
    h2 _ b (f.leftStart_lt b) (f.leftStart_gap b) 2 le_rfl
  have hag2 : (derivative (derivative (f.leftPiece b))).eval b = 0 := by
    rw [← iterate_two_eval, hag2', hf2]
  have hL1 : (derivative (derivative (f.leftPiece b))).natDegree ≤ 1 := by
    have a1 := natDegree_derivative_le (derivative (f.leftPiece b))
    have a2 := natDegree_derivative_le (f.leftPiece b)
    have a3 : (f.leftPiece b).natDegree ≤ 3 := hdeg (f.leftStart b)
    omega
  have hR1 : (derivative (derivative (f.piece b))).natDegree ≤ 1 := by
    have a1 := natDegree_derivative_le (derivative (f.piece b))
    have a2 := natDegree_derivative_le (f.piece b)
    have a3 := hdeg b
    omega
  have hR2 : (derivative (derivative (f.piece b))).eval b = 0 := by rw [← iterate_two_eval, hf2]
  have hδ : 0 < min (b - f.leftStart b) (b' - b) :=
    lt_min (by linarith [f.leftStart_lt b]) (by linarith)
  refine ⟨_, hδ, fun x hx hxb => ?_⟩
  have hx' : x ∈ Ioo (f.leftStart b) b' :=
    ⟨by linarith [hx.1, min_le_left (b - f.leftStart b) (b' - b)],
      by linarith [hx.2, min_le_right (b - f.leftStart b) (b' - b)]⟩
  change 0 < _ * (derivative (derivative (f.piece x))).eval x
  rw [hp x hx']
  split_ifs with hlt
  · rw [eval_linear hL1 x b, hag2, ← iterate_three_eval]
    nlinarith
  · have hgt : b < x := lt_of_le_of_ne (not_lt.1 hlt) (Ne.symm hxb)
    have hr3 : (derivative^[3] (f.piece b)).eval b ≠ 0 := fun h => by
      rw [h, mul_zero] at hopp; exact lt_irrefl _ hopp
    rw [eval_linear hR1 x b, hR2, ← iterate_three_eval]
    nlinarith [mul_self_pos.2 hr3]

/-! ### Witnesses -/

/-- `|x|³`: the pieces `−x³` and `x³` meet at `0` with value, slope and curvature `0`, and with
third derivatives `−6` and `6`. -/
noncomputable def cubeAbs : PiecewisePoly where
  breaks := {0}
  piece x := if x < 0 then -X ^ 3 else X ^ 3
  piece_eq x y hxy h := by
    have h0 := h 0 (Finset.mem_singleton_self 0)
    by_cases hx : x < 0 <;> by_cases hy : y < 0
    · simp [hx, hy]
    · exfalso; rcases h0 with h' | h' <;> linarith
    · exfalso; linarith
    · simp [hx, hy]

theorem cubeAbs_degreeLE : cubeAbs.DegreeLE 3 := fun x => by
  simp only [cubeAbs]
  split_ifs <;> simp

theorem cubeAbs_agreeOrder : cubeAbs.AgreeOrder 2 := by
  intro x b hxb hgap j hj
  simp only [cubeAbs]
  by_cases hx : x < 0 <;> by_cases hb : b < 0
  · simp [hx, hb]
  · have hb0 : b = 0 := by
      rcases hgap 0 (Finset.mem_singleton_self 0) with h' | h' <;> linarith
    subst hb0
    rw [if_pos hx, if_neg hb]
    interval_cases j <;> simp
  · exfalso; linarith
  · simp [hx, hb]

/-- **S91's witness, opposite signs:** `|x|³` has no inflection at its break `0`, where `f″` is
positive on both sides. -/
theorem cubeAbs_no_inflection : ∃ δ > 0, ∀ x ∈ Ioo (0 - δ) (0 + δ), x ≠ 0 →
    0 < (derivative^[3] (cubeAbs.piece 0)).eval 0 * cubeAbs.derivCurve.derivCurve.eval x := by
  refine cubeAbs.no_inflection_at_break cubeAbs_degreeLE cubeAbs_agreeOrder 0 ?_ ?_
  · simp [cubeAbs]
  · have hl : cubeAbs.leftPiece 0 = -X ^ 3 := by
      change cubeAbs.piece (cubeAbs.leftStart 0) = _
      exact if_pos (cubeAbs.leftStart_lt 0)
    rw [hl]
    simp only [cubeAbs, lt_irrefl, if_false, iterate_three_eval]
    simp
    norm_num

/-- **S91's witness, one sign:** `x³ + x`, with `f″(0) = 0`, `f′(0) = 1` and `f‴ = 6` on both
sides, so `|f′|` has a local minimum at its flattest point `0`. -/
theorem cubePlus_flattest :
    IsLocalMin (fun x => |(ofPoly (X ^ 3 + X)).derivCurve.eval x|) 0 := by
  have hdeg : (ofPoly (X ^ 3 + X)).DegreeLE 3 := fun _ => by
    change (X ^ 3 + X : ℝ[X]).natDegree ≤ 3
    compute_degree!
  have h2 : (ofPoly (X ^ 3 + X)).AgreeOrder 2 := fun _ _ _ _ _ _ => rfl
  have h3 : (derivative^[3] (X ^ 3 + X : ℝ[X])).eval 0 = 6 := by
    rw [iterate_three_eval]; simp; norm_num
  refine ((ofPoly (X ^ 3 + X)).inflection_kind_at_break hdeg h2 0 ?_ ?_).2 ?_
  · change (derivative^[2] (X ^ 3 + X : ℝ[X])).eval 0 = 0
    rw [iterate_two_eval]; simp
  · change 0 < (derivative^[3] (X ^ 3 + X : ℝ[X])).eval 0 *
      (derivative^[3] (X ^ 3 + X : ℝ[X])).eval 0
    rw [h3]; norm_num
  · change 0 < (derivative (X ^ 3 + X : ℝ[X])).eval 0 * (derivative^[3] (X ^ 3 + X : ℝ[X])).eval 0
    rw [h3]; simp

/-- **S91's witness, one sign, the other branch:** `x³ − x`, with `f″(0) = 0`, `f′(0) = −1` and
`f‴ = 6` on both sides, so `f′(0)·f‴(0) = −6 < 0` and `|f′|` has a local maximum at its steepest
point `0`. -/
theorem cubeMinus_steepest :
    IsLocalMax (fun x => |(ofPoly (X ^ 3 - X)).derivCurve.eval x|) 0 := by
  have hdeg : (ofPoly (X ^ 3 - X)).DegreeLE 3 := fun _ => by
    change (X ^ 3 - X : ℝ[X]).natDegree ≤ 3
    compute_degree!
  have h2 : (ofPoly (X ^ 3 - X)).AgreeOrder 2 := fun _ _ _ _ _ _ => rfl
  have h3 : (derivative^[3] (X ^ 3 - X : ℝ[X])).eval 0 = 6 := by
    rw [iterate_three_eval]; simp; norm_num
  refine ((ofPoly (X ^ 3 - X)).inflection_kind_at_break hdeg h2 0 ?_ ?_).1 ?_
  · change (derivative^[2] (X ^ 3 - X : ℝ[X])).eval 0 = 0
    rw [iterate_two_eval]; simp
  · change 0 < (derivative^[3] (X ^ 3 - X : ℝ[X])).eval 0 *
      (derivative^[3] (X ^ 3 - X : ℝ[X])).eval 0
    rw [h3]; norm_num
  · change (derivative (X ^ 3 - X : ℝ[X])).eval 0 * (derivative^[3] (X ^ 3 - X : ℝ[X])).eval 0 < 0
    rw [h3]; simp

end Spline.PiecewisePoly
