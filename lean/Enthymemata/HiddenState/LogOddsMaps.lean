import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# The two-state chain's log-odds maps contract by τ = tanh(Δ/4) (S23)

A hidden state `X_t ∈ {0, 1}` with transition probabilities `p_ij`, beliefs carried as log-odds.
Both the prediction map `f` and the backward map `h` are instances of one map
`mob A B C D ℓ = log((A + B·e^ℓ)/(C + D·e^ℓ))` with positive coefficients:
`f = mob p01 p11 p00 p10` (`predict`) and `h = mob p10 p11 p00 p01` (`backward`).

* `hasDerivAt_mob`: `mob′(ℓ) = (BC − AD)·e^ℓ/((A + Be^ℓ)(C + De^ℓ))`.
* `abs_deriv_mob_le` and `abs_mob_sub_le`: `|mob′| ≤ τ` and `|mob a − mob b| ≤ τ·|a − b|`, with
  `τ = |√(BC) − √(AD)|/(√(BC) + √(AD))` (`rate`). The key step is the identity
  `(A + Bu)(C + Du) − (√(BC) + √(AD))²·u = (√(AC) − √(BD)·u)²` (`sq_add_mul_eq`).
* `abs_deriv_mob_at_critical`: `|mob′|` equals `τ` at `ℓ* = log(√(AC)/√(BD))`, so `τ` is the exact
  Lipschitz constant.
* `mob_mem_range` and `abs_mob_sub_le_diam`: `mob` takes values between `log(A/C)` and `log(B/D)`,
  strictly when `BC ≠ AD`, an interval of length `Δ = |log(BC/(AD))|` (`diam`). At `BC = AD` the
  map is constant and `Δ = τ = 0`.
* `rate_eq_tanh`: `τ = tanh(Δ/4)`, and `rate_lt_one`: `τ < 1`.
* The chain (`A + C = 1`, `B + D = 1`). `abs_secondEigenvalue_le_rate`: `|λ₂| ≤ τ`, with
  equality exactly when `p00 = p11` or `λ₂ = 0`. `deriv_mob_stationary`: at the stationary
  log-odds `log(A/D)`, `mob′ = λ₂`.
* The same statements for `predict` and `backward` in the brief's parameters `p00`, `p11`.
-/

open Real Set

namespace HiddenState

/-- The log-odds Möbius map `ℓ ↦ log((A + B·e^ℓ)/(C + D·e^ℓ))`. -/
noncomputable def mob (A B C D : ℝ) (ℓ : ℝ) : ℝ :=
  log ((A + B * exp ℓ) / (C + D * exp ℓ))

/-- Its contraction rate `τ = |√(BC) − √(AD)|/(√(BC) + √(AD))`. -/
noncomputable def rate (A B C D : ℝ) : ℝ :=
  |√(B * C) - √(A * D)| / (√(B * C) + √(A * D))

/-- The length of its range, `Δ = |log(BC/(AD))|`. -/
noncomputable def diam (A B C D : ℝ) : ℝ :=
  |log (B * C / (A * D))|

/-- The critical point `ℓ* = log(√(AC)/√(BD))`. -/
noncomputable def critical (A B C D : ℝ) : ℝ :=
  log (√(A * C) / √(B * D))

variable {A B C D : ℝ}

theorem hasDerivAt_mob (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) (ℓ : ℝ) :
    HasDerivAt (mob A B C D)
      ((B * C - A * D) * exp ℓ / ((A + B * exp ℓ) * (C + D * exp ℓ))) ℓ := by
  have hN : 0 < A + B * exp ℓ := by positivity
  have hM : 0 < C + D * exp ℓ := by positivity
  have h1 : HasDerivAt (fun x => A + B * exp x) (B * exp ℓ) ℓ := by
    simpa using ((hasDerivAt_exp ℓ).const_mul B).const_add A
  have h2 : HasDerivAt (fun x => C + D * exp x) (D * exp ℓ) ℓ := by
    simpa using ((hasDerivAt_exp ℓ).const_mul D).const_add C
  have hq := (h1.div h2 hM.ne').log (div_pos hN hM).ne'
  refine hq.congr_deriv ?_
  simp only [Pi.div_apply]
  field_simp
  ring

/-- The AM–GM identity behind the rate:
`(A + Bu)(C + Du) − (√(BC) + √(AD))²·u = (√(AC) − √(BD)·u)²`. -/
theorem sq_add_mul_eq (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) (u : ℝ) :
    (A + B * u) * (C + D * u) - (√(B * C) + √(A * D)) ^ 2 * u =
      (√(A * C) - √(B * D) * u) ^ 2 := by
  have hs := Real.sq_sqrt (show 0 ≤ B * C by positivity)
  have ht := Real.sq_sqrt (show 0 ≤ A * D by positivity)
  have hp := Real.sq_sqrt (show 0 ≤ A * C by positivity)
  have hr := Real.sq_sqrt (show 0 ≤ B * D by positivity)
  have hst : √(B * C) * √(A * D) = √(A * C) * √(B * D) := by
    rw [← Real.sqrt_mul (by positivity), ← Real.sqrt_mul (by positivity)]
    congr 1
    ring
  linear_combination (-u) * hs + (-u) * ht + (-2 * u) * hst + (-1) * hp + (-u ^ 2) * hr

theorem sq_add_mul_le (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) (u : ℝ) :
    (√(B * C) + √(A * D)) ^ 2 * u ≤ (A + B * u) * (C + D * u) := by
  have h := sq_add_mul_eq hA hB hC hD u
  nlinarith [sq_nonneg (√(A * C) - √(B * D) * u)]

theorem rate_nonneg (hB : 0 < B) (hC : 0 < C) : 0 ≤ rate A B C D := by
  unfold rate
  have : 0 < √(B * C) := Real.sqrt_pos.2 (by positivity)
  positivity

/-- **S23, the derivative bound.** `|mob′(ℓ)| ≤ τ`. -/
theorem abs_deriv_mob_le (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) (ℓ : ℝ) :
    |(B * C - A * D) * exp ℓ / ((A + B * exp ℓ) * (C + D * exp ℓ))| ≤ rate A B C D := by
  have hkey := sq_add_mul_le hA hB hC hD (exp ℓ)
  have hs : √(B * C) ^ 2 = B * C := Real.sq_sqrt (by positivity)
  have ht : √(A * D) ^ 2 = A * D := Real.sq_sqrt (by positivity)
  have hs0 : 0 < √(B * C) := Real.sqrt_pos.2 (by positivity)
  have ht0 : 0 ≤ √(A * D) := Real.sqrt_nonneg _
  set s := √(B * C)
  set t := √(A * D)
  have hu := exp_pos ℓ
  have hN : 0 < (A + B * exp ℓ) * (C + D * exp ℓ) := by positivity
  have hdiff : B * C - A * D = (s - t) * (s + t) := by rw [← hs, ← ht]; ring
  unfold rate
  rw [abs_div, abs_of_pos hN, hdiff, abs_mul, abs_mul, abs_of_pos (by positivity : 0 < s + t),
    abs_of_pos hu, div_le_div_iff₀ hN (by positivity)]
  have h0 := abs_nonneg (s - t)
  nlinarith [mul_le_mul_of_nonneg_left hkey h0]

/-- **S23, the contraction.** `|mob a − mob b| ≤ τ·|a − b|`. -/
theorem abs_mob_sub_le (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) (a b : ℝ) :
    |mob A B C D a - mob A B C D b| ≤ rate A B C D * |a - b| := by
  have h := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (s := univ)
    (fun x _ => (hasDerivAt_mob hA hB hC hD x).hasDerivWithinAt)
    (fun x _ => by rw [Real.norm_eq_abs]; exact abs_deriv_mob_le hA hB hC hD x)
    convex_univ (mem_univ b) (mem_univ a)
  simpa [Real.norm_eq_abs] using h

theorem critical_eq_half_log (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) :
    critical A B C D = log (A * C / (B * D)) / 2 := by
  unfold critical
  rw [← Real.sqrt_div (by positivity), Real.log_sqrt (by positivity)]

/-- **S23, exactness.** `|mob′(ℓ*)| = τ`. -/
theorem abs_deriv_mob_at_critical (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) :
    |(B * C - A * D) * exp (critical A B C D) /
        ((A + B * exp (critical A B C D)) * (C + D * exp (critical A B C D)))| =
      rate A B C D := by
  have hp0 : 0 < √(A * C) := Real.sqrt_pos.2 (by positivity)
  have hr0 : 0 < √(B * D) := Real.sqrt_pos.2 (by positivity)
  have hu : exp (critical A B C D) = √(A * C) / √(B * D) := by
    unfold critical
    exact exp_log (div_pos hp0 hr0)
  rw [hu]
  have hu0 : 0 < √(A * C) / √(B * D) := div_pos hp0 hr0
  have hid := sq_add_mul_eq hA hB hC hD (√(A * C) / √(B * D))
  have hcancel : √(B * D) * (√(A * C) / √(B * D)) = √(A * C) := by field_simp
  rw [hcancel, sub_self] at hid
  have hs : √(B * C) ^ 2 = B * C := Real.sq_sqrt (by positivity)
  have ht : √(A * D) ^ 2 = A * D := Real.sq_sqrt (by positivity)
  have hs0 : 0 < √(B * C) := Real.sqrt_pos.2 (by positivity)
  have ht0 : 0 ≤ √(A * D) := Real.sqrt_nonneg _
  set u := √(A * C) / √(B * D)
  set s := √(B * C)
  set t := √(A * D)
  have hpos : 0 < s + t := by positivity
  have heq : (A + B * u) * (C + D * u) = (s + t) ^ 2 * u := by linarith [hid]
  have hdiff : B * C - A * D = (s - t) * (s + t) := by rw [← hs, ← ht]; ring
  have hfrac : (s - t) * (s + t) * u / ((s + t) ^ 2 * u) = (s - t) / (s + t) := by
    field_simp
  unfold rate
  rw [heq, hdiff, hfrac, abs_div, abs_of_pos hpos]

theorem div_sub_div_left (hC : 0 < C) (hD : 0 < D) {u : ℝ} (hu : 0 < u) (A B : ℝ) :
    (A + B * u) / (C + D * u) - A / C = u * (B * C - A * D) / (C * (C + D * u)) := by
  have : 0 < C + D * u := by positivity
  field_simp
  ring

theorem div_sub_div_right (hC : 0 < C) (hD : 0 < D) {u : ℝ} (hu : 0 < u) (A B : ℝ) :
    B / D - (A + B * u) / (C + D * u) = (B * C - A * D) / (D * (C + D * u)) := by
  have : 0 < C + D * u := by positivity
  field_simp
  ring

/-- **S23, the range.** For `BC ≠ AD`, `mob ℓ` lies strictly between `log(A/C)` and `log(B/D)`. -/
theorem mob_mem_range (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D)
    (hne : B * C ≠ A * D) (ℓ : ℝ) :
    min (log (A / C)) (log (B / D)) < mob A B C D ℓ ∧
      mob A B C D ℓ < max (log (A / C)) (log (B / D)) := by
  have hu := exp_pos ℓ
  have hM : 0 < C + D * exp ℓ := by positivity
  have h1 := div_sub_div_left hC hD hu A B
  have h2 := div_sub_div_right hC hD hu A B
  have hq : 0 < (A + B * exp ℓ) / (C + D * exp ℓ) := by positivity
  unfold mob
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · have ha : (A + B * exp ℓ) / (C + D * exp ℓ) < A / C := by
      have : exp ℓ * (B * C - A * D) / (C * (C + D * exp ℓ)) < 0 :=
        div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg hu (by linarith)) (by positivity)
      linarith
    have hb : B / D < (A + B * exp ℓ) / (C + D * exp ℓ) := by
      have : (B * C - A * D) / (D * (C + D * exp ℓ)) < 0 :=
        div_neg_of_neg_of_pos (by linarith) (by positivity)
      linarith
    have hla := log_lt_log hq ha
    have hlb := log_lt_log (by positivity) hb
    exact ⟨(min_le_right _ _).trans_lt hlb, hla.trans_le (le_max_left _ _)⟩
  · have ha : A / C < (A + B * exp ℓ) / (C + D * exp ℓ) := by
      have : 0 < exp ℓ * (B * C - A * D) / (C * (C + D * exp ℓ)) :=
        div_pos (mul_pos hu (by linarith)) (by positivity)
      linarith
    have hb : (A + B * exp ℓ) / (C + D * exp ℓ) < B / D := by
      have : 0 < (B * C - A * D) / (D * (C + D * exp ℓ)) := div_pos (by linarith) (by positivity)
      linarith
    have hla := log_lt_log (by positivity) ha
    have hlb := log_lt_log hq hb
    exact ⟨(min_le_left _ _).trans_lt hla, hlb.trans_le (le_max_right _ _)⟩

theorem abs_log_div_sub_log_div (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) :
    |log (B / D) - log (A / C)| = diam A B C D := by
  unfold diam
  rw [← log_div (by positivity) (by positivity)]
  congr 2
  field_simp

/-- At `BC = AD` the map is constant. -/
theorem mob_eq_of_eq (hC : 0 < C) (hD : 0 < D) (heq : B * C = A * D) (ℓ : ℝ) :
    mob A B C D ℓ = log (A / C) := by
  unfold mob
  congr 1
  have := div_sub_div_left hC hD (exp_pos ℓ) A B
  rw [heq, sub_self, mul_zero, zero_div, sub_eq_zero] at this
  exact this

theorem rate_eq_zero_of_eq (heq : B * C = A * D) : rate A B C D = 0 := by
  unfold rate
  rw [heq, sub_self, abs_zero, zero_div]

theorem diam_eq_zero_of_eq (hA : 0 < A) (hD : 0 < D) (heq : B * C = A * D) : diam A B C D = 0 := by
  unfold diam
  rw [heq, div_self (by positivity), log_one, abs_zero]

/-- **S23, the range length.** Any two values of `mob` differ by at most `Δ`. -/
theorem abs_mob_sub_le_diam (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) (a b : ℝ) :
    |mob A B C D a - mob A B C D b| ≤ diam A B C D := by
  by_cases hne : B * C = A * D
  · rw [mob_eq_of_eq hC hD hne, mob_eq_of_eq hC hD hne, sub_self, abs_zero]
    exact abs_nonneg _
  · have ha := mob_mem_range hA hB hC hD hne a
    have hb := mob_mem_range hA hB hC hD hne b
    rw [← abs_log_div_sub_log_div hA hB hC hD, abs_le]
    set L1 := log (A / C)
    set L2 := log (B / D)
    have hw : max L1 L2 - min L1 L2 = |L2 - L1| := by
      rcases le_total L1 L2 with h | h
      · rw [max_eq_right h, min_eq_left h, abs_of_nonneg (sub_nonneg.2 h)]
      · rw [max_eq_left h, min_eq_right h, abs_of_nonpos (sub_nonpos.2 h)]
        ring
    constructor <;> linarith [ha.1, ha.2, hb.1, hb.2, hw]

/-- `tanh y = (e^{2y} − 1)/(e^{2y} + 1)`. -/
theorem tanh_eq_exp_two (y : ℝ) : tanh y = (exp (2 * y) - 1) / (exp (2 * y) + 1) := by
  rw [tanh_eq_sinh_div_cosh, sinh_eq, cosh_eq]
  have he : exp (2 * y) = exp y * exp y := by rw [← exp_add]; ring_nf
  have hy := exp_pos y
  rw [he, exp_neg]
  field_simp

/-- **S23.** `τ = tanh(Δ/4)`. -/
theorem rate_eq_tanh (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) :
    rate A B C D = tanh (diam A B C D / 4) := by
  have hs0 : 0 < √(B * C) := Real.sqrt_pos.2 (by positivity)
  have ht0 : 0 < √(A * D) := Real.sqrt_pos.2 (by positivity)
  have hs : √(B * C) ^ 2 = B * C := Real.sq_sqrt (by positivity)
  have ht : √(A * D) ^ 2 = A * D := Real.sq_sqrt (by positivity)
  unfold rate diam
  set s := √(B * C)
  set t := √(A * D)
  have hdiam : |log (B * C / (A * D))| / 4 = |log (s / t)| / 2 := by
    rw [← hs, ← ht, ← div_pow, log_pow, abs_mul, Nat.cast_ofNat, abs_two]
    ring
  rw [hdiam, tanh_eq_exp_two, show 2 * (|log (s / t)| / 2) = |log (s / t)| by ring]
  rcases le_total t s with hle | hle
  · rw [abs_of_nonneg (log_nonneg ((one_le_div ht0).2 hle)), exp_log (div_pos hs0 ht0),
      abs_of_nonneg (by linarith : 0 ≤ s - t)]
    field_simp
  · rw [abs_of_nonpos (log_nonpos (div_pos hs0 ht0).le ((div_le_one ht0).2 hle)), ← log_inv,
      inv_div, exp_log (div_pos ht0 hs0), abs_of_nonpos (by linarith : s - t ≤ 0)]
    field_simp
    ring

/-- **S23.** `τ < 1`. -/
theorem rate_lt_one (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) : rate A B C D < 1 := by
  unfold rate
  have hs0 : 0 < √(B * C) := Real.sqrt_pos.2 (by positivity)
  have ht0 : 0 < √(A * D) := Real.sqrt_pos.2 (by positivity)
  rw [div_lt_one (by positivity), abs_lt]
  constructor <;> linarith

/-! ### The chain: `A + C = 1` and `B + D = 1` -/

/-- Cauchy–Schwarz for the chain:
`(√B√C + √A√D)² + (√B√A − √D√C)² = (B + D)(A + C)`. -/
theorem cauchySchwarz_identity (hA : 0 ≤ A) (hB : 0 ≤ B) (hC : 0 ≤ C) (hD : 0 ≤ D) :
    (√B * √C + √A * √D) ^ 2 + (√B * √A - √D * √C) ^ 2 = (B + D) * (A + C) := by
  have hA' := Real.sq_sqrt hA
  have hB' := Real.sq_sqrt hB
  have hC' := Real.sq_sqrt hC
  have hD' := Real.sq_sqrt hD
  linear_combination (√C ^ 2 + √A ^ 2) * hB' + (√D ^ 2 + B) * hA' + (B + D) * hC' +
    (A + √C ^ 2) * hD'

/-- **S23, the chain's own rate.** With `p01 = A`, `p00 = C`, `p11 = B`, `p10 = D`, the second
eigenvalue `λ₂ = BC − AD` satisfies `|λ₂| ≤ τ`. -/
theorem abs_secondEigenvalue_le_rate (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D)
    (hAC : A + C = 1) (hBD : B + D = 1) : |B * C - A * D| ≤ rate A B C D := by
  have hid := cauchySchwarz_identity hA.le hB.le hC.le hD.le
  rw [hBD, hAC, ← Real.sqrt_mul hB.le, ← Real.sqrt_mul hA.le] at hid
  have hs0 : 0 < √(B * C) := Real.sqrt_pos.2 (by positivity)
  have ht0 : 0 < √(A * D) := Real.sqrt_pos.2 (by positivity)
  have hs : √(B * C) ^ 2 = B * C := Real.sq_sqrt (by positivity)
  have ht : √(A * D) ^ 2 = A * D := Real.sq_sqrt (by positivity)
  set s := √(B * C)
  set t := √(A * D)
  have hcs : (s + t) ^ 2 ≤ 1 := by nlinarith [sq_nonneg (√B * √A - √D * √C)]
  have hdiff : B * C - A * D = (s - t) * (s + t) := by rw [← hs, ← ht]; ring
  unfold rate
  rw [hdiff, abs_mul, abs_of_pos (by positivity : 0 < s + t), le_div_iff₀ (by positivity)]
  have h0 := abs_nonneg (s - t)
  nlinarith [mul_le_mul_of_nonneg_left hcs h0]

/-- **S23, equality.** `|λ₂| = τ` exactly when `p00 = p11` or `λ₂ = 0`. -/
theorem abs_secondEigenvalue_eq_rate_iff (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D)
    (hAC : A + C = 1) (hBD : B + D = 1) :
    |B * C - A * D| = rate A B C D ↔ C = B ∨ B * C - A * D = 0 := by
  have hA' := Real.sq_sqrt hA.le
  have hB' := Real.sq_sqrt hB.le
  have hC' := Real.sq_sqrt hC.le
  have hD' := Real.sq_sqrt hD.le
  have hid := cauchySchwarz_identity hA.le hB.le hC.le hD.le
  rw [hBD, hAC, ← Real.sqrt_mul hB.le, ← Real.sqrt_mul hA.le] at hid
  have hs0 : 0 < √(B * C) := Real.sqrt_pos.2 (by positivity)
  have ht0 : 0 < √(A * D) := Real.sqrt_pos.2 (by positivity)
  have hs : √(B * C) ^ 2 = B * C := Real.sq_sqrt (by positivity)
  have ht : √(A * D) ^ 2 = A * D := Real.sq_sqrt (by positivity)
  set s := √(B * C)
  set t := √(A * D)
  set Y := √B * √A - √D * √C
  have hdiff : B * C - A * D = (s - t) * (s + t) := by rw [← hs, ← ht]; ring
  have hpos : 0 < s + t := by positivity
  have hrate : rate A B C D = |s - t| / (s + t) := rfl
  rw [hrate, hdiff, abs_mul, abs_of_pos hpos, eq_div_iff hpos.ne']
  constructor
  · intro h
    by_cases hst : s - t = 0
    · right
      rw [hst, zero_mul]
    · left
      have habs : 0 < |s - t| := abs_pos.2 hst
      have h' : |s - t| * ((s + t) ^ 2 - 1) = 0 := by linear_combination h
      have h1 : (s + t) ^ 2 = 1 := by
        rcases mul_eq_zero.1 h' with h'' | h''
        · exact absurd h'' habs.ne'
        · linarith
      have hY : Y ^ 2 = 0 := by linarith [hid]
      have hY0 : √B * √A = √D * √C := sub_eq_zero.1 ((pow_eq_zero_iff two_ne_zero).1 hY)
      have h3 : B * A = D * C := by
        calc B * A = (√B * √A) ^ 2 := by rw [mul_pow, hB', hA']
          _ = (√D * √C) ^ 2 := by rw [hY0]
          _ = D * C := by rw [mul_pow, hD', hC']
      linear_combination -h3 + B * hAC - C * hBD
  · rintro (h | h)
    · have hAD : A = D := by linarith
      have hY0 : Y = 0 := by
        change √B * √A - √D * √C = 0
        rw [hAD, h, mul_comm, sub_self]
      have h1 : (s + t) ^ 2 = 1 := by rw [hY0] at hid; linarith
      linear_combination |s - t| * h1
    · have hst : s - t = 0 := by
        rcases mul_eq_zero.1 h with h' | h'
        · exact h'
        · linarith
      rw [hst, abs_zero, zero_mul, zero_mul]

/-- **S23.** At the stationary log-odds `log(A/D)` the chain forgets at its own rate:
`mob′ = λ₂`. -/
theorem deriv_mob_stationary (hA : 0 < A) (hD : 0 < D) (hAC : A + C = 1) (hBD : B + D = 1) :
    (B * C - A * D) * exp (log (A / D)) /
        ((A + B * exp (log (A / D))) * (C + D * exp (log (A / D)))) = B * C - A * D := by
  rw [exp_log (div_pos hA hD)]
  have hDA : D * (A / D) = A := by field_simp
  have h1 : A + B * (A / D) = A / D := by
    rw [show A + B * (A / D) = (D + B) * (A / D) by rw [add_mul, hDA]]
    rw [add_comm, hBD, one_mul]
  have h2 : C + D * (A / D) = 1 := by rw [hDA]; linarith
  rw [h1, h2, mul_one]
  field_simp

/-! ### The brief's parameters: `p00`, `p11` -/

/-- All four transition probabilities lie in `(0, 1)`. -/
def ChainParams (p00 p11 : ℝ) : Prop :=
  0 < p00 ∧ p00 < 1 ∧ 0 < p11 ∧ p11 < 1

/-- The prediction map `f(ℓ) = log((p01 + p11·e^ℓ)/(p00 + p10·e^ℓ))`. -/
noncomputable def predict (p00 p11 : ℝ) : ℝ → ℝ :=
  mob (1 - p00) p11 p00 (1 - p11)

/-- The backward map `h(m) = log((p10 + p11·e^m)/(p00 + p01·e^m))`. -/
noncomputable def backward (p00 p11 : ℝ) : ℝ → ℝ :=
  mob (1 - p11) p11 p00 (1 - p00)

/-- `τ` for the chain. -/
noncomputable def chainRate (p00 p11 : ℝ) : ℝ :=
  rate (1 - p00) p11 p00 (1 - p11)

/-- `Δ` for the chain. -/
noncomputable def chainDiam (p00 p11 : ℝ) : ℝ :=
  diam (1 - p00) p11 p00 (1 - p11)

variable {p00 p11 : ℝ}

theorem chainRate_eq (p00 p11 : ℝ) : chainRate p00 p11 =
    |√(p00 * p11) - √((1 - p00) * (1 - p11))| / (√(p00 * p11) + √((1 - p00) * (1 - p11))) := by
  unfold chainRate rate
  rw [mul_comm p11 p00]

theorem chainDiam_eq (p00 p11 : ℝ) :
    chainDiam p00 p11 = |log (p00 * p11 / ((1 - p00) * (1 - p11)))| := by
  unfold chainDiam diam
  rw [mul_comm p11 p00]

theorem backward_rate (p00 p11 : ℝ) : rate (1 - p11) p11 p00 (1 - p00) = chainRate p00 p11 := by
  unfold chainRate rate
  rw [mul_comm (1 - p11) (1 - p00)]

theorem backward_diam (p00 p11 : ℝ) : diam (1 - p11) p11 p00 (1 - p00) = chainDiam p00 p11 := by
  unfold chainDiam diam
  rw [mul_comm (1 - p11) (1 - p00)]

theorem ChainParams.pos (hp : ChainParams p00 p11) :
    0 < 1 - p00 ∧ 0 < p11 ∧ 0 < p00 ∧ 0 < 1 - p11 := by
  obtain ⟨h0, h0', h1, h1'⟩ := hp
  exact ⟨by linarith, h1, h0, by linarith⟩

theorem secondEigenvalue_eq (p00 p11 : ℝ) :
    p11 * p00 - (1 - p00) * (1 - p11) = p00 + p11 - 1 := by ring

theorem hasDerivAt_predict (hp : ChainParams p00 p11) (ℓ : ℝ) :
    HasDerivAt (predict p00 p11)
      ((p00 + p11 - 1) * exp ℓ / ((1 - p00 + p11 * exp ℓ) * (p00 + (1 - p11) * exp ℓ))) ℓ := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  exact (hasDerivAt_mob hA hB hC hD ℓ).congr_deriv (by rw [secondEigenvalue_eq])

theorem hasDerivAt_backward (hp : ChainParams p00 p11) (m : ℝ) :
    HasDerivAt (backward p00 p11)
      ((p00 + p11 - 1) * exp m / ((1 - p11 + p11 * exp m) * (p00 + (1 - p00) * exp m))) m := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  exact (hasDerivAt_mob hD hB hC hA m).congr_deriv (by congr 2; ring)

/-- **S23 for `f`.** `|f(a) − f(b)| ≤ τ·|a − b|`. -/
theorem abs_predict_sub_le (hp : ChainParams p00 p11) (a b : ℝ) :
    |predict p00 p11 a - predict p00 p11 b| ≤ chainRate p00 p11 * |a - b| := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  exact abs_mob_sub_le hA hB hC hD a b

/-- **S23 for `h`.** `|h(a) − h(b)| ≤ τ·|a − b|`. -/
theorem abs_backward_sub_le (hp : ChainParams p00 p11) (a b : ℝ) :
    |backward p00 p11 a - backward p00 p11 b| ≤ chainRate p00 p11 * |a - b| := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  rw [← backward_rate]
  exact abs_mob_sub_le hD hB hC hA a b

theorem abs_predict_sub_le_diam (hp : ChainParams p00 p11) (a b : ℝ) :
    |predict p00 p11 a - predict p00 p11 b| ≤ chainDiam p00 p11 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  exact abs_mob_sub_le_diam hA hB hC hD a b

theorem abs_backward_sub_le_diam (hp : ChainParams p00 p11) (a b : ℝ) :
    |backward p00 p11 a - backward p00 p11 b| ≤ chainDiam p00 p11 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  rw [← backward_diam]
  exact abs_mob_sub_le_diam hD hB hC hA a b

/-- **S23.** `f` takes values strictly between `log(p01/p00)` and `log(p11/p10)` when `λ₂ ≠ 0`. -/
theorem predict_mem_range (hp : ChainParams p00 p11) (hne : p00 + p11 - 1 ≠ 0) (ℓ : ℝ) :
    min (log ((1 - p00) / p00)) (log (p11 / (1 - p11))) < predict p00 p11 ℓ ∧
      predict p00 p11 ℓ < max (log ((1 - p00) / p00)) (log (p11 / (1 - p11))) := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  refine mob_mem_range hA hB hC hD ?_ ℓ
  intro h
  exact hne (by rw [← secondEigenvalue_eq]; linarith)

/-- **S23.** `h` takes values strictly between `log(p10/p00)` and `log(p11/p01)` when `λ₂ ≠ 0`. -/
theorem backward_mem_range (hp : ChainParams p00 p11) (hne : p00 + p11 - 1 ≠ 0) (m : ℝ) :
    min (log ((1 - p11) / p00)) (log (p11 / (1 - p00))) < backward p00 p11 m ∧
      backward p00 p11 m < max (log ((1 - p11) / p00)) (log (p11 / (1 - p00))) := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  refine mob_mem_range hD hB hC hA ?_ m
  intro h
  exact hne (by rw [← secondEigenvalue_eq]; linarith)

/-- **S23.** At `λ₂ = 0` both maps are constant and `Δ = τ = 0`. -/
theorem constant_of_secondEigenvalue_eq_zero (hp : ChainParams p00 p11) (h0 : p00 + p11 - 1 = 0) :
    (∀ ℓ, predict p00 p11 ℓ = log ((1 - p00) / p00)) ∧
      (∀ m, backward p00 p11 m = log ((1 - p11) / p00)) ∧
      chainRate p00 p11 = 0 ∧ chainDiam p00 p11 = 0 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  have heq : p11 * p00 = (1 - p00) * (1 - p11) := by linarith [secondEigenvalue_eq p00 p11]
  have heq' : p11 * p00 = (1 - p11) * (1 - p00) := by linarith
  exact ⟨mob_eq_of_eq hC hD heq, mob_eq_of_eq hC hA heq', rate_eq_zero_of_eq heq,
    diam_eq_zero_of_eq hA hD heq⟩

theorem chainRate_eq_tanh (hp : ChainParams p00 p11) :
    chainRate p00 p11 = tanh (chainDiam p00 p11 / 4) := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  exact rate_eq_tanh hA hB hC hD

theorem chainRate_lt_one (hp : ChainParams p00 p11) : chainRate p00 p11 < 1 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  exact rate_lt_one hA hB hC hD

theorem chainRate_nonneg (hp : ChainParams p00 p11) : 0 ≤ chainRate p00 p11 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  exact rate_nonneg hB hC

theorem abs_secondEigenvalue_le_chainRate (hp : ChainParams p00 p11) :
    |p00 + p11 - 1| ≤ chainRate p00 p11 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  rw [← secondEigenvalue_eq]
  exact abs_secondEigenvalue_le_rate hA hB hC hD (by ring) (by ring)

theorem abs_secondEigenvalue_eq_chainRate_iff (hp : ChainParams p00 p11) :
    |p00 + p11 - 1| = chainRate p00 p11 ↔ p00 = p11 ∨ p00 + p11 - 1 = 0 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  rw [← secondEigenvalue_eq]
  exact abs_secondEigenvalue_eq_rate_iff hA hB hC hD (by ring) (by ring)

/-- **S23.** With no data the chain forgets at its own rate: `f′(log(p01/p10)) = λ₂`. -/
theorem hasDerivAt_predict_stationary (hp : ChainParams p00 p11) :
    HasDerivAt (predict p00 p11) (p00 + p11 - 1) (log ((1 - p00) / (1 - p11))) := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  refine (hasDerivAt_mob hA hB hC hD _).congr_deriv ?_
  rw [deriv_mob_stationary hA hD (by ring) (by ring), secondEigenvalue_eq]

/-- **S23.** `|f′(ℓ*)| = τ` at `ℓ* = ½·log(p00·p01/(p10·p11))`. -/
theorem predict_critical (hp : ChainParams p00 p11) :
    ∃ d, HasDerivAt (predict p00 p11) d (log (p00 * (1 - p00) / ((1 - p11) * p11)) / 2) ∧
      |d| = chainRate p00 p11 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  have hc := critical_eq_half_log hA hB hC hD
  rw [show (1 - p00) * p00 / (p11 * (1 - p11)) = p00 * (1 - p00) / ((1 - p11) * p11) by ring] at hc
  rw [← hc]
  exact ⟨_, hasDerivAt_mob hA hB hC hD _, abs_deriv_mob_at_critical hA hB hC hD⟩

/-- **S23.** `|h′(m*)| = τ` at `m* = ½·log(p00·p10/(p01·p11))`. -/
theorem backward_critical (hp : ChainParams p00 p11) :
    ∃ d, HasDerivAt (backward p00 p11) d (log (p00 * (1 - p11) / ((1 - p00) * p11)) / 2) ∧
      |d| = chainRate p00 p11 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  have hc := critical_eq_half_log hD hB hC hA
  rw [show (1 - p11) * p00 / (p11 * (1 - p00)) = p00 * (1 - p11) / ((1 - p00) * p11) by ring] at hc
  rw [← hc, ← backward_rate]
  exact ⟨_, hasDerivAt_mob hD hB hC hA _, abs_deriv_mob_at_critical hD hB hC hA⟩

/-! ### Witnesses -/

theorem chainParams_fig146 : ChainParams (19 / 20) (1 / 2) := by
  unfold ChainParams; norm_num

theorem chainParams_fourFifths : ChainParams (4 / 5) (4 / 5) := by
  unfold ChainParams; norm_num

/-- The rational chain `p00 = p11 = 4/5`: `τ = 3/5 = λ₂`, so the equality case is attained. -/
theorem chainRate_fourFifths : chainRate (4 / 5) (4 / 5) = 3 / 5 := by
  rw [chainRate_eq, show (4 / 5 : ℝ) * (4 / 5) = (4 / 5) ^ 2 by ring,
    show (1 - 4 / 5 : ℝ) * (1 - 4 / 5) = (1 / 5) ^ 2 by ring, Real.sqrt_sq (by norm_num),
    Real.sqrt_sq (by norm_num)]
  norm_num

/-- The rational chain `p00 = 9/25`, `p11 = 25/169`: `τ = 11/21 > |λ₂| = 2079/4225`. -/
theorem chainRate_strict_witness :
    chainRate (9 / 25) (25 / 169) = 11 / 21 ∧ |(9 / 25 : ℝ) + 25 / 169 - 1| = 2079 / 4225 := by
  constructor
  · rw [chainRate_eq, show (9 / 25 : ℝ) * (25 / 169) = (3 / 13) ^ 2 by norm_num,
      show (1 - 9 / 25 : ℝ) * (1 - 25 / 169) = (48 / 65) ^ 2 by norm_num,
      Real.sqrt_sq (by norm_num), Real.sqrt_sq (by norm_num)]
    norm_num
  · norm_num [abs_of_neg]

/-- Figure 14.6's chain has `Δ = log 19`. -/
theorem chainDiam_fig146 : chainDiam (19 / 20) (1 / 2) = log 19 := by
  rw [chainDiam_eq, show (19 / 20 : ℝ) * (1 / 2) / ((1 - 19 / 20) * (1 - 1 / 2)) = 19 by norm_num,
    abs_of_pos (log_pos (by norm_num))]

#print axioms abs_mob_sub_le
#print axioms abs_deriv_mob_at_critical
#print axioms abs_mob_sub_le_diam
#print axioms rate_eq_tanh
#print axioms abs_secondEigenvalue_eq_rate_iff
#print axioms abs_predict_sub_le
#print axioms abs_backward_sub_le
#print axioms predict_mem_range
#print axioms backward_mem_range
#print axioms constant_of_secondEigenvalue_eq_zero
#print axioms chainRate_eq_tanh
#print axioms abs_secondEigenvalue_le_chainRate
#print axioms abs_secondEigenvalue_eq_chainRate_iff
#print axioms hasDerivAt_predict_stationary
#print axioms predict_critical
#print axioms backward_critical
#print axioms chainRate_fourFifths
#print axioms chainRate_strict_witness
#print axioms chainDiam_fig146

end HiddenState
