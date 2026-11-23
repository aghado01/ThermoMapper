import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# The scalar linear-Gaussian chain: one constant for past and future (S27)

`x_{t+1} = a·x_t + w_t`, `y_t = x_t + v_t`, noise variances `q > 0`, `r > 0`, any real `a`. In Lean
the predicted variance `Π` is `pv`.

* `existsUnique_steady`: `Π = a²·Π·r/(Π + r) + q` has exactly one positive root (`steadyVar`).
  With `K = Π/(Π + r)` (`gain`), `P = (1 − K)·Π` (`filtVar`) and `C = a·(1 − K)` (`coef`):
* `coef_eq`: `a·P/Π = a·r/(Π + r) = C`. `coef_sq`: `C² = (1 − q/Π)·(1 − K)`. `abs_coef_lt_one`:
  `|C| < 1` for every `a`.
* `precision_mul_postCov`, `inv_precision`, `isUnit_precision`: the symmetric tridiagonal `J` on
  `0, …, n` (`precision`) with `J_tt = 1/r + (1/Π if t = 0 else 1/q) + (a²/q if t < n else 0)` and
  `J_{t,t+1} = −a/q` is invertible, and `(J⁻¹)_{s,t} = C^|t−s|·S_{n−max(s,t)}` (`postCov`), with
  `S_L = P − (Π − P)·Σ_{j=1..L} C^(2j)` (`lookVar`).
* Readings: `lookVar_sub_succ` (the `L`-th step buys `C^(2L)·(Π − P)`), `lookVar_sub_limit` and
  `tendsto_lookVar` (`S_L − S_∞ = C^(2(L+1))·(Π − P)/(1 − C²)`), `postCov_last_row` and
  `observation_weight` (the last row is `P·C^k`, so an observation `k` steps old has weight
  `K·C^k`).
* Edges: `no_positive_root_of_q_zero` (`q = 0`, `|a| ≤ 1`), `root_of_q_zero` (`q = 0`, `|a| > 1`:
  the root is `r·(a² − 1)` and `C = 1/a`), `abs_coef_lt_abs` (`|C| < |a|` for `a ≠ 0`).
-/

open Finset Filter Topology

namespace HiddenState

/-! ### The steady state -/

/-- The positive root of `Π² + (r − a²r − q)·Π − q·r = 0`. -/
noncomputable def steadyVar (a q r : ℝ) : ℝ :=
  (-(r - a ^ 2 * r - q) + √((r - a ^ 2 * r - q) ^ 2 + 4 * q * r)) / 2

/-- The gain `K = Π/(Π + r)`. -/
noncomputable def gain (pv r : ℝ) : ℝ := pv / (pv + r)

/-- The filtered variance `P = (1 − K)·Π`. -/
noncomputable def filtVar (pv r : ℝ) : ℝ := (1 - gain pv r) * pv

/-- The filter's coefficient on its own previous estimate, `C = a·(1 − K)`. -/
noncomputable def coef (a pv r : ℝ) : ℝ := a * (1 - gain pv r)

variable {a q r pv : ℝ}

theorem steady_iff (hr : 0 < r) (hpv : 0 < pv) :
    pv = a ^ 2 * pv * r / (pv + r) + q ↔ pv ^ 2 + (r - a ^ 2 * r - q) * pv - q * r = 0 := by
  have hne : pv + r ≠ 0 := by positivity
  rw [div_add' _ _ _ hne, eq_div_iff hne]
  constructor <;> intro h <;> linear_combination h

theorem steadyVar_pos (hq : 0 < q) (hr : 0 < r) : 0 < steadyVar a q r := by
  unfold steadyVar
  set b := r - a ^ 2 * r - q
  have hlt : |b| < √(b ^ 2 + 4 * q * r) := by
    rw [← Real.sqrt_sq_eq_abs]
    exact Real.sqrt_lt_sqrt (sq_nonneg _) (by nlinarith [mul_pos hq hr])
  have := le_abs_self b
  linarith

theorem steadyVar_quadratic (hq : 0 < q) (hr : 0 < r) :
    steadyVar a q r ^ 2 + (r - a ^ 2 * r - q) * steadyVar a q r - q * r = 0 := by
  unfold steadyVar
  set b := r - a ^ 2 * r - q
  have hs := Real.sq_sqrt (show 0 ≤ b ^ 2 + 4 * q * r by nlinarith [mul_pos hq hr, sq_nonneg b])
  linear_combination (1 / 4 : ℝ) * hs

/-- **S27, steady state.** The equation `Π = a²·Π·r/(Π + r) + q` has exactly one positive root. -/
theorem existsUnique_steady (hq : 0 < q) (hr : 0 < r) :
    ∃! pv : ℝ, 0 < pv ∧ pv = a ^ 2 * pv * r / (pv + r) + q := by
  refine ⟨steadyVar a q r, ⟨steadyVar_pos hq hr,
    (steady_iff hr (steadyVar_pos hq hr)).2 (steadyVar_quadratic hq hr)⟩, ?_⟩
  rintro y ⟨hy, hyeq⟩
  have hx := steadyVar_quadratic (a := a) hq hr
  have hy' := (steady_iff hr hy).1 hyeq
  set x := steadyVar a q r
  have hxpos : 0 < x := steadyVar_pos hq hr
  by_contra hne
  have hsum : y + x + (r - a ^ 2 * r - q) = 0 := by
    have h : (y - x) * (y + x + (r - a ^ 2 * r - q)) = 0 := by linear_combination hy' - hx
    rcases mul_eq_zero.1 h with h | h
    · exact absurd (sub_eq_zero.1 h) hne
    · exact h
  have hprod : x * y = -(q * r) := by linear_combination x * hsum - hx
  nlinarith [mul_pos hxpos hy, mul_pos hq hr]

/-! ### The algebra of the steady state -/

section Identities

variable (hq : 0 < q) (hr : 0 < r) (hpv : 0 < pv) (hfix : pv = a ^ 2 * pv * r / (pv + r) + q)
include hq hr hpv hfix

omit hq hfix in
theorem filtVar_eq : filtVar pv r = pv * r / (pv + r) := by
  unfold filtVar gain
  have : pv + r ≠ 0 := by positivity
  field_simp
  ring

omit hq hfix in
theorem coef_eq_div : coef a pv r = a * r / (pv + r) := by
  unfold coef gain
  have : pv + r ≠ 0 := by positivity
  field_simp
  ring

omit hq hfix in
/-- `P·(1/r + 1/Π) = 1`. -/
theorem filtVar_mul_inv : filtVar pv r * (1 / r + 1 / pv) = 1 := by
  rw [filtVar_eq hr hpv]
  have : pv + r ≠ 0 := by positivity
  field_simp

omit hq in
/-- `a²·P = Π − q`. -/
theorem sq_mul_filtVar : a ^ 2 * filtVar pv r = pv - q := by
  rw [filtVar_eq hr hpv]
  have h : a ^ 2 * (pv * r / (pv + r)) = a ^ 2 * pv * r / (pv + r) := by ring
  linarith

omit hq hfix in
/-- **S27, one constant.** `C = a·P/Π`: the smoother's backward gain is the filter's coefficient. -/
theorem coef_eq_mul_div : coef a pv r = a * filtVar pv r / pv := by
  rw [coef_eq_div hr hpv, filtVar_eq hr hpv]
  have : pv + r ≠ 0 := by positivity
  field_simp

omit hq hfix in
/-- `C·Π = a·P`. -/
theorem coef_mul_pv : coef a pv r * pv = a * filtVar pv r := by
  rw [coef_eq_mul_div hr hpv]
  field_simp

omit hq in
/-- `a·C = 1 − q/Π`. -/
theorem mul_coef : a * coef a pv r = 1 - q / pv := by
  rw [coef_eq_mul_div hr hpv, show a * (a * filtVar pv r / pv) = a ^ 2 * filtVar pv r / pv by
    ring, sq_mul_filtVar hr hpv hfix]
  field_simp

/-- `(1 − a·C)/q = 1/Π`. -/
theorem one_sub_mul_coef_div : (1 - a * coef a pv r) / q = 1 / pv := by
  rw [mul_coef hr hpv hfix]
  field_simp
  ring

/-- `(1/r + 1/Π + a²/q)·C = a/q`, the first row's identity. -/
theorem first_identity : (1 / r + 1 / pv + a ^ 2 / q) * coef a pv r = a / q := by
  have h1 : (1 / r + 1 / pv) * coef a pv r = a / pv := by
    rw [coef_eq_mul_div hr hpv,
      show (1 / r + 1 / pv) * (a * filtVar pv r / pv) =
        a * (filtVar pv r * (1 / r + 1 / pv)) / pv by
        ring, filtVar_mul_inv hr hpv, mul_one]
  calc (1 / r + 1 / pv + a ^ 2 / q) * coef a pv r =
        (1 / r + 1 / pv) * coef a pv r + a / q * (a * coef a pv r) := by ring
    _ = a / pv + a / q * (1 - q / pv) := by rw [h1, mul_coef hr hpv hfix]
    _ = a / q := by field_simp; ring

/-- `(1/r + 1/q + a²/q)·C = a/q + (a/q)·C²`, the interior rows' identity. -/
theorem interior_identity :
    (1 / r + 1 / q + a ^ 2 / q) * coef a pv r = a / q + a / q * coef a pv r ^ 2 := by
  linear_combination first_identity hq hr hpv hfix +
    coef a pv r * one_sub_mul_coef_div hq hr hpv hfix

omit hq hfix in
/-- **S27.** `a·P/Π = a·r/(Π + r) = C`. -/
theorem coef_eq : a * filtVar pv r / pv = a * r / (pv + r) ∧ a * r / (pv + r) = coef a pv r :=
  ⟨(coef_eq_mul_div hr hpv).symm.trans (coef_eq_div hr hpv),
    (coef_eq_div hr hpv).symm⟩

omit hq in
/-- **S27.** `C² = (1 − q/Π)·(1 − K)`. -/
theorem coef_sq : coef a pv r ^ 2 = (1 - q / pv) * (1 - gain pv r) := by
  rw [← mul_coef hr hpv hfix]
  unfold coef
  ring

/-- **S27.** `|C| < 1` for every `a`, including `|a| ≥ 1`. -/
theorem abs_coef_lt_one : |coef a pv r| < 1 := by
  have hsq := coef_sq hr hpv hfix
  have hK : 0 < 1 - gain pv r := by
    unfold gain
    rw [sub_pos, div_lt_one (by positivity)]
    linarith
  have hK1 : 1 - gain pv r < 1 := by
    unfold gain
    have : 0 < pv / (pv + r) := by positivity
    linarith
  have hq1 : 1 - q / pv < 1 := by
    have : 0 < q / pv := by positivity
    linarith
  have hq0 : 0 ≤ 1 - q / pv := by
    rw [← mul_coef hr hpv hfix, coef_eq_div hr hpv]
    have : a * (a * r / (pv + r)) = a ^ 2 * r / (pv + r) := by ring
    rw [this]
    positivity
  have hlt : coef a pv r ^ 2 < 1 := by
    rw [hsq]
    calc (1 - q / pv) * (1 - gain pv r) ≤ 1 * (1 - gain pv r) :=
          mul_le_mul_of_nonneg_right hq1.le hK.le
      _ < 1 := by linarith
  rwa [← sq_lt_one_iff_abs_lt_one]

end Identities

/-! ### The posterior covariance -/

/-- `S_L = P − (Π − P)·Σ_{j=1..L} C^(2j)`, the variance after `L` steps of lookahead. -/
noncomputable def lookVar (a pv r : ℝ) (L : ℕ) : ℝ :=
  filtVar pv r - (pv - filtVar pv r) * ∑ j ∈ range L, coef a pv r ^ (2 * (j + 1))

theorem lookVar_zero (a pv r : ℝ) : lookVar a pv r 0 = filtVar pv r := by
  simp [lookVar]

theorem lookVar_succ (a pv r : ℝ) (L : ℕ) :
    lookVar a pv r (L + 1) =
      lookVar a pv r L - (pv - filtVar pv r) * coef a pv r ^ (2 * (L + 1)) := by
  unfold lookVar
  rw [sum_range_succ]
  ring

/-- The diagonal of `J`. -/
noncomputable def diagJ (a q r pv : ℝ) (n t : ℕ) : ℝ :=
  1 / r + (if t = 0 then 1 / pv else 1 / q) + (if t < n then a ^ 2 / q else 0)

/-- The entries of `J` on indices `0, …, n`. -/
noncomputable def precisionEntry (a q r pv : ℝ) (n s t : ℕ) : ℝ :=
  (if t = s then diagJ a q r pv n s else 0) + (if t + 1 = s then -a / q else 0) +
    (if s + 1 = t then -a / q else 0)

/-- The claimed inverse, `C^|t−s|·S_{n−max(s,t)}`. -/
noncomputable def covEntry (a pv r : ℝ) (n s t : ℕ) : ℝ :=
  coef a pv r ^ (max s t - min s t) * lookVar a pv r (n - max s t)

/-- **S27.** The precision of `x_0, …, x_n` given `y_0, …, y_n` when `x_0` has prior variance
`Π`. -/
noncomputable def precision (a q r pv : ℝ) (n : ℕ) : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ :=
  Matrix.of fun s t => precisionEntry a q r pv n s t

/-- **S27.** The posterior covariance `(J⁻¹)_{s,t} = C^|t−s|·S_{n−max(s,t)}`. -/
noncomputable def postCov (a pv r : ℝ) (n : ℕ) : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ :=
  Matrix.of fun s t => covEntry a pv r n s t

theorem precisionEntry_diag (n t : ℕ) : precisionEntry a q r pv n t t = diagJ a q r pv n t := by
  simp [precisionEntry]

theorem precisionEntry_succ (n t : ℕ) : precisionEntry a q r pv n t (t + 1) = -a / q := by
  unfold precisionEntry
  rw [if_neg (show ¬ t + 1 = t by omega), if_neg (show ¬ t + 1 + 1 = t by omega), if_pos rfl]
  ring

theorem diagJ_first {n : ℕ} (hn : 0 < n) : diagJ a q r pv n 0 = 1 / r + 1 / pv + a ^ 2 / q := by
  unfold diagJ
  rw [if_pos rfl, if_pos hn]

theorem diagJ_interior {n s : ℕ} (h0 : s ≠ 0) (hn : s < n) :
    diagJ a q r pv n s = 1 / r + 1 / q + a ^ 2 / q := by
  unfold diagJ
  rw [if_neg h0, if_pos hn]

theorem diagJ_last {n : ℕ} (h0 : n ≠ 0) : diagJ a q r pv n n = 1 / r + 1 / q := by
  unfold diagJ
  rw [if_neg h0, if_neg (lt_irrefl n), add_zero]

theorem diagJ_zero : diagJ a q r pv 0 0 = 1 / r + 1 / pv := by
  unfold diagJ
  rw [if_pos rfl, if_neg (lt_irrefl 0), add_zero]

theorem covEntry_of_le {n s t : ℕ} (h : s ≤ t) :
    covEntry a pv r n s t = coef a pv r ^ (t - s) * lookVar a pv r (n - t) := by
  unfold covEntry
  rw [max_eq_right h, min_eq_left h]

theorem covEntry_of_ge {n s t : ℕ} (h : t ≤ s) :
    covEntry a pv r n s t = coef a pv r ^ (s - t) * lookVar a pv r (n - s) := by
  unfold covEntry
  rw [max_eq_left h, min_eq_right h]

theorem precisionEntry_symm (n s t : ℕ) :
    precisionEntry a q r pv n s t = precisionEntry a q r pv n t s := by
  unfold precisionEntry
  by_cases h : t = s
  · subst h; rfl
  · rw [if_neg h, if_neg (Ne.symm h)]
    ring

/-- A row of `J` against any vector touches three entries. -/
theorem sum_precisionEntry_mul {n s : ℕ} (hs : s ≤ n) (f : ℕ → ℝ) :
    ∑ k ∈ range (n + 1), precisionEntry a q r pv n s k * f k =
      diagJ a q r pv n s * f s + (if 1 ≤ s then -a / q * f (s - 1) else 0) +
        (if s < n then -a / q * f (s + 1) else 0) := by
  unfold precisionEntry
  simp only [add_mul, sum_add_distrib, ite_mul, zero_mul]
  rw [sum_ite_eq' (range (n + 1)) s, if_pos (mem_range.2 (by omega)), sum_ite_eq (range (n + 1))]
  congr 1
  · congr 1
    cases s with
    | zero => simp
    | succ s =>
      simp only [Nat.add_right_cancel_iff]
      rw [sum_ite_eq' (range (n + 1)) s, if_pos (mem_range.2 (by omega))]
      simp
  · simp only [mem_range, Nat.add_lt_add_iff_right]

section Inverse

variable (hq : 0 < q) (hr : 0 < r) (hpv : 0 < pv) (hfix : pv = a ^ 2 * pv * r / (pv + r) + q)
include hq hr hpv hfix

/-- The first diagonal entry telescopes: `d₀·S_{m+1} − (a/q)·C·S_m = 1`. -/
theorem first_diag (m : ℕ) :
    (1 / r + 1 / pv + a ^ 2 / q) * lookVar a pv r (m + 1) -
      a / q * coef a pv r * lookVar a pv r m = 1 := by
  have I1 := first_identity hq hr hpv hfix
  induction m with
  | zero =>
    rw [lookVar_succ, lookVar_zero]
    linear_combination filtVar_mul_inv hr hpv - a / q * coef_mul_pv (a := a) hr hpv -
      coef a pv r * (pv - filtVar pv r) * I1
  | succ m ih =>
    have hs2 := lookVar_succ a pv r (m + 1)
    have hs1 := lookVar_succ a pv r m
    linear_combination ih + (1 / r + 1 / pv + a ^ 2 / q) * hs2 - a / q * coef a pv r * hs1 -
      (pv - filtVar pv r) * coef a pv r ^ (2 * m + 3) * I1

/-- The interior diagonal entries telescope: `d·S_{m+1} − (a/q)·C·(S_{m+1} + S_m) = 1`. -/
theorem interior_diag (m : ℕ) :
    (1 / r + 1 / q + a ^ 2 / q) * lookVar a pv r (m + 1) -
      a / q * coef a pv r * (lookVar a pv r (m + 1) + lookVar a pv r m) = 1 := by
  have H := interior_identity hq hr hpv hfix
  induction m with
  | zero =>
    rw [lookVar_succ, lookVar_zero]
    linear_combination filtVar_mul_inv hr hpv +
      filtVar pv r * one_sub_mul_coef_div hq hr hpv hfix -
      a / q * coef_mul_pv (a := a) hr hpv - coef a pv r * (pv - filtVar pv r) * H
  | succ m ih =>
    have hs2 := lookVar_succ a pv r (m + 1)
    have hs1 := lookVar_succ a pv r m
    linear_combination ih + (1 / r + 1 / q + a ^ 2 / q - a / q * coef a pv r) * hs2 -
      a / q * coef a pv r * hs1 - (pv - filtVar pv r) * coef a pv r ^ (2 * m + 3) * H

/-- **S27, the entries of `J·X`.** -/
theorem precision_mul_cov_entry {n s t : ℕ} (hs : s ≤ n) (ht : t ≤ n) :
    ∑ k ∈ range (n + 1), precisionEntry a q r pv n s k * covEntry a pv r n k t =
      if s = t then 1 else 0 := by
  have I1 := first_identity hq hr hpv hfix
  have H := interior_identity hq hr hpv hfix
  have B1 := filtVar_mul_inv hr hpv
  have B2 := coef_mul_pv (a := a) hr hpv
  have I2q := one_sub_mul_coef_div hq hr hpv hfix
  rw [sum_precisionEntry_mul hs]
  rcases lt_trichotomy s t with hst | rfl | hst
  · -- above the diagonal
    obtain ⟨e, rfl⟩ : ∃ e, t = s + e + 1 := ⟨t - s - 1, by omega⟩
    have hsn : s < n := by omega
    rw [if_neg (show ¬ s = s + e + 1 by omega), if_pos hsn,
      covEntry_of_le (show s ≤ s + e + 1 by omega),
      covEntry_of_le (show s + 1 ≤ s + e + 1 by omega),
      show s + e + 1 - s = e + 1 by omega, show s + e + 1 - (s + 1) = e by omega]
    rcases Nat.eq_zero_or_pos s with rfl | hs0
    · rw [if_neg (show ¬ 1 ≤ 0 by omega), diagJ_first hsn]
      linear_combination coef a pv r ^ e * lookVar a pv r (n - (0 + e + 1)) * I1
    · rw [if_pos (show 1 ≤ s by omega), covEntry_of_le (show s - 1 ≤ s + e + 1 by omega),
        show s + e + 1 - (s - 1) = e + 2 by omega, diagJ_interior (show s ≠ 0 by omega) hsn]
      linear_combination coef a pv r ^ e * lookVar a pv r (n - (s + e + 1)) * H
  · -- the diagonal
    rw [if_pos rfl]
    rcases Nat.eq_zero_or_pos s with rfl | hs0
    · rw [if_neg (show ¬ 1 ≤ 0 by omega), covEntry_of_le (le_refl 0), Nat.sub_self, pow_zero,
        one_mul, Nat.sub_zero]
      rcases Nat.eq_zero_or_pos n with rfl | hn
      · rw [if_neg (lt_irrefl 0), lookVar_zero, diagJ_zero]
        linear_combination B1
      · obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
        rw [if_pos hn, covEntry_of_ge (show 0 ≤ 0 + 1 by omega), show 0 + 1 - 0 = 1 by omega,
          show m + 1 - (0 + 1) = m by omega, pow_one, diagJ_first hn]
        linear_combination first_diag hq hr hpv hfix m
    · rw [if_pos (show 1 ≤ s by omega), covEntry_of_le (le_refl s),
        covEntry_of_le (show s - 1 ≤ s by omega), Nat.sub_self, pow_zero, one_mul,
        show s - (s - 1) = 1 by omega, pow_one]
      rcases lt_or_eq_of_le hs with hsn | hsn
      · obtain ⟨m, hm⟩ : ∃ m, n - s = m + 1 := ⟨n - s - 1, by omega⟩
        rw [if_pos hsn, covEntry_of_ge (show s ≤ s + 1 by omega), show s + 1 - s = 1 by omega,
          pow_one, show n - (s + 1) = m by omega, hm, diagJ_interior (show s ≠ 0 by omega) hsn]
        linear_combination interior_diag hq hr hpv hfix m
      · subst hsn
        rw [if_neg (lt_irrefl s), Nat.sub_self, lookVar_zero, diagJ_last (show s ≠ 0 by omega)]
        linear_combination B1 + filtVar pv r * I2q
  · -- below the diagonal
    obtain ⟨e, rfl⟩ : ∃ e, s = t + e + 1 := ⟨s - t - 1, by omega⟩
    rw [if_neg (show ¬ t + e + 1 = t by omega), if_pos (show 1 ≤ t + e + 1 by omega),
      covEntry_of_ge (show t ≤ t + e + 1 by omega),
      covEntry_of_ge (show t ≤ t + e + 1 - 1 by omega), show t + e + 1 - t = e + 1 by omega,
      show t + e + 1 - 1 - t = e by omega, show t + e + 1 - 1 = t + e by omega]
    rcases lt_or_eq_of_le hs with hsn | hsn
    · obtain ⟨m, hm⟩ : ∃ m, n - (t + e + 1) = m + 1 := ⟨n - (t + e + 1) - 1, by omega⟩
      rw [if_pos hsn, covEntry_of_ge (show t ≤ t + e + 1 + 1 by omega),
        show t + e + 1 + 1 - t = e + 2 by omega, show n - (t + e + 1 + 1) = m by omega, hm,
        show n - (t + e) = m + 1 + 1 by omega,
        diagJ_interior (show t + e + 1 ≠ 0 by omega) hsn]
      have hs2 := lookVar_succ a pv r (m + 1)
      have hs1 := lookVar_succ a pv r m
      linear_combination coef a pv r ^ e * lookVar a pv r (m + 1) * H -
        a / q * coef a pv r ^ e * hs2 + a / q * coef a pv r ^ (e + 2) * hs1
    · rw [if_neg (show ¬ t + e + 1 < n by omega)]
      subst hsn
      rw [Nat.sub_self, show t + e + 1 - (t + e) = 1 by omega, lookVar_zero, lookVar_succ,
        lookVar_zero, diagJ_last (show t + e + 1 ≠ 0 by omega)]
      linear_combination coef a pv r ^ e * (filtVar pv r * H + a / q * coef a pv r * B2)

/-- **S27, the inverse.** `J·X = 1`. -/
theorem precision_mul_postCov (n : ℕ) : precision a q r pv n * postCov a pv r n = 1 := by
  ext s t
  rw [Matrix.mul_apply, Matrix.one_apply]
  simp only [precision, postCov, Matrix.of_apply]
  rw [Fin.sum_univ_eq_sum_range (fun k => precisionEntry a q r pv n s k * covEntry a pv r n k t),
    precision_mul_cov_entry hq hr hpv hfix s.is_le t.is_le]
  simp [Fin.ext_iff]

/-- **S27.** `J⁻¹ = X`. -/
theorem inv_precision (n : ℕ) : (precision a q r pv n)⁻¹ = postCov a pv r n :=
  Matrix.inv_eq_right_inv (precision_mul_postCov hq hr hpv hfix n)

/-- **S27.** `J` is invertible. -/
theorem isUnit_precision (n : ℕ) : IsUnit (precision a q r pv n) :=
  (Matrix.isUnit_iff_isUnit_det _).2
    (Matrix.isUnit_det_of_right_inverse (precision_mul_postCov hq hr hpv hfix n))

/-! ### Reading the inverse -/

omit hq hr hpv hfix in
/-- **S27.** The `L`-th step of lookahead buys exactly `C^(2L)·(Π − P)`. -/
theorem lookVar_sub_succ (L : ℕ) :
    lookVar a pv r L - lookVar a pv r (L + 1) =
      coef a pv r ^ (2 * (L + 1)) * (pv - filtVar pv r) := by
  rw [lookVar_succ]
  ring

/-- The limit of lookahead, `S_∞ = P − C²·(Π − P)/(1 − C²)`. -/
noncomputable def lookVarLimit (a pv r : ℝ) : ℝ :=
  filtVar pv r - coef a pv r ^ 2 * (pv - filtVar pv r) / (1 - coef a pv r ^ 2)

/-- **S27.** `S_L − S_∞ = C^(2(L+1))·(Π − P)/(1 − C²)`. -/
theorem lookVar_sub_limit (L : ℕ) :
    lookVar a pv r L - lookVarLimit a pv r =
      coef a pv r ^ (2 * (L + 1)) * (pv - filtVar pv r) / (1 - coef a pv r ^ 2) := by
  have hC := abs_coef_lt_one hq hr hpv hfix
  have hC2 : 1 - coef a pv r ^ 2 ≠ 0 := by
    have : coef a pv r ^ 2 < 1 := (sq_lt_one_iff_abs_lt_one _).2 hC
    linarith
  induction L with
  | zero =>
    rw [lookVar_zero, lookVarLimit]
    ring
  | succ L ih =>
    rw [lookVar_succ, show lookVar a pv r L - (pv - filtVar pv r) * coef a pv r ^ (2 * (L + 1)) -
      lookVarLimit a pv r = (lookVar a pv r L - lookVarLimit a pv r) -
        (pv - filtVar pv r) * coef a pv r ^ (2 * (L + 1)) by ring, ih]
    field_simp
    ring

/-- **S27.** Lookahead converges to `S_∞`. -/
theorem tendsto_lookVar : Tendsto (lookVar a pv r) atTop (𝓝 (lookVarLimit a pv r)) := by
  have hC := abs_coef_lt_one hq hr hpv hfix
  have hC2 : coef a pv r ^ 2 < 1 := (sq_lt_one_iff_abs_lt_one _).2 hC
  have hlim : Tendsto (fun L : ℕ => (coef a pv r ^ 2) ^ L) atTop (𝓝 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one (sq_nonneg _) hC2
  have h : Tendsto (fun L : ℕ => lookVarLimit a pv r +
      (coef a pv r ^ 2) ^ L * (coef a pv r ^ 2 * (pv - filtVar pv r) / (1 - coef a pv r ^ 2)))
      atTop (𝓝 (lookVarLimit a pv r + 0 * (coef a pv r ^ 2 * (pv - filtVar pv r) /
        (1 - coef a pv r ^ 2)))) :=
    tendsto_const_nhds.add (hlim.mul_const _)
  rw [zero_mul, add_zero] at h
  refine h.congr fun L => ?_
  have e := lookVar_sub_limit hq hr hpv hfix L
  linear_combination -e

omit hq hr hpv hfix in
/-- **S27.** The last row is `P·C^k`: covariance `P·C^k` between the present state and the state
`k` steps back. -/
theorem postCov_last_row {n k : ℕ} (hk : k ≤ n) :
    covEntry a pv r n n (n - k) = filtVar pv r * coef a pv r ^ k := by
  rw [covEntry_of_ge (show n - k ≤ n by omega), Nat.sub_self, lookVar_zero,
    show n - (n - k) = k by omega]
  ring

omit hq hfix in
/-- **S27.** An observation `k` steps old has weight `K·C^k` in the present estimate: the last
row of `J⁻¹` divided by the observation variance `r`. -/
theorem observation_weight {n k : ℕ} (hk : k ≤ n) :
    covEntry a pv r n n (n - k) / r = gain pv r * coef a pv r ^ k := by
  rw [postCov_last_row hk, filtVar_eq hr hpv]
  unfold gain
  have : pv + r ≠ 0 := by positivity
  field_simp

end Inverse

/-! ### Edges -/

/-- **S27, edge.** At `q = 0` with `|a| ≤ 1` the equation has no positive root. -/
theorem no_positive_root_of_q_zero (hr : 0 < r) (ha : |a| ≤ 1) :
    ¬ ∃ pv : ℝ, 0 < pv ∧ pv = a ^ 2 * pv * r / (pv + r) + 0 := by
  rintro ⟨pv, hpv, heq⟩
  have h := (steady_iff (q := 0) hr hpv).1 heq
  have ha2 : a ^ 2 ≤ 1 := by
    rw [← sq_abs]
    nlinarith [abs_nonneg a]
  have : pv * (pv + r - a ^ 2 * r) = 0 := by linear_combination h
  rcases mul_eq_zero.1 this with h1 | h1
  · linarith
  · nlinarith

/-- **S27, edge.** At `q = 0` with `|a| > 1` the root is `r·(a² − 1)`, it is the only positive
root, and `C = 1/a`. -/
theorem root_of_q_zero (hr : 0 < r) (ha : 1 < |a|) :
    0 < r * (a ^ 2 - 1) ∧
      r * (a ^ 2 - 1) = a ^ 2 * (r * (a ^ 2 - 1)) * r / (r * (a ^ 2 - 1) + r) + 0 ∧
      (∀ pv, 0 < pv → pv = a ^ 2 * pv * r / (pv + r) + 0 → pv = r * (a ^ 2 - 1)) ∧
      coef a (r * (a ^ 2 - 1)) r = 1 / a := by
  have ha2 : 1 < a ^ 2 := by
    rw [← sq_abs]
    nlinarith
  have ha0 : a ≠ 0 := by
    intro h
    rw [h, abs_zero] at ha
    linarith
  have hpos : 0 < r * (a ^ 2 - 1) := mul_pos hr (by linarith)
  refine ⟨hpos, ?_, ?_, ?_⟩
  · rw [steady_iff (q := 0) hr hpos]
    ring
  · intro pv hpv heq
    have h := (steady_iff (q := 0) hr hpv).1 heq
    have : pv * (pv - r * (a ^ 2 - 1)) = 0 := by linear_combination h
    rcases mul_eq_zero.1 this with h1 | h1
    · linarith
    · linarith
  · unfold coef gain
    have : r * (a ^ 2 - 1) + r = r * a ^ 2 := by ring
    rw [this]
    field_simp
    ring

/-- **S27, edge.** For `a ≠ 0`, `|C| < |a|`: data only shortens the linear-Gaussian memory. It holds
for every `Π > 0`, the steady state or not. -/
theorem abs_coef_lt_abs (hr : 0 < r) (hpv : 0 < pv) (ha : a ≠ 0) : |coef a pv r| < |a| := by
  rw [coef_eq_div hr hpv, abs_div, abs_mul, abs_of_pos hr, abs_of_pos (by positivity : 0 < pv + r),
    div_lt_iff₀ (by positivity)]
  have := abs_pos.2 ha
  nlinarith

/-! ### Witnesses -/

/-- `a = 1`, `q = 1`, `r = 2`: `Π = 2`, `K = 1/2`, `P = 1`, `C = 1/2`. -/
theorem steadyVar_witness : steadyVar 1 1 2 = 2 := by
  unfold steadyVar
  rw [show ((2 : ℝ) - 1 ^ 2 * 2 - 1) ^ 2 + 4 * 1 * 2 = 3 ^ 2 by norm_num,
    Real.sqrt_sq (by norm_num)]
  norm_num

theorem steady_witness : (2 : ℝ) = 1 ^ 2 * 2 * 2 / (2 + 2) + 1 := by norm_num

theorem coef_witness : coef 1 2 2 = 1 / 2 ∧ filtVar 2 2 = 1 ∧ gain 2 2 = 1 / 2 := by
  unfold coef filtVar gain
  norm_num

theorem inv_precision_witness (n : ℕ) : (precision 1 1 2 2 n)⁻¹ = postCov 1 2 2 n :=
  inv_precision (by norm_num) (by norm_num) (by norm_num) steady_witness n

/-- The unit-root case `a = 1` still has `|C| < 1`. -/
theorem abs_coef_witness : |coef 1 2 2| < 1 :=
  abs_coef_lt_one (by norm_num) (by norm_num) (by norm_num) steady_witness

theorem root_of_q_zero_witness : coef 2 (1 * (2 ^ 2 - 1)) 1 = 1 / 2 :=
  (root_of_q_zero (a := 2) (by norm_num) (by norm_num)).2.2.2

#print axioms existsUnique_steady
#print axioms coef_eq
#print axioms coef_sq
#print axioms abs_coef_lt_one
#print axioms precision_mul_postCov
#print axioms inv_precision
#print axioms isUnit_precision
#print axioms precisionEntry_symm
#print axioms lookVar_sub_succ
#print axioms lookVar_sub_limit
#print axioms tendsto_lookVar
#print axioms postCov_last_row
#print axioms observation_weight
#print axioms no_positive_root_of_q_zero
#print axioms root_of_q_zero
#print axioms abs_coef_lt_abs
#print axioms steadyVar_witness
#print axioms inv_precision_witness
#print axioms abs_coef_witness
#print axioms root_of_q_zero_witness

end HiddenState
