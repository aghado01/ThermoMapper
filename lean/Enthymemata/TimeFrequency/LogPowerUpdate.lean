import Mathlib.Algebra.BigOperators.Field
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inverse
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Convex.Deriv
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.MetricSpace.Lipschitz

/-!
# The log-power update in closed form (speech-hearing slice 1)

One power reading `T > 0` at a time-frequency point, with `M` channels, has log-likelihood
`−Mρ − T e^{−ρ}` in `ρ = log v`. The update of Ogunfunmi et al. (2015, §9.5.2.2) maximizes this
plus one quadratic prior term per mixture component,
`Q(ρ) = −T e^{−ρ} − Mρ − Σ_k p_k (ρ − μ_k)²/(2σ_k²)`. Put `A = Σ p_k/σ_k²`, `B = Σ p_k μ_k/σ_k²`,
`c = (B − M)/A` and `μ̄ = B/A`.

* `lambertW`: the inverse of `w ↦ w e^w` on `w ≥ 0`; Mathlib holds no Lambert function.
* `update_stationary`, `stationary_unique`, `update_max`, `Q_strictConcave`, `update_log`,
  `single_update`: `Q` is strictly concave with the single stationary point
  `ρ̂ = c + W((T/A)e^{−c})`, its unique global maximizer; `log T = log A + ρ̂ + log(ρ̂ − c)`.
* `stationary_iff_root`, `root_existsUnique`, `printed_slip`: the stationarity condition is
  `e^u + u + β = 0` with `u = α − ρ`, `α = log(T/A)` and `β = c − α`; the constant printed in (9.95)
  is not this one, and its root is not the stationary point.
* `update_between`: `ρ̂` lies between the likelihood's maximizer `log(T/M)` and `μ̄`.
* `update_curvature`: `−Q″(ρ̂) = A(1 + w) = A + T e^{−ρ̂}`, `w = ρ̂ − c`.
* `update_response`, `update_move`, `update_gain`: `ρ̂` increases with the reading by less than
  `log T` does, moves with a common shift of reading and means, and has gain `w/(1 + w)` in `log T`.
* `witness_one`, `witness_two`: the two posed witnesses.
-/

open Real Finset

namespace TimeFrequency.LogPowerUpdate

noncomputable section

/-! ### The product logarithm -/

/-- `w ↦ w e^w`. -/
def wexp (w : ℝ) : ℝ := w * exp w

theorem wexp_strictMonoOn : StrictMonoOn wexp (Set.Ici 0) := by
  intro x hx y _ hxy
  unfold wexp
  calc x * exp x ≤ x * exp y := mul_le_mul_of_nonneg_left (exp_le_exp.2 hxy.le) hx
    _ < y * exp y := mul_lt_mul_of_pos_right hxy (exp_pos y)

theorem wexp_surj {z : ℝ} (hz : 0 ≤ z) : ∃ w, 0 ≤ w ∧ wexp w = z := by
  have hcont : ContinuousOn wexp (Set.Icc 0 z) := by
    unfold wexp
    exact (continuous_id.mul continuous_exp).continuousOn
  have hzz : z ≤ wexp z := le_mul_of_one_le_right hz (one_le_exp hz)
  obtain ⟨w, hw, hwz⟩ := intermediate_value_Icc hz hcont ⟨by simp [wexp, hz], hzz⟩
  exact ⟨w, hw.1, hwz⟩

/-- **The product logarithm** (Lambert `W`, principal branch) on `z ≥ 0`: the inverse of
`w ↦ w e^w` on `w ≥ 0`. It is set to `0` for `z < 0`, where it is not used. -/
def lambertW (z : ℝ) : ℝ := if h : 0 ≤ z then Classical.choose (wexp_surj h) else 0

theorem lambertW_nonneg (z : ℝ) : 0 ≤ lambertW z := by
  unfold lambertW
  split_ifs with h
  · exact (Classical.choose_spec (wexp_surj h)).1
  · exact le_rfl

theorem lambertW_spec {z : ℝ} (hz : 0 ≤ z) : lambertW z * exp (lambertW z) = z := by
  unfold lambertW
  rw [dif_pos hz]
  exact (Classical.choose_spec (wexp_surj hz)).2

theorem lambertW_unique {w z : ℝ} (hw : 0 ≤ w) (h : w * exp w = z) : lambertW z = w := by
  have hz : 0 ≤ z := h ▸ mul_nonneg hw (exp_pos w).le
  exact wexp_strictMonoOn.injOn (lambertW_nonneg z) hw ((lambertW_spec hz).trans h.symm)

theorem lambertW_pos {z : ℝ} (hz : 0 < z) : 0 < lambertW z := by
  rcases (lambertW_nonneg z).eq_or_lt with h | h
  · have hs := lambertW_spec hz.le
    rw [← h, zero_mul] at hs
    linarith
  · exact h

/-! ### The prior terms and the objective -/

/-- The prior terms of the update: one quadratic term in `ρ = log v` per mixture component, with
responsibility `p_k ≥ 0`, mean `μ_k` and variance `σ_k² > 0`. -/
structure Prior (K : Type*) [Fintype K] where
  weight : K → ℝ
  mean : K → ℝ
  var : K → ℝ
  weight_nonneg : ∀ k, 0 ≤ weight k
  var_pos : ∀ k, 0 < var k

namespace Prior

variable {K : Type*} [Fintype K] (P : Prior K)

/-- `A = Σ_k p_k/σ_k²`. -/
def A : ℝ := ∑ k, P.weight k / P.var k

/-- `B = Σ_k p_k μ_k/σ_k²`. -/
def B : ℝ := ∑ k, P.weight k * P.mean k / P.var k

/-- `C = Σ_k p_k μ_k²/σ_k²`. -/
def C : ℝ := ∑ k, P.weight k * P.mean k ^ 2 / P.var k

/-- `c = (B − M)/A`. -/
def shift (M : ℝ) : ℝ := (P.B - M) / P.A

/-- The prior mean `μ̄ = B/A`. -/
def center : ℝ := P.B / P.A

/-- Every component mean moved by `δ`. -/
def move (δ : ℝ) : Prior K where
  weight := P.weight
  mean k := P.mean k + δ
  var := P.var
  weight_nonneg := P.weight_nonneg
  var_pos := P.var_pos

end Prior

variable {K : Type*} [Fintype K] (P : Prior K)

/-- The objective `Q(ρ) = −T e^{−ρ} − Mρ − Σ_k p_k (ρ − μ_k)²/(2σ_k²)`. -/
def Q (T M ρ : ℝ) : ℝ :=
  -T * exp (-ρ) - M * ρ - ∑ k, P.weight k * (ρ - P.mean k) ^ 2 / (2 * P.var k)

/-- `Q′(ρ) = T e^{−ρ} − M − (Aρ − B)`. -/
def dQ (T M ρ : ℝ) : ℝ := T * exp (-ρ) - M - (P.A * ρ - P.B)

theorem prior_sum (ρ : ℝ) :
    ∑ k, P.weight k * (ρ - P.mean k) ^ 2 / (2 * P.var k) =
      P.A * ρ ^ 2 / 2 - P.B * ρ + P.C / 2 := by
  unfold Prior.A Prior.B Prior.C
  rw [sum_mul, sum_div, sum_mul, sum_div, ← sum_sub_distrib, ← sum_add_distrib]
  refine sum_congr rfl fun k _ => ?_
  have := (P.var_pos k).ne'
  field_simp
  ring

theorem hasDerivAt_Q (T M ρ : ℝ) : HasDerivAt (Q P T M) (dQ P T M ρ) ρ := by
  have h : Q P T M = fun x => -T * exp (-x) - M * x - (P.A * x ^ 2 / 2 - P.B * x + P.C / 2) :=
    funext fun x => by rw [Q, prior_sum]
  rw [h]
  have h1 := ((hasDerivAt_neg ρ).exp).const_mul (-T)
  have h2 := (hasDerivAt_id' ρ).const_mul M
  have h3 := ((((hasDerivAt_pow 2 ρ).const_mul P.A).div_const 2).sub
    ((hasDerivAt_id' ρ).const_mul P.B)).add_const (P.C / 2)
  refine ((h1.sub h2).sub h3).congr_deriv ?_
  unfold dQ
  norm_num
  ring

theorem hasDerivAt_dQ (T M ρ : ℝ) : HasDerivAt (dQ P T M) (-T * exp (-ρ) - P.A) ρ := by
  unfold dQ
  have h1 := ((hasDerivAt_neg ρ).exp).const_mul T
  have h2 := ((hasDerivAt_id' ρ).const_mul P.A).sub_const P.B
  refine ((h1.sub_const M).sub h2).congr_deriv ?_
  ring

theorem dQ_eq (hA : P.A ≠ 0) (T M ρ : ℝ) : dQ P T M ρ = T * exp (-ρ) - P.A * (ρ - P.shift M) := by
  unfold dQ Prior.shift
  field_simp
  ring

/-- `Q′` is strictly decreasing; this uses `A > 0` and `T ≥ 0`. -/
theorem dQ_strictAnti (hA : 0 < P.A) {T : ℝ} (hT : 0 ≤ T) (M : ℝ) : StrictAnti (dQ P T M) := by
  intro x y hxy
  unfold dQ
  have h1 : T * exp (-y) ≤ T * exp (-x) :=
    mul_le_mul_of_nonneg_left (exp_le_exp.2 (by linarith)) hT
  have h2 := mul_lt_mul_of_pos_left hxy hA
  linarith

/-! ### Part 1: the maximizer -/

/-- **The update** `ρ̂ = c + W((T/A)e^{−c})`. -/
def update (T M : ℝ) : ℝ := P.shift M + lambertW (T / P.A * exp (-P.shift M))

/-- **The excess `w = ρ̂ − c`** is the unique positive solution of `w e^w = (T/A)e^{−c}`. -/
theorem excess_spec (hA : 0 < P.A) {T : ℝ} (hT : 0 < T) (M : ℝ) :
    0 < update P T M - P.shift M ∧
      (update P T M - P.shift M) * exp (update P T M - P.shift M) = T / P.A * exp (-P.shift M) ∧
      ∀ w, 0 < w → w * exp w = T / P.A * exp (-P.shift M) → w = update P T M - P.shift M := by
  have hz : 0 < T / P.A * exp (-P.shift M) := mul_pos (div_pos hT hA) (exp_pos _)
  rw [show update P T M - P.shift M = lambertW (T / P.A * exp (-P.shift M)) by
    unfold update; ring]
  exact ⟨lambertW_pos hz, lambertW_spec hz.le, fun w hw h => (lambertW_unique hw.le h).symm⟩

/-- The stationarity condition at the update: `T e^{−ρ̂} = A(ρ̂ − c)`. -/
theorem reading_eq (hA : 0 < P.A) {T : ℝ} (hT : 0 < T) (M : ℝ) :
    T * exp (-update P T M) = P.A * (update P T M - P.shift M) := by
  obtain ⟨_, hspec, _⟩ := excess_spec P hA hT M
  have hA0 := hA.ne'
  have hρ : -update P T M = -P.shift M + -(update P T M - P.shift M) := by ring
  have e1 : T * exp (-P.shift M) =
      P.A * ((update P T M - P.shift M) * exp (update P T M - P.shift M)) := by
    rw [hspec]
    field_simp
  rw [hρ, exp_add]
  calc T * (exp (-P.shift M) * exp (-(update P T M - P.shift M)))
      = (T * exp (-P.shift M)) * exp (-(update P T M - P.shift M)) := by ring
    _ = P.A * (update P T M - P.shift M) *
          (exp (update P T M - P.shift M) * exp (-(update P T M - P.shift M))) := by
        rw [e1]
        ring
    _ = _ := by rw [← exp_add, add_neg_cancel, exp_zero, mul_one]

/-- **The update is a stationary point.** -/
theorem update_stationary (hA : 0 < P.A) {T : ℝ} (hT : 0 < T) (M : ℝ) :
    dQ P T M (update P T M) = 0 := by
  rw [dQ_eq P hA.ne', reading_eq P hA hT M, sub_self]

/-- **It is the only one.** -/
theorem stationary_unique (hA : 0 < P.A) {T : ℝ} (hT : 0 < T) {M ρ : ℝ}
    (h : dQ P T M ρ = 0) : ρ = update P T M :=
  (dQ_strictAnti P hA hT.le M).injective (h.trans (update_stationary P hA hT M).symm)

/-- **The update is the unique global maximizer.** -/
theorem update_max (hA : 0 < P.A) {T : ℝ} (hT : 0 < T) {M ρ : ℝ} (hne : ρ ≠ update P T M) :
    Q P T M ρ < Q P T M (update P T M) := by
  have hcont : ∀ a b : ℝ, ContinuousOn (Q P T M) (Set.Icc a b) := fun a b x _ =>
    (hasDerivAt_Q P T M x).continuousAt.continuousWithinAt
  have hstat := update_stationary P hA hT M
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · obtain ⟨ξ, hξ, hslope⟩ := exists_hasDerivAt_eq_slope (Q P T M) (dQ P T M) hlt (hcont _ _)
      (fun x _ => hasDerivAt_Q P T M x)
    have hpos := dQ_strictAnti P hA hT.le M hξ.2
    rw [hstat] at hpos
    rw [eq_div_iff (by linarith)] at hslope
    nlinarith [mul_pos hpos (sub_pos.2 hlt)]
  · obtain ⟨ξ, hξ, hslope⟩ := exists_hasDerivAt_eq_slope (Q P T M) (dQ P T M) hgt (hcont _ _)
      (fun x _ => hasDerivAt_Q P T M x)
    have hneg := dQ_strictAnti P hA hT.le M hξ.1
    rw [hstat] at hneg
    rw [eq_div_iff (by linarith)] at hslope
    nlinarith [mul_neg_of_neg_of_pos hneg (sub_pos.2 hgt)]

/-- **`Q` is strictly concave**, using `A > 0` and `T ≥ 0`. -/
theorem Q_strictConcave (hA : 0 < P.A) {T : ℝ} (hT : 0 ≤ T) (M : ℝ) :
    StrictConcaveOn ℝ Set.univ (Q P T M) := by
  refine StrictAntiOn.strictConcaveOn_of_deriv convex_univ
    (fun x _ => (hasDerivAt_Q P T M x).continuousAt.continuousWithinAt) ?_
  have hd : deriv (Q P T M) = dQ P T M := funext fun x => (hasDerivAt_Q P T M x).deriv
  rw [hd]
  exact (dQ_strictAnti P hA hT M).strictAntiOn _

/-- **The log form** `log T = log A + ρ̂ + log(ρ̂ − c)`. -/
theorem update_log (hA : 0 < P.A) {T : ℝ} (hT : 0 < T) (M : ℝ) :
    log T = log P.A + update P T M + log (update P T M - P.shift M) := by
  have h := reading_eq P hA hT M
  have hw := (excess_spec P hA hT M).1
  have hT' : T = P.A * (update P T M - P.shift M) * exp (update P T M) := by
    rw [← h, mul_assoc, ← exp_add, neg_add_cancel, exp_zero, mul_one]
  calc log T = log (P.A * (update P T M - P.shift M) * exp (update P T M)) := congrArg log hT'
    _ = _ := by
      rw [log_mul (mul_pos hA hw).ne' (exp_pos _).ne', log_mul hA.ne' hw.ne', log_exp]
      ring

/-- One component of weight one, mean `μ` and variance `s`. -/
def single (μ s : ℝ) (hs : 0 < s) : Prior Unit where
  weight _ := 1
  mean _ := μ
  var _ := s
  weight_nonneg _ := zero_le_one
  var_pos _ := hs

theorem single_A {μ s : ℝ} (hs : 0 < s) : (single μ s hs).A = 1 / s := by
  simp [Prior.A, single]

theorem single_B {μ s : ℝ} (hs : 0 < s) : (single μ s hs).B = μ / s := by
  simp [Prior.B, single]

/-- **One component and one channel:** `ρ̂ = μ − σ² + W(σ² T e^{σ² − μ})`. -/
theorem single_update {μ s : ℝ} (hs : 0 < s) (T : ℝ) :
    update (single μ s hs) T 1 = μ - s + lambertW (s * T * exp (s - μ)) := by
  have hc : (single μ s hs).shift 1 = μ - s := by
    rw [Prior.shift, single_A, single_B]
    field_simp
  rw [update, hc, single_A, neg_sub]
  congr 2
  field_simp

/-! ### Part 2: the chapter's equation, corrected -/

/-- **The stationarity condition in `u = α − ρ`.** With `α = log(T/A)` and `β = c − α`,
`Q′(ρ) = 0` exactly when `e^u + u + β = 0`. -/
theorem stationary_iff_root (hA : 0 < P.A) {T : ℝ} (hT : 0 < T) (M ρ : ℝ) :
    dQ P T M ρ = 0 ↔
      exp (log (T / P.A) - ρ) + (log (T / P.A) - ρ) + (P.shift M - log (T / P.A)) = 0 := by
  have hA0 := hA.ne'
  have e : exp (log (T / P.A) - ρ) + (log (T / P.A) - ρ) + (P.shift M - log (T / P.A)) =
      dQ P T M ρ / P.A := by
    rw [dQ_eq P hA0, exp_sub, exp_log (div_pos hT hA), exp_neg]
    field_simp
    ring
  rw [e, div_eq_zero_iff, or_iff_left hA0]

/-- **The equation `e^u + u + β = 0` has exactly one real root.** -/
theorem root_existsUnique (β : ℝ) : ∃! u, exp u + u + β = 0 := by
  have hmono : StrictMono (fun u => exp u + u + β) := fun x y h => by
    have := exp_lt_exp.2 h
    simp only
    linarith
  obtain ⟨u, hu⟩ : ∃ u, exp u + u + β = 0 := by
    have hcont : ContinuousOn (fun u => exp u + u + β) (Set.Icc (-|β| - 1) |β|) :=
      ((continuous_exp.add continuous_id).add continuous_const).continuousOn
    have hle : -|β| - 1 ≤ |β| := by linarith [abs_nonneg β]
    have hlo : exp (-|β| - 1) + (-|β| - 1) + β ≤ 0 := by
      have := exp_lt_one_iff.2 (by linarith [abs_nonneg β] : -|β| - 1 < 0)
      linarith [le_abs_self β]
    have hhi : 0 ≤ exp |β| + |β| + β := by linarith [exp_pos |β|, neg_abs_le β]
    obtain ⟨u, _, hu⟩ := intermediate_value_Icc hle hcont ⟨hlo, hhi⟩
    exact ⟨u, hu⟩
  exact ⟨u, hu, fun v hv => hmono.injective (hv.trans hu.symm)⟩

/-- The constant printed in (9.95): `α·(−M + Σ_k p_k μ_k²/σ_k²)/A`. -/
def printedBeta (T M : ℝ) : ℝ := log (T / P.A) * (-M + P.C) / P.A

/-- The prior of the erratum witness and of the first witness: one component, `μ = 0`, `σ² = 1`. -/
def unitPrior : Prior Unit := single 0 1 one_pos

theorem unitPrior_A : unitPrior.A = 1 := by simp [unitPrior, single, Prior.A]
theorem unitPrior_B : unitPrior.B = 0 := by simp [unitPrior, single, Prior.B]
theorem unitPrior_C : unitPrior.C = 0 := by simp [unitPrior, single, Prior.C]

/-- **The printed (9.95) is not the stationary point.** One component, `M = 1`, `μ = 0`, `σ² = 1`,
`T = e`: `α = 1`, the corrected `β` is `−2`, the printed `β` is `−1`, whose root `u = 0` puts `ρ` at
`1`, where `Q′(1) = −1`; so `ρ = 1` is not the update. -/
theorem printed_slip :
    unitPrior.shift 1 - log (exp 1 / unitPrior.A) = -2 ∧
      printedBeta unitPrior (exp 1) 1 = -1 ∧
      exp 0 + 0 + printedBeta unitPrior (exp 1) 1 = 0 ∧
      dQ unitPrior (exp 1) 1 (log (exp 1 / unitPrior.A) - 0) = -1 ∧
      log (exp 1 / unitPrior.A) - 0 ≠ update unitPrior (exp 1) 1 := by
  have hα : log (exp 1 / unitPrior.A) = 1 := by rw [unitPrior_A, div_one, log_exp]
  have hc : unitPrior.shift 1 = -1 := by
    rw [Prior.shift, unitPrior_A, unitPrior_B]
    norm_num
  have hp : printedBeta unitPrior (exp 1) 1 = -1 := by
    rw [printedBeta, hα, unitPrior_A, unitPrior_C]
    norm_num
  have hd : dQ unitPrior (exp 1) 1 (log (exp 1 / unitPrior.A) - 0) = -1 := by
    rw [hα, sub_zero, dQ, unitPrior_A, unitPrior_B, ← exp_add]
    norm_num
  refine ⟨by rw [hc, hα]; norm_num, hp, by rw [hp]; norm_num, hd, fun h => ?_⟩
  have := update_stationary unitPrior (by rw [unitPrior_A]; norm_num) (exp_pos 1) 1
  rw [← h, hd] at this
  norm_num at this

/-! ### Part 3: between the two estimates -/

/-- **Between the likelihood's maximizer and the prior mean.** With `M > 0`, `ρ̂` equals both when
`log(T/M) = μ̄` (and then `w = M/A`), and lies strictly between them when they differ. -/
theorem update_between (hA : 0 < P.A) {T M : ℝ} (hT : 0 < T) (hM : 0 < M) :
    (log (T / M) = P.center → update P T M = P.center ∧ update P T M - P.shift M = M / P.A) ∧
      (P.center < log (T / M) → P.center < update P T M ∧ update P T M < log (T / M)) ∧
      (log (T / M) < P.center → log (T / M) < update P T M ∧ update P T M < P.center) := by
  have hA0 := hA.ne'
  have hanti : StrictAnti (fun ρ => T * exp (-ρ) - M) := fun x y h => by
    have := mul_lt_mul_of_pos_left (exp_lt_exp.2 (neg_lt_neg h)) hT
    simp only
    linarith
  have hzero : T * exp (-log (T / M)) - M = 0 := by
    rw [exp_neg, exp_log (div_pos hT hM)]
    field_simp
    ring
  have key : T * exp (-update P T M) - M = P.A * (update P T M - P.center) := by
    have h := update_stationary P hA hT M
    have hAc : P.A * P.center = P.B := by
      unfold Prior.center
      field_simp
    unfold dQ at h
    rw [mul_sub, hAc]
    linarith
  have spos : P.center < update P T M → update P T M < log (T / M) := fun h => by
    have : (fun ρ => T * exp (-ρ) - M) (log (T / M)) <
        (fun ρ => T * exp (-ρ) - M) (update P T M) := by
      simp only
      rw [hzero, key]
      exact mul_pos hA (sub_pos.2 h)
    exact (StrictAnti.lt_iff_gt hanti).1 this
  have sneg : update P T M < P.center → log (T / M) < update P T M := fun h => by
    have : (fun ρ => T * exp (-ρ) - M) (update P T M) <
        (fun ρ => T * exp (-ρ) - M) (log (T / M)) := by
      simp only
      rw [hzero, key]
      exact mul_neg_of_pos_of_neg hA (sub_neg.2 h)
    exact (StrictAnti.lt_iff_gt hanti).1 this
  have szero : update P T M = P.center → update P T M = log (T / M) := fun h => by
    refine hanti.injective ?_
    show T * exp (-update P T M) - M = T * exp (-log (T / M)) - M
    rw [hzero, key, h, sub_self, mul_zero]
  refine ⟨fun he => ?_, fun hlt => ?_, fun hlt => ?_⟩
  · have hu : update P T M = P.center := by
      rcases lt_trichotomy (update P T M) P.center with h | h | h
      · linarith [sneg h]
      · exact h
      · linarith [spos h]
    refine ⟨hu, ?_⟩
    rw [hu, Prior.center, Prior.shift]
    field_simp
    ring
  · rcases lt_trichotomy (update P T M) P.center with h | h | h
    · linarith [sneg h]
    · linarith [szero h]
    · exact ⟨h, spos h⟩
  · rcases lt_trichotomy (update P T M) P.center with h | h | h
    · exact ⟨sneg h, h⟩
    · linarith [szero h]
    · linarith [spos h]

/-! ### Part 4: sharpness -/

/-- **The curvature at the update** is `−Q″(ρ̂) = A(1 + w) = A + T e^{−ρ̂}`: the prior contributes
`A` and the reading `A·w`. -/
theorem update_curvature (hA : 0 < P.A) {T : ℝ} (hT : 0 < T) (M : ℝ) :
    HasDerivAt (dQ P T M) (-(P.A * (1 + (update P T M - P.shift M)))) (update P T M) ∧
      P.A * (1 + (update P T M - P.shift M)) = P.A + T * exp (-update P T M) := by
  have h := reading_eq P hA hT M
  exact ⟨(hasDerivAt_dQ P T M _).congr_deriv (by linear_combination (-1 : ℝ) * h),
    by linear_combination (-1 : ℝ) * h⟩

/-! ### Part 5: response to the reading -/

/-- **The update follows the reading by less than the reading moves.** For `0 < T < T′`,
`0 < ρ̂(T′) − ρ̂(T) < log T′ − log T`. -/
theorem update_response (hA : 0 < P.A) {T T' : ℝ} (hT : 0 < T) (hTT : T < T') (M : ℝ) :
    0 < update P T' M - update P T M ∧ update P T' M - update P T M < log T' - log T := by
  have hT' : 0 < T' := hT.trans hTT
  have e := update_log P hA hT M
  have e' := update_log P hA hT' M
  have hw := (excess_spec P hA hT M).1
  have hw' := (excess_spec P hA hT' M).1
  have hlog := log_lt_log hT hTT
  have hgt : update P T M < update P T' M := by
    by_contra hle
    rw [not_lt] at hle
    have := log_le_log hw' (by linarith : update P T' M - P.shift M ≤ update P T M - P.shift M)
    linarith
  refine ⟨sub_pos.2 hgt, ?_⟩
  have := log_lt_log hw (by linarith : update P T M - P.shift M < update P T' M - P.shift M)
  linarith

theorem move_A (δ : ℝ) : (P.move δ).A = P.A := rfl

theorem move_B (δ : ℝ) : (P.move δ).B = P.B + δ * P.A := by
  simp only [Prior.B, Prior.A, Prior.move]
  rw [mul_sum, ← sum_add_distrib]
  refine sum_congr rfl fun k _ => ?_
  ring

/-- **A common shift.** Replacing `T` by `T e^δ` and every `μ_k` by `μ_k + δ` moves the update by
exactly `δ`. -/
theorem update_move (hA : 0 < P.A) (T M δ : ℝ) :
    update (P.move δ) (T * exp δ) M = update P T M + δ := by
  have hc : (P.move δ).shift M = P.shift M + δ := by
    unfold Prior.shift
    rw [move_B, move_A]
    field_simp
    ring
  have hz : T * exp δ / P.A * exp (-(P.shift M + δ)) = T / P.A * exp (-P.shift M) := by
    rw [neg_add, exp_add,
      show T * exp δ / P.A * (exp (-P.shift M) * exp (-δ)) =
        T / P.A * exp (-P.shift M) * (exp δ * exp (-δ)) by ring,
      ← exp_add, add_neg_cancel, exp_zero, mul_one]
  unfold update
  rw [hc, move_A, hz]
  ring

/-- **The gain.** As a function of `s = log T`, the update has derivative `w/(1 + w)`: the reading
has gain `w/(1 + w)` and the prior mean `1/(1 + w)`. -/
theorem update_gain (hA : 0 < P.A) (M s : ℝ) :
    HasDerivAt (fun s => update P (exp s) M)
      ((update P (exp s) M - P.shift M) / (1 + (update P (exp s) M - P.shift M))) s := by
  have hmono : ∀ x y : ℝ, x < y →
      0 < update P (exp y) M - update P (exp x) M ∧
        update P (exp y) M - update P (exp x) M < y - x := fun x y h => by
    have := update_response P hA (exp_pos x) (exp_lt_exp.2 h) M
    rwa [log_exp, log_exp] at this
  have hlip : LipschitzWith 1 (fun s => update P (exp s) M) :=
    LipschitzWith.of_dist_le_mul fun x y => by
      rw [NNReal.coe_one, one_mul, Real.dist_eq, Real.dist_eq]
      rcases lt_trichotomy x y with h | h | h
      · have := hmono x y h
        rw [abs_sub_comm, abs_of_pos this.1, abs_sub_comm, abs_of_pos (sub_pos.2 h)]
        exact this.2.le
      · subst h
        simp
      · have := hmono y x h
        rw [abs_of_pos this.1, abs_of_pos (sub_pos.2 h)]
        exact this.2.le
  have hw := (excess_spec P hA (exp_pos s) M).1
  have hf : HasDerivAt (fun ρ => log P.A + ρ + log (ρ - P.shift M))
      (1 + 1 / (update P (exp s) M - P.shift M)) (update P (exp s) M) :=
    ((hasDerivAt_id' (update P (exp s) M)).const_add (log P.A)).add
      (((hasDerivAt_id' (update P (exp s) M)).sub_const (P.shift M)).log hw.ne')
  have hinv := HasDerivAt.of_local_left_inverse hlip.continuous.continuousAt hf
    (add_pos one_pos (one_div_pos.2 hw)).ne'
    (Filter.Eventually.of_forall fun y => by
      have := update_log P hA (exp_pos y) M
      rw [log_exp] at this
      exact this.symm)
  exact hinv.congr_deriv (by
    rw [one_add_div hw.ne', inv_div, add_comm (update P (exp s) M - P.shift M) 1])

/-! ### Part 6: witnesses -/

/-- **The first witness.** One component, `M = 1`, `μ = 0`, `σ² = 1`, `T = 2e`: `c = −1`, `w = 2`,
`ρ̂ = 1`, curvature `3`; the two estimates are `1 + log 2` and `0`. -/
theorem witness_one :
    unitPrior.shift 1 = -1 ∧ update unitPrior (2 * exp 1) 1 = 1 ∧
      update unitPrior (2 * exp 1) 1 - unitPrior.shift 1 = 2 ∧
      unitPrior.A * (1 + (update unitPrior (2 * exp 1) 1 - unitPrior.shift 1)) = 3 ∧
      log (2 * exp 1 / 1) = 1 + log 2 ∧ unitPrior.center = 0 := by
  have hc : unitPrior.shift 1 = -1 := by
    rw [Prior.shift, unitPrior_A, unitPrior_B]
    norm_num
  have hW : lambertW (2 * exp 1 / unitPrior.A * exp (-unitPrior.shift 1)) = 2 := by
    rw [unitPrior_A, hc]
    refine lambertW_unique (by norm_num) ?_
    rw [neg_neg, div_one, mul_assoc, ← exp_add]
    norm_num
  have hu : update unitPrior (2 * exp 1) 1 = 1 := by
    rw [update, hW, hc]
    norm_num
  refine ⟨hc, hu, by rw [hu, hc]; norm_num, by rw [unitPrior_A, hu, hc]; norm_num, ?_, ?_⟩
  · rw [div_one, log_mul two_ne_zero (exp_pos 1).ne', log_exp]
    ring
  · rw [Prior.center, unitPrior_A, unitPrior_B]
    norm_num

/-- The prior of the second witness: two components with `p = (1/2, 1/2)`, `μ = (0, 2)` and
`σ² = (1, 1/3)`. -/
def pairPrior : Prior Bool where
  weight _ := 1 / 2
  mean b := if b then 2 else 0
  var b := if b then 1 / 3 else 1
  weight_nonneg _ := by norm_num
  var_pos b := by cases b <;> norm_num

/-- **The second witness.** `M = 2`, `T = 4e^{5/2}`: `A = 2`, `B = 3`, `c = 1/2`, `w = 2`,
`ρ̂ = 5/2`, curvature `6`; the two estimates are `5/2 + log 2` and `3/2`. -/
theorem witness_two :
    pairPrior.A = 2 ∧ pairPrior.B = 3 ∧ pairPrior.shift 2 = 1 / 2 ∧
      update pairPrior (4 * exp (5 / 2)) 2 = 5 / 2 ∧
      update pairPrior (4 * exp (5 / 2)) 2 - pairPrior.shift 2 = 2 ∧
      pairPrior.A * (1 + (update pairPrior (4 * exp (5 / 2)) 2 - pairPrior.shift 2)) = 6 ∧
      log (4 * exp (5 / 2) / 2) = 5 / 2 + log 2 ∧ pairPrior.center = 3 / 2 := by
  have hA : pairPrior.A = 2 := by
    simp only [Prior.A, pairPrior, Fintype.sum_bool]
    norm_num
  have hB : pairPrior.B = 3 := by
    simp only [Prior.B, pairPrior, Fintype.sum_bool]
    norm_num
  have hc : pairPrior.shift 2 = 1 / 2 := by
    rw [Prior.shift, hA, hB]
    norm_num
  have hW : lambertW (4 * exp (5 / 2) / pairPrior.A * exp (-pairPrior.shift 2)) = 2 := by
    rw [hA, hc]
    refine lambertW_unique (by norm_num) ?_
    rw [show (4 : ℝ) * exp (5 / 2) / 2 * exp (-(1 / 2)) = 2 * (exp (5 / 2) * exp (-(1 / 2))) by
      ring, ← exp_add]
    norm_num
  have hu : update pairPrior (4 * exp (5 / 2)) 2 = 5 / 2 := by
    rw [update, hW, hc]
    norm_num
  refine ⟨hA, hB, hc, hu, by rw [hu, hc]; norm_num, by rw [hA, hu, hc]; norm_num, ?_, ?_⟩
  · rw [show (4 : ℝ) * exp (5 / 2) / 2 = 2 * exp (5 / 2) by ring,
      log_mul two_ne_zero (exp_pos _).ne', log_exp]
    ring
  · rw [Prior.center, hA, hB]

#print axioms lambertW_spec
#print axioms lambertW_unique
#print axioms excess_spec
#print axioms update_stationary
#print axioms stationary_unique
#print axioms update_max
#print axioms Q_strictConcave
#print axioms update_log
#print axioms single_update
#print axioms stationary_iff_root
#print axioms root_existsUnique
#print axioms printed_slip
#print axioms update_between
#print axioms update_curvature
#print axioms update_response
#print axioms update_move
#print axioms update_gain
#print axioms witness_one
#print axioms witness_two

end

end TimeFrequency.LogPowerUpdate
