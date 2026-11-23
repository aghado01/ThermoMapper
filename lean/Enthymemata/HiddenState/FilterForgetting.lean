import Enthymemata.HiddenState.LogOddsMaps
import Enthymemata.HiddenState.PathSums
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.SpecialFunctions.Sigmoid
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases

/-!
# The two-state filter forgets at rate τ, and no faster bound holds (S24, S25)

**S24.** `endMass` is the total weight of the paths through sites `0, …, n` ending in a state,
with the prior at site 0, the observation weights `g_s` after, and the transition matrix between.
* `log_endMass`: its log-odds obey the recursion `ℓ_t = f(ℓ_{t−1}) + λ_t` (`filt`). The recursion
  is conditioning: a finite-sum identity, through the forward products of `PathSums`.
* `abs_filt_sub_le_pow`, `abs_filt_sub_le_diam`: two runs over the same evidence from starts `a`,
  `b` differ after `k` steps by at most `τ^k·|a − b|`, and after `k + 1` steps by at most `Δ·τ^k`.
  `restart_forgetting`: a filter restarted `k + 1` steps back from any prior is within `Δ·τ^k` of
  the full-history filter. `abs_forecast_sub_le`: their forecasts `f(ℓ)` agree within `Δ·τ^k`.
* `abs_sigmoid_sub_le`: `|σ(a) − σ(b)| ≤ |a − b|/4`. `bernoulliKL_sigmoid_le`: the Kullback–Leibler
  divergence from Bernoulli `σ(a)` to Bernoulli `σ(b)` is at most `(a − b)²/8`; it equals the
  Bregman divergence of the softplus `log(1 + e^θ)`. `restart_sigmoid`, `restart_bernoulliKL`:
  the cut moves the posterior probability by at most `Δ·τ^k/4` and costs at most `Δ²·τ^(2k)/8`
  nats of expected log loss (`bernoulliKL_eq_excess_logLoss`).
* `fig146_check`: Figure 14.6's chain has `λ₂ = 0.45`, `Δ = log 19`, `τ ∈ (0.62678, 0.62679)` and
  `Δ·τ⁹ ∈ (0.0439, 0.0440)`.

**S25.** `filt_sharp_fixed`, `filt_sharp_hasDerivAt`: under the constant evidence
`λ = ℓ* − f(ℓ*)` the point `ℓ*` is fixed and the `k`-step map has derivative of absolute value `τ^k`
there. `rate_sharp`, `no_faster_bound`, `no_faster_lipschitz`: for `0 ≤ ρ < τ` no bound `C·ρ^k`,
start-free or Lipschitz, holds for all sequences and starts. `zeroTransition_no_forgetting`: with
`p00 = 1` two starts and one sequence leave posterior probabilities `1 − ε` apart after any `k`.
-/

open Real Finset Filter Topology

namespace HiddenState

variable {p00 p11 : ℝ}

/-! ### The recursion is conditioning -/

/-- The transition matrix `P = [[p00, p01], [p10, p11]]`, the same at every step. -/
def transition (p00 p11 : ℝ) : ℕ → Fin 2 → Fin 2 → ℝ :=
  fun _ => ![![p00, 1 - p00], ![1 - p11, p11]]

/-- The log-odds `log(g(1)/g(0))` of a weight on `{0, 1}`. -/
noncomputable def logOdds (g : Fin 2 → ℝ) : ℝ :=
  log (g 1 / g 0)

/-- The filter recursion `ℓ_t = f(ℓ_{t−1}) + λ_t` started at `ℓ_0 = a`. -/
noncomputable def filt (p00 p11 : ℝ) (lam : ℕ → ℝ) (a : ℝ) : ℕ → ℝ
  | 0 => a
  | t + 1 => predict p00 p11 (filt p00 p11 lam a t) + lam (t + 1)

theorem filt_zero (lam : ℕ → ℝ) (a : ℝ) : filt p00 p11 lam a 0 = a := rfl

theorem filt_succ (lam : ℕ → ℝ) (a : ℝ) (t : ℕ) :
    filt p00 p11 lam a (t + 1) = predict p00 p11 (filt p00 p11 lam a t) + lam (t + 1) := rfl

/-- The total weight of the paths through sites `0, …, n` that end in state `j`. -/
noncomputable def endMass (p00 p11 : ℝ) (w : ℕ → Fin 2 → ℝ) (n : ℕ) (j : Fin 2) : ℝ :=
  ∑ x : Fin (n + 1) → Fin 2,
    pathWeight w (transition p00 p11) n x * if x (Fin.last n) = j then 1 else 0

theorem endMass_eq_fwd (w : ℕ → Fin 2 → ℝ) (n : ℕ) (j : Fin 2) :
    endMass p00 p11 w n j = fwd w (transition p00 p11) n j := by
  refine (sum_pathWeight_mul w _ n (fun k => if k = j then 1 else 0)).trans ?_
  simp

theorem transition_pos (hp : ChainParams p00 p11) (k : ℕ) (i j : Fin 2) :
    0 < transition p00 p11 k i j := by
  obtain ⟨h0, h0', h1, h1'⟩ := hp
  fin_cases i <;> fin_cases j <;> simp [transition] <;> linarith

theorem fwd_two (w : ℕ → Fin 2 → ℝ) (M : ℕ → Fin 2 → Fin 2 → ℝ) (n : ℕ) (j : Fin 2) :
    fwd w M (n + 1) j =
      (fwd w M n 0 * M (n + 1) 0 j + fwd w M n 1 * M (n + 1) 1 j) * w (n + 1) j := by
  simp only [fwd, Fin.sum_univ_two]

theorem fwd_pos (hp : ChainParams p00 p11) {w : ℕ → Fin 2 → ℝ} (hw : ∀ s j, 0 < w s j)
    (n : ℕ) (j : Fin 2) : 0 < fwd w (transition p00 p11) n j := by
  induction n generalizing j with
  | zero => exact hw 0 j
  | succ n ih =>
    rw [fwd_two]
    exact mul_pos (add_pos (mul_pos (ih 0) (transition_pos hp _ 0 j))
      (mul_pos (ih 1) (transition_pos hp _ 1 j))) (hw _ j)

/-- One conditioning step in log-odds. -/
theorem log_step (hp : ChainParams p00 p11) {a0 a1 g0 g1 : ℝ} (ha0 : 0 < a0) (ha1 : 0 < a1)
    (hg0 : 0 < g0) (hg1 : 0 < g1) :
    log ((a0 * (1 - p00) + a1 * p11) * g1 / ((a0 * p00 + a1 * (1 - p11)) * g0)) =
      predict p00 p11 (log (a1 / a0)) + log (g1 / g0) := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  have hr : 0 < a1 / a0 := div_pos ha1 ha0
  have hN : 0 < 1 - p00 + p11 * (a1 / a0) := add_pos hA (mul_pos hB hr)
  have hM : 0 < p00 + (1 - p11) * (a1 / a0) := add_pos hC (mul_pos hD hr)
  have hX : 0 < a0 * (1 - p00) + a1 * p11 := add_pos (mul_pos ha0 hA) (mul_pos ha1 hB)
  have hY : 0 < a0 * p00 + a1 * (1 - p11) := add_pos (mul_pos ha0 hC) (mul_pos ha1 hD)
  unfold predict mob
  rw [exp_log hr, ← log_mul (div_pos hN hM).ne' (div_pos hg1 hg0).ne']
  congr 1
  field_simp

/-- **S24, conditioning.** The log-odds of the path weight ending in 1 over ending in 0 is the
filter recursion, started at the prior's log-odds and driven by the observations' log-odds. -/
theorem log_endMass (hp : ChainParams p00 p11) {w : ℕ → Fin 2 → ℝ} (hw : ∀ s j, 0 < w s j)
    (n : ℕ) :
    log (endMass p00 p11 w n 1 / endMass p00 p11 w n 0) =
      filt p00 p11 (fun s => logOdds (w s)) (logOdds (w 0)) n := by
  simp only [endMass_eq_fwd]
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [fwd_two, fwd_two]
    simp only [transition, Matrix.cons_val_zero, Matrix.cons_val_one]
    rw [log_step hp (fwd_pos hp hw n 0) (fwd_pos hp hw n 1) (hw _ 0) (hw _ 1), ih]
    rfl

/-! ### Forgetting -/

/-- **S24, forgetting.** `|ℓ_k(a) − ℓ_k(b)| ≤ τ^k·|a − b|`. -/
theorem abs_filt_sub_le_pow (hp : ChainParams p00 p11) (lam : ℕ → ℝ) (a b : ℝ) (k : ℕ) :
    |filt p00 p11 lam a k - filt p00 p11 lam b k| ≤ chainRate p00 p11 ^ k * |a - b| := by
  induction k with
  | zero => simp [filt_zero]
  | succ k ih =>
    rw [filt_succ, filt_succ, add_sub_add_right_eq_sub]
    calc _ ≤ chainRate p00 p11 * |filt p00 p11 lam a k - filt p00 p11 lam b k| :=
          abs_predict_sub_le hp _ _
      _ ≤ chainRate p00 p11 * (chainRate p00 p11 ^ k * |a - b|) :=
          mul_le_mul_of_nonneg_left ih (chainRate_nonneg hp)
      _ = _ := by ring

/-- **S24, forgetting free of the starts.** `|ℓ_{k+1}(a) − ℓ_{k+1}(b)| ≤ Δ·τ^k`. -/
theorem abs_filt_sub_le_diam (hp : ChainParams p00 p11) (lam : ℕ → ℝ) (a b : ℝ) (k : ℕ) :
    |filt p00 p11 lam a (k + 1) - filt p00 p11 lam b (k + 1)| ≤
      chainDiam p00 p11 * chainRate p00 p11 ^ k := by
  induction k with
  | zero =>
    rw [filt_succ, filt_succ, add_sub_add_right_eq_sub, pow_zero, mul_one]
    exact abs_predict_sub_le_diam hp _ _
  | succ k ih =>
    rw [filt_succ, filt_succ (t := k + 1), add_sub_add_right_eq_sub]
    calc _ ≤ chainRate p00 p11 * |filt p00 p11 lam a (k + 1) - filt p00 p11 lam b (k + 1)| :=
          abs_predict_sub_le hp _ _
      _ ≤ chainRate p00 p11 * (chainDiam p00 p11 * chainRate p00 p11 ^ k) :=
          mul_le_mul_of_nonneg_left ih (chainRate_nonneg hp)
      _ = _ := by ring

/-- Running `m + k` steps is running `k` steps from the state after `m`. -/
theorem filt_add (lam : ℕ → ℝ) (a : ℝ) (m k : ℕ) :
    filt p00 p11 lam a (m + k) = filt p00 p11 (fun s => lam (m + s)) (filt p00 p11 lam a m) k := by
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [← add_assoc, filt_succ, filt_succ, ih]
    rfl

/-- **S24, restarts.** A filter restarted `k + 1` steps back from any prior `c` agrees with the
full-history filter within `Δ·τ^k`, on every observation sequence. -/
theorem restart_forgetting (hp : ChainParams p00 p11) (lam : ℕ → ℝ) (ℓ₀ c : ℝ) (m k : ℕ) :
    |filt p00 p11 lam ℓ₀ (m + (k + 1)) - filt p00 p11 (fun s => lam (m + s)) c (k + 1)| ≤
      chainDiam p00 p11 * chainRate p00 p11 ^ k := by
  rw [filt_add]
  exact abs_filt_sub_le_diam hp _ _ _ k

/-- **S24, forecasts.** The next-state forecasts `f(ℓ_k)` of two runs agree within `Δ·τ^k`. -/
theorem abs_forecast_sub_le (hp : ChainParams p00 p11) (lam : ℕ → ℝ) (a b : ℝ) (k : ℕ) :
    |predict p00 p11 (filt p00 p11 lam a k) - predict p00 p11 (filt p00 p11 lam b k)| ≤
      chainDiam p00 p11 * chainRate p00 p11 ^ k := by
  cases k with
  | zero => simpa [filt_zero] using abs_predict_sub_le_diam hp a b
  | succ k =>
    calc _ ≤ chainRate p00 p11 * |filt p00 p11 lam a (k + 1) - filt p00 p11 lam b (k + 1)| :=
          abs_predict_sub_le hp _ _
      _ ≤ chainRate p00 p11 * (chainDiam p00 p11 * chainRate p00 p11 ^ k) :=
          mul_le_mul_of_nonneg_left (abs_filt_sub_le_diam hp lam a b k) (chainRate_nonneg hp)
      _ = _ := by ring

/-! ### Probabilities and loss -/

/-- **S24.** The logistic function is `1/4`-Lipschitz. -/
theorem abs_sigmoid_sub_le (a b : ℝ) : |sigmoid a - sigmoid b| ≤ |a - b| / 4 := by
  have h := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (s := Set.univ) (C := 1 / 4)
    (fun x _ => (hasDerivAt_sigmoid x).hasDerivWithinAt)
    (fun x _ => by
      rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (sigmoid_nonneg x)
        (sub_nonneg.2 (sigmoid_le_one x)))]
      nlinarith [sq_nonneg (sigmoid x - 1 / 2)])
    convex_univ (Set.mem_univ b) (Set.mem_univ a)
  simp only [Real.norm_eq_abs] at h
  linarith

/-- The softplus `log(1 + e^θ)`, the Bernoulli log-partition function. -/
noncomputable def softplus (θ : ℝ) : ℝ :=
  log (1 + exp θ)

theorem softplus_neg (x : ℝ) : softplus (-x) = -x + softplus x := by
  unfold softplus
  have h : 1 + exp (-x) = exp (-x) * (1 + exp x) := by
    rw [mul_add, mul_one, ← exp_add, neg_add_cancel, exp_zero, add_comm]
  rw [h, log_mul (exp_pos _).ne' (by positivity), log_exp]

theorem log_sigmoid (x : ℝ) : log (sigmoid x) = x - softplus x := by
  rw [sigmoid_def, log_inv]
  have h := softplus_neg x
  unfold softplus at h ⊢
  rw [h]
  ring

theorem log_one_sub_sigmoid (x : ℝ) : log (1 - sigmoid x) = -softplus x := by
  rw [← sigmoid_neg, log_sigmoid, softplus_neg]
  ring

theorem hasDerivAt_softplus (x : ℝ) : HasDerivAt softplus (sigmoid x) x := by
  have h := ((hasDerivAt_exp x).const_add 1).log (by positivity : (0 : ℝ) < 1 + exp x).ne'
  refine h.congr_deriv ?_
  rw [sigmoid_def, exp_neg]
  field_simp
  ring

/-- The Kullback–Leibler divergence from Bernoulli `p` to Bernoulli `q`. -/
noncomputable def bernoulliKL (p q : ℝ) : ℝ :=
  p * log (p / q) + (1 - p) * log ((1 - p) / (1 - q))

/-- The divergence is the expected excess log loss of predicting with `q` when `p` is the truth. -/
theorem bernoulliKL_eq_excess_logLoss {p q : ℝ} (hp0 : 0 < p) (hp1 : p < 1) (hq0 : 0 < q)
    (hq1 : q < 1) :
    bernoulliKL p q =
      (-p * log q - (1 - p) * log (1 - q)) - (-p * log p - (1 - p) * log (1 - p)) := by
  unfold bernoulliKL
  rw [log_div hp0.ne' hq0.ne', log_div (by linarith) (by linarith)]
  ring

/-- Between logistic probabilities the divergence is the softplus Bregman divergence. -/
theorem bernoulliKL_sigmoid (a b : ℝ) :
    bernoulliKL (sigmoid a) (sigmoid b) = softplus b - softplus a - sigmoid a * (b - a) := by
  unfold bernoulliKL
  have ha := sigmoid_pos a
  have hb := sigmoid_pos b
  have ha1 : 0 < 1 - sigmoid a := sub_pos.2 (sigmoid_lt_one a)
  have hb1 : 0 < 1 - sigmoid b := sub_pos.2 (sigmoid_lt_one b)
  rw [log_div ha.ne' hb.ne', log_div ha1.ne' hb1.ne', log_sigmoid, log_sigmoid,
    log_one_sub_sigmoid, log_one_sub_sigmoid]
  ring

/-- The softplus Bregman divergence is at most `(b − a)²/8`, since `σ` is `1/4`-Lipschitz. -/
theorem softplus_bregman_le (a b : ℝ) :
    softplus b - softplus a - sigmoid a * (b - a) ≤ (b - a) ^ 2 / 8 := by
  set D : ℝ → ℝ := fun y => softplus y - softplus a - sigmoid a * (y - a) - (y - a) ^ 2 / 8
  set D' : ℝ → ℝ := fun y => sigmoid y - sigmoid a - (y - a) / 4
  have hD : ∀ y, HasDerivAt D (D' y) y := fun y => by
    have h := (((hasDerivAt_softplus y).sub_const (softplus a)).sub
      (((hasDerivAt_id' y).sub_const a).const_mul (sigmoid a))).sub
      (((hasDerivAt_id' y).sub_const a).pow 2 |>.div_const 8)
    refine h.congr_deriv ?_
    simp only [D']
    ring
  have hcont : ∀ s, ContinuousOn D s := fun s y _ => (hD y).continuousAt.continuousWithinAt
  have hDa : D a = 0 := by simp [D]
  have hgoal : D b ≤ 0 := by
    rcases lt_trichotomy a b with hab | rfl | hab
    · obtain ⟨c, hc, hceq⟩ := exists_hasDerivAt_eq_slope D D' hab (hcont _) fun y _ => hD y
      have hlip := abs_sigmoid_sub_le c a
      rw [abs_of_pos (sub_pos.2 hc.1)] at hlip
      have hneg : D' c ≤ 0 := by
        simp only [D']
        linarith [le_abs_self (sigmoid c - sigmoid a)]
      rw [hDa, sub_zero, eq_div_iff (sub_pos.2 hab).ne'] at hceq
      nlinarith [sub_pos.2 hab]
    · exact hDa.le
    · obtain ⟨c, hc, hceq⟩ := exists_hasDerivAt_eq_slope D D' hab (hcont _) fun y _ => hD y
      have hlip := abs_sigmoid_sub_le c a
      rw [abs_of_neg (sub_neg.2 hc.2)] at hlip
      have hpos : 0 ≤ D' c := by
        simp only [D']
        linarith [neg_abs_le (sigmoid c - sigmoid a)]
      rw [hDa, zero_sub, eq_div_iff (sub_pos.2 hab).ne'] at hceq
      nlinarith [sub_pos.2 hab]
  simp only [D] at hgoal
  linarith

/-- **S24.** `KL(Bernoulli σ(a) ‖ Bernoulli σ(b)) ≤ (a − b)²/8`. -/
theorem bernoulliKL_sigmoid_le (a b : ℝ) :
    bernoulliKL (sigmoid a) (sigmoid b) ≤ (a - b) ^ 2 / 8 := by
  rw [bernoulliKL_sigmoid, show (a - b) ^ 2 = (b - a) ^ 2 by ring]
  exact softplus_bregman_le a b

/-- **S24, in probabilities.** Cutting the history to `k + 1` steps moves the posterior
probability of state 1 by at most `Δ·τ^k/4`. -/
theorem restart_sigmoid (hp : ChainParams p00 p11) (lam : ℕ → ℝ) (ℓ₀ c : ℝ) (m k : ℕ) :
    |sigmoid (filt p00 p11 lam ℓ₀ (m + (k + 1))) -
        sigmoid (filt p00 p11 (fun s => lam (m + s)) c (k + 1))| ≤
      chainDiam p00 p11 * chainRate p00 p11 ^ k / 4 := by
  have h := restart_forgetting hp lam ℓ₀ c m k
  have hs := abs_sigmoid_sub_le (filt p00 p11 lam ℓ₀ (m + (k + 1)))
    (filt p00 p11 (fun s => lam (m + s)) c (k + 1))
  linarith

/-- **S24, in loss.** Cutting the history to `k + 1` steps costs at most `Δ²·τ^(2k)/8` nats of
expected log loss on the state. -/
theorem restart_bernoulliKL (hp : ChainParams p00 p11) (lam : ℕ → ℝ) (ℓ₀ c : ℝ) (m k : ℕ) :
    bernoulliKL (sigmoid (filt p00 p11 lam ℓ₀ (m + (k + 1))))
        (sigmoid (filt p00 p11 (fun s => lam (m + s)) c (k + 1))) ≤
      chainDiam p00 p11 ^ 2 * chainRate p00 p11 ^ (2 * k) / 8 := by
  refine (bernoulliKL_sigmoid_le _ _).trans ?_
  have h := restart_forgetting hp lam ℓ₀ c m k
  have hsq := pow_le_pow_left₀ (abs_nonneg _) h 2
  rw [sq_abs] at hsq
  calc _ ≤ (chainDiam p00 p11 * chainRate p00 p11 ^ k) ^ 2 / 8 := by linarith
    _ = _ := by ring

/-! ### Figure 14.6's chain, `p00 = 0.95`, `p11 = 0.5` -/

theorem sqrt19_bounds : (4.3588 : ℝ) < √19 ∧ √19 < 4.3589 :=
  ⟨(Real.lt_sqrt (by norm_num)).2 (by norm_num), (Real.sqrt_lt' (by norm_num)).2 (by norm_num)⟩

set_option exponentiation.threshold 2000 in
/-- `log 19 ∈ (2.9441, 2.9445)`, from `2^1699 < 19^400` and `19^125 < 2^531`. -/
theorem log19_bounds : (2.9441 : ℝ) < log 19 ∧ log 19 < 2.9445 := by
  have h2l := Real.log_two_gt_d9
  have h2u := Real.log_two_lt_d9
  have hlo : (2 : ℝ) ^ 1699 < 19 ^ 400 := by norm_num
  have hhi : (19 : ℝ) ^ 125 < 2 ^ 531 := by norm_num
  have e1 := Real.log_lt_log (by positivity) hlo
  have e2 := Real.log_lt_log (by positivity) hhi
  rw [Real.log_pow, Real.log_pow] at e1 e2
  push_cast at e1 e2
  constructor <;> linarith

theorem chainRate_fig146 : chainRate (19 / 20) (1 / 2) = (√19 - 1) / (√19 + 1) := by
  rw [chainRate_eq, show (19 / 20 : ℝ) * (1 / 2) = 19 * (1 / 40) by norm_num,
    show (1 - 19 / 20 : ℝ) * (1 - 1 / 2) = 1 / 40 by norm_num,
    Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 19)]
  have hu : 0 < √(1 / 40 : ℝ) := Real.sqrt_pos.2 (by norm_num)
  have h19 := sqrt19_bounds
  rw [show √19 * √(1 / 40) - √(1 / 40) = (√19 - 1) * √(1 / 40) by ring,
    show √19 * √(1 / 40) + √(1 / 40) = (√19 + 1) * √(1 / 40) by ring, abs_mul,
    abs_of_pos hu, abs_of_pos (by linarith [h19.1] : 0 < √19 - 1)]
  field_simp

/-- **S24, check values.** Figure 14.6's chain: `λ₂ = 0.45`, `Δ = log 19 ∈ (2.9441, 2.9445)`,
`τ ∈ (0.62678, 0.62679)` and `Δ·τ⁹ ∈ (0.0439, 0.0440)`. -/
theorem fig146_check :
    (19 / 20 : ℝ) + 1 / 2 - 1 = 0.45 ∧ chainDiam (19 / 20) (1 / 2) = log 19 ∧
      (0.62678 : ℝ) < chainRate (19 / 20) (1 / 2) ∧ chainRate (19 / 20) (1 / 2) < 0.62679 ∧
      (0.0439 : ℝ) < chainDiam (19 / 20) (1 / 2) * chainRate (19 / 20) (1 / 2) ^ 9 ∧
      chainDiam (19 / 20) (1 / 2) * chainRate (19 / 20) (1 / 2) ^ 9 < 0.0440 := by
  obtain ⟨hs1, hs2⟩ := sqrt19_bounds
  obtain ⟨hl1, hl2⟩ := log19_bounds
  have hτ1 : (0.62678 : ℝ) < chainRate (19 / 20) (1 / 2) := by
    rw [chainRate_fig146, lt_div_iff₀ (by linarith)]
    linarith
  have hτ2 : chainRate (19 / 20) (1 / 2) < 0.62679 := by
    rw [chainRate_fig146, div_lt_iff₀ (by linarith)]
    linarith
  have hp1 := pow_lt_pow_left₀ hτ1 (by norm_num) (show 9 ≠ 0 by norm_num)
  have hp2 := pow_lt_pow_left₀ hτ2 (by linarith) (show 9 ≠ 0 by norm_num)
  rw [chainDiam_fig146]
  refine ⟨by norm_num, rfl, hτ1, hτ2, ?_, ?_⟩
  · calc (0.0439 : ℝ) < 2.9441 * 0.62678 ^ 9 := by norm_num
      _ < log 19 * chainRate (19 / 20) (1 / 2) ^ 9 :=
          mul_lt_mul'' hl1 hp1 (by norm_num) (by norm_num)
  · calc log 19 * chainRate (19 / 20) (1 / 2) ^ 9 < 2.9445 * 0.62679 ^ 9 :=
          mul_lt_mul'' hl2 hp2 (by linarith) (by positivity)
      _ < 0.0440 := by norm_num

/-! ### S25: the rate is sharp -/

/-- `mob′` as a function. -/
noncomputable def mobDeriv (A B C D : ℝ) (x : ℝ) : ℝ :=
  (B * C - A * D) * exp x / ((A + B * exp x) * (C + D * exp x))

section Sharp

variable {A B C D : ℝ}

theorem continuous_mobDeriv (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) :
    Continuous (mobDeriv A B C D) := by
  unfold mobDeriv
  refine Continuous.div (by fun_prop) (by fun_prop) fun x => ?_
  positivity

/-- Near `ℓ*` the map expands distances by at least any `ρ' < τ`. -/
theorem mob_lower_near_critical (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) {ρ' : ℝ}
    (hρ' : ρ' < rate A B C D) :
    ∃ δ > 0, ∀ x y, |x - critical A B C D| ≤ δ → |y - critical A B C D| ≤ δ →
      ρ' * |x - y| ≤ |mob A B C D x - mob A B C D y| := by
  set c := critical A B C D
  have hc : ρ' < |mobDeriv A B C D c| := by
    rw [mobDeriv, abs_deriv_mob_at_critical hA hB hC hD]
    exact hρ'
  have hev : ∀ᶠ x in 𝓝 c, ρ' < |mobDeriv A B C D x| :=
    continuousAt_const.eventually_lt (continuous_mobDeriv hA hB hC hD).abs.continuousAt hc
  obtain ⟨ε, hε, hball⟩ := Metric.eventually_nhds_iff.1 hev
  have key : ∀ x y, x < y → |x - c| ≤ ε / 2 → |y - c| ≤ ε / 2 →
      ρ' * |x - y| ≤ |mob A B C D x - mob A B C D y| := by
    intro x y hxy hx hy
    obtain ⟨z, hz, hzeq⟩ := exists_hasDerivAt_eq_slope (mob A B C D) (mobDeriv A B C D) hxy
      (fun t _ => (hasDerivAt_mob hA hB hC hD t).continuousAt.continuousWithinAt)
      (fun t _ => hasDerivAt_mob hA hB hC hD t)
    have hzc : dist z c < ε := by
      rw [Real.dist_eq, abs_lt]
      constructor <;> linarith [(abs_le.1 hx).1, (abs_le.1 hx).2, (abs_le.1 hy).1,
        (abs_le.1 hy).2, hz.1, hz.2]
    have hgt := hball hzc
    rw [hzeq, abs_div, abs_of_pos (sub_pos.2 hxy), lt_div_iff₀ (sub_pos.2 hxy)] at hgt
    rw [abs_sub_comm x y, abs_of_pos (sub_pos.2 hxy), abs_sub_comm]
    exact hgt.le
  refine ⟨ε / 2, half_pos hε, fun x y hx hy => ?_⟩
  rcases lt_trichotomy x y with hxy | rfl | hxy
  · exact key x y hxy hx hy
  · simp
  · rw [abs_sub_comm x y, abs_sub_comm (mob A B C D x)]
    exact key y x hxy hy hx

/-- Iterating the map shifted to fix `ℓ*` expands distances near `ℓ*` by at least `ρ'^k`. -/
theorem mob_iterate_lower (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) {ρ' : ℝ}
    (hρ0 : 0 ≤ ρ') (hρ' : ρ' < rate A B C D) :
    ∃ δ > 0, ∀ k x y, |x - critical A B C D| ≤ δ → |y - critical A B C D| ≤ δ →
      ρ' ^ k * |x - y| ≤
        |(fun z => mob A B C D z + (critical A B C D - mob A B C D (critical A B C D)))^[k] x -
          (fun z => mob A B C D z +
            (critical A B C D - mob A B C D (critical A B C D)))^[k] y| := by
  obtain ⟨δ, hδ, hlow⟩ := mob_lower_near_critical hA hB hC hD hρ'
  refine ⟨δ, hδ, fun k => ?_⟩
  set c := critical A B C D
  set F := fun z => mob A B C D z + (c - mob A B C D c)
  have hinv : ∀ x, |x - c| ≤ δ → |F x - c| ≤ δ := fun x hx => by
    have h := abs_mob_sub_le hA hB hC hD x c
    have h1 := rate_lt_one hA hB hC hD
    have h0 := rate_nonneg (A := A) (D := D) hB hC
    have : F x - c = mob A B C D x - mob A B C D c := by simp only [F]; ring
    rw [this]
    nlinarith [abs_nonneg (x - c)]
  induction k with
  | zero => intro x y _ _; simp
  | succ k ih =>
    intro x y hx hy
    rw [Function.iterate_succ_apply, Function.iterate_succ_apply]
    have h1 := ih (F x) (F y) (hinv x hx) (hinv y hy)
    have h2 := hlow x y hx hy
    have hFxy : F x - F y = mob A B C D x - mob A B C D y := by simp only [F]; ring
    rw [hFxy] at h1
    calc ρ' ^ (k + 1) * |x - y| = ρ' ^ k * (ρ' * |x - y|) := by ring
      _ ≤ ρ' ^ k * |mob A B C D x - mob A B C D y| :=
          mul_le_mul_of_nonneg_left h2 (pow_nonneg hρ0 k)
      _ ≤ _ := h1

end Sharp

/-- `ℓ* = ½·log(p00·p01/(p10·p11))`, where `|f′|` attains `τ`. -/
noncomputable def ellStar (p00 p11 : ℝ) : ℝ :=
  critical (1 - p00) p11 p00 (1 - p11)

theorem ellStar_eq (hp : ChainParams p00 p11) :
    ellStar p00 p11 = log (p00 * (1 - p00) / ((1 - p11) * p11)) / 2 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  rw [ellStar, critical_eq_half_log hA hB hC hD]
  congr 2
  ring

/-- The constant evidence `λ = ℓ* − f(ℓ*)` that makes `ℓ*` a fixed point. -/
noncomputable def sharpLam (p00 p11 : ℝ) : ℝ :=
  ellStar p00 p11 - predict p00 p11 (ellStar p00 p11)

theorem filt_const (c a : ℝ) (k : ℕ) :
    filt p00 p11 (fun _ => c) a k = (fun z => predict p00 p11 z + c)^[k] a := by
  induction k with
  | zero => rfl
  | succ k ih => rw [filt_succ, ih, Function.iterate_succ_apply']

/-- **S25.** Under `λ_t = ℓ* − f(ℓ*)` the point `ℓ*` is fixed. -/
theorem filt_sharp_fixed (k : ℕ) :
    filt p00 p11 (fun _ => sharpLam p00 p11) (ellStar p00 p11) k = ellStar p00 p11 := by
  rw [filt_const]
  exact Function.iterate_fixed (by simp [sharpLam]) k

/-- **S25.** The `k`-step map has derivative `f′(ℓ*)^k` at `ℓ*`, of absolute value `τ^k`. -/
theorem filt_sharp_hasDerivAt (hp : ChainParams p00 p11) (k : ℕ) :
    ∃ d, |d| = chainRate p00 p11 ∧
      HasDerivAt (fun a => filt p00 p11 (fun _ => sharpLam p00 p11) a k) (d ^ k)
        (ellStar p00 p11) ∧ |d ^ k| = chainRate p00 p11 ^ k := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  refine ⟨mobDeriv (1 - p00) p11 p00 (1 - p11) (ellStar p00 p11),
    abs_deriv_mob_at_critical hA hB hC hD, ?_, ?_⟩
  · have hF : HasDerivAt (fun z => predict p00 p11 z + sharpLam p00 p11)
        (mobDeriv (1 - p00) p11 p00 (1 - p11) (ellStar p00 p11)) (ellStar p00 p11) :=
      (hasDerivAt_mob hA hB hC hD _).add_const _
    have hfix : predict p00 p11 (ellStar p00 p11) + sharpLam p00 p11 = ellStar p00 p11 := by
      simp [sharpLam]
    have h := HasDerivAt.iterate _ hF hfix k
    have hfun : (fun a => filt p00 p11 (fun _ => sharpLam p00 p11) a k) =
        (fun z => predict p00 p11 z + sharpLam p00 p11)^[k] := funext fun a => filt_const _ a k
    rw [hfun]
    exact h
  · rw [abs_pow]
    exact congrArg (· ^ k) (abs_deriv_mob_at_critical hA hB hC hD)

/-- **S25, sharpness.** For `0 ≤ ρ < τ` there are two starts whose runs under the constant
evidence `ℓ* − f(ℓ*)` stay further apart than `C·ρ^k` at some `k`, for every `C`. -/
theorem rate_sharp (hp : ChainParams p00 p11) {ρ : ℝ} (hρ0 : 0 ≤ ρ) (hρ : ρ < chainRate p00 p11) :
    ∃ a b : ℝ, ∀ C : ℝ, ∃ k : ℕ, C * ρ ^ k <
      |filt p00 p11 (fun _ => sharpLam p00 p11) a k -
        filt p00 p11 (fun _ => sharpLam p00 p11) b k| := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  set ρ' := (ρ + chainRate p00 p11) / 2
  have hρ'pos : 0 < ρ' := by simp only [ρ']; linarith
  have hρρ' : ρ < ρ' := by simp only [ρ']; linarith
  obtain ⟨δ, hδ, hlow⟩ := mob_iterate_lower hA hB hC hD hρ'pos.le
    (show ρ' < rate (1 - p00) p11 p00 (1 - p11) by
      have e : chainRate p00 p11 = rate (1 - p00) p11 p00 (1 - p11) := rfl
      simp only [ρ']
      linarith)
  refine ⟨ellStar p00 p11 + δ, ellStar p00 p11 - δ, fun C => ?_⟩
  have hrun : ∀ k, ρ' ^ k * (2 * δ) ≤
      |filt p00 p11 (fun _ => sharpLam p00 p11) (ellStar p00 p11 + δ) k -
        filt p00 p11 (fun _ => sharpLam p00 p11) (ellStar p00 p11 - δ) k| := fun k => by
    rw [filt_const, filt_const]
    have h := hlow k (ellStar p00 p11 + δ) (ellStar p00 p11 - δ)
      (by simp [ellStar, abs_of_pos hδ]) (by simp [ellStar, abs_of_pos hδ])
    rw [show ellStar p00 p11 + δ - (ellStar p00 p11 - δ) = 2 * δ by ring,
      abs_of_pos (by linarith : (0 : ℝ) < 2 * δ)] at h
    exact h
  rcases le_or_gt C 0 with hC0 | hC0
  · refine ⟨0, ?_⟩
    have := hrun 0
    simp only [pow_zero, one_mul, mul_one] at this ⊢
    linarith
  · obtain ⟨k, hk⟩ := exists_pow_lt_of_lt_one (div_pos (by linarith : (0 : ℝ) < 2 * δ) hC0)
      ((div_lt_one hρ'pos).2 hρρ')
    refine ⟨k, lt_of_lt_of_le ?_ (hrun k)⟩
    have hpow : 0 < ρ' ^ k := pow_pos hρ'pos k
    rw [lt_div_iff₀ hC0, div_pow] at hk
    have hk' : C * ρ ^ k < 2 * δ * ρ' ^ k := by
      rw [div_mul_eq_mul_div, div_lt_iff₀ hpow] at hk
      linarith
    linarith

/-- **S25.** No start-free bound `C·ρ^k` on runs of `k + 1` steps, the range of
`abs_filt_sub_le_diam`, holds for all sequences and starts when `0 ≤ ρ < τ`. At `ρ = τ` it holds
with `C = Δ` (`succ_bound_at_rate`), so `τ` is the exact rate of the start-free bound. -/
theorem no_faster_bound (hp : ChainParams p00 p11) {ρ : ℝ} (hρ0 : 0 ≤ ρ)
    (hρ : ρ < chainRate p00 p11) :
    ¬ ∃ C : ℝ, ∀ (lam : ℕ → ℝ) (a b : ℝ) (k : ℕ),
      |filt p00 p11 lam a (k + 1) - filt p00 p11 lam b (k + 1)| ≤ C * ρ ^ k := by
  rintro ⟨C, hC⟩
  have hC0 : 0 ≤ C := by
    have := hC (fun _ => 0) 0 0 0
    simpa using this
  have hτ : 0 < chainRate p00 p11 := hρ0.trans_lt hρ
  set ρ₁ := max ρ (chainRate p00 p11 / 2)
  have hρ₁pos : 0 < ρ₁ := lt_max_of_lt_right (by linarith)
  have hρ₁ : ρ₁ < chainRate p00 p11 := max_lt hρ (by linarith)
  have hle : ρ ≤ ρ₁ := le_max_left _ _
  obtain ⟨a, b, h⟩ := rate_sharp hp hρ₁pos.le hρ₁
  obtain ⟨k, hk⟩ := h (max |a - b| (C / ρ₁))
  cases k with
  | zero =>
    simp only [pow_zero, mul_one, filt_zero] at hk
    exact absurd (le_max_left _ _) (not_le.2 hk)
  | succ j =>
    have h1 := hC (fun _ => sharpLam p00 p11) a b j
    have h2 : C * ρ ^ j ≤ C * ρ₁ ^ j :=
      mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hρ0 hle j) hC0
    have h3 : C * ρ₁ ^ j = C / ρ₁ * ρ₁ ^ (j + 1) := by
      rw [div_mul_eq_mul_div, eq_div_iff hρ₁pos.ne', pow_succ]
      ring
    have h4 : C / ρ₁ * ρ₁ ^ (j + 1) ≤ max |a - b| (C / ρ₁) * ρ₁ ^ (j + 1) :=
      mul_le_mul_of_nonneg_right (le_max_right _ _) (pow_nonneg hρ₁pos.le _)
    linarith

/-- At `ρ = τ` the bound that `no_faster_bound` rules out for `ρ < τ` holds, with `C = Δ`. -/
theorem succ_bound_at_rate (hp : ChainParams p00 p11) :
    ∃ C : ℝ, ∀ (lam : ℕ → ℝ) (a b : ℝ) (k : ℕ),
      |filt p00 p11 lam a (k + 1) - filt p00 p11 lam b (k + 1)| ≤
        C * chainRate p00 p11 ^ k :=
  ⟨chainDiam p00 p11, abs_filt_sub_le_diam hp⟩

/-- **S25.** No Lipschitz bound `C·ρ^k·|a − b|` with `0 ≤ ρ < τ` holds for all sequences and
starts: `τ^k` is the exact worst-case Lipschitz constant of the `k`-step map. -/
theorem no_faster_lipschitz (hp : ChainParams p00 p11) {ρ : ℝ} (hρ0 : 0 ≤ ρ)
    (hρ : ρ < chainRate p00 p11) :
    ¬ ∃ C : ℝ, ∀ (lam : ℕ → ℝ) (a b : ℝ) (k : ℕ),
      |filt p00 p11 lam a k - filt p00 p11 lam b k| ≤ C * ρ ^ k * |a - b| := by
  rintro ⟨C, hC⟩
  obtain ⟨a, b, h⟩ := rate_sharp hp hρ0 hρ
  obtain ⟨k, hk⟩ := h (C * |a - b|)
  have := hC (fun _ => sharpLam p00 p11) a b k
  nlinarith

/-! ### S25: a zero transition breaks forgetting -/

theorem predict_zeroTransition (h1 : 0 < p11) (h1' : p11 < 1) (ℓ : ℝ) :
    predict 1 p11 ℓ = ℓ + log p11 - log (1 + (1 - p11) * exp ℓ) := by
  have hpos : 0 < 1 + (1 - p11) * exp ℓ := by
    have := mul_pos (sub_pos.2 h1') (exp_pos ℓ)
    linarith
  unfold predict mob
  rw [sub_self, zero_add, log_div (mul_pos h1 (exp_pos ℓ)).ne' hpos.ne',
    log_mul h1.ne' (exp_pos ℓ).ne', log_exp]
  ring

/-- With `p00 = 1`, `f′(ℓ) = 1/(1 + p10·e^ℓ)`. -/
theorem hasDerivAt_predict_zeroTransition (h1 : 0 < p11) (h1' : p11 < 1) (ℓ : ℝ) :
    HasDerivAt (predict 1 p11) (1 / (1 + (1 - p11) * exp ℓ)) ℓ := by
  have hfun : predict 1 p11 = fun x => x + log p11 - log (1 + (1 - p11) * exp x) :=
    funext (predict_zeroTransition h1 h1')
  have hpos : 0 < 1 + (1 - p11) * exp ℓ := by
    have := mul_pos (sub_pos.2 h1') (exp_pos ℓ)
    linarith
  rw [hfun]
  have h := ((hasDerivAt_id' ℓ).add_const (log p11)).sub
    ((((hasDerivAt_exp ℓ).const_mul (1 - p11)).const_add 1).log hpos.ne')
  refine h.congr_deriv ?_
  field_simp
  ring

/-- With `p00 = 1`, `f′(ℓ) → 1` as `ℓ → −∞`. -/
theorem tendsto_deriv_zeroTransition :
    Tendsto (fun ℓ => 1 / (1 + (1 - p11) * exp ℓ)) atBot (𝓝 1) := by
  have h : Tendsto (fun ℓ => 1 + (1 - p11) * exp ℓ) atBot (𝓝 (1 + (1 - p11) * 0)) :=
    (tendsto_exp_atBot.const_mul _).const_add _
  rw [mul_zero, add_zero] at h
  simpa [one_div] using h.inv₀ one_ne_zero

theorem sigmoid_le_exp (x : ℝ) : sigmoid x ≤ exp x := by
  have h : sigmoid x = exp x / (exp x + 1) := by
    rw [sigmoid_def, exp_neg]
    field_simp
  rw [h]
  exact div_le_self (exp_pos x).le (by linarith [exp_pos x])

theorem one_sub_exp_neg_le_sigmoid (x : ℝ) : 1 - exp (-x) ≤ sigmoid x := by
  have hu := exp_pos (-x)
  have hprod : (1 - exp (-x)) * (1 + exp (-x)) ≤ 1 := by nlinarith
  calc 1 - exp (-x) = (1 - exp (-x)) * (1 + exp (-x)) / (1 + exp (-x)) := by field_simp
    _ ≤ 1 / (1 + exp (-x)) := by gcongr
    _ = sigmoid x := by rw [sigmoid_def, one_div]

/-- **S25, a zero transition.** With `p00 = 1` and `p11 ∈ (0, 1)`, for every `k` and `ε > 0`
there are two starts and one observation sequence after which the posterior probabilities differ
by at least `1 − ε`. -/
theorem zeroTransition_no_forgetting (h1 : 0 < p11) (h1' : p11 < 1) (k : ℕ) {ε : ℝ}
    (hε : 0 < ε) :
    ∃ a b : ℝ, ∃ lam : ℕ → ℝ,
      1 - ε ≤ |sigmoid (filt 1 p11 lam a k) - sigmoid (filt 1 p11 lam b k)| := by
  have hp10 : 0 < 1 - p11 := sub_pos.2 h1'
  set M := max 0 (log (2 / ε))
  have hM0 : 0 ≤ M := le_max_left _ _
  have hMexp : exp (-M) ≤ ε / 2 := by
    calc exp (-M) ≤ exp (-log (2 / ε)) := exp_le_exp.2 (neg_le_neg (le_max_right _ _))
      _ = ε / 2 := by rw [exp_neg, exp_log (by positivity), inv_div]
  set c₀ := log p11 - log (2 - p11)
  set Λ := M - c₀
  refine ⟨-M - k * Λ, M, fun _ => Λ, ?_⟩
  -- the run from `a` falls at least as fast as `a + t·Λ`
  have hdown : ∀ ℓ, predict 1 p11 ℓ ≤ ℓ := fun ℓ => by
    rw [predict_zeroTransition h1 h1']
    have hl : log p11 < 0 := log_neg h1 h1'
    have hpos : 0 ≤ log (1 + (1 - p11) * exp ℓ) :=
      log_nonneg (by have := mul_pos hp10 (exp_pos ℓ); linarith)
    linarith
  have hrunA : ∀ t : ℕ, filt 1 p11 (fun _ => Λ) (-M - k * Λ) t ≤ -M - k * Λ + t * Λ := by
    intro t
    induction t with
    | zero => simp [filt_zero]
    | succ t ih =>
      rw [filt_succ]
      push_cast
      linarith [hdown (filt 1 p11 (fun _ => Λ) (-M - k * Λ) t)]
  -- the run from `b = M` stays above `M`
  have hup : ∀ ℓ, 0 ≤ ℓ → c₀ ≤ predict 1 p11 ℓ := fun ℓ hℓ => by
    rw [predict_zeroTransition h1 h1']
    have he := one_le_exp hℓ
    have hle : log (1 + (1 - p11) * exp ℓ) ≤ ℓ + log (2 - p11) := by
      rw [← log_exp ℓ, ← log_mul (exp_pos _).ne' (by linarith), log_exp]
      exact log_le_log (by have := mul_pos hp10 (exp_pos ℓ); linarith) (by nlinarith)
    simp only [c₀]
    linarith
  have hrunB : ∀ t : ℕ, M ≤ filt 1 p11 (fun _ => Λ) M t := by
    intro t
    induction t with
    | zero => exact le_rfl
    | succ t ih =>
      rw [filt_succ]
      have := hup _ (hM0.trans ih)
      simp only [Λ]
      linarith
  have hA : filt 1 p11 (fun _ => Λ) (-M - k * Λ) k ≤ -M := by
    have := hrunA k
    linarith
  have hsA : sigmoid (filt 1 p11 (fun _ => Λ) (-M - k * Λ) k) ≤ ε / 2 :=
    (sigmoid_le_exp _).trans ((exp_le_exp.2 hA).trans hMexp)
  have hsB : 1 - ε / 2 ≤ sigmoid (filt 1 p11 (fun _ => Λ) M k) := by
    have h := one_sub_exp_neg_le_sigmoid (filt 1 p11 (fun _ => Λ) M k)
    have : exp (-filt 1 p11 (fun _ => Λ) M k) ≤ exp (-M) := exp_le_exp.2 (neg_le_neg (hrunB k))
    linarith
  rw [abs_sub_comm]
  calc 1 - ε ≤ sigmoid (filt 1 p11 (fun _ => Λ) M k) -
        sigmoid (filt 1 p11 (fun _ => Λ) (-M - k * Λ) k) := by linarith
    _ ≤ _ := le_abs_self _

/-! ### Witnesses -/

/-- The conditioning statement's hypotheses are met: Figure 14.6's chain with constant positive
weights. -/
theorem log_endMass_witness (n : ℕ) :
    log (endMass (19 / 20) (1 / 2) (fun _ _ => 1) n 1 /
        endMass (19 / 20) (1 / 2) (fun _ _ => 1) n 0) =
      filt (19 / 20) (1 / 2) (fun _ => 0) 0 n := by
  have h := log_endMass chainParams_fig146 (w := fun _ _ => 1) (fun _ _ => one_pos) n
  simpa [logOdds] using h

theorem restart_witness (lam : ℕ → ℝ) (ℓ₀ c : ℝ) (m k : ℕ) :
    |filt (19 / 20) (1 / 2) lam ℓ₀ (m + (k + 1)) -
        filt (19 / 20) (1 / 2) (fun s => lam (m + s)) c (k + 1)| ≤
      log 19 * chainRate (19 / 20) (1 / 2) ^ k := by
  rw [← chainDiam_fig146]
  exact restart_forgetting chainParams_fig146 lam ℓ₀ c m k

theorem rate_sharp_witness :
    ∃ a b : ℝ, ∀ C : ℝ, ∃ k : ℕ, C * (1 / 2) ^ k <
      |filt (4 / 5) (4 / 5) (fun _ => sharpLam (4 / 5) (4 / 5)) a k -
        filt (4 / 5) (4 / 5) (fun _ => sharpLam (4 / 5) (4 / 5)) b k| :=
  rate_sharp chainParams_fourFifths (by norm_num) (by rw [chainRate_fourFifths]; norm_num)

theorem no_faster_bound_witness :
    ¬ ∃ C : ℝ, ∀ (lam : ℕ → ℝ) (a b : ℝ) (k : ℕ),
      |filt (4 / 5) (4 / 5) lam a (k + 1) - filt (4 / 5) (4 / 5) lam b (k + 1)| ≤ C * (1 / 2) ^ k :=
  no_faster_bound chainParams_fourFifths (by norm_num) (by rw [chainRate_fourFifths]; norm_num)

theorem zeroTransition_witness :
    ∃ a b : ℝ, ∃ lam : ℕ → ℝ,
      1 - 1 / 100 ≤ |sigmoid (filt 1 (1 / 2) lam a 10) - sigmoid (filt 1 (1 / 2) lam b 10)| :=
  zeroTransition_no_forgetting (by norm_num) (by norm_num) 10 (by norm_num)

#print axioms log_endMass
#print axioms abs_filt_sub_le_pow
#print axioms abs_filt_sub_le_diam
#print axioms restart_forgetting
#print axioms abs_forecast_sub_le
#print axioms abs_sigmoid_sub_le
#print axioms bernoulliKL_eq_excess_logLoss
#print axioms bernoulliKL_sigmoid_le
#print axioms restart_sigmoid
#print axioms restart_bernoulliKL
#print axioms fig146_check
#print axioms filt_sharp_fixed
#print axioms filt_sharp_hasDerivAt
#print axioms rate_sharp
#print axioms no_faster_bound
#print axioms succ_bound_at_rate
#print axioms no_faster_bound_witness
#print axioms no_faster_lipschitz
#print axioms hasDerivAt_predict_zeroTransition
#print axioms tendsto_deriv_zeroTransition
#print axioms zeroTransition_no_forgetting
#print axioms log_endMass_witness
#print axioms restart_witness
#print axioms rate_sharp_witness
#print axioms zeroTransition_witness

end HiddenState
