import Enthymemata.HiddenState.ScalarKalman
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.Real.Pi.Bounds

/-!
# A state that moves toward a target (speech-hearing slice 4)

One coordinate of the hidden dynamic model of Deng and Togneri (Ogunfunmi et al. 2015, (6.8)) in
one regime, in S27's symbols: `x_{t+1} = a·x_t + (1 − a)·u + w_t`, `0 < a < 1`, target `u`,
`κ = −log a`.

* Part 1: `centred_step`, `path_closed`, `path_noiseless`: `e_t = x_t − u` is S27's state chain,
  and `x_t = u + aᵗ(x₀ − u) + Σ_{s<t} a^{t−1−s} w_s`.
* Part 2: `reach_after`, `periodic_unique`, `periodic_ends`, `reach_eq_tanh`, `reach_strictMono`,
  `tendsto_reach`, `reach_ge_iff`: alternating targets `±u` of `n` frames have exactly one
  periodic path, whose segments end at `±u·tanh(nκ/2)`.
* Part 3: `target_from_two`, `target_error`, `target_error_attained`, `error_factor_eq`,
  `aitken`, `identifiable`, `constant_path`: two samples give `u` with error factor
  `coth(kκ/2)`, attained; three give `(a, u)` by Aitken's extrapolation.
* Part 4: `coefOf_strictAnti`, `coef_range_iff`, `coef_range_onto`, `coef_values`,
  `derived_values`: corner frequencies and coefficients correspond, with the check values at a
  10 ms step.
* Part 5: `memory_under_observation`, `memory_instance`: S27's filter coefficient satisfies
  `0 < C < a`, and an observation `k` frames old has weight `K·Cᵏ`.
-/

open Real Finset Filter Topology

namespace HiddenState.TargetDirectedState

noncomputable section

/-! ### Part 1: centring -/

/-- The path `x_{t+1} = a·x_t + (1 − a)·u + w_t` from `x₀`. -/
def path (a u x0 : ℝ) (w : ℕ → ℝ) : ℕ → ℝ
  | 0 => x0
  | t + 1 => a * path a u x0 w t + (1 - a) * u + w t

/-- **The centred state is S27's chain:** `e_{t+1} = a·e_t + w_t`. -/
theorem centred_step (a u x0 : ℝ) (w : ℕ → ℝ) (t : ℕ) :
    path a u x0 w (t + 1) - u = a * (path a u x0 w t - u) + w t := by
  simp only [path]
  ring

/-- **The path in closed form.** -/
theorem path_closed (a u x0 : ℝ) (w : ℕ → ℝ) (t : ℕ) :
    path a u x0 w t = u + a ^ t * (x0 - u) + ∑ s ∈ range t, a ^ (t - 1 - s) * w s := by
  induction t with
  | zero => simp [path]
  | succ t ih =>
    rw [path, ih, sum_range_succ, show t + 1 - 1 - t = 0 by omega, pow_zero, one_mul, mul_add,
      mul_add, mul_sum]
    have h : ∑ s ∈ range t, a * (a ^ (t - 1 - s) * w s) =
        ∑ s ∈ range t, a ^ (t + 1 - 1 - s) * w s := by
      refine sum_congr rfl fun s hs => ?_
      rw [show t + 1 - 1 - s = (t - 1 - s) + 1 by have := mem_range.1 hs; omega, pow_succ]
      ring
    rw [h]
    ring

/-- **Without noise** `x_t = u + aᵗ(x₀ − u)`. -/
theorem path_noiseless (a u x0 : ℝ) (t : ℕ) :
    path a u x0 (fun _ => 0) t = u + a ^ t * (x0 - u) := by
  simp [path_closed]

/-- **A path that starts at its target stays there.** -/
theorem path_at_target (a u : ℝ) (t : ℕ) : path a u u (fun _ => 0) t = u := by
  rw [path_noiseless]
  ring

/-! ### Part 2: reach -/

/-- **After `n` frames** `x_n = aⁿx₀ + (1 − aⁿ)u`. -/
theorem reach_after (a u x0 : ℝ) (n : ℕ) :
    path a u x0 (fun _ => 0) n = a ^ n * x0 + (1 - a ^ n) * u := by
  rw [path_noiseless]
  ring

/-- The end of a segment of `n` frames toward `u` from `x`. -/
def segEnd (a : ℝ) (n : ℕ) (x u : ℝ) : ℝ := a ^ n * x + (1 - a ^ n) * u

theorem segEnd_eq (a u x : ℝ) (n : ℕ) : segEnd a n x u = path a u x (fun _ => 0) n :=
  (reach_after a u x n).symm

/-- The reach `(1 − aⁿ)/(1 + aⁿ)`. -/
def reach (a : ℝ) (n : ℕ) : ℝ := (1 - a ^ n) / (1 + a ^ n)

/-- **Exactly one path repeats with period `2n`** when the target alternates between `+u` and `−u`,
`n ≥ 1` frames each: it starts each `+u` segment at `−u·(1 − aⁿ)/(1 + aⁿ)`. -/
theorem periodic_unique {a : ℝ} (ha0 : 0 < a) (ha1 : a < 1) {n : ℕ} (hn : 0 < n) (u : ℝ) :
    ∃! x : ℝ, segEnd a n (segEnd a n x u) (-u) = x := by
  have ht0 : 0 < a ^ n := pow_pos ha0 n
  have ht1 : a ^ n < 1 := pow_lt_one₀ ha0.le ha1 hn.ne'
  refine ⟨-(reach a n * u), ?_, fun y hy => ?_⟩
  · unfold segEnd reach
    field_simp
    ring
  · have hy' : a ^ n * (a ^ n * y + (1 - a ^ n) * u) + (1 - a ^ n) * -u = y := hy
    have h3 : (1 - a ^ n) * ((1 + a ^ n) * y + (1 - a ^ n) * u) = 0 := by
      linear_combination -hy'
    have h4 : (1 + a ^ n) * y + (1 - a ^ n) * u = 0 :=
      (mul_eq_zero.1 h3).resolve_left (by linarith)
    have h2 : (1 + a ^ n) ≠ 0 := by linarith
    unfold reach
    field_simp
    linear_combination h4

/-- **Its segments end at `±u·(1 − aⁿ)/(1 + aⁿ)`.** -/
theorem periodic_ends {a : ℝ} (ha0 : 0 < a) (n : ℕ) (u : ℝ) :
    segEnd a n (-(reach a n * u)) u = reach a n * u ∧
      segEnd a n (reach a n * u) (-u) = -(reach a n * u) := by
  have ht0 : 0 < a ^ n := pow_pos ha0 n
  have h2 : (1 + a ^ n) ≠ 0 := by linarith
  unfold segEnd reach
  constructor <;> field_simp <;> ring

/-- **The reach is `tanh(nκ/2)`,** `κ = −log a`. -/
theorem reach_eq_tanh {a : ℝ} (ha0 : 0 < a) (n : ℕ) : reach a n = tanh (n * (-log a) / 2) := by
  have han : a ^ n = exp (-(n * (-log a) / 2)) * exp (-(n * (-log a) / 2)) := by
    rw [← exp_add, show -(↑n * -log a / 2) + -(↑n * -log a / 2) = ↑n * log a by ring,
      exp_nat_mul, exp_log ha0]
  rw [reach, han, tanh_eq_sinh_div_cosh, sinh_eq, cosh_eq]
  set y := (n : ℝ) * (-log a) / 2
  have hE := exp_pos y
  rw [exp_neg]
  field_simp

theorem reach_zero (a : ℝ) : reach a 0 = 0 := by simp [reach]

/-- **The reach increases strictly in `n`.** -/
theorem reach_strictMono {a : ℝ} (ha0 : 0 < a) (ha1 : a < 1) : StrictMono (reach a) := by
  intro m n hmn
  have h := pow_lt_pow_right_of_lt_one₀ ha0 ha1 hmn
  have hm := pow_pos ha0 m
  have hn := pow_pos ha0 n
  unfold reach
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  nlinarith

/-- **The reach tends to `1`.** -/
theorem tendsto_reach {a : ℝ} (ha0 : 0 < a) (ha1 : a < 1) : Tendsto (reach a) atTop (𝓝 1) := by
  have h := tendsto_pow_atTop_nhds_zero_of_lt_one ha0.le ha1
  have h2 := ((tendsto_const_nhds (x := (1 : ℝ))).sub h).div
    ((tendsto_const_nhds (x := (1 : ℝ))).add h) (by norm_num)
  simp only [sub_zero, add_zero, div_one] at h2
  exact h2

/-- **The periodic path reaches a fraction `θ` of its target** exactly when
`aⁿ ≤ (1 − θ)/(1 + θ)`. -/
theorem reach_ge_iff {a θ : ℝ} (ha0 : 0 < a) (hθ : -1 < θ) (n : ℕ) :
    θ ≤ reach a n ↔ a ^ n ≤ (1 - θ) / (1 + θ) := by
  have ht := pow_pos ha0 n
  unfold reach
  rw [le_div_iff₀ (by positivity), le_div_iff₀ (by linarith)]
  constructor <;> intro h <;> nlinarith

/-! ### Part 3: reading the target early -/

/-- The target read from two samples `k` frames apart, with `a` known. -/
def twoSampleTarget (a : ℝ) (k : ℕ) (y0 yk : ℝ) : ℝ := (yk - a ^ k * y0) / (1 - a ^ k)

/-- **Two samples give the target:** `u = (x_k − aᵏx₀)/(1 − aᵏ)`. -/
theorem target_from_two {a : ℝ} (ha0 : 0 < a) (ha1 : a < 1) {k : ℕ} (hk : 0 < k) (u x0 : ℝ) :
    twoSampleTarget a k x0 (path a u x0 (fun _ => 0) k) = u := by
  have : 1 - a ^ k ≠ 0 := by have := pow_lt_one₀ ha0.le ha1 hk.ne'; linarith
  unfold twoSampleTarget
  rw [reach_after]
  field_simp
  ring

/-- **The error factor.** Samples in error by at most `η` give the target to within
`η·(1 + aᵏ)/(1 − aᵏ)`. -/
theorem target_error {a : ℝ} (ha0 : 0 < a) (ha1 : a < 1) {k : ℕ} (hk : 0 < k) (u x0 : ℝ)
    {η e0 ek : ℝ} (h0 : |e0| ≤ η) (hk' : |ek| ≤ η) :
    |twoSampleTarget a k (x0 + e0) (path a u x0 (fun _ => 0) k + ek) - u| ≤
      η * (1 + a ^ k) / (1 - a ^ k) := by
  have ht0 := pow_pos ha0 k
  have ht1 := pow_lt_one₀ ha0.le ha1 hk.ne'
  have hd : 0 < 1 - a ^ k := by linarith
  have e : twoSampleTarget a k (x0 + e0) (path a u x0 (fun _ => 0) k + ek) - u =
      (ek - a ^ k * e0) / (1 - a ^ k) := by
    unfold twoSampleTarget
    rw [reach_after]
    field_simp
    ring
  rw [e, abs_div, abs_of_pos hd, div_le_div_iff_of_pos_right hd]
  calc |ek - a ^ k * e0| ≤ |ek| + |a ^ k * e0| := abs_sub _ _
    _ = |ek| + a ^ k * |e0| := by rw [abs_mul, abs_of_pos ht0]
    _ ≤ η + a ^ k * η := add_le_add hk' (mul_le_mul_of_nonneg_left h0 ht0.le)
    _ = η * (1 + a ^ k) := by ring

/-- **The error factor is attained** by `e₀ = −η`, `e_k = η`. -/
theorem target_error_attained {a : ℝ} (ha0 : 0 < a) (ha1 : a < 1) {k : ℕ} (hk : 0 < k)
    (u x0 : ℝ) {η : ℝ} (hη : 0 ≤ η) :
    |twoSampleTarget a k (x0 + -η) (path a u x0 (fun _ => 0) k + η) - u| =
      η * (1 + a ^ k) / (1 - a ^ k) := by
  have ht0 := pow_pos ha0 k
  have ht1 := pow_lt_one₀ ha0.le ha1 hk.ne'
  have hd : 0 < 1 - a ^ k := by linarith
  have e : twoSampleTarget a k (x0 + -η) (path a u x0 (fun _ => 0) k + η) - u =
      η * (1 + a ^ k) / (1 - a ^ k) := by
    unfold twoSampleTarget
    rw [reach_after]
    field_simp
    ring
  rw [e, abs_of_nonneg (by positivity)]

/-- **The error factor is `coth(kκ/2)`:** `(1 + aᵏ)/(1 − aᵏ) = 1/tanh(kκ/2)`. -/
theorem error_factor_eq {a : ℝ} (ha0 : 0 < a) (k : ℕ) :
    (1 + a ^ k) / (1 - a ^ k) = 1 / tanh (k * (-log a) / 2) := by
  rw [← reach_eq_tanh ha0, reach, one_div_div]

/-- **Aitken's extrapolation.** With `a ≠ 1` and `x₁ ≠ x₀`, three successive samples give
`a = (x₂ − x₁)/(x₁ − x₀)` and `u = x₂ − (x₂ − x₁)²/(x₂ − 2x₁ + x₀)`. -/
theorem aitken {a u x0 : ℝ} (ha : a ≠ 1)
    (hx : path a u x0 (fun _ => 0) 1 ≠ path a u x0 (fun _ => 0) 0) :
    a = (path a u x0 (fun _ => 0) 2 - path a u x0 (fun _ => 0) 1) /
        (path a u x0 (fun _ => 0) 1 - path a u x0 (fun _ => 0) 0) ∧
      u = path a u x0 (fun _ => 0) 2 -
        (path a u x0 (fun _ => 0) 2 - path a u x0 (fun _ => 0) 1) ^ 2 /
          (path a u x0 (fun _ => 0) 2 - 2 * path a u x0 (fun _ => 0) 1 +
            path a u x0 (fun _ => 0) 0) := by
  simp only [path, add_zero] at hx ⊢
  have h1 : a * x0 + (1 - a) * u - x0 ≠ 0 := sub_ne_zero.2 hx
  have ha' : a - 1 ≠ 0 := sub_ne_zero.2 ha
  have h2 : a * (a * x0 + (1 - a) * u) + (1 - a) * u - 2 * (a * x0 + (1 - a) * u) + x0 ≠ 0 := by
    have : a * (a * x0 + (1 - a) * u) + (1 - a) * u - 2 * (a * x0 + (1 - a) * u) + x0 =
        (a - 1) * (a * x0 + (1 - a) * u - x0) := by ring
    rw [this]
    exact mul_ne_zero ha' h1
  constructor
  · field_simp
    ring
  · have hq : (a * (a * x0 + (1 - a) * u) + (1 - a) * u - (a * x0 + (1 - a) * u)) ^ 2 /
        (a * (a * x0 + (1 - a) * u) + (1 - a) * u - 2 * (a * x0 + (1 - a) * u) + x0) =
        a * (a * x0 + (1 - a) * u) + (1 - a) * u - u := by
      rw [div_eq_iff h2]
      ring
    rw [hq]
    ring

/-- **Identifiability.** Two triples with `a ≠ 1` whose paths agree at frames `0`, `1`, `2`, with
`x₁ ≠ x₀`, are equal. -/
theorem identifiable {a u x0 a' u' x0' : ℝ} (ha : a ≠ 1)
    (h0 : path a u x0 (fun _ => 0) 0 = path a' u' x0' (fun _ => 0) 0)
    (h1 : path a u x0 (fun _ => 0) 1 = path a' u' x0' (fun _ => 0) 1)
    (h2 : path a u x0 (fun _ => 0) 2 = path a' u' x0' (fun _ => 0) 2)
    (hx : path a u x0 (fun _ => 0) 1 ≠ path a u x0 (fun _ => 0) 0) :
    a = a' ∧ u = u' ∧ x0 = x0' := by
  simp only [path, add_zero] at h0 h1 h2 hx
  subst h0
  have hd : (a - a') * (a * x0 + (1 - a) * u - x0) = 0 := by
    linear_combination h2 - (1 + a') * h1
  have haa : a = a' := sub_eq_zero.1 ((mul_eq_zero.1 hd).resolve_right (sub_ne_zero.2 hx))
  subst haa
  have hu : (1 - a) * (u - u') = 0 := by linear_combination h1
  exact ⟨rfl, sub_eq_zero.1 ((mul_eq_zero.1 hu).resolve_left (sub_ne_zero.2 (Ne.symm ha))),
    rfl⟩

/-- **When `x₀ = u` the path is constant and `a` is not determined.** -/
theorem constant_path (a a' u : ℝ) : path a u u (fun _ => 0) = path a' u u (fun _ => 0) :=
  funext fun t => by rw [path_at_target, path_at_target]

/-! ### Part 4: the coefficient range -/

/-- The coefficient of a corner frequency `f` at step `Δt`: `exp(−2π·f·Δt)`. -/
def coefOf (Δt f : ℝ) : ℝ := exp (-(2 * π * f * Δt))

theorem coefOf_strictAnti {Δt : ℝ} (hΔ : 0 < Δt) : StrictAnti (coefOf Δt) := fun f g hfg => by
  unfold coefOf
  apply exp_lt_exp.2
  have := mul_lt_mul_of_pos_right (mul_lt_mul_of_pos_left hfg (by positivity : 0 < 2 * π)) hΔ
  linarith

/-- **Corner frequencies in `[f_lo, f_hi]` correspond exactly to coefficients in
`[exp(−2πf_hiΔt), exp(−2πf_loΔt)]`.** -/
theorem coef_range_iff {Δt : ℝ} (hΔ : 0 < Δt) (flo fhi f : ℝ) :
    f ∈ Set.Icc flo fhi ↔ coefOf Δt f ∈ Set.Icc (coefOf Δt fhi) (coefOf Δt flo) := by
  simp only [Set.mem_Icc, (coefOf_strictAnti hΔ).le_iff_ge]
  constructor <;> rintro ⟨h1, h2⟩ <;> exact ⟨h2, h1⟩

theorem coef_range_onto {Δt : ℝ} (hΔ : 0 < Δt) {flo fhi a : ℝ} (ha : 0 < a)
    (h : a ∈ Set.Icc (coefOf Δt fhi) (coefOf Δt flo)) :
    ∃ f ∈ Set.Icc flo fhi, coefOf Δt f = a := by
  have hc : coefOf Δt (-log a / (2 * π * Δt)) = a := by
    unfold coefOf
    rw [show -(2 * π * (-log a / (2 * π * Δt)) * Δt) = log a by field_simp, exp_log ha]
  exact ⟨_, (coef_range_iff hΔ flo fhi _).2 (by rw [hc]; exact h), hc⟩

theorem exp_neg_bounds {x lo hi : ℝ} (hlo : 0 < lo) (hhi : 0 < hi) (h1 : hi⁻¹ < exp x)
    (h2 : exp x < lo⁻¹) : lo < exp (-x) ∧ exp (-x) < hi := by
  rw [exp_neg]
  exact ⟨(lt_inv_comm₀ hlo (exp_pos x)).2 h2, (inv_lt_comm₀ (exp_pos x) hhi).2 h1⟩

/-- **The check values at a 10 ms step:** `16 Hz` gives `a ∈ (0.365, 0.367)`, `4 Hz` gives
`(0.777, 0.779)`, `1 Hz` gives `(0.939, 0.940)`. -/
theorem coef_values :
    ((0.365 : ℝ) < coefOf 0.01 16 ∧ coefOf 0.01 16 < 0.367) ∧
      ((0.777 : ℝ) < coefOf 0.01 4 ∧ coefOf 0.01 4 < 0.779) ∧
      ((0.939 : ℝ) < coefOf 0.01 1 ∧ coefOf 0.01 1 < 0.940) := by
  have hp1 := pi_gt_d6
  have hp2 := pi_lt_d6
  unfold coefOf
  refine ⟨?_, ?_, ?_⟩
  · -- `x = 0.32π`, `e^x = e·e^{x−1}`
    set x : ℝ := 2 * π * 16 * 0.01 with hx
    have hxlo : 1.0053094 < x := by rw [hx]; linarith
    have hxhi : x < 1.0053098 := by rw [hx]; linarith
    have he1 := exp_one_gt_d9
    have he2 := exp_one_lt_d9
    have hy1 : 1.0053094 < exp (x - 1) := by linarith [add_one_le_exp (x - 1)]
    have hy2 : exp (x - 1) ≤ 1 + (x - 1) + (x - 1) ^ 2 := by
      have := abs_exp_sub_one_sub_id_le (x := x - 1) (by rw [abs_le]; constructor <;> linarith)
      linarith [(abs_le.1 this).2]
    have hy3 : 1 + (x - 1) + (x - 1) ^ 2 < 1.00534 := by nlinarith
    have hex : exp x = exp 1 * exp (x - 1) := by rw [← exp_add]; ring_nf
    refine exp_neg_bounds (by norm_num) (by norm_num) ?_ ?_
    · rw [hex]
      have := mul_lt_mul'' he1 hy1 (by norm_num) (by norm_num)
      norm_num at this ⊢
      linarith
    · rw [hex]
      have := mul_lt_mul'' he2 (hy2.trans_lt hy3) (exp_pos 1).le (exp_pos _).le
      norm_num at this ⊢
      linarith
  · set x : ℝ := 2 * π * 4 * 0.01 with hx
    have hxlo : 0.2513273 < x := by rw [hx]; linarith
    have hxhi : x < 0.2513275 := by rw [hx]; linarith
    have hlow := sum_le_exp_of_nonneg (x := x) (by linarith) 4
    have hup := exp_bound' (x := x) (by linarith) (by linarith) (n := 4) (by norm_num)
    norm_num [Finset.sum_range_succ, Nat.factorial] at hlow hup
    have hx2 : 0.2513273 ^ 2 < x ^ 2 := pow_lt_pow_left₀ hxlo (by norm_num) two_ne_zero
    have hx3 : 0.2513273 ^ 3 < x ^ 3 := pow_lt_pow_left₀ hxlo (by norm_num) (by norm_num)
    have hx2' : x ^ 2 < 0.2513275 ^ 2 := pow_lt_pow_left₀ hxhi (by linarith) two_ne_zero
    have hx3' : x ^ 3 < 0.2513275 ^ 3 := pow_lt_pow_left₀ hxhi (by linarith) (by norm_num)
    have hx4' : x ^ 4 < 0.2513275 ^ 4 := pow_lt_pow_left₀ hxhi (by linarith) (by norm_num)
    refine exp_neg_bounds (by norm_num) (by norm_num) ?_ ?_
    · norm_num
      nlinarith
    · norm_num
      nlinarith
  · set x : ℝ := 2 * π * 1 * 0.01 with hx
    have hxlo : 0.06283184 < x := by rw [hx]; linarith
    have hxhi : x < 0.06283186 := by rw [hx]; linarith
    have hlow := quadratic_le_exp_of_nonneg (x := x) (by linarith)
    have hup := exp_bound' (x := x) (by linarith) (by linarith) (n := 3) (by norm_num)
    norm_num [Finset.sum_range_succ, Nat.factorial] at hup
    have hx2 : 0.06283184 ^ 2 < x ^ 2 := pow_lt_pow_left₀ hxlo (by norm_num) two_ne_zero
    have hx2' : x ^ 2 < 0.06283186 ^ 2 := pow_lt_pow_left₀ hxhi (by linarith) two_ne_zero
    have hx3' : x ^ 3 < 0.06283186 ^ 3 := pow_lt_pow_left₀ hxhi (by linarith) (by norm_num)
    refine exp_neg_bounds (by norm_num) (by norm_num) ?_ ?_
    · norm_num
      nlinarith
    · norm_num
      nlinarith

/-- **The derived values.** At `4 Hz` the reach with eight frames per segment lies in
`(0.761, 0.766)`; the one-frame error factor `(1 + a)/(1 − a)` lies in `(2.149, 2.160)` at `16 Hz`,
`(7.96, 8.05)` at `4 Hz` and `(31.7, 32.4)` at `1 Hz`. -/
theorem derived_values :
    ((0.761 : ℝ) < reach (coefOf 0.01 4) 8 ∧ reach (coefOf 0.01 4) 8 < 0.766) ∧
      ((2.149 : ℝ) < (1 + coefOf 0.01 16) / (1 - coefOf 0.01 16) ∧
        (1 + coefOf 0.01 16) / (1 - coefOf 0.01 16) < 2.160) ∧
      ((7.96 : ℝ) < (1 + coefOf 0.01 4) / (1 - coefOf 0.01 4) ∧
        (1 + coefOf 0.01 4) / (1 - coefOf 0.01 4) < 8.05) ∧
      ((31.7 : ℝ) < (1 + coefOf 0.01 1) / (1 - coefOf 0.01 1) ∧
        (1 + coefOf 0.01 1) / (1 - coefOf 0.01 1) < 32.4) := by
  obtain ⟨⟨a1, a2⟩, ⟨b1, b2⟩, ⟨c1, c2⟩⟩ := coef_values
  have factor : ∀ {a lo hi L U : ℝ}, lo < a → a < hi → hi < 1 → L * (1 - lo) < 1 + lo →
      1 + hi < U * (1 - hi) → 0 ≤ L → L < (1 + a) / (1 - a) ∧ (1 + a) / (1 - a) < U := by
    intro a lo hi L U hlo hhi h1 hL hU hL0
    have hd : 0 < 1 - a := by linarith
    refine ⟨by rw [lt_div_iff₀ hd]; nlinarith, by rw [div_lt_iff₀ hd]; nlinarith⟩
  refine ⟨?_, factor a1 a2 (by norm_num) (by norm_num) (by norm_num) (by norm_num),
    factor b1 b2 (by norm_num) (by norm_num) (by norm_num) (by norm_num),
    factor c1 c2 (by norm_num) (by norm_num) (by norm_num) (by norm_num)⟩
  have h8lo : (0.777 : ℝ) ^ 8 < coefOf 0.01 4 ^ 8 := pow_lt_pow_left₀ b1 (by norm_num) (by norm_num)
  have h8hi : coefOf 0.01 4 ^ 8 < (0.779 : ℝ) ^ 8 :=
    pow_lt_pow_left₀ b2 (by linarith) (by norm_num)
  have hpos : 0 < 1 + coefOf 0.01 4 ^ 8 := by positivity
  unfold reach
  constructor
  · rw [lt_div_iff₀ hpos]
    norm_num at h8hi ⊢
    linarith
  · rw [div_lt_iff₀ hpos]
    norm_num at h8lo ⊢
    linarith

/-! ### Part 5: memory under observation -/

/-- **Memory under observation.** With `y_t = x_t + v_t` the centred chain is S27. For every
`a > 0` (in particular `0 < a < 1`) its filter coefficient satisfies `0 < C < a`, the posterior
covariance is the inverse of the precision, and an observation `k` frames old has weight `K·Cᵏ`:
the estimate forgets faster than the state moves. -/
theorem memory_under_observation {a q r : ℝ} (ha0 : 0 < a) (hq : 0 < q) (hr : 0 < r) :
    0 < coef a (steadyVar a q r) r ∧ coef a (steadyVar a q r) r < a ∧
      (∀ n : ℕ, (precision a q r (steadyVar a q r) n)⁻¹ = postCov a (steadyVar a q r) r n) ∧
      ∀ n k : ℕ, k ≤ n → covEntry a (steadyVar a q r) r n n (n - k) / r =
        gain (steadyVar a q r) r * coef a (steadyVar a q r) r ^ k := by
  have hpv := steadyVar_pos (a := a) hq hr
  have hfix := (steady_iff hr hpv).2 (steadyVar_quadratic hq hr)
  have hC : 0 < coef a (steadyVar a q r) r := by
    rw [coef_eq_div hr hpv]
    exact div_pos (mul_pos ha0 hr) (by linarith)
  have hlt := abs_coef_lt_abs hr hpv ha0.ne'
  rw [abs_of_pos hC, abs_of_pos ha0] at hlt
  exact ⟨hC, hlt, fun n => inv_precision hq hr hpv hfix n,
    fun n k hk => observation_weight hr hpv hk⟩

/-- **The instance** `a = 1/2`, `q = 7/8`, `r = 1`: `Π = 1`, `K = 1/2`, `P = 1/2`, `C = 1/4`. -/
theorem memory_instance :
    steadyVar (1 / 2) (7 / 8) 1 = 1 ∧ gain 1 1 = 1 / 2 ∧ filtVar 1 1 = 1 / 2 ∧
      coef (1 / 2) 1 1 = 1 / 4 := by
  refine ⟨?_, by norm_num [gain], by norm_num [filtVar, gain], by norm_num [coef, gain]⟩
  unfold steadyVar
  rw [show ((1 : ℝ) - (1 / 2) ^ 2 * 1 - 7 / 8) ^ 2 + 4 * (7 / 8) * 1 = (15 / 8) ^ 2 by norm_num,
    Real.sqrt_sq (by norm_num)]
  norm_num

#print axioms centred_step
#print axioms path_closed
#print axioms path_noiseless
#print axioms path_at_target
#print axioms reach_after
#print axioms periodic_unique
#print axioms periodic_ends
#print axioms reach_eq_tanh
#print axioms reach_strictMono
#print axioms tendsto_reach
#print axioms reach_ge_iff
#print axioms target_from_two
#print axioms target_error
#print axioms target_error_attained
#print axioms error_factor_eq
#print axioms aitken
#print axioms identifiable
#print axioms constant_path
#print axioms coefOf_strictAnti
#print axioms coef_range_iff
#print axioms coef_range_onto
#print axioms coef_values
#print axioms derived_values
#print axioms memory_under_observation
#print axioms memory_instance

end

end HiddenState.TargetDirectedState
