import Enthymemata.HiddenState.FilterForgetting

/-!
# Lookahead obeys the same two constants (S26)

Waiting `L` steps before committing to the state at `t` adds a backward term to the filtered
log-odds: `b_{t+L} = 0` and `b_s = h(b_{s+1} + λ_{s+1})` (`backTerm`, terminal value `b`).

* `log_smoothMass`: the posterior log-odds of `X_t` given sites `0, …, t + L` equal `ℓ_t + b_t`,
  stated with path weights as in S24 (`smoothMass`), through the forward–backward identity of
  `PathSums`.
* `backTerm_mem_Icc`, `backTerm_mem_range`: for `L ≥ 1` the backward term lies in the range of `h`,
  between `log(p10/p00)` and `log(p11/p01)`, strictly when `λ₂ ≠ 0`. `fig146_lookahead_interval`:
  for Figure 14.6's chain, `log(10/19) ∈ (−0.6424, −0.6415)` and `log 10 ∈ (2.3024, 2.3027)`.
* `abs_lookahead_sub_le`: for `1 ≤ L ≤ L′` the backward terms for `L` and `L′` differ by at most
  `Δ·τ^(L−1)`.
* The mirror of S25 with `h` and `m*`: under the constant evidence `λ = m* − h(m*)`, `b* = h(m*)` is
  fixed (`back_sharp_fixed`) and the `L`-step backward map has derivative of absolute value `τ^L`
  there (`back_sharp_hasDerivAt`); for `0 ≤ ρ < τ` no bound `C·ρ^L`, start-free or Lipschitz in
  the terminal value, holds (`back_rate_sharp`, `no_faster_back_bound`, `no_faster_back_lipschitz`).
  `lookahead_gain_sharp`: nor does any such bound hold on the gain `|b_t^{(L)} − b_t^{(L+1)}|` of
  one more step of lookahead itself.
-/

open Real Finset Filter Topology

namespace HiddenState

variable {p00 p11 : ℝ}

/-- The backward term with lookahead `L` from site `t`, terminal value `b`:
`b_{t+L} = b`, `b_s = h(b_{s+1} + λ_{s+1})`. -/
noncomputable def backTerm (p00 p11 : ℝ) (lam : ℕ → ℝ) (b : ℝ) : ℕ → ℕ → ℝ
  | _, 0 => b
  | t, L + 1 => backward p00 p11 (backTerm p00 p11 lam b (t + 1) L + lam (t + 1))

theorem backTerm_zero (lam : ℕ → ℝ) (b : ℝ) (t : ℕ) : backTerm p00 p11 lam b t 0 = b := rfl

theorem backTerm_succ (lam : ℕ → ℝ) (b : ℝ) (t L : ℕ) :
    backTerm p00 p11 lam b t (L + 1) =
      backward p00 p11 (backTerm p00 p11 lam b (t + 1) L + lam (t + 1)) := rfl

/-! ### Conditioning -/

/-- The total weight of the paths through sites `0, …, t + L` that pass state `j` at site `t`. -/
noncomputable def smoothMass (p00 p11 : ℝ) (w : ℕ → Fin 2 → ℝ) (t L : ℕ) (j : Fin 2) : ℝ :=
  ∑ x : Fin (t + L + 1) → Fin 2,
    pathWeight w (transition p00 p11) (t + L) x * if x ⟨t, by omega⟩ = j then 1 else 0

theorem smoothMass_eq (w : ℕ → Fin 2 → ℝ) (t L : ℕ) (j : Fin 2) :
    smoothMass p00 p11 w t L j =
      fwd w (transition p00 p11) t j * bwd w (transition p00 p11) (fun _ => 1) t L j := by
  have h := sum_pathWeight_mul_site w (transition p00 p11) t L
    (fun k => if k = j then 1 else 0) (fun _ => 1)
  simp only [mul_one] at h
  unfold smoothMass
  rw [h]
  simp

theorem bwd_two (w : ℕ → Fin 2 → ℝ) (M : ℕ → Fin 2 → Fin 2 → ℝ) (v : Fin 2 → ℝ) (t L : ℕ)
    (i : Fin 2) :
    bwd w M v t (L + 1) i = M (t + 1) i 0 * w (t + 1) 0 * bwd w M v (t + 1) L 0 +
      M (t + 1) i 1 * w (t + 1) 1 * bwd w M v (t + 1) L 1 := by
  simp only [bwd, Fin.sum_univ_two]

theorem bwd_pos (hp : ChainParams p00 p11) {w : ℕ → Fin 2 → ℝ} (hw : ∀ s j, 0 < w s j)
    (t L : ℕ) (i : Fin 2) : 0 < bwd w (transition p00 p11) (fun _ => 1) t L i := by
  induction L generalizing t i with
  | zero => exact one_pos
  | succ L ih =>
    rw [bwd_two]
    exact add_pos (mul_pos (mul_pos (transition_pos hp _ i 0) (hw _ 0)) (ih _ 0))
      (mul_pos (mul_pos (transition_pos hp _ i 1) (hw _ 1)) (ih _ 1))

/-- One backward conditioning step in log-odds. -/
theorem log_back_step (hp : ChainParams p00 p11) {b0 b1 g0 g1 : ℝ} (hb0 : 0 < b0) (hb1 : 0 < b1)
    (hg0 : 0 < g0) (hg1 : 0 < g1) :
    log (((1 - p11) * g0 * b0 + p11 * g1 * b1) / (p00 * g0 * b0 + (1 - p00) * g1 * b1)) =
      backward p00 p11 (log (b1 / b0) + log (g1 / g0)) := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  have hr : 0 < b1 / b0 * (g1 / g0) := mul_pos (div_pos hb1 hb0) (div_pos hg1 hg0)
  have hN : 0 < 1 - p11 + p11 * (b1 / b0 * (g1 / g0)) := add_pos hD (mul_pos hB hr)
  have hM : 0 < p00 + (1 - p00) * (b1 / b0 * (g1 / g0)) := add_pos hC (mul_pos hA hr)
  have hY : 0 < p00 * g0 * b0 + (1 - p00) * g1 * b1 :=
    add_pos (mul_pos (mul_pos hC hg0) hb0) (mul_pos (mul_pos hA hg1) hb1)
  unfold backward mob
  rw [← log_mul (div_pos hb1 hb0).ne' (div_pos hg1 hg0).ne', exp_log hr]
  congr 1
  field_simp

/-- The backward vector's log-odds is the backward term with terminal value 0. -/
theorem log_bwd (hp : ChainParams p00 p11) {w : ℕ → Fin 2 → ℝ} (hw : ∀ s j, 0 < w s j)
    (t L : ℕ) :
    log (bwd w (transition p00 p11) (fun _ => 1) t L 1 /
        bwd w (transition p00 p11) (fun _ => 1) t L 0) =
      backTerm p00 p11 (fun s => logOdds (w s)) 0 t L := by
  induction L generalizing t with
  | zero => simp [bwd, backTerm_zero]
  | succ L ih =>
    rw [bwd_two, bwd_two]
    simp only [transition, Matrix.cons_val_zero, Matrix.cons_val_one]
    rw [log_back_step hp (bwd_pos hp hw _ L 0) (bwd_pos hp hw _ L 1) (hw _ 0) (hw _ 1), ih]
    rfl

/-- **S26, conditioning.** The posterior log-odds of the state at site `t` given sites
`0, …, t + L` is the filtered log-odds plus the backward term. -/
theorem log_smoothMass (hp : ChainParams p00 p11) {w : ℕ → Fin 2 → ℝ} (hw : ∀ s j, 0 < w s j)
    (t L : ℕ) :
    log (smoothMass p00 p11 w t L 1 / smoothMass p00 p11 w t L 0) =
      filt p00 p11 (fun s => logOdds (w s)) (logOdds (w 0)) t +
        backTerm p00 p11 (fun s => logOdds (w s)) 0 t L := by
  have hf := log_endMass hp hw t
  rw [endMass_eq_fwd, endMass_eq_fwd] at hf
  rw [smoothMass_eq, smoothMass_eq, mul_div_mul_comm,
    log_mul (div_pos (fwd_pos hp hw t 1) (fwd_pos hp hw t 0)).ne'
      (div_pos (bwd_pos hp hw t L 1) (bwd_pos hp hw t L 0)).ne', hf, log_bwd hp hw]

/-! ### The range and the gain of waiting -/

/-- **S26.** For `L ≥ 1` the backward term lies between `log(p10/p00)` and `log(p11/p01)`. -/
theorem backTerm_mem_Icc (hp : ChainParams p00 p11) (lam : ℕ → ℝ) (b : ℝ) (t L : ℕ) :
    min (log ((1 - p11) / p00)) (log (p11 / (1 - p00))) ≤ backTerm p00 p11 lam b t (L + 1) ∧
      backTerm p00 p11 lam b t (L + 1) ≤ max (log ((1 - p11) / p00)) (log (p11 / (1 - p00))) := by
  rw [backTerm_succ]
  by_cases h0 : p00 + p11 - 1 = 0
  · rw [(constant_of_secondEigenvalue_eq_zero hp h0).2.1]
    exact ⟨min_le_left _ _, le_max_left _ _⟩
  · obtain ⟨h1, h2⟩ := backward_mem_range hp h0 (backTerm p00 p11 lam b (t + 1) L + lam (t + 1))
    exact ⟨h1.le, h2.le⟩

/-- **S26.** Strictly inside the range when `λ₂ ≠ 0`. -/
theorem backTerm_mem_range (hp : ChainParams p00 p11) (hne : p00 + p11 - 1 ≠ 0) (lam : ℕ → ℝ)
    (b : ℝ) (t L : ℕ) :
    min (log ((1 - p11) / p00)) (log (p11 / (1 - p00))) < backTerm p00 p11 lam b t (L + 1) ∧
      backTerm p00 p11 lam b t (L + 1) < max (log ((1 - p11) / p00)) (log (p11 / (1 - p00))) :=
  backward_mem_range hp hne _

/-- Waiting `L + j` steps is waiting `L` steps toward the backward term of the last `j`. -/
theorem backTerm_add (lam : ℕ → ℝ) (b : ℝ) (t L j : ℕ) :
    backTerm p00 p11 lam b t (L + j) =
      backTerm p00 p11 lam (backTerm p00 p11 lam b (t + L) j) t L := by
  induction L generalizing t with
  | zero => simp [backTerm_zero]
  | succ L ih =>
    rw [show L + 1 + j = L + j + 1 by omega, backTerm_succ, backTerm_succ, ih (t + 1),
      show t + 1 + L = t + (L + 1) by omega]

theorem abs_backTerm_sub_le_pow (hp : ChainParams p00 p11) (lam : ℕ → ℝ) (b b' : ℝ) (t L : ℕ) :
    |backTerm p00 p11 lam b t L - backTerm p00 p11 lam b' t L| ≤
      chainRate p00 p11 ^ L * |b - b'| := by
  induction L generalizing t with
  | zero => simp [backTerm_zero]
  | succ L ih =>
    rw [backTerm_succ, backTerm_succ]
    calc _ ≤ chainRate p00 p11 * |backTerm p00 p11 lam b (t + 1) L + lam (t + 1) -
          (backTerm p00 p11 lam b' (t + 1) L + lam (t + 1))| := abs_backward_sub_le hp _ _
      _ = chainRate p00 p11 *
          |backTerm p00 p11 lam b (t + 1) L - backTerm p00 p11 lam b' (t + 1) L| := by
          rw [add_sub_add_right_eq_sub]
      _ ≤ chainRate p00 p11 * (chainRate p00 p11 ^ L * |b - b'|) :=
          mul_le_mul_of_nonneg_left (ih _) (chainRate_nonneg hp)
      _ = _ := by ring

theorem abs_backTerm_sub_le_diam (hp : ChainParams p00 p11) (lam : ℕ → ℝ) (b b' : ℝ) (t L : ℕ) :
    |backTerm p00 p11 lam b t (L + 1) - backTerm p00 p11 lam b' t (L + 1)| ≤
      chainDiam p00 p11 * chainRate p00 p11 ^ L := by
  induction L generalizing t with
  | zero =>
    rw [backTerm_succ, backTerm_succ, pow_zero, mul_one]
    exact abs_backward_sub_le_diam hp _ _
  | succ L ih =>
    rw [backTerm_succ, backTerm_succ (L := L + 1)]
    calc _ ≤ chainRate p00 p11 * |backTerm p00 p11 lam b (t + 1) (L + 1) + lam (t + 1) -
          (backTerm p00 p11 lam b' (t + 1) (L + 1) + lam (t + 1))| := abs_backward_sub_le hp _ _
      _ = chainRate p00 p11 *
          |backTerm p00 p11 lam b (t + 1) (L + 1) - backTerm p00 p11 lam b' (t + 1) (L + 1)| := by
          rw [add_sub_add_right_eq_sub]
      _ ≤ chainRate p00 p11 * (chainDiam p00 p11 * chainRate p00 p11 ^ L) :=
          mul_le_mul_of_nonneg_left (ih _) (chainRate_nonneg hp)
      _ = _ := by ring

/-- **S26, the gain of waiting.** For `1 ≤ L ≤ L′` (here `L + 1 ≤ L′ + 1`), the backward terms for
lookahead `L` and `L′` differ by at most `Δ·τ^(L−1)`, on every observation sequence. -/
theorem abs_lookahead_sub_le (hp : ChainParams p00 p11) (lam : ℕ → ℝ) (t : ℕ) {L L' : ℕ}
    (hLL : L ≤ L') :
    |backTerm p00 p11 lam 0 t (L + 1) - backTerm p00 p11 lam 0 t (L' + 1)| ≤
      chainDiam p00 p11 * chainRate p00 p11 ^ L := by
  obtain ⟨j, rfl⟩ := Nat.exists_eq_add_of_le hLL
  rw [show L + j + 1 = L + 1 + j by omega, backTerm_add lam 0 t (L + 1) j]
  exact abs_backTerm_sub_le_diam hp lam _ _ t L

/-! ### Figure 14.6's interval -/

set_option exponentiation.threshold 14000 in
/-- `log 10 ∈ (2.3024, 2.3027)`, from `2^13287 < 10^4000` and `10^500 < 2^1661`. -/
theorem log10_bounds : (2.3024 : ℝ) < log 10 ∧ log 10 < 2.3027 := by
  have h2l := Real.log_two_gt_d9
  have h2u := Real.log_two_lt_d9
  have hlo : (2 : ℝ) ^ 13287 < 10 ^ 4000 := by norm_num
  have hhi : (10 : ℝ) ^ 500 < 2 ^ 1661 := by norm_num
  have e1 := Real.log_lt_log (by positivity) hlo
  have e2 := Real.log_lt_log (by positivity) hhi
  rw [Real.log_pow, Real.log_pow] at e1 e2
  push_cast at e1 e2
  constructor <;> linarith

/-- `log(10/19) ∈ (−0.6422, −0.6418)`, from `2^25·10^27 < 19^27` and `19^68 < 2^63·10^68`. -/
theorem log_ten_div_nineteen_bounds : (-0.6422 : ℝ) < log (10 / 19) ∧ log (10 / 19) < -0.6418 := by
  have h2l := Real.log_two_gt_d9
  have h2u := Real.log_two_lt_d9
  have hlo : (2 : ℝ) ^ 25 * 10 ^ 27 < 19 ^ 27 := by norm_num
  have hhi : (19 : ℝ) ^ 68 < 2 ^ 63 * 10 ^ 68 := by norm_num
  have e1 := Real.log_lt_log (by positivity) hlo
  have e2 := Real.log_lt_log (by positivity) hhi
  rw [Real.log_mul (by positivity) (by positivity), Real.log_pow, Real.log_pow,
    Real.log_pow] at e1 e2
  push_cast at e1 e2
  rw [log_div (by norm_num) (by norm_num)]
  constructor <;> linarith

/-- **S26, check values.** For Figure 14.6's chain the lookahead interval runs from
`log(10/19) ∈ (−0.6422, −0.6418)` to `log 10 ∈ (2.3024, 2.3027)`. -/
theorem fig146_lookahead_interval :
    log ((1 - 1 / 2) / (19 / 20)) = log (10 / 19) ∧ log ((1 / 2) / (1 - 19 / 20)) = log 10 ∧
      (-0.6422 : ℝ) < log (10 / 19) ∧ log (10 / 19) < -0.6418 ∧
      (2.3024 : ℝ) < log 10 ∧ log 10 < 2.3027 :=
  ⟨by norm_num, by norm_num, log_ten_div_nineteen_bounds.1, log_ten_div_nineteen_bounds.2,
    log10_bounds.1, log10_bounds.2⟩

/-! ### The mirror of S25 -/

section Sharp

variable {A B C D : ℝ}

theorem iterate_shift_conj (A B C D c : ℝ) (k : ℕ) (z : ℝ) :
    (fun z => mob A B C D (z + c))^[k] z + c = (fun y => mob A B C D y + c)^[k] (z + c) := by
  induction k generalizing z with
  | zero => rfl
  | succ k ih => rw [Function.iterate_succ_apply', Function.iterate_succ_apply', ← ih]

/-- The map `z ↦ mob(z + c)`, shifted to fix `b* = mob(ℓ*)`, expands distances near `b*` by at
least `ρ'^k`. -/
theorem mob_shift_iterate_lower (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) {ρ' : ℝ}
    (hρ0 : 0 ≤ ρ') (hρ' : ρ' < rate A B C D) :
    ∃ δ > 0, ∀ k x y, |x - mob A B C D (critical A B C D)| ≤ δ →
      |y - mob A B C D (critical A B C D)| ≤ δ →
      ρ' ^ k * |x - y| ≤
        |(fun z => mob A B C D (z + (critical A B C D - mob A B C D (critical A B C D))))^[k] x -
          (fun z => mob A B C D
            (z + (critical A B C D - mob A B C D (critical A B C D))))^[k] y| := by
  obtain ⟨δ, hδ, hlow⟩ := mob_iterate_lower hA hB hC hD hρ0 hρ'
  refine ⟨δ, hδ, fun k x y hx hy => ?_⟩
  set c := critical A B C D - mob A B C D (critical A B C D)
  have h := hlow k (x + c) (y + c) (by simp only [c]; ring_nf; ring_nf at hx; exact hx)
    (by simp only [c]; ring_nf; ring_nf at hy; exact hy)
  rw [← iterate_shift_conj, ← iterate_shift_conj, add_sub_add_right_eq_sub,
    add_sub_add_right_eq_sub] at h
  exact h

theorem mob_injective (hA : 0 < A) (hB : 0 < B) (hC : 0 < C) (hD : 0 < D) (hne : B * C ≠ A * D) :
    Function.Injective (mob A B C D) := by
  intro x y hxy
  have hux := exp_pos x
  have huy := exp_pos y
  have hq : (A + B * exp x) / (C + D * exp x) = (A + B * exp y) / (C + D * exp y) :=
    Real.log_injOn_pos (Set.mem_Ioi.2 (by positivity)) (Set.mem_Ioi.2 (by positivity)) hxy
  rw [div_eq_div_iff (by positivity) (by positivity)] at hq
  have h : (B * C - A * D) * (exp x - exp y) = 0 := by linear_combination hq
  rcases mul_eq_zero.1 h with h | h
  · exact absurd (sub_eq_zero.1 h) hne
  · exact Real.exp_injective (sub_eq_zero.1 h)

end Sharp

/-- `m* = ½·log(p00·p10/(p01·p11))`, where `|h′|` attains `τ`. -/
noncomputable def mStar (p00 p11 : ℝ) : ℝ :=
  critical (1 - p11) p11 p00 (1 - p00)

theorem mStar_eq (hp : ChainParams p00 p11) :
    mStar p00 p11 = log (p00 * (1 - p11) / ((1 - p00) * p11)) / 2 := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  rw [mStar, critical_eq_half_log hD hB hC hA]
  congr 2
  ring

/-- The constant evidence `λ = m* − h(m*)`. -/
noncomputable def backLam (p00 p11 : ℝ) : ℝ :=
  mStar p00 p11 - backward p00 p11 (mStar p00 p11)

/-- The fixed point `b* = h(m*)` of `b ↦ h(b + λ)`. -/
noncomputable def bStar (p00 p11 : ℝ) : ℝ :=
  backward p00 p11 (mStar p00 p11)

theorem backTerm_const (c b : ℝ) (t L : ℕ) :
    backTerm p00 p11 (fun _ => c) b t L = (fun z => backward p00 p11 (z + c))^[L] b := by
  induction L generalizing t with
  | zero => rfl
  | succ L ih => rw [backTerm_succ, ih, Function.iterate_succ_apply']

theorem backTerm_congr {lam lam' : ℕ → ℝ} (b : ℝ) {t L : ℕ}
    (h : ∀ s, t < s → s ≤ t + L → lam s = lam' s) :
    backTerm p00 p11 lam b t L = backTerm p00 p11 lam' b t L := by
  induction L generalizing t with
  | zero => rfl
  | succ L ih =>
    rw [backTerm_succ, backTerm_succ, ih fun s hs hs' => h s (by omega) (by omega),
      h (t + 1) (by omega) (by omega)]

/-- **S26, mirror of S25.** Under `λ = m* − h(m*)` the point `b* = h(m*)` is fixed. -/
theorem back_sharp_fixed (t L : ℕ) :
    backTerm p00 p11 (fun _ => backLam p00 p11) (bStar p00 p11) t L = bStar p00 p11 := by
  rw [backTerm_const]
  exact Function.iterate_fixed (by simp [backLam, bStar]) L

/-- **S26, mirror of S25.** The `L`-step backward map has derivative `h′(m*)^L` at `b*`, of absolute
value `τ^L`. -/
theorem back_sharp_hasDerivAt (hp : ChainParams p00 p11) (t L : ℕ) :
    ∃ d, |d| = chainRate p00 p11 ∧
      HasDerivAt (fun b => backTerm p00 p11 (fun _ => backLam p00 p11) b t L) (d ^ L)
        (bStar p00 p11) ∧ |d ^ L| = chainRate p00 p11 ^ L := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  have hd : |mobDeriv (1 - p11) p11 p00 (1 - p00) (mStar p00 p11)| = chainRate p00 p11 := by
    rw [← backward_rate]
    exact abs_deriv_mob_at_critical hD hB hC hA
  refine ⟨mobDeriv (1 - p11) p11 p00 (1 - p00) (mStar p00 p11), hd, ?_, ?_⟩
  · have hsum : bStar p00 p11 + backLam p00 p11 = mStar p00 p11 := by simp [bStar, backLam]
    have hG : HasDerivAt (fun z => backward p00 p11 (z + backLam p00 p11))
        (mobDeriv (1 - p11) p11 p00 (1 - p00) (mStar p00 p11)) (bStar p00 p11) := by
      have h1 := hasDerivAt_mob hD hB hC hA (bStar p00 p11 + backLam p00 p11)
      have h2 := h1.comp (bStar p00 p11) ((hasDerivAt_id' (bStar p00 p11)).add_const
        (backLam p00 p11))
      rw [mul_one, hsum] at h2
      exact h2
    have hfix : backward p00 p11 (bStar p00 p11 + backLam p00 p11) = bStar p00 p11 := by
      simp [bStar, backLam]
    have h := HasDerivAt.iterate _ hG hfix L
    have hfun : (fun b => backTerm p00 p11 (fun _ => backLam p00 p11) b t L) =
        (fun z => backward p00 p11 (z + backLam p00 p11))^[L] :=
      funext fun b => backTerm_const _ b t L
    rw [hfun]
    exact h
  · rw [abs_pow, hd]

/-- The lower bound for the backward map near `b*`, in the chain's parameters. -/
theorem back_iterate_lower (hp : ChainParams p00 p11) {ρ' : ℝ} (hρ0 : 0 ≤ ρ')
    (hρ' : ρ' < chainRate p00 p11) :
    ∃ δ > 0, ∀ k x y, |x - bStar p00 p11| ≤ δ → |y - bStar p00 p11| ≤ δ →
      ρ' ^ k * |x - y| ≤ |(fun z => backward p00 p11 (z + backLam p00 p11))^[k] x -
        (fun z => backward p00 p11 (z + backLam p00 p11))^[k] y| := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  exact mob_shift_iterate_lower hD hB hC hA hρ0 (by rw [backward_rate]; exact hρ')

/-- **S26, mirror of S25.** For `0 ≤ ρ < τ` there are two terminal values whose backward terms under
the constant evidence `m* − h(m*)` stay further apart than `C·ρ^L` at some `L`, for every `C`. -/
theorem back_rate_sharp (hp : ChainParams p00 p11) {ρ : ℝ} (hρ0 : 0 ≤ ρ)
    (hρ : ρ < chainRate p00 p11) :
    ∃ a b : ℝ, ∀ C : ℝ, ∃ L : ℕ, C * ρ ^ L <
      |backTerm p00 p11 (fun _ => backLam p00 p11) a 0 L -
        backTerm p00 p11 (fun _ => backLam p00 p11) b 0 L| := by
  set ρ' := (ρ + chainRate p00 p11) / 2
  have hρ'pos : 0 < ρ' := by simp only [ρ']; linarith
  have hρρ' : ρ < ρ' := by simp only [ρ']; linarith
  obtain ⟨δ, hδ, hlow⟩ := back_iterate_lower hp hρ'pos.le (by simp only [ρ']; linarith)
  refine ⟨bStar p00 p11 + δ, bStar p00 p11 - δ, fun C => ?_⟩
  have hrun : ∀ L, ρ' ^ L * (2 * δ) ≤
      |backTerm p00 p11 (fun _ => backLam p00 p11) (bStar p00 p11 + δ) 0 L -
        backTerm p00 p11 (fun _ => backLam p00 p11) (bStar p00 p11 - δ) 0 L| := fun L => by
    rw [backTerm_const, backTerm_const]
    have h := hlow L (bStar p00 p11 + δ) (bStar p00 p11 - δ) (by simp [abs_of_pos hδ])
      (by simp [abs_of_pos hδ])
    rw [show bStar p00 p11 + δ - (bStar p00 p11 - δ) = 2 * δ by ring,
      abs_of_pos (by linarith : (0 : ℝ) < 2 * δ)] at h
    exact h
  rcases le_or_gt C 0 with hC0 | hC0
  · refine ⟨0, ?_⟩
    have := hrun 0
    simp only [pow_zero, one_mul, mul_one] at this ⊢
    linarith
  · obtain ⟨L, hL⟩ := exists_pow_lt_of_lt_one (div_pos (by linarith : (0 : ℝ) < 2 * δ) hC0)
      ((div_lt_one hρ'pos).2 hρρ')
    refine ⟨L, lt_of_lt_of_le ?_ (hrun L)⟩
    have hpow : 0 < ρ' ^ L := pow_pos hρ'pos L
    rw [lt_div_iff₀ hC0, div_pow, div_mul_eq_mul_div, div_lt_iff₀ hpow] at hL
    linarith

/-- **S26, mirror of S25.** No start-free bound `C·ρ^L` on backward terms of `L + 1` steps, the
range of `abs_backTerm_sub_le_diam`, holds for all sequences and terminal values when
`0 ≤ ρ < τ`. At `ρ = τ` it holds with `C = Δ` (`back_succ_bound_at_rate`). -/
theorem no_faster_back_bound (hp : ChainParams p00 p11) {ρ : ℝ} (hρ0 : 0 ≤ ρ)
    (hρ : ρ < chainRate p00 p11) :
    ¬ ∃ C : ℝ, ∀ (lam : ℕ → ℝ) (a b : ℝ) (t L : ℕ),
      |backTerm p00 p11 lam a t (L + 1) - backTerm p00 p11 lam b t (L + 1)| ≤ C * ρ ^ L := by
  rintro ⟨C, hC⟩
  have hC0 : 0 ≤ C := by
    have := hC (fun _ => 0) 0 0 0 0
    simpa using this
  have hτ : 0 < chainRate p00 p11 := hρ0.trans_lt hρ
  set ρ₁ := max ρ (chainRate p00 p11 / 2)
  have hρ₁pos : 0 < ρ₁ := lt_max_of_lt_right (by linarith)
  have hρ₁ : ρ₁ < chainRate p00 p11 := max_lt hρ (by linarith)
  have hle : ρ ≤ ρ₁ := le_max_left _ _
  obtain ⟨a, b, h⟩ := back_rate_sharp hp hρ₁pos.le hρ₁
  obtain ⟨L, hL⟩ := h (max |a - b| (C / ρ₁))
  cases L with
  | zero =>
    simp only [pow_zero, mul_one, backTerm_zero] at hL
    exact absurd (le_max_left _ _) (not_le.2 hL)
  | succ j =>
    have h1 := hC (fun _ => backLam p00 p11) a b 0 j
    have h2 : C * ρ ^ j ≤ C * ρ₁ ^ j :=
      mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hρ0 hle j) hC0
    have h3 : C * ρ₁ ^ j = C / ρ₁ * ρ₁ ^ (j + 1) := by
      rw [div_mul_eq_mul_div, eq_div_iff hρ₁pos.ne', pow_succ]
      ring
    have h4 : C / ρ₁ * ρ₁ ^ (j + 1) ≤ max |a - b| (C / ρ₁) * ρ₁ ^ (j + 1) :=
      mul_le_mul_of_nonneg_right (le_max_right _ _) (pow_nonneg hρ₁pos.le _)
    linarith

/-- At `ρ = τ` the bound that `no_faster_back_bound` rules out for `ρ < τ` holds, with `C = Δ`. -/
theorem back_succ_bound_at_rate (hp : ChainParams p00 p11) :
    ∃ C : ℝ, ∀ (lam : ℕ → ℝ) (a b : ℝ) (t L : ℕ),
      |backTerm p00 p11 lam a t (L + 1) - backTerm p00 p11 lam b t (L + 1)| ≤
        C * chainRate p00 p11 ^ L :=
  ⟨chainDiam p00 p11, abs_backTerm_sub_le_diam hp⟩

theorem no_faster_back_lipschitz (hp : ChainParams p00 p11) {ρ : ℝ} (hρ0 : 0 ≤ ρ)
    (hρ : ρ < chainRate p00 p11) :
    ¬ ∃ C : ℝ, ∀ (lam : ℕ → ℝ) (a b : ℝ) (t L : ℕ),
      |backTerm p00 p11 lam a t L - backTerm p00 p11 lam b t L| ≤ C * ρ ^ L * |a - b| := by
  rintro ⟨C, hC⟩
  obtain ⟨a, b, h⟩ := back_rate_sharp hp hρ0 hρ
  obtain ⟨L, hL⟩ := h (C * |a - b|)
  have := hC (fun _ => backLam p00 p11) a b 0 L
  nlinarith

/-- **S26, the gain of one more step is sharp.** For `0 ≤ ρ < τ` and every `C` there are a
lookahead `L` and an observation sequence on which lookahead `L + 1` moves the backward term at
site 0 by more than `C·ρ^L`. So the value of waiting decays at rate exactly `τ`. -/
theorem lookahead_gain_sharp (hp : ChainParams p00 p11) {ρ : ℝ} (hρ0 : 0 ≤ ρ)
    (hρ : ρ < chainRate p00 p11) (C : ℝ) :
    ∃ (L : ℕ) (lam : ℕ → ℝ), C * ρ ^ L <
      |backTerm p00 p11 lam 0 0 L - backTerm p00 p11 lam 0 0 (L + 1)| := by
  obtain ⟨hA, hB, hC, hD⟩ := hp.pos
  set τ := chainRate p00 p11
  set G := fun z => backward p00 p11 (z + backLam p00 p11)
  set b := bStar p00 p11
  set ρ' := (ρ + τ) / 2
  have hρ'pos : 0 < ρ' := by simp only [ρ']; linarith
  have hρρ' : ρ < ρ' := by simp only [ρ']; linarith
  have hτ1 : τ < 1 := chainRate_lt_one hp
  have hτ0 : 0 ≤ τ := chainRate_nonneg hp
  obtain ⟨δ, hδ, hlow⟩ := back_iterate_lower hp hρ'pos.le (by simp only [ρ']; linarith)
  -- `h` is injective, so some `y₀ ∈ {0, 1}` has `h(y₀) ≠ 0`
  have hne : p11 * p00 ≠ (1 - p11) * (1 - p00) := fun heq => by
    have h0 := rate_eq_zero_of_eq (A := 1 - p11) (D := 1 - p00) heq
    rw [backward_rate] at h0
    simp only [τ] at hρ
    linarith
  have hinj : Function.Injective (backward p00 p11) := mob_injective hD hB hC hA hne
  obtain ⟨y₀, hy₀⟩ : ∃ y₀ : ℝ, backward p00 p11 y₀ ≠ 0 := by
    by_cases h0 : backward p00 p11 0 = 0
    · exact ⟨1, fun h1 => one_ne_zero (hinj (h1.trans h0.symm))⟩
    · exact ⟨0, h0⟩
  set z := backward p00 p11 y₀
  have hGinj : Function.Injective G := fun x y hxy => by
    simpa using hinj hxy
  have hGfix : G b = b := by simp [G, b, bStar, backLam]
  -- `G` contracts toward `b*`
  have hcontr : ∀ j x, |G^[j] x - b| ≤ τ ^ j * |x - b| := fun j x => by
    have h := abs_backTerm_sub_le_pow hp (fun _ => backLam p00 p11) x b 0 j
    rwa [backTerm_const, backTerm_const, Function.iterate_fixed hGfix] at h
  obtain ⟨j, hj⟩ := exists_pow_lt_of_lt_one
    (div_pos hδ (by positivity : (0 : ℝ) < 1 + |0 - b| + |z - b|)) hτ1
  rw [lt_div_iff₀ (by positivity)] at hj
  have hnear : ∀ x, x = 0 ∨ x = z → |G^[j] x - b| ≤ δ := fun x hx => by
    have h := hcontr j x
    have hxb : |x - b| ≤ 1 + |0 - b| + |z - b| := by
      rcases hx with rfl | rfl <;> linarith [abs_nonneg (0 - b), abs_nonneg (z - b)]
    nlinarith [pow_nonneg hτ0 j]
  set κ := |G^[j] 0 - G^[j] z|
  have hκ : 0 < κ := abs_pos.2 (sub_ne_zero.2 fun h => hy₀ ((hGinj.iterate j h).symm))
  -- the gain after `j + n` steps is at least `ρ'^n·κ`
  have hgain : ∀ n, ρ' ^ n * κ ≤ |G^[n + j] 0 - G^[n + j] z| := fun n => by
    rw [Function.iterate_add_apply, Function.iterate_add_apply]
    exact hlow n _ _ (hnear 0 (Or.inl rfl)) (hnear z (Or.inr rfl))
  -- the observation sequence: `m* − h(m*)` everywhere except `y₀` at the far end
  have hseq : ∀ L, |backTerm p00 p11 (fun s => if s = L + 1 then y₀ else backLam p00 p11) 0 0 L -
      backTerm p00 p11 (fun s => if s = L + 1 then y₀ else backLam p00 p11) 0 0 (L + 1)| =
      |G^[L] 0 - G^[L] z| := fun L => by
    set lamy : ℕ → ℝ := fun s => if s = L + 1 then y₀ else backLam p00 p11
    have hterm : backTerm p00 p11 lamy 0 L 1 = z := by
      rw [backTerm_succ, backTerm_zero, zero_add]
      exact congrArg (backward p00 p11) (if_pos rfl)
    have hagree : ∀ s, 0 < s → s ≤ 0 + L → lamy s = (fun _ => backLam p00 p11) s :=
      fun s _ hs => if_neg (by omega)
    rw [backTerm_add lamy 0 0 L 1, zero_add, hterm,
      backTerm_congr (lam := lamy) (lam' := fun _ => backLam p00 p11) 0 hagree,
      backTerm_congr (lam := lamy) (lam' := fun _ => backLam p00 p11) z hagree,
      backTerm_const, backTerm_const]
  rcases le_or_gt (C * ρ ^ j) 0 with hC0 | hC0
  · refine ⟨0 + j, fun s => if s = 0 + j + 1 then y₀ else backLam p00 p11, ?_⟩
    rw [hseq]
    have := hgain 0
    rw [pow_zero, one_mul] at this
    have hρj : C * ρ ^ (0 + j) ≤ 0 := by rw [zero_add]; exact hC0
    linarith
  · obtain ⟨n, hn⟩ := exists_pow_lt_of_lt_one (div_pos hκ hC0) ((div_lt_one hρ'pos).2 hρρ')
    refine ⟨n + j, fun s => if s = n + j + 1 then y₀ else backLam p00 p11, ?_⟩
    rw [hseq]
    refine lt_of_lt_of_le ?_ (hgain n)
    have hpow : 0 < ρ' ^ n := pow_pos hρ'pos n
    rw [lt_div_iff₀ hC0, div_pow, div_mul_eq_mul_div, div_lt_iff₀ hpow] at hn
    rw [pow_add]
    nlinarith

/-! ### Witnesses -/

theorem log_smoothMass_witness (t L : ℕ) :
    log (smoothMass (19 / 20) (1 / 2) (fun _ _ => 1) t L 1 /
        smoothMass (19 / 20) (1 / 2) (fun _ _ => 1) t L 0) =
      filt (19 / 20) (1 / 2) (fun _ => 0) 0 t + backTerm (19 / 20) (1 / 2) (fun _ => 0) 0 t L := by
  have h := log_smoothMass chainParams_fig146 (w := fun _ _ => 1) (fun _ _ => one_pos) t L
  simpa [logOdds] using h

theorem abs_lookahead_witness (lam : ℕ → ℝ) (t : ℕ) :
    |backTerm (19 / 20) (1 / 2) lam 0 t 1 - backTerm (19 / 20) (1 / 2) lam 0 t 5| ≤ log 19 := by
  have h := abs_lookahead_sub_le chainParams_fig146 lam t (show 0 ≤ 4 by norm_num)
  rwa [chainDiam_fig146, pow_zero, mul_one] at h

theorem lookahead_gain_sharp_witness (C : ℝ) :
    ∃ (L : ℕ) (lam : ℕ → ℝ), C * (1 / 2) ^ L <
      |backTerm (4 / 5) (4 / 5) lam 0 0 L - backTerm (4 / 5) (4 / 5) lam 0 0 (L + 1)| :=
  lookahead_gain_sharp chainParams_fourFifths (by norm_num)
    (by rw [chainRate_fourFifths]; norm_num) C

#print axioms log_smoothMass
#print axioms backTerm_mem_Icc
#print axioms backTerm_mem_range
#print axioms abs_lookahead_sub_le
#print axioms fig146_lookahead_interval
#print axioms back_sharp_fixed
#print axioms back_sharp_hasDerivAt
#print axioms back_rate_sharp
#print axioms no_faster_back_bound
#print axioms back_succ_bound_at_rate
#print axioms no_faster_back_lipschitz
#print axioms lookahead_gain_sharp
#print axioms log_smoothMass_witness
#print axioms abs_lookahead_witness
#print axioms lookahead_gain_sharp_witness

end HiddenState
