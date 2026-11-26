import Enthymemata.ReversibleJump.PathLaw

/-!
# Theorem 12.21 as a probability (S115)

Statement S115 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, Levin and Peres,
Theorem 12.21 and (12.29), on the path law of S107. After a burn-in `r` from `x`, the probability
that the average of `t` states is `η` or more from `μ(h)` is at most `2·Var_μ(h)/(c·t·η²)` plus half
the distance of `Pʳ(x, ·)` to `μ`.

* `chebyshev_weights` (S115a): `W{|Z| ≥ η} ≤ Σ_ω W(ω)·Z(ω)²/η²` for nonnegative weights.
* `sum_mul_le_half_tv`: `Σ_y v(y)·p(y) ≤ ½·Σ_y |v(y)|` when `Σ v = 0` and `0 ≤ p ≤ 1`.
* `farEvent`, `far_prob_le` (S115b).
* `far_prob_le_eps` (S115c), the source's form (12.29).
* `ReachHyp.far_prob_le` (S115d): S99b's chain, for an event.
-/

open Finset

namespace ReversibleJump

/-- **S115a, Chebyshev for weights.** -/
theorem chebyshev_weights {Ω : Type*} [Fintype Ω] {W Z : Ω → ℝ} (hW : ∀ ω, 0 ≤ W ω) {η : ℝ}
    (hη : 0 < η) :
    ∑ ω, W ω * (if η ≤ |Z ω| then 1 else 0) ≤ (∑ ω, W ω * Z ω ^ 2) / η ^ 2 := by
  rw [le_div_iff₀ (by positivity), sum_mul]
  refine sum_le_sum fun ω _ => ?_
  split_ifs with h
  · have h2 : η ^ 2 ≤ Z ω ^ 2 := by
      rw [← sq_abs (Z ω)]
      exact pow_le_pow_left₀ hη.le h 2
    nlinarith [hW ω]
  · rw [mul_zero, zero_mul]
    exact mul_nonneg (hW ω) (sq_nonneg _)

/-- A signed vector of total zero moves a `[0, 1]`-valued function by at most half its mass. -/
theorem sum_mul_le_half_tv {X : Type*} [Fintype X] {v p : X → ℝ} (hv : ∑ y, v y = 0)
    (hp0 : ∀ y, 0 ≤ p y) (hp1 : ∀ y, p y ≤ 1) :
    ∑ y, v y * p y ≤ (1 / 2) * ∑ y, |v y| := by
  have h1 : ∀ y, v y * p y ≤ max (v y) 0 := fun y => by
    rcases le_total 0 (v y) with h | h
    · rw [max_eq_left h]; nlinarith [hp1 y, hp0 y]
    · rw [max_eq_right h]; nlinarith [hp0 y]
  have h2 : ∀ y, max (v y) 0 = (|v y| + v y) / 2 := fun y => by
    rcases le_total 0 (v y) with h | h
    · rw [max_eq_left h, abs_of_nonneg h]; ring
    · rw [max_eq_right h, abs_of_nonpos h]; ring
  calc ∑ y, v y * p y ≤ ∑ y, max (v y) 0 := sum_le_sum fun y _ => h1 y
    _ = ∑ y, (|v y| + v y) / 2 := sum_congr rfl fun y _ => h2 y
    _ = (1 / 2) * ∑ y, |v y| := by rw [← sum_div, sum_add_distrib, hv]; ring

section Far

variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ} {μ h g : X → ℝ}

variable (μ h) in
/-- The indicator that the average of `h` along a path is `η` or more from `μ(h)`. -/
noncomputable def farEvent (η : ℝ) {k : ℕ} (ω : Fin (k + 1) → X) : ℝ :=
  if η ≤ |(1 / (k + 1 : ℝ)) * ∑ i, h (ω i) - mean μ h| then 1 else 0

/-- **S115b.** Under S106d's hypotheses, for `η > 0`, a burn-in `r` and `t = k + 1` states: the
probability, under the path law from `x`, that the average over the times `r, …, r + k` is `η` or
more from `μ(h)` is at most `2·Var_μ(h)/(c·t·η²) + ½·Σ_y |Pʳ(x, y) − μ(y)|`. -/
theorem RevChain.far_prob_le (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    {c : ℝ} (hc : Poincare (flow μ P) μ c) (hc0 : 0 < c) {η : ℝ} (hη : 0 < η) (x : X)
    (r k : ℕ) :
    ∑ ω : Fin (r + k + 1) → X, pathWeight P x ω *
        farEvent μ h η (fun i : Fin (k + 1) => ω ⟨r + i, by omega⟩) ≤
      2 * variance μ h / (c * (k + 1 : ℕ) * η ^ 2) +
        (1 / 2) * ∑ y, |(P ^ r) x y - μ y| := by
  have hP1 := hP.row_sum
  rw [path_shift hP1 x r k (farEvent μ h η)]
  set p : X → ℝ := fun y => ∑ ω' : Fin (k + 1) → X, pathWeight P y ω' * farEvent μ h η ω' with hp
  have hf01 : ∀ {k' : ℕ} (ω' : Fin (k' + 1) → X), 0 ≤ farEvent μ h η ω' ∧ farEvent μ h η ω' ≤ 1 :=
    fun ω' => by unfold farEvent; split_ifs <;> norm_num
  have hp0 : ∀ y, 0 ≤ p y := fun y => sum_nonneg fun ω' _ =>
    mul_nonneg (pathWeight_nonneg hP.nonneg y ω') (hf01 ω').1
  have hp1 : ∀ y, p y ≤ 1 := fun y => by
    calc p y ≤ ∑ ω' : Fin (k + 1) → X, pathWeight P y ω' := sum_le_sum fun ω' _ =>
          mul_le_of_le_one_right (pathWeight_nonneg hP.nonneg y ω') (hf01 ω').2
      _ = 1 := sum_pathWeight hP1 y k
  -- the stationary part, by Chebyshev and S106d
  have hstat : ∑ y, μ y * p y ≤ 2 * variance μ h / (c * (k + 1 : ℕ) * η ^ 2) := by
    have hcheb : ∀ y, p y ≤ (∑ ω' : Fin (k + 1) → X, pathWeight P y ω' *
        ((1 / (k + 1 : ℝ)) * ∑ i, h (ω' i) - mean μ h) ^ 2) / η ^ 2 := fun y =>
      chebyshev_weights (fun ω' => pathWeight_nonneg hP.nonneg y ω') hη
    have hmse := path_stationary_mse_le hP hg hc hc0 k
    calc ∑ y, μ y * p y ≤ ∑ y, μ y * ((∑ ω' : Fin (k + 1) → X, pathWeight P y ω' *
          ((1 / (k + 1 : ℝ)) * ∑ i, h (ω' i) - mean μ h) ^ 2) / η ^ 2) :=
          sum_le_sum fun y _ => mul_le_mul_of_nonneg_left (hcheb y) (hP.mu_nonneg y)
      _ = (∑ y, μ y * ∑ ω' : Fin (k + 1) → X, pathWeight P y ω' *
          ((1 / (k + 1 : ℝ)) * ∑ i, h (ω' i) - mean μ h) ^ 2) / η ^ 2 := by
          rw [sum_div]
          exact sum_congr rfl fun y _ => by ring
      _ ≤ (2 * variance μ h / (c * (k + 1 : ℕ))) / η ^ 2 :=
          div_le_div_of_nonneg_right hmse (by positivity)
      _ = 2 * variance μ h / (c * (k + 1 : ℕ) * η ^ 2) := by rw [div_div]
  -- the burn-in part, by the total variation
  have hv : ∑ y, ((P ^ r) x y - μ y) = 0 := by
    rw [sum_sub_distrib, matPow_row_sum hP1 r x, hP.mu_sum, sub_self]
  have htv := sum_mul_le_half_tv hv hp0 hp1
  calc ∑ y, (P ^ r) x y * p y = ∑ y, μ y * p y + ∑ y, ((P ^ r) x y - μ y) * p y := by
        rw [← sum_add_distrib]
        exact sum_congr rfl fun y _ => by ring
    _ ≤ _ := add_le_add hstat htv

/-- **S115c, the source's form (12.29).** If `½·Σ_y |Pʳ(x, y) − μ(y)| ≤ ε/2` and
`t ≥ 4·Var_μ(h)/(η²·ε·c)`, the probability is at most `ε`. -/
theorem RevChain.far_prob_le_eps (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    {c : ℝ} (hc : Poincare (flow μ P) μ c) (hc0 : 0 < c) {η ε : ℝ} (hη : 0 < η) (hε : 0 < ε)
    (x : X) (r k : ℕ) (hr : (1 / 2) * ∑ y, |(P ^ r) x y - μ y| ≤ ε / 2)
    (ht : 4 * variance μ h / (η ^ 2 * ε * c) ≤ (k + 1 : ℕ)) :
    ∑ ω : Fin (r + k + 1) → X, pathWeight P x ω *
        farEvent μ h η (fun i : Fin (k + 1) => ω ⟨r + i, by omega⟩) ≤
      ε := by
  have h1 := hP.far_prob_le hg hc hc0 hη x r k
  have hV := variance_nonneg hP.mu_nonneg hP.mu_sum h
  have hk : (0 : ℝ) < (k + 1 : ℕ) := by positivity
  have h2 : 2 * variance μ h / (c * (k + 1 : ℕ) * η ^ 2) ≤ ε / 2 := by
    rw [div_le_div_iff₀ (by positivity) (by norm_num)]
    rw [div_le_iff₀ (by positivity)] at ht
    nlinarith
  linarith

end Far

/-! ### S115d: S99b's chain -/

section Chain

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {π : Finset C → ℝ} {w : J → Finset C → ℝ} {q : J → Finset C → Finset C → ℝ} {rev : J → J}
  {F : Set (Finset C)} {b d : J}

/-- **S115d.** On S99b's chain with `|C| ≥ 1` and `q₀` as in S105c, for an event `E`, `η > 0`, an
admitted start, a burn-in `r` and `t = k + 1` states: the probability that the share of the states
in `E` is `η` or more from `μ(E)` is at most `4·|C|·μ(E)·μ(Eᶜ)/(q₀·t·η²) + (1 − δ)^⌊r/(2·|C| + 1)⌋`,
`δ` from S99b. -/
theorem ReachHyp.far_prob_le (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (hstay : 0 < kernelMatrix π w q rev ∅ ∅) (h0 : ∅ ∈ F) (hC : 0 < Fintype.card C)
    (μ : Finset C → ℝ) (hμ : μ = fun s => π s / ∑ v, π v) {q₀ : ℝ} (hq₀ : 0 < q₀)
    (hq : ∀ s ∈ F, ∀ x ∈ s, q₀ ≤ flow μ (kernelMatrix π w q rev) s (s.erase x)) :
    ∃ δ > 0, ∀ (E : Finset (Finset C)) {η : ℝ}, 0 < η → ∀ s ∈ F, ∀ r k : ℕ,
      ∑ ω : Fin (r + k + 1) → Finset C, pathWeight (kernelMatrix π w q rev) s ω *
          farEvent μ (ind E) η (fun i : Fin (k + 1) => ω ⟨r + i, by omega⟩) ≤
        4 * Fintype.card C * (mass μ E * mass μ Eᶜ) / (q₀ * (k + 1 : ℕ) * η ^ 2) +
          (1 - δ) ^ (r / (2 * Fintype.card C + 1)) := by
  subst hμ
  have hP := h.revChain hrev h0
  obtain ⟨δ, hδ, hb⟩ := h.mixingBound hrev hstay h0
  have hμF : ∀ x, x ∉ F → π x / ∑ v, π v = 0 := fun x hx => by
    have : π x = 0 := le_antisymm (not_lt.1 fun h' => hx ((h.target_pos x).1 h'))
      (h.target_nonneg x)
    rw [this, zero_div]
  have hc := h.q0_poincare_const hrev h0 hq₀ hq
  have hCr : (0 : ℝ) < Fintype.card C := by exact_mod_cast hC
  have hc0 : 0 < q₀ / (2 * Fintype.card C) := by positivity
  refine ⟨δ, hδ, fun E η hη s hs r k => ?_⟩
  have hh : ∀ y, |ind E y| ≤ 1 := fun y => by unfold ind; split_ifs <;> norm_num
  have hg := poissonSeries_solves hb hh hμF
  have h1 := hP.far_prob_le hg hc hc0 hη s r k
  have hvar := variance_ind hP.mu_sum (μ := fun s => π s / ∑ v, π v) E
  have hk : (0 : ℝ) < (k + 1 : ℕ) := by positivity
  have hconst : 2 * variance (fun s => π s / ∑ v, π v) (ind E) /
      (q₀ / (2 * Fintype.card C) * (k + 1 : ℕ) * η ^ 2) =
      4 * Fintype.card C * (mass (fun s => π s / ∑ v, π v) E *
        mass (fun s => π s / ∑ v, π v) Eᶜ) / (q₀ * (k + 1 : ℕ) * η ^ 2) := by
    rw [hvar]
    field_simp
    ring
  have htv : (1 / 2) * ∑ y, |(kernelMatrix π w q rev ^ r) s y - π y / ∑ v, π v| ≤
      (1 - δ) ^ (r / (2 * Fintype.card C + 1)) := by
    have := hb.bound s hs r
    linarith
  rw [hconst] at h1
  linarith

end Chain

end ReversibleJump
