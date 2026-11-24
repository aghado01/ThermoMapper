import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

/-!
# The schedule cancels the count law (S61)

Statement S61 of `issues/lean/free-knot-spline-statements-brief.md` (E5; the source's Lemma 3).
DiMatteo, Genovese and Kass set the birth probability at `k` knots to `c·min(1, p(k+1)/p(k))` and
the death probability at `k + 1` to `c·min(1, p(k)/p(k+1))`, for the count law `p`. Then
`b_k·p(k) = d_{k+1}·p(k+1)`, so the count law cancels from the birth–death acceptance ratio.

* `mul_min_one_inv`: `r·min(1, 1/r) = min(1, r)` for `r > 0`.
* `birth_mul_eq_death_mul`: the balance of the schedule against a law positive at `k` and `k + 1`.
* `ebicCountLaw_ratio`: for `p(k) ∝ C(C, k)^(1−γ)` and `k < C`, the ratio `p(k+1)/p(k)` is
  `((C − k)/(k + 1))^(1−γ)`, for every real `γ`.
-/

namespace ReversibleJump

/-- **S61a.** `r · min(1, 1/r) = min(1, r)` for `r > 0`. -/
theorem mul_min_one_inv {r : ℝ} (hr : 0 < r) : r * min 1 (1 / r) = min 1 r := by
  rw [mul_min_of_nonneg _ _ hr.le, mul_one, mul_one_div_cancel hr.ne', min_comm]

/-- The DMGK birth probability at `k` knots, with scale `c` and count law `p`. -/
noncomputable def birthProb (c : ℝ) (p : ℕ → ℝ) (k : ℕ) : ℝ := c * min 1 (p (k + 1) / p k)

/-- The DMGK death probability at `k + 1` knots, with scale `c` and count law `p`. -/
noncomputable def deathProb (c : ℝ) (p : ℕ → ℝ) (k : ℕ) : ℝ := c * min 1 (p k / p (k + 1))

/-- **S61b.** `b_k·p(k) = d_{k+1}·p(k+1)` for a count law positive at `k` and `k + 1`; here
`deathProb c p k` is the death probability from `k + 1` knots. -/
theorem birth_mul_eq_death_mul (c : ℝ) (p : ℕ → ℝ) (k : ℕ) (hk : 0 < p k)
    (hk1 : 0 < p (k + 1)) :
    birthProb c p k * p k = deathProb c p k * p (k + 1) := by
  have h1 : min 1 (p (k + 1) / p k) * p k = min (p k) (p (k + 1)) := by
    rw [min_mul_of_nonneg _ _ hk.le, one_mul, div_mul_cancel₀ _ hk.ne']
  have h2 : min 1 (p k / p (k + 1)) * p (k + 1) = min (p (k + 1)) (p k) := by
    rw [min_mul_of_nonneg _ _ hk1.le, one_mul, div_mul_cancel₀ _ hk1.ne']
  rw [birthProb, deathProb, mul_assoc, h1, mul_assoc, h2, min_comm]

/-- He, Yang and Kang's count law, `C(C, k)^(1−γ)`, unnormalized. -/
noncomputable def ebicCountLaw (C : ℕ) (γ : ℝ) (k : ℕ) : ℝ := ((C.choose k : ℕ) : ℝ) ^ (1 - γ)

/-- The law is positive up to `C`. -/
theorem ebicCountLaw_pos (C : ℕ) (γ : ℝ) {k : ℕ} (hk : k ≤ C) : 0 < ebicCountLaw C γ k :=
  Real.rpow_pos_of_pos (by exact_mod_cast Nat.choose_pos hk) _

/-- **S61c.** For `k < C` the ratio of successive masses is `((C − k)/(k + 1))^(1−γ)`, for every
real `γ`. -/
theorem ebicCountLaw_ratio (C : ℕ) (γ : ℝ) {k : ℕ} (hk : k < C) :
    ebicCountLaw C γ (k + 1) / ebicCountLaw C γ k = (((C : ℝ) - k) / (k + 1)) ^ (1 - γ) := by
  have hpos : (0 : ℝ) < C.choose k := by exact_mod_cast Nat.choose_pos hk.le
  have hrel : ((C.choose (k + 1) : ℕ) : ℝ) = (C.choose k : ℝ) * (((C : ℝ) - k) / (k + 1)) := by
    have h := Nat.choose_succ_right_eq C k
    have hcast : ((C - k : ℕ) : ℝ) = (C : ℝ) - k := Nat.cast_sub hk.le
    have h' : ((C.choose (k + 1) : ℕ) : ℝ) * ((k : ℝ) + 1) = (C.choose k : ℝ) * ((C : ℝ) - k) := by
      rw [← hcast]; exact_mod_cast h
    field_simp
    linarith [h']
  have hsub : (0 : ℝ) ≤ ((C : ℝ) - k) / (k + 1) := by
    have : (k : ℝ) ≤ C := by exact_mod_cast hk.le
    apply div_nonneg <;> linarith
  rw [ebicCountLaw, ebicCountLaw, hrel, Real.mul_rpow hpos.le hsub,
    mul_div_cancel_left₀ _ (Real.rpow_pos_of_pos hpos _).ne']

/-! ### Witnesses -/

/-- S61a at `r = 4`. -/
example : (4 : ℝ) * min 1 (1 / 4) = min 1 4 := mul_min_one_inv (by norm_num)

/-- S61b on the EBIC law with `C = 10`, `γ = 1/2`, at `k = 3`, and the source's `c = 0.3`. -/
example : birthProb 0.3 (ebicCountLaw 10 (1 / 2)) 3 * ebicCountLaw 10 (1 / 2) 3 =
    deathProb 0.3 (ebicCountLaw 10 (1 / 2)) 3 * ebicCountLaw 10 (1 / 2) 4 :=
  birth_mul_eq_death_mul _ _ 3 (ebicCountLaw_pos 10 _ (by norm_num))
    (ebicCountLaw_pos 10 _ (by norm_num))

/-- S61c at `C = 10`, `k = 3`: the ratio is `(7/4)^(1−γ)`. -/
example (γ : ℝ) : ebicCountLaw 10 γ 4 / ebicCountLaw 10 γ 3 = (7 / 4 : ℝ) ^ (1 - γ) := by
  rw [ebicCountLaw_ratio 10 γ (by norm_num)]
  norm_num

end ReversibleJump
