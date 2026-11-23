import Mathlib.Analysis.Fourier.ZMod
import Mathlib.Combinatorics.Additive.Energy
import Mathlib.NumberTheory.LegendreSymbol.AddCharacter

/-!
# The fourth moment of a random time sample is an additive energy (S40)

Sample `f(t) = Σ_k x(k)·χ(k·t)` at a uniformly random time `t ∈ ZMod N`, with `χ = stdAddChar`.

* `mean_sq`: `𝔼_t |f(t)|² = Σ_k |x(k)|²` (orthogonality of characters).
* `synth_sq`, `mean_fourth`, `mean_fourth_quad`: `f² = Σ_m conv(m)·χ(m·t)` for the self-convolution
  `conv(m) = Σ_a x(a)·x(m − a)`, so `𝔼_t |f(t)|⁴ = Σ_m |conv(m)|²`, which is the sum of
  `x(a)·x(b)·conj(x(c))·conj(x(d))` over all `a + b = c + d`.
* `flat_mean_sq`, `flat_mean_fourth`, `flat_variance`: for `x = s^(−1/2)` on a set `S` of `s`
  frequencies, `𝔼|f|² = 1`, `𝔼|f|⁴ = E[S]/s²` and the variance of `|f|²` is `E[S]/s² − 1`.
-/

open Finset Complex
open scoped ComplexConjugate Combinatorics.Additive

namespace TimeFrequency.SampleEnergy

variable {N : ℕ} [NeZero N]

/-- The synthesis `f(t) = Σ_k x(k)·χ(k·t)`. -/
noncomputable def synth (x : ZMod N → ℂ) (t : ZMod N) : ℂ :=
  ∑ k, x k * ZMod.stdAddChar (k * t)

/-- The self-convolution `conv(m) = Σ_a x(a)·x(m − a)`. -/
noncomputable def conv (x : ZMod N → ℂ) (m : ZMod N) : ℂ := ∑ a, x a * x (m - a)

/-- Orthogonality: `Σ_t χ(b·t) = N·[b = 0]`. -/
theorem sum_char (b : ZMod N) :
    ∑ t : ZMod N, ZMod.stdAddChar (b * t) = if b = 0 then (N : ℂ) else 0 := by
  have h := AddChar.sum_mulShift b (ZMod.isPrimitive_stdAddChar N)
  simp only [mul_comm _ b] at h
  rw [h, ZMod.card]
  split_ifs <;> simp

theorem char_mul_conj (k l t : ZMod N) :
    ZMod.stdAddChar (k * t) * conj (ZMod.stdAddChar (l * t)) = ZMod.stdAddChar ((k - l) * t) := by
  rw [← AddChar.map_neg_eq_conj, ← AddChar.map_add_eq_mul]
  congr 1
  ring

/-- `Σ_t |f(t)|² = N·Σ_k |x(k)|²`, over `ℂ`. -/
theorem sum_normSq_synth (x : ZMod N → ℂ) :
    ∑ t, ((‖synth x t‖ ^ 2 : ℝ) : ℂ) = N * ∑ k, ((‖x k‖ ^ 2 : ℝ) : ℂ) := by
  have key : ∀ t, ((‖synth x t‖ ^ 2 : ℝ) : ℂ) =
      ∑ k, ∑ l, x k * conj (x l) * ZMod.stdAddChar ((k - l) * t) := by
    intro t
    rw [Complex.ofReal_pow, ← Complex.mul_conj', synth, map_sum, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => ?_
    rw [(starRingEnd ℂ).map_mul, ← char_mul_conj]
    ring
  simp only [key]
  rw [Finset.sum_comm]
  simp only [Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum, sum_char, sub_eq_zero, mul_ite, mul_zero, Finset.sum_ite_eq,
    Finset.mem_univ, if_true]
  rw [Complex.ofReal_pow, ← Complex.mul_conj']
  ring

/-- **S40, the second moment.** `𝔼_t |f(t)|² = Σ_k |x(k)|²`. -/
theorem mean_sq (x : ZMod N → ℂ) : (∑ t, ‖synth x t‖ ^ 2) / N = ∑ k, ‖x k‖ ^ 2 := by
  have hN : (N : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne N
  have h := sum_normSq_synth x
  have h' : (∑ t, ‖synth x t‖ ^ 2 : ℝ) = N * ∑ k, ‖x k‖ ^ 2 := by
    apply Complex.ofReal_injective
    push_cast at h ⊢
    exact h
  rw [h', mul_div_cancel_left₀ _ hN]

/-- `f(t)² = Σ_m conv(m)·χ(m·t)`. -/
theorem synth_sq (x : ZMod N → ℂ) (t : ZMod N) : synth x t ^ 2 = synth (conv x) t := by
  rw [sq]
  unfold synth conv
  rw [Finset.sum_mul_sum]
  simp only [Finset.sum_mul]
  conv_rhs => rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun a _ => ?_
  refine Fintype.sum_equiv (Equiv.addLeft a) _ _ fun b => ?_
  simp only [Equiv.coe_addLeft, add_sub_cancel_left]
  rw [show (a + b) * t = a * t + b * t by ring, AddChar.map_add_eq_mul]
  ring

/-- **S40, the fourth moment.** `𝔼_t |f(t)|⁴ = Σ_m |conv(m)|²`. -/
theorem mean_fourth (x : ZMod N → ℂ) :
    (∑ t, ‖synth x t‖ ^ 4) / N = ∑ m, ‖conv x m‖ ^ 2 := by
  rw [← mean_sq (conv x)]
  congr 1
  refine Finset.sum_congr rfl fun t _ => ?_
  rw [← synth_sq, norm_pow]
  ring

/-- **S40, the fourth moment as the posed sum.** `𝔼_t |f(t)|⁴` is the sum of
`x(a)·x(b)·conj(x(c))·conj(x(d))` over all `a + b = c + d`, parametrized by `d = a + b − c`. -/
theorem mean_fourth_quad (x : ZMod N → ℂ) :
    (((∑ t, ‖synth x t‖ ^ 4) / N : ℝ) : ℂ) =
      ∑ a, ∑ b, ∑ c, x a * x b * conj (x c) * conj (x (a + b - c)) := by
  rw [mean_fourth, Complex.ofReal_sum]
  have key : ∀ m, ((‖conv x m‖ ^ 2 : ℝ) : ℂ) =
      ∑ a, ∑ c, x a * x (m - a) * conj (x c) * conj (x (m - c)) := by
    intro m
    rw [Complex.ofReal_pow, ← Complex.mul_conj', conv, map_sum, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun c _ => ?_
    rw [map_mul]
    ring
  simp only [key]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun a _ => ?_
  refine (Fintype.sum_equiv (Equiv.addLeft a) _ _ fun b => ?_).symm
  simp only [Equiv.coe_addLeft, add_sub_cancel_left]

/-! ### A flat spectrum -/

/-- The flat spectrum `s^(−1/2)` on `S`. -/
noncomputable def flat (S : Finset (ZMod N)) : ZMod N → ℂ :=
  fun k => if k ∈ S then ((√(S.card : ℝ))⁻¹ : ℝ) else 0

/-- **S40, flat spectrum.** `𝔼_t |f(t)|² = 1`. -/
theorem flat_mean_sq {S : Finset (ZMod N)} (hS : S.Nonempty) :
    (∑ t, ‖synth (flat S) t‖ ^ 2) / N = 1 := by
  have hs : (0 : ℝ) < S.card := by exact_mod_cast hS.card_pos
  rw [mean_sq]
  have : ∀ k, ‖flat S k‖ ^ 2 = if k ∈ S then (S.card : ℝ)⁻¹ else 0 := by
    intro k
    unfold flat
    split_ifs
    · rw [Complex.norm_real, Real.norm_eq_abs, sq_abs, inv_pow, Real.sq_sqrt hs.le]
    · simp
  simp only [this, Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]
  field_simp

/-- The convolution of the flat spectrum counts representations: `conv(m) = r(m)/s` with
`r(m) = #{(a, b) ∈ S × S | a + b = m}`. -/
theorem conv_flat (S : Finset (ZMod N)) (hS : S.Nonempty) (m : ZMod N) :
    conv (flat S) m = (#{xy ∈ S ×ˢ S | xy.1 + xy.2 = m} : ℂ) / S.card := by
  have hs : (0 : ℝ) < S.card := by exact_mod_cast hS.card_pos
  have hr : #{xy ∈ S ×ˢ S | xy.1 + xy.2 = m} = #{a ∈ S | m - a ∈ S} := by
    refine Finset.card_bij (fun xy _ => xy.1) ?_ ?_ ?_
    · intro xy hxy
      simp only [Finset.mem_filter, Finset.mem_product] at hxy ⊢
      refine ⟨hxy.1.1, ?_⟩
      rw [← hxy.2, add_sub_cancel_left]
      exact hxy.1.2
    · intro xy hxy xy' hxy' h
      simp only [Finset.mem_filter, Finset.mem_product] at hxy hxy'
      ext
      · exact h
      · have := hxy.2.trans hxy'.2.symm
        rw [h] at this
        exact add_left_cancel this
    · intro a ha
      simp only [Finset.mem_filter] at ha
      exact ⟨(a, m - a), by simp [ha.1, ha.2], rfl⟩
  rw [hr, conv]
  have hsqC : ((√(S.card : ℝ) : ℂ))⁻¹ * ((√(S.card : ℝ) : ℂ))⁻¹ = ((S.card : ℂ))⁻¹ := by
    rw [← mul_inv, ← Complex.ofReal_mul, Real.mul_self_sqrt hs.le, Complex.ofReal_natCast]
  have : ∀ a, flat S a * flat S (m - a) =
      if a ∈ S ∧ m - a ∈ S then ((S.card : ℂ))⁻¹ else 0 := by
    intro a
    unfold flat
    by_cases h1 : a ∈ S <;> by_cases h2 : m - a ∈ S <;> simp [h1, h2, hsqC]
  simp only [this]
  rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul]
  have hf : (Finset.univ.filter fun a => a ∈ S ∧ m - a ∈ S) = S.filter (fun a => m - a ∈ S) := by
    ext a
    simp
  rw [hf, div_eq_mul_inv]

/-- **S40, flat spectrum.** `𝔼_t |f(t)|⁴ = E[S]/s²`. -/
theorem flat_mean_fourth {S : Finset (ZMod N)} (hS : S.Nonempty) :
    (∑ t, ‖synth (flat S) t‖ ^ 4) / N = (E[S] : ℝ) / (S.card : ℝ) ^ 2 := by
  have hs : (0 : ℝ) < S.card := by exact_mod_cast hS.card_pos
  rw [mean_fourth, Finset.addEnergy_eq_sum_sq]
  push_cast
  rw [Finset.sum_div]
  refine Finset.sum_congr rfl fun m _ => ?_
  rw [conv_flat S hS, norm_div, Complex.norm_natCast, Complex.norm_natCast, div_pow]

/-- **S40, flat spectrum.** `|f(t)|²` at a uniformly random time has mean `1` and variance
`E[S]/s² − 1`. -/
theorem flat_variance {S : Finset (ZMod N)} (hS : S.Nonempty) :
    (∑ t, (‖synth (flat S) t‖ ^ 2 - 1) ^ 2) / N = (E[S] : ℝ) / (S.card : ℝ) ^ 2 - 1 := by
  have hN : (N : ℝ) ≠ 0 := by exact_mod_cast NeZero.ne N
  have h2 := flat_mean_sq hS
  have h4 := flat_mean_fourth hS
  have e : ∀ t, (‖synth (flat S) t‖ ^ 2 - 1) ^ 2 =
      ‖synth (flat S) t‖ ^ 4 - 2 * ‖synth (flat S) t‖ ^ 2 + 1 := fun t => by ring
  simp only [e, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
    Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul, mul_one]
  rw [div_eq_iff hN] at h2 h4
  rw [div_eq_iff hN, h4, h2]
  ring

#print axioms mean_sq
#print axioms mean_fourth
#print axioms mean_fourth_quad
#print axioms flat_mean_sq
#print axioms flat_mean_fourth
#print axioms flat_variance

end TimeFrequency.SampleEnergy
