import Enthymemata.TimeFrequency.FourierUncertainty
import Mathlib.Algebra.Field.GeomSum
import Mathlib.Analysis.SpecialFunctions.Complex.Log

/-!
# The comb (S39)

Foucart and Rauhut 2013, Proposition 12.4 and the paragraph after it: on `ZMod (n²)` the indicator
`c` of the multiples of `n` is its own Fourier transform up to the factor `n`, so it attains both
uncertainty bounds, and a fixed sampling set off the comb sees nothing of it.

* `dft_comb`: `𝓕c = n·c`. `l0_comb`, `l0_dft_comb`: `‖c‖₀ = ‖𝓕c‖₀ = n`. `comb_attains`: the
  product is `n² = N` and the sum is `2n = 2√N`.
* `comb_off_samples`: `𝓕c` vanishes on the `n² − n` frequencies off the comb, so two distinct
  vectors with at most `⌈n/2⌉` nonzeros each agree there.
* `separation_dft_sharp`: `(c, 0)` and `(0, c/n)` both represent `c` with support sums `n = √N`,
  so the threshold `< √N` of `separation_dft` cannot be raised to `≤ √N`.
-/

open Finset Complex Real
open scoped ZMod

namespace TimeFrequency.Uncertainty

variable {n : ℕ} [NeZero n]

instance : NeZero (n ^ 2) := ⟨pow_ne_zero 2 (NeZero.ne n)⟩

/-- The comb: the indicator of the multiples of `n` in `ZMod (n²)`. -/
noncomputable def comb (n : ℕ) : ZMod (n ^ 2) → ℂ := fun j => if j.val % n = 0 then 1 else 0

/-- The multiples of `n` in `ZMod (n²)` are the images of `0, …, n − 1`. -/
theorem multiples_eq :
    (Finset.univ.filter fun j : ZMod (n ^ 2) => j.val % n = 0) =
      (Finset.range n).image (fun m => ((n * m : ℕ) : ZMod (n ^ 2))) := by
  have hn : 0 < n := Nat.pos_of_ne_zero (NeZero.ne n)
  ext j
  simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_image, Finset.mem_range]
  constructor
  · intro h
    have hlt : j.val < n ^ 2 := ZMod.val_lt j
    refine ⟨j.val / n, ?_, ?_⟩
    · rw [Nat.div_lt_iff_lt_mul hn]
      nlinarith
    · rw [Nat.mul_div_cancel' (Nat.dvd_of_mod_eq_zero h), ZMod.natCast_zmod_val]
  · rintro ⟨m, hm, rfl⟩
    rw [ZMod.val_natCast, Nat.mod_eq_of_lt (show n * m < n ^ 2 by nlinarith), Nat.mul_mod_right]

theorem multiples_injOn :
    Set.InjOn (fun m => ((n * m : ℕ) : ZMod (n ^ 2))) (Finset.range n : Set ℕ) := by
  intro a ha b hb hab
  simp only [Finset.coe_range, Set.mem_Iio] at ha hb
  have h := congrArg ZMod.val hab
  simp only [ZMod.val_natCast] at h
  rw [Nat.mod_eq_of_lt (by nlinarith), Nat.mod_eq_of_lt (by nlinarith)] at h
  exact Nat.eq_of_mul_eq_mul_left (Nat.pos_of_ne_zero (NeZero.ne n)) h

theorem card_multiples : (Finset.univ.filter fun j : ZMod (n ^ 2) => j.val % n = 0).card = n := by
  rw [multiples_eq, Finset.card_image_of_injOn multiples_injOn, Finset.card_range]

/-- The geometric sum of the `n`-th roots: `Σ_{m<n} e^{−2πi·m·k/n}` is `n` when `n ∣ k`,
else `0`. -/
theorem sum_roots (k : ℕ) :
    ∑ m ∈ Finset.range n, Complex.exp (-(k : ℂ) / n * (2 * π * I)) ^ m =
      if n ∣ k then (n : ℂ) else 0 := by
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  have hpi : (2 * π * I : ℂ) ≠ 0 := by simp [Real.pi_ne_zero, Complex.I_ne_zero]
  have hωn : Complex.exp (-(k : ℂ) / n * (2 * π * I)) ^ n = 1 := by
    rw [← Complex.exp_nat_mul, Complex.exp_eq_one_iff]
    exact ⟨-(k : ℤ), by push_cast; field_simp⟩
  split_ifs with h
  · obtain ⟨q, rfl⟩ := h
    have : Complex.exp (-((n : ℂ) * q) / n * (2 * π * I)) = 1 := by
      rw [Complex.exp_eq_one_iff]
      exact ⟨-(q : ℤ), by push_cast; field_simp⟩
    push_cast
    rw [this]
    simp
  · have hω1 : Complex.exp (-(k : ℂ) / n * (2 * π * I)) ≠ 1 := by
      intro h1
      obtain ⟨ℓ, hℓ⟩ := Complex.exp_eq_one_iff.1 h1
      have hc : -(k : ℂ) / n = ℓ := mul_right_cancel₀ hpi hℓ
      rw [div_eq_iff hn] at hc
      have hk : (k : ℂ) = ((-(ℓ * n) : ℤ) : ℂ) := by
        push_cast
        linear_combination -hc
      have hkz : (k : ℤ) = -(ℓ * n) := by exact_mod_cast hk
      apply h
      refine Int.natCast_dvd_natCast.1 ⟨-ℓ, ?_⟩
      rw [hkz]
      ring
    rw [geom_sum_eq hω1, hωn, sub_self, zero_div]

/-- **S39, the comb.** `𝓕c = n·c`. -/
theorem dft_comb : 𝓕 (comb n) = (n : ℂ) • comb n := by
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  funext k
  rw [ZMod.dft_apply, Pi.smul_apply, smul_eq_mul]
  simp only [comb, smul_eq_mul, mul_ite, mul_one, mul_zero]
  rw [← Finset.sum_filter, multiples_eq, Finset.sum_image multiples_injOn]
  have hterm : ∀ m ∈ Finset.range n,
      ZMod.stdAddChar (-(((n * m : ℕ) : ZMod (n ^ 2)) * k)) =
        Complex.exp (-(k.val : ℂ) / n * (2 * π * I)) ^ m := by
    intro m _
    have e : -(((n * m : ℕ) : ZMod (n ^ 2)) * k) =
        (Int.cast (-((n * m * k.val : ℕ) : ℤ)) : ZMod (n ^ 2)) := by
      push_cast
      rw [ZMod.natCast_zmod_val]
    rw [e, ZMod.stdAddChar_coe, ← Complex.exp_nat_mul]
    congr 1
    push_cast
    field_simp
  rw [Finset.sum_congr rfl hterm, sum_roots]
  simp only [Nat.dvd_iff_mod_eq_zero]

theorem l0_comb : l0 (comb n) = n := by
  classical
  unfold l0
  rw [show (Finset.univ.filter fun j => comb n j ≠ 0) =
      Finset.univ.filter (fun j : ZMod (n ^ 2) => j.val % n = 0) by
    ext j
    simp [comb], card_multiples]

theorem l0_dft_comb : l0 (𝓕 (comb n)) = n := by
  rw [dft_comb, l0_smul (by exact_mod_cast NeZero.ne n), l0_comb]

omit [NeZero n] in
theorem comb_ne_zero : comb n ≠ 0 := by
  intro h
  have := congrFun h 0
  simp [comb] at this

/-- **S39, the comb attains both bounds.** `‖c‖₀·‖𝓕c‖₀ = n² = N` and `‖c‖₀ + ‖𝓕c‖₀ = 2n = 2√N`. -/
theorem comb_attains :
    ((l0 (comb n) : ℝ) * l0 (𝓕 (comb n)) = ((n ^ 2 : ℕ) : ℝ)) ∧
      ((l0 (comb n) : ℝ) + l0 (𝓕 (comb n)) = 2 * √((n ^ 2 : ℕ) : ℝ)) := by
  rw [l0_comb, l0_dft_comb]
  push_cast
  rw [Real.sqrt_sq (Nat.cast_nonneg n)]
  constructor <;> ring

/-- **S39, samples off the comb see nothing.** `𝓕c` vanishes on the `n² − n` frequencies off the
comb, and there are distinct `u`, `v`, each with at most `⌈n/2⌉ = (n + 1)/2` nonzeros, with
`𝓕u = 𝓕v` there. -/
theorem comb_off_samples :
    (Finset.univ.filter fun k : ZMod (n ^ 2) => k.val % n ≠ 0).card = n ^ 2 - n ∧
      (∀ k : ZMod (n ^ 2), k.val % n ≠ 0 → 𝓕 (comb n) k = 0) ∧
      ∃ u v : ZMod (n ^ 2) → ℂ, u ≠ v ∧ l0 u ≤ (n + 1) / 2 ∧ l0 v ≤ (n + 1) / 2 ∧
        ∀ k : ZMod (n ^ 2), k.val % n ≠ 0 → 𝓕 u k = 𝓕 v k := by
  classical
  have hcardT : (Finset.univ.filter fun k : ZMod (n ^ 2) => k.val % n ≠ 0).card = n ^ 2 - n := by
    have h1 := Finset.card_filter_add_card_filter_not
      (s := (Finset.univ : Finset (ZMod (n ^ 2)))) (fun j : ZMod (n ^ 2) => j.val % n = 0)
    rw [card_multiples, Finset.card_univ, ZMod.card] at h1
    have h2 : (Finset.univ.filter fun k : ZMod (n ^ 2) => k.val % n ≠ 0).card =
        (Finset.univ.filter fun k : ZMod (n ^ 2) => ¬ (k.val % n = 0)).card := rfl
    omega
  have hvan : ∀ k : ZMod (n ^ 2), k.val % n ≠ 0 → 𝓕 (comb n) k = 0 := by
    intro k hk
    rw [dft_comb, Pi.smul_apply, comb, if_neg hk, smul_zero]
  obtain ⟨h, hh⟩ : ∃ h, h = (n + 1) / 2 := ⟨_, rfl⟩
  rw [← hh]
  set u : ZMod (n ^ 2) → ℂ := fun j => if j.val % n = 0 ∧ j.val < n * h then 1 else 0 with hu
  set v : ZMod (n ^ 2) → ℂ := fun j => if j.val % n = 0 ∧ n * h ≤ j.val then -1 else 0 with hv
  have huv : u - v = comb n := by
    funext j
    simp only [hu, hv, comb, Pi.sub_apply]
    by_cases h1 : j.val % n = 0
    · by_cases h2 : j.val < n * h
      · rw [if_pos ⟨h1, h2⟩, if_neg (fun hc => absurd hc.2 (not_le.2 h2)), if_pos h1, sub_zero]
      · rw [if_neg (fun hc => h2 hc.2), if_pos ⟨h1, not_lt.1 h2⟩, if_pos h1]
        norm_num
    · rw [if_neg (fun hc => h1 hc.1), if_neg (fun hc => h1 hc.1), if_neg h1, sub_zero]
  refine ⟨hcardT, hvan, u, v, ?_, ?_, ?_, ?_⟩
  · intro he
    rw [he, sub_self] at huv
    exact comb_ne_zero huv.symm
  · unfold l0
    calc (Finset.univ.filter fun j => u j ≠ 0).card
        ≤ ((Finset.range h).image (fun m => ((n * m : ℕ) : ZMod (n ^ 2)))).card := by
          refine Finset.card_le_card fun j hj => ?_
          simp only [Finset.mem_filter, Finset.mem_univ, true_and, hu, ne_eq, ite_eq_right_iff,
            one_ne_zero, imp_false, not_not] at hj
          simp only [Finset.mem_image, Finset.mem_range]
          refine ⟨j.val / n, ?_, ?_⟩
          · rw [Nat.div_lt_iff_lt_mul (Nat.pos_of_ne_zero (NeZero.ne n)), mul_comm]
            exact hj.2
          · rw [Nat.mul_div_cancel' (Nat.dvd_of_mod_eq_zero hj.1), ZMod.natCast_zmod_val]
      _ ≤ h := (Finset.card_image_le).trans (Finset.card_range h).le
  · unfold l0
    calc (Finset.univ.filter fun j => v j ≠ 0).card
        ≤ ((Finset.Ico h n).image (fun m => ((n * m : ℕ) : ZMod (n ^ 2)))).card := by
          refine Finset.card_le_card fun j hj => ?_
          simp only [Finset.mem_filter, Finset.mem_univ, true_and, hv, ne_eq, ite_eq_right_iff,
            neg_eq_zero, one_ne_zero, imp_false, not_not] at hj
          simp only [Finset.mem_image, Finset.mem_Ico]
          have hn : 0 < n := Nat.pos_of_ne_zero (NeZero.ne n)
          have hlt : j.val < n ^ 2 := ZMod.val_lt j
          refine ⟨j.val / n, ⟨?_, ?_⟩, ?_⟩
          · rw [Nat.le_div_iff_mul_le hn, mul_comm]
            exact hj.2
          · rw [Nat.div_lt_iff_lt_mul hn]
            nlinarith
          · rw [Nat.mul_div_cancel' (Nat.dvd_of_mod_eq_zero hj.1), ZMod.natCast_zmod_val]
      _ ≤ n - h := (Finset.card_image_le).trans (by rw [Nat.card_Ico])
      _ ≤ h := by omega
  · intro k hk
    have := congrFun (congrArg 𝓕 huv) k
    rw [map_sub, Pi.sub_apply, hvan k hk, sub_eq_zero] at this
    exact this

/-- **S39, the separation threshold is sharp.** With `N = n²`, `(c, 0)` and `(0, c/n)` are two
different representations of `c` as `x + 𝓕z`, each with support sum `n = √N`. -/
theorem separation_dft_sharp :
    comb n + 𝓕 0 = 0 + 𝓕 ((n : ℂ)⁻¹ • comb n) ∧
      ((comb n, (0 : ZMod (n ^ 2) → ℂ)) ≠ (0, (n : ℂ)⁻¹ • comb n)) ∧
      ((l0 (comb n) + l0 (0 : ZMod (n ^ 2) → ℂ) : ℕ) : ℝ) = √((n ^ 2 : ℕ) : ℝ) ∧
      ((l0 (0 : ZMod (n ^ 2) → ℂ) + l0 ((n : ℂ)⁻¹ • comb n) : ℕ) : ℝ) = √((n ^ 2 : ℕ) : ℝ) := by
  have hn : (n : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne n
  have hl00 : l0 (0 : ZMod (n ^ 2) → ℂ) = 0 := by
    classical
    simp [l0]
  have hsq : √((n ^ 2 : ℕ) : ℝ) = n := by
    push_cast
    exact Real.sqrt_sq (Nat.cast_nonneg n)
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [map_zero, add_zero, zero_add, map_smul, dft_comb, smul_smul, inv_mul_cancel₀ hn, one_smul]
  · intro h
    exact comb_ne_zero (congrArg Prod.fst h)
  · rw [hl00, l0_comb, hsq]
    simp
  · rw [hl00, l0_smul (inv_ne_zero hn), l0_comb, hsq]
    simp

/-- The Fourier uncertainty hypotheses are met by the comb at `n = 2`. -/
theorem uncertainty_dft_witness :
    (4 : ℝ) ≤ l0 (comb 2) * l0 (𝓕 (comb 2)) :=
  by
    have h := (uncertainty_dft (comb_ne_zero (n := 2))).1
    norm_num at h
    exact h

#print axioms dft_comb
#print axioms l0_comb
#print axioms l0_dft_comb
#print axioms comb_attains
#print axioms comb_off_samples
#print axioms separation_dft_sharp
#print axioms uncertainty_dft_witness

end TimeFrequency.Uncertainty
