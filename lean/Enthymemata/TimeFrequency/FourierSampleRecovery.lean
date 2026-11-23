import Enthymemata.TimeFrequency.FourierComb

/-!
# Fourier samples on an arbitrary set (S43)

Foucart and Rauhut 2013, Exercise 12.4 read through the uncertainty principle of S39: a set `T` of
frequencies in `ZMod N` determines every vector with at most `s` nonzeros once `2s·(N − |T|) < N`
(`dft_samples_unique`). The comb shows the strict inequality cannot be relaxed
(`dft_samples_comb_sharp`), and `s < √N/2` with `|T| ≥ N − √N` meets the hypothesis
(`dft_samples_sqrt`).
-/

open Finset Real
open scoped ZMod

namespace TimeFrequency.Uncertainty

variable {N : ℕ} [NeZero N]

/-- **S43, uniqueness.** If `2s·(N − |T|) < N`, two vectors with at most `s` nonzeros whose
transforms agree on `T` are equal. -/
theorem dft_samples_unique (T : Finset (ZMod N)) {s : ℕ} (hT : 2 * s * (N - #T) < N)
    {u v : ZMod N → ℂ} (hu : l0 u ≤ s) (hv : l0 v ≤ s) (huv : ∀ k ∈ T, 𝓕 u k = 𝓕 v k) :
    u = v := by
  classical
  by_contra hne
  have hw : u - v ≠ 0 := sub_ne_zero.2 hne
  have h := (uncertainty_dft hw).1
  have h1 : l0 (u - v) ≤ 2 * s := (l0_sub_le u v).trans (by omega)
  have h2 : l0 (𝓕 (u - v)) ≤ N - #T := by
    unfold l0
    calc #{k | 𝓕 (u - v) k ≠ 0} ≤ #(univ \ T) := by
          refine card_le_card fun k hk => ?_
          simp only [mem_filter, mem_univ, true_and, map_sub, Pi.sub_apply] at hk
          simp only [mem_sdiff, mem_univ, true_and]
          exact fun hkT => hk (sub_eq_zero.2 (huv k hkT))
      _ = N - #T := by rw [card_univ_sdiff, ZMod.card]
  have h3 : l0 (u - v) * l0 (𝓕 (u - v)) ≤ 2 * s * (N - #T) := Nat.mul_le_mul h1 h2
  have h4 : (N : ℝ) ≤ (2 * s * (N - #T) : ℕ) := h.trans (by exact_mod_cast h3)
  exact absurd hT (not_lt.2 (by exact_mod_cast h4))

/-- **S43, the comb is the threshold.** On `ZMod (n²)` with `n` even, `T` the non-multiples of `n`
and `s = n/2`: `2s·(N − |T|) = N`, and two distinct vectors with at most `s` nonzeros have
transforms that agree on `T`. -/
theorem dft_samples_comb_sharp {n : ℕ} [NeZero n] (hn : Even n) :
    2 * (n / 2) * (n ^ 2 - #(univ.filter fun k : ZMod (n ^ 2) => k.val % n ≠ 0)) = n ^ 2 ∧
      ∃ u v : ZMod (n ^ 2) → ℂ, u ≠ v ∧ l0 u ≤ n / 2 ∧ l0 v ≤ n / 2 ∧
        ∀ k ∈ univ.filter (fun k : ZMod (n ^ 2) => k.val % n ≠ 0), 𝓕 u k = 𝓕 v k := by
  obtain ⟨hc, -, u, v, hne, hu, hv, he⟩ := comb_off_samples (n := n)
  have hhalf : (n + 1) / 2 = n / 2 := by
    obtain ⟨r, rfl⟩ := hn
    omega
  refine ⟨?_, u, v, hne, hhalf ▸ hu, hhalf ▸ hv, fun k hk => he k (mem_filter.1 hk).2⟩
  rw [hc, Nat.sub_sub_self (Nat.le_self_pow two_ne_zero n), Nat.two_mul_div_two_of_even hn, sq]

/-- **S43, the square-root form.** `s < √N/2` and `|T| ≥ N − √N` give `2s·(N − |T|) < N`. -/
theorem dft_samples_sqrt (T : Finset (ZMod N)) {s : ℕ} (hs : (s : ℝ) < √N / 2)
    (hT : (N : ℝ) - √N ≤ #T) : 2 * s * (N - #T) < N := by
  have hle : #T ≤ N := (card_le_univ T).trans_eq (ZMod.card N)
  have hN : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne N)
  have hsq : √(N : ℝ) * √N = N := Real.mul_self_sqrt hN.le
  have hr : (0 : ℝ) < √N := Real.sqrt_pos.2 hN
  have hd : ((N - #T : ℕ) : ℝ) ≤ √N := by
    rw [Nat.cast_sub hle]
    linarith
  have hd0 : (0 : ℝ) ≤ ((N - #T : ℕ) : ℝ) := Nat.cast_nonneg _
  have hs0 : (0 : ℝ) ≤ s := Nat.cast_nonneg _
  have key : ((2 * s * (N - #T) : ℕ) : ℝ) < N := by
    push_cast [Nat.cast_sub hle] at hd hd0 ⊢
    nlinarith [mul_le_mul_of_nonneg_left hd (by positivity : (0 : ℝ) ≤ 2 * s),
      mul_lt_mul_of_pos_right (by linarith : 2 * (s : ℝ) < √N) hr]
  exact_mod_cast key

/-- Witness: on `ZMod 9` the seven frequencies other than `0` and `1` meet the hypothesis with
`s = 2`, since `2·2·2 = 8 < 9`; on `ZMod 16` the twelve frequencies from `4` on meet the square-root
form with `s = 1`. -/
theorem dft_samples_witness :
    2 * 2 * (9 - #((univ : Finset (ZMod 9)) \ {0, 1})) < 9 ∧
      ((1 : ℕ) : ℝ) < √(16 : ℕ) / 2 ∧
      ((16 : ℕ) : ℝ) - √(16 : ℕ) ≤ #((univ : Finset (ZMod 16)).filter fun k => 4 ≤ k.val) := by
  have h4 : √((16 : ℕ) : ℝ) = 4 := by
    rw [show ((16 : ℕ) : ℝ) = 4 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  refine ⟨by decide, ?_, ?_⟩
  · rw [h4]
    norm_num
  · rw [h4]
    have : #((univ : Finset (ZMod 16)).filter fun k => 4 ≤ k.val) = 12 := by decide
    rw [this]
    norm_num

#print axioms dft_samples_unique
#print axioms dft_samples_comb_sharp
#print axioms dft_samples_sqrt
#print axioms dft_samples_witness

end TimeFrequency.Uncertainty
