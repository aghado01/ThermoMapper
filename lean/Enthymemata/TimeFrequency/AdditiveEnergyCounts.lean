import Enthymemata.TimeFrequency.SampleEnergy
import Mathlib.Algebra.Group.Subgroup.Basic

/-!
# Counting the additive energy (S40)

`E[S]` counts the quadruples `(a, b, c, d) ∈ S⁴` with `a + b = c + d`.

* `addEnergy_le_cube`, `le_addEnergy_trivial`: `2s² − s ≤ E[S] ≤ s³`, so
  `2 − 1/s ≤ 𝔼|f|⁴ ≤ s` for the flat spectrum (`flat_fourth_range`).
* `addEnergy_sidon`: with no additive structure, `E[S] = 2s² − s`; `sidon_witness` is
  `{0, 1, 3, 7}` in `ZMod 16`.
* `addEnergy_coset`: a coset of a subgroup has `E[S] = s³`, so `𝔼|f|⁴ = s`.
* `addEnergy_ap`: an arithmetic progression `{a + i·d : i < s}` with `i·d ≠ 0` for
  `0 < i ≤ 2s − 2` has `3·E[S] = 2s³ + s`. `addEnergy_interval`: the interval `{0, …, s − 1}` with
  `2s − 1 ≤ N`, so `𝔼|f|⁴ = (2s² + 1)/(3s)`. `interval_needs_room`: in `ZMod 4`, `S = ZMod 4` has
  `E[S] = 64`, not `44`.
-/

open Finset
open scoped Combinatorics.Additive Pointwise

namespace TimeFrequency.SampleEnergy

section Group

variable {G : Type*} [AddCommGroup G] [DecidableEq G]

/-- `E[S] ≤ s³`: a quadruple is fixed by `a`, `b`, `c`. -/
theorem addEnergy_le_cube (S : Finset G) : E[S] ≤ S.card ^ 3 := by
  rw [Finset.addEnergy_eq_card_filter]
  calc _ ≤ #(S ×ˢ S ×ˢ S) := by
        refine Finset.card_le_card_of_injOn (fun x => (x.1.1, x.1.2, x.2.1)) ?_ ?_
        · intro x hx
          simp only [Finset.coe_filter, Set.mem_setOf_eq, Finset.mem_product] at hx
          simp only [Finset.coe_product, Set.mem_prod, Finset.mem_coe]
          exact ⟨hx.1.1.1, hx.1.1.2, hx.1.2.1⟩
        · intro x hx y hy hxy
          simp only [Finset.coe_filter, Set.mem_setOf_eq] at hx hy
          simp only [Prod.mk.injEq] at hxy
          obtain ⟨h1, h2, h3⟩ := hxy
          have h4 : x.2.2 = y.2.2 := by
            have := hx.2
            rw [h1, h2, h3, hy.2] at this
            exact (add_left_cancel this).symm
          exact Prod.ext (Prod.ext h1 h2) (Prod.ext h3 h4)
    _ = S.card ^ 3 := by simp only [Finset.card_product]; ring

/-- The trivial quadruples `(a, b, a, b)` and `(a, b, b, a)`. -/
def trivialQuads (S : Finset G) : Finset ((G × G) × G × G) :=
  ((S ×ˢ S) ×ˢ (S ×ˢ S)).filter fun x => x.2 = x.1 ∨ x.2 = x.1.swap

omit [AddCommGroup G] in
theorem card_trivialQuads (S : Finset G) : #(trivialQuads S) = 2 * S.card ^ 2 - S.card := by
  have hA : #(((S ×ˢ S) ×ˢ (S ×ˢ S)).filter fun x : (G × G) × G × G => x.2 = x.1) =
      S.card ^ 2 := by
    rw [sq, ← Finset.card_product]
    refine (Finset.card_bij (fun x _ => x.1) ?_ ?_ ?_)
    · intro x hx
      simp only [Finset.mem_filter, Finset.mem_product] at hx ⊢
      exact hx.1.1
    · intro x hx y hy h
      simp only [Finset.mem_filter] at hx hy
      exact Prod.ext h (by rw [hx.2, hy.2, h])
    · intro p hp
      exact ⟨(p, p), by simp [Finset.mem_product] at hp ⊢; exact hp, rfl⟩
  have hB : #(((S ×ˢ S) ×ˢ (S ×ˢ S)).filter fun x : (G × G) × G × G => x.2 = x.1.swap) =
      S.card ^ 2 := by
    rw [sq, ← Finset.card_product]
    refine (Finset.card_bij (fun x _ => x.1) ?_ ?_ ?_)
    · intro x hx
      simp only [Finset.mem_filter, Finset.mem_product] at hx ⊢
      exact hx.1.1
    · intro x hx y hy h
      simp only [Finset.mem_filter] at hx hy
      exact Prod.ext h (by rw [hx.2, hy.2, h])
    · intro p hp
      simp only [Finset.mem_product] at hp
      exact ⟨(p, p.swap), by simp [Finset.mem_product, hp.1, hp.2], rfl⟩
  have hAB : #(((S ×ˢ S) ×ˢ (S ×ˢ S)).filter fun x : (G × G) × G × G =>
      x.2 = x.1 ∧ x.2 = x.1.swap) = S.card := by
    refine (Finset.card_bij (fun x _ => x.1.1) ?_ ?_ ?_)
    · intro x hx
      simp only [Finset.mem_filter, Finset.mem_product] at hx
      exact hx.1.1.1
    · intro x hx y hy h
      simp only [Finset.mem_filter] at hx hy
      have hx1 : x.1.2 = x.1.1 := by
        have := congrArg Prod.snd (hx.2.1.symm.trans hx.2.2)
        simpa using this
      have hy1 : y.1.2 = y.1.1 := by
        have := congrArg Prod.snd (hy.2.1.symm.trans hy.2.2)
        simpa using this
      have e1 : x.1 = y.1 := Prod.ext h (by rw [hx1, hy1, h])
      exact Prod.ext e1 (by rw [hx.2.1, hy.2.1, e1])
    · intro a ha
      exact ⟨((a, a), (a, a)), by simp [Finset.mem_product, ha], rfl⟩
  have hU := Finset.card_union_add_card_inter
    (((S ×ˢ S) ×ˢ (S ×ˢ S)).filter fun x : (G × G) × G × G => x.2 = x.1)
    (((S ×ˢ S) ×ˢ (S ×ˢ S)).filter fun x : (G × G) × G × G => x.2 = x.1.swap)
  rw [← Finset.filter_or, ← Finset.filter_and, hA, hB, hAB] at hU
  unfold trivialQuads
  omega

theorem trivialQuads_subset (S : Finset G) :
    trivialQuads S ⊆ ((S ×ˢ S) ×ˢ (S ×ˢ S)).filter fun x => x.1.1 + x.1.2 = x.2.1 + x.2.2 := by
  intro x hx
  simp only [trivialQuads, Finset.mem_filter] at hx ⊢
  refine ⟨hx.1, ?_⟩
  rcases hx.2 with h | h <;> rw [h]
  simp [add_comm]

/-- **S40, range.** `2s² − s ≤ E[S]`. -/
theorem le_addEnergy_trivial (S : Finset G) : 2 * S.card ^ 2 - S.card ≤ E[S] := by
  rw [Finset.addEnergy_eq_card_filter, ← card_trivialQuads]
  exact Finset.card_le_card (trivialQuads_subset S)

/-- **S40, no additive structure.** If `a + b = c + d` in `S` forces `{a, b} = {c, d}`, then
`E[S] = 2s² − s`. -/
theorem addEnergy_sidon (S : Finset G)
    (hS : ∀ a ∈ S, ∀ b ∈ S, ∀ c ∈ S, ∀ d ∈ S, a + b = c + d → (a = c ∧ b = d) ∨ (a = d ∧ b = c)) :
    E[S] = 2 * S.card ^ 2 - S.card := by
  rw [Finset.addEnergy_eq_card_filter, ← card_trivialQuads]
  congr 1
  refine Finset.Subset.antisymm ?_ (trivialQuads_subset S)
  intro x hx
  simp only [Finset.mem_filter, Finset.mem_product] at hx
  simp only [trivialQuads, Finset.mem_filter, Finset.mem_product]
  refine ⟨hx.1, ?_⟩
  rcases hS _ hx.1.1.1 _ hx.1.1.2 _ hx.1.2.1 _ hx.1.2.2 hx.2 with h | h
  · left
    exact Prod.ext h.1.symm h.2.symm
  · right
    exact Prod.ext h.2.symm h.1.symm

/-- **S40, a coset.** If `S` is a coset `g + H` of a subgroup, `E[S] = s³`. -/
theorem addEnergy_coset (S : Finset G) (H : AddSubgroup G) (g : G)
    (hS : ∀ x, x ∈ S ↔ x - g ∈ H) : E[S] = S.card ^ 3 := by
  refine le_antisymm (addEnergy_le_cube S) ?_
  rw [Finset.addEnergy_eq_card_filter]
  have hclose : ∀ a ∈ S, ∀ b ∈ S, ∀ c ∈ S, a + b - c ∈ S := by
    intro a ha b hb c hc
    rw [hS] at ha hb hc ⊢
    have := H.sub_mem (H.add_mem ha hb) hc
    convert this using 1
    abel
  calc S.card ^ 3 = #(S ×ˢ S ×ˢ S) := by simp only [Finset.card_product]; ring
    _ ≤ _ := by
        refine Finset.card_le_card_of_injOn (fun y => ((y.1, y.2.1), (y.2.2, y.1 + y.2.1 - y.2.2)))
          ?_ ?_
        · intro y hy
          simp only [Finset.coe_product, Set.mem_prod, Finset.mem_coe] at hy
          simp only [Finset.coe_filter, Set.mem_setOf_eq, Finset.mem_product]
          exact ⟨⟨⟨hy.1, hy.2.1⟩, hy.2.2, hclose _ hy.1 _ hy.2.1 _ hy.2.2⟩, by abel⟩
        · intro y _ z _ h
          simp only [Prod.mk.injEq] at h
          exact Prod.ext h.1.1 (Prod.ext h.1.2 h.2.1)

end Group

/-! ### Arithmetic progressions -/

/-- The number of ways to write `m` as `i + j` with `i, j < s`. -/
theorem card_reps (s m : ℕ) (hs : 0 < s) :
    #{xy ∈ range s ×ˢ range s | xy.1 + xy.2 = m} = min m (s - 1) + 1 - (m + 1 - s) := by
  have e : ({xy ∈ range s ×ˢ range s | xy.1 + xy.2 = m} : Finset (ℕ × ℕ)) =
      (Finset.Icc (m + 1 - s) (min m (s - 1))).image (fun i => (i, m - i)) := by
    ext ⟨i, j⟩
    simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_range, Finset.mem_image,
      Finset.mem_Icc, Prod.mk.injEq]
    constructor
    · rintro ⟨⟨hi, hj⟩, hij⟩
      exact ⟨i, ⟨by omega, by omega⟩, rfl, by omega⟩
    · rintro ⟨k, ⟨hk1, hk2⟩, rfl, rfl⟩
      omega
  rw [e, Finset.card_image_of_injective _ (fun a b h => (Prod.mk.inj h).1), Nat.card_Icc]

theorem sum_sq_closed (s : ℕ) :
    3 * (∑ x ∈ range s, (x + 1) ^ 2 + ∑ x ∈ range s, x ^ 2) = 2 * s ^ 3 + s := by
  induction s with
  | zero => simp
  | succ k ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ]
    nlinarith [ih]

theorem sum_reps_sq (s : ℕ) :
    3 * ∑ m ∈ range (2 * s), (min m (s - 1) + 1 - (m + 1 - s)) ^ 2 = 2 * s ^ 3 + s := by
  have h1 : ∀ m ∈ range s, (min m (s - 1) + 1 - (m + 1 - s)) ^ 2 = (m + 1) ^ 2 := by
    intro m hm
    rw [Finset.mem_range] at hm
    congr 1
    omega
  have h2 : ∀ x ∈ range s, (min (s + x) (s - 1) + 1 - (s + x + 1 - s)) ^ 2 = (s - 1 - x) ^ 2 := by
    intro x hx
    rw [Finset.mem_range] at hx
    congr 1
    omega
  rw [two_mul, Finset.sum_range_add, Finset.sum_congr rfl h1, Finset.sum_congr rfl h2,
    Finset.sum_range_reflect (fun x => x ^ 2) s]
  exact sum_sq_closed s

/-- **S40, an interval in `ℕ`.** `3·E[{0, …, s − 1}] = 2s³ + s`. -/
theorem addEnergy_range (s : ℕ) : 3 * E[range s] = 2 * s ^ 3 + s := by
  rcases Nat.eq_zero_or_pos s with rfl | hs
  · simp
  rw [Finset.addEnergy_eq_sum_sq']
  have hsub : range s + range s ⊆ range (2 * s) := by
    intro m hm
    rw [Finset.mem_add] at hm
    obtain ⟨i, hi, j, hj, rfl⟩ := hm
    rw [Finset.mem_range] at hi hj ⊢
    omega
  rw [Finset.sum_subset hsub]
  · rw [← sum_reps_sq s]
    congr 1
    exact Finset.sum_congr rfl fun m _ => by rw [card_reps s m hs]
  · intro m _ hm
    rw [sq_eq_zero_iff, Finset.card_eq_zero, Finset.filter_eq_empty_iff]
    intro xy hxy hsum
    apply hm
    rw [Finset.mem_product] at hxy
    rw [Finset.mem_add]
    exact ⟨xy.1, hxy.1, xy.2, hxy.2, hsum⟩

variable {N : ℕ} [NeZero N]

omit [NeZero N] in
/-- **S40, arithmetic progressions.** For `S = {a + i·d : i < s}` in `ZMod N` with `i·d ≠ 0` for
`0 < i ≤ 2s − 2`, `3·E[S] = 2s³ + s`. -/
theorem addEnergy_ap (s : ℕ) (a d : ZMod N)
    (hd : ∀ i : ℕ, 0 < i → i ≤ 2 * s - 2 → (i : ZMod N) * d ≠ 0) :
    3 * E[(range s).image (fun i : ℕ => a + (i : ZMod N) * d)] = 2 * s ^ 3 + s := by
  set φ : ℕ → ZMod N := fun i : ℕ => a + (i : ZMod N) * d with hφ
  -- the sums agree exactly when the index sums agree
  have key : ∀ i j k l, i < s → j < s → k < s → l < s →
      (φ i + φ j = φ k + φ l ↔ i + j = k + l) := by
    intro i j k l hi hj hk hl
    constructor
    · intro h
      by_contra hne
      have hsum : ((i + j : ℕ) : ZMod N) * d = ((k + l : ℕ) : ZMod N) * d := by
        simp only [hφ] at h
        push_cast
        linear_combination h
      rcases Nat.lt_or_gt_of_ne hne with hlt | hlt
      · apply hd (k + l - (i + j)) (by omega) (by omega)
        rw [Nat.cast_sub hlt.le]
        linear_combination -hsum
      · apply hd (i + j - (k + l)) (by omega) (by omega)
        rw [Nat.cast_sub hlt.le]
        linear_combination hsum
    · intro h
      simp only [hφ]
      have : ((i + j : ℕ) : ZMod N) = ((k + l : ℕ) : ZMod N) := by rw [h]
      push_cast at this
      linear_combination this * d
  have hinj : Set.InjOn φ (range s : Set ℕ) := by
    intro i hi j hj h
    simp only [Finset.coe_range, Set.mem_Iio] at hi hj
    have := (key i 0 j 0 hi (by omega) hj (by omega)).1 (by rw [h])
    omega
  -- transfer the count to `ℕ`
  have htrans : E[(range s).image φ] = E[range s] := by
    rw [Finset.addEnergy_eq_card_filter, Finset.addEnergy_eq_card_filter]
    set Φ : (ℕ × ℕ) × ℕ × ℕ → (ZMod N × ZMod N) × ZMod N × ZMod N :=
      fun x => ((φ x.1.1, φ x.1.2), (φ x.2.1, φ x.2.2)) with hΦ
    have himage : (((range s).image φ ×ˢ (range s).image φ) ×ˢ
        ((range s).image φ ×ˢ (range s).image φ)).filter
          (fun x => x.1.1 + x.1.2 = x.2.1 + x.2.2) =
        ((((range s) ×ˢ (range s)) ×ˢ ((range s) ×ˢ (range s))).filter
          (fun x => x.1.1 + x.1.2 = x.2.1 + x.2.2)).image Φ := by
      ext ⟨⟨p, q⟩, ⟨r, u⟩⟩
      simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_image, Finset.mem_range,
        hΦ, Prod.mk.injEq, Prod.exists]
      constructor
      · rintro ⟨⟨⟨⟨i, hi, rfl⟩, ⟨j, hj, rfl⟩⟩, ⟨k, hk, rfl⟩, ⟨l, hl, rfl⟩⟩, h⟩
        exact ⟨i, j, k, l, ⟨⟨⟨hi, hj⟩, hk, hl⟩, (key i j k l hi hj hk hl).1 h⟩,
          ⟨rfl, rfl⟩, rfl, rfl⟩
      · rintro ⟨i, j, k, l, ⟨⟨⟨hi, hj⟩, hk, hl⟩, h⟩, ⟨rfl, rfl⟩, rfl, rfl⟩
        exact ⟨⟨⟨⟨i, hi, rfl⟩, ⟨j, hj, rfl⟩⟩, ⟨k, hk, rfl⟩, ⟨l, hl, rfl⟩⟩,
          (key i j k l hi hj hk hl).2 h⟩
    rw [himage, Finset.card_image_of_injOn]
    intro x hx y hy h
    simp only [Finset.coe_filter, Finset.mem_product, Finset.mem_range, Set.mem_setOf_eq] at hx hy
    simp only [hΦ, Prod.mk.injEq] at h
    have mem : ∀ i, i < s → i ∈ (range s : Set ℕ) := fun i hi => by simpa using hi
    exact Prod.ext (Prod.ext (hinj (mem _ hx.1.1.1) (mem _ hy.1.1.1) h.1.1)
        (hinj (mem _ hx.1.1.2) (mem _ hy.1.1.2) h.1.2))
      (Prod.ext (hinj (mem _ hx.1.2.1) (mem _ hy.1.2.1) h.2.1)
        (hinj (mem _ hx.1.2.2) (mem _ hy.1.2.2) h.2.2))
  rw [htrans, addEnergy_range]

omit [NeZero N] in
/-- **S40, an interval.** For `S = {0, …, s − 1}` in `ZMod N` with `2s − 1 ≤ N`,
`3·E[S] = 2s³ + s`. -/
theorem addEnergy_interval (s : ℕ) (hN : 2 * s - 1 ≤ N) :
    3 * E[(range s).image (fun i : ℕ => (i : ZMod N))] = 2 * s ^ 3 + s := by
  have h := addEnergy_ap (N := N) s 0 1 (fun i hi hi' => by
    rw [mul_one, Ne, ZMod.natCast_eq_zero_iff]
    intro hdvd
    have := Nat.le_of_dvd hi hdvd
    omega)
  simpa using h

/-- **S40, the hypothesis `2s − 1 ≤ N` is needed.** In `ZMod 4`, `S = ZMod 4` (`s = 4`) has
`E[S] = 64`, where the interval formula would give `44`. -/
theorem interval_needs_room :
    E[(range 4).image (fun i : ℕ => (i : ZMod 4))] = 64 ∧ (2 * 4 ^ 3 + 4) / 3 = 44 := by
  have huniv : (range 4).image (fun i : ℕ => (i : ZMod 4)) = Finset.univ := by decide
  refine ⟨?_, by norm_num⟩
  rw [huniv, addEnergy_coset Finset.univ ⊤ 0 (fun x => by simp)]
  rfl

/-- **S40, no additive structure, the witness.** `{0, 1, 3, 7}` in `ZMod 16` has
`E[S] = 2·4² − 4 = 28`. -/
theorem sidon_witness : E[({0, 1, 3, 7} : Finset (ZMod 16))] = 28 := by
  rw [addEnergy_sidon _ (by decide)]
  rfl

/-! ### The fourth moment in each case -/

/-- **S40, range.** For a flat spectrum, `2 − 1/s ≤ 𝔼|f|⁴ ≤ s`. -/
theorem flat_fourth_range {S : Finset (ZMod N)} (hS : S.Nonempty) :
    2 - 1 / (S.card : ℝ) ≤ (∑ t, ‖synth (flat S) t‖ ^ 4) / N ∧
      (∑ t, ‖synth (flat S) t‖ ^ 4) / N ≤ S.card := by
  have hs : (0 : ℝ) < S.card := by exact_mod_cast hS.card_pos
  rw [flat_mean_fourth hS]
  have hlo := le_addEnergy_trivial S
  have hhi := addEnergy_le_cube S
  have hlo' : (2 * (S.card : ℝ) ^ 2 - S.card) ≤ E[S] := by
    have h1 : S.card ≤ 2 * S.card ^ 2 := by nlinarith [hS.card_pos]
    have := Nat.cast_le (α := ℝ) |>.2 hlo
    rw [Nat.cast_sub h1] at this
    push_cast at this
    exact this
  have hhi' : (E[S] : ℝ) ≤ (S.card : ℝ) ^ 3 := by exact_mod_cast hhi
  constructor
  · rw [le_div_iff₀ (by positivity)]
    have : (2 - 1 / (S.card : ℝ)) * (S.card : ℝ) ^ 2 = 2 * (S.card : ℝ) ^ 2 - S.card := by
      field_simp
    linarith
  · rw [div_le_iff₀ (by positivity)]
    nlinarith

/-- **S40, a coset.** For a flat spectrum on a coset, `𝔼|f|⁴ = s`. -/
theorem flat_fourth_coset {S : Finset (ZMod N)} (hS : S.Nonempty) (H : AddSubgroup (ZMod N))
    (g : ZMod N) (hSH : ∀ x, x ∈ S ↔ x - g ∈ H) :
    (∑ t, ‖synth (flat S) t‖ ^ 4) / N = S.card := by
  have hs : (0 : ℝ) < S.card := by exact_mod_cast hS.card_pos
  rw [flat_mean_fourth hS, addEnergy_coset S H g hSH]
  push_cast
  field_simp

/-- **S40, an interval.** For a flat spectrum on `{0, …, s − 1}` with `2s − 1 ≤ N`,
`𝔼|f|⁴ = (2s² + 1)/(3s)`. -/
theorem flat_fourth_interval (s : ℕ) (hs : 0 < s) (hN : 2 * s - 1 ≤ N) :
    (∑ t, ‖synth (flat ((range s).image (fun i : ℕ => (i : ZMod N)))) t‖ ^ 4) / N =
      (2 * (s : ℝ) ^ 2 + 1) / (3 * s) := by
  have hinj : Set.InjOn (fun i : ℕ => (i : ZMod N)) (range s : Set ℕ) := by
    intro i hi j hj h
    simp only [Finset.coe_range, Set.mem_Iio] at hi hj
    have hi' : i < N := by omega
    have hj' : j < N := by omega
    have := congrArg ZMod.val h
    simp only [ZMod.val_natCast, Nat.mod_eq_of_lt hi', Nat.mod_eq_of_lt hj'] at this
    exact this
  have hcard : ((range s).image (fun i : ℕ => (i : ZMod N))).card = s := by
    rw [Finset.card_image_of_injOn hinj, Finset.card_range]
  have hne : ((range s).image (fun i : ℕ => (i : ZMod N))).Nonempty := by
    rw [← Finset.card_pos, hcard]
    exact hs
  have hE := addEnergy_interval (N := N) s hN
  have hE' : (E[(range s).image (fun i : ℕ => (i : ZMod N))] : ℝ) = (2 * (s : ℝ) ^ 3 + s) / 3 := by
    rw [eq_div_iff (by norm_num)]
    exact_mod_cast (by rw [mul_comm]; exact hE)
  rw [flat_mean_fourth hne, hE', hcard]
  have : (0 : ℝ) < s := by exact_mod_cast hs
  field_simp

/-- **S40, the coset's pulse train.** For a flat spectrum on a coset with `s` elements, `|f(t)|²`
is `0` or `s` at every time, and equals `s` at exactly `N/s` times. -/
theorem flat_coset_pulse {S : Finset (ZMod N)} (hS : S.Nonempty) (H : AddSubgroup (ZMod N))
    (g : ZMod N) (hSH : ∀ x, x ∈ S ↔ x - g ∈ H) :
    (∀ t, ‖synth (flat S) t‖ ^ 2 = 0 ∨ ‖synth (flat S) t‖ ^ 2 = S.card) ∧
      (#{t | ‖synth (flat S) t‖ ^ 2 = S.card} : ℝ) * S.card = N := by
  classical
  have hs : (0 : ℝ) < S.card := by exact_mod_cast hS.card_pos
  have hN : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne N)
  have hbound : ∀ t, ‖synth (flat S) t‖ ^ 2 ≤ S.card := by
    intro t
    have hnorm : ∀ k, ‖flat S k * ZMod.stdAddChar (k * t)‖ =
        if k ∈ S then (√(S.card : ℝ))⁻¹ else 0 := by
      intro k
      rw [norm_mul, ZMod.stdAddChar_apply, Circle.norm_coe, mul_one]
      unfold flat
      split_ifs
      · rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
      · simp
    have h1 : ‖synth (flat S) t‖ ≤ √(S.card : ℝ) := by
      unfold synth
      refine (norm_sum_le _ _).trans (le_of_eq ?_)
      simp only [hnorm, Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, nsmul_eq_mul]
      have hsq : √(S.card : ℝ) ^ 2 = S.card := Real.sq_sqrt hs.le
      have hpos : 0 < √(S.card : ℝ) := Real.sqrt_pos.2 hs
      field_simp
      linarith
    calc ‖synth (flat S) t‖ ^ 2 ≤ √(S.card : ℝ) ^ 2 :=
          pow_le_pow_left₀ (norm_nonneg _) h1 2
      _ = S.card := Real.sq_sqrt hs.le
  have h2 := flat_mean_sq hS
  have h4 := flat_fourth_coset hS H g hSH
  rw [div_eq_iff hN.ne'] at h2 h4
  have hsum : ∑ t, ‖synth (flat S) t‖ ^ 2 * (S.card - ‖synth (flat S) t‖ ^ 2) = 0 := by
    have e : ∀ t, ‖synth (flat S) t‖ ^ 2 * (S.card - ‖synth (flat S) t‖ ^ 2) =
        S.card * ‖synth (flat S) t‖ ^ 2 - ‖synth (flat S) t‖ ^ 4 := fun t => by ring
    simp only [e, Finset.sum_sub_distrib, ← Finset.mul_sum]
    rw [h2, h4]
    ring
  have hzero := (Finset.sum_eq_zero_iff_of_nonneg fun t _ =>
    mul_nonneg (sq_nonneg _) (sub_nonneg.2 (hbound t))).1 hsum
  have hdich : ∀ t, ‖synth (flat S) t‖ ^ 2 = 0 ∨ ‖synth (flat S) t‖ ^ 2 = S.card := by
    intro t
    rcases mul_eq_zero.1 (hzero t (Finset.mem_univ _)) with h | h
    · exact Or.inl h
    · exact Or.inr (by linarith)
  refine ⟨hdich, ?_⟩
  rw [← Finset.sum_filter_add_sum_filter_not Finset.univ
    (fun t => ‖synth (flat S) t‖ ^ 2 = S.card)] at h2
  rw [Finset.sum_congr rfl (fun t ht => (Finset.mem_filter.1 ht).2), Finset.sum_const,
    nsmul_eq_mul, Finset.sum_eq_zero (fun t ht => (hdich t).resolve_right
      (Finset.mem_filter.1 ht).2), add_zero, one_mul] at h2
  exact h2

#print axioms flat_coset_pulse
#print axioms addEnergy_le_cube
#print axioms le_addEnergy_trivial
#print axioms addEnergy_sidon
#print axioms addEnergy_coset
#print axioms addEnergy_range
#print axioms addEnergy_ap
#print axioms addEnergy_interval
#print axioms interval_needs_room
#print axioms sidon_witness
#print axioms flat_fourth_range
#print axioms flat_fourth_coset
#print axioms flat_fourth_interval

end TimeFrequency.SampleEnergy
