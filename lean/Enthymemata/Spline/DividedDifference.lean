import Enthymemata.Spline.KnotInsertion
import Mathlib.Algebra.Group.ForwardDiff

/-!
# The B-spline as a divided difference of truncated powers (S128)

Statement S128 of `issues/lean/knot-identification-and-innovation-statements-brief.md`, after
Schumaker's definition and Dadi, Aziznejad and Unser (2020), `β = L_d{ρ}` at `L = Dᵐ`.

* `nodeProd`, `divDiff`, `divDiff_succ`, `divDiff_mul_linear`: divided differences on distinct
  nodes, their recurrence, and Leibniz's rule with a linear factor.
* `tpow`, `bspline_eq_divDiff` (a): at every order, for knots `t_i < ⋯ < t_{i+m}`, the B-spline is
  `(t_{i+m} − t_i)` times the divided difference of `(· − x)₊^{m−1}`, with the half-open convention.
* `tpowF`, `nodeProd_grid`, `sum_choose_pow_eq_zero`, `bspline_grid` (b): on the grid `t_k = k·h`,
  the `m`-th difference of the Green's function of `Dᵐ`.
* `hat_witness`: the hat function at order 2.
-/

open Finset

namespace Spline

/-- The node product `Π_{l ≤ n, l ≠ k} (y_{a+k} − y_{a+l})`, with the factor `l = k` read as `1`. -/
noncomputable def nodeProd (y : ℕ → ℝ) (a n k : ℕ) : ℝ :=
  ∏ l ∈ range (n + 1), if l = k then 1 else y (a + k) - y (a + l)

/-- The divided difference of the values `f_{a}, …, f_{a+n}` on the nodes `y_{a}, …, y_{a+n}`:
`Σ_k f_{a+k} / Π_{l ≠ k} (y_{a+k} − y_{a+l})`. -/
noncomputable def divDiff (y f : ℕ → ℝ) (a n : ℕ) : ℝ :=
  ∑ k ∈ range (n + 1), f (a + k) / nodeProd y a n k

theorem nodeProd_ne_zero {y : ℕ → ℝ} {a n : ℕ} (hy : ∀ i j, i ≤ n → j ≤ n → i ≠ j →
    y (a + i) ≠ y (a + j)) {k : ℕ} (hk : k ≤ n) : nodeProd y a n k ≠ 0 := by
  refine prod_ne_zero_iff.2 fun l hl => ?_
  split_ifs with h
  · exact one_ne_zero
  · exact sub_ne_zero.2 (hy k l hk (by have := mem_range.1 hl; omega) (Ne.symm h))

/-- Peeling the last node: `Π_{l ≤ n+1} = Π_{l ≤ n} · (y_{a+k} − y_{a+n+1})` for `k ≤ n`. -/
theorem nodeProd_succ_last (y : ℕ → ℝ) (a n : ℕ) {k : ℕ} (hk : k ≤ n) :
    nodeProd y a (n + 1) k = nodeProd y a n k * (y (a + k) - y (a + (n + 1))) := by
  unfold nodeProd
  rw [prod_range_succ, if_neg (by omega)]

/-- Peeling the first node: `Π_{l ≤ n+1} = Π'_{l ≤ n} · (y_{a+k+1} − y_a)` for the node `k + 1`. -/
theorem nodeProd_succ_first (y : ℕ → ℝ) (a n k : ℕ) :
    nodeProd y a (n + 1) (k + 1) = nodeProd y (a + 1) n k * (y (a + (k + 1)) - y (a + 0)) := by
  unfold nodeProd
  rw [prod_range_succ', if_neg (by omega)]
  congr 1
  refine prod_congr rfl fun l _ => ?_
  by_cases h : l = k
  · rw [if_pos h, if_pos (by omega)]
  · rw [if_neg h, if_neg (by omega)]
    congr 1 <;> congr 1 <;> omega

/-- **The recurrence of divided differences** on distinct nodes. -/
theorem divDiff_succ {y : ℕ → ℝ} {a n : ℕ} (hy : ∀ i j, i ≤ n + 1 → j ≤ n + 1 → i ≠ j →
    y (a + i) ≠ y (a + j)) (f : ℕ → ℝ) :
    divDiff y f a (n + 1) =
      (divDiff y f (a + 1) n - divDiff y f a n) / (y (a + (n + 1)) - y a) := by
  have hD : y (a + (n + 1)) - y a ≠ 0 := by
    have := hy (n + 1) 0 le_rfl (Nat.zero_le _) (by omega)
    rw [add_zero] at this
    exact sub_ne_zero.2 this
  have hW : ∀ k, k ≤ n + 1 → nodeProd y a (n + 1) k ≠ 0 := fun k hk => nodeProd_ne_zero hy hk
  have hW' : ∀ k, k ≤ n → nodeProd y (a + 1) n k ≠ 0 := fun k hk => nodeProd_ne_zero
    (fun i j hi hj hij => by
      rw [show a + 1 + i = a + (i + 1) by omega, show a + 1 + j = a + (j + 1) by omega]
      exact hy (i + 1) (j + 1) (by omega) (by omega) (by omega)) hk
  have hW'' : ∀ k, k ≤ n → nodeProd y a n k ≠ 0 := fun k hk => nodeProd_ne_zero
    (fun i j hi hj hij => hy i j (by omega) (by omega) hij) hk
  rw [eq_div_iff hD]
  unfold divDiff
  rw [sum_mul]
  -- each coefficient: `D / W_{n+1}(k) = [k ≥ 1] / W'(k − 1) − [k ≤ n] / W''(k)`
  have hcoef : ∀ k ∈ range (n + 2), f (a + k) / nodeProd y a (n + 1) k *
      (y (a + (n + 1)) - y a) =
      (if 1 ≤ k then f (a + k) / nodeProd y (a + 1) n (k - 1) else 0) -
        (if k ≤ n then f (a + k) / nodeProd y a n k else 0) := by
    intro k hk
    have hk' := mem_range.1 hk
    rcases Nat.eq_zero_or_pos k with rfl | hkpos
    · rw [if_neg (by omega), if_pos (Nat.zero_le _), nodeProd_succ_last y a n (Nat.zero_le _),
        zero_sub, add_zero]
      have h0 := hW'' 0 (Nat.zero_le _)
      have e0 : y a - y (a + (n + 1)) ≠ 0 := fun h => hD (by linarith)
      rw [div_mul_eq_mul_div, show y (a + (n + 1)) - y a = -(y a - y (a + (n + 1))) by ring,
        mul_neg, neg_div, mul_div_mul_right _ _ e0]
    · obtain ⟨k', rfl⟩ : ∃ k', k = k' + 1 := ⟨k - 1, by omega⟩
      rw [if_pos (by omega), show k' + 1 - 1 = k' by omega]
      have h1 : nodeProd y a (n + 1) (k' + 1) =
          nodeProd y (a + 1) n k' * (y (a + (k' + 1)) - y a) := by
        rw [nodeProd_succ_first, add_zero]
      have e1 : y (a + (k' + 1)) - y a ≠ 0 := by
        have := hy (k' + 1) 0 (by omega) (Nat.zero_le _) (by omega)
        rw [add_zero] at this; exact sub_ne_zero.2 this
      have hA : f (a + (k' + 1)) / nodeProd y (a + 1) n k' =
          f (a + (k' + 1)) * (y (a + (k' + 1)) - y a) / nodeProd y a (n + 1) (k' + 1) := by
        rw [h1, mul_div_mul_right _ _ e1]
      by_cases hkn : k' + 1 ≤ n
      · rw [if_pos hkn]
        have e2 : y (a + (k' + 1)) - y (a + (n + 1)) ≠ 0 :=
          sub_ne_zero.2 (hy (k' + 1) (n + 1) (by omega) le_rfl (by omega))
        have hB : f (a + (k' + 1)) / nodeProd y a n (k' + 1) =
            f (a + (k' + 1)) * (y (a + (k' + 1)) - y (a + (n + 1))) /
              nodeProd y a (n + 1) (k' + 1) := by
          rw [nodeProd_succ_last y a n hkn, mul_div_mul_right _ _ e2]
        rw [hA, hB, div_mul_eq_mul_div, ← sub_div]
        congr 1
        ring
      · rw [if_neg hkn, sub_zero, hA, div_mul_eq_mul_div]
        have hkn' : k' = n := by omega
        subst hkn'
        ring
  rw [sum_congr rfl hcoef, sum_sub_distrib]
  congr 1
  · rw [sum_range_succ', if_neg (by omega), add_zero]
    refine sum_congr rfl fun k _ => ?_
    rw [if_pos (by omega), show k + 1 - 1 = k by omega, show a + (k + 1) = a + 1 + k by omega]
  · rw [sum_range_succ, if_neg (by omega), add_zero]
    exact sum_congr rfl fun k hk => if_pos (by have := mem_range.1 hk; omega)

/-- **Leibniz's rule with a linear factor**: `[y_a..y_{a+n}]((· − x)·f) =
(y_a − x)·[y_a..y_{a+n}] f + [y_{a+1}..y_{a+n}] f`. -/
theorem divDiff_mul_linear (y f : ℕ → ℝ) (x : ℝ) (a n : ℕ) (hy : ∀ i j, i ≤ n + 1 → j ≤ n + 1 →
    i ≠ j → y (a + i) ≠ y (a + j)) :
    divDiff y (fun j => (y j - x) * f j) a (n + 1) =
      (y a - x) * divDiff y f a (n + 1) + divDiff y f (a + 1) n := by
  simp only [divDiff]
  have hsplit : ∀ k ∈ range (n + 1 + 1), (y (a + k) - x) * f (a + k) / nodeProd y a (n + 1) k =
      (y a - x) * (f (a + k) / nodeProd y a (n + 1) k) +
        (y (a + k) - y a) * f (a + k) / nodeProd y a (n + 1) k := fun k _ => by ring
  rw [sum_congr rfl hsplit, sum_add_distrib, ← mul_sum]
  congr 1
  rw [sum_range_succ', add_zero, sub_self, zero_mul, zero_div, add_zero]
  refine sum_congr rfl fun k hk => ?_
  have hk' := mem_range.1 hk
  have hP : nodeProd y (a + 1) n k ≠ 0 := nodeProd_ne_zero (fun i j hi hj hij => by
      rw [show a + 1 + i = a + (i + 1) by omega, show a + 1 + j = a + (j + 1) by omega]
      exact hy (i + 1) (j + 1) (by omega) (by omega) (by omega)) (by omega)
  have e1 : y (a + (k + 1)) - y a ≠ 0 := by
    have := hy (k + 1) 0 (by omega) (Nat.zero_le _) (by omega)
    rw [add_zero] at this; exact sub_ne_zero.2 this
  rw [nodeProd_succ_first, add_zero, show a + 1 + k = a + (k + 1) by omega]
  field_simp

/-! ### S128 (a): the identity -/

/-- The truncated power `(z)₊^p`, with `(z)₊⁰` read as `1` for `z > 0` and `0` otherwise, the
half-open convention. -/
noncomputable def tpow (z : ℝ) (p : ℕ) : ℝ :=
  if p = 0 then (if 0 < z then 1 else 0) else (max z 0) ^ p

theorem tpow_succ (z : ℝ) (p : ℕ) : tpow z (p + 1) = z * tpow z p := by
  unfold tpow
  rw [if_neg (Nat.succ_ne_zero p)]
  rcases Nat.eq_zero_or_pos p with rfl | hp
  · rw [if_pos rfl]
    split_ifs with h
    · rw [max_eq_left h.le]; ring
    · rw [max_eq_right (not_lt.1 h)]; ring
  · rw [if_neg hp.ne']
    rcases le_or_gt z 0 with h | h
    · rw [max_eq_right h, zero_pow (by omega), zero_pow (by omega), mul_zero]
    · rw [max_eq_left h.le, pow_succ]; ring

variable {t : ℕ → ℝ}

/-- **S128 (a), the B-spline as a divided difference.** For knots `t_i < ⋯ < t_{i+m}` and `m ≥ 1`:
`bspline t m i x = (t_{i+m} − t_i)·Σ_{k=0}^{m} (t_{i+k} − x)₊^{m−1} / Π_{l≠k} (t_{i+k} − t_{i+l})`.
-/
theorem bspline_eq_divDiff : ∀ m, 1 ≤ m → ∀ i : ℕ,
    (∀ a b, i ≤ a → a < b → b ≤ i + m → t a < t b) → ∀ x : ℝ,
      bspline t m i x = (t (i + m) - t i) * divDiff t (fun j => tpow (t j - x) (m - 1)) i m := by
  intro m hm
  induction m, hm using Nat.le_induction with
  | base =>
    intro i hstrict x
    have h01 : t i < t (i + 1) := hstrict i (i + 1) le_rfl (by omega) le_rfl
    have hne : t (i + 1) - t i ≠ 0 := sub_ne_zero.2 h01.ne'
    have hne' : t i - t (i + 1) ≠ 0 := sub_ne_zero.2 h01.ne
    have hdd : divDiff t (fun j => tpow (t j - x) (1 - 1)) i 1 =
        tpow (t i - x) 0 / (t i - t (i + 1)) + tpow (t (i + 1) - x) 0 / (t (i + 1) - t i) := by
      simp [divDiff, nodeProd, sum_range_succ, prod_range_succ]
    rw [hdd]
    change (if t i ≤ x ∧ x < t (i + 1) then (1 : ℝ) else 0) = _
    unfold tpow
    simp only [if_true, sub_pos]
    by_cases ha : t i ≤ x <;> by_cases hb : x < t (i + 1)
    · rw [if_pos ⟨ha, hb⟩, if_neg (not_lt.2 ha), if_pos hb]; field_simp; ring
    · rw [if_neg fun h => hb h.2, if_neg (not_lt.2 ha), if_neg hb]; ring
    · rw [if_neg fun h => ha h.1, if_pos (lt_of_not_ge ha), if_pos hb]
      field_simp
      ring
    · exact absurd (h01.trans_le (not_lt.1 hb)) (by linarith [lt_of_not_ge ha])
  | succ m hm ih =>
    intro i hstrict x
    obtain ⟨m', rfl⟩ : ∃ m', m = m' + 1 := ⟨m - 1, by omega⟩
    have hi := ih i (fun a b h1 h2 h3 => hstrict a b h1 h2 (by omega)) x
    have hi1 := ih (i + 1) (fun a b h1 h2 h3 => hstrict a b (by omega) h2 (by omega)) x
    have hy : ∀ i' j', i' ≤ m' + 1 + 1 → j' ≤ m' + 1 + 1 → i' ≠ j' → t (i + i') ≠ t (i + j') := by
      intro i' j' hi' hj' hij
      rcases Nat.lt_or_gt_of_ne hij with h | h
      · exact (hstrict _ _ (by omega) (by omega) (by omega)).ne
      · exact (hstrict _ _ (by omega) (by omega) (by omega)).ne'
    have hne1 : t (i + (m' + 1)) - t i ≠ 0 :=
      sub_ne_zero.2 (hstrict i _ le_rfl (by omega) (by omega)).ne'
    have hne2 : t (i + 1 + (m' + 1)) - t (i + 1) ≠ 0 :=
      sub_ne_zero.2 (hstrict (i + 1) _ (by omega) (by omega) (by omega)).ne'
    have hne3 : t (i + (m' + 1 + 1)) - t i ≠ 0 :=
      sub_ne_zero.2 (hstrict i _ le_rfl (by omega) le_rfl).ne'
    have hψ : (fun j => tpow (t j - x) (m' + 1 + 1 - 1)) =
        fun j => (t j - x) * tpow (t j - x) (m' + 1 - 1) := by
      funext j; rw [show m' + 1 + 1 - 1 = m' + 1 by omega, show m' + 1 - 1 = m' by omega,
        tpow_succ]
    rw [show m' + 1 + 1 = m' + 2 from rfl, bspline_succ_succ, bweight_of_ne x hne1,
      bweight_of_ne x hne2, hi, hi1, show m' + 2 = m' + 1 + 1 from rfl, hψ,
      divDiff_mul_linear t _ x i (m' + 1) hy, divDiff_succ hy]
    rw [show i + 1 + (m' + 1) = i + (m' + 1 + 1) by omega] at hne2 ⊢
    field_simp
    ring

/-! ### S128 (b): on a grid -/

/-- The forward truncated power `(z)₊^p`, with `(z)₊⁰` read as `1` for `z ≥ 0`. -/
noncomputable def tpowF (z : ℝ) (p : ℕ) : ℝ :=
  if p = 0 then (if 0 ≤ z then 1 else 0) else (max z 0) ^ p

/-- `zᵖ = (z)₊ᵖ + (−1)ᵖ·(−z)₊ᵖ`, the forward and the half-open conventions at `p = 0`. -/
theorem pow_eq_tpowF_add (z : ℝ) (p : ℕ) : z ^ p = tpowF z p + (-1) ^ p * tpow (-z) p := by
  unfold tpowF tpow
  rcases Nat.eq_zero_or_pos p with rfl | hp
  · simp only [if_true, pow_zero, one_mul, neg_pos]
    by_cases hz : 0 ≤ z
    · rw [if_pos hz, if_neg (not_lt.2 hz)]; ring
    · rw [if_neg hz, if_pos (lt_of_not_ge hz)]; ring
  · rw [if_neg hp.ne', if_neg hp.ne']
    rcases le_or_gt z 0 with h | h
    · rw [max_eq_right h, max_eq_left (by linarith : (0 : ℝ) ≤ -z), zero_pow hp.ne', zero_add,
        ← mul_pow]
      ring
    · rw [max_eq_left h.le, max_eq_right (by linarith : -z ≤ 0), zero_pow hp.ne', mul_zero,
        add_zero]

theorem prod_cast_sub (n : ℕ) :
    ∏ l ∈ range (n + 1), (((n + 1 : ℕ) : ℝ) - l) = ((n + 1).factorial : ℝ) := by
  rw [← Finset.prod_range_add_one_eq_factorial, Nat.cast_prod, ← prod_range_reflect]
  refine prod_congr rfl fun j hj => ?_
  have := mem_range.1 hj
  rw [show n + 1 - 1 - j = n - j by omega]
  push_cast [Nat.cast_sub (show j ≤ n by omega)]
  ring

/-- The grid node product: `Π_{l ≤ n, l ≠ k} (k − l) = (−1)^{n−k}·k!·(n − k)!`. -/
theorem gridProd_eq : ∀ n k, k ≤ n →
    ∏ l ∈ range (n + 1), (if l = k then (1 : ℝ) else (k : ℝ) - l) =
      (-1) ^ (n - k) * k.factorial * (n - k).factorial := by
  intro n
  induction n with
  | zero => intro k hk; rw [Nat.le_zero.1 hk]; simp
  | succ n ih =>
    intro k hk
    rcases Nat.lt_or_ge k (n + 1) with hkn | hkn
    · rw [prod_range_succ, ih k (by omega), if_neg (by omega),
        show n + 1 - k = (n - k) + 1 by omega, pow_succ, Nat.factorial_succ]
      push_cast [Nat.cast_sub (show k ≤ n by omega)]
      ring
    · have hk' : k = n + 1 := by omega
      subst hk'
      rw [prod_range_succ, if_pos rfl, mul_one, Nat.sub_self, pow_zero, Nat.factorial_zero,
        Nat.cast_one, mul_one, one_mul]
      rw [prod_congr rfl fun l hl => if_neg (by have := mem_range.1 hl; omega)]
      exact prod_cast_sub n

theorem nodeProd_grid (h : ℝ) {m k : ℕ} (hk : k ≤ m) :
    nodeProd (fun j => (j : ℝ) * h) 0 m k =
      h ^ m * ((-1) ^ (m - k) * k.factorial * (m - k).factorial) := by
  simp only [nodeProd, zero_add]
  rw [← gridProd_eq m k hk]
  have hsplit : ∀ l ∈ range (m + 1), (if l = k then (1 : ℝ) else (k : ℝ) * h - (l : ℝ) * h) =
      (if l = k then 1 else h) * (if l = k then 1 else (k : ℝ) - l) := by
    intro l _
    split_ifs
    · ring
    · ring
  rw [prod_congr rfl hsplit, prod_mul_distrib, prod_ite, prod_const_one, one_mul, prod_const,
    filter_ne', card_erase_of_mem (mem_range.2 (by omega)), card_range, Nat.add_sub_cancel]

/-- The `m`-th difference of `(x − k·h)^p` vanishes for `p < m`. -/
theorem sum_choose_pow_eq_zero {m p : ℕ} (hp : p < m) (x : ℝ) {h : ℝ} (hh : h ≠ 0) :
    ∑ k ∈ range (m + 1), (-1 : ℝ) ^ k * (m.choose k : ℝ) * (x - k * h) ^ p = 0 := by
  have h0 := congrFun (fwdDiff_iter_pow_eq_zero_of_lt (R := ℝ) hp) (-x / h)
  rw [fwdDiff_iter_eq_sum_shift] at h0
  simp only [Pi.zero_apply, nsmul_eq_mul, mul_one, zsmul_eq_mul] at h0
  have key : ∀ k ∈ range (m + 1), (-1 : ℝ) ^ k * (m.choose k : ℝ) * (x - k * h) ^ p =
      (-1) ^ m * (-h) ^ p * (((-1 : ℤ) ^ (m - k) * (m.choose k : ℤ) : ℤ) * (-x / h + k) ^ p) := by
    intro k hk
    have hk' : k ≤ m := by have := mem_range.1 hk; omega
    have hs : (-1 : ℝ) ^ k = (-1) ^ m * (-1) ^ (m - k) := by
      rw [← pow_add, show m + (m - k) = k + 2 * (m - k) by omega, pow_add, pow_mul, neg_one_sq,
        one_pow, mul_one]
    push_cast
    rw [hs, show x - k * h = -h * (-x / h + k) by field_simp; ring, mul_pow]
    ring
  rw [sum_congr rfl key, ← mul_sum]
  rw [show (∑ i ∈ range (m + 1), ((((-1 : ℤ) ^ (m - i) * (m.choose i : ℤ) : ℤ) : ℝ) *
      (-x / h + i) ^ p)) = 0 by simpa using h0, mul_zero]

/-- **S128 (b), on a grid.** With `t_k = k·h`, `h > 0` and `m ≥ 1`:
`bspline = Σ_{k=0}^{m} (−1)ᵏ·C(m, k)·(x − k·h)₊^{m−1}/((m − 1)!·h^{m−1})`, with `(x − kh)₊⁰` read as
`1` for `x ≥ kh`: the `m`-th difference of the Green's function of `Dᵐ`. -/
theorem bspline_grid {h : ℝ} (hh : 0 < h) {m : ℕ} (hm : 1 ≤ m) (x : ℝ) :
    bspline (fun j => (j : ℝ) * h) m 0 x = ∑ k ∈ range (m + 1),
      (-1) ^ k * (m.choose k : ℝ) * tpowF (x - k * h) (m - 1) /
        ((m - 1).factorial * h ^ (m - 1)) := by
  have hstrict : ∀ a b, 0 ≤ a → a < b → b ≤ 0 + m →
      (fun j => (j : ℝ) * h) a < (fun j => (j : ℝ) * h) b := fun a b _ hab _ =>
    mul_lt_mul_of_pos_right (by exact_mod_cast hab) hh
  rw [bspline_eq_divDiff m hm 0 hstrict x]
  have hB := sum_choose_pow_eq_zero (show m - 1 < m by omega) x hh.ne'
  have hB' : ∑ k ∈ range (m + 1), (-1) ^ k * (m.choose k : ℝ) * (x - k * h) ^ (m - 1) /
      ((m - 1).factorial * h ^ (m - 1)) = 0 := by
    rw [← sum_div, hB, zero_div]
  rw [← sub_zero (∑ k ∈ range (m + 1), (-1) ^ k * (m.choose k : ℝ) * tpowF (x - k * h) (m - 1) /
      ((m - 1).factorial * h ^ (m - 1))), ← hB', ← sum_sub_distrib]
  unfold divDiff
  rw [mul_sum]
  refine sum_congr rfl fun k hk => ?_
  have hk' : k ≤ m := by have := mem_range.1 hk; omega
  rw [nodeProd_grid h hk']
  simp only [zero_add, Nat.cast_zero, zero_mul, sub_zero]
  have ht := pow_eq_tpowF_add (x - k * h) (m - 1)
  rw [neg_sub] at ht
  obtain ⟨j, hj⟩ : ∃ j, m = k + j := ⟨m - k, by omega⟩
  obtain ⟨q, hq⟩ : ∃ q, m = q + 1 := ⟨m - 1, by omega⟩
  have hmk : m - k = j := by omega
  have hm1 : m - 1 = q := by omega
  rw [hmk, hm1]
  rw [hm1] at ht
  have hs : ((-1 : ℝ)) ^ q * (-1) = (-1) ^ k * (-1) ^ j := by
    rw [← pow_succ, ← pow_add, ← hq, hj]
  have hC : (m.choose k : ℝ) = m * q.factorial / (k.factorial * j.factorial) := by
    have h1 := Nat.choose_mul_factorial_mul_factorial hk'
    rw [hmk] at h1
    have h2 : ((m.choose k * k.factorial * j.factorial : ℕ) : ℝ) = (m.factorial : ℝ) := by
      exact_mod_cast h1
    have hkf : (k.factorial : ℝ) ≠ 0 := by exact_mod_cast k.factorial_ne_zero
    have hjf : (j.factorial : ℝ) ≠ 0 := by exact_mod_cast j.factorial_ne_zero
    rw [eq_div_iff (mul_ne_zero hkf hjf)]
    push_cast at h2
    rw [← mul_assoc, h2, hq, Nat.factorial_succ]
    push_cast
    ring
  have hkf : (k.factorial : ℝ) ≠ 0 := by exact_mod_cast k.factorial_ne_zero
  have hjf : (j.factorial : ℝ) ≠ 0 := by exact_mod_cast j.factorial_ne_zero
  have hqf : (q.factorial : ℝ) ≠ 0 := by exact_mod_cast q.factorial_ne_zero
  have hh0 : h ≠ 0 := hh.ne'
  rw [hC, ht, hq, pow_succ]
  rcases neg_one_pow_eq_or ℝ k with hk1 | hk1 <;> rcases neg_one_pow_eq_or ℝ j with hj1 | hj1 <;>
    rcases neg_one_pow_eq_or ℝ q with hq1 | hq1 <;> rw [hk1, hj1, hq1] at hs ⊢ <;>
    first | (norm_num at hs; done) | (field_simp; ring)

/-- **S128's witness.** The hat function, order 2 on the knots `0, 1, 2`: by the recurrence it is
`½` at `½` and at `3/2`, and the grid form gives the same values. -/
theorem hat_witness :
    bspline (fun j => (j : ℝ) * 1) 2 0 (1 / 2) = 1 / 2 ∧
      bspline (fun j => (j : ℝ) * 1) 2 0 (3 / 2) = 1 / 2 ∧
      (∑ k ∈ range (2 + 1), (-1) ^ k * ((2 : ℕ).choose k : ℝ) * tpowF (1 / 2 - k * 1) (2 - 1) /
        ((2 - 1).factorial * (1 : ℝ) ^ (2 - 1))) = 1 / 2 ∧
      (∑ k ∈ range (2 + 1), (-1) ^ k * ((2 : ℕ).choose k : ℝ) * tpowF (3 / 2 - k * 1) (2 - 1) /
        ((2 - 1).factorial * (1 : ℝ) ^ (2 - 1))) = 1 / 2 := by
  refine ⟨by norm_num [bspline, bweight], by norm_num [bspline, bweight], ?_, ?_⟩ <;>
  · simp only [sum_range_succ, sum_range_zero, tpowF]
    norm_num [Nat.choose]

end Spline
