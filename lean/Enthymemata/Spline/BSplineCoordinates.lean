import Enthymemata.Spline.DividedDifference
import Enthymemata.Spline.KnotLaw

/-!
# A B-spline's truncated-power coordinates (S131)

Statement S131 of `issues/lean/open-remainder-statements-brief.md`, S128c. For knots
`t_i < ⋯ < t_{i+m}`, the weights `w_k = (t_{i+m} − t_i)/Π_{l≠k} (t_{i+k} − t_{i+l})`.

* `divDiff_poly_eq_zero` (a): the divided difference of order `n` annihilates the polynomials of
  degree below `n`.
* `bspline_eq_forward` (b): `bspline t m i x = (−1)ᵐ·Σ_k w_k·(x − t_{i+k})₊^{m−1}`, forward.
* `bsplinePiece`, `bspline_eq_piece`, `bsplinePiece_jump`, `bsplineWeight_ne_zero`,
  `bspline_knot_active` (c): the pieces, the jump `(−1)ᵐ·(m − 1)!·w_k` of the `(m − 1)`-th
  derivative at `t_{i+k}`, not zero, so with S126 every one of the `m + 1` knots is active.
* `hat_jumps`: the hat function's slope jumps `1, −2, 1`.
-/

open Finset Polynomial

namespace Spline

theorem divDiff_add (y f g : ℕ → ℝ) (a n : ℕ) :
    divDiff y (fun j => f j + g j) a n = divDiff y f a n + divDiff y g a n := by
  unfold divDiff
  rw [← sum_add_distrib]
  exact sum_congr rfl fun k _ => add_div _ _ _

/-- **S131 (a).** On distinct nodes, the divided difference of order `n ≥ 1` of the values of a
polynomial of degree below `n` is zero. -/
theorem divDiff_poly_eq_zero : ∀ n, 1 ≤ n → ∀ (y : ℕ → ℝ) (a : ℕ),
    (∀ i j, i ≤ n → j ≤ n → i ≠ j → y (a + i) ≠ y (a + j)) →
    ∀ p : ℝ[X], p.natDegree < n → divDiff y (fun j => p.eval (y j)) a n = 0 := by
  intro n hn
  induction n, hn using Nat.le_induction with
  | base =>
    intro y a hy p hp
    have hc : p = C (p.coeff 0) := eq_C_of_natDegree_eq_zero (by omega)
    have h01 : y (a + 0) - y (a + 1) ≠ 0 := sub_ne_zero.2 (hy 0 1 (by omega) le_rfl (by omega))
    have h10 : y (a + 1) - y (a + 0) ≠ 0 := sub_ne_zero.2 (hy 1 0 le_rfl (by omega) (by omega))
    rw [hc]
    simp only [divDiff, nodeProd, sum_range_succ, prod_range_succ, sum_range_zero, prod_range_zero,
      eval_C]
    simp only [zero_add, if_true, one_mul, mul_one, show (1 : ℕ) ≠ 0 from one_ne_zero, if_false,
      show (0 : ℕ) ≠ 1 from zero_ne_one, if_true]
    rw [div_add_div _ _ h01 h10, div_eq_zero_iff]
    left
    ring
  | succ n hn ih =>
    intro y a hy p hp
    have hy' : ∀ i j, i ≤ n → j ≤ n → i ≠ j → y (a + 1 + i) ≠ y (a + 1 + j) :=
      fun i j hi hj hij => by
        rw [show a + 1 + i = a + (i + 1) by omega, show a + 1 + j = a + (j + 1) by omega]
        exact hy (i + 1) (j + 1) (by omega) (by omega) (by omega)
    have hyn : ∀ i j, i ≤ n → j ≤ n → i ≠ j → y (a + i) ≠ y (a + j) :=
      fun i j hi hj hij => hy i j (by omega) (by omega) hij
    set q := p /ₘ (X - C (y a)) with hqdef
    have hsplit : ∀ j, p.eval (y j) = (y j - y a) * q.eval (y j) + p.eval (y a) := by
      intro j
      have h := modByMonic_add_div p (X - C (y a))
      rw [modByMonic_X_sub_C_eq_C_eval] at h
      conv_lhs => rw [← h]
      simp only [Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_sub, Polynomial.eval_X,
        Polynomial.eval_C, hqdef]
      ring
    have hq : q.natDegree < n := by
      rw [hqdef, natDegree_divByMonic _ (monic_X_sub_C _), natDegree_X_sub_C]
      omega
    have hc1 := ih y (a + 1) hy' (C (p.eval (y a))) (by rw [natDegree_C]; omega)
    have hc0 := ih y a hyn (C (p.eval (y a))) (by rw [natDegree_C]; omega)
    simp only [Polynomial.eval_C] at hc1 hc0
    have hconst : divDiff y (fun _ => p.eval (y a)) a (n + 1) = 0 := by
      rw [divDiff_succ hy, hc1, hc0, sub_self, zero_div]
    rw [show (fun j => p.eval (y j)) = fun j => (y j - y a) * q.eval (y j) + p.eval (y a) from
      funext hsplit, divDiff_add, divDiff_mul_linear y _ (y a) a n hy, hconst, sub_self, zero_mul,
      zero_add, add_zero]
    exact ih y (a + 1) hy' q hq

variable {t : ℕ → ℝ}

/-- The B-spline's weight `w_k = (t_{i+m} − t_i)/Π_{l≠k} (t_{i+k} − t_{i+l})`. -/
noncomputable def bsplineWeight (t : ℕ → ℝ) (m i k : ℕ) : ℝ := (t (i + m) - t i) / nodeProd t i m k

theorem nodes_ne {m i : ℕ} (hstrict : ∀ a b, i ≤ a → a < b → b ≤ i + m → t a < t b) :
    ∀ a b, a ≤ m → b ≤ m → a ≠ b → t (i + a) ≠ t (i + b) := by
  intro a b ha hb hab
  rcases Nat.lt_or_gt_of_ne hab with h | h
  · exact (hstrict _ _ (by omega) (by omega) (by omega)).ne
  · exact (hstrict _ _ (by omega) (by omega) (by omega)).ne'

/-- **S131 (a) for the weights.** `Σ_k w_k·p(t_{i+k}) = 0` for every polynomial of degree below
`m`. -/
theorem sum_bsplineWeight_poly {m i : ℕ} (hm : 1 ≤ m)
    (hstrict : ∀ a b, i ≤ a → a < b → b ≤ i + m → t a < t b) {p : ℝ[X]} (hp : p.natDegree < m) :
    ∑ k ∈ range (m + 1), bsplineWeight t m i k * p.eval (t (i + k)) = 0 := by
  have h := divDiff_poly_eq_zero m hm t i (nodes_ne hstrict) p hp
  unfold divDiff at h
  unfold bsplineWeight
  rw [show (∑ k ∈ range (m + 1), (t (i + m) - t i) / nodeProd t i m k * p.eval (t (i + k))) =
    (t (i + m) - t i) * ∑ k ∈ range (m + 1), p.eval (t (i + k)) / nodeProd t i m k by
      rw [mul_sum]; exact sum_congr rfl fun k _ => by ring, h, mul_zero]

/-- **S131 (b), the forward form.** For knots `t_i < ⋯ < t_{i+m}` and `m ≥ 1`:
`bspline t m i x = (−1)ᵐ·Σ_k w_k·(x − t_{i+k})₊^{m−1}`, in S128b's forward convention. -/
theorem bspline_eq_forward {m i : ℕ} (hm : 1 ≤ m)
    (hstrict : ∀ a b, i ≤ a → a < b → b ≤ i + m → t a < t b) (x : ℝ) :
    bspline t m i x = (-1) ^ m *
      ∑ k ∈ range (m + 1), bsplineWeight t m i k * tpowF (x - t (i + k)) (m - 1) := by
  rw [bspline_eq_divDiff m hm i hstrict x]
  have hs2 : ((-1 : ℝ) ^ (m - 1)) ^ 2 = 1 := by
    rw [← pow_mul, mul_comm, pow_mul, neg_one_sq, one_pow]
  have hT : ∀ k, tpow (t (i + k) - x) (m - 1) =
      (-1) ^ (m - 1) * ((x - t (i + k)) ^ (m - 1) - tpowF (x - t (i + k)) (m - 1)) := by
    intro k
    have h := pow_eq_tpowF_add (x - t (i + k)) (m - 1)
    rw [neg_sub] at h
    rw [h]
    linear_combination (-(tpow (t (i + k) - x) (m - 1))) * hs2
  have hP := sum_bsplineWeight_poly hm hstrict (p := (C x - X) ^ (m - 1)) (by
    refine (natDegree_pow_le).trans_lt ?_
    have : (C x - X).natDegree ≤ 1 := by
      rw [show (C x - X : ℝ[X]) = -(X - C x) by ring, natDegree_neg]
      exact natDegree_X_sub_C_le x
    calc (m - 1) * (C x - X).natDegree ≤ (m - 1) * 1 := Nat.mul_le_mul_left _ this
      _ < m := by omega)
  simp only [Polynomial.eval_pow, Polynomial.eval_sub, Polynomial.eval_C, Polynomial.eval_X] at hP
  unfold divDiff
  simp only [hT]
  unfold bsplineWeight at hP ⊢
  have hm1 : ((-1 : ℝ) ^ m) = -(-1) ^ (m - 1) := by
    rw [show m = m - 1 + 1 by omega, pow_succ]; simp
  rw [hm1, mul_sum, mul_sum]
  have hsplit : ∀ k ∈ range (m + 1), (t (i + m) - t i) * ((-1) ^ (m - 1) *
      ((x - t (i + k)) ^ (m - 1) - tpowF (x - t (i + k)) (m - 1)) / nodeProd t i m k) =
      (-1) ^ (m - 1) * ((t (i + m) - t i) / nodeProd t i m k * (x - t (i + k)) ^ (m - 1)) +
        -(-1) ^ (m - 1) * ((t (i + m) - t i) / nodeProd t i m k *
          tpowF (x - t (i + k)) (m - 1)) := fun k _ => by ring
  rw [sum_congr rfl hsplit, sum_add_distrib, ← mul_sum, hP, mul_zero, zero_add]

/-! ### S131 (c): the pieces and the jumps -/

theorem tpowF_of_nonneg {z : ℝ} (hz : 0 ≤ z) (p : ℕ) : tpowF z p = z ^ p := by
  unfold tpowF
  split_ifs with h
  · rw [h, pow_zero]
  · rw [max_eq_left hz]

theorem tpowF_of_neg {z : ℝ} (hz : z < 0) {p : ℕ} : tpowF z p = 0 := by
  unfold tpowF
  split_ifs with h h'
  · exact absurd h' (not_le.2 hz)
  · rfl
  · rw [max_eq_right hz.le, zero_pow h]

/-- The B-spline's piece on `[t_{i+j}, t_{i+j+1})`: `(−1)ᵐ·Σ_{k ≤ j} w_k·(X − t_{i+k})^{m−1}`. -/
noncomputable def bsplinePiece (t : ℕ → ℝ) (m i j : ℕ) : ℝ[X] :=
  C ((-1) ^ m) * ∑ k ∈ range (j + 1), C (bsplineWeight t m i k) * (X - C (t (i + k))) ^ (m - 1)

/-- **S131 (c), the pieces.** On `[t_{i+j}, t_{i+j+1})`, `j ≤ m`, the B-spline is
`bsplinePiece j`. -/
theorem bspline_eq_piece {m i j : ℕ} (hm : 1 ≤ m)
    (hstrict : ∀ a b, i ≤ a → a < b → b ≤ i + m → t a < t b) (hj : j ≤ m) {x : ℝ}
    (hx : t (i + j) ≤ x ∧ x < t (i + j + 1)) : bspline t m i x = (bsplinePiece t m i j).eval x := by
  have hmono : ∀ a b, a ≤ b → b ≤ m → t (i + a) ≤ t (i + b) := fun a b hab hb => by
    rcases eq_or_lt_of_le hab with rfl | h
    · exact le_rfl
    · exact (hstrict _ _ (by omega) (by omega) (by omega)).le
  rw [bspline_eq_forward hm hstrict x, bsplinePiece, Polynomial.eval_mul, Polynomial.eval_C,
    Polynomial.eval_finsetSum]
  congr 1
  rw [← sum_range_add_sum_Ico _ (show j + 1 ≤ m + 1 by omega),
    sum_eq_zero (s := Ico (j + 1) (m + 1)) fun k hk => by
      obtain ⟨hk1, hk2⟩ := Finset.mem_Ico.1 hk
      have : t (i + j + 1) ≤ t (i + k) := by
        rw [show i + j + 1 = i + (j + 1) by omega]; exact hmono _ _ hk1 (by omega)
      rw [tpowF_of_neg (by linarith [hx.2]), mul_zero], add_zero]
  refine sum_congr rfl fun k hk => ?_
  have hk' := mem_range.1 hk
  have : t (i + k) ≤ x := (hmono k j (by omega) hj).trans hx.1
  rw [tpowF_of_nonneg (by linarith), Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow,
    Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C]

theorem bsplineWeight_ne_zero {m i j : ℕ} (hm : 1 ≤ m)
    (hstrict : ∀ a b, i ≤ a → a < b → b ≤ i + m → t a < t b) (hj : j ≤ m) :
    bsplineWeight t m i j ≠ 0 :=
  div_ne_zero (sub_ne_zero.2 (hstrict i (i + m) le_rfl (by omega) le_rfl).ne')
    (nodeProd_ne_zero (nodes_ne hstrict) hj)

/-- **S131 (c), the jumps.** The `(m − 1)`-th derivative of the B-spline jumps by
`(−1)ᵐ·(m − 1)!·w_j` at `t_{i+j}`, the piece left of `t_i` being zero. -/
theorem bsplinePiece_jump {m i j : ℕ} :
    derivative^[m - 1] (bsplinePiece t m i j - (if j = 0 then 0 else bsplinePiece t m i (j - 1))) =
      C ((-1) ^ m * (m - 1).factorial * bsplineWeight t m i j) := by
  have hdiff : bsplinePiece t m i j - (if j = 0 then 0 else bsplinePiece t m i (j - 1)) =
      C ((-1) ^ m * bsplineWeight t m i j) * (X - C (t (i + j))) ^ (m - 1) := by
    rcases Nat.eq_zero_or_pos j with rfl | hj
    · simp only [if_true, sub_zero, bsplinePiece, zero_add, sum_range_one, C_mul]
      ring
    · obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
      rw [if_neg (by omega), Nat.add_sub_cancel]
      simp only [bsplinePiece, sum_range_succ, C_mul]
      ring
  rw [hdiff, iterate_derivative_C_mul, iterate_derivative_X_sub_pow, Nat.sub_self, pow_zero,
    Nat.descFactorial_self, nsmul_eq_mul, mul_one, ← map_natCast C, ← C_mul]
  congr 1
  ring

/-- **S131 (c) with S126: every knot is active.** A curve in the space with knot law `ν`, whose
pieces on the two sides of `t_{i+j}` are the B-spline's, has `ν(t_{i+j}) ≠ 0`. -/
theorem bspline_knot_active {m i j : ℕ} (hm : 1 ≤ m)
    (hstrict : ∀ a b, i ≤ a → a < b → b ≤ i + m → t a < t b) (hj : j ≤ m)
    {g : PiecewisePoly} {ν : ℝ → ℕ} (hg : g.InKnotSpace m ν) {y : ℝ} (hy : y < t (i + j))
    (hgap : g.NoBreakBetween y (t (i + j)))
    (hL : g.piece y = if j = 0 then 0 else bsplinePiece t m i (j - 1))
    (hR : g.piece (t (i + j)) = bsplinePiece t m i j) : ν (t (i + j)) ≠ 0 := by
  intro h0
  have heq := PiecewisePoly.piece_eq_of_knotLaw_zero hg hy hgap h0
  rw [hL, hR] at heq
  have hjump := bsplinePiece_jump (t := t) (m := m) (i := i) (j := j)
  rw [← heq, sub_self, iterate_derivative_zero] at hjump
  have hc := C_eq_zero.1 hjump.symm
  have hw := bsplineWeight_ne_zero hm hstrict hj
  have hf : ((m - 1).factorial : ℝ) ≠ 0 := by exact_mod_cast (m - 1).factorial_ne_zero
  exact mul_ne_zero (mul_ne_zero (pow_ne_zero _ (by norm_num)) hf) hw hc

/-- **S131's witness.** The hat function on `0, 1, 2`: the weights, and so the slope's jumps
`(−1)²·1!·w_k`, are `1, −2, 1`. -/
theorem hat_jumps :
    bsplineWeight (fun k : ℕ => (k : ℝ)) 2 0 0 = 1 ∧
      bsplineWeight (fun k : ℕ => (k : ℝ)) 2 0 1 = -2 ∧
        bsplineWeight (fun k : ℕ => (k : ℝ)) 2 0 2 = 1 := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num [bsplineWeight, nodeProd, prod_range_succ]

end Spline
