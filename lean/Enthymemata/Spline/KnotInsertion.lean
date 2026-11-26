import Enthymemata.Spline.BSplineBasis

/-!
# Removing a knot never lowers the smallest column mass (S95)

Statement S95 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, after
Schumaker, *Spline Functions: Basic Theory*, Theorem S.2 (Boehm), read for the basis.

* `insertKnot`, `boehm`, `knot_insertion` (S95a): with `z` inserted strictly between `t_ℓ` and
  `t_{ℓ+1}`, `N_j = α_j·N̂_j + (1 − α_{j+1})·N̂_{j+1}` on S85's `bspline`, every order `m ≥ 1`, by
  induction on the order from the recurrence. The step reduces to two identities of the weights,
  `boehm_A` and `boehm_C`.
* `boehm_mem_Icc`, `boehm_anti` (S95b): `α_j ∈ [0, 1]`, nonincreasing in `j`.
* `colMass_ge_min` (S95c): `M_j ≥ min(M̂_j, M̂_{j+1})`.
* `clamped_insertion`, `gate_insert`, `gate_removeAt`, `gate_knotFree` (S95d): on clamped knots
  with distinct interior knots the gate is closed under removing interior knots, down to the
  knot-free configuration. The identity holds at every point: at `hi` through the last span's
  polynomial, so data points need not lie in the window.
* `gate_witness`: one removal that strictly raises the smallest mass, and a configuration the gate
  refuses whose sub-configuration it admits.
-/

open Set Finset Polynomial

namespace Spline

variable (t : ℕ → ℝ)

/-- The knots `t` with `z` inserted after `t_ℓ`. -/
noncomputable def insertKnot (ℓ : ℕ) (z : ℝ) (k : ℕ) : ℝ :=
  if k ≤ ℓ then t k else if k = ℓ + 1 then z else t (k - 1)

/-- Boehm's weight `α_j` at order `m`: `1` if `z ≥ t_{j+m−1}`, `0` if `z ≤ t_j`, and
`(z − t_j)/(t_{j+m−1} − t_j)` between. -/
noncomputable def boehm (m : ℕ) (z : ℝ) (j : ℕ) : ℝ :=
  if t (j + m - 1) ≤ z then 1 else if z ≤ t j then 0 else (z - t j) / (t (j + m - 1) - t j)

variable {t} {ℓ : ℕ} {z : ℝ}

theorem insertKnot_of_le {k : ℕ} (h : k ≤ ℓ) : insertKnot t ℓ z k = t k := if_pos h

theorem insertKnot_succ : insertKnot t ℓ z (ℓ + 1) = z := by simp [insertKnot]

theorem insertKnot_of_ge {k : ℕ} (h : ℓ + 2 ≤ k) : insertKnot t ℓ z k = t (k - 1) := by
  unfold insertKnot; rw [if_neg (by omega), if_neg (by omega)]

theorem bweight_of_ne {s : ℕ → ℝ} {i k : ℕ} (x : ℝ) (h : s (i + k) - s i ≠ 0) :
    bweight s i k x = (x - s i) / (s (i + k) - s i) := if_neg h

section Weights

variable (ht : Monotone t) (hlz : t ℓ < z) (hzr : z < t (ℓ + 1))
include ht hlz hzr

omit hzr in
theorem boehm_eq_one {m j : ℕ} (h : j + m - 1 ≤ ℓ) : boehm t m z j = 1 :=
  if_pos ((ht h).trans hlz.le)

omit hlz in
theorem boehm_eq_zero {m j : ℕ} (hm : 1 ≤ m) (h : ℓ + 1 ≤ j) : boehm t m z j = 0 := by
  unfold boehm
  rw [if_neg (not_le.2 (hzr.trans_le (ht (by omega)))), if_pos (hzr.le.trans (ht h))]

theorem boehm_eq_mid {m j : ℕ} (h1 : j ≤ ℓ) (h2 : ℓ + 1 ≤ j + m - 1) :
    boehm t m z j = (z - t j) / (t (j + m - 1) - t j) := by
  unfold boehm
  rw [if_neg (not_le.2 (hzr.trans_le (ht h2))), if_neg (not_le.2 ((ht h1).trans_lt hlz))]

/-- **The first weight identity**: `ω_k·α_k = β_k·ω̂_k`, with `α` at order `m`, `β` at `m + 1`,
and `ω`, `ω̂` the recurrence's weights at order `m` on `t` and on `t̂`. -/
theorem boehm_A {m : ℕ} (hm : 1 ≤ m) (k : ℕ) (x : ℝ) :
    bweight t k m x * boehm t m z k =
      boehm t (m + 1) z k * bweight (insertKnot t ℓ z) k m x := by
  rcases le_or_gt (k + m) ℓ with h | h
  · have e1 : insertKnot t ℓ z k = t k := insertKnot_of_le (by omega)
    have e2 : insertKnot t ℓ z (k + m) = t (k + m) := insertKnot_of_le h
    rw [boehm_eq_one ht hlz (by omega), boehm_eq_one ht hlz (by omega)]
    unfold bweight
    rw [e1, e2]
    ring
  rcases le_or_gt (ℓ + 1) k with h2 | h2
  · rw [boehm_eq_zero ht hzr hm h2, boehm_eq_zero ht hzr (by omega) h2]
    ring
  have hk : t k < z := (ht (by omega : k ≤ ℓ)).trans_lt hlz
  have e1 : insertKnot t ℓ z k = t k := insertKnot_of_le (by omega)
  rcases (show k + m = ℓ + 1 ∨ ℓ + 2 ≤ k + m by omega) with h3 | h3
  · have hT : z < t (k + m) := by rw [h3]; exact hzr
    have e2 : insertKnot t ℓ z (k + m) = z := by rw [h3]; exact insertKnot_succ
    have d1 : t (k + m) - t k ≠ 0 := (sub_pos.2 (hk.trans hT)).ne'
    have d2 : z - t k ≠ 0 := (sub_pos.2 hk).ne'
    rw [boehm_eq_one ht hlz (by omega), boehm_eq_mid ht hlz hzr (by omega) (by omega),
      show k + (m + 1) - 1 = k + m by omega, bweight_of_ne x d1,
      bweight_of_ne (s := insertKnot t ℓ z) x (by rw [e1, e2]; exact d2), e1, e2]
    field_simp
  · have hT : z < t (k + m - 1) := hzr.trans_le (ht (by omega))
    have hT' : t (k + m - 1) ≤ t (k + m) := ht (by omega)
    have e2 : insertKnot t ℓ z (k + m) = t (k + m - 1) := insertKnot_of_ge h3
    have d1 : t (k + m) - t k ≠ 0 := (sub_pos.2 (hk.trans (hT.trans_le hT'))).ne'
    have d2 : t (k + m - 1) - t k ≠ 0 := (sub_pos.2 (hk.trans hT)).ne'
    rw [boehm_eq_mid ht hlz hzr (by omega) (by omega), boehm_eq_mid ht hlz hzr (by omega)
      (by omega), show k + (m + 1) - 1 = k + m by omega, bweight_of_ne x d1,
      bweight_of_ne (s := insertKnot t ℓ z) x (by rw [e1, e2]; exact d2), e1, e2]
    field_simp

/-- **The second weight identity**: `(1 − ω_k)(1 − α_{k+1}) = (1 − β_k)(1 − ω̂_{k+1})`. -/
theorem boehm_C {m : ℕ} (hm : 1 ≤ m) (k : ℕ) (x : ℝ) :
    (1 - bweight t k m x) * (1 - boehm t m z (k + 1)) =
      (1 - boehm t (m + 1) z k) * (1 - bweight (insertKnot t ℓ z) (k + 1) m x) := by
  rcases le_or_gt (k + m) ℓ with h | h
  · rw [boehm_eq_one ht hlz (by omega), boehm_eq_one ht hlz (by omega)]
    ring
  have e2 : insertKnot t ℓ z (k + 1 + m) = t (k + m) := by
    rw [insertKnot_of_ge (by omega), show k + 1 + m - 1 = k + m by omega]
  rcases le_or_gt (ℓ + 1) k with h2 | h2
  · have e1 : insertKnot t ℓ z (k + 1) = t k := by
      rw [insertKnot_of_ge (by omega), show k + 1 - 1 = k by omega]
    rw [boehm_eq_zero ht hzr hm (by omega), boehm_eq_zero ht hzr (by omega) h2]
    unfold bweight
    rw [e1, e2]
    ring
  have hT : z < t (k + m) := hzr.trans_le (ht (by omega))
  rcases (show k = ℓ ∨ k + 1 ≤ ℓ by omega) with h3 | h3
  · subst h3
    have e1 : insertKnot t k z (k + 1) = z := insertKnot_succ
    have hk : t k < z := hlz
    have d1 : t (k + m) - t k ≠ 0 := (sub_pos.2 (hk.trans hT)).ne'
    have d2 : t (k + m) - z ≠ 0 := (sub_pos.2 hT).ne'
    rw [boehm_eq_zero ht hzr hm le_rfl, boehm_eq_mid ht hlz hzr le_rfl (by omega),
      show k + (m + 1) - 1 = k + m by omega, bweight_of_ne x d1,
      bweight_of_ne (s := insertKnot t k z) x (by rw [e1, e2]; exact d2), e1, e2]
    field_simp
    ring
  · have hk1 : t (k + 1) < z := (ht h3).trans_lt hlz
    have hk : t k ≤ t (k + 1) := ht (by omega)
    have e1 : insertKnot t ℓ z (k + 1) = t (k + 1) := insertKnot_of_le h3
    have d1 : t (k + m) - t k ≠ 0 := (sub_pos.2 ((hk.trans_lt hk1).trans hT)).ne'
    have d2 : t (k + m) - t (k + 1) ≠ 0 := (sub_pos.2 (hk1.trans hT)).ne'
    rw [boehm_eq_mid ht hlz hzr h3 (by omega), boehm_eq_mid ht hlz hzr (by omega) (by omega),
      show k + 1 + m - 1 = k + m by omega, show k + (m + 1) - 1 = k + m by omega,
      bweight_of_ne x d1,
      bweight_of_ne (s := insertKnot t ℓ z) x (by rw [e1, e2]; exact d2), e1, e2]
    field_simp
    ring

/-- The base case, order 1: the indicator of a span splits at the inserted knot. -/
theorem knot_insertion_one (j : ℕ) (x : ℝ) :
    bspline t 1 j x = boehm t 1 z j * bspline (insertKnot t ℓ z) 1 j x +
      (1 - boehm t 1 z (j + 1)) * bspline (insertKnot t ℓ z) 1 (j + 1) x := by
  simp only [bspline_one]
  rcases lt_trichotomy j ℓ with h | rfl | h
  · rw [boehm_eq_one ht hlz (by omega), boehm_eq_one ht hlz (by omega),
      insertKnot_of_le h.le, insertKnot_of_le (by omega)]
    ring
  · rw [boehm_eq_one ht hlz (by omega), boehm_eq_zero ht hzr le_rfl le_rfl,
      insertKnot_of_le le_rfl, insertKnot_succ, insertKnot_of_ge le_rfl,
      show j + 1 + 1 - 1 = j + 1 by omega]
    by_cases h1 : t j ≤ x ∧ x < t (j + 1)
    · rw [if_pos h1]
      by_cases h2 : x < z
      · rw [if_pos ⟨h1.1, h2⟩, if_neg fun h => absurd h.1 (not_le.2 h2)]; ring
      · rw [if_neg fun h => h2 h.2, if_pos ⟨not_lt.1 h2, h1.2⟩]; ring
    · rw [if_neg h1, if_neg fun h => h1 ⟨h.1, h.2.trans hzr⟩,
        if_neg fun h => h1 ⟨hlz.le.trans h.1, h.2⟩]
      ring
  · have e1 : insertKnot t ℓ z (j + 1) = t j := by
      rw [insertKnot_of_ge (show ℓ + 2 ≤ j + 1 by omega), Nat.add_sub_cancel]
    have e2 : insertKnot t ℓ z (j + 1 + 1) = t (j + 1) := by
      rw [insertKnot_of_ge (show ℓ + 2 ≤ j + 1 + 1 by omega), Nat.add_sub_cancel]
    rw [boehm_eq_zero ht hzr le_rfl h, boehm_eq_zero ht hzr le_rfl (by omega), e1, e2]
    ring

/-- **S95a, one-knot insertion** (Schumaker's Theorem S.2, Boehm, for the basis). With `z`
inserted strictly between `t_ℓ` and `t_{ℓ+1}`, at every order `m ≥ 1`,
`N_j = α_j·N̂_j + (1 − α_{j+1})·N̂_{j+1}`. -/
theorem knot_insertion (m : ℕ) (hm : 1 ≤ m) (j : ℕ) (x : ℝ) :
    bspline t m j x = boehm t m z j * bspline (insertKnot t ℓ z) m j x +
      (1 - boehm t m z (j + 1)) * bspline (insertKnot t ℓ z) m (j + 1) x := by
  induction m, hm using Nat.le_induction generalizing j with
  | base => exact knot_insertion_one ht hlz hzr j x
  | succ m hm ih =>
    obtain ⟨m', rfl⟩ : ∃ m', m = m' + 1 := ⟨m - 1, by omega⟩
    rw [show m' + 1 + 1 = m' + 2 from rfl, bspline_succ_succ, bspline_succ_succ,
      bspline_succ_succ]
    have hA0 := boehm_A ht hlz hzr hm j x
    have hA1 := boehm_A ht hlz hzr hm (j + 1) x
    have hC0 := boehm_C ht hlz hzr hm j x
    have hC1 := boehm_C ht hlz hzr hm (j + 1) x
    have hj := ih j
    have hj1 := ih (j + 1)
    linear_combination bweight t j (m' + 1) x * hj +
      (1 - bweight t (j + 1) (m' + 1) x) * hj1 +
      bspline (insertKnot t ℓ z) (m' + 1) j x * hA0 -
      bspline (insertKnot t ℓ z) (m' + 1) (j + 1) x * hA1 -
      bspline (insertKnot t ℓ z) (m' + 1) (j + 1) x * hC0 +
      bspline (insertKnot t ℓ z) (m' + 1) (j + 1 + 1) x * hC1

omit ht hlz hzr in
/-- **S95b.** Each weight lies in `[0, 1]`. -/
theorem boehm_mem_Icc (m j : ℕ) : boehm t m z j ∈ Icc (0 : ℝ) 1 := by
  unfold boehm
  split_ifs with h1 h2
  · exact ⟨zero_le_one, le_rfl⟩
  · exact ⟨le_rfl, zero_le_one⟩
  · push Not at h1 h2
    have hpos : 0 < t (j + m - 1) - t j := by linarith
    exact ⟨div_nonneg (by linarith) hpos.le, (div_le_one hpos).2 (by linarith)⟩

/-- **S95b.** The weights are nonincreasing in `j`. -/
theorem boehm_anti {m : ℕ} (hm : 1 ≤ m) (j : ℕ) : boehm t m z (j + 1) ≤ boehm t m z j := by
  rcases le_or_gt ℓ j with h | h
  · rw [boehm_eq_zero ht hzr hm (by omega)]
    exact (boehm_mem_Icc m j).1
  rcases le_or_gt (j + m - 1) ℓ with h2 | h2
  · rw [boehm_eq_one ht hlz h2]
    exact (boehm_mem_Icc m (j + 1)).2
  rw [boehm_eq_mid ht hlz hzr (by omega) (by omega), boehm_eq_mid ht hlz hzr h.le (by omega),
    show j + 1 + m - 1 = j + m by omega]
  have ha : t j ≤ t (j + 1) := ht (by omega)
  have ha' : t (j + 1) < z := (ht (by omega : j + 1 ≤ ℓ)).trans_lt hlz
  have hb : z < t (j + m - 1) := hzr.trans_le (ht (by omega))
  have hb' : t (j + m - 1) ≤ t (j + m) := ht (by omega)
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith [mul_nonneg (sub_nonneg.2 hb') (sub_nonneg.2 (ha.trans ha'.le)),
    mul_nonneg (sub_nonneg.2 ha) (sub_nonneg.2 hb.le)]

/-- **S95b.** So `α_j + (1 − α_{j+1}) ≥ 1`. -/
theorem boehm_sum_ge {m : ℕ} (hm : 1 ≤ m) (j : ℕ) :
    1 ≤ boehm t m z j + (1 - boehm t m z (j + 1)) := by
  linarith [boehm_anti ht hlz hzr hm j]

end Weights

/-! ### S95c, the masses -/

/-- **S95c.** If `N_j = a·N̂_j + b·N̂_{j+1}` at every data point, with `a, b ≥ 0`, `a + b ≥ 1`,
`N̂ ≥ 0` and nonnegative weights, the mass `M_j` is at least `min(M̂_j, M̂_{j+1})`. -/
theorem colMass_ge_min {ι : Type*} (s : Finset ι) (w : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (N N₀ N₁ : ι → ℝ) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hab : 1 ≤ a + b)
    (h0 : ∀ i ∈ s, 0 ≤ N₀ i) (h1 : ∀ i ∈ s, 0 ≤ N₁ i)
    (hN : ∀ i ∈ s, N i = a * N₀ i + b * N₁ i) :
    min (∑ i ∈ s, w i * N₀ i) (∑ i ∈ s, w i * N₁ i) ≤ ∑ i ∈ s, w i * N i := by
  have hM : ∑ i ∈ s, w i * N i = a * ∑ i ∈ s, w i * N₀ i + b * ∑ i ∈ s, w i * N₁ i := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i hi => by rw [hN i hi]; ring
  have hM0 : 0 ≤ ∑ i ∈ s, w i * N₀ i := Finset.sum_nonneg fun i hi => mul_nonneg (hw i hi) (h0 i hi)
  have hM1 : 0 ≤ ∑ i ∈ s, w i * N₁ i := Finset.sum_nonneg fun i hi => mul_nonneg (hw i hi) (h1 i hi)
  rw [hM]
  have hmin0 := min_le_left (∑ i ∈ s, w i * N₀ i) (∑ i ∈ s, w i * N₁ i)
  have hmin1 := min_le_right (∑ i ∈ s, w i * N₀ i) (∑ i ∈ s, w i * N₁ i)
  have hmin : 0 ≤ min (∑ i ∈ s, w i * N₀ i) (∑ i ∈ s, w i * N₁ i) := le_min hM0 hM1
  nlinarith [mul_le_mul_of_nonneg_left hmin0 ha, mul_le_mul_of_nonneg_left hmin1 hb]

/-! ### S95d, the gate on clamped knots -/

/-- The gate at level `c`: every member of the clamped basis has column mass at least `c` at the
data points `x` with weights `w`. -/
def Gate {ι : Type*} (s : Finset ι) (u : ℕ → ℝ) (m n : ℕ) (x w : ι → ℝ) (c : ℝ) : Prop :=
  ∀ j < n, c ≤ ∑ i ∈ s, w i * clamped u m n j (x i)

/-- **S95d, on the clamped basis.** With `z` inserted strictly between `t_ℓ` and `t_{ℓ+1}` and both
knot sequences clamped, the identity holds for the clamped basis on all of `[lo, hi]`; at `hi`
through the last span's polynomial. -/
theorem clamped_insertion {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi)
    (hc' : ClampedKnots (insertKnot t ℓ z) m (n + 1) lo hi) (hlz : t ℓ < z)
    (hzr : z < t (ℓ + 1)) (j : ℕ) (y : ℝ) :
    clamped t m n j y = boehm t m z j * clamped (insertKnot t ℓ z) m (n + 1) j y +
      (1 - boehm t m z (j + 1)) * clamped (insertKnot t ℓ z) m (n + 1) (j + 1) y := by
  have hm := hc.order_pos
  have hmn := hc.order_le
  have hn : t n = hi := hc.high n le_rfl
  have hn' : insertKnot t ℓ z (n + 1) = hi := hc'.high (n + 1) le_rfl
  have hins := knot_insertion hc.mono hlz hzr m hm
  by_cases hyh : y = hi
  · -- the last spans: one polynomial identity, read at `hi`
    have hlast' := last_lt_hi hc'
    have hge : t (n - 1) ≤ insertKnot t ℓ z (n + 1 - 1) := by
      rw [show n + 1 - 1 = n by omega]
      rcases le_or_gt n ℓ with h | h
      · rw [insertKnot_of_le h]; exact hc.mono (by omega)
      rcases (show n = ℓ + 1 ∨ ℓ + 2 ≤ n by omega) with h2 | h2
      · rw [h2, insertKnot_succ, show ℓ + 1 - 1 = ℓ by omega]; exact hlz.le
      · rw [insertKnot_of_ge h2]
    have hpoly : bsplinePoly t m j (n - 1) =
        C (boehm t m z j) * bsplinePoly (insertKnot t ℓ z) m j (n + 1 - 1) +
        C (1 - boehm t m z (j + 1)) * bsplinePoly (insertKnot t ℓ z) m (j + 1) (n + 1 - 1) := by
      refine eq_of_infinite_eval_eq _ _ ((Set.Ico_infinite hlast').mono fun v hv => ?_)
      have hv' : insertKnot t ℓ z (n + 1 - 1) ≤ v ∧ v < insertKnot t ℓ z (n + 1 - 1 + 1) := by
        rw [show n + 1 - 1 + 1 = n + 1 by omega, hn']; exact hv
      have hvt : t (n - 1) ≤ v ∧ v < t (n - 1 + 1) := by
        rw [show n - 1 + 1 = n by omega, hn]; exact ⟨hge.trans hv.1, hv.2⟩
      simp only [Set.mem_setOf_eq, eval_add, eval_mul, eval_C]
      rw [eval_bsplinePoly hc.mono hvt, eval_bsplinePoly hc'.mono hv',
        eval_bsplinePoly hc'.mono hv']
      exact hins j v
    simp only [clamped, if_pos (hyh.trans hn.symm), if_pos (hyh.trans hn'.symm)]
    rw [hpoly]
    simp
  · have h1 : y ≠ t n := fun h => hyh (h.trans hn)
    have h2 : y ≠ insertKnot t ℓ z (n + 1) := fun h => hyh (h.trans hn')
    simp only [clamped, if_neg h1, if_neg h2]
    exact hins j y

/-- **S95d, one removal.** If the configuration with `z` passes the gate at level `c`, so does the
one without it. -/
theorem gate_insert {ι : Type*} (s : Finset ι) {m n : ℕ} {lo hi : ℝ}
    (hc : ClampedKnots t m n lo hi) (hc' : ClampedKnots (insertKnot t ℓ z) m (n + 1) lo hi)
    (hlz : t ℓ < z) (hzr : z < t (ℓ + 1)) {x w : ι → ℝ} (hw : ∀ i ∈ s, 0 ≤ w i) {c : ℝ}
    (hgate : Gate s (insertKnot t ℓ z) m (n + 1) x w c) :
    Gate s t m n x w c := by
  intro j hj
  have hm := hc.order_pos
  have hα := boehm_mem_Icc (t := t) (z := z) m j
  have hα1 := boehm_mem_Icc (t := t) (z := z) m (j + 1)
  have hnn : ∀ k, ∀ i ∈ s, 0 ≤ clamped (insertKnot t ℓ z) m (n + 1) k (x i) :=
    fun k i _ => by
      unfold clamped
      split_ifs with hxi
      · rw [hxi, hc'.high _ le_rfl]
        exact poly_nonneg_of_Ico _ (last_lt_hi hc') fun y hy => by
          rw [eval_bsplinePoly hc'.mono (by
            rw [show n + 1 - 1 + 1 = n + 1 by omega, hc'.high _ le_rfl]; exact hy)]
          exact bspline_nonneg hc'.mono _ _ _
      · exact bspline_nonneg hc'.mono _ _ _
  refine le_trans (le_min (hgate j (by omega)) (hgate (j + 1) (by omega))) ?_
  exact colMass_ge_min s w hw _ _ _ hα.1 (sub_nonneg.2 hα1.2)
    (boehm_sum_ge hc.mono hlz hzr hm j) (hnn j) (hnn (j + 1))
    fun i _ => clamped_insertion hc hc' hlz hzr j (x i)

/-- The knots `u` with the knot at index `p` removed. -/
def removeAt (u : ℕ → ℝ) (p : ℕ) (k : ℕ) : ℝ := if k < p then u k else u (k + 1)

/-- Interior knots `u_m < ⋯ < u_n` of a clamped sequence with `n + 1` members. -/
def DistinctInterior (u : ℕ → ℝ) (m n : ℕ) : Prop := ∀ k, m ≤ k → k + 1 ≤ n → u k < u (k + 1)

theorem insertKnot_removeAt (u : ℕ → ℝ) {p : ℕ} (hp : 1 ≤ p) :
    insertKnot (removeAt u p) (p - 1) (u p) = u := by
  funext k
  unfold insertKnot removeAt
  split_ifs with h1 h2 h3 h4 <;> first | rfl | (congr 1; omega)

/-- **S95d.** Removing the interior knot at index `p` from a clamped configuration with distinct
interior knots keeps it clamped, and keeps the gate. -/
theorem gate_removeAt {ι : Type*} (s : Finset ι) {u : ℕ → ℝ} {m n : ℕ} {lo hi : ℝ}
    (hc : ClampedKnots u m (n + 1) lo hi) (hd : DistinctInterior u m n) {p : ℕ} (hp : m ≤ p)
    (hpn : p ≤ n) {x w : ι → ℝ} (hw : ∀ i ∈ s, 0 ≤ w i) {c : ℝ}
    (hgate : Gate s u m (n + 1) x w c) :
    ClampedKnots (removeAt u p) m n lo hi ∧ DistinctInterior (removeAt u p) m (n - 1) ∧
      Gate s (removeAt u p) m n x w c := by
  have hm := hc.order_pos
  have hrc : ClampedKnots (removeAt u p) m n lo hi :=
    { mono := fun a b hab => by
        unfold removeAt
        split_ifs <;> exact hc.mono (by omega)
      order_pos := hm
      order_le := by omega
      lo_lt_hi := hc.lo_lt_hi
      low := fun k hk => by unfold removeAt; rw [if_pos (by omega)]; exact hc.low k hk
      high := fun k hk => by unfold removeAt; rw [if_neg (by omega)]; exact hc.high _ (by omega)
      inner := fun k h1 h2 => by
        unfold removeAt
        split_ifs
        · exact hc.inner k h1 (by omega)
        · exact hc.inner (k + 1) (by omega) (by omega) }
  refine ⟨hrc, fun k h1 h2 => ?_, ?_⟩
  · unfold removeAt
    split_ifs <;> first | exact hd _ (by omega) (by omega) | omega |
      exact lt_of_le_of_lt (hc.mono (by omega)) (hd _ (by omega) (by omega))
  · have hins := insertKnot_removeAt u (show 1 ≤ p by omega)
    have hlz : removeAt u p (p - 1) < u p := by
      unfold removeAt
      rw [if_pos (by omega)]
      rcases (show p = m ∨ m + 1 ≤ p by omega) with h | h
      · rw [hc.low _ (by omega), h]; exact (hc.inner m le_rfl (by omega)).1
      · have := hd (p - 1) (by omega) (by omega)
        rwa [show p - 1 + 1 = p by omega] at this
    have hzr : u p < removeAt u p (p - 1 + 1) := by
      unfold removeAt
      rw [if_neg (by omega), show p - 1 + 1 + 1 = p + 1 by omega]
      rcases (show p = n ∨ p + 1 ≤ n by omega) with h | h
      · rw [hc.high (p + 1) (by omega)]; exact (hc.inner p hp (by omega)).2
      · exact hd p hp h
    rw [← hins] at hc hgate
    exact gate_insert s hrc hc hlz hzr hw hgate

/-- The knot-free clamped sequence of order `m` on `[lo, hi]`. -/
noncomputable def knotFree (lo hi : ℝ) (m : ℕ) (k : ℕ) : ℝ := if k < m then lo else hi

theorem eq_knotFree {u : ℕ → ℝ} {m : ℕ} {lo hi : ℝ} (hc : ClampedKnots u m m lo hi) :
    u = knotFree lo hi m := by
  funext k
  unfold knotFree
  split_ifs with h
  · exact hc.low k h
  · exact hc.high k (not_lt.1 h)

/-- **S95d.** If any clamped configuration with distinct interior knots passes the gate, the
knot-free one does. -/
theorem gate_knotFree {ι : Type*} (s : Finset ι) {m : ℕ} {lo hi : ℝ} {x w : ι → ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) {c : ℝ} :
    ∀ (k : ℕ) (u : ℕ → ℝ) (n : ℕ), n = m + k → ClampedKnots u m n lo hi →
      DistinctInterior u m (n - 1) → Gate s u m n x w c → Gate s (knotFree lo hi m) m m x w c := by
  intro k
  induction k with
  | zero =>
    intro u n hn hc _ hg
    subst hn
    rwa [← eq_knotFree hc]
  | succ k ih =>
    intro u n hn hc hd hg
    subst hn
    have hc' : ClampedKnots u m (m + k + 1) lo hi := hc
    have hd' : DistinctInterior u m (m + k) := by
      simpa [show m + (k + 1) - 1 = m + k by omega] using hd
    obtain ⟨hrc, hrd, hrg⟩ := gate_removeAt s hc' hd' (p := m + k) (by omega) le_rfl hw hg
    exact ih _ (m + k) rfl hrc hrd hrg

/-! ### The witnesses -/

/-- The knots `0, 0, 1, 2, 2`: the clamped linear basis on `[0, 2]` with the interior knot `1`. -/
noncomputable def linearWithKnot : ℕ → ℝ := insertKnot (knotFree 0 2 2) 1 1

/-- **S95's witnesses.** At the one data point `½` with weight 1, the order-2 configuration with
the interior knot `1` has a member of mass `0`, while the knot-free one has every mass at least
`1/4`: removing the knot strictly raises the smallest mass, and at the level `1/8` the gate refuses
the configuration and admits its sub-configuration. -/
theorem gate_witness :
    clamped linearWithKnot 2 3 2 (1 / 2) = 0 ∧
      (∀ j < 2, (1 : ℝ) / 4 ≤ clamped (knotFree 0 2 2) 2 2 j (1 / 2)) ∧
      ¬ Gate {()} linearWithKnot 2 3 (fun _ => 1 / 2) (fun _ => 1) (1 / 8) ∧
      Gate {()} (knotFree 0 2 2) 2 2 (fun _ => 1 / 2) (fun _ => 1) (1 / 8) := by
  have hA : clamped linearWithKnot 2 3 2 (1 / 2) = 0 := by
    simp [clamped, linearWithKnot, insertKnot, knotFree, bspline, bweight]
    norm_num
  have hB : ∀ j < 2, (1 : ℝ) / 4 ≤ clamped (knotFree 0 2 2) 2 2 j (1 / 2) := by
    intro j hj
    interval_cases j <;> simp [clamped, knotFree, bspline, bweight] <;> norm_num
  refine ⟨hA, hB, fun h => ?_, fun j hj => ?_⟩
  · have := h 2 (by norm_num)
    simp only [Finset.sum_singleton, one_mul] at this
    rw [hA] at this
    norm_num at this
  · simp only [Finset.sum_singleton, one_mul]
    linarith [hB j hj]

end Spline
