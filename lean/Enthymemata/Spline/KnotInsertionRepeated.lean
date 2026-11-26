import Enthymemata.Spline.KnotInsertion

/-!
# Knot insertion at an existing knot (S113)

Statement S113 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, Schumaker's
Theorem S.2 in full. S95a inserts `z` strictly between `t_ℓ` and `t_{ℓ+1}`. Here
`t_ℓ ≤ z < t_{ℓ+1}`, so `z` may equal `t_ℓ`, raising its multiplicity. The second weight
identity holds as it is. The first fails as an identity of functions when `t_k = z` and
`k + m = ℓ + 1`, but there the inserted sequence's B-spline `N̂_{k,m}` has the empty support
`[z, z)`, so the identity holds multiplied by it, which is all the induction uses.

* `insertKnot_mono`, `boehm_eq_one_le`, `boehm_eq_mid_le`, `boehm_A_le`, `boehm_C_le`,
  `knot_insertion_one_le`, `knot_insertion_le` (S113, the identity).
* `boehm_anti_le`, `boehm_sum_ge_le`, `clamped_insertion_le`, `gate_insert_le`.
* `gate_removeAt_le`: removing the last copy of an interior knot keeps the gate, at any
  multiplicity, with no `DistinctInterior`. `gate_knotFree_le`: so the knot-free configuration
  passes whenever any clamped configuration does.
* `repeated_witness`: a double knot inserted into `linearWithKnot`.
-/

open Set Polynomial

namespace Spline

variable {t : ℕ → ℝ} {ℓ : ℕ} {z : ℝ}

/-- The inserted sequence is monotone when `t_ℓ ≤ z ≤ t_{ℓ+1}`. -/
theorem insertKnot_mono (ht : Monotone t) (hlz : t ℓ ≤ z) (hzr : z ≤ t (ℓ + 1)) :
    Monotone (insertKnot t ℓ z) := by
  refine monotone_nat_of_le_succ fun k => ?_
  rcases lt_trichotomy k ℓ with h | rfl | h
  · rw [insertKnot_of_le h.le, insertKnot_of_le h]; exact ht (Nat.le_succ k)
  · rw [insertKnot_of_le le_rfl, insertKnot_succ]; exact hlz
  · rcases (show k = ℓ + 1 ∨ ℓ + 2 ≤ k by omega) with h2 | h2
    · subst h2
      rw [insertKnot_succ, insertKnot_of_ge le_rfl, show ℓ + 2 - 1 = ℓ + 1 by omega]
      exact hzr
    · rw [insertKnot_of_ge h2, insertKnot_of_ge (by omega)]
      exact ht (by omega)

section Weights

variable (ht : Monotone t) (hlz : t ℓ ≤ z) (hzr : z < t (ℓ + 1))
include ht hlz hzr

omit hzr in
theorem boehm_eq_one_le {m j : ℕ} (h : j + m - 1 ≤ ℓ) : boehm t m z j = 1 :=
  if_pos ((ht h).trans hlz)

/-- Between, the weight is `(z − t_j)/(t_{j+m−1} − t_j)`, also when `t_j = z`, where both are
zero. -/
theorem boehm_eq_mid_le {m j : ℕ} (h1 : j ≤ ℓ) (h2 : ℓ + 1 ≤ j + m - 1) :
    boehm t m z j = (z - t j) / (t (j + m - 1) - t j) := by
  unfold boehm
  rw [if_neg (not_le.2 (hzr.trans_le (ht h2)))]
  split_ifs with h
  · rw [le_antisymm ((ht h1).trans hlz) h, sub_self, zero_div]
  · rfl

/-- **The first weight identity, multiplied by the inserted B-spline.** -/
theorem boehm_A_le {m : ℕ} (hm : 1 ≤ m) (k : ℕ) (x : ℝ) :
    bweight t k m x * boehm t m z k * bspline (insertKnot t ℓ z) m k x =
      boehm t (m + 1) z k * bweight (insertKnot t ℓ z) k m x *
        bspline (insertKnot t ℓ z) m k x := by
  rcases le_or_gt (k + m) ℓ with h | h
  · have e1 : insertKnot t ℓ z k = t k := insertKnot_of_le (by omega)
    have e2 : insertKnot t ℓ z (k + m) = t (k + m) := insertKnot_of_le h
    rw [boehm_eq_one_le ht hlz (by omega), boehm_eq_one_le ht hlz (by omega)]
    unfold bweight
    rw [e1, e2]
    ring
  rcases le_or_gt (ℓ + 1) k with h2 | h2
  · rw [boehm_eq_zero ht hzr hm h2, boehm_eq_zero ht hzr (by omega) h2]
    ring
  have hkz : t k ≤ z := (ht (by omega : k ≤ ℓ)).trans hlz
  have e1 : insertKnot t ℓ z k = t k := insertKnot_of_le (by omega)
  rcases hkz.lt_or_eq with hk | hk
  · rcases (show k + m = ℓ + 1 ∨ ℓ + 2 ≤ k + m by omega) with h3 | h3
    · have hT : z < t (k + m) := by rw [h3]; exact hzr
      have e2 : insertKnot t ℓ z (k + m) = z := by rw [h3]; exact insertKnot_succ
      have d1 : t (k + m) - t k ≠ 0 := (sub_pos.2 (hk.trans hT)).ne'
      have d2 : z - t k ≠ 0 := (sub_pos.2 hk).ne'
      rw [boehm_eq_one_le ht hlz (by omega), boehm_eq_mid_le ht hlz hzr (by omega) (by omega),
        show k + (m + 1) - 1 = k + m by omega, bweight_of_ne x d1,
        bweight_of_ne (s := insertKnot t ℓ z) x (by rw [e1, e2]; exact d2), e1, e2]
      field_simp
    · have hT : z < t (k + m - 1) := hzr.trans_le (ht (by omega))
      have hT' : t (k + m - 1) ≤ t (k + m) := ht (by omega)
      have e2 : insertKnot t ℓ z (k + m) = t (k + m - 1) := insertKnot_of_ge h3
      have d1 : t (k + m) - t k ≠ 0 := (sub_pos.2 (hk.trans (hT.trans_le hT'))).ne'
      have d2 : t (k + m - 1) - t k ≠ 0 := (sub_pos.2 (hk.trans hT)).ne'
      rw [boehm_eq_mid_le ht hlz hzr (by omega) (by omega),
        boehm_eq_mid_le ht hlz hzr (by omega) (by omega),
        show k + (m + 1) - 1 = k + m by omega, bweight_of_ne x d1,
        bweight_of_ne (s := insertKnot t ℓ z) x (by rw [e1, e2]; exact d2), e1, e2]
      field_simp
  · -- `t_k = z`: the weights at `k` vanish, or `N̂_{k,m}` has empty support
    rcases (show k + m = ℓ + 1 ∨ ℓ + 2 ≤ k + m by omega) with h3 | h3
    · have e2 : insertKnot t ℓ z (k + m) = z := by rw [h3]; exact insertKnot_succ
      have hN : bspline (insertKnot t ℓ z) m k x = 0 :=
        bspline_eq_zero_of_not_mem (insertKnot_mono ht hlz hzr.le) fun hx => by
          rw [e1, e2, hk] at hx
          exact absurd (hx.1.trans_lt hx.2) (lt_irrefl _)
      rw [hN]
      ring
    · rw [boehm_eq_mid_le ht hlz hzr (by omega) (by omega),
        boehm_eq_mid_le ht hlz hzr (by omega) (by omega), hk, sub_self, zero_div, zero_div]
      ring

/-- **The second weight identity**, unchanged at an existing knot. -/
theorem boehm_C_le {m : ℕ} (hm : 1 ≤ m) (k : ℕ) (x : ℝ) :
    (1 - bweight t k m x) * (1 - boehm t m z (k + 1)) =
      (1 - boehm t (m + 1) z k) * (1 - bweight (insertKnot t ℓ z) (k + 1) m x) := by
  rcases le_or_gt (k + m) ℓ with h | h
  · rw [boehm_eq_one_le ht hlz (by omega), boehm_eq_one_le ht hlz (by omega)]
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
    have d1 : t (k + m) - t k ≠ 0 := (sub_pos.2 (hlz.trans_lt hT)).ne'
    have d2 : t (k + m) - z ≠ 0 := (sub_pos.2 hT).ne'
    rw [boehm_eq_zero ht hzr hm le_rfl, boehm_eq_mid_le ht hlz hzr le_rfl (by omega),
      show k + (m + 1) - 1 = k + m by omega, bweight_of_ne x d1,
      bweight_of_ne (s := insertKnot t k z) x (by rw [e1, e2]; exact d2), e1, e2]
    field_simp
    ring
  · have hk1 : t (k + 1) ≤ z := (ht h3).trans hlz
    have hk : t k ≤ t (k + 1) := ht (by omega)
    have e1 : insertKnot t ℓ z (k + 1) = t (k + 1) := insertKnot_of_le h3
    have d1 : t (k + m) - t k ≠ 0 := (sub_pos.2 ((hk.trans hk1).trans_lt hT)).ne'
    have d2 : t (k + m) - t (k + 1) ≠ 0 := (sub_pos.2 (hk1.trans_lt hT)).ne'
    rw [boehm_eq_mid_le ht hlz hzr h3 (by omega), boehm_eq_mid_le ht hlz hzr (by omega) (by omega),
      show k + 1 + m - 1 = k + m by omega, show k + (m + 1) - 1 = k + m by omega,
      bweight_of_ne x d1,
      bweight_of_ne (s := insertKnot t ℓ z) x (by rw [e1, e2]; exact d2), e1, e2]
    field_simp
    ring

/-- The base case, order 1, at an existing knot. -/
theorem knot_insertion_one_le (j : ℕ) (x : ℝ) :
    bspline t 1 j x = boehm t 1 z j * bspline (insertKnot t ℓ z) 1 j x +
      (1 - boehm t 1 z (j + 1)) * bspline (insertKnot t ℓ z) 1 (j + 1) x := by
  simp only [bspline_one]
  rcases lt_trichotomy j ℓ with h | rfl | h
  · rw [boehm_eq_one_le ht hlz (by omega), boehm_eq_one_le ht hlz (by omega),
      insertKnot_of_le h.le, insertKnot_of_le (by omega)]
    ring
  · rw [boehm_eq_one_le ht hlz (by omega), boehm_eq_zero ht hzr le_rfl le_rfl,
      insertKnot_of_le le_rfl, insertKnot_succ, insertKnot_of_ge le_rfl,
      show j + 1 + 1 - 1 = j + 1 by omega]
    by_cases h1 : t j ≤ x ∧ x < t (j + 1)
    · rw [if_pos h1]
      by_cases h2 : x < z
      · rw [if_pos ⟨h1.1, h2⟩, if_neg fun h => absurd h.1 (not_le.2 h2)]; ring
      · rw [if_neg fun h => h2 h.2, if_pos ⟨not_lt.1 h2, h1.2⟩]; ring
    · rw [if_neg h1, if_neg fun h => h1 ⟨h.1, h.2.trans hzr⟩,
        if_neg fun h => h1 ⟨hlz.trans h.1, h.2⟩]
      ring
  · have e1 : insertKnot t ℓ z (j + 1) = t j := by
      rw [insertKnot_of_ge (show ℓ + 2 ≤ j + 1 by omega), Nat.add_sub_cancel]
    have e2 : insertKnot t ℓ z (j + 1 + 1) = t (j + 1) := by
      rw [insertKnot_of_ge (show ℓ + 2 ≤ j + 1 + 1 by omega), Nat.add_sub_cancel]
    rw [boehm_eq_zero ht hzr le_rfl h, boehm_eq_zero ht hzr le_rfl (by omega), e1, e2]
    ring

/-- **S113** (Schumaker's Theorem S.2 in full). With `t_ℓ ≤ z < t_{ℓ+1}`, so `z` may be an existing
knot, at every order `m ≥ 1`: `N_j = α_j·N̂_j + (1 − α_{j+1})·N̂_{j+1}`. -/
theorem knot_insertion_le (m : ℕ) (hm : 1 ≤ m) (j : ℕ) (x : ℝ) :
    bspline t m j x = boehm t m z j * bspline (insertKnot t ℓ z) m j x +
      (1 - boehm t m z (j + 1)) * bspline (insertKnot t ℓ z) m (j + 1) x := by
  induction m, hm using Nat.le_induction generalizing j with
  | base => exact knot_insertion_one_le ht hlz hzr j x
  | succ m hm ih =>
    obtain ⟨m', rfl⟩ : ∃ m', m = m' + 1 := ⟨m - 1, by omega⟩
    rw [show m' + 1 + 1 = m' + 2 from rfl, bspline_succ_succ, bspline_succ_succ,
      bspline_succ_succ]
    have hA0 := boehm_A_le ht hlz hzr hm j x
    have hA1 := boehm_A_le ht hlz hzr hm (j + 1) x
    have hC0 := boehm_C_le ht hlz hzr hm j x
    have hC1 := boehm_C_le ht hlz hzr hm (j + 1) x
    have hj := ih j
    have hj1 := ih (j + 1)
    linear_combination bweight t j (m' + 1) x * hj +
      (1 - bweight t (j + 1) (m' + 1) x) * hj1 + hA0 - hA1 -
      bspline (insertKnot t ℓ z) (m' + 1) (j + 1) x * hC0 +
      bspline (insertKnot t ℓ z) (m' + 1) (j + 1 + 1) x * hC1

/-- **S95b at an existing knot.** The weights are nonincreasing in `j`. -/
theorem boehm_anti_le {m : ℕ} (hm : 1 ≤ m) (j : ℕ) : boehm t m z (j + 1) ≤ boehm t m z j := by
  rcases le_or_gt ℓ j with h | h
  · rw [boehm_eq_zero ht hzr hm (by omega)]
    exact (boehm_mem_Icc m j).1
  rcases le_or_gt (j + m - 1) ℓ with h2 | h2
  · rw [boehm_eq_one_le ht hlz h2]
    exact (boehm_mem_Icc m (j + 1)).2
  rw [boehm_eq_mid_le ht hlz hzr (by omega) (by omega), boehm_eq_mid_le ht hlz hzr h.le (by omega),
    show j + 1 + m - 1 = j + m by omega]
  have ha : t j ≤ t (j + 1) := ht (by omega)
  have ha' : t (j + 1) ≤ z := (ht (by omega : j + 1 ≤ ℓ)).trans hlz
  have hb : z < t (j + m - 1) := hzr.trans_le (ht (by omega))
  have hb' : t (j + m - 1) ≤ t (j + m) := ht (by omega)
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith [mul_nonneg (sub_nonneg.2 hb') (sub_nonneg.2 (ha.trans ha')),
    mul_nonneg (sub_nonneg.2 ha) (sub_nonneg.2 hb.le)]

theorem boehm_sum_ge_le {m : ℕ} (hm : 1 ≤ m) (j : ℕ) :
    1 ≤ boehm t m z j + (1 - boehm t m z (j + 1)) := by
  linarith [boehm_anti_le ht hlz hzr hm j]

end Weights

/-- **S95d on the clamped basis, at an existing knot.** -/
theorem clamped_insertion_le {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi)
    (hc' : ClampedKnots (insertKnot t ℓ z) m (n + 1) lo hi) (hlz : t ℓ ≤ z)
    (hzr : z < t (ℓ + 1)) (j : ℕ) (y : ℝ) :
    clamped t m n j y = boehm t m z j * clamped (insertKnot t ℓ z) m (n + 1) j y +
      (1 - boehm t m z (j + 1)) * clamped (insertKnot t ℓ z) m (n + 1) (j + 1) y := by
  have hm := hc.order_pos
  have hmn := hc.order_le
  have hn : t n = hi := hc.high n le_rfl
  have hn' : insertKnot t ℓ z (n + 1) = hi := hc'.high (n + 1) le_rfl
  have hins := knot_insertion_le hc.mono hlz hzr m hm
  by_cases hyh : y = hi
  · have hlast' := last_lt_hi hc'
    have hge : t (n - 1) ≤ insertKnot t ℓ z (n + 1 - 1) := by
      rw [show n + 1 - 1 = n by omega]
      rcases le_or_gt n ℓ with h | h
      · rw [insertKnot_of_le h]; exact hc.mono (by omega)
      rcases (show n = ℓ + 1 ∨ ℓ + 2 ≤ n by omega) with h2 | h2
      · rw [h2, insertKnot_succ, show ℓ + 1 - 1 = ℓ by omega]; exact hlz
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

/-- **S95d, one removal, at an existing knot.** -/
theorem gate_insert_le {ι : Type*} (s : Finset ι) {m n : ℕ} {lo hi : ℝ}
    (hc : ClampedKnots t m n lo hi) (hc' : ClampedKnots (insertKnot t ℓ z) m (n + 1) lo hi)
    (hlz : t ℓ ≤ z) (hzr : z < t (ℓ + 1)) {x w : ι → ℝ} (hw : ∀ i ∈ s, 0 ≤ w i) {c : ℝ}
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
    (boehm_sum_ge_le hc.mono hlz hzr hm j) (hnn j) (hnn (j + 1))
    fun i _ => clamped_insertion_le hc hc' hlz hzr j (x i)

/-- **S113, lowering a multiplicity.** Removing the interior knot at index `p` of a clamped
configuration keeps it clamped and keeps the gate, whenever `u_p < u_{p+1}`: the last copy of a
repeated knot, or any knot of multiplicity one. No `DistinctInterior` is asked. -/
theorem gate_removeAt_le {ι : Type*} (s : Finset ι) {u : ℕ → ℝ} {m n : ℕ} {lo hi : ℝ}
    (hc : ClampedKnots u m (n + 1) lo hi) {p : ℕ} (hp : m ≤ p) (hpn : p ≤ n)
    (hpr : u p < u (p + 1)) {x w : ι → ℝ} (hw : ∀ i ∈ s, 0 ≤ w i) {c : ℝ}
    (hgate : Gate s u m (n + 1) x w c) :
    ClampedKnots (removeAt u p) m n lo hi ∧ Gate s (removeAt u p) m n x w c := by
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
  refine ⟨hrc, ?_⟩
  have hins := insertKnot_removeAt u (show 1 ≤ p by omega)
  have hlz : removeAt u p (p - 1) ≤ u p := by
    unfold removeAt
    rw [if_pos (by omega)]
    exact hc.mono (by omega)
  have hzr : u p < removeAt u p (p - 1 + 1) := by
    unfold removeAt
    rw [if_neg (by omega), show p - 1 + 1 + 1 = p + 1 by omega]
    exact hpr
  rw [← hins] at hc hgate
  exact gate_insert_le s hrc hc hlz hzr hw hgate

/-- **S95d at every multiplicity.** If any clamped configuration passes the gate, the knot-free
one does: remove the last interior knot, which lies below `hi`, until none is left. -/
theorem gate_knotFree_le {ι : Type*} (s : Finset ι) {m : ℕ} {lo hi : ℝ} {x w : ι → ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) {c : ℝ} :
    ∀ (k : ℕ) (u : ℕ → ℝ) (n : ℕ), n = m + k → ClampedKnots u m n lo hi →
      Gate s u m n x w c → Gate s (knotFree lo hi m) m m x w c := by
  intro k
  induction k with
  | zero =>
    intro u n hn hc hg
    subst hn
    rwa [← eq_knotFree hc]
  | succ k ih =>
    intro u n hn hc hg
    subst hn
    have hc' : ClampedKnots u m (m + k + 1) lo hi := hc
    have hpr : u (m + k) < u (m + k + 1) := by
      rw [hc'.high (m + k + 1) le_rfl]
      exact (hc'.inner (m + k) (by omega) (by omega)).2
    obtain ⟨hrc, hrg⟩ := gate_removeAt_le s hc' (p := m + k) (by omega) le_rfl hpr hw hg
    exact ih _ (m + k) rfl hrc hrg

/-! ### The witness -/

/-- The knots `0, 0, 1, 1, 2, 2`: `linearWithKnot` with its interior knot doubled. -/
noncomputable def doubleKnot : ℕ → ℝ := insertKnot linearWithKnot 2 1

/-- **S113's witness.** `1` is already the knot at index `2` of `linearWithKnot`, the hypotheses
`t_ℓ ≤ z < t_{ℓ+1}` hold with equality on the left, and the doubled sequence is clamped of order
`2` on `[0, 2]` with its last copy of `1` below `hi`, so S113's identity and `gate_removeAt_le`
apply. -/
theorem repeated_witness :
    Monotone linearWithKnot ∧ linearWithKnot 2 = 1 ∧ (1 : ℝ) < linearWithKnot 3 ∧
      ClampedKnots doubleKnot 2 4 0 2 ∧ doubleKnot 2 = doubleKnot 3 ∧
      doubleKnot 3 < doubleKnot 4 := by
  have hv : ∀ k, linearWithKnot k = if k < 2 then 0 else if k = 2 then 1 else 2 := fun k => by
    unfold linearWithKnot insertKnot knotFree
    split_ifs <;> first | rfl | omega
  have hd : ∀ k, doubleKnot k = if k < 2 then 0 else if k < 4 then 1 else 2 := fun k => by
    unfold doubleKnot insertKnot
    rw [hv k, hv (k - 1)]
    split_ifs <;> first | rfl | omega
  have hmono : Monotone doubleKnot := monotone_nat_of_le_succ fun k => by
    rw [hd, hd]
    split_ifs <;> first | omega | norm_num
  refine ⟨monotone_nat_of_le_succ fun k => ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [hv, hv]
    split_ifs <;> first | omega | norm_num
  · rw [hv]; norm_num
  · rw [hv]; norm_num
  · exact ⟨hmono, by norm_num, by norm_num, by norm_num, fun k hk => by rw [hd, if_pos hk],
      fun k hk => by rw [hd, if_neg (by omega), if_neg (by omega)],
      fun k h1 h2 => by rw [hd, if_neg (by omega), if_pos h2]; norm_num⟩
  · rw [hd, hd]; norm_num
  · rw [hd, hd]; norm_num

end Spline
