import Enthymemata.Spline.RepeatedKnots

/-!
# Theorem 4.61 at interior knots of full multiplicity (S133)

Statement S133 of `issues/lean/open-remainder-statements-brief.md`, S124b's remainder. At an
interior knot `ξ = t_j = ⋯ = t_{j+m−1}` of full multiplicity the basis splits. The B-splines of
index below `j` vanish from `ξ` on, those from `j` on vanish before `ξ`, and each side is the
clamped family of its own knots. With the sites in their supports the collocation matrix is block
triangular, so its determinant is the product of the two sides'.

* `bspline_left_vanish`, `bspline_right_vanish` (a): the two sides vanish across `ξ`.
* `bspline_shift_congr` (b): a B-spline depends on its own `m + 1` knots only, at any shift.
  `clampedKnots_left`, `clampedKnots_right`, `bspline_left_eq`, `bspline_right_eq`,
  `clamped_right_eq`: each side is the clamped family on `[lo, ξ]` or `[ξ, hi]`.
* `det_split_of_lower_zero`, `collocation_det_split`, `clamped_det_split` (c): the collocation
  determinant is the product of the two sides'.
* `h461_clamped_full`, `fullRank_iff_greedy_clamped_full` (d), and with a site at `hi`,
  `h461_clampedBasis_full`, `fullRank_iff_greedy_clampedLR_full`: no bound on the interior
  multiplicities.
* `schoenberg_whitney_nonsingular_full`, `schoenberg_whitney_nonsingular_full_hi`: the cubic basis
  with `½` of multiplicity four, a site at `½`, and in the second a site at `1`.
-/

open Finset

namespace Spline

/-- **S133 (b), locality.** A B-spline depends on its own knots only: if `v` is `u` shifted by `j`
on `v_i, …, v_{i+m}`, the B-splines agree. -/
theorem bspline_shift_congr {u v : ℕ → ℝ} (j : ℕ) :
    ∀ m i x, (∀ k, i ≤ k → k ≤ i + m → v k = u (k + j)) →
      bspline v m i x = bspline u m (i + j) x
  | 0, _, _, _ => rfl
  | 1, i, x, h => by
    rw [bspline_one, bspline_one, h i le_rfl (by omega), h (i + 1) (by omega) le_rfl,
      show i + 1 + j = i + j + 1 by omega]
  | m + 2, i, x, h => by
    have hw : ∀ i', i ≤ i' → i' + (m + 1) ≤ i + (m + 2) →
        bweight v i' (m + 1) x = bweight u (i' + j) (m + 1) x := fun i' h1 h2 => by
      unfold bweight
      rw [h i' h1 (by omega), h (i' + (m + 1)) (by omega) h2,
        show i' + (m + 1) + j = i' + j + (m + 1) by omega]
    rw [bspline_succ_succ (t := v), bspline_succ_succ (t := u), hw i le_rfl (by omega),
      hw (i + 1) (by omega) (by omega),
      bspline_shift_congr j (m + 1) i x (fun k h1 h2 => h k h1 (by omega)),
      bspline_shift_congr j (m + 1) (i + 1) x (fun k h1 h2 => h k (by omega) (by omega)),
      show i + 1 + j = i + j + 1 by omega]

variable {t : ℕ → ℝ} {m n : ℕ} {lo hi : ℝ}

/-! ### (a) and (b): the basis splits, each side a clamped family -/

/-- **S133 (a), the left side.** At a knot `t_j = t_{j+m−1}`, a B-spline of index below `j` vanishes
from `t_j` on. -/
theorem bspline_left_vanish (ht : Monotone t) {j k : ℕ} (hk : k < j)
    (hξ : t j = t (j + m - 1)) {x : ℝ} (hx : t j ≤ x) : bspline t m k x = 0 :=
  bspline_eq_zero_of_not_mem ht fun h => by
    have : t (k + m) ≤ t (j + m - 1) := ht (by omega)
    linarith [h.2]

/-- **S133 (a), the right side.** A B-spline of index from `j` on vanishes before `t_j`. -/
theorem bspline_right_vanish (ht : Monotone t) {j k : ℕ} (hk : j ≤ k) {x : ℝ} (hx : x < t j) :
    bspline t m k x = 0 :=
  bspline_eq_zero_of_not_mem ht fun h => by
    have : t j ≤ t k := ht hk
    linarith [h.1]

/-- **S133 (b), the left knots.** At an interior knot `ξ = t_j = t_{j+m−1}` with `t_{j−1} < ξ`, the
knots held at `ξ` after `t_{j+m−1}` are clamped on `[lo, ξ]` with `j` functions. -/
theorem clampedKnots_left (hc : ClampedKnots t m n lo hi) {j : ℕ} (hjm : m ≤ j) (hjn : j + m ≤ n)
    (hξ : t j = t (j + m - 1)) (hgap : t (j - 1) < t (j + m - 1)) :
    ClampedKnots (fun k => t (min k (j + m - 1))) m j lo (t j) where
  mono a b hab := hc.mono (min_le_min hab le_rfl)
  order_pos := hc.order_pos
  order_le := hjm
  lo_lt_hi := (hc.inner j hjm (by have := hc.order_pos; omega)).1
  low k hk := by
    show t (min k (j + m - 1)) = lo
    rw [min_eq_left (by omega)]
    exact hc.low k hk
  high k hk := by
    show t (min k (j + m - 1)) = t j
    have h1 : t (min k (j + m - 1)) ≤ t (j + m - 1) := hc.mono (min_le_right _ _)
    have h2 : t j ≤ t (min k (j + m - 1)) :=
      hc.mono (le_min hk (by have := hc.order_pos; omega))
    linarith
  inner k hk1 hk2 := by
    show lo < t (min k (j + m - 1)) ∧ t (min k (j + m - 1)) < t j
    rw [min_eq_left (by omega)]
    refine ⟨(hc.inner k hk1 (by omega)).1, ?_⟩
    have : t k ≤ t (j - 1) := hc.mono (by omega)
    linarith

/-- **S133 (b), the right knots.** At an interior knot `ξ = t_j = t_{j+m−1}` with `ξ < t_{j+m}`, the
knots from `t_j` on, shifted to start at `0`, are clamped on `[ξ, hi]` with `n − j` functions. -/
theorem clampedKnots_right (hc : ClampedKnots t m n lo hi) {j : ℕ} (hjm : m ≤ j)
    (hjn : j + m ≤ n) (hξ : t j = t (j + m - 1)) (hgap : t j < t (j + m)) :
    ClampedKnots (fun k => t (k + j)) m (n - j) (t j) hi where
  mono a b hab := hc.mono (by omega)
  order_pos := hc.order_pos
  order_le := by omega
  lo_lt_hi := (hc.inner j hjm (by have := hc.order_pos; omega)).2
  low k hk := by
    show t (k + j) = t j
    have h1 : t (k + j) ≤ t (j + m - 1) := hc.mono (by omega)
    have h2 : t j ≤ t (k + j) := hc.mono (by omega)
    linarith
  high k hk := hc.high _ (by omega)
  inner k hk1 hk2 :=
    ⟨lt_of_lt_of_le hgap (hc.mono (by omega)), (hc.inner _ (by omega) (by omega)).2⟩

/-- **S133 (b).** Below `j` the B-splines are those of the left knots. -/
theorem bspline_left_eq {j k : ℕ} (hk : k < j) (x : ℝ) :
    bspline (fun k => t (min k (j + m - 1))) m k x = bspline t m k x := by
  have h := bspline_shift_congr (u := t) (v := fun k => t (min k (j + m - 1))) 0 m k x
    fun k' _ h2 => by
      show t (min k' (j + m - 1)) = t (k' + 0)
      rw [min_eq_left (by omega), add_zero]
  rwa [add_zero] at h

/-- **S133 (b).** From `j` on the B-splines are those of the right knots. -/
theorem bspline_right_eq (j k : ℕ) (x : ℝ) :
    bspline (fun k => t (k + j)) m k x = bspline t m (k + j) x :=
  bspline_shift_congr j m k x fun _ _ _ => rfl

/-- **S133 (b), the clamped basis.** From `j` on the clamped functions are those of the right
knots, at `hi` too. -/
theorem clamped_right_eq (hc : ClampedKnots t m n lo hi) {j : ℕ}
    (hcR : ClampedKnots (fun k => t (k + j)) m (n - j) (t j) hi) (hj : j ≤ n) {k : ℕ}
    (hk : k < n - j) (x : ℝ) :
    clamped (fun k => t (k + j)) m (n - j) k x = clamped t m n (k + j) x := by
  by_cases hx : x = hi
  · rw [hx, clamped_at_hi' hcR hk, clamped_at_hi' hc (by omega)]
    split_ifs with h1 h2 h2 <;> first | rfl | (exfalso; omega)
  · have h1 : x ≠ t n := by rw [hc.high n le_rfl]; exact hx
    have h2 : x ≠ t (n - j + j) := by rw [Nat.sub_add_cancel hj]; exact h1
    rw [clamped, if_neg h2, clamped, if_neg h1]
    exact bspline_right_eq j k x

/-! ### (c): the collocation matrix is block triangular -/

/-- **S133 (c), the block form.** If the functions of index below `j` vanish at the sites from `j`
on, the collocation determinant is the product of the two diagonal blocks'. -/
theorem det_split_of_lower_zero {n j : ℕ} (hj : j ≤ n) (φ : ℕ → ℝ → ℝ) (s : Fin n → ℝ)
    (h0 : ∀ i k : Fin n, j ≤ (i : ℕ) → (k : ℕ) < j → φ k (s i) = 0) :
    (Matrix.of fun i k : Fin n => φ k (s i)).det =
      (Matrix.of fun i k : Fin j => φ k (s (Fin.castLE hj i))).det *
        (Matrix.of fun i k : Fin (n - j) =>
          φ (j + k) (s ⟨j + i, by have := i.isLt; omega⟩)).det := by
  set e : Fin j ⊕ Fin (n - j) ≃ Fin n :=
    finSumFinEquiv.trans (finCongr (Nat.add_sub_cancel' hj)) with he
  have hl : ∀ i : Fin j, e (Sum.inl i) = Fin.castLE hj i := fun i => Fin.ext (by simp [he])
  have hr : ∀ i : Fin (n - j), e (Sum.inr i) = ⟨j + i, by have := i.isLt; omega⟩ := fun i =>
    Fin.ext (by simp [he])
  rw [← Matrix.det_submatrix_equiv_self e, ← Matrix.fromBlocks_toBlocks (Matrix.submatrix _ e e)]
  have h21 : (Matrix.submatrix (Matrix.of fun i k : Fin n => φ k (s i)) e e).toBlocks₂₁ = 0 := by
    ext i k
    simp only [Matrix.toBlocks₂₁, Matrix.submatrix_apply, Matrix.of_apply, Matrix.zero_apply, hl,
      hr]
    exact h0 _ _ (by simp) (by simp)
  rw [h21, Matrix.det_fromBlocks_zero₂₁]
  congr 2

/-- **S133 (c).** At an interior knot `ξ = t_j = t_{j+m−1}`, sites each in its support give a
collocation determinant that is the product of the two sides': the left knots' B-splines at the
first `j` sites, and the right knots' at the others. -/
theorem collocation_det_split (hc : ClampedKnots t m n lo hi) {j : ℕ} (hjn : j + m ≤ n)
    (hξ : t j = t (j + m - 1)) (s : Fin n → ℝ)
    (hsite : ∀ k, InSupport (fun j : Fin n => t j = t (j + m - 1)) (fun j => t j)
      (fun j => t (j + m)) k (s k)) :
    (Matrix.of fun i k : Fin n => bspline t m k (s i)).det =
      (Matrix.of fun i k : Fin j =>
        bspline (fun k => t (min k (j + m - 1))) m k (s (Fin.castLE (by omega) i))).det *
      (Matrix.of fun i k : Fin (n - j) =>
        bspline (fun k => t (k + j)) m k (s ⟨j + i, by have := i.isLt; omega⟩)).det := by
  have hj : j ≤ n := by omega
  have h0 : ∀ i k : Fin n, j ≤ (i : ℕ) → (k : ℕ) < j → bspline t m k (s i) = 0 :=
    fun i k hi hk => by
      refine bspline_left_vanish hc.mono hk hξ ?_
      obtain ⟨h1, -⟩ := hsite i
      exact (hc.mono hi).trans (h1.elim le_of_lt fun h => h.2.le)
  rw [det_split_of_lower_zero hj (bspline t m) s h0]
  congr 2 <;> ext i k <;> simp only [Matrix.of_apply]
  · exact (bspline_left_eq k.isLt _).symm
  · rw [bspline_right_eq, show j + (k : ℕ) = k + j from Nat.add_comm _ _]

/-- **S133 (c), the clamped basis.** As `collocation_det_split`, with the last support closed at
`hi`: the left side is the left knots' B-splines, the right side the right knots' clamped basis. -/
theorem clamped_det_split (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m) {j : ℕ} (hjm : m ≤ j)
    (hjn : j + m ≤ n) (hξ : t j = t (j + m - 1)) (s : Fin n → ℝ)
    (hsite : ∀ k, InSupportLR (fun j : Fin n => t j = t (j + m - 1))
      (fun j : Fin n => (j : ℕ) = n - 1) (fun j => t j) (fun j => t (j + m)) k (s k)) :
    (Matrix.of fun i k : Fin n => clamped t m n k (s i)).det =
      (Matrix.of fun i k : Fin j =>
        bspline (fun k => t (min k (j + m - 1))) m k (s (Fin.castLE (by omega) i))).det *
      (Matrix.of fun i k : Fin (n - j) =>
        clamped (fun k => t (k + j)) m (n - j) k (s ⟨j + i, by have := i.isLt; omega⟩)).det := by
  have hj : j ≤ n := by omega
  have hthi : t n = hi := hc.high n le_rfl
  have hξhi : t j < hi := (hc.inner j hjm (by omega)).2
  have hgapR : t j < t (j + m) := by
    obtain ⟨h1, h2⟩ := hsite ⟨j, by omega⟩
    rcases h2 with h2 | ⟨h3, -⟩
    · exact lt_of_le_of_lt (h1.elim le_of_lt fun h => h.2.le) h2
    · exact absurd (show j = n - 1 from h3) (by omega)
  have hcR := clampedKnots_right hc hjm hjn hξ hgapR
  have h0 : ∀ i k : Fin n, j ≤ (i : ℕ) → (k : ℕ) < j → clamped t m n k (s i) = 0 :=
    fun i k hi hk => by
      by_cases hsi : s i = t n
      · rw [hsi, hthi, clamped_at_hi' hc k.isLt, if_neg (by omega)]
      · rw [clamped, if_neg hsi]
        refine bspline_left_vanish hc.mono hk hξ ?_
        obtain ⟨h1, -⟩ := hsite i
        exact (hc.mono hi).trans (h1.elim le_of_lt fun h => h.2.le)
  rw [det_split_of_lower_zero hj (clamped t m n) s h0]
  congr 2 <;> ext i k <;> simp only [Matrix.of_apply]
  · have hi := i.isLt
    obtain ⟨-, h2⟩ := hsite (Fin.castLE hj i)
    have hlt : s (Fin.castLE hj i) < t (i + m) := by
      rcases h2 with h2 | ⟨h3, -⟩
      · exact h2
      · exact absurd (show (i : ℕ) = n - 1 from h3) (by omega)
    have hne : s (Fin.castLE hj i) ≠ t n := by
      have : t ((i : ℕ) + m) ≤ t (j + m - 1) := hc.mono (by omega)
      rw [hthi]
      exact ne_of_lt (by linarith)
    rw [clamped, if_neg hne, bspline_left_eq k.isLt]
  · rw [clamped_right_eq hc hcR hj k.isLt, show j + (k : ℕ) = k + j from Nat.add_comm _ _]

/-! ### (d): Theorem 4.61 at every interior multiplicity -/

/-- **S133 (d), Theorem 4.61 on clamped knots.** On clamped knots of order `m ≥ 2`, strictly
increasing sites, each in its B-spline's support as `InSupport` has it, give a nonsingular
collocation matrix: `h461` with no bound on the interior multiplicities. -/
theorem h461_clamped_full (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m) (s : Fin n → ℝ)
    (hs : StrictMono s)
    (hsite : ∀ k, InSupport (fun j : Fin n => t j = t (j + m - 1)) (fun j => t j)
      (fun j => t (j + m)) k (s k)) :
    (Matrix.of fun i j : Fin n => bspline t m j (s i)).det ≠ 0 := by
  induction n using Nat.strong_induction_on generalizing t lo hi with
  | _ n ih =>
  by_cases hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)
  · exact h461_clamped_mult hc hm hmult s hs hsite
  push Not at hmult
  obtain ⟨j, hjm, hjn, hle⟩ := hmult
  have hξ : t j = t (j + m - 1) := le_antisymm (hc.mono (by omega)) hle
  have hnd : ∀ k, k < n → t k < t (k + m) := fun k hk => by
    obtain ⟨h1, h2⟩ := hsite ⟨k, hk⟩
    exact lt_of_le_of_lt (h1.elim le_of_lt fun h => h.2.le) h2
  have hgapL : t (j - 1) < t (j + m - 1) := by
    have := hnd (j - 1) (by omega)
    rwa [show j - 1 + m = j + m - 1 by omega] at this
  have hcL := clampedKnots_left hc hjm hjn hξ hgapL
  have hcR := clampedKnots_right hc hjm hjn hξ (hnd j (by omega))
  rw [collocation_det_split hc hjn hξ s hsite]
  refine mul_ne_zero (ih j (by omega) (t := fun k => t (min k (j + m - 1))) (lo := lo)
    (hi := t j) hcL _ ?_ ?_) (ih (n - j) (by omega) (t := fun k => t (k + j)) (lo := t j)
    (hi := hi) hcR _ ?_ ?_)
  · exact fun a b hab => hs hab
  · intro k
    have hk := k.isLt
    obtain ⟨h1, h2⟩ := hsite (Fin.castLE (by omega) k)
    simp only [Fin.val_castLE] at h1 h2
    have e1 : t (min (k : ℕ) (j + m - 1)) = t k := by rw [min_eq_left (by omega)]
    have e2 : t (min ((k : ℕ) + m - 1) (j + m - 1)) = t (k + m - 1) := by
      rw [min_eq_left (by omega)]
    have e3 : t (min ((k : ℕ) + m) (j + m - 1)) = t (k + m) := by rw [min_eq_left (by omega)]
    simp only [InSupport, e1, e2, e3]
    exact ⟨h1, h2⟩
  · exact fun a b hab => hs (Fin.mk_lt_mk.2 (Nat.add_lt_add_left hab j))
  · intro k
    have hk := k.isLt
    obtain ⟨h1, h2⟩ := hsite ⟨j + k, by omega⟩
    have e1 : t ((k : ℕ) + j) = t (j + k) := congrArg t (Nat.add_comm _ _)
    have e2 : t ((k : ℕ) + m - 1 + j) = t (j + k + m - 1) := congrArg t (by omega)
    have e3 : t ((k : ℕ) + m + j) = t (j + k + m) := congrArg t (by omega)
    simp only [InSupport, e1, e2, e3]
    exact ⟨h1, h2⟩

open Classical in
/-- **S133 (d), S124c on clamped knots.** A design of the B-splines on strictly increasing sites
has full column rank exactly when the greedy check succeeds, with no premise and no bound on the
interior multiplicities. -/
theorem fullRank_iff_greedy_clamped_full (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m) {N : ℕ}
    (x : Fin N → ℝ) (hx : StrictMono x) :
    (∀ c : Fin n → ℝ, (Matrix.of fun i (j : Fin n) => bspline t m j (x i)).mulVec c = 0 →
      c = 0) ↔
      ∀ k < n, (greedy (liftPred fun k i => InSupport (fun j : Fin n => t j = t (j + m - 1))
        (fun j => t j) (fun j => t (j + m)) k (x i)) N k).isSome := by
  classical
  refine fullRank_iff_greedy x hx (fun j y => bspline t m j y) _ _ _
    (fun a b hab => hc.mono hab) (fun a b hab => hc.mono (by have : (a : ℕ) ≤ b := hab; omega))
    (fun i μ hiμ hℓ hcl => ?_) (fun j y hy => ?_) (h461_clamped_full hc hm)
  · change t i = t μ at hℓ
    change t μ = t (μ + m - 1) at hcl
    have h1 : t (i + m - 1) ≤ t (μ + m - 1) := hc.mono (by have : (i : ℕ) ≤ μ := hiμ; omega)
    have h2 : t i ≤ t (i + m - 1) := hc.mono (by omega)
    linarith
  · obtain ⟨h1, h2⟩ := (bspline_nonneg_support hc.mono m j y).2 hy
    refine ⟨?_, h2⟩
    rcases lt_or_eq_of_le h1 with h | h
    · exact Or.inl h
    · refine Or.inr ⟨bspline_ne_zero_left hc.mono m hc.order_pos j ?_, h⟩
      rw [h]; exact hy

/-- **S133 (d), the clamped design with a site at `hi`.** Strictly increasing sites, each in its
support with the last support closed at `hi`, give a nonsingular clamped collocation matrix, with
no bound on the interior multiplicities. -/
theorem h461_clampedBasis_full (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m) (s : Fin n → ℝ)
    (hs : StrictMono s)
    (hsite : ∀ k, InSupportLR (fun j : Fin n => t j = t (j + m - 1))
      (fun j : Fin n => (j : ℕ) = n - 1) (fun j => t j) (fun j => t (j + m)) k (s k)) :
    (Matrix.of fun i j : Fin n => clamped t m n j (s i)).det ≠ 0 := by
  induction n using Nat.strong_induction_on generalizing t lo hi with
  | _ n ih =>
  by_cases hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)
  · exact h461_clampedBasis_mult hc hm hmult s hs hsite
  push Not at hmult
  obtain ⟨j, hjm, hjn, hle⟩ := hmult
  have hξ : t j = t (j + m - 1) := le_antisymm (hc.mono (by omega)) hle
  have hnd : ∀ k, k + 1 < n → t k < t (k + m) := fun k hk => by
    obtain ⟨h1, h2⟩ := hsite ⟨k, by omega⟩
    rcases h2 with h2 | ⟨h3, -⟩
    · exact lt_of_le_of_lt (h1.elim le_of_lt fun h => h.2.le) h2
    · exact absurd (show k = n - 1 from h3) (by omega)
  have hgapL : t (j - 1) < t (j + m - 1) := by
    have := hnd (j - 1) (by omega)
    rwa [show j - 1 + m = j + m - 1 by omega] at this
  have hcL := clampedKnots_left hc hjm hjn hξ hgapL
  have hcR := clampedKnots_right hc hjm hjn hξ (hnd j (by omega))
  rw [clamped_det_split hc hm hjm hjn hξ s hsite]
  refine mul_ne_zero (h461_clamped_full hcL hm _ ?_ ?_) (ih (n - j) (by omega)
    (t := fun k => t (k + j)) (lo := t j) (hi := hi) hcR _ ?_ ?_)
  · exact fun a b hab => hs hab
  · intro k
    have hk := k.isLt
    obtain ⟨h1, h2⟩ := hsite (Fin.castLE (by omega) k)
    simp only [Fin.val_castLE] at h1 h2
    have h2' : s (Fin.castLE (by omega) k) < t (k + m) := by
      rcases h2 with h2 | ⟨h3, -⟩
      · exact h2
      · exact absurd h3 (by omega)
    have e1 : t (min (k : ℕ) (j + m - 1)) = t k := by rw [min_eq_left (by omega)]
    have e2 : t (min ((k : ℕ) + m - 1) (j + m - 1)) = t (k + m - 1) := by
      rw [min_eq_left (by omega)]
    have e3 : t (min ((k : ℕ) + m) (j + m - 1)) = t (k + m) := by rw [min_eq_left (by omega)]
    simp only [InSupport, e1, e2, e3]
    exact ⟨h1, h2'⟩
  · exact fun a b hab => hs (Fin.mk_lt_mk.2 (Nat.add_lt_add_left hab j))
  · intro k
    have hk := k.isLt
    obtain ⟨h1, h2⟩ := hsite ⟨j + k, by omega⟩
    have e1 : t ((k : ℕ) + j) = t (j + k) := congrArg t (Nat.add_comm _ _)
    have e2 : t ((k : ℕ) + m - 1 + j) = t (j + k + m - 1) := congrArg t (by omega)
    have e3 : t ((k : ℕ) + m + j) = t (j + k + m) := congrArg t (by omega)
    have e4 : ((k : ℕ) = n - j - 1) ↔ (j + k = n - 1) := ⟨fun h => by omega, fun h => by omega⟩
    simp only [InSupportLR, e1, e2, e3, e4]
    exact ⟨h1, h2⟩

open Classical in
/-- **S133 (d), the clamped design's greedy check.** The clamped design on strictly increasing sites
has full column rank exactly when the greedy check succeeds, with the last support closed at `hi`;
no premise, no bound on the sites, and no bound on the interior multiplicities. -/
theorem fullRank_iff_greedy_clampedLR_full (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m) {N : ℕ}
    (x : Fin N → ℝ) (hx : StrictMono x) :
    (∀ c : Fin n → ℝ, (Matrix.of fun i (j : Fin n) => clamped t m n j (x i)).mulVec c = 0 →
      c = 0) ↔
      ∀ k < n, (greedy (liftPred fun k i => InSupportLR (fun j : Fin n => t j = t (j + m - 1))
        (fun j : Fin n => (j : ℕ) = n - 1) (fun j => t j) (fun j => t (j + m)) k (x i))
          N k).isSome := by
  classical
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  refine fullRank_iff_greedy_LR x hx (fun j y => clamped t m n j y) _ _ _ _
    (fun a b hab => hc.mono hab) (fun a b hab => hc.mono (by have : (a : ℕ) ≤ b := hab; omega))
    (fun i μ hiμ hℓ hcl => ?_) (fun i μ hμi _ hcl => ?_) (fun j y hy => ?_)
    (h461_clampedBasis_full hc hm)
  · change t i = t μ at hℓ
    change t μ = t (μ + m - 1) at hcl
    have h1 : t (i + m - 1) ≤ t (μ + m - 1) := hc.mono (by have : (i : ℕ) ≤ μ := hiμ; omega)
    have h2 : t i ≤ t (i + m - 1) := hc.mono (by omega)
    linarith
  · change (μ : ℕ) = n - 1 at hcl
    have := i.isLt
    have : (μ : ℕ) ≤ i := hμi
    omega
  · have hj := j.isLt
    change clamped t m n j y ≠ 0 at hy
    by_cases hyn : y = t n
    · rw [hyn, hc.high n le_rfl, clamped_at_hi' hc hj] at hy
      have hjn : (j : ℕ) = n - 1 := by by_contra h; rw [if_neg h] at hy; exact hy rfl
      have hspan := span_last hc
      refine ⟨Or.inl ?_, Or.inr ⟨hjn, ?_⟩⟩
      · change t j < y; rw [hjn, hyn]; exact hspan
      · change y = t (j + m); rw [hyn, hjn, hc.high n le_rfl, hc.high (n - 1 + m) (by omega)]
    · rw [clamped, if_neg hyn] at hy
      obtain ⟨h1, h2⟩ := (bspline_nonneg_support hc.mono m j y).2 hy
      refine ⟨?_, Or.inl h2⟩
      rcases lt_or_eq_of_le h1 with h | h
      · exact Or.inl h
      · refine Or.inr ⟨bspline_ne_zero_left hc.mono m hc.order_pos j ?_, h⟩
        rw [h]; exact hy

/-! ### The witness: an interior knot of full multiplicity -/

/-- Clamped cubic knots on `[0, 1]` with the interior knot `½` of multiplicity four. -/
noncomputable def cubicKnotsFull : ℕ → ℝ := fun k =>
  if k < 4 then 0 else if k < 8 then 1 / 2 else 1

theorem clampedKnots_cubicKnotsFull : ClampedKnots cubicKnotsFull 4 8 0 1 where
  mono a b hab := by
    unfold cubicKnotsFull
    split_ifs <;> first | omega | norm_num
  order_pos := by norm_num
  order_le := by norm_num
  lo_lt_hi := one_pos
  low k hk := by simp [cubicKnotsFull, hk]
  high k hk := by simp [cubicKnotsFull, show ¬ k < 4 by omega, show ¬ k < 8 by omega]
  inner k h1 h2 := by
    unfold cubicKnotsFull
    rw [if_neg (by omega), if_pos h2]
    norm_num

/-- The knot `½` has full multiplicity: `t₄ = t₇ = ½`, so S124b's `hmult` fails. -/
theorem cubicKnotsFull_not_mult :
    ¬ ∀ j, 4 ≤ j → j + 4 ≤ 8 → cubicKnotsFull j < cubicKnotsFull (j + 4 - 1) := fun h => by
  have := h 4 le_rfl le_rfl
  norm_num [cubicKnotsFull] at this

/-- **S133's witness.** The clamped cubic basis with `½` of multiplicity four, two sides of four
functions each, and the sites `0 < ⅛ < ¼ < ⅜ < ½ < ⅝ < ¾ < ⅞`, one in each support, with a site at
`½` itself (the first support closed at `0`, the fifth at `½`): the collocation matrix is
nonsingular. -/
theorem schoenberg_whitney_nonsingular_full :
    (Matrix.of fun i j : Fin 8 => bspline cubicKnotsFull 4 j
      ((![0, 1 / 8, 1 / 4, 3 / 8, 1 / 2, 5 / 8, 3 / 4, 7 / 8] : Fin 8 → ℝ) i)).det ≠ 0 := by
  refine h461_clamped_full clampedKnots_cubicKnotsFull (by norm_num) _ ?_ ?_
  · refine Fin.strictMono_iff_lt_succ.2 fun i => ?_
    fin_cases i
    · change (0 : ℝ) < 1 / 8; norm_num
    · change (1 / 8 : ℝ) < 1 / 4; norm_num
    · change (1 / 4 : ℝ) < 3 / 8; norm_num
    · change (3 / 8 : ℝ) < 1 / 2; norm_num
    · change (1 / 2 : ℝ) < 5 / 8; norm_num
    · change (5 / 8 : ℝ) < 3 / 4; norm_num
    · change (3 / 4 : ℝ) < 7 / 8; norm_num
  · intro k
    fin_cases k <;> norm_num [InSupport, cubicKnotsFull]

/-- **S133's witness with a site at `hi`.** The same basis closed at `1`, with the last site at
`1`: the clamped collocation matrix is nonsingular. -/
theorem schoenberg_whitney_nonsingular_full_hi :
    (Matrix.of fun i j : Fin 8 => clamped cubicKnotsFull 4 8 j
      ((![0, 1 / 8, 1 / 4, 3 / 8, 1 / 2, 5 / 8, 3 / 4, 1] : Fin 8 → ℝ) i)).det ≠ 0 := by
  refine h461_clampedBasis_full clampedKnots_cubicKnotsFull (by norm_num) _ ?_ ?_
  · refine Fin.strictMono_iff_lt_succ.2 fun i => ?_
    fin_cases i
    · change (0 : ℝ) < 1 / 8; norm_num
    · change (1 / 8 : ℝ) < 1 / 4; norm_num
    · change (1 / 4 : ℝ) < 3 / 8; norm_num
    · change (3 / 8 : ℝ) < 1 / 2; norm_num
    · change (1 / 2 : ℝ) < 5 / 8; norm_num
    · change (5 / 8 : ℝ) < 3 / 4; norm_num
    · change (3 / 4 : ℝ) < 1; norm_num
  · intro k
    fin_cases k <;> norm_num [InSupportLR, cubicKnotsFull]

end Spline
