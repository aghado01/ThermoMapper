import Enthymemata.Spline.LocalIndependence
import Enthymemata.Spline.ClampedZeroCount

/-!
# Theorem 4.61 on the clamped basis (S124a and S124c, stage 16)

Part 4 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, after Schumaker, Theorem
4.61 and its proof. On clamped knots of order `m ≥ 2` with simple interior knots.

* `clampedDraw`, `clampedDraw_piece`, `clampedDraw_inSpace` (S124 (a)): a draw `Σ βᵢ Nᵢ` as the
  explicit combination of `clampedCurve`s, whose piece on the span `k` is `Q_k = Σ βᵢ·P_{m,i,k}`.
* `dvd_bsplinePoly_lo`, `dvd_bsplinePoly_hi` (S124 (b)): on the first span the B-spline `i` of order
  `j` vanishes at `lo` to order `i + j − m`; on the last span to order `n − 1 − i` at `hi`.
* `block_count` (S124 (c)): a draw supported on the block `l..r` whose pieces on the block's spans
  are nonzero has at most `r − l` zeros strictly inside `(t_l, t_{r+m})`, by Theorem 4.53.
* `h461_clamped` (S124 (d), (e)): the case split, with `l` the first nonzero coefficient and `r` the
  first index from `l` at which the draw vanishes on a span; the sites `l..r` are `r − l + 1` zeros
  of the block draw. `fullRank_iff_greedy_clamped`: the greedy check with no premise;
  `fullRank_iff_greedy_clampedBasis`: the same for the clamped basis on sites other than `hi`.
* `schoenberg_whitney_nonsingular`: the witness, the clamped cubic basis on five sites.
-/

open Finset Polynomial

namespace Spline

variable {t : ℕ → ℝ} {m n : ℕ} {lo hi : ℝ}

/-! ### The spans and the explicit curve -/

/-- With simple interior knots every span from `m − 1` to `n − 1` is nonempty. -/
theorem span_nonempty (hc : ClampedKnots t m n lo hi)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {k : ℕ} (hk1 : m - 1 ≤ k)
    (hk2 : k ≤ n - 1) : t k < t (k + 1) := by
  have hm := hc.order_pos
  have hmn := hc.order_le
  rcases Nat.lt_or_ge k m with hkm | hkm
  · have hk : k = m - 1 := by omega
    subst hk
    rw [hc.low (m - 1) (by omega), show m - 1 + 1 = m by omega]
    rcases Nat.lt_or_ge m n with h | h
    · exact (hc.inner m le_rfl h).1
    · rw [hc.high m h]; exact hc.lo_lt_hi
  · rcases Nat.lt_or_ge (k + 1) n with h | h
    · exact hsimple k hkm (by omega)
    · have hk : k = n - 1 := by omega
      subst hk
      rw [show n - 1 + 1 = n by omega, hc.high n le_rfl]
      exact (hc.inner (n - 1) (by omega) (by omega)).2

/-- On the span `k`, the span index is `k`. -/
theorem spanIdx_eq (hc : ClampedKnots t m n lo hi) {k : ℕ} (hk1 : m - 1 ≤ k)
    (hk2 : k ≤ n - 1) {x : ℝ} (hx : t k ≤ x ∧ x < t (k + 1)) : spanIdx t n x = k := by
  have hm := hc.order_pos
  have hmn := hc.order_le
  have hxI : x ∈ Set.Ico lo hi := by
    refine ⟨?_, ?_⟩
    · rw [← hc.low (m - 1) (by omega)]; exact (hc.mono hk1).trans hx.1
    · rw [← hc.high n le_rfl]; exact hx.2.trans_le (hc.mono (by omega))
  obtain ⟨h1, h2⟩ := spanIdx_spec hc hxI
  have hle : spanIdx t n x ≤ n - 1 := Nat.findGreatest_le _
  by_contra hne
  rcases Nat.lt_or_gt_of_ne hne with h | h
  · have : t (spanIdx t n x + 1) ≤ t k := hc.mono (by omega)
    linarith
  · have : t (k + 1) ≤ t (spanIdx t n x) := hc.mono (by omega)
    linarith

/-- **S124 (a).** A draw `Σ_{i<n} βᵢ Nᵢ` as the explicit combination of the members' curves. -/
noncomputable def clampedDraw (t : ℕ → ℝ) (m n : ℕ) (β : ℕ → ℝ) : PiecewisePoly :=
  PiecewisePoly.combo (univ : Finset (Fin n)) (fun i => β i) fun i => clampedCurve t m n i

/-- The piece of the draw at the span index `k`: `Q_k = Σ_{i<n} βᵢ·P_{m,i,k}`. -/
noncomputable def drawPiece (t : ℕ → ℝ) (m n : ℕ) (β : ℕ → ℝ) (k : ℕ) : ℝ[X] :=
  ∑ i ∈ range n, C (β i) * bsplinePoly t m i k

theorem clampedDraw_piece_eq (β : ℕ → ℝ) (x : ℝ) :
    (clampedDraw t m n β).piece x = drawPiece t m n β (max (m - 1) (spanIdx t n x)) := by
  change ∑ i : Fin n, C (β i) * bsplinePoly t m i (max (m - 1) (spanIdx t n x)) = _
  rw [Fin.sum_univ_eq_sum_range (fun i => C (β i) * bsplinePoly t m i (max (m - 1)
    (spanIdx t n x)))]
  rfl

/-- **S124 (a).** On the span `k`, the draw's piece is `Q_k`. -/
theorem clampedDraw_piece (hc : ClampedKnots t m n lo hi) (β : ℕ → ℝ) {k : ℕ} (hk1 : m - 1 ≤ k)
    (hk2 : k ≤ n - 1) {x : ℝ} (hx : t k ≤ x ∧ x < t (k + 1)) :
    (clampedDraw t m n β).piece x = drawPiece t m n β k := by
  rw [clampedDraw_piece_eq, spanIdx_eq hc hk1 hk2 hx, max_eq_right hk1]

/-- Below `t_m` the piece is `Q_{m−1}`. -/
theorem clampedDraw_piece_low (hc : ClampedKnots t m n lo hi) (β : ℕ → ℝ) {x : ℝ}
    (hx : x < t m) : (clampedDraw t m n β).piece x = drawPiece t m n β (m - 1) := by
  rw [clampedDraw_piece_eq, max_eq_left]
  by_contra h
  push Not at h
  have hne : spanIdx t n x ≠ 0 := by omega
  have hty : t (spanIdx t n x) ≤ x :=
    Nat.findGreatest_of_ne_zero (P := fun k => t k ≤ x) (n := n - 1) rfl hne
  have : t m ≤ t (spanIdx t n x) := hc.mono (by omega)
  linarith

/-- From `hi` on the piece is `Q_{n−1}`. -/
theorem clampedDraw_piece_high (hc : ClampedKnots t m n lo hi) (β : ℕ → ℝ) {x : ℝ}
    (hx : hi ≤ x) : (clampedDraw t m n β).piece x = drawPiece t m n β (n - 1) := by
  have hm := hc.order_pos
  have hmn := hc.order_le
  have hn1 : t (n - 1) ≤ x := by
    rw [← hc.high n le_rfl] at hx; exact (hc.mono (Nat.sub_le n 1)).trans hx
  rw [clampedDraw_piece_eq, show spanIdx t n x = n - 1 from Nat.findGreatest_eq hn1,
    max_eq_right (by omega)]

theorem clampedDraw_breaks (hc : ClampedKnots t m n lo hi) (β : ℕ → ℝ) :
    (clampedDraw t m n β).breaks = interiorKnots t m n := by
  have hn0 : 0 < n := by have := hc.order_pos; have := hc.order_le; omega
  ext b
  change b ∈ (univ : Finset (Fin n)).biUnion (fun _ => interiorKnots t m n) ↔ _
  rw [mem_biUnion]
  exact ⟨fun ⟨_, _, h⟩ => h, fun h => ⟨⟨0, hn0⟩, mem_univ _, h⟩⟩

/-- **S124 (a).** The draw lies in the space of order `m` with simple knots. -/
theorem clampedDraw_inSpace (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) (β : ℕ → ℝ) :
    (clampedDraw t m n β).InSpace m fun _ => 1 := by
  rw [PiecewisePoly.inSpace_simple_iff _ hm]
  refine ⟨PiecewisePoly.degreeLE_combo fun i _ => (clampedCurve_spec hc i).2.1,
    PiecewisePoly.agreeOrder_combo fun i _ =>
      clampedCurve_agreeOrder hc (m - 2) (fun j h1 h2 => ?_) i⟩
  rw [show m - (m - 2) = 2 by omega] at h2 ⊢
  exact hsimple j h1 h2

/-- On `[lo, hi]` the curve is the draw. -/
theorem clampedDraw_eval (hc : ClampedKnots t m n lo hi) (β : ℕ → ℝ) {x : ℝ}
    (hx : x ∈ Set.Icc lo hi) :
    (clampedDraw t m n β).eval x = ∑ i : Fin n, β i * clamped t m n i x := by
  rw [clampedDraw, PiecewisePoly.eval_combo]
  exact sum_congr rfl fun i _ => by rw [(clampedCurve_spec hc i).2.2 x hx]

/-! ### S124 (b): the vanishing orders at the ends -/

/-- **S124 (b), at `lo`.** On the first span, the B-spline `i` of order `j` vanishes at `lo` to
order `i + j − m`. -/
theorem dvd_bsplinePoly_lo (hc : ClampedKnots t m n lo hi)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) :
    ∀ j, 1 ≤ j → ∀ i, (X - C lo) ^ (i + j - m) ∣ bsplinePoly t j i (m - 1) := by
  have hm := hc.order_pos
  have hmn := hc.order_le
  have hspan : t (m - 1) < t (m - 1 + 1) := span_nonempty hc hsimple le_rfl (by omega)
  intro j hj
  induction j, hj using Nat.le_induction with
  | base =>
    intro i
    simp only [bsplinePoly]
    split_ifs with h
    · subst h; rw [show m - 1 + 1 - m = 0 by omega, pow_zero]
    · exact dvd_zero _
  | succ j hj ih =>
    intro i
    by_cases hi : i ≤ m - 1
    · obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
      rw [show j' + 1 + 1 = j' + 2 from rfl, bsplinePoly_succ_succ]
      refine dvd_add ?_ ?_
      · have hw : X - C lo ∣ bweightPoly t i (j' + 1) := by
          rw [bweightPoly_eq, hc.low i (by omega)]; exact dvd_mul_left _ _
        exact (pow_dvd_pow _ (by omega : i + (j' + 2) - m ≤ 1 + (i + (j' + 1) - m))).trans
          (by rw [pow_add, pow_one]; exact mul_dvd_mul hw (ih i))
      · exact (pow_dvd_pow _ (by omega)).trans (dvd_mul_of_dvd_right (ih (i + 1)) _)
    · rw [bsplinePoly_eq_zero_of_inactive hc.mono hspan fun h => hi (by omega)]
      exact dvd_zero _

/-- **S124 (b), at `hi`.** On the last span, the B-spline `i` of order `j` vanishes at `hi` to
order `n − 1 − i`. -/
theorem dvd_bsplinePoly_hi (hc : ClampedKnots t m n lo hi)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) :
    ∀ j, 1 ≤ j → ∀ i, (X - C hi) ^ (n - 1 - i) ∣ bsplinePoly t j i (n - 1) := by
  have hm := hc.order_pos
  have hmn := hc.order_le
  have hspan : t (n - 1) < t (n - 1 + 1) := span_nonempty hc hsimple (by omega) le_rfl
  have hthi : t n = hi := hc.high n le_rfl
  intro j hj
  induction j, hj using Nat.le_induction with
  | base =>
    intro i
    simp only [bsplinePoly]
    split_ifs with h
    · subst h; rw [Nat.sub_self, pow_zero]
    · exact dvd_zero _
  | succ j hj ih =>
    intro i
    by_cases hin : n - 1 ≤ i
    · rw [show n - 1 - i = 0 by omega, pow_zero]; exact one_dvd _
    obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
    rw [show j' + 1 + 1 = j' + 2 from rfl, bsplinePoly_succ_succ]
    refine dvd_add (dvd_mul_of_dvd_right (ih i) _) ?_
    by_cases hact : n ≤ i + j' + 2
    · have ha : t (i + 1) < hi := by
        rw [← hthi]; exact (hc.mono (by omega : i + 1 ≤ n - 1)).trans_lt
          (by simpa [show n - 1 + 1 = n by omega] using hspan)
      have hd : hi - t (i + 1) ≠ 0 := sub_ne_zero.2 ha.ne'
      have hw : (1 : ℝ[X]) - bweightPoly t (i + 1) (j' + 1) =
          C (-(hi - t (i + 1))⁻¹) * (X - C hi) := by
        rw [bweightPoly_eq, show i + 1 + (j' + 1) = i + j' + 2 by ring,
          hc.high (i + j' + 2) hact]
        apply Polynomial.funext
        intro x
        simp only [eval_sub, eval_one, eval_mul, eval_C, eval_X]
        field_simp
        ring
      rw [hw, show n - 1 - i = (n - 1 - (i + 1)) + 1 by omega, pow_succ, mul_comm _ (X - C hi)]
      exact mul_dvd_mul (dvd_mul_left _ _) (ih (i + 1))
    · rw [bsplinePoly_eq_zero_of_inactive hc.mono hspan fun h => hact (by omega), mul_zero]
      exact dvd_zero _

/-- A block's draw starting at `l` has a root of multiplicity at least `l` at `lo`. -/
theorem le_rootMultiplicity_lo (hc : ClampedKnots t m n lo hi)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {β : ℕ → ℝ} {l : ℕ}
    (hl : ∀ i, i < l → β i = 0) (hQ : drawPiece t m n β (m - 1) ≠ 0) :
    l ≤ (drawPiece t m n β (m - 1)).rootMultiplicity lo := by
  rw [le_rootMultiplicity_iff hQ]
  refine dvd_sum fun i _ => ?_
  by_cases hil : i < l
  · rw [hl i hil, C_0, zero_mul]; exact dvd_zero _
  · exact dvd_mul_of_dvd_right ((pow_dvd_pow _ (by omega)).trans
      (dvd_bsplinePoly_lo hc hsimple m hc.order_pos i)) _

/-- A block's draw ending at `r` has a root of multiplicity at least `n − 1 − r` at `hi`. -/
theorem le_rootMultiplicity_hi (hc : ClampedKnots t m n lo hi)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {β : ℕ → ℝ} {r : ℕ}
    (hr : ∀ i, r < i → β i = 0) (hQ : drawPiece t m n β (n - 1) ≠ 0) :
    n - 1 - r ≤ (drawPiece t m n β (n - 1)).rootMultiplicity hi := by
  rw [le_rootMultiplicity_iff hQ]
  refine dvd_sum fun i _ => ?_
  by_cases hir : r < i
  · rw [hr i hir, C_0, zero_mul]; exact dvd_zero _
  · exact dvd_mul_of_dvd_right ((pow_dvd_pow _ (by omega)).trans
      (dvd_bsplinePoly_hi hc hsimple m hc.order_pos i)) _

/-! ### S124 (c): the count on a block -/

/-- The piece just left of `z` is the piece at any point left of `z` with no break between. -/
theorem _root_.Spline.PiecewisePoly.leftPiece_eq_of_gap (g : PiecewisePoly) {y z : ℝ}
    (hyz : y < z) (hgap : g.NoBreakBetween y z) : g.leftPiece z = g.piece y := by
  have hls := g.leftStart_gap z
  have hlt := g.leftStart_lt z
  change g.piece (g.leftStart z) = g.piece y
  rcases le_total (g.leftStart z) y with h | h
  · exact (g.piece_eq _ _ h fun c hc => (hls c hc).imp id fun h' => lt_of_lt_of_le hyz h').symm
  · exact g.piece_eq _ _ h fun c hc => (hgap c hc).imp id fun h' => lt_of_lt_of_le hlt h'

/-- With simple interior knots, `t` is strictly increasing from `m − 1` to `n`. -/
theorem knots_strict (hc : ClampedKnots t m n lo hi)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {a b : ℕ} (ha : m - 1 ≤ a) (hab : a < b)
    (hb : b ≤ n) : t a < t b := by
  induction b, hab using Nat.le_induction with
  | base => exact span_nonempty hc hsimple ha (by omega)
  | succ b hab ih =>
    exact (ih (by omega)).trans (span_nonempty hc hsimple (by omega) (by omega))

/-- Every point of `(lo, hi]` has a span `k` with `t_k < z ≤ t_{k+1}`. -/
theorem exists_span_left (hc : ClampedKnots t m n lo hi) {z : ℝ} (hz1 : lo < z) (hz2 : z ≤ hi) :
    ∃ k, m - 1 ≤ k ∧ k ≤ n - 1 ∧ t k < z ∧ z ≤ t (k + 1) := by
  classical
  have hm := hc.order_pos
  have hmn := hc.order_le
  set k := Nat.findGreatest (fun k => t k < z) (n - 1) with hk
  have hlo : t (m - 1) < z := by rw [hc.low (m - 1) (by omega)]; exact hz1
  have hk1 : m - 1 ≤ k := Nat.le_findGreatest (by omega) hlo
  have hk2 : k ≤ n - 1 := Nat.findGreatest_le _
  have htk : t k < z := Nat.findGreatest_spec (P := fun k => t k < z) (by omega) hlo
  refine ⟨k, hk1, hk2, htk, ?_⟩
  by_contra h
  push Not at h
  rcases Nat.lt_or_ge (k + 1) n with hkn | hkn
  · have := Nat.le_findGreatest (P := fun k => t k < z) (show k + 1 ≤ n - 1 by omega) h
    rw [← hk] at this
    omega
  · rw [show k + 1 = n by omega, hc.high n le_rfl] at h
    linarith

/-- The pieces of a block's draw vanish on the spans outside the block. -/
theorem drawPiece_eq_zero_out (hc : ClampedKnots t m n lo hi)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {β : ℕ → ℝ} {l r : ℕ}
    (hl : ∀ i, i < l → β i = 0) (hr : ∀ i, r < i → β i = 0) {k : ℕ} (hk1 : m - 1 ≤ k)
    (hk2 : k ≤ n - 1) (hout : k < l ∨ r + m ≤ k) : drawPiece t m n β k = 0 := by
  have hspan := span_nonempty hc hsimple hk1 hk2
  refine sum_eq_zero fun i _ => ?_
  by_cases hil : i < l
  · rw [hl i hil, C_0, zero_mul]
  by_cases hir : r < i
  · rw [hr i hir, C_0, zero_mul]
  rw [bsplinePoly_eq_zero_of_inactive hc.mono hspan fun h => by omega, mul_zero]

/-- On the span `k`, a point `z ∈ (t_k, t_{k+1}]` has the piece `Q_k` just to its left. -/
theorem clampedDraw_leftPiece (hc : ClampedKnots t m n lo hi) (β : ℕ → ℝ) {k : ℕ}
    (hk1 : m - 1 ≤ k)
    (hk2 : k ≤ n - 1) {z : ℝ} (hz1 : t k < z) (hz2 : z ≤ t (k + 1)) :
    (clampedDraw t m n β).leftPiece z = drawPiece t m n β k := by
  have hy1 : t k < (t k + z) / 2 := by linarith
  have hy2 : (t k + z) / 2 < z := by linarith
  rw [(clampedDraw t m n β).leftPiece_eq_of_gap hy2 fun c hc' => ?_,
    clampedDraw_piece hc β hk1 hk2 ⟨hy1.le, lt_of_lt_of_le hy2 hz2⟩]
  rw [clampedDraw_breaks hc β] at hc'
  obtain ⟨j, hj, rfl⟩ := mem_image.1 hc'
  obtain ⟨hjn, hmj⟩ := mem_filter.1 hj
  have hjn' := mem_range.1 hjn
  rcases Nat.lt_or_ge k j with hkj | hkj
  · right
    exact hz2.trans (hc.mono (by omega))
  · left
    exact (hc.mono hkj).trans hy1.le

open Classical in
/-- Weights at most the root multiplicity of the piece, where both pieces are nonzero, sum to at
most the isolated part. -/
theorem _root_.Spline.PiecewisePoly.sum_weight_le_isolatedPart (g : PiecewisePoly) (T : Finset ℝ)
    (w : ℝ → ℕ) (hT : ∀ x ∈ T, 0 < w x →
      g.piece x ≠ 0 ∧ g.leftPiece x ≠ 0 ∧ w x ≤ (g.piece x).rootMultiplicity x) :
    ∑ x ∈ T, w x ≤ g.isolatedPart := by
  refine (sum_le_sum fun x hx => ?_).trans (g.sum_le_isolatedPart T)
  rcases Nat.eq_zero_or_pos (w x) with h | h
  · rw [h]; exact Nat.zero_le _
  · obtain ⟨hR, hL, hw⟩ := hT x hx h
    rw [if_pos ⟨hL, hR⟩]
    have := le_max_right ((g.leftPiece x).rootMultiplicity x) ((g.piece x).rootMultiplicity x)
    unfold PiecewisePoly.isolatedMult
    split_ifs <;> omega

/-- **S124 (c), the count on a block.** On clamped knots of order `m ≥ 2` with simple interior
knots, let `β` vanish off `[l, r]` and its draw's pieces be nonzero on the spans from `l` to
`r + m − 1`. Then the draw has at most `r − l` zeros strictly between `t_l` and `t_{r+m}`. -/
theorem block_count (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {β : ℕ → ℝ} {l r : ℕ} (hlr : l ≤ r)
    (hrn : r ≤ n - 1) (hl : ∀ i, i < l → β i = 0) (hr : ∀ i, r < i → β i = 0)
    (hQ : ∀ k, m - 1 ≤ k → k ≤ n - 1 → l ≤ k → k ≤ r + m - 1 → drawPiece t m n β k ≠ 0)
    (Z : Finset ℝ) (hZ : ∀ z ∈ Z, t l < z ∧ z < t (r + m) ∧ (clampedDraw t m n β).eval z = 0) :
    Z.card ≤ r - l := by
  classical
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  have hlo : ∀ i, i < m → t i = lo := fun i hi => hc.low i hi
  have hhi : ∀ i, n ≤ i → t i = hi := fun i hi => hc.high i hi
  set g := clampedDraw t m n β with hg
  have hspace := clampedDraw_inSpace hc hm hsimple β
  have hbr := clampedDraw_breaks hc β
  -- the breaks lie strictly inside `(lo, hi)`
  have hbrI : ∀ c ∈ g.breaks, ∃ j, m ≤ j ∧ j ≤ n - 1 ∧ c = t j := fun c hc' => by
    rw [hbr] at hc'
    obtain ⟨j, hj, rfl⟩ := mem_image.1 hc'
    obtain ⟨hjn, hmj⟩ := mem_filter.1 hj
    exact ⟨j, hmj, by have := mem_range.1 hjn; omega, rfl⟩
  have hk0 : m - 1 ≤ max l (m - 1) := le_max_right _ _
  have hk0' : max l (m - 1) ≤ n - 1 := max_le (by omega) (by omega)
  -- the curve is not zero
  have hne : ∃ x, g.eval x ≠ 0 := by
    have hQ0 := hQ (max l (m - 1)) hk0 hk0' (le_max_left _ _) (by omega)
    have hspan := span_nonempty hc hsimple hk0 hk0'
    obtain ⟨x, hx, hxr⟩ := (Set.Ico_infinite hspan).exists_notMem_finset
      (drawPiece t m n β (max l (m - 1))).roots.toFinset
    refine ⟨x, ?_⟩
    rw [PiecewisePoly.eval, clampedDraw_piece hc β hk0 hk0' hx]
    intro h0
    exact hxr (Multiset.mem_toFinset.2 ((mem_roots hQ0).2 h0))
  -- Theorem 4.53 bounds the count by `n − 1`
  have h453 := PiecewisePoly.theorem453_simple_of_rolle (by omega : 1 ≤ m) g hspace hne
  have hK : ∑ b ∈ g.breaks, (fun _ => 1 : ℝ → ℕ) b ≤ n - m := by
    simp only [sum_const, smul_eq_mul, mul_one]
    rw [hbr]
    refine card_image_le.trans ?_
    rw [show (range n).filter (m ≤ ·) = Finset.Ico m n by ext k; simp [and_comm], Nat.card_Ico]
  have hub : g.zeroCount m (fun _ => 1) ≤ n - 1 := by omega
  -- the pieces at the knots and the zero spans
  have hpk : ∀ k, m ≤ k → k ≤ n - 1 → g.piece (t k) = drawPiece t m n β k := fun k hk1 hk2 =>
    clampedDraw_piece hc β (by omega) hk2 ⟨le_rfl, span_nonempty hc hsimple (by omega) hk2⟩
  have hQ0 : ∀ k, m - 1 ≤ k → k ≤ n - 1 → (k < l ∨ r + m ≤ k) → drawPiece t m n β k = 0 :=
    fun k hk1 hk2 hout => drawPiece_eq_zero_out hc hsimple hl hr hk1 hk2 hout
  have hlo_lt : ∀ j, m ≤ j → j ≤ n - 1 → lo < t j := fun j hj1 hj2 => by
    rw [← hlo (m - 1) (by omega)]; exact knots_strict hc hsimple le_rfl (by omega) (by omega)
  have hlt_hi : ∀ j, m ≤ j → j ≤ n - 1 → t j < hi := fun j hj1 hj2 => by
    rw [← hhi n le_rfl]; exact knots_strict hc hsimple (by omega) (by omega) le_rfl
  have hlo_nb : lo ∉ g.breaks := fun h => by
    obtain ⟨j, hj1, hj2, hj⟩ := hbrI lo h; exact (hlo_lt j hj1 hj2).ne hj
  have hhi_nb : hi ∉ g.breaks := fun h => by
    obtain ⟨j, hj1, hj2, hj⟩ := hbrI hi h; exact (hlt_hi j hj1 hj2).ne' hj
  have htl_lo : lo ≤ t l := by rw [← hlo 0 (by omega)]; exact hc.mono (Nat.zero_le _)
  have htr_hi : t (r + m) ≤ hi := by rw [← hhi (n + m) (by omega)]; exact hc.mono (by omega)
  -- (1) the isolated part: the sites, and the roots at the ends
  have h1 : Z.card + (if 0 < l ∧ l < m then l else 0) +
      (if n ≤ r + m ∧ r < n - 1 then n - 1 - r else 0) ≤ g.isolatedPart := by
    have hloZ : lo ∉ Z := fun h => by have := (hZ lo h).1; linarith
    have hhiZ : hi ∉ Z := fun h => by have := (hZ hi h).2.1; linarith
    have hlohi : lo ≠ hi := hc.lo_lt_hi.ne
    set w : ℝ → ℕ := fun x => if x ∈ Z then 1 else if x = lo then
      (if 0 < l ∧ l < m then l else 0) else if x = hi then
      (if n ≤ r + m ∧ r < n - 1 then n - 1 - r else 0) else 0 with hw
    have hsum : ∑ x ∈ Z ∪ {lo, hi}, w x = Z.card + (if 0 < l ∧ l < m then l else 0) +
        (if n ≤ r + m ∧ r < n - 1 then n - 1 - r else 0) := by
      rw [sum_union (disjoint_left.2 fun x hx hx2 => by
          rcases mem_insert.1 hx2 with rfl | h
          · exact hloZ hx
          · rw [mem_singleton.1 h] at hx; exact hhiZ hx),
        sum_pair hlohi, card_eq_sum_ones, sum_congr rfl fun x hx => if_pos hx]
      simp only [hw, if_neg hloZ, if_neg hhiZ, if_true, if_neg hlohi.symm, if_neg hlohi]
      ring
    rw [← hsum]
    refine g.sum_weight_le_isolatedPart _ w fun x hx hwx => ?_
    by_cases hxZ : x ∈ Z
    · -- a site
      obtain ⟨hz1, hz2, hz0⟩ := hZ x hxZ
      have hxlo : lo < x := lt_of_le_of_lt htl_lo hz1
      have hxhi : x < hi := lt_of_lt_of_le hz2 htr_hi
      have hxI : x ∈ Set.Ico lo hi := ⟨hxlo.le, hxhi⟩
      obtain ⟨hka, hkb⟩ := spanIdx_spec hc hxI
      have hkm : m - 1 ≤ spanIdx t n x := le_spanIdx hc hxlo.le
      have hkn : spanIdx t n x ≤ n - 1 := Nat.findGreatest_le _
      have hR : g.piece x = drawPiece t m n β (spanIdx t n x) :=
        clampedDraw_piece hc β hkm hkn ⟨hka, hkb⟩
      have hkl : l ≤ spanIdx t n x := by
        by_contra h; push Not at h
        have : t (spanIdx t n x + 1) ≤ t l := hc.mono (by omega)
        linarith
      have hkr : spanIdx t n x ≤ r + m - 1 := by
        by_contra h; push Not at h
        have : t (r + m) ≤ t (spanIdx t n x) := hc.mono (by omega)
        linarith
      have hRne : g.piece x ≠ 0 := by rw [hR]; exact hQ _ hkm hkn hkl hkr
      obtain ⟨j, hj1, hj2, hj3, hj4⟩ := exists_span_left hc hxlo hxhi.le
      have hL : g.leftPiece x = drawPiece t m n β j :=
        clampedDraw_leftPiece hc β hj1 hj2 hj3 hj4
      have hjl : l ≤ j := by
        by_contra h; push Not at h
        have : t (j + 1) ≤ t l := hc.mono (by omega)
        linarith
      have hjr : j ≤ r + m - 1 := by
        by_contra h; push Not at h
        have : t (r + m) ≤ t j := hc.mono (by omega)
        linarith
      refine ⟨hRne, by rw [hL]; exact hQ j hj1 hj2 hjl hjr, ?_⟩
      have hroot : 1 ≤ (g.piece x).rootMultiplicity x :=
        (rootMultiplicity_pos hRne).2 (by rw [IsRoot.def]; exact hz0)
      simp only [hw, if_pos hxZ]
      exact hroot
    · have hx2 : x = lo ∨ x = hi := by
        rcases mem_union.1 hx with h | h
        · exact absurd h hxZ
        · rcases mem_insert.1 h with h | h
          · exact Or.inl h
          · exact Or.inr (mem_singleton.1 h)
      rcases hx2 with rfl | rfl
      · -- the root at `lo`
        simp only [hw, if_neg hxZ, if_true] at hwx ⊢
        split_ifs at hwx ⊢ with hcl
        · have hspan := span_nonempty hc hsimple (le_refl (m - 1)) (by omega)
          rw [hlo (m - 1) (by omega)] at hspan
          have hR : g.piece x = drawPiece t m n β (m - 1) :=
            clampedDraw_piece hc β le_rfl (by omega) ⟨by rw [hlo (m - 1) (by omega)], hspan⟩
          have hQne := hQ (m - 1) le_rfl (by omega) (by omega) (by omega)
          refine ⟨by rw [hR]; exact hQne, by rw [g.leftPiece_eq_of_notMem hlo_nb, hR]; exact hQne,
            ?_⟩
          rw [hR]
          exact le_rootMultiplicity_lo hc hsimple hl hQne
        · omega
      · -- the root at `hi`
        simp only [hw, if_neg hxZ, if_neg hlohi.symm, if_true] at hwx ⊢
        split_ifs at hwx ⊢ with hcr
        · have hR : g.piece x = drawPiece t m n β (n - 1) := clampedDraw_piece_high hc β le_rfl
          have hQne := hQ (n - 1) (by omega) le_rfl (by omega) (by omega)
          refine ⟨by rw [hR]; exact hQne, by rw [g.leftPiece_eq_of_notMem hhi_nb, hR]; exact hQne,
            ?_⟩
          rw [hR]
          exact le_rootMultiplicity_hi hc hsimple hr hQne
        · omega
  -- (2) the left end, when the block starts at an interior knot
  have h2 : m ≤ l → l ≤ g.leftEndMult m (fun _ => 1) := fun hml => by
    unfold PiecewisePoly.leftEndMult
    have htm : t m ∈ g.breaks := by rw [hbr]; exact mem_interiorKnots le_rfl (by omega)
    have hbne : g.breaks.Nonempty := ⟨_, htm⟩
    have hlow : g.piece g.lowPoint = 0 := by
      rw [clampedDraw_piece_low hc β ?_]
      · exact hQ0 (m - 1) le_rfl (by omega) (Or.inl (by omega))
      · unfold PiecewisePoly.lowPoint
        rw [dif_pos hbne]
        have := min'_le _ _ htm
        linarith
    rw [if_pos hlow]
    have htl : t l ∈ g.breaks.filter (fun c => g.piece c ≠ 0) := by
      refine mem_filter.2 ⟨by rw [hbr]; exact mem_interiorKnots hml (by omega), ?_⟩
      rw [hpk l hml (by omega)]
      exact hQ l (by omega) (by omega) le_rfl (by omega)
    rw [dif_pos ⟨_, htl⟩]
    have hmin : (g.breaks.filter fun c => g.piece c ≠ 0).min' ⟨_, htl⟩ = t l := by
      refine le_antisymm (min'_le _ _ htl) (le_min' _ _ _ fun c hc2 => ?_)
      obtain ⟨hcb, hcp⟩ := mem_filter.1 hc2
      obtain ⟨j, hj1, hj2, rfl⟩ := hbrI c hcb
      by_contra hlt
      push Not at hlt
      have hjl : j < l := by
        by_contra h2
        exact absurd (hc.mono (show l ≤ j by omega)) (not_le.2 hlt)
      exact hcp (by rw [hpk j hj1 hj2]; exact hQ0 j (by omega) hj2 (Or.inl hjl))
    rw [hmin]
    have hsub : (Finset.Ico m l).image t ⊆ g.breaks.filter (· < t l) := fun c hc2 => by
      obtain ⟨j, hj, rfl⟩ := mem_image.1 hc2
      obtain ⟨hj1, hj2⟩ := Finset.mem_Ico.1 hj
      exact mem_filter.2 ⟨by rw [hbr]; exact mem_interiorKnots hj1 (by omega),
        knots_strict hc hsimple (by omega) hj2 (by omega)⟩
    have hcard : ((Finset.Ico m l).image t).card = l - m := by
      rw [card_image_of_injOn, Nat.card_Ico]
      intro a ha b hb hab
      have ha2 := Finset.mem_Ico.1 (Finset.mem_coe.1 ha)
      have hb2 := Finset.mem_Ico.1 (Finset.mem_coe.1 hb)
      by_contra hne
      rcases Nat.lt_or_gt_of_ne hne with h | h
      · exact (knots_strict hc hsimple (by omega) h (by omega)).ne hab
      · exact (knots_strict hc hsimple (by omega) h (by omega)).ne hab.symm
    have := card_le_card hsub
    simp only [sum_const, smul_eq_mul, mul_one]
    omega
  -- (3) the right end, when the block ends at an interior knot
  have h3 : r + m ≤ n - 1 → n - 1 - r ≤
      ∑ p ∈ g.breaks.filter (fun p => g.leftPiece p ≠ 0 ∧ g.piece p = 0),
        g.intervalMult m (fun _ => 1) p := fun hrm => by
    have hp : t (r + m) ∈ g.breaks.filter (fun p => g.leftPiece p ≠ 0 ∧ g.piece p = 0) := by
      refine mem_filter.2 ⟨by rw [hbr]; exact mem_interiorKnots (by omega) (by omega), ?_, ?_⟩
      · rw [clampedDraw_leftPiece hc β (k := r + m - 1) (by omega) (by omega)
          (knots_strict hc hsimple (by omega) (by omega) (by omega))
          (le_of_eq (congrArg t (by omega)))]
        exact hQ _ (by omega) (by omega) (by omega) le_rfl
      · rw [hpk (r + m) (by omega) hrm]
        exact hQ0 _ (by omega) hrm (Or.inr le_rfl)
    refine le_trans ?_ (single_le_sum (fun _ _ => Nat.zero_le _) hp)
    unfold PiecewisePoly.intervalMult
    have hemp : ¬ (g.breaks.filter fun c => t (r + m) < c ∧ g.piece c ≠ 0).Nonempty := by
      rintro ⟨c, hc2⟩
      obtain ⟨hcb, hc3, hc4⟩ := mem_filter.1 hc2
      obtain ⟨j, hj1, hj2, rfl⟩ := hbrI c hcb
      have hjr : r + m < j := by
        by_contra h2
        exact absurd (hc.mono (show j ≤ r + m by omega)) (not_le.2 hc3)
      exact hc4 (by rw [hpk j hj1 hj2]; exact hQ0 j (by omega) hj2 (Or.inr (by omega)))
    rw [dif_neg hemp]
    have hsub : (Finset.Ioc (r + m) (n - 1)).image t ⊆
        g.breaks.filter (fun c => t (r + m) < c) := fun c hc2 => by
      obtain ⟨j, hj, rfl⟩ := mem_image.1 hc2
      obtain ⟨hj1, hj2⟩ := Finset.mem_Ioc.1 hj
      exact mem_filter.2 ⟨by rw [hbr]; exact mem_interiorKnots (by omega) (by omega),
        knots_strict hc hsimple (by omega) hj1 (by omega)⟩
    have hcard : ((Finset.Ioc (r + m) (n - 1)).image t).card = n - 1 - (r + m) := by
      rw [card_image_of_injOn, Nat.card_Ioc]
      intro a ha b hb hab
      have ha2 := Finset.mem_Ioc.1 (Finset.mem_coe.1 ha)
      have hb2 := Finset.mem_Ioc.1 (Finset.mem_coe.1 hb)
      by_contra hne
      rcases Nat.lt_or_gt_of_ne hne with h | h
      · exact (knots_strict hc hsimple (by omega) h (by omega)).ne hab
      · exact (knots_strict hc hsimple (by omega) h (by omega)).ne hab.symm
    have := card_le_card hsub
    simp only [sum_const, smul_eq_mul, mul_one]
    omega
  -- the count
  unfold PiecewisePoly.zeroCount at hub
  by_cases hA : m ≤ l <;> by_cases hB : r + m ≤ n - 1 <;> split_ifs at h1 <;>
    (try have := h2 hA) <;> (try have := h3 hB) <;> omega

/-! ### S124 (d) and (e): the case split, Theorem 4.61 and the premise -/

/-- A B-spline nonzero at its left knot has its first `k` knots equal there. -/
theorem bspline_ne_zero_left (ht : Monotone t) :
    ∀ k, 1 ≤ k → ∀ j, bspline t k j (t j) ≠ 0 → t j = t (j + k - 1) := by
  intro k hk
  induction k, hk using Nat.le_induction with
  | base => intro j _; simp
  | succ k hk ih =>
    intro j hj
    obtain ⟨k', rfl⟩ : ∃ k', k = k' + 1 := ⟨k - 1, by omega⟩
    have hw : bweight t j (k' + 1) (t j) = 0 := by unfold bweight; split_ifs <;> simp
    change bweight t j (k' + 1) (t j) * bspline t (k' + 1) j (t j) +
      (1 - bweight t (j + 1) (k' + 1) (t j)) * bspline t (k' + 1) (j + 1) (t j) ≠ 0 at hj
    rw [hw, zero_mul, zero_add] at hj
    have hb : bspline t (k' + 1) (j + 1) (t j) ≠ 0 := right_ne_zero_of_mul hj
    have hsup := ((bspline_nonneg_support ht (k' + 1) (j + 1) (t j)).2 hb).1
    have hjj : t j = t (j + 1) := le_antisymm (ht (Nat.le_succ j)) hsup
    rw [hjj] at hb
    rw [hjj, ih (j + 1) hb]
    congr 1
    omega

/-- On clamped knots with simple interior knots, the B-splines after the first vanish at `lo`. -/
theorem bspline_at_lo (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {j : ℕ} (hj : 1 ≤ j) :
    bspline t m j lo = 0 := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  have hspan := span_nonempty hc hsimple (le_refl (m - 1)) (by omega)
  rw [hc.low (m - 1) (by omega)] at hspan
  rcases Nat.lt_or_ge j m with hjm | hjm
  · have hd := dvd_bsplinePoly_lo hc hsimple m hm1 j
    rw [show j + m - m = j by omega] at hd
    rw [← eval_bsplinePoly hc.mono (k := m - 1) ⟨by rw [hc.low (m - 1) (by omega)], hspan⟩ m j]
    obtain ⟨q, hq⟩ := hd
    rw [hq, eval_mul, eval_pow, eval_sub, eval_X, eval_C, sub_self, zero_pow (by omega), zero_mul]
  · refine bspline_eq_zero_of_not_mem hc.mono fun h => ?_
    have : t m ≤ t j := hc.mono hjm
    rw [show m - 1 + 1 = m by omega] at hspan
    linarith [h.1]

/-- The first B-spline is `1` at `lo`. -/
theorem bspline_zero_at_lo (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) : bspline t m 0 lo = 1 := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  have hsum : ∑ j ∈ range n, bspline t m j lo = 1 := by
    rw [range_eq_Ico]
    refine sum_bspline_Ico hc.mono m hm1 0 n lo ?_ ?_
    · rw [zero_add, hc.low (m - 1) (by omega)]
    · rw [hc.high n le_rfl]; exact hc.lo_lt_hi
  rwa [sum_eq_single 0 (fun b _ hb => bspline_at_lo hc hm hsimple (by omega))
    (fun h => absurd (mem_range.2 (by omega)) h)] at hsum

/-- Only the first support is closed at its left end. -/
theorem closed_eq_zero (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {i : ℕ} (hin : i < n)
    (hcl : t i = t (i + m - 1)) : i = 0 := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  by_contra hi0
  have hup : ∀ a, m - 1 ≤ a → a < i + m - 1 → a < n → t a < t (i + m - 1) :=
    fun a ha hai han => by
    rcases le_or_gt (i + m - 1) n with h | h
    · exact knots_strict hc hsimple ha hai h
    · rw [hc.high (i + m - 1) (by omega), ← hc.high n le_rfl]
      exact knots_strict hc hsimple ha (by omega) le_rfl
  rcases Nat.lt_or_ge i m with him | him
  · have h1 : t i = t (m - 1) := by rw [hc.low i him, hc.low (m - 1) (by omega)]
    have := hup (m - 1) le_rfl (by omega) (by omega)
    linarith
  · have := hup i (by omega) (by omega) hin
    linarith

/-- The coefficients of a vector on `Fin n`, read on `ℕ`. -/
noncomputable def toNat (c : Fin n → ℝ) (i : ℕ) : ℝ := if h : i < n then c ⟨i, h⟩ else 0

/-- **S124 (e), Theorem 4.61** (Schumaker, on the clamped basis). On clamped knots of order
`m ≥ 2` with simple interior knots, sites strictly increasing, each in its B-spline's support as
`InSupport` has it, give a nonsingular collocation matrix of the B-splines, which are the clamped
basis below `hi`: the premise `h461`. -/
theorem h461_clamped (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) (s : Fin n → ℝ) (hs : StrictMono s)
    (hsite : ∀ k, InSupport (fun j : Fin n => t j = t (j + m - 1)) (fun j => t j)
      (fun j => t (j + m)) k (s k)) :
    (Matrix.of fun i j : Fin n => bspline t m j (s i)).det ≠ 0 := by
  classical
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  intro hdet
  obtain ⟨c, hc0, hcM⟩ := Matrix.exists_mulVec_eq_zero_iff.2 hdet
  set β : ℕ → ℝ := toNat c with hβ
  have hβn : ∀ i, n ≤ i → β i = 0 := fun i hi => by simp [hβ, toNat, show ¬ i < n by omega]
  have hβc : ∀ i : Fin n, β i = c i := fun i => by simp [hβ, toNat, i.isLt]
  have hrow : ∀ i : Fin n, ∑ k ∈ range n, β k * bspline t m k (s i) = 0 := fun i => by
    rw [← Fin.sum_univ_eq_sum_range (fun k => β k * bspline t m k (s i))]
    have h := congrFun hcM i
    simp only [Matrix.mulVec, dotProduct, Matrix.of_apply, Pi.zero_apply] at h
    rw [← h]
    exact sum_congr rfl fun j _ => by rw [hβc, mul_comm]
  -- the sites on `ℕ`
  set sN : ℕ → ℝ := fun i => if h : i < n then s ⟨i, h⟩ else 0 with hsN
  have hsNv : ∀ i (hi : i < n), sN i = s ⟨i, hi⟩ := fun i hi => by simp [hsN, hi]
  have hsNmono : ∀ i j, i < j → j < n → sN i < sN j := fun i j hij hjn => by
    rw [hsNv i (by omega), hsNv j hjn]; exact hs (Fin.mk_lt_mk.2 hij)
  have hsup : ∀ i (hi : i < n), (t i < sN i ∨ (t i = t (i + m - 1) ∧ t i = sN i)) ∧
      sN i < t (i + m) := fun i hi => by
    rw [hsNv i hi]; exact hsite ⟨i, hi⟩
  -- `l`, the first nonzero coefficient
  have hex : ∃ l, β l ≠ 0 := by
    by_contra h
    push Not at h
    exact hc0 (funext fun i => by rw [← hβc]; exact h i)
  set l := Nat.find hex with hl
  have hβl : β l ≠ 0 := Nat.find_spec hex
  have hlt : ∀ i, i < l → β i = 0 := fun i hi => by
    by_contra h; exact Nat.find_min hex hi h
  have hln : l < n := by by_contra h; exact hβl (hβn l (by omega))
  -- the site of `l` is right of `t_l`, or `l = 0` with the site at `lo`, where the draw is `β₀`
  have htl : t l < sN l := by
    rcases (hsup l hln).1 with h | ⟨hcl, heq⟩
    · exact h
    · exfalso
      have hl0 : l = 0 := closed_eq_zero hc hm hsimple hln hcl
      have hs0 : sN 0 = lo := by rw [← hl0, ← heq, hl0]; exact hc.low 0 (by omega)
      have h := hrow ⟨0, by omega⟩
      rw [← hsNv 0 (by omega), hs0, sum_eq_single 0
        (fun b _ hb => by rw [bspline_at_lo hc hm hsimple (by omega), mul_zero])
        (fun h => absurd (mem_range.2 (by omega)) h), bspline_zero_at_lo hc hm hsimple,
        mul_one] at h
      exact hβl (hl0 ▸ h)
  -- `r`, the first index from `l` on at which the draw vanishes on a span
  have hexr : ∃ j, l ≤ j ∧ ((j + m ≤ n - 1 ∧ drawPiece t m n β (j + m) = 0) ∨ j = n - 1) :=
    ⟨n - 1, by omega, Or.inr rfl⟩
  set r := Nat.find hexr with hr
  obtain ⟨hlr, hrcase⟩ := Nat.find_spec hexr
  have hrmin : ∀ j, j < r →
      ¬ (l ≤ j ∧ ((j + m ≤ n - 1 ∧ drawPiece t m n β (j + m) = 0) ∨ j = n - 1)) :=
    fun j hj => Nat.find_min hexr hj
  have hrn : r ≤ n - 1 := Nat.find_min' hexr ⟨by omega, Or.inr rfl⟩
  -- after `r`, the coefficients vanish up to `r + m`
  have hafter : ∀ i, r < i → i ≤ r + m → β i = 0 := fun i hi1 hi2 => by
    rcases hrcase with ⟨hrm, hQr⟩ | hrn1
    · have hspan := span_nonempty hc hsimple (k := r + m) (by omega) hrm
      exact local_independence hc.mono hspan m hm1 n β hβn hQr i (by omega) hi2
    · exact hβn i (by omega)
  -- the block
  set γ : ℕ → ℝ := fun i => if i ≤ r then β i else 0 with hγ
  have hγl : ∀ i, i < l → γ i = 0 := fun i hi => by
    simp only [hγ]; split_ifs <;> simp [hlt i hi]
  have hγr : ∀ i, r < i → γ i = 0 := fun i hi => by
    simp only [hγ]; rw [if_neg (by omega)]
  have hpieces : ∀ k, m - 1 ≤ k → k ≤ n - 1 → k ≤ r + m - 1 →
      drawPiece t m n γ k = drawPiece t m n β k := fun k hk1 hk2 hk3 => by
    have hspan := span_nonempty hc hsimple hk1 hk2
    refine sum_congr rfl fun i _ => ?_
    by_cases hir : i ≤ r
    · simp only [hγ, if_pos hir]
    · by_cases hirm : i ≤ r + m
      · simp only [hγ, if_neg hir, hafter i (by omega) hirm, C_0, zero_mul]
      · rw [bsplinePoly_eq_zero_of_inactive hc.mono hspan fun h => by omega, mul_zero, mul_zero]
  have hQγ : ∀ k, m - 1 ≤ k → k ≤ n - 1 → l ≤ k → k ≤ r + m - 1 →
      drawPiece t m n γ k ≠ 0 := fun k hk1 hk2 hk3 hk4 => by
    rw [hpieces k hk1 hk2 hk4]
    intro h0
    by_cases hkl : k ≤ l + m - 1
    · have hspan := span_nonempty hc hsimple hk1 hk2
      exact hβl (local_independence hc.mono hspan m hm1 n β hβn h0 l (by omega) hk3)
    · exact hrmin (k - m) (by omega) ⟨by omega, Or.inl ⟨by omega, by
        rw [show k - m + m = k by omega]; exact h0⟩⟩
  -- the sites of the block are zeros of its draw
  set Z := (Finset.Icc l r).image sN with hZdef
  have hZcard : Z.card = r - l + 1 := by
    rw [card_image_of_injOn, Nat.card_Icc]
    · omega
    · intro a ha b hb hab
      have ha2 := Finset.mem_Icc.1 (Finset.mem_coe.1 ha)
      have hb2 := Finset.mem_Icc.1 (Finset.mem_coe.1 hb)
      by_contra hne
      rcases Nat.lt_or_gt_of_ne hne with h | h
      · exact (hsNmono a b h (by omega)).ne hab
      · exact (hsNmono b a h (by omega)).ne hab.symm
  have htrhi : t (r + m) ≤ hi := by rw [← hc.high (n + m) (by omega)]; exact hc.mono (by omega)
  have hlolo : lo ≤ t l := by rw [← hc.low 0 (by omega)]; exact hc.mono (Nat.zero_le _)
  have hZ : ∀ z ∈ Z, t l < z ∧ z < t (r + m) ∧ (clampedDraw t m n γ).eval z = 0 := by
    intro z hz
    obtain ⟨i, hiZ, rfl⟩ := mem_image.1 hz
    obtain ⟨hli, hir⟩ := Finset.mem_Icc.1 hiZ
    have hin : i < n := by omega
    have h1 : t l < sN i := by
      rcases Nat.eq_or_lt_of_le hli with h | h
      · rw [← h]; exact htl
      · exact htl.trans (hsNmono l i h hin)
    have h2 : sN i < t (r + m) := (hsup i hin).2.trans_le (hc.mono (by omega))
    refine ⟨h1, h2, ?_⟩
    have hzI : sN i ∈ Set.Icc lo hi := ⟨hlolo.trans h1.le, (h2.trans_le htrhi).le⟩
    have hzn : sN i ≠ t n := by rw [hc.high n le_rfl]; exact (h2.trans_le htrhi).ne
    rw [clampedDraw_eval hc γ hzI,
      Fin.sum_univ_eq_sum_range (fun k => γ k * clamped t m n k (sN i))]
    have hrw := hrow ⟨i, hin⟩
    rw [← hsNv i hin] at hrw
    rw [← hrw]
    refine sum_congr rfl fun k _ => ?_
    rw [clamped, if_neg hzn]
    by_cases hkr : k ≤ r
    · simp only [hγ, if_pos hkr]
    · by_cases hkrm : k ≤ r + m
      · simp only [hγ, if_neg hkr, hafter k (by omega) hkrm, zero_mul]
      · simp only [hγ, if_neg hkr, zero_mul]
        rw [bspline_eq_zero_of_not_mem hc.mono fun h => by
          have : t (r + m) ≤ t k := hc.mono (by omega)
          linarith [h.1], mul_zero]
  have := block_count hc hm hsimple hlr hrn hγl hγr hQγ Z hZ
  omega

open Classical in
/-- **S124 (e), the premise discharged.** On clamped knots of order `m ≥ 2` with simple interior
knots, a design of the B-splines on strictly increasing sites has full column rank exactly when
the greedy check succeeds, with no premise. -/
theorem fullRank_iff_greedy_clamped (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {N : ℕ} (x : Fin N → ℝ)
    (hx : StrictMono x) :
    (∀ c : Fin n → ℝ, (Matrix.of fun i (j : Fin n) => bspline t m j (x i)).mulVec c = 0 →
      c = 0) ↔
      ∀ k < n, (greedy (liftPred fun k i => InSupport (fun j : Fin n => t j = t (j + m - 1))
        (fun j => t j) (fun j => t (j + m)) k (x i)) N k).isSome := by
  classical
  refine fullRank_iff_greedy x hx (fun j y => bspline t m j y) _ _ _
    (fun a b hab => hc.mono hab) (fun a b hab => hc.mono (by have : (a : ℕ) ≤ b := hab; omega))
    (fun i μ hiμ hℓ hcl => ?_) (fun j y hy => ?_) (h461_clamped hc hm hsimple)
  · -- a closed support forces the earlier ones with the same left end closed
    change t i = t μ at hℓ
    change t μ = t (μ + m - 1) at hcl
    have h1 : t (i + m - 1) ≤ t (μ + m - 1) := hc.mono (by have : (i : ℕ) ≤ μ := hiμ; omega)
    have h2 : t i ≤ t (i + m - 1) := hc.mono (by omega)
    linarith
  · -- a nonzero B-spline value lies in its support
    obtain ⟨h1, h2⟩ := (bspline_nonneg_support hc.mono m j y).2 hy
    refine ⟨?_, h2⟩
    rcases lt_or_eq_of_le h1 with h | h
    · exact Or.inl h
    · refine Or.inr ⟨bspline_ne_zero_left hc.mono m hc.order_pos j ?_, h⟩
      rw [h]; exact hy

open Classical in
/-- **S124 (e), on the clamped basis.** Off `hi` the clamped basis is the B-splines, so on sites
other than `hi` the greedy check decides full rank of the clamped design too. At `hi` the last
clamped function is `1` outside its support as `InSupport` has it, and the two designs part. -/
theorem fullRank_iff_greedy_clampedBasis (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {N : ℕ} (x : Fin N → ℝ)
    (hx : StrictMono x) (hhi : ∀ i, x i ≠ hi) :
    (∀ c : Fin n → ℝ, (Matrix.of fun i (j : Fin n) => clamped t m n j (x i)).mulVec c = 0 →
      c = 0) ↔
      ∀ k < n, (greedy (liftPred fun k i => InSupport (fun j : Fin n => t j = t (j + m - 1))
        (fun j => t j) (fun j => t (j + m)) k (x i)) N k).isSome := by
  have hM : (Matrix.of fun i (j : Fin n) => clamped t m n j (x i)) =
      Matrix.of fun i (j : Fin n) => bspline t m j (x i) := by
    ext i j
    have hne : x i ≠ t n := by rw [hc.high n le_rfl]; exact hhi i
    simp only [Matrix.of_apply, clamped, if_neg hne]
  rw [hM]
  exact fullRank_iff_greedy_clamped hc hm hsimple x hx

/-- **S124's witness.** The clamped cubic basis with the interior knot `½` and the five sites
`0 < ¼ < ½ < ¾ < 7/8`, one in each support (the first closed at `0`): the collocation matrix is
nonsingular. -/
theorem schoenberg_whitney_nonsingular :
    (Matrix.of fun i j : Fin 5 =>
      bspline cubicKnots 4 j ((![0, 1 / 4, 1 / 2, 3 / 4, 7 / 8] : Fin 5 → ℝ) i)).det ≠ 0 := by
  refine h461_clamped clampedKnots_cubicKnots (by norm_num) (fun j h1 h2 => by omega) _ ?_ ?_
  · refine Fin.strictMono_iff_lt_succ.2 fun i => ?_
    fin_cases i
    · change (0 : ℝ) < 1 / 4; norm_num
    · change (1 / 4 : ℝ) < 1 / 2; norm_num
    · change (1 / 2 : ℝ) < 3 / 4; norm_num
    · change (3 / 4 : ℝ) < 7 / 8; norm_num
  · intro k
    fin_cases k <;> norm_num [InSupport, cubicKnots]

end Spline
