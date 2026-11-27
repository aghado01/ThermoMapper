import Enthymemata.Spline.ClampedDesign
import Enthymemata.Spline.SplitCount

/-!
# Theorem 4.61 on the clamped basis at repeated interior knots (S124b)

Part 4 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, S124b, after Schumaker,
Theorem 4.61 and its proof. On clamped knots of order `m ≥ 2` with no `m` equal interior knots
(`hmult`), so every member is continuous; simple interior knots are the case of stage 16.

* `knotMult`, `sum_knotMult`, `knotMult_le`, `clampedCurve_agreeMult`, `clampedDraw_inSpace_mult`:
  the draw in the space with the interior knot multiplicities, which sum to `n − m`.
* `dvd_bsplinePoly_lo'`, `dvd_bsplinePoly_hi'`, `bspline_at_lo'`, `bspline_zero_at_lo'`,
  `closed_eq_zero'`, `clamped_at_hi'`: stage 16's lemmas at the ends without simple knots.
* `block_count_mult` (c): Theorem 4.53 at the multiplicities bounds a block's zeros; at a repeated
  left knot the left-end interval counts `l₀`, the first index of `t_l`'s run.
* `null_combination_false_mult` (d): the case split, with `r` over the nonempty spans and the sites
  from `l₀` where `l ≥ m`.
* `h461_clamped_mult`, `fullRank_iff_greedy_clamped_mult` (e), and with a site at `hi`,
  `h461_clampedBasis_mult`, `fullRank_iff_greedy_clampedLR_mult`.
* `schoenberg_whitney_nonsingular_double`: the clamped cubic basis with a double interior knot.
-/

open Finset Polynomial

namespace Spline

variable {t : ℕ → ℝ} {m n : ℕ} {lo hi : ℝ}

/-! ### The knot multiplicities -/

variable (t) in
/-- The multiplicity of `b` among the interior knots `t_m, …, t_{n−1}`. -/
noncomputable def knotMult (m n : ℕ) (b : ℝ) : ℕ :=
  ((Finset.Ico m n).filter (fun j => t j = b)).card

theorem interiorKnots_eq_image : interiorKnots t m n = (Finset.Ico m n).image t := by
  unfold interiorKnots
  congr 1
  ext k
  simp [and_comm]

/-- The interior multiplicities sum to `n − m`. -/
theorem sum_knotMult : ∑ b ∈ interiorKnots t m n, knotMult t m n b = n - m := by
  rw [interiorKnots_eq_image, ← Nat.card_Ico m n]
  exact (card_eq_sum_card_image t (Finset.Ico m n)).symm

/-- With no `m` equal interior knots, each multiplicity is at most `m − 1`. -/
theorem knotMult_le (hc : ClampedKnots t m n lo hi)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) (b : ℝ) :
    knotMult t m n b ≤ m - 1 := by
  have hm1 := hc.order_pos
  unfold knotMult
  by_cases hne : ((Finset.Ico m n).filter (fun j => t j = b)).Nonempty
  · obtain ⟨ha1, ha2⟩ := mem_filter.1 (min'_mem _ hne)
    set a := ((Finset.Ico m n).filter (fun j => t j = b)).min' hne
    have hsub : (Finset.Ico m n).filter (fun j => t j = b) ⊆ Finset.Ico a (a + m - 1) := by
      intro j hj
      obtain ⟨hj1, hj2⟩ := mem_filter.1 hj
      have haj : a ≤ j := min'_le _ j hj
      refine Finset.mem_Ico.2 ⟨haj, ?_⟩
      by_contra hlt
      have hlt' : a + m - 1 ≤ j := not_lt.1 hlt
      have ham : m ≤ a := (Finset.mem_Ico.1 ha1).1
      have hjn := (Finset.mem_Ico.1 hj1).2
      have h1 := hmult a ham (by omega)
      have h2 : t (a + m - 1) ≤ t j := hc.mono hlt'
      rw [hj2, ← ha2] at h2
      linarith
    have := card_le_card hsub
    rw [Nat.card_Ico] at this
    omega
  · rw [not_nonempty_iff_eq_empty.1 hne, card_empty]; omega

/-- **S124b, the members' smoothness knot by knot.** On clamped knots a member's curve meets
`AgreeMult` with the interior multiplicities: at a knot of multiplicity `μ`, the derivatives of the
orders `j` with `j + μ < m` agree. -/
theorem clampedCurve_agreeMult (hc : ClampedKnots t m n lo hi) (i : ℕ) :
    (clampedCurve t m n i).AgreeMult m (knotMult t m n) := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  intro x b hxb hgap j hj
  change (derivative^[j] (bsplinePoly t m i (max (m - 1) (spanIdx t n x)))).eval b =
    (derivative^[j] (bsplinePoly t m i (max (m - 1) (spanIdx t n b)))).eval b
  have hbrk : ∀ j, m ≤ j → j ≤ n - 1 → t j ≤ x ∨ b ≤ t j := fun j h1 h2 =>
    hgap _ (mem_interiorKnots h1 (by omega))
  have hle : ∀ j ≤ n - 1, t j ≤ x → j ≤ spanIdx t n x := fun j hj h => Nat.le_findGreatest hj h
  have hmono : spanIdx t n x ≤ spanIdx t n b :=
    Nat.findGreatest_mono_left (fun k h => h.trans hxb.le) _
  rcases (max_le_max_left (m - 1) hmono).eq_or_lt with heq | hlt
  · rw [heq]
  obtain ⟨K, hK⟩ : ∃ K, spanIdx t n b = K := ⟨_, rfl⟩
  obtain ⟨k, hk⟩ : ∃ k, max (m - 1) (spanIdx t n x) = k := ⟨_, rfl⟩
  rw [hK] at hlt ⊢
  rw [hk] at hlt ⊢
  have hkm : m - 1 ≤ k := hk ▸ le_max_left _ _
  have hKm : m - 1 < K := by
    by_contra h
    rw [max_eq_left (by omega)] at hlt
    omega
  rw [max_eq_right hKm.le] at hlt ⊢
  have hKn : K ≤ n - 1 := hK ▸ Nat.findGreatest_le _
  have htK : t K ≤ b := Nat.findGreatest_of_ne_zero hK (by omega)
  have hsk : spanIdx t n x ≤ k := hk ▸ le_max_right _ _
  have hbK : t K = b := by
    rcases hbrk K (by omega) (by omega) with h | h
    · exact absurd (hle K hKn h) (by omega)
    · exact le_antisymm htK h
  have hinner := hc.inner K (by omega) (by omega)
  have hlob : lo < b := hbK ▸ hinner.1
  have hkb : t k < b := by
    rcases le_or_gt (spanIdx t n x) (m - 1) with h | h
    · rw [← hk, max_eq_left h, hc.low _ (by omega)]
      exact hlob
    · rw [← hk, max_eq_right h.le]
      have hne : spanIdx t n x ≠ 0 := by omega
      have hx : t (spanIdx t n x) ≤ x :=
        Nat.findGreatest_of_ne_zero (P := fun k => t k ≤ x) (n := n - 1) rfl hne
      exact hx.trans_lt hxb
  have hτ : ∀ j, k + 1 ≤ j → j ≤ k + (K - k) → t j = b := by
    intro j h1 h2
    refine le_antisymm (hbK ▸ hc.mono (by omega)) ?_
    rcases hbrk j (by omega) (by omega) with h | h
    · exact absurd (hle j (by omega) h) (by omega)
    · exact h
  -- the multiplicity of `b` is the length of its run
  have hcard : knotMult t m n b = K - k := by
    unfold knotMult
    rw [show (Finset.Ico m n).filter (fun j => t j = b) = Finset.Ioc k K from ?_, Nat.card_Ioc]
    ext j'
    simp only [mem_filter, Finset.mem_Ico, Finset.mem_Ioc]
    constructor
    · rintro ⟨⟨h1, h2⟩, h3⟩
      refine ⟨?_, ?_⟩
      · by_contra h
        have : t j' ≤ t k := hc.mono (not_lt.1 h)
        linarith
      · have h4 : j' ≤ spanIdx t n b := Nat.le_findGreatest (show j' ≤ n - 1 by omega) h3.le
        omega
    · rintro ⟨h1, h2⟩
      exact ⟨⟨by omega, by omega⟩, hτ j' (by omega) (by omega)⟩
  have hμ : K - k + 1 + j ≤ m := by rw [← hcard]; omega
  -- the span at `b` is not empty
  have hK1 : b < t (K + 1) := by
    rcases Nat.lt_or_ge (K + 1) n with h | h
    · have hlt' : Nat.findGreatest (fun k => t k ≤ b) (n - 1) < K + 1 := by
        rw [show Nat.findGreatest (fun k => t k ≤ b) (n - 1) = K from hK]
        omega
      exact lt_of_not_ge fun h' => Nat.findGreatest_is_greatest hlt' (by omega) h'
    · rw [hc.high _ h, ← hbK]
      exact hinner.2
  have := iterate_derivative_bsplinePoly_jump_eq hc.mono hkb hτ (by omega)
    (by rw [show k + (K - k) = K by omega, hbK]; exact hK1) j m hμ i
  rwa [show k + (K - k) = K by omega, eq_comm] at this

/-- Agreement with multiplicities passes to a combination. -/
theorem agreeMult_combo {ι : Type*} {s : Finset ι} {β : ι → ℝ} {c : ι → PiecewisePoly}
    {μ : ℝ → ℕ} (h : ∀ i ∈ s, (c i).AgreeMult m μ) :
    (PiecewisePoly.combo s β c).AgreeMult m μ := by
  intro x b hxb hgap j hj
  simp only [PiecewisePoly.combo, iterate_derivative_sum, iterate_derivative_C_mul,
    Polynomial.eval_finsetSum, Polynomial.eval_mul, Polynomial.eval_C]
  refine Finset.sum_congr rfl fun i hi => ?_
  rw [h i hi x b hxb (fun d hd => hgap d (mem_biUnion.2 ⟨i, hi, hd⟩)) j hj]

/-- **S124b (a).** The draw lies in the space of order `m` with the interior multiplicities. -/
theorem clampedDraw_inSpace_mult (hc : ClampedKnots t m n lo hi)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) (β : ℕ → ℝ) :
    (clampedDraw t m n β).InSpace m (knotMult t m n) := by
  have hm1 := hc.order_pos
  refine ⟨fun x => ?_, fun b hb => ?_, agreeMult_combo fun i _ => clampedCurve_agreeMult hc i⟩
  · have h := (PiecewisePoly.degreeLE_combo (s := (univ : Finset (Fin n)))
      (β := fun i : Fin n => β i) fun i _ => (clampedCurve_spec hc i).2.1) x
    exact lt_of_le_of_lt h (by omega)
  · rw [clampedDraw_breaks hc β, interiorKnots_eq_image] at hb
    obtain ⟨j, hj, rfl⟩ := mem_image.1 hb
    exact ⟨card_pos.2 ⟨j, mem_filter.2 ⟨hj, rfl⟩⟩, (knotMult_le hc hmult _).trans (by omega)⟩

/-! ### The first and last spans, and the ends -/

theorem span_first (hc : ClampedKnots t m n lo hi) : t (m - 1) < t m := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  rw [hc.low (m - 1) (by omega)]
  rcases Nat.lt_or_ge m n with h | h
  · exact (hc.inner m le_rfl h).1
  · rw [hc.high m h]; exact hc.lo_lt_hi

theorem span_last (hc : ClampedKnots t m n lo hi) : t (n - 1) < t n := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  rw [hc.high n le_rfl]
  rcases Nat.lt_or_ge (n - 1) m with h | h
  · rw [hc.low _ h]; exact hc.lo_lt_hi
  · exact (hc.inner (n - 1) h (by omega)).2

/-- `dvd_bsplinePoly_lo` at any interior multiplicities: on the first span, the B-spline `i` of
order `j` vanishes at `lo` to order `i + j − m`. -/
theorem dvd_bsplinePoly_lo' (hc : ClampedKnots t m n lo hi) :
    ∀ j, 1 ≤ j → ∀ i, (X - C lo) ^ (i + j - m) ∣ bsplinePoly t j i (m - 1) := by
  have hm := hc.order_pos
  have hmn := hc.order_le
  have hspan : t (m - 1) < t (m - 1 + 1) := by
    rw [show m - 1 + 1 = m by omega]; exact span_first hc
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

/-- `dvd_bsplinePoly_hi` at any interior multiplicities: on the last span, the B-spline `i` of
order `j` vanishes at `hi` to order `n − 1 − i`. -/
theorem dvd_bsplinePoly_hi' (hc : ClampedKnots t m n lo hi) :
    ∀ j, 1 ≤ j → ∀ i, (X - C hi) ^ (n - 1 - i) ∣ bsplinePoly t j i (n - 1) := by
  have hm := hc.order_pos
  have hmn := hc.order_le
  have hspan : t (n - 1) < t (n - 1 + 1) := by
    rw [show n - 1 + 1 = n by omega]; exact span_last hc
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

theorem le_rootMultiplicity_lo' (hc : ClampedKnots t m n lo hi) {β : ℕ → ℝ} {l : ℕ}
    (hl : ∀ i, i < l → β i = 0) (hQ : drawPiece t m n β (m - 1) ≠ 0) :
    l ≤ (drawPiece t m n β (m - 1)).rootMultiplicity lo := by
  rw [le_rootMultiplicity_iff hQ]
  refine dvd_sum fun i _ => ?_
  by_cases hil : i < l
  · rw [hl i hil, C_0, zero_mul]; exact dvd_zero _
  · exact dvd_mul_of_dvd_right ((pow_dvd_pow _ (by omega)).trans
      (dvd_bsplinePoly_lo' hc m hc.order_pos i)) _

theorem le_rootMultiplicity_hi' (hc : ClampedKnots t m n lo hi) {β : ℕ → ℝ} {r : ℕ}
    (hr : ∀ i, r < i → β i = 0) (hQ : drawPiece t m n β (n - 1) ≠ 0) :
    n - 1 - r ≤ (drawPiece t m n β (n - 1)).rootMultiplicity hi := by
  rw [le_rootMultiplicity_iff hQ]
  refine dvd_sum fun i _ => ?_
  by_cases hir : r < i
  · rw [hr i hir, C_0, zero_mul]; exact dvd_zero _
  · exact dvd_mul_of_dvd_right ((pow_dvd_pow _ (by omega)).trans
      (dvd_bsplinePoly_hi' hc m hc.order_pos i)) _

/-- The B-splines after the first vanish at `lo`, at any interior multiplicities. -/
theorem bspline_at_lo' (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m) {j : ℕ} (hj : 1 ≤ j) :
    bspline t m j lo = 0 := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  have hspan : lo < t (m - 1 + 1) := by
    rw [show m - 1 + 1 = m by omega, ← hc.low (m - 1) (by omega)]; exact span_first hc
  rcases Nat.lt_or_ge j m with hjm | hjm
  · have hd := dvd_bsplinePoly_lo' hc m hm1 j
    rw [show j + m - m = j by omega] at hd
    rw [← eval_bsplinePoly hc.mono (k := m - 1) ⟨by rw [hc.low (m - 1) (by omega)], hspan⟩ m j]
    obtain ⟨q, hq⟩ := hd
    rw [hq, eval_mul, eval_pow, eval_sub, eval_X, eval_C, sub_self, zero_pow (by omega), zero_mul]
  · refine bspline_eq_zero_of_not_mem hc.mono fun h => ?_
    have : t m ≤ t j := hc.mono hjm
    rw [show m - 1 + 1 = m by omega] at hspan
    linarith [h.1]

/-- The first B-spline is `1` at `lo`, at any interior multiplicities. -/
theorem bspline_zero_at_lo' (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m) :
    bspline t m 0 lo = 1 := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  have hsum : ∑ j ∈ range n, bspline t m j lo = 1 := by
    rw [range_eq_Ico]
    refine sum_bspline_Ico hc.mono m hm1 0 n lo ?_ ?_
    · rw [zero_add, hc.low (m - 1) (by omega)]
    · rw [hc.high n le_rfl]; exact hc.lo_lt_hi
  rwa [sum_eq_single 0 (fun b _ hb => bspline_at_lo' hc hm (by omega))
    (fun h => absurd (mem_range.2 (by omega)) h)] at hsum

/-- With no `m` equal interior knots, only the first support is closed at its left end. -/
theorem closed_eq_zero' (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) {i : ℕ} (hin : i < n)
    (hcl : t i = t (i + m - 1)) : i = 0 := by
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  by_contra hi0
  rcases Nat.lt_or_ge i m with him | him
  · have h1 : t i = lo := hc.low i him
    have h2 : t m ≤ t (i + m - 1) := hc.mono (by omega)
    have h3 := span_first hc
    rw [hc.low (m - 1) (by omega)] at h3
    linarith
  · rcases Nat.lt_or_ge n (i + m) with h | h
    · have h1 : t (i + m - 1) = hi := hc.high _ (by omega)
      have h2 := (hc.inner i him hin).2
      linarith
    · have := hmult i him h
      linarith

/-- The pieces of a block's draw vanish on the nonempty spans outside the block. -/
theorem drawPiece_eq_zero_out' (hc : ClampedKnots t m n lo hi) {β : ℕ → ℝ} {l r : ℕ}
    (hl : ∀ i, i < l → β i = 0) (hr : ∀ i, r < i → β i = 0) {k : ℕ} (hspan : t k < t (k + 1))
    (hout : k < l ∨ r + m ≤ k) : drawPiece t m n β k = 0 := by
  refine sum_eq_zero fun i _ => ?_
  by_cases hil : i < l
  · rw [hl i hil, C_0, zero_mul]
  by_cases hir : r < i
  · rw [hr i hir, C_0, zero_mul]
  rw [bsplinePoly_eq_zero_of_inactive hc.mono hspan fun h => by omega, mul_zero]

/-- The multiplicities over the interior knots in a set count the interior indices there. -/
theorem sum_knotMult_filter (P : ℝ → Prop) [DecidablePred P] :
    ∑ c ∈ (interiorKnots t m n).filter P, knotMult t m n c =
      ((Finset.Ico m n).filter (fun j => P (t j))).card := by
  have hfilt : (interiorKnots t m n).filter P =
      ((Finset.Ico m n).filter (fun j => P (t j))).image t := by
    rw [interiorKnots_eq_image]
    ext c
    simp only [mem_filter, mem_image]
    constructor
    · rintro ⟨⟨j, hj, rfl⟩, h⟩; exact ⟨j, ⟨hj, h⟩, rfl⟩
    · rintro ⟨j, ⟨hj, h⟩, rfl⟩; exact ⟨⟨j, hj, rfl⟩, h⟩
  rw [hfilt, card_eq_sum_card_image t]
  refine sum_congr rfl fun b hb => ?_
  obtain ⟨j₀, hj₀, rfl⟩ := mem_image.1 hb
  have hP := (mem_filter.1 hj₀).2
  unfold knotMult
  congr 1
  ext j
  simp only [mem_filter]
  constructor
  · rintro ⟨hj, h⟩; exact ⟨⟨hj, by rw [h]; exact hP⟩, h⟩
  · rintro ⟨⟨hj, -⟩, h⟩; exact ⟨hj, h⟩

/-! ### S124b (c): the count on a block -/

/-- **S124b (c), the count on a block.** On clamped knots of order `m ≥ 2` with no `m` equal
interior knots, let `β` vanish off `[l, r]`, its draw's pieces be nonzero on the nonempty spans from
`l` to `r + m − 1`, the span `r + m` be nonempty when it is interior, and `l₀` be the first index
of `t_l`'s run. Then the zeros `Z` strictly between `t_l` and `t_{r+m}` number at most `r − l`
where `l < m`, and at most `r − l₀` where `l ≥ m`. -/
theorem block_count_mult (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) {β : ℕ → ℝ} {l r l₀ : ℕ}
    (hlr : l ≤ r) (hrn : r ≤ n - 1) (hl : ∀ i, i < l → β i = 0) (hr : ∀ i, r < i → β i = 0)
    (hQ : ∀ k, m - 1 ≤ k → k ≤ n - 1 → t k < t (k + 1) → l ≤ k → k ≤ r + m - 1 →
      drawPiece t m n β k ≠ 0)
    (hrspan : r + m ≤ n - 1 → t (r + m) < t (r + m + 1))
    (hl₀ : l₀ ≤ l) (hl₀v : t l₀ = t l) (hl₀lt : ∀ j, j < l₀ → t j < t l)
    (Z : Finset ℝ) (hZ : ∀ z ∈ Z, t l < z ∧ z < t (r + m) ∧ (clampedDraw t m n β).eval z = 0) :
    Z.card + (if l < m then l else l₀) ≤ r := by
  classical
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  have hlo : ∀ i, i < m → t i = lo := fun i hi => hc.low i hi
  have hhi : ∀ i, n ≤ i → t i = hi := fun i hi => hc.high i hi
  set g := clampedDraw t m n β with hg
  have hspace := clampedDraw_inSpace_mult hc hmult β
  have hbr := clampedDraw_breaks hc β
  have hbrI : ∀ c ∈ g.breaks, ∃ j, m ≤ j ∧ j ≤ n - 1 ∧ c = t j := fun c hc' => by
    rw [hbr] at hc'
    obtain ⟨j, hj, rfl⟩ := mem_image.1 hc'
    obtain ⟨hjn, hmj⟩ := mem_filter.1 hj
    exact ⟨j, hmj, by have := mem_range.1 hjn; omega, rfl⟩
  -- the pieces on `[lo, hi)`
  have hpx : ∀ x, lo ≤ x → x < hi → t (spanIdx t n x) ≤ x ∧ x < t (spanIdx t n x + 1) ∧
      m - 1 ≤ spanIdx t n x ∧ spanIdx t n x ≤ n - 1 ∧
        g.piece x = drawPiece t m n β (spanIdx t n x) := by
    intro x h1 h2
    obtain ⟨ha, hb⟩ := spanIdx_spec hc ⟨h1, h2⟩
    have hk1 := le_spanIdx hc h1
    have hk2 : spanIdx t n x ≤ n - 1 := Nat.findGreatest_le _
    exact ⟨ha, hb, hk1, hk2, clampedDraw_piece hc β hk1 hk2 ⟨ha, hb⟩⟩
  have hQ0 : ∀ k, t k < t (k + 1) → (k < l ∨ r + m ≤ k) → drawPiece t m n β k = 0 :=
    fun k hk hout => drawPiece_eq_zero_out' hc hl hr hk hout
  have hlo_lt : ∀ j, m ≤ j → j ≤ n - 1 → lo < t j := fun j h1 h2 =>
    (hc.inner j h1 (by omega)).1
  have hlt_hi : ∀ j, m ≤ j → j ≤ n - 1 → t j < hi := fun j h1 h2 =>
    (hc.inner j h1 (by omega)).2
  have hlo_nb : lo ∉ g.breaks := fun h => by
    obtain ⟨j, hj1, hj2, hj⟩ := hbrI lo h; exact (hlo_lt j hj1 hj2).ne hj
  have hhi_nb : hi ∉ g.breaks := fun h => by
    obtain ⟨j, hj1, hj2, hj⟩ := hbrI hi h; exact (hlt_hi j hj1 hj2).ne' hj
  have htl_lo : lo ≤ t l := by rw [← hlo 0 (by omega)]; exact hc.mono (Nat.zero_le _)
  have htr_hi : t (r + m) ≤ hi := by rw [← hhi (n + m) (by omega)]; exact hc.mono (by omega)
  have htr_lo : lo < t (r + m) := by
    rcases Nat.lt_or_ge (r + m) n with h | h
    · exact hlo_lt _ (by omega) (by omega)
    · rw [hhi _ h]; exact hc.lo_lt_hi
  -- `t_l < t_{r+m}`, since no `m + 1` knots are equal
  have htlr : t l < t (r + m) := by
    rcases Nat.lt_or_ge l m with hlm | hlm
    · rw [hlo l hlm]; exact htr_lo
    · by_contra hge
      have heq : t l = t (r + m) := le_antisymm (hc.mono (by omega)) (not_lt.1 hge)
      rcases Nat.lt_or_ge (r + m) n with h | h
      · have h1 := hmult l hlm (by omega)
        have h2 : t (l + m - 1) ≤ t (r + m) := hc.mono (by omega)
        linarith
      · rw [hhi _ h] at heq; exact (hlt_hi l hlm (by omega)).ne heq
  -- the span just left of `t_{r+m}`
  obtain ⟨k', hk'1, hk'2, hk'3, hk'4⟩ := exists_span_left hc htr_lo htr_hi
  have hk'l : l ≤ k' := by
    by_contra h
    have : t (k' + 1) ≤ t l := hc.mono (by omega)
    linarith
  have hk'r : k' ≤ r + m - 1 := by
    by_contra h
    have : t (r + m) ≤ t k' := hc.mono (by omega)
    linarith
  have hk'span : t k' < t (k' + 1) := lt_of_lt_of_le hk'3 hk'4
  have hQk' := hQ k' hk'1 hk'2 hk'span hk'l hk'r
  -- the curve is not zero
  have hne : ∃ x, g.eval x ≠ 0 := by
    obtain ⟨x, hx, hxr⟩ := (Set.Ico_infinite hk'span).exists_notMem_finset
      (drawPiece t m n β k').roots.toFinset
    refine ⟨x, ?_⟩
    rw [PiecewisePoly.eval, clampedDraw_piece hc β hk'1 hk'2 hx]
    intro h0
    exact hxr (Multiset.mem_toFinset.2 ((mem_roots hQk').2 h0))
  -- Theorem 4.53 bounds the count by `n − 1`
  have h453 : g.zeroCount m (knotMult t m n) ≤ m + (∑ b ∈ g.breaks, knotMult t m n b) - 1 :=
    PiecewisePoly.zeroCount_le_of_inSpace (by omega : 1 ≤ m) hspace hne
  have hK : ∑ b ∈ g.breaks, knotMult t m n b = n - m := by rw [hbr]; exact sum_knotMult
  have hub : g.zeroCount m (knotMult t m n) ≤ n - 1 := by omega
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
      obtain ⟨hka, hkb, hkm, hkn, hR⟩ := hpx x hxlo.le hxhi
      have hkl : l ≤ spanIdx t n x := by
        by_contra h
        have : t (spanIdx t n x + 1) ≤ t l := hc.mono (by omega)
        linarith
      have hkr : spanIdx t n x ≤ r + m - 1 := by
        by_contra h
        have : t (r + m) ≤ t (spanIdx t n x) := hc.mono (by omega)
        linarith
      have hRne : g.piece x ≠ 0 := by
        rw [hR]; exact hQ _ hkm hkn (lt_of_le_of_lt hka hkb) hkl hkr
      obtain ⟨j, hj1, hj2, hj3, hj4⟩ := exists_span_left hc hxlo hxhi.le
      have hL : g.leftPiece x = drawPiece t m n β j :=
        clampedDraw_leftPiece hc β hj1 hj2 hj3 hj4
      have hjl : l ≤ j := by
        by_contra h
        have : t (j + 1) ≤ t l := hc.mono (by omega)
        linarith
      have hjr : j ≤ r + m - 1 := by
        by_contra h
        have : t (r + m) ≤ t j := hc.mono (by omega)
        linarith
      refine ⟨hRne, by rw [hL]; exact hQ j hj1 hj2 (lt_of_lt_of_le hj3 hj4) hjl hjr, ?_⟩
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
        · have hsp : t (m - 1) < t (m - 1 + 1) := by
            rw [show m - 1 + 1 = m by omega]; exact span_first hc
          have hR : g.piece x = drawPiece t m n β (m - 1) :=
            clampedDraw_piece hc β le_rfl (by omega)
              ⟨by rw [hlo (m - 1) (by omega)], by rw [← hlo (m - 1) (by omega)]; exact hsp⟩
          have hQne := hQ (m - 1) le_rfl (by omega) hsp (by omega) (by omega)
          refine ⟨by rw [hR]; exact hQne, by rw [g.leftPiece_eq_of_notMem hlo_nb, hR]; exact hQne,
            ?_⟩
          rw [hR]
          exact le_rootMultiplicity_lo' hc hl hQne
        · omega
      · -- the root at `hi`
        simp only [hw, if_neg hxZ, if_neg hlohi.symm, if_true] at hwx ⊢
        split_ifs at hwx ⊢ with hcr
        · have hsp : t (n - 1) < t (n - 1 + 1) := by
            rw [show n - 1 + 1 = n by omega]; exact span_last hc
          have hR : g.piece x = drawPiece t m n β (n - 1) := clampedDraw_piece_high hc β le_rfl
          have hQne := hQ (n - 1) (by omega) le_rfl hsp (by omega) (by omega)
          refine ⟨by rw [hR]; exact hQne, by rw [g.leftPiece_eq_of_notMem hhi_nb, hR]; exact hQne,
            ?_⟩
          rw [hR]
          exact le_rootMultiplicity_hi' hc hr hQne
        · omega
  -- (2) the left end, when the block starts at an interior knot: it counts `l₀`
  have h2 : m ≤ l → l₀ ≤ g.leftEndMult m (knotMult t m n) := fun hml => by
    have htm : t m ∈ g.breaks := by rw [hbr]; exact mem_interiorKnots le_rfl (by omega)
    have hlow : g.piece g.lowPoint = 0 := by
      rw [clampedDraw_piece_low hc β (g.lowPoint_lt htm)]
      exact hQ0 (m - 1) (by rw [show m - 1 + 1 = m by omega]; exact span_first hc)
        (Or.inl (by omega))
    have htlb : t l ∈ g.breaks := by rw [hbr]; exact mem_interiorKnots hml (by omega)
    obtain ⟨ha, hb, hkm, hkn, hR⟩ := hpx (t l) htl_lo (hlt_hi l hml (by omega))
    have hKl : l ≤ spanIdx t n (t l) := Nat.le_findGreatest (by omega) le_rfl
    have hKr : spanIdx t n (t l) ≤ r + m - 1 := by
      by_contra h
      have : t (r + m) ≤ t (spanIdx t n (t l)) := hc.mono (by omega)
      linarith
    have hq0 : g.piece (t l) ≠ 0 := by
      rw [hR]; exact hQ _ hkm hkn (lt_of_le_of_lt ha hb) hKl hKr
    have hmin : ∀ c ∈ g.breaks, g.piece c ≠ 0 → t l ≤ c := fun c hcb hc0 => by
      by_contra hlt
      obtain ⟨j, hj1, hj2, rfl⟩ := hbrI c hcb
      obtain ⟨ha', hb', hkm', hkn', hR'⟩ := hpx (t j) (hlo_lt j hj1 hj2).le (hlt_hi j hj1 hj2)
      have hKj : spanIdx t n (t j) < l := by
        by_contra h
        have : t l ≤ t (spanIdx t n (t j)) := hc.mono (by omega)
        linarith
      exact hc0 (by rw [hR']; exact hQ0 _ (lt_of_le_of_lt ha' hb') (Or.inl hKj))
    have hl0m : m ≤ l₀ := by
      by_contra h
      rw [hlo l₀ (by omega)] at hl₀v
      exact (hlo_lt l hml (by omega)).ne hl₀v
    rw [g.leftEndMult_eq hlow htlb hq0 hmin, hbr, sum_knotMult_filter]
    have hset : (Finset.Ico m n).filter (fun j => t j < t l) = Finset.Ico m l₀ := by
      ext j
      simp only [mem_filter, Finset.mem_Ico]
      constructor
      · rintro ⟨⟨h1, h2⟩, h3⟩
        refine ⟨h1, ?_⟩
        by_contra h
        have : t l₀ ≤ t j := hc.mono (not_lt.1 h)
        linarith
      · rintro ⟨h1, h2⟩
        exact ⟨⟨h1, by omega⟩, hl₀lt j h2⟩
    rw [hset, Nat.card_Ico]
    omega
  -- (3) the right end, when the block ends at an interior knot
  have h3 : r + m ≤ n - 1 → n - 1 - r ≤
      ∑ p ∈ g.breaks.filter (fun p => g.leftPiece p ≠ 0 ∧ g.piece p = 0),
        g.intervalMult m (knotMult t m n) p := fun hrm => by
    have hsp := hrspan hrm
    have hpR : g.piece (t (r + m)) = drawPiece t m n β (r + m) :=
      clampedDraw_piece hc β (by omega) hrm ⟨le_rfl, hsp⟩
    have hp : t (r + m) ∈ g.breaks.filter (fun p => g.leftPiece p ≠ 0 ∧ g.piece p = 0) := by
      refine mem_filter.2 ⟨by rw [hbr]; exact mem_interiorKnots (by omega) (by omega), ?_, ?_⟩
      · rw [clampedDraw_leftPiece hc β hk'1 hk'2 hk'3 hk'4]; exact hQk'
      · rw [hpR]; exact hQ0 _ hsp (Or.inr le_rfl)
    refine le_trans ?_ (single_le_sum (fun _ _ => Nat.zero_le _) hp)
    have hnone : ∀ c ∈ g.breaks, t (r + m) < c → g.piece c = 0 := fun c hcb hc3 => by
      obtain ⟨j, hj1, hj2, rfl⟩ := hbrI c hcb
      obtain ⟨ha', hb', hkm', hkn', hR'⟩ := hpx (t j) (hlo_lt j hj1 hj2).le (hlt_hi j hj1 hj2)
      have hKj : r + m ≤ spanIdx t n (t j) := by
        by_contra h
        have : t (spanIdx t n (t j) + 1) ≤ t (r + m) := hc.mono (by omega)
        linarith
      rw [hR']; exact hQ0 _ (lt_of_le_of_lt ha' hb') (Or.inr hKj)
    rw [g.intervalMult_eq_of_none hnone, hbr, sum_knotMult_filter]
    have hset : (Finset.Ico m n).filter (fun j => t (r + m) < t j) =
        Finset.Ico (r + m + 1) n := by
      ext j
      simp only [mem_filter, Finset.mem_Ico]
      constructor
      · rintro ⟨⟨h1, h2⟩, h3⟩
        refine ⟨?_, h2⟩
        by_contra h
        have : t j ≤ t (r + m) := hc.mono (by omega)
        linarith
      · rintro ⟨h1, h2⟩
        exact ⟨⟨by omega, h2⟩, lt_of_lt_of_le hsp (hc.mono (by omega))⟩
    rw [hset, Nat.card_Ico]
    omega
  -- the count
  unfold PiecewisePoly.zeroCount at hub
  rcases Nat.lt_or_ge l m with hA | hA <;> rcases Nat.lt_or_ge (n - 1) (r + m) with hB | hB
  · rw [if_pos hA]; split_ifs at h1 <;> omega
  · have := h3 hB; rw [if_pos hA]; split_ifs at h1 <;> omega
  · have := h2 hA; rw [if_neg (not_lt.2 hA)]; split_ifs at h1 <;> omega
  · have := h2 hA; have := h3 hB; rw [if_neg (not_lt.2 hA)]; split_ifs at h1 <;> omega

/-! ### S124b (d): the case split -/

/-- **S124b (d), the case split on the first `n'` sites.** With no `m` equal interior knots, a
nonzero combination of the B-splines, zero from `n'` on, does not vanish at `n'` strictly increasing
sites each in its support, for `n − 1 ≤ n' ≤ n`. -/
theorem null_combination_false_mult (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) {n' : ℕ} (hn' : n' ≤ n)
    (hn'1 : n - 1 ≤ n') (β : ℕ → ℝ) (hβn : ∀ i, n' ≤ i → β i = 0) (hex : ∃ l, β l ≠ 0)
    (sN : ℕ → ℝ) (hsNmono : ∀ i j, i < j → j < n' → sN i < sN j)
    (hsup : ∀ i, i < n' → (t i < sN i ∨ (t i = t (i + m - 1) ∧ t i = sN i)) ∧ sN i < t (i + m))
    (hrow : ∀ i, i < n' → ∑ k ∈ range n, β k * bspline t m k (sN i) = 0) : False := by
  classical
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  have hβN : ∀ i, n ≤ i → β i = 0 := fun i hi => hβn i (by omega)
  set l := Nat.find hex with hl
  have hβl : β l ≠ 0 := Nat.find_spec hex
  have hlt : ∀ i, i < l → β i = 0 := fun i hi => by
    by_contra h; exact Nat.find_min hex hi h
  have hln : l < n' := by by_contra h; exact hβl (hβn l (by omega))
  -- a site lies strictly right of its support's left end, but the first may sit at `lo`
  have hstrict : ∀ i, i < n' → 1 ≤ i → t i < sN i := fun i hi h1 => by
    rcases (hsup i hi).1 with h | ⟨hcl, -⟩
    · exact h
    · exact absurd (closed_eq_zero' hc hm hmult (by omega) hcl) (by omega)
  have htl : t l < sN l := by
    rcases (hsup l hln).1 with h | ⟨hcl, heq⟩
    · exact h
    · exfalso
      have hl0 : l = 0 := closed_eq_zero' hc hm hmult (by omega) hcl
      have hs0 : sN 0 = lo := by rw [← hl0, ← heq, hl0]; exact hc.low 0 (by omega)
      have h := hrow 0 (by omega)
      rw [hs0, sum_eq_single 0
        (fun b _ hb => by rw [bspline_at_lo' hc hm (by omega), mul_zero])
        (fun h => absurd (mem_range.2 (by omega)) h), bspline_zero_at_lo' hc hm, mul_one] at h
      exact hβl (hl0 ▸ h)
  -- `r`, the first index from `l` on at which the draw vanishes on a nonempty span, or `n' − 1`
  have hexr : ∃ j, l ≤ j ∧ ((j + m ≤ n - 1 ∧ t (j + m) < t (j + m + 1) ∧
      drawPiece t m n β (j + m) = 0) ∨ j = n' - 1) := ⟨n' - 1, by omega, Or.inr rfl⟩
  set r := Nat.find hexr with hr
  obtain ⟨hlr, hrcase⟩ := Nat.find_spec hexr
  have hrmin : ∀ j, j < r → ¬ (l ≤ j ∧ ((j + m ≤ n - 1 ∧ t (j + m) < t (j + m + 1) ∧
      drawPiece t m n β (j + m) = 0) ∨ j = n' - 1)) := fun j hj => Nat.find_min hexr hj
  have hrn : r ≤ n' - 1 := Nat.find_min' hexr ⟨by omega, Or.inr rfl⟩
  have hafter : ∀ i, r < i → i ≤ r + m → β i = 0 := fun i hi1 hi2 => by
    rcases hrcase with ⟨hrm, hspan, hQr⟩ | hrn1
    · exact local_independence hc.mono hspan m hm1 n β hβN hQr i (by omega) hi2
    · exact hβn i (by omega)
  have hrspan : r + m ≤ n - 1 → t (r + m) < t (r + m + 1) := fun hrm => by
    rcases hrcase with ⟨-, hspan, -⟩ | hrn1
    · exact hspan
    · omega
  -- the block
  set γ : ℕ → ℝ := fun i => if i ≤ r then β i else 0 with hγ
  have hγl : ∀ i, i < l → γ i = 0 := fun i hi => by
    simp only [hγ]; split_ifs <;> simp [hlt i hi]
  have hγr : ∀ i, r < i → γ i = 0 := fun i hi => by
    simp only [hγ]; rw [if_neg (by omega)]
  have hpieces : ∀ k, t k < t (k + 1) → k ≤ r + m - 1 →
      drawPiece t m n γ k = drawPiece t m n β k := fun k hspan hk3 => by
    refine sum_congr rfl fun i _ => ?_
    by_cases hir : i ≤ r
    · simp only [hγ, if_pos hir]
    · by_cases hirm : i ≤ r + m
      · simp only [hγ, if_neg hir, hafter i (by omega) hirm, C_0, zero_mul]
      · rw [bsplinePoly_eq_zero_of_inactive hc.mono hspan fun h => by omega, mul_zero, mul_zero]
  have hQγ : ∀ k, m - 1 ≤ k → k ≤ n - 1 → t k < t (k + 1) → l ≤ k → k ≤ r + m - 1 →
      drawPiece t m n γ k ≠ 0 := fun k hk1 hk2 hspan hk3 hk4 => by
    rw [hpieces k hspan hk4]
    intro h0
    by_cases hkl : k ≤ l + m - 1
    · exact hβl (local_independence hc.mono hspan m hm1 n β hβN h0 l (by omega) hk3)
    · exact hrmin (k - m) (by omega) ⟨by omega, Or.inl ⟨by omega,
        by rw [show k - m + m = k by omega]; exact hspan,
        by rw [show k - m + m = k by omega]; exact h0⟩⟩
  -- `l₀`, the first index of `t_l`'s run
  have hexl : ∃ j, t j = t l := ⟨l, rfl⟩
  set l₀ := Nat.find hexl with hl₀def
  have hl₀v : t l₀ = t l := Nat.find_spec hexl
  have hl₀le : l₀ ≤ l := Nat.find_min' hexl rfl
  have hl₀lt : ∀ j, j < l₀ → t j < t l := fun j hj =>
    lt_of_le_of_ne (hl₀v ▸ hc.mono hj.le) (Nat.find_min hexl hj)
  -- the sites from `l` (from `l₀` when `l ≥ m`) to `r` are zeros of the block's draw
  set lb := if l < m then l else l₀ with hlb
  have hlbl : lb ≤ l := by simp only [hlb]; split_ifs <;> omega
  have htlb : t l < sN lb := by
    simp only [hlb]
    split_ifs with hlm
    · exact htl
    · have hl0m : m ≤ l₀ := by
        by_contra h
        rw [hc.low l₀ (by omega)] at hl₀v
        exact (hc.inner l (not_lt.1 hlm) (by omega)).1.ne hl₀v
      rw [← hl₀v]; exact hstrict l₀ (by omega) (by omega)
  set Z := (Finset.Icc lb r).image sN with hZdef
  have hZcard : Z.card = r - lb + 1 := by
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
    have hin : i < n' := by omega
    have h1 : t l < sN i := by
      rcases Nat.eq_or_lt_of_le hli with h | h
      · rw [← h]; exact htlb
      · exact htlb.trans (hsNmono lb i h hin)
    have h2 : sN i < t (r + m) := (hsup i hin).2.trans_le (hc.mono (by omega))
    refine ⟨h1, h2, ?_⟩
    have hzI : sN i ∈ Set.Icc lo hi := ⟨hlolo.trans h1.le, (h2.trans_le htrhi).le⟩
    have hzn : sN i ≠ t n := by rw [hc.high n le_rfl]; exact (h2.trans_le htrhi).ne
    rw [clampedDraw_eval hc γ hzI,
      Fin.sum_univ_eq_sum_range (fun k => γ k * clamped t m n k (sN i)), ← hrow i hin]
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
  have := block_count_mult hc hm hmult hlr (by omega) hγl hγr hQγ hrspan hl₀le hl₀v hl₀lt Z hZ
  rw [← hlb] at this
  omega

/-! ### S124b (e): Theorem 4.61 and the premise -/

/-- **S124b, Theorem 4.61 at repeated interior knots.** On clamped knots of order `m ≥ 2` with no
`m` equal interior knots, strictly increasing sites, each in its B-spline's support as `InSupport`
has it, give a nonsingular collocation matrix: `h461` at those multiplicities. -/
theorem h461_clamped_mult (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) (s : Fin n → ℝ) (hs : StrictMono s)
    (hsite : ∀ k, InSupport (fun j : Fin n => t j = t (j + m - 1)) (fun j => t j)
      (fun j => t (j + m)) k (s k)) :
    (Matrix.of fun i j : Fin n => bspline t m j (s i)).det ≠ 0 := by
  classical
  intro hdet
  obtain ⟨c, hc0, hcM⟩ := Matrix.exists_mulVec_eq_zero_iff.2 hdet
  set β : ℕ → ℝ := toNat c with hβ
  have hβc : ∀ i : Fin n, β i = c i := fun i => by simp [hβ, toNat, i.isLt]
  have hrowF : ∀ i : Fin n, ∑ k ∈ range n, β k * bspline t m k (s i) = 0 := fun i => by
    rw [← Fin.sum_univ_eq_sum_range (fun k => β k * bspline t m k (s i))]
    have h := congrFun hcM i
    simp only [Matrix.mulVec, dotProduct, Matrix.of_apply, Pi.zero_apply] at h
    rw [← h]
    exact sum_congr rfl fun j _ => by rw [hβc, mul_comm]
  have hex : ∃ l, β l ≠ 0 := by
    by_contra h
    push Not at h
    exact hc0 (funext fun i => by rw [← hβc]; exact h i)
  refine null_combination_false_mult hc hm hmult le_rfl (by omega) β
    (fun i hi' => by simp [hβ, toNat, show ¬ i < n by omega]) hex
    (fun i => if h : i < n then s ⟨i, h⟩ else 0) (fun i j hij hjn => ?_) (fun i hi' => ?_)
    (fun i hi' => ?_)
  · simp only [dif_pos (show i < n by omega), dif_pos hjn]
    exact hs (Fin.mk_lt_mk.2 hij)
  · simp only [dif_pos hi']
    exact hsite ⟨i, hi'⟩
  · simp only [dif_pos hi']
    exact hrowF ⟨i, hi'⟩

open Classical in
/-- **S124c at S124b's multiplicities.** With no `m` equal interior knots, a design of the
B-splines on strictly increasing sites has full column rank exactly when the greedy check succeeds,
with no premise. -/
theorem fullRank_iff_greedy_clamped_mult (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) {N : ℕ} (x : Fin N → ℝ)
    (hx : StrictMono x) :
    (∀ c : Fin n → ℝ, (Matrix.of fun i (j : Fin n) => bspline t m j (x i)).mulVec c = 0 →
      c = 0) ↔
      ∀ k < n, (greedy (liftPred fun k i => InSupport (fun j : Fin n => t j = t (j + m - 1))
        (fun j => t j) (fun j => t (j + m)) k (x i)) N k).isSome := by
  classical
  refine fullRank_iff_greedy x hx (fun j y => bspline t m j y) _ _ _
    (fun a b hab => hc.mono hab) (fun a b hab => hc.mono (by have : (a : ℕ) ≤ b := hab; omega))
    (fun i μ hiμ hℓ hcl => ?_) (fun j y hy => ?_) (h461_clamped_mult hc hm hmult)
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

/-! ### The clamped design with a site at `hi`, at repeated interior knots -/

/-- At `hi` the clamped basis is the last unit vector, at any interior multiplicities. -/
theorem clamped_at_hi' (hc : ClampedKnots t m n lo hi) {j : ℕ} (hj : j < n) :
    clamped t m n j hi = if j = n - 1 then 1 else 0 := by
  have hm1 := hc.order_pos
  have hthi : hi = t n := (hc.high n le_rfl).symm
  have hP : ∀ i, i < n - 1 → (bsplinePoly t m i (n - 1)).eval hi = 0 := fun i hi' => by
    obtain ⟨q, hq⟩ := dvd_bsplinePoly_hi' hc m hm1 i
    rw [hq, Polynomial.eval_mul, Polynomial.eval_pow, Polynomial.eval_sub, Polynomial.eval_X,
      Polynomial.eval_C, sub_self, zero_pow (by omega), zero_mul]
  rw [clamped, if_pos hthi]
  split_ifs with h
  · have hsum := congrArg (Polynomial.eval hi) (sum_bsplinePoly_last hc)
    rw [Polynomial.eval_finsetSum, Polynomial.eval_one, sum_eq_single (n - 1)
      (fun b hb hbne => hP b (by have := mem_range.1 hb; omega))
      (fun h' => absurd (mem_range.2 (by omega)) h')] at hsum
    rw [h]; exact hsum
  · exact hP j (by omega)

/-- **The closer's (a) at S124b's multiplicities.** Strictly increasing sites, each in its support
with the last support closed at `hi`, give a nonsingular clamped collocation matrix. -/
theorem h461_clampedBasis_mult (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) (s : Fin n → ℝ) (hs : StrictMono s)
    (hsite : ∀ k, InSupportLR (fun j : Fin n => t j = t (j + m - 1))
      (fun j : Fin n => (j : ℕ) = n - 1) (fun j => t j) (fun j => t (j + m)) k (s k)) :
    (Matrix.of fun i j : Fin n => clamped t m n j (s i)).det ≠ 0 := by
  classical
  have hm1 := hc.order_pos
  have hmn := hc.order_le
  have hthi : t n = hi := hc.high n le_rfl
  obtain ⟨last, hlast_def⟩ : ∃ last : Fin n, (last : ℕ) = n - 1 := ⟨⟨n - 1, by omega⟩, rfl⟩
  have hle : ∀ i, s i ≤ s last := fun i =>
    hs.monotone (by rw [Fin.le_def, hlast_def]; have := i.isLt; omega)
  have hhi_last : t (last + m) = hi := by rw [hlast_def]; exact hc.high _ (by omega)
  have hlast_le : s last ≤ hi := by
    rcases (hsite last).2 with h | ⟨-, h⟩
    · exact (h.trans_eq hhi_last).le
    · exact (h.trans hhi_last).le
  by_cases hlast : s last = hi
  · intro hdet
    obtain ⟨c, hc0, hcM⟩ := Matrix.exists_mulVec_eq_zero_iff.2 hdet
    set β : ℕ → ℝ := toNat c with hβ
    have hβc : ∀ i : Fin n, β i = c i := fun i => by simp [hβ, toNat, i.isLt]
    have hrowF : ∀ i : Fin n, ∑ k ∈ range n, β k * clamped t m n k (s i) = 0 := fun i => by
      rw [← Fin.sum_univ_eq_sum_range (fun k => β k * clamped t m n k (s i))]
      have h := congrFun hcM i
      simp only [Matrix.mulVec, dotProduct, Matrix.of_apply, Pi.zero_apply] at h
      rw [← h]
      exact sum_congr rfl fun j _ => by rw [hβc, mul_comm]
    have hβlast : β (n - 1) = 0 := by
      have h := hrowF last
      rw [hlast, sum_eq_single (n - 1) (fun b hb hbne => by
          rw [clamped_at_hi' hc (mem_range.1 hb), if_neg hbne, mul_zero])
        (fun h' => absurd (mem_range.2 (by omega)) h'), clamped_at_hi' hc (by omega),
        if_pos rfl, mul_one] at h
      exact h
    have hex : ∃ l, β l ≠ 0 := by
      by_contra h
      push Not at h
      exact hc0 (funext fun i => by rw [← hβc]; exact h i)
    refine null_combination_false_mult hc hm hmult (n' := n - 1) (by omega) le_rfl β
      (fun i hi' => ?_) hex (fun i => if h : i < n then s ⟨i, h⟩ else 0) (fun i j hij hjn => ?_)
      (fun i hi' => ?_) (fun i hi' => ?_)
    · rcases Nat.eq_or_lt_of_le hi' with h | h
      · rw [← h]; exact hβlast
      · simp [hβ, toNat, show ¬ i < n by omega]
    · simp only [dif_pos (show i < n by omega), dif_pos (show j < n by omega)]
      exact hs (Fin.mk_lt_mk.2 hij)
    · simp only [dif_pos (show i < n by omega)]
      obtain ⟨h1, h2⟩ := hsite ⟨i, by omega⟩
      refine ⟨h1, ?_⟩
      rcases h2 with h2 | ⟨h3, -⟩
      · exact h2
      · exact absurd (show i = n - 1 from h3) (by omega)
    · simp only [dif_pos (show i < n by omega)]
      have hsi : s ⟨i, by omega⟩ ≠ t n := by
        rw [hthi, ← hlast]
        exact (hs (show (⟨i, by omega⟩ : Fin n) < last by rw [Fin.lt_def, hlast_def]; omega)).ne
      rw [← hrowF ⟨i, by omega⟩]
      exact sum_congr rfl fun k _ => by rw [clamped, if_neg hsi]
  · have hne : ∀ i, s i ≠ t n := fun i => by
      rw [hthi]; exact ((hle i).trans_lt (lt_of_le_of_ne hlast_le hlast)).ne
    have hM : (Matrix.of fun i j : Fin n => clamped t m n j (s i)) =
        Matrix.of fun i j : Fin n => bspline t m j (s i) := by
      ext i j; simp only [Matrix.of_apply, clamped, if_neg (hne i)]
    rw [hM]
    refine h461_clamped_mult hc hm hmult s hs fun k => ⟨(hsite k).1, ?_⟩
    rcases (hsite k).2 with h | ⟨h1, h2⟩
    · exact h
    · exfalso
      have hk : k = last := Fin.ext (h1.trans hlast_def.symm)
      rw [hk] at h2
      exact hlast (h2.trans hhi_last)

open Classical in
/-- **The closer's (b) at S124b's multiplicities.** The clamped design on strictly increasing sites
has full column rank exactly when the greedy check succeeds, with the last support closed at
`hi`; no premise, and no bound on the sites. -/
theorem fullRank_iff_greedy_clampedLR_mult (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hmult : ∀ j, m ≤ j → j + m ≤ n → t j < t (j + m - 1)) {N : ℕ} (x : Fin N → ℝ)
    (hx : StrictMono x) :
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
    (h461_clampedBasis_mult hc hm hmult)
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

/-! ### The witness: a double interior knot -/

/-- Clamped cubic knots on `[0, 1]` with the interior knot `½` doubled. -/
noncomputable def cubicKnotsDouble : ℕ → ℝ := fun k =>
  if k < 4 then 0 else if k < 6 then 1 / 2 else 1

theorem clampedKnots_cubicKnotsDouble : ClampedKnots cubicKnotsDouble 4 6 0 1 where
  mono a b hab := by
    unfold cubicKnotsDouble
    split_ifs <;> first | omega | norm_num
  order_pos := by norm_num
  order_le := by norm_num
  lo_lt_hi := one_pos
  low k hk := by simp [cubicKnotsDouble, hk]
  high k hk := by simp [cubicKnotsDouble, show ¬ k < 4 by omega, show ¬ k < 6 by omega]
  inner k h1 h2 := by
    unfold cubicKnotsDouble
    rw [if_neg (by omega), if_pos h2]
    norm_num

/-- **S124b's witness.** The clamped cubic basis with the double interior knot `½`, out of reach
of the simple-knot form, and the six sites `0 < ⅛ < ¼ < ⅜ < ⅝ < ¾`, one in each support (the first
closed at `0`): the collocation matrix is nonsingular. -/
theorem schoenberg_whitney_nonsingular_double :
    (Matrix.of fun i j : Fin 6 => bspline cubicKnotsDouble 4 j
      ((![0, 1 / 8, 1 / 4, 3 / 8, 5 / 8, 3 / 4] : Fin 6 → ℝ) i)).det ≠ 0 := by
  refine h461_clamped_mult clampedKnots_cubicKnotsDouble (by norm_num)
    (fun j h1 h2 => by omega) _ ?_ ?_
  · refine Fin.strictMono_iff_lt_succ.2 fun i => ?_
    fin_cases i
    · change (0 : ℝ) < 1 / 8; norm_num
    · change (1 / 8 : ℝ) < 1 / 4; norm_num
    · change (1 / 4 : ℝ) < 3 / 8; norm_num
    · change (3 / 8 : ℝ) < 5 / 8; norm_num
    · change (5 / 8 : ℝ) < 3 / 4; norm_num
  · intro k
    fin_cases k <;> norm_num [InSupport, cubicKnotsDouble]

/-- The double knot is not simple: `t₄ = t₅ = ½`, so stage 16's `hsimple` fails. -/
theorem cubicKnotsDouble_not_simple :
    ¬ ∀ j, 4 ≤ j → j + 2 ≤ 6 → cubicKnotsDouble j < cubicKnotsDouble (j + 1) := fun h => by
  have := h 4 le_rfl le_rfl
  norm_num [cubicKnotsDouble] at this

end Spline
