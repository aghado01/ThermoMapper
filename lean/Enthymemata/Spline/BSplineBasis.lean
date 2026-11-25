import Enthymemata.Spline.BasisPremise
import Lemmas.Spline.HatDesignRank

/-!
# The clamped B-spline basis meets the premise (S85)

Statement S85 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, after
Schumaker, *Spline Functions: Basic Theory*, §§ 4.3 and 4.4.

* `bspline t m i` (S85a): the B-spline of order `m` on the monotone knots `t`, by the recurrence
  (Theorem 4.15), order 1 the indicator of the half-open span `[tᵢ, tᵢ₊₁)`.
* `bspline_nonneg`, `bspline_eq_zero_of_not_mem` (S85b, Theorem 4.17): nonnegative, and zero
  outside `[tᵢ, tᵢ₊ₘ)`.
* `sum_bspline_Ico` (S85c, Theorem 4.20): on `[t_{a+m−1}, t_b)` the B-splines of indices `a` to
  `b − 1` sum to one.
* `bsplinePoly t m i k`: the polynomial of `bspline t m i` on the span `[t_k, t_{k+1})`, of degree
  at most `m − 1` (`eval_bsplinePoly`, `natDegree_bsplinePoly_le`).
* `ClampedKnots`, `clamped`, `clamped_premise` (S85c, S85d): on knots with `m`-fold end knots `lo`
  and `hi` the basis, closed at `hi` by the left limit (the end form of Theorem 4.13), meets
  `BasisPremise` on `[lo, hi]`, each member a curve of the carrier (`clampedCurve`).
* `bspline_one_eq`, `bspline_two_eq_hat` (S85f): at orders 1 and 2 the recurrence gives the
  indicator of the span and `Spline.hat` of `Lemmas/Spline/`.
-/

open Set Finset Polynomial

namespace Spline

variable (t : ℕ → ℝ)

/-- The weight of the recurrence: `(x − tᵢ)/(t_{i+k} − tᵢ)`, or `0` on a span of length zero. -/
noncomputable def bweight (i k : ℕ) (x : ℝ) : ℝ :=
  if t (i + k) - t i = 0 then 0 else (x - t i) / (t (i + k) - t i)

/-- **S85a, the B-spline of order `m`** on the knots `t`, by the recurrence (Theorem 4.15):
`B_{i,m} = w_{i,m−1}·B_{i,m−1} + (1 − w_{i+1,m−1})·B_{i+1,m−1}`, order 1 the indicator of the
half-open span `[tᵢ, tᵢ₊₁)`. Order 0 is the zero function. -/
noncomputable def bspline : ℕ → ℕ → ℝ → ℝ
  | 0, _, _ => 0
  | 1, i, x => if t i ≤ x ∧ x < t (i + 1) then 1 else 0
  | m + 2, i, x => bweight t i (m + 1) x * bspline (m + 1) i x +
      (1 - bweight t (i + 1) (m + 1) x) * bspline (m + 1) (i + 1) x

variable {t}

theorem bspline_one (i : ℕ) (x : ℝ) :
    bspline t 1 i x = if t i ≤ x ∧ x < t (i + 1) then 1 else 0 := rfl

theorem bspline_succ_succ (m i : ℕ) (x : ℝ) :
    bspline t (m + 2) i x = bweight t i (m + 1) x * bspline t (m + 1) i x +
      (1 - bweight t (i + 1) (m + 1) x) * bspline t (m + 1) (i + 1) x := rfl

/-- **S85b, Theorem 4.17.** For monotone knots, a B-spline of order `m ≥ 1` is nonnegative and
vanishes outside `[tᵢ, tᵢ₊ₘ)`. -/
theorem bspline_nonneg_support (ht : Monotone t) :
    ∀ m i x, 0 ≤ bspline t m i x ∧ (bspline t m i x ≠ 0 → t i ≤ x ∧ x < t (i + m)) := by
  intro m
  induction m using Nat.strong_induction_on with
  | _ m ih =>
    intro i x
    match m, ih with
    | 0, _ => simp [bspline]
    | 1, _ =>
      rw [bspline_one]
      split_ifs with h
      · exact ⟨zero_le_one, fun _ => h⟩
      · exact ⟨le_rfl, fun h' => absurd rfl h'⟩
    | m + 2, ih =>
      obtain ⟨h1n, h1s⟩ := ih (m + 1) (by omega) i x
      obtain ⟨h2n, h2s⟩ := ih (m + 1) (by omega) (i + 1) x
      rw [bspline_succ_succ]
      refine ⟨add_nonneg ?_ ?_, fun hne => ?_⟩
      · by_cases hb : bspline t (m + 1) i x = 0
        · rw [hb, mul_zero]
        obtain ⟨hx1, hx2⟩ := h1s hb
        refine mul_nonneg ?_ h1n
        unfold bweight
        split_ifs with hd
        · exact le_rfl
        · exact div_nonneg (by linarith) (by linarith)
      · by_cases hb : bspline t (m + 1) (i + 1) x = 0
        · rw [hb, mul_zero]
        obtain ⟨hx1, hx2⟩ := h2s hb
        refine mul_nonneg ?_ h2n
        unfold bweight
        split_ifs with hd
        · norm_num
        · have hpos : 0 < t (i + 1 + (m + 1)) - t (i + 1) := by linarith
          rw [sub_nonneg, div_le_one hpos]
          linarith
      · by_cases hb : bspline t (m + 1) i x = 0
        · rw [hb, mul_zero, zero_add] at hne
          obtain ⟨hx1, hx2⟩ := h2s (fun h => hne (by rw [h, mul_zero]))
          exact ⟨(ht (Nat.le_succ i)).trans hx1, by
            rw [show i + 1 + (m + 1) = i + (m + 2) by omega] at hx2; exact hx2⟩
        · obtain ⟨hx1, hx2⟩ := h1s hb
          exact ⟨hx1, hx2.trans_le (ht (by omega))⟩

theorem bspline_nonneg (ht : Monotone t) (m i : ℕ) (x : ℝ) : 0 ≤ bspline t m i x :=
  (bspline_nonneg_support ht m i x).1

theorem bspline_eq_zero_of_not_mem (ht : Monotone t) {m i : ℕ} {x : ℝ}
    (hx : ¬ (t i ≤ x ∧ x < t (i + m))) : bspline t m i x = 0 := by
  by_contra h
  exact hx ((bspline_nonneg_support ht m i x).2 h)

/-- On a nonempty span `[t_k, t_{k+1})`, the order-1 B-spline of index `i` is one exactly at
`i = k`. -/
theorem bspline_one_of_mem (ht : Monotone t) {k i : ℕ} {x : ℝ} (hk : t k ≤ x ∧ x < t (k + 1)) :
    bspline t 1 i x = if i = k then 1 else 0 := by
  rw [bspline_one]
  by_cases hik : i = k
  · subst hik; rw [if_pos hk, if_pos rfl]
  · rw [if_neg hik, if_neg]
    rintro ⟨h1, h2⟩
    rcases lt_or_gt_of_ne hik with h | h
    · exact absurd (hk.1.trans_lt h2) (not_lt.2 (ht (show i + 1 ≤ k by omega)))
    · exact absurd (h1.trans_lt hk.2) (not_lt.2 (ht (show k + 1 ≤ i by omega)))

/-- **S85c, Theorem 4.20, on any monotone knots.** On `[t_{a+m−1}, t_b)` the B-splines of order
`m ≥ 1` with indices `a ≤ i < b` sum to one. -/
theorem sum_bspline_Ico (ht : Monotone t) :
    ∀ m, 1 ≤ m → ∀ a b x, t (a + m - 1) ≤ x → x < t b →
      ∑ i ∈ Finset.Ico a b, bspline t m i x = 1 := by
  intro m hm
  induction m, hm using Nat.le_induction with
  | base =>
    intro a b x hx1 hx2
    simp only [Nat.add_sub_cancel] at hx1
    -- the span holding `x`
    have hex : ∃ k ∈ Finset.Ico a b, t k ≤ x ∧ x < t (k + 1) := by
      classical
      have hne : (Finset.Ico a b |>.filter fun k => t k ≤ x).Nonempty :=
        ⟨a, mem_filter.2 ⟨mem_Ico.2 ⟨le_rfl, lt_of_not_ge fun h => absurd (hx1.trans_lt hx2)
          (not_lt.2 (ht h))⟩, hx1⟩⟩
      obtain ⟨k, hk, hmax⟩ := exists_max_image _ id hne
      obtain ⟨hkI, hkx⟩ := mem_filter.1 hk
      refine ⟨k, hkI, hkx, lt_of_not_ge fun hx => ?_⟩
      rcases Nat.lt_or_ge (k + 1) b with hkb | hkb
      · have := hmax (k + 1) (mem_filter.2 ⟨mem_Ico.2 ⟨by have := (mem_Ico.1 hkI).1; omega, hkb⟩,
          hx⟩)
        simp at this
      · exact absurd (hx.trans_lt hx2) (not_lt.2 (ht hkb))
    obtain ⟨k, hkI, hk⟩ := hex
    rw [Finset.sum_eq_single k (fun i _ hik => by rw [bspline_one_of_mem ht hk, if_neg hik])
      (fun h => absurd hkI h), bspline_one_of_mem ht hk, if_pos rfl]
  | succ m hm ih =>
    intro a b x hx1 hx2
    have hab : a + m < b := by
      by_contra h
      exact absurd (hx1.trans_lt hx2) (not_lt.2 (ht (by omega)))
    -- the two ends vanish
    have hz1 : bspline t m a x = 0 := bspline_eq_zero_of_not_mem ht fun h =>
      absurd (show t (a + m) ≤ x by simpa using hx1) (not_le.2 h.2)
    have hz2 : bspline t m b x = 0 := bspline_eq_zero_of_not_mem ht fun h =>
      absurd (h.1.trans_lt hx2) (lt_irrefl _)
    obtain ⟨m', rfl⟩ : ∃ m', m = m' + 1 := ⟨m - 1, by omega⟩
    have hrec : ∀ i, bspline t (m' + 1 + 1) i x = bweight t i (m' + 1) x * bspline t (m' + 1) i x +
        (1 - bweight t (i + 1) (m' + 1) x) * bspline t (m' + 1) (i + 1) x := fun i =>
      bspline_succ_succ m' i x
    simp only [hrec, Finset.sum_add_distrib]
    rw [Finset.sum_eq_sum_Ico_succ_bot (by omega), hz1, mul_zero, zero_add]
    rw [Finset.sum_Ico_add' (fun i => (1 - bweight t i (m' + 1) x) * bspline t (m' + 1) i x),
      Finset.sum_Ico_succ_top (by omega), hz2, mul_zero, add_zero, ← Finset.sum_add_distrib]
    have hx1' : t (a + 1 + (m' + 1) - 1) ≤ x := by
      rw [show a + 1 + (m' + 1) - 1 = a + (m' + 1 + 1) - 1 by omega]; exact hx1
    trans ∑ i ∈ Finset.Ico (a + 1) b, bspline t (m' + 1) i x
    · exact Finset.sum_congr rfl fun i _ => by ring
    · exact ih (a + 1) b x hx1' hx2

/-! ### The pieces -/

variable (t) in
/-- The weight of the recurrence as a polynomial. -/
noncomputable def bweightPoly (i k : ℕ) : ℝ[X] :=
  if t (i + k) - t i = 0 then 0 else C (1 / (t (i + k) - t i)) * (X - C (t i))

theorem eval_bweightPoly (i k : ℕ) (x : ℝ) : (bweightPoly t i k).eval x = bweight t i k x := by
  unfold bweightPoly bweight
  split_ifs with h
  · simp
  · simp only [eval_mul, eval_C, eval_sub, eval_X]
    field_simp

theorem natDegree_bweightPoly_le (i k : ℕ) : (bweightPoly t i k).natDegree ≤ 1 := by
  unfold bweightPoly
  split_ifs
  · simp
  · exact (natDegree_C_mul_le _ _).trans (natDegree_X_sub_C_le _)

variable (t) in
/-- **The piece of `bspline t m i` on the span `[t_k, t_{k+1})`**, by the same recurrence. -/
noncomputable def bsplinePoly : ℕ → ℕ → ℕ → ℝ[X]
  | 0, _, _ => 0
  | 1, i, k => if i = k then 1 else 0
  | m + 2, i, k => bweightPoly t i (m + 1) * bsplinePoly (m + 1) i k +
      (1 - bweightPoly t (i + 1) (m + 1)) * bsplinePoly (m + 1) (i + 1) k

/-- On its span the piece is the B-spline. -/
theorem eval_bsplinePoly (ht : Monotone t) {k : ℕ} {x : ℝ} (hk : t k ≤ x ∧ x < t (k + 1)) :
    ∀ m i, (bsplinePoly t m i k).eval x = bspline t m i x := by
  intro m
  induction m using Nat.strong_induction_on with
  | _ m ih =>
    intro i
    match m, ih with
    | 0, _ => simp [bsplinePoly, bspline]
    | 1, _ =>
      rw [bspline_one_of_mem ht hk]
      simp only [bsplinePoly]
      split_ifs <;> simp
    | m + 2, ih =>
      simp only [bsplinePoly, bspline_succ_succ, eval_add, eval_mul, eval_sub, eval_one,
        eval_bweightPoly, ih (m + 1) (by omega)]

/-- The piece has degree at most `m − 1`. -/
theorem natDegree_bsplinePoly_le : ∀ m i k, (bsplinePoly t m i k).natDegree ≤ m - 1 := by
  intro m
  induction m using Nat.strong_induction_on with
  | _ m ih =>
    intro i k
    match m, ih with
    | 0, _ => simp [bsplinePoly]
    | 1, _ =>
      simp only [bsplinePoly]
      split_ifs <;> simp
    | m + 2, ih =>
      simp only [bsplinePoly]
      have h1 := ih (m + 1) (by omega) i k
      have h2 := ih (m + 1) (by omega) (i + 1) k
      have hw := natDegree_bweightPoly_le (t := t) i (m + 1)
      have hw' : (1 - bweightPoly t (i + 1) (m + 1)).natDegree ≤ 1 :=
        (natDegree_sub_le _ _).trans (max_le (by simp) (natDegree_bweightPoly_le _ _))
      refine (natDegree_add_le _ _).trans (max_le ?_ ?_)
      · exact (natDegree_mul_le).trans (by omega)
      · exact (natDegree_mul_le).trans (by omega)

/-! ### The clamped basis -/

/-- Knots of order `m` with `n` basis functions, clamped at `lo` and `hi`: `m`-fold end knots and
interior knots strictly inside. -/
structure ClampedKnots (t : ℕ → ℝ) (m n : ℕ) (lo hi : ℝ) : Prop where
  mono : Monotone t
  order_pos : 1 ≤ m
  order_le : m ≤ n
  lo_lt_hi : lo < hi
  low : ∀ k < m, t k = lo
  high : ∀ k, n ≤ k → t k = hi
  inner : ∀ k, m ≤ k → k < n → lo < t k ∧ t k < hi

variable (t) in
/-- The knot set. -/
noncomputable def knotSet (N : ℕ) : Finset ℝ := (Finset.range N).image t

variable (t) in
/-- The span holding `x`: the last index `k ≤ n − 1` with `t_k ≤ x`. -/
noncomputable def spanIdx (n : ℕ) (x : ℝ) : ℕ := Nat.findGreatest (fun k => t k ≤ x) (n - 1)

theorem spanIdx_spec {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) {x : ℝ}
    (hx : x ∈ Ico lo hi) : t (spanIdx t n x) ≤ x ∧ x < t (spanIdx t n x + 1) := by
  have hm1 : t (m - 1) ≤ x := by rw [hc.low (m - 1) (by have := hc.order_pos; omega)]; exact hx.1
  have hle : m - 1 ≤ spanIdx t n x := Nat.le_findGreatest (by have := hc.order_le; omega) hm1
  refine ⟨Nat.findGreatest_spec (P := fun k => t k ≤ x) (by have := hc.order_le; omega) hm1,
    lt_of_not_ge fun h => ?_⟩
  have hsn : spanIdx t n x ≤ n - 1 := Nat.findGreatest_le _
  rcases Nat.lt_or_ge (spanIdx t n x + 1) n with h' | h'
  · exact Nat.findGreatest_is_greatest (P := fun k => t k ≤ x) (n := n - 1)
      (k := spanIdx t n x + 1) (Nat.lt_succ_self _) (by omega) h
  · rw [hc.high _ h'] at h
    exact absurd (h.trans_lt hx.2) (lt_irrefl _)

theorem spanIdx_hi {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) :
    spanIdx t n hi = n - 1 := by
  have hn1 : t (n - 1) ≤ hi := by
    rw [← hc.high n le_rfl]; exact hc.mono (Nat.sub_le n 1)
  exact Nat.findGreatest_eq hn1

/-- The last span `[t_{n−1}, hi)` is not empty. -/
theorem last_lt_hi {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) : t (n - 1) < hi := by
  have := hc.order_pos
  have := hc.order_le
  rcases Nat.lt_or_ge (n - 1) m with h | h
  · rw [hc.low _ h]; exact hc.lo_lt_hi
  · exact (hc.inner _ h (by omega)).2

variable (t) in
/-- **The clamped basis**: the B-splines, closed at `hi = t_n` by their left limits there (the end
form of Theorem 4.13). -/
noncomputable def clamped (m n i : ℕ) (x : ℝ) : ℝ :=
  if x = t n then (bsplinePoly t m i (n - 1)).eval x else bspline t m i x

/-- A polynomial nonnegative on `[a, b)` is nonnegative at `b`. -/
theorem poly_nonneg_of_Ico (P : ℝ[X]) {a b : ℝ} (hab : a < b)
    (h : ∀ x ∈ Ico a b, 0 ≤ P.eval x) : 0 ≤ P.eval b := by
  have ht : Filter.Tendsto (fun x => P.eval x) (nhdsWithin b (Iio b)) (nhds (P.eval b)) :=
    (P.continuous.tendsto b).mono_left nhdsWithin_le_nhds
  refine ge_of_tendsto ht ?_
  filter_upwards [Ioo_mem_nhdsLT hab] with x hx
  exact h x ⟨hx.1.le, hx.2⟩

/-- The pieces on the last span sum to one as a polynomial. -/
theorem sum_bsplinePoly_last {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) :
    ∑ i ∈ Finset.range n, bsplinePoly t m i (n - 1) = 1 := by
  have hlast := last_lt_hi hc
  refine eq_of_infinite_eval_eq _ _ ((Set.Ico_infinite hlast).mono fun x hx => ?_)
  have hk : t (n - 1) ≤ x ∧ x < t (n - 1 + 1) := by
    rw [show n - 1 + 1 = n by have := hc.order_le; have := hc.order_pos; omega, hc.high n le_rfl]
    exact hx
  simp only [Set.mem_setOf_eq, eval_finsetSum, eval_one]
  rw [Finset.sum_congr rfl fun i _ => eval_bsplinePoly hc.mono hk m i, Finset.range_eq_Ico]
  refine sum_bspline_Ico hc.mono m hc.order_pos 0 n x ?_ ?_
  · rw [zero_add, hc.low _ (by have := hc.order_pos; omega)]
    have : lo ≤ t (n - 1) := by rw [← hc.low 0 hc.order_pos]; exact hc.mono (Nat.zero_le _)
    exact this.trans hx.1
  · rw [hc.high n le_rfl]; exact hx.2


/-- `Nat.findGreatest` sees its predicate only up to its bound. -/
theorem findGreatest_congr {P Q : ℕ → Prop} [DecidablePred P] [DecidablePred Q] :
    ∀ N, (∀ k ≤ N, P k ↔ Q k) → Nat.findGreatest P N = Nat.findGreatest Q N := by
  intro N
  induction N with
  | zero => intro _; simp
  | succ N ih =>
    intro h
    rw [Nat.findGreatest_succ, Nat.findGreatest_succ, ih fun k hk => h k (by omega)]
    by_cases hP : P (N + 1)
    · rw [if_pos hP, if_pos ((h _ le_rfl).1 hP)]
    · rw [if_neg hP, if_neg fun hQ => hP ((h _ le_rfl).2 hQ)]

theorem mem_knotSet {N k : ℕ} (hk : k < N) : t k ∈ knotSet t N :=
  mem_image_of_mem t (mem_range.2 hk)

variable (t) in
/-- The interior knots `t_m, …, t_{n−1}`. -/
noncomputable def interiorKnots (m n : ℕ) : Finset ℝ := ((Finset.range n).filter (m ≤ ·)).image t

theorem mem_interiorKnots {m n k : ℕ} (h1 : m ≤ k) (h2 : k < n) : t k ∈ interiorKnots t m n :=
  mem_image_of_mem t (mem_filter.2 ⟨mem_range.2 h2, h1⟩)

variable (t) in
/-- **S85d, a member as a curve of the carrier:** on each span its piece, below `lo` the piece of
the first non-empty span `[t_{m−1}, t_m)` and from `hi` that of the last, so that the piece changes
only at the interior knots, its breaks. -/
noncomputable def clampedCurve (m n i : ℕ) : PiecewisePoly where
  breaks := interiorKnots t m n
  piece x := bsplinePoly t m i (max (m - 1) (spanIdx t n x))
  piece_eq x y hxy h := by
    have hmono : spanIdx t n x ≤ spanIdx t n y :=
      Nat.findGreatest_mono_left (fun k hk => hk.trans hxy) _
    rcases le_or_gt (spanIdx t n y) (m - 1) with hb | hb
    · rw [max_eq_left hb, max_eq_left (hmono.trans hb)]
    · have hyne : spanIdx t n y ≠ 0 := by omega
      have hty : t (spanIdx t n y) ≤ y :=
        Nat.findGreatest_of_ne_zero (P := fun k => t k ≤ y) (n := n - 1) rfl hyne
      have hle : spanIdx t n y ≤ n - 1 := Nat.findGreatest_le _
      rcases h _ (mem_interiorKnots (k := spanIdx t n y) (by omega) (by omega)) with h' | h'
      · rw [le_antisymm hmono (Nat.le_findGreatest hle h')]
      · exact absurd hty (not_le.2 h')

/-- From `lo` on, the span index is at least that of the first non-empty span. -/
theorem le_spanIdx {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) {x : ℝ} (hx : lo ≤ x) :
    m - 1 ≤ spanIdx t n x :=
  Nat.le_findGreatest (by have := hc.order_le; omega)
    (by rw [hc.low _ (by have := hc.order_pos; omega)]; exact hx)

/-- **S85d.** A member's curve has its breaks among the knots, degree at most `m − 1`, and is the
member on `[lo, hi]`. -/
theorem clampedCurve_spec {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) (i : ℕ) :
    (clampedCurve t m n i).breaks ⊆ knotSet t (n + m) ∧ (clampedCurve t m n i).DegreeLE (m - 1) ∧
      ∀ x ∈ Icc lo hi, (clampedCurve t m n i).eval x = clamped t m n i x := by
  have hm := hc.order_pos
  have hn : t n = hi := hc.high n le_rfl
  refine ⟨image_subset_image fun k hk => mem_range.2 (by
      have := mem_range.1 (mem_filter.1 hk).1; omega),
    fun x => natDegree_bsplinePoly_le m i _, fun x hx => ?_⟩
  change (bsplinePoly t m i (max (m - 1) (spanIdx t n x))).eval x = clamped t m n i x
  rw [max_eq_right (le_spanIdx hc hx.1)]
  by_cases hxn : x = t n
  · rw [clamped, if_pos hxn, hxn, hn, spanIdx_hi hc]
  · rw [clamped, if_neg hxn, eval_bsplinePoly hc.mono (spanIdx_spec hc
      ⟨hx.1, lt_of_le_of_ne hx.2 fun h => hxn (h.trans hn.symm)⟩)]

/-- **S85, the premise.** On clamped knots the basis, closed at `hi` by its left limits, meets
`BasisPremise` on `[lo, hi]` with degree `m − 1`: nonnegative (Theorem 4.17), summing to one
(Theorem 4.20), supported between knots, each member a curve of the carrier (`clampedCurve`). -/
theorem clamped_premise {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) :
    BasisPremise (fun i : Fin n => clamped t m n i) lo hi (knotSet t (n + m)) (m - 1) := by
  have hm := hc.order_pos
  have hmn := hc.order_le
  have hn : t n = hi := hc.high n le_rfl
  have hlast : ∀ y ∈ Ico (t (n - 1)) hi, t (n - 1) ≤ y ∧ y < t (n - 1 + 1) := fun y hy => by
    rw [show n - 1 + 1 = n by omega, hn]; exact hy
  have hlo : ∀ x ∈ Icc lo hi, x ≠ t n → t (0 + m - 1) ≤ x ∧ x < t n := fun x hx hxn => by
    rw [zero_add, hc.low _ (by omega)]
    exact ⟨hx.1, lt_of_le_of_ne (hn ▸ hx.2) hxn⟩
  refine ⟨fun i x hx => ?_, fun x hx => ?_, fun i => ?_, fun i => ?_⟩
  · simp only [clamped]
    split_ifs with hxn
    · rw [hxn, hn]
      exact poly_nonneg_of_Ico _ (last_lt_hi hc) fun y hy => by
        rw [eval_bsplinePoly hc.mono (hlast y hy)]; exact bspline_nonneg hc.mono _ _ _
    · exact bspline_nonneg hc.mono _ _ _
  · by_cases hxn : x = t n
    · simp only [clamped, if_pos hxn]
      rw [Fin.sum_univ_eq_sum_range (fun i => (bsplinePoly t m i (n - 1)).eval x),
        ← eval_finsetSum, sum_bsplinePoly_last hc, eval_one]
    · simp only [clamped, if_neg hxn]
      rw [Fin.sum_univ_eq_sum_range (fun i => bspline t m i x), Finset.range_eq_Ico]
      exact sum_bspline_Ico hc.mono m hm 0 n x (hlo x hx hxn).1 (hlo x hx hxn).2
  · refine ⟨t i, mem_knotSet (by omega), t n, mem_knotSet (by omega), fun x hx => ?_⟩
    simp only [clamped] at hx
    split_ifs at hx with hxn
    · exact ⟨hxn ▸ hc.mono (by omega), hxn.le⟩
    · obtain ⟨h1, h2⟩ := (bspline_nonneg_support hc.mono m i x).2 hx
      refine ⟨h1, h2.le.trans ?_⟩
      rw [hn, ← hc.high (n + m) (by omega)]
      exact hc.mono (by omega)
  · exact ⟨clampedCurve t m n i, clampedCurve_spec hc i⟩

/-! ### Orders 1 and 2 -/

/-- **S85f, order 1:** on the knots `0, 1, 1, …`, the clamped basis of order 1 is the indicator of
`[0, 1]`, the function `indicatorBasis` of `StabilityOnDomain.lean`. -/
theorem clamped_order_one (x : ℝ) :
    clamped (fun k => if k = 0 then (0 : ℝ) else 1) 1 1 0 x =
      if x ∈ Icc (0 : ℝ) 1 then 1 else 0 := by
  simp only [clamped, bspline_one, bsplinePoly]
  by_cases hx : x = 1
  · subst hx; simp
  · rw [if_neg (by simpa using hx)]
    simp only [Set.mem_Icc]
    by_cases h0 : 0 ≤ x
    · by_cases h1 : x < 1
      · simp [h0, h1, h1.le]
      · simp [h0, h1, show ¬ x ≤ 1 from fun h => hx (le_antisymm h (not_lt.1 h1))]
    · simp [h0]

/-- **S85f, order 2:** the recurrence gives the hat `Spline.hat` of `Lemmas/Spline/`. -/
theorem bspline_two_eq_hat (j : ℕ) (x : ℝ) : bspline t 2 j x = hat t j x := by
  rw [show (2 : ℕ) = 0 + 2 from rfl, bspline_succ_succ, bspline_one, bspline_one]
  simp only [zero_add, show j + 1 + 1 = j + 2 from rfl]
  unfold hat bweight
  by_cases h1 : t j ≤ x ∧ x < t (j + 1)
  · have hne : t (j + 1) - t j ≠ 0 := by linarith [h1.1, h1.2]
    have h2 : ¬ (t (j + 1) ≤ x ∧ x < t (j + 2)) := fun h => by linarith [h.1, h1.2]
    rw [if_pos h1, if_neg h2, if_pos h1, if_neg hne]
    ring
  · by_cases h2 : t (j + 1) ≤ x ∧ x < t (j + 2)
    · have hne : t (j + 2) - t (j + 1) ≠ 0 := by linarith [h2.1, h2.2]
      rw [if_neg h1, if_pos h2, if_neg h1, if_pos h2, if_neg hne]
      field_simp
      ring
    · rw [if_neg h1, if_neg h2, if_neg h1, if_neg h2]
      ring

/-! ### Witnesses -/

/-- The knots `0, 0, 1, 1`: the clamped linear basis on `[0, 1]`. -/
theorem clampedKnots_linear :
    ClampedKnots (fun k => if k < 2 then (0 : ℝ) else 1) 2 2 0 1 where
  mono a b hab := by dsimp only; split_ifs <;> first | omega | norm_num
  order_pos := by norm_num
  order_le := le_rfl
  lo_lt_hi := one_pos
  low k hk := by simp [hk]
  high k hk := by simp [show ¬ k < 2 by omega]
  inner k h1 h2 := by omega

/-- The knots `0, 0, 0, 0, ½, 1, 1, 1, 1`: the clamped cubic basis on `[0, 1]` with one interior
knot, which meets `BasisPremise` with degree 3 (`clamped_premise`). -/
theorem clampedKnots_cubic :
    ClampedKnots (fun k => if k < 4 then (0 : ℝ) else if k < 5 then 1 / 2 else 1) 4 5 0 1 where
  mono a b hab := by dsimp only; split_ifs <;> first | omega | norm_num
  order_pos := by norm_num
  order_le := by norm_num
  lo_lt_hi := one_pos
  low k hk := by simp [hk]
  high k hk := by simp [show ¬ k < 4 by omega, show ¬ k < 5 by omega]
  inner k h1 h2 := by
    rw [if_neg (by omega), if_pos h2]
    norm_num

end Spline
