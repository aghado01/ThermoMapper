import Enthymemata.Spline.SchoenbergWhitney

/-!
# The clamped design with a site at `hi` (the stage 16 closer)

Part 4 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, the closer asked at the
stage 16 review. The usual design has its largest site at the window's right end `hi`, where the
last clamped function is `1` and every other is `0`. `InSupport` leaves that site out, so a support
predicate closed at either end is stated beside it.

* `InSupportLR`, `inSupportLR_of_det_ne_zero`, `fullRank_iff_greedy_LR`: the greedy check of
  `fullRank_iff_greedy` for supports that may close on the right, re-proved on S7's lemmas.
* `null_combination_false`: the case split of `h461_clamped` on the first `n'` sites.
* `clamped_at_hi`, `h461_clampedBasis` (a): strictly increasing sites, each in its support with the
  last support closed at `hi`, give a nonsingular clamped collocation matrix.
* `fullRank_iff_greedy_clampedLR` (b): full rank of the clamped design exactly when the greedy check
  succeeds, with no premise and no bound on the sites.
* `schoenberg_whitney_nonsingular_hi`: the clamped cubic basis with its last site at `hi`.
-/

open Finset Polynomial Matrix

namespace Spline

/-! ### Supports closed at either end -/

/-- A support closed at its left end where `closedL` holds and at its right end where `closedR`
holds; `InSupport` is the case with every right end open. -/
def InSupportLR {n : ℕ} (closedL closedR : Fin n → Prop) (ℓ u : Fin n → ℝ) (j : Fin n) (x : ℝ) :
    Prop :=
  (ℓ j < x ∨ (closedL j ∧ ℓ j = x)) ∧ (x < u j ∨ (closedR j ∧ x = u j))

/-- **S7b with closed right ends.** Sorted sites, functions vanishing off their supports, ends
nondecreasing, and closed ends shared backwards on the left and forwards on the right: a
nonsingular collocation matrix puts site `i` in support `i`. -/
theorem inSupportLR_of_det_ne_zero {n : ℕ} (t : Fin n → ℝ) (ht : Monotone t)
    (φ : Fin n → ℝ → ℝ) (closedL closedR : Fin n → Prop) (ℓ u : Fin n → ℝ) (hℓ : Monotone ℓ)
    (hu : Monotone u) (hclosedL : ∀ i μ, i ≤ μ → ℓ i = ℓ μ → closedL μ → closedL i)
    (hclosedR : ∀ i μ, μ ≤ i → u μ = u i → closedR μ → closedR i)
    (hφ : ∀ j x, φ j x ≠ 0 → InSupportLR closedL closedR ℓ u j x)
    (hdet : (Matrix.of fun i j => φ j (t i)).det ≠ 0) (i : Fin n) :
    InSupportLR closedL closedR ℓ u i (t i) := by
  by_contra hnot
  unfold InSupportLR at hnot
  rcases not_and_or.1 hnot with hl | hr
  · rw [not_or, not_lt, not_and] at hl
    apply hdet
    refine det_eq_zero_of_left _ i fun ν μ hν hμ => ?_
    simp only [of_apply]
    by_contra hne
    obtain ⟨h1, -⟩ := hφ μ (t ν) hne
    have htν : t ν ≤ t i := ht hν
    have hℓμ : ℓ i ≤ ℓ μ := hℓ hμ
    rcases h1 with h1 | ⟨hc, he⟩
    · linarith [hl.1]
    · have e1 : ℓ i = t i := by linarith [hl.1]
      have e2 : ℓ i = ℓ μ := by linarith [hl.1]
      exact hl.2 (hclosedL i μ hμ e2 hc) e1
  · rw [not_or, not_lt, not_and] at hr
    apply hdet
    refine det_eq_zero_of_right _ i fun ν μ hν hμ => ?_
    simp only [of_apply]
    by_contra hne
    obtain ⟨-, h2⟩ := hφ μ (t ν) hne
    have h3 : t i ≤ t ν := ht hν
    have h4 : u μ ≤ u i := hu hμ
    rcases h2 with h2 | ⟨hc, he⟩
    · linarith [hr.1]
    · have e1 : u μ = u i := by linarith [hr.1]
      have e2 : t i = u i := by linarith [hr.1]
      exact hr.2 (hclosedR i μ hμ e1 hc) e2

theorem exists_selection_of_fullRank_LR {N n : ℕ} (t : Fin N → ℝ) (ht : Monotone t)
    (φ : Fin n → ℝ → ℝ) (closedL closedR : Fin n → Prop) (ℓ u : Fin n → ℝ) (hℓ : Monotone ℓ)
    (hu : Monotone u) (hclosedL : ∀ i μ, i ≤ μ → ℓ i = ℓ μ → closedL μ → closedL i)
    (hclosedR : ∀ i μ, μ ≤ i → u μ = u i → closedR μ → closedR i)
    (hφ : ∀ j x, φ j x ≠ 0 → InSupportLR closedL closedR ℓ u j x)
    (hrank : ∀ c : Fin n → ℝ, (Matrix.of fun i j => φ j (t i)) *ᵥ c = 0 → c = 0) :
    ∃ e : Fin n → Fin N, StrictMono e ∧ ∀ k, InSupportLR closedL closedR ℓ u k (t (e k)) := by
  obtain ⟨e, he, hdet⟩ := exists_strictMono_det_ne_zero _ hrank
  exact ⟨e, he, inSupportLR_of_det_ne_zero (t ∘ e) (ht.comp he.monotone) φ closedL closedR ℓ u
    hℓ hu hclosedL hclosedR hφ hdet⟩

theorem fullRank_of_selection_LR {N n : ℕ} (t : Fin N → ℝ) (ht : StrictMono t)
    (φ : Fin n → ℝ → ℝ) (closedL closedR : Fin n → Prop) (ℓ u : Fin n → ℝ)
    (h461 : ∀ s : Fin n → ℝ, StrictMono s → (∀ k, InSupportLR closedL closedR ℓ u k (s k)) →
      (Matrix.of fun i j => φ j (s i)).det ≠ 0)
    {e : Fin n → Fin N} (he : StrictMono e)
    (hsel : ∀ k, InSupportLR closedL closedR ℓ u k (t (e k))) :
    ∀ c : Fin n → ℝ, (Matrix.of fun i j => φ j (t i)) *ᵥ c = 0 → c = 0 := by
  intro c hc
  have hdet := h461 (t ∘ e) (ht.comp he) hsel
  have hunit : IsUnit (Matrix.of fun i j => φ j ((t ∘ e) i)) :=
    (isUnit_iff_isUnit_det _).2 (isUnit_iff_ne_zero.2 hdet)
  apply mulVec_injective_iff_isUnit.2 hunit
  rw [mulVec_zero]
  funext k
  have := congrFun hc (e k)
  simpa [mulVec, dotProduct] using this

open Classical in
/-- **S7 with closed right ends.** Given the sufficiency half for `InSupportLR`, a design on
strictly increasing sites has full column rank exactly when the greedy check succeeds. -/
theorem fullRank_iff_greedy_LR {N n : ℕ} (t : Fin N → ℝ) (ht : StrictMono t)
    (φ : Fin n → ℝ → ℝ) (closedL closedR : Fin n → Prop) (ℓ u : Fin n → ℝ) (hℓ : Monotone ℓ)
    (hu : Monotone u) (hclosedL : ∀ i μ, i ≤ μ → ℓ i = ℓ μ → closedL μ → closedL i)
    (hclosedR : ∀ i μ, μ ≤ i → u μ = u i → closedR μ → closedR i)
    (hφ : ∀ j x, φ j x ≠ 0 → InSupportLR closedL closedR ℓ u j x)
    (h461 : ∀ s : Fin n → ℝ, StrictMono s → (∀ k, InSupportLR closedL closedR ℓ u k (s k)) →
      (Matrix.of fun i j => φ j (s i)).det ≠ 0) :
    (∀ c : Fin n → ℝ, (Matrix.of fun i j => φ j (t i)) *ᵥ c = 0 → c = 0) ↔
      ∀ k < n,
        (greedy (liftPred fun k i => InSupportLR closedL closedR ℓ u k (t i)) N k).isSome := by
  rw [← exists_isSelection_iff_greedy, isSelection_iff_strictMono]
  constructor
  · exact exists_selection_of_fullRank_LR t ht.monotone φ closedL closedR ℓ u hℓ hu hclosedL
      hclosedR hφ
  · rintro ⟨e, he, hsel⟩
    exact fullRank_of_selection_LR t ht φ closedL closedR ℓ u h461 he hsel

/-! ### The case split on the first `n'` sites -/

variable {t : ℕ → ℝ} {m n : ℕ} {lo hi : ℝ}

/-- **The case split of `h461_clamped`, on the first `n'` sites.** A nonzero combination of the
B-splines, zero from `n'` on, does not vanish at `n'` strictly increasing sites each in its
support. -/
theorem null_combination_false (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {n' : ℕ} (hn' : n' ≤ n)
    (β : ℕ → ℝ) (hβn : ∀ i, n' ≤ i → β i = 0) (hex : ∃ l, β l ≠ 0) (sN : ℕ → ℝ)
    (hsNmono : ∀ i j, i < j → j < n' → sN i < sN j)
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
  -- the site of `l` is right of `t_l`, or `l = 0` with the site at `lo`, where the draw is `β₀`
  have htl : t l < sN l := by
    rcases (hsup l hln).1 with h | ⟨hcl, heq⟩
    · exact h
    · exfalso
      have hl0 : l = 0 := closed_eq_zero hc hm hsimple (by omega) hcl
      have hs0 : sN 0 = lo := by rw [← hl0, ← heq, hl0]; exact hc.low 0 (by omega)
      have h := hrow 0 (by omega)
      rw [hs0, sum_eq_single 0
        (fun b _ hb => by rw [bspline_at_lo hc hm hsimple (by omega), mul_zero])
        (fun h => absurd (mem_range.2 (by omega)) h), bspline_zero_at_lo hc hm hsimple,
        mul_one] at h
      exact hβl (hl0 ▸ h)
  -- `r`, the first index from `l` on at which the draw vanishes on a span, or `n' − 1`
  have hexr : ∃ j, l ≤ j ∧ ((j + m ≤ n - 1 ∧ drawPiece t m n β (j + m) = 0) ∨ j = n' - 1) :=
    ⟨n' - 1, by omega, Or.inr rfl⟩
  set r := Nat.find hexr with hr
  obtain ⟨hlr, hrcase⟩ := Nat.find_spec hexr
  have hrmin : ∀ j, j < r →
      ¬ (l ≤ j ∧ ((j + m ≤ n - 1 ∧ drawPiece t m n β (j + m) = 0) ∨ j = n' - 1)) :=
    fun j hj => Nat.find_min hexr hj
  have hrn : r ≤ n' - 1 := Nat.find_min' hexr ⟨by omega, Or.inr rfl⟩
  have hafter : ∀ i, r < i → i ≤ r + m → β i = 0 := fun i hi1 hi2 => by
    rcases hrcase with ⟨hrm, hQr⟩ | hrn1
    · have hspan := span_nonempty hc hsimple (k := r + m) (by omega) hrm
      exact local_independence hc.mono hspan m hm1 n β hβN hQr i (by omega) hi2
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
      exact hβl (local_independence hc.mono hspan m hm1 n β hβN h0 l (by omega) hk3)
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
    have hin : i < n' := by omega
    have h1 : t l < sN i := by
      rcases Nat.eq_or_lt_of_le hli with h | h
      · rw [← h]; exact htl
      · exact htl.trans (hsNmono l i h hin)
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
  have := block_count hc hm hsimple hlr (by omega) hγl hγr hQγ Z hZ
  omega

/-! ### (a): a site at `hi` -/

/-- At `hi` the clamped basis is the last unit vector. -/
theorem clamped_at_hi (hc : ClampedKnots t m n lo hi) (hsimple : ∀ j, m ≤ j → j + 2 ≤ n →
    t j < t (j + 1)) {j : ℕ} (hj : j < n) : clamped t m n j hi = if j = n - 1 then 1 else 0 := by
  have hm1 := hc.order_pos
  have hthi : hi = t n := (hc.high n le_rfl).symm
  have hP : ∀ i, i < n - 1 → (bsplinePoly t m i (n - 1)).eval hi = 0 := fun i hi' => by
    obtain ⟨q, hq⟩ := dvd_bsplinePoly_hi hc hsimple m hm1 i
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

/-- **The closer, (a).** On clamped knots of order `m ≥ 2` with simple interior knots, strictly
increasing sites, each in its support with the last support closed at `hi`, give a nonsingular
collocation matrix of the clamped basis. The row at `hi` is the last unit vector, so the last
coefficient of a null combination is zero, and the case split on the other sites does the rest. -/
theorem h461_clampedBasis (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) (s : Fin n → ℝ) (hs : StrictMono s)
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
  · -- the row at `hi` is the last unit vector
    intro hdet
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
          rw [clamped_at_hi hc hsimple (mem_range.1 hb), if_neg hbne, mul_zero])
        (fun h' => absurd (mem_range.2 (by omega)) h'), clamped_at_hi hc hsimple (by omega),
        if_pos rfl, mul_one] at h
      exact h
    have hex : ∃ l, β l ≠ 0 := by
      by_contra h
      push Not at h
      exact hc0 (funext fun i => by rw [← hβc]; exact h i)
    refine null_combination_false hc hm hsimple (n' := n - 1) (by omega) β (fun i hi' => ?_) hex
      (fun i => if h : i < n then s ⟨i, h⟩ else 0) (fun i j hij hjn => ?_) (fun i hi' => ?_)
      (fun i hi' => ?_)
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
  · -- no site at `hi`: the clamped design is the B-spline design
    have hne : ∀ i, s i ≠ t n := fun i => by
      rw [hthi]; exact ((hle i).trans_lt (lt_of_le_of_ne hlast_le hlast)).ne
    have hM : (Matrix.of fun i j : Fin n => clamped t m n j (s i)) =
        Matrix.of fun i j : Fin n => bspline t m j (s i) := by
      ext i j; simp only [Matrix.of_apply, clamped, if_neg (hne i)]
    rw [hM]
    refine h461_clamped hc hm hsimple s hs fun k => ⟨(hsite k).1, ?_⟩
    rcases (hsite k).2 with h | ⟨h1, h2⟩
    · exact h
    · exfalso
      have hk : k = last := Fin.ext (h1.trans hlast_def.symm)
      rw [hk] at h2
      exact hlast (h2.trans hhi_last)

/-! ### (b): the greedy check for the clamped design -/

open Classical in
/-- **The closer, (b).** On clamped knots of order `m ≥ 2` with simple interior knots, the clamped
design on strictly increasing sites has full column rank exactly when the greedy check succeeds,
with the last support closed at `hi`; no premise, and no bound on the sites. -/
theorem fullRank_iff_greedy_clampedLR (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) {N : ℕ} (x : Fin N → ℝ)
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
    (h461_clampedBasis hc hm hsimple)
  · -- a closed left end forces the earlier ones with the same left end closed
    change t i = t μ at hℓ
    change t μ = t (μ + m - 1) at hcl
    have h1 : t (i + m - 1) ≤ t (μ + m - 1) := hc.mono (by have : (i : ℕ) ≤ μ := hiμ; omega)
    have h2 : t i ≤ t (i + m - 1) := hc.mono (by omega)
    linarith
  · -- only the last support is closed on the right
    change (μ : ℕ) = n - 1 at hcl
    have := i.isLt
    have : (μ : ℕ) ≤ i := hμi
    omega
  · -- a nonzero value lies in its support
    have hj := j.isLt
    change clamped t m n j y ≠ 0 at hy
    by_cases hyn : y = t n
    · rw [hyn, hc.high n le_rfl, clamped_at_hi hc hsimple hj] at hy
      have hjn : (j : ℕ) = n - 1 := by by_contra h; rw [if_neg h] at hy; exact hy rfl
      have hspan := span_nonempty hc hsimple (k := n - 1) (by omega) le_rfl
      rw [show n - 1 + 1 = n by omega] at hspan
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

/-- **The closer's witness.** The clamped cubic basis with the interior knot `½` and the sites
`0 < ¼ < ½ < ¾ < 1`, the last at `hi = 1`: the clamped collocation matrix is nonsingular. -/
theorem schoenberg_whitney_nonsingular_hi :
    (Matrix.of fun i j : Fin 5 =>
      clamped cubicKnots 4 5 j ((![0, 1 / 4, 1 / 2, 3 / 4, 1] : Fin 5 → ℝ) i)).det ≠ 0 := by
  refine h461_clampedBasis clampedKnots_cubicKnots (by norm_num) (fun j h1 h2 => by omega) _ ?_ ?_
  · refine Fin.strictMono_iff_lt_succ.2 fun i => ?_
    fin_cases i
    · change (0 : ℝ) < 1 / 4; norm_num
    · change (1 / 4 : ℝ) < 1 / 2; norm_num
    · change (1 / 2 : ℝ) < 3 / 4; norm_num
    · change (3 / 4 : ℝ) < 1; norm_num
  · intro k
    fin_cases k <;> norm_num [InSupportLR, cubicKnots]

end Spline
