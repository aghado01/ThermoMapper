import Enthymemata.Spline.KnotSplitting

/-!
# Lemma 4.52's count, and Theorem 4.53 at every multiplicity (S125d, S125e, S112c)

Part 4 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, stage 17, after Schumaker,
Lemma 4.52 and its proof. Splitting a knot `ξ` of full multiplicity `m` loses no zeros in
Definition 4.47's count, with the source's side rule: the new simple knot goes to `ξ − δ`
(`splitCurve`) unless `s(ξ−) = 0`, where it goes to `ξ + δ` (`splitCurveR`).

* `splitPieceR`, `splitCurveR`, `splitMultR`, `splitCurveR_inSpace`, `splitCurveR_sum_mult`
  (S125d (a)): the mirrored curve.
* `WindowFree`, `exists_delta` (S125d (b)): one `δ` below the distances from `ξ` to the rest of
  the zero support and below the jump's threshold, where the split piece's slope at `ξ` takes the
  jump's sign (`mul_pos_of_dominant`).
* `zeroCount_le_splitCurve`, `zeroCount_le_splitCurveR` (S125d (c)): the count at `ξ`, the zero
  intervals and the left end of the split curve, each at least what `g` counts.
* `zeroCount_le_of_local` (S125d (d)): localization, off a window that holds no other point of the
  zero support.
* `split_one_knot`, `lemma452`, `theorem453` (S125e): Lemma 4.52 for every `m ≥ 2`, so Theorem 4.53
  at every multiplicity with no premise; `zeroCount_le_of_inSpace` on any space.
* `derivCurve_zeroCount_le'` (S112c): the derivative's bound with no premise.
* `theorem453_witness`: the bound at `jumpTwo`'s double knot.
-/

open Finset Polynomial

namespace Spline.PiecewisePoly

/-! ### The parity rule, compared -/

theorem ruleMult_congr {n : ℕ} {s s' : ℝ} (h : s < 0 ↔ s' < 0) : ruleMult n s = ruleMult n s' := by
  unfold ruleMult; simp only [h]

theorem ruleMult_le_of_lt {n n' : ℕ} (h : n < n') (s s' : ℝ) : ruleMult n s ≤ ruleMult n' s' := by
  unfold ruleMult; split_ifs <;> omega

/-- Two sign tests agree when their factors agree in sign. -/
theorem neg_iff_of_mul_pos {a a' b b' : ℝ} (ha : 0 < a * a') (hb : 0 < b * b') :
    a * b < 0 ↔ a' * b' < 0 := by
  have h : 0 < (a * b) * (a' * b') := by
    have := mul_pos ha hb
    linarith [show (a * b) * (a' * b') = (a * a') * (b * b') by ring]
  constructor
  · intro h1; by_contra h2; nlinarith [not_lt.1 h2]
  · intro h1; by_contra h2; nlinarith [not_lt.1 h2]

/-! ### Simple roots and the intermediate value theorem -/

/-- At a simple root the multiplicity is `1` and the cofactor is the derivative's value. -/
theorem simple_root {P : ℝ[X]} {t : ℝ} (hP : P.eval t = 0) (hd : (derivative P).eval t ≠ 0) :
    P.rootMultiplicity t = 1 ∧ cofactorAt P t = (derivative P).eval t := by
  have hP0 : P ≠ 0 := by rintro rfl; simp at hd
  have hroot : P.IsRoot t := hP
  have h0 : (derivative P).rootMultiplicity t = 0 := rootMultiplicity_eq_zero hd
  have h1 : P.rootMultiplicity t = 1 := by
    have := rootMultiplicity_derivative hroot
    have hpos := (rootMultiplicity_pos hP0).2 hroot
    omega
  refine ⟨h1, ?_⟩
  have := cofactorAt_derivative hP0 hroot
  rw [cofactorAt_of_rootMultiplicity_zero h0, h1, Nat.cast_one, one_mul] at this
  exact this.symm

/-- A polynomial of opposite signs at the ends of `[a, b]` has a root strictly inside. -/
theorem exists_root_of_mul_neg (P : ℝ[X]) {a b : ℝ} (hab : a ≤ b)
    (h : P.eval a * P.eval b < 0) : ∃ x ∈ Set.Ioo a b, P.eval x = 0 := by
  have hc : ContinuousOn (fun x => P.eval x) (Set.Icc a b) := P.continuous.continuousOn
  have ha : P.eval a ≠ 0 := fun h0 => by rw [h0, zero_mul] at h; exact lt_irrefl _ h
  have hb : P.eval b ≠ 0 := fun h0 => by rw [h0, mul_zero] at h; exact lt_irrefl _ h
  obtain ⟨x, hx, hx0⟩ : ∃ x ∈ Set.Icc a b, P.eval x = 0 := by
    rcases lt_or_gt_of_ne ha with ha' | ha'
    · have hb' : 0 < P.eval b := by nlinarith
      exact intermediate_value_Icc hab hc ⟨ha'.le, hb'.le⟩
    · have hb' : P.eval b < 0 := by nlinarith
      exact intermediate_value_Icc' hab hc ⟨hb'.le, ha'.le⟩
  refine ⟨x, ⟨lt_of_le_of_ne hx.1 ?_, lt_of_le_of_ne hx.2 ?_⟩, hx0⟩
  · rintro rfl; exact ha hx0
  · rintro rfl; exact hb hx0

/-- A polynomial with no root on `[a, b]` has the same sign at its ends. -/
theorem mul_pos_of_no_root (P : ℝ[X]) {a b : ℝ} (hab : a ≤ b)
    (h : ∀ x ∈ Set.Icc a b, P.eval x ≠ 0) : 0 < P.eval a * P.eval b := by
  by_contra hn
  rcases (not_lt.1 hn).lt_or_eq with hlt | heq
  · obtain ⟨x, hx, hx0⟩ := exists_root_of_mul_neg P hab hlt
    exact h x ⟨hx.1.le, hx.2.le⟩ hx0
  · rcases mul_eq_zero.1 heq with h0 | h0
    · exact h a ⟨le_rfl, hab⟩ h0
    · exact h b ⟨hab, le_rfl⟩ h0

/-- Below finitely many positive numbers there is a positive one. -/
theorem exists_pos_lt_finset (S : Finset ℝ) (hS : ∀ s ∈ S, 0 < s) : ∃ δ > 0, ∀ s ∈ S, δ < s := by
  classical
  induction S using Finset.induction_on with
  | empty => exact ⟨1, one_pos, by simp⟩
  | @insert a S ha ih =>
    obtain ⟨δ, hδ, hlt⟩ := ih fun s hs => hS s (mem_insert_of_mem hs)
    have ha0 := hS a (mem_insert_self a S)
    refine ⟨min δ (a / 2), lt_min hδ (by linarith), fun s hs => ?_⟩
    rcases mem_insert.1 hs with rfl | hs
    · exact (min_le_right _ _).trans_lt (by linarith)
    · exact (min_le_left _ _).trans_lt (hlt s hs)

/-! ### Curves that agree away from a window -/

/-- Pieces that agree on `[a, x)`, with the breaks of `f` among those of `f'`, give the same piece
just left of `x`. -/
theorem leftPiece_eq_of_agree {f f' : PiecewisePoly} (hsub : f.breaks ⊆ f'.breaks) {a x : ℝ}
    (hax : a < x) (hag : ∀ y, a ≤ y → y < x → f'.piece y = f.piece y) :
    f'.leftPiece x = f.leftPiece x := by
  have hy : max (f'.leftStart x) a < x := max_lt (f'.leftStart_lt x) hax
  have hgap' : f'.NoBreakBetween (max (f'.leftStart x) a) x := fun c hc =>
    (f'.leftStart_gap x c hc).imp (fun h => h.trans (le_max_left _ _)) id
  have hgap : f.NoBreakBetween (max (f'.leftStart x) a) x := fun c hc => hgap' c (hsub hc)
  rw [f'.leftPiece_eq hy hgap', f.leftPiece_eq hy hgap, hag _ (le_max_right _ _) hy]

theorem lowPoint_lt (f : PiecewisePoly) {c : ℝ} (hc : c ∈ f.breaks) : f.lowPoint < c := by
  unfold lowPoint; rw [dif_pos ⟨c, hc⟩]; linarith [Finset.min'_le f.breaks c hc]

/-- Splitting a knot of multiplicity `m` into `ξ` at `m − 1` and a new knot `e` at `1`, read on a
filter of the breaks. -/
theorem sum_filter_insert_split {B : Finset ℝ} {μ ν : ℝ → ℕ} {m : ℕ} {ξ e : ℝ} (P : ℝ → Prop)
    [DecidablePred P] (hξ : ξ ∈ B) (he : e ∉ B) (hμξ : μ ξ = m) (hm : 1 ≤ m) (hνξ : ν ξ = m - 1)
    (hνe : ν e = 1) (hν : ∀ c ∈ B, c ≠ ξ → ν c = μ c) :
    ∑ c ∈ (insert e B).filter P, ν c + (if P ξ then 1 else 0) =
      (if P e then 1 else 0) + ∑ c ∈ B.filter P, μ c := by
  have hrest : ∑ c ∈ B.filter P, ν c + (if P ξ then 1 else 0) = ∑ c ∈ B.filter P, μ c := by
    by_cases hPξ : P ξ
    · have hmem : ξ ∈ B.filter P := mem_filter.2 ⟨hξ, hPξ⟩
      have he' : ((B.filter P).erase ξ).sum ν = ((B.filter P).erase ξ).sum μ :=
        sum_congr rfl fun c hc => hν c (mem_filter.1 (mem_of_mem_erase hc)).1 (ne_of_mem_erase hc)
      rw [if_pos hPξ, ← add_sum_erase _ ν hmem, ← add_sum_erase _ μ hmem, hνξ, hμξ, he']
      have : ((B.filter P).erase ξ).sum μ = ∑ x ∈ (B.filter P).erase ξ, μ x := rfl
      omega
    · rw [if_neg hPξ, add_zero]
      exact sum_congr rfl fun c hc =>
        hν c (mem_filter.1 hc).1 fun h => hPξ (h ▸ (mem_filter.1 hc).2)
  rw [filter_insert]
  by_cases hPe : P e
  · rw [if_pos hPe, if_pos hPe, sum_insert fun h => he (mem_filter.1 h).1, hνe]; omega
  · rw [if_neg hPe, if_neg hPe]; omega

/-- **Localization, an interval to the right.** Breaks, pieces and multiplicities that agree to the
right of `p`, and pieces just left of `p` of the same sign, give the same interval count at `p`. -/
theorem intervalMult_eq_of_right {f f' : PiecewisePoly} {m : ℕ} {μ μ' : ℝ → ℕ} {p : ℝ}
    (hB : ∀ c, p < c → (c ∈ f'.breaks ↔ c ∈ f.breaks))
    (hP : ∀ c ∈ f.breaks, p < c → f'.piece c = f.piece c ∧ μ' c = μ c)
    (hL : ∀ y : ℝ,
      ((-1 : ℝ) ^ (f.leftPiece p).rootMultiplicity p * cofactorAt (f.leftPiece p) p * y < 0 ↔
        (-1 : ℝ) ^ (f'.leftPiece p).rootMultiplicity p * cofactorAt (f'.leftPiece p) p * y < 0)) :
    f'.intervalMult m μ' p = f.intervalMult m μ p := by
  classical
  by_cases hN : ∃ c ∈ f.breaks, p < c ∧ f.piece c ≠ 0
  · have hNn : (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).Nonempty :=
      let ⟨c, hc, h1, h2⟩ := hN; ⟨c, mem_filter.2 ⟨hc, h1, h2⟩⟩
    obtain ⟨hq, hpq, hq0⟩ := mem_filter.1 (min'_mem _ hNn)
    set q := (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' hNn
    have hmin : ∀ c ∈ f.breaks, p < c → f.piece c ≠ 0 → q ≤ c := fun c hc h1 h2 =>
      min'_le _ c (mem_filter.2 ⟨hc, h1, h2⟩)
    have hq' : q ∈ f'.breaks := (hB q hpq).2 hq
    have hpq' := (hP q hq hpq).1
    rw [f.intervalMult_eq hq hpq hq0 hmin, f'.intervalMult_eq hq' hpq (by rw [hpq']; exact hq0)
      fun c hc h1 h2 => by
        have hc' := (hB c h1).1 hc
        rw [(hP c hc' h1).1] at h2
        exact hmin c hc' h1 h2]
    have hset : f'.breaks.filter (fun c => p < c ∧ c < q) =
        f.breaks.filter (fun c => p < c ∧ c < q) := by
      ext c; simp only [mem_filter]; constructor
      · rintro ⟨hc, h1, h2⟩; exact ⟨(hB c h1).1 hc, h1, h2⟩
      · rintro ⟨hc, h1, h2⟩; exact ⟨(hB c h1).2 hc, h1, h2⟩
    rw [hset, sum_congr rfl fun c hc => (hP c (mem_filter.1 hc).1 (mem_filter.1 hc).2.1).2, hpq']
    exact ruleMult_congr (hL _).symm
  · have hN' : ∀ c ∈ f.breaks, p < c → f.piece c = 0 := fun c hc h1 => by
      by_contra h2; exact hN ⟨c, hc, h1, h2⟩
    rw [f.intervalMult_eq_of_none hN', f'.intervalMult_eq_of_none fun c hc h1 => by
      have hc' := (hB c h1).1 hc
      rw [(hP c hc' h1).1]; exact hN' c hc' h1]
    have hset : f'.breaks.filter (fun c => p < c) = f.breaks.filter (fun c => p < c) := by
      ext c; simp only [mem_filter]; constructor
      · rintro ⟨hc, h1⟩; exact ⟨(hB c h1).1 hc, h1⟩
      · rintro ⟨hc, h1⟩; exact ⟨(hB c h1).2 hc, h1⟩
    rw [hset, sum_congr rfl fun c hc => (hP c (mem_filter.1 hc).1 (mem_filter.1 hc).2).2]

/-- **Localization, an interval up to `q`.** Breaks, pieces and multiplicities that agree strictly
between `p` and its next nonzero break `q`, the same piece just left of `p`, and pieces at `q` of
the same sign, give the same interval count at `p`. -/
theorem intervalMult_eq_of_upto {f f' : PiecewisePoly} {m : ℕ} {μ μ' : ℝ → ℕ} {p q : ℝ}
    (hq : q ∈ f.breaks) (hpq : p < q) (hq0 : f.piece q ≠ 0)
    (hmin : ∀ c ∈ f.breaks, p < c → f.piece c ≠ 0 → q ≤ c)
    (hq' : q ∈ f'.breaks) (hq0' : f'.piece q ≠ 0)
    (hB : ∀ c, p < c → c < q → (c ∈ f'.breaks ↔ c ∈ f.breaks))
    (hP : ∀ c ∈ f.breaks, p < c → c < q → f'.piece c = f.piece c ∧ μ' c = μ c)
    (hL : f'.leftPiece p = f.leftPiece p)
    (hC : ∀ y : ℝ, (y * cofactorAt (f.piece q) q < 0 ↔ y * cofactorAt (f'.piece q) q < 0)) :
    f'.intervalMult m μ' p = f.intervalMult m μ p := by
  have hmin' : ∀ c ∈ f'.breaks, p < c → f'.piece c ≠ 0 → q ≤ c := fun c hc h1 h2 => by
    by_contra hcq
    have hcq' := lt_of_not_ge hcq
    have hc' := (hB c h1 hcq').1 hc
    rw [(hP c hc' h1 hcq').1] at h2
    exact hcq (hmin c hc' h1 h2)
  rw [f.intervalMult_eq hq hpq hq0 hmin, f'.intervalMult_eq hq' hpq hq0' hmin', hL]
  have hset : f'.breaks.filter (fun c => p < c ∧ c < q) =
      f.breaks.filter (fun c => p < c ∧ c < q) := by
    ext c; simp only [mem_filter]; constructor
    · rintro ⟨hc, h1, h2⟩; exact ⟨(hB c h1 h2).1 hc, h1, h2⟩
    · rintro ⟨hc, h1, h2⟩; exact ⟨(hB c h1 h2).2 hc, h1, h2⟩
  rw [hset, sum_congr rfl fun c hc =>
    (hP c (mem_filter.1 hc).1 (mem_filter.1 hc).2.1 (mem_filter.1 hc).2.2).2]
  exact ruleMult_congr (hC _).symm

/-- The left-end count is compared through its first nonzero break. -/
theorem leftEndMult_le_of {f f' : PiecewisePoly} {m : ℕ} {μ μ' : ℝ → ℕ}
    (h : ∀ c0 ∈ f.breaks, f.piece f.lowPoint = 0 → f.piece c0 ≠ 0 →
      (∀ c ∈ f.breaks, f.piece c ≠ 0 → c0 ≤ c) →
      m + ∑ c ∈ f.breaks.filter (· < c0), μ c ≤ f'.leftEndMult m μ') :
    f.leftEndMult m μ ≤ f'.leftEndMult m μ' := by
  classical
  by_cases hlow : f.piece f.lowPoint = 0
  · by_cases hN : (f.breaks.filter fun c => f.piece c ≠ 0).Nonempty
    · obtain ⟨hq, hq0⟩ := mem_filter.1 (min'_mem _ hN)
      have hmin : ∀ c ∈ f.breaks, f.piece c ≠ 0 →
          (f.breaks.filter fun c => f.piece c ≠ 0).min' hN ≤ c :=
        fun c hc hc0 => min'_le _ c (mem_filter.2 ⟨hc, hc0⟩)
      rw [f.leftEndMult_eq hlow hq hq0 hmin]
      exact h _ hq hlow hq0 hmin
    · have : f.leftEndMult m μ = 0 := by unfold leftEndMult; rw [if_pos hlow, dif_neg hN]
      rw [this]; exact Nat.zero_le _
  · have : f.leftEndMult m μ = 0 := by unfold leftEndMult; rw [if_neg hlow]
    rw [this]; exact Nat.zero_le _

open Classical in
/-- The isolated contribution at `t`. -/
noncomputable def isoTerm (F : PiecewisePoly) (t : ℝ) : ℕ :=
  if F.leftPiece t ≠ 0 ∧ F.piece t ≠ 0 then isolatedMult (F.leftPiece t) (F.piece t) t else 0

theorem isolatedPart_eq_sum_isoTerm (F : PiecewisePoly) :
    F.isolatedPart = ∑ t ∈ F.zeroSupport, F.isoTerm t := rfl

theorem sum_isoTerm_le (F : PiecewisePoly) (U : Finset ℝ) :
    ∑ t ∈ U, F.isoTerm t ≤ F.isolatedPart := sum_le_isolatedPart F U

open Classical in
/-- **S125d (d), localization.** Let `f'` agree with `f` in its pieces and the pieces just left,
off a window `K` that holds no point of `f`'s zero support but `ξ`. If the window's points `W`
count at least what `f` counts at `ξ`, every zero interval of `f` starts one of `f'` that counts
at least as much, and the left end counts at least as much, then `f'` counts at least as many
zeros. -/
theorem zeroCount_le_of_local {f f' : PiecewisePoly} {m : ℕ} {μ μ' : ℝ → ℕ} {ξ : ℝ} {K : Set ℝ}
    (hout : ∀ x ∉ K, f'.piece x = f.piece x ∧ f'.leftPiece x = f.leftPiece x)
    (hzs : ∀ z ∈ f.zeroSupport, z ∈ K → z = ξ) (W : Finset ℝ) (hW : ∀ w ∈ W, w ∈ K)
    (hwin : f.isoTerm ξ ≤ ∑ w ∈ W, f'.isoTerm w)
    (hint : ∀ p ∈ f.breaks, f.leftPiece p ≠ 0 → f.piece p = 0 →
      p ∈ f'.breaks ∧ f'.leftPiece p ≠ 0 ∧ f'.piece p = 0 ∧
        f.intervalMult m μ p ≤ f'.intervalMult m μ' p)
    (hend : f.leftEndMult m μ ≤ f'.leftEndMult m μ') :
    f.zeroCount m μ ≤ f'.zeroCount m μ' := by
  have hiso : f.isolatedPart ≤ f'.isolatedPart := by
    have h1 : f.isolatedPart ≤ ∑ z ∈ f.zeroSupport.erase ξ, f.isoTerm z + f.isoTerm ξ := by
      rw [isolatedPart_eq_sum_isoTerm]
      by_cases hξ : ξ ∈ f.zeroSupport
      · rw [← add_sum_erase _ _ hξ]; omega
      · rw [erase_eq_of_notMem hξ]; omega
    have h2 : ∑ z ∈ f.zeroSupport.erase ξ, f.isoTerm z =
        ∑ z ∈ f.zeroSupport.erase ξ, f'.isoTerm z :=
      sum_congr rfl fun z hz => by
        have hzK : z ∉ K := fun h => (ne_of_mem_erase hz) (hzs z (mem_of_mem_erase hz) h)
        obtain ⟨h1, h2⟩ := hout z hzK
        simp only [isoTerm, h1, h2]
    have hdisj : Disjoint (f.zeroSupport.erase ξ) W := disjoint_left.2 fun z hz hzW =>
      (ne_of_mem_erase hz) (hzs z (mem_of_mem_erase hz) (hW z hzW))
    have h3 := sum_isoTerm_le f' (f.zeroSupport.erase ξ ∪ W)
    rw [sum_union hdisj] at h3
    omega
  have hsum : ∑ p ∈ f.breaks.filter (fun p => f.leftPiece p ≠ 0 ∧ f.piece p = 0),
        f.intervalMult m μ p ≤
      ∑ p ∈ f'.breaks.filter (fun p => f'.leftPiece p ≠ 0 ∧ f'.piece p = 0),
        f'.intervalMult m μ' p := by
    refine (sum_le_sum fun p hp => ?_).trans (sum_le_sum_of_subset_of_nonneg (fun p hp => ?_)
      fun _ _ _ => Nat.zero_le _)
    · obtain ⟨hpB, hL, hR⟩ := mem_filter.1 hp
      exact (hint p hpB hL hR).2.2.2
    · obtain ⟨hpB, hL, hR⟩ := mem_filter.1 hp
      obtain ⟨h1, h2, h3, -⟩ := hint p hpB hL hR
      exact mem_filter.2 ⟨h1, h2, h3⟩
  unfold zeroCount
  omega

/-! ### The count depends on the multiplicities at the breaks only -/

theorem intervalMult_congr_mult (f : PiecewisePoly) {m : ℕ} {μ ν : ℝ → ℕ}
    (h : ∀ b ∈ f.breaks, μ b = ν b) (p : ℝ) : f.intervalMult m μ p = f.intervalMult m ν p :=
  intervalMult_eq_of_right (fun _ _ => Iff.rfl) (fun c hc _ => ⟨rfl, h c hc⟩) fun _ => Iff.rfl

theorem leftEndMult_congr_mult (f : PiecewisePoly) {m : ℕ} {μ ν : ℝ → ℕ}
    (h : ∀ b ∈ f.breaks, μ b = ν b) : f.leftEndMult m μ = f.leftEndMult m ν := by
  refine le_antisymm (leftEndMult_le_of fun c0 hc0 hlow hq0 hmin => ?_)
    (leftEndMult_le_of fun c0 hc0 hlow hq0 hmin => ?_)
  · rw [f.leftEndMult_eq hlow hc0 hq0 hmin,
      sum_congr rfl fun c hc => h c (mem_filter.1 hc).1]
  · rw [f.leftEndMult_eq hlow hc0 hq0 hmin,
      sum_congr rfl fun c hc => (h c (mem_filter.1 hc).1).symm]

theorem zeroCount_congr_mult (f : PiecewisePoly) {m : ℕ} {μ ν : ℝ → ℕ}
    (h : ∀ b ∈ f.breaks, μ b = ν b) : f.zeroCount m μ = f.zeroCount m ν := by
  unfold zeroCount
  rw [sum_congr rfl fun p _ => f.intervalMult_congr_mult h p, f.leftEndMult_congr_mult h]

theorem InSpace.congr_mult {f : PiecewisePoly} {m : ℕ} {μ ν : ℝ → ℕ} (hf : f.InSpace m μ)
    (h : ∀ b ∈ f.breaks, ν b = μ b) : f.InSpace m ν := by
  obtain ⟨hdeg, hmult, hagree⟩ := hf
  refine ⟨hdeg, fun b hb => by rw [h b hb]; exact hmult b hb, fun x b hxb hgap j hj => ?_⟩
  by_cases hb : b ∈ f.breaks
  · exact hagree x b hxb hgap j (by rw [← h b hb]; exact hj)
  · rw [f.piece_eq_of_notMem hb hxb.le hgap]

/-! ### S125d (a): the mirrored curve -/

/-- **S125d (a), the mirrored piece** on `[ξ, ξ + δ)`: `p_R − c₀·((ξ + δ − x)/δ)^{m−1}`. -/
noncomputable def splitPieceR (g : PiecewisePoly) (m : ℕ) (ξ δ : ℝ) : ℝ[X] :=
  g.piece ξ + C (-g.valueJump ξ) * (C (-δ⁻¹) * (X - C (ξ + δ))) ^ (m - 1)

/-- **S125d (a), the mirrored curve**: `g` with its piece on `[ξ, ξ + δ)` replaced by
`splitPieceR`, with a break at `ξ + δ` added. -/
noncomputable def splitCurveR (g : PiecewisePoly) (m : ℕ) (ξ δ : ℝ) : PiecewisePoly where
  breaks := insert (ξ + δ) (insert ξ g.breaks)
  piece x := if ξ ≤ x ∧ x < ξ + δ then g.splitPieceR m ξ δ else g.piece x
  piece_eq x y hxy h := by
    have hξ := h ξ (mem_insert_of_mem (mem_insert_self _ _))
    have hδ := h (ξ + δ) (mem_insert_self _ _)
    by_cases hx : ξ ≤ x ∧ x < ξ + δ <;> by_cases hy : ξ ≤ y ∧ y < ξ + δ
    · rw [if_pos hx, if_pos hy]
    · exfalso
      have : ξ + δ ≤ y := by
        by_contra h'
        exact hy ⟨hx.1.trans hxy, lt_of_not_ge h'⟩
      rcases hδ with h1 | h1
      · exact absurd hx.2 (not_lt.2 h1)
      · exact absurd this (not_le.2 h1)
    · exfalso
      have hx' : x < ξ := by
        by_contra h'
        exact hx ⟨le_of_not_gt h', lt_of_le_of_lt hxy hy.2⟩
      rcases hξ with h1 | h1
      · exact absurd h1 (not_le.2 hx')
      · exact absurd hy.1 (not_le.2 h1)
    · rw [if_neg hx, if_neg hy]
      exact g.piece_eq x y hxy fun b hb => h b (mem_insert_of_mem (mem_insert_of_mem hb))

/-- The multiplicities after the mirrored split: `1` at `ξ + δ`, `m − 1` at `ξ`, `μ` elsewhere. -/
noncomputable def splitMultR (μ : ℝ → ℕ) (m : ℕ) (ξ δ : ℝ) (x : ℝ) : ℕ :=
  if x = ξ + δ then 1 else if x = ξ then m - 1 else μ x

/-- **S125d (a), the mirrored membership.** If `g` lies in the space of order `m ≥ 2` with
multiplicities `μ`, `ξ` is a break, and `g` has no break in `(ξ, ξ + δ]`, then the mirrored curve
lies in the space with multiplicity `1` at `ξ + δ`, `m − 1` at `ξ`, and `μ` elsewhere. -/
theorem splitCurveR_inSpace {g : PiecewisePoly} {m : ℕ} (hm : 2 ≤ m) {μ : ℝ → ℕ}
    (hg : g.InSpace m μ) {ξ δ : ℝ} (hgap : ∀ b ∈ g.breaks, ξ < b → ξ + δ < b) (hδ : 0 < δ) :
    (g.splitCurveR m ξ δ).InSpace m (splitMultR μ m ξ δ) := by
  obtain ⟨hdeg, hmult, hagree⟩ := hg
  have hξδ : ξ + δ ≠ ξ := by linarith
  have hpieceS : ∀ x, ξ ≤ x ∧ x < ξ + δ → (g.splitCurveR m ξ δ).piece x = g.splitPieceR m ξ δ :=
    fun x hx => if_pos hx
  have hpieceG : ∀ x, ¬ (ξ ≤ x ∧ x < ξ + δ) → (g.splitCurveR m ξ δ).piece x = g.piece x :=
    fun x hx => if_neg hx
  have hR : (g.piece ξ).natDegree < m := hdeg _
  refine ⟨fun x => ?_, fun b hb => ?_, ?_⟩
  · by_cases hx : ξ ≤ x ∧ x < ξ + δ
    · rw [hpieceS x hx, splitPieceR]
      refine lt_of_le_of_lt (natDegree_add_le _ _) (max_lt hR ?_)
      refine lt_of_le_of_lt (natDegree_C_mul_le _ _) (lt_of_le_of_lt (natDegree_pow_le) ?_)
      have h1 : (C (-δ⁻¹) * (X - C (ξ + δ))).natDegree ≤ 1 :=
        (natDegree_C_mul_le _ _).trans (natDegree_X_sub_C_le _)
      calc (m - 1) * (C (-δ⁻¹) * (X - C (ξ + δ))).natDegree ≤ (m - 1) * 1 :=
            Nat.mul_le_mul_left _ h1
        _ < m := by omega
    · rw [hpieceG x hx]; exact hdeg x
  · unfold splitMultR
    rcases mem_insert.1 hb with rfl | hb'
    · rw [if_pos rfl]; omega
    · rcases mem_insert.1 hb' with rfl | hb''
      · rw [if_neg (Ne.symm hξδ), if_pos rfl]; omega
      · split_ifs
        · omega
        · omega
        · exact hmult b hb''
  · intro x b hxb hgapxb j hj
    have hgapG : g.NoBreakBetween x b := fun c hc =>
      hgapxb c (mem_insert_of_mem (mem_insert_of_mem hc))
    by_cases hbδ : b = ξ + δ
    · -- the new simple knot: the mirrored piece on the left, `p_R` at `b`
      subst hbδ
      have hj' : j < m - 1 := by unfold splitMultR at hj; rw [if_pos rfl] at hj; omega
      have hxw : ξ ≤ x ∧ x < ξ + δ := by
        refine ⟨?_, hxb⟩
        rcases hgapxb ξ (mem_insert_of_mem (mem_insert_self _ _)) with h1 | h1
        · exact h1
        · linarith
      have hbw : ¬ (ξ ≤ ξ + δ ∧ ξ + δ < ξ + δ) := fun h => lt_irrefl _ h.2
      rw [hpieceS x hxw, hpieceG _ hbw]
      have hpe : g.piece (ξ + δ) = g.piece ξ :=
        g.piece_eq ξ (ξ + δ) (by linarith) fun c hc => by
          by_cases hcξ : c ≤ ξ
          · exact Or.inl hcξ
          · exact Or.inr (hgap c hc (lt_of_not_ge hcξ))
      rw [hpe, splitPieceR, iterate_derivative_add', Polynomial.eval_add,
        iterate_derivative_power_eval hj', add_zero]
    by_cases hbξ : b = ξ
    · -- the reduced knot: only the value, where `p_L` meets the mirrored piece
      rw [hbξ] at hxb hgapxb hj ⊢
      have hj0 : j = 0 := by
        unfold splitMultR at hj; rw [if_neg (Ne.symm hξδ), if_pos rfl] at hj; omega
      rw [hj0]
      have hxw : ¬ (ξ ≤ x ∧ x < ξ + δ) := fun h => (not_le.2 hxb) h.1
      rw [hpieceG x hxw, hpieceS ξ ⟨le_rfl, by linarith⟩]
      have hgapG' : g.NoBreakBetween x ξ := fun c hc =>
        hgapxb c (mem_insert_of_mem (mem_insert_of_mem hc))
      rw [← g.leftPiece_eq hxb hgapG']
      simp only [Function.iterate_zero, id, splitPieceR, Polynomial.eval_add, Polynomial.eval_mul,
        Polynomial.eval_pow, Polynomial.eval_C, Polynomial.eval_sub, Polynomial.eval_X, valueJump]
      rw [show -δ⁻¹ * (ξ - (ξ + δ)) = 1 by field_simp; ring, one_pow, mul_one]
      ring
    · -- elsewhere the multiplicity is `μ b`
      have hjμ : j + μ b < m := by unfold splitMultR at hj; rwa [if_neg hbδ, if_neg hbξ] at hj
      by_cases hbw : ξ < b ∧ b < ξ + δ
      · -- inside the window both sides carry the mirrored piece
        have hxw : ξ ≤ x ∧ x < ξ + δ := by
          refine ⟨?_, hxb.trans hbw.2⟩
          rcases hgapxb ξ (mem_insert_of_mem (mem_insert_self _ _)) with h1 | h1
          · exact h1
          · linarith [hbw.1]
        rw [hpieceS x hxw, hpieceS b ⟨hbw.1.le, hbw.2⟩]
      · have hbw' : ¬ (ξ ≤ b ∧ b < ξ + δ) := fun h =>
          hbw ⟨lt_of_le_of_ne h.1 (Ne.symm hbξ), h.2⟩
        have hxw : ¬ (ξ ≤ x ∧ x < ξ + δ) := by
          rintro ⟨h1, h2⟩
          have hbξ' : ξ + δ ≤ b := by
            by_contra h'
            exact hbw' ⟨h1.trans hxb.le, lt_of_not_ge h'⟩
          rcases hgapxb (ξ + δ) (mem_insert_self _ _) with h3 | h3
          · linarith
          · exact hbδ (le_antisymm h3 hbξ')
        rw [hpieceG x hxw, hpieceG b hbw']
        exact hagree x b hxb hgapG j hjμ

/-- **S125d (a), the mirrored total multiplicity.** With `ξ` a break of multiplicity `m` and
`ξ + δ` not a break, the mirrored split keeps `Σ μ`. -/
theorem splitCurveR_sum_mult {g : PiecewisePoly} {m : ℕ} (hm : 2 ≤ m) {μ : ℝ → ℕ} {ξ δ : ℝ}
    (hξ : ξ ∈ g.breaks) (hμξ : μ ξ = m) (hξδ : ξ + δ ∉ g.breaks) (hδ : 0 < δ) :
    ∑ b ∈ (g.splitCurveR m ξ δ).breaks, splitMultR μ m ξ δ b = ∑ b ∈ g.breaks, μ b := by
  have hne : ξ + δ ≠ ξ := by linarith
  change ∑ b ∈ insert (ξ + δ) (insert ξ g.breaks), splitMultR μ m ξ δ b = _
  rw [insert_eq_of_mem hξ, sum_insert hξδ, ← add_sum_erase _ _ hξ, ← add_sum_erase _ _ hξ]
  have hrest : ∑ b ∈ g.breaks.erase ξ, splitMultR μ m ξ δ b = ∑ b ∈ g.breaks.erase ξ, μ b :=
    sum_congr rfl fun b hb => by
      unfold splitMultR
      rw [if_neg (fun (h : b = ξ + δ) => hξδ (h ▸ (mem_erase.1 hb).2)), if_neg (mem_erase.1 hb).1]
  rw [hrest]
  unfold splitMultR
  rw [if_pos rfl, if_neg (Ne.symm hne), if_pos rfl, hμξ]
  omega

/-! ### The split pieces at `ξ` -/

theorem eval_derivative_power (c a b x : ℝ) (k : ℕ) :
    (derivative (C c * (C a * (X - C b)) ^ k)).eval x = c * k * (a * (x - b)) ^ (k - 1) * a := by
  rw [derivative_C_mul, derivative_pow, derivative_C_mul, derivative_X_sub_C]
  simp only [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_sub,
    Polynomial.eval_X, mul_one]
  ring

variable {g : PiecewisePoly}

theorem splitPiece_eval_left {m : ℕ} (hm : 2 ≤ m) (ξ δ : ℝ) :
    (g.splitPiece m ξ δ).eval (ξ - δ) = (g.leftPiece ξ).eval (ξ - δ) := by
  simp only [splitPiece, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
    Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C, sub_self, mul_zero,
    zero_pow (show m - 1 ≠ 0 by omega), add_zero]

theorem splitPiece_eval_xi (m : ℕ) {ξ δ : ℝ} (hδ : δ ≠ 0) :
    (g.splitPiece m ξ δ).eval ξ = (g.piece ξ).eval ξ := by
  simp only [splitPiece, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
    Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C, valueJump]
  rw [show δ⁻¹ * (ξ - (ξ - δ)) = 1 by field_simp; ring, one_pow, mul_one]
  ring

theorem splitPiece_deriv_xi (m : ℕ) {ξ δ : ℝ} (hδ : δ ≠ 0) :
    (derivative (g.splitPiece m ξ δ)).eval ξ =
      (derivative (g.leftPiece ξ)).eval ξ + g.valueJump ξ * (m - 1 : ℕ) * δ⁻¹ := by
  rw [splitPiece, derivative_add, Polynomial.eval_add, eval_derivative_power,
    show δ⁻¹ * (ξ - (ξ - δ)) = 1 by field_simp; ring, one_pow, mul_one]

theorem splitPieceR_eval_right {m : ℕ} (hm : 2 ≤ m) (ξ δ : ℝ) :
    (g.splitPieceR m ξ δ).eval (ξ + δ) = (g.piece ξ).eval (ξ + δ) := by
  simp only [splitPieceR, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
    Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C, sub_self, mul_zero,
    zero_pow (show m - 1 ≠ 0 by omega), add_zero]

theorem splitPieceR_eval_xi (m : ℕ) {ξ δ : ℝ} (hδ : δ ≠ 0) :
    (g.splitPieceR m ξ δ).eval ξ = (g.leftPiece ξ).eval ξ := by
  simp only [splitPieceR, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
    Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C, valueJump]
  rw [show -δ⁻¹ * (ξ - (ξ + δ)) = 1 by field_simp; ring, one_pow, mul_one]
  ring

theorem splitPieceR_deriv_xi (m : ℕ) {ξ δ : ℝ} (hδ : δ ≠ 0) :
    (derivative (g.splitPieceR m ξ δ)).eval ξ =
      (derivative (g.piece ξ)).eval ξ + g.valueJump ξ * (m - 1 : ℕ) * δ⁻¹ := by
  rw [splitPieceR, derivative_add, Polynomial.eval_add, eval_derivative_power,
    show -δ⁻¹ * (ξ - (ξ + δ)) = 1 by field_simp; ring, one_pow, mul_one]
  ring

/-- For `δ` small against the jump, the split piece's slope at `ξ` has the jump's sign. -/
theorem mul_pos_of_dominant {c₀ a δ : ℝ} {m : ℕ} (hm : 2 ≤ m) (hδ : 0 < δ) (hc : c₀ ≠ 0)
    (hdom : δ * |a| < |c₀|) : 0 < c₀ * (a + c₀ * (m - 1 : ℕ) * δ⁻¹) := by
  have hm1 : (1 : ℝ) ≤ ((m - 1 : ℕ) : ℝ) := by exact_mod_cast (by omega : 1 ≤ m - 1)
  have hca : -(|c₀| * |a|) ≤ c₀ * a := by rw [← abs_mul]; exact neg_abs_le _
  have hsq : |c₀| * |c₀| = c₀ * c₀ := by rw [← abs_mul, abs_mul_self]
  have hc2 : 0 < |c₀| := abs_pos.2 hc
  have h1 := mul_le_mul_of_nonneg_left hca hδ.le
  have h2 := mul_lt_mul_of_pos_left hdom hc2
  have h3 := mul_le_mul_of_nonneg_left hm1 (mul_self_nonneg c₀)
  have key : 0 < δ * (c₀ * (a + c₀ * ((m - 1 : ℕ) : ℝ) * δ⁻¹)) := by
    have : δ * (c₀ * (a + c₀ * ((m - 1 : ℕ) : ℝ) * δ⁻¹)) =
        δ * (c₀ * a) + c₀ * c₀ * ((m - 1 : ℕ) : ℝ) := by field_simp
    rw [this]
    nlinarith
  exact pos_of_mul_pos_right key hδ.le

/-! ### S125d (b): one `δ` -/

/-- A root of a nonzero piece lies in the zero support. -/
theorem mem_zeroSupport_of_root (y : ℝ) {z : ℝ} (hP : g.piece y ≠ 0)
    (hz : (g.piece y).eval z = 0) : z ∈ g.zeroSupport := by
  classical
  exact mem_union_right _ (mem_biUnion.2 ⟨g.piece y, mem_filter.2 ⟨g.piece_mem_pieceValues y, hP⟩,
    Multiset.mem_toFinset.2 ((mem_roots hP).2 hz)⟩)

theorem breaks_subset_zeroSupport : g.breaks ⊆ g.zeroSupport := by
  classical
  exact fun b hb => mem_union_left _ hb

/-- The window conditions on `δ`: every point of the zero support other than `ξ` lies farther
than `δ` from `ξ`. -/
def WindowFree (g : PiecewisePoly) (ξ δ : ℝ) : Prop :=
  0 < δ ∧ ∀ z ∈ g.zeroSupport, z ≠ ξ → δ < |z - ξ|

theorem WindowFree.gap_left {ξ δ : ℝ} (h : g.WindowFree ξ δ) {b : ℝ} (hb : b ∈ g.breaks)
    (hbξ : b < ξ) : b < ξ - δ := by
  have := h.2 b (breaks_subset_zeroSupport hb) hbξ.ne
  rw [abs_of_neg (by linarith)] at this
  linarith

theorem WindowFree.gap_right {ξ δ : ℝ} (h : g.WindowFree ξ δ) {b : ℝ} (hb : b ∈ g.breaks)
    (hbξ : ξ < b) : ξ + δ < b := by
  have := h.2 b (breaks_subset_zeroSupport hb) hbξ.ne'
  rw [abs_of_pos (by linarith)] at this
  linarith

/-- Inside `[ξ − δ, ξ + δ]` the zero support holds only `ξ`. -/
theorem WindowFree.eq_of_mem {ξ δ : ℝ} (h : g.WindowFree ξ δ) {z : ℝ} (hz : z ∈ g.zeroSupport)
    (h1 : ξ - δ ≤ z) (h2 : z ≤ ξ + δ) : z = ξ := by
  by_contra hne
  have h3 := h.2 z hz hne
  have h4 : |z - ξ| ≤ δ := abs_le.2 ⟨by linarith, by linarith⟩
  linarith

theorem WindowFree.eval_ne {ξ δ : ℝ} (h : g.WindowFree ξ δ) (y : ℝ) (hP : g.piece y ≠ 0) {z : ℝ}
    (h1 : ξ - δ ≤ z) (h2 : z ≤ ξ + δ) (hzξ : z ≠ ξ) : (g.piece y).eval z ≠ 0 := fun h0 =>
  hzξ (h.eq_of_mem (mem_zeroSupport_of_root y hP h0) h1 h2)

/-! ### S125d (c): the count at `ξ`, split to the left -/

theorem splitCurve_breaks_eq {m : ℕ} {ξ δ : ℝ} (hξ : ξ ∈ g.breaks) :
    (g.splitCurve m ξ δ).breaks = insert (ξ - δ) g.breaks := by
  change insert (ξ - δ) (insert ξ g.breaks) = _
  rw [insert_eq_of_mem hξ]

theorem breaks_subset_splitCurve {m : ℕ} {ξ δ : ℝ} : g.breaks ⊆ (g.splitCurve m ξ δ).breaks :=
  fun _ hb => mem_insert_of_mem (mem_insert_of_mem hb)

/-- A break is in the split's breaks exactly when it is in `g`'s, away from the new knot. -/
theorem mem_insert_iff_of_ne {B : Finset ℝ} {e c : ℝ} (h : c ≠ e) : c ∈ insert e B ↔ c ∈ B := by
  rw [mem_insert]
  exact ⟨fun h' => h'.resolve_left h, Or.inr⟩

/-- **S125d (c), the split to the left.** Where `p_L(ξ) ≠ 0`, with `δ` window-free and below the
jump's threshold, splitting the `m`-tuple knot `ξ` to the left loses no zeros. -/
theorem zeroCount_le_splitCurve {m : ℕ} (hm : 2 ≤ m) {μ : ℝ → ℕ} {ξ δ : ℝ} (hξ : ξ ∈ g.breaks)
    (hμξ : μ ξ = m) (hw : g.WindowFree ξ δ)
    (hdom : g.valueJump ξ ≠ 0 → δ * |(derivative (g.leftPiece ξ)).eval ξ| < |g.valueJump ξ|)
    (hL : (g.leftPiece ξ).eval ξ ≠ 0) :
    g.zeroCount m μ ≤ (g.splitCurve m ξ δ).zeroCount m (splitMult μ m ξ δ) := by
  classical
  set f' := g.splitCurve m ξ δ with hf'
  set μ' := splitMult μ m ξ δ with hμ'
  set q := g.splitPiece m ξ δ with hq
  have hδ := hw.1
  have hδ0 : δ ≠ 0 := hδ.ne'
  have hpL0 : g.leftPiece ξ ≠ 0 := fun h => hL (by rw [h, Polynomial.eval_zero])
  have hbr : f'.breaks = insert (ξ - δ) g.breaks := splitCurve_breaks_eq hξ
  have hsub : g.breaks ⊆ f'.breaks := breaks_subset_splitCurve
  have hpS : ∀ x, ξ - δ ≤ x → x < ξ → f'.piece x = q := fun x h1 h2 => if_pos ⟨h1, h2⟩
  have hpG : ∀ x, ¬ (ξ - δ ≤ x ∧ x < ξ) → f'.piece x = g.piece x := fun x h => if_neg h
  have hμo : ∀ c, c ≠ ξ - δ → c ≠ ξ → μ' c = μ c := fun c h1 h2 => by
    simp only [hμ', splitMult, if_neg h1, if_neg h2]
  -- outside the closed window the pieces and the pieces just left agree
  have hout : ∀ x ∉ Set.Icc (ξ - δ) ξ,
      f'.piece x = g.piece x ∧ f'.leftPiece x = g.leftPiece x := by
    intro x hx
    rcases lt_or_ge x (ξ - δ) with h1 | h1
    · exact ⟨hpG x fun h => by linarith [h.1], leftPiece_eq_of_agree hsub (a := x - 1)
        (by linarith) fun y _ hy => hpG y fun h => by linarith [h.1]⟩
    · have h2 : ξ < x := lt_of_not_ge fun h => hx ⟨h1, h⟩
      exact ⟨hpG x fun h => by linarith [h.2], leftPiece_eq_of_agree hsub h2
        fun y hy _ => hpG y fun h => by linarith [h.2]⟩
  have hpξ : f'.piece ξ = g.piece ξ := hpG ξ fun h => lt_irrefl _ h.2
  have hlξ : f'.leftPiece ξ = q := by
    rw [f'.leftPiece_eq (x := ξ - δ) (by linarith) fun c hc => ?_, hpS _ le_rfl (by linarith)]
    rw [hbr] at hc
    rcases mem_insert.1 hc with rfl | hc
    · exact Or.inl le_rfl
    · by_cases hcξ : c < ξ
      · exact Or.inl (hw.gap_left hc hcξ).le
      · exact Or.inr (not_lt.1 hcξ)
  -- the split piece is nonzero, and `p_L` keeps its sign on the window
  have hqL : q.eval (ξ - δ) = (g.leftPiece ξ).eval (ξ - δ) := splitPiece_eval_left hm ξ δ
  have hpLne : ∀ z, ξ - δ ≤ z → z ≤ ξ → (g.leftPiece ξ).eval z ≠ 0 := fun z h1 h2 => by
    rcases eq_or_ne z ξ with rfl | hz
    · exact hL
    · exact hw.eval_ne (g.leftStart ξ) hpL0 h1 (by linarith) hz
  have hq0 : q ≠ 0 := fun h =>
    hpLne (ξ - δ) le_rfl (by linarith) (by rw [← hqL, h, Polynomial.eval_zero])
  have hsign : 0 < (g.leftPiece ξ).eval (ξ - δ) * (g.leftPiece ξ).eval ξ :=
    mul_pos_of_no_root _ (by linarith) fun z hz => hpLne z hz.1 hz.2
  -- where `p_R(ξ) = 0`, the split piece has a simple root at `ξ`, entered from `p_L`'s side
  have hsimple : (g.piece ξ).eval ξ = 0 →
      q.rootMultiplicity ξ = 1 ∧ 0 < (g.leftPiece ξ).eval ξ * -(cofactorAt q ξ) := by
    intro hR
    have hc : g.valueJump ξ = -(g.leftPiece ξ).eval ξ := by simp only [valueJump, hR, zero_sub]
    have hc0 : g.valueJump ξ ≠ 0 := by rw [hc]; exact neg_ne_zero.2 hL
    have hd := mul_pos_of_dominant hm hδ hc0 (hdom hc0)
    have hd' := splitPiece_deriv_xi (g := g) m hδ0 (ξ := ξ)
    have hqξ : q.eval ξ = 0 := by rw [hq, splitPiece_eval_xi m hδ0, hR]
    have hdne : (derivative q).eval ξ ≠ 0 := fun h => by
      rw [← hd', h, mul_zero] at hd; exact lt_irrefl _ hd
    obtain ⟨h1, h2⟩ := simple_root hqξ hdne
    refine ⟨h1, ?_⟩
    have : (g.leftPiece ξ).eval ξ * -((derivative q).eval ξ) =
        g.valueJump ξ * ((derivative q).eval ξ) := by rw [hc]; ring
    rw [h2, this, hd']
    exact hd
  -- S125d (c): the window counts at least what `g` counts at `ξ`
  have hwin : ∃ W : Finset ℝ, (∀ w ∈ W, w ∈ Set.Icc (ξ - δ) ξ) ∧
      g.isoTerm ξ ≤ ∑ w ∈ W, f'.isoTerm w := by
    by_cases hR0 : g.piece ξ = 0
    · refine ⟨∅, by simp, ?_⟩
      have : g.isoTerm ξ = 0 := by unfold isoTerm; rw [if_neg fun h => h.2 hR0]
      rw [this]; exact Nat.zero_le _
    have hrL : (g.leftPiece ξ).rootMultiplicity ξ = 0 := rootMultiplicity_eq_zero hL
    by_cases hRξ : (g.piece ξ).eval ξ = 0
    · refine ⟨{ξ}, fun w hw' => by rw [mem_singleton.1 hw']; exact ⟨by linarith, le_rfl⟩, ?_⟩
      rw [sum_singleton]
      obtain ⟨hr1, hsg⟩ := hsimple hRξ
      have hrR : 1 ≤ (g.piece ξ).rootMultiplicity ξ := (rootMultiplicity_pos hR0).2 hRξ
      unfold isoTerm
      rw [if_pos ⟨hpL0, hR0⟩, hlξ, hpξ, if_pos ⟨hq0, hR0⟩, isolatedMult_eq_ruleMult,
        isolatedMult_eq_ruleMult, hr1, hrL, cofactorAt_of_rootMultiplicity_zero hrL,
        max_eq_right hrR, max_eq_right (Nat.zero_le _), pow_zero, pow_one, one_mul, neg_one_mul]
      exact le_of_eq (ruleMult_congr
        (neg_iff_of_mul_pos hsg (mul_self_pos.2 (cofactorAt_ne_zero hR0 ξ))))
    · have hrR : (g.piece ξ).rootMultiplicity ξ = 0 := rootMultiplicity_eq_zero hRξ
      have hval : g.isoTerm ξ = ruleMult 0 ((g.leftPiece ξ).eval ξ * (g.piece ξ).eval ξ) := by
        unfold isoTerm
        rw [if_pos ⟨hpL0, hR0⟩, isolatedMult_eq_ruleMult, hrL, hrR, max_self, pow_zero, one_mul,
          cofactorAt_of_rootMultiplicity_zero hrL, cofactorAt_of_rootMultiplicity_zero hrR]
      by_cases hneg : (g.leftPiece ξ).eval ξ * (g.piece ξ).eval ξ < 0
      · -- a jump through zero: the split piece has a root inside the window
        have hends : q.eval (ξ - δ) * q.eval ξ < 0 := by
          rw [hqL, hq, splitPiece_eval_xi m hδ0]
          nlinarith [hsign, hneg, mul_self_pos.2 hL]
        obtain ⟨x0, hx0, hqx0⟩ := exists_root_of_mul_neg q (by linarith) hends
        refine ⟨{x0}, fun w hw' => by
          rw [mem_singleton.1 hw']; exact ⟨hx0.1.le, hx0.2.le⟩, ?_⟩
        rw [sum_singleton, hval]
        have hx0b : x0 ∉ f'.breaks := by
          rw [hbr]; intro h
          rcases mem_insert.1 h with h | h
          · linarith [hx0.1]
          · have := hw.gap_left h hx0.2; linarith [hx0.1]
        have hpx0 : f'.piece x0 = q := hpS x0 hx0.1.le hx0.2
        have hlx0 : f'.leftPiece x0 = q := by rw [f'.leftPiece_eq_of_notMem hx0b, hpx0]
        unfold isoTerm
        rw [hlx0, hpx0, if_pos ⟨hq0, hq0⟩]
        have h1 : 0 < q.rootMultiplicity x0 := (rootMultiplicity_pos hq0).2 hqx0
        have h2 := le_isolatedMult q q x0
        have h3 : ruleMult 0 ((g.leftPiece ξ).eval ξ * (g.piece ξ).eval ξ) = 1 := by
          unfold ruleMult; rw [if_pos (Or.inl ⟨(⟨0, rfl⟩ : Even 0), hneg⟩)]
        rw [max_self] at h2
        omega
      · refine ⟨∅, by simp, ?_⟩
        rw [hval, sum_empty]
        unfold ruleMult
        rw [if_neg]
        rintro (⟨-, h⟩ | ⟨h, -⟩)
        · exact hneg h
        · exact h (⟨0, rfl⟩ : Even 0)
  -- every zero interval of `g` starts one of the split curve that counts as much
  have hint : ∀ p ∈ g.breaks, g.leftPiece p ≠ 0 → g.piece p = 0 →
      p ∈ f'.breaks ∧ f'.leftPiece p ≠ 0 ∧ f'.piece p = 0 ∧
        g.intervalMult m μ p ≤ f'.intervalMult m μ' p := by
    intro p hp hLp hRp
    refine ⟨hsub hp, ?_⟩
    rcases lt_trichotomy p ξ with hpξ | rfl | hpξ
    · -- `p < ξ`: since `p_L ≠ 0` the interval ends before the window
      have hpδ := hw.gap_left hp hpξ
      obtain ⟨hp1, hp2⟩ := hout p fun h => by linarith [h.1]
      refine ⟨by rw [hp2]; exact hLp, by rw [hp1]; exact hRp, ?_⟩
      have hex : ∃ b ∈ g.breaks, p < b ∧ b < ξ ∧ g.piece b ≠ 0 := by
        by_contra hne
        apply hpL0
        refine g.leftPiece_eq_zero_of_run hp hpξ fun b hb h1 h2 => ?_
        rcases eq_or_lt_of_le h1 with rfl | h1
        · exact hRp
        · by_contra h3; exact hne ⟨b, hb, h1, h2, h3⟩
      have hNn : (g.breaks.filter fun c => p < c ∧ g.piece c ≠ 0).Nonempty :=
        let ⟨b, hb, h1, _, h3⟩ := hex; ⟨b, mem_filter.2 ⟨hb, h1, h3⟩⟩
      obtain ⟨hq', hpq, hq0'⟩ := mem_filter.1 (min'_mem _ hNn)
      set qf := (g.breaks.filter fun c => p < c ∧ g.piece c ≠ 0).min' hNn
      have hmin : ∀ c ∈ g.breaks, p < c → g.piece c ≠ 0 → qf ≤ c := fun c hc h1 h2 =>
        min'_le _ c (mem_filter.2 ⟨hc, h1, h2⟩)
      have hqξ : qf < ξ := let ⟨b, hb, h1, h2, h3⟩ := hex; (hmin b hb h1 h3).trans_lt h2
      have hqδ := hw.gap_left hq' hqξ
      have hpq' : f'.piece qf = g.piece qf := (hout qf fun h => by linarith [h.1]).1
      refine le_of_eq (intervalMult_eq_of_upto hq' hpq hq0' hmin (hsub hq')
        (by rw [hpq']; exact hq0') (fun c _ h2 => ?_) (fun c _ _ h2 => ?_) hp2
        fun y => by rw [hpq']).symm
      · rw [hbr]; exact mem_insert_iff_of_ne (by linarith)
      · exact ⟨(hout c fun h => by linarith [h.1]).1, hμo c (by linarith) (by linarith)⟩
    · -- `p = ξ`: the interval to the right is unchanged; the piece just left is the split piece
      refine ⟨by rw [hlξ]; exact hq0, by rw [hpξ]; exact hRp, ?_⟩
      obtain ⟨hr1, hsg⟩ := hsimple (by rw [hRp, Polynomial.eval_zero])
      have hrL : (g.leftPiece p).rootMultiplicity p = 0 := rootMultiplicity_eq_zero hL
      refine le_of_eq (intervalMult_eq_of_right (fun c hc => ?_) (fun c _ hpc => ?_)
        fun y => ?_).symm
      · rw [hbr]; exact mem_insert_iff_of_ne (by linarith)
      · exact ⟨(hout c fun h => by linarith [h.2]).1, hμo c (by linarith) hpc.ne'⟩
      · rw [hlξ, hrL, hr1, pow_zero, one_mul, cofactorAt_of_rootMultiplicity_zero hrL, pow_one,
          neg_one_mul]
        rcases eq_or_ne y 0 with rfl | hy
        · simp
        · exact neg_iff_of_mul_pos hsg (mul_self_pos.2 hy)
    · -- `p > ξ`: nothing changes to the right of `p`
      obtain ⟨hp1, hp2⟩ := hout p fun h => by linarith [h.2]
      refine ⟨by rw [hp2]; exact hLp, by rw [hp1]; exact hRp, ?_⟩
      refine le_of_eq (intervalMult_eq_of_right (fun c hc => ?_) (fun c _ hpc => ?_)
        fun y => by rw [hp2]).symm
      · rw [hbr]; exact mem_insert_iff_of_ne (by linarith)
      · exact ⟨(hout c fun h => by linarith [h.2]).1, hμo c (by linarith) (by linarith)⟩
  -- the left end: since `p_L ≠ 0`, its interval ends before the window
  have hend : g.leftEndMult m μ ≤ f'.leftEndMult m μ' := by
    refine leftEndMult_le_of fun c0 hc0 hlow hq0 hmin => ?_
    have hc0ξ : c0 < ξ := by
      by_contra hge
      apply hpL0
      refine g.leftPiece_eq_zero_of_low hlow fun b hb hbξ => ?_
      by_contra h; exact hge ((hmin b hb h).trans_lt hbξ)
    have hc0δ := hw.gap_left hc0 hc0ξ
    have hlow' : f'.piece f'.lowPoint = 0 := by
      have hlt : f'.lowPoint < ξ - δ := f'.lowPoint_lt (by rw [hbr]; exact mem_insert_self _ _)
      rw [hpG _ fun h => by linarith [h.1],
        g.piece_eq_lowPoint fun c hc => f'.lowPoint_lt (hsub hc), hlow]
    have hq0' : f'.piece c0 ≠ 0 := by rw [(hout c0 fun h => by linarith [h.1]).1]; exact hq0
    rw [f'.leftEndMult_eq hlow' (hsub hc0) hq0' fun c hc hc' => ?_]
    · have hset : f'.breaks.filter (· < c0) = g.breaks.filter (· < c0) := by
        rw [hbr, filter_insert, if_neg (by linarith)]
      rw [hset]
      exact Nat.add_le_add_left (sum_le_sum fun c hc =>
        (hμo c (by linarith [(mem_filter.1 hc).2]) (by linarith [(mem_filter.1 hc).2])).ge) m
    · rw [hbr] at hc
      rcases mem_insert.1 hc with rfl | hc
      · linarith
      · by_cases hcw : ξ - δ ≤ c ∧ c < ξ
        · have := hw.gap_left hc hcw.2; linarith [hcw.1]
        · rw [hpG c hcw] at hc'; exact hmin c hc hc'
  obtain ⟨W, hW, hwin'⟩ := hwin
  exact zeroCount_le_of_local hout (fun z hz hzK => hw.eq_of_mem hz hzK.1 (by linarith [hzK.2]))
    W hW hwin' hint hend

/-! ### S125d (c): the count at `ξ`, split to the right -/

theorem splitCurveR_breaks_eq {m : ℕ} {ξ δ : ℝ} (hξ : ξ ∈ g.breaks) :
    (g.splitCurveR m ξ δ).breaks = insert (ξ + δ) g.breaks := by
  change insert (ξ + δ) (insert ξ g.breaks) = _
  rw [insert_eq_of_mem hξ]

theorem breaks_subset_splitCurveR {m : ℕ} {ξ δ : ℝ} : g.breaks ⊆ (g.splitCurveR m ξ δ).breaks :=
  fun _ hb => mem_insert_of_mem (mem_insert_of_mem hb)

/-- With no jump, the mirrored piece is `p_R`. -/
theorem splitPieceR_of_jump_zero {m : ℕ} {ξ δ : ℝ} (h : g.valueJump ξ = 0) :
    g.splitPieceR m ξ δ = g.piece ξ := by
  rw [splitPieceR, h, neg_zero, C_0, zero_mul, add_zero]

/-- **S125d (c), the split to the right**, the source's side where `s(ξ−) = 0`. Where
`p_L(ξ) = 0`, with `δ` window-free and below the jump's threshold, splitting the `m`-tuple knot
`ξ` to the right loses no zeros. -/
theorem zeroCount_le_splitCurveR {m : ℕ} (hm : 2 ≤ m) {μ : ℝ → ℕ} {ξ δ : ℝ} (hξ : ξ ∈ g.breaks)
    (hμξ : μ ξ = m) (hw : g.WindowFree ξ δ)
    (hdom : g.valueJump ξ ≠ 0 → δ * |(derivative (g.piece ξ)).eval ξ| < |g.valueJump ξ|)
    (hL0 : (g.leftPiece ξ).eval ξ = 0) :
    g.zeroCount m μ ≤ (g.splitCurveR m ξ δ).zeroCount m (splitMultR μ m ξ δ) := by
  classical
  set f' := g.splitCurveR m ξ δ with hf'
  set μ' := splitMultR μ m ξ δ with hμ'
  set q := g.splitPieceR m ξ δ with hq
  have hδ := hw.1
  have hδ0 : δ ≠ 0 := hδ.ne'
  have hne : ξ + δ ≠ ξ := by linarith
  have he : ξ + δ ∉ g.breaks := fun h => by have := hw.gap_right h (by linarith); linarith
  have hbr : f'.breaks = insert (ξ + δ) g.breaks := splitCurveR_breaks_eq hξ
  have hsub : g.breaks ⊆ f'.breaks := breaks_subset_splitCurveR
  have hpS : ∀ x, ξ ≤ x → x < ξ + δ → f'.piece x = q := fun x h1 h2 => if_pos ⟨h1, h2⟩
  have hpG : ∀ x, ¬ (ξ ≤ x ∧ x < ξ + δ) → f'.piece x = g.piece x := fun x h => if_neg h
  have hμo : ∀ c, c ≠ ξ + δ → c ≠ ξ → μ' c = μ c := fun c h1 h2 => by
    simp only [hμ', splitMultR, if_neg h1, if_neg h2]
  have hμe : μ' (ξ + δ) = 1 := by
    change splitMultR μ m ξ δ (ξ + δ) = 1
    unfold splitMultR; rw [if_pos rfl]
  have hμx : μ' ξ = m - 1 := by
    change splitMultR μ m ξ δ ξ = m - 1
    unfold splitMultR; rw [if_neg hne.symm, if_pos rfl]
  have hμB : ∀ c ∈ g.breaks, c ≠ ξ → μ' c = μ c := fun c hc hcξ =>
    hμo c (fun h => he (h ▸ hc)) hcξ
  have hout : ∀ x ∉ Set.Icc ξ (ξ + δ),
      f'.piece x = g.piece x ∧ f'.leftPiece x = g.leftPiece x := by
    intro x hx
    rcases lt_or_ge x ξ with h1 | h1
    · exact ⟨hpG x fun h => by linarith [h.1], leftPiece_eq_of_agree hsub (a := x - 1)
        (by linarith) fun y _ hy => hpG y fun h => by linarith [h.1]⟩
    · have h2 : ξ + δ < x := lt_of_not_ge fun h => hx ⟨h1, h⟩
      exact ⟨hpG x fun h => by linarith [h.2], leftPiece_eq_of_agree hsub h2
        fun y hy _ => hpG y fun h => by linarith [h.2]⟩
  have hlξ : f'.leftPiece ξ = g.leftPiece ξ :=
    leftPiece_eq_of_agree hsub (a := ξ - 1) (by linarith) fun y _ hy =>
      hpG y fun h => by linarith [h.1]
  have hpξ : f'.piece ξ = q := hpS ξ le_rfl (by linarith)
  have hpe : f'.piece (ξ + δ) = g.piece ξ := by
    rw [hpG _ fun h => lt_irrefl _ h.2]
    exact g.piece_eq ξ (ξ + δ) (by linarith) fun c hc => by
      by_cases hcξ : c ≤ ξ
      · exact Or.inl hcξ
      · exact Or.inr (hw.gap_right hc (lt_of_not_ge hcξ))
  -- the mirrored piece
  have hc0 : g.valueJump ξ = (g.piece ξ).eval ξ := by simp only [valueJump, hL0, sub_zero]
  have hR0q : g.piece ξ = 0 → q = 0 := fun h => by
    rw [hq, splitPieceR_of_jump_zero (by rw [hc0, h, Polynomial.eval_zero]), h]
  have hq0 : g.piece ξ ≠ 0 → q ≠ 0 := fun hR h => by
    have h1 := splitPieceR_eval_right (g := g) hm ξ δ
    rw [← hq, h, Polynomial.eval_zero] at h1
    exact hw.eval_ne ξ hR (by linarith) le_rfl hne h1.symm
  have hsimple : (g.piece ξ).eval ξ ≠ 0 →
      q.rootMultiplicity ξ = 1 ∧ 0 < cofactorAt q ξ * (g.piece ξ).eval ξ := by
    intro hR
    have hc0' : g.valueJump ξ ≠ 0 := by rw [hc0]; exact hR
    have hd := mul_pos_of_dominant hm hδ hc0' (hdom hc0')
    have hd' := splitPieceR_deriv_xi (g := g) m hδ0 (ξ := ξ)
    have hqξ : q.eval ξ = 0 := by rw [hq, splitPieceR_eval_xi m hδ0, hL0]
    have hdne : (derivative q).eval ξ ≠ 0 := fun h => by
      rw [← hd', h, mul_zero] at hd; exact lt_irrefl _ hd
    obtain ⟨h1, h2⟩ := simple_root hqξ hdne
    refine ⟨h1, ?_⟩
    rw [h2, hd', mul_comm, ← hc0]
    exact hd
  have hCq : ∀ y : ℝ, y * cofactorAt (g.piece ξ) ξ < 0 ↔ y * cofactorAt q ξ < 0 := by
    intro y
    by_cases hR : (g.piece ξ).eval ξ = 0
    · rw [hq, splitPieceR_of_jump_zero (by rw [hc0, hR])]
    · rw [cofactorAt_of_rootMultiplicity_zero (rootMultiplicity_eq_zero hR)]
      rcases eq_or_ne y 0 with rfl | hy
      · simp
      · exact neg_iff_of_mul_pos (mul_self_pos.2 hy)
          (by rw [mul_comm]; exact (hsimple hR).2)
  -- S125d (c): the count at `ξ`
  have hwin : g.isoTerm ξ ≤ ∑ w ∈ ({ξ} : Finset ℝ), f'.isoTerm w := by
    rw [sum_singleton]
    by_cases hLR : g.leftPiece ξ ≠ 0 ∧ g.piece ξ ≠ 0
    · obtain ⟨hpL0, hR0⟩ := hLR
      have hrL : 1 ≤ (g.leftPiece ξ).rootMultiplicity ξ := (rootMultiplicity_pos hpL0).2 hL0
      unfold isoTerm
      rw [if_pos ⟨hpL0, hR0⟩, hlξ, hpξ, if_pos ⟨hpL0, hq0 hR0⟩, isolatedMult_eq_ruleMult,
        isolatedMult_eq_ruleMult]
      by_cases hR : (g.piece ξ).eval ξ = 0
      · rw [hq, splitPieceR_of_jump_zero (by rw [hc0, hR])]
      · rw [rootMultiplicity_eq_zero hR, (hsimple hR).1, max_eq_left (Nat.zero_le _),
          max_eq_left hrL]
        exact le_of_eq (ruleMult_congr (hCq _))
    · have : g.isoTerm ξ = 0 := by unfold isoTerm; rw [if_neg hLR]
      rw [this]; exact Nat.zero_le _
  -- every zero interval of `g` starts one of the mirrored curve that counts as much
  have hint : ∀ p ∈ g.breaks, g.leftPiece p ≠ 0 → g.piece p = 0 →
      p ∈ f'.breaks ∧ f'.leftPiece p ≠ 0 ∧ f'.piece p = 0 ∧
        g.intervalMult m μ p ≤ f'.intervalMult m μ' p := by
    intro p hp hLp hRp
    refine ⟨hsub hp, ?_⟩
    rcases lt_trichotomy p ξ with hpl | rfl | hpg
    · -- `p < ξ`
      obtain ⟨hp1, hp2⟩ := hout p fun h => by linarith [h.1]
      refine ⟨by rw [hp2]; exact hLp, by rw [hp1]; exact hRp, ?_⟩
      by_cases hN : ∃ c ∈ g.breaks, p < c ∧ g.piece c ≠ 0
      · have hNn : (g.breaks.filter fun c => p < c ∧ g.piece c ≠ 0).Nonempty :=
          let ⟨c, hc, h1, h2⟩ := hN; ⟨c, mem_filter.2 ⟨hc, h1, h2⟩⟩
        obtain ⟨hq', hpq, hq0'⟩ := mem_filter.1 (min'_mem _ hNn)
        set qf := (g.breaks.filter fun c => p < c ∧ g.piece c ≠ 0).min' hNn
        have hmin : ∀ c ∈ g.breaks, p < c → g.piece c ≠ 0 → qf ≤ c := fun c hc h1 h2 =>
          min'_le _ c (mem_filter.2 ⟨hc, h1, h2⟩)
        rcases lt_trichotomy qf ξ with hqξ | hqξ | hqξ
        · -- the interval ends before the window
          have hpq' : f'.piece qf = g.piece qf := (hout qf fun h => by linarith [h.1]).1
          refine le_of_eq (intervalMult_eq_of_upto hq' hpq hq0' hmin (hsub hq')
            (by rw [hpq']; exact hq0') (fun c _ h2 => ?_) (fun c _ _ h2 => ?_) hp2
            fun y => by rw [hpq']).symm
          · rw [hbr]; exact mem_insert_iff_of_ne (by linarith)
          · exact ⟨(hout c fun h => by linarith [h.1]).1, hμo c (by linarith) (by linarith)⟩
        · -- the interval ends at `ξ`, where the mirrored piece takes over
          rw [hqξ] at hq0' hpq hmin hq'
          refine le_of_eq (intervalMult_eq_of_upto hq' hpq hq0' hmin (hsub hq')
            (by rw [hpξ]; exact hq0 hq0') (fun c _ h2 => ?_) (fun c _ _ h2 => ?_) hp2
            fun y => by rw [hpξ]; exact hCq y).symm
          · rw [hbr]; exact mem_insert_iff_of_ne (by linarith)
          · exact ⟨(hout c fun h => by linarith [h.1]).1, hμo c (by linarith) (by linarith)⟩
        · -- the interval runs through the window: `p_R = 0`, so the mirrored piece is `0`
          have hR : g.piece ξ = 0 := by
            by_contra h; exact absurd (hmin ξ hξ hpl h) (not_le.2 hqξ)
          have hqδ := hw.gap_right hq' hqξ
          have hpq' : f'.piece qf = g.piece qf := (hout qf fun h => by linarith [h.2]).1
          have hmin' : ∀ c ∈ f'.breaks, p < c → f'.piece c ≠ 0 → qf ≤ c := by
            intro c hc h1 h2
            rw [hbr] at hc
            rcases mem_insert.1 hc with rfl | hc
            · rw [hpe, hR] at h2; exact absurd rfl h2
            · by_cases hcξ : c = ξ
              · rw [hcξ, hpξ, hR0q hR] at h2; exact absurd rfl h2
              · have hcw : ¬ (ξ ≤ c ∧ c < ξ + δ) := fun h =>
                  hcξ (hw.eq_of_mem (breaks_subset_zeroSupport hc) (by linarith [h.1])
                    (by linarith [h.2]))
                rw [hpG c hcw] at h2
                exact hmin c hc h1 h2
          rw [g.intervalMult_eq hq' hpq hq0' hmin, f'.intervalMult_eq (hsub hq') hpq
            (by rw [hpq']; exact hq0') hmin', hp2, hpq']
          have hS := sum_filter_insert_split (fun c => p < c ∧ c < qf) hξ he hμξ (by omega)
            hμx hμe hμB
          rw [if_pos ⟨hpl, hqξ⟩, if_pos ⟨by linarith, hqδ⟩, ← hbr] at hS
          rw [show ∑ c ∈ f'.breaks.filter (fun c => p < c ∧ c < qf), μ' c =
            ∑ c ∈ g.breaks.filter (fun c => p < c ∧ c < qf), μ c by omega]
      · -- an open-ended interval through the window
        have hN' : ∀ c ∈ g.breaks, p < c → g.piece c = 0 := fun c hc h1 => by
          by_contra h2; exact hN ⟨c, hc, h1, h2⟩
        have hR := hN' ξ hξ hpl
        rw [g.intervalMult_eq_of_none hN', f'.intervalMult_eq_of_none fun c hc h1 => by
          rw [hbr] at hc
          rcases mem_insert.1 hc with rfl | hc
          · rw [hpe, hR]
          · by_cases hcξ : c = ξ
            · rw [hcξ, hpξ, hR0q hR]
            · have hcw : ¬ (ξ ≤ c ∧ c < ξ + δ) := fun h =>
                hcξ (hw.eq_of_mem (breaks_subset_zeroSupport hc) (by linarith [h.1])
                  (by linarith [h.2]))
              rw [hpG c hcw]; exact hN' c hc h1]
        have hS := sum_filter_insert_split (fun c => p < c) hξ he hμξ (by omega) hμx hμe hμB
        rw [if_pos hpl, if_pos (by linarith), ← hbr] at hS
        omega
    · -- `p = ξ`: `p_R = 0`, no jump, the mirrored piece is `0`; the new knot joins the interval
      have hq0' : q = 0 := hR0q hRp
      refine ⟨by rw [hlξ]; exact hLp, by rw [hpξ, hq0'], ?_⟩
      by_cases hN : ∃ c ∈ g.breaks, p < c ∧ g.piece c ≠ 0
      · have hNn : (g.breaks.filter fun c => p < c ∧ g.piece c ≠ 0).Nonempty :=
          let ⟨c, hc, h1, h2⟩ := hN; ⟨c, mem_filter.2 ⟨hc, h1, h2⟩⟩
        obtain ⟨hq', hpq, hq0''⟩ := mem_filter.1 (min'_mem _ hNn)
        set qf := (g.breaks.filter fun c => p < c ∧ g.piece c ≠ 0).min' hNn
        have hmin : ∀ c ∈ g.breaks, p < c → g.piece c ≠ 0 → qf ≤ c := fun c hc h1 h2 =>
          min'_le _ c (mem_filter.2 ⟨hc, h1, h2⟩)
        have hqδ := hw.gap_right hq' hpq
        have hpq' : f'.piece qf = g.piece qf := (hout qf fun h => by linarith [h.2]).1
        have hmin' : ∀ c ∈ f'.breaks, p < c → f'.piece c ≠ 0 → qf ≤ c := by
          intro c hc h1 h2
          rw [hbr] at hc
          rcases mem_insert.1 hc with rfl | hc
          · rw [hpe, hRp] at h2; exact absurd rfl h2
          · have := hw.gap_right hc h1
            rw [(hout c fun h => by linarith [h.2]).1] at h2
            exact hmin c hc h1 h2
        rw [g.intervalMult_eq hq' hpq hq0'' hmin, f'.intervalMult_eq (hsub hq') hpq
          (by rw [hpq']; exact hq0'') hmin']
        have hS := sum_filter_insert_split (fun c => p < c ∧ c < qf) hξ he hμξ (by omega)
          hμx hμe hμB
        rw [if_neg fun h => lt_irrefl _ h.1, if_pos ⟨by linarith, hqδ⟩, ← hbr] at hS
        exact ruleMult_le_of_lt (by omega) _ _
      · have hN' : ∀ c ∈ g.breaks, p < c → g.piece c = 0 := fun c hc h1 => by
          by_contra h2; exact hN ⟨c, hc, h1, h2⟩
        rw [g.intervalMult_eq_of_none hN', f'.intervalMult_eq_of_none fun c hc h1 => by
          rw [hbr] at hc
          rcases mem_insert.1 hc with rfl | hc
          · rw [hpe, hRp]
          · have := hw.gap_right hc h1
            rw [(hout c fun h => by linarith [h.2]).1]; exact hN' c hc h1]
        have hS := sum_filter_insert_split (fun c => p < c) hξ he hμξ (by omega) hμx hμe hμB
        rw [if_neg (lt_irrefl _), if_pos (by linarith), ← hbr] at hS
        omega
    · -- `p > ξ`: nothing changes to the right of `p`
      have hpδ := hw.gap_right hp hpg
      obtain ⟨hp1, hp2⟩ := hout p fun h => by linarith [h.2]
      refine ⟨by rw [hp2]; exact hLp, by rw [hp1]; exact hRp, ?_⟩
      refine le_of_eq (intervalMult_eq_of_right (fun c hc => ?_) (fun c _ hpc => ?_)
        fun y => by rw [hp2]).symm
      · rw [hbr]; exact mem_insert_iff_of_ne (by linarith)
      · exact ⟨(hout c fun h => by linarith [h.2]).1, hμo c (by linarith) (by linarith)⟩
  -- the left end
  have hend : g.leftEndMult m μ ≤ f'.leftEndMult m μ' := by
    refine leftEndMult_le_of fun c0 hc0 hlow hq0' hmin => ?_
    have hlow' : f'.piece f'.lowPoint = 0 := by
      have hlt : f'.lowPoint < ξ := f'.lowPoint_lt (hsub hξ)
      rw [hpG _ fun h => by linarith [h.1],
        g.piece_eq_lowPoint fun c hc => f'.lowPoint_lt (hsub hc), hlow]
    rcases lt_trichotomy c0 ξ with hc0ξ | rfl | hc0ξ
    · have hpc : f'.piece c0 = g.piece c0 := (hout c0 fun h => by linarith [h.1]).1
      rw [f'.leftEndMult_eq hlow' (hsub hc0) (by rw [hpc]; exact hq0') fun c hc hc' => ?_]
      · have hset : f'.breaks.filter (· < c0) = g.breaks.filter (· < c0) := by
          rw [hbr, filter_insert, if_neg (by linarith)]
        rw [hset]
        exact Nat.add_le_add_left (sum_le_sum fun c hc =>
          (hμo c (by linarith [(mem_filter.1 hc).2]) (by linarith [(mem_filter.1 hc).2])).ge) m
      · rw [hbr] at hc
        rcases mem_insert.1 hc with rfl | hc
        · linarith
        · by_cases hcw : ξ ≤ c ∧ c < ξ + δ
          · linarith [hcw.1]
          · rw [hpG c hcw] at hc'; exact hmin c hc hc'
    · -- the first nonzero break is `ξ`, where the mirrored piece is nonzero
      rw [f'.leftEndMult_eq hlow' (hsub hξ) (by rw [hpξ]; exact hq0 hq0') fun c hc hc' => ?_]
      · have hset : f'.breaks.filter (· < c0) = g.breaks.filter (· < c0) := by
          rw [hbr, filter_insert, if_neg (by linarith)]
        rw [hset]
        exact Nat.add_le_add_left (sum_le_sum fun c hc =>
          (hμo c (by linarith [(mem_filter.1 hc).2]) (by linarith [(mem_filter.1 hc).2])).ge) m
      · rw [hbr] at hc
        rcases mem_insert.1 hc with rfl | hc
        · linarith
        · by_contra hlt
          have hcw : ¬ (c0 ≤ c ∧ c < c0 + δ) := fun h => hlt h.1
          rw [hpG c hcw] at hc'
          exact hlt (hmin c hc hc')
    · -- the window lies inside the left-end interval: `p_R = 0`
      have hR : g.piece ξ = 0 := by
        by_contra h; exact absurd (hmin ξ hξ h) (not_le.2 hc0ξ)
      have hc0δ := hw.gap_right hc0 hc0ξ
      have hpc : f'.piece c0 = g.piece c0 := (hout c0 fun h => by linarith [h.2]).1
      rw [f'.leftEndMult_eq hlow' (hsub hc0) (by rw [hpc]; exact hq0') fun c hc hc' => ?_]
      · have hS := sum_filter_insert_split (· < c0) hξ he hμξ (by omega) hμx hμe hμB
        rw [if_pos hc0ξ, if_pos hc0δ, ← hbr] at hS
        omega
      · rw [hbr] at hc
        rcases mem_insert.1 hc with rfl | hc
        · rw [hpe, hR] at hc'; exact absurd rfl hc'
        · by_cases hcξ : c = ξ
          · rw [hcξ, hpξ, hR0q hR] at hc'; exact absurd rfl hc'
          · have hcw : ¬ (ξ ≤ c ∧ c < ξ + δ) := fun h =>
              hcξ (hw.eq_of_mem (breaks_subset_zeroSupport hc) (by linarith [h.1])
                (by linarith [h.2]))
            rw [hpG c hcw] at hc'
            exact hmin c hc hc'
  exact zeroCount_le_of_local hout
    (fun z hz hzK => hw.eq_of_mem hz (by linarith [hzK.1]) hzK.2) {ξ}
    (fun w hw' => by rw [mem_singleton.1 hw']; exact ⟨le_rfl, by linarith⟩) hwin hint hend

/-! ### S125d (b): one `δ`, and one knot split -/

/-- **S125d (b), one `δ`.** A `δ` window-free at `ξ`, below the distance from `ξ` to a given point
`x₀ ≠ ξ`, and below the jump's threshold on both sides. -/
theorem exists_delta (g : PiecewisePoly) (ξ x₀ : ℝ) : ∃ δ, g.WindowFree ξ δ ∧
    (x₀ ≠ ξ → δ < |x₀ - ξ|) ∧ (g.valueJump ξ ≠ 0 →
      δ * |(derivative (g.leftPiece ξ)).eval ξ| < |g.valueJump ξ| ∧
        δ * |(derivative (g.piece ξ)).eval ξ| < |g.valueJump ξ|) := by
  classical
  obtain ⟨A, hA⟩ : ∃ A : ℝ, A = |(derivative (g.leftPiece ξ)).eval ξ| +
      |(derivative (g.piece ξ)).eval ξ| + 1 := ⟨_, rfl⟩
  have hA0 : 0 < A := by
    rw [hA]; have := abs_nonneg ((derivative (g.leftPiece ξ)).eval ξ)
    have := abs_nonneg ((derivative (g.piece ξ)).eval ξ); linarith
  obtain ⟨δ, hδ, hlt⟩ := exists_pos_lt_finset
    (((insert x₀ g.zeroSupport).erase ξ).image (fun z => |z - ξ|) ∪
      (if g.valueJump ξ ≠ 0 then {|g.valueJump ξ| / A} else ∅)) (by
    intro s hs
    rcases mem_union.1 hs with hs | hs
    · obtain ⟨z, hz, rfl⟩ := mem_image.1 hs
      exact abs_pos.2 (sub_ne_zero.2 (ne_of_mem_erase hz))
    · split_ifs at hs with hc
      · rw [mem_singleton.1 hs]; exact div_pos (abs_pos.2 hc) hA0
      · simp at hs)
  refine ⟨δ, ⟨hδ, fun z hz hzξ => hlt _ (mem_union_left _ (mem_image.2
      ⟨z, mem_erase.2 ⟨hzξ, mem_insert_of_mem hz⟩, rfl⟩))⟩,
    fun hx => hlt _ (mem_union_left _ (mem_image.2 ⟨x₀, mem_erase.2 ⟨hx, mem_insert_self _ _⟩,
      rfl⟩)), fun hc => ?_⟩
  have h := hlt _ (mem_union_right _ (by rw [if_pos hc]; exact mem_singleton_self _))
  rw [lt_div_iff₀ hA0, hA] at h
  have h1 := mul_nonneg hδ.le (abs_nonneg ((derivative (g.leftPiece ξ)).eval ξ))
  have h2 := mul_nonneg hδ.le (abs_nonneg ((derivative (g.piece ξ)).eval ξ))
  constructor <;> nlinarith

/-- **S125d, one knot.** A nonzero curve of the space of order `m ≥ 2` with a break `ξ` of
multiplicity `m` is matched by a nonzero curve of the space in which `ξ` has multiplicity `m − 1`
and a new knot `e` multiplicity `1`, the rest unchanged, with the same total multiplicity and at
least as many zeros. The new knot goes to the left of `ξ` unless `s(ξ−) = 0`, as in the source. -/
theorem split_one_knot {m : ℕ} (hm : 2 ≤ m) {μ : ℝ → ℕ} (hg : g.InSpace m μ) {x₀ : ℝ}
    (hx₀ : g.eval x₀ ≠ 0) {ξ : ℝ} (hξ : ξ ∈ g.breaks) (hμξ : μ ξ = m) :
    ∃ (g' : PiecewisePoly) (μ' : ℝ → ℕ) (e : ℝ), e ∉ g.breaks ∧ g'.breaks = insert e g.breaks ∧
      μ' e = 1 ∧ μ' ξ = m - 1 ∧ (∀ x, x ≠ e → x ≠ ξ → μ' x = μ x) ∧
      g'.InSpace m μ' ∧ (∃ x, g'.eval x ≠ 0) ∧ ∑ b ∈ g'.breaks, μ' b = ∑ b ∈ g.breaks, μ b ∧
      g.zeroCount m μ ≤ g'.zeroCount m μ' := by
  obtain ⟨δ, hw, hx, hdom⟩ := exists_delta g ξ x₀
  have hδ := hw.1
  by_cases hL : (g.leftPiece ξ).eval ξ = 0
  · -- to the right
    have he : ξ + δ ∉ g.breaks := fun h => by have := hw.gap_right h (by linarith); linarith
    have hne : ξ + δ ≠ ξ := by linarith
    refine ⟨g.splitCurveR m ξ δ, splitMultR μ m ξ δ, ξ + δ, he, splitCurveR_breaks_eq hξ,
      by unfold splitMultR; rw [if_pos rfl], by unfold splitMultR; rw [if_neg hne.symm, if_pos rfl],
      fun x h1 h2 => by unfold splitMultR; rw [if_neg h1, if_neg h2],
      splitCurveR_inSpace hm hg (fun b hb h => hw.gap_right hb h) hδ, ?_,
      splitCurveR_sum_mult hm hξ hμξ he hδ,
      zeroCount_le_splitCurveR hm hξ hμξ hw (fun h => (hdom h).2) hL⟩
    by_cases hxw : ξ ≤ x₀ ∧ x₀ < ξ + δ
    · -- `x₀ = ξ`, so `p_R ≠ 0`; take `ξ + δ`
      have hx0 : x₀ = ξ := by
        by_contra h
        have := hx h
        rw [abs_of_nonneg (by linarith [hxw.1])] at this
        linarith [hxw.2]
      rw [hx0] at hx₀
      have hR0 : g.piece ξ ≠ 0 := fun h => hx₀ (by rw [eval, h, Polynomial.eval_zero])
      refine ⟨ξ + δ, ?_⟩
      have hpe : g.piece (ξ + δ) = g.piece ξ :=
        g.piece_eq ξ (ξ + δ) (by linarith) fun c hc => by
          by_cases hcξ : c ≤ ξ
          · exact Or.inl hcξ
          · exact Or.inr (hw.gap_right hc (lt_of_not_ge hcξ))
      change (if ξ ≤ ξ + δ ∧ ξ + δ < ξ + δ then g.splitPieceR m ξ δ else g.piece (ξ + δ)).eval
        (ξ + δ) ≠ 0
      rw [if_neg fun h => lt_irrefl _ h.2, hpe]
      exact hw.eval_ne ξ hR0 (by linarith) le_rfl hne
    · refine ⟨x₀, ?_⟩
      change (if ξ ≤ x₀ ∧ x₀ < ξ + δ then g.splitPieceR m ξ δ else g.piece x₀).eval x₀ ≠ 0
      rw [if_neg hxw]; exact hx₀
  · -- to the left
    have hgap : ∀ b ∈ g.breaks, b < ξ → b < ξ - δ := fun b hb h => hw.gap_left hb h
    have he : ξ - δ ∉ g.breaks := fun h => by have := hgap _ h (by linarith); linarith
    have hne : ξ - δ ≠ ξ := by linarith
    refine ⟨g.splitCurve m ξ δ, splitMult μ m ξ δ, ξ - δ, he, splitCurve_breaks_eq hξ,
      by unfold splitMult; rw [if_pos rfl], by unfold splitMult; rw [if_neg hne.symm, if_pos rfl],
      fun x h1 h2 => by unfold splitMult; rw [if_neg h1, if_neg h2],
      splitCurve_inSpace hm hg hξ hgap hδ, ⟨x₀, ?_⟩, splitCurve_sum_mult hm hξ hμξ he hδ,
      zeroCount_le_splitCurve hm hξ hμξ hw (fun h => (hdom h).1) hL⟩
    rw [splitCurve_eval_eq hm hgap hδ fun h => ?_]
    · exact hx₀
    · have := hx (by linarith [h.2])
      rw [abs_of_neg (by linarith [h.2])] at this
      linarith [h.1]

/-! ### S125e: Lemma 4.52 and Theorem 4.53 -/

/-- **S125e, Lemma 4.52.** For every `m ≥ 2`, by induction on the number of knots of full
multiplicity, each split by `split_one_knot`. -/
theorem lemma452 {m : ℕ} (hm : 2 ≤ m) : Lemma452 m := by
  have key : ∀ k, ∀ (g : PiecewisePoly) (μ : ℝ → ℕ), (∀ x, 1 ≤ μ x ∧ μ x ≤ m) →
      g.InSpace m μ → (∃ x, g.eval x ≠ 0) → (g.breaks.filter (fun b => μ b = m)).card = k →
      ∃ (g' : PiecewisePoly) (μ' : ℝ → ℕ), (∀ x, 1 ≤ μ' x ∧ μ' x ≤ m) ∧
        (∀ b ∈ g'.breaks, μ' b ≤ m - 1) ∧ g'.InSpace m μ' ∧ (∃ x, g'.eval x ≠ 0) ∧
        ∑ b ∈ g'.breaks, μ' b = ∑ b ∈ g.breaks, μ b ∧ g.zeroCount m μ ≤ g'.zeroCount m μ' := by
    intro k
    induction k with
    | zero =>
      intro g μ hμ hg hne hk
      refine ⟨g, μ, hμ, fun b hb => ?_, hg, hne, rfl, le_rfl⟩
      have : μ b ≠ m := fun h => by
        rw [card_eq_zero, filter_eq_empty_iff] at hk; exact hk hb h
      have := (hμ b).2; omega
    | succ k ih =>
      intro g μ hμ hg ⟨x₀, hx₀⟩ hk
      obtain ⟨ξ, hξm⟩ : (g.breaks.filter (fun b => μ b = m)).Nonempty := card_pos.1 (by omega)
      obtain ⟨hξ, hμξ⟩ := mem_filter.1 hξm
      obtain ⟨g', μ', e, he, hbr, hμe, hμx, hμo, hg', hne', hsum, hz⟩ :=
        split_one_knot hm hg hx₀ hξ hμξ
      have hμ' : ∀ x, 1 ≤ μ' x ∧ μ' x ≤ m := fun x => by
        by_cases hxe : x = e
        · rw [hxe, hμe]; omega
        by_cases hxξ : x = ξ
        · rw [hxξ, hμx]; omega
        rw [hμo x hxe hxξ]; exact hμ x
      have hk' : (g'.breaks.filter (fun b => μ' b = m)).card = k := by
        have hset : g'.breaks.filter (fun b => μ' b = m) =
            (g.breaks.filter (fun b => μ b = m)).erase ξ := by
          ext x
          simp only [mem_filter, mem_erase, hbr, mem_insert]
          constructor
          · rintro ⟨hx | hx, hxm⟩
            · rw [hx, hμe] at hxm; omega
            · have hxξ : x ≠ ξ := fun h => by rw [h, hμx] at hxm; omega
              have hxe : x ≠ e := fun h => he (h ▸ hx)
              exact ⟨hxξ, hx, by rw [← hμo x hxe hxξ]; exact hxm⟩
          · rintro ⟨hxξ, hx, hxm⟩
            have hxe : x ≠ e := fun h => he (h ▸ hx)
            exact ⟨Or.inr hx, by rw [hμo x hxe hxξ]; exact hxm⟩
        rw [hset, card_erase_of_mem hξm]; omega
      obtain ⟨g'', μ'', h1, h2, h3, h4, h5, h6⟩ := ih g' μ' hμ' hg' hne' hk'
      exact ⟨g'', μ'', h1, h2, h3, h4, h5.trans hsum, hz.trans h6⟩
  intro g μ hμ hg hne
  obtain ⟨g', μ', h1, h2, h3, h4, h5, h6⟩ := key _ g μ hμ hg hne rfl
  refine ⟨g', fun x => if x ∈ g'.breaks then μ' x else 1, fun x => ?_,
    h3.congr_mult fun b hb => if_pos hb, h4, ?_, ?_⟩
  · change 1 ≤ (if x ∈ g'.breaks then μ' x else 1) ∧ (if x ∈ g'.breaks then μ' x else 1) ≤ m - 1
    by_cases hx : x ∈ g'.breaks
    · rw [if_pos hx]; exact ⟨(h1 x).1, h2 x hx⟩
    · rw [if_neg hx]; omega
  · rw [← h5]; exact sum_congr rfl fun b hb => if_pos hb
  · rw [g'.zeroCount_congr_mult (m := m) (μ := fun x => if x ∈ g'.breaks then μ' x else 1)
      (ν := μ') fun b hb => if_pos hb]
    exact h6

/-- **S125e, Theorem 4.53 at every multiplicity**, `theorem453_of_lemma452` with no premise. -/
theorem theorem453 : ∀ m, 1 ≤ m → ∀ μ : ℝ → ℕ, (∀ x, 1 ≤ μ x ∧ μ x ≤ m) → Theorem453 m μ :=
  theorem453_of_lemma452 fun _ hm => lemma452 hm

/-- **Theorem 4.53 on any space.** Every nonzero member of the space of order `m ≥ 1` with
multiplicities `μ` has at most `m + K − 1` zeros, `K = Σ μ` over its breaks; the multiplicities off
the breaks do not enter. -/
theorem zeroCount_le_of_inSpace {m : ℕ} (hm : 1 ≤ m) {μ : ℝ → ℕ} (hg : g.InSpace m μ)
    (hne : ∃ x, g.eval x ≠ 0) : g.zeroCount m μ ≤ m + (∑ b ∈ g.breaks, μ b) - 1 := by
  classical
  have h := theorem453 m hm (fun x => if x ∈ g.breaks then μ x else 1) (fun x => by
    by_cases hx : x ∈ g.breaks
    · rw [if_pos hx]; exact hg.2.1 x hx
    · rw [if_neg hx]; omega) g (hg.congr_mult fun b hb => if_pos hb) hne
  rwa [← g.zeroCount_congr_mult (μ := μ) fun b hb => (if_pos hb).symm,
    sum_congr rfl fun b hb => if_pos hb] at h

/-- **S112c.** `derivCurve_zeroCount_le` with no premise: the derivative of a member of the space
of order `m ≥ 2`, where it is not zero, counts at most `m − 1 + Σ min(m − 1, μ) − 1` zeros. -/
theorem derivCurve_zeroCount_le' {f : PiecewisePoly} {m : ℕ} {μ : ℝ → ℕ} (hf : f.InSpace m μ)
    (hm : 2 ≤ m) (hD : ∃ x, f.derivCurve.eval x ≠ 0) :
    f.derivCurve.zeroCount (m - 1) (fun b => min (m - 1) (μ b)) ≤
      m - 1 + (∑ b ∈ f.breaks, min (m - 1) (μ b)) - 1 :=
  zeroCount_le_of_inSpace (by omega) (hf.derivCurve hm) hD

/-- **S125e's witness.** Theorem 4.53 at the double knot of `jumpTwo`, out of reach of the
simple-knot form: at most `2 + 2 − 1 = 3` zeros. -/
theorem theorem453_witness : jumpTwo.zeroCount 2 muTwo ≤ 2 + (∑ b ∈ jumpTwo.breaks, muTwo b) - 1 :=
  theorem453 2 (by norm_num) muTwo (fun x => by unfold muTwo; split_ifs <;> norm_num) jumpTwo
    jumpTwo_inSpace lemma452_witness.2.2.1

end Spline.PiecewisePoly
