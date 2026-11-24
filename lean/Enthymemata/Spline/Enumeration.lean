import Enthymemata.BARS.CountInstability
import Enthymemata.BARS.DerivativeReading
import Enthymemata.Spline.PiecewisePoly
import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Data.Set.Card

/-!
# Enumeration on the carrier, and the derivative ladder (S53a to S53e)

Statement S53 of `issues/lean/free-knot-spline-statements-brief.md` (O2.1 to O2.5; B0, B1.6,
B1.7), on the carrier `Spline.PiecewisePoly`. Theorem 4.53's zero count is in
`Enthymemata/Spline/ZeroCount.lean`.

* `candidates f lo hi`: the window's ends, the breaks inside it, and the interior roots of the
  derivative of the piece in force at the points that are not breaks. Every break is a candidate,
  which keeps the statements true below `C¹`.
* `candidates_finite` (O2.1): finite when no piece in force inside the window is flat. A flat
  piece is an interval zero of `D₊f`, which Schumaker's count (Definition 4.46) counts in
  `ZeroCount.lean`; no new convention is made here.
* `isLocalMax_mem_candidates` (O2.2): every local maximum inside the window is a candidate. No
  continuity is used.
* `strictMonoOn_or_strictAntiOn_between` (O2.3): on a continuous curve, between two candidates
  with none in between, the curve is strictly monotone.
* `isStrictLocalMax_iff_neighbours` (O2.4): an interior candidate is a strict local maximum exactly
  when it exceeds both neighbouring candidates.
* `strictMono_of_close` and `closeContract_affine` (O2.5): the numerical contract. Reported points
  each within `δ` of a distinct true candidate, with the true candidates more than `2δ` apart, keep
  their order; with `δ = τ·(hi − lo)` the contract is invariant under affine changes of the axis.
  The code's tolerances are recorded in the report.
* `card_critical_le`, `card_inflection_le` (B1.6): a span of degree `p` has at most `p − 1`
  critical points and `p − 2` inflections.
* `steepest_mem_candidates`, `strictMonoOn_or_strictAntiOn_derivCurve`, `inflection_root`
  (B1.7): the same results at `derivCurve`, through S52b.
* `strictLocalMax_mem_breaks_of_degreeLE_one`, `secondDeriv_extremum_mem_breaks` (B0): a strict
  extremum of `f″` on a cubic curve is a break.
-/

open Set Filter Topology Polynomial

namespace Spline

namespace PiecewisePoly

variable (f : PiecewisePoly)

/-! ### The pieces take finitely many values -/

/-- A point to the left of every break. -/
noncomputable def lowPoint : ℝ := if h : f.breaks.Nonempty then f.breaks.min' h - 1 else 0

/-- The values of the pieces. -/
noncomputable def pieceValues : Finset ℝ[X] := (insert f.lowPoint f.breaks).image f.piece

theorem piece_mem_pieceValues (x : ℝ) : f.piece x ∈ f.pieceValues := by
  classical
  unfold pieceValues
  by_cases h : (f.breaks.filter (· ≤ x)).Nonempty
  · set b := (f.breaks.filter (· ≤ x)).max' h
    have hb := Finset.mem_filter.1 (Finset.max'_mem _ h)
    refine Finset.mem_image.2 ⟨b, Finset.mem_insert_of_mem hb.1, ?_⟩
    refine (f.piece_eq b x hb.2 fun c hc => ?_).symm
    by_cases hcx : c ≤ x
    · exact Or.inl (Finset.le_max' _ c (Finset.mem_filter.2 ⟨hc, hcx⟩))
    · exact Or.inr (not_le.1 hcx)
  · have hall : ∀ c ∈ f.breaks, x < c := fun c hc => by
      by_contra hcx
      exact h ⟨c, Finset.mem_filter.2 ⟨hc, not_lt.1 hcx⟩⟩
    have hlow : ∀ c ∈ f.breaks, f.lowPoint < c := fun c hc => by
      unfold lowPoint
      rw [dif_pos ⟨c, hc⟩]
      linarith [Finset.min'_le f.breaks c hc]
    refine Finset.mem_image.2 ⟨f.lowPoint, Finset.mem_insert_self _ _, ?_⟩
    rcases le_total f.lowPoint x with hle | hle
    · exact (f.piece_eq _ x hle fun c hc => Or.inr (hall c hc)).symm
    · exact f.piece_eq x _ hle fun c hc => Or.inr (hlow c hc)

/-! ### O2: the candidates -/

/-- The candidates on the window `[lo, hi]`. -/
def candidates (lo hi : ℝ) : Set ℝ :=
  {lo, hi} ∪ {b | b ∈ f.breaks ∧ b ∈ Ioo lo hi} ∪
    {x | x ∈ Ioo lo hi ∧ x ∉ f.breaks ∧ (derivative (f.piece x)).eval x = 0}

/-- **O2.1.** The candidates are finitely many when no piece in force inside the window is flat. -/
theorem candidates_finite {lo hi : ℝ} (hflat : ∀ x ∈ Ioo lo hi, derivative (f.piece x) ≠ 0) :
    (f.candidates lo hi).Finite := by
  classical
  have h1 : ({lo, hi} : Set ℝ).Finite := Set.toFinite _
  have h2 : {b | b ∈ f.breaks ∧ b ∈ Ioo lo hi}.Finite :=
    f.breaks.finite_toSet.subset fun b (hb : b ∈ {b | b ∈ f.breaks ∧ b ∈ Ioo lo hi}) => hb.1
  have h3 : (⋃ P ∈ (f.pieceValues.filter fun P => derivative P ≠ 0),
      {x | (derivative P).IsRoot x}).Finite :=
    (f.pieceValues.filter fun P => derivative P ≠ 0).finite_toSet.biUnion
      fun P hP => finite_setOf_isRoot (Finset.mem_filter.1 hP).2
  refine ((h1.union h2).union h3).subset ?_
  rintro x ((h | h) | ⟨hx, hxb, hroot⟩)
  · exact Or.inl (Or.inl h)
  · exact Or.inl (Or.inr h)
  · refine Or.inr (Set.mem_biUnion (x := f.piece x) ?_ hroot)
    exact Finset.mem_filter.2 ⟨f.piece_mem_pieceValues x, hflat x hx⟩

/-- **O2.2.** Every local maximum inside the window is a candidate. -/
theorem isLocalMax_mem_candidates {lo hi x : ℝ} (hx : x ∈ Ioo lo hi)
    (hmax : IsLocalMax f.eval x) : x ∈ f.candidates lo hi := by
  by_cases hb : x ∈ f.breaks
  · exact Or.inl (Or.inr ⟨hb, hx⟩)
  · refine Or.inr ⟨hx, hb, ?_⟩
    exact BARS.local_max_is_critical (f.piece x) x (hmax.congr (f.eval_eventuallyEq_of_notMem hb))

/-- **O2.3.** On a continuous curve, between two candidates with none in between, the curve is
one polynomial without a critical point, so it is strictly monotone. -/
theorem strictMonoOn_or_strictAntiOn_between (h0 : f.AgreeOrder 0) {lo hi a b : ℝ} (hab : a < b)
    (ha : lo ≤ a) (hb : b ≤ hi) (hgap : ∀ x ∈ Ioo a b, x ∉ f.candidates lo hi) :
    StrictMonoOn f.eval (Icc a b) ∨ StrictAntiOn f.eval (Icc a b) := by
  have hnob : f.NoBreakBetween a b := fun c hc => by
    by_contra h
    push Not at h
    exact hgap c h (Or.inl (Or.inr ⟨hc, by linarith [h.1], by linarith [h.2]⟩))
  set P := f.piece a
  have hpiece : ∀ x ∈ Ico a b, f.piece x = P := fun x hx => f.piece_eq_of_gap hnob hx.1 hx.2
  have heq : EqOn f.eval (fun x => P.eval x) (Icc a b) := by
    intro x hx
    rcases eq_or_lt_of_le hx.2 with rfl | hlt
    · exact (h0 a x hab hnob 0 le_rfl).symm
    · change (f.piece x).eval x = P.eval x
      rw [hpiece x ⟨hx.1, hlt⟩]
  have hnocrit : ∀ x ∈ Ioo a b, (derivative P).eval x ≠ 0 := fun x hx hroot => by
    have hxb : x ∉ f.breaks := fun hmem => by
      rcases hnob x hmem with h | h
      · linarith [hx.1]
      · linarith [hx.2]
    refine hgap x hx (Or.inr ⟨⟨by linarith [hx.1], by linarith [hx.2]⟩, hxb, ?_⟩)
    rwa [hpiece x ⟨hx.1.le, hx.2⟩]
  rcases BARS.strictMonoOn_or_strictAntiOn_of_no_critical P hnocrit with h | h
  · exact Or.inl fun x hx y hy hxy => by rw [heq hx, heq hy]; exact h hx hy hxy
  · exact Or.inr fun x hx y hy hxy => by rw [heq hx, heq hy]; exact h hx hy hxy

/-- **O2.4.** An interior candidate is a strict local maximum exactly when it exceeds both
neighbouring candidates. -/
theorem isStrictLocalMax_iff_neighbours (h0 : f.AgreeOrder 0) {lo hi a c b : ℝ} (hac : a < c)
    (hcb : c < b) (ha : lo ≤ a) (hb : b ≤ hi)
    (hgap₁ : ∀ x ∈ Ioo a c, x ∉ f.candidates lo hi)
    (hgap₂ : ∀ x ∈ Ioo c b, x ∉ f.candidates lo hi) :
    BARS.IsStrictLocalMax f.eval c ↔ f.eval a < f.eval c ∧ f.eval b < f.eval c := by
  have h₁ := f.strictMonoOn_or_strictAntiOn_between h0 hac ha (hcb.le.trans hb) hgap₁
  have h₂ := f.strictMonoOn_or_strictAntiOn_between h0 hcb (ha.trans hac.le) hb hgap₂
  constructor
  · intro hmax
    have hleft : ∀ᶠ y in 𝓝[<] c, f.eval y < f.eval c :=
      hmax.filter_mono (nhdsWithin_mono _ fun y hy => ne_of_lt hy)
    have hright : ∀ᶠ y in 𝓝[>] c, f.eval y < f.eval c :=
      hmax.filter_mono (nhdsWithin_mono _ fun y hy => ne_of_gt hy)
    refine ⟨?_, ?_⟩
    · rcases h₁ with h | h
      · exact h ⟨le_rfl, hac.le⟩ ⟨hac.le, le_rfl⟩ hac
      · exfalso
        obtain ⟨y, hy, hyI⟩ := (hleft.and (Ioo_mem_nhdsLT hac)).exists
        have := h ⟨hyI.1.le, hyI.2.le⟩ ⟨hac.le, le_rfl⟩ hyI.2
        linarith
    · rcases h₂ with h | h
      · exfalso
        obtain ⟨y, hy, hyI⟩ := (hright.and (Ioo_mem_nhdsGT hcb)).exists
        have := h ⟨le_rfl, hcb.le⟩ ⟨hyI.1.le, hyI.2.le⟩ hyI.1
        linarith
      · exact h ⟨le_rfl, hcb.le⟩ ⟨hcb.le, le_rfl⟩ hcb
  · rintro ⟨hac', hcb'⟩
    have hm : StrictMonoOn f.eval (Icc a c) := h₁.resolve_right fun h => by
      have := h ⟨le_rfl, hac.le⟩ ⟨hac.le, le_rfl⟩ hac
      linarith
    have ha' : StrictAntiOn f.eval (Icc c b) := h₂.resolve_left fun h => by
      have := h ⟨le_rfl, hcb.le⟩ ⟨hcb.le, le_rfl⟩ hcb
      linarith
    exact BARS.isStrictLocalMax_of_strictMonoOn_strictAntiOn hac hcb hm ha'

/-! ### O2.5: the numerical contract -/

/-- **O2.5.** Reported points each within `δ` of a distinct true candidate keep the candidates'
order when the true candidates are more than `2δ` apart. -/
theorem strictMono_of_close {n : ℕ} (c ĉ : Fin n → ℝ) {δ : ℝ}
    (hgap : ∀ i j, i < j → c i + 2 * δ < c j) (hclose : ∀ i, |ĉ i - c i| ≤ δ) :
    StrictMono ĉ := fun i j hij => by
  have h1 := hclose i
  have h2 := hclose j
  rw [abs_le] at h1 h2
  linarith [hgap i j hij]

/-- The contract at relative tolerance `τ` on the window `[lo, hi]`. -/
def CloseContract {n : ℕ} (c ĉ : Fin n → ℝ) (τ lo hi : ℝ) : Prop :=
  (∀ i j, i < j → c i + 2 * (τ * (hi - lo)) < c j) ∧ ∀ i, |ĉ i - c i| ≤ τ * (hi - lo)

/-- **O2.5.** The contract is scale-relative: an increasing affine change of the axis carries it
over with the same `τ`. -/
theorem closeContract_affine {n : ℕ} {c ĉ : Fin n → ℝ} {τ lo hi α β : ℝ} (hα : 0 < α)
    (h : CloseContract c ĉ τ lo hi) :
    CloseContract (fun i => α * c i + β) (fun i => α * ĉ i + β) τ (α * lo + β) (α * hi + β) := by
  obtain ⟨hgap, hclose⟩ := h
  refine ⟨fun i j hij => ?_, fun i => ?_⟩
  · have := hgap i j hij
    nlinarith
  · have := hclose i
    rw [show α * ĉ i + β - (α * c i + β) = α * (ĉ i - c i) by ring, abs_mul, abs_of_pos hα,
      show τ * (α * hi + β - (α * lo + β)) = α * (τ * (hi - lo)) by ring]
    exact mul_le_mul_of_nonneg_left this hα.le

/-! ### B1.6 -/

theorem ncard_roots_le (Q : ℝ[X]) (hQ : Q ≠ 0) (S : Set ℝ) :
    {x | x ∈ S ∧ Q.eval x = 0}.ncard ≤ Q.natDegree := by
  classical
  calc {x | x ∈ S ∧ Q.eval x = 0}.ncard ≤ (Q.roots.toFinset : Set ℝ).ncard :=
        Set.ncard_le_ncard (fun x hx => by
          simp only [Finset.mem_coe, Multiset.mem_toFinset, mem_roots hQ, IsRoot.def]
          exact hx.2) (Finset.finite_toSet _)
    _ = Q.roots.toFinset.card := Set.ncard_coe_finset _
    _ ≤ Multiset.card Q.roots := Multiset.toFinset_card_le _
    _ ≤ Q.natDegree := card_roots' Q

/-- **B1.6.** A span of degree `p` that is not flat has at most `p − 1` critical points. -/
theorem card_critical_le (P : ℝ[X]) {p : ℕ} (hP : P.natDegree ≤ p) (hP' : derivative P ≠ 0)
    (S : Set ℝ) : {x | x ∈ S ∧ (derivative P).eval x = 0}.ncard ≤ p - 1 :=
  (ncard_roots_le _ hP' S).trans ((natDegree_derivative_le P).trans (Nat.sub_le_sub_right hP 1))

/-- **B1.6.** And at most `p − 2` inflections, zeros of `P″`, unless `P″ = 0`. -/
theorem card_inflection_le (P : ℝ[X]) {p : ℕ} (hP : P.natDegree ≤ p)
    (hP'' : derivative (derivative P) ≠ 0) (S : Set ℝ) :
    {x | x ∈ S ∧ (derivative (derivative P)).eval x = 0}.ncard ≤ p - 2 :=
  (ncard_roots_le _ hP'' S).trans ((natDegree_derivative_le _).trans (by
    have := natDegree_derivative_le P
    omega))

/-! ### B1.7: the ladder -/

/-- **B1.7.** Steepest slopes are local maxima of `f′`, so they are candidates of the derivative
curve: its breaks, and the roots of `f″`'s pieces. -/
theorem steepest_mem_candidates {lo hi x : ℝ} (hx : x ∈ Ioo lo hi)
    (hmax : IsLocalMax f.derivCurve.eval x) : x ∈ f.derivCurve.candidates lo hi :=
  f.derivCurve.isLocalMax_mem_candidates hx hmax

/-- **B1.7.** With order at least one, `f′` is continuous, and O2.3 holds for it. -/
theorem strictMonoOn_or_strictAntiOn_derivCurve (h1 : f.AgreeOrder 1) {lo hi a b : ℝ}
    (hab : a < b) (ha : lo ≤ a) (hb : b ≤ hi)
    (hgap : ∀ x ∈ Ioo a b, x ∉ f.derivCurve.candidates lo hi) :
    StrictMonoOn f.derivCurve.eval (Icc a b) ∨ StrictAntiOn f.derivCurve.eval (Icc a b) :=
  f.derivCurve.strictMonoOn_or_strictAntiOn_between (f.agreeOrder_derivCurve h1) hab ha hb hgap

/-- **B1.7.** An inflection inside a span, where `f″` changes sign, is a root of the span's
second derivative. -/
theorem inflection_root {x : ℝ} (hx : x ∉ f.breaks)
    (hl : ∀ᶠ y in 𝓝[<] x, f.derivCurve.derivCurve.eval y < 0)
    (hr : ∀ᶠ y in 𝓝[>] x, 0 < f.derivCurve.derivCurve.eval y) :
    (derivative (derivative (f.piece x))).eval x = 0 := by
  have hloc := f.derivCurve.derivCurve.eval_eventuallyEq_of_notMem hx
  set Q := derivative (derivative (f.piece x))
  have hQ : f.derivCurve.derivCurve.piece x = Q := rfl
  rw [hQ] at hloc
  have hc := Q.continuous.continuousAt (x := x)
  have h1 : Q.eval x ≤ 0 := by
    refine le_of_tendsto (hc.tendsto.mono_left (nhdsWithin_le_nhds (s := Iio x))) ?_
    filter_upwards [hl, nhdsWithin_le_nhds hloc] with y hy hyeq
    rw [← hyeq]; exact hy.le
  have h2 : 0 ≤ Q.eval x := by
    refine ge_of_tendsto (hc.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi x))) ?_
    filter_upwards [hr, nhdsWithin_le_nhds hloc] with y hy hyeq
    rw [← hyeq]; exact hy.le
  linarith

/-! ### B0 -/

/-- On a curve of degree at most one, a strict local maximum is a break: a line has none. -/
theorem strictLocalMax_mem_breaks_of_degreeLE_one (g : PiecewisePoly) (hg : g.DegreeLE 1)
    {x : ℝ} (hmax : BARS.IsStrictLocalMax g.eval x) : x ∈ g.breaks := by
  by_contra hx
  have hloc := g.eval_eventuallyEq_of_notMem hx
  set P := g.piece x
  have hlin : ∀ y, P.eval y = P.coeff 1 * y + P.coeff 0 := fun y => by
    rw [P.eval_eq_sum_range' (n := 2) (Nat.lt_succ_of_le (hg x))]
    simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, pow_zero, mul_one, pow_one]
    ring
  have hev : ∀ᶠ y in 𝓝[≠] x, P.coeff 1 * (y - x) < 0 := by
    filter_upwards [hmax, nhdsWithin_le_nhds hloc, nhdsWithin_le_nhds
      (g.eval_eventuallyEq_of_notMem hx)] with y hy hyeq _
    have hxeq : g.eval x = P.eval x := rfl
    rw [hyeq, hxeq, hlin, hlin] at hy
    linarith
  have hgt : ∀ᶠ y in 𝓝[>] x, P.coeff 1 * (y - x) < 0 :=
    hev.filter_mono (nhdsWithin_mono _ fun y hy => ne_of_gt hy)
  have hlt : ∀ᶠ y in 𝓝[<] x, P.coeff 1 * (y - x) < 0 :=
    hev.filter_mono (nhdsWithin_mono _ fun y hy => ne_of_lt hy)
  obtain ⟨s₁, hs₁, hs₁'⟩ := (hgt.and self_mem_nhdsWithin).exists
  obtain ⟨s₂, hs₂, hs₂'⟩ := (hlt.and self_mem_nhdsWithin).exists
  have : 0 < s₁ - x := sub_pos.2 hs₁'
  have : s₂ - x < 0 := sub_neg.2 hs₂'
  nlinarith

/-- **B0** for a cubic: a strict local maximum of `f″` is a break. -/
theorem secondDeriv_extremum_mem_breaks (hdeg : f.DegreeLE 3) {x : ℝ}
    (hmax : BARS.IsStrictLocalMax f.derivCurve.derivCurve.eval x) : x ∈ f.breaks :=
  strictLocalMax_mem_breaks_of_degreeLE_one _
    (f.derivCurve.degreeLE_derivCurve (f.degreeLE_derivCurve hdeg)) hmax

end PiecewisePoly

/-! ### Witnesses -/

namespace PiecewisePoly

/-- O2.2 and O2.1 on `|x|` over `[−1, 1]`: its pieces `±x` are not flat, so the candidates are
finite, and the break `0` is one. -/
example : (absCurve.candidates (-1) 1).Finite ∧ (0 : ℝ) ∈ absCurve.candidates (-1) 1 := by
  refine ⟨absCurve.candidates_finite fun x _ => ?_, Or.inl (Or.inr ⟨by simp [absCurve], ?_⟩)⟩
  · simp only [absCurve]; split_ifs <;> simp
  · constructor <;> norm_num

/-- O2.4 on `|x|` at `0` against the window's ends: no strict maximum, since the ends are higher. -/
example : ¬ BARS.IsStrictLocalMax absCurve.eval 0 := by
  rw [absCurve.isStrictLocalMax_iff_neighbours absCurve_agreeOrder (lo := -1) (hi := 1)
    (by norm_num) (by norm_num) le_rfl le_rfl ?_ ?_]
  · simp [eval, absCurve]
  · rintro x hx ((h | h) | ⟨hx', hxb, hroot⟩)
    · rcases h with rfl | rfl <;> norm_num at hx
    · rcases h with ⟨hb, -⟩
      rw [Finset.mem_singleton.1 hb] at hx; norm_num at hx
    · simp [absCurve, show x < 0 from hx.2] at hroot
  · rintro x hx ((h | h) | ⟨hx', hxb, hroot⟩)
    · rcases h with rfl | rfl <;> norm_num at hx
    · rcases h with ⟨hb, -⟩
      rw [Finset.mem_singleton.1 hb] at hx; norm_num at hx
    · simp [absCurve, show ¬ x < 0 from not_lt.2 hx.1.le] at hroot

/-- O2.5 on two candidates `0, 1` reported as `0.01, 0.98`, at `τ = 0.1` on `[0, 1]`. -/
example : StrictMono ![(0.01 : ℝ), 0.98] :=
  strictMono_of_close ![0, 1] ![0.01, 0.98] (δ := 0.1)
    (fun i j hij => by
      fin_cases i <;> fin_cases j <;> simp_all
      norm_num)
    (fun i => by fin_cases i <;> norm_num [abs_le])

/-- B1.6 on `x³ − x`: at most two critical points. -/
example : {x | x ∈ (univ : Set ℝ) ∧
    (derivative (X ^ 3 - X : ℝ[X])).eval x = 0}.ncard ≤ 3 - 1 :=
  card_critical_le _ (by compute_degree!) (by
    intro h; have := congrArg (Polynomial.eval 0) h; simp at this) univ

/-- B0's hypothesis on `|x|`, of degree one: its strict maxima are breaks. -/
example {x : ℝ} (h : BARS.IsStrictLocalMax absCurve.eval x) : x ∈ absCurve.breaks :=
  strictLocalMax_mem_breaks_of_degreeLE_one absCurve (fun y => by
    simp only [absCurve]; split_ifs <;> simp) h

end PiecewisePoly

end Spline
