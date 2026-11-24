import Mathlib.Algebra.Polynomial.BigOperators
import Mathlib.Analysis.Calculus.ContDiff.Deriv
import Mathlib.Analysis.Calculus.Deriv.Polynomial
import Mathlib.Order.Filter.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Topology.Algebra.Polynomial
import Mathlib.Topology.Order.LeftRight

/-!
# Piecewise-polynomial curves (S52)

Statement S52 of `issues/lean/free-knot-spline-statements-brief.md` (Layer 0; A1 to A3): the
carrier every later curve statement is stated on.

* `PiecewisePoly`: a finite break set and the polynomial in force at each point, constant between
  consecutive breaks. Spans are half-open on the right, so at a break the right piece is in force.
  The curve is defined on the whole line; a readout takes a window.
* `DegreeLE p`: every piece has degree at most `p`. `AgreeOrder r`: at each break the piece in
  force just left of it and the piece at it agree in value and in their first `r` derivatives.
  Order 0 is continuity. A spline of degree `p` with simple knots has `DegreeLE p` and
  `AgreeOrder (p − 1)`.
* **A1.** `continuous_eval`, `contDiff_eval`: a curve with agreement order `r` is `C^r`.
* **A2.** `hasDerivAt_eval`, `deriv_eval`: with order at least one, the derivative of the curve is
  the curve of the pieces' derivatives, `derivCurve`, on the same breaks, of degree `p − 1`
  (`degreeLE_derivCurve`) and order `r − 1` (`agreeOrder_derivCurve`).
* **A2′.** `iterate_derivative_piece_eq_zero`, `iterate_derivative_piece_eq_C`,
  `eval_iterate_derivCurve_eq`: the `p`-th derivative is constant on each span and the `(p+1)`-th
  vanishes.
* **A3.** `antiderivative`: integrate each piece (`Spline.antideriv`) and fix the constants by
  continuity, summing the jumps at the breaks up to the point. It has degree `p + 1` and order
  `r + 1`, and the curve is its derivative (`hasDerivAt_antiderivative`).
* **(c)** `lincomb a b f g`: on the merged breaks, the piece `a·f + b·g`; it keeps a common
  agreement order and the greater degree. `affineComb` (a pooled mean) and `sub` (the difference
  of two draws) are instances.
* **Schumaker's form.** `InSpace m μ` is membership in his `𝒮(𝒫_m; 𝔐; Δ)` (Definition 4.1): an
  order `m`, a multiplicity `μ b ∈ [1, m]` at each break, and agreement of the derivatives of
  orders `0, …, m − 1 − μ b` across it (`AgreeMult`). `InSpace.derivCurve` is his Theorem 4.49:
  `D₊s` is in `𝒮(𝒫_{m−1}; min(m − 1, mᵢ); Δ)`, and `hasDerivWithinAt_Ici` is the right
  derivative `D₊` that the half-open pieces make exist everywhere. `AgreeOrder r` is the case of
  one order for every break; `agreeOrder_of_agreeMult`, `agreeMult_of_agreeOrder` and
  `inSpace_simple_iff` convert.

## Why this shape

The theory brief's reasons for pieces over B-spline coefficients hold: Mathlib has no B-splines,
and pieces are closed under differentiation, integration and differences. The pieces are given
as a function of the point rather than as a list indexed by span, so that merging two break sets
(S52c, and S55's restrictions to a line) needs no re-indexing: the merged curve's piece at `x` is
the combination of the two pieces at `x`. The ascending break sequence of the brief is the sorted
enumeration of the finite set. Agreement is stated against any point to the left of a break with
no break in between, which needs no choice of a left piece.
-/

open Set Filter Topology Polynomial

namespace Spline

/-! ### Polynomial antiderivative -/

/-- The antiderivative of a polynomial with zero constant term. -/
noncomputable def antideriv (P : ℝ[X]) : ℝ[X] :=
  ∑ i ∈ Finset.range (P.natDegree + 1), C (P.coeff i / (i + 1)) * X ^ (i + 1)

theorem derivative_antideriv (P : ℝ[X]) : derivative (antideriv P) = P := by
  rw [antideriv, derivative_sum]
  conv_rhs => rw [P.as_sum_range_C_mul_X_pow]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [derivative_C_mul_X_pow, Nat.add_sub_cancel]
  congr 1
  push_cast
  field_simp

theorem natDegree_antideriv_le (P : ℝ[X]) : (antideriv P).natDegree ≤ P.natDegree + 1 :=
  natDegree_sum_le_of_forall_le _ _ fun i hi => (natDegree_C_mul_X_pow_le _ _).trans
    (by have := Finset.mem_range.1 hi; omega)

theorem iterate_derivative_lincomb (a b : ℝ) (P Q : ℝ[X]) (j : ℕ) :
    derivative^[j] (C a * P + C b * Q) = C a * derivative^[j] P + C b * derivative^[j] Q := by
  induction j generalizing P Q with
  | zero => rfl
  | succ j ih =>
    simp only [Function.iterate_succ_apply, derivative_add, derivative_C_mul]
    exact ih _ _

/-! ### The carrier -/

/-- A piecewise-polynomial curve on the line: a finite break set and the polynomial in force at
each point, which does not change across an interval `(x, y]` that holds no break. -/
structure PiecewisePoly where
  /-- The breaks. -/
  breaks : Finset ℝ
  /-- The polynomial in force at a point. -/
  piece : ℝ → ℝ[X]
  /-- The piece is constant between breaks. -/
  piece_eq : ∀ x y, x ≤ y → (∀ b ∈ breaks, b ≤ x ∨ y < b) → piece y = piece x

namespace PiecewisePoly

variable (f g : PiecewisePoly)

/-- The curve's value. -/
noncomputable def eval (x : ℝ) : ℝ := (f.piece x).eval x

/-- Every piece has degree at most `p`. -/
def DegreeLE (p : ℕ) : Prop := ∀ x, (f.piece x).natDegree ≤ p

/-- No break lies strictly between `x` and `b`. -/
def NoBreakBetween (x b : ℝ) : Prop := ∀ c ∈ f.breaks, c ≤ x ∨ b ≤ c

/-- Agreement of order `r`: at every point, the piece in force just to its left and the piece at
it agree in value and in their first `r` derivatives. It constrains only the breaks. -/
def AgreeOrder (r : ℕ) : Prop :=
  ∀ x b, x < b → f.NoBreakBetween x b → ∀ j ≤ r,
    (derivative^[j] (f.piece x)).eval b = (derivative^[j] (f.piece b)).eval b

variable {f}

theorem AgreeOrder.mono {r s : ℕ} (h : f.AgreeOrder r) (hsr : s ≤ r) : f.AgreeOrder s :=
  fun x b hxb hgap j hj => h x b hxb hgap j (hj.trans hsr)

variable (f)

/-- Every point has a gap to its left. -/
theorem exists_gap_left (b : ℝ) : ∃ x < b, f.NoBreakBetween x b := by
  classical
  by_cases h : (f.breaks.filter (· < b)).Nonempty
  · refine ⟨(f.breaks.filter (· < b)).max' h, (Finset.mem_filter.1 (Finset.max'_mem _ h)).2,
      fun c hc => ?_⟩
    by_cases hcb : c < b
    · exact Or.inl (Finset.le_max' _ c (Finset.mem_filter.2 ⟨hc, hcb⟩))
    · exact Or.inr (not_lt.1 hcb)
  · refine ⟨b - 1, by linarith, fun c hc => Or.inr ?_⟩
    by_contra hcb
    exact h ⟨c, Finset.mem_filter.2 ⟨hc, not_le.1 hcb⟩⟩

/-- Every point has a gap to its right. -/
theorem exists_gap_right (x : ℝ) : ∃ y > x, ∀ c ∈ f.breaks, c ≤ x ∨ y ≤ c := by
  classical
  by_cases h : (f.breaks.filter (x < ·)).Nonempty
  · refine ⟨(f.breaks.filter (x < ·)).min' h, (Finset.mem_filter.1 (Finset.min'_mem _ h)).2,
      fun c hc => ?_⟩
    by_cases hxc : x < c
    · exact Or.inr (Finset.min'_le _ c (Finset.mem_filter.2 ⟨hc, hxc⟩))
    · exact Or.inl (not_lt.1 hxc)
  · refine ⟨x + 1, by linarith, fun c hc => Or.inl ?_⟩
    by_contra hxc
    exact h ⟨c, Finset.mem_filter.2 ⟨hc, not_le.1 hxc⟩⟩

/-- On a gap to the left of `b`, the piece is the one at the gap's start. -/
theorem piece_eq_of_gap {x b : ℝ} (hgap : f.NoBreakBetween x b) {z : ℝ} (hxz : x ≤ z)
    (hzb : z < b) : f.piece z = f.piece x :=
  f.piece_eq x z hxz fun c hc => (hgap c hc).imp id fun h => lt_of_lt_of_le hzb h

/-- To the right of `x`, the curve is its piece at `x`. -/
theorem eval_eventuallyEq_right (x : ℝ) : f.eval =ᶠ[𝓝[≥] x] fun y => (f.piece x).eval y := by
  obtain ⟨y, hxy, hgap⟩ := f.exists_gap_right x
  filter_upwards [Ico_mem_nhdsGE hxy] with z hz
  rw [eval, f.piece_eq x z hz.1 fun c hc => (hgap c hc).imp id fun h => lt_of_lt_of_le hz.2 h]

/-- To the left of `b`, the curve is the piece at the start of a gap. -/
theorem eval_eventuallyEq_left {x b : ℝ} (hxb : x < b) (hgap : f.NoBreakBetween x b) :
    f.eval =ᶠ[𝓝[<] b] fun y => (f.piece x).eval y := by
  filter_upwards [Ioo_mem_nhdsLT hxb] with z hz
  rw [eval, f.piece_eq_of_gap hgap hz.1.le hz.2]

/-- Away from the breaks, the curve is locally its piece. -/
theorem eval_eventuallyEq_of_notMem {x : ℝ} (hx : x ∉ f.breaks) :
    f.eval =ᶠ[𝓝 x] fun y => (f.piece x).eval y := by
  obtain ⟨x₀, hx₀, hgap⟩ := f.exists_gap_left x
  obtain ⟨y, hxy, hgapr⟩ := f.exists_gap_right x
  have hpx : f.piece x = f.piece x₀ := f.piece_eq x₀ x hx₀.le fun c hc =>
    (hgap c hc).imp id fun h => lt_of_le_of_ne h fun hcx => hx (hcx ▸ hc)
  filter_upwards [Ioo_mem_nhds hx₀ hxy] with z hz
  rcases le_or_gt x z with hxz | hzx
  · rw [eval, f.piece_eq x z hxz fun c hc => (hgapr c hc).imp id fun h => lt_of_lt_of_le hz.2 h]
  · rw [eval, hpx, f.piece_eq x₀ z hz.1.le fun c hc =>
      (hgap c hc).imp id fun h => lt_of_lt_of_le hzx h]

/-- Two points to the left of `b`, each with no break before `b`, carry the same piece. -/
theorem piece_eq_of_gaps {x x' b : ℝ} (hx : x < b) (hgap : f.NoBreakBetween x b) (hx' : x' < b)
    (hgap' : f.NoBreakBetween x' b) : f.piece x = f.piece x' := by
  rcases le_total x x' with h | h
  · exact (f.piece_eq_of_gap hgap h hx').symm
  · exact f.piece_eq_of_gap hgap' h hx

/-- At a point that is not a break, the piece to its left is the piece at it. -/
theorem piece_eq_of_notMem {x b : ℝ} (hb : b ∉ f.breaks) (hxb : x ≤ b)
    (hgap : f.NoBreakBetween x b) : f.piece b = f.piece x :=
  f.piece_eq x b hxb fun c hc =>
    (hgap c hc).imp id fun h => lt_of_le_of_ne h fun hcb => hb (hcb ▸ hc)

/-- Agreement need only be checked at the breaks, against one point to the left of each. -/
theorem agreeOrder_of_breaks {r : ℕ}
    (h : ∀ b ∈ f.breaks, ∃ x < b, f.NoBreakBetween x b ∧ ∀ j ≤ r,
      (derivative^[j] (f.piece x)).eval b = (derivative^[j] (f.piece b)).eval b) :
    f.AgreeOrder r := by
  intro x b hxb hgap j hj
  by_cases hb : b ∈ f.breaks
  · obtain ⟨x', hx', hgap', hagree⟩ := h b hb
    rw [f.piece_eq_of_gaps hxb hgap hx' hgap']
    exact hagree j hj
  · rw [f.piece_eq_of_notMem hb hxb.le hgap]

/-! ### A1 and A2 -/

/-- **A1, order 0.** A curve with agreement order 0 is continuous. -/
theorem continuous_eval (h : f.AgreeOrder 0) : Continuous f.eval := by
  refine continuous_iff_continuousAt.2 fun b => continuousAt_iff_continuous_left_right.2 ⟨?_, ?_⟩
  · obtain ⟨x, hxb, hgap⟩ := f.exists_gap_left b
    have hval : f.eval b = (f.piece x).eval b := (h x b hxb hgap 0 le_rfl).symm
    rw [← continuousWithinAt_Iio_iff_Iic]
    exact (f.piece x).continuous.continuousWithinAt.congr_of_eventuallyEq
      (f.eval_eventuallyEq_left hxb hgap) hval
  · exact (f.piece b).continuous.continuousWithinAt.congr_of_eventuallyEq
      (f.eval_eventuallyEq_right b) rfl

/-- The curve of the pieces' derivatives, on the same breaks. -/
noncomputable def derivCurve : PiecewisePoly where
  breaks := f.breaks
  piece x := derivative (f.piece x)
  piece_eq x y hxy h := by rw [f.piece_eq x y hxy h]

/-- **A2.** With agreement order at least one, the curve is differentiable everywhere, breaks
included, with the derivative curve as its derivative. -/
theorem hasDerivAt_eval (h : f.AgreeOrder 1) (b : ℝ) :
    HasDerivAt f.eval (f.derivCurve.eval b) b := by
  obtain ⟨x, hxb, hgap⟩ := f.exists_gap_left b
  have h0 := h x b hxb hgap 0 (Nat.zero_le _)
  have h1 : (derivative (f.piece x)).eval b = f.derivCurve.eval b := h x b hxb hgap 1 le_rfl
  have hleft : HasDerivWithinAt f.eval (f.derivCurve.eval b) (Iic b) b := by
    rw [← hasDerivWithinAt_Iio_iff_Iic, ← h1]
    exact ((f.piece x).hasDerivAt b).hasDerivWithinAt.congr_of_eventuallyEq
      (f.eval_eventuallyEq_left hxb hgap) h0.symm
  have hright : HasDerivWithinAt f.eval (f.derivCurve.eval b) (Ici b) b :=
    ((f.piece b).hasDerivAt b).hasDerivWithinAt.congr_of_eventuallyEq
      (f.eval_eventuallyEq_right b) rfl
  have := hleft.union hright
  rwa [Iic_union_Ici, hasDerivWithinAt_univ] at this

theorem deriv_eval (h : f.AgreeOrder 1) : deriv f.eval = f.derivCurve.eval :=
  funext fun b => (f.hasDerivAt_eval h b).deriv

/-- **A2.** The derivative curve has order `r` when the curve has order `r + 1`. -/
theorem agreeOrder_derivCurve {r : ℕ} (h : f.AgreeOrder (r + 1)) : f.derivCurve.AgreeOrder r :=
  fun x b hxb hgap j hj => by
    have := h x b hxb hgap (j + 1) (by omega)
    simpa only [derivCurve, Function.iterate_succ_apply] using this

/-- **A2.** The derivative curve has degree `p − 1`. -/
theorem degreeLE_derivCurve {p : ℕ} (h : f.DegreeLE p) : f.derivCurve.DegreeLE (p - 1) :=
  fun x => (natDegree_derivative_le _).trans (Nat.sub_le_sub_right (h x) 1)

/-- **A1.** A curve with agreement order `r` is `r` times continuously differentiable. -/
theorem contDiff_eval : ∀ (r : ℕ) (f : PiecewisePoly), f.AgreeOrder r → ContDiff ℝ r f.eval
  | 0, f, h => contDiff_zero.2 (f.continuous_eval h)
  | r + 1, f, h => by
    have hd := f.hasDerivAt_eval (h.mono (by omega))
    rw [show ((r + 1 : ℕ) : WithTop ℕ∞) = (r : WithTop ℕ∞) + 1 by push_cast; rfl,
      contDiff_succ_iff_deriv]
    refine ⟨fun b => (hd b).differentiableAt, fun hω => absurd hω (by simp), ?_⟩
    rw [f.deriv_eval (h.mono (by omega))]
    exact contDiff_eval r f.derivCurve (f.agreeOrder_derivCurve h)

/-! ### A2′ -/

theorem iterate_derivCurve_piece (k : ℕ) (x : ℝ) :
    (PiecewisePoly.derivCurve^[k] f).piece x = derivative^[k] (f.piece x) := by
  induction k generalizing f with
  | zero => rfl
  | succ k ih =>
    rw [Function.iterate_succ_apply, ih, Function.iterate_succ_apply]
    rfl

theorem iterate_derivCurve_breaks (k : ℕ) :
    (PiecewisePoly.derivCurve^[k] f).breaks = f.breaks := by
  induction k generalizing f with
  | zero => rfl
  | succ k ih => rw [Function.iterate_succ_apply, ih]; rfl

/-- **A2′.** The `(p + 1)`-th derivative of every piece vanishes. -/
theorem iterate_derivative_piece_eq_zero {p : ℕ} (h : f.DegreeLE p) (x : ℝ) :
    derivative^[p + 1] (f.piece x) = 0 :=
  iterate_derivative_eq_zero (Nat.lt_succ_of_le (h x))

/-- **A2′.** The `p`-th derivative of every piece is a constant. -/
theorem iterate_derivative_piece_eq_C {p : ℕ} (h : f.DegreeLE p) (x : ℝ) :
    ∃ c, derivative^[p] (f.piece x) = C c :=
  ⟨_, eq_C_of_natDegree_eq_zero (Nat.eq_zero_of_le_zero
    ((natDegree_iterate_derivative _ _).trans (by have := h x; omega)))⟩

/-- **A2′.** So the `p`-th derivative curve is constant across any interval holding no break. -/
theorem eval_iterate_derivCurve_eq {p : ℕ} (h : f.DegreeLE p) {x y : ℝ} (hxy : x ≤ y)
    (hgap : ∀ b ∈ f.breaks, b ≤ x ∨ y < b) :
    (PiecewisePoly.derivCurve^[p] f).eval y = (PiecewisePoly.derivCurve^[p] f).eval x := by
  obtain ⟨c, hc⟩ := f.iterate_derivative_piece_eq_C h x
  have hpiece : (PiecewisePoly.derivCurve^[p] f).piece y =
      (PiecewisePoly.derivCurve^[p] f).piece x :=
    (PiecewisePoly.derivCurve^[p] f).piece_eq x y hxy (by rwa [iterate_derivCurve_breaks])
  simp only [eval, hpiece, iterate_derivCurve_piece, hc, eval_C]

/-! ### A3 -/

/-- A point with no break between it and `b`, chosen to the left of `b`. -/
noncomputable def leftStart (b : ℝ) : ℝ := Classical.choose (f.exists_gap_left b)

theorem leftStart_lt (b : ℝ) : f.leftStart b < b :=
  (Classical.choose_spec (f.exists_gap_left b)).1

theorem leftStart_gap (b : ℝ) : f.NoBreakBetween (f.leftStart b) b :=
  (Classical.choose_spec (f.exists_gap_left b)).2

/-- The jump of the pieces' antiderivatives at `b`, left minus right. -/
noncomputable def jump (b : ℝ) : ℝ :=
  (antideriv (f.piece (f.leftStart b))).eval b - (antideriv (f.piece b)).eval b

/-- The constant that makes the antiderivative continuous: the jumps at the breaks up to `x`. -/
noncomputable def offset (x : ℝ) : ℝ := ∑ b ∈ f.breaks.filter (· ≤ x), f.jump b

theorem offset_eq_of_noBreak {x y : ℝ} (hxy : x ≤ y) (h : ∀ b ∈ f.breaks, b ≤ x ∨ y < b) :
    f.offset y = f.offset x := by
  unfold offset
  congr 1
  ext b
  simp only [Finset.mem_filter]
  constructor
  · rintro ⟨hb, hby⟩
    exact ⟨hb, (h b hb).resolve_right (not_lt.2 hby)⟩
  · rintro ⟨hb, hbx⟩
    exact ⟨hb, hbx.trans hxy⟩

theorem offset_eq_of_gap {x b : ℝ} (hxb : x < b) (hgap : f.NoBreakBetween x b)
    (hb : b ∈ f.breaks) : f.offset b = f.offset x + f.jump b := by
  unfold offset
  have hset : f.breaks.filter (· ≤ b) = insert b (f.breaks.filter (· ≤ x)) := by
    ext c
    simp only [Finset.mem_filter, Finset.mem_insert]
    constructor
    · rintro ⟨hc, hcb⟩
      rcases hgap c hc with h | h
      · exact Or.inr ⟨hc, h⟩
      · exact Or.inl (le_antisymm hcb h)
    · rintro (rfl | ⟨hc, hcx⟩)
      · exact ⟨hb, le_rfl⟩
      · exact ⟨hc, hcx.trans hxb.le⟩
  have hnot : b ∉ f.breaks.filter (· ≤ x) := by
    simp only [Finset.mem_filter, not_and, not_le]
    exact fun _ => hxb
  rw [hset, Finset.sum_insert hnot, add_comm]

/-- **A3.** The antiderivative curve: each piece integrated, with the constant fixed by
continuity at every break. -/
noncomputable def antiderivative : PiecewisePoly where
  breaks := f.breaks
  piece x := antideriv (f.piece x) + C (f.offset x)
  piece_eq x y hxy h := by rw [f.piece_eq x y hxy h, f.offset_eq_of_noBreak hxy h]

theorem iterate_derivative_antideriv_add (P : ℝ[X]) (c : ℝ) (k : ℕ) :
    derivative^[k + 1] (antideriv P + C c) = derivative^[k] P := by
  rw [Function.iterate_succ_apply, derivative_add, derivative_antideriv, derivative_C, add_zero]

/-- **A3.** The antiderivative of a curve of order `r` has order `r + 1`. -/
theorem agreeOrder_antiderivative {r : ℕ} (h : f.AgreeOrder r) :
    f.antiderivative.AgreeOrder (r + 1) := by
  intro x b hxb hgap j hj
  rcases j with _ | k
  · simp only [antiderivative, Function.iterate_zero, id, eval_add, eval_C]
    by_cases hb : b ∈ f.breaks
    · rw [f.offset_eq_of_gap hxb hgap hb, jump,
        f.piece_eq_of_gaps (f.leftStart_lt b) (f.leftStart_gap b) hxb hgap]
      ring
    · rw [f.piece_eq_of_notMem hb hxb.le hgap, f.offset_eq_of_noBreak hxb.le fun c hc =>
        (hgap c hc).imp id fun h => lt_of_le_of_ne h fun hcb => hb (hcb ▸ hc)]
  · simp only [antiderivative, iterate_derivative_antideriv_add]
    exact h x b hxb hgap k (by omega)

/-- **A3.** The antiderivative of a curve of degree `p` has degree `p + 1`. -/
theorem degreeLE_antiderivative {p : ℕ} (h : f.DegreeLE p) :
    f.antiderivative.DegreeLE (p + 1) :=
  fun x => (natDegree_add_le _ _).trans (max_le ((natDegree_antideriv_le _).trans (by
    have := h x; omega)) (by rw [natDegree_C]; omega))

/-- **A3.** The antiderivative's derivative curve is the curve. -/
theorem derivCurve_antiderivative_piece (x : ℝ) :
    f.antiderivative.derivCurve.piece x = f.piece x := by
  simp [derivCurve, antiderivative, derivative_antideriv]

/-- **A3.** For a continuous curve, the antiderivative curve is an antiderivative. -/
theorem hasDerivAt_antiderivative (h : f.AgreeOrder 0) (x : ℝ) :
    HasDerivAt f.antiderivative.eval (f.eval x) x := by
  have := f.antiderivative.hasDerivAt_eval ((f.agreeOrder_antiderivative h).mono le_rfl) x
  rwa [show f.antiderivative.derivCurve.eval x = f.eval x by
    rw [eval, derivCurve_antiderivative_piece]; rfl] at this

/-! ### (c) Affine combinations on the merged breaks -/

/-- `a·f + b·g`, on the union of the two break sets. -/
noncomputable def lincomb (a b : ℝ) (f g : PiecewisePoly) : PiecewisePoly where
  breaks := f.breaks ∪ g.breaks
  piece x := C a * f.piece x + C b * g.piece x
  piece_eq x y hxy h := by
    rw [f.piece_eq x y hxy fun c hc => h c (Finset.mem_union_left _ hc),
      g.piece_eq x y hxy fun c hc => h c (Finset.mem_union_right _ hc)]

theorem eval_lincomb (a b : ℝ) (f g : PiecewisePoly) (x : ℝ) :
    (lincomb a b f g).eval x = a * f.eval x + b * g.eval x := by
  simp [lincomb, eval]

theorem degreeLE_lincomb {a b : ℝ} {p q : ℕ} (hf : f.DegreeLE p) (hg : g.DegreeLE q) :
    (lincomb a b f g).DegreeLE (max p q) := fun x =>
  (natDegree_add_le _ _).trans (max_le_max ((natDegree_C_mul_le _ _).trans (hf x))
    ((natDegree_C_mul_le _ _).trans (hg x)))

/-- **S52c.** The combination keeps a common agreement order: its breaks are the two sets'
union, and at a break of one curve the other's piece does not change. -/
theorem agreeOrder_lincomb {a b : ℝ} {r : ℕ} (hf : f.AgreeOrder r) (hg : g.AgreeOrder r) :
    (lincomb a b f g).AgreeOrder r := fun x c hxc hgap j hj => by
  have hf' := hf x c hxc (fun d hd => hgap d (Finset.mem_union_left _ hd)) j hj
  have hg' := hg x c hxc (fun d hd => hgap d (Finset.mem_union_right _ hd)) j hj
  simp only [lincomb, iterate_derivative_lincomb, eval_add, eval_mul, eval_C]
  rw [hf', hg']

/-- **S52c.** The affine combination `(1 − w)·f + w·g`, a pooled mean of two draws at `w = ½`. -/
noncomputable def affineComb (w : ℝ) (f g : PiecewisePoly) : PiecewisePoly :=
  lincomb (1 - w) w f g

/-- **S52c.** The difference of two draws. -/
noncomputable def sub (f g : PiecewisePoly) : PiecewisePoly := lincomb 1 (-1) f g

theorem eval_sub (x : ℝ) : (sub f g).eval x = f.eval x - g.eval x := by
  rw [sub, eval_lincomb]; ring

/-! ### Schumaker's parametrization (Definition 4.1, Theorem 4.49)

Schumaker, *Spline Functions: Basic Theory*, Definition 4.1: the spline space
`𝒮(𝒫_m; 𝔐; Δ)` of order `m` has one polynomial of order `m` (degree below `m`) on each
`[xᵢ, xᵢ₊₁)`, and at the knot `xᵢ` of multiplicity `mᵢ ∈ [1, m]` the derivatives of orders
`0, …, m − 1 − mᵢ` agree across it. `mᵢ = m` leaves the two pieces unrelated; `mᵢ = 1` for every
knot is the simple-knot space `𝒮_m(Δ)` (his Example 4.3). -/

/-- Agreement with multiplicities: at each point `b`, derivatives of the orders `j` with
`j + μ b < m` agree across it. -/
def AgreeMult (m : ℕ) (μ : ℝ → ℕ) : Prop :=
  ∀ x b, x < b → f.NoBreakBetween x b → ∀ j, j + μ b < m →
    (derivative^[j] (f.piece x)).eval b = (derivative^[j] (f.piece b)).eval b

/-- Membership in `𝒮(𝒫_m; 𝔐; Δ)` with `Δ = f.breaks` and multiplicity `μ b` at the break `b`:
pieces of order `m`, multiplicities in `[1, m]`, and Definition 4.1's agreement. -/
def InSpace (m : ℕ) (μ : ℝ → ℕ) : Prop :=
  (∀ x, (f.piece x).natDegree < m) ∧ (∀ b ∈ f.breaks, 1 ≤ μ b ∧ μ b ≤ m) ∧ f.AgreeMult m μ

/-- Uniform order from multiplicities: if every break has `μ b + r + 1 ≤ m`, the curve has
agreement order `r`. -/
theorem agreeOrder_of_agreeMult {m r : ℕ} {μ : ℝ → ℕ} (h : f.AgreeMult m μ)
    (hμ : ∀ b ∈ f.breaks, μ b + r + 1 ≤ m) : f.AgreeOrder r := by
  intro x b hxb hgap j hj
  by_cases hb : b ∈ f.breaks
  · exact h x b hxb hgap j (by have := hμ b hb; omega)
  · rw [f.piece_eq_of_notMem hb hxb.le hgap]

/-- Multiplicities from a uniform order: with `m ≤ μ b + r + 1` everywhere, order `r` gives
Definition 4.1's agreement. -/
theorem agreeMult_of_agreeOrder {m r : ℕ} {μ : ℝ → ℕ} (h : f.AgreeOrder r)
    (hμ : ∀ b, m ≤ μ b + r + 1) : f.AgreeMult m μ :=
  fun x b hxb hgap j hj => h x b hxb hgap j (by have := hμ b; omega)

/-- Simple knots: order `m ≥ 2` with every multiplicity one is degree `m − 1` with agreement
order `m − 2`. -/
theorem inSpace_simple_iff {m : ℕ} (hm : 2 ≤ m) :
    f.InSpace m (fun _ => 1) ↔ f.DegreeLE (m - 1) ∧ f.AgreeOrder (m - 2) := by
  constructor
  · rintro ⟨hdeg, -, hag⟩
    exact ⟨fun x => by have := hdeg x; omega,
      f.agreeOrder_of_agreeMult hag fun _ _ => show 1 + (m - 2) + 1 ≤ m by omega⟩
  · rintro ⟨hdeg, hag⟩
    exact ⟨fun x => by have := hdeg x; omega, fun _ _ => ⟨le_rfl, show 1 ≤ m by omega⟩,
      f.agreeMult_of_agreeOrder hag fun _ => show m ≤ 1 + (m - 2) + 1 by omega⟩

/-- **Theorem 4.49, existence.** The right derivative `D₊` exists everywhere, breaks included,
with no smoothness assumed, and it is the derivative curve. -/
theorem hasDerivWithinAt_Ici (b : ℝ) :
    HasDerivWithinAt f.eval (f.derivCurve.eval b) (Ici b) b :=
  ((f.piece b).hasDerivAt b).hasDerivWithinAt.congr_of_eventuallyEq
    (f.eval_eventuallyEq_right b) rfl

/-- Every curve of the carrier is right continuous; so `D₊s`, a curve, is too. -/
theorem continuousWithinAt_Ici (b : ℝ) : ContinuousWithinAt f.eval (Ici b) b :=
  (f.piece b).continuous.continuousWithinAt.congr_of_eventuallyEq
    (f.eval_eventuallyEq_right b) rfl

/-- **Theorem 4.49.** `D₊s ∈ 𝒮(𝒫_{m−1}; 𝔐′; Δ)` with `m′ᵢ = min(m − 1, mᵢ)`. -/
theorem InSpace.derivCurve {f : PiecewisePoly} {m : ℕ} {μ : ℝ → ℕ} (h : f.InSpace m μ)
    (hm : 2 ≤ m) :
    f.derivCurve.InSpace (m - 1) (fun b => min (m - 1) (μ b)) := by
  obtain ⟨hdeg, hμ, hag⟩ := h
  refine ⟨fun x => ?_, fun b hb => ?_, fun x b hxb hgap j hj => ?_⟩
  · have h1 := natDegree_derivative_le (f.piece x)
    have h2 := hdeg x
    change (derivative (f.piece x)).natDegree < m - 1
    omega
  · have := hμ b hb
    exact ⟨le_min (by omega) this.1, min_le_left _ _⟩
  · have hj0 : j + min (m - 1) (μ b) < m - 1 := hj
    have hj' : j + 1 + μ b < m := by
      rcases le_total (m - 1) (μ b) with hle | hle
      · rw [min_eq_left hle] at hj0; omega
      · rw [min_eq_right hle] at hj0; omega
    have := hag x b hxb hgap (j + 1) hj'
    simpa only [PiecewisePoly.derivCurve, Function.iterate_succ_apply] using this

/-- A1 in Schumaker's terms: if every multiplicity is at most `m − 1 − r`, the spline is `C^r`. -/
theorem InSpace.contDiff {f : PiecewisePoly} {m r : ℕ} {μ : ℝ → ℕ} (h : f.InSpace m μ)
    (hμ : ∀ b ∈ f.breaks, μ b + r + 1 ≤ m) : ContDiff ℝ r f.eval :=
  contDiff_eval r f (f.agreeOrder_of_agreeMult h.2.2 hμ)

/-! ### Witnesses -/

/-- `|x|`: one break at `0`, degree 1, order 0. -/
noncomputable def absCurve : PiecewisePoly where
  breaks := {0}
  piece x := if x < 0 then -X else X
  piece_eq x y hxy h := by
    rcases h 0 (Finset.mem_singleton_self 0) with h0 | h0
    · simp [not_lt.2 h0, not_lt.2 (h0.trans hxy)]
    · simp [h0, lt_of_le_of_lt hxy h0]

/-- `max(0, x)²`: one break at `0`, degree 2, order 1. -/
noncomputable def rampSq : PiecewisePoly where
  breaks := {0}
  piece x := if x < 0 then 0 else X ^ 2
  piece_eq x y hxy h := by
    rcases h 0 (Finset.mem_singleton_self 0) with h0 | h0
    · simp [not_lt.2 h0, not_lt.2 (h0.trans hxy)]
    · simp [h0, lt_of_le_of_lt hxy h0]

theorem absCurve_agreeOrder : absCurve.AgreeOrder 0 := by
  refine absCurve.agreeOrder_of_breaks fun b hb => ⟨-1, ?_, ?_, ?_⟩
  · rw [Finset.mem_singleton.1 hb]; norm_num
  · intro c hc
    rw [Finset.mem_singleton.1 hc, Finset.mem_singleton.1 hb]
    exact Or.inr le_rfl
  · intro j hj
    rw [Nat.le_zero.1 hj, Finset.mem_singleton.1 hb]
    simp [absCurve]

theorem rampSq_agreeOrder : rampSq.AgreeOrder 1 := by
  refine rampSq.agreeOrder_of_breaks fun b hb => ⟨-1, ?_, ?_, ?_⟩
  · rw [Finset.mem_singleton.1 hb]; norm_num
  · intro c hc
    rw [Finset.mem_singleton.1 hc, Finset.mem_singleton.1 hb]
    exact Or.inr le_rfl
  · intro j hj
    rw [Finset.mem_singleton.1 hb]
    interval_cases j <;> simp [rampSq]

/-- `|x|` is not of order 1: its slopes disagree at the break. -/
theorem absCurve_not_agreeOrder_one : ¬ absCurve.AgreeOrder 1 := by
  intro h
  have := h (-1) 0 (by norm_num) (fun c hc => by
    rw [Finset.mem_singleton.1 hc]; exact Or.inr le_rfl) 1 le_rfl
  norm_num [absCurve] at this

/-- A1 at order 1 on `max(0, x)²`. -/
example : ContDiff ℝ 1 rampSq.eval := contDiff_eval 1 rampSq rampSq_agreeOrder

/-- A1 at order 0 on `|x|`. -/
example : Continuous absCurve.eval := absCurve.continuous_eval absCurve_agreeOrder

/-- A2's degree and order on `max(0, x)²`: its derivative curve `2·max(0, x)` has degree 1 and
order 0. -/
example : rampSq.derivCurve.DegreeLE 1 ∧ rampSq.derivCurve.AgreeOrder 0 :=
  ⟨rampSq.degreeLE_derivCurve (p := 2) fun x => by
      simp only [rampSq]; split_ifs <;> simp,
    rampSq.agreeOrder_derivCurve rampSq_agreeOrder⟩

/-- A2′ on `|x|`: its first derivative curve is constant across `(0, 2]`. -/
example : (PiecewisePoly.derivCurve^[1] absCurve).eval 2 =
    (PiecewisePoly.derivCurve^[1] absCurve).eval 1 :=
  absCurve.eval_iterate_derivCurve_eq (p := 1) (fun x => by
      simp only [absCurve]; split_ifs <;> simp) (by norm_num)
    fun b hb => by rw [Finset.mem_singleton.1 hb]; norm_num

/-- A3 on `|x|`: an antiderivative of degree 2 and order 1, with `|x|` as its derivative. -/
example : absCurve.antiderivative.DegreeLE 2 ∧ absCurve.antiderivative.AgreeOrder 1 ∧
    ∀ x, HasDerivAt absCurve.antiderivative.eval (absCurve.eval x) x :=
  ⟨absCurve.degreeLE_antiderivative (p := 1) (fun x => by
      simp only [absCurve]; split_ifs <;> simp),
    absCurve.agreeOrder_antiderivative absCurve_agreeOrder,
    absCurve.hasDerivAt_antiderivative absCurve_agreeOrder⟩

/-- Definition 4.1 on the witnesses: `|x| ∈ 𝒮(𝒫₂; (1); {0})` and
`max(0, x)² ∈ 𝒮(𝒫₃; (1); {0})`, the simple-knot linear and quadratic spaces; Theorem 4.49 puts
the second's `D₊` in `𝒮(𝒫₂; (1); {0})`. -/
example : absCurve.InSpace 2 (fun _ => 1) ∧ rampSq.InSpace 3 (fun _ => 1) ∧
    rampSq.derivCurve.InSpace 2 (fun _ => min 2 1) := by
  have habs : absCurve.InSpace 2 (fun _ => 1) :=
    (absCurve.inSpace_simple_iff le_rfl).2 ⟨fun x => by
      simp only [absCurve]; split_ifs <;> simp, absCurve_agreeOrder⟩
  have hramp : rampSq.InSpace 3 (fun _ => 1) :=
    (rampSq.inSpace_simple_iff (by norm_num)).2 ⟨fun x => by
      simp only [rampSq]; split_ifs <;> simp, rampSq_agreeOrder⟩
  exact ⟨habs, hramp, hramp.derivCurve (by norm_num)⟩

/-- Example 4.2's case `mᵢ = m`: a jump is in `𝒮(𝒫₁; (1); {0})`, the piecewise constants. -/
example : PiecewisePoly.InSpace
    ⟨{0}, fun x => if x < 0 then 0 else 1, fun x y hxy h => by
      rcases h 0 (Finset.mem_singleton_self 0) with h0 | h0
      · simp [not_lt.2 h0, not_lt.2 (h0.trans hxy)]
      · simp [h0, lt_of_le_of_lt hxy h0]⟩ 1 (fun _ => 1) :=
  ⟨fun x => by simp only; split_ifs <;> simp, fun _ _ => ⟨le_rfl, le_rfl⟩,
    fun _ _ _ _ j hj => by simp at hj⟩

/-- S52c: the difference of the two witnesses keeps order 0, on the merged breaks. -/
example : (sub absCurve rampSq).AgreeOrder 0 ∧ ∀ x,
    (sub absCurve rampSq).eval x = absCurve.eval x - rampSq.eval x :=
  ⟨agreeOrder_lincomb absCurve rampSq absCurve_agreeOrder (rampSq_agreeOrder.mono (by norm_num)),
    eval_sub absCurve rampSq⟩

end PiecewisePoly

end Spline
