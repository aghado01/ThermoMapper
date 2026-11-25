import Enthymemata.Spline.Enumeration

/-!
# Zeros of splines counted with multiplicity (S53, with Schumaker's Theorem 4.53)

Schumaker, *Spline Functions: Basic Theory*, § 4.7, on the carrier `Spline.PiecewisePoly`, relative
to a space `InSpace m μ` (order `m`, multiplicity `μ b` at each break, `K = Σ μ b` over the breaks).
This is the supervising session's steer for S53: a flat span is counted as Definitions 4.45 to 4.47
count an interval zero, and Theorem 4.53's bound stands beside B1.6.

* `isolatedMult` (Definition 4.45): at a point where neither adjacent piece is zero, with `l` and
  `r` the orders of vanishing from the left and the right and `α = max(l, r)`, the multiplicity is
  `α + 1` if `α` is even and `s` changes sign, or `α` odd and it does not, and `α` otherwise. The
  sign of a piece `P = (X − t)^k·Q` near `t` is read from `Q(t)` (`cofactorAt`).
* `intervalMult`, `leftEndMult` (Definition 4.46): a maximal zero interval from a break `p` counts
  `m` plus the multiplicities of the knots strictly inside it, with the same parity rule for an
  interior interval; an end interval takes no parity correction.
* `zeroCount` (Definition 4.47): the sum. `isolatedMult_eq_zero_of_notMem` shows that summing the
  isolated part over `zeroSupport`, the breaks and the roots of the pieces, misses no zero.
* `Theorem453`: Schumaker's Theorem 4.53, `Z(s) ≤ m + K − 1` for `s ≠ 0` in the space, carried as a
  named premise, as S7e carries Theorem 4.61. Its proof goes through Rolle's theorem for continuous
  splines (Theorem 4.50) and the smoothing of `m`-tuple knots (Lemmas 4.51, 4.52). For simple knots
  it is proved in `Spline/Rolle.lean` (`theorem453_simple_of_rolle`, S82 and S83); the smoothing
  of `m`-tuple knots is not formalized. `zeroCount_ofPoly_X` checks one instance with equality.
* `derivCurve_zeroCount_le` (Theorem 4.53 at `D₊f`, through Theorem 4.49), and
  `cubic_critical_ncard_le`: a cubic with `k` simple knots has at most `k + 2` critical points
  inside its spans, counting each once; with multiplicity the bound is on `zeroCount`.
-/

open Set Filter Topology Polynomial

namespace Spline

namespace PiecewisePoly

variable (f : PiecewisePoly)

/-- The piece in force just to the left of `t`. -/
noncomputable def leftPiece (t : ℝ) : ℝ[X] := f.piece (f.leftStart t)

theorem leftPiece_eq_of_notMem {t : ℝ} (ht : t ∉ f.breaks) : f.leftPiece t = f.piece t :=
  (f.piece_eq_of_notMem ht (f.leftStart_lt t).le (f.leftStart_gap t)).symm

/-- With `P = (X − t)^k·Q` and `k` the order of vanishing, the value `Q(t) ≠ 0` for `P ≠ 0`, which
carries the sign of `P` just to the right of `t`. -/
noncomputable def cofactorAt (P : ℝ[X]) (t : ℝ) : ℝ :=
  (P /ₘ (X - C t) ^ P.rootMultiplicity t).eval t

/-- **Definition 4.45.** The multiplicity of an isolated zero, from the pieces `L` and `R` to the
left and the right of `t`; it is zero where `s` has no zero. -/
noncomputable def isolatedMult (L R : ℝ[X]) (t : ℝ) : ℕ :=
  if (Even (max (L.rootMultiplicity t) (R.rootMultiplicity t)) ∧
        (-1 : ℝ) ^ L.rootMultiplicity t * cofactorAt L t * cofactorAt R t < 0) ∨
      (¬ Even (max (L.rootMultiplicity t) (R.rootMultiplicity t)) ∧
        ¬ ((-1 : ℝ) ^ L.rootMultiplicity t * cofactorAt L t * cofactorAt R t < 0)) then
    max (L.rootMultiplicity t) (R.rootMultiplicity t) + 1
  else max (L.rootMultiplicity t) (R.rootMultiplicity t)

theorem le_isolatedMult (L R : ℝ[X]) (t : ℝ) :
    max (L.rootMultiplicity t) (R.rootMultiplicity t) ≤ isolatedMult L R t := by
  unfold isolatedMult; split_ifs <;> omega

open Classical in
/-- The points where an isolated zero can sit: the breaks and the roots of the nonzero pieces. -/
noncomputable def zeroSupport : Finset ℝ :=
  f.breaks ∪ (f.pieceValues.filter (· ≠ 0)).biUnion fun P => P.roots.toFinset

/-- Off `zeroSupport` there is no isolated zero, so summing over it misses none. -/
theorem isolatedMult_eq_zero_of_notMem {t : ℝ} (ht : t ∉ f.zeroSupport) (hR : f.piece t ≠ 0) :
    isolatedMult (f.leftPiece t) (f.piece t) t = 0 := by
  classical
  have htb : t ∉ f.breaks := fun h => ht (Finset.mem_union_left _ h)
  rw [f.leftPiece_eq_of_notMem htb]
  have hroot : ¬ (f.piece t).IsRoot t := fun h => ht (Finset.mem_union_right _
    (Finset.mem_biUnion.2 ⟨f.piece t, Finset.mem_filter.2 ⟨f.piece_mem_pieceValues t, hR⟩,
      Multiset.mem_toFinset.2 ((mem_roots hR).2 h)⟩))
  have h0 : (f.piece t).rootMultiplicity t = 0 := rootMultiplicity_eq_zero hroot
  have hc : cofactorAt (f.piece t) t ≠ 0 := by
    simpa [cofactorAt, h0] using hroot
  unfold isolatedMult
  rw [h0]
  simp [mul_self_nonneg]

open Classical in
/-- The isolated part of the count: Definition 4.45 summed over the support. -/
noncomputable def isolatedPart : ℕ :=
  ∑ t ∈ f.zeroSupport,
    if f.leftPiece t ≠ 0 ∧ f.piece t ≠ 0 then isolatedMult (f.leftPiece t) (f.piece t) t else 0

open Classical in
/-- **Definition 4.46.** The zero interval starting at the break `p`, where the piece to the left
is not zero and the piece at `p` is. It ends at the next break `q` whose piece is not zero, if any;
it counts `m` plus the multiplicities of the knots strictly inside, and an interior interval takes
the parity rule with the signs just left of `p` and just right of `q`. -/
noncomputable def intervalMult (m : ℕ) (μ : ℝ → ℕ) (p : ℝ) : ℕ :=
  if h : (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).Nonempty then
    if (Even (m + ∑ c ∈ f.breaks.filter
          (fun c => p < c ∧ c < (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h), μ c) ∧
        (-1 : ℝ) ^ (f.leftPiece p).rootMultiplicity p * cofactorAt (f.leftPiece p) p *
          cofactorAt (f.piece ((f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h))
            ((f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h) < 0) ∨
      (¬ Even (m + ∑ c ∈ f.breaks.filter
          (fun c => p < c ∧ c < (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h), μ c) ∧
        ¬ ((-1 : ℝ) ^ (f.leftPiece p).rootMultiplicity p * cofactorAt (f.leftPiece p) p *
          cofactorAt (f.piece ((f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h))
            ((f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h) < 0)) then
      m + ∑ c ∈ f.breaks.filter
        (fun c => p < c ∧ c < (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h), μ c + 1
    else m + ∑ c ∈ f.breaks.filter
        (fun c => p < c ∧ c < (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h), μ c
  else m + ∑ c ∈ f.breaks.filter (fun c => p < c), μ c

open Classical in
/-- **Definition 4.46**, the left-end interval: where `s` vanishes to the left of every break, the
interval `(−∞, q)` up to the first break `q` with a nonzero piece counts `m` plus the multiplicities
of the knots before `q`. -/
noncomputable def leftEndMult (m : ℕ) (μ : ℝ → ℕ) : ℕ :=
  if f.piece f.lowPoint = 0 then
    if h : (f.breaks.filter fun c => f.piece c ≠ 0).Nonempty then
      m + ∑ c ∈ f.breaks.filter (fun c => c < (f.breaks.filter fun c => f.piece c ≠ 0).min' h), μ c
    else 0
  else 0

open Classical in
/-- **Definition 4.47.** `Z(s)` relative to the space of order `m` with multiplicities `μ`. -/
noncomputable def zeroCount (m : ℕ) (μ : ℝ → ℕ) : ℕ :=
  f.isolatedPart + ∑ p ∈ f.breaks.filter (fun p => f.leftPiece p ≠ 0 ∧ f.piece p = 0),
    f.intervalMult m μ p + f.leftEndMult m μ

/-- **Theorem 4.53**, as a named premise: every nonzero spline of the space has at most
`m + K − 1` zeros, counted by Definition 4.47. -/
def Theorem453 (m : ℕ) (μ : ℝ → ℕ) : Prop :=
  ∀ g : PiecewisePoly, g.InSpace m μ → (∃ x, g.eval x ≠ 0) →
    g.zeroCount m μ ≤ m + (∑ b ∈ g.breaks, μ b) - 1

/-! ### The count bounds the isolated zeros -/

open Classical in
/-- The isolated zeros. -/
noncomputable def isolatedZeros : Finset ℝ :=
  f.zeroSupport.filter fun t => f.leftPiece t ≠ 0 ∧ f.piece t ≠ 0 ∧
    0 < isolatedMult (f.leftPiece t) (f.piece t) t

theorem card_isolatedZeros_le : f.isolatedZeros.card ≤ f.isolatedPart := by
  classical
  rw [isolatedZeros, Finset.card_eq_sum_ones, Finset.sum_filter, isolatedPart]
  refine Finset.sum_le_sum fun t _ => ?_
  split_ifs with h1 h2 h2
  · exact h1.2.2
  · exact absurd ⟨h1.1, h1.2.1⟩ h2
  · exact Nat.zero_le _
  · exact le_rfl

theorem isolatedPart_le_zeroCount (m : ℕ) (μ : ℝ → ℕ) : f.isolatedPart ≤ f.zeroCount m μ := by
  unfold zeroCount; omega

/-- A critical point inside a span that is not flat is an isolated zero of `D₊f`. -/
theorem mem_isolatedZeros_derivCurve {x : ℝ} (hx : x ∉ f.breaks)
    (hD : derivative (f.piece x) ≠ 0) (hroot : (derivative (f.piece x)).eval x = 0) :
    x ∈ f.derivCurve.isolatedZeros := by
  classical
  have hxb : x ∉ f.derivCurve.breaks := hx
  have hL := f.derivCurve.leftPiece_eq_of_notMem hxb
  have hP : f.derivCurve.piece x = derivative (f.piece x) := rfl
  refine Finset.mem_filter.2 ⟨Finset.mem_union_right _ (Finset.mem_biUnion.2
    ⟨derivative (f.piece x), Finset.mem_filter.2 ⟨hP ▸ f.derivCurve.piece_mem_pieceValues x, hD⟩,
      Multiset.mem_toFinset.2 ((mem_roots hD).2 hroot)⟩), by rw [hL, hP]; exact hD,
    by rw [hP]; exact hD, ?_⟩
  rw [hL, hP]
  have hpos : 0 < (derivative (f.piece x)).rootMultiplicity x := (rootMultiplicity_pos hD).2 hroot
  exact lt_of_lt_of_le (lt_of_lt_of_le hpos (le_max_left _ _)) (le_isolatedMult _ _ _)

/-! ### Theorem 4.53 at `D₊f` -/

/-- **Theorem 4.53 at `D₊f`.** With Theorem 4.49, `D₊f` lies in the space of order `m − 1` with
multiplicities `min(m − 1, mᵢ)`, so its zeros number at most `(m − 1) + K′ − 1`. -/
theorem derivCurve_zeroCount_le {m : ℕ} {μ : ℝ → ℕ}
    (h453 : Theorem453 (m - 1) fun b => min (m - 1) (μ b)) (hf : f.InSpace m μ) (hm : 2 ≤ m)
    (hD : ∃ x, f.derivCurve.eval x ≠ 0) :
    f.derivCurve.zeroCount (m - 1) (fun b => min (m - 1) (μ b)) ≤
      m - 1 + (∑ b ∈ f.breaks, min (m - 1) (μ b)) - 1 :=
  h453 _ (hf.derivCurve hm) hD

/-- **S53, the global bound.** A cubic with `k` simple knots has at most `k + 2` critical points
inside its spans that are not flat, given Theorem 4.53 at order 3. -/
theorem cubic_critical_ncard_le (h453 : Theorem453 3 fun _ => 1)
    (hf : f.InSpace 4 fun _ => 1) (hD : ∃ x, f.derivCurve.eval x ≠ 0) :
    {x | x ∉ f.breaks ∧ derivative (f.piece x) ≠ 0 ∧ (derivative (f.piece x)).eval x = 0}.ncard ≤
      f.breaks.card + 2 := by
  have hbound := f.derivCurve_zeroCount_le (m := 4) (μ := fun _ => 1) (by simpa using h453) hf
    (by norm_num) hD
  simp only [show min (4 - 1) 1 = 1 by norm_num, Finset.sum_const, smul_eq_mul, mul_one] at hbound
  calc {x | x ∉ f.breaks ∧ derivative (f.piece x) ≠ 0 ∧ (derivative (f.piece x)).eval x = 0}.ncard
      ≤ (f.derivCurve.isolatedZeros : Set ℝ).ncard :=
        Set.ncard_le_ncard (fun x hx => f.mem_isolatedZeros_derivCurve hx.1 hx.2.1 hx.2.2)
          (Finset.finite_toSet _)
    _ = f.derivCurve.isolatedZeros.card := Set.ncard_coe_finset _
    _ ≤ f.derivCurve.isolatedPart := f.derivCurve.card_isolatedZeros_le
    _ ≤ f.derivCurve.zeroCount 3 (fun _ => 1) :=
        f.derivCurve.isolatedPart_le_zeroCount 3 (fun _ => 1)
    _ ≤ f.breaks.card + 2 := by
        have : f.derivCurve.zeroCount (4 - 1) (fun _ => 1) =
            f.derivCurve.zeroCount 3 (fun _ => 1) := rfl
        omega

/-! ### Witnesses -/

/-- A polynomial as a curve with no breaks. -/
noncomputable def ofPoly (P : ℝ[X]) : PiecewisePoly := ⟨∅, fun _ => P, fun _ _ _ _ => rfl⟩

/-- The line `x`, a spline of order 2 with no knots, has the one simple zero at `0`. -/
theorem zeroCount_ofPoly_X : (ofPoly X).zeroCount 2 (fun _ => 1) = 1 := by
  classical
  have hsupp : (ofPoly X).zeroSupport = {0} := by
    ext t
    simp [zeroSupport, ofPoly, pieceValues, lowPoint]
  have hleft : ∀ t, (ofPoly X).leftPiece t = X := fun _ => rfl
  have hmult : isolatedMult X X 0 = 1 := by
    have hr : X.rootMultiplicity (0 : ℝ) = 1 := by
      simpa using (rootMultiplicity_X_sub_C_self (x := (0 : ℝ)))
    have hXX : (X : ℝ[X]) /ₘ X = 1 := by
      simpa using mul_divByMonic_cancel_left (1 : ℝ[X]) monic_X
    have hc : cofactorAt X 0 = 1 := by
      rw [cofactorAt, hr, pow_one, map_zero, sub_zero, hXX, eval_one]
    unfold isolatedMult
    rw [hr, hc]
    norm_num
  have hp : ∀ t, (ofPoly X).piece t = X := fun _ => rfl
  unfold zeroCount isolatedPart leftEndMult
  rw [hsupp]
  simp [hleft, hp, hmult, X_ne_zero]

/-- The premise's instance at the line holds, with equality: `Z = 1 = m + K − 1`. -/
example : (ofPoly X).InSpace 2 (fun _ => 1) ∧
    (ofPoly X).zeroCount 2 (fun _ => 1) ≤ 2 + (∑ _ ∈ (ofPoly X).breaks, 1) - 1 := by
  refine ⟨⟨fun _ => by simp [ofPoly], fun _ hb => by simp [ofPoly] at hb,
    fun _ _ _ _ _ _ => rfl⟩, ?_⟩
  rw [zeroCount_ofPoly_X]
  simp [ofPoly]

/-! ### Theorem 4.53's bound on curves with an interval zero -/

theorem cofactorAt_of_rootMultiplicity_zero {P : ℝ[X]} {t : ℝ} (h : P.rootMultiplicity t = 0) :
    cofactorAt P t = P.eval t := by
  unfold cofactorAt
  rw [h, pow_zero, divByMonic_one]

/-- A point where the piece in force on both sides does not vanish is no isolated zero. -/
theorem isolatedMult_self {P : ℝ[X]} {t : ℝ} (h : P.rootMultiplicity t = 0) :
    isolatedMult P P t = 0 := by
  unfold isolatedMult
  rw [h, max_self, if_neg]
  rintro (⟨-, hlt⟩ | ⟨hne, -⟩)
  · rw [pow_zero, one_mul] at hlt
    exact absurd hlt (not_lt.2 (mul_self_nonneg _))
  · exact hne ⟨0, rfl⟩

/-- The plus function `x₊^(m−1)`: zero left of `0`, `x^(m−1)` from `0`, one simple knot. -/
noncomputable def plusCurve (m : ℕ) : PiecewisePoly where
  breaks := {0}
  piece x := if x < 0 then 0 else X ^ (m - 1)
  piece_eq x y hxy h := by
    rcases h 0 (Finset.mem_singleton_self 0) with h0 | h0
    · simp [not_lt.2 h0, not_lt.2 (h0.trans hxy)]
    · simp [h0, lt_of_le_of_lt hxy h0]

theorem plusCurve_piece_neg {m : ℕ} {x : ℝ} (hx : x < 0) : (plusCurve m).piece x = 0 := by
  simp [plusCurve, hx]

theorem plusCurve_piece_nonneg {m : ℕ} {x : ℝ} (hx : 0 ≤ x) :
    (plusCurve m).piece x = X ^ (m - 1) := by
  simp [plusCurve, not_lt.2 hx]

theorem plusCurve_leftPiece_zero (m : ℕ) : (plusCurve m).leftPiece 0 = 0 :=
  plusCurve_piece_neg ((plusCurve m).leftStart_lt 0)

/-- The plus function lies in the space of order `m` with one simple knot. -/
theorem plusCurve_inSpace {m : ℕ} (hm : 1 ≤ m) : (plusCurve m).InSpace m fun _ => 1 := by
  refine ⟨fun x => ?_, fun b _ => ⟨le_rfl, hm⟩, fun x b hxb hgap j hj => ?_⟩
  · rcases lt_or_ge x 0 with hx | hx
    · rw [plusCurve_piece_neg hx]; simp; omega
    · rw [plusCurve_piece_nonneg hx, natDegree_X_pow]; omega
  have hj' : j + 1 < m := hj
  · rcases hgap 0 (Finset.mem_singleton_self 0) with h0 | h0
    · rw [plusCurve_piece_nonneg h0, plusCurve_piece_nonneg (h0.trans hxb.le)]
    · rw [plusCurve_piece_neg (hxb.trans_le h0)]
      rcases eq_or_lt_of_le h0 with hb | hb
      · rw [hb, plusCurve_piece_nonneg le_rfl, Polynomial.iterate_derivative_X_pow_eq_smul]
        simp only [Function.iterate_fixed derivative_zero, eval_zero, eval_smul, eval_pow,
          eval_X, smul_eq_mul]
        rw [zero_pow (by omega), mul_zero]
      · rw [plusCurve_piece_neg hb]

/-- **Theorem 4.53's bound, with equality, on the plus function.** Its zero interval `(−∞, 0)`
is an end interval and counts `m`, which is `m + K − 1` with one simple knot. -/
theorem plusCurve_zeroCount (m : ℕ) :
    (plusCurve m).zeroCount m (fun _ => 1) =
      m + (∑ b ∈ (plusCurve m).breaks, (fun _ => 1) b) - 1 := by
  classical
  have hX : (X ^ (m - 1) : ℝ[X]) ≠ 0 := pow_ne_zero _ X_ne_zero
  have hiso : (plusCurve m).isolatedPart = 0 := by
    unfold isolatedPart
    refine Finset.sum_eq_zero fun t _ => ?_
    rw [ite_eq_right_iff]
    rintro ⟨hL, hR⟩
    rcases lt_trichotomy t 0 with ht | rfl | ht
    · exact absurd (plusCurve_piece_neg ht) hR
    · exact absurd (plusCurve_leftPiece_zero m) hL
    · have hnot : t ∉ (plusCurve m).breaks := by
        simp only [plusCurve, Finset.mem_singleton]; exact ht.ne'
      rw [(plusCurve m).leftPiece_eq_of_notMem hnot, plusCurve_piece_nonneg ht.le]
      exact isolatedMult_self (rootMultiplicity_eq_zero (by simp [ht.ne']))
  have hint : ((plusCurve m).breaks.filter
      fun p => (plusCurve m).leftPiece p ≠ 0 ∧ (plusCurve m).piece p = 0) = ∅ := by
    ext p
    simp only [plusCurve, Finset.mem_filter, Finset.mem_singleton, Finset.notMem_empty,
      iff_false, not_and]
    rintro rfl hL
    exact absurd (plusCurve_leftPiece_zero m) hL
  have hlow : (plusCurve m).lowPoint = -1 := by
    unfold lowPoint
    rw [dif_pos ⟨0, Finset.mem_singleton_self 0⟩]
    simp [plusCurve]
  have hne : ((plusCurve m).breaks.filter fun c => (plusCurve m).piece c ≠ 0).Nonempty :=
    ⟨0, Finset.mem_filter.2 ⟨Finset.mem_singleton_self 0, by
      rw [plusCurve_piece_nonneg le_rfl]; exact hX⟩⟩
  have hmin : ((plusCurve m).breaks.filter fun c => (plusCurve m).piece c ≠ 0).min' hne = 0 := by
    have hsub : ((plusCurve m).breaks.filter fun c => (plusCurve m).piece c ≠ 0) ⊆ {0} :=
      Finset.filter_subset _ _
    have := ((plusCurve m).breaks.filter fun c => (plusCurve m).piece c ≠ 0).min'_mem hne
    exact Finset.mem_singleton.1 (hsub this)
  have hend : (plusCurve m).leftEndMult m (fun _ => 1) = m := by
    unfold leftEndMult
    rw [if_pos (by rw [hlow]; exact plusCurve_piece_neg (by norm_num)), dif_pos hne, hmin]
    have : ((plusCurve m).breaks.filter fun c => c < 0) = ∅ := by
      ext c
      simp only [plusCurve, Finset.mem_filter, Finset.mem_singleton, Finset.notMem_empty,
        iff_false, not_and]
      rintro rfl
      norm_num
    rw [this, Finset.sum_empty, add_zero]
  unfold zeroCount
  rw [hiso, hint, Finset.sum_empty, hend]
  simp [plusCurve]

/-- `1`, then `0` on `[0, 1)`, then `1`: a piecewise constant with an interior zero interval. -/
noncomputable def gapCurve : PiecewisePoly where
  breaks := {0, 1}
  piece x := if x < 0 then C 1 else if x < 1 then 0 else C 1
  piece_eq x y hxy h := by
    have key : ∀ τ ∈ ({0, 1} : Finset ℝ), (x < τ ↔ y < τ) := fun τ hτ => by
      rcases h τ hτ with h' | h'
      · exact ⟨fun hx => absurd h' (not_le.2 hx), fun hy => absurd (h'.trans hxy) (not_le.2 hy)⟩
      · exact ⟨fun _ => h', fun _ => lt_of_le_of_lt hxy h'⟩
    simp only [key 0 (by simp), key 1 (by simp)]

/-- The piecewise constant lies in the space of order 1 with two simple knots. -/
theorem gapCurve_inSpace : gapCurve.InSpace 1 fun _ => 1 := by
  refine ⟨fun x => ?_, fun b _ => ⟨le_rfl, le_rfl⟩,
    fun x b _ _ j hj => absurd (show j + 1 < 1 from hj) (by omega)⟩
  simp only [gapCurve]
  split_ifs <;> simp

/-- **Theorem 4.53's bound, with equality, on an interior zero interval.** `[0, 1)` lies between
two pieces of one sign, so it counts `m + 1 = 2`, which is `m + K − 1` with two simple knots. -/
theorem gapCurve_zeroCount :
    gapCurve.zeroCount 1 (fun _ => 1) = 1 + (∑ b ∈ gapCurve.breaks, (fun _ => 1) b) - 1 := by
  classical
  have hp : ∀ x, x < 0 ∨ 1 ≤ x → gapCurve.piece x = C 1 := fun x hx => by
    rcases hx with hx | hx
    · simp [gapCurve, hx]
    · simp [gapCurve, not_lt.2 hx, not_lt.2 (zero_le_one.trans hx)]
  have hz : ∀ x, 0 ≤ x → x < 1 → gapCurve.piece x = 0 := fun x h0 h1 => by
    simp [gapCurve, not_lt.2 h0, h1]
  have hL0 : gapCurve.leftPiece 0 = C 1 := hp _ (Or.inl (gapCurve.leftStart_lt 0))
  have hL1 : gapCurve.leftPiece 1 = 0 := by
    have h1 := gapCurve.leftStart_lt 1
    have h0 : 0 ≤ gapCurve.leftStart 1 := by
      rcases gapCurve.leftStart_gap 1 0 (by simp [gapCurve]) with h | h
      · exact h
      · norm_num at h
    exact hz _ h0 h1
  have hC : (C 1 : ℝ[X]).rootMultiplicity 0 = 0 := rootMultiplicity_eq_zero (by simp)
  have hiso : gapCurve.isolatedPart = 0 := by
    unfold isolatedPart
    refine Finset.sum_eq_zero fun t _ => ?_
    rw [ite_eq_right_iff]
    rintro ⟨hL, hR⟩
    by_cases ht : t ∈ gapCurve.breaks
    · simp only [gapCurve, Finset.mem_insert, Finset.mem_singleton] at ht
      rcases ht with rfl | rfl
      · exact absurd (hz 0 le_rfl one_pos) hR
      · exact absurd hL1 hL
    · rw [gapCurve.leftPiece_eq_of_notMem ht]
      have hR' : gapCurve.piece t = C 1 := by
        by_contra hne
        exact hR (hz t (by by_contra h; exact hne (hp t (Or.inl (not_le.1 h))))
          (by by_contra h; exact hne (hp t (Or.inr (not_lt.1 h)))))
      rw [hR']
      exact isolatedMult_self (rootMultiplicity_eq_zero (by simp))
  have hint : (gapCurve.breaks.filter fun p => gapCurve.leftPiece p ≠ 0 ∧ gapCurve.piece p = 0) =
      {0} := by
    have hb : gapCurve.breaks = {0, 1} := rfl
    ext p
    simp only [hb, Finset.mem_filter, Finset.mem_insert, Finset.mem_singleton]
    constructor
    · rintro ⟨hp, hL, -⟩
      rcases hp with rfl | rfl
      · rfl
      · exact absurd hL1 hL
    · rintro rfl
      exact ⟨Or.inl rfl, by rw [hL0]; simp, hz 0 le_rfl one_pos⟩
  have hne : (gapCurve.breaks.filter fun c => 0 < c ∧ gapCurve.piece c ≠ 0).Nonempty :=
    ⟨1, Finset.mem_filter.2 ⟨by simp [gapCurve], one_pos, by rw [hp 1 (Or.inr le_rfl)]; simp⟩⟩
  have hmin : (gapCurve.breaks.filter fun c => 0 < c ∧ gapCurve.piece c ≠ 0).min' hne = 1 := by
    have hsub : (gapCurve.breaks.filter fun c => 0 < c ∧ gapCurve.piece c ≠ 0) ⊆ {1} := by
      intro c hc
      simp only [gapCurve, Finset.mem_filter, Finset.mem_insert, Finset.mem_singleton] at hc
      rcases hc with ⟨rfl | rfl, h, -⟩
      · exact absurd h (lt_irrefl 0)
      · exact Finset.mem_singleton_self 1
    exact Finset.mem_singleton.1 (hsub (Finset.min'_mem _ hne))
  have hinside : (gapCurve.breaks.filter fun c => 0 < c ∧ c < 1) = ∅ := by
    ext c
    simp only [gapCurve, Finset.mem_filter, Finset.mem_insert, Finset.mem_singleton,
      Finset.notMem_empty, iff_false, not_and]
    rintro (rfl | rfl) h <;> simp at h ⊢
  have hcof0 : cofactorAt (gapCurve.leftPiece 0) 0 = 1 := by
    rw [hL0, cofactorAt_of_rootMultiplicity_zero hC]; simp
  have hcof1 : cofactorAt (gapCurve.piece 1) 1 = 1 := by
    rw [hp 1 (Or.inr le_rfl), cofactorAt_of_rootMultiplicity_zero
      (rootMultiplicity_eq_zero (by simp))]
    simp
  have hival : gapCurve.intervalMult 1 (fun _ => 1) 0 = 2 := by
    unfold intervalMult
    rw [dif_pos hne, hmin, hinside, Finset.sum_empty, hcof0, hcof1, hL0, hC]
    norm_num
  have hend : gapCurve.leftEndMult 1 (fun _ => 1) = 0 := by
    unfold leftEndMult
    rw [if_neg]
    rw [hp _ (Or.inl (by
      unfold lowPoint
      rw [dif_pos ⟨0, by simp [gapCurve]⟩]
      have : gapCurve.breaks.min' ⟨0, by simp [gapCurve]⟩ ≤ 0 :=
        Finset.min'_le _ 0 (by simp [gapCurve])
      linarith))]
    simp
  unfold zeroCount
  rw [hiso, hint, Finset.sum_singleton, hival, hend]
  simp [gapCurve]

end PiecewisePoly

end Spline
