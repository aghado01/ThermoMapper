import Enthymemata.Spline.ZeroCountMultiple

/-!
# Lemma 4.51: splitting an `m`-tuple knot (S125a to c)

Statement S125 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, after Schumaker,
Lemma 4.51, in its corrected reading. Near a break `ξ` a curve is `p_L + Σ_{i<m} cᵢ·(x − ξ)₊ⁱ/i!`,
`cᵢ` the jump of the `i`-th derivative. Replacing the piece on `[ξ − δ, ξ)` by
`p_L + c₀·((x − ξ + δ)/δ)^{m−1}` gives a curve with a simple knot at `ξ − δ` and an `(m − 1)`-tuple
knot at `ξ`, equal to the old one off `(ξ − δ, ξ)`, and between `p_L` and `p_R` on `[ξ − δ, ξ]` for
`δ` below an explicit threshold. On `[ξ, ∞)` the corrected formula is `p_R` itself; the source's
first term lacks the factor `(m − 1)!`, which breaks (4.123) in the constant term from order 3.

* `knot_expansion` (S125a).
* `valueJump`, `splitPiece`, `splitCurve`, `splitMult`, `splitCurve_eval_eq`,
  `splitCurve_inSpace`, `splitCurve_sum_mult` (S125b).
* `splitPiece_between` (S125c).
* `split_witness`: order 3, one triple knot at `0`, `p_L = 0` and `p_R = 1 + x + x²`: the corrected
  piece is `((x + δ)/δ)²`, which takes `p_R`'s value `1` at `0`, while the source's form gives `½`.
  `jumpCurve`, `split_inSpace_witness`: that curve in the space, and its split in the split space.

Lemma 4.52's count (S125d) is left; the stage report says what it lacks.
-/

open Finset Polynomial

namespace Spline.PiecewisePoly

/-! ### S125a: the expansion at a knot -/

/-- **S125a.** If `p_R − p_L` has degree below `m`, then
`p_R(x) − p_L(x) = Σ_{i<m} cᵢ·(x − ξ)ⁱ/i!`, `cᵢ = p_R⁽ⁱ⁾(ξ) − p_L⁽ⁱ⁾(ξ)`. -/
theorem knot_expansion (pL pR : ℝ[X]) (ξ : ℝ) {m : ℕ} (hdeg : (pR - pL).natDegree < m) (x : ℝ) :
    pR.eval x - pL.eval x = ∑ i ∈ range m,
      ((derivative^[i] pR).eval ξ - (derivative^[i] pL).eval ξ) * (x - ξ) ^ i / i.factorial := by
  have hT : (pR - pL).eval x = (taylor ξ (pR - pL)).eval (x - ξ) := by
    rw [taylor_eval, sub_add_cancel]
  rw [← Polynomial.eval_sub, hT, eval_eq_sum_range' (by rwa [natDegree_taylor])]
  refine sum_congr rfl fun i _ => ?_
  have hf : (i.factorial : ℝ) ≠ 0 := by exact_mod_cast i.factorial_ne_zero
  have hh : (derivative^[i] (pR - pL)).eval ξ = i.factorial * (hasseDeriv i (pR - pL)).eval ξ := by
    rw [← congrFun (factorial_smul_hasseDeriv (R := ℝ) (k := i)) (pR - pL), LinearMap.smul_apply,
      Polynomial.eval_smul, nsmul_eq_mul]
  rw [taylor_coeff, ← Polynomial.eval_sub, ← iterate_derivative_sub, hh]
  field_simp

/-! ### S125b: the split curve -/

variable (g : PiecewisePoly)

/-- The jump of the value at `ξ`: the piece at `ξ` less the piece to its left, at `ξ`. -/
noncomputable def valueJump (ξ : ℝ) : ℝ := (g.piece ξ).eval ξ - (g.leftPiece ξ).eval ξ

/-- **Lemma 4.51's piece** on `[ξ − δ, ξ)`: `p_L + c₀·((x − ξ + δ)/δ)^{m−1}`. -/
noncomputable def splitPiece (m : ℕ) (ξ δ : ℝ) : ℝ[X] :=
  g.leftPiece ξ + C (g.valueJump ξ) * (C δ⁻¹ * (X - C (ξ - δ))) ^ (m - 1)

/-- **Lemma 4.51's curve**: `g` with its piece on `[ξ − δ, ξ)` replaced by `splitPiece`, with
breaks at `ξ − δ` and `ξ` added. -/
noncomputable def splitCurve (m : ℕ) (ξ δ : ℝ) : PiecewisePoly where
  breaks := insert (ξ - δ) (insert ξ g.breaks)
  piece x := if ξ - δ ≤ x ∧ x < ξ then g.splitPiece m ξ δ else g.piece x
  piece_eq x y hxy h := by
    have hξ := h ξ (mem_insert_of_mem (mem_insert_self _ _))
    have hδ := h (ξ - δ) (mem_insert_self _ _)
    by_cases hx : ξ - δ ≤ x ∧ x < ξ <;> by_cases hy : ξ - δ ≤ y ∧ y < ξ
    · rw [if_pos hx, if_pos hy]
    · exfalso
      have : ξ ≤ y := by
        by_contra h'
        exact hy ⟨hx.1.trans hxy, lt_of_not_ge h'⟩
      rcases hξ with h1 | h1
      · exact absurd hx.2 (not_lt.2 h1)
      · exact absurd this (not_le.2 h1)
    · exfalso
      have hx' : x < ξ - δ := by
        by_contra h'
        exact hx ⟨le_of_not_gt h', lt_of_le_of_lt hxy hy.2⟩
      rcases hδ with h1 | h1
      · exact absurd h1 (not_le.2 hx')
      · exact absurd hy.1 (not_le.2 h1)
    · rw [if_neg hx, if_neg hy]
      exact g.piece_eq x y hxy fun b hb => h b (mem_insert_of_mem (mem_insert_of_mem hb))

/-- The multiplicities after the split: `1` at `ξ − δ`, `m − 1` at `ξ`, and `μ` elsewhere. -/
noncomputable def splitMult (μ : ℝ → ℕ) (m : ℕ) (ξ δ : ℝ) (x : ℝ) : ℕ :=
  if x = ξ - δ then 1 else if x = ξ then m - 1 else μ x

variable {g}

/-- With no break of `g` in `[ξ − δ, ξ)`, the piece of `g` there is the piece left of `ξ`. -/
theorem piece_eq_leftPiece {ξ δ : ℝ} (hgap : ∀ b ∈ g.breaks, b < ξ → b < ξ - δ) {x : ℝ}
    (hx : ξ - δ ≤ x) (hxξ : x < ξ) : g.piece x = g.leftPiece ξ := by
  have hls := g.leftStart_gap ξ
  rcases le_total (g.leftStart ξ) x with h | h
  · exact g.piece_eq _ _ h fun b hb => (hls b hb).imp id fun h' => lt_of_lt_of_le hxξ h'
  · refine (g.piece_eq _ _ h fun b hb => ?_).symm
    by_cases hbξ : b < ξ
    · exact Or.inl ((hgap b hb hbξ).le.trans hx)
    · exact Or.inr ((g.leftStart_lt ξ).trans_le (not_lt.1 hbξ))

/-- **S125b, (4.123).** For `m ≥ 2` and no break of `g` in `[ξ − δ, ξ)`, the split curve equals `g`
off `(ξ − δ, ξ)`. -/
theorem splitCurve_eval_eq {m : ℕ} (hm : 2 ≤ m) {ξ δ : ℝ}
    (hgap : ∀ b ∈ g.breaks, b < ξ → b < ξ - δ) (hδ : 0 < δ) {x : ℝ}
    (hx : x ∉ Set.Ioo (ξ - δ) ξ) : (g.splitCurve m ξ δ).eval x = g.eval x := by
  change (if ξ - δ ≤ x ∧ x < ξ then g.splitPiece m ξ δ else g.piece x).eval x = g.eval x
  split_ifs with hw
  · have hxe : x = ξ - δ := by
      by_contra hne
      exact hx ⟨lt_of_le_of_ne hw.1 (Ne.symm hne), hw.2⟩
    subst hxe
    rw [eval, piece_eq_leftPiece hgap le_rfl (by linarith)]
    simp only [splitPiece, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
      Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C, sub_self, mul_zero,
      zero_pow (show m - 1 ≠ 0 by omega), add_zero]
  · rfl

/-- The `j`-th derivative of `c·(a·(X − b))ᵏ` vanishes at `b` for `j < k`. -/
theorem iterate_derivative_power_eval {c a b : ℝ} {k j : ℕ} (hj : j < k) :
    (derivative^[j] (C c * (C a * (X - C b)) ^ k)).eval b = 0 := by
  rw [mul_pow, ← C_pow, ← mul_assoc, ← C_mul, iterate_derivative_C_mul,
    iterate_derivative_X_sub_pow, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_smul,
    Polynomial.eval_pow, Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C, sub_self,
    zero_pow (by omega), smul_zero, mul_zero]

theorem iterate_derivative_add' (p q : ℝ[X]) (j : ℕ) :
    derivative^[j] (p + q) = derivative^[j] p + derivative^[j] q := by
  induction j generalizing p q with
  | zero => rfl
  | succ j ih => simp only [Function.iterate_succ_apply, derivative_add, ih]

/-- **S125b, the space.** If `g` lies in the space of order `m ≥ 2` with multiplicities `μ`, `ξ` is
a break with `μ ξ = m`, and `g` has no break in `[ξ − δ, ξ)`, then the split curve lies in the
space with multiplicity `1` at `ξ − δ`, `m − 1` at `ξ`, and `μ` elsewhere. -/
theorem splitCurve_inSpace {m : ℕ} (hm : 2 ≤ m) {μ : ℝ → ℕ} (hg : g.InSpace m μ) {ξ δ : ℝ}
    (hξ : ξ ∈ g.breaks) (hgap : ∀ b ∈ g.breaks, b < ξ → b < ξ - δ) (hδ : 0 < δ) :
    (g.splitCurve m ξ δ).InSpace m (splitMult μ m ξ δ) := by
  obtain ⟨hdeg, hmult, hagree⟩ := hg
  have hξδ : ξ - δ ≠ ξ := by linarith
  have hpieceS : ∀ x, ξ - δ ≤ x ∧ x < ξ → (g.splitCurve m ξ δ).piece x = g.splitPiece m ξ δ :=
    fun x hx => if_pos hx
  have hpieceG : ∀ x, ¬ (ξ - δ ≤ x ∧ x < ξ) → (g.splitCurve m ξ δ).piece x = g.piece x :=
    fun x hx => if_neg hx
  have hL : (g.leftPiece ξ).natDegree < m := hdeg _
  refine ⟨fun x => ?_, fun b hb => ?_, ?_⟩
  · by_cases hx : ξ - δ ≤ x ∧ x < ξ
    · rw [hpieceS x hx, splitPiece]
      refine lt_of_le_of_lt (natDegree_add_le _ _) (max_lt hL ?_)
      refine lt_of_le_of_lt (natDegree_C_mul_le _ _) (lt_of_le_of_lt (natDegree_pow_le) ?_)
      have h1 : (C δ⁻¹ * (X - C (ξ - δ))).natDegree ≤ 1 :=
        (natDegree_C_mul_le _ _).trans (natDegree_X_sub_C_le _)
      calc (m - 1) * (C δ⁻¹ * (X - C (ξ - δ))).natDegree ≤ (m - 1) * 1 :=
            Nat.mul_le_mul_left _ h1
        _ < m := by omega
    · rw [hpieceG x hx]; exact hdeg x
  · unfold splitMult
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
    by_cases hbδ : b = ξ - δ
    · -- the new simple knot: `p_L` on the left, the split piece at `b`
      subst hbδ
      have hj' : j < m - 1 := by unfold splitMult at hj; rw [if_pos rfl] at hj; omega
      have hxw : ¬ (ξ - δ ≤ x ∧ x < ξ) := fun h => (not_le.2 hxb) h.1
      rw [hpieceG x hxw, hpieceS (ξ - δ) ⟨le_rfl, by linarith⟩]
      have hnot : ξ - δ ∉ g.breaks := fun h => lt_irrefl _ (hgap _ h (by linarith))
      have hpx : g.piece x = g.leftPiece ξ := by
        rw [← piece_eq_leftPiece hgap le_rfl (by linarith)]
        exact (g.piece_eq_of_notMem hnot hxb.le hgapG).symm
      rw [hpx, splitPiece, iterate_derivative_add', Polynomial.eval_add,
        iterate_derivative_power_eval hj', add_zero]
    by_cases hbξ : b = ξ
    · -- the reduced knot: only the value, where the split piece meets `p_R`
      rw [hbξ] at hxb hgapxb hj ⊢
      have hj0 : j = 0 := by
        unfold splitMult at hj; rw [if_neg (Ne.symm hξδ), if_pos rfl] at hj; omega
      rw [hj0]
      have hxw : ξ - δ ≤ x ∧ x < ξ := by
        refine ⟨?_, hxb⟩
        rcases hgapxb (ξ - δ) (mem_insert_self _ _) with h1 | h1
        · exact h1
        · linarith
      rw [hpieceS x hxw, hpieceG ξ fun h => lt_irrefl _ h.2]
      simp only [Function.iterate_zero, id, splitPiece, Polynomial.eval_add, Polynomial.eval_mul,
        Polynomial.eval_pow, Polynomial.eval_C, Polynomial.eval_sub, Polynomial.eval_X, valueJump]
      rw [show δ⁻¹ * (ξ - (ξ - δ)) = 1 by rw [sub_sub_cancel, inv_mul_cancel₀ hδ.ne'], one_pow,
        mul_one]
      ring
    · -- elsewhere the multiplicity is `μ b`
      have hjμ : j + μ b < m := by unfold splitMult at hj; rwa [if_neg hbδ, if_neg hbξ] at hj
      by_cases hbw : ξ - δ < b ∧ b < ξ
      · -- inside the window both sides carry the split piece
        have hxw : ξ - δ ≤ x ∧ x < ξ := by
          refine ⟨?_, hxb.trans hbw.2⟩
          rcases hgapxb (ξ - δ) (mem_insert_self _ _) with h1 | h1
          · exact h1
          · linarith
        rw [hpieceS x hxw, hpieceS b ⟨hbw.1.le, hbw.2⟩]
      · have hbw' : ¬ (ξ - δ ≤ b ∧ b < ξ) := fun h =>
          hbw ⟨lt_of_le_of_ne h.1 (Ne.symm hbδ), h.2⟩
        have hxw : ¬ (ξ - δ ≤ x ∧ x < ξ) := by
          rintro ⟨h1, h2⟩
          have hbξ' : ξ ≤ b := by
            by_contra h'
            exact hbw' ⟨h1.trans hxb.le, lt_of_not_ge h'⟩
          rcases hgapxb ξ (mem_insert_of_mem (mem_insert_self _ _)) with h3 | h3
          · linarith
          · exact hbξ (le_antisymm (h3.trans' le_rfl |> fun h => by linarith) hbξ')
        rw [hpieceG x hxw, hpieceG b hbw']
        exact hagree x b hxb hgapG j hjμ

/-- **S125b, the total multiplicity.** With `ξ` a break of multiplicity `m` and `ξ − δ` not a break,
the split keeps `Σ μ`. -/
theorem splitCurve_sum_mult {m : ℕ} (hm : 2 ≤ m) {μ : ℝ → ℕ} {ξ δ : ℝ} (hξ : ξ ∈ g.breaks)
    (hμξ : μ ξ = m) (hξδ : ξ - δ ∉ g.breaks) (hδ : 0 < δ) :
    ∑ b ∈ (g.splitCurve m ξ δ).breaks, splitMult μ m ξ δ b = ∑ b ∈ g.breaks, μ b := by
  have hne : ξ - δ ≠ ξ := by linarith
  change ∑ b ∈ insert (ξ - δ) (insert ξ g.breaks), splitMult μ m ξ δ b = _
  rw [insert_eq_of_mem hξ, sum_insert hξδ, ← add_sum_erase _ _ hξ, ← add_sum_erase _ _ hξ]
  have hrest : ∑ b ∈ g.breaks.erase ξ, splitMult μ m ξ δ b = ∑ b ∈ g.breaks.erase ξ, μ b :=
    sum_congr rfl fun b hb => by
      unfold splitMult
      rw [if_neg (fun (h : b = ξ - δ) => hξδ (h ▸ (mem_erase.1 hb).2)), if_neg (mem_erase.1 hb).1]
  rw [hrest]
  unfold splitMult
  rw [if_pos rfl, if_neg (Ne.symm hne), if_pos rfl, hμξ]
  omega

/-! ### S125c: the sandwich -/

/-- **S125c, (4.124) with an explicit threshold.** Let `p_R − p_L` have degree below `m ≥ 2`, `cᵢ`
the jumps of the derivatives at `ξ`, `0 < δ ≤ 1` and `δ·Σ_{1≤i<m} |cᵢ|/i! ≤ |c₀|`. On
`[ξ − δ, ξ]`, `p_L + c₀·((x − ξ + δ)/δ)^{m−1}` lies between `p_L` and `p_R`. -/
theorem splitPiece_between (pL pR : ℝ[X]) {m : ℕ} (hm : 2 ≤ m) (hdeg : (pR - pL).natDegree < m)
    {ξ δ : ℝ} (hδ : 0 < δ) (hδ1 : δ ≤ 1)
    (hthr : δ * ∑ i ∈ Finset.Ico 1 m,
        |(derivative^[i] pR).eval ξ - (derivative^[i] pL).eval ξ| / i.factorial ≤
      |pR.eval ξ - pL.eval ξ|)
    {x : ℝ} (hx : x ∈ Set.Icc (ξ - δ) ξ) :
    min (pL.eval x) (pR.eval x) ≤
        pL.eval x + (pR.eval ξ - pL.eval ξ) * (δ⁻¹ * (x - (ξ - δ))) ^ (m - 1) ∧
      pL.eval x + (pR.eval ξ - pL.eval ξ) * (δ⁻¹ * (x - (ξ - δ))) ^ (m - 1) ≤
        max (pL.eval x) (pR.eval x) := by
  set c₀ := pR.eval ξ - pL.eval ξ
  set u := ξ - x
  have hu0 : 0 ≤ u := by simp only [u]; linarith [hx.2]
  have huδ : u ≤ δ := by simp only [u]; linarith [hx.1]
  set θ := (δ⁻¹ * (x - (ξ - δ))) ^ (m - 1)
  have hbase : δ⁻¹ * (x - (ξ - δ)) = 1 - u / δ := by simp only [u]; field_simp; ring
  have hb0 : 0 ≤ 1 - u / δ := by rw [sub_nonneg, div_le_one hδ]; exact huδ
  have hb1 : 1 - u / δ ≤ 1 := by have := div_nonneg hu0 hδ.le; linarith
  have hθ0 : 0 ≤ θ := by simp only [θ]; rw [hbase]; exact pow_nonneg hb0 _
  have hθ1 : θ ≤ 1 - u / δ := by
    simp only [θ]; rw [hbase]; exact pow_le_of_le_one hb0 hb1 (by omega)
  -- the higher jumps contribute at most `u·|c₀|/δ`
  have hexp := knot_expansion pL pR ξ hdeg x
  rw [show range m = insert 0 (Finset.Ico 1 m) by
      ext i; simp only [mem_range, mem_insert, Finset.mem_Ico]; omega,
    sum_insert (by simp), pow_zero, Nat.factorial_zero, Nat.cast_one, div_one, mul_one,
    Function.iterate_zero, id, id] at hexp
  set e := ∑ i ∈ Finset.Ico 1 m,
    ((derivative^[i] pR).eval ξ - (derivative^[i] pL).eval ξ) * (x - ξ) ^ i / i.factorial
  have he : |e| ≤ u * (|c₀| / δ) := by
    have h1 : |e| ≤ ∑ i ∈ Finset.Ico 1 m,
        |(derivative^[i] pR).eval ξ - (derivative^[i] pL).eval ξ| / i.factorial * u := by
      refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun i hi => ?_)
      have hi1 : 1 ≤ i := (Finset.mem_Ico.1 hi).1
      have hf : (0 : ℝ) < i.factorial := by exact_mod_cast i.factorial_pos
      rw [abs_div, abs_mul, abs_pow, abs_of_pos hf, show |x - ξ| = u by
        simp only [u]; rw [abs_sub_comm, abs_of_nonneg hu0]]
      have hpow : u ^ i ≤ u := pow_le_of_le_one hu0 (huδ.trans hδ1) (by omega)
      rw [div_mul_eq_mul_div, div_le_div_iff_of_pos_right hf]
      exact mul_le_mul_of_nonneg_left hpow (abs_nonneg _)
    have h2 : ∑ i ∈ Finset.Ico 1 m,
        |(derivative^[i] pR).eval ξ - (derivative^[i] pL).eval ξ| / i.factorial * u ≤
        u * (|c₀| / δ) := by
      rw [← sum_mul]
      have hS : ∑ i ∈ Finset.Ico 1 m,
          |(derivative^[i] pR).eval ξ - (derivative^[i] pL).eval ξ| / i.factorial ≤ |c₀| / δ := by
        rw [le_div_iff₀ hδ]; linarith [hthr]
      rw [mul_comm]
      exact mul_le_mul_of_nonneg_left hS hu0
    exact h1.trans h2
  have hcu : |c₀| * (u / δ) = u * (|c₀| / δ) := by ring
  rcases le_total 0 c₀ with hc | hc
  · have h0 : 0 ≤ c₀ * θ := mul_nonneg hc hθ0
    have hup : c₀ * θ ≤ c₀ + e := by
      have : c₀ * θ ≤ c₀ * (1 - u / δ) := mul_le_mul_of_nonneg_left hθ1 hc
      rw [abs_of_nonneg hc] at he hcu
      have := neg_abs_le e
      nlinarith
    constructor
    · exact (min_le_left _ _).trans (by linarith)
    · exact le_trans (by linarith) (le_max_right _ _)
  · have h0 : c₀ * θ ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hc hθ0
    have hlow : c₀ + e ≤ c₀ * θ := by
      have : c₀ * (1 - u / δ) ≤ c₀ * θ := mul_le_mul_of_nonpos_left hθ1 hc
      rw [abs_of_nonpos hc] at he hcu
      have := le_abs_self e
      nlinarith
    constructor
    · exact (min_le_right _ _).trans (by linarith)
    · exact le_trans (by linarith) (le_max_left _ _)

/-! ### The witness -/

/-- **S125's witness.** Order 3, one triple knot at `0`, `p_L = 0` and `p_R = 1 + x + x²`, so
`c₀ = c₁ = 1` and `c₂ = 2`. The corrected piece on `[−δ, 0)` is `((x + δ)/δ)²`: at `0` it takes
`p_R`'s value `1`, which is (4.123)'s constant term. The source's form there is
`c₀·δ²/(2!·δ²) = ½`. -/
theorem split_witness {δ : ℝ} (hδ : 0 < δ) :
    (0 + (1 + 0 + 0 ^ 2 - 0) * (δ⁻¹ * (0 - (0 - δ))) ^ (3 - 1) : ℝ) = 1 + 0 + 0 ^ 2 ∧
      (1 : ℝ) * (0 - 0 + δ) ^ (3 - 1) / ((3 - 1).factorial * δ ^ (3 - 1)) ≠ 1 + 0 + 0 ^ 2 := by
  have hδ' : δ ≠ 0 := hδ.ne'
  constructor
  · have h1 : δ⁻¹ * (0 - (0 - δ)) = 1 := by rw [sub_sub_cancel, inv_mul_cancel₀ hδ']
    rw [h1]
    norm_num
  · norm_num [Nat.factorial]
    field_simp
    norm_num

/-- The curve of the witness: `0` left of `0`, `1 + x + x²` from `0` on, a triple knot at `0`. -/
noncomputable def jumpCurve : PiecewisePoly where
  breaks := {0}
  piece x := if x < 0 then 0 else 1 + X + X ^ 2
  piece_eq x y hxy h := by
    rcases h 0 (Finset.mem_singleton_self 0) with h0 | h0
    · rw [if_neg (not_lt.2 (h0.trans hxy)), if_neg (not_lt.2 h0)]
    · rw [if_pos h0, if_pos (lt_of_le_of_lt hxy h0)]

/-- **S125b's witness.** The jump curve lies in the space of order 3 with a triple knot at `0`,
and for every `δ > 0` its split lies in the space with a simple knot at `−δ` and a double knot at
`0`. -/
theorem split_inSpace_witness {δ : ℝ} (hδ : 0 < δ) :
    jumpCurve.InSpace 3 (fun _ => 3) ∧
      (jumpCurve.splitCurve 3 0 δ).InSpace 3 (splitMult (fun _ => 3) 3 0 δ) := by
  have hg : jumpCurve.InSpace 3 (fun _ => 3) := by
    refine ⟨fun x => ?_, fun b _ => by norm_num, fun x b _ _ j hj => by beta_reduce at hj; omega⟩
    change (if x < 0 then (0 : ℝ[X]) else 1 + X + X ^ 2).natDegree < 3
    split_ifs
    · simp
    · have : (1 + X + X ^ 2 : ℝ[X]).natDegree ≤ 2 := by compute_degree
      omega
  exact ⟨hg, splitCurve_inSpace (by norm_num) hg (Finset.mem_singleton_self 0)
    (fun b hb hb0 => by rw [Finset.mem_singleton.1 hb] at hb0; exact absurd hb0 (lt_irrefl 0))
    hδ⟩

end Spline.PiecewisePoly
