import Enthymemata.Spline.KnotLaw

/-!
# The truncated-power form (S127)

Statement S127 of `issues/lean/knot-identification-and-innovation-statements-brief.md`, after
Dadi, Aziznejad and Unser (2020), (8) at `L = Dᵐ`, and Schumaker's expansion in Lemma 4.51.

* `piece_eq_telescope`, `derivJump`, `eval_eq_truncPow_form`, `eval_eq_truncPow_form_simple` (a):
  a curve in the space is its leftmost piece plus `Σ_{b ≤ x} Σ_{i ≥ m−μ(b)} c_{b,i}·(x − b)ⁱ/i!`.
* `truncCurve`, `truncCurve_eval`, `truncCurve_inSpace` (b): every such sum is a member.
* `truncPow_coords` (c): a sum vanishing everywhere has `p = 0` and every `c` zero.
* `piece_eq_leftPiece_of_jumps_zero`, `eraseBreak`, `eraseBreak_inSpace` (d): a knot with no jump
  goes; S126's `truncPow` is then the exact member.
* `innovation` (e): `Dᵐ` of every piece is zero and `D^{m−1}` is a step function jumping by
  `c_{b,m−1}`.
* `truncPow_witness`: `(x − b)₊` at order 2.
-/

open Finset Polynomial

namespace Spline.PiecewisePoly

variable (f : PiecewisePoly)

/-- The piece at `x` is the leftmost piece plus the jumps of the pieces at the breaks up to `x`. -/
theorem piece_eq_telescope (x : ℝ) : f.piece x = f.piece f.lowPoint +
    ∑ b ∈ f.breaks.filter (· ≤ x), (f.piece b - f.leftPiece b) := by
  suffices h : ∀ k x, (f.breaks.filter (· ≤ x)).card = k → f.piece x = f.piece f.lowPoint +
      ∑ b ∈ f.breaks.filter (· ≤ x), (f.piece b - f.leftPiece b) from h _ x rfl
  intro k
  induction k with
  | zero =>
    intro x hk
    rw [card_eq_zero] at hk
    rw [hk, sum_empty, add_zero]
    exact f.piece_eq_lowPoint fun c hc => lt_of_not_ge fun h =>
      (filter_eq_empty_iff.1 hk) hc h
  | succ k ih =>
    intro x hk
    have hne : (f.breaks.filter (· ≤ x)).Nonempty := card_pos.1 (by omega)
    obtain ⟨hbB, hbx⟩ := mem_filter.1 (max'_mem _ hne)
    set b := (f.breaks.filter (· ≤ x)).max' hne
    have hmem : b ∈ f.breaks.filter (· ≤ x) := mem_filter.2 ⟨hbB, hbx⟩
    have hpx : f.piece x = f.piece b := f.piece_eq b x hbx fun c hc => by
      by_cases hcx : c ≤ x
      · exact Or.inl (le_max' _ c (mem_filter.2 ⟨hc, hcx⟩))
      · exact Or.inr (lt_of_not_ge hcx)
    have hset : f.breaks.filter (· ≤ f.leftStart b) = (f.breaks.filter (· ≤ x)).erase b := by
      ext c
      simp only [mem_filter, mem_erase]
      constructor
      · rintro ⟨hc, hcl⟩
        have hcb : c < b := lt_of_le_of_lt hcl (f.leftStart_lt b)
        exact ⟨hcb.ne, hc, hcb.le.trans hbx⟩
      · rintro ⟨hcb, hc, hcx⟩
        have hcb' : c < b := lt_of_le_of_ne (le_max' _ c (mem_filter.2 ⟨hc, hcx⟩)) hcb
        rcases f.leftStart_gap b c hc with h | h
        · exact ⟨hc, h⟩
        · exact absurd h (not_le.2 hcb')
    have hcard : (f.breaks.filter (· ≤ f.leftStart b)).card = k := by
      rw [hset, card_erase_of_mem hmem]; omega
    have hL := ih (f.leftStart b) hcard
    rw [hpx, ← add_sum_erase _ _ hmem, ← hset]
    have hl : f.leftPiece b = f.piece (f.leftStart b) := rfl
    rw [hl]
    linear_combination hL

/-- The jump of the `i`-th derivative at `b`. -/
noncomputable def derivJump (b : ℝ) (i : ℕ) : ℝ :=
  (derivative^[i] (f.piece b)).eval b - (derivative^[i] (f.leftPiece b)).eval b

variable {f}

/-- Agreement with multiplicities zeroes the jumps of the orders `i` with `i + μ b < m`. -/
theorem derivJump_eq_zero {m : ℕ} {μ : ℝ → ℕ} (hf : f.InSpace m μ) (b : ℝ) {i : ℕ}
    (hi : i + μ b < m) : f.derivJump b i = 0 := by
  unfold derivJump
  have h := hf.2.2 (f.leftStart b) b (f.leftStart_lt b) (f.leftStart_gap b) i hi
  rw [show f.leftPiece b = f.piece (f.leftStart b) from rfl, h, sub_self]

/-- **S127 (a), the truncated-power form.** A curve in the space of order `m` with multiplicities
`μ` is its leftmost piece plus, at each break `b ≤ x`, `Σ_{i=m−μ(b)}^{m−1} c_{b,i}·(x − b)ⁱ/i!`,
with `c_{b,i}` the jump of the `i`-th derivative at `b`. -/
theorem eval_eq_truncPow_form {m : ℕ} {μ : ℝ → ℕ} (hf : f.InSpace m μ) (x : ℝ) :
    f.eval x = (f.piece f.lowPoint).eval x + ∑ b ∈ f.breaks.filter (· ≤ x),
      ∑ i ∈ Finset.Ico (m - μ b) m, f.derivJump b i * (x - b) ^ i / i.factorial := by
  rw [eval, f.piece_eq_telescope x, Polynomial.eval_add, Polynomial.eval_finsetSum]
  congr 1
  refine sum_congr rfl fun b _ => ?_
  have hdeg : (f.piece b - f.leftPiece b).natDegree < m :=
    (natDegree_sub_le _ _).trans_lt (max_lt (hf.1 b) (hf.1 _))
  rw [Polynomial.eval_sub, knot_expansion (f.leftPiece b) (f.piece b) b hdeg x, range_eq_Ico,
    ← Finset.sum_Ico_consecutive _ (Nat.zero_le (m - μ b)) (Nat.sub_le m (μ b))]
  have hz : ∑ i ∈ Finset.Ico 0 (m - μ b), ((derivative^[i] (f.piece b)).eval b -
      (derivative^[i] (f.leftPiece b)).eval b) * (x - b) ^ i / i.factorial = 0 :=
    sum_eq_zero fun i hi => by
      have h := derivJump_eq_zero hf b (i := i) (by have := (Finset.mem_Ico.1 hi).2; omega)
      unfold derivJump at h
      rw [h, zero_mul, zero_div]
  rw [hz, zero_add]
  rfl

/-- **S127 (a) at simple knots**: one term per break, `c_b·(x − b)^{m−1}/(m − 1)!`. -/
theorem eval_eq_truncPow_form_simple {m : ℕ} (hm : 1 ≤ m) (hf : f.InSpace m fun _ => 1) (x : ℝ) :
    f.eval x = (f.piece f.lowPoint).eval x + ∑ b ∈ f.breaks.filter (· ≤ x),
      f.derivJump b (m - 1) * (x - b) ^ (m - 1) / (m - 1).factorial := by
  rw [eval_eq_truncPow_form hf x]
  congr 1
  refine sum_congr rfl fun b _ => ?_
  rw [show Finset.Ico (m - 1) m = {m - 1} by
    ext i; simp only [Finset.mem_Ico, mem_singleton]; omega, sum_singleton]

/-! ### S127 (b): the converse -/

/-- **S127 (b).** The curve with breaks `B`, leftmost piece `p`, and the jumps `c b i` of the orders
`m − μ b ≤ i < m` at each `b ∈ B`. -/
noncomputable def truncCurve (m : ℕ) (μ : ℝ → ℕ) (B : Finset ℝ) (p : ℝ[X]) (c : ℝ → ℕ → ℝ) :
    PiecewisePoly where
  breaks := B
  piece x := p + ∑ b ∈ B.filter (· ≤ x),
    ∑ i ∈ Finset.Ico (m - μ b) m, C (c b i / i.factorial) * (X - C b) ^ i
  piece_eq x y hxy h := by
    have hs : B.filter (· ≤ y) = B.filter (· ≤ x) := by
      ext b
      simp only [mem_filter]
      constructor
      · rintro ⟨hb, hby⟩
        rcases h b hb with h1 | h1
        · exact ⟨hb, h1⟩
        · exact absurd hby (not_le.2 h1)
      · rintro ⟨hb, hbx⟩; exact ⟨hb, hbx.trans hxy⟩
    simp only [hs]

theorem truncCurve_eval (m : ℕ) (μ : ℝ → ℕ) (B : Finset ℝ) (p : ℝ[X]) (c : ℝ → ℕ → ℝ) (x : ℝ) :
    (truncCurve m μ B p c).eval x = p.eval x + ∑ b ∈ B.filter (· ≤ x),
      ∑ i ∈ Finset.Ico (m - μ b) m, c b i * (x - b) ^ i / i.factorial := by
  change (p + ∑ b ∈ B.filter (· ≤ x),
    ∑ i ∈ Finset.Ico (m - μ b) m, C (c b i / i.factorial) * (X - C b) ^ i).eval x = _
  simp only [Polynomial.eval_add, Polynomial.eval_finsetSum, Polynomial.eval_mul,
    Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_sub, Polynomial.eval_X]
  congr 1
  refine sum_congr rfl fun b _ => sum_congr rfl fun i _ => ?_
  ring

/-- The `j`-th derivative of `Σ_{i ≥ a} dᵢ·(X − b)ⁱ` vanishes at `b` for `j < a`. -/
theorem eval_iterate_derivative_shifted {a m j : ℕ} (hj : j < a) (b : ℝ) (d : ℕ → ℝ) :
    (derivative^[j] (∑ i ∈ Finset.Ico a m, C (d i) * (X - C b) ^ i)).eval b = 0 := by
  rw [iterate_derivative_sum, Polynomial.eval_finsetSum]
  refine sum_eq_zero fun i hi => ?_
  have hi' := (Finset.mem_Ico.1 hi).1
  rw [iterate_derivative_C_mul, iterate_derivative_X_sub_pow, Polynomial.eval_mul,
    Polynomial.eval_C, Polynomial.eval_smul, Polynomial.eval_pow, Polynomial.eval_sub,
    Polynomial.eval_X, Polynomial.eval_C, sub_self, zero_pow (by omega), smul_zero, mul_zero]

/-- **S127 (b), the converse.** With `p` of degree below `m` and multiplicities in `[1, m]` on `B`,
the curve lies in the space of order `m` with multiplicities `μ`. -/
theorem truncCurve_inSpace {m : ℕ} {μ : ℝ → ℕ} {B : Finset ℝ} {p : ℝ[X]} (hp : p.natDegree < m)
    (hμ : ∀ b ∈ B, 1 ≤ μ b ∧ μ b ≤ m) (c : ℝ → ℕ → ℝ) : (truncCurve m μ B p c).InSpace m μ := by
  refine ⟨fun x => ?_, hμ, fun x b hxb hgap j hj => ?_⟩
  · change (p + ∑ b ∈ B.filter (· ≤ x),
      ∑ i ∈ Finset.Ico (m - μ b) m, C (c b i / i.factorial) * (X - C b) ^ i).natDegree < m
    refine (natDegree_add_le _ _).trans_lt (max_lt hp ?_)
    refine lt_of_le_of_lt (natDegree_sum_le_of_forall_le _ _ (n := m - 1) fun b _ =>
      natDegree_sum_le_of_forall_le _ _ fun i hi => ?_) (by omega)
    refine (natDegree_C_mul_le _ _).trans ((natDegree_pow_le).trans ?_)
    rw [natDegree_X_sub_C, mul_one]
    have := (Finset.mem_Ico.1 hi).2
    omega
  · change (derivative^[j] (p + ∑ b ∈ B.filter (· ≤ x),
      ∑ i ∈ Finset.Ico (m - μ b) m, C (c b i / i.factorial) * (X - C b) ^ i)).eval b =
      (derivative^[j] (p + ∑ b' ∈ B.filter (· ≤ b),
        ∑ i ∈ Finset.Ico (m - μ b') m, C (c b' i / i.factorial) * (X - C b') ^ i)).eval b
    by_cases hb : b ∈ B
    · have hs : B.filter (· ≤ b) = insert b (B.filter (· ≤ x)) := by
        ext c'
        simp only [mem_filter, mem_insert]
        constructor
        · rintro ⟨hc, hcb⟩
          rcases eq_or_lt_of_le hcb with h | h
          · exact Or.inl h
          · rcases hgap c' hc with h1 | h1
            · exact Or.inr ⟨hc, h1⟩
            · exact absurd h (not_lt.2 h1)
        · rintro (rfl | ⟨hc, hcx⟩)
          · exact ⟨hb, le_rfl⟩
          · exact ⟨hc, hcx.trans hxb.le⟩
      have hnot : b ∉ B.filter (· ≤ x) := fun h => absurd (mem_filter.1 h).2 (not_le.2 hxb)
      rw [hs, sum_insert hnot]
      simp only [iterate_derivative_add', Polynomial.eval_add]
      rw [eval_iterate_derivative_shifted (by omega) b fun i => c b i / i.factorial]
      ring
    · have hs : B.filter (· ≤ b) = B.filter (· ≤ x) := by
        ext c'
        simp only [mem_filter]
        constructor
        · rintro ⟨hc, hcb⟩
          rcases hgap c' hc with h1 | h1
          · exact ⟨hc, h1⟩
          · exact absurd (le_antisymm hcb h1 ▸ hc) hb
        · rintro ⟨hc, hcx⟩; exact ⟨hc, hcx.trans hxb.le⟩
      rw [hs]

/-! ### S127 (c): coordinates -/

/-- The `i`-th derivative at `b` of `Σ_{k ∈ [a, m)} d_k·(X − b)^k` is `d_i·i!`. -/
theorem eval_iterate_derivative_shifted_self {a m i : ℕ} (hi : i ∈ Finset.Ico a m) (b : ℝ)
    (d : ℕ → ℝ) :
    (derivative^[i] (∑ k ∈ Finset.Ico a m, C (d k) * (X - C b) ^ k)).eval b =
      d i * i.factorial := by
  rw [iterate_derivative_sum, Polynomial.eval_finsetSum,
    sum_eq_single i (fun k _ hki => ?_) (fun h => absurd hi h)]
  · rw [iterate_derivative_C_mul, iterate_derivative_X_sub_pow, Nat.sub_self, pow_zero,
      Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_smul, Polynomial.eval_one,
      Nat.descFactorial_self, nsmul_eq_mul, mul_one]
  · rw [iterate_derivative_C_mul, iterate_derivative_X_sub_pow, Polynomial.eval_mul,
      Polynomial.eval_C, Polynomial.eval_smul, Polynomial.eval_pow, Polynomial.eval_sub,
      Polynomial.eval_X, Polynomial.eval_C, sub_self]
    rcases lt_or_gt_of_ne hki with h | h
    · simp [Nat.descFactorial_eq_zero_iff_lt.2 h]
    · simp [zero_pow (show k - i ≠ 0 by omega)]

/-- **S127 (c), coordinates.** If the truncated-power sum vanishes at every `x`, then `p = 0` and
every jump coefficient is zero. -/
theorem truncPow_coords {m : ℕ} {μ : ℝ → ℕ} (c : ℝ → ℕ → ℝ) :
    ∀ (B : Finset ℝ) (p : ℝ[X]), (∀ x, p.eval x + ∑ b ∈ B.filter (· ≤ x),
      ∑ i ∈ Finset.Ico (m - μ b) m, c b i * (x - b) ^ i / i.factorial = 0) →
      p = 0 ∧ ∀ b ∈ B, ∀ i ∈ Finset.Ico (m - μ b) m, c b i = 0 := by
  intro B
  induction B using Finset.strongInduction with
  | H B ih =>
  intro p h
  -- `p = 0`: left of every break the sum is empty
  have hp : p = 0 := by
    obtain ⟨y, hy⟩ : ∃ y : ℝ, ∀ b ∈ B, y < b := by
      by_cases hB : B.Nonempty
      · exact ⟨B.min' hB - 1, fun b hb => by linarith [B.min'_le b hb]⟩
      · exact ⟨0, fun b hb => absurd ⟨b, hb⟩ hB⟩
    refine eq_zero_of_infinite_isRoot p ((Set.Iio_infinite y).mono fun x hx => ?_)
    have h0 : B.filter (· ≤ x) = ∅ := filter_eq_empty_iff.2 fun b hb hbx =>
      absurd (hy b hb) (not_lt.2 (hbx.trans (le_of_lt hx)))
    have := h x
    rw [h0, sum_empty, add_zero] at this
    exact this
  refine ⟨hp, ?_⟩
  by_cases hB : B.Nonempty
  swap
  · intro b hb; exact absurd ⟨b, hb⟩ hB
  set b₀ := B.min' hB with hb₀def
  have hb₀ : b₀ ∈ B := B.min'_mem hB
  -- the coefficients at the first break
  obtain ⟨y₁, hy₁, hy₁B⟩ : ∃ y₁, b₀ < y₁ ∧ ∀ b ∈ B.erase b₀, y₁ ≤ b := by
    by_cases hB' : (B.erase b₀).Nonempty
    · refine ⟨(B.erase b₀).min' hB', ?_, fun b hb => (B.erase b₀).min'_le b hb⟩
      obtain ⟨h1, h2⟩ := mem_erase.1 ((B.erase b₀).min'_mem hB')
      exact lt_of_le_of_ne (B.min'_le _ h2) (Ne.symm h1)
    · exact ⟨b₀ + 1, by linarith, fun b hb => absurd ⟨b, hb⟩ hB'⟩
  have hfirst : ∀ i ∈ Finset.Ico (m - μ b₀) m, c b₀ i = 0 := by
    set Q : ℝ[X] := ∑ i ∈ Finset.Ico (m - μ b₀) m, C (c b₀ i / i.factorial) * (X - C b₀) ^ i
      with hQ
    have hQ0 : Q = 0 := by
      refine eq_zero_of_infinite_isRoot Q ((Set.Ico_infinite hy₁).mono fun x hx => ?_)
      have hs : B.filter (· ≤ x) = {b₀} := by
        ext b
        simp only [mem_filter, mem_singleton]
        constructor
        · rintro ⟨hb, hbx⟩
          by_contra hne
          have := hy₁B b (mem_erase.2 ⟨hne, hb⟩)
          linarith [hx.2]
        · rintro rfl; exact ⟨hb₀, hx.1⟩
      have := h x
      rw [hs, sum_singleton, hp, Polynomial.eval_zero, zero_add] at this
      change Q.eval x = 0
      rw [hQ, Polynomial.eval_finsetSum, ← this]
      refine sum_congr rfl fun i _ => ?_
      simp only [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_sub,
        Polynomial.eval_X]
      ring
    intro i hi
    have h1 := eval_iterate_derivative_shifted_self hi b₀ fun i => c b₀ i / i.factorial
    rw [← hQ, hQ0, iterate_derivative_zero, Polynomial.eval_zero] at h1
    have hf : (i.factorial : ℝ) ≠ 0 := by exact_mod_cast i.factorial_ne_zero
    field_simp at h1
    linarith
  -- the rest, by induction on the breaks after the first
  have hrest := ih (B.erase b₀) (erase_ssubset hb₀) 0 fun x => by
    have := h x
    rw [hp, Polynomial.eval_zero, zero_add, sum_filter, ← add_sum_erase _ _ hb₀] at this
    rw [Polynomial.eval_zero, zero_add, sum_filter]
    have hz : (if b₀ ≤ x then ∑ i ∈ Finset.Ico (m - μ b₀) m,
        c b₀ i * (x - b₀) ^ i / i.factorial else 0) = 0 := by
      split_ifs
      · exact sum_eq_zero fun i hi => by rw [hfirst i hi, zero_mul, zero_div]
      · rfl
    rw [hz, zero_add] at this
    exact this
  intro b hb i hi
  by_cases hbb : b = b₀
  · rw [hbb] at hi ⊢; exact hfirst i hi
  · exact hrest.2 b (mem_erase.2 ⟨hbb, hb⟩) i hi

/-! ### S127 (d): a knot with no jump goes -/

/-- Zero jumps of every order below `m` make the two pieces at `b` equal. -/
theorem piece_eq_leftPiece_of_jumps_zero {m : ℕ} {μ : ℝ → ℕ} (hf : f.InSpace m μ) {b : ℝ}
    (h : ∀ i < m, f.derivJump b i = 0) : f.piece b = f.leftPiece b := by
  apply Polynomial.funext
  intro y
  have hdeg : (f.piece b - f.leftPiece b).natDegree < m :=
    (natDegree_sub_le _ _).trans_lt (max_lt (hf.1 b) (hf.1 _))
  have hk := knot_expansion (f.leftPiece b) (f.piece b) b hdeg y
  rw [sum_eq_zero fun i hi => by
    have := h i (mem_range.1 hi)
    unfold derivJump at this
    rw [this, zero_mul, zero_div]] at hk
  linarith

/-- The curve with the break `b` removed, where the pieces on either side of `b` agree. -/
noncomputable def eraseBreak (f : PiecewisePoly) (b : ℝ) (hb : f.piece b = f.leftPiece b) :
    PiecewisePoly where
  breaks := f.breaks.erase b
  piece := f.piece
  piece_eq x y hxy h := by
    by_cases hin : x < b ∧ b ≤ y ∧ b ∈ f.breaks
    · obtain ⟨hxb, hby, -⟩ := hin
      have hy : f.piece y = f.piece b := f.piece_eq b y hby fun c hc => by
        by_cases hcb : c = b
        · exact Or.inl hcb.le
        · rcases h c (mem_erase.2 ⟨hcb, hc⟩) with h1 | h1
          · exact Or.inl (h1.trans hxb.le)
          · exact Or.inr h1
      have hx : f.leftPiece b = f.piece x := f.leftPiece_eq hxb fun c hc => by
        by_cases hcb : c = b
        · exact Or.inr hcb.ge
        · rcases h c (mem_erase.2 ⟨hcb, hc⟩) with h1 | h1
          · exact Or.inl h1
          · exact Or.inr (hby.trans h1.le)
      rw [hy, hb, hx]
    · exact f.piece_eq x y hxy fun c hc => by
        by_cases hcb : c = b
        · rw [hcb] at hc ⊢
          by_contra hcon
          push Not at hcon
          exact hin ⟨hcon.1, hcon.2, hc⟩
        · exact h c (mem_erase.2 ⟨hcb, hc⟩)

/-- **S127 (d), a knot with no jump goes.** If every jump at `b` is zero, removing `b` from the
breaks keeps the curve's pieces and its membership in the space. -/
theorem eraseBreak_inSpace {m : ℕ} {μ : ℝ → ℕ} (hf : f.InSpace m μ) {b : ℝ}
    (hb : f.piece b = f.leftPiece b) : (f.eraseBreak b hb).InSpace m μ := by
  refine ⟨hf.1, fun c hc => hf.2.1 c (mem_of_mem_erase hc), fun x b' hxb' hgap j hj => ?_⟩
  change (derivative^[j] (f.piece x)).eval b' = (derivative^[j] (f.piece b')).eval b'
  by_cases hin : x < b ∧ b < b' ∧ b ∈ f.breaks
  · -- the removed break lies strictly between: compare from `b`
    obtain ⟨hxb, hbb', hbB⟩ := hin
    have hx : f.leftPiece b = f.piece x := f.leftPiece_eq hxb fun c hc => by
      by_cases hcb : c = b
      · exact Or.inr hcb.ge
      · rcases hgap c (mem_erase.2 ⟨hcb, hc⟩) with h1 | h1
        · exact Or.inl h1
        · exact Or.inr (hbb'.le.trans h1)
    rw [← hx, ← hb]
    exact hf.2.2 b b' hbb' (fun c hc => by
      by_cases hcb : c = b
      · exact Or.inl hcb.le
      · rcases hgap c (mem_erase.2 ⟨hcb, hc⟩) with h1 | h1
        · exact Or.inl (h1.trans hxb.le)
        · exact Or.inr h1) j hj
  · by_cases hb' : b' = b ∧ b ∈ f.breaks
    · -- at the removed break itself both sides are the same piece
      obtain ⟨rfl, hbB⟩ := hb'
      have hx : f.leftPiece b' = f.piece x := f.leftPiece_eq hxb' fun c hc => by
        by_cases hcb : c = b'
        · exact Or.inr hcb.ge
        · exact hgap c (mem_erase.2 ⟨hcb, hc⟩)
      rw [← hx, ← hb]
    · exact hf.2.2 x b' hxb' (fun c hc => by
        by_cases hcb : c = b
        · rw [hcb] at hc ⊢
          by_contra hcon
          push Not at hcon
          exact hin ⟨hcon.1, hcon.2, hc⟩
        · exact hgap c (mem_erase.2 ⟨hcb, hc⟩)) j hj

/-! ### S127 (e): the reading as an innovation -/

/-- **S127 (e).** The `m`-th derivative of every piece is zero, the `(m − 1)`-th is a constant, and
at each point it jumps by the jump of the `(m − 1)`-th derivative: `Dᵐf = Σ c_b·δ_b` in the form
that needs no distributions. -/
theorem innovation {m : ℕ} {μ : ℝ → ℕ} (hf : f.InSpace m μ) :
    (∀ x, derivative^[m] (f.piece x) = 0) ∧
      (∀ x, derivative^[m - 1] (f.piece x) = C ((derivative^[m - 1] (f.piece x)).eval x)) ∧
      ∀ b, derivative^[m - 1] (f.piece b) - derivative^[m - 1] (f.leftPiece b) =
        C (f.derivJump b (m - 1)) := by
  have hconst : ∀ P : ℝ[X], P.natDegree < m → ∀ y,
      derivative^[m - 1] P = C ((derivative^[m - 1] P).eval y) := fun P hP y => by
    have h0 : (derivative^[m - 1] P).natDegree = 0 :=
      Nat.le_zero.1 ((natDegree_iterate_derivative P (m - 1)).trans (by omega))
    rw [eq_C_of_natDegree_eq_zero h0, Polynomial.eval_C]
  refine ⟨fun x => iterate_derivative_eq_zero (hf.1 x), fun x => hconst _ (hf.1 x) x,
    fun b => ?_⟩
  obtain ⟨P, hP⟩ : ∃ P, P = derivative^[m - 1] (f.piece b) := ⟨_, rfl⟩
  obtain ⟨Q, hQ⟩ : ∃ Q, Q = derivative^[m - 1] (f.leftPiece b) := ⟨_, rfl⟩
  have h1 : P = C (P.eval b) := by rw [hP]; exact hconst _ (hf.1 b) b
  have h2 : Q = C (Q.eval b) := by rw [hQ]; exact hconst _ (hf.1 _) b
  have hj : f.derivJump b (m - 1) = P.eval b - Q.eval b := by rw [hP, hQ]; rfl
  rw [← hP, ← hQ, hj, C_sub, ← h1, ← h2]

/-! ### The witness -/

/-- **S127's witness.** One knot at order 2 with `p = 0` and jump `1`: the curve `(x − b)₊`, in the
space of order 2 with a simple knot. -/
theorem truncPow_witness (b : ℝ) :
    (truncCurve 2 (fun _ => 1) {b} 0 fun _ _ => 1).InSpace 2 (fun _ => 1) ∧
      ∀ x, (truncCurve 2 (fun _ => 1) {b} 0 fun _ _ => 1).eval x = max (x - b) 0 := by
  refine ⟨truncCurve_inSpace (by simp) (fun _ _ => ⟨le_rfl, by norm_num⟩) _, fun x => ?_⟩
  rw [truncCurve_eval, Polynomial.eval_zero, zero_add]
  by_cases hbx : b ≤ x
  · rw [show ({b} : Finset ℝ).filter (· ≤ x) = {b} from filter_true_of_mem fun c hc => by
      rw [mem_singleton.1 hc]; exact hbx, sum_singleton,
      show Finset.Ico (2 - 1) 2 = {1} by decide, sum_singleton, max_eq_left (by linarith)]
    simp
  · rw [show ({b} : Finset ℝ).filter (· ≤ x) = ∅ from filter_false_of_mem fun c hc => by
      rw [mem_singleton.1 hc]; exact hbx, sum_empty, max_eq_right (by linarith)]

end Spline.PiecewisePoly
