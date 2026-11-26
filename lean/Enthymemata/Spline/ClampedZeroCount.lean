import Enthymemata.Spline.BSplineSmooth
import Enthymemata.ReversibleJump.MeasurableConvergence

/-!
# Theorem 4.56's count on the clamped basis (S124a)

Statement S124a of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, the engine's case:
the clamped basis of order `m ≥ 2` with simple interior knots. A draw `Σ βᵢ Nᵢ` that vanishes on no
subinterval of `[lo, hi]` has at most `n − 1` zeros there, `n` the number of basis functions. The
draw is a curve of the simple-knot space (S85e, `drawCurveSmooth_inSpace`), Theorem 4.53 holds there
with no premise (S82, S83: `theorem453_simple_of_rolle`), and each zero of such a draw is an
isolated zero, counted at least once.

* `draw_piece_ne_zero`, `draw_leftPiece_ne_zero`, `draw_mem_isolatedZeros`: a zero in `[lo, hi]` of
  a draw that vanishes on no subinterval is an isolated zero of its curve.
* `theorem456_clamped` (S124a).
* `theorem456_clamped_witness`: the clamped cubic basis with one interior knot, where the draw with
  all coefficients one is the constant 1 and meets the hypotheses.
* `schoenberg_whitney_witness`: on that basis, sites in `[½, 1)`, the first outside its B-spline's
  support, give a zero column and a zero determinant.

Theorem 4.61's sufficiency for the clamped basis (S124c) is left; the stage report says what it
lacks.
-/

open Set Finset Polynomial

namespace Spline

variable {t : ℕ → ℝ}

section Zeros

variable (g : PiecewisePoly) {lo hi : ℝ}

/-- A curve that vanishes on no subinterval of `[lo, hi]` and has no break outside `(lo, hi)` has a
nonzero piece at every point of `[lo, hi]`. -/
theorem draw_piece_ne_zero (hlh : lo < hi) (hbr : ∀ b ∈ g.breaks, lo < b ∧ b < hi)
    (hne : ∀ a b, lo ≤ a → a < b → b ≤ hi → ∃ x ∈ Ioo a b, g.eval x ≠ 0) {z : ℝ}
    (hz : z ∈ Icc lo hi) : g.piece z ≠ 0 := by
  rcases lt_or_eq_of_le hz.2 with hzh | hzh
  · obtain ⟨y, hzy, hy⟩ := g.exists_gap_right z
    obtain ⟨x, hx, hgx⟩ := hne z (min y hi) hz.1 (lt_min hzy hzh) (min_le_right _ _)
    intro h0
    apply hgx
    have hpx : g.piece x = g.piece z := g.piece_eq z x hx.1.le fun c hc =>
      (hy c hc).imp id fun h => lt_of_lt_of_le hx.2 ((min_le_left _ _).trans h)
    rw [PiecewisePoly.eval, hpx, h0, eval_zero]
  · subst hzh
    have hnb : z ∉ g.breaks := fun h => (lt_irrefl _ (hbr z h).2)
    obtain ⟨x, hx, hgx⟩ := hne (max (g.leftStart z) lo) z (le_max_right _ _)
      (max_lt (g.leftStart_lt z) hlh) le_rfl
    intro h0
    apply hgx
    have hgap : g.NoBreakBetween x z := fun c hc =>
      ((g.leftStart_gap z) c hc).imp (fun h => h.trans ((le_max_left _ _).trans hx.1.le)) id
    have hpx : g.piece z = g.piece x := g.piece_eq_of_notMem hnb hx.2.le hgap
    rw [PiecewisePoly.eval, ← hpx, h0, eval_zero]

/-- The same for the piece just to the left. -/
theorem draw_leftPiece_ne_zero (hlh : lo < hi) (hbr : ∀ b ∈ g.breaks, lo < b ∧ b < hi)
    (hne : ∀ a b, lo ≤ a → a < b → b ≤ hi → ∃ x ∈ Ioo a b, g.eval x ≠ 0) {z : ℝ}
    (hz : z ∈ Icc lo hi) : g.leftPiece z ≠ 0 := by
  by_cases hzb : z ∈ g.breaks
  · have hlz := (hbr z hzb).1
    obtain ⟨x, hx, hgx⟩ := hne (max (g.leftStart z) lo) z (le_max_right _ _)
      (max_lt (g.leftStart_lt z) hlz) hz.2
    intro h0
    apply hgx
    have hls : g.leftStart z ≤ x := (le_max_left _ _).trans hx.1.le
    have hpx : g.piece x = g.piece (g.leftStart z) := g.piece_eq (g.leftStart z) x hls
      fun c hc => ((g.leftStart_gap z) c hc).imp id fun h => lt_of_lt_of_le hx.2 h
    rw [PiecewisePoly.eval, hpx]
    change (g.leftPiece z).eval x = 0
    rw [h0, eval_zero]
  · rw [g.leftPiece_eq_of_notMem hzb]
    exact draw_piece_ne_zero g hlh hbr hne hz

/-- A zero in `[lo, hi]` of such a curve is an isolated zero. -/
theorem draw_mem_isolatedZeros (hlh : lo < hi) (hbr : ∀ b ∈ g.breaks, lo < b ∧ b < hi)
    (hne : ∀ a b, lo ≤ a → a < b → b ≤ hi → ∃ x ∈ Ioo a b, g.eval x ≠ 0) {z : ℝ}
    (hz : z ∈ Icc lo hi) (h0 : g.eval z = 0) : z ∈ g.isolatedZeros := by
  have hR := draw_piece_ne_zero g hlh hbr hne hz
  have hL := draw_leftPiece_ne_zero g hlh hbr hne hz
  have hroot : 1 ≤ (g.piece z).rootMultiplicity z :=
    (rootMultiplicity_pos hR).2 (by rw [IsRoot.def]; exact h0)
  refine mem_filter.2 ⟨g.mem_zeroSupport hR h0, hL, hR, ?_⟩
  unfold PiecewisePoly.isolatedMult
  split_ifs <;> omega

end Zeros

/-- **S124a** (Schumaker, Theorem 4.56, on the clamped basis). On clamped knots of order `m ≥ 2`
with simple interior knots, a draw `Σ βᵢ Nᵢ` that vanishes on no subinterval of `[lo, hi]` has at
most `n − 1` zeros in `[lo, hi]`. -/
theorem theorem456_clamped {m n : ℕ} {lo hi : ℝ} (hc : ClampedKnots t m n lo hi) (hm : 2 ≤ m)
    (hsimple : ∀ j, m ≤ j → j + 2 ≤ n → t j < t (j + 1)) (β : Fin n → ℝ)
    (hne : ∀ a b, lo ≤ a → a < b → b ≤ hi →
      ∃ x ∈ Ioo a b, ∑ i, β i * clamped t m n i x ≠ 0)
    (Z : Finset ℝ) (hZ : ∀ z ∈ Z, z ∈ Icc lo hi ∧ ∑ i, β i * clamped t m n i z = 0) :
    Z.card ≤ n - 1 := by
  have hS := clamped_smooth_interior hc (m - 1 - 1) fun j h1 h2 => by
    have e : m - (m - 1 - 1) = 2 := by omega
    rw [e] at h2 ⊢
    exact hsimple j h1 h2
  set g := drawCurveSmooth hS β
  obtain ⟨hbrk, -, -, heval⟩ := drawCurveSmooth_spec hS β
  have hspace : g.InSpace m fun _ => 1 := by
    have := drawCurveSmooth_inSpace (deg := m - 1) (by omega) hS β
    rwa [show m - 1 + 1 = m by omega] at this
  have hlh := hc.lo_lt_hi
  have hbr : ∀ b ∈ g.breaks, lo < b ∧ b < hi := fun b hb => by
    obtain ⟨k, hk, rfl⟩ := mem_image.1 (hbrk hb)
    obtain ⟨hkn, hmk⟩ := mem_filter.1 hk
    exact hc.inner k hmk (mem_range.1 hkn)
  have hne' : ∀ a b, lo ≤ a → a < b → b ≤ hi → ∃ x ∈ Ioo a b, g.eval x ≠ 0 :=
    fun a b ha hab hb => by
      obtain ⟨x, hx, hgx⟩ := hne a b ha hab hb
      exact ⟨x, hx, by rw [heval x ⟨ha.trans hx.1.le, hx.2.le.trans hb⟩]; exact hgx⟩
  obtain ⟨x₀, -, hx₀⟩ := hne' lo hi le_rfl hlh le_rfl
  have h453 := PiecewisePoly.theorem453_simple_of_rolle (by omega : 1 ≤ m) g hspace ⟨x₀, hx₀⟩
  have hK : g.breaks.card ≤ n - m := by
    refine (Finset.card_le_card hbrk).trans (card_image_le.trans ?_)
    rw [show (range n).filter (m ≤ ·) = Finset.Ico m n by ext k; simp [and_comm], Nat.card_Ico]
  have hsub : Z ⊆ g.isolatedZeros := fun z hz => by
    obtain ⟨hzI, hz0⟩ := hZ z hz
    exact draw_mem_isolatedZeros g hlh hbr hne' hzI (by rw [heval z hzI]; exact hz0)
  have hsum : ∑ b ∈ g.breaks, (fun _ => 1 : ℝ → ℕ) b = g.breaks.card := by simp
  calc Z.card ≤ g.isolatedZeros.card := Finset.card_le_card hsub
    _ ≤ g.isolatedPart := g.card_isolatedZeros_le
    _ ≤ g.zeroCount m fun _ => 1 := g.isolatedPart_le_zeroCount m _
    _ ≤ m + ∑ b ∈ g.breaks, (fun _ => 1 : ℝ → ℕ) b - 1 := h453
    _ ≤ n - 1 := by rw [hsum]; have := hc.order_le; omega

/-- **S124a's witness.** The clamped cubic basis with the interior knot `½` meets the hypotheses at
the draw with all coefficients one, which is the constant 1 (`clamped_sum_one`). -/
theorem theorem456_clamped_witness (Z : Finset ℝ)
    (hZ : ∀ z ∈ Z, z ∈ Set.Icc (0 : ℝ) 1 ∧ ∑ i : Fin 5, (1 : ℝ) * clamped cubicKnots 4 5 i z = 0) :
    Z.card ≤ 4 := by
  have hone : ∀ x ∈ Set.Icc (0 : ℝ) 1, ∑ i : Fin 5, (1 : ℝ) * clamped cubicKnots 4 5 i x = 1 :=
    fun x hx => by
      simp only [one_mul]
      rw [Fin.sum_univ_eq_sum_range (fun i => clamped cubicKnots 4 5 i x)]
      exact clamped_sum_one clampedKnots_cubicKnots hx
  refine theorem456_clamped clampedKnots_cubicKnots (by norm_num)
    (fun j h1 h2 => by omega) (fun _ => 1) (fun a b ha hab hb => ?_) Z hZ
  refine ⟨(a + b) / 2, ⟨by linarith, by linarith⟩, ?_⟩
  rw [hone _ ⟨by linarith, by linarith⟩]
  exact one_ne_zero

/-- **S124's witness, necessity.** On the clamped cubic basis with the interior knot `½`, the first
B-spline is zero on `[½, 1)`, outside its support `[0, ½)`: sites `½ < 5/8 < 3/4 < 7/8 < 15/16`, the
first outside its B-spline's support, give a collocation matrix with a zero column, so a zero
determinant. -/
theorem schoenberg_whitney_witness :
    StrictMono (![1 / 2, 5 / 8, 3 / 4, 7 / 8, 15 / 16] : Fin 5 → ℝ) ∧
      clamped cubicKnots 4 5 0 (1 / 2) = 0 ∧
      (Matrix.of fun i j : Fin 5 =>
        clamped cubicKnots 4 5 j
          ((![1 / 2, 5 / 8, 3 / 4, 7 / 8, 15 / 16] : Fin 5 → ℝ) i)).det = 0 := by
  have hzero : ∀ x : ℝ, 1 / 2 ≤ x → x < 1 → clamped cubicKnots 4 5 0 x = 0 := fun x h1 h2 => by
    have hn : cubicKnots 5 = 1 := by norm_num [cubicKnots]
    have hx1 : x ≠ cubicKnots 5 := by rw [hn]; exact h2.ne
    rw [clamped, if_neg hx1]
    by_contra hne
    have := ((bspline_nonneg_support clampedKnots_cubicKnots.mono 4 0 x).2 hne).2
    norm_num [cubicKnots] at this
    linarith
  refine ⟨?_, hzero _ le_rfl (by norm_num), ?_⟩
  · refine Fin.strictMono_iff_lt_succ.2 fun i => ?_
    fin_cases i <;> simp <;> norm_num
  · refine Matrix.det_eq_zero_of_column_eq_zero 0 fun i => ?_
    simp only [Matrix.of_apply, Fin.val_zero]
    fin_cases i <;> exact hzero _ (by norm_num) (by norm_num)

end Spline
