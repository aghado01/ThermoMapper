import Enthymemata.Spline.BasisPremise
import Enthymemata.Spline.ZeroCountBound
import Enthymemata.PeakBarcodeStability

/-!
# The statements on the carrier, at a draw (S84c)

Statement S84c of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`: the
statements on the carrier apply to a draw `Σ βᵢ Bᵢ` through its curve (`drawCurveSmooth`, S84), with
no new proof. Over members agreeing to some order at their breaks the draw is continuous, so it has
an admissible list (S67, S78) and a peak barcode; a coefficient band of width `ε` is a band of width
`ε` on draws (`band_le`), so S78 to S80 hold between draws; and, with Theorem 4.53 for simple knots
(S83, through `Rolle450`), a cubic draw has at most `k + 2` critical points.
-/

open Set Finset Polynomial PathPersistence

namespace Spline

variable {ι : Type*} [Fintype ι] {B : ι → ℝ → ℝ} {lo hi : ℝ} {knots : Finset ℝ} {deg r : ℕ}

/-- A draw over members agreeing to some order is continuous. -/
theorem drawCurveSmooth_agreeOrder_zero (hS : BasisSmooth B lo hi knots deg r) (β : ι → ℝ) :
    (drawCurveSmooth hS β).AgreeOrder 0 :=
  (drawCurveSmooth_spec hS β).2.2.1.mono (Nat.zero_le r)

/-- **S84c, an admissible list:** a draw has one on its window. -/
theorem drawCurveSmooth_admissible (hS : BasisSmooth B lo hi knots deg r) (β : ι → ℝ)
    (hlh : lo ≤ hi) :
    ∃ n, ∃ x : Fin (n + 1) → ℝ, IsAdmissible (drawCurveSmooth hS β).eval lo hi x :=
  exists_admissible _ (drawCurveSmooth_agreeOrder_zero hS β) hlh

/-- **The coefficient band on draws:** coefficients within `ε` give draws within `ε` on the
window. -/
theorem drawCurveSmooth_band (hB : BasisPremise B lo hi knots deg)
    (hS : BasisSmooth B lo hi knots deg r) (β γ : ι → ℝ) {ε : ℝ} (hε : ∀ i, |β i - γ i| ≤ ε) :
    ∀ z ∈ Icc lo hi, |(drawCurveSmooth hS β).eval z - (drawCurveSmooth hS γ).eval z| ≤ ε := by
  intro z hz
  rw [(drawCurveSmooth_spec hS β).2.2.2 z hz, (drawCurveSmooth_spec hS γ).2.2.2 z hz]
  exact band_le hB β γ hε z hz

/-- **S78 at two draws.** Coefficients within `ε` give peak barcodes matched as in S78. -/
theorem drawCurveSmooth_peakBarcode_stable (hB : BasisPremise B lo hi knots deg)
    (hS : BasisSmooth B lo hi knots deg r) (hlh : lo ≤ hi) (β γ : ι → ℝ) {ε : ℝ}
    (hε : ∀ i, |β i - γ i| ≤ ε) (cl ch : Bool) :
    ∃ A₁ A₂ B₁ B₂ : Multiset (ℝ × Option ℝ),
      peakBarcode (drawCurveSmooth hS β).eval lo hi cl ch = A₁ + A₂ ∧
      peakBarcode (drawCurveSmooth hS γ).eval lo hi cl ch = B₁ + B₂ ∧
      Multiset.Rel (BarClose ε) A₁ B₁ ∧ (∀ x ∈ A₂, ∃ d, x.2 = some d ∧ x.1 - d ≤ 2 * ε) ∧
      (∀ y ∈ B₂, ∃ d, y.2 = some d ∧ y.1 - d ≤ 2 * ε) := by
  obtain ⟨n₁, x₁, h₁⟩ := drawCurveSmooth_admissible hS β hlh
  obtain ⟨n₂, x₂, h₂⟩ := drawCurveSmooth_admissible hS γ hlh
  exact peakBarcode_stable h₁ h₂ (drawCurveSmooth_band hB hS β γ hε) cl ch

/-- **S79a at two draws**, at a gate `g > 2ε`. -/
theorem drawCurveSmooth_peakCount_sandwich (hB : BasisPremise B lo hi knots deg)
    (hS : BasisSmooth B lo hi knots deg r) (hlh : lo ≤ hi) (β γ : ι → ℝ) {ε g : ℝ}
    (hε : ∀ i, |β i - γ i| ≤ ε) (cl ch : Bool) (hg : 2 * ε < g) :
    peakCount (drawCurveSmooth hS β).eval lo hi cl ch (g + 2 * ε) ≤
        peakCount (drawCurveSmooth hS γ).eval lo hi cl ch g ∧
      peakCount (drawCurveSmooth hS γ).eval lo hi cl ch g ≤
        peakCount (drawCurveSmooth hS β).eval lo hi cl ch (g - 2 * ε) := by
  obtain ⟨n₁, x₁, h₁⟩ := drawCurveSmooth_admissible hS β hlh
  obtain ⟨n₂, x₂, h₂⟩ := drawCurveSmooth_admissible hS γ hlh
  exact peakCount_sandwich h₁ h₂ (drawCurveSmooth_band hB hS β γ hε) cl ch hg

/-- **S80 on coefficients.** If a measure on draws gives mass at least `1 − α` to the coefficient
vectors within `ε` of `β̂`, it gives at least that mass to the draws whose peak count sits in the
sandwich around the fitted draw's, at every gate `g > 2ε`. -/
theorem confidence_draw {Ω : Type*} [MeasurableSpace Ω] (μ : MeasureTheory.Measure Ω)
    (hB : BasisPremise B lo hi knots deg) (hS : BasisSmooth B lo hi knots deg r) (hlh : lo ≤ hi)
    (β : Ω → ι → ℝ) (βh : ι → ℝ) {ε α g : ℝ} (cl ch : Bool) (hg : 2 * ε < g)
    (hband : ENNReal.ofReal (1 - α) ≤ μ {ω | ∀ i, |β ω i - βh i| ≤ ε}) :
    ENNReal.ofReal (1 - α) ≤ μ {ω |
      peakCount (drawCurveSmooth hS βh).eval lo hi cl ch (g + 2 * ε) ≤
        peakCount (drawCurveSmooth hS (β ω)).eval lo hi cl ch g ∧
      peakCount (drawCurveSmooth hS (β ω)).eval lo hi cl ch g ≤
        peakCount (drawCurveSmooth hS βh).eval lo hi cl ch (g - 2 * ε)} := by
  refine hband.trans (MeasureTheory.measure_mono fun ω hω => ?_)
  exact drawCurveSmooth_peakCount_sandwich hB hS hlh βh (β ω)
    (fun i => by rw [abs_sub_comm]; exact hω i) cl ch hg

/-- **S53 with S83 at a cubic draw.** Over cubic members agreeing to order 2, a draw whose
derivative is not identically zero has at most `#knots + 2` critical points inside its spans
that are not flat, given Rolle's theorem for continuous splines (`Rolle450`). -/
theorem drawCurveSmooth_critical_ncard_le (hR : ∀ m, 2 ≤ m → PiecewisePoly.Rolle450 m)
    (hS : BasisSmooth B lo hi knots 3 2) (β : ι → ℝ)
    (hD : ∃ x, (drawCurveSmooth hS β).derivCurve.eval x ≠ 0) :
    {x | x ∉ (drawCurveSmooth hS β).breaks ∧ derivative ((drawCurveSmooth hS β).piece x) ≠ 0 ∧
      (derivative ((drawCurveSmooth hS β).piece x)).eval x = 0}.ncard ≤
      (drawCurveSmooth hS β).breaks.card + 2 :=
  (drawCurveSmooth hS β).cubic_critical_ncard_le (PiecewisePoly.theorem453_cubic hR)
    (drawCurveSmooth_inSpace (by norm_num) hS β) hD

/-- **`BasisSmooth`'s witness:** the one-cell indicator of `[0, 1]`, which meets `BasisPremise` as
`indicatorBasis` of `StabilityOnDomain.lean`, has the constant `1` as its curve, smooth to every
order. -/
theorem basisSmooth_indicator (r : ℕ) :
    BasisSmooth (fun (_ : Fin 1) (x : ℝ) => if x ∈ Icc (0 : ℝ) 1 then (1 : ℝ) else 0) 0 1 {0, 1}
      0 r :=
  fun _ => ⟨PiecewisePoly.ofPoly (C 1), by simp [PiecewisePoly.ofPoly],
    fun x => by simp [PiecewisePoly.ofPoly], PiecewisePoly.ofPoly_agreeOrder _ r,
    fun x hx => by simp [PiecewisePoly.ofPoly, PiecewisePoly.eval, hx]⟩

end Spline
