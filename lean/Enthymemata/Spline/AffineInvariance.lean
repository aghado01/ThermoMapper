import Enthymemata.Spline.Features
import Enthymemata.BARS
import Mathlib.Topology.EMetricSpace.BoundedVariation
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic

/-!
# Invariance under an affine change of units, the remaining rows (S90, B8)

Statement S90 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`: under
`f ↦ g(x) = a·f((x − x₀)/s) + b` with `a, s > 0`,

* `eVariationOn_affine`: the total variation over the mapped window is multiplied by `a`;
  `eVariationOn_comp_monotone`: it is unchanged by any increasing map of `x`;
* `levelWidth_affine`: the width of a superlevel set, the level mapped with the curve, is
  multiplied by `s`, so a span's width at its drop level is;
* `hasDerivAt_affine_unit`, `arcLength_affine`, `curvature_affine`: with one shared unit, `a = s`,
  the slope is kept, so arc length is multiplied by `s`, and the second derivative, hence the
  geometric curvature `f″/(1 + f′²)^{3/2}`, is divided by `s`.

Prominence and the gate are S72.
-/

open Set MeasureTheory

namespace Spline

/-- **S90, total variation under any increasing map of `x`.** -/
theorem eVariationOn_comp_monotone {F : ℝ → ℝ} {φ : ℝ → ℝ} {t : Set ℝ} (hφ : MonotoneOn φ t) :
    eVariationOn (F ∘ φ) t = eVariationOn F (φ '' t) :=
  eVariationOn.comp_eq_of_monotoneOn F φ hφ

/-- Total variation is multiplied by a positive factor, and unchanged by a shift of values. -/
theorem eVariationOn_mul_add (F : ℝ → ℝ) {a : ℝ} (ha : 0 < a) (b : ℝ) (t : Set ℝ) :
    eVariationOn (fun x => a * F x + b) t = ENNReal.ofReal a * eVariationOn F t := by
  unfold eVariationOn
  rw [ENNReal.mul_iSup]
  refine iSup_congr fun p => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [edist_dist, edist_dist, Real.dist_eq, Real.dist_eq,
    show a * F (p.2.1 (i + 1)) + b - (a * F (p.2.1 i) + b) =
      a * (F (p.2.1 (i + 1)) - F (p.2.1 i)) by ring,
    abs_mul, abs_of_pos ha, ENNReal.ofReal_mul ha.le]

/-- The affine map of the window `[lo, hi]` onto `[x₀ + s·lo, x₀ + s·hi]`, backwards. -/
theorem image_unit_Icc {x₀ s lo hi : ℝ} (hs : 0 < s) :
    (fun x => (x - x₀) / s) '' Icc (x₀ + s * lo) (x₀ + s * hi) = Icc lo hi := by
  ext u
  constructor
  · rintro ⟨x, hx, rfl⟩
    constructor
    · rw [le_div_iff₀ hs]; nlinarith [hx.1]
    · rw [div_le_iff₀ hs]; nlinarith [hx.2]
  · intro hu
    refine ⟨x₀ + s * u, ⟨by nlinarith [hu.1], by nlinarith [hu.2]⟩, by field_simp; ring⟩

/-- **S90, total variation.** Under `g(x) = a·f((x − x₀)/s) + b`, `a, s > 0`, the total variation
over the mapped window is `a` times that of `f` over the window. -/
theorem eVariationOn_affine (F : ℝ → ℝ) {a b x₀ s lo hi : ℝ} (ha : 0 < a) (hs : 0 < s) :
    eVariationOn (fun x => a * F ((x - x₀) / s) + b) (Icc (x₀ + s * lo) (x₀ + s * hi)) =
      ENNReal.ofReal a * eVariationOn F (Icc lo hi) := by
  have hmono : MonotoneOn (fun x : ℝ => (x - x₀) / s) (Icc (x₀ + s * lo) (x₀ + s * hi)) :=
    fun x _ y _ hxy => div_le_div_of_nonneg_right (by linarith) hs.le
  have := eVariationOn_comp_monotone (F := fun u => a * F u + b) hmono
  simp only [Function.comp_def] at this
  rw [this, image_unit_Icc hs, eVariationOn_mul_add F ha]

/-- **S90, width at a drop level.** The superlevel set of `g` over the mapped window, at the level
mapped with the curve, is `s` times as wide: so is a span's width at its drop level. -/
theorem levelWidth_affine (F : ℝ → ℝ) {a b x₀ s lo hi ℓ : ℝ} (ha : 0 < a) (hs : 0 < s) :
    BARS.levelWidth (fun x => a * F ((x - x₀) / s) + b) (x₀ + s * lo) (x₀ + s * hi) (a * ℓ + b) =
      s * BARS.levelWidth F lo hi ℓ := by
  unfold BARS.levelWidth
  have hset : {x ∈ Icc (x₀ + s * lo) (x₀ + s * hi) | a * ℓ + b ≤ a * F ((x - x₀) / s) + b} =
      (fun x => x + -x₀) ⁻¹' ((fun u => s⁻¹ * u) ⁻¹' {u ∈ Icc lo hi | ℓ ≤ F u}) := by
    ext x
    simp only [mem_setOf_eq, mem_preimage, mem_Icc]
    have hu : s⁻¹ * (x + -x₀) = (x - x₀) / s := by field_simp; ring
    rw [hu]
    constructor
    · rintro ⟨⟨h1, h2⟩, h3⟩
      refine ⟨⟨by rw [le_div_iff₀ hs]; nlinarith, by rw [div_le_iff₀ hs]; nlinarith⟩, ?_⟩
      nlinarith
    · rintro ⟨⟨h1, h2⟩, h3⟩
      rw [le_div_iff₀ hs] at h1
      rw [div_le_iff₀ hs] at h2
      exact ⟨⟨by nlinarith, by nlinarith⟩, by nlinarith⟩
  rw [hset, measure_preimage_add_right, Real.volume_preimage_mul_left (inv_ne_zero hs.ne'),
    inv_inv, abs_of_pos hs, ENNReal.toReal_mul, ENNReal.toReal_ofReal hs.le]

/-- **S90, one shared unit.** With `a = s` the slope is kept: `g′(x₀ + s·u) = f′(u)`. -/
theorem hasDerivAt_affine_unit {F : ℝ → ℝ} {F' b x₀ s u : ℝ} (hs : 0 < s)
    (hF : HasDerivAt F F' u) :
    HasDerivAt (fun x => s * F ((x - x₀) / s) + b) F' (x₀ + s * u) := by
  have := PiecewisePoly.hasDerivAt_affine (A := s) (B := b) (x₀ := x₀) hs hF
  rwa [show s * (F' * (1 / s)) = F' by field_simp] at this

/-- **S90, arc length.** With `a = s`, so that `g′(x) = f′((x − x₀)/s)`, the arc length over the
mapped window is `s` times the arc length over the window. -/
theorem arcLength_affine (F' : ℝ → ℝ) {x₀ s lo hi : ℝ} (hs : 0 < s) :
    ∫ x in (x₀ + s * lo)..(x₀ + s * hi), Real.sqrt (1 + F' ((x - x₀) / s) ^ 2) =
      s * ∫ u in lo..hi, Real.sqrt (1 + F' u ^ 2) := by
  have h := intervalIntegral.integral_comp_div_sub (f := fun u => Real.sqrt (1 + F' u ^ 2))
    (a := x₀ + s * lo) (b := x₀ + s * hi) hs.ne' (x₀ / s)
  have e1 : (x₀ + s * lo) / s - x₀ / s = lo := by field_simp; ring
  have e2 : (x₀ + s * hi) / s - x₀ / s = hi := by field_simp; ring
  rw [e1, e2, smul_eq_mul] at h
  rw [← h]
  refine intervalIntegral.integral_congr fun x _ => ?_
  congr 3
  field_simp

/-- The geometric curvature `f″/(1 + f′²)^{3/2}`. -/
noncomputable def curvature (f1 f2 : ℝ) : ℝ := f2 / (1 + f1 ^ 2) ^ ((3 : ℝ) / 2)

/-- **S90, curvature.** With `a = s` the slope is kept and the second derivative divided by `s`
(`hasDerivAt_affine` with `A = 1` on `f′`), so the curvature is divided by `s`. -/
theorem curvature_affine (f1 f2 : ℝ) {s : ℝ} (hs : 0 < s) :
    curvature f1 (f2 * (1 / s)) = curvature f1 f2 / s := by
  unfold curvature
  field_simp

end Spline
