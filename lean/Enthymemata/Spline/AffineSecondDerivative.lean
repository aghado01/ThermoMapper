import Enthymemata.Spline.AffineInvariance

/-!
# The second derivative under the affine map, as one statement (S122)

Statement S122 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`: S90's
`hasDerivAt_affine_unit` and `curvature_affine` joined on `g(x) = s·f((x − x₀)/s) + b`. Near
`x₀ + s·u` the derivative of `g` is `x ↦ f′((x − x₀)/s)`, whose derivative at `x₀ + s·u` is
`f″(u)/s`; so the slope is kept and the curvature is divided by `s`.

* `affine_second_deriv` (S122).
* `affine_second_deriv_witness`: the parabola `f(v) = v²`, where `g″ = 2/s`.
-/

open Filter Topology

namespace Spline

/-- **S122.** Let `f` have derivative `f′(v)` at every `v` near `u`, and `f′` have derivative `f₂`
at `u`. For `g(x) = s·f((x − x₀)/s) + b` with `s > 0`: near `x₀ + s·u`, `g` has derivative
`f′((x − x₀)/s)`; that derivative has derivative `f₂/s` at `x₀ + s·u` and equals `f′(u)` there;
and the curvature of `g` at `x₀ + s·u` is that of `f` at `u` divided by `s`. -/
theorem affine_second_deriv {F F' : ℝ → ℝ} {F₂ b x₀ s u : ℝ} (hs : 0 < s)
    (hF : ∀ᶠ v in 𝓝 u, HasDerivAt F (F' v) v) (hF' : HasDerivAt F' F₂ u) :
    (∀ᶠ x in 𝓝 (x₀ + s * u),
        HasDerivAt (fun x => s * F ((x - x₀) / s) + b) (F' ((x - x₀) / s)) x) ∧
      HasDerivAt (fun x => F' ((x - x₀) / s)) (F₂ / s) (x₀ + s * u) ∧
      F' ((x₀ + s * u - x₀) / s) = F' u ∧
      curvature (F' u) (F₂ / s) = curvature (F' u) F₂ / s := by
  have hφu : (x₀ + s * u - x₀) / s = u := by field_simp; ring
  have hφ : HasDerivAt (fun x => (x - x₀) / s) (1 / s) (x₀ + s * u) := by
    simpa using ((hasDerivAt_id (x₀ + s * u)).sub_const x₀).div_const s
  have htend : Tendsto (fun x => (x - x₀) / s) (𝓝 (x₀ + s * u)) (𝓝 u) := by
    have := hφ.continuousAt.tendsto
    rwa [hφu] at this
  refine ⟨?_, ?_, by rw [hφu], ?_⟩
  · filter_upwards [htend.eventually hF] with x hx
    have h := hasDerivAt_affine_unit (b := b) (x₀ := x₀) hs hx
    rwa [show x₀ + s * ((x - x₀) / s) = x by field_simp; ring] at h
  · have hF'' : HasDerivAt F' F₂ ((x₀ + s * u - x₀) / s) := by rw [hφu]; exact hF'
    have h := hF''.comp (x₀ + s * u) hφ
    rwa [show F₂ * (1 / s) = F₂ / s by ring] at h
  · rw [show F₂ / s = F₂ * (1 / s) by ring]
    exact curvature_affine (F' u) F₂ hs

/-- **S122's witness.** The parabola `f(v) = v²` with `f′(v) = 2v` and `f″ = 2`: `g` has second
derivative `2/s` at every `x₀ + s·u`. -/
theorem affine_second_deriv_witness {b x₀ s u : ℝ} (hs : 0 < s) :
    HasDerivAt (fun x => (fun v : ℝ => 2 * v) ((x - x₀) / s)) (2 / s) (x₀ + s * u) ∧
      ∀ᶠ x in 𝓝 (x₀ + s * u),
        HasDerivAt (fun x => s * ((x - x₀) / s) ^ 2 + b) (2 * ((x - x₀) / s)) x := by
  have hF : ∀ᶠ v in 𝓝 u, HasDerivAt (fun v : ℝ => v ^ 2) (2 * v) v :=
    Eventually.of_forall fun v => by simpa using hasDerivAt_pow 2 v
  have hF' : HasDerivAt (fun v : ℝ => 2 * v) 2 u := by
    simpa using (hasDerivAt_id u).const_mul 2
  obtain ⟨h1, h2, -, -⟩ := affine_second_deriv (b := b) (x₀ := x₀) hs hF hF'
  exact ⟨h2, h1⟩

end Spline
