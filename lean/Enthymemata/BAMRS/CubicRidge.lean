import Enthymemata.BARS.CountInstability
import Enthymemata.BARS.CubicFold
import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Data.Set.Card

/-!
# The ridge on a bicubic cell, and its folds (S57)

Statement S57 of `issues/lean/free-knot-spline-statements-brief.md` (Tier 1's ridge births and
ends). On one cell, `∂_T f = A(θ)u² + B(θ)u + C(θ)` with `A`, `B`, `C` polynomials in `θ` of degree
at most 3, and `Δ = B² − 4AC` (`discrimPoly`). At each `θ` this is S48's cubic in `u`
(`BARS.cubicOf`, `BARS.quadOf`).

* `natDegree_discrimPoly_le` (a): `Δ` has degree at most 6.
* `quadOf_eq_zero_iff_branches`, `secondDeriv_ridge`, `secondDeriv_valley`,
  `ridge_isStrictLocalMax`, `valley_isStrictLocalMin` (b): where `A ≠ 0` and `Δ > 0` the
  stationary points along `T` are `(−B ∓ √Δ)/(2A)`, where `∂_u∂_T f = ∓√Δ`; the ridge is the
  branch `(−B − √Δ)/(2A)` whatever the sign of `A`, a strict maximum along `T`, and the other is
  the valley. Where `Δ < 0` there is neither (`BARS.quadOf_ne_zero`).
* `hasDerivAt_ridgeBranch` (c): each branch is differentiable, with slope
  `−∂_θ∂_T f / ∂²_T f`. Proved by implicit differentiation of `∂_T f(θ, u(θ)) = 0`.
* `fold_identity` (d): where `A ≠ 0` and `Δ = 0`, `Δ′ = −4A·∂_θ∂_T f` at the double root
  `u* = −B/(2A)`.
* `discrimPoly_sign_split` (e): at a simple root of `Δ` the sign of `Δ` changes, so the pair
  exists on exactly one side: a transversal fold.
* `root_not_fold` (f): `(u − ½)² − (θ − ½)²` has `Δ = 4(θ − ½)²`, a double root at `½`, and two
  stationary points on both sides of it.
* `interiorStationary_ncard_eventually`, `exceptional_finite` (g): the number of stationary points
  strictly inside the span is locally constant in `θ` away from the roots of `A`, of `Δ`, and of
  `∂_T f` at the span's two ends; unless one of those four polynomials is zero, they are finitely
  many. So a ridge's ends on a cell are its folds and its exits.
-/

open Set Filter Topology Polynomial BARS

namespace BAMRS

/-- The discriminant `B² − 4AC` as a polynomial in `θ`. -/
noncomputable def discrimPoly (A B C : ℝ[X]) : ℝ[X] := B ^ 2 - Polynomial.C 4 * A * C

theorem eval_discrimPoly (A B C : ℝ[X]) (θ : ℝ) :
    (discrimPoly A B C).eval θ = discrim (A.eval θ) (B.eval θ) (C.eval θ) := by
  simp [discrimPoly, discrim]

/-- **S57a.** With `A`, `B`, `C` of degree at most 3, `Δ` has degree at most 6. -/
theorem natDegree_discrimPoly_le {A B C : ℝ[X]} (hA : A.natDegree ≤ 3) (hB : B.natDegree ≤ 3)
    (hC : C.natDegree ≤ 3) : (discrimPoly A B C).natDegree ≤ 6 := by
  refine (natDegree_sub_le _ _).trans (max_le ?_ ?_)
  · exact (natDegree_pow_le).trans (by omega)
  · refine (natDegree_mul_le).trans ?_
    have := natDegree_mul_le (p := Polynomial.C (4 : ℝ)) (q := A)
    rw [natDegree_C, zero_add] at this
    omega

/-! ### (b) The two branches at one `θ` -/

/-- The ridge branch `(−B − √Δ)/(2A)`. -/
noncomputable def ridgePt (A B C : ℝ) : ℝ := (-B - Real.sqrt (discrim A B C)) / (2 * A)

/-- The valley branch `(−B + √Δ)/(2A)`. -/
noncomputable def valleyPt (A B C : ℝ) : ℝ := (-B + Real.sqrt (discrim A B C)) / (2 * A)

/-- **S57b.** With `A ≠ 0` and `Δ ≥ 0`, the stationary points along `T` are the two branches. -/
theorem quadOf_eq_zero_iff_branches {A B C : ℝ} (hA : A ≠ 0) (hΔ : 0 ≤ discrim A B C) (u : ℝ) :
    quadOf A B C u = 0 ↔ u = ridgePt A B C ∨ u = valleyPt A B C := by
  rw [show quadOf A B C u = A * (u * u) + B * u + C by simp only [quadOf]; ring,
    quadratic_eq_zero_iff hA (Real.mul_self_sqrt hΔ).symm u, or_comm]
  rfl

/-- **S57b.** At the ridge, `∂_u∂_T f = 2Au + B = −√Δ`. -/
theorem secondDeriv_ridge {A B C : ℝ} (hA : A ≠ 0) :
    2 * A * ridgePt A B C + B = -Real.sqrt (discrim A B C) := by
  simp only [ridgePt]; field_simp; ring

/-- **S57b.** At the valley, `∂_u∂_T f = √Δ`. -/
theorem secondDeriv_valley {A B C : ℝ} (hA : A ≠ 0) :
    2 * A * valleyPt A B C + B = Real.sqrt (discrim A B C) := by
  simp only [valleyPt]; field_simp; ring

/-- `f′` factored about the ridge: `(u − u_r)·(A(u − u_r) − √Δ)`. -/
theorem quadOf_eq_ridge_factor {A B C : ℝ} (hA : A ≠ 0) (hΔ : 0 ≤ discrim A B C) (u : ℝ) :
    quadOf A B C u =
      (u - ridgePt A B C) * (A * (u - ridgePt A B C) - Real.sqrt (discrim A B C)) := by
  have hroot := (quadOf_eq_zero_iff_branches hA hΔ (ridgePt A B C)).2 (Or.inl rfl)
  have hr := secondDeriv_ridge (B := B) (C := C) hA
  simp only [quadOf] at hroot ⊢
  linear_combination (u - ridgePt A B C) * hr + hroot

/-- `f′` factored about the valley: `(u − u_v)·(A(u − u_v) + √Δ)`. -/
theorem quadOf_eq_valley_factor {A B C : ℝ} (hA : A ≠ 0) (hΔ : 0 ≤ discrim A B C) (u : ℝ) :
    quadOf A B C u =
      (u - valleyPt A B C) * (A * (u - valleyPt A B C) + Real.sqrt (discrim A B C)) := by
  have hroot := (quadOf_eq_zero_iff_branches hA hΔ (valleyPt A B C)).2 (Or.inr rfl)
  have hv := secondDeriv_valley (B := B) (C := C) hA
  simp only [quadOf] at hroot ⊢
  linear_combination (u - valleyPt A B C) * hv + hroot

theorem continuous_cubicOf (A B C d : ℝ) : Continuous (cubicOf A B C d) :=
  continuous_iff_continuousAt.2 fun u => (hasDerivAt_cubicOf A B C d u).continuousAt

/-- A sign condition on `f′` over an open interval gives strict monotonicity of the cubic. -/
theorem cubicOf_strictMonoOn {A B C d a b : ℝ} (h : ∀ u ∈ Ioo a b, 0 < quadOf A B C u) :
    StrictMonoOn (cubicOf A B C d) (Icc a b) :=
  strictMonoOn_of_deriv_pos (convex_Icc a b) (continuous_cubicOf A B C d).continuousOn
    fun u hu => by
      rw [interior_Icc] at hu
      rw [(hasDerivAt_cubicOf A B C d u).deriv]; exact h u hu

theorem cubicOf_strictAntiOn {A B C d a b : ℝ} (h : ∀ u ∈ Ioo a b, quadOf A B C u < 0) :
    StrictAntiOn (cubicOf A B C d) (Icc a b) :=
  strictAntiOn_of_deriv_neg (convex_Icc a b) (continuous_cubicOf A B C d).continuousOn
    fun u hu => by
      rw [interior_Icc] at hu
      rw [(hasDerivAt_cubicOf A B C d u).deriv]; exact h u hu

/-- **S57b.** The ridge branch is a strict maximum along `T`, whatever the sign of `A`. -/
theorem ridge_isStrictLocalMax {A B C : ℝ} (hA : A ≠ 0) (hΔ : 0 < discrim A B C) (d : ℝ) :
    IsStrictLocalMax (cubicOf A B C d) (ridgePt A B C) := by
  set r := ridgePt A B C
  set s := Real.sqrt (discrim A B C)
  have hs : 0 < s := Real.sqrt_pos.2 hΔ
  have hApos : 0 < |A| := abs_pos.2 hA
  set h := s / (2 * |A|)
  have hh : 0 < h := by positivity
  have hsmall : ∀ u, |u - r| ≤ h → A * (u - r) - s < 0 := fun u hu => by
    have : |A * (u - r)| ≤ s / 2 := by
      rw [abs_mul]
      calc |A| * |u - r| ≤ |A| * h := mul_le_mul_of_nonneg_left hu hApos.le
        _ = s / 2 := by simp only [h]; field_simp
    linarith [le_abs_self (A * (u - r))]
  refine isStrictLocalMax_of_strictMonoOn_strictAntiOn (c := r - h) (d := r + h)
    (by linarith) (by linarith) (cubicOf_strictMonoOn fun u hu => ?_)
    (cubicOf_strictAntiOn fun u hu => ?_)
  · rw [quadOf_eq_ridge_factor hA hΔ.le]
    have h1 : u - r < 0 := by linarith [hu.2]
    have h2 := hsmall u (by rw [abs_le]; constructor <;> linarith [hu.1, hu.2])
    nlinarith
  · rw [quadOf_eq_ridge_factor hA hΔ.le]
    have h1 : 0 < u - r := by linarith [hu.1]
    have h2 := hsmall u (by rw [abs_le]; constructor <;> linarith [hu.1, hu.2])
    nlinarith

/-- **S57b.** The other branch is the valley: a strict minimum along `T`. -/
theorem valley_isStrictLocalMin {A B C : ℝ} (hA : A ≠ 0) (hΔ : 0 < discrim A B C) (d : ℝ) :
    IsStrictLocalMax (fun u => -cubicOf A B C d u) (valleyPt A B C) := by
  set v := valleyPt A B C
  set s := Real.sqrt (discrim A B C)
  have hs : 0 < s := Real.sqrt_pos.2 hΔ
  have hApos : 0 < |A| := abs_pos.2 hA
  set h := s / (2 * |A|)
  have hh : 0 < h := by positivity
  have hsmall : ∀ u, |u - v| ≤ h → 0 < A * (u - v) + s := fun u hu => by
    have : |A * (u - v)| ≤ s / 2 := by
      rw [abs_mul]
      calc |A| * |u - v| ≤ |A| * h := mul_le_mul_of_nonneg_left hu hApos.le
        _ = s / 2 := by simp only [h]; field_simp
    linarith [neg_abs_le (A * (u - v))]
  have hneg : ∀ {a b : ℝ}, StrictAntiOn (cubicOf A B C d) (Icc a b) →
      StrictMonoOn (fun u => -cubicOf A B C d u) (Icc a b) := fun h x hx y hy hxy =>
    neg_lt_neg (h hx hy hxy)
  have hneg' : ∀ {a b : ℝ}, StrictMonoOn (cubicOf A B C d) (Icc a b) →
      StrictAntiOn (fun u => -cubicOf A B C d u) (Icc a b) := fun h x hx y hy hxy =>
    neg_lt_neg (h hx hy hxy)
  refine isStrictLocalMax_of_strictMonoOn_strictAntiOn (c := v - h) (d := v + h)
    (by linarith) (by linarith) (hneg (cubicOf_strictAntiOn fun u hu => ?_))
    (hneg' (cubicOf_strictMonoOn fun u hu => ?_))
  · rw [quadOf_eq_valley_factor hA hΔ.le]
    have h1 : u - v < 0 := by linarith [hu.2]
    have h2 := hsmall u (by rw [abs_le]; constructor <;> linarith [hu.1, hu.2])
    nlinarith
  · rw [quadOf_eq_valley_factor hA hΔ.le]
    have h1 : 0 < u - v := by linarith [hu.1]
    have h2 := hsmall u (by rw [abs_le]; constructor <;> linarith [hu.1, hu.2])
    nlinarith

/-! ### (c) The branch moves with `θ` -/

/-- The ridge branch as a function of `θ`. -/
noncomputable def ridgeBranch (A B C : ℝ[X]) (θ : ℝ) : ℝ :=
  ridgePt (A.eval θ) (B.eval θ) (C.eval θ)

/-- `∂_T f` along a curve `u(θ)`. -/
noncomputable def gAlong (A B C : ℝ[X]) (u : ℝ → ℝ) (θ : ℝ) : ℝ :=
  quadOf (A.eval θ) (B.eval θ) (C.eval θ) (u θ)

/-- **S57c.** Where `A ≠ 0` and `Δ > 0`, the ridge branch is differentiable, with slope
`−∂_θ∂_T f / ∂²_T f`. -/
theorem hasDerivAt_ridgeBranch {A B C : ℝ[X]} {θ : ℝ} (hA : A.eval θ ≠ 0)
    (hΔ : 0 < (discrimPoly A B C).eval θ) :
    HasDerivAt (ridgeBranch A B C)
      (-(quadOf ((derivative A).eval θ) ((derivative B).eval θ) ((derivative C).eval θ)
          (ridgeBranch A B C θ)) /
        (2 * A.eval θ * ridgeBranch A B C θ + B.eval θ)) θ := by
  -- Differentiability from the formula.
  have hΔ' : 0 < discrim (A.eval θ) (B.eval θ) (C.eval θ) := by rwa [← eval_discrimPoly]
  have hsq : HasDerivAt (fun t => Real.sqrt ((discrimPoly A B C).eval t))
      ((derivative (discrimPoly A B C)).eval θ / (2 * Real.sqrt ((discrimPoly A B C).eval θ))) θ :=
    ((discrimPoly A B C).hasDerivAt θ).sqrt hΔ.ne'
  have hnum := ((B.hasDerivAt θ).neg).sub hsq
  have hden := (A.hasDerivAt θ).const_mul 2
  obtain ⟨u', hu⟩ : ∃ u', HasDerivAt (ridgeBranch A B C) u' θ :=
    ⟨_, (hnum.div hden (mul_ne_zero two_ne_zero hA)).congr_of_eventuallyEq
      (Eventually.of_forall fun t => by simp [ridgeBranch, ridgePt, eval_discrimPoly])⟩
  -- Implicit differentiation of `∂_T f(θ, u(θ)) = 0`.
  have hzero : gAlong A B C (ridgeBranch A B C) =ᶠ[𝓝 θ] fun _ => 0 := by
    have hAev : ∀ᶠ t in 𝓝 θ, A.eval t ≠ 0 := A.continuous.continuousAt.eventually_ne hA
    have hΔev : ∀ᶠ t in 𝓝 θ, 0 < (discrimPoly A B C).eval t :=
      continuousAt_const.eventually_lt (discrimPoly A B C).continuous.continuousAt hΔ
    filter_upwards [hAev, hΔev] with t ht hΔt
    rw [eval_discrimPoly] at hΔt
    exact (quadOf_eq_zero_iff_branches ht hΔt.le _).2 (Or.inl rfl)
  have hG : HasDerivAt (gAlong A B C (ridgeBranch A B C))
      ((derivative A).eval θ * (ridgeBranch A B C θ * ridgeBranch A B C θ) +
          A.eval θ * (u' * ridgeBranch A B C θ + ridgeBranch A B C θ * u') +
        ((derivative B).eval θ * ridgeBranch A B C θ + B.eval θ * u') +
          (derivative C).eval θ) θ := by
    have h1 := (A.hasDerivAt θ).mul (hu.mul hu)
    have h2 := (B.hasDerivAt θ).mul hu
    have h3 := (h1.add h2).add (C.hasDerivAt θ)
    refine h3.congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)
    simp [gAlong, quadOf, sq]
  have h0 : HasDerivAt (gAlong A B C (ridgeBranch A B C)) 0 θ :=
    (hasDerivAt_const θ (0 : ℝ)).congr_of_eventuallyEq hzero
  have huniq := hG.unique h0
  have hden2 : 2 * A.eval θ * ridgeBranch A B C θ + B.eval θ ≠ 0 := by
    rw [ridgeBranch, secondDeriv_ridge hA]
    exact neg_ne_zero.2 (Real.sqrt_pos.2 hΔ').ne'
  have : u' = -(quadOf ((derivative A).eval θ) ((derivative B).eval θ) ((derivative C).eval θ)
      (ridgeBranch A B C θ)) / (2 * A.eval θ * ridgeBranch A B C θ + B.eval θ) := by
    rw [eq_div_iff hden2]
    simp only [quadOf]
    linear_combination huniq
  rw [← this]
  exact hu

/-! ### (d), (e), (f) Folds -/

/-- **S57d.** The fold identity: where `A ≠ 0` and `Δ = 0`, `Δ′ = −4A·∂_θ∂_T f` at the double
root `u* = −B/(2A)`. -/
theorem fold_identity {A B C : ℝ[X]} {θ : ℝ} (hA : A.eval θ ≠ 0)
    (hΔ : (discrimPoly A B C).eval θ = 0) :
    (derivative (discrimPoly A B C)).eval θ =
      -4 * A.eval θ * quadOf ((derivative A).eval θ) ((derivative B).eval θ)
        ((derivative C).eval θ) (vertex (A.eval θ) (B.eval θ)) := by
  rw [eval_discrimPoly] at hΔ
  simp only [discrimPoly, derivative_sub, derivative_pow, derivative_mul, derivative_C,
    zero_mul, zero_add, eval_sub, eval_mul, eval_pow, eval_C, eval_add, quadOf, vertex,
    discrim] at hΔ ⊢
  field_simp
  linear_combination (4 : ℝ) * (derivative A).eval θ * hΔ

/-- **S57e.** At a simple root of `Δ` the sign of `Δ` changes: with `Δ′ > 0`, negative just
before and positive just after; so with `A ≠ 0` the pair of stationary points exists on exactly
one side (S57b, S48). -/
theorem discrimPoly_sign_split {A B C : ℝ[X]} {θ : ℝ} (hΔ : (discrimPoly A B C).eval θ = 0)
    (hd : 0 < (derivative (discrimPoly A B C)).eval θ) :
    ∃ δ > 0, (∀ t ∈ Ioo θ (θ + δ), 0 < (discrimPoly A B C).eval t) ∧
      ∀ t ∈ Ioo (θ - δ) θ, (discrimPoly A B C).eval t < 0 := by
  have hev : ∀ᶠ t in 𝓝 θ, 0 < (derivative (discrimPoly A B C)).eval t :=
    continuousAt_const.eventually_lt (derivative (discrimPoly A B C)).continuous.continuousAt hd
  obtain ⟨δ, hδ, hball⟩ := Metric.eventually_nhds_iff.1 hev
  have hmono : StrictMonoOn (fun t => (discrimPoly A B C).eval t) (Icc (θ - δ / 2) (θ + δ / 2)) :=
    strictMonoOn_of_derivative_pos _ fun t ht => hball (by
      rw [Real.dist_eq, abs_lt]; constructor <;> linarith [ht.1, ht.2])
  refine ⟨δ / 2, by positivity, fun t ht => ?_, fun t ht => ?_⟩
  · have := hmono ⟨by linarith, le_rfl.trans (by linarith)⟩ ⟨by linarith [ht.1], ht.2.le⟩ ht.1
    simp only at this; linarith
  · have := hmono ⟨ht.1.le, by linarith [ht.2]⟩ ⟨by linarith, by linarith⟩ ht.2
    simp only at this; linarith

/-- **S57e**, the other sign: with `Δ′ < 0`, positive just before and negative just after. -/
theorem discrimPoly_sign_split_neg {A B C : ℝ[X]} {θ : ℝ} (hΔ : (discrimPoly A B C).eval θ = 0)
    (hd : (derivative (discrimPoly A B C)).eval θ < 0) :
    ∃ δ > 0, (∀ t ∈ Ioo θ (θ + δ), (discrimPoly A B C).eval t < 0) ∧
      ∀ t ∈ Ioo (θ - δ) θ, 0 < (discrimPoly A B C).eval t := by
  have hev : ∀ᶠ t in 𝓝 θ, (derivative (discrimPoly A B C)).eval t < 0 :=
    (derivative (discrimPoly A B C)).continuous.continuousAt.eventually_lt continuousAt_const hd
  obtain ⟨δ, hδ, hball⟩ := Metric.eventually_nhds_iff.1 hev
  have hanti : StrictAntiOn (fun t => (discrimPoly A B C).eval t)
      (Icc (θ - δ / 2) (θ + δ / 2)) :=
    strictAntiOn_of_derivative_neg _ fun t ht => hball (by
      rw [Real.dist_eq, abs_lt]; constructor <;> linarith [ht.1, ht.2])
  refine ⟨δ / 2, by positivity, fun t ht => ?_, fun t ht => ?_⟩
  · have := hanti ⟨by linarith, le_rfl.trans (by linarith)⟩ ⟨by linarith [ht.1], ht.2.le⟩ ht.1
    simp only at this; linarith
  · have := hanti ⟨ht.1.le, by linarith [ht.2]⟩ ⟨by linarith, by linarith⟩ ht.2
    simp only at this; linarith

/-- **S57f.** A root of `Δ` need not be a fold: for `(u − ½)² − (θ − ½)²`, that is `A = 1`,
`B = −1`, `C = ¼ − (θ − ½)²`, `Δ = 4(θ − ½)²` has a double root at `½`, and on both sides of it
`u = θ` and `u = 1 − θ` are two distinct stationary points. -/
theorem root_not_fold (θ : ℝ) :
    discrim 1 (-1) (1 / 4 - (θ - 1 / 2) ^ 2) = 4 * (θ - 1 / 2) ^ 2 ∧
      quadOf 1 (-1) (1 / 4 - (θ - 1 / 2) ^ 2) θ = 0 ∧
      quadOf 1 (-1) (1 / 4 - (θ - 1 / 2) ^ 2) (1 - θ) = 0 ∧ (θ ≠ 1 / 2 → θ ≠ 1 - θ) := by
  refine ⟨by simp only [discrim]; ring, by simp only [quadOf]; ring, by simp only [quadOf]; ring,
    fun h h' => h (by linarith)⟩

/-! ### (g) Exits and folds bound the ridge on a cell -/

/-- The stationary points along `T` strictly inside the span `(u₀, u₁)`, at `θ`. -/
def interiorStationary (A B C : ℝ[X]) (u₀ u₁ θ : ℝ) : Set ℝ :=
  {u | u ∈ Ioo u₀ u₁ ∧ quadOf (A.eval θ) (B.eval θ) (C.eval θ) u = 0}

theorem ncard_pair_inter {p q : ℝ} (hpq : p ≠ q) (S : Set ℝ) [DecidablePred (· ∈ S)] :
    ({u | (u = p ∨ u = q) ∧ u ∈ S} : Set ℝ).ncard =
      (if p ∈ S then 1 else 0) + (if q ∈ S then 1 else 0) := by
  by_cases hp : p ∈ S <;> by_cases hq : q ∈ S
  · rw [show {u | (u = p ∨ u = q) ∧ u ∈ S} = ({p, q} : Set ℝ) by
      ext u; simp only [mem_setOf_eq, mem_insert_iff, mem_singleton_iff]
      constructor
      · exact fun h => h.1
      · rintro (rfl | rfl) <;> simp [hp, hq]]
    simp [hp, hq, ncard_pair hpq]
  · rw [show {u | (u = p ∨ u = q) ∧ u ∈ S} = ({p} : Set ℝ) by
      ext u; simp only [mem_setOf_eq, mem_singleton_iff]
      constructor
      · rintro ⟨rfl | rfl, h⟩
        · rfl
        · exact absurd h hq
      · rintro rfl; exact ⟨Or.inl rfl, hp⟩]
    simp [hp, hq]
  · rw [show {u | (u = p ∨ u = q) ∧ u ∈ S} = ({q} : Set ℝ) by
      ext u; simp only [mem_setOf_eq, mem_singleton_iff]
      constructor
      · rintro ⟨rfl | rfl, h⟩
        · exact absurd h hp
        · rfl
      · rintro rfl; exact ⟨Or.inr rfl, hq⟩]
    simp [hp, hq]
  · rw [show {u | (u = p ∨ u = q) ∧ u ∈ S} = (∅ : Set ℝ) by
      ext u; simp only [mem_setOf_eq, mem_empty_iff_false, iff_false]
      rintro ⟨rfl | rfl, h⟩
      · exact hp h
      · exact hq h]
    simp [hp, hq]

/-- A continuous point that avoids both ends of `[u₀, u₁]` keeps its membership in `(u₀, u₁)`
nearby. -/
theorem eventually_mem_Ioo_iff {r : ℝ → ℝ} {θ u₀ u₁ : ℝ} (hr : ContinuousAt r θ)
    (h0 : r θ ≠ u₀) (h1 : r θ ≠ u₁) : ∀ᶠ t in 𝓝 θ, (r t ∈ Ioo u₀ u₁ ↔ r θ ∈ Ioo u₀ u₁) := by
  by_cases hin : r θ ∈ Ioo u₀ u₁
  · filter_upwards [hr.preimage_mem_nhds (Ioo_mem_nhds hin.1 hin.2)] with t ht
    exact iff_of_true ht hin
  · have hout : r θ ∉ Icc u₀ u₁ := fun h => hin ⟨lt_of_le_of_ne h.1 (Ne.symm h0),
      lt_of_le_of_ne h.2 h1⟩
    filter_upwards [hr.preimage_mem_nhds (isClosed_Icc.isOpen_compl.mem_nhds hout)] with t ht
    exact iff_of_false (fun h => ht (Ioo_subset_Icc_self h)) hin

theorem continuousAt_branches {A B C : ℝ[X]} {θ : ℝ} (hA : A.eval θ ≠ 0) :
    ContinuousAt (fun t => ridgePt (A.eval t) (B.eval t) (C.eval t)) θ ∧
      ContinuousAt (fun t => valleyPt (A.eval t) (B.eval t) (C.eval t)) θ := by
  have hd : ContinuousAt (fun t => Real.sqrt (discrim (A.eval t) (B.eval t) (C.eval t))) θ := by
    simp_rw [← eval_discrimPoly]
    exact (Real.continuous_sqrt.comp (discrimPoly A B C).continuous).continuousAt
  have hden : ContinuousAt (fun t => 2 * A.eval t) θ :=
    (continuous_const.mul A.continuous).continuousAt
  have h2A : 2 * A.eval θ ≠ 0 := mul_ne_zero two_ne_zero hA
  exact ⟨((B.continuous.continuousAt.neg).sub hd).div hden h2A,
    ((B.continuous.continuousAt.neg).add hd).div hden h2A⟩

/-- **S57g.** Away from the roots of `A`, of `Δ`, and of `∂_T f` at the span's two ends, the
number of stationary points strictly inside the span is locally constant in `θ`. -/
theorem interiorStationary_ncard_eventually {A B C : ℝ[X]} {u₀ u₁ θ : ℝ} (hA : A.eval θ ≠ 0)
    (hΔ : (discrimPoly A B C).eval θ ≠ 0)
    (h0 : quadOf (A.eval θ) (B.eval θ) (C.eval θ) u₀ ≠ 0)
    (h1 : quadOf (A.eval θ) (B.eval θ) (C.eval θ) u₁ ≠ 0) :
    ∀ᶠ t in 𝓝 θ, (interiorStationary A B C u₀ u₁ t).ncard =
      (interiorStationary A B C u₀ u₁ θ).ncard := by
  classical
  have hAev : ∀ᶠ t in 𝓝 θ, A.eval t ≠ 0 := A.continuous.continuousAt.eventually_ne hA
  rcases lt_or_gt_of_ne hΔ with hneg | hpos
  · have hev : ∀ᶠ t in 𝓝 θ, (discrimPoly A B C).eval t < 0 :=
      (discrimPoly A B C).continuous.continuousAt.eventually_lt continuousAt_const hneg
    have hempty : ∀ t, (discrimPoly A B C).eval t < 0 → interiorStationary A B C u₀ u₁ t = ∅ :=
      fun t ht => by
        rw [eval_discrimPoly] at ht
        ext u; simp only [interiorStationary, mem_setOf_eq, mem_empty_iff_false, iff_false]
        exact fun h => quadOf_ne_zero ht u h.2
    filter_upwards [hev] with t ht
    rw [hempty t ht, hempty θ hneg]
  · have hev : ∀ᶠ t in 𝓝 θ, 0 < (discrimPoly A B C).eval t :=
      continuousAt_const.eventually_lt (discrimPoly A B C).continuous.continuousAt hpos
    obtain ⟨hcr, hcv⟩ := continuousAt_branches (B := B) (C := C) hA
    have hroots : ∀ u, quadOf (A.eval θ) (B.eval θ) (C.eval θ) u = 0 →
        u ≠ u₀ ∧ u ≠ u₁ := fun u hu => ⟨fun h => h0 (h ▸ hu), fun h => h1 (h ▸ hu)⟩
    have hΔθ : 0 < discrim (A.eval θ) (B.eval θ) (C.eval θ) := by rwa [← eval_discrimPoly]
    have hr0 := hroots _ ((quadOf_eq_zero_iff_branches hA hΔθ.le _).2 (Or.inl rfl))
    have hv0 := hroots _ ((quadOf_eq_zero_iff_branches hA hΔθ.le _).2 (Or.inr rfl))
    have hset : ∀ t, A.eval t ≠ 0 → 0 < (discrimPoly A B C).eval t →
        interiorStationary A B C u₀ u₁ t =
          {u | (u = ridgePt (A.eval t) (B.eval t) (C.eval t) ∨
            u = valleyPt (A.eval t) (B.eval t) (C.eval t)) ∧ u ∈ Ioo u₀ u₁} := fun t hAt hΔt => by
      rw [eval_discrimPoly] at hΔt
      ext u
      simp only [interiorStationary, mem_setOf_eq, quadOf_eq_zero_iff_branches hAt hΔt.le]
      exact And.comm
    have hdistinct : ∀ t, A.eval t ≠ 0 → 0 < (discrimPoly A B C).eval t →
        ridgePt (A.eval t) (B.eval t) (C.eval t) ≠ valleyPt (A.eval t) (B.eval t) (C.eval t) :=
      fun t hAt hΔt h => by
        rw [eval_discrimPoly] at hΔt
        have := secondDeriv_ridge (B := B.eval t) (C := C.eval t) hAt
        rw [h, secondDeriv_valley hAt] at this
        linarith [Real.sqrt_pos.2 hΔt]
    filter_upwards [hAev, hev, eventually_mem_Ioo_iff hcr hr0.1 hr0.2,
      eventually_mem_Ioo_iff hcv hv0.1 hv0.2] with t hAt hΔt hr hv
    rw [hset t hAt hΔt, hset θ hA hpos, ncard_pair_inter (hdistinct t hAt hΔt),
      ncard_pair_inter (hdistinct θ hA hpos)]
    simp only [hr, hv]

/-- `∂_T f` at a fixed `u` as a polynomial in `θ`. -/
noncomputable def quadAt (A B C : ℝ[X]) (u : ℝ) : ℝ[X] :=
  A * Polynomial.C (u ^ 2) + B * Polynomial.C u + C

theorem eval_quadAt (A B C : ℝ[X]) (u θ : ℝ) :
    (quadAt A B C u).eval θ = quadOf (A.eval θ) (B.eval θ) (C.eval θ) u := by
  simp [quadAt, quadOf]

/-- **S57g.** Unless one of the four polynomials is zero, the exceptional `θ` are finitely many. -/
theorem exceptional_finite {A B C : ℝ[X]} {u₀ u₁ : ℝ} (hA : A ≠ 0) (hΔ : discrimPoly A B C ≠ 0)
    (h0 : quadAt A B C u₀ ≠ 0) (h1 : quadAt A B C u₁ ≠ 0) :
    {θ | A.eval θ = 0 ∨ (discrimPoly A B C).eval θ = 0 ∨
      (quadAt A B C u₀).eval θ = 0 ∨ (quadAt A B C u₁).eval θ = 0}.Finite := by
  simp only [setOf_or]
  exact (finite_setOf_isRoot hA).union ((finite_setOf_isRoot hΔ).union
    ((finite_setOf_isRoot h0).union (finite_setOf_isRoot h1)))

/-! ### Witnesses -/

/-- (b) and the strict maximum on `f′ = −u² + 1`: the ridge is at `1` (`A < 0`). -/
example : ridgePt (-1) 0 1 = 1 ∧ IsStrictLocalMax (cubicOf (-1) 0 1 0) (ridgePt (-1) 0 1) := by
  have hΔ : discrim (-1 : ℝ) 0 1 = 4 := by norm_num [discrim]
  have hs : Real.sqrt (discrim (-1 : ℝ) 0 1) = 2 := by
    rw [hΔ, show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  refine ⟨by simp only [ridgePt]; rw [hs]; norm_num,
    ridge_isStrictLocalMax (by norm_num) (by rw [hΔ]; norm_num) 0⟩

/-- (c) on `A = 1`, `B = −θ`, `C = θ²/4 − 1` at `θ = 0`: `Δ = 4 > 0`. -/
example : HasDerivAt (ridgeBranch 1 (-X) (Polynomial.C (1 / 4) * X ^ 2 - 1))
    (-(quadOf ((derivative (1 : ℝ[X])).eval 0) ((derivative (-X : ℝ[X])).eval 0)
        ((derivative (Polynomial.C (1 / 4) * X ^ 2 - 1 : ℝ[X])).eval 0)
        (ridgeBranch 1 (-X) (Polynomial.C (1 / 4) * X ^ 2 - 1) 0)) /
      (2 * (1 : ℝ[X]).eval 0 * ridgeBranch 1 (-X) (Polynomial.C (1 / 4) * X ^ 2 - 1) 0 +
        (-X : ℝ[X]).eval 0)) 0 :=
  hasDerivAt_ridgeBranch (by simp) (by simp [discrimPoly])

/-- (d), (e) on `A = 1`, `B = 0`, `C = −θ`: `Δ = 4θ` has a simple root at `0`, a fold. -/
example : (derivative (discrimPoly 1 0 (-X))).eval 0 =
      -4 * (1 : ℝ[X]).eval 0 *
        quadOf ((derivative (1 : ℝ[X])).eval 0) ((derivative (0 : ℝ[X])).eval 0)
        ((derivative (-X : ℝ[X])).eval 0) (vertex ((1 : ℝ[X]).eval 0) ((0 : ℝ[X]).eval 0)) ∧
    ∃ δ > 0, (∀ t ∈ Ioo 0 (0 + δ), 0 < (discrimPoly 1 0 (-X)).eval t) ∧
      ∀ t ∈ Ioo (0 - δ) 0, (discrimPoly 1 0 (-X)).eval t < 0 := by
  have hz : (discrimPoly 1 0 (-X)).eval 0 = 0 := by simp [discrimPoly]
  refine ⟨fold_identity (by simp) hz, discrimPoly_sign_split hz (by simp [discrimPoly])⟩

/-- (g) on the same cell at `θ = 1`, span `(−3, 3)`: the hypotheses hold, and the exceptional set
of the four polynomials is finite. -/
example : (∀ᶠ t in 𝓝 (1 : ℝ), (interiorStationary 1 0 (-X) (-3) 3 t).ncard =
      (interiorStationary 1 0 (-X) (-3) 3 1).ncard) ∧
    {θ | (1 : ℝ[X]).eval θ = 0 ∨ (discrimPoly 1 0 (-X)).eval θ = 0 ∨
      (quadAt 1 0 (-X) (-3)).eval θ = 0 ∨ (quadAt 1 0 (-X) 3).eval θ = 0}.Finite := by
  refine ⟨interiorStationary_ncard_eventually (by simp) (by simp [discrimPoly])
    (by norm_num [quadOf]) (by norm_num [quadOf]), exceptional_finite one_ne_zero ?_ ?_ ?_⟩
  · intro h; have := congrArg (eval 1) h; simp [discrimPoly] at this
  · intro h; have := congrArg (eval 0) h; simp [quadAt] at this
  · intro h; have := congrArg (eval 0) h; simp [quadAt] at this

end BAMRS
