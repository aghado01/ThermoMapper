import Enthymemata.BARS.ConvexHull
import Enthymemata.Spline.PiecewisePoly

/-!
# The B-spline premise, and a draw as a curve of the carrier (S84)

Statement S84 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`.

* `BasisPremise`, `band_le`: the premise on a basis and its band (S50a, A6), stated here, with no
  axiom imported, so the carrier's modules reach it. `StabilityOnDomain.lean` imports this module
  for them; its axioms are unchanged.
* `BasisSmooth`: the members' curves agree to order `r` at the breaks, a premise of its own beside
  `BasisPremise` (S84b's decision), since the order a basis has depends on the basis.
* `combo`: a finite linear combination of curves of the carrier, a curve on the union of their
  breaks. `drawCurve` (S84a): under the premise every coefficient vector gives a curve with breaks
  among the knots and degree at most `deg`, equal to `Σ βᵢ Bᵢ` on `[lo, hi]`.
  `drawCurve_smooth_agreeOrder`, `drawCurve_smooth_inSpace` (S84b): the order of agreement passes
  to the draw, and order `deg − 1` puts it in the simple-knot space of order `deg + 1`.
-/

open Set Finset Polynomial

namespace Spline

/-! ### The premise and its band -/

/-- The B-spline facts a coefficient band needs, as one premise on a family `B` over `[lo, hi]`:
nonnegative, summing to one, each supported in a bounded interval between knots, and each a
polynomial of degree at most `deg` on every span, as a curve of the carrier on the knots. -/
structure BasisPremise {ι : Type*} [Fintype ι] (B : ι → ℝ → ℝ) (lo hi : ℝ) (knots : Finset ℝ)
    (deg : ℕ) : Prop where
  nonneg : ∀ i, ∀ x ∈ Icc lo hi, 0 ≤ B i x
  sum_one : ∀ x ∈ Icc lo hi, ∑ i, B i x = 1
  local_support : ∀ i, ∃ a ∈ knots, ∃ b ∈ knots, ∀ x, B i x ≠ 0 → x ∈ Icc a b
  piecewise_poly : ∀ i, ∃ c : Spline.PiecewisePoly, c.breaks ⊆ knots ∧ c.DegreeLE deg ∧
    ∀ x ∈ Icc lo hi, c.eval x = B i x

/-- **The band (A6, S50a).** Under the premise, coefficients within `ε` of each other give curves
within `ε` of each other on `[lo, hi]`. -/
theorem band_le {ι : Type*} [Fintype ι] {B : ι → ℝ → ℝ} {lo hi : ℝ} {knots : Finset ℝ} {deg : ℕ}
    (hB : BasisPremise B lo hi knots deg) (β γ : ι → ℝ) {ε : ℝ} (hε : ∀ i, |β i - γ i| ≤ ε) :
    ∀ x ∈ Icc lo hi, |∑ i, β i * B i x - ∑ i, γ i * B i x| ≤ ε := by
  intro x hx
  rw [← Finset.sum_sub_distrib]
  have : ∑ i, (β i * B i x - γ i * B i x) = ∑ i, B i x * (β i - γ i) :=
    Finset.sum_congr rfl fun i _ => by ring
  rw [this]
  exact BARS.abs_weighted_sum_le univ (fun i => B i x) (fun i => β i - γ i)
    (fun i _ => hB.nonneg i x hx) (hB.sum_one x hx) fun i _ => hε i

/-- **S84b's premise:** each member is a curve of the carrier on the knots, of degree at most
`deg`, agreeing to order `r` at its breaks. -/
def BasisSmooth {ι : Type*} (B : ι → ℝ → ℝ) (lo hi : ℝ) (knots : Finset ℝ) (deg r : ℕ) : Prop :=
  ∀ i, ∃ c : Spline.PiecewisePoly, c.breaks ⊆ knots ∧ c.DegreeLE deg ∧ c.AgreeOrder r ∧
    ∀ x ∈ Icc lo hi, c.eval x = B i x

/-! ### Linear combinations of curves -/

namespace PiecewisePoly

/-- A finite linear combination of curves, on the union of their breaks. -/
noncomputable def combo {ι : Type*} (s : Finset ι) (β : ι → ℝ) (c : ι → PiecewisePoly) :
    PiecewisePoly where
  breaks := s.biUnion fun i => (c i).breaks
  piece x := ∑ i ∈ s, C (β i) * (c i).piece x
  piece_eq x y hxy h := Finset.sum_congr rfl fun i hi => by
    rw [(c i).piece_eq x y hxy fun b hb => h b (mem_biUnion.2 ⟨i, hi, hb⟩)]

variable {ι : Type*} {s : Finset ι} {β : ι → ℝ} {c : ι → PiecewisePoly}

theorem eval_combo (x : ℝ) : (combo s β c).eval x = ∑ i ∈ s, β i * (c i).eval x := by
  simp [combo, eval, eval_finsetSum]

theorem combo_breaks_subset {knots : Finset ℝ} (h : ∀ i ∈ s, (c i).breaks ⊆ knots) :
    (combo s β c).breaks ⊆ knots :=
  biUnion_subset.2 h

theorem degreeLE_combo {p : ℕ} (h : ∀ i ∈ s, (c i).DegreeLE p) : (combo s β c).DegreeLE p :=
  fun x => natDegree_sum_le_of_forall_le _ _ fun i hi =>
    (natDegree_C_mul_le _ _).trans (h i hi x)

/-- **Agreement passes to a combination** (`agreeOrder_lincomb` for finitely many). -/
theorem agreeOrder_combo {r : ℕ} (h : ∀ i ∈ s, (c i).AgreeOrder r) :
    (combo s β c).AgreeOrder r := by
  intro x b hxb hgap j hj
  simp only [combo, iterate_derivative_sum, iterate_derivative_C_mul, eval_finsetSum, eval_mul,
    eval_C]
  refine Finset.sum_congr rfl fun i hi => ?_
  rw [h i hi x b hxb (fun d hd => hgap d (mem_biUnion.2 ⟨i, hi, hd⟩)) j hj]

end PiecewisePoly

/-! ### S84 -/

variable {ι : Type*} [Fintype ι] {B : ι → ℝ → ℝ} {lo hi : ℝ} {knots : Finset ℝ} {deg : ℕ}

/-- **The curve of a draw**: the coefficient vector `β` applied to the members' curves. -/
noncomputable def drawCurve (hB : BasisPremise B lo hi knots deg) (β : ι → ℝ) :
    PiecewisePoly :=
  PiecewisePoly.combo univ β fun i => (hB.piecewise_poly i).choose

/-- **S84a.** Under the premise, the draw `Σ βᵢ Bᵢ` is a curve of the carrier with breaks among
the knots and degree at most `deg`, equal to it on `[lo, hi]`. -/
theorem drawCurve_spec (hB : BasisPremise B lo hi knots deg) (β : ι → ℝ) :
    (drawCurve hB β).breaks ⊆ knots ∧ (drawCurve hB β).DegreeLE deg ∧
      ∀ x ∈ Icc lo hi, (drawCurve hB β).eval x = ∑ i, β i * B i x := by
  refine ⟨PiecewisePoly.combo_breaks_subset fun i _ => (hB.piecewise_poly i).choose_spec.1,
    PiecewisePoly.degreeLE_combo fun i _ => (hB.piecewise_poly i).choose_spec.2.1,
    fun x hx => ?_⟩
  rw [drawCurve, PiecewisePoly.eval_combo]
  exact Finset.sum_congr rfl fun i _ => by rw [(hB.piecewise_poly i).choose_spec.2.2 x hx]

/-- The curve of a draw over smooth members. -/
noncomputable def drawCurveSmooth {r : ℕ} (hS : BasisSmooth B lo hi knots deg r) (β : ι → ℝ) :
    PiecewisePoly :=
  PiecewisePoly.combo univ β fun i => (hS i).choose

/-- **S84b.** If each member's curve agrees to order `r` at its breaks, so does the draw's; it has
breaks among the knots and degree at most `deg`, and equals `Σ βᵢ Bᵢ` on `[lo, hi]`. -/
theorem drawCurveSmooth_spec {r : ℕ} (hS : BasisSmooth B lo hi knots deg r) (β : ι → ℝ) :
    (drawCurveSmooth hS β).breaks ⊆ knots ∧ (drawCurveSmooth hS β).DegreeLE deg ∧
      (drawCurveSmooth hS β).AgreeOrder r ∧
      ∀ x ∈ Icc lo hi, (drawCurveSmooth hS β).eval x = ∑ i, β i * B i x := by
  refine ⟨PiecewisePoly.combo_breaks_subset fun i _ => (hS i).choose_spec.1,
    PiecewisePoly.degreeLE_combo fun i _ => (hS i).choose_spec.2.1,
    PiecewisePoly.agreeOrder_combo fun i _ => (hS i).choose_spec.2.2.1, fun x hx => ?_⟩
  rw [drawCurveSmooth, PiecewisePoly.eval_combo]
  exact Finset.sum_congr rfl fun i _ => by rw [(hS i).choose_spec.2.2.2 x hx]

/-- **S84b, the space.** With agreement of order `deg − 1`, `deg ≥ 1`, the draw lies in the space
of order `deg + 1` with simple knots (`inSpace_simple_iff`). -/
theorem drawCurveSmooth_inSpace (hd : 1 ≤ deg) (hS : BasisSmooth B lo hi knots deg (deg - 1))
    (β : ι → ℝ) :
    (drawCurveSmooth hS β).InSpace (deg + 1) fun _ => 1 := by
  obtain ⟨-, hdeg, hag, -⟩ := drawCurveSmooth_spec hS β
  rw [PiecewisePoly.inSpace_simple_iff _ (by omega)]
  simpa using And.intro hdeg hag

end Spline
