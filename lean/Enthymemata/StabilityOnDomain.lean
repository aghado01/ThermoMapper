import Enthymemata.Stability
import Enthymemata.BARS.ConvexHull
import Enthymemata.BAMRS.SurfaceCarrier
import Enthymemata.Spline.CountUnconstrained
import Enthymemata.Spline.ZeroCount
import Lemmas.Spline.HatDesignRank

/-!
# The stability input on a domain (S66)

Statement S66 of `issues/lean/free-knot-spline-statements-brief.md`: D1's three repairs, beside
`Stability.lean`, whose declarations are unchanged. This module restates that file's axiom in a new
form and **takes a semantic review before it replaces the old forms.**

**No theorem here applies to a concrete curve inside Lean.** `Tame` is opaque, so its hypothesis
cannot be met for any function until the diagram has a definition. The results are the shape of
the argument, not results about draws.

* `DgmOn` (S66a): the diagram of a function on any domain type, so a curve on a window
  (`curveOn`) and a surface on a box (`surfaceOn`) are both instances.
* `diagram_stability_on` (S66b, AXIOM): stability with a tameness hypothesis on both functions and
  the sup over the domain as a uniform bound. `Tame` is an opaque predicate until the diagram has
  a definition; S53's finiteness is what will discharge it for a curve.
* `peakDgm`, `peak_stability` (S66c): `DgmOn` reads sublevel sets; the readout reads peaks, the
  superlevel sets, so it applies `DgmOn` to `−f`.
* `stability_event_subset_on`, `confidence_pushforward_on` (S66d): the two proved results of
  `Stability.lean`, again on the new forms.
* `BasisPremise`, `band_le`, `peak_stability_of_coeffs`: the bridge, premise-first. The B-spline
  facts a coefficient band needs (nonnegative, summing to one, local support, a polynomial on each
  span) are one named premise; under it a coefficient band of width `ε` bounds the sup of the
  difference by `ε` (S50a, A6), which is the ε the stability input takes. The premise is witnessed
  by a one-cell indicator basis and by two hats of `Lemmas/Spline/`.
-/

open Set Finset Spc.Stability

namespace Spc.Stability.OnDomain

/-- Tameness of a function on a domain: it stands for the whole hypothesis set of the Main
Theorem of Cohen-Steiner, Edelsbrunner and Harer, *Stability of persistence diagrams* (Discrete
Comput. Geom. 37, 2007): a triangulable domain, a continuous function, finitely many homological
critical values, and finite-dimensional sublevel homology in every degree, with ℤ/2 coefficients.
Opaque until the diagram has a definition, so no concrete function is known to satisfy it. -/
opaque Tame {X : Type} [TopologicalSpace X] (f : X → ℝ) : Prop

/-- **S66a.** The diagram of a function on a domain type, read from its sublevel sets, a multiset
in the extended plane as in the cited Main Theorem. -/
axiom DgmOn {X : Type} [TopologicalSpace X] : (X → ℝ) → PersistenceDiagram

/-- **S66b, AXIOM.** For tame functions on one nonempty domain, the diagram moves no further
(bottleneck) than the functions differ anywhere on the domain. The Main Theorem of Cohen-Steiner,
Edelsbrunner and Harer (2007), §3 (also REF-PH §5.2, BCKL2010 §2.2), restated with its tameness
hypothesis (`Tame`, standing for the theorem's whole set) and the sup over the domain.
The domain is nonempty: on an empty one the bound would hold for every `ε`, negative ones
included. -/
axiom diagram_stability_on {X : Type} [TopologicalSpace X] [Nonempty X] (f g : X → ℝ) (hf : Tame f)
    (hg : Tame g) {ε : ℝ} (hε : ∀ x, |f x - g x| ≤ ε) : bottleneck (DgmOn f) (DgmOn g) ≤ ε

/-- A curve on a window `[lo, hi]`. -/
def curveOn (f : ℝ → ℝ) (lo hi : ℝ) : Icc lo hi → ℝ := fun x => f x

/-- A surface on a box `[L, U]`. -/
def surfaceOn {d : ℕ} (F : (Fin d → ℝ) → ℝ) (L U : Fin d → ℝ) : Icc L U → ℝ := fun x => F x

/-- **S66c.** The diagram of the peaks: superlevel sets of `f`, the sublevel sets of `−f`. On a
window this is ordinary superlevel persistence, the both-closed barcode of S68b and S69, in which
the global maximum's class never dies. It does not cover a cut end, the decided default, nor the
code's value at an end maximum; stability for a cut set is a statement about a pair and needs its
own source or a proof on lists. -/
noncomputable def peakDgm {X : Type} [TopologicalSpace X] (f : X → ℝ) : PersistenceDiagram :=
  DgmOn fun x => -f x

/-- **S66c.** Stability of the peak diagram. -/
theorem peak_stability {X : Type} [TopologicalSpace X] [Nonempty X] (f g : X → ℝ)
    (hf : Tame fun x => -f x) (hg : Tame fun x => -g x) {ε : ℝ} (hε : ∀ x, |f x - g x| ≤ ε) :
    bottleneck (peakDgm f) (peakDgm g) ≤ ε :=
  diagram_stability_on _ _ hf hg fun x => by
    rw [show -f x - -g x = -(f x - g x) by ring, abs_neg]
    exact hε x

/-- **S66d.** A sup band around `fhat`, among tame functions, sits inside the bottleneck ball
around its peak diagram. -/
theorem stability_event_subset_on {X : Type} [TopologicalSpace X] [Nonempty X] (fhat : X → ℝ)
    (hfhat : Tame fun x => -fhat x) (ε : ℝ) :
    {f : X → ℝ | Tame (fun x => -f x) ∧ ∀ x, |f x - fhat x| ≤ ε} ⊆
      {f : X → ℝ | bottleneck (peakDgm f) (peakDgm fhat) ≤ ε} :=
  fun _ hf => peak_stability _ _ hf.1 hfhat hf.2

/-- **S66d.** The confidence pushforward on a domain: mass at least `1 − α` on the tame sup band
around `fhat` is mass at least `1 − α` on the bottleneck ball around its peak diagram. -/
theorem confidence_pushforward_on {X : Type} [TopologicalSpace X] [Nonempty X] {Ω : Type*}
    [MeasurableSpace Ω]
    (μ : MeasureTheory.Measure Ω) (f : Ω → X → ℝ) (fhat : X → ℝ)
    (hfhat : Tame fun x => -fhat x) (ε α : ℝ)
    (hband : ENNReal.ofReal (1 - α) ≤
      μ {ω | Tame (fun x => -f ω x) ∧ ∀ x, |f ω x - fhat x| ≤ ε}) :
    ENNReal.ofReal (1 - α) ≤ μ {ω | bottleneck (peakDgm (f ω)) (peakDgm fhat) ≤ ε} :=
  le_trans hband <| MeasureTheory.measure_mono fun _ hω =>
    stability_event_subset_on fhat hfhat ε hω

/-! ### The bridge, premise-first -/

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

/-- **S66 with the bridge.** Two curves in a B-spline basis whose coefficients are within `ε`
have peak diagrams within `ε` on the window, if tame. -/
theorem peak_stability_of_coeffs {ι : Type*} [Fintype ι] {B : ι → ℝ → ℝ} {lo hi : ℝ}
    (hlh : lo ≤ hi) {knots : Finset ℝ} {deg : ℕ} (hB : BasisPremise B lo hi knots deg)
    (β γ : ι → ℝ) {ε : ℝ}
    (hε : ∀ i, |β i - γ i| ≤ ε)
    (hf : Tame fun x => -curveOn (fun y => ∑ i, β i * B i y) lo hi x)
    (hg : Tame fun x => -curveOn (fun y => ∑ i, γ i * B i y) lo hi x) :
    bottleneck (peakDgm (curveOn (fun y => ∑ i, β i * B i y) lo hi))
      (peakDgm (curveOn (fun y => ∑ i, γ i * B i y) lo hi)) ≤ ε :=
  haveI : Nonempty (Icc lo hi) := ⟨⟨lo, left_mem_Icc.2 hlh⟩⟩
  peak_stability _ _ hf hg fun x => band_le hB β γ hε x x.2

/-! ### Witnesses of the premise -/

/-- The one-cell indicator basis of degree 0 on `[0, 1]`. -/
noncomputable def indicatorBasis : Fin 1 → ℝ → ℝ := fun _ x => if x ∈ Icc (0 : ℝ) 1 then 1 else 0

theorem indicatorBasis_premise : BasisPremise indicatorBasis 0 1 {0, 1} 0 where
  nonneg i x _ := by unfold indicatorBasis; exact ite_nonneg zero_le_one le_rfl
  sum_one x hx := by simp [indicatorBasis, hx]
  local_support i := ⟨0, by simp, 1, by simp, fun x hx => by
    unfold indicatorBasis at hx
    split_ifs at hx with h
    · exact h
    · exact absurd rfl hx⟩
  piecewise_poly i := ⟨Spline.PiecewisePoly.ofPoly (Polynomial.C 1),
    by simp [Spline.PiecewisePoly.ofPoly], fun _ => by simp [Spline.PiecewisePoly.ofPoly],
    fun x hx => by
      simp [Spline.PiecewisePoly.ofPoly, Spline.PiecewisePoly.eval, indicatorBasis, hx]⟩

/-- Two hats of `Lemmas/Spline/` on the knots `−1, 0, 1, 2`, peaking at `0` and `1`. -/
noncomputable def hatBasis : Fin 2 → ℝ → ℝ := fun j x => Spline.hat (fun k => (k : ℝ) - 1) j x

theorem hatBasis_eval (j : Fin 2) (x : ℝ) : hatBasis j x = max 0 (1 - |x - ((j : ℕ) : ℝ)|) := by
  unfold hatBasis Spline.hat
  set m : ℕ := (j : ℕ)
  push_cast
  split_ifs with h1 h2
  · rw [show (m : ℝ) + 1 - 1 - (m - 1) = 1 by ring, div_one, abs_of_neg (by linarith [h1.2]),
      max_eq_right (by linarith [h1.1])]
    ring
  · rw [show (m : ℝ) + 2 - 1 - (m + 1 - 1) = 1 by ring, div_one,
      abs_of_nonneg (by linarith [h2.1]), max_eq_right (by linarith [h2.2])]
    ring
  · have : 1 ≤ |x - m| := by
      by_contra hc
      push Not at hc
      rw [abs_lt] at hc
      rcases lt_or_ge x m with h | h
      · exact h1 ⟨by linarith, by linarith⟩
      · exact h2 ⟨by linarith, by linarith⟩
    rw [max_eq_left (by linarith)]

theorem hatAt_degreeLE (a : ℝ) : (Spline.PiecewisePoly.hatAt a).DegreeLE 1 := by
  intro x
  change (if x < a - 1 then 0 else if x < a then Polynomial.X - Polynomial.C (a - 1)
    else if x < a + 1 then Polynomial.C (a + 1) - Polynomial.X else 0 : Polynomial ℝ).natDegree ≤ 1
  split_ifs
  · simp
  · exact (Polynomial.natDegree_X_sub_C (a - 1)).le
  · exact (Polynomial.natDegree_sub_le _ _).trans (by simp)
  · simp

theorem hatBasis_premise : BasisPremise hatBasis 0 1 {-1, 0, 1, 2} 1 where
  nonneg i x _ := by rw [hatBasis_eval]; exact le_max_left _ _
  sum_one x hx := by
    rw [Fin.sum_univ_two, hatBasis_eval, hatBasis_eval]
    simp only [Fin.val_zero, Fin.val_one, Nat.cast_zero, Nat.cast_one, sub_zero]
    rw [abs_of_nonneg hx.1, abs_of_nonpos (by linarith [hx.2]), max_eq_right (by linarith [hx.2]),
      max_eq_right (by linarith [hx.1])]
    ring
  local_support i := by
    refine ⟨((i : ℕ) : ℝ) - 1, ?_, ((i : ℕ) : ℝ) + 1, ?_, fun x hx => ?_⟩
    · fin_cases i <;> simp
    · fin_cases i <;> norm_num
    · rw [hatBasis_eval] at hx
      have h : 0 < 1 - |x - ((i : ℕ) : ℝ)| := by
        by_contra hc
        push Not at hc
        exact hx (max_eq_left hc)
      have h' : |x - ((i : ℕ) : ℝ)| < 1 := by linarith
      rw [abs_sub_lt_iff] at h'
      exact ⟨by linarith [h'.2], by linarith [h'.1]⟩
  piecewise_poly i := by
    refine ⟨Spline.PiecewisePoly.hatAt ((i : ℕ) : ℝ), ?_, hatAt_degreeLE _, fun x _ => ?_⟩
    · fin_cases i <;> simp [Spline.PiecewisePoly.hatAt]
      norm_num [Finset.subset_iff]
    · rw [Spline.PiecewisePoly.hatAt_eval, hatBasis_eval]

/-! ### Witnesses -/

/-- S66a: a curve on a window and a surface on a box are both domains of `DgmOn`. -/
noncomputable example (f : ℝ → ℝ) (S : BAMRS.BoxSurface 2 ℕ) (L U : Fin 2 → ℝ) :
    PersistenceDiagram × PersistenceDiagram :=
  (DgmOn (curveOn f 0 1), DgmOn (surfaceOn S.eval L U))

/-- The band on the two hats: coefficients `(1, 2)` and `(1, 5/2)` give curves within `½`. -/
example : ∀ x ∈ Icc (0 : ℝ) 1,
    abs (∑ i, (![1, 2] : Fin 2 → ℝ) i * hatBasis i x -
      ∑ i, (![1, 5 / 2] : Fin 2 → ℝ) i * hatBasis i x) ≤ 1 / 2 :=
  band_le hatBasis_premise _ _ fun i => by fin_cases i <;> norm_num

end Spc.Stability.OnDomain
