import Enthymemata.Spline.Rolle

/-!
# Theorem 4.53 at repeated knots: the continuous step, and the reduction to Lemma 4.52 (S112)

Statement S112 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`. S83 proves
Schumaker's Theorem 4.53 at simple knots (`theorem453_simple_of_rolle`). Here, for every
multiplicity:

* `theorem453_step` (S112a): if every multiplicity is below `m`, the spline is continuous, and
  S82's Rolle step with the derivative's space gives `Theorem453 m μ` from `Theorem453 (m − 1) μ`.
  The derivative's space keeps the multiplicities, so from order 1 the step alone reaches simple
  knots only (`theorem453_simple_via_step`).
* `Lemma452`, `theorem453_of_lemma452` (S112b, conditional): with Schumaker's Lemma 4.52 as a
  named premise, the smoothing of `m`-tuple knots into knots of multiplicity below `m` without
  losing zeros, the step and the base case at order 1 give Theorem 4.53 at every multiplicity.
  Lemma 4.52 itself is not formalized; the stage report says what it lacks.
* `step_witness`: the step at order `2` from the base case.
-/

open Finset Polynomial

namespace Spline.PiecewisePoly

/-- **S112a, the step for a continuous spline.** If every multiplicity is at most `m − 1`, then
`Theorem453 (m − 1) μ` gives `Theorem453 m μ`. -/
theorem theorem453_step {m : ℕ} (hm : 2 ≤ m) {μ : ℝ → ℕ} (hμ : ∀ x, μ x ≤ m - 1)
    (h : Theorem453 (m - 1) μ) : Theorem453 m μ := by
  intro g hg hne
  have h0 : g.AgreeOrder 0 :=
    g.agreeOrder_of_agreeMult hg.2.2 fun b _ => by have := hμ b; omega
  have hroll := zeroCount_le_derivCurve h0 hm μ hne
  have hmin : (fun b => min (m - 1) (μ b)) = μ := funext fun b => min_eq_right (hμ b)
  have hg' : g.derivCurve.InSpace (m - 1) μ := by
    have := hg.derivCurve hm
    rwa [hmin] at this
  by_cases hz : ∃ x, g.derivCurve.eval x ≠ 0
  · have := h g.derivCurve hg' hz
    have hb : g.derivCurve.breaks = g.breaks := rfl
    rw [hb] at this
    omega
  · push Not at hz
    obtain ⟨x, hx⟩ := hne
    have hconst : ∀ y, g.eval y = g.eval x := fun y => eval_eq_of_derivCurve_zero h0 hz y x
    rw [zeroCount_eq_zero_of_const hconst hx]
    exact Nat.zero_le _

/-- **S112a's reach.** From the base case at order 1 the step alone gives Theorem 4.53 at simple
knots at every order: S83 again, through `theorem453_step`. -/
theorem theorem453_simple_via_step : ∀ m, 1 ≤ m → Theorem453 m fun _ => 1 := by
  intro m hm
  induction m, hm using Nat.le_induction with
  | base => exact theorem453_one
  | succ m hm ih =>
    exact theorem453_step (by omega) (fun _ => by omega) (by simpa using ih)

/-- **Schumaker's Lemma 4.52, as a named premise.** A nonzero spline of order `m` whose
multiplicities lie in `[1, m]` is matched by a nonzero spline of the same order whose
multiplicities lie in `[1, m − 1]`, with the same total multiplicity and at least as many zeros:
each `m`-tuple knot split by Lemma 4.51 into a simple knot and one of multiplicity `m − 1`. -/
def Lemma452 (m : ℕ) : Prop :=
  ∀ (g : PiecewisePoly) (μ : ℝ → ℕ), (∀ x, 1 ≤ μ x ∧ μ x ≤ m) → g.InSpace m μ →
    (∃ x, g.eval x ≠ 0) → ∃ (g' : PiecewisePoly) (μ' : ℝ → ℕ),
      (∀ x, 1 ≤ μ' x ∧ μ' x ≤ m - 1) ∧ g'.InSpace m μ' ∧ (∃ x, g'.eval x ≠ 0) ∧
        ∑ b ∈ g'.breaks, μ' b = ∑ b ∈ g.breaks, μ b ∧ g.zeroCount m μ ≤ g'.zeroCount m μ'

/-- **S112b, conditional.** With Lemma 4.52 at every order `m ≥ 2`, Theorem 4.53 holds at every
order and every multiplicity function with values in `[1, m]`: the base case at order 1, Lemma
4.52 to smooth the `m`-tuple knots, and S112a's step. -/
theorem theorem453_of_lemma452 (h452 : ∀ m, 2 ≤ m → Lemma452 m) :
    ∀ m, 1 ≤ m → ∀ μ : ℝ → ℕ, (∀ x, 1 ≤ μ x ∧ μ x ≤ m) → Theorem453 m μ := by
  intro m hm
  induction m, hm using Nat.le_induction with
  | base =>
    intro μ hμ
    have : μ = fun _ => 1 := funext fun x => by have := hμ x; omega
    rw [this]
    exact theorem453_one
  | succ m hm ih =>
    intro μ hμ g hg hne
    obtain ⟨g', μ', hμ', hg', hne', hK, hZ⟩ := h452 (m + 1) (by omega) g μ hμ hg hne
    have hstep := theorem453_step (m := m + 1) (by omega) (μ := μ')
      (fun x => by have := hμ' x; omega)
      (by simpa using ih μ' fun x => by have := hμ' x; omega) g' hg' hne'
    rw [hK] at hstep
    exact hZ.trans hstep

/-- **S112's witness.** The step applies at order `2` with simple knots, from the base case. -/
theorem step_witness : Theorem453 2 fun _ => 1 :=
  theorem453_step le_rfl (fun _ => le_rfl) theorem453_one

end Spline.PiecewisePoly
