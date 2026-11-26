import Enthymemata.ReversibleJump.ProductScan

/-!
# A reference rung (S110)

Statement S110 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`. A rung that redraws
from its normalized target at every step, `k(s, t) = ν(t)`, can sit in the scan beside rungs under
`ReachHyp`: each scan sends it to `∅` with positive probability, which is all S99c's route asks of a
rung.

* `redraw`, `redraw_nonneg`, `redraw_stochastic`, `redraw_reversible`, `redraw_stationary`
  (S110a).
* `mixKernel`, `mixed_converges` (S110b): with every rung either under `ReachHyp` or a redraw with
  `∅` in its support, the scan converges to the normalized product target from every configuration
  of positive weight, at `scan_converges`'s rate.
* `redraw_witness`: two rungs, the two-point chain and a redraw of its target.
-/

open Finset

namespace ReversibleJump

section Redraw

variable {S : Type*} [Fintype S] {π : S → ℝ}

/-- **A rung that redraws**: `k(s, t) = ν(t)`, `ν = π/Σπ` its normalized target. -/
noncomputable def redraw (π : S → ℝ) (_ t : S) : ℝ := π t / ∑ u, π u

theorem redraw_nonneg (hπ : ∀ s, 0 ≤ π s) (s t : S) : 0 ≤ redraw π s t :=
  div_nonneg (hπ t) (sum_nonneg fun u _ => hπ u)

/-- **S110a.** It is stochastic. -/
theorem redraw_stochastic (hZ : ∑ u, π u ≠ 0) : Stochastic (redraw π) := fun _ => by
  simp only [redraw, ← sum_div, div_self hZ]

/-- **S110a.** It is reversible for `ν`. -/
theorem redraw_reversible : Reversible (fun s => π s / ∑ u, π u) (redraw π) := fun s t => by
  simp only [redraw]
  ring

/-- It is stationary for the unnormalized target too. -/
theorem redraw_stationary (hZ : ∑ u, π u ≠ 0) : Stationary π (redraw π) := fun t => by
  simp only [redraw]
  rw [← sum_mul]
  field_simp

end Redraw

section Mixed

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J] {L : ℕ}
  {π : Fin L → Finset C → ℝ} {w : Fin L → J → Finset C → ℝ}
  {q : Fin L → J → Finset C → Finset C → ℝ} {rev : Fin L → J → J}
  {F : Fin L → Set (Finset C)} {b d : Fin L → J}

/-- The rungs in `red` redraw; the others move by their `rungKernel`. -/
noncomputable def mixKernel (red : Finset (Fin L)) (π : Fin L → Finset C → ℝ)
    (w : Fin L → J → Finset C → ℝ) (q : Fin L → J → Finset C → Finset C → ℝ)
    (rev : Fin L → J → J) (i : Fin L) : Finset C → Finset C → ℝ :=
  if i ∈ red then redraw (π i) else rungKernel π w q rev i

/-- **S110b.** Let every rung be either under `ReachHyp`, with an involutive reverse, a positive
stay at `∅` and `∅` admitted, or a redraw with `∅` in its support. Then the scan converges to the
normalized product target from every configuration of positive weight, with `r = |C| + 1`. -/
theorem mixed_converges (red : Finset (Fin L)) (hπ0 : ∀ i s, 0 ≤ π i s)
    (hR : ∀ i ∉ red, ReachHyp (F i) (π i) (w i) (q i) (rev i) (b i) (d i) ∧
      Function.Involutive (rev i) ∧ 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅ ∧ ∅ ∈ F i)
    (hD : ∀ i ∈ red, 0 < π i ∅) (pairs : List (Fin L × Fin L)) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin L → Finset C), 0 < prodTarget π x →
      ∑ y, |(Matrix.of (prodScanKernel π (mixKernel red π w q rev) pairs) ^ n) x y -
        prodTarget π y / ∑ u, prodTarget π u| ≤ 2 * (1 - δ) ^ (n / (Fintype.card C + 1)) := by
  have hZ : ∀ i ∈ red, ∑ u, π i u ≠ 0 := fun i hi => (lt_of_lt_of_le (hD i hi)
    (single_le_sum (fun u _ => hπ0 i u) (mem_univ ∅))).ne'
  have hk0 : ∀ i s t, 0 ≤ mixKernel red π w q rev i s t := fun i s t => by
    unfold mixKernel
    split_ifs with hi
    · exact redraw_nonneg (hπ0 i) s t
    · exact (hR i hi).1.kernel_nonneg s t
  have hk1 : ∀ i, Stochastic (mixKernel red π w q rev i) := fun i => by
    unfold mixKernel
    split_ifs with hi
    · exact redraw_stochastic (hZ i hi)
    · exact fun x => moveKernel_row_sum x
  have hks : ∀ i, Stationary (π i) (mixKernel red π w q rev i) := fun i => by
    unfold mixKernel
    split_ifs with hi
    · exact redraw_stationary (hZ i hi)
    · have h := (hR i hi).1
      exact fun y => moveKernel_stationary (hR i hi).2.1 h.target_nonneg h.w_nonneg h.q_nonneg y
  have hP0 : ∀ x y, 0 ≤ Matrix.of (prodScanKernel π (mixKernel red π w q rev) pairs) x y :=
    prodScan_nonneg hπ0 hk0 pairs
  have hT0 := prodTarget_nonneg hπ0
  have hTP := prodScan_stationary hπ0 hks pairs
  have hb : 0 < prodTarget π fun _ => (∅ : Finset C) := prod_pos fun i _ => by
    by_cases hi : i ∈ red
    · exact hD i hi
    · exact ((hR i hi).1.target_pos ∅).2 (hR i hi).2.2.2
  have hstep : ∀ x, 0 < prodTarget π x → ∃ y,
      0 < Matrix.of (prodScanKernel π (mixKernel red π w q rev) pairs) x y ∧
        ∀ i, ∃ j, (y i).card ≤ (x j).card - 1 := by
    intro x hx
    have hxi : ∀ i, 0 < π i (x i) := fun i => by
      by_contra hc
      have h0 : π i (x i) = 0 := le_antisymm (not_lt.1 hc) (hπ0 i _)
      unfold prodTarget at hx
      rw [prod_eq_zero (mem_univ i) h0] at hx
      exact lt_irrefl _ hx
    set z : Fin L → Finset C := fun i => if i ∈ red then ∅ else dropOne (x i) with hz
    have hK : 0 < prodKernel (mixKernel red π w q rev) x z :=
      (prodKernel_pos_iff hk0 _ _).2 fun i => by
        simp only [hz, mixKernel]
        by_cases hi : i ∈ red
        · rw [if_pos hi, if_pos hi]
          exact div_pos (hD i hi) (lt_of_lt_of_le (hD i hi)
            (single_le_sum (fun u _ => hπ0 i u) (mem_univ ∅)))
        · rw [if_neg hi, if_neg hi]
          have h := (hR i hi).1
          exact h.dropOne_pos (hR i hi).2.2.1 ((h.target_pos _).1 (hxi i))
    obtain ⟨y, hy, hyc⟩ := prodScan_step hπ0 hk0 pairs hK
    refine ⟨y, hy, fun i => ?_⟩
    obtain ⟨j, hj⟩ := hyc i
    refine ⟨j, ?_⟩
    rw [hj, hz]
    by_cases hjr : j ∈ red
    · simp [hjr]
    · simp only [if_neg hjr, card_dropOne, le_refl]
  obtain ⟨δ, hδ, hconv⟩ := converges_of_reach hP0
    (prodScan_stochastic π hk1 pairs) hT0 hTP hb (N := Fintype.card C + 1) (by omega)
    fun x hx => reach_empty hP0 hT0 hTP hstep _ x hx
      fun i => (card_le_univ _).trans (Nat.le_succ _)
  exact ⟨δ, hδ, hconv⟩

end Mixed

/-! ### The witness -/

/-- **S110's witness.** Rung `0` is S97's two-point chain and rung `1` redraws from its target. -/
theorem redraw_witness :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin 2 → Finset (Fin 2)),
      0 < prodTarget (fun _ : Fin 2 => twoTarget) x →
      ∑ y, |(Matrix.of (prodScanKernel (fun _ => twoTarget)
          (mixKernel {1} (fun _ => twoTarget) (fun _ => twoSelect) (fun _ => twoPropose)
            fun _ j => !j) [(0, 1)]) ^ n) x y -
        prodTarget (fun _ : Fin 2 => twoTarget) y /
          ∑ u, prodTarget (fun _ : Fin 2 => twoTarget) u| ≤
        2 * (1 - δ) ^ (n / (Fintype.card (Fin 2) + 1)) :=
  mixed_converges (F := fun _ => twoFamily) (b := fun _ => false) (d := fun _ => true) {1}
    (fun _ => twoHyp.target_nonneg)
    (fun _ _ => ⟨twoHyp, fun j => Bool.not_not j, twoPoint_stay,
      by simp only [twoFamily, Set.mem_setOf_eq]; decide⟩)
    (fun _ _ => by rw [twoTarget, if_neg (by decide)]; norm_num) [(0, 1)]

end ReversibleJump
