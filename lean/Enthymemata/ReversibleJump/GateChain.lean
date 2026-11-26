import Enthymemata.Spline.GateFamily
import Enthymemata.ReversibleJump.PoincareVariance

/-!
# The gate's family as a chain on a candidate set (S109)

Statement S109 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`. `gateFamily`
lives in `Finset ℝ`; `ReachHyp` asks for a finite type of candidates. The candidates are the
subtype of a finite set of knot locations, and a configuration is admitted when its knot set passes
the gate.

* `locs`, `gateCands`, `gateCands_downClosed`, `empty_mem_gateCands` (S109a).
* `gateSelect`, `gatePropose`, `gate_reachHyp`, `gate_reachHyp_of`, `gate_stay` (S109b): a death
  that proposes each knot and a birth that proposes each candidate give `ReachHyp`, and so do any
  moves meeting its move fields. The bundle at the gate:
  `gate_aperiodic` (S97), `gate_converges` (S99b), `gate_mse_le` (S102f), `gate_exists_poincare`
  (S105c), `gate_share` (S106h).
* `gate_scan_converges` (S109c): S99c with every rung over the gate's family.
* `gate_witness`: two sites, two candidates; the family holds `∅` and `{1/4}` but not `{1/2}`.
-/

open Finset

namespace ReversibleJump

section Gate

variable {cand : Finset ℝ}

/-- A configuration of candidates as its set of knot locations. -/
def locs (S : Finset cand) : Finset ℝ := S.map (Function.Embedding.subtype _)

theorem locs_subset {S T : Finset cand} (h : S ⊆ T) : locs S ⊆ locs T := map_subset_map.2 h

theorem locs_empty : locs (∅ : Finset cand) = ∅ := map_empty _

/-- **The gate's family on the candidates**: the configurations whose knot set passes the gate. -/
def gateCands (cand : Finset ℝ) (lo hi : ℝ) (m : ℕ) {ι : Type*} (s : Finset ι) (x wt : ι → ℝ)
    (c : ℝ) : Set (Finset cand) :=
  {S | locs S ∈ Spline.gateFamily cand lo hi m s x wt c}

variable {lo hi : ℝ} {m : ℕ} {ι : Type*} {s : Finset ι} {x wt : ι → ℝ} {c : ℝ}

/-- **S109a.** The family is closed under subsets. -/
theorem gateCands_downClosed (hm : 1 ≤ m) (hlh : lo < hi)
    (hcands : ∀ z ∈ cand, z ∈ Set.Ioo lo hi) (hwt : ∀ i ∈ s, 0 ≤ wt i) :
    DownClosed (gateCands cand lo hi m s x wt c) := fun S hS T hTS =>
  Spline.gateFamily_downClosed hm hlh hcands hwt (locs S) hS (locs T) (locs_subset hTS)

/-- **S109a.** It contains `∅` when the knot-free configuration passes the gate. -/
theorem empty_mem_gateCands (h0 : (∅ : Finset ℝ) ∈ Spline.gateFamily cand lo hi m s x wt c) :
    (∅ : Finset cand) ∈ gateCands cand lo hi m s x wt c := by
  change locs (∅ : Finset cand) ∈ Spline.gateFamily cand lo hi m s x wt c
  rw [locs_empty]
  exact h0

/-- Selection: each move with probability `1/3`, so the chain stays with probability at least
`1/3`. -/
noncomputable def gateSelect (_ : Bool) (_ : Finset cand) : ℝ := 1 / 3

/-- Proposals with weight `2^{−|cand|}`: a death (`true`) to each configuration with one candidate
removed, a birth (`false`) to each with one added. -/
noncomputable def gatePropose : Bool → Finset cand → Finset cand → ℝ
  | true, S, T => if T ⊆ S ∧ T.card + 1 = S.card then 1 / 2 ^ cand.card else 0
  | false, S, T => if S ⊆ T ∧ S.card + 1 = T.card then 1 / 2 ^ cand.card else 0

theorem gatePropose_nonneg (j : Bool) (S T : Finset cand) : 0 ≤ gatePropose j S T := by
  cases j <;> simp only [gatePropose] <;> split_ifs <;> positivity

theorem gatePropose_le (j : Bool) (S T : Finset cand) :
    gatePropose j S T ≤ 1 / 2 ^ cand.card := by
  cases j <;> simp only [gatePropose] <;> split_ifs <;> first | exact le_rfl | positivity

theorem gatePropose_sum (j : Bool) (S : Finset cand) : ∑ T, gatePropose j S T ≤ 1 := by
  calc ∑ T, gatePropose j S T ≤ ∑ _T : Finset cand, (1 / 2 ^ cand.card : ℝ) :=
        sum_le_sum fun T _ => gatePropose_le j S T
    _ = 1 := by
        rw [sum_const, card_univ, Fintype.card_finset, Fintype.card_coe, nsmul_eq_mul]
        push_cast
        field_simp

variable {π : Finset cand → ℝ}

/-- **S109b.** A target positive exactly on the gate's family, with `gateSelect` and
`gatePropose`, meets `ReachHyp`. -/
theorem gate_reachHyp (hm : 1 ≤ m) (hlh : lo < hi) (hcands : ∀ z ∈ cand, z ∈ Set.Ioo lo hi)
    (hwt : ∀ i ∈ s, 0 ≤ wt i) (hπ0 : ∀ S, 0 ≤ π S)
    (hπF : ∀ S, 0 < π S ↔ S ∈ gateCands cand lo hi m s x wt c) :
    ReachHyp (gateCands cand lo hi m s x wt c) π gateSelect gatePropose (fun j => !j) false
      true where
  down := gateCands_downClosed hm hlh hcands hwt
  target_nonneg := hπ0
  target_pos := hπF
  w_nonneg _ _ := by unfold gateSelect; norm_num
  q_nonneg := gatePropose_nonneg
  w_sum _ := by simp only [gateSelect, Fintype.sum_bool]; norm_num
  q_sum := gatePropose_sum
  rev_d := rfl
  rev_b := rfl
  death S _ _ := ⟨by unfold gateSelect; norm_num, fun z hz => by
    simp only [gatePropose]
    rw [if_pos ⟨erase_subset z S, by
      rw [card_erase_of_mem hz]; have := card_pos.2 ⟨z, hz⟩; omega⟩]
    positivity⟩
  birth S _ z hz _ := ⟨by unfold gateSelect; norm_num, by
    simp only [gatePropose]
    rw [if_pos ⟨subset_insert z S, by rw [card_insert_of_notMem hz]⟩]
    positivity⟩

/-- **S109b, for any moves.** Selection weights `w` and proposals `q` that meet `ReachHyp`'s move
fields on the gate's family, with a target positive exactly on it, meet `ReachHyp`: the family is
down-closed (`gateCands_downClosed`). So the engine's own moves reach S97 to S106 through
`ReachHyp`'s theorems, given a stay at `∅`; `gate_reachHyp` is the instance at `gateSelect` and
`gatePropose`. -/
theorem gate_reachHyp_of {J : Type*} [Fintype J] {w : J → Finset cand → ℝ}
    {q : J → Finset cand → Finset cand → ℝ} {rev : J → J} {b d : J} (hm : 1 ≤ m) (hlh : lo < hi)
    (hcands : ∀ z ∈ cand, z ∈ Set.Ioo lo hi) (hwt : ∀ i ∈ s, 0 ≤ wt i) (hπ0 : ∀ S, 0 ≤ π S)
    (hπF : ∀ S, 0 < π S ↔ S ∈ gateCands cand lo hi m s x wt c)
    (hw0 : ∀ j S, 0 ≤ w j S) (hq0 : ∀ j S T, 0 ≤ q j S T) (hw1 : ∀ S, ∑ j, w j S ≤ 1)
    (hq1 : ∀ j S, ∑ T, q j S T ≤ 1) (hrd : rev d = b) (hrb : rev b = d)
    (hdeath : ∀ S ∈ gateCands cand lo hi m s x wt c, S.Nonempty →
      0 < w d S ∧ ∀ z ∈ S, 0 < q d S (S.erase z))
    (hbirth : ∀ S ∈ gateCands cand lo hi m s x wt c, ∀ z ∉ S,
      insert z S ∈ gateCands cand lo hi m s x wt c → 0 < w b S ∧ 0 < q b S (insert z S)) :
    ReachHyp (gateCands cand lo hi m s x wt c) π w q rev b d :=
  ⟨gateCands_downClosed hm hlh hcands hwt, hπ0, hπF, hw0, hq0, hw1, hq1, hrd, hrb, hdeath, hbirth⟩

/-- **S109b.** The chain stays at `∅` with probability at least `1/3`. -/
theorem gate_stay (hπ0 : ∀ S, 0 ≤ π S) :
    0 < kernelMatrix π gateSelect gatePropose (fun j => !j) (∅ : Finset cand) ∅ := by
  have h := moveKernel_self_ge (rev := fun j : Bool => !j) (w := gateSelect) (q := gatePropose) hπ0
    (fun _ _ => by unfold gateSelect; norm_num) gatePropose_nonneg (∅ : Finset cand)
  have hsum : ∑ j, gateSelect (cand := cand) j ∅ * ∑ u, gatePropose (cand := cand) j ∅ u ≤
      2 / 3 := by
    rw [Fintype.sum_bool]
    simp only [gateSelect]
    linarith [gatePropose_sum true (∅ : Finset cand), gatePropose_sum false (∅ : Finset cand)]
  change 0 < moveKernel π gateSelect gatePropose (fun j => !j) ∅ ∅
  linarith

section Bundle

variable (hm : 1 ≤ m) (hlh : lo < hi) (hcands : ∀ z ∈ cand, z ∈ Set.Ioo lo hi)
  (hwt : ∀ i ∈ s, 0 ≤ wt i) (h0 : (∅ : Finset ℝ) ∈ Spline.gateFamily cand lo hi m s x wt c)
  (hπ0 : ∀ S, 0 ≤ π S) (hπF : ∀ S, 0 < π S ↔ S ∈ gateCands cand lo hi m s x wt c)
include hm hlh hcands hwt h0 hπ0 hπF

omit h0 in
/-- **S97 at the gate.** Every power from `|S| + |T|` on is positive between admitted
configurations. -/
theorem gate_aperiodic {S T : Finset cand} (hS : S ∈ gateCands cand lo hi m s x wt c)
    (hT : T ∈ gateCands cand lo hi m s x wt c) {n : ℕ} (hn : S.card + T.card ≤ n) :
    0 < (kernelMatrix π gateSelect gatePropose (fun j => !j) ^ n) S T :=
  (gate_reachHyp hm hlh hcands hwt hπ0 hπF).aperiodic (gate_stay hπ0) hS hT hn

/-- **S99b at the gate.** -/
theorem gate_converges :
    ∃ δ > 0, ∀ (n : ℕ), ∀ S ∈ gateCands cand lo hi m s x wt c,
      ∑ T, |(kernelMatrix π gateSelect gatePropose (fun j => !j) ^ n) S T - π T / ∑ u, π u| ≤
        2 * (1 - δ) ^ (n / (2 * Fintype.card cand + 1)) :=
  (gate_reachHyp hm hlh hcands hwt hπ0 hπF).converges (fun j => Bool.not_not j) (gate_stay hπ0)
    (empty_mem_gateCands h0)

/-- **S102f at the gate.** -/
theorem gate_mse_le :
    ∃ δ > 0, ∀ (g : Finset cand → ℝ) (G : ℝ), (∀ t, |g t| ≤ G) →
      ∀ S ∈ gateCands cand lo hi m s x wt c, ∀ n : ℕ,
        |mseMatrix (kernelMatrix π gateSelect gatePropose fun j => !j)
            (fun t => π t / ∑ u, π u) g S n| ≤
          8 * G ^ 2 * ((2 * Fintype.card cand + 1 : ℕ) : ℝ) / (δ * n) :=
  (gate_reachHyp hm hlh hcands hwt hπ0 hπF).mse_le (fun j => Bool.not_not j) (gate_stay hπ0)
    (empty_mem_gateCands h0)

/-- **S105c at the gate.** With at least one candidate, the chain has a positive Poincaré
constant. -/
theorem gate_exists_poincare (hC : 0 < Fintype.card cand) :
    ∃ κ > 0, Poincare (flow (fun S => π S / ∑ v, π v)
      (kernelMatrix π gateSelect gatePropose fun j => !j)) (fun S => π S / ∑ v, π v) κ :=
  (gate_reachHyp hm hlh hcands hwt hπ0 hπF).exists_poincare (fun j => Bool.not_not j)
    (empty_mem_gateCands h0) hC

/-- **S106h at the gate.** With `q₀` the least flow of a removal: the share of `t` stationary draws
in `E` is within mean square `4·|C|·μ(E)·μ(Eᶜ)/(q₀·t)` of `μ(E)`, and from an admitted start after a
burn-in `r` within that plus `8·(1 − δ)^⌊r/(2·|C| + 1)⌋`. -/
theorem gate_share (hC : 0 < Fintype.card cand) :
    ∃ q₀ > 0, ∃ δ > 0, ∀ (E : Finset (Finset cand)) (t : ℕ), 1 ≤ t →
      ∑ S, (π S / ∑ v, π v) * mseMatrix (kernelMatrix π gateSelect gatePropose fun j => !j)
          (fun S => π S / ∑ v, π v) (ind E) S t ≤
          4 * Fintype.card cand * (mass (fun S => π S / ∑ v, π v) E *
            mass (fun S => π S / ∑ v, π v) Eᶜ) / (q₀ * t) ∧
        4 * Fintype.card cand * (mass (fun S => π S / ∑ v, π v) E *
            mass (fun S => π S / ∑ v, π v) Eᶜ) / (q₀ * t) ≤ Fintype.card cand / (q₀ * t) ∧
        ∀ S ∈ gateCands cand lo hi m s x wt c, ∀ r : ℕ,
          (∑ a ∈ range t, ∑ u ∈ range t,
              moment2 (kernelMatrix π gateSelect gatePropose fun j => !j)
                (fun S => π S / ∑ v, π v) (ind E) S (r + min a u) (r + max a u)) / t ^ 2 ≤
            4 * Fintype.card cand * (mass (fun S => π S / ∑ v, π v) E *
              mass (fun S => π S / ∑ v, π v) Eᶜ) / (q₀ * t) +
              8 * (1 - δ) ^ (r / (2 * Fintype.card cand + 1)) := by
  have h := gate_reachHyp hm hlh hcands hwt hπ0 hπF
  obtain ⟨q₀, hq₀, hq⟩ := h.exists_q0 (empty_mem_gateCands h0)
  exact ⟨q₀, hq₀, h.share_poincare (fun j => Bool.not_not j) (gate_stay hπ0)
    (empty_mem_gateCands h0) hC _ rfl hq₀ hq⟩

omit hπ0 hπF in
/-- **S109c.** S99c with every rung over the gate's family, each with its own target positive
exactly on it: the scan converges with `r = |C| + 1`. -/
theorem gate_scan_converges {L : ℕ} {ρ : Fin L → Finset cand → ℝ} (hρ0 : ∀ i S, 0 ≤ ρ i S)
    (hρF : ∀ i S, 0 < ρ i S ↔ S ∈ gateCands cand lo hi m s x wt c)
    (pairs : List (Fin L × Fin L)) :
    ∃ δ > 0, ∀ (n : ℕ) (y : Fin L → Finset cand),
      (∀ i, y i ∈ gateCands cand lo hi m s x wt c) →
      ∑ z, |(Matrix.of (prodScanKernel ρ
          (rungKernel ρ (fun _ => gateSelect) (fun _ => gatePropose) fun _ j => !j) pairs) ^ n)
            y z - prodTarget ρ z / ∑ u, prodTarget ρ u| ≤
        2 * (1 - δ) ^ (n / (Fintype.card cand + 1)) :=
  scan_converges (F := fun _ => gateCands cand lo hi m s x wt c) (b := fun _ => false)
    (d := fun _ => true) (fun i => gate_reachHyp hm hlh hcands hwt (hρ0 i) (hρF i))
    (fun i => gate_stay (hρ0 i)) (fun _ j => Bool.not_not j)
    (fun _ => empty_mem_gateCands h0) pairs

end Bundle

end Gate

/-! ### The witness -/

section Witness

open Spline

/-- The witness's candidates. -/
noncomputable def wCands : Finset ℝ := {1 / 4, 1 / 2}

/-- The witness's sites. -/
noncomputable def wSites : Fin 2 → ℝ := ![1 / 8, 3 / 8]

/-- The witness's family: order `1` on `[0, 1]`, unit weights, the gate at `1`. -/
def wFamily : Set (Finset wCands) :=
  gateCands wCands 0 1 1 univ wSites (fun _ => 1) 1

theorem knotSeq_single (lo hi a : ℝ) : knotSeq lo hi 1 {a} 1 = a := by
  rw [knotSeq_of_mem le_rfl (by simp)]
  exact mem_singleton.1 (({a} : Finset ℝ).orderEmbOfFin_mem rfl ⟨1 - 1, by simp⟩)

/-- One knot at `1/4`: each of the spans `[0, 1/4)` and `[1/4, 1)` holds a site, so the gate at `1`
passes. -/
theorem gate_quarter :
    Gate (univ : Finset (Fin 2)) (knotSeq 0 1 1 {1 / 4}) 1 (1 + ({1 / 4} : Finset ℝ).card) wSites
      (fun _ => 1) 1 := by
  have u0 : knotSeq 0 1 1 {(1 / 4 : ℝ)} 0 = 0 := knotSeq_of_lt (by norm_num)
  have u1 : knotSeq 0 1 1 {(1 / 4 : ℝ)} 1 = 1 / 4 := knotSeq_single 0 1 (1 / 4)
  have u2 : knotSeq 0 1 1 {(1 / 4 : ℝ)} 2 = 1 := knotSeq_of_ge (by simp)
  rw [show 1 + ({1 / 4} : Finset ℝ).card = 2 by simp]
  intro j hj
  interval_cases j <;>
    simp only [clamped, bspline, u0, u1, u2, Fin.sum_univ_two, wSites, Matrix.cons_val_zero,
      Matrix.cons_val_one, one_mul] <;> norm_num

/-- One knot at `1/2`: the span `[1/2, 1)` holds no site, so the gate at `1` fails. -/
theorem not_gate_half :
    ¬ Gate (univ : Finset (Fin 2)) (knotSeq 0 1 1 {1 / 2}) 1 (1 + ({1 / 2} : Finset ℝ).card)
      wSites (fun _ => 1) 1 := by
  have u1 : knotSeq 0 1 1 {(1 / 2 : ℝ)} 1 = 1 / 2 := knotSeq_single 0 1 (1 / 2)
  have u2 : knotSeq 0 1 1 {(1 / 2 : ℝ)} 2 = 1 := knotSeq_of_ge (by simp)
  rw [show 1 + ({1 / 2} : Finset ℝ).card = 2 by simp]
  intro hg
  have := hg 1 (by norm_num)
  simp only [clamped, bspline, u1, u2, Fin.sum_univ_two, wSites, Matrix.cons_val_zero,
    Matrix.cons_val_one, one_mul] at this
  norm_num at this

theorem quarter_mem : (1 / 4 : ℝ) ∈ wCands := by simp [wCands]

theorem half_mem : (1 / 2 : ℝ) ∈ wCands := by simp [wCands]

/-- **S109's witness.** The family holds `∅` and `{1/4}` but not `{1/2}`: it is neither every
configuration nor `∅` alone. -/
theorem gate_witness :
    (∅ : Finset wCands) ∈ wFamily ∧ ({⟨1 / 4, quarter_mem⟩} : Finset wCands) ∈ wFamily ∧
      ({⟨1 / 2, half_mem⟩} : Finset wCands) ∉ wFamily := by
  have hl : ∀ (a : ℝ) (ha : a ∈ wCands), locs ({⟨a, ha⟩} : Finset wCands) = {a} := fun a ha => by
    simp [locs]
  refine ⟨?_, ?_, ?_⟩
  · refine empty_mem_gateCands ⟨empty_subset _, fun j hj => ?_⟩
    simp only [card_empty, add_zero] at hj
    obtain rfl : j = 0 := by omega
    have u0 : knotSeq 0 1 1 (∅ : Finset ℝ) 0 = 0 := knotSeq_of_lt (by norm_num)
    have u1 : knotSeq 0 1 1 (∅ : Finset ℝ) 1 = 1 := knotSeq_of_ge (by simp)
    simp only [card_empty, add_zero, clamped, bspline, u0, u1, Fin.sum_univ_two, wSites,
      Matrix.cons_val_zero, Matrix.cons_val_one, one_mul]
    norm_num
  · change locs _ ∈ gateFamily wCands 0 1 1 univ wSites (fun _ => 1) 1
    rw [hl]
    exact ⟨by simp [wCands], gate_quarter⟩
  · change locs _ ∉ gateFamily wCands 0 1 1 univ wSites (fun _ => 1) 1
    rw [hl]
    rintro ⟨-, hg⟩
    exact not_gate_half hg

end Witness

end ReversibleJump
