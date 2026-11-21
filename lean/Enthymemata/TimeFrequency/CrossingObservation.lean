import Enthymemata.TimeFrequency.CrossingWaveform

/-! # From masked samples to a weighted history edge -/

namespace TimeFrequency.Crossing
noncomputable section

/-- Report a unique winning positive bin. A tie, including silence, abstains. -/
def peak (x : Block) (lo hi : ℕ) : Option ℝ :=
  if 0 < power x lo ∧ power x hi < power x lo then some lo
  else if 0 < power x hi ∧ power x lo < power x hi then some hi else none

def anchorsPresent (x : Available) : Prop :=
  0 < power x.before 7 ∧ 0 < power x.before 9 ∧ 0 < power x.now 8

/-- The extrapolation uses two block periods. Divide harmonic velocity by two for
fundamental velocity and compare it with the two present anchor velocities. -/
def endpoint (x : Available) : Option Bool := by
  classical
  exact do
    let a ← peak x.oldest 10 22
    let b ← peak x.previous 12 20
    if anchorsPresent x ∧ b + 2 * (b-a) = 16 then
      if (b-a)/2 = 8-7 then some true else if (b-a)/2 = 8-9 then some false else none
    else none


theorem measured_bins (r s : Bool) (γ : ℝ) :
    let x := (recording r s γ).input
    (power x.oldest 10, power x.oldest 22) = (if r then (γ^2,0) else (0,γ^2)) ∧
    (power x.previous 12, power x.previous 20) = (if r then (γ^2,0) else (0,γ^2)) ∧
    (power x.before 7, power x.before 9, power x.now 8) = (1,1,4) := by
  cases r <;> simp only [recording, Bool.false_eq_true, if_false, if_true] <;> bins <;>
    simp [sq]

theorem measured_fundamentals (r s : Bool) (γ : ℝ) :
    let x := (recording r s γ).input
    (power x.oldest 5, power x.oldest 11, power x.previous 6, power x.previous 10) = (1,1,1,1) := by
  cases r <;> simp only [recording, Bool.false_eq_true, if_false, if_true] <;> bins

theorem measured_endpoint (r s : Bool) {γ : ℝ} (hγ : 0 < γ) :
    endpoint (recording r s γ).input = some r := by
  obtain ⟨ha,hb,hp⟩ := measured_bins r s γ
  have hpos := sq_pos_of_pos hγ
  cases r <;> simp_all [Prod.ext_iff, endpoint, peak, anchorsPresent,
    show ¬ γ^2 < 0 from not_lt.mpr hpos.le] <;> norm_num

theorem erased_endpoint (r s : Bool) (γ : ℝ) :
    endpoint (erase (recording r s γ)).input = none := by
  have h : peak (mix 5 11 0 0) 10 22 = none := by
    unfold peak
    bins
  simp [endpoint, erase, h]

inductive Vertex | query | history | anchor (positive : Bool) deriving DecidableEq
abbrev Edges (V : Type) := List ((V × V) × ℝ)

def edges (c u v : ℝ) (link : Option Bool) : Edges Vertex :=
  [((.query,.anchor true),c), ((.query,.anchor false),c)] ++
    match link with
    | none => []
    | some r => [((.query,.history),u), ((.history,.anchor r),v)]

def graph (c u v : ℝ) (x : Available) := edges c u v (endpoint x)

theorem graph_from_samples (r s : Bool) {γ : ℝ} (hγ : 0 < γ) (c u v : ℝ) :
    graph c u v (recording r s γ).input = edges c u v (some r) := by
  rw [graph, measured_endpoint r s hγ]

theorem target_mask (x : Recording) (replacement : Block) (c u v : ℝ) :
    graph c u v ({x with withheld := replacement}).input = graph c u v x.input := rfl

theorem erased_loss (predict : Available → ℝ) {γ : ℝ} (hγ : 0 < γ) :
    let loss := fun r ↦
      (predict (erase (recording r r γ)).input - target γ (erase (recording r r γ)))^2
    (loss true + loss false) / 2 = 1 + (predict (erase (recording true true γ)).input)^2 := by
  dsimp only
  change ((_ - target γ (recording true true γ))^2 +
    (_ - target γ (recording false false γ))^2)/2 = _
  rw [target_eq _ _ hγ, target_eq _ _ hγ, erased_input false false]
  simp only [orientation, if_true, Bool.false_eq_true, if_false]
  ring

theorem intact_loss (r : Bool) {γ : ℝ} (hγ : 0 < γ) :
    (((endpoint (recording r r γ).input).map orientation).getD 0 -
      target γ (recording r r γ))^2 = 0 := by
  simp [measured_endpoint r r hγ, target_eq r r hγ]

theorem relabeled_endpoint {V : Type} (names : Vertex ≃ V) (r : Bool) :
    let label := fun v ↦ match names.symm v with
      | .anchor b => orientation b
      | _ => 0
    label (names (.anchor r)) = orientation r := by simp

theorem relabeled_graph {V : Type} (names : Vertex ≃ V) (r s : Bool) {γ : ℝ} (hγ : 0 < γ)
    (c u v : ℝ) :
    ((names .history, names (.anchor r)), v) ∈
      (graph c u v (recording r s γ).input).map (fun ((i,j),w) ↦ ((names i,names j),w)) := by
  rw [graph_from_samples r s hγ]
  simp [edges]

#print axioms relabeled_graph
#print axioms measured_fundamentals
#print axioms measured_bins
#print axioms measured_endpoint
#print axioms erased_endpoint
#print axioms graph_from_samples
#print axioms target_mask
#print axioms erased_loss
#print axioms intact_loss
#print axioms relabeled_endpoint

end
end TimeFrequency.Crossing
