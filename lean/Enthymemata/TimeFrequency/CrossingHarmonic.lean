import Enthymemata.TimeFrequency.CrossingObservation

/-! # Dirichlet energy of the graph built from the masked crossing -/

namespace TimeFrequency.Crossing
noncomputable section

def edgeEnergy {V : Type} (es : Edges V) (f : V → ℝ) :=
  (es.map fun ((i,j),w) ↦ w * (f i - f j)^2).sum

def values (z h p n : ℝ) : Vertex → ℝ
  | .query => z
  | .history => h
  | .anchor true => p
  | .anchor false => n

def seriesWeight (u v : ℝ) := u*v/(u+v)
def strength (c g : ℝ) := g/(2*c+g)
def harmonic (c g : ℝ) (x : Available) :=
  ((endpoint x).map fun r ↦ orientation r * strength c g).getD 0

/-- The boundary quadratic form for arbitrary anchor data. -/
def reduced (c g : ℝ) (r : Bool) (z p n : ℝ) :=
  c*(z-p)^2 + c*(z-n)^2 + g*(z-(if r then p else n))^2

theorem full_energy (c u v ρ z h : ℝ) (r : Bool) :
    edgeEnergy (edges c (ρ*u) (ρ*v) (some r)) (values z h 1 (-1)) =
      c*(z-1)^2 + c*(z+1)^2 + ρ*u*(z-h)^2 + ρ*v*(h-orientation r)^2 := by
  cases r <;> simp [edges, edgeEnergy, values, orientation] <;> ring

def historyFit (u v z R : ℝ) := (u*z+v*R)/(u+v)

theorem eliminate_history {u v : ℝ} (hu : 0 < u) (hv : 0 < v) (c ρ z h : ℝ) (r : Bool) :
    edgeEnergy (edges c (ρ*u) (ρ*v) (some r)) (values z h 1 (-1)) =
      reduced c (ρ * seriesWeight u v) r z 1 (-1) +
        ρ*(u+v)*(h-historyFit u v z (orientation r))^2 := by
  rw [full_energy]
  have huv := (add_pos hu hv).ne'
  cases r <;> simp [reduced, seriesWeight, historyFit, orientation] <;> field_simp <;> ring

theorem strength_increases {c g k : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (h : g < k) :
    strength c g < strength c k := by
  apply (div_lt_div_iff₀ (by positivity : 0 < 2*c+g) (by linarith : 0 < 2*c+k)).mpr
  nlinarith [mul_pos hc (sub_pos.mpr h)]

theorem age_increases {c u v a b : ℝ} (hc : 0 < c) (hu : 0 < u) (hv : 0 < v)
    (ha : 0 ≤ a) (hab : a < b) :
    strength c (a * seriesWeight u v) < strength c (b * seriesWeight u v) := by
  have hd : 0 < seriesWeight u v := by unfold seriesWeight; positivity
  exact strength_increases hc (mul_nonneg ha hd.le) (mul_lt_mul_of_pos_right hab hd)

theorem strength_rescale {w c u v : ℝ} (hw : 0 < w) (hu : 0 < u)
    (hv : 0 < v) (ρ : ℝ) :
    strength (w*c) (ρ * seriesWeight (w*u) (w*v)) = strength c (ρ * seriesWeight u v) := by
  have h : seriesWeight (w*u) (w*v) = w * seriesWeight u v := by
    unfold seriesWeight
    rw [← mul_add]
    field_simp
  rw [h]
  unfold strength
  rw [show 2*(w*c)+ρ*(w*seriesWeight u v) = w*(2*c+ρ*seriesWeight u v) by ring,
    show ρ*(w*seriesWeight u v) = w*(ρ*seriesWeight u v) by ring, mul_div_mul_left _ _ hw.ne']

theorem query_square {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (r : Bool) (z : ℝ) :
    let fit := orientation r * strength c g
    reduced c g r z 1 (-1) - reduced c g r fit 1 (-1) = (2*c+g)*(z-fit)^2 := by
  have h : 2*c+g ≠ 0 := by positivity
  cases r <;> simp [reduced, orientation, strength] <;> field_simp <;> ring

theorem query_minimum {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (r : Bool) (z : ℝ) :
    let fit := orientation r * strength c g
    reduced c g r fit 1 (-1) ≤ reduced c g r z 1 (-1) ∧
    (reduced c g r fit 1 (-1) = reduced c g r z 1 (-1) ↔ z = fit) := by
  have h := query_square hc hg r z
  dsimp only at h ⊢
  have hp : 0 < 2*c+g := by positivity
  constructor
  · linarith [mul_nonneg hp.le (sq_nonneg (z-orientation r * strength c g))]
  · constructor
    · intro he
      have hz := (mul_eq_zero.mp (show (2*c+g)*(z-orientation r*strength c g)^2 = 0 by linarith))
      rcases hz with hz | hz
      · exact False.elim (hp.ne' hz)
      · nlinarith
    · rintro rfl
      rfl

theorem zero_age (c u v z h : ℝ) (r : Bool) :
    edgeEnergy (edges c (0*u) (0*v) (some r)) (values z h 1 (-1)) = 2*c*(z^2+1) ∧
    strength c 0 = 0 := by rw [full_energy]; simp [strength]; ring

def swapForm (F : ℝ → ℝ → ℝ → ℝ) := fun z p n ↦ F z n p

theorem swap_conjugacy (c g : ℝ) : swapForm (reduced c g true) = reduced c g false := by
  funext z p n
  simp [swapForm, reduced]
  ring

theorem pooled_summaries {T : Type} (summary : (ℝ → ℝ → ℝ → ℝ) → T)
    (inv : ∀ F, summary (swapForm F) = summary F) (c g : ℝ) :
    summary (reduced c g true) = summary (reduced c g false) := by rw [← swap_conjugacy, inv]

theorem fixed_anchor_difference (c g : ℝ) :
    orientation true * strength c g - orientation false * strength c g = 2 * strength c g := by
  simp [orientation, two_mul]

theorem waveform_loss (r : Bool) {γ : ℝ} (hγ : 0 < γ) (c g : ℝ) :
    (harmonic c g (recording r r γ).input - target γ (recording r r γ))^2 = (1-strength c g)^2 := by
  rw [harmonic, measured_endpoint r r hγ, target_eq r r hγ]
  cases r <;> simp [orientation] <;> ring

theorem erased_prediction (r s : Bool) (γ c g : ℝ) :
    harmonic c g (erase (recording r s γ)).input = 0 := by simp [harmonic, erased_endpoint]

theorem unit_harmonic : seriesWeight 1 1 = 1/2 ∧ strength 1 (seriesWeight 1 1) = 1/5 ∧
    (1-strength 1 (seriesWeight 1 1))^2 = 16/25 := by norm_num [seriesWeight,strength]

theorem minimizing_history {c u v ρ : ℝ} (hu : 0 < u) (hv : 0 < v) (hρ : 0 ≤ ρ)
    (z h : ℝ) (r : Bool) :
    let E := fun k ↦ edgeEnergy (edges c (ρ*u) (ρ*v) (some r)) (values z k 1 (-1))
    E (historyFit u v z (orientation r)) ≤ E h := by
  dsimp only
  rw [eliminate_history hu hv, eliminate_history hu hv]
  simp only [sub_self, zero_pow (by decide : 2 ≠ 0), mul_zero, add_zero, le_add_iff_nonneg_right]
  positivity

theorem pooled_loss {T : Type} (summary : (ℝ → ℝ → ℝ → ℝ) → T)
    (inv : ∀ F, summary (swapForm F) = summary F) (decode : T → ℝ) (c g : ℝ) :
    let z := fun r ↦ decode (summary (reduced c g r))
    ((z true - 1)^2 + (z false + 1)^2)/2 = 1 + (z false)^2 := by
  dsimp only
  rw [pooled_summaries summary inv]
  ring

theorem relabelled_minimum {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (z : ℝ) :
    reduced c g false (strength c g) (-1) 1 ≤ reduced c g false z (-1) 1 ∧
    (reduced c g false (strength c g) (-1) 1 = reduced c g false z (-1) 1 ↔ z = strength c g) := by
  rw [← swap_conjugacy]
  simpa only [swapForm, orientation, if_true, one_mul] using query_minimum hc hg true z

#print axioms relabelled_minimum
#print axioms minimizing_history
#print axioms pooled_loss
#print axioms full_energy
#print axioms eliminate_history
#print axioms strength_increases
#print axioms age_increases
#print axioms strength_rescale
#print axioms query_square
#print axioms query_minimum
#print axioms zero_age
#print axioms swap_conjugacy
#print axioms pooled_summaries
#print axioms fixed_anchor_difference
#print axioms waveform_loss
#print axioms erased_prediction
#print axioms unit_harmonic

end
end TimeFrequency.Crossing
