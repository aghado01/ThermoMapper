import Mathlib.Topology.MetricSpace.HausdorffDimension
import Mathlib.MeasureTheory.Measure.Hausdorff

/-! # The axes that remove a crossing

Two feature fields `φ₁, φ₂ : ℝ^m → ℝ^k` have graphs that meet after an offset `c` exactly when
`c` is in the range of `φ₁ − φ₂`. For Lipschitz fields that range has Hausdorff dimension at most
`m`, so for `m < k` it is Lebesgue-null and the graphs are disjoint for almost every offset
(`ae_graphs_disjoint`). For `k ≤ m` the projection on the first `k` coordinates against `0` meets
for every offset (`meetOffsets_proj`). So tracks over time (`m = 1`) need two coordinates and
fields over the time-frequency plane (`m = 2`) need three. -/

open MeasureTheory Set

open scoped NNReal ENNReal

namespace TimeFrequency.FeatureLifts

variable {m k : ℕ}

/-- The offsets at which the two graphs meet. -/
def meetOffsets (φ₁ φ₂ : (Fin m → ℝ) → (Fin k → ℝ)) : Set (Fin k → ℝ) :=
  {c | ∃ z, φ₁ z = φ₂ z + c}

theorem meetOffsets_eq_range (φ₁ φ₂ : (Fin m → ℝ) → (Fin k → ℝ)) :
    meetOffsets φ₁ φ₂ = range (φ₁ - φ₂) := by
  ext c
  simp only [meetOffsets, mem_setOf_eq, mem_range, Pi.sub_apply]
  exact exists_congr fun z => ⟨fun h => by rw [h]; abel, fun h => by rw [← h]; abel⟩

/-- **The offsets that fail are null when `m < k`.** They are the range of the Lipschitz map
`φ₁ − φ₂`, of Hausdorff dimension at most `m`. -/
theorem volume_meetOffsets (hmk : m < k) {φ₁ φ₂ : (Fin m → ℝ) → (Fin k → ℝ)} {K₁ K₂ : ℝ≥0}
    (h₁ : LipschitzWith K₁ φ₁) (h₂ : LipschitzWith K₂ φ₂) : volume (meetOffsets φ₁ φ₂) = 0 := by
  rw [meetOffsets_eq_range]
  have hdim : dimH (range (φ₁ - φ₂)) < ((k : ℝ≥0) : ℝ≥0∞) := by
    calc dimH (range (φ₁ - φ₂)) ≤ dimH (univ : Set (Fin m → ℝ)) := (h₁.sub h₂).dimH_range_le
      _ = m := Real.dimH_univ_pi_fin m
      _ < ((k : ℝ≥0) : ℝ≥0∞) := by
        rw [ENNReal.coe_natCast]
        exact_mod_cast hmk
  have h := hausdorffMeasure_of_dimH_lt hdim
  rw [← hausdorffMeasure_pi_real, Fintype.card_fin]
  simpa using h

/-- **Graphs disjoint for almost every offset when `k > m`.** -/
theorem ae_graphs_disjoint (hmk : m < k) {φ₁ φ₂ : (Fin m → ℝ) → (Fin k → ℝ)} {K₁ K₂ : ℝ≥0}
    (h₁ : LipschitzWith K₁ φ₁) (h₂ : LipschitzWith K₂ φ₂) :
    ∀ᵐ c ∂(volume : Measure (Fin k → ℝ)), ∀ z, φ₁ z ≠ φ₂ z + c := by
  rw [ae_iff]
  have : {c : Fin k → ℝ | ¬ ∀ z, φ₁ z ≠ φ₂ z + c} = meetOffsets φ₁ φ₂ := by
    ext c
    simp [meetOffsets]
  rw [this]
  exact volume_meetOffsets hmk h₁ h₂

/-- The projection on the first `k` coordinates. -/
def proj (hkm : k ≤ m) (z : Fin m → ℝ) : Fin k → ℝ := fun i => z (Fin.castLE hkm i)

theorem lipschitz_proj (hkm : k ≤ m) : LipschitzWith 1 (proj hkm) :=
  LipschitzWith.of_dist_le_mul fun z z' => by
    rw [NNReal.coe_one, one_mul, dist_pi_le_iff dist_nonneg]
    exact fun i => dist_le_pi_dist z z' (Fin.castLE hkm i)

/-- **When `k ≤ m` the graphs can meet for every offset**: the projection against `0`. -/
theorem meetOffsets_proj (hkm : k ≤ m) : meetOffsets (proj hkm) 0 = univ := by
  ext c
  simp only [meetOffsets, mem_setOf_eq, Pi.zero_apply, zero_add, mem_univ, iff_true]
  refine ⟨fun j => if h : (j : ℕ) < k then c ⟨j, h⟩ else 0, funext fun i => ?_⟩
  simp [proj, i.isLt]

/-- **Tracks over time need two coordinates**: with one the projection meets for every offset, with
two Lipschitz tracks are apart for almost every offset. -/
theorem tracks (φ₁ φ₂ : (Fin 1 → ℝ) → (Fin 2 → ℝ)) {K₁ K₂ : ℝ≥0} (h₁ : LipschitzWith K₁ φ₁)
    (h₂ : LipschitzWith K₂ φ₂) :
    meetOffsets (proj (m := 1) (k := 1) le_rfl) 0 = univ ∧
      ∀ᵐ c ∂(volume : Measure (Fin 2 → ℝ)), ∀ z, φ₁ z ≠ φ₂ z + c :=
  ⟨meetOffsets_proj le_rfl, ae_graphs_disjoint (by norm_num) h₁ h₂⟩

/-- **Fields over the time-frequency plane need three coordinates.** -/
theorem fields (φ₁ φ₂ : (Fin 2 → ℝ) → (Fin 3 → ℝ)) {K₁ K₂ : ℝ≥0} (h₁ : LipschitzWith K₁ φ₁)
    (h₂ : LipschitzWith K₂ φ₂) :
    meetOffsets (proj (m := 2) (k := 2) le_rfl) 0 = univ ∧
      ∀ᵐ c ∂(volume : Measure (Fin 3 → ℝ)), ∀ z, φ₁ z ≠ φ₂ z + c :=
  ⟨meetOffsets_proj le_rfl, ae_graphs_disjoint (by norm_num) h₁ h₂⟩

/-- The track `t ↦ (t, 0)`. -/
def lineTrack (z : Fin 1 → ℝ) : Fin 2 → ℝ := ![z 0, 0]

/-- **Instance: `m = 1`, `k = 2`, `φ₁(t) = (t, 0)`, `φ₂ = 0`.** The offsets that fail are the line
`c₂ = 0`, a null set. -/
theorem line_instance :
    meetOffsets lineTrack 0 = {c | c 1 = 0} ∧ volume (meetOffsets lineTrack 0) = 0 := by
  have hL : LipschitzWith 1 lineTrack := LipschitzWith.of_dist_le_mul fun z z' => by
    rw [NNReal.coe_one, one_mul, dist_pi_le_iff dist_nonneg]
    intro i
    fin_cases i
    · simpa [lineTrack] using dist_le_pi_dist z z' 0
    · simp [lineTrack]
  refine ⟨?_, volume_meetOffsets (by norm_num) hL (LipschitzWith.const 0)⟩
  ext c
  simp only [meetOffsets, mem_setOf_eq, Pi.zero_apply, zero_add]
  constructor
  · rintro ⟨z, hz⟩
    rw [← hz]
    rfl
  · intro hc
    refine ⟨fun _ => c 0, funext fun i => ?_⟩
    fin_cases i
    · rfl
    · simp [lineTrack, hc]

#print axioms meetOffsets_eq_range
#print axioms volume_meetOffsets
#print axioms ae_graphs_disjoint
#print axioms lipschitz_proj
#print axioms meetOffsets_proj
#print axioms tracks
#print axioms fields
#print axioms line_instance

end TimeFrequency.FeatureLifts
