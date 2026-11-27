import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-! # The cost of a token error

Samples `X_s` in a real inner product space, with weights `π_s`, are coded by indexes `C(s)` with
codevectors `y_i`. A model that emits `j` with probability `T(i, j)` when `i` was intended has
distortion `Σ_s π_s Σ_j T(C(s), j)·‖X_s − y_j‖²`. After Lemma 1 of Zeger and Gersho, *Pseudo-Gray
coding* (1990), stated here for any confusion that depends on the sample only through its index:

* Under the centroid condition the distortion is the quantization distortion plus
  `Σ_{i,j} p_i·T(i, j)·‖y_i − y_j‖²`: the cross term vanishes cell by cell.
* `γ(i, j) = p_i·T(i, j)` couples the law of intended indexes with that of emitted ones, so the
  excess is the transport cost of `γ` at ground cost `‖y_i − y_j‖²`. It is at least the squared
  move of the mean codevector, and `0` exactly when `γ` moves mass only between equal codevectors.
* Without the centroid condition the split fails, and cross-entropy, which sees only `T(i, i)`,
  does not see the excess. -/

open Finset

open scoped RealInnerProductSpace

namespace TimeFrequency.TokenConfusionCost

variable {S I E : Type*} [Fintype S] [Fintype I] [DecidableEq I] [NormedAddCommGroup E]
  [InnerProductSpace ℝ E]

/-- The law of intended indexes `p_i = Σ_{C(s)=i} π_s`. -/
def intended (π : S → ℝ) (C : S → I) (i : I) : ℝ := ∑ s ∈ univ.filter (fun s => C s = i), π s

/-- The centroid condition `Σ_{C(s)=i} π_s·(X_s − y_i) = 0` for every `i`. -/
def IsCentroid (π : S → ℝ) (X : S → E) (C : S → I) (y : I → E) : Prop :=
  ∀ i, ∑ s ∈ univ.filter (fun s => C s = i), π s • (X s - y i) = 0

/-- A confusion: `T ≥ 0` with every row summing to `1`. -/
structure IsConfusion (T : I → I → ℝ) : Prop where
  nonneg : ∀ i j, 0 ≤ T i j
  row_sum : ∀ i, ∑ j, T i j = 1

/-- The distortion `Σ_s π_s Σ_j T(C(s), j)·‖X_s − y_j‖²` when `T` confuses the indexes. -/
noncomputable def distortion (π : S → ℝ) (X : S → E) (C : S → I) (y : I → E) (T : I → I → ℝ) :
    ℝ :=
  ∑ s, π s * ∑ j, T (C s) j * ‖X s - y j‖ ^ 2

/-- The quantization distortion `Σ_s π_s·‖X_s − y_{C(s)}‖²`. -/
noncomputable def quantDist (π : S → ℝ) (X : S → E) (C : S → I) (y : I → E) : ℝ :=
  ∑ s, π s * ‖X s - y (C s)‖ ^ 2

/-- The coupling `γ(i, j) = p_i·T(i, j)`. -/
def coupling (p : I → ℝ) (T : I → I → ℝ) (i j : I) : ℝ := p i * T i j

/-- The law of emitted indexes `q_j = Σ_i p_i·T(i, j)`. -/
def emitted (p : I → ℝ) (T : I → I → ℝ) (j : I) : ℝ := ∑ i, p i * T i j

/-- The transport cost `Σ_{i,j} γ(i, j)·‖y_i − y_j‖²`. -/
noncomputable def transportCost (p : I → ℝ) (y : I → E) (T : I → I → ℝ) : ℝ :=
  ∑ i, ∑ j, coupling p T i j * ‖y i - y j‖ ^ 2

omit [NormedAddCommGroup E] [InnerProductSpace ℝ E] in
/-- Summing over the samples cell by cell. -/
theorem sum_by_cell (C : S → I) (F : S → ℝ) :
    ∑ s, F s = ∑ i, ∑ s ∈ univ.filter (fun s => C s = i), F s :=
  (Finset.sum_fiberwise univ C F).symm

omit [NormedAddCommGroup E] [InnerProductSpace ℝ E] in
theorem sum_intended (π : S → ℝ) (C : S → I) : ∑ i, intended π C i = ∑ s, π s :=
  (sum_by_cell C π).symm

/-- **The split**: under the centroid condition, for every `T` whose rows sum to `1`, the
distortion is the quantization distortion plus `Σ_{i,j} p_i·T(i, j)·‖y_i − y_j‖²`. -/
theorem distortion_split {π : S → ℝ} {X : S → E} {C : S → I} {y : I → E}
    (hc : IsCentroid π X C y) {T : I → I → ℝ} (hT : ∀ i, ∑ j, T i j = 1) :
    distortion π X C y T = quantDist π X C y + transportCost (intended π C) y T := by
  have hpt : ∀ s j, ‖X s - y j‖ ^ 2 = ‖X s - y (C s)‖ ^ 2 +
      2 * ⟪X s - y (C s), y (C s) - y j⟫ + ‖y (C s) - y j‖ ^ 2 := fun s j => by
    rw [← norm_add_sq_real, sub_add_sub_cancel]
  have hrow : ∀ s, ∑ j, T (C s) j * ‖X s - y j‖ ^ 2 = ‖X s - y (C s)‖ ^ 2 +
      2 * ∑ j, T (C s) j * ⟪X s - y (C s), y (C s) - y j⟫ +
        ∑ j, T (C s) j * ‖y (C s) - y j‖ ^ 2 := fun s => by
    have e : ∀ j, T (C s) j * ‖X s - y j‖ ^ 2 = ‖X s - y (C s)‖ ^ 2 * T (C s) j +
        2 * (T (C s) j * ⟪X s - y (C s), y (C s) - y j⟫) +
          T (C s) j * ‖y (C s) - y j‖ ^ 2 := fun j => by
      rw [hpt]; ring
    rw [Finset.sum_congr rfl fun j _ => e j, Finset.sum_add_distrib, Finset.sum_add_distrib,
      ← Finset.mul_sum, ← Finset.mul_sum, hT, mul_one]
  have hcross : ∑ s, π s * ∑ j, T (C s) j * ⟪X s - y (C s), y (C s) - y j⟫ = 0 := by
    rw [sum_by_cell C]
    refine Finset.sum_eq_zero fun i _ => ?_
    have e : ∀ s ∈ univ.filter (fun s => C s = i),
        π s * ∑ j, T (C s) j * ⟪X s - y (C s), y (C s) - y j⟫ =
          ∑ j, T i j * ⟪π s • (X s - y i), y i - y j⟫ := fun s hs => by
      rw [(Finset.mem_filter.1 hs).2, Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [real_inner_smul_left]
      ring
    rw [Finset.sum_congr rfl e, Finset.sum_comm]
    refine Finset.sum_eq_zero fun j _ => ?_
    rw [← Finset.mul_sum, ← sum_inner, hc i, inner_zero_left, mul_zero]
  have hcost : ∑ s, π s * ∑ j, T (C s) j * ‖y (C s) - y j‖ ^ 2 =
      transportCost (intended π C) y T := by
    rw [sum_by_cell C]
    refine Finset.sum_congr rfl fun i _ => ?_
    have e : ∀ s ∈ univ.filter (fun s => C s = i),
        π s * ∑ j, T (C s) j * ‖y (C s) - y j‖ ^ 2 =
          π s * ∑ j, T i j * ‖y i - y j‖ ^ 2 := fun s hs => by
      rw [(Finset.mem_filter.1 hs).2]
    rw [Finset.sum_congr rfl e, ← Finset.sum_mul, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [coupling, intended]
    ring
  rw [distortion, Finset.sum_congr rfl fun s _ => by rw [hrow s], quantDist]
  simp only [mul_add, Finset.sum_add_distrib]
  have h2 : ∑ s, π s * (2 * ∑ j, T (C s) j * ⟪X s - y (C s), y (C s) - y j⟫) =
      2 * ∑ s, π s * ∑ j, T (C s) j * ⟪X s - y (C s), y (C s) - y j⟫ := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun s _ => ?_
    ring
  rw [h2, hcross, hcost]
  ring

omit [DecidableEq I] [NormedAddCommGroup E] [InnerProductSpace ℝ E] in
/-- **The coupling has the right marginals**: `γ ≥ 0`, `Σ_j γ(i, j) = p_i`, and
`Σ_i γ(i, j) = q_j`. -/
theorem coupling_marginals {p : I → ℝ} (hp : ∀ i, 0 ≤ p i) {T : I → I → ℝ}
    (hT : IsConfusion T) :
    (∀ i j, 0 ≤ coupling p T i j) ∧ (∀ i, ∑ j, coupling p T i j = p i) ∧
      ∀ j, ∑ i, coupling p T i j = emitted p T j :=
  ⟨fun i j => mul_nonneg (hp i) (hT.nonneg i j),
    fun i => by simp only [coupling]; rw [← Finset.mul_sum, hT.row_sum, mul_one], fun _ => rfl⟩

omit [NormedAddCommGroup E] [InnerProductSpace ℝ E] in
/-- **The emitted law from the samples**: `q_j = Σ_s π_s·T(C(s), j)`, the probability that `j` is
emitted. -/
theorem emitted_intended (π : S → ℝ) (C : S → I) (T : I → I → ℝ) (j : I) :
    emitted (intended π C) T j = ∑ s, π s * T (C s) j := by
  rw [sum_by_cell C, emitted]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [intended, Finset.sum_mul]
  refine Finset.sum_congr rfl fun s hs => ?_
  rw [(Finset.mem_filter.1 hs).2]

omit [Fintype S] [Fintype I] [DecidableEq I] in
/-- **The squared norm of a mean is at most the mean squared norm**, for weights `w ≥ 0` summing
to `1`. -/
theorem norm_sq_wsum_le {ι : Type*} (s : Finset ι) (w : ι → ℝ) (v : ι → E)
    (hw : ∀ k ∈ s, 0 ≤ w k) (h1 : ∑ k ∈ s, w k = 1) :
    ‖∑ k ∈ s, w k • v k‖ ^ 2 ≤ ∑ k ∈ s, w k * ‖v k‖ ^ 2 := by
  obtain ⟨m, hm⟩ : ∃ m, m = ∑ k ∈ s, w k • v k := ⟨_, rfl⟩
  rw [← hm]
  have h0 : 0 ≤ ∑ k ∈ s, w k * ‖v k - m‖ ^ 2 :=
    Finset.sum_nonneg fun k hk => mul_nonneg (hw k hk) (sq_nonneg _)
  have e : ∑ k ∈ s, w k * ‖v k - m‖ ^ 2 = ∑ k ∈ s, w k * ‖v k‖ ^ 2 - 2 * ⟪m, m⟫ + ‖m‖ ^ 2 := by
    have ek : ∀ k, w k * ‖v k - m‖ ^ 2 =
        w k * ‖v k‖ ^ 2 - 2 * ⟪w k • v k, m⟫ + w k * ‖m‖ ^ 2 := fun k => by
      rw [norm_sub_sq_real, real_inner_smul_left]
      ring
    rw [Finset.sum_congr rfl fun k _ => ek k, Finset.sum_add_distrib, Finset.sum_sub_distrib,
      ← Finset.mul_sum, ← Finset.sum_mul, h1, ← sum_inner, ← hm, one_mul]
  rw [real_inner_self_eq_norm_sq] at e
  linarith

omit [DecidableEq I] in
/-- **The floor**: for a law `p` of intended indexes and a confusion `T`, the excess is at least
the squared move of the mean codevector, `‖Σ_i p_i·y_i − Σ_j q_j·y_j‖²`. With `p` the law of a
source, `p ≥ 0` and `Σ p = 1` follow from `π ≥ 0` and `Σ π = 1` (`sum_intended`). -/
theorem excess_floor {p : I → ℝ} (hp : ∀ i, 0 ≤ p i) (hp1 : ∑ i, p i = 1) {T : I → I → ℝ}
    (hT : IsConfusion T) (y : I → E) :
    ‖∑ i, p i • y i - ∑ j, emitted p T j • y j‖ ^ 2 ≤ transportCost p y T := by
  obtain ⟨h0, hrow, hcol⟩ := coupling_marginals hp hT
  have h1 : ∑ q ∈ (univ ×ˢ univ : Finset (I × I)), coupling p T q.1 q.2 = 1 := by
    rw [Finset.sum_product]
    simp_rw [hrow]
    exact hp1
  have h := norm_sq_wsum_le (univ ×ˢ univ) (fun q : I × I => coupling p T q.1 q.2)
    (fun q => y q.1 - y q.2) (fun q _ => h0 q.1 q.2) h1
  rw [Finset.sum_product, Finset.sum_product] at h
  have hv : ∑ i, ∑ j, coupling p T i j • (y i - y j) =
      ∑ i, p i • y i - ∑ j, emitted p T j • y j := by
    simp only [smul_sub, Finset.sum_sub_distrib]
    congr 1
    · refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.sum_smul, hrow]
    · rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [← Finset.sum_smul, hcol]
  rw [hv] at h
  exact h

omit [DecidableEq I] [InnerProductSpace ℝ E] in
/-- **The excess is `0` exactly when `γ` moves mass only between equal codevectors.** -/
theorem transportCost_eq_zero_iff {p : I → ℝ} (hp : ∀ i, 0 ≤ p i) {T : I → I → ℝ}
    (hT : IsConfusion T) (y : I → E) :
    transportCost p y T = 0 ↔ ∀ i j, 0 < coupling p T i j → y i = y j := by
  have h0 := (coupling_marginals hp hT).1
  have hterm : ∀ i j, 0 ≤ coupling p T i j * ‖y i - y j‖ ^ 2 :=
    fun i j => mul_nonneg (h0 i j) (sq_nonneg _)
  rw [transportCost, Finset.sum_eq_zero_iff_of_nonneg fun i _ =>
    Finset.sum_nonneg fun j _ => hterm i j]
  constructor
  · intro h i j hγ
    have hij := (Finset.sum_eq_zero_iff_of_nonneg fun j _ => hterm i j).1
      (h i (Finset.mem_univ _)) j (Finset.mem_univ _)
    rcases mul_eq_zero.1 hij with h1 | h1
    · exact absurd h1 hγ.ne'
    · exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h1))
  · intro h i _
    refine Finset.sum_eq_zero fun j _ => ?_
    rcases (h0 i j).lt_or_eq with hγ | hγ
    · rw [h i j hγ, sub_self, norm_zero]
      ring
    · rw [← hγ, zero_mul]

/-! ### Instances -/

/-- The confusion that always swaps the two indexes. -/
def swapT : Fin 2 → Fin 2 → ℝ := fun i j => if i = j then 0 else 1

theorem isConfusion_swapT : IsConfusion swapT :=
  ⟨fun i j => by unfold swapT; split_ifs <;> norm_num,
    fun i => by fin_cases i <;> simp [swapT, Fin.sum_univ_two]⟩

/-- **Instance, the split**: two samples `0` and `2` on the line, weight `1/2` each, each its own
cell with codevectors `y = (0, 2)`, and the swap. The hypotheses hold and both sides are `4`. -/
theorem split_instance :
    IsCentroid (fun _ : Fin 2 => (1 / 2 : ℝ)) ![(0 : ℝ), 2] id ![0, 2] ∧ IsConfusion swapT ∧
      distortion (fun _ : Fin 2 => (1 / 2 : ℝ)) ![(0 : ℝ), 2] id ![0, 2] swapT = 4 ∧
      quantDist (fun _ : Fin 2 => (1 / 2 : ℝ)) ![(0 : ℝ), 2] id ![0, 2] +
        transportCost (intended (fun _ : Fin 2 => (1 / 2 : ℝ)) id) ![(0 : ℝ), 2] swapT = 4 := by
  refine ⟨fun i => ?_, isConfusion_swapT, ?_, ?_⟩
  · fin_cases i <;> simp [Finset.filter_eq']
  · simp [distortion, swapT, Fin.sum_univ_two]
    norm_num
  · simp [quantDist, transportCost, coupling, intended, swapT, Fin.sum_univ_two,
      Finset.filter_eq']
    norm_num

/-- **The centroid condition is needed**: with `y = (1, 2)` it fails, the distortion is `5/2` and
the right side of the split is `3/2`. -/
theorem centroid_needed :
    ¬ IsCentroid (fun _ : Fin 2 => (1 / 2 : ℝ)) ![(0 : ℝ), 2] id ![1, 2] ∧
      distortion (fun _ : Fin 2 => (1 / 2 : ℝ)) ![(0 : ℝ), 2] id ![1, 2] swapT = 5 / 2 ∧
      quantDist (fun _ : Fin 2 => (1 / 2 : ℝ)) ![(0 : ℝ), 2] id ![1, 2] +
        transportCost (intended (fun _ : Fin 2 => (1 / 2 : ℝ)) id) ![(1 : ℝ), 2] swapT = 3 / 2 := by
  refine ⟨fun h => ?_, ?_, ?_⟩
  · have := h 0
    simp [Finset.filter_eq'] at this
  · simp [distortion, swapT, Fin.sum_univ_two]
    norm_num
  · simp [quantDist, transportCost, coupling, intended, swapT, Fin.sum_univ_two,
      Finset.filter_eq']
    norm_num

/-- The cross-entropy `−Σ_i p_i·log T(i, i)` of predicting the intended index. -/
noncomputable def crossEntropy (p : I → ℝ) (T : I → I → ℝ) : ℝ := -∑ i, p i * Real.log (T i i)

/-- Half the mass of index `0` moved to index `1`. -/
noncomputable def toNear : Fin 3 → Fin 3 → ℝ := ![![1 / 2, 1 / 2, 0], ![0, 1, 0], ![0, 0, 1]]

/-- Half the mass of index `0` moved to index `2`. -/
noncomputable def toFar : Fin 3 → Fin 3 → ℝ := ![![1 / 2, 0, 1 / 2], ![0, 1, 0], ![0, 0, 1]]

/-- **Cross-entropy does not see the cost**: with codevectors `0, 1, 10` on the line and all
weight on index `0`, the two confusions agree on the diagonal, so on cross-entropy, while their
excess distortions are `1/2` and `50`. The one-sample source at `0` makes the codebook a centroid
codebook, so the excess is the transport cost. -/
theorem crossEntropy_blind :
    IsConfusion toNear ∧ IsConfusion toFar ∧ (∀ i, toNear i i = toFar i i) ∧
      crossEntropy ![1, 0, 0] toNear = crossEntropy ![1, 0, 0] toFar ∧
      IsCentroid (fun _ : Fin 1 => (1 : ℝ)) ![(0 : ℝ)] (fun _ => (0 : Fin 3)) ![0, 1, 10] ∧
      intended (fun _ : Fin 1 => (1 : ℝ)) (fun _ => (0 : Fin 3)) = ![1, 0, 0] ∧
      transportCost ![1, 0, 0] ![(0 : ℝ), 1, 10] toNear = 1 / 2 ∧
      transportCost ![1, 0, 0] ![(0 : ℝ), 1, 10] toFar = 50 := by
  have hdiag : ∀ i, toNear i i = toFar i i := fun i => by fin_cases i <;> rfl
  refine ⟨⟨fun i j => ?_, fun i => ?_⟩, ⟨fun i j => ?_, fun i => ?_⟩, hdiag, ?_, fun i => ?_,
    ?_, ?_, ?_⟩
  · fin_cases i <;> fin_cases j <;> simp [toNear]
  · fin_cases i
    · simp [toNear, Fin.sum_univ_three]
      norm_num
    · simp [toNear, Fin.sum_univ_three]
    · simp [toNear, Fin.sum_univ_three]
  · fin_cases i <;> fin_cases j <;> simp [toFar]
  · fin_cases i
    · simp [toFar, Fin.sum_univ_three]
      norm_num
    · simp [toFar, Fin.sum_univ_three]
    · simp [toFar, Fin.sum_univ_three]
  · simp only [crossEntropy, hdiag]
  · fin_cases i <;> simp
  · funext i
    fin_cases i <;> simp [intended]
  · simp [transportCost, coupling, toNear, Fin.sum_univ_three]
  · simp [transportCost, coupling, toFar, Fin.sum_univ_three]
    norm_num

#print axioms sum_by_cell
#print axioms sum_intended
#print axioms distortion_split
#print axioms coupling_marginals
#print axioms emitted_intended
#print axioms norm_sq_wsum_le
#print axioms excess_floor
#print axioms transportCost_eq_zero_iff
#print axioms isConfusion_swapT
#print axioms split_instance
#print axioms centroid_needed
#print axioms crossEntropy_blind

end TimeFrequency.TokenConfusionCost
