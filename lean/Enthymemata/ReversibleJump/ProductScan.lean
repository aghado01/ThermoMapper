import Enthymemata.ReversibleJump.TemperingScan
import Enthymemata.ReversibleJump.Convergence

/-!
# The scan on the product kernel, and its convergence for two rungs (S98, S99c)

The closers of `issues/lean/scan-convergence-and-landscape-statements-brief.md`, at the supervising
session's request. The engine's rungs step at once, each from its own replica: the product kernel
`∏ᵢ kᵢ(xᵢ, yᵢ)`. S98d's `scanKernel` composes the rungs' lifts in index order instead.

* `prodKernel`, `prodKernel_stationary`, `prodKernel_stochastic`, `prodKernel_pos_iff`: stationary
  for the product target as a product of sums, and positive exactly when every rung's entry is.
* `prodScanKernel`, `prodScan_stationary`, `prodScan_stochastic`: the product step followed by any
  list of exchanges, stationary by `Stationary.comp`. `prodScan_single`: one exchange.
* `exchange_swap_pos`: the exchange reaches the swapped configuration whenever both have positive
  target. `Stationary.eq_zero_of_target_zero`: a stationary kernel never enters zero weight.
* `twoScan`, `twoScan_converges` (S99c, two rungs): under S97's `ReachHyp` on each rung, with an
  involutive reverse and a positive stay at `∅`, the scan of two rungs and their exchange converges
  to the normalized product target from every admitted start, with `r = 2·|C| + 1`.
  `twoRung_converges` is the instance at S97's two-point chain on both rungs.
* `scan_converges`, `evenOdd_converges`, `stochasticEvenOdd_converges` (S99c, `L` rungs): the
  same for `L` rungs and any list of exchanges, the even scan then the odd, and a fair coin
  between them. `threeRung_evenOdd_converges` is the instance at three two-point chains. They rest
  on `converges_of_down_up`, from `pow_down_pos`, `pow_up_pos` and `converges_of_pow_pos`, S99a's
  assembly for any kernel stationary for its weights.
* The route. `dropOne` removes one knot, and leaves `∅` as it is; `crossDrop x` is
  `(dropOne x₁, dropOne x₀)`. A death and a birth both carry flow on each rung, so the scan steps
  from `x` to `crossDrop x` and from `crossDrop y` to `y` (`twoScan_down_pos`, `twoScan_up_pos`);
  `|C|` crossings reach `(∅, ∅)` from anywhere (`iterate_crossDrop_empty`). For `L` rungs,
  `scanDown` drops a knot on every rung and then applies the list's swaps, and `scanUp` undoes
  the swaps (`swapList_reverse`) and then drops; `exchanges_pos` shows the list of exchanges can
  make every swap.
-/

open Finset

namespace ReversibleJump

/-! ### The product kernel -/

section Kernels

variable {X : Type*} [Fintype X]

/-- A kernel stationary for nonnegative weights never moves from positive weight to zero weight. -/
theorem Stationary.eq_zero_of_target_zero {P : X → ℝ} {K : X → X → ℝ} (hst : Stationary P K)
    (hP : ∀ x, 0 ≤ P x) (hK : ∀ x y, 0 ≤ K x y) {x y : X} (hx : 0 < P x) (hy : P y = 0) :
    K x y = 0 := by
  have h := hst y
  rw [hy] at h
  have := (sum_eq_zero_iff_of_nonneg fun z _ => mul_nonneg (hP z) (hK z y)).1 h x (mem_univ x)
  rcases mul_eq_zero.1 this with h' | h'
  · exact absurd h' hx.ne'
  · exact h'

theorem comp_idK [DecidableEq X] (K : X → X → ℝ) : comp K idK = K := by
  funext x z
  simp [comp, idK]

end Kernels

section ProductKernel

variable {L : ℕ} {S : Type*} [Fintype S] [DecidableEq S]

/-- **The rungs step at once**, each from its own state: `∏ᵢ kᵢ(xᵢ, yᵢ)`. -/
def prodKernel (k : Fin L → S → S → ℝ) (x y : Fin L → S) : ℝ := ∏ i, k i (x i) (y i)

omit [DecidableEq S] in
/-- **The product kernel is stationary for the product target**, as a product of sums. -/
theorem prodKernel_stationary {π : Fin L → S → ℝ} {k : Fin L → S → S → ℝ}
    (hk : ∀ i, Stationary (π i) (k i)) : Stationary (prodTarget π) (prodKernel k) := fun y => by
  unfold prodTarget prodKernel
  calc ∑ x : Fin L → S, (∏ i, π i (x i)) * ∏ i, k i (x i) (y i)
      = ∑ x : Fin L → S, ∏ i, π i (x i) * k i (x i) (y i) :=
        sum_congr rfl fun x _ => prod_mul_distrib.symm
    _ = ∏ i, ∑ s, π i s * k i s (y i) := (Fintype.prod_sum fun i s => π i s * k i s (y i)).symm
    _ = ∏ i, π i (y i) := prod_congr rfl fun i _ => hk i (y i)

omit [DecidableEq S] in
theorem prodKernel_stochastic {k : Fin L → S → S → ℝ} (hk : ∀ i, Stochastic (k i)) :
    Stochastic (prodKernel k) := fun x => by
  unfold prodKernel
  calc ∑ y : Fin L → S, ∏ i, k i (x i) (y i) = ∏ i, ∑ s, k i (x i) s :=
        (Fintype.prod_sum fun i s => k i (x i) s).symm
    _ = 1 := prod_eq_one fun i _ => hk i (x i)

omit [Fintype S] [DecidableEq S] in
theorem prodKernel_nonneg {k : Fin L → S → S → ℝ} (hk : ∀ i s t, 0 ≤ k i s t)
    (x y : Fin L → S) : 0 ≤ prodKernel k x y :=
  prod_nonneg fun i _ => hk i _ _

omit [Fintype S] [DecidableEq S] in
/-- **An entry of the product kernel is positive exactly when every rung's entry is.** -/
theorem prodKernel_pos_iff {k : Fin L → S → S → ℝ} (hk : ∀ i s t, 0 ≤ k i s t)
    (x y : Fin L → S) : 0 < prodKernel k x y ↔ ∀ i, 0 < k i (x i) (y i) := by
  unfold prodKernel
  refine ⟨fun h i => ?_, fun h => prod_pos fun i _ => h i⟩
  by_contra hi
  have h0 : k i (x i) (y i) = 0 := le_antisymm (not_lt.1 hi) (hk i _ _)
  rw [prod_eq_zero (mem_univ i) h0] at h
  exact lt_irrefl _ h

/-- **The scan on the product kernel:** every rung steps at once, then the exchanges of the list,
in order. -/
noncomputable def prodScanKernel (π : Fin L → S → ℝ) (k : Fin L → S → S → ℝ)
    (pairs : List (Fin L × Fin L)) : (Fin L → S) → (Fin L → S) → ℝ :=
  comp (prodKernel k) (compList (pairs.map fun p => exchangeKernel π p.1 p.2))

/-- **The scan on the product kernel is stationary** for the product target, for every list of
exchanges, the even-odd and sequential schedules among them. -/
theorem prodScan_stationary {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) {k : Fin L → S → S → ℝ}
    (hk : ∀ i, Stationary (π i) (k i)) (pairs : List (Fin L × Fin L)) :
    Stationary (prodTarget π) (prodScanKernel π k pairs) :=
  (prodKernel_stationary hk).comp (stationary_compList _ fun K hK => by
    obtain ⟨p, -, rfl⟩ := List.mem_map.1 hK
    exact exchange_stationary hπ p.1 p.2)

theorem prodScan_stochastic (π : Fin L → S → ℝ) {k : Fin L → S → S → ℝ}
    (hk : ∀ i, Stochastic (k i)) (pairs : List (Fin L × Fin L)) :
    Stochastic (prodScanKernel π k pairs) :=
  (prodKernel_stochastic hk).comp (stochastic_compList _ fun K hK => by
    obtain ⟨p, -, rfl⟩ := List.mem_map.1 hK
    exact exchange_stochastic π p.1 p.2)

/-- With one exchange the scan is the product step followed by that exchange. -/
theorem prodScan_single (π : Fin L → S → ℝ) (k : Fin L → S → S → ℝ) (i j : Fin L) :
    prodScanKernel π k [(i, j)] = comp (prodKernel k) (exchangeKernel π i j) := by
  simp only [prodScanKernel, List.map_cons, List.map_nil, compList, comp_idK]

theorem exchange_nonneg {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) (i j : Fin L)
    (x y : Fin L → S) : 0 ≤ exchangeKernel π i j x y :=
  moveKernel_nonneg (prodTarget_nonneg hπ) (fun _ _ => zero_le_one)
    (fun _ _ _ => by unfold exchangeProposal; split_ifs <;> norm_num) (fun _ => by simp)
    (fun _ _ => by simp [exchangeProposal]) x y

/-- **The exchange reaches the swapped configuration** whenever both configurations have positive
target; when the swap changes nothing, the exchange stays with probability one. -/
theorem exchange_swap_pos {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) (i j : Fin L)
    {z : Fin L → S} (hz : 0 < prodTarget π z) (hz' : 0 < prodTarget π (swapConfig i j z)) :
    0 < exchangeKernel π i j z (swapConfig i j z) := by
  unfold exchangeKernel
  by_cases he : swapConfig i j z = z
  · rw [he, moveKernel, if_pos rfl]
    have hzero : ∑ u ∈ univ.erase z,
        offKernel (prodTarget π) (fun _ _ => 1) (exchangeProposal i j) id z u = 0 :=
      sum_eq_zero fun u hu => by
        simp [offKernel, exchangeProposal, he, ne_of_mem_erase hu]
    rw [hzero, sub_zero]
    exact one_pos
  · rw [moveKernel, if_neg he]
    refine (offKernel_pos_iff (prodTarget_nonneg hπ) (fun _ _ => zero_le_one)
      (fun _ _ _ => ?_) _ _).2 ⟨(), ?_, ?_⟩
    · unfold exchangeProposal; split_ifs <;> norm_num
    · simpa [exchangeProposal] using hz
    · simpa [exchangeProposal, swapConfig_swapConfig] using hz'

end ProductKernel

/-! ### One knot removed on a rung -/

section Rung

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {π : Finset C → ℝ} {w : J → Finset C → ℝ} {q : J → Finset C → Finset C → ℝ} {rev : J → J}
  {F : Set (Finset C)} {b d : J}

/-- One knot removed, the one `Classical.choice` picks; `∅` stays `∅`. -/
noncomputable def dropOne (s : Finset C) : Finset C :=
  if h : s.Nonempty then s.erase h.choose else ∅

omit [Fintype C] in
theorem dropOne_subset (s : Finset C) : dropOne s ⊆ s := by
  unfold dropOne
  split_ifs with h
  · exact erase_subset _ _
  · exact empty_subset _

omit [Fintype C] in
theorem card_dropOne (s : Finset C) : (dropOne s).card = s.card - 1 := by
  unfold dropOne
  split_ifs with h
  · exact card_erase_of_mem h.choose_spec
  · simp [not_nonempty_iff_eq_empty.1 h]

/-- A rung steps from an admitted state to it with one knot removed: a death, or the stay at `∅`. -/
theorem ReachHyp.dropOne_pos (h : ReachHyp F π w q rev b d)
    (hstay : 0 < kernelMatrix π w q rev ∅ ∅) {s : Finset C} (hs : s ∈ F) :
    0 < moveKernel π w q rev s (dropOne s) := by
  unfold dropOne
  split_ifs with hne
  · exact h.death_pos hs hne.choose_spec
  · rw [not_nonempty_iff_eq_empty.1 hne]
    exact hstay

/-- A rung steps back from it to the admitted state: a birth, or the stay at `∅`. -/
theorem ReachHyp.dropOne_back_pos (h : ReachHyp F π w q rev b d)
    (hstay : 0 < kernelMatrix π w q rev ∅ ∅) {s : Finset C} (hs : s ∈ F) :
    0 < moveKernel π w q rev (dropOne s) s := by
  unfold dropOne
  split_ifs with hne
  · have hx := hne.choose_spec
    have hF' : s.erase hne.choose ∈ F := h.down s hs _ (erase_subset _ s)
    have h1 := h.birth_pos hF' (notMem_erase hne.choose s) (by rw [insert_erase hx]; exact hs)
    rw [insert_erase hx] at h1
    exact h1
  · rw [not_nonempty_iff_eq_empty.1 hne]
    exact hstay

end Rung

/-! ### S99c, two rungs -/

section TwoRungs

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {F : Set (Finset C)} {π : Fin 2 → Finset C → ℝ} {w : Fin 2 → J → Finset C → ℝ}
  {q : Fin 2 → J → Finset C → Finset C → ℝ} {rev : Fin 2 → J → J} {b d : Fin 2 → J}

/-- The rungs' kernels: S62's, each on its rung's own target. -/
noncomputable def rungKernel {L : ℕ} (π : Fin L → Finset C → ℝ) (w : Fin L → J → Finset C → ℝ)
    (q : Fin L → J → Finset C → Finset C → ℝ) (rev : Fin L → J → J) (i : Fin L) :
    Finset C → Finset C → ℝ :=
  moveKernel (π i) (w i) (q i) (rev i)

/-- **The two-rung scan:** both rungs step at once, then they exchange. -/
noncomputable def twoScan (π : Fin 2 → Finset C → ℝ) (w : Fin 2 → J → Finset C → ℝ)
    (q : Fin 2 → J → Finset C → Finset C → ℝ) (rev : Fin 2 → J → J) :
    Matrix (Fin 2 → Finset C) (Fin 2 → Finset C) ℝ :=
  Matrix.of (prodScanKernel π (rungKernel π w q rev) [(0, 1)])

theorem twoScan_apply (x y : Fin 2 → Finset C) :
    twoScan π w q rev x y =
      comp (prodKernel (rungKernel π w q rev)) (exchangeKernel π 0 1) x y := by
  rw [twoScan, Matrix.of_apply, prodScan_single]

omit [Fintype C] [DecidableEq C] in
theorem swapConfig_zero {S : Type*} (x : Fin 2 → S) : swapConfig 0 1 x 0 = x 1 := by
  simp [swapConfig]

omit [Fintype C] [DecidableEq C] in
theorem swapConfig_one {S : Type*} (x : Fin 2 → S) : swapConfig 0 1 x 1 = x 0 := by
  simp [swapConfig]

variable (h : ∀ i, ReachHyp F (π i) (w i) (q i) (rev i) (b i) (d i))
include h

theorem rungKernel_nonneg (i : Fin 2) (s t : Finset C) : 0 ≤ rungKernel π w q rev i s t :=
  (h i).kernel_nonneg s t

theorem twoScan_nonneg (x y : Fin 2 → Finset C) : 0 ≤ twoScan π w q rev x y := by
  rw [twoScan_apply]
  unfold comp
  exact sum_nonneg fun z _ => mul_nonneg (prodKernel_nonneg (rungKernel_nonneg h) x z)
    (exchange_nonneg (fun i => (h i).target_nonneg) 0 1 z y)

/-- A configuration has positive product target exactly when both rungs are admitted. -/
theorem prodTarget_two_pos (x : Fin 2 → Finset C) :
    0 < prodTarget π x ↔ x 0 ∈ F ∧ x 1 ∈ F := by
  rw [prodTarget, Fin.prod_univ_two, ← (h 0).target_pos, ← (h 1).target_pos]
  have h0 := (h 0).target_nonneg (x 0)
  have h1 := (h 1).target_nonneg (x 1)
  constructor
  · intro hp
    refine ⟨lt_of_le_of_ne h0 fun he => ?_, lt_of_le_of_ne h1 fun he => ?_⟩ <;>
      rw [← he] at hp <;> simp at hp
  · rintro ⟨a, c⟩
    exact mul_pos a c

/-- **One scan carries flow** from `x` to an admitted `y` when rung `0` steps from `x₀` to `y₁` and
rung `1` from `x₁` to `y₀`: both step, then they exchange. -/
theorem twoScan_pos {x y : Fin 2 → Finset C} (hy0 : y 0 ∈ F) (hy1 : y 1 ∈ F)
    (h0 : 0 < rungKernel π w q rev 0 (x 0) (y 1)) (h1 : 0 < rungKernel π w q rev 1 (x 1) (y 0)) :
    0 < twoScan π w q rev x y := by
  have hπ : ∀ i s, 0 ≤ π i s := fun i => (h i).target_nonneg
  have hK : 0 < prodKernel (rungKernel π w q rev) x (swapConfig 0 1 y) := by
    unfold prodKernel
    rw [Fin.prod_univ_two, swapConfig_zero, swapConfig_one]
    exact mul_pos h0 h1
  have hE : 0 < exchangeKernel π 0 1 (swapConfig 0 1 y) y := by
    have := exchange_swap_pos hπ 0 1 (z := swapConfig 0 1 y)
      ((prodTarget_two_pos h _).2 ⟨by rw [swapConfig_zero]; exact hy1,
        by rw [swapConfig_one]; exact hy0⟩)
      (by rw [swapConfig_swapConfig]; exact (prodTarget_two_pos h _).2 ⟨hy0, hy1⟩)
    rwa [swapConfig_swapConfig] at this
  rw [twoScan_apply]
  unfold comp
  exact (mul_pos hK hE).trans_le (single_le_sum
    (f := fun z => prodKernel (rungKernel π w q rev) x z * exchangeKernel π 0 1 z y)
    (fun z _ => mul_nonneg (prodKernel_nonneg (rungKernel_nonneg h) x z)
      (exchange_nonneg hπ 0 1 z y)) (mem_univ _))

omit h in
/-- Each rung drops a knot, and the rungs exchange places: `(dropOne x₁, dropOne x₀)`. -/
noncomputable def crossDrop (x : Fin 2 → Finset C) : Fin 2 → Finset C :=
  fun i => dropOne (swapConfig 0 1 x i)

omit h [Fintype C] in
theorem crossDrop_zero (x : Fin 2 → Finset C) : crossDrop x 0 = dropOne (x 1) := by
  rw [crossDrop, swapConfig_zero]

omit h [Fintype C] in
theorem crossDrop_one (x : Fin 2 → Finset C) : crossDrop x 1 = dropOne (x 0) := by
  rw [crossDrop, swapConfig_one]

theorem crossDrop_mem {x : Fin 2 → Finset C} (hx0 : x 0 ∈ F) (hx1 : x 1 ∈ F) :
    crossDrop x 0 ∈ F ∧ crossDrop x 1 ∈ F :=
  ⟨by rw [crossDrop_zero]; exact (h 0).down _ hx1 _ (dropOne_subset _),
    by rw [crossDrop_one]; exact (h 0).down _ hx0 _ (dropOne_subset _)⟩

omit h [Fintype C] in
/-- `m` crossings empty every configuration with at most `m` knots on each rung. -/
theorem iterate_crossDrop_empty :
    ∀ (m : ℕ) (x : Fin 2 → Finset C), (∀ i, (x i).card ≤ m) → crossDrop^[m] x = fun _ => ∅
  | 0, x, hx => by
    simp only [Function.iterate_zero, id_eq]
    funext i
    exact card_eq_zero.1 (Nat.le_zero.1 (hx i))
  | m + 1, x, hx => by
    have e : crossDrop^[m + 1] x = crossDrop^[m] (crossDrop x) :=
      Function.iterate_succ_apply crossDrop m x
    rw [e]
    refine iterate_crossDrop_empty m (crossDrop x) fun i => ?_
    have := hx (Equiv.swap 0 1 i)
    simp only [crossDrop, card_dropOne, swapConfig, Function.comp_apply]
    omega

variable (hstay : ∀ i, 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅)
include hstay

/-- **Down.** One scan from an admitted `x` to `crossDrop x`. -/
theorem twoScan_down_pos {x : Fin 2 → Finset C} (hx0 : x 0 ∈ F) (hx1 : x 1 ∈ F) :
    0 < twoScan π w q rev x (crossDrop x) := by
  obtain ⟨hc0, hc1⟩ := crossDrop_mem h hx0 hx1
  refine twoScan_pos h hc0 hc1 ?_ ?_
  · rw [crossDrop_one]; exact (h 0).dropOne_pos (hstay 0) hx0
  · rw [crossDrop_zero]; exact (h 1).dropOne_pos (hstay 1) hx1

/-- **Up.** One scan from `crossDrop y` to an admitted `y`. -/
theorem twoScan_up_pos {y : Fin 2 → Finset C} (hy0 : y 0 ∈ F) (hy1 : y 1 ∈ F) :
    0 < twoScan π w q rev (crossDrop y) y := by
  refine twoScan_pos h hy0 hy1 ?_ ?_
  · rw [crossDrop_zero]; exact (h 0).dropOne_back_pos (hstay 0) hy1
  · rw [crossDrop_one]; exact (h 1).dropOne_back_pos (hstay 1) hy0

theorem twoScan_pow_down :
    ∀ (m : ℕ) (x : Fin 2 → Finset C), x 0 ∈ F → x 1 ∈ F →
      0 < (twoScan π w q rev ^ m) x (crossDrop^[m] x)
  | 0, x, _, _ => matPow_zero_self x
  | m + 1, x, hx0, hx1 => by
    obtain ⟨hc0, hc1⟩ := crossDrop_mem h hx0 hx1
    have := matPow_pos_add (twoScan_nonneg h) (matPow_one_pos (twoScan_down_pos h hstay hx0 hx1))
      (twoScan_pow_down m (crossDrop x) hc0 hc1)
    have e : crossDrop^[m + 1] x = crossDrop^[m] (crossDrop x) :=
      Function.iterate_succ_apply crossDrop m x
    rw [e, show m + 1 = 1 + m by omega]
    exact this

theorem twoScan_pow_up :
    ∀ (m : ℕ) (y : Fin 2 → Finset C), y 0 ∈ F → y 1 ∈ F →
      0 < (twoScan π w q rev ^ m) (crossDrop^[m] y) y
  | 0, y, _, _ => matPow_zero_self y
  | m + 1, y, hy0, hy1 => by
    obtain ⟨hc0, hc1⟩ := crossDrop_mem h hy0 hy1
    have := matPow_pos_add (twoScan_nonneg h) (twoScan_pow_up m (crossDrop y) hc0 hc1)
      (matPow_one_pos (twoScan_up_pos h hstay hy0 hy1))
    have e : crossDrop^[m + 1] y = crossDrop^[m] (crossDrop y) :=
      Function.iterate_succ_apply crossDrop m y
    rw [e]
    exact this

/-- **A uniform power is positive** between all admitted configurations: `|C| + 1` scans down to
`(∅, ∅)`, then `|C|` scans up. -/
theorem twoScan_pow_pos {x y : Fin 2 → Finset C} (hx0 : x 0 ∈ F) (hx1 : x 1 ∈ F)
    (hy0 : y 0 ∈ F) (hy1 : y 1 ∈ F) :
    0 < (twoScan π w q rev ^ (2 * Fintype.card C + 1)) x y := by
  have hd := twoScan_pow_down h hstay (Fintype.card C + 1) x hx0 hx1
  have hu := twoScan_pow_up h hstay (Fintype.card C) y hy0 hy1
  rw [iterate_crossDrop_empty _ x fun i => (card_le_univ _).trans (Nat.le_succ _)] at hd
  rw [iterate_crossDrop_empty _ y fun i => card_le_univ _] at hu
  have := matPow_pos_add (twoScan_nonneg h) hd hu
  rwa [show Fintype.card C + 1 + Fintype.card C = 2 * Fintype.card C + 1 by omega] at this

/-- **S99c, two rungs.** Under S97's `ReachHyp` on each rung over one admitted family, with
involutive reverses, positive stays at `∅` and `∅` admitted, there is `δ > 0` with which S99a
applies to the scan of the two rungs and their exchange, the normalized product target, the
configurations with both rungs admitted, and `r = 2·|C| + 1`. -/
theorem twoScan_converges (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∅ ∈ F) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin 2 → Finset C), x 0 ∈ F → x 1 ∈ F →
      ∑ y, |(twoScan π w q rev ^ n) x y - prodTarget π y / ∑ u, prodTarget π u| ≤
        2 * (1 - δ) ^ (n / (2 * Fintype.card C + 1)) := by
  classical
  set P := twoScan π w q rev with hPdef
  set r := 2 * Fintype.card C + 1 with hr
  set T := prodTarget π with hT
  set Z := ∑ u, T u with hZ
  have hπ : ∀ i s, 0 ≤ π i s := fun i => (h i).target_nonneg
  have hT0 : ∀ x, 0 ≤ T x := prodTarget_nonneg hπ
  have hadm : ∀ x, 0 < T x ↔ x 0 ∈ F ∧ x 1 ∈ F := prodTarget_two_pos h
  have hZpos : 0 < Z := lt_of_lt_of_le ((hadm fun _ => ∅).2 ⟨h0, h0⟩)
    (single_le_sum (fun u _ => hT0 u) (mem_univ _))
  have hst : Stationary T (prodScanKernel π (rungKernel π w q rev) [(0, 1)]) :=
    prodScan_stationary hπ (fun i y => moveKernel_stationary (hrev i) (h i).target_nonneg
      (h i).w_nonneg (h i).q_nonneg y) _
  have hsto : Stochastic (prodScanKernel π (rungKernel π w q rev) [(0, 1)]) :=
    prodScan_stochastic π (fun _ x => moveKernel_row_sum x) _
  set Fs := (univ : Finset (Fin 2 → Finset C)).filter (fun x => x 0 ∈ F ∧ x 1 ∈ F) with hFs
  have hmemFs : ∀ x, x ∈ Fs ↔ x 0 ∈ F ∧ x 1 ∈ F := fun x => by simp [hFs]
  have hFsne : (Fs ×ˢ Fs).Nonempty := ⟨((fun _ => ∅), (fun _ => ∅)),
    mem_product.2 ⟨(hmemFs _).2 ⟨h0, h0⟩, (hmemFs _).2 ⟨h0, h0⟩⟩⟩
  set δ₀ := (Fs ×ˢ Fs).inf' hFsne (fun p => (P ^ r) p.1 p.2 * Z / T p.2) with hδ₀
  have hδ₀pos : 0 < δ₀ := by
    rw [hδ₀, lt_inf'_iff]
    rintro ⟨x, y⟩ hxy
    obtain ⟨hx, hy⟩ := mem_product.1 hxy
    obtain ⟨hx0, hx1⟩ := (hmemFs x).1 hx
    obtain ⟨hy0, hy1⟩ := (hmemFs y).1 hy
    exact div_pos (mul_pos (twoScan_pow_pos h hstay hx0 hx1 hy0 hy1) hZpos)
      ((hadm y).2 ⟨hy0, hy1⟩)
  refine ⟨δ₀, hδ₀pos, fun n x hx0 hx1 => ?_⟩
  refine convergence (μ := fun y => T y / Z) (A := {x | x 0 ∈ F ∧ x 1 ∈ F}) (twoScan_nonneg h)
    (fun x => hsto x) (fun y => div_nonneg (hT0 y) hZpos.le)
    (by rw [← sum_div, div_self hZpos.ne']) (fun y => ?_) (fun x hx y hy => ?_)
    (by omega) hδ₀pos (fun x hx y => ?_) n x ⟨hx0, hx1⟩
  · -- stationarity of the normalized target
    calc ∑ x, T x / Z * P x y =
          (∑ x, T x * prodScanKernel π (rungKernel π w q rev) [(0, 1)] x y) / Z := by
          rw [sum_div]
          refine sum_congr rfl fun x _ => ?_
          change T x / Z * prodScanKernel π (rungKernel π w q rev) [(0, 1)] x y = _
          ring
      _ = T y / Z := by rw [hst y]
  · -- the admitted configurations are not left
    by_contra hyA
    have hTy : T y = 0 := le_antisymm (not_lt.1 fun h' => hyA ((hadm y).1 h')) (hT0 y)
    exact hy (hst.eq_zero_of_target_zero hT0 (fun a c => twoScan_nonneg h a c)
      ((hadm x).2 hx) hTy)
  · -- the minorization
    by_cases hy : y 0 ∈ F ∧ y 1 ∈ F
    · have hmem : (x, y) ∈ Fs ×ˢ Fs := mem_product.2 ⟨(hmemFs x).2 hx, (hmemFs y).2 hy⟩
      have hle := inf'_le (fun p => (P ^ r) p.1 p.2 * Z / T p.2) hmem
      have hTy := (hadm y).2 hy
      calc δ₀ * (T y / Z) ≤ (P ^ r) x y * Z / T y * (T y / Z) :=
            mul_le_mul_of_nonneg_right hle (div_nonneg hTy.le hZpos.le)
        _ = (P ^ r) x y := by field_simp
    · have hTy : T y = 0 := le_antisymm (not_lt.1 fun h' => hy ((hadm y).1 h')) (hT0 y)
      rw [hTy, zero_div, mul_zero]
      exact matPow_nonneg (twoScan_nonneg h) r x y

end TwoRungs

/-! ### S99c, `L` rungs, any exchanges, and the even-odd schedules -/

section Abstract

variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ}

/-- `m` steps down a map that the kernel follows with positive probability. -/
theorem pow_down_pos (hP0 : ∀ x y, 0 ≤ P x y) {A : X → Prop} {D : X → X}
    (hD : ∀ x, A x → A (D x) ∧ 0 < P x (D x)) :
    ∀ (m : ℕ) (x : X), A x → 0 < (P ^ m) x (D^[m] x)
  | 0, x, _ => matPow_zero_self x
  | m + 1, x, hx => by
    have := matPow_pos_add hP0 (matPow_one_pos (hD x hx).2)
      (pow_down_pos hP0 hD m (D x) (hD x hx).1)
    have e : D^[m + 1] x = D^[m] (D x) := Function.iterate_succ_apply D m x
    rw [e, show m + 1 = 1 + m by omega]
    exact this

/-- `m` steps up a map that the kernel follows backward with positive probability. -/
theorem pow_up_pos (hP0 : ∀ x y, 0 ≤ P x y) {A : X → Prop} {U : X → X}
    (hU : ∀ y, A y → A (U y) ∧ 0 < P (U y) y) :
    ∀ (m : ℕ) (y : X), A y → 0 < (P ^ m) (U^[m] y) y
  | 0, y, _ => matPow_zero_self y
  | m + 1, y, hy => by
    have := matPow_pos_add hP0 (pow_up_pos hP0 hU m (U y) (hU y hy).1)
      (matPow_one_pos (hU y hy).2)
    have e : U^[m + 1] y = U^[m] (U y) := Function.iterate_succ_apply U m y
    rw [e]
    exact this

/-- **S99a's assembly.** A stochastic matrix with stationary nonnegative weights `T`, and a uniform
power positive between all states of positive weight, converges to the normalized weights from
every state of positive weight. -/
theorem converges_of_pow_pos (hP0 : ∀ x y, 0 ≤ P x y) (hP1 : ∀ x, ∑ y, P x y = 1) {T : X → ℝ}
    (hT0 : ∀ x, 0 ≤ T x) (hTP : ∀ y, ∑ x, T x * P x y = T y) {x₀ : X} (hx₀ : 0 < T x₀) {r : ℕ}
    (hr : 1 ≤ r) (hpos : ∀ x y, 0 < T x → 0 < T y → 0 < (P ^ r) x y) :
    ∃ δ > 0, ∀ (n : ℕ) (x : X), 0 < T x →
      ∑ y, |(P ^ n) x y - T y / ∑ u, T u| ≤ 2 * (1 - δ) ^ (n / r) := by
  classical
  set Z := ∑ u, T u with hZ
  have hZpos : 0 < Z := lt_of_lt_of_le hx₀ (single_le_sum (fun u _ => hT0 u) (mem_univ _))
  set Fs := (univ : Finset X).filter (fun x => 0 < T x) with hFs
  have hmemFs : ∀ x, x ∈ Fs ↔ 0 < T x := fun x => by simp [hFs]
  have hFsne : (Fs ×ˢ Fs).Nonempty :=
    ⟨(x₀, x₀), mem_product.2 ⟨(hmemFs _).2 hx₀, (hmemFs _).2 hx₀⟩⟩
  set δ₀ := (Fs ×ˢ Fs).inf' hFsne (fun p => (P ^ r) p.1 p.2 * Z / T p.2) with hδ₀
  have hδ₀pos : 0 < δ₀ := by
    rw [hδ₀, lt_inf'_iff]
    rintro ⟨x, y⟩ hxy
    obtain ⟨hx, hy⟩ := mem_product.1 hxy
    exact div_pos (mul_pos (hpos x y ((hmemFs x).1 hx) ((hmemFs y).1 hy)) hZpos)
      ((hmemFs y).1 hy)
  refine ⟨δ₀, hδ₀pos, fun n x hx => ?_⟩
  refine convergence (μ := fun y => T y / Z) (A := {x | 0 < T x}) hP0 hP1
    (fun y => div_nonneg (hT0 y) hZpos.le) (by rw [← sum_div, div_self hZpos.ne'])
    (fun y => ?_) (fun x hx y hy => ?_) hr hδ₀pos (fun x hx y => ?_) n x hx
  · rw [← hTP y, sum_div]
    exact sum_congr rfl fun x _ => by ring
  · by_contra hyA
    have hTy : T y = 0 := le_antisymm (not_lt.1 hyA) (hT0 y)
    exact hy (Stationary.eq_zero_of_target_zero hTP hT0 hP0 hx hTy)
  · by_cases hy : 0 < T y
    · have hmem : (x, y) ∈ Fs ×ˢ Fs := mem_product.2 ⟨(hmemFs x).2 hx, (hmemFs y).2 hy⟩
      have hle := inf'_le (fun p => (P ^ r) p.1 p.2 * Z / T p.2) hmem
      calc δ₀ * (T y / Z) ≤ (P ^ r) x y * Z / T y * (T y / Z) :=
            mul_le_mul_of_nonneg_right hle (div_nonneg hy.le hZpos.le)
        _ = (P ^ r) x y := by field_simp
    · have hTy : T y = 0 := le_antisymm (not_lt.1 hy) (hT0 y)
      rw [hTy, zero_div, mul_zero]
      exact matPow_nonneg hP0 r x y

end Abstract

section Lists

variable {X : Type*} [Fintype X]

theorem comp_pos {K₁ K₂ : X → X → ℝ} (h₁ : ∀ x y, 0 ≤ K₁ x y) (h₂ : ∀ x y, 0 ≤ K₂ x y)
    {x y z : X} (hxy : 0 < K₁ x y) (hyz : 0 < K₂ y z) : 0 < comp K₁ K₂ x z :=
  (mul_pos hxy hyz).trans_le (single_le_sum (f := fun u => K₁ x u * K₂ u z)
    (fun u _ => mul_nonneg (h₁ x u) (h₂ u z)) (mem_univ y))

theorem comp_nonneg {K₁ K₂ : X → X → ℝ} (h₁ : ∀ x y, 0 ≤ K₁ x y) (h₂ : ∀ x y, 0 ≤ K₂ x y)
    (x z : X) : 0 ≤ comp K₁ K₂ x z :=
  sum_nonneg fun u _ => mul_nonneg (h₁ x u) (h₂ u z)

theorem compList_nonneg [DecidableEq X] :
    ∀ (Ks : List (X → X → ℝ)), (∀ K ∈ Ks, ∀ x y, 0 ≤ K x y) → ∀ x y, 0 ≤ compList Ks x y
  | [], _, x, y => by
    simp only [compList, idK]
    split_ifs <;> norm_num
  | K :: Ks, h, x, y => comp_nonneg (h K List.mem_cons_self)
      (compList_nonneg Ks fun K' hK' => h K' (List.mem_cons_of_mem _ hK')) x y

/-- A mixture's rows sum to one when its kernels' do and its weights sum to one. -/
theorem stochastic_mix {ι : Type*} (s : Finset ι) (β : ι → ℝ) (K : ι → X → X → ℝ)
    (hβ : ∑ m ∈ s, β m = 1) (hK : ∀ m ∈ s, Stochastic (K m)) : Stochastic (mix s β K) :=
  fun x => by
    unfold mix
    rw [sum_comm]
    calc ∑ m ∈ s, ∑ y, β m * K m x y = ∑ m ∈ s, β m := sum_congr rfl fun m hm => by
          rw [← mul_sum, hK m hm x, mul_one]
      _ = 1 := hβ

end Lists

section SwapList

variable {L : ℕ} {S : Type*}

/-- The configuration after the swaps of the list, in order. -/
def swapList : List (Fin L × Fin L) → (Fin L → S) → Fin L → S
  | [], z => z
  | p :: ps, z => swapList ps (swapConfig p.1 p.2 z)

theorem swapList_append :
    ∀ (l₁ l₂ : List (Fin L × Fin L)) (z : Fin L → S),
      swapList (l₁ ++ l₂) z = swapList l₂ (swapList l₁ z)
  | [], _, _ => rfl
  | p :: ps, l₂, z => swapList_append ps l₂ (swapConfig p.1 p.2 z)

/-- The reversed list undoes the swaps. -/
theorem swapList_reverse :
    ∀ (ps : List (Fin L × Fin L)) (z : Fin L → S), swapList ps.reverse (swapList ps z) = z
  | [], _ => rfl
  | p :: ps, z => by
    rw [List.reverse_cons, swapList_append]
    change swapConfig p.1 p.2 (swapList ps.reverse (swapList ps (swapConfig p.1 p.2 z))) = z
    rw [swapList_reverse ps, swapConfig_swapConfig]

/-- Swaps keep any property held at every rung. -/
theorem swapList_mem {P : S → Prop} :
    ∀ (ps : List (Fin L × Fin L)) (z : Fin L → S), (∀ i, P (z i)) → ∀ i, P (swapList ps z i)
  | [], _, hz => hz
  | p :: ps, z, hz => swapList_mem ps (swapConfig p.1 p.2 z) fun i => hz (Equiv.swap p.1 p.2 i)

end SwapList

section Exchanges

variable {L : ℕ} {S : Type*} [Fintype S] [DecidableEq S]

/-- **The list of exchanges reaches its swapped configuration**, on a set of configurations of
positive target that the swaps keep. -/
theorem exchanges_pos {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) {A : (Fin L → S) → Prop}
    (hA : ∀ z, A z → 0 < prodTarget π z) (hsw : ∀ i j z, A z → A (swapConfig i j z)) :
    ∀ (ps : List (Fin L × Fin L)) (z : Fin L → S), A z →
      0 < compList (ps.map fun p => exchangeKernel π p.1 p.2) z (swapList ps z)
  | [], z, _ => by simp [compList, idK, swapList]
  | p :: ps, z, hz => by
    have h1 := exchange_swap_pos hπ p.1 p.2 (hA z hz) (hA _ (hsw p.1 p.2 z hz))
    have h2 := exchanges_pos hπ hA hsw ps (swapConfig p.1 p.2 z) (hsw p.1 p.2 z hz)
    simp only [List.map_cons, compList]
    exact comp_pos (exchange_nonneg hπ p.1 p.2) (compList_nonneg _ fun K hK => by
      obtain ⟨q, -, rfl⟩ := List.mem_map.1 hK
      exact exchange_nonneg hπ q.1 q.2) h1 h2

theorem prodScan_nonneg {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) {k : Fin L → S → S → ℝ}
    (hk : ∀ i s t, 0 ≤ k i s t) (pairs : List (Fin L × Fin L)) (x y : Fin L → S) :
    0 ≤ prodScanKernel π k pairs x y :=
  comp_nonneg (prodKernel_nonneg hk) (compList_nonneg _ fun K hK => by
    obtain ⟨q, -, rfl⟩ := List.mem_map.1 hK
    exact exchange_nonneg hπ q.1 q.2) x y

/-- **One scan carries flow** from `x` to the swaps of `z` when every rung steps from `xᵢ` to `zᵢ`
and `z` lies in a set of positive target that the swaps keep. -/
theorem prodScan_pos {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) {k : Fin L → S → S → ℝ}
    (hk : ∀ i s t, 0 ≤ k i s t) {A : (Fin L → S) → Prop} (hA : ∀ z, A z → 0 < prodTarget π z)
    (hsw : ∀ i j z, A z → A (swapConfig i j z)) (pairs : List (Fin L × Fin L))
    {x z : Fin L → S} (hz : A z) (hxz : ∀ i, 0 < k i (x i) (z i)) :
    0 < prodScanKernel π k pairs x (swapList pairs z) :=
  comp_pos (prodKernel_nonneg hk) (compList_nonneg _ fun K hK => by
      obtain ⟨q, -, rfl⟩ := List.mem_map.1 hK
      exact exchange_nonneg hπ q.1 q.2)
    ((prodKernel_pos_iff hk x z).2 hxz) (exchanges_pos hπ hA hsw pairs z hz)

end Exchanges

/-- `m` applications of a map that lowers every rung's count by one empty every configuration with
at most `m` knots on each rung. -/
theorem iterate_empty {ι C : Type*} {G : (ι → Finset C) → ι → Finset C}
    (hG : ∀ m x, (∀ i, (x i).card ≤ m + 1) → ∀ i, (G x i).card ≤ m) :
    ∀ (m : ℕ) (x : ι → Finset C), (∀ i, (x i).card ≤ m) → G^[m] x = fun _ => ∅
  | 0, x, hx => by
    simp only [Function.iterate_zero, id_eq]
    funext i
    exact card_eq_zero.1 (Nat.le_zero.1 (hx i))
  | m + 1, x, hx => by
    have e : G^[m + 1] x = G^[m] (G x) := Function.iterate_succ_apply G m x
    rw [e]
    exact iterate_empty hG m (G x) (hG m x hx)

section LRungs

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J] {L : ℕ}
  {F : Set (Finset C)} {π : Fin L → Finset C → ℝ} {w : Fin L → J → Finset C → ℝ}
  {q : Fin L → J → Finset C → Finset C → ℝ} {rev : Fin L → J → J} {b d : Fin L → J}

/-- Every rung drops one knot. -/
noncomputable def dropAll (x : Fin L → Finset C) : Fin L → Finset C := fun i => dropOne (x i)

/-- Down one scan: every rung drops a knot, then the swaps of the list. -/
noncomputable def scanDown (pairs : List (Fin L × Fin L)) (x : Fin L → Finset C) :
    Fin L → Finset C :=
  swapList pairs (dropAll x)

/-- Up one scan, read backward: the swaps undone, then every rung drops a knot. -/
noncomputable def scanUp (pairs : List (Fin L × Fin L)) (y : Fin L → Finset C) :
    Fin L → Finset C :=
  dropAll (swapList pairs.reverse y)

omit [Fintype C] in
theorem card_scanDown (pairs : List (Fin L × Fin L)) {m : ℕ} {x : Fin L → Finset C}
    (hx : ∀ i, (x i).card ≤ m) : ∀ i, (scanDown pairs x i).card ≤ m - 1 :=
  swapList_mem (P := fun s : Finset C => s.card ≤ m - 1) pairs (dropAll x) fun i => by
    simp only [dropAll, card_dropOne]
    have := hx i
    omega

omit [Fintype C] in
theorem card_scanUp (pairs : List (Fin L × Fin L)) {m : ℕ} {y : Fin L → Finset C}
    (hy : ∀ i, (y i).card ≤ m) : ∀ i, (scanUp pairs y i).card ≤ m - 1 := fun i => by
  have : (swapList pairs.reverse y i).card ≤ m :=
    swapList_mem (P := fun s : Finset C => s.card ≤ m) pairs.reverse y hy i
  simp only [scanUp, dropAll, card_dropOne]
  omega

variable (h : ∀ i, ReachHyp F (π i) (w i) (q i) (rev i) (b i) (d i))
include h

/-- A configuration has positive product target exactly when every rung is admitted. -/
theorem prodTarget_pos_iff (x : Fin L → Finset C) : 0 < prodTarget π x ↔ ∀ i, x i ∈ F := by
  unfold prodTarget
  constructor
  · intro hp i
    by_contra hi
    have h0 : π i (x i) = 0 :=
      le_antisymm (not_lt.1 fun h' => hi (((h i).target_pos _).1 h')) ((h i).target_nonneg _)
    rw [prod_eq_zero (mem_univ i) h0] at hp
    exact lt_irrefl _ hp
  · intro hx
    exact prod_pos fun i _ => ((h i).target_pos _).2 (hx i)

theorem rungKernels_nonneg (i : Fin L) (s t : Finset C) : 0 ≤ rungKernel π w q rev i s t :=
  (h i).kernel_nonneg s t

variable (hstay : ∀ i, 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅)
include hstay

/-- **Down.** One scan from an admitted `x` to `scanDown x`. -/
theorem scan_down_pos (pairs : List (Fin L × Fin L)) {x : Fin L → Finset C}
    (hx : ∀ i, x i ∈ F) :
    (∀ i, scanDown pairs x i ∈ F) ∧
      0 < prodScanKernel π (rungKernel π w q rev) pairs x (scanDown pairs x) := by
  have hz : ∀ i, dropAll x i ∈ F := fun i => (h i).down _ (hx i) _ (dropOne_subset _)
  refine ⟨swapList_mem (P := (· ∈ F)) pairs (dropAll x) hz, ?_⟩
  exact prodScan_pos (fun i => (h i).target_nonneg) (rungKernels_nonneg h)
    (A := fun z => ∀ i, z i ∈ F) (fun z hz => (prodTarget_pos_iff h z).2 hz)
    (fun i j z hz l => hz _) pairs hz fun i => (h i).dropOne_pos (hstay i) (hx i)

/-- **Up.** One scan from `scanUp y` to an admitted `y`. -/
theorem scan_up_pos (pairs : List (Fin L × Fin L)) {y : Fin L → Finset C}
    (hy : ∀ i, y i ∈ F) :
    (∀ i, scanUp pairs y i ∈ F) ∧
      0 < prodScanKernel π (rungKernel π w q rev) pairs (scanUp pairs y) y := by
  have hz : ∀ i, swapList pairs.reverse y i ∈ F :=
    swapList_mem (P := (· ∈ F)) pairs.reverse y hy
  have e : swapList pairs (swapList pairs.reverse y) = y := by
    have := swapList_reverse pairs.reverse y
    rwa [List.reverse_reverse] at this
  refine ⟨fun i => (h i).down _ (hz i) _ (dropOne_subset _), ?_⟩
  have := prodScan_pos (fun i => (h i).target_nonneg) (rungKernels_nonneg h)
    (A := fun z => ∀ i, z i ∈ F) (fun z hz => (prodTarget_pos_iff h z).2 hz)
    (fun i j z hz l => hz _) pairs (x := scanUp pairs y) hz
    fun i => (h i).dropOne_back_pos (hstay i) (hz i)
  rwa [e] at this

omit hstay in
/-- From down and up maps that lower every rung's count, S99a applies to a kernel stationary for
the product target with `r = 2·|C| + 1`. -/
theorem converges_of_down_up {K : (Fin L → Finset C) → (Fin L → Finset C) → ℝ}
    (hK0 : ∀ x y, 0 ≤ K x y) (hK1 : Stochastic K) (hKs : Stationary (prodTarget π) K)
    {D U : (Fin L → Finset C) → Fin L → Finset C}
    (hD : ∀ x, (∀ i, x i ∈ F) → (∀ i, D x i ∈ F) ∧ 0 < K x (D x))
    (hU : ∀ y, (∀ i, y i ∈ F) → (∀ i, U y i ∈ F) ∧ 0 < K (U y) y)
    (hDc : ∀ m x, (∀ i, (x i).card ≤ m + 1) → ∀ i, (D x i).card ≤ m)
    (hUc : ∀ m y, (∀ i, (y i).card ≤ m + 1) → ∀ i, (U y i).card ≤ m) (h0 : ∅ ∈ F) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin L → Finset C), (∀ i, x i ∈ F) →
      ∑ y, |(Matrix.of K ^ n) x y - prodTarget π y / ∑ u, prodTarget π u| ≤
        2 * (1 - δ) ^ (n / (2 * Fintype.card C + 1)) := by
  have hP0 : ∀ x y, 0 ≤ Matrix.of K x y := hK0
  have hpos : ∀ x y, 0 < prodTarget π x → 0 < prodTarget π y →
      0 < (Matrix.of K ^ (2 * Fintype.card C + 1)) x y := fun x y hx hy => by
    have hd := pow_down_pos hP0 (A := fun z => ∀ i, z i ∈ F) (D := D) hD (Fintype.card C + 1) x
      ((prodTarget_pos_iff h x).1 hx)
    have hu := pow_up_pos hP0 (A := fun z => ∀ i, z i ∈ F) (U := U) hU (Fintype.card C) y
      ((prodTarget_pos_iff h y).1 hy)
    rw [iterate_empty hDc _ x fun i => (card_le_univ _).trans (Nat.le_succ _)] at hd
    rw [iterate_empty hUc _ y fun i => card_le_univ _] at hu
    have := matPow_pos_add hP0 hd hu
    rwa [show Fintype.card C + 1 + Fintype.card C = 2 * Fintype.card C + 1 by omega] at this
  obtain ⟨δ, hδ, hconv⟩ := converges_of_pow_pos hP0 hK1
    (prodTarget_nonneg fun i => (h i).target_nonneg) hKs (x₀ := fun _ => ∅)
    ((prodTarget_pos_iff h _).2 fun _ => h0) (by omega) hpos
  exact ⟨δ, hδ, fun n x hx => hconv n x ((prodTarget_pos_iff h x).2 hx)⟩

/-- **S99c, `L` rungs.** Under `ReachHyp` on every rung over one admitted family, with involutive
reverses, positive stays at `∅` and `∅` admitted, the scan on the product kernel followed by any
list of exchanges converges to the normalized product target from every admitted start, with
`r = 2·|C| + 1`. -/
theorem scan_converges (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∅ ∈ F)
    (pairs : List (Fin L × Fin L)) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin L → Finset C), (∀ i, x i ∈ F) →
      ∑ y, |(Matrix.of (prodScanKernel π (rungKernel π w q rev) pairs) ^ n) x y -
        prodTarget π y / ∑ u, prodTarget π u| ≤ 2 * (1 - δ) ^ (n / (2 * Fintype.card C + 1)) :=
  converges_of_down_up h
    (prodScan_nonneg (fun i => (h i).target_nonneg) (rungKernels_nonneg h) pairs)
    (prodScan_stochastic π (fun _ x => moveKernel_row_sum x) pairs)
    (prodScan_stationary (fun i => (h i).target_nonneg) (fun i y => moveKernel_stationary (hrev i)
      (h i).target_nonneg (h i).w_nonneg (h i).q_nonneg y) pairs)
    (fun x hx => scan_down_pos h hstay pairs hx) (fun y hy => scan_up_pos h hstay pairs hy)
    (fun m x hx i => by have := card_scanDown pairs hx i; omega)
    (fun m y hy i => by have := card_scanUp pairs hy i; omega) h0

/-- **S99c, deterministic even-odd.** The even scan followed by the odd scan. -/
theorem evenOdd_converges (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∅ ∈ F) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin L → Finset C), (∀ i, x i ∈ F) →
      ∑ y, |(Matrix.of (comp (prodScanKernel π (rungKernel π w q rev) (adjPairs L 0))
          (prodScanKernel π (rungKernel π w q rev) (adjPairs L 1))) ^ n) x y -
        prodTarget π y / ∑ u, prodTarget π u| ≤ 2 * (1 - δ) ^ (n / (2 * Fintype.card C + 1)) := by
  have hπ : ∀ i s, 0 ≤ π i s := fun i => (h i).target_nonneg
  have hk : ∀ i, Stationary (π i) (rungKernel π w q rev i) := fun i y =>
    moveKernel_stationary (hrev i) (h i).target_nonneg (h i).w_nonneg (h i).q_nonneg y
  have hsto : ∀ ps : List (Fin L × Fin L),
      Stochastic (prodScanKernel π (rungKernel π w q rev) ps) :=
    prodScan_stochastic π (fun _ x => moveKernel_row_sum x)
  have hnn := prodScan_nonneg hπ (rungKernels_nonneg h)
  refine converges_of_down_up h (comp_nonneg (hnn _) (hnn _)) ((hsto _).comp (hsto _))
    ((prodScan_stationary hπ hk _).comp (prodScan_stationary hπ hk _))
    (D := fun x => scanDown (adjPairs L 1) (scanDown (adjPairs L 0) x))
    (U := fun y => scanUp (adjPairs L 0) (scanUp (adjPairs L 1) y)) (fun x hx => ?_)
    (fun y hy => ?_) (fun m x hx i => ?_) (fun m y hy i => ?_) h0
  · obtain ⟨h1, p1⟩ := scan_down_pos h hstay (adjPairs L 0) hx
    obtain ⟨h2, p2⟩ := scan_down_pos h hstay (adjPairs L 1) h1
    exact ⟨h2, comp_pos (hnn _) (hnn _) p1 p2⟩
  · obtain ⟨h1, p1⟩ := scan_up_pos h hstay (adjPairs L 1) hy
    obtain ⟨h2, p2⟩ := scan_up_pos h hstay (adjPairs L 0) h1
    exact ⟨h2, comp_pos (hnn _) (hnn _) p2 p1⟩
  · have := card_scanDown (adjPairs L 1) (card_scanDown (adjPairs L 0) hx) i
    omega
  · have := card_scanUp (adjPairs L 0) (card_scanUp (adjPairs L 1) hy) i
    omega

/-- **S99c, stochastic even-odd.** A fair coin between the even and the odd scan. -/
theorem stochasticEvenOdd_converges (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∅ ∈ F) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin L → Finset C), (∀ i, x i ∈ F) →
      ∑ y, |(Matrix.of (mix (univ : Finset Bool) (fun _ => 1 / 2) fun b =>
          prodScanKernel π (rungKernel π w q rev) (adjPairs L (if b then 1 else 0))) ^ n) x y -
        prodTarget π y / ∑ u, prodTarget π u| ≤ 2 * (1 - δ) ^ (n / (2 * Fintype.card C + 1)) := by
  have hπ : ∀ i s, 0 ≤ π i s := fun i => (h i).target_nonneg
  have hk : ∀ i, Stationary (π i) (rungKernel π w q rev i) := fun i y =>
    moveKernel_stationary (hrev i) (h i).target_nonneg (h i).w_nonneg (h i).q_nonneg y
  have hnn := prodScan_nonneg hπ (rungKernels_nonneg h)
  set K := fun b : Bool => prodScanKernel π (rungKernel π w q rev) (adjPairs L (if b then 1 else 0))
    with hKdef
  have hmix0 : ∀ x y, 0 ≤ mix (univ : Finset Bool) (fun _ => 1 / 2) K x y := fun x y =>
    sum_nonneg fun b _ => mul_nonneg (by norm_num) (hnn _ x y)
  have hmix_ge : ∀ x y, 1 / 2 * K false x y ≤ mix (univ : Finset Bool) (fun _ => 1 / 2) K x y :=
    fun x y => single_le_sum (f := fun b => 1 / 2 * K b x y)
      (fun b _ => mul_nonneg (by norm_num) (hnn _ x y)) (mem_univ false)
  refine converges_of_down_up h hmix0
    (stochastic_mix _ _ _ (by simp) fun b _ => prodScan_stochastic π
      (fun _ x => moveKernel_row_sum x) _)
    (stationary_mix _ _ _ (by simp) fun b _ => prodScan_stationary hπ hk _)
    (D := scanDown (adjPairs L 0)) (U := scanUp (adjPairs L 0)) (fun x hx => ?_) (fun y hy => ?_)
    (fun m x hx i => by have := card_scanDown (adjPairs L 0) hx i; omega)
    (fun m y hy i => by have := card_scanUp (adjPairs L 0) hy i; omega) h0
  · obtain ⟨h1, p1⟩ := scan_down_pos h hstay (adjPairs L 0) hx
    exact ⟨h1, (mul_pos (by norm_num) p1).trans_le (hmix_ge _ _)⟩
  · obtain ⟨h1, p1⟩ := scan_up_pos h hstay (adjPairs L 0) hy
    exact ⟨h1, (mul_pos (by norm_num) p1).trans_le (hmix_ge _ _)⟩

end LRungs

/-! ### The instance -/

/-- **S99c's instance.** Both rungs S97's two-point chain: the scan of the two and their exchange
converges to the normalized product target from every admitted start. -/
theorem twoRung_converges :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin 2 → Finset (Fin 2)), x 0 ∈ twoFamily → x 1 ∈ twoFamily →
      ∑ y, |(twoScan (fun _ => twoTarget) (fun _ => twoSelect) (fun _ => twoPropose)
          (fun _ j => !j) ^ n) x y -
        prodTarget (fun _ : Fin 2 => twoTarget) y /
          ∑ u : Fin 2 → Finset (Fin 2), prodTarget (fun _ : Fin 2 => twoTarget) u| ≤
        2 * (1 - δ) ^ (n / (2 * Fintype.card (Fin 2) + 1)) :=
  twoScan_converges (b := fun _ => false) (d := fun _ => true) (fun _ => twoHyp)
    (fun _ => twoPoint_stay) (fun _ j => Bool.not_not j)
    (by simp only [twoFamily, Set.mem_setOf_eq]; decide)

/-- **S99c's instance, three rungs.** All three S97's two-point chain under the deterministic
even-odd pair, the engine's default schedule: it converges from every admitted start. -/
theorem threeRung_evenOdd_converges :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin 3 → Finset (Fin 2)), (∀ i, x i ∈ twoFamily) →
      ∑ y, |(Matrix.of (comp
          (prodScanKernel (fun _ => twoTarget) (rungKernel (fun _ => twoTarget)
            (fun _ => twoSelect) (fun _ => twoPropose) (fun _ j => !j)) (adjPairs 3 0))
          (prodScanKernel (fun _ => twoTarget) (rungKernel (fun _ => twoTarget)
            (fun _ => twoSelect) (fun _ => twoPropose) (fun _ j => !j)) (adjPairs 3 1))) ^ n) x y -
        prodTarget (fun _ : Fin 3 => twoTarget) y /
          ∑ u : Fin 3 → Finset (Fin 2), prodTarget (fun _ : Fin 3 => twoTarget) u| ≤
        2 * (1 - δ) ^ (n / (2 * Fintype.card (Fin 2) + 1)) :=
  evenOdd_converges (b := fun _ => false) (d := fun _ => true) (fun _ => twoHyp)
    (fun _ => twoPoint_stay) (fun _ j => Bool.not_not j)
    (by simp only [twoFamily, Set.mem_setOf_eq]; decide)

end ReversibleJump
