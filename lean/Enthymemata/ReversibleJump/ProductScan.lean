import Enthymemata.ReversibleJump.TemperingScan
import Enthymemata.ReversibleJump.Convergence

/-!
# The scan on the product kernel, and its convergence (S98, S99c)

The closers of `issues/lean/scan-convergence-and-landscape-statements-brief.md`, at the supervising
session's request. The engine's rungs step at once, each from its own replica: the product kernel
`∏ᵢ kᵢ(xᵢ, yᵢ)`. S98d's `scanKernel` composes the rungs' lifts in index order instead.

* `prodKernel`, `prodKernel_stationary`, `prodKernel_stochastic`, `prodKernel_pos_iff`: stationary
  for the product target as a product of sums, and positive exactly when every rung's entry is.
* `prodScanKernel`, `prodScan_stationary`, `prodScan_stochastic`: the product step followed by any
  list of exchanges, stationary by `Stationary.comp`. `prodScan_single`: one exchange.
* `exchange_support`, `exchanges_support`: an exchange stays or swaps, so a list of them only
  permutes the rungs. `exchange_swap_pos`: it swaps with positive probability whenever both
  configurations have positive target. `prodScan_step`: a scan follows the product step through
  whichever outcome of the exchanges has positive mass.
* `converges_of_reach` (Meyn and Tweedie, Theorem 16.2.4, the minorizing measure a point mass): a
  kernel stationary for its weights that reaches one state in `N` steps from every state of positive
  weight converges to the normalized weights, with `r = N`.
* `scan_converges`, `evenOdd_converges`, `stochasticEvenOdd_converges`, `twoScan_converges`
  (S99c): under `ReachHyp` on every rung, each over its own admitted family, with involutive
  reverses, positive stays at `∅` and `∅` admitted, the scan converges to the normalized product
  target from every admitted start, with `r = |C| + 1`: for any list of exchanges, for the even
  scan then the odd, for a fair coin between them, and for two rungs with their one exchange.
* The route. One scan drops a knot on every rung through the product step (`dropOne`, a death or
  the stay at `∅`), and the exchanges then permute the rungs (`scan_step`), so `|C| + 1` scans
  reach `(∅, …, ∅)` from every admitted configuration (`reach_empty`).
* Instances: `twoRung_converges`; `mixedFamily_converges`, two rungs with different families,
  where an exchange out of `(s, ∅)` with `s ≠ ∅` is rejected with certainty;
  `threeRung_evenOdd_converges`.
-/

open Finset

namespace ReversibleJump

/-! ### Kernels -/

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

/-- So a positive step from positive weight lands on positive weight. -/
theorem Stationary.pos_of_pos {P : X → ℝ} {K : X → X → ℝ} (hst : Stationary P K)
    (hP : ∀ x, 0 ≤ P x) (hK : ∀ x y, 0 ≤ K x y) {x y : X} (hx : 0 < P x) (hxy : 0 < K x y) :
    0 < P y := by
  by_contra hc
  exact hxy.ne' (hst.eq_zero_of_target_zero hP hK hx (le_antisymm (not_lt.1 hc) (hP y)))

theorem comp_idK [DecidableEq X] (K : X → X → ℝ) : comp K idK = K := by
  funext x z
  simp [comp, idK]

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

end Kernels

/-! ### The product kernel and the scan on it -/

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

theorem exchanges_nonneg {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s)
    (pairs : List (Fin L × Fin L)) (x y : Fin L → S) :
    0 ≤ compList (pairs.map fun p => exchangeKernel π p.1 p.2) x y :=
  compList_nonneg _ (fun K hK => by
    obtain ⟨q, -, rfl⟩ := List.mem_map.1 hK
    exact exchange_nonneg hπ q.1 q.2) x y

theorem prodScan_nonneg {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) {k : Fin L → S → S → ℝ}
    (hk : ∀ i s t, 0 ≤ k i s t) (pairs : List (Fin L × Fin L)) (x y : Fin L → S) :
    0 ≤ prodScanKernel π k pairs x y :=
  comp_nonneg (prodKernel_nonneg hk) (exchanges_nonneg hπ pairs) x y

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

/-- **An exchange stays or swaps.** -/
theorem exchange_support (π : Fin L → S → ℝ) (i j : Fin L) {z w : Fin L → S}
    (h : exchangeKernel π i j z w ≠ 0) : w = z ∨ w = swapConfig i j z := by
  by_contra hc
  push Not at hc
  apply h
  unfold exchangeKernel
  rw [moveKernel, if_neg hc.1]
  simp [offKernel, exchangeProposal, hc.2]

/-- **A list of exchanges only permutes the rungs.** -/
theorem exchanges_support (π : Fin L → S → ℝ) :
    ∀ (ps : List (Fin L × Fin L)) {z w : Fin L → S},
      compList (ps.map fun p => exchangeKernel π p.1 p.2) z w ≠ 0 → ∀ i, ∃ j, w i = z j
  | [], z, w, h => by
    simp only [List.map_nil, compList, idK] at h
    split_ifs at h with hzw
    · exact fun i => ⟨i, by rw [hzw]⟩
    · exact absurd rfl h
  | p :: ps, z, w, h => by
    simp only [List.map_cons, compList, comp] at h
    obtain ⟨u, -, hu⟩ := exists_ne_zero_of_sum_ne_zero h
    have h1 := exchange_support π p.1 p.2 (left_ne_zero_of_mul hu)
    have h2 := exchanges_support π ps (right_ne_zero_of_mul hu)
    intro i
    obtain ⟨j, hj⟩ := h2 i
    rcases h1 with rfl | rfl
    · exact ⟨j, hj⟩
    · exact ⟨Equiv.swap p.1 p.2 j, hj⟩

/-- **One scan, whichever way the exchanges go.** If the product step reaches `z` with positive
probability, the scan reaches, with positive probability, a configuration each of whose rungs
carries the state of some rung of `z`: the exchanges' row sums to one, so some outcome has positive
mass, and every outcome permutes the rungs. -/
theorem prodScan_step {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) {k : Fin L → S → S → ℝ}
    (hk : ∀ i s t, 0 ≤ k i s t) (pairs : List (Fin L × Fin L)) {x z : Fin L → S}
    (hxz : 0 < prodKernel k x z) :
    ∃ w, 0 < prodScanKernel π k pairs x w ∧ ∀ i, ∃ j, w i = z j := by
  have hrow := stochastic_compList (pairs.map fun p => exchangeKernel π p.1 p.2) (fun K hK => by
    obtain ⟨q, -, rfl⟩ := List.mem_map.1 hK
    exact exchange_stochastic π q.1 q.2) z
  obtain ⟨w, -, hw⟩ :
      ∃ w ∈ univ, 0 < compList (pairs.map fun p => exchangeKernel π p.1 p.2) z w := by
    by_contra hc
    push Not at hc
    have := sum_nonpos hc
    linarith
  exact ⟨w, comp_pos (prodKernel_nonneg hk) (exchanges_nonneg hπ pairs) hxz hw,
    exchanges_support π pairs hw.ne'⟩

end ProductKernel

/-! ### S99c's route: a point mass minorizes -/

section Reach

variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ}

/-- **S99c's assembly** (Meyn and Tweedie, Theorem 16.2.4, the minorizing measure a point mass). A
stochastic matrix with stationary nonnegative weights `T`, from whose every state of positive
weight a fixed state `b` is reached in `N ≥ 1` steps with positive probability, converges to the
normalized weights from every state of positive weight, with `r = N`. -/
theorem converges_of_reach (hP0 : ∀ x y, 0 ≤ P x y) (hP1 : ∀ x, ∑ y, P x y = 1) {T : X → ℝ}
    (hT0 : ∀ x, 0 ≤ T x) (hTP : ∀ y, ∑ x, T x * P x y = T y) {b : X} (hb : 0 < T b) {N : ℕ}
    (hN : 1 ≤ N) (hreach : ∀ x, 0 < T x → 0 < (P ^ N) x b) :
    ∃ δ > 0, ∀ (n : ℕ) (x : X), 0 < T x →
      ∑ y, |(P ^ n) x y - T y / ∑ u, T u| ≤ 2 * (1 - δ) ^ (n / N) := by
  classical
  set Z := ∑ u, T u with hZ
  have hZpos : 0 < Z := lt_of_lt_of_le hb (single_le_sum (fun u _ => hT0 u) (mem_univ _))
  set Fs := (univ : Finset X).filter (fun x => 0 < T x) with hFs
  have hmemFs : ∀ x, x ∈ Fs ↔ 0 < T x := fun x => by simp [hFs]
  have hFsne : Fs.Nonempty := ⟨b, (hmemFs b).2 hb⟩
  set δ₀ := Fs.inf' hFsne (fun x => (P ^ N) x b) with hδ₀
  have hδ₀pos : 0 < δ₀ := by
    rw [hδ₀, lt_inf'_iff]
    exact fun x hx => hreach x ((hmemFs x).1 hx)
  have hmin : ∀ x ∈ {x | 0 < T x}, ∀ y, δ₀ * (if y = b then (1 : ℝ) else 0) ≤ (P ^ N) x y := by
    intro x hx y
    split_ifs with hyb
    · rw [hyb, mul_one]
      exact inf'_le (fun x => (P ^ N) x b) ((hmemFs x).2 hx)
    · rw [mul_zero]
      exact matPow_nonneg hP0 N x y
  refine ⟨δ₀, hδ₀pos, fun n x hx => ?_⟩
  refine convergence_doeblin (μ := fun y => T y / Z) (A := {x | 0 < T x})
    (ν := fun y => if y = b then 1 else 0) hP0 hP1 (fun y => div_nonneg (hT0 y) hZpos.le)
    (by rw [← sum_div, div_self hZpos.ne']) (fun y => ?_) (fun x hx y hy => ?_)
    (fun y hy => ?_) (by simp) hN hmin n x hx
  · rw [← hTP y, sum_div]
    exact sum_congr rfl fun x _ => by ring
  · by_contra hyA
    exact hy (Stationary.eq_zero_of_target_zero hTP hT0 hP0 hx
      (le_antisymm (not_lt.1 fun h' => hyA h') (hT0 y)))
  · have hTy : T y = 0 := le_antisymm (not_lt.1 fun h' => hy h') (hT0 y)
    simp [hTy]

end Reach

/-! ### One knot removed on a rung -/

section Rung

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {π : Finset C → ℝ} {w : J → Finset C → ℝ} {q : J → Finset C → Finset C → ℝ} {rev : J → J}
  {F : Set (Finset C)} {b d : J}

/-- One knot removed, the one `Classical.choice` picks; `∅` stays `∅`. -/
noncomputable def dropOne (s : Finset C) : Finset C :=
  if h : s.Nonempty then s.erase h.choose else ∅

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

end Rung

/-! ### S99c -/

section Families

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J] {L : ℕ}
  {F : Fin L → Set (Finset C)} {π : Fin L → Finset C → ℝ} {w : Fin L → J → Finset C → ℝ}
  {q : Fin L → J → Finset C → Finset C → ℝ} {rev : Fin L → J → J} {b d : Fin L → J}

/-- The rungs' kernels: S62's, each on its rung's own target. -/
noncomputable def rungKernel (π : Fin L → Finset C → ℝ) (w : Fin L → J → Finset C → ℝ)
    (q : Fin L → J → Finset C → Finset C → ℝ) (rev : Fin L → J → J) (i : Fin L) :
    Finset C → Finset C → ℝ :=
  moveKernel (π i) (w i) (q i) (rev i)

omit [Fintype J] in
/-- `m` steps reach `(∅, …, ∅)` from every configuration of positive weight with at most `m` knots
on each rung, if one step from every such configuration reaches, with positive probability, one
whose every rung has at most one knot fewer than some rung of the first. -/
theorem reach_empty {P : Matrix (Fin L → Finset C) (Fin L → Finset C) ℝ}
    (hP0 : ∀ x y, 0 ≤ P x y) {T : (Fin L → Finset C) → ℝ} (hT0 : ∀ x, 0 ≤ T x)
    (hTP : ∀ y, ∑ x, T x * P x y = T y)
    (hstep : ∀ x, 0 < T x → ∃ y, 0 < P x y ∧ ∀ i, ∃ j, (y i).card ≤ (x j).card - 1) :
    ∀ (m : ℕ) (x : Fin L → Finset C), 0 < T x → (∀ i, (x i).card ≤ m) →
      0 < (P ^ m) x fun _ => ∅
  | 0, x, _, hx => by
    have : x = fun _ => ∅ := funext fun i => card_eq_zero.1 (Nat.le_zero.1 (hx i))
    rw [this]
    exact matPow_zero_self _
  | m + 1, x, hTx, hx => by
    obtain ⟨y, hy, hyc⟩ := hstep x hTx
    have hTy : 0 < T y := Stationary.pos_of_pos hTP hT0 hP0 hTx hy
    have := matPow_pos_add hP0 (matPow_one_pos hy)
      (reach_empty hP0 hT0 hTP hstep m y hTy fun i => by
        obtain ⟨j, hj⟩ := hyc i
        have := hx j
        omega)
    rwa [add_comm] at this

variable (h : ∀ i, ReachHyp (F i) (π i) (w i) (q i) (rev i) (b i) (d i))
include h

/-- A configuration has positive product target exactly when every rung is admitted. -/
theorem prodTarget_pos_iff (x : Fin L → Finset C) : 0 < prodTarget π x ↔ ∀ i, x i ∈ F i := by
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

theorem rungKernel_nonneg (i : Fin L) (s t : Finset C) : 0 ≤ rungKernel π w q rev i s t :=
  (h i).kernel_nonneg s t

/-- **S99c's assembly on configurations.** A kernel stationary for the product target, whose one
step from every admitted configuration reaches, with positive probability, one whose every rung
has at most one knot fewer than some rung of the first, converges with `r = |C| + 1`. -/
theorem converges_of_step {K : (Fin L → Finset C) → (Fin L → Finset C) → ℝ}
    (hK0 : ∀ x y, 0 ≤ K x y) (hK1 : Stochastic K) (hKs : Stationary (prodTarget π) K)
    (hstep : ∀ x, (∀ i, x i ∈ F i) → ∃ y, 0 < K x y ∧ ∀ i, ∃ j, (y i).card ≤ (x j).card - 1)
    (h0 : ∀ i, ∅ ∈ F i) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin L → Finset C), (∀ i, x i ∈ F i) →
      ∑ y, |(Matrix.of K ^ n) x y - prodTarget π y / ∑ u, prodTarget π u| ≤
        2 * (1 - δ) ^ (n / (Fintype.card C + 1)) := by
  have hP0 : ∀ x y, 0 ≤ Matrix.of K x y := hK0
  have hT0 := prodTarget_nonneg fun i => (h i).target_nonneg
  obtain ⟨δ, hδ, hconv⟩ := converges_of_reach hP0 hK1 hT0 hKs (b := fun _ => ∅)
    ((prodTarget_pos_iff h _).2 h0) (by omega) fun x hx =>
      reach_empty hP0 hT0 hKs (fun x hx => hstep x ((prodTarget_pos_iff h x).1 hx)) _ x hx
        fun i => (card_le_univ _).trans (Nat.le_succ _)
  exact ⟨δ, hδ, fun n x hx => hconv n x ((prodTarget_pos_iff h x).2 hx)⟩

variable (hstay : ∀ i, 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅)
include hstay

/-- **One scan down.** From an admitted configuration one scan reaches, with positive probability,
a configuration each of whose rungs carries the state of some rung with one knot dropped: the
product step drops a knot on every rung, and the exchanges permute the rungs. -/
theorem scan_step (pairs : List (Fin L × Fin L)) {x : Fin L → Finset C} (hx : ∀ i, x i ∈ F i) :
    ∃ y, 0 < prodScanKernel π (rungKernel π w q rev) pairs x y ∧
      ∀ i, ∃ j, (y i).card ≤ (x j).card - 1 := by
  have hK : 0 < prodKernel (rungKernel π w q rev) x (fun i => dropOne (x i)) :=
    (prodKernel_pos_iff (rungKernel_nonneg h) _ _).2 fun i => (h i).dropOne_pos (hstay i) (hx i)
  obtain ⟨y, hy, hyc⟩ :=
    prodScan_step (fun i => (h i).target_nonneg) (rungKernel_nonneg h) pairs hK
  refine ⟨y, hy, fun i => ?_⟩
  obtain ⟨j, hj⟩ := hyc i
  exact ⟨j, by simp only [hj, card_dropOne, le_refl]⟩

/-- **S99c, any list of exchanges.** Under `ReachHyp` on every rung, each over its own admitted
family, with involutive reverses, positive stays at `∅` and `∅` admitted on every rung, the scan on
the product kernel followed by the exchanges of the list converges to the normalized product target
from every admitted start, with `r = |C| + 1`. -/
theorem scan_converges (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∀ i, ∅ ∈ F i)
    (pairs : List (Fin L × Fin L)) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin L → Finset C), (∀ i, x i ∈ F i) →
      ∑ y, |(Matrix.of (prodScanKernel π (rungKernel π w q rev) pairs) ^ n) x y -
        prodTarget π y / ∑ u, prodTarget π u| ≤ 2 * (1 - δ) ^ (n / (Fintype.card C + 1)) :=
  converges_of_step h
    (prodScan_nonneg (fun i => (h i).target_nonneg) (rungKernel_nonneg h) pairs)
    (prodScan_stochastic π (fun _ x => moveKernel_row_sum x) pairs)
    (prodScan_stationary (fun i => (h i).target_nonneg) (fun i y => moveKernel_stationary (hrev i)
      (h i).target_nonneg (h i).w_nonneg (h i).q_nonneg y) pairs)
    (fun _ hx => scan_step h hstay pairs hx) h0

/-- **S99c, deterministic even-odd.** The even scan followed by the odd scan. -/
theorem evenOdd_converges (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∀ i, ∅ ∈ F i) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin L → Finset C), (∀ i, x i ∈ F i) →
      ∑ y, |(Matrix.of (comp (prodScanKernel π (rungKernel π w q rev) (adjPairs L 0))
          (prodScanKernel π (rungKernel π w q rev) (adjPairs L 1))) ^ n) x y -
        prodTarget π y / ∑ u, prodTarget π u| ≤ 2 * (1 - δ) ^ (n / (Fintype.card C + 1)) := by
  have hπ : ∀ i s, 0 ≤ π i s := fun i => (h i).target_nonneg
  have hk : ∀ i, Stationary (π i) (rungKernel π w q rev i) := fun i y =>
    moveKernel_stationary (hrev i) (h i).target_nonneg (h i).w_nonneg (h i).q_nonneg y
  have hsto : ∀ ps : List (Fin L × Fin L),
      Stochastic (prodScanKernel π (rungKernel π w q rev) ps) :=
    prodScan_stochastic π (fun _ x => moveKernel_row_sum x)
  have hnn := prodScan_nonneg hπ (rungKernel_nonneg h)
  refine converges_of_step h (comp_nonneg (hnn _) (hnn _)) ((hsto _).comp (hsto _))
    ((prodScan_stationary hπ hk _).comp (prodScan_stationary hπ hk _)) (fun x hx => ?_) h0
  obtain ⟨y₁, p₁, c₁⟩ := scan_step h hstay (adjPairs L 0) hx
  have hy₁ := (prodTarget_pos_iff h y₁).1 (Stationary.pos_of_pos (prodScan_stationary hπ hk _)
    (prodTarget_nonneg hπ) (hnn _) ((prodTarget_pos_iff h x).2 hx) p₁)
  obtain ⟨y₂, p₂, c₂⟩ := scan_step h hstay (adjPairs L 1) hy₁
  refine ⟨y₂, comp_pos (hnn _) (hnn _) p₁ p₂, fun i => ?_⟩
  obtain ⟨j, hj⟩ := c₂ i
  obtain ⟨j', hj'⟩ := c₁ j
  exact ⟨j', by omega⟩

/-- **S99c, stochastic even-odd.** A fair coin between the even and the odd scan. -/
theorem stochasticEvenOdd_converges (hrev : ∀ i, Function.Involutive (rev i))
    (h0 : ∀ i, ∅ ∈ F i) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin L → Finset C), (∀ i, x i ∈ F i) →
      ∑ y, |(Matrix.of (mix (univ : Finset Bool) (fun _ => 1 / 2) fun b =>
          prodScanKernel π (rungKernel π w q rev) (adjPairs L (if b then 1 else 0))) ^ n) x y -
        prodTarget π y / ∑ u, prodTarget π u| ≤ 2 * (1 - δ) ^ (n / (Fintype.card C + 1)) := by
  have hπ : ∀ i s, 0 ≤ π i s := fun i => (h i).target_nonneg
  have hk : ∀ i, Stationary (π i) (rungKernel π w q rev i) := fun i y =>
    moveKernel_stationary (hrev i) (h i).target_nonneg (h i).w_nonneg (h i).q_nonneg y
  have hnn := prodScan_nonneg hπ (rungKernel_nonneg h)
  set K := fun b : Bool =>
    prodScanKernel π (rungKernel π w q rev) (adjPairs L (if b then 1 else 0)) with hKdef
  have hmix0 : ∀ x y, 0 ≤ mix (univ : Finset Bool) (fun _ => 1 / 2) K x y := fun x y =>
    sum_nonneg fun b _ => mul_nonneg (by norm_num) (hnn _ x y)
  have hmix_ge : ∀ x y, 1 / 2 * K false x y ≤ mix (univ : Finset Bool) (fun _ => 1 / 2) K x y :=
    fun x y => single_le_sum (f := fun b => 1 / 2 * K b x y)
      (fun b _ => mul_nonneg (by norm_num) (hnn _ x y)) (mem_univ false)
  refine converges_of_step h hmix0
    (stochastic_mix _ _ _ (by simp) fun b _ => prodScan_stochastic π
      (fun _ x => moveKernel_row_sum x) _)
    (stationary_mix _ _ _ (by simp) fun b _ => prodScan_stationary hπ hk _) (fun x hx => ?_) h0
  obtain ⟨y, p, c⟩ := scan_step h hstay (adjPairs L 0) hx
  exact ⟨y, (mul_pos (by norm_num) p).trans_le (hmix_ge _ _), c⟩

end Families

section TwoRungs

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {F : Fin 2 → Set (Finset C)} {π : Fin 2 → Finset C → ℝ} {w : Fin 2 → J → Finset C → ℝ}
  {q : Fin 2 → J → Finset C → Finset C → ℝ} {rev : Fin 2 → J → J} {b d : Fin 2 → J}

/-- **The two-rung scan:** both rungs step at once, then they exchange. -/
noncomputable def twoScan (π : Fin 2 → Finset C → ℝ) (w : Fin 2 → J → Finset C → ℝ)
    (q : Fin 2 → J → Finset C → Finset C → ℝ) (rev : Fin 2 → J → J) :
    Matrix (Fin 2 → Finset C) (Fin 2 → Finset C) ℝ :=
  Matrix.of (prodScanKernel π (rungKernel π w q rev) [(0, 1)])

theorem twoScan_apply (x y : Fin 2 → Finset C) :
    twoScan π w q rev x y =
      comp (prodKernel (rungKernel π w q rev)) (exchangeKernel π 0 1) x y := by
  rw [twoScan, Matrix.of_apply, prodScan_single]

/-- **S99c, two rungs.** Both rungs step at once, then they exchange; each rung has its own admitted
family. -/
theorem twoScan_converges (h : ∀ i, ReachHyp (F i) (π i) (w i) (q i) (rev i) (b i) (d i))
    (hstay : ∀ i, 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅)
    (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∀ i, ∅ ∈ F i) :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin 2 → Finset C), (∀ i, x i ∈ F i) →
      ∑ y, |(twoScan π w q rev ^ n) x y - prodTarget π y / ∑ u, prodTarget π u| ≤
        2 * (1 - δ) ^ (n / (Fintype.card C + 1)) :=
  scan_converges h hstay hrev h0 [(0, 1)]

end TwoRungs

/-! ### The instances -/

/-- A rung whose only admitted state is `∅`. -/
noncomputable def emptyTarget (s : Finset (Fin 2)) : ℝ := if s = ∅ then 1 else 0

theorem emptyHyp :
    ReachHyp ({∅} : Set (Finset (Fin 2))) emptyTarget (fun _ _ => 0) (fun _ _ _ => 0)
      (fun j : Bool => !j) false true where
  down s hs t hts := by
    rw [Set.mem_singleton_iff] at hs ⊢
    exact subset_empty.1 (by rw [← hs]; exact hts)
  target_nonneg s := by unfold emptyTarget; split_ifs <;> norm_num
  target_pos s := by unfold emptyTarget; split_ifs with hs <;> simp [hs]
  w_nonneg _ _ := le_rfl
  q_nonneg _ _ _ := le_rfl
  w_sum _ := by simp
  q_sum _ _ := by simp
  rev_d := rfl
  rev_b := rfl
  death s hs hne := by
    rw [Set.mem_singleton_iff] at hs
    exact absurd hne (by rw [hs]; exact not_nonempty_empty)
  birth s _ z _ hzF := by
    rw [Set.mem_singleton_iff] at hzF
    exact absurd hzF (insert_ne_empty z s)

theorem empty_stay :
    0 < kernelMatrix emptyTarget (fun _ _ => (0 : ℝ)) (fun _ _ _ => 0) (fun j : Bool => !j)
      ∅ ∅ := by
  change 0 < moveKernel emptyTarget (fun _ _ => (0 : ℝ)) (fun _ _ _ => 0) (fun j : Bool => !j) ∅ ∅
  rw [moveKernel, if_pos rfl]
  simp [offKernel]

/-- **S99c's instance, two rungs.** Both rungs S97's two-point chain. -/
theorem twoRung_converges :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin 2 → Finset (Fin 2)), (∀ i, x i ∈ twoFamily) →
      ∑ y, |(twoScan (fun _ => twoTarget) (fun _ => twoSelect) (fun _ => twoPropose)
          (fun _ j => !j) ^ n) x y -
        prodTarget (fun _ : Fin 2 => twoTarget) y /
          ∑ u : Fin 2 → Finset (Fin 2), prodTarget (fun _ : Fin 2 => twoTarget) u| ≤
        2 * (1 - δ) ^ (n / (Fintype.card (Fin 2) + 1)) :=
  twoScan_converges (F := fun _ => twoFamily) (b := fun _ => false) (d := fun _ => true)
    (fun _ => twoHyp) (fun _ => twoPoint_stay) (fun _ j => Bool.not_not j)
    (fun _ => by simp only [twoFamily, Set.mem_setOf_eq]; decide)

/-- The two rungs of `mixedFamily_converges`: the two-point chain, and a rung admitting `∅` only. -/
def mixedFamily : Fin 2 → Set (Finset (Fin 2)) := ![twoFamily, {∅}]

noncomputable def mixedTarget : Fin 2 → Finset (Fin 2) → ℝ := ![twoTarget, emptyTarget]

noncomputable def mixedSelect : Fin 2 → Bool → Finset (Fin 2) → ℝ := ![twoSelect, fun _ _ => 0]

noncomputable def mixedPropose : Fin 2 → Bool → Finset (Fin 2) → Finset (Fin 2) → ℝ :=
  ![twoPropose, fun _ _ _ => 0]

/-- **S99c's instance, families that differ.** Rung `0` is the two-point chain and rung `1` admits
`∅` only, so the exchange out of `(s, ∅)` with `s ≠ ∅` is rejected with certainty; the scan
converges all the same. -/
theorem mixedFamily_converges :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin 2 → Finset (Fin 2)), (∀ i, x i ∈ mixedFamily i) →
      ∑ y, |(twoScan mixedTarget mixedSelect mixedPropose (fun _ j => !j) ^ n) x y -
        prodTarget mixedTarget y / ∑ u, prodTarget mixedTarget u| ≤
        2 * (1 - δ) ^ (n / (Fintype.card (Fin 2) + 1)) :=
  twoScan_converges (b := fun _ => false) (d := fun _ => true)
    (fun i => by fin_cases i; exacts [twoHyp, emptyHyp])
    (fun i => by fin_cases i; exacts [twoPoint_stay, empty_stay]) (fun _ j => Bool.not_not j)
    (fun i => by
      fin_cases i
      · simp only [mixedFamily, twoFamily, Fin.zero_eta, Matrix.cons_val_zero, Set.mem_setOf_eq]
        decide
      · simp [mixedFamily])

/-- **S99c's instance, three rungs.** All three S97's two-point chain under the deterministic
even-odd pair, the engine's default schedule. -/
theorem threeRung_evenOdd_converges :
    ∃ δ > 0, ∀ (n : ℕ) (x : Fin 3 → Finset (Fin 2)), (∀ i, x i ∈ twoFamily) →
      ∑ y, |(Matrix.of (comp
          (prodScanKernel (fun _ => twoTarget) (rungKernel (fun _ => twoTarget)
            (fun _ => twoSelect) (fun _ => twoPropose) (fun _ j => !j)) (adjPairs 3 0))
          (prodScanKernel (fun _ => twoTarget) (rungKernel (fun _ => twoTarget)
            (fun _ => twoSelect) (fun _ => twoPropose) (fun _ j => !j)) (adjPairs 3 1))) ^ n) x y -
        prodTarget (fun _ : Fin 3 => twoTarget) y /
          ∑ u : Fin 3 → Finset (Fin 2), prodTarget (fun _ : Fin 3 => twoTarget) u| ≤
        2 * (1 - δ) ^ (n / (Fintype.card (Fin 2) + 1)) :=
  evenOdd_converges (F := fun _ => twoFamily) (b := fun _ => false) (d := fun _ => true)
    (fun _ => twoHyp) (fun _ => twoPoint_stay) (fun _ j => Bool.not_not j)
    (fun _ => by simp only [twoFamily, Set.mem_setOf_eq]; decide)

end ReversibleJump
