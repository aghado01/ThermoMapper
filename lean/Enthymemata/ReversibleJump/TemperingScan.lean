import Enthymemata.ReversibleJump.MovePairs

/-!
# A scan with exchanges is stationary for the product target (S98)

Statement S98 of `issues/lean/scan-convergence-and-landscape-statements-brief.md`. Kernels on a
finite type are functions `K : X → X → ℝ`; `Stationary Π K` is `Σₓ Π(x)·K(x, y) = Π(y)`,
`Reversible Π K` is `Π(x)·K(x, y) = Π(y)·K(y, x)`.

* `exchangeKernel`, `exchange_reversible`, `exchange_accept` (S98a): the exchange of rungs `i` and
  `j` is S62's kernel with one move that is its own reverse, so reversible for the product target
  `Π(x) = ∏ᵢ πᵢ(xᵢ)`; where `Π(x) > 0` its acceptance is `min(1, πᵢ(xⱼ)πⱼ(xᵢ)/(πᵢ(xᵢ)πⱼ(xⱼ)))`.
* `liftRung`, `liftRung_stationary`, `liftRung_reversible` (S98b): a step on rung `i` alone.
* `Stationary.comp`, `stationary_compList`, `stationary_mix` (S98c): compositions and mixtures with
  weights summing to one; `comp_not_reversible`: two reversible kernels whose composition is not.
* `scanKernel`, `scan_stationary`, `evenOdd_stationary`, `stochasticEvenOdd_stationary`,
  `sequential_stationary` (S98d): every rung steps, then any list of exchanges.
-/

open Finset

namespace ReversibleJump

/-! ### Kernels -/

section Kernels

variable {X : Type*} [Fintype X]

/-- `K` is stationary for the weights `P`. -/
def Stationary (P : X → ℝ) (K : X → X → ℝ) : Prop := ∀ y, ∑ x, P x * K x y = P y

/-- `K` is reversible for the weights `P`. -/
def Reversible (P : X → ℝ) (K : X → X → ℝ) : Prop := ∀ x y, P x * K x y = P y * K y x

/-- Every row of `K` sums to one. -/
def Stochastic (K : X → X → ℝ) : Prop := ∀ x, ∑ y, K x y = 1

theorem Reversible.stationary {P : X → ℝ} {K : X → X → ℝ} (hr : Reversible P K)
    (hs : Stochastic K) : Stationary P K := fun y => by
  rw [sum_congr rfl fun x _ => hr x y, ← mul_sum, hs y, mul_one]

/-- First `K₁`, then `K₂`. -/
def comp (K₁ K₂ : X → X → ℝ) : X → X → ℝ := fun x z => ∑ y, K₁ x y * K₂ y z

/-- **S98c, composition.** -/
theorem Stationary.comp {P : X → ℝ} {K₁ K₂ : X → X → ℝ} (h₁ : Stationary P K₁)
    (h₂ : Stationary P K₂) : Stationary P (comp K₁ K₂) := fun z => by
  unfold ReversibleJump.comp
  calc ∑ x, P x * ∑ y, K₁ x y * K₂ y z = ∑ y, (∑ x, P x * K₁ x y) * K₂ y z := by
        simp_rw [mul_sum, sum_mul]
        rw [sum_comm]
        exact sum_congr rfl fun y _ => sum_congr rfl fun x _ => by ring
    _ = ∑ y, P y * K₂ y z := sum_congr rfl fun y _ => by rw [h₁ y]
    _ = P z := h₂ z

theorem Stochastic.comp {K₁ K₂ : X → X → ℝ} (h₁ : Stochastic K₁) (h₂ : Stochastic K₂) :
    Stochastic (comp K₁ K₂) := fun x => by
  unfold ReversibleJump.comp
  calc ∑ z, ∑ y, K₁ x y * K₂ y z = ∑ y, K₁ x y * ∑ z, K₂ y z := by
        rw [sum_comm]; exact sum_congr rfl fun y _ => (mul_sum _ _ _).symm
    _ = ∑ y, K₁ x y := sum_congr rfl fun y _ => by rw [h₂ y, mul_one]
    _ = 1 := h₁ x

variable [DecidableEq X]

/-- The identity kernel. -/
def idK : X → X → ℝ := fun x y => if x = y then 1 else 0

theorem stationary_idK (P : X → ℝ) : Stationary P idK := fun y => by simp [idK]

theorem stochastic_idK : Stochastic (idK : X → X → ℝ) := fun x => by simp [idK]

/-- A list of kernels applied in order. -/
def compList : List (X → X → ℝ) → X → X → ℝ
  | [] => idK
  | K :: Ks => comp K (compList Ks)

theorem stationary_compList {P : X → ℝ} (Ks : List (X → X → ℝ))
    (h : ∀ K ∈ Ks, Stationary P K) : Stationary P (compList Ks) := by
  induction Ks with
  | nil => exact stationary_idK P
  | cons K Ks ih =>
    exact (h K List.mem_cons_self).comp (ih fun K' hK' => h K' (List.mem_cons_of_mem _ hK'))

theorem stochastic_compList (Ks : List (X → X → ℝ)) (h : ∀ K ∈ Ks, Stochastic K) :
    Stochastic (compList Ks) := by
  induction Ks with
  | nil => exact stochastic_idK
  | cons K Ks ih =>
    exact (h K List.mem_cons_self).comp (ih fun K' hK' => h K' (List.mem_cons_of_mem _ hK'))

/-- A mixture of kernels with weights `β`. -/
def mix {ι : Type*} (s : Finset ι) (β : ι → ℝ) (K : ι → X → X → ℝ) : X → X → ℝ :=
  fun x y => ∑ m ∈ s, β m * K m x y

omit [DecidableEq X] in
/-- **S98c, mixture.** A mixture of stationary kernels with weights summing to one. -/
theorem stationary_mix {P : X → ℝ} {ι : Type*} (s : Finset ι) (β : ι → ℝ) (K : ι → X → X → ℝ)
    (hβ : ∑ m ∈ s, β m = 1) (hK : ∀ m ∈ s, Stationary P (K m)) : Stationary P (mix s β K) :=
  fun y => by
    unfold mix
    calc ∑ x, P x * ∑ m ∈ s, β m * K m x y = ∑ m ∈ s, β m * ∑ x, P x * K m x y := by
          simp_rw [mul_sum]
          rw [sum_comm]
          exact sum_congr rfl fun m _ => sum_congr rfl fun x _ => by ring
      _ = ∑ m ∈ s, β m * P y := sum_congr rfl fun m hm => by rw [hK m hm y]
      _ = P y := by rw [← sum_mul, hβ, one_mul]

end Kernels

/-! ### S98c's witness: two reversible kernels whose composition is not -/

/-- The kernel of a permutation `σ` of `Fin 3`. -/
def permK (σ : Equiv.Perm (Fin 3)) : Fin 3 → Fin 3 → ℝ := fun x y => if y = σ x then 1 else 0

/-- **S98c's witness.** For the uniform weights on `Fin 3`, the transpositions `(0 1)` and `(1 2)`
give reversible kernels, while their composition, a 3-cycle, is not reversible. -/
theorem comp_not_reversible :
    Reversible (fun _ => (1 : ℝ)) (permK (Equiv.swap 0 1)) ∧
      Reversible (fun _ => (1 : ℝ)) (permK (Equiv.swap 1 2)) ∧
      ¬ Reversible (fun _ => (1 : ℝ)) (comp (permK (Equiv.swap 0 1)) (permK (Equiv.swap 1 2))) := by
  refine ⟨fun x y => ?_, fun x y => ?_, fun h => ?_⟩
  · simp only [permK, one_mul]
    congr 1
    exact propext ⟨fun h => by rw [h, Equiv.swap_apply_self], fun h => by
      rw [h, Equiv.swap_apply_self]⟩
  · simp only [permK, one_mul]
    congr 1
    exact propext ⟨fun h => by rw [h, Equiv.swap_apply_self], fun h => by
      rw [h, Equiv.swap_apply_self]⟩
  · have := h 0 2
    simp [comp, permK, Fin.sum_univ_three, Equiv.swap_apply_of_ne_of_ne] at this

/-! ### The product target and the exchange -/

section Product

variable {L : ℕ} {S : Type*} [Fintype S] [DecidableEq S]

/-- The product target `Π(x) = ∏ᵢ πᵢ(xᵢ)` on the configurations of all rungs. -/
def prodTarget (π : Fin L → S → ℝ) (x : Fin L → S) : ℝ := ∏ i, π i (x i)

omit [Fintype S] [DecidableEq S] in
theorem prodTarget_nonneg {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) (x : Fin L → S) :
    0 ≤ prodTarget π x :=
  prod_nonneg fun i _ => hπ i (x i)

/-- The configuration with the states of rungs `i` and `j` exchanged. -/
def swapConfig (i j : Fin L) (x : Fin L → S) : Fin L → S := x ∘ Equiv.swap i j

omit [Fintype S] [DecidableEq S] in
theorem swapConfig_swapConfig (i j : Fin L) (x : Fin L → S) :
    swapConfig i j (swapConfig i j x) = x := by
  funext k; simp [swapConfig]

/-- The exchange's one proposal: the swapped configuration, with probability one. -/
def exchangeProposal (i j : Fin L) (_ : Unit) (x y : Fin L → S) : ℝ :=
  if y = swapConfig i j x then 1 else 0

/-- **S98a, the exchange of rungs `i` and `j`.** S62's kernel with one move, its own reverse, that
proposes the swapped configuration with probability one. -/
noncomputable def exchangeKernel (π : Fin L → S → ℝ) (i j : Fin L) :
    (Fin L → S) → (Fin L → S) → ℝ :=
  moveKernel (prodTarget π) (fun _ _ => 1) (exchangeProposal i j) id

/-- **S98a.** The exchange is reversible for the product target. -/
theorem exchange_reversible {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) (i j : Fin L) :
    Reversible (prodTarget π) (exchangeKernel π i j) := fun x y =>
  moveKernel_detailed_balance (fun _ => rfl : Function.Involutive (id : Unit → Unit))
    (prodTarget_nonneg hπ)
    (fun _ _ => zero_le_one) (fun _ _ _ => by unfold exchangeProposal; split_ifs <;> norm_num) x y

theorem exchange_stochastic (π : Fin L → S → ℝ) (i j : Fin L) :
    Stochastic (exchangeKernel π i j) := fun x => moveKernel_row_sum x

theorem exchange_stationary {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) (i j : Fin L) :
    Stationary (prodTarget π) (exchangeKernel π i j) :=
  (exchange_reversible hπ i j).stationary (exchange_stochastic π i j)

/-- Splitting the product at two rungs. -/
theorem prod_split (f : Fin L → ℝ) {i j : Fin L} (hij : i ≠ j) :
    ∏ k, f k = f i * f j * ∏ k ∈ (univ.erase i).erase j, f k := by
  rw [← mul_prod_erase univ f (mem_univ i),
    ← mul_prod_erase (univ.erase i) f (mem_erase.2 ⟨Ne.symm hij, mem_univ j⟩), mul_assoc]

omit [Fintype S] in
/-- **S98a, the acceptance.** Where `Π(x) > 0`, the exchange of rungs `i ≠ j` is accepted with
probability `min(1, πᵢ(xⱼ)·πⱼ(xᵢ)/(πᵢ(xᵢ)·πⱼ(xⱼ)))`, Aldous and Fill's. -/
theorem exchange_accept (π : Fin L → S → ℝ) {i j : Fin L} (hij : i ≠ j) {x : Fin L → S}
    (hx : 0 < prodTarget π x) :
    acceptProb (prodTarget π) (fun _ _ => 1) (exchangeProposal i j) id () x (swapConfig i j x) =
      min 1 (π i (x j) * π j (x i) / (π i (x i) * π j (x j))) := by
  unfold acceptProb exchangeProposal
  rw [if_pos (swapConfig_swapConfig i j x).symm, if_pos rfl]
  simp only [mul_one]
  congr 1
  have hxs : prodTarget π (swapConfig i j x) =
      π i (x j) * π j (x i) * ∏ k ∈ (univ.erase i).erase j, π k (x k) := by
    unfold prodTarget
    rw [prod_split (fun k => π k (swapConfig i j x k)) hij]
    simp only [swapConfig, Function.comp, Equiv.swap_apply_left, Equiv.swap_apply_right]
    congr 1
    refine prod_congr rfl fun k hk => ?_
    obtain ⟨hkj, hk'⟩ := mem_erase.1 hk
    rw [Equiv.swap_apply_of_ne_of_ne (ne_of_mem_erase hk') hkj]
  have hx' : prodTarget π x = π i (x i) * π j (x j) * ∏ k ∈ (univ.erase i).erase j, π k (x k) :=
    prod_split (fun k => π k (x k)) hij
  rw [hx', hxs]
  have hR : ∏ k ∈ (univ.erase i).erase j, π k (x k) ≠ 0 := by
    intro h0; rw [hx', h0, mul_zero] at hx; exact lt_irrefl _ hx
  rw [mul_div_mul_right _ _ hR]

/-! ### S98b, a rung's step -/

/-- The step `k` on rung `i` alone: the other rungs stay. -/
noncomputable def liftRung (i : Fin L) (k : S → S → ℝ) (x y : Fin L → S) : ℝ :=
  if y = Function.update x i (y i) then k (x i) (y i) else 0

/-- Summing over the configurations that agree with `y` off rung `i`. -/
theorem sum_agree (y : Fin L → S) (i : Fin L) (g : (Fin L → S) → ℝ) :
    ∑ x, (if y = Function.update x i (y i) then g x else 0) =
      ∑ s, g (Function.update y i s) := by
  have key : ∑ x ∈ (univ : Finset S).image (fun s => Function.update y i s),
      (if y = Function.update x i (y i) then g x else 0) =
      ∑ s, (if y = Function.update (Function.update y i s) i (y i) then
        g (Function.update y i s) else 0) :=
    sum_image fun a _ b _ h => by simpa using congrFun h i
  rw [← sum_subset (subset_univ _) (fun x _ hx => ?_), key]
  · exact sum_congr rfl fun s _ => by rw [if_pos (by simp)]
  · rw [if_neg]
    intro h
    refine hx (mem_image.2 ⟨x i, mem_univ _, ?_⟩)
    funext l
    by_cases hl : l = i
    · subst hl; simp
    · rw [Function.update_of_ne hl, h, Function.update_of_ne hl]

/-- Summing over the configurations that agree with `x` off rung `i`. -/
theorem sum_agree' (x : Fin L → S) (i : Fin L) (g : (Fin L → S) → ℝ) :
    ∑ y, (if y = Function.update x i (y i) then g y else 0) = ∑ s, g (Function.update x i s) := by
  have key : ∑ y ∈ (univ : Finset S).image (fun s => Function.update x i s),
      (if y = Function.update x i (y i) then g y else 0) =
      ∑ s, (if Function.update x i s = Function.update x i (Function.update x i s i) then
        g (Function.update x i s) else 0) :=
    sum_image fun a _ b _ h => by simpa using congrFun h i
  rw [← sum_subset (subset_univ _) (fun y _ hy => ?_), key]
  · exact sum_congr rfl fun s _ => by rw [if_pos (by simp)]
  · rw [if_neg]
    intro h
    exact hy (mem_image.2 ⟨y i, mem_univ _, h.symm⟩)

omit [Fintype S] [DecidableEq S] in
theorem prodTarget_update (π : Fin L → S → ℝ) (y : Fin L → S) (i : Fin L) (s : S) :
    prodTarget π (Function.update y i s) = π i s * ∏ l ∈ univ.erase i, π l (y l) := by
  unfold prodTarget
  rw [← mul_prod_erase univ _ (mem_univ i), Function.update_self]
  congr 1
  exact prod_congr rfl fun l hl => by rw [Function.update_of_ne (ne_of_mem_erase hl)]

/-- **S98b.** A step stationary for `πᵢ`, acting on rung `i` alone, is stationary for `Π`. -/
theorem liftRung_stationary {π : Fin L → S → ℝ} (i : Fin L) {k : S → S → ℝ}
    (hk : Stationary (π i) k) : Stationary (prodTarget π) (liftRung i k) := fun y => by
  unfold liftRung
  simp_rw [mul_ite, mul_zero]
  rw [sum_agree y i (fun x => prodTarget π x * k (x i) (y i))]
  simp only [Function.update_self, prodTarget_update]
  calc ∑ s, π i s * (∏ l ∈ univ.erase i, π l (y l)) * k s (y i)
      = (∑ s, π i s * k s (y i)) * ∏ l ∈ univ.erase i, π l (y l) := by
        rw [sum_mul]; exact sum_congr rfl fun s _ => by ring
    _ = prodTarget π y := by
        rw [hk (y i)]
        conv_rhs => rw [← Function.update_eq_self i y, prodTarget_update]

theorem liftRung_stochastic (i : Fin L) {k : S → S → ℝ} (hk : Stochastic k) :
    Stochastic (liftRung i k : (Fin L → S) → (Fin L → S) → ℝ) := fun x => by
  unfold liftRung
  rw [sum_agree' x i (fun y => k (x i) (y i))]
  simp only [Function.update_self]
  exact hk (x i)

omit [Fintype S] in
/-- **S98b.** And reversible if the step was. -/
theorem liftRung_reversible {π : Fin L → S → ℝ} (i : Fin L) {k : S → S → ℝ}
    (hk : Reversible (π i) k) : Reversible (prodTarget π) (liftRung i k) := fun x y => by
  unfold liftRung
  by_cases h : y = Function.update x i (y i)
  · have hyl : ∀ l, l ≠ i → y l = x l := fun l hl => by
      conv_lhs => rw [h]
      exact Function.update_of_ne hl _ _
    have h' : x = Function.update y i (x i) := by
      funext l
      by_cases hl : l = i
      · subst hl; simp
      · rw [Function.update_of_ne hl, hyl l hl]
    rw [if_pos h, if_pos h']
    have hx : prodTarget π x = π i (x i) * ∏ l ∈ univ.erase i, π l (y l) := by
      conv_lhs => rw [h']
      exact prodTarget_update π y i (x i)
    have hy : prodTarget π y = π i (y i) * ∏ l ∈ univ.erase i, π l (x l) := by
      conv_lhs => rw [h]
      exact prodTarget_update π x i (y i)
    have hR : ∏ l ∈ univ.erase i, π l (y l) = ∏ l ∈ univ.erase i, π l (x l) :=
      prod_congr rfl fun l hl => by rw [hyl l (ne_of_mem_erase hl)]
    rw [hx, hy, hR]
    linear_combination (∏ l ∈ univ.erase i, π l (x l)) * hk (x i) (y i)
  · have h' : ¬ x = Function.update y i (x i) := fun h' => h (by
      funext l
      by_cases hl : l = i
      · subst hl; simp
      · rw [Function.update_of_ne hl, h', Function.update_of_ne hl])
    rw [if_neg h, if_neg h', mul_zero, mul_zero]

/-! ### S98d, the scan -/

/-- **S98d, the scan.** Every rung steps, in index order, then the exchanges of the list, in
order. -/
noncomputable def scanKernel (π : Fin L → S → ℝ) (k : Fin L → S → S → ℝ)
    (pairs : List (Fin L × Fin L)) : (Fin L → S) → (Fin L → S) → ℝ :=
  comp (compList ((List.finRange L).map fun i => liftRung i (k i)))
    (compList (pairs.map fun p => exchangeKernel π p.1 p.2))

/-- **S98d.** With each rung's step stationary for its target, the scan with any list of exchanges
is stationary for the product target. -/
theorem scan_stationary {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s) {k : Fin L → S → S → ℝ}
    (hk : ∀ i, Stationary (π i) (k i)) (pairs : List (Fin L × Fin L)) :
    Stationary (prodTarget π) (scanKernel π k pairs) := by
  refine (stationary_compList _ fun K hK => ?_).comp (stationary_compList _ fun K hK => ?_)
  · obtain ⟨i, -, rfl⟩ := List.mem_map.1 hK
    exact liftRung_stationary i (hk i)
  · obtain ⟨p, -, rfl⟩ := List.mem_map.1 hK
    exact exchange_stationary hπ p.1 p.2

/-- The adjacent pairs `(k, k + 1)` with `k` of the given parity. -/
def adjPairs (L parity : ℕ) : List (Fin L × Fin L) :=
  (List.finRange L).filterMap fun k =>
    if h : k.val + 1 < L ∧ k.val % 2 = parity % 2 then some (k, ⟨k.val + 1, h.1⟩) else none

/-- All adjacent pairs, in order. -/
def seqPairs (L : ℕ) : List (Fin L × Fin L) :=
  (List.finRange L).filterMap fun k =>
    if h : k.val + 1 < L then some (k, ⟨k.val + 1, h⟩) else none

/-- **S98d, deterministic even-odd.** The even scan followed by the odd scan. -/
theorem evenOdd_stationary {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s)
    {k : Fin L → S → S → ℝ} (hk : ∀ i, Stationary (π i) (k i)) :
    Stationary (prodTarget π)
      (comp (scanKernel π k (adjPairs L 0)) (scanKernel π k (adjPairs L 1))) :=
  (scan_stationary hπ hk _).comp (scan_stationary hπ hk _)

/-- **S98d, stochastic even-odd.** A fair coin between the even and the odd scan. -/
theorem stochasticEvenOdd_stationary {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s)
    {k : Fin L → S → S → ℝ} (hk : ∀ i, Stationary (π i) (k i)) :
    Stationary (prodTarget π) (mix (univ : Finset Bool) (fun _ => 1 / 2)
      fun b => scanKernel π k (adjPairs L (if b then 1 else 0))) :=
  stationary_mix _ _ _ (by simp) fun _ _ => scan_stationary hπ hk _

/-- **S98d, sequential.** All adjacent exchanges in order. -/
theorem sequential_stationary {π : Fin L → S → ℝ} (hπ : ∀ i s, 0 ≤ π i s)
    {k : Fin L → S → S → ℝ} (hk : ∀ i, Stationary (π i) (k i)) :
    Stationary (prodTarget π) (scanKernel π k (seqPairs L)) :=
  scan_stationary hπ hk _

end Product

/-! ### The instance -/

/-- **S98's instance.** Two rungs on `Bool` with targets `(1, 2)` and `(2, 1)` and steps that stay:
the scan with the exchange is stationary for the product, and from `(false, true)` the exchange is
accepted with probability `min(1, 2·2/(1·1)) = 1`. -/
theorem scan_instance :
    Stationary (prodTarget ![![1, 2], ![2, 1]] : (Fin 2 → Fin 2) → ℝ)
        (scanKernel ![![1, 2], ![2, 1]] (fun _ => idK) [(0, 1)]) ∧
      acceptProb (prodTarget ![![(1 : ℝ), 2], ![2, 1]]) (fun _ _ => 1) (exchangeProposal 0 1) id ()
        ![0, 1] (swapConfig 0 1 ![0, 1]) = 1 := by
  refine ⟨scan_stationary (fun i s => by fin_cases i <;> fin_cases s <;> norm_num)
    (fun _ => stationary_idK _) _, ?_⟩
  rw [exchange_accept _ (by decide) (by simp [prodTarget, Fin.prod_univ_two])]
  simp
  norm_num

end ReversibleJump
