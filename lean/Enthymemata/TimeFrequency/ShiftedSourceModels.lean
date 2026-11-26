import Enthymemata.TimeFrequency.SharedKernelViews

/-! # Sparse sources shifted against each other: product models, and the hull of a budget

Two sources mixed into one channel are seen through shifts of one source against the other, the
views `(s₁, s₂) ↦ s₁ + T s₂`. For any product `X₁ × X₂` of sets every view has the image
`X₁ + X₂`, so identification forces `X₁ = X₂ = X₁ + X₂`, an injective view forces the sources to
meet in `0` at most, and both force the zero model. Under time shifts on a time-frequency grid
the common kernel is the stationary antidiagonal, so no nonempty model of pairs is identified with
an injective view. For sources occupying at most `k₁` and `k₂` cells the hull is the set of pairs
whose views all occupy at most `k = k₁ + k₂` cells; it contains every pair of total budget `k`, and
for `n > 4k²` time steps it is exactly those pairs plus the stationary antidiagonal. -/

open Set Module

open scoped Pointwise

namespace TimeFrequency.ShiftedSourceModels

open UnpairedModels UnpairedLinearViews SharedKernelViews

/-! ### Part 1: product models of sets -/

section Products

variable {K : Type*} [Ring K] {W : Type*} [AddCommGroup W] [Module K W] {J : Type*}
  (T : J → W →ₗ[K] W) {X₁ X₂ : Set W}

/-- **Every view maps a product onto the sum**, when `T j` maps `X₂` onto `X₂`. -/
theorem image_prod (j : J) (h₂ : T j '' X₂ = X₂) :
    shiftedSum (T j) '' (X₁ ×ˢ X₂) = X₁ + X₂ := by
  ext z
  constructor
  · rintro ⟨⟨a, b⟩, ⟨ha, hb⟩, rfl⟩
    rw [shiftedSum_apply]
    exact Set.add_mem_add ha (by rw [← h₂]; exact Set.mem_image_of_mem _ hb)
  · intro hz
    obtain ⟨a, ha, b, hb, rfl⟩ := Set.mem_add.1 hz
    rw [← h₂] at hb
    obtain ⟨b', hb', rfl⟩ := hb
    exact ⟨(a, b'), ⟨ha, hb'⟩, rfl⟩

/-- **The hull of a product** is the set of `p` with `p.1 + T j p.2 ∈ X₁ + X₂` for every `j`. -/
theorem mem_hull_prod (h₂ : ∀ j, T j '' X₂ = X₂) (p : W × W) :
    p ∈ hull (views fun j => shiftedSum (T j)) (X₁ ×ˢ X₂) ↔ ∀ j, p.1 + T j p.2 ∈ X₁ + X₂ := by
  simp only [hull, Set.mem_setOf_eq]
  refine forall_congr' fun j => ?_
  change shiftedSum (T j) p ∈ shiftedSum (T j) '' (X₁ ×ˢ X₂) ↔ _
  rw [image_prod T j (h₂ j), shiftedSum_apply]

/-- Two product models with one sum have one hull. -/
theorem hull_eq_of_sum_eq {X₁' X₂' : Set W} (h₂ : ∀ j, T j '' X₂ = X₂)
    (h₂' : ∀ j, T j '' X₂' = X₂') (hs : X₁ + X₂ = X₁' + X₂') :
    hull (views fun j => shiftedSum (T j)) (X₁ ×ˢ X₂) =
      hull (views fun j => shiftedSum (T j)) (X₁' ×ˢ X₂') := by
  ext p
  rw [mem_hull_prod T h₂, mem_hull_prod T h₂', hs]

theorem sum_zero_subset_hull (h₂ : ∀ j, T j '' X₂ = X₂) :
    (X₁ + X₂) ×ˢ {0} ⊆ hull (views fun j => shiftedSum (T j)) (X₁ ×ˢ X₂) := by
  rintro p ⟨hp1, hp2⟩
  rw [mem_hull_prod T h₂]
  intro j
  rw [Set.mem_singleton_iff.1 hp2, map_zero, add_zero]
  exact hp1

theorem zero_sum_subset_hull (h₁ : ∀ j, T j '' X₁ ⊆ X₁) (h₂ : ∀ j, T j '' X₂ = X₂) :
    {0} ×ˢ (X₁ + X₂) ⊆ hull (views fun j => shiftedSum (T j)) (X₁ ×ˢ X₂) := by
  rintro p ⟨hp1, hp2⟩
  rw [mem_hull_prod T h₂]
  intro j
  rw [Set.mem_singleton_iff.1 hp1, zero_add]
  obtain ⟨a, ha, b, hb, hab⟩ := Set.mem_add.1 hp2
  rw [← hab, map_add]
  exact Set.add_mem_add (h₁ j (Set.mem_image_of_mem _ ha))
    (by rw [← h₂ j]; exact Set.mem_image_of_mem _ hb)

/-- **An identified product has one factor closed under sums:** `X₁ = X₂`, `0 ∈ X₁` and
`X₁ + X₁ = X₁`. -/
theorem identified_prod (h₁ : ∀ j, T j '' X₁ ⊆ X₁) (h₂ : ∀ j, T j '' X₂ = X₂)
    (hX₁ : X₁.Nonempty) (hX₂ : X₂.Nonempty)
    (hid : hull (views fun j => shiftedSum (T j)) (X₁ ×ˢ X₂) = X₁ ×ˢ X₂) :
    X₁ = X₂ ∧ (0 : W) ∈ X₁ ∧ X₁ + X₁ = X₁ := by
  have hA : (X₁ + X₂) ×ˢ {0} ⊆ X₁ ×ˢ X₂ := by
    rw [← hid]
    exact sum_zero_subset_hull T h₂
  have hB : {0} ×ˢ (X₁ + X₂) ⊆ X₁ ×ˢ X₂ := by
    rw [← hid]
    exact zero_sum_subset_hull T h₁ h₂
  obtain ⟨a, ha⟩ := hX₁
  obtain ⟨b, hb⟩ := hX₂
  have hab : a + b ∈ X₁ + X₂ := Set.add_mem_add ha hb
  have h0₂ : (0 : W) ∈ X₂ := (hA (a := (a + b, 0)) ⟨hab, rfl⟩).2
  have h0₁ : (0 : W) ∈ X₁ := (hB (a := (0, a + b)) ⟨rfl, hab⟩).1
  have hs1 : X₁ + X₂ ⊆ X₁ := fun z hz => (hA (a := (z, 0)) ⟨hz, rfl⟩).1
  have hs2 : X₁ + X₂ ⊆ X₂ := fun z hz => (hB (a := (0, z)) ⟨rfl, hz⟩).2
  have h12 : X₁ ⊆ X₂ := fun x hx => hs2 (by simpa using Set.add_mem_add hx h0₂)
  have h21 : X₂ ⊆ X₁ := fun x hx => hs1 (by simpa using Set.add_mem_add h0₁ hx)
  refine ⟨Set.Subset.antisymm h12 h21, h0₁, Set.Subset.antisymm ?_ ?_⟩
  · intro z hz
    obtain ⟨x, hx, y, hy, rfl⟩ := Set.mem_add.1 hz
    exact hs1 (Set.add_mem_add hx (h12 hy))
  · intro x hx
    simpa using Set.add_mem_add hx h0₁

/-- **An identified model closed under scalars is a subspace.** -/
theorem identified_submodule (h₁ : ∀ j, T j '' X₁ ⊆ X₁) (h₂ : ∀ j, T j '' X₂ = X₂)
    (hX₁ : X₁.Nonempty) (hX₂ : X₂.Nonempty)
    (hid : hull (views fun j => shiftedSum (T j)) (X₁ ×ˢ X₂) = X₁ ×ˢ X₂)
    (hsmul : ∀ (c : K) (x : W), x ∈ X₁ → c • x ∈ X₁) :
    ∃ P : Submodule K W, (P : Set W) = X₁ ∧ X₁ = X₂ := by
  obtain ⟨he, h0, hadd⟩ := identified_prod T h₁ h₂ hX₁ hX₂ hid
  exact ⟨{ carrier := X₁
           add_mem' := fun ha hb => hadd ▸ Set.add_mem_add ha hb
           zero_mem' := h0
           smul_mem' := fun c x hx => hsmul c x hx }, rfl, he⟩

/-- **An injective view makes the sources meet in `0` at most.** -/
theorem inter_zero_of_injective (h0₁ : (0 : W) ∈ X₁) (h0₂ : (0 : W) ∈ X₂) {j : J}
    (h₂ : T j '' X₂ = X₂) (hinj : Set.InjOn (shiftedSum (T j)) (X₁ ×ˢ X₂)) :
    ∀ x ∈ X₁ ∩ X₂, x = 0 := by
  rintro x ⟨hx1, hx2⟩
  rw [← h₂] at hx2
  obtain ⟨y, hy, rfl⟩ := hx2
  have h := hinj (x₁ := (T j y, 0)) ⟨hx1, h0₂⟩ (x₂ := (0, y)) ⟨h0₁, hy⟩
    (by rw [shiftedSum_apply, shiftedSum_apply, map_zero, add_zero, zero_add])
  exact congrArg Prod.fst h

/-- **Identified with an injective view only as the zero model.** -/
theorem identified_injective_zero (h₁ : ∀ j, T j '' X₁ ⊆ X₁) (h₂ : ∀ j, T j '' X₂ = X₂)
    (hX₁ : X₁.Nonempty) (hX₂ : X₂.Nonempty)
    (hid : hull (views fun j => shiftedSum (T j)) (X₁ ×ˢ X₂) = X₁ ×ˢ X₂) {j : J}
    (hinj : Set.InjOn (shiftedSum (T j)) (X₁ ×ˢ X₂)) : X₁ = {0} ∧ X₂ = {0} := by
  obtain ⟨he, h0, -⟩ := identified_prod T h₁ h₂ hX₁ hX₂ hid
  have h0₂ : (0 : W) ∈ X₂ := he ▸ h0
  have hz := inter_zero_of_injective T h0 h0₂ (h₂ j) hinj
  have h1 : X₁ = {0} := Set.Subset.antisymm
    (fun x hx => hz x ⟨hx, he ▸ hx⟩) (Set.singleton_subset_iff.2 h0)
  exact ⟨h1, he ▸ h1⟩

/-- With `X₁ = X₂ = W` every product is identified, under any views. -/
theorem univ_identified :
    hull (views fun j => shiftedSum (T j)) ((Set.univ : Set W) ×ˢ Set.univ) =
      Set.univ ×ˢ Set.univ := by
  rw [Set.univ_prod_univ]
  exact Set.eq_univ_of_forall fun p _ => ⟨p, Set.mem_univ _, rfl⟩

end Products

/-! ### Part 2: what no model escapes -/

section CommonKernel

variable {K : Type*} [Ring K] {V : Type*} [AddCommGroup V] [Module K V] {J : Type*}
  {Wj : J → Type*} [∀ j, AddCommGroup (Wj j)] [∀ j, Module K (Wj j)]

/-- **A shared nonzero kernel vector rules out an injective view on any nonempty identified
set.** -/
theorem not_injective_of_common_kernel (A : (j : J) → V →ₗ[K] Wj j) {ν : V} (hν : ν ≠ 0)
    (hker : ∀ j, A j ν = 0) {S : Set V} (hS : S.Nonempty) (hid : hull (views A) S = S)
    (j : J) : ¬ Set.InjOn (A j) S := by
  intro hinj
  obtain ⟨s, hs⟩ := hS
  have hmem : s + ν ∈ S := by
    rw [← hid]
    exact add_iInf_ker_subset A S (Set.add_mem_add hs
      ((Submodule.mem_iInf _).2 fun j => LinearMap.mem_ker.2 (hker j)))
  have h := hinj hmem hs (by rw [map_add, hker j, add_zero])
  exact hν (by simpa using h)

end CommonKernel

section Antidiagonal

variable {K : Type*} [Ring K] {W : Type*} [AddCommGroup W] [Module K W] {J : Type*}
  (T : J → W →ₗ[K] W)

/-- **A part every view fixes can be moved between the sources:** `(u, −u)` is in every kernel. -/
theorem antidiag_mem_ker {u : W} (hu : ∀ j, T j u = u) (j : J) :
    (u, -u) ∈ LinearMap.ker (shiftedSum (T j)) := by
  rw [LinearMap.mem_ker, shiftedSum_apply, map_neg, hu, add_neg_cancel]

/-- **With an identity among the views, the common kernel is exactly the fixed antidiagonal.** -/
theorem mem_common_kernel_iff {j₀ : J} (h₀ : T j₀ = LinearMap.id) (p : W × W) :
    p ∈ ⨅ j, LinearMap.ker (shiftedSum (T j)) ↔ ∃ u, (∀ j, T j u = u) ∧ p = (u, -u) := by
  rw [Submodule.mem_iInf]
  constructor
  · intro h
    have h0 := h j₀
    rw [LinearMap.mem_ker, shiftedSum_apply, h₀, LinearMap.id_apply] at h0
    have hp2 : p.2 = -p.1 := eq_neg_iff_add_eq_zero.2 (by rw [add_comm]; exact h0)
    refine ⟨p.1, fun j => ?_, Prod.ext rfl hp2⟩
    have hj := h j
    rw [LinearMap.mem_ker, shiftedSum_apply, hp2, map_neg] at hj
    exact (add_neg_eq_zero.1 hj).symm
  · rintro ⟨u, hu, rfl⟩ j
    exact antidiag_mem_ker T hu j

end Antidiagonal

/-! #### The cells of a time-frequency grid -/

section Cells

variable {K : Type*} [Field K] {n : ℕ} {φ : Type*}

/-- Signals on the cells `ZMod n × φ`, times by bands. -/
abbrev Sig (K : Type*) (n : ℕ) (φ : Type*) := ZMod n × φ → K

/-- The time shift `(τ_j v)(t, f) = v(t + j, f)`. -/
def tshift (j : ZMod n) : Sig K n φ →ₗ[K] Sig K n φ :=
  LinearMap.funLeft K K fun c => (c.1 + j, c.2)

theorem tshift_apply (j : ZMod n) (v : Sig K n φ) (c : ZMod n × φ) :
    tshift j v c = v (c.1 + j, c.2) := rfl

theorem tshift_zero_apply (v : Sig K n φ) : tshift 0 v = v := by
  funext c
  change v (c.1 + 0, c.2) = v c
  rw [add_zero]

theorem tshift_zero : tshift (K := K) (n := n) (φ := φ) 0 = LinearMap.id :=
  LinearMap.ext tshift_zero_apply

theorem tshift_tshift (i j : ZMod n) (v : Sig K n φ) :
    tshift i (tshift j v) = tshift (i + j) v := by
  funext c
  change v (c.1 + i + j, c.2) = v (c.1 + (i + j), c.2)
  rw [add_assoc]

theorem tshift_one (j : ZMod n) : tshift j (1 : Sig K n φ) = 1 := rfl

/-- `v` is stationary when it is constant in time in each band. -/
def Stationary (v : Sig K n φ) : Prop := ∀ c : ZMod n × φ, v c = v (0, c.2)

/-- **A signal is fixed by every time shift exactly when it is stationary.** -/
theorem fixed_iff_stationary (u : Sig K n φ) : (∀ j, tshift j u = u) ↔ Stationary u := by
  constructor
  · intro h c
    have := congrFun (h c.1) (0, c.2)
    simp only [tshift_apply, zero_add] at this
    exact this
  · intro h j
    funext c
    rw [tshift_apply, h (c.1 + j, c.2), h c]

/-- **The common kernel of the time-shifted views is the stationary antidiagonal.** -/
theorem cells_common_kernel (p : Sig K n φ × Sig K n φ) :
    p ∈ ⨅ j : ZMod n, LinearMap.ker (shiftedSum (tshift (K := K) (φ := φ) j)) ↔
      ∃ u, Stationary u ∧ p = (u, -u) := by
  rw [mem_common_kernel_iff (tshift (K := K) (φ := φ)) (j₀ := 0) tshift_zero p]
  exact exists_congr fun u => and_congr_left' (fixed_iff_stationary u)

/-- **Under all time shifts no nonempty model of pairs is identified with an injective view.** -/
theorem cells_never_both [Nonempty φ] {S : Set (Sig K n φ × Sig K n φ)} (hS : S.Nonempty)
    (hid : hull (views fun j : ZMod n => shiftedSum (tshift (K := K) (φ := φ) j)) S = S)
    (j : ZMod n) : ¬ Set.InjOn (shiftedSum (tshift (K := K) (φ := φ) j)) S := by
  refine not_injective_of_common_kernel _ (ν := ((1 : Sig K n φ), -1)) ?_ ?_ hS hid j
  · intro h
    exact one_ne_zero (congrArg Prod.fst h)
  · intro i
    change shiftedSum (tshift i) ((1 : Sig K n φ), -1) = 0
    rw [shiftedSum_apply, map_neg, tshift_one, add_neg_cancel]

end Cells

/-! ### Part 3: sparse models -/

section Sparse

variable {K : Type*} [Field K] [DecidableEq K] {n : ℕ} [NeZero n] {φ : Type*} [Fintype φ]

/-- The occupied cells of `v`. -/
def supp (v : Sig K n φ) : Finset (ZMod n × φ) := Finset.univ.filter fun c => v c ≠ 0

/-- `card v`, the number of occupied cells. -/
def cnt (v : Sig K n φ) : ℕ := (supp v).card

theorem mem_supp {v : Sig K n φ} {c : ZMod n × φ} : c ∈ supp v ↔ v c ≠ 0 := by
  simp [supp]

/-- `Σ_k`, the signals of at most `k` occupied cells. -/
def sparse (k : ℕ) : Set (Sig K n φ) := {v | cnt v ≤ k}

/-- `T_k`, the pairs of total budget at most `k`. -/
def pairBudget (k : ℕ) : Set (Sig K n φ × Sig K n φ) := {p | cnt p.1 + cnt p.2 ≤ k}

/-- `H_k`, the pairs every view of which occupies at most `k` cells. -/
def viewBudget (k : ℕ) : Set (Sig K n φ × Sig K n φ) :=
  {p | ∀ j : ZMod n, cnt (p.1 + tshift j p.2) ≤ k}

/-- The stationary antidiagonal. -/
def stationaryAntidiag : Set (Sig K n φ × Sig K n φ) := {p | ∃ u, Stationary u ∧ p = (u, -u)}

theorem cnt_eq_sum (v : Sig K n φ) : cnt v = ∑ c, if v c ≠ 0 then 1 else 0 :=
  Finset.card_filter _ _

theorem cnt_zero : cnt (0 : Sig K n φ) = 0 := by
  simp [cnt, supp]

theorem cnt_eq_zero {v : Sig K n φ} : cnt v = 0 ↔ v = 0 := by
  rw [cnt, Finset.card_eq_zero, supp, Finset.filter_eq_empty_iff]
  simp [funext_iff]

theorem cnt_le_card (v : Sig K n φ) : cnt v ≤ n * Fintype.card φ := by
  calc cnt v ≤ (Finset.univ : Finset (ZMod n × φ)).card := Finset.card_le_univ _
    _ = n * Fintype.card φ := by rw [Finset.card_univ, Fintype.card_prod, ZMod.card]

theorem cnt_one : cnt (1 : Sig K n φ) = n * Fintype.card φ := by
  simp [cnt, supp, Fintype.card_prod, ZMod.card]

theorem cnt_neg (v : Sig K n φ) : cnt (-v) = cnt v := by
  simp [cnt, supp]

theorem cnt_add_le (x y : Sig K n φ) : cnt (x + y) ≤ cnt x + cnt y := by
  classical
  refine (Finset.card_le_card fun c hc => ?_).trans (Finset.card_union_le _ _)
  rw [mem_supp, Pi.add_apply] at hc
  rw [Finset.mem_union, mem_supp, mem_supp]
  by_contra h
  push Not at h
  exact hc (by rw [h.1, h.2, add_zero])

theorem cnt_sub_le (x y : Sig K n φ) : cnt (x - y) ≤ cnt x + cnt y := by
  rw [sub_eq_add_neg, ← cnt_neg y]
  exact cnt_add_le _ _

theorem cnt_add_of_disjoint {x y : Sig K n φ} (h : Disjoint (supp x) (supp y)) :
    cnt (x + y) = cnt x + cnt y := by
  classical
  rw [cnt, cnt, cnt, ← Finset.card_union_of_disjoint h]
  congr 1
  ext c
  rw [mem_supp, Finset.mem_union, mem_supp, mem_supp, Pi.add_apply]
  by_cases hx : x c = 0
  · simp [hx]
  · have hy : y c = 0 := by
      simpa [mem_supp] using Finset.disjoint_left.1 h (mem_supp.2 hx)
    simp [hx, hy]

theorem cnt_tshift (j : ZMod n) (v : Sig K n φ) : cnt (tshift j v) = cnt v := by
  rw [cnt, cnt]
  refine Finset.card_nbij' (fun c => (c.1 + j, c.2)) (fun c => (c.1 - j, c.2)) ?_ ?_ ?_ ?_ <;>
    intro c hc <;> simp_all [supp, tshift_apply]

/-- **`τ_j` maps `Σ_k` onto `Σ_k`.** -/
theorem tshift_image_sparse (j : ZMod n) (k : ℕ) :
    tshift j '' sparse (K := K) (n := n) (φ := φ) k = sparse k := by
  ext v
  constructor
  · rintro ⟨w, hw, rfl⟩
    change cnt (tshift j w) ≤ k
    rw [cnt_tshift]
    exact hw
  · intro hv
    refine ⟨tshift (-j) v, ?_, ?_⟩
    · change cnt (tshift (-j) v) ≤ k
      rw [cnt_tshift]
      exact hv
    · rw [tshift_tshift, add_neg_cancel, tshift_zero, LinearMap.id_apply]

/-- **`Σ_a + Σ_b = Σ_(a+b)`.** -/
theorem sparse_add (a b : ℕ) :
    sparse (K := K) (n := n) (φ := φ) a + sparse b = sparse (a + b) := by
  ext z
  constructor
  · intro hz
    obtain ⟨x, hx, y, hy, rfl⟩ := Set.mem_add.1 hz
    exact (cnt_add_le x y).trans (add_le_add hx hy)
  · classical
    intro hz
    have hz' : (supp z).card ≤ a + b := hz
    obtain ⟨A, hA, hcard⟩ := Finset.exists_subset_card_eq
      (show min a (supp z).card ≤ (supp z).card from min_le_right _ _)
    let x : Sig K n φ := fun c => if c ∈ A then z c else 0
    have hsx : supp x = A := by
      ext c
      rw [mem_supp]
      by_cases hc : c ∈ A
      · simp [x, hc, mem_supp.1 (hA hc)]
      · simp [x, hc]
    have hsy : supp (z - x) = supp z \ A := by
      ext c
      rw [mem_supp, Finset.mem_sdiff, mem_supp, Pi.sub_apply]
      by_cases hc : c ∈ A <;> simp [x, hc]
    refine Set.mem_add.2 ⟨x, ?_, z - x, ?_, by abel⟩
    · change (supp x).card ≤ a
      rw [hsx, hcard]
      exact min_le_left _ _
    · change (supp (z - x)).card ≤ b
      rw [hsy, Finset.card_sdiff_of_subset hA, hcard]
      omega

/-- **Every view maps `Σ_k₁ × Σ_k₂` onto `Σ_(k₁+k₂)`.** -/
theorem image_sparse_prod (j : ZMod n) (k₁ k₂ : ℕ) :
    shiftedSum (tshift j) '' (sparse (K := K) (n := n) (φ := φ) k₁ ×ˢ sparse k₂) =
      sparse (k₁ + k₂) := by
  exact (image_prod (tshift (K := K) (φ := φ)) j (tshift_image_sparse j k₂)).trans
    (sparse_add k₁ k₂)

/-- **Every view maps `T_k` onto `Σ_k`.** -/
theorem image_pairBudget (j : ZMod n) (k : ℕ) :
    shiftedSum (tshift j) '' pairBudget (K := K) (n := n) (φ := φ) k = sparse k := by
  ext z
  constructor
  · rintro ⟨p, hp, rfl⟩
    change cnt (p.1 + tshift j p.2) ≤ k
    refine (cnt_add_le _ _).trans ?_
    rw [cnt_tshift]
    exact hp
  · intro hz
    refine ⟨(z, 0), ?_, ?_⟩
    · change cnt z + cnt 0 ≤ k
      rw [cnt_zero, add_zero]
      exact hz
    · rw [shiftedSum_apply, map_zero, add_zero]

theorem hull_of_images {S : Set (Sig K n φ × Sig K n φ)} {k : ℕ}
    (h : ∀ j : ZMod n, shiftedSum (tshift j) '' S = sparse (K := K) (n := n) (φ := φ) k) :
    hull (views fun j : ZMod n => shiftedSum (tshift (K := K) (φ := φ) j)) S = viewBudget k := by
  ext p
  simp only [hull, viewBudget, Set.mem_setOf_eq]
  refine forall_congr' fun j => ?_
  change shiftedSum (tshift j) p ∈ shiftedSum (tshift j) '' S ↔ _
  rw [h j]
  rfl

/-- **The hull of `Σ_k₁ × Σ_k₂` is `H_k`**, with `k = k₁ + k₂`. -/
theorem hull_sparse_prod (k₁ k₂ : ℕ) :
    hull (views fun j : ZMod n => shiftedSum (tshift (K := K) (φ := φ) j))
      (sparse k₁ ×ˢ sparse k₂) = viewBudget (k₁ + k₂) :=
  hull_of_images fun j => image_sparse_prod j k₁ k₂

/-- **The hull of `T_k` is `H_k`.** -/
theorem hull_pairBudget (k : ℕ) :
    hull (views fun j : ZMod n => shiftedSum (tshift (K := K) (φ := φ) j)) (pairBudget k) =
      viewBudget k :=
  hull_of_images fun j => image_pairBudget j k

theorem sparse_prod_subset (k₁ k₂ : ℕ) :
    sparse (K := K) (n := n) (φ := φ) k₁ ×ˢ sparse k₂ ⊆ pairBudget (k₁ + k₂) :=
  fun p hp => by
    obtain ⟨h1, h2⟩ := hp
    change cnt p.1 + cnt p.2 ≤ k₁ + k₂
    exact add_le_add h1 h2

/-- **The hull contains every pair of total budget `k`.** -/
theorem pairBudget_subset (k : ℕ) :
    pairBudget (K := K) (n := n) (φ := φ) k ⊆ viewBudget k := by
  rw [← hull_pairBudget]
  exact subset_hull _ _

omit [DecidableEq K] [NeZero n] [Fintype φ] in
theorem view_add_antidiag {p a : Sig K n φ × Sig K n φ} (ha : a ∈ stationaryAntidiag)
    (j : ZMod n) : (p + a).1 + tshift j (p + a).2 = p.1 + tshift j p.2 := by
  obtain ⟨u, hu, rfl⟩ := ha
  have h := (fixed_iff_stationary u).2 hu j
  simp only [Prod.fst_add, Prod.snd_add, map_add, map_neg, h]
  abel

/-- **`Σ_k₁ × Σ_k₂` is identified exactly when both budgets are full.** -/
theorem sparse_identified_iff (k₁ k₂ : ℕ) :
    hull (views fun j : ZMod n => shiftedSum (tshift (K := K) (φ := φ) j))
        (sparse k₁ ×ˢ sparse k₂) = sparse k₁ ×ˢ sparse k₂ ↔
      n * Fintype.card φ ≤ k₁ ∧ n * Fintype.card φ ≤ k₂ := by
  constructor
  · intro hid
    have hmem : ((1 : Sig K n φ), (-1 : Sig K n φ)) ∈ sparse k₁ ×ˢ sparse k₂ := by
      rw [← hid, hull_sparse_prod]
      simp only [viewBudget, Set.mem_setOf_eq]
      intro j
      rw [map_neg, tshift_one, add_neg_cancel, cnt_zero]
      exact Nat.zero_le _
    obtain ⟨h1, h2⟩ := hmem
    change cnt (1 : Sig K n φ) ≤ k₁ at h1
    change cnt (-1 : Sig K n φ) ≤ k₂ at h2
    rw [cnt_one] at h1
    rw [cnt_neg, cnt_one] at h2
    exact ⟨h1, h2⟩
  · rintro ⟨h1, h2⟩
    have e : ∀ k, n * Fintype.card φ ≤ k → sparse (K := K) (n := n) (φ := φ) k = Set.univ :=
      fun k hk => Set.eq_univ_of_forall fun v => (cnt_le_card v).trans hk
    rw [e k₁ h1, e k₂ h2, Set.univ_prod_univ]
    exact Set.eq_univ_of_forall fun p _ => ⟨p, Set.mem_univ _, rfl⟩

omit [Fintype φ] in
/-- **A separating shift.** For `|S₁|·|S₂| < n` some `j` sends no cell of `S₁` into `S₂`. -/
theorem separating_shift (S₁ S₂ : Finset (ZMod n × φ)) (h : S₁.card * S₂.card < n) :
    ∃ j : ZMod n, ∀ c ∈ S₁, ((c.1 + j, c.2) : ZMod n × φ) ∉ S₂ := by
  classical
  have hbad : ((S₁ ×ˢ S₂).image fun q => q.2.1 - q.1.1).card <
      (Finset.univ : Finset (ZMod n)).card := by
    calc ((S₁ ×ˢ S₂).image fun q => q.2.1 - q.1.1).card ≤ (S₁ ×ˢ S₂).card :=
          Finset.card_image_le
      _ = S₁.card * S₂.card := Finset.card_product _ _
      _ < n := h
      _ = _ := by rw [Finset.card_univ, ZMod.card]
  obtain ⟨j, -, hj⟩ := Finset.exists_mem_notMem_of_card_lt_card hbad
  exact ⟨j, fun c hc hc' => hj (Finset.mem_image.2
    ⟨(c, (c.1 + j, c.2)), Finset.mem_product.2 ⟨hc, hc'⟩, by simp⟩)⟩

/-- **Some view occupies `card p.1 + card p.2` cells** when `card p.1 · card p.2 < n`. -/
theorem view_cnt_of_lt {p : Sig K n φ × Sig K n φ} (h : cnt p.1 * cnt p.2 < n) :
    ∃ j : ZMod n, cnt (p.1 + tshift j p.2) = cnt p.1 + cnt p.2 := by
  obtain ⟨j, hj⟩ := separating_shift (supp p.1) (supp p.2) h
  refine ⟨j, ?_⟩
  rw [cnt_add_of_disjoint, cnt_tshift]
  rw [Finset.disjoint_left]
  intro c hc hc'
  rw [mem_supp, tshift_apply] at hc'
  exact hj c hc (mem_supp.2 hc')

/-- **A pair of `H_k` with `card p.1 · card p.2 < n` is in `T_k`.** -/
theorem mem_pairBudget_of_lt {k : ℕ} {p : Sig K n φ × Sig K n φ} (hp : p ∈ viewBudget k)
    (h : cnt p.1 * cnt p.2 < n) : p ∈ pairBudget k := by
  obtain ⟨j, hj⟩ := view_cnt_of_lt h
  have := hp j
  rw [hj] at this
  exact this

/-- **No view is injective once both budgets are at least `1`:** a single occupied cell can be
handed to the other source. -/
theorem sparse_not_injective [Nonempty φ] {k₁ k₂ : ℕ} (h₁ : 1 ≤ k₁) (h₂ : 1 ≤ k₂) (j : ZMod n) :
    ¬ Set.InjOn (shiftedSum (tshift (K := K) (φ := φ) j)) (sparse k₁ ×ˢ sparse k₂) := by
  classical
  obtain ⟨f⟩ := ‹Nonempty φ›
  have hcnt : ∀ d : ZMod n × φ, cnt (Pi.single d (1 : K) : Sig K n φ) = 1 := fun d => by
    rw [cnt]
    convert Finset.card_singleton d
    ext e
    simp [supp, Pi.single_apply]
  have hshift : tshift j (Pi.single (j, f) (1 : K) : Sig K n φ) = Pi.single (0, f) 1 := by
    funext d
    simp [tshift_apply, Pi.single_apply, Prod.ext_iff]
  intro hinj
  have h := hinj (x₁ := (Pi.single (0, f) 1, 0))
    ⟨show cnt _ ≤ k₁ by rw [hcnt]; exact h₁, show cnt _ ≤ k₂ by rw [cnt_zero]; exact Nat.zero_le _⟩
    (x₂ := (0, Pi.single (j, f) 1))
    ⟨show cnt _ ≤ k₁ by rw [cnt_zero]; exact Nat.zero_le _, show cnt _ ≤ k₂ by rw [hcnt]; exact h₂⟩
    (by rw [shiftedSum_apply, shiftedSum_apply, map_zero, add_zero, zero_add, hshift])
  have h1 := congrFun (congrArg Prod.fst h) (0, f)
  simp at h1

end Sparse

/-! ### Part 4: the exact hull -/

section Exact

variable {K : Type*} [Field K] [DecidableEq K] {n : ℕ} [NeZero n] {φ : Type*} [Fintype φ]

theorem cnt_sub_tshift_le {k : ℕ} {p : Sig K n φ × Sig K n φ} (hp : p ∈ viewBudget k)
    (i : ZMod n) : cnt (p.2 - tshift i p.2) ≤ 2 * k := by
  have e : p.2 - tshift i p.2 = (p.1 + tshift 0 p.2) - (p.1 + tshift i p.2) := by
    rw [tshift_zero, LinearMap.id_apply]
    abel
  rw [e]
  calc cnt _ ≤ cnt (p.1 + tshift 0 p.2) + cnt (p.1 + tshift i p.2) := cnt_sub_le _ _
    _ ≤ k + k := add_le_add (hp 0) (hp i)
    _ = 2 * k := by ring

/-- **Double counting.** Some stationary `c` has `n·card (x − c) ≤ Σ_i card (x − τ_i x)`: take in
each band the time whose value disagrees with the fewest others. -/
theorem exists_stationary_le (x : Sig K n φ) :
    ∃ c, Stationary c ∧ n * cnt (x - c) ≤ ∑ i : ZMod n, cnt (x - tshift i x) := by
  let d : φ → ZMod n → ℕ := fun f t => ∑ t' : ZMod n, if x (t', f) ≠ x (t, f) then 1 else 0
  choose t₀ ht₀ using fun f => Finset.exists_min_image Finset.univ (d f) Finset.univ_nonempty
  refine ⟨fun c => x (t₀ c.2, c.2), fun c => rfl, ?_⟩
  have hL : cnt (x - fun c => x (t₀ c.2, c.2)) = ∑ f, d f (t₀ f) := by
    rw [cnt_eq_sum, Fintype.sum_prod_type_right]
    refine Finset.sum_congr rfl fun f _ => ?_
    simp only [d, Pi.sub_apply, sub_ne_zero]
  have hR : ∑ i : ZMod n, cnt (x - tshift i x) = ∑ f, ∑ t, d f t := by
    simp only [cnt_eq_sum]
    rw [Finset.sum_comm, Fintype.sum_prod_type_right]
    refine Finset.sum_congr rfl fun f _ => ?_
    have e1 : ∀ t : ZMod n, (∑ i : ZMod n, if (x - tshift i x) (t, f) ≠ 0 then 1 else 0) =
        ∑ t' : ZMod n, if x (t, f) ≠ x (t', f) then 1 else 0 := fun t => by
      simp only [Pi.sub_apply, tshift_apply, sub_ne_zero]
      exact Equiv.sum_comp (Equiv.addLeft t) (fun t' => if x (t, f) ≠ x (t', f) then 1 else 0)
    exact (Finset.sum_congr rfl fun t _ => e1 t).trans Finset.sum_comm
  rw [hL, hR, Finset.mul_sum]
  refine Finset.sum_le_sum fun f _ => ?_
  have h := Finset.card_nsmul_le_sum Finset.univ (d f) (d f (t₀ f))
    fun t _ => (ht₀ f).2 t (Finset.mem_univ t)
  rwa [Finset.card_univ, ZMod.card, smul_eq_mul] at h

/-- **Near-stationarity of the second source.** -/
theorem near_stationary_snd {k : ℕ} {p : Sig K n φ × Sig K n φ} (hp : p ∈ viewBudget k) :
    ∃ c, Stationary c ∧ n * cnt (p.2 - c) ≤ 2 * k * (n - 1) := by
  obtain ⟨c, hc, hle⟩ := exists_stationary_le p.2
  refine ⟨c, hc, hle.trans ?_⟩
  rw [← Finset.add_sum_erase Finset.univ _ (Finset.mem_univ (0 : ZMod n))]
  rw [tshift_zero, LinearMap.id_apply, sub_self, cnt_zero, zero_add]
  calc ∑ i ∈ Finset.univ.erase (0 : ZMod n), cnt (p.2 - tshift i p.2)
      ≤ (Finset.univ.erase (0 : ZMod n)).card • (2 * k) :=
        Finset.sum_le_card_nsmul _ _ _ fun i _ => cnt_sub_tshift_le hp i
    _ = 2 * k * (n - 1) := by
        rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card,
          smul_eq_mul, mul_comm]

theorem swap_mem_viewBudget {k : ℕ} {p : Sig K n φ × Sig K n φ} (hp : p ∈ viewBudget k) :
    (p.2, p.1) ∈ viewBudget k := by
  simp only [viewBudget, Set.mem_setOf_eq] at hp ⊢
  intro j
  have e : p.2 + tshift j p.1 = tshift j (p.1 + tshift (-j) p.2) := by
    rw [map_add, tshift_tshift, add_neg_cancel, tshift_zero, LinearMap.id_apply, add_comm]
  rw [e, cnt_tshift]
  exact hp (-j)

/-- **Near-stationarity of the first source.** -/
theorem near_stationary_fst {k : ℕ} {p : Sig K n φ × Sig K n φ} (hp : p ∈ viewBudget k) :
    ∃ c, Stationary c ∧ n * cnt (p.1 - c) ≤ 2 * k * (n - 1) :=
  near_stationary_snd (swap_mem_viewBudget hp)

theorem budget_arith {n k c : ℕ} (hn : 1 ≤ n) (hk : 1 ≤ k) (h : n * c ≤ 2 * k * (n - 1)) :
    c ≤ 2 * k - 1 := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  rw [Nat.add_sub_cancel] at h
  by_contra hc
  have h2 : 2 * k ≤ c := by omega
  have := Nat.mul_le_mul_left (m + 1) h2
  nlinarith

theorem band_card_le (f : φ) (s : Finset (ZMod n)) (v : Sig K n φ)
    (h : ∀ t ∈ s, v (t, f) ≠ 0) : s.card ≤ cnt v :=
  Finset.card_le_card_of_injOn (fun t => (t, f)) (fun t ht => mem_supp.2 (h t ht))
    (fun _ _ _ _ hab => (Prod.mk.inj hab).1)

/-- `T_k` plus the stationary antidiagonal lies in `H_k`, at every `n` and `k`. -/
theorem pairBudget_add_antidiag_subset (k : ℕ) :
    pairBudget (K := K) (n := n) (φ := φ) k + stationaryAntidiag ⊆ viewBudget k := by
  intro p hp
  obtain ⟨t, ht, a, ha, rfl⟩ := Set.mem_add.1 hp
  have htv := pairBudget_subset k ht
  simp only [viewBudget, Set.mem_setOf_eq] at htv ⊢
  intro j
  rw [view_add_antidiag ha j]
  exact htv j

/-- **The exact hull at `k = 0`:** `H_0` is the stationary antidiagonal. -/
theorem viewBudget_zero :
    viewBudget (K := K) (n := n) (φ := φ) 0 = pairBudget 0 + stationaryAntidiag := by
  refine Set.Subset.antisymm (fun p hp => ?_) (pairBudget_add_antidiag_subset 0)
  have hker : p ∈ ⨅ j : ZMod n, LinearMap.ker (shiftedSum (tshift (K := K) (φ := φ) j)) :=
    (Submodule.mem_iInf _).2 fun j => by
      rw [LinearMap.mem_ker, shiftedSum_apply]
      exact cnt_eq_zero.1 (Nat.le_zero.1 (hp j))
  obtain ⟨u, hu, rfl⟩ := (cells_common_kernel _).1 hker
  refine Set.mem_add.2 ⟨0, ?_, (u, -u), ⟨u, hu, rfl⟩, zero_add _⟩
  change cnt (0 : Sig K n φ) + cnt (0 : Sig K n φ) ≤ 0
  rw [cnt_zero]

/-- **The exact hull, sharper form:** for `k ≥ 1`, `n > k + 2·(2k − 1)` and `n > (2k − 1)²`, every
pair of `H_k` is a pair of `T_k` plus a stationary antidiagonal pair. -/
theorem viewBudget_subset_of_lt {k : ℕ} (hk : 1 ≤ k) (h1 : k + 2 * (2 * k - 1) < n)
    (h2 : (2 * k - 1) * (2 * k - 1) < n) :
    viewBudget (K := K) (n := n) (φ := φ) k ⊆ pairBudget k + stationaryAntidiag := by
  intro p hp
  have hn : 1 ≤ n := Nat.pos_of_ne_zero (NeZero.ne n)
  obtain ⟨c₂, hc₂, hw⟩ := near_stationary_snd hp
  obtain ⟨c₁, hc₁, hu⟩ := near_stationary_fst hp
  have hu' := budget_arith hn hk hu
  have hw' := budget_arith hn hk hw
  have hcc : ∀ f, c₁ (0, f) + c₂ (0, f) = 0 := by
    intro f
    by_contra hne
    let B := Finset.univ.filter fun t : ZMod n => (p.1 - c₁) (t, f) = 0 ∧ (p.2 - c₂) (t, f) = 0
    let U := Finset.univ.filter fun t : ZMod n => (p.1 - c₁) (t, f) ≠ 0
    let V := Finset.univ.filter fun t : ZMod n => (p.2 - c₂) (t, f) ≠ 0
    have hB : B.card ≤ cnt (p.1 + tshift 0 p.2) := by
      refine band_card_le f B _ fun t ht => ?_
      simp only [B, Finset.mem_filter, Finset.mem_univ, true_and, Pi.sub_apply,
        sub_eq_zero] at ht
      simp only [Pi.add_apply, tshift_apply, add_zero]
      rw [ht.1, ht.2, hc₁ (t, f), hc₂ (t, f)]
      exact hne
    have hU : U.card ≤ cnt (p.1 - c₁) := band_card_le f U _ fun t ht => by
      simpa [U] using ht
    have hV : V.card ≤ cnt (p.2 - c₂) := band_card_le f V _ fun t ht => by
      simpa [V] using ht
    have hcov : (Finset.univ : Finset (ZMod n)) ⊆ B ∪ U ∪ V := by
      intro t _
      simp only [B, U, V, Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and]
      tauto
    have hcard := (Finset.card_le_card hcov).trans
      ((Finset.card_union_le _ _).trans (Nat.add_le_add_right (Finset.card_union_le _ _) _))
    rw [Finset.card_univ, ZMod.card] at hcard
    have := hp 0
    omega
  have hc : c₂ = -c₁ := by
    funext x
    rw [hc₂ x, Pi.neg_apply, hc₁ x]
    exact eq_neg_of_add_eq_zero_right (hcc x.2)
  have hq : (p.1 - c₁, p.2 - c₂) ∈ viewBudget (K := K) (n := n) (φ := φ) k := by
    have ha : ((c₁, -c₁) : Sig K n φ × Sig K n φ) ∈ stationaryAntidiag := ⟨c₁, hc₁, rfl⟩
    simp only [viewBudget, Set.mem_setOf_eq] at hp ⊢
    intro j
    have e := view_add_antidiag (p := (p.1 - c₁, p.2 - c₂)) ha j
    have hpe : (p.1 - c₁, p.2 - c₂) + ((c₁, -c₁) : Sig K n φ × Sig K n φ) = p := by
      rw [← hc]
      exact Prod.ext (sub_add_cancel _ _) (sub_add_cancel _ _)
    rw [hpe] at e
    simp only at e ⊢
    rw [← e]
    exact hp j
  refine Set.mem_add.2 ⟨(p.1 - c₁, p.2 - c₂), mem_pairBudget_of_lt hq ?_, (c₁, -c₁),
    ⟨c₁, hc₁, rfl⟩, ?_⟩
  · exact (Nat.mul_le_mul hu' hw').trans_lt h2
  · rw [← hc]
    exact Prod.ext (sub_add_cancel _ _) (sub_add_cancel _ _)

/-- **The exact hull, sharper form, as an equality.** -/
theorem exact_hull_of_lt {k : ℕ} (hk : 1 ≤ k) (h1 : k + 2 * (2 * k - 1) < n)
    (h2 : (2 * k - 1) * (2 * k - 1) < n) :
    viewBudget (K := K) (n := n) (φ := φ) k = pairBudget k + stationaryAntidiag :=
  Set.Subset.antisymm (viewBudget_subset_of_lt hk h1 h2) (pairBudget_add_antidiag_subset k)

/-- **The exact hull as posed:** for `n > 4k²`, `H_k` is `T_k` plus the stationary
antidiagonal. -/
theorem exact_hull {k : ℕ} (h : 4 * k ^ 2 < n) :
    viewBudget (K := K) (n := n) (φ := φ) k = pairBudget k + stationaryAntidiag := by
  rcases Nat.eq_zero_or_pos k with rfl | hk
  · exact viewBudget_zero
  · obtain ⟨m, rfl⟩ : ∃ m, k = m + 1 := ⟨k - 1, by omega⟩
    have e : 2 * (m + 1) - 1 = 2 * m + 1 := by omega
    refine exact_hull_of_lt hk ?_ ?_
    · rw [e]
      nlinarith
    · rw [e]
      nlinarith

end Exact

/-! ### Instances for the hypothesis sets -/

section Instances

variable {K : Type*} [Field K] {n : ℕ} [NeZero n]

omit [NeZero n] in
theorem constants_shift_le (j : ZMod n) :
    (K ∙ (1 : ZMod n → K)).map (shift j) ≤ K ∙ 1 :=
  Submodule.map_le_iff_le_comap.2 ((Submodule.span_singleton_le_iff_mem _ _).2
    (by rw [Submodule.mem_comap, shift_one]; exact Submodule.mem_span_singleton_self _))

/-- **A proper identified product (part 1, third bullet):** the constants of both sources under
all cyclic shifts, with `n` invertible. -/
theorem constants_identified (hn : (n : K) ≠ 0) :
    hull (views fun j : ZMod n => shiftedSum (shift (K := K) j))
        (((K ∙ (1 : ZMod n → K)) : Set (ZMod n → K)) ×ˢ (K ∙ (1 : ZMod n → K) : Set _)) =
      ((K ∙ (1 : ZMod n → K)) : Set (ZMod n → K)) ×ˢ (K ∙ (1 : ZMod n → K) : Set _) := by
  have h := hull_cyclic hn constants_shift_le constants_shift_le
  have hle : K ∙ ((1 : ZMod n → K), -(1 : ZMod n → K)) ≤
      (K ∙ (1 : ZMod n → K)).prod (K ∙ (1 : ZMod n → K)) :=
    (Submodule.span_singleton_le_iff_mem _ _).2
      ⟨Submodule.mem_span_singleton_self _,
        Submodule.neg_mem _ (Submodule.mem_span_singleton_self _)⟩
  rw [sup_idem, sup_eq_left.2 hle] at h
  rw [← Submodule.prod_coe, hull_eq_linearHull, h]

/-- **Part 2's first bullet on the constants:** their views share `(1, −1)` and none is
injective on them. -/
theorem constants_not_injective (hn : (n : K) ≠ 0) (j : ZMod n) :
    ¬ Set.InjOn (shiftedSum (shift (K := K) j))
      (((K ∙ (1 : ZMod n → K)) : Set (ZMod n → K)) ×ˢ (K ∙ (1 : ZMod n → K) : Set _)) := by
  refine not_injective_of_common_kernel (fun i : ZMod n => shiftedSum (shift (K := K) i))
    (ν := ((1 : ZMod n → K), -1)) ?_ ?_ ?_ (constants_identified hn) j
  · intro h
    exact one_ne_zero (congrArg Prod.fst h)
  · intro i
    change shiftedSum (shift i) ((1 : ZMod n → K), -1) = 0
    rw [shiftedSum_apply, map_neg, shift_one, add_neg_cancel]
  · exact ⟨(0, 0), Submodule.zero_mem _, Submodule.zero_mem _⟩

/-- **Part 1's fifth bullet holds:** under `T ∈ {id, −id}` over `2 ≠ 0` the model `{0} × {0}` is
identified and injective. -/
theorem zero_witness_sets {W : Type*} [AddCommGroup W] [Module K W] (h2 : (2 : K) ≠ 0) :
    hull (views fun j => shiftedSum (plusMinus (K := K) (W := W) j))
        (({0} : Set W) ×ˢ ({0} : Set W)) = ({0} : Set W) ×ˢ {0} ∧
      Set.InjOn (shiftedSum (plusMinus (K := K) (W := W) 0)) (({0} : Set W) ×ˢ {0}) := by
  have e : (({0} : Set W) ×ˢ ({0} : Set W)) =
      (↑((⊥ : Submodule K W).prod (⊥ : Submodule K W)) : Set (W × W)) := by
    rw [Submodule.prod_coe, Submodule.bot_coe]
  refine ⟨?_, ?_⟩
  · rw [e, hull_eq_linearHull, (zero_model_witness h2).2.2.1]
  · rintro a ⟨ha1, ha2⟩ b ⟨hb1, hb2⟩ -
    exact Prod.ext (ha1.trans hb1.symm) (ha2.trans hb2.symm)

end Instances

#print axioms image_prod
#print axioms mem_hull_prod
#print axioms hull_eq_of_sum_eq
#print axioms sum_zero_subset_hull
#print axioms zero_sum_subset_hull
#print axioms identified_prod
#print axioms identified_submodule
#print axioms inter_zero_of_injective
#print axioms identified_injective_zero
#print axioms univ_identified
#print axioms not_injective_of_common_kernel
#print axioms antidiag_mem_ker
#print axioms mem_common_kernel_iff
#print axioms tshift_apply
#print axioms tshift_zero_apply
#print axioms tshift_zero
#print axioms tshift_tshift
#print axioms tshift_one
#print axioms fixed_iff_stationary
#print axioms cells_common_kernel
#print axioms cells_never_both
#print axioms mem_supp
#print axioms cnt_eq_sum
#print axioms cnt_zero
#print axioms cnt_eq_zero
#print axioms cnt_le_card
#print axioms cnt_one
#print axioms cnt_neg
#print axioms cnt_add_le
#print axioms cnt_sub_le
#print axioms cnt_add_of_disjoint
#print axioms cnt_tshift
#print axioms tshift_image_sparse
#print axioms sparse_add
#print axioms image_sparse_prod
#print axioms image_pairBudget
#print axioms hull_of_images
#print axioms hull_sparse_prod
#print axioms hull_pairBudget
#print axioms sparse_prod_subset
#print axioms pairBudget_subset
#print axioms view_add_antidiag
#print axioms sparse_identified_iff
#print axioms separating_shift
#print axioms view_cnt_of_lt
#print axioms mem_pairBudget_of_lt
#print axioms sparse_not_injective
#print axioms cnt_sub_tshift_le
#print axioms exists_stationary_le
#print axioms near_stationary_snd
#print axioms swap_mem_viewBudget
#print axioms near_stationary_fst
#print axioms budget_arith
#print axioms band_card_le
#print axioms pairBudget_add_antidiag_subset
#print axioms viewBudget_zero
#print axioms viewBudget_subset_of_lt
#print axioms exact_hull_of_lt
#print axioms exact_hull
#print axioms constants_shift_le
#print axioms constants_identified
#print axioms constants_not_injective
#print axioms zero_witness_sets

end TimeFrequency.ShiftedSourceModels
