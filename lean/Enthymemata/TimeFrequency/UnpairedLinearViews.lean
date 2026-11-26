import Enthymemata.TimeFrequency.UnpairedModels
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.Algebra.Group.Pointwise.Set.Basic
import Mathlib.Data.Fintype.Fin
import Mathlib.Order.CompleteLattice.Finset

/-! # Unpaired linear views: the hull, the count, and masks that attain it

A model is seen only through views `A j`, and which observations share a signal is lost. With the
dictionary of `UnpairedModels` taken to be a vector space and the views linear, the hull of a set
`S` is `⋂ j, S + ker (A j)`, and for a subspace `X` it is the subspace `⨅ j, X ⊔ ker (A j)`.
For a `k`-dimensional subspace seen through `G` views of rank at most `m`, each injective on it,
the hull has dimension at least `n − G·(m − k)`, and coordinate masks attain this. -/

open Set Module

open scoped Pointwise

namespace TimeFrequency.UnpairedLinearViews

open UnpairedModels

/-! ### Part 1: the hull of linear views -/

section Hull

variable {K : Type*} [Ring K] {V : Type*} [AddCommGroup V] [Module K V] {J : Type*}
  {W : J → Type*} [∀ j, AddCommGroup (W j)] [∀ j, Module K (W j)]
  (A : (j : J) → V →ₗ[K] W j)

/-- The views as functions, the dictionary taken to be `V`. -/
abbrev views : (j : J) → V → W j := fun j => A j

/-- The hull of a subspace under linear views, `⨅ j, X ⊔ ker (A j)`. -/
def linearHull (X : Submodule K V) : Submodule K V := ⨅ j, X ⊔ LinearMap.ker (A j)

theorem mem_hull_iff (S : Set V) (v : V) :
    v ∈ hull (views A) S ↔ ∀ j, ∃ x ∈ S, v - x ∈ LinearMap.ker (A j) := by
  simp only [hull, mem_setOf_eq, mem_image, LinearMap.mem_ker, map_sub, sub_eq_zero]
  exact forall_congr' fun j => exists_congr fun x => and_congr_right fun _ => eq_comm

/-- **The hull of linear views** is `⋂ j, S + ker (A j)`, for any set `S`. -/
theorem hull_eq_iInter (S : Set V) :
    hull (views A) S = ⋂ j, S + (LinearMap.ker (A j) : Set V) := by
  ext v
  rw [mem_hull_iff, mem_iInter]
  refine forall_congr' fun j => ⟨fun ⟨x, hx, hv⟩ => Set.mem_add.2 ⟨x, hx, v - x, hv, by abel⟩, ?_⟩
  intro h
  obtain ⟨x, hx, y, hy, rfl⟩ := Set.mem_add.1 h
  exact ⟨x, hx, by simpa using hy⟩

/-- For a subspace the hull is the subspace `linearHull A X`. -/
theorem hull_eq_linearHull (X : Submodule K V) :
    hull (views A) (X : Set V) = linearHull A X := by
  ext v
  simp only [hull, mem_setOf_eq, linearHull, SetLike.mem_coe, Submodule.mem_iInf,
    ← Submodule.comap_map_eq, Submodule.mem_comap, Submodule.mem_map, mem_image]

/-- A point of a subspace is private exactly when some view is injective on the subspace. -/
theorem private_iff (X : Submodule K V) {x : V} (hx : x ∈ X) :
    Private (views A) X x ↔ ∃ j, Disjoint X (LinearMap.ker (A j)) := by
  simp only [Private, Submodule.disjoint_def, LinearMap.mem_ker, SetLike.mem_coe]
  refine exists_congr fun j => ⟨fun h y hy hAy => ?_, fun h y hy hAy => ?_⟩
  · have := h (y + x) (X.add_mem hy hx) (by simp [hAy])
    simpa using this
  · exact sub_eq_zero.1 (h (y - x) (X.sub_mem hy hx) (by simp [hAy]))

theorem all_private_iff (X : Submodule K V) :
    (∀ x ∈ (X : Set V), Private (views A) X x) ↔ ∃ j, Disjoint X (LinearMap.ker (A j)) :=
  ⟨fun h => (private_iff A X X.zero_mem).1 (h 0 X.zero_mem),
    fun h _ hx => (private_iff A X hx).2 h⟩

/-- **A subspace is unique** among all sets with its image sets exactly when it is identified and
some view is injective on it. -/
theorem unique_iff (X : Submodule K V) :
    (∀ S : Set V, (∀ j, A j '' S = A j '' X) → S = X) ↔
      linearHull A X = X ∧ ∃ j, Disjoint X (LinearMap.ker (A j)) := by
  refine (support_unique_iff (views A) (X : Set V)).trans (and_congr ?_ (all_private_iff A X))
  rw [hull_eq_linearHull, SetLike.coe_set_eq]

/-- The common kernel lies in the hull of every subspace. -/
theorem iInf_ker_le (X : Submodule K V) : (⨅ j, LinearMap.ker (A j)) ≤ linearHull A X :=
  iInf_mono fun _ => le_sup_right

/-- **The rank condition.** `S + ⨅ j, ker (A j)` lies in the hull of `S`, for any set `S`. -/
theorem add_iInf_ker_subset (S : Set V) :
    S + ((⨅ j, LinearMap.ker (A j) : Submodule K V) : Set V) ⊆ hull (views A) S := by
  intro v hv j
  obtain ⟨x, hx, y, hy, rfl⟩ := Set.mem_add.1 hv
  have hy' : A j y = 0 := (Submodule.mem_iInf _).1 hy j
  exact ⟨x, hx, by simp [hy']⟩

/-- With no views the hull is everything. -/
theorem linearHull_of_isEmpty [IsEmpty J] (X : Submodule K V) : linearHull A X = ⊤ :=
  iInf_of_empty _

end Hull

/-! ### Part 2: the count -/

section Count

variable {K : Type*} [Field K] {V : Type*} [AddCommGroup V] [Module K V] [FiniteDimensional K V]
  {W : Type*} [AddCommGroup W] [Module K W]

theorem finrank_sup_ker (A : V →ₗ[K] W) (X : Submodule K V) :
    finrank K ↥(X ⊔ LinearMap.ker A) =
      finrank K ↥(X.map A) + finrank K ↥(LinearMap.ker A) := by
  set P := X ⊔ LinearMap.ker A with hP
  have h := LinearMap.finrank_range_add_finrank_ker (A.domRestrict P)
  have hr : LinearMap.range (A.domRestrict P) = X.map A := by
    rw [LinearMap.range_domRestrict, hP, ← Submodule.comap_map_eq, Submodule.map_comap_eq,
      inf_eq_right.2 (LinearMap.map_le_range)]
  have hk : finrank K ↥(LinearMap.ker (A.domRestrict P)) = finrank K ↥(LinearMap.ker A) := by
    rw [LinearMap.ker_domRestrict, ← Submodule.finrank_map_subtype_eq, Submodule.map_comap_subtype,
      inf_eq_right.2 le_sup_right]
  rw [hr, hk] at h
  omega

/-- **One piece.** `finrank (X ⊔ ker A) + finrank (range A) = finrank V + finrank (map A X)`. -/
theorem one_piece (A : V →ₗ[K] W) (X : Submodule K V) :
    finrank K ↥(X ⊔ LinearMap.ker A) + finrank K ↥(LinearMap.range A) =
      finrank K V + finrank K ↥(X.map A) := by
  have := LinearMap.finrank_range_add_finrank_ker A
  rw [finrank_sup_ker]
  omega

/-- **Intersections.** `n + Σ_j finrank U_j ≤ finrank (⨅ j, U_j) + G·n`. -/
theorem finrank_iInf {J : Type*} [Fintype J] (U : J → Submodule K V) :
    finrank K V + ∑ j, finrank K ↥(U j) ≤
      finrank K ↥(⨅ j, U j) + Fintype.card J * finrank K V := by
  classical
  have key : ∀ s : Finset J, finrank K V + ∑ j ∈ s, finrank K ↥(U j) ≤
      finrank K ↥(⨅ j ∈ s, U j) + s.card * finrank K V := by
    intro s
    induction s using Finset.induction_on with
    | empty =>
      rw [iInf_congr fun j => iInf_neg (Finset.notMem_empty j), iInf_top, finrank_top]
      simp
    | insert a s ha ih =>
      rw [Finset.sum_insert ha, Finset.card_insert_of_notMem ha, Finset.iInf_insert, add_mul,
        one_mul]
      have h1 := Submodule.finrank_sup_add_finrank_inf_eq (U a) (⨅ j ∈ s, U j)
      have h2 := Submodule.finrank_le (U a ⊔ ⨅ j ∈ s, U j)
      omega
  have h := key Finset.univ
  rwa [iInf_congr fun j => iInf_pos (Finset.mem_univ j), Finset.card_univ] at h

theorem finrank_map_of_disjoint (A : V →ₗ[K] W) {X : Submodule K V}
    (h : Disjoint X (LinearMap.ker A)) : finrank K ↥(X.map A) = finrank K X := by
  have h1 := finrank_sup_ker A X
  have h2 := Submodule.finrank_sup_add_finrank_inf_eq X (LinearMap.ker A)
  rw [h.eq_bot, finrank_bot] at h2
  omega

/-- **At `m = k` every piece is `V`:** a view injective on `X`, of rank at most `finrank X`, has
`X ⊔ ker A = ⊤`, so it adds nothing to the hull. -/
theorem piece_eq_top (A : V →ₗ[K] W) {X : Submodule K V} (h : Disjoint X (LinearMap.ker A))
    (hr : finrank K ↥(LinearMap.range A) ≤ finrank K X) : X ⊔ LinearMap.ker A = ⊤ := by
  apply Submodule.eq_top_of_finrank_eq
  have h1 := one_piece A X
  rw [finrank_map_of_disjoint A h] at h1
  have h2 := Submodule.finrank_le (X ⊔ LinearMap.ker A)
  omega

variable {J : Type*} [Fintype J] {W : J → Type*} [∀ j, AddCommGroup (W j)] [∀ j, Module K (W j)]

/-- **The count.** `n + Σ_j finrank (map (A j) X) ≤ finrank (linearHull A X) + Σ_j rank (A j)`,
for any views. -/
theorem count (A : (j : J) → V →ₗ[K] W j) (X : Submodule K V) :
    finrank K V + ∑ j, finrank K ↥(X.map (A j)) ≤
      finrank K ↥(linearHull A X) + ∑ j, finrank K ↥(LinearMap.range (A j)) := by
  have h1 := finrank_iInf (fun j => X ⊔ LinearMap.ker (A j))
  have h2 : ∑ j, (finrank K ↥(X ⊔ LinearMap.ker (A j)) + finrank K ↥(LinearMap.range (A j))) =
      ∑ j, (finrank K V + finrank K ↥(X.map (A j))) :=
    Finset.sum_congr rfl fun j _ => one_piece (A j) X
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ,
    smul_eq_mul] at h2
  rw [linearHull]
  omega

/-- **Views injective on `X`, each of rank at most `m`:** `n + G·k ≤ finrank (hull) + G·m`. -/
theorem count_injective (A : (j : J) → V →ₗ[K] W j) (X : Submodule K V) {m : ℕ}
    (hinj : ∀ j, Disjoint X (LinearMap.ker (A j)))
    (hm : ∀ j, finrank K ↥(LinearMap.range (A j)) ≤ m) :
    finrank K V + Fintype.card J * finrank K X ≤
      finrank K ↥(linearHull A X) + Fintype.card J * m := by
  have h := count A X
  simp only [finrank_map_of_disjoint _ (hinj _), Finset.sum_const, Finset.card_univ,
    smul_eq_mul] at h
  have hs : ∑ j, finrank K ↥(LinearMap.range (A j)) ≤ Fintype.card J * m :=
    (Finset.sum_le_sum fun j _ => hm j).trans (by simp)
  omega

/-- **The necessary count.** If `X` is identified by views injective on it, each of rank at most
`m`, then `n − k ≤ G·(m − k)`. -/
theorem identified_count (A : (j : J) → V →ₗ[K] W j) (X : Submodule K V) {m : ℕ}
    (hinj : ∀ j, Disjoint X (LinearMap.ker (A j)))
    (hm : ∀ j, finrank K ↥(LinearMap.range (A j)) ≤ m) (hid : linearHull A X = X) :
    finrank K V + Fintype.card J * finrank K X ≤ finrank K X + Fintype.card J * m ∧
      finrank K V - finrank K X ≤ Fintype.card J * (m - finrank K X) := by
  have hadd := count_injective A X hinj hm
  rw [hid] at hadd
  refine ⟨hadd, ?_⟩
  rcases isEmpty_or_nonempty J with hJ | ⟨⟨j⟩⟩
  · simp only [Fintype.card_eq_zero, zero_mul, add_zero] at hadd ⊢
    omega
  · have hk : finrank K X ≤ m := by
      rw [← finrank_map_of_disjoint (A j) (hinj j)]
      exact (Submodule.finrank_mono LinearMap.map_le_range).trans (hm j)
    have := Nat.mul_le_mul_left (Fintype.card J) hk
    rw [mul_tsub]
    omega

/-- **The source's conditions, as arithmetic.** For `G ≥ 1`, `m > k + n/G` gives
`n − k ≤ G·(m − k)`, and that gives `m ≥ n/G`. -/
theorem source_conditions {n k m G : ℕ} (hG : 1 ≤ G) :
    ((k : ℝ) + n / G < m → n + G * k ≤ k + G * m) ∧
      (n + G * k ≤ k + G * m → (n : ℝ) / G ≤ m) := by
  have hG' : (0 : ℝ) < G := by exact_mod_cast hG
  have hk0 : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  constructor
  · intro h
    have h1 : (n : ℝ) < (m - k) * G := (div_lt_iff₀ hG').1 (by linarith)
    have h2 : ((n + G * k : ℕ) : ℝ) ≤ ((k + G * m : ℕ) : ℝ) := by
      push_cast
      nlinarith
    exact_mod_cast h2
  · intro h
    rw [div_le_iff₀ hG']
    have h' : (n : ℝ) + G * k ≤ k + G * m := by exact_mod_cast h
    have hG1 : (1 : ℝ) ≤ G := by exact_mod_cast hG
    nlinarith

end Count

/-! ### Part 3: masks attain the count -/

section Masks

variable {K : Type*} [Field K] {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The vectors that vanish off `T`. -/
def supported (T : Finset ι) : Submodule K (ι → K) where
  carrier := {v | ∀ i, i ∉ T → v i = 0}
  add_mem' := by
    intro a b ha hb i hi
    simp [ha i hi, hb i hi]
  zero_mem' := fun _ _ => rfl
  smul_mem' := by
    intro c v hv i hi
    simp [hv i hi]

omit [Fintype ι] [DecidableEq ι] in
theorem mem_supported {T : Finset ι} {v : ι → K} :
    v ∈ supported (K := K) T ↔ ∀ i, i ∉ T → v i = 0 := Iff.rfl

/-- Restriction to the coordinates in `S`. -/
def mask (S : Finset ι) : (ι → K) →ₗ[K] (S → K) := LinearMap.funLeft K K Subtype.val

omit [Fintype ι] [DecidableEq ι] in
theorem mem_ker_mask (S : Finset ι) (z : ι → K) :
    z ∈ LinearMap.ker (mask (K := K) S) ↔ ∀ i ∈ S, z i = 0 := by
  simp [funext_iff, mask, LinearMap.funLeft_apply]

theorem ker_mask (S : Finset ι) : LinearMap.ker (mask (K := K) S) = supported Sᶜ := by
  ext v
  simp only [LinearMap.mem_ker, mem_supported, Finset.mem_compl, not_not, funext_iff, mask,
    LinearMap.funLeft_apply, Pi.zero_apply, Subtype.forall]

omit [Fintype ι] in
theorem supported_sup (T U : Finset ι) :
    supported (K := K) T ⊔ supported U = supported (T ∪ U) := by
  apply le_antisymm
  · exact sup_le (fun v hv i hi => hv i fun h => hi (Finset.mem_union_left _ h))
      (fun v hv i hi => hv i fun h => hi (Finset.mem_union_right _ h))
  · intro v hv
    refine Submodule.mem_sup.2 ⟨fun i => if i ∈ T then v i else 0, ?_,
      fun i => if i ∈ T then 0 else v i, ?_, ?_⟩
    · intro i hi
      simp [hi]
    · intro i hi
      by_cases hT : i ∈ T
      · simp [hT]
      · simp only [hT, if_false]
        exact hv i (by simp [hT, hi])
    · ext i
      by_cases hT : i ∈ T <;> simp [hT]

theorem iInf_supported {J : Type*} [Fintype J] (T : J → Finset ι) :
    ⨅ j, supported (K := K) (T j) = supported (Finset.univ.filter fun i => ∀ j, i ∈ T j) := by
  ext v
  simp only [Submodule.mem_iInf, mem_supported, Finset.mem_filter, Finset.mem_univ, true_and,
    not_forall]
  exact ⟨fun h i ⟨j, hj⟩ => h j i hj, fun h j i hj => h i ⟨j, hj⟩⟩

omit [Fintype ι] [DecidableEq ι] in
theorem mask_surjective (S : Finset ι) : Function.Surjective (mask (K := K) S) := by
  classical
  intro w
  refine ⟨fun i => if h : i ∈ S then w ⟨i, h⟩ else 0, ?_⟩
  ext ⟨i, h⟩
  simp [mask, LinearMap.funLeft_apply, h]

omit [Fintype ι] [DecidableEq ι] in
theorem finrank_supported [Finite ι] (T : Finset ι) :
    finrank K ↥(supported (K := K) T) = T.card := by
  classical
  have := Fintype.ofFinite ι
  have h := LinearMap.finrank_range_add_finrank_ker (mask (K := K) Tᶜ)
  rw [LinearMap.range_eq_top.2 (mask_surjective Tᶜ), finrank_top, ker_mask, compl_compl,
    Module.finrank_fintype_fun_eq_card, Fintype.card_coe, Module.finrank_fintype_fun_eq_card,
    Finset.card_compl] at h
  have := Finset.card_le_univ T
  omega

omit [Fintype ι] [DecidableEq ι] in
theorem supported_le_iff {T U : Finset ι} : supported (K := K) T ≤ supported U ↔ T ⊆ U := by
  classical
  constructor
  · intro h i hi
    by_contra hU
    have hv : (Pi.single i 1 : ι → K) ∈ supported (K := K) T := by
      intro i' hi'
      simp [show i' ≠ i from fun e => hi' (e ▸ hi)]
    have := h hv i hU
    simp at this
  · intro h v hv i hi
    exact hv i fun h' => hi (h h')

variable {J : Type*} [Fintype J]

/-- **The hull of masks** `S j` at `supported T` is `supported (T ∪ (⋃ j, S j)ᶜ)`. -/
theorem linearHull_masks (S : J → Finset ι) (T : Finset ι) :
    linearHull (fun j => mask (K := K) (S j)) (supported T) =
      supported (T ∪ (Finset.univ.biUnion S)ᶜ) := by
  simp only [linearHull, ker_mask, supported_sup, iInf_supported]
  congr 1
  ext i
  simp [forall_or_left]

/-- Its dimension is `n − |(⋃ j, S j) \ T|`. -/
theorem finrank_linearHull_masks (S : J → Finset ι) (T : Finset ι) :
    finrank K ↥(linearHull (fun j => mask (K := K) (S j)) (supported T)) =
      Fintype.card ι - ((Finset.univ.biUnion S) \ T).card := by
  rw [linearHull_masks, finrank_supported]
  have e : T ∪ (Finset.univ.biUnion S)ᶜ = ((Finset.univ.biUnion S) \ T)ᶜ := by
    ext i
    simp only [Finset.mem_union, Finset.mem_compl, Finset.mem_sdiff]
    tauto
  rw [e, Finset.card_compl]

omit [Fintype ι] [DecidableEq ι] [Fintype J] in
/-- **The criterion.** `supported T` is identified by masks exactly when every coordinate outside
`T` is kept by some mask. -/
theorem masks_identified_iff [Finite ι] [Finite J] (S : J → Finset ι) (T : Finset ι) :
    linearHull (fun j => mask (K := K) (S j)) (supported T) = supported T ↔
      ∀ i, i ∉ T → ∃ j, i ∈ S j := by
  classical
  have := Fintype.ofFinite ι
  have := Fintype.ofFinite J
  rw [linearHull_masks, le_antisymm_iff, supported_le_iff, supported_le_iff,
    Finset.union_subset_iff]
  constructor
  · rintro ⟨⟨-, h⟩, -⟩ i hi
    by_contra hn
    exact hi (h (Finset.mem_compl.2 fun hU => hn (by simpa using hU)))
  · intro h
    refine ⟨⟨Finset.Subset.refl _, fun i hi => ?_⟩, Finset.subset_union_left⟩
    by_contra hn
    obtain ⟨j, hj⟩ := h i hn
    exact Finset.mem_compl.1 hi (Finset.mem_biUnion.2 ⟨j, Finset.mem_univ _, hj⟩)

end Masks

/-! #### The block masks -/

section Blocks

variable {K : Type*} [Field K]

theorem card_filter_fin (n : ℕ) (p : ℕ → Prop) [DecidablePred p] :
    (Finset.univ.filter fun i : Fin n => p i).card = ((Finset.range n).filter p).card := by
  rw [← Finset.card_map Fin.valEmbedding]
  congr 1
  ext x
  simp only [Finset.mem_map, Finset.mem_filter, Finset.mem_univ, true_and, Fin.valEmbedding_apply,
    Finset.mem_range]
  constructor
  · rintro ⟨i, hi, rfl⟩
    exact ⟨i.2, hi⟩
  · rintro ⟨hx, hp⟩
    exact ⟨⟨x, hx⟩, hp, rfl⟩

theorem card_two_intervals {n a b c : ℕ} (hab : a ≤ b) (han : a ≤ n) (hcn : c ≤ n) :
    ((Finset.range n).filter fun i => i < a ∨ (b ≤ i ∧ i < c)).card = a + (c - b) := by
  have e : (Finset.range n).filter (fun i => i < a ∨ (b ≤ i ∧ i < c)) =
      Finset.range a ∪ Finset.Ico b c := by
    ext i
    simp only [Finset.mem_filter, Finset.mem_range, Finset.mem_union, Finset.mem_Ico]
    omega
  have hd : Disjoint (Finset.range a) (Finset.Ico b c) :=
    Finset.disjoint_left.2 fun x h1 h2 => by
      simp only [Finset.mem_range, Finset.mem_Ico] at h1 h2
      omega
  rw [e, Finset.card_union_of_disjoint hd, Finset.card_range, Nat.card_Ico]

/-- A coordinate `k ≤ i < n` lies in some block exactly when `i < k + min (n − k) (G·(m − k))`. -/
theorem covered_iff {n k m G i : ℕ} (hkm : k ≤ m) (hki : k ≤ i) (hin : i < n) :
    (∃ j : Fin G, k + min ((j : ℕ) * (m - k)) (n - m) ≤ i ∧
        i < m + min ((j : ℕ) * (m - k)) (n - m)) ↔
      i < k + min (n - k) (G * (m - k)) := by
  constructor
  · rintro ⟨j, h1, h2⟩
    have hj := j.2
    have : (j : ℕ) * (m - k) + (m - k) ≤ G * (m - k) := by
      have := Nat.mul_le_mul_right (m - k) (Nat.succ_le_of_lt hj)
      rwa [Nat.succ_mul] at this
    omega
  · intro h
    have hr : 0 < m - k := by
      by_contra h0
      have : G * (m - k) = 0 := by rw [Nat.eq_zero_of_not_pos h0, mul_zero]
      omega
    have hq1 : (i - k) / (m - k) * (m - k) ≤ i - k := Nat.div_mul_le_self _ _
    have hq2 : i - k < (i - k) / (m - k) * (m - k) + (m - k) := Nat.lt_div_mul_add hr
    have hqG : (i - k) / (m - k) < G := by
      by_contra hG
      have := Nat.mul_le_mul_right (m - k) (not_lt.1 hG)
      omega
    exact ⟨⟨(i - k) / (m - k), hqG⟩, by simp only; omega, by simp only; omega⟩

/-- The first `k` coordinates. -/
def firstCoords (n k : ℕ) : Finset (Fin n) := Finset.univ.filter fun i => (i : ℕ) < k

/-- Mask `j`: the first `k` coordinates and the block of `m − k` coordinates starting at
`k + min (j·(m − k)) (n − m)`. -/
def blockMask (n k m : ℕ) {G : ℕ} (j : Fin G) : Finset (Fin n) :=
  Finset.univ.filter fun i => (i : ℕ) < k ∨
    (k + min ((j : ℕ) * (m - k)) (n - m) ≤ i ∧ (i : ℕ) < m + min ((j : ℕ) * (m - k)) (n - m))

/-- **Masks attain the count.** For every `k ≤ m ≤ n` and every `G` there are `G` masks of exactly
`m` coordinates, each containing a set `T` of `k` coordinates, whose hull at `supported T` has
dimension `max k (n − G·(m − k))`. -/
theorem masks_attain {n k m G : ℕ} (hkm : k ≤ m) (hmn : m ≤ n) :
    (firstCoords n k).card = k ∧
      (∀ j : Fin G, (blockMask n k m j).card = m ∧ firstCoords n k ⊆ blockMask n k m j) ∧
      finrank K ↥(linearHull (fun j : Fin G => mask (K := K) (blockMask n k m j))
        (supported (firstCoords n k))) = max k (n - G * (m - k)) := by
  refine ⟨?_, fun j => ⟨?_, ?_⟩, ?_⟩
  · rw [firstCoords, card_filter_fin n (fun x => x < k)]
    have e : (Finset.range n).filter (fun x => x < k) = Finset.range k := by
      ext x
      simp only [Finset.mem_filter, Finset.mem_range]
      omega
    rw [e, Finset.card_range]
  · rw [blockMask, card_filter_fin n (fun x => x < k ∨ (k + min ((j : ℕ) * (m - k)) (n - m) ≤ x ∧
      x < m + min ((j : ℕ) * (m - k)) (n - m))), card_two_intervals (by omega) (by omega)
      (by omega)]
    omega
  · intro i hi
    simp only [firstCoords, blockMask, Finset.mem_filter, Finset.mem_univ, true_and] at hi ⊢
    exact Or.inl hi
  · rw [linearHull_masks, finrank_supported]
    have hset : firstCoords n k ∪ (Finset.univ.biUnion (blockMask n k m (G := G)))ᶜ =
        Finset.univ.filter fun i : Fin n =>
          (i : ℕ) < k ∨ (k + min (n - k) (G * (m - k)) ≤ i ∧ (i : ℕ) < n) := by
      ext i
      simp only [firstCoords, blockMask, Finset.mem_union, Finset.mem_filter, Finset.mem_univ,
        true_and, Finset.mem_compl, Finset.mem_biUnion]
      by_cases hik : (i : ℕ) < k
      · simp [hik]
      · have hc := covered_iff (G := G) hkm (by omega) i.2
        constructor
        · rintro (h | h)
          · exact absurd h hik
          · refine Or.inr ⟨?_, i.2⟩
            by_contra hlt
            obtain ⟨j, hj⟩ := hc.2 (by omega)
            exact h ⟨j, Or.inr hj⟩
        · rintro (h | ⟨h1, -⟩)
          · exact absurd h hik
          · refine Or.inr ?_
            rintro ⟨j, hj | hj⟩
            · exact hik hj
            · have := hc.1 ⟨j, hj⟩
              omega
    rw [hset, card_filter_fin n (fun x => x < k ∨ (k + min (n - k) (G * (m - k)) ≤ x ∧ x < n)),
      card_two_intervals (by omega) (by omega) le_rfl]
    omega

end Blocks

/-! #### The instance: constants of `K³` under the three two-coordinate masks -/

section Constants

variable {K : Type*} [Field K] {ι : Type*} [Fintype ι] [DecidableEq ι]

omit [Fintype ι] [DecidableEq ι] in
/-- A vector is in `constants ⊔ ker (mask S)` exactly when it is constant on `S`. -/
theorem mem_const_sup_ker_mask {S : Finset ι} (hS : S.Nonempty) (v : ι → K) :
    v ∈ (K ∙ (1 : ι → K)) ⊔ LinearMap.ker (mask (K := K) S) ↔ ∀ i ∈ S, ∀ i' ∈ S, v i = v i' := by
  rw [Submodule.mem_sup]
  constructor
  · rintro ⟨y, hy, z, hz, rfl⟩ i hi i' hi'
    obtain ⟨c, rfl⟩ := Submodule.mem_span_singleton.1 hy
    rw [mem_ker_mask] at hz
    simp [hz i hi, hz i' hi']
  · intro h
    obtain ⟨i₀, hi₀⟩ := hS
    refine ⟨v i₀ • 1, Submodule.mem_span_singleton.2 ⟨_, rfl⟩, v - v i₀ • 1, ?_, by abel⟩
    rw [mem_ker_mask]
    intro i hi
    simp [h i₀ hi₀ i hi]

/-- The three two-coordinate masks of `K³`. -/
def pairMasks : Fin 3 → Finset (Fin 3) := ![{0, 1}, {1, 2}, {0, 2}]

/-- **The instance of part 2.** The constants of `K³` are identified by the three two-coordinate
masks, each injective on them and of rank 2; so `G·(m − k) = 3 ≥ 2 = n − k`. -/
theorem constants_three_masks :
    linearHull (fun j => mask (K := K) (pairMasks j)) (K ∙ (1 : Fin 3 → K)) = K ∙ 1 ∧
      (∀ j, Disjoint (K ∙ (1 : Fin 3 → K)) (LinearMap.ker (mask (K := K) (pairMasks j)))) ∧
      (∀ j, finrank K ↥(LinearMap.range (mask (K := K) (pairMasks j))) = 2) ∧
      finrank K ↥(K ∙ (1 : Fin 3 → K)) = 1 ∧ finrank K (Fin 3 → K) = 3 := by
  refine ⟨?_, fun j => ?_, fun j => ?_, finrank_span_singleton (by simp), by simp⟩
  · apply le_antisymm _ (le_iInf fun _ => le_sup_left)
    intro v hv
    have hj : ∀ j, ∀ i ∈ pairMasks j, ∀ i' ∈ pairMasks j, v i = v i' := fun j =>
      (mem_const_sup_ker_mask (by fin_cases j <;> simp [pairMasks]) v).1
        ((Submodule.mem_iInf _).1 hv j)
    have h01 := hj 0 0 (by simp [pairMasks]) 1 (by simp [pairMasks])
    have h02 := hj 2 0 (by simp [pairMasks]) 2 (by simp [pairMasks])
    refine Submodule.mem_span_singleton.2 ⟨v 0, ?_⟩
    ext i
    fin_cases i <;> simp [← h01, ← h02]
  · rw [Submodule.disjoint_def]
    intro x hx hk
    obtain ⟨c, rfl⟩ := Submodule.mem_span_singleton.1 hx
    rw [ker_mask, mem_supported] at hk
    obtain ⟨i, hi⟩ : ∃ i, i ∈ pairMasks j := by
      fin_cases j
      · exact ⟨0, by simp [pairMasks]⟩
      · exact ⟨1, by simp [pairMasks]⟩
      · exact ⟨0, by simp [pairMasks]⟩
    have : c = 0 := by
      have := hk i (by simpa using hi)
      simpa using this
    simp [this]
  · rw [LinearMap.range_eq_top.2 (mask_surjective _), finrank_top,
      Module.finrank_fintype_fun_eq_card, Fintype.card_coe]
    fin_cases j <;> rfl

end Constants

#print axioms mem_hull_iff
#print axioms hull_eq_iInter
#print axioms hull_eq_linearHull
#print axioms private_iff
#print axioms all_private_iff
#print axioms unique_iff
#print axioms iInf_ker_le
#print axioms add_iInf_ker_subset
#print axioms linearHull_of_isEmpty
#print axioms finrank_sup_ker
#print axioms one_piece
#print axioms finrank_iInf
#print axioms finrank_map_of_disjoint
#print axioms piece_eq_top
#print axioms count
#print axioms count_injective
#print axioms identified_count
#print axioms source_conditions
#print axioms mem_ker_mask
#print axioms ker_mask
#print axioms supported_sup
#print axioms iInf_supported
#print axioms mask_surjective
#print axioms finrank_supported
#print axioms supported_le_iff
#print axioms linearHull_masks
#print axioms finrank_linearHull_masks
#print axioms masks_identified_iff
#print axioms card_filter_fin
#print axioms card_two_intervals
#print axioms covered_iff
#print axioms masks_attain
#print axioms mem_const_sup_ker_mask
#print axioms constants_three_masks

end TimeFrequency.UnpairedLinearViews
