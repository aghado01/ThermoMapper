import Enthymemata.TimeFrequency.UnpairedLinearViews
import Mathlib.LinearAlgebra.Isomorphisms
import Mathlib.LinearAlgebra.Matrix.Circulant
import Mathlib.LinearAlgebra.Matrix.ToLin
import Mathlib.Analysis.Normed.Group.Bounded
import Mathlib.Analysis.Normed.Module.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Int.GCD
import Mathlib.Tactic.Module

/-! # Views with one kernel, and symmetries that add nothing

One operator `A` seen through symmetries `T` of the model, as the views `A ∘ T`, carries only what
`A` carries when every `A ∘ T` has the kernel of `A`; the hull of `S` is then `S + ker A`, and no
nonempty bounded model is identified. Differing kernels are not enough: an exchange of two sources
at unequal gains, a two-sample mask under shift, and two sources shifted against each other each
fail to identify. -/

open Set Module

open scoped Pointwise

namespace TimeFrequency.SharedKernelViews

open UnpairedModels UnpairedLinearViews

/-! ### Part 4: one kernel -/

section OneKernel

variable {K : Type*} [Ring K] {V : Type*} [AddCommGroup V] [Module K V] {J : Type*}
  {W : J → Type*} [∀ j, AddCommGroup (W j)] [∀ j, Module K (W j)]
  (A : (j : J) → V →ₗ[K] W j)

/-- **One kernel.** If every view has kernel `N`, the hull of any set `S` is `S + N`. -/
theorem hull_of_shared_kernel [Nonempty J] {N : Submodule K V}
    (hN : ∀ j, LinearMap.ker (A j) = N) (S : Set V) :
    hull (views A) S = S + (N : Set V) := by
  rw [hull_eq_iInter]
  simp only [hN]
  exact iInter_const _

theorem linearHull_of_shared_kernel [Nonempty J] {N : Submodule K V}
    (hN : ∀ j, LinearMap.ker (A j) = N) (X : Submodule K V) : linearHull A X = X ⊔ N := by
  simp only [linearHull, hN]
  exact iInf_const

/-- What one kernel costs: `X ⊔ N = X` exactly when `N ≤ X`. -/
theorem sup_eq_self_iff (X N : Submodule K V) : X ⊔ N = X ↔ N ≤ X := sup_eq_left

end OneKernel

section Equivariant

variable {K : Type*} [Ring K] {V : Type*} [AddCommGroup V] [Module K V]
  {W : Type*} [AddCommGroup W] [Module K W]

/-- **An intertwined view keeps the kernel.** If `A ∘ T = R ∘ A` with `R` injective on the range
of `A`, then `ker (A ∘ T) = ker A`. -/
theorem ker_comp_of_intertwine (A : V →ₗ[K] W) (T : V →ₗ[K] V) (R : W →ₗ[K] W)
    (h : A ∘ₗ T = R ∘ₗ A) (hR : Set.InjOn R (LinearMap.range A)) :
    LinearMap.ker (A ∘ₗ T) = LinearMap.ker A := by
  rw [h]
  ext v
  simp only [LinearMap.mem_ker, LinearMap.comp_apply]
  constructor
  · intro hv
    exact (hR (LinearMap.mem_range_self A v) (LinearMap.mem_range_self A 0)
      (by simp [hv])).trans (map_zero A)
  · intro hv
    rw [hv, map_zero]

/-- **The converse.** For `T` surjective with `ker (A ∘ T) = ker A`, a linear equivalence of the
range of `A` with itself carries `A v` to `A (T v)`. -/
theorem intertwiner_of_ker_eq (A : V →ₗ[K] W) (T : V →ₗ[K] V) (hT : Function.Surjective T)
    (h : LinearMap.ker (A ∘ₗ T) = LinearMap.ker A) :
    ∃ e : LinearMap.range A ≃ₗ[K] LinearMap.range A,
      ∀ v, (e ⟨A v, LinearMap.mem_range_self A v⟩ : W) = A (T v) := by
  have hr : LinearMap.range (A ∘ₗ T) = LinearMap.range A := by
    rw [LinearMap.range_comp, LinearMap.range_eq_top.2 hT, Submodule.map_top]
  refine ⟨A.quotKerEquivRange.symm ≪≫ₗ Submodule.quotEquivOfEq _ _ h.symm ≪≫ₗ
    (A ∘ₗ T).quotKerEquivRange ≪≫ₗ LinearEquiv.ofEq _ _ hr, fun v => ?_⟩
  simp [LinearMap.quotKerEquivRange_symm_apply_image, LinearMap.quotKerEquivRange_apply_mk]

/-- **Symmetries the operator is equivariant under add nothing:** under views `A ∘ T j` with
`A ∘ T j = R j ∘ A`, each `R j` injective on the range, the hull of `S` is `S + ker A`. -/
theorem hull_of_equivariant {J : Type*} [Nonempty J] (A : V →ₗ[K] W) (T : J → V →ₗ[K] V)
    (R : J → W →ₗ[K] W) (h : ∀ j, A ∘ₗ T j = R j ∘ₗ A)
    (hR : ∀ j, Set.InjOn (R j) (LinearMap.range A)) (S : Set V) :
    hull (views fun j => A ∘ₗ T j) S = S + (LinearMap.ker A : Set V) :=
  hull_of_shared_kernel _ (fun j => ker_comp_of_intertwine A (T j) (R j) (h j) (hR j)) S

end Equivariant

section Bounded

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- **A bounded set is not closed under a nonzero subspace.** -/
theorem add_ne_self_of_bounded {S : Set E} (hS : S.Nonempty) (hb : Bornology.IsBounded S)
    {N : Submodule ℝ E} (hN : N ≠ ⊥) : S + (N : Set E) ≠ S := by
  intro h
  obtain ⟨s, hs⟩ := hS
  obtain ⟨u, hu, hu0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hN
  obtain ⟨R, hR⟩ := isBounded_iff_forall_norm_le.1 hb
  have hmem : ∀ t : ℝ, s + t • u ∈ S := fun t => by
    have := Set.add_mem_add hs (show t • u ∈ (N : Set E) from N.smul_mem t hu)
    rwa [h] at this
  have hu' : 0 < ‖u‖ := norm_pos_iff.2 hu0
  have hsR : ‖s‖ ≤ R := hR s hs
  set t := (R + ‖s‖ + 1) / ‖u‖ with ht
  have h1 := hR _ (hmem t)
  have h2 : ‖t • u‖ ≤ ‖s + t • u‖ + ‖s‖ := by
    calc ‖t • u‖ = ‖(s + t • u) - s‖ := by rw [add_sub_cancel_left]
      _ ≤ ‖s + t • u‖ + ‖s‖ := norm_sub_le _ _
  have h3 : ‖t • u‖ = R + ‖s‖ + 1 := by
    rw [norm_smul, Real.norm_eq_abs,
      abs_of_nonneg (div_nonneg (by linarith [norm_nonneg s]) hu'.le),
      div_mul_cancel₀ _ hu'.ne']
  linarith

/-- **An operator with a kernel, seen only through views of one kernel, identifies no nonempty
bounded model**, whatever its dimension. -/
theorem shared_kernel_not_identified {J : Type*} [Nonempty J] {W : J → Type*}
    [∀ j, NormedAddCommGroup (W j)] [∀ j, NormedSpace ℝ (W j)] (A : (j : J) → E →ₗ[ℝ] W j)
    {N : Submodule ℝ E} (hN : ∀ j, LinearMap.ker (A j) = N) (hN0 : N ≠ ⊥) {S : Set E}
    (hS : S.Nonempty) (hb : Bornology.IsBounded S) : hull (views A) S ≠ S := by
  rw [hull_of_shared_kernel A hN]
  exact add_ne_self_of_bounded hS hb hN0

end Bounded

/-! ### Part 5: instances -/

/-! #### The sum of sources under reorderings -/

section Sources

variable {K : Type*} [Field K] {W W' : Type*} [AddCommGroup W] [Module K W] [AddCommGroup W']
  [Module K W'] {ι : Type*} [Fintype ι]

/-- The sum over sources. -/
def sumSources : (ι → W) →ₗ[K] W := ∑ i, LinearMap.proj i

theorem sumSources_apply (v : ι → W) : sumSources (K := K) v = ∑ i, v i := by
  simp [sumSources]

/-- Reindexing the sources by a permutation. -/
def reorder (σ : Equiv.Perm ι) : (ι → W) →ₗ[K] (ι → W) := LinearMap.funLeft K W σ

/-- **The sum forgets the order:** `(B ∘ Σ) ∘ T_σ = B ∘ Σ`. -/
theorem sum_reorder (B : W →ₗ[K] W') (σ : Equiv.Perm ι) :
    (B ∘ₗ sumSources) ∘ₗ reorder σ = B ∘ₗ sumSources (K := K) (ι := ι) := by
  refine LinearMap.ext fun v => ?_
  simp only [LinearMap.comp_apply, sumSources_apply, reorder, LinearMap.funLeft_apply]
  rw [Equiv.sum_comp σ v]

/-- Under any nonempty family of reorderings the hull of `S` is `S + ker (B ∘ Σ)`. -/
theorem hull_reorderings {J : Type*} [Nonempty J] (B : W →ₗ[K] W') (σ : J → Equiv.Perm ι)
    (S : Set (ι → W)) :
    hull (views fun j => (B ∘ₗ sumSources) ∘ₗ reorder (σ j)) S =
      S + (LinearMap.ker (B ∘ₗ sumSources (K := K) (ι := ι)) : Set (ι → W)) :=
  hull_of_shared_kernel _ (fun j => by rw [sum_reorder]) S

/-- **Two sources:** `(s₁ + d, s₂ − d)` is in the hull whenever `(s₁, s₂) ∈ S`. -/
theorem two_sources_shift {J : Type*} (B : W →ₗ[K] W') (σ : J → Equiv.Perm (Fin 2))
    {S : Set (Fin 2 → W)} {s : Fin 2 → W} (hs : s ∈ S) (d : W) :
    ![s 0 + d, s 1 - d] ∈ hull (views fun j => (B ∘ₗ sumSources (K := K)) ∘ₗ reorder (σ j)) S := by
  intro j
  refine ⟨s, hs, ?_⟩
  change ((B ∘ₗ sumSources) ∘ₗ reorder (σ j)) s = ((B ∘ₗ sumSources) ∘ₗ reorder (σ j)) _
  rw [sum_reorder]
  simp only [LinearMap.comp_apply, sumSources_apply, Fin.sum_univ_two, Matrix.cons_val_zero,
    Matrix.cons_val_one]
  congr 1
  abel

end Sources

/-! #### Unequal gains under the exchange -/

section Gains

variable {K : Type*} [Field K] {W : Type*} [AddCommGroup W] [Module K W]

/-- `A (s₁, s₂) = a·s₁ + b·s₂`. -/
def gains (a b : K) : W × W →ₗ[K] W := a • LinearMap.fst K W W + b • LinearMap.snd K W W

theorem gains_apply (a b : K) (p : W × W) : gains a b p = a • p.1 + b • p.2 := rfl

/-- The exchange of the two sources. -/
def swapMap : W × W →ₗ[K] W × W := (LinearEquiv.prodComm K W W).toLinearMap

theorem gains_swap (a b : K) : gains a b ∘ₗ swapMap = gains (W := W) b a := by
  refine LinearMap.ext fun p => ?_
  simp [gains_apply, swapMap, add_comm]

/-- For `a² ≠ b²` the kernels of `A` and `A ∘ swap` are disjoint. -/
theorem gains_disjoint {a b : K} (hab : a ^ 2 ≠ b ^ 2) :
    Disjoint (LinearMap.ker (gains (W := W) a b)) (LinearMap.ker (gains a b ∘ₗ swapMap)) := by
  rw [gains_swap, Submodule.disjoint_def]
  intro p h1 h2
  rw [LinearMap.mem_ker, gains_apply] at h1 h2
  have hab' : a ^ 2 - b ^ 2 ≠ 0 := sub_ne_zero.2 hab
  have e1 : (a ^ 2 - b ^ 2) • p.1 = a • (a • p.1 + b • p.2) - b • (b • p.1 + a • p.2) := by
    module
  have e2 : (a ^ 2 - b ^ 2) • p.2 = a • (b • p.1 + a • p.2) - b • (a • p.1 + b • p.2) := by
    module
  simp only [h1, h2, smul_zero, sub_zero] at e1 e2
  exact Prod.ext ((smul_eq_zero.1 e1).resolve_left hab') ((smul_eq_zero.1 e2).resolve_left hab')

/-- **The exchange keeps the kernel exactly when `a² = b²`.** -/
theorem gains_ker_eq_iff [Nontrivial W] (a b : K) :
    LinearMap.ker (gains (W := W) a b ∘ₗ swapMap) = LinearMap.ker (gains a b) ↔ a ^ 2 = b ^ 2 := by
  constructor
  · intro h
    by_contra hab
    have hd := gains_disjoint (W := W) hab
    rw [h, disjoint_self] at hd
    obtain ⟨w, hw⟩ := exists_ne (0 : W)
    by_cases hb : b = 0
    · have hmem : ((0 : W), w) ∈ LinearMap.ker (gains (W := W) a b) := by
        simp [gains_apply, hb]
      rw [hd] at hmem
      exact hw (congrArg Prod.snd ((Submodule.mem_bot K).1 hmem))
    · have hmem : (b • w, -(a • w)) ∈ LinearMap.ker (gains (W := W) a b) := by
        rw [LinearMap.mem_ker, gains_apply, smul_smul, smul_neg, smul_smul, mul_comm]
        exact add_neg_cancel _
      rw [hd] at hmem
      have := congrArg Prod.fst ((Submodule.mem_bot K).1 hmem)
      exact hw ((smul_eq_zero.1 this).resolve_left hb)
  · intro h
    rw [gains_swap]
    rcases sq_eq_sq_iff_eq_or_eq_neg.1 h with rfl | rfl
    · rfl
    · ext p
      simp only [LinearMap.mem_ker, gains_apply, neg_smul]
      have e : -(b • p.1) + b • p.2 = -(b • p.1 + -(b • p.2)) := by abel
      rw [e, neg_eq_zero]

/-- **No nonzero model is identified by the exchange:** for a subspace on which both `A` and
`A ∘ swap` are injective, `2·k ≤ finrank (hull)`. -/
theorem gains_count [FiniteDimensional K W] (a b : K) (X : Submodule K (W × W))
    (h0 : Disjoint X (LinearMap.ker (gains a b)))
    (h1 : Disjoint X (LinearMap.ker (gains a b ∘ₗ swapMap))) :
    2 * finrank K X ≤ finrank K ↥(linearHull ![gains a b, gains a b ∘ₗ swapMap] X) := by
  have h := count_injective (J := Fin 2) ![gains a b, gains a b ∘ₗ swapMap] X (m := finrank K W)
    (fun j => by fin_cases j; exacts [h0, h1]) (fun j => Submodule.finrank_le _)
  rw [Module.finrank_prod, Fintype.card_fin] at h
  omega

theorem gains_not_identified [FiniteDimensional K W] (a b : K) (X : Submodule K (W × W))
    (h0 : Disjoint X (LinearMap.ker (gains a b)))
    (h1 : Disjoint X (LinearMap.ker (gains a b ∘ₗ swapMap)))
    (hid : linearHull ![gains a b, gains a b ∘ₗ swapMap] X = X) : X = ⊥ := by
  have h := gains_count a b X h0 h1
  rw [hid] at h
  exact Submodule.finrank_eq_zero.1 (by omega)

end Gains

/-! #### Shifts on `ZMod n` -/

section Shift

variable {K : Type*} [Field K] {n : ℕ}

/-- The shift by `j`: `(τ^j v) i = v (i + j)`. -/
def shift (j : ZMod n) : (ZMod n → K) →ₗ[K] (ZMod n → K) := LinearMap.funLeft K K (· + j)

theorem shift_apply (j : ZMod n) (v : ZMod n → K) (i : ZMod n) : shift j v i = v (i + j) := rfl

@[simp] theorem shift_zero (v : ZMod n → K) : shift 0 v = v := by
  funext i
  simp [shift_apply]

theorem shift_shift_neg (j : ZMod n) (v : ZMod n → K) : shift j (shift (-j) v) = v := by
  funext i
  simp [shift_apply]

theorem shift_neg_shift (j : ZMod n) (v : ZMod n → K) : shift (-j) (shift j v) = v := by
  funext i
  simp [shift_apply]

theorem shift_one (j : ZMod n) : shift j (1 : ZMod n → K) = 1 := rfl

theorem shift_injective (j : ZMod n) : Function.Injective (shift (K := K) j) := fun v w h => by
  rw [← shift_neg_shift j v, h, shift_neg_shift]

omit [Field K] in
theorem iter_periodic {v : ZMod n → K} {e : ZMod n} (h : ∀ i, v (i + e) = v i) (q : ℕ)
    (x : ZMod n) : v (x + q • e) = v x := by
  induction q with
  | zero => simp
  | succ q ih => rw [succ_nsmul, ← add_assoc, h, ih]

end Shift

/-! #### A convolution under all shifts -/

section Convolution

variable {K : Type*} [Field K] {n : ℕ} [NeZero n]

/-- The convolution `C`, the map of `Matrix.circulant h`. -/
def circ (h : ZMod n → K) : (ZMod n → K) →ₗ[K] (ZMod n → K) :=
  Matrix.mulVecLin (Matrix.circulant h)

/-- **A convolution commutes with every shift:** `C ∘ τ^j = τ^j ∘ C`. -/
theorem circ_shift (h : ZMod n → K) (j : ZMod n) : circ h ∘ₗ shift j = shift j ∘ₗ circ h := by
  refine LinearMap.ext fun v => funext fun i => ?_
  simp only [LinearMap.comp_apply, circ, Matrix.mulVecLin_apply, Matrix.mulVec, dotProduct,
    Matrix.circulant_apply, shift_apply]
  rw [← Equiv.sum_comp (Equiv.addRight j) (fun k => h (i + j - k) * v k)]
  simp [add_sub_add_right_eq_sub]

theorem ker_circ_shift (h : ZMod n → K) (j : ZMod n) :
    LinearMap.ker (circ h ∘ₗ shift j) = LinearMap.ker (circ h) :=
  ker_comp_of_intertwine (circ h) (shift j) (shift j) (circ_shift h j)
    (shift_injective j).injOn

/-- **Under all shifts the hull of `S` is `S + ker C`.** -/
theorem hull_convolution (h : ZMod n → K) (S : Set (ZMod n → K)) :
    hull (views fun j : ZMod n => circ h ∘ₗ shift j) S =
      S + (LinearMap.ker (circ h) : Set (ZMod n → K)) :=
  hull_of_equivariant (circ h) (fun j => shift j) (fun j => shift j) (circ_shift h)
    (fun j => (shift_injective j).injOn) S

end Convolution

/-! #### A two-sample mask under shift -/

section MaskShift

variable {K : Type*} [Field K] {n : ℕ} [NeZero n]

omit [NeZero n] in
theorem mem_ker_mask_shift (S : Finset (ZMod n)) (j : ZMod n) (z : ZMod n → K) :
    z ∈ LinearMap.ker (mask S ∘ₗ shift j) ↔ ∀ i ∈ S, z (i + j) = 0 := by
  simp [funext_iff, mask, LinearMap.funLeft_apply, shift_apply]

omit [NeZero n] in
theorem mem_const_sup_ker_mask_shift {S : Finset (ZMod n)} (hS : S.Nonempty) (j : ZMod n)
    (v : ZMod n → K) :
    v ∈ (K ∙ (1 : ZMod n → K)) ⊔ LinearMap.ker (mask S ∘ₗ shift j) ↔
      ∀ i ∈ S, ∀ i' ∈ S, v (i + j) = v (i' + j) := by
  rw [Submodule.mem_sup]
  constructor
  · rintro ⟨y, hy, z, hz, rfl⟩ i hi i' hi'
    obtain ⟨c, rfl⟩ := Submodule.mem_span_singleton.1 hy
    rw [mem_ker_mask_shift] at hz
    simp [hz i hi, hz i' hi']
  · intro h
    obtain ⟨i₀, hi₀⟩ := hS
    refine ⟨v (i₀ + j) • 1, Submodule.mem_span_singleton.2 ⟨_, rfl⟩, v - v (i₀ + j) • 1, ?_,
      by abel⟩
    rw [mem_ker_mask_shift]
    intro i hi
    simp [h i hi i₀ hi₀]

omit [NeZero n] in
/-- A mask is injective on the constants. -/
theorem const_disjoint_ker_mask_shift {S : Finset (ZMod n)} (hS : S.Nonempty) (j : ZMod n) :
    Disjoint (K ∙ (1 : ZMod n → K)) (LinearMap.ker (mask S ∘ₗ shift j)) := by
  rw [Submodule.disjoint_def]
  intro x hx hk
  obtain ⟨c, rfl⟩ := Submodule.mem_span_singleton.1 hx
  obtain ⟨i, hi⟩ := hS
  have := (mem_ker_mask_shift S j _).1 hk i hi
  have hc : c = 0 := by simpa using this
  simp [hc]

/-- The views `mask {a, a + d} ∘ τ^j`, for all `j`. -/
def pairShiftViews (a : ZMod n) (d : ℕ) :
    (j : ZMod n) → (ZMod n → K) →ₗ[K] (({a, a + (d : ZMod n)} : Finset (ZMod n)) → K) :=
  fun j => mask {a, a + (d : ZMod n)} ∘ₗ shift j

omit [NeZero n] in
/-- **The hull of the constants** under a two-sample mask and all its shifts is
`{v | ∀ i, v (i + d) = v i}`. -/
theorem mem_linearHull_pair (a : ZMod n) (d : ℕ) (v : ZMod n → K) :
    v ∈ linearHull (pairShiftViews (K := K) a d) (K ∙ 1) ↔ ∀ i, v (i + d) = v i := by
  rw [linearHull, Submodule.mem_iInf]
  simp only [pairShiftViews, mem_const_sup_ker_mask_shift (Finset.insert_nonempty _ _)]
  constructor
  · intro h i
    have := h (i - a) (a + d) (by simp) a (by simp)
    have e1 : a + (d : ZMod n) + (i - a) = i + d := by ring
    have e2 : a + (i - a) = i := by ring
    rwa [e1, e2] at this
  · intro h j i hi i' hi'
    simp only [Finset.mem_insert, Finset.mem_singleton] at hi hi'
    rcases hi with rfl | rfl <;> rcases hi' with rfl | rfl
    · rfl
    · rw [add_right_comm, h]
    · rw [add_right_comm, h]
    · rfl

/-- The hypotheses of the count hold: each view is injective on the constants and of rank at
most `2`. -/
theorem pair_views_hypotheses (a : ZMod n) (d : ℕ) (j : ZMod n) :
    Disjoint (K ∙ (1 : ZMod n → K)) (LinearMap.ker (pairShiftViews (K := K) a d j)) ∧
      finrank K ↥(LinearMap.range (pairShiftViews (K := K) a d j)) ≤ 2 := by
  refine ⟨const_disjoint_ker_mask_shift (Finset.insert_nonempty _ _) j, ?_⟩
  refine (Submodule.finrank_le _).trans ?_
  rw [Module.finrank_fintype_fun_eq_card, Fintype.card_coe]
  exact (Finset.card_insert_le _ _).trans (by simp)

/-- **At `d = 1` the constants are identified**, with `m = 2 = k + 1`. -/
theorem pair_one_identified (a : ZMod n) :
    linearHull (pairShiftViews (K := K) a 1) (K ∙ 1) = K ∙ 1 := by
  apply le_antisymm _ (le_iInf fun _ => le_sup_left)
  intro v hv'
  have hv := (mem_linearHull_pair a 1 v).1 hv'
  rw [Nat.cast_one] at hv
  have key : ∀ m : ℕ, v (m : ZMod n) = v 0 := by
    intro m
    induction m with
    | zero => simp
    | succ m ih => rw [Nat.cast_succ, hv, ih]
  refine Submodule.mem_span_singleton.2 ⟨v 0, funext fun i => ?_⟩
  simp only [Pi.smul_apply, Pi.one_apply, smul_eq_mul, mul_one]
  rw [← ZMod.natCast_zmod_val i, key]

/-- The indicator of the even residues. -/
def evenInd (n : ℕ) : ZMod n → K := fun i => if i.val % 2 = 0 then 1 else 0

/-- **At `d = 2`, for `n` even, the indicator of the even residues is in the hull and is not
constant**, although each view is injective on the constants. -/
theorem pair_two_not_identified (hn : 2 ∣ n) (h2 : 2 ≤ n) (a : ZMod n) :
    evenInd (K := K) n ∈ linearHull (pairShiftViews (K := K) a 2) (K ∙ 1) ∧
      evenInd (K := K) n ∉ K ∙ (1 : ZMod n → K) := by
  constructor
  · rw [mem_linearHull_pair]
    intro i
    have key : ∀ x, (x + 2 % n) % n % 2 = x % 2 := fun x => by
      rw [Nat.mod_mod_of_dvd _ hn, Nat.add_mod, Nat.mod_mod_of_dvd 2 hn]
      simp
    simp only [evenInd, ZMod.val_add, ZMod.val_natCast, key]
  · intro h
    obtain ⟨c, hc⟩ := Submodule.mem_span_singleton.1 h
    have hv1 : (1 : ZMod n).val = 1 := by
      rw [← Nat.cast_one, ZMod.val_natCast, Nat.mod_eq_of_lt (by omega)]
    have h0 : c = 1 := by simpa [evenInd] using congrFun hc 0
    have h1 : c = 0 := by simpa [evenInd, hv1] using congrFun hc 1
    exact one_ne_zero (h0.symm.trans h1)

omit [Field K] in
theorem periodic_gcd (d : ℕ) (v : ZMod n → K) :
    (∀ i, v (i + (d : ZMod n)) = v i) ↔ ∀ i, v (i + (Nat.gcd d n : ZMod n)) = v i := by
  constructor
  · intro h i
    have hb := congrArg (Int.cast : ℤ → ZMod n) (Nat.gcd_eq_gcd_ab d n)
    simp only [Int.cast_add, Int.cast_mul, Int.cast_natCast, ZMod.natCast_self, zero_mul,
      add_zero] at hb
    rw [hb, ← ZMod.natCast_zmod_val ((Nat.gcdA d n : ℤ) : ZMod n), mul_comm, ← nsmul_eq_mul]
    exact iter_periodic h _ i
  · intro h i
    obtain ⟨t, ht⟩ := Nat.gcd_dvd_left d n
    rw [ht, Nat.cast_mul, mul_comm, ← nsmul_eq_mul]
    exact iter_periodic h t i

/-- **The hull of the constants has dimension `gcd(d, n)`**; at `d = 0`, a one-sample mask, it is
`n`. -/
theorem finrank_linearHull_pair (a : ZMod n) (d : ℕ) :
    finrank K ↥(linearHull (pairShiftViews (K := K) a d) (K ∙ 1)) = Nat.gcd d n := by
  have hn : 0 < n := Nat.pos_of_ne_zero (NeZero.ne n)
  have hg0 : 0 < Nat.gcd d n := Nat.gcd_pos_of_pos_right _ hn
  have hgn : Nat.gcd d n ∣ n := Nat.gcd_dvd_right d n
  have hgle : Nat.gcd d n ≤ n := Nat.le_of_dvd hn hgn
  have hmem : ∀ v, v ∈ linearHull (pairShiftViews (K := K) a d) (K ∙ 1) ↔
      ∀ i, v (i + (Nat.gcd d n : ZMod n)) = v i :=
    fun v => (mem_linearHull_pair a d v).trans (periodic_gcd d v)
  let e : ↥(linearHull (pairShiftViews (K := K) a d) (K ∙ 1)) ≃ₗ[K] (Fin (Nat.gcd d n) → K) :=
    { toFun := fun v r => (v : ZMod n → K) ((r : ℕ) : ZMod n)
      map_add' := fun _ _ => rfl
      map_smul' := fun _ _ => rfl
      invFun := fun w => ⟨fun i => w ⟨i.val % Nat.gcd d n, Nat.mod_lt _ hg0⟩,
        (hmem _).2 fun i => congrArg w (Fin.ext (by
          change (i + _).val % _ = i.val % _
          rw [ZMod.val_add, ZMod.val_natCast, Nat.mod_mod_of_dvd _ hgn, Nat.add_mod,
            Nat.mod_mod_of_dvd _ hgn, Nat.mod_self, add_zero, Nat.mod_mod]))⟩
      left_inv := fun v => by
        apply Subtype.ext
        funext i
        have hp := iter_periodic ((hmem v).1 v.2)
        change (v : ZMod n → K) ((i.val % Nat.gcd d n : ℕ) : ZMod n) = (v : ZMod n → K) i
        conv_rhs => rw [← ZMod.natCast_zmod_val i, ← Nat.mod_add_div i.val (Nat.gcd d n)]
        rw [Nat.cast_add, Nat.cast_mul, mul_comm, ← nsmul_eq_mul, hp]
      right_inv := fun w => by
        funext r
        refine congrArg w (Fin.ext ?_)
        change ((r : ℕ) : ZMod n).val % _ = r
        rw [ZMod.val_natCast, Nat.mod_eq_of_lt (lt_of_lt_of_le r.2 hgle),
          Nat.mod_eq_of_lt r.2] }
  rw [e.finrank_eq, Module.finrank_fintype_fun_eq_card, Fintype.card_fin]

end MaskShift

/-! ### Part 6: two sources shifted against each other -/

section Shifted

variable {K : Type*} [Ring K] {W : Type*} [AddCommGroup W] [Module K W] {J : Type*}

/-- The view `(s₁, s₂) ↦ s₁ + T s₂`. -/
def shiftedSum (T : W →ₗ[K] W) : W × W →ₗ[K] W :=
  LinearMap.fst K W W + T ∘ₗ LinearMap.snd K W W

theorem shiftedSum_apply (T : W →ₗ[K] W) (p : W × W) : shiftedSum T p = p.1 + T p.2 := rfl

variable (T : J → W →ₗ[K] W) {X₁ X₂ : Submodule K W}

/-- **The sum forgets which source owned what:** `Y × Y` lies in the hull of `X₁ × X₂`, with
`Y = X₁ ⊔ X₂`. -/
theorem sq_le_linearHull (h₁ : ∀ j, X₁.map (T j) ≤ X₁) (h₂ : ∀ j, X₂.map (T j) = X₂) :
    (X₁ ⊔ X₂).prod (X₁ ⊔ X₂) ≤ linearHull (fun j => shiftedSum (T j)) (X₁.prod X₂) := by
  intro p hp
  rw [linearHull, Submodule.mem_iInf]
  intro j
  rw [← Submodule.comap_map_eq, Submodule.mem_comap, Submodule.mem_map]
  obtain ⟨hp1, hp2⟩ := hp
  have hY : (X₁ ⊔ X₂).map (T j) ≤ X₁ ⊔ X₂ := by
    rw [Submodule.map_sup, h₂ j]
    exact sup_le_sup_right (h₁ j) _
  have hz : p.1 + T j p.2 ∈ X₁ ⊔ X₂ := add_mem hp1 (hY (Submodule.mem_map_of_mem hp2))
  obtain ⟨x₁, hx₁, u, hu, hsum⟩ := Submodule.mem_sup.1 hz
  rw [← h₂ j] at hu
  obtain ⟨x₂, hx₂, rfl⟩ := hu
  exact ⟨(x₁, x₂), ⟨hx₁, hx₂⟩, by rw [shiftedSum_apply, shiftedSum_apply, hsum]⟩

/-- **An identified model has `X₁ = X₂`.** -/
theorem identified_eq (h₁ : ∀ j, X₁.map (T j) ≤ X₁) (h₂ : ∀ j, X₂.map (T j) = X₂)
    (hid : linearHull (fun j => shiftedSum (T j)) (X₁.prod X₂) = X₁.prod X₂) : X₁ = X₂ := by
  have h := sq_le_linearHull T h₁ h₂
  rw [hid] at h
  have hY1 : X₁ ⊔ X₂ ≤ X₁ := fun y hy => (h (x := (y, y)) ⟨hy, hy⟩).1
  have hY2 : X₁ ⊔ X₂ ≤ X₂ := fun y hy => (h (x := (y, y)) ⟨hy, hy⟩).2
  exact le_antisymm (le_sup_left.trans hY2) (le_sup_right.trans hY1)

/-- **A view injective on the model makes the sources disjoint.** -/
theorem disjoint_of_injective (h₂ : ∀ j, X₂.map (T j) = X₂) {j : J}
    (hj : Disjoint (X₁.prod X₂) (LinearMap.ker (shiftedSum (T j)))) : Disjoint X₁ X₂ := by
  rw [Submodule.disjoint_def] at hj ⊢
  intro x hx1 hx2
  rw [← h₂ j] at hx2
  obtain ⟨x₂, hx₂, hT⟩ := hx2
  have h0 := hj (-x, x₂) ⟨X₁.neg_mem hx1, hx₂⟩ (by
    rw [LinearMap.mem_ker, shiftedSum_apply, hT, neg_add_cancel])
  simpa using congrArg Prod.fst h0

/-- **Identified and recoverable together only for the zero model.** -/
theorem identified_injective_bot (h₁ : ∀ j, X₁.map (T j) ≤ X₁) (h₂ : ∀ j, X₂.map (T j) = X₂)
    (hid : linearHull (fun j => shiftedSum (T j)) (X₁.prod X₂) = X₁.prod X₂) {j : J}
    (hj : Disjoint (X₁.prod X₂) (LinearMap.ker (shiftedSum (T j)))) : X₁ = ⊥ ∧ X₂ = ⊥ := by
  have he := identified_eq T h₁ h₂ hid
  have hd := disjoint_of_injective T h₂ hj
  rw [he, disjoint_self] at hd
  exact ⟨he.trans hd, hd⟩

end Shifted

section ShiftedWitness

variable {K : Type*} [Field K] {W : Type*} [AddCommGroup W] [Module K W]

/-- The views `T ∈ {id, −id}`. -/
def plusMinus : Fin 2 → W →ₗ[K] W := ![LinearMap.id, -LinearMap.id]

/-- **The hypotheses of the fourth bullet hold:** over characteristic not `2`, the views
`s₁ + s₂` and `s₁ − s₂` identify the zero model and are injective on it. -/
theorem zero_model_witness (h2 : (2 : K) ≠ 0) :
    (∀ j, (⊥ : Submodule K W).map (plusMinus j) ≤ ⊥) ∧
      (∀ j, (⊥ : Submodule K W).map (plusMinus j) = ⊥) ∧
      linearHull (fun j => shiftedSum (plusMinus (K := K) (W := W) j))
          ((⊥ : Submodule K W).prod ⊥) = (⊥ : Submodule K W).prod ⊥ ∧
      Disjoint ((⊥ : Submodule K W).prod ⊥)
        (LinearMap.ker (shiftedSum (plusMinus (K := K) (W := W) 0))) := by
  refine ⟨fun j => by rw [Submodule.map_bot], fun j => Submodule.map_bot _, ?_, ?_⟩
  · rw [Submodule.prod_bot]
    refine le_antisymm (fun p hp => ?_) bot_le
    have h0 := (Submodule.mem_iInf _).1 hp 0
    have h1 := (Submodule.mem_iInf _).1 hp 1
    rw [bot_sup_eq, LinearMap.mem_ker, shiftedSum_apply] at h0 h1
    simp only [plusMinus, Matrix.cons_val_zero, Matrix.cons_val_one, LinearMap.id_apply,
      LinearMap.neg_apply] at h0 h1
    have e1 : (2 : K) • p.1 = (p.1 + p.2) + (p.1 + -p.2) := by module
    have e2 : (2 : K) • p.2 = (p.1 + p.2) - (p.1 + -p.2) := by module
    rw [h0, h1, add_zero] at e1
    rw [h0, h1, sub_zero] at e2
    rw [Submodule.mem_bot]
    exact Prod.ext ((smul_eq_zero.1 e1).resolve_left h2) ((smul_eq_zero.1 e2).resolve_left h2)
  · rw [Submodule.prod_bot]
    exact disjoint_bot_left

end ShiftedWitness

/-! #### Under all cyclic shifts the hull is exact -/

section CyclicShifts

variable {K : Type*} [Field K] {n : ℕ} [NeZero n]

omit [NeZero n] in
theorem shift_map_eq {X : Submodule K (ZMod n → K)} (hX : ∀ j, X.map (shift j) ≤ X)
    (j : ZMod n) : X.map (shift j) = X := by
  refine le_antisymm (hX j) fun x hx => ?_
  exact ⟨shift (-j) x, hX (-j) (Submodule.mem_map_of_mem hx), shift_shift_neg j x⟩

/-- **The exact hull under all cyclic shifts:** for shift-invariant `X₁, X₂` and `n` invertible,
the hull of `X₁ × X₂` is `(Y × Y) ⊔ span {(1, −1)}`. -/
theorem hull_cyclic (hn : (n : K) ≠ 0) {X₁ X₂ : Submodule K (ZMod n → K)}
    (h₁ : ∀ j, X₁.map (shift j) ≤ X₁) (h₂ : ∀ j, X₂.map (shift j) ≤ X₂) :
    linearHull (fun j : ZMod n => shiftedSum (shift (K := K) j)) (X₁.prod X₂) =
      (X₁ ⊔ X₂).prod (X₁ ⊔ X₂) ⊔ K ∙ ((1 : ZMod n → K), -(1 : ZMod n → K)) := by
  apply le_antisymm
  · intro p hp
    have hz : ∀ j, p.1 + shift j p.2 ∈ X₁ ⊔ X₂ := by
      intro j
      have := (Submodule.mem_iInf _).1 hp j
      rw [← Submodule.comap_map_eq, Submodule.mem_comap, Submodule.mem_map] at this
      obtain ⟨q, ⟨hq1, hq2⟩, hq⟩ := this
      rw [shiftedSum_apply, shiftedSum_apply] at hq
      rw [← hq]
      exact add_mem (Submodule.mem_sup_left hq1)
        (Submodule.mem_sup_right (h₂ j (Submodule.mem_map_of_mem hq2)))
    have hd : ∀ j, shift j p.2 - p.2 ∈ X₁ ⊔ X₂ := fun j => by
      have := (X₁ ⊔ X₂).sub_mem (hz j) (hz 0)
      rw [shift_zero] at this
      convert this using 1
      abel
    have hsum := (X₁ ⊔ X₂).sum_mem fun j (_ : j ∈ Finset.univ) => hd j
    have heq : ∑ j, (shift j p.2 - p.2) = (∑ i, p.2 i) • (1 : ZMod n → K) - (n : K) • p.2 := by
      rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, ZMod.card,
        ← Nat.cast_smul_eq_nsmul K]
      congr 1
      funext i
      simp only [Finset.sum_apply, shift_apply, Pi.smul_apply, Pi.one_apply, smul_eq_mul, mul_one]
      exact Equiv.sum_comp (Equiv.addLeft i) p.2
    rw [heq] at hsum
    set μ := (n : K)⁻¹ * ∑ i, p.2 i with hμ
    have hy : μ • (1 : ZMod n → K) - p.2 ∈ X₁ ⊔ X₂ := by
      have := (X₁ ⊔ X₂).smul_mem (n : K)⁻¹ hsum
      rwa [smul_sub, smul_smul, smul_smul, inv_mul_cancel₀ hn, one_smul] at this
    refine Submodule.mem_sup.2 ⟨(p.1 + p.2 + (μ • 1 - p.2), -(μ • 1 - p.2)),
      ⟨(X₁ ⊔ X₂).add_mem (by simpa using hz 0) hy, (X₁ ⊔ X₂).neg_mem hy⟩, (-μ) • (1, -1),
      Submodule.smul_mem _ _ (Submodule.mem_span_singleton_self _), ?_⟩
    refine Prod.ext ?_ ?_ <;>
      simp only [Prod.fst_add, Prod.snd_add, Prod.smul_fst, Prod.smul_snd] <;> module
  · refine sup_le (sq_le_linearHull _ h₁ (fun j => shift_map_eq h₂ j)) ?_
    rw [Submodule.span_singleton_le_iff_mem, linearHull, Submodule.mem_iInf]
    intro j
    apply Submodule.mem_sup_right
    rw [LinearMap.mem_ker, shiftedSum_apply, map_neg, shift_one, add_neg_cancel]

end CyclicShifts

#print axioms hull_of_shared_kernel
#print axioms linearHull_of_shared_kernel
#print axioms sup_eq_self_iff
#print axioms ker_comp_of_intertwine
#print axioms intertwiner_of_ker_eq
#print axioms hull_of_equivariant
#print axioms add_ne_self_of_bounded
#print axioms shared_kernel_not_identified
#print axioms sumSources_apply
#print axioms sum_reorder
#print axioms hull_reorderings
#print axioms two_sources_shift
#print axioms gains_apply
#print axioms gains_swap
#print axioms gains_disjoint
#print axioms gains_ker_eq_iff
#print axioms gains_count
#print axioms gains_not_identified
#print axioms shift_apply
#print axioms shift_shift_neg
#print axioms shift_neg_shift
#print axioms shift_one
#print axioms shift_injective
#print axioms iter_periodic
#print axioms circ_shift
#print axioms ker_circ_shift
#print axioms hull_convolution
#print axioms mem_ker_mask_shift
#print axioms mem_const_sup_ker_mask_shift
#print axioms const_disjoint_ker_mask_shift
#print axioms mem_linearHull_pair
#print axioms pair_views_hypotheses
#print axioms pair_one_identified
#print axioms pair_two_not_identified
#print axioms periodic_gcd
#print axioms finrank_linearHull_pair
#print axioms shiftedSum_apply
#print axioms sq_le_linearHull
#print axioms identified_eq
#print axioms disjoint_of_injective
#print axioms identified_injective_bot
#print axioms zero_model_witness
#print axioms shift_map_eq
#print axioms hull_cyclic

end TimeFrequency.SharedKernelViews
