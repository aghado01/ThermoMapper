import Enthymemata.GenerativePrior.IsometryCondition
import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.LinearAlgebra.Basis.VectorSpace

/-!
# Whitened rows act as the projector onto the row space (S37)

Foucart and Rauhut 2013, chapter 12 notes: preconditioning `B = D·A` with `D` invertible keeps the
null space of `A`. Here a whitening of `A` is a map `W = M∘A`, with `M` injective on the range of
`A`, whose rows are orthonormal (`W∘W* = I`).

* `OrthonormalRows.adjoint_comp_apply`, `OrthonormalRows.norm_eq`, `OrthonormalRows.inner_eq`:
  `W*∘W` is the orthogonal projection `P` onto `(ker W)ᗮ`, `‖Wx‖ = ‖Px‖` and `⟨Wx, Wy⟩ = ⟨Px, y⟩`.
* `ker_eq_of_factor`: `ker (M∘A) = ker A` when `M` is injective on the range of `A`.
  `whitening_unique`: any two whitenings of `A` have the same norms and inner products, both
  given by the projection onto `(ker A)ᗮ`. `exists_whitening`: every `A` has one.
* `scale_iff`: some `g > 0` has `(1 − ε)g ≤ a` and `b ≤ (1 + ε)g` exactly when
  `b − a ≤ ε(b + a)`.
* `whitening_distortion`: on a finite set of nonzero vectors, the least `ε` under one scale is
  `(b − a)/(b + a)` for the extreme values `a, b` of `‖Pv‖²/‖v‖²`. It is `0` on `(ker A)ᗮ`, and
  no `ε < 1` serves once the set meets `ker A`.
-/

open RealInnerProductSpace LinearMap Submodule

namespace GenerativePrior

variable {E F F' F₁ F₂ : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [FiniteDimensional ℝ E] [NormedAddCommGroup F] [InnerProductSpace ℝ F]
  [NormedAddCommGroup F'] [InnerProductSpace ℝ F'] [FiniteDimensional ℝ F']
  [NormedAddCommGroup F₁] [InnerProductSpace ℝ F₁] [FiniteDimensional ℝ F₁]
  [NormedAddCommGroup F₂] [InnerProductSpace ℝ F₂] [FiniteDimensional ℝ F₂]

/-- `W` has orthonormal rows: `W∘W* = I`. -/
def OrthonormalRows (W : E →ₗ[ℝ] F') : Prop := W ∘ₗ adjoint W = LinearMap.id

theorem OrthonormalRows.apply {W : E →ₗ[ℝ] F'} (hW : OrthonormalRows W) (y : F') :
    W (adjoint W y) = y := by
  have := congrArg (fun f : F' →ₗ[ℝ] F' => f y) hW
  simpa using this

/-- `W*∘W` is the orthogonal projection onto `Kᗮ` for `K = ker W`. -/
theorem OrthonormalRows.adjoint_comp_apply' {W : E →ₗ[ℝ] F'} (hW : OrthonormalRows W)
    {K : Submodule ℝ E} (hK : ker W = K) (x : E) : adjoint W (W x) = Kᗮ.starProjection x := by
  subst hK
  symm
  refine eq_starProjection_of_mem_of_inner_eq_zero ?_ ?_
  · rw [mem_orthogonal]
    intro u hu
    rw [adjoint_inner_right, mem_ker.1 hu, inner_zero_left]
  · intro w hw
    have hk : x - adjoint W (W x) ∈ ker W := by
      rw [mem_ker, map_sub, hW.apply, sub_self]
    exact inner_right_of_mem_orthogonal hk hw

/-- **S37, orthonormal rows.** `P = W*∘W` is the orthogonal projection onto `(ker W)ᗮ`. -/
theorem OrthonormalRows.adjoint_comp_apply {W : E →ₗ[ℝ] F'} (hW : OrthonormalRows W) (x : E) :
    adjoint W (W x) = (ker W)ᗮ.starProjection x :=
  hW.adjoint_comp_apply' rfl x

theorem OrthonormalRows.norm_eq' {W : E →ₗ[ℝ] F'} (hW : OrthonormalRows W) {K : Submodule ℝ E}
    (hK : ker W = K) (x : E) : ‖W x‖ = ‖Kᗮ.starProjection x‖ := by
  rw [← hW.adjoint_comp_apply' hK]
  have h : ‖adjoint W (W x)‖ ^ 2 = ‖W x‖ ^ 2 := by
    rw [← real_inner_self_eq_norm_sq, ← real_inner_self_eq_norm_sq, adjoint_inner_left, hW.apply]
  exact (pow_left_inj₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 h.symm

theorem OrthonormalRows.inner_eq' {W : E →ₗ[ℝ] F'} (hW : OrthonormalRows W) {K : Submodule ℝ E}
    (hK : ker W = K) (x y : E) : ⟪W x, W y⟫ = ⟪Kᗮ.starProjection x, y⟫ := by
  rw [← hW.adjoint_comp_apply' hK, adjoint_inner_left]

/-- **S37, orthonormal rows.** `‖Wx‖ = ‖Px‖` and `⟨Wx, Wy⟩ = ⟨Px, y⟩`. -/
theorem OrthonormalRows.norm_eq {W : E →ₗ[ℝ] F'} (hW : OrthonormalRows W) (x : E) :
    ‖W x‖ = ‖(ker W)ᗮ.starProjection x‖ :=
  hW.norm_eq' rfl x

theorem OrthonormalRows.inner_eq {W : E →ₗ[ℝ] F'} (hW : OrthonormalRows W) (x y : E) :
    ⟪W x, W y⟫ = ⟪(ker W)ᗮ.starProjection x, y⟫ :=
  hW.inner_eq' rfl x y

omit [FiniteDimensional ℝ E] [FiniteDimensional ℝ F'] in
/-- **S37, whitening keeps the kernel.** `ker (M∘A) = ker A` when `M` is injective on the range
of `A`. -/
theorem ker_eq_of_factor {A : E →ₗ[ℝ] F} {W : E →ₗ[ℝ] F'} {M : F →ₗ[ℝ] F'} (hWM : W = M ∘ₗ A)
    (hM : Set.InjOn M (Set.range A)) : ker W = ker A := by
  ext x
  simp only [mem_ker, hWM, comp_apply]
  constructor
  · intro h
    exact hM ⟨x, rfl⟩ ⟨0, map_zero A⟩ (by rw [h, map_zero])
  · intro h
    rw [h, map_zero]

/-- `W` is a whitening of `A`: `W = M∘A` with `M` injective on the range of `A`, and `W` has
orthonormal rows. -/
structure IsWhitening (A : E →ₗ[ℝ] F) (W : E →ₗ[ℝ] F') : Prop where
  factor : ∃ M : F →ₗ[ℝ] F', W = M ∘ₗ A ∧ Set.InjOn M (Set.range A)
  rows : OrthonormalRows W

theorem IsWhitening.ker_eq {A : E →ₗ[ℝ] F} {W : E →ₗ[ℝ] F'} (h : IsWhitening A W) :
    ker W = ker A := by
  obtain ⟨M, hWM, hM⟩ := h.factor
  exact ker_eq_of_factor hWM hM

theorem IsWhitening.norm_eq {A : E →ₗ[ℝ] F} {W : E →ₗ[ℝ] F'} (h : IsWhitening A W) (x : E) :
    ‖W x‖ = ‖(ker A)ᗮ.starProjection x‖ :=
  h.rows.norm_eq' h.ker_eq x

theorem IsWhitening.inner_eq {A : E →ₗ[ℝ] F} {W : E →ₗ[ℝ] F'} (h : IsWhitening A W) (x y : E) :
    ⟪W x, W y⟫ = ⟪(ker A)ᗮ.starProjection x, y⟫ :=
  h.rows.inner_eq' h.ker_eq x y

/-- **S37, any two whitenings agree.** Their norms and inner products coincide, both given by the
projection onto `(ker A)ᗮ`. -/
theorem whitening_unique {A : E →ₗ[ℝ] F} {W₁ : E →ₗ[ℝ] F₁} {W₂ : E →ₗ[ℝ] F₂}
    (h₁ : IsWhitening A W₁) (h₂ : IsWhitening A W₂) (x y : E) :
    ‖W₁ x‖ = ‖W₂ x‖ ∧ ⟪W₁ x, W₁ y⟫ = ⟪W₂ x, W₂ y⟫ :=
  ⟨by rw [h₁.norm_eq, h₂.norm_eq], by rw [h₁.inner_eq, h₂.inner_eq]⟩

/-- **S37, existence.** The orthogonal projection onto `(ker A)ᗮ`, as a map onto that subspace,
is a whitening of `A`. -/
theorem exists_whitening (A : E →ₗ[ℝ] F) :
    IsWhitening A ((ker A)ᗮ.orthogonalProjectionOnto : E →L[ℝ] (ker A)ᗮ).toLinearMap := by
  set K := (ker A)ᗮ with hK
  set W : E →ₗ[ℝ] K := (K.orthogonalProjectionOnto : E →L[ℝ] K).toLinearMap with hW
  have hWx : ∀ x, (W x : E) = K.starProjection x := fun x => (starProjection_apply K x).symm
  -- `A` agrees with `A∘P`, since `x − Px ∈ Kᗮ = ker A`
  have hAP : ∀ x, A x = A (W x) := by
    intro x
    have hKK : Kᗮ = ker A := by
      rw [hK]
      exact orthogonal_orthogonal (ker A)
    have hmem : x - (W x : E) ∈ ker A := by
      have h := sub_starProjection_mem_orthogonal (K := K) x
      rw [hKK] at h
      rw [hWx]
      exact h
    rw [mem_ker, map_sub, sub_eq_zero] at hmem
    exact hmem
  have hinj : ker (A ∘ₗ K.subtype) = ⊥ := by
    rw [eq_bot_iff]
    intro k hk
    rw [mem_ker, comp_apply, subtype_apply] at hk
    have h1 : (k : E) ∈ ker A := hk
    have h2 : (k : E) ∈ K := k.2
    have : (k : E) = 0 := by
      have := inner_right_of_mem_orthogonal h1 h2
      rwa [real_inner_self_eq_norm_sq, sq_eq_zero_iff, norm_eq_zero] at this
    rw [mem_bot]
    exact Subtype.ext this
  obtain ⟨g, hg⟩ := (A ∘ₗ K.subtype).exists_leftInverse_of_injective hinj
  have hgA : ∀ x, g (A x) = W x := by
    intro x
    have := congrArg (fun f : K →ₗ[ℝ] K => f (W x)) hg
    simp only [comp_apply, subtype_apply, id_apply] at this
    rw [hAP x]
    exact this
  refine ⟨⟨g, ?_, ?_⟩, ?_⟩
  · ext x
    exact (congrArg Subtype.val (hgA x)).symm
  · rintro _ ⟨x, rfl⟩ _ ⟨y, rfl⟩ hxy
    rw [hgA, hgA] at hxy
    rw [hAP x, hAP y, hxy]
  · have hadj : adjoint W = K.subtype := by
      symm
      rw [eq_adjoint_iff]
      intro k x
      rw [subtype_apply, Submodule.coe_inner, hWx, ← inner_starProjection_left_eq_right,
        starProjection_eq_self_iff.2 k.2]
    ext k
    rw [comp_apply, hadj, subtype_apply, id_apply]
    exact congrArg Subtype.val (orthogonalProjectionOnto_mem_subspace_eq_self k)

/-! ### Distortion -/

/-- **S37, scale arithmetic.** For `0 ≤ a ≤ b`, `0 < b` and `0 ≤ ε < 1`, some `g > 0` has
`(1 − ε)g ≤ a` and `b ≤ (1 + ε)g` exactly when `b − a ≤ ε(b + a)`. -/
theorem scale_iff {a b ε : ℝ} (ha : 0 ≤ a) (hb : 0 < b) (hε0 : 0 ≤ ε) (hε1 : ε < 1) :
    (∃ g > 0, (1 - ε) * g ≤ a ∧ b ≤ (1 + ε) * g) ↔ b - a ≤ ε * (b + a) := by
  constructor
  · rintro ⟨g, hg, h1, h2⟩
    nlinarith [mul_le_mul_of_nonneg_left h2 (show 0 ≤ 1 - ε by linarith),
      mul_le_mul_of_nonneg_left h1 (show 0 ≤ 1 + ε by linarith)]
  · intro h
    exact ⟨(a + b) / 2, by linarith, by nlinarith, by nlinarith⟩

/-- The fraction of `v`'s energy inside the row space of `A`. -/
noncomputable def rowFraction (A : E →ₗ[ℝ] F) (v : E) : ℝ :=
  ‖(ker A)ᗮ.starProjection v‖ ^ 2 / ‖v‖ ^ 2

theorem rowFraction_nonneg (A : E →ₗ[ℝ] F) (v : E) : 0 ≤ rowFraction A v :=
  div_nonneg (sq_nonneg _) (sq_nonneg _)

/-- **S37, distortion on a finite set.** For a whitening `W` of `A` and a finite nonempty set `S`
of nonzero vectors, with `a` and `b` the least and greatest value of `‖Pv‖²/‖v‖²` on `S` and
`b > 0`: for `0 ≤ ε < 1`, some `g > 0` has `(1 − ε)g‖v‖² ≤ ‖Wv‖² ≤ (1 + ε)g‖v‖²` on `S` exactly
when `ε ≥ (b − a)/(b + a)`. -/
theorem whitening_distortion {A : E →ₗ[ℝ] F} {W : E →ₗ[ℝ] F'} (hW : IsWhitening A W)
    (S : Finset E) (hS : S.Nonempty) (h0 : ∀ v ∈ S, v ≠ 0)
    (hb : 0 < S.sup' hS (rowFraction A)) {ε : ℝ} (hε0 : 0 ≤ ε) (hε1 : ε < 1) :
    (∃ g > 0, ∀ v ∈ S, (1 - ε) * g * ‖v‖ ^ 2 ≤ ‖W v‖ ^ 2 ∧ ‖W v‖ ^ 2 ≤ (1 + ε) * g * ‖v‖ ^ 2) ↔
      (S.sup' hS (rowFraction A) - S.inf' hS (rowFraction A)) /
        (S.sup' hS (rowFraction A) + S.inf' hS (rowFraction A)) ≤ ε := by
  set a := S.inf' hS (rowFraction A) with ha_def
  set b := S.sup' hS (rowFraction A) with hb_def
  have ha : 0 ≤ a := (Finset.le_inf'_iff hS _).2 fun v _ => rowFraction_nonneg A v
  have hW2 : ∀ v ∈ S, ‖W v‖ ^ 2 = rowFraction A v * ‖v‖ ^ 2 := by
    intro v hv
    have hv2 : 0 < ‖v‖ ^ 2 := by
      have := norm_pos_iff.2 (h0 v hv)
      positivity
    rw [hW.norm_eq, rowFraction, div_mul_cancel₀ _ hv2.ne']
  have hper : ∀ g : ℝ, (∀ v ∈ S, (1 - ε) * g * ‖v‖ ^ 2 ≤ ‖W v‖ ^ 2 ∧
      ‖W v‖ ^ 2 ≤ (1 + ε) * g * ‖v‖ ^ 2) ↔ ((1 - ε) * g ≤ a ∧ b ≤ (1 + ε) * g) := by
    intro g
    rw [ha_def, hb_def, Finset.le_inf'_iff, Finset.sup'_le_iff]
    constructor
    · intro h
      refine ⟨fun v hv => ?_, fun v hv => ?_⟩
      · have hv2 : 0 < ‖v‖ ^ 2 := by
          have := norm_pos_iff.2 (h0 v hv)
          positivity
        have := (h v hv).1
        rw [hW2 v hv] at this
        exact le_of_mul_le_mul_right this hv2
      · have hv2 : 0 < ‖v‖ ^ 2 := by
          have := norm_pos_iff.2 (h0 v hv)
          positivity
        have := (h v hv).2
        rw [hW2 v hv] at this
        exact le_of_mul_le_mul_right this hv2
    · rintro ⟨h1, h2⟩ v hv
      rw [hW2 v hv]
      exact ⟨mul_le_mul_of_nonneg_right (h1 v hv) (sq_nonneg _),
        mul_le_mul_of_nonneg_right (h2 v hv) (sq_nonneg _)⟩
  have hab : 0 < b + a := by linarith
  rw [div_le_iff₀ hab, ← scale_iff ha hb hε0 hε1]
  exact exists_congr fun g => and_congr_right fun _ => hper g

/-- **S37.** On `(ker A)ᗮ` the whitening is an isometry: `ε = 0` serves with `g = 1`. -/
theorem whitening_distortion_rowSpace {A : E →ₗ[ℝ] F} {W : E →ₗ[ℝ] F'} (hW : IsWhitening A W)
    {S : Set E} (hS : S ⊆ (ker A)ᗮ) :
    ∃ g > 0, ∀ v ∈ S, (1 - 0) * g * ‖v‖ ^ 2 ≤ ‖W v‖ ^ 2 ∧ ‖W v‖ ^ 2 ≤ (1 + 0) * g * ‖v‖ ^ 2 := by
  refine ⟨1, one_pos, fun v hv => ?_⟩
  rw [hW.norm_eq, starProjection_eq_self_iff.2 (hS hv)]
  constructor <;> linarith

/-- **S37.** Once `S` meets `ker A` (at a nonzero vector), no `ε < 1` serves. -/
theorem whitening_distortion_kernel {A : E →ₗ[ℝ] F} {W : E →ₗ[ℝ] F'} (hW : IsWhitening A W)
    {S : Set E} {v : E} (hvS : v ∈ S) (hv : v ≠ 0) (hvA : A v = 0) {ε : ℝ} (hε1 : ε < 1) :
    ¬ ∃ g > 0, ∀ v ∈ S, (1 - ε) * g * ‖v‖ ^ 2 ≤ ‖W v‖ ^ 2 ∧
      ‖W v‖ ^ 2 ≤ (1 + ε) * g * ‖v‖ ^ 2 := by
  rintro ⟨g, hg, h⟩
  have h1 := (h v hvS).1
  have hP : (ker A)ᗮ.starProjection v = 0 := by
    rw [starProjection_apply_eq_zero_iff, orthogonal_orthogonal]
    exact hvA
  rw [hW.norm_eq, hP, norm_zero] at h1
  have := norm_pos_iff.2 hv
  have : 0 < (1 - ε) * g * ‖v‖ ^ 2 := by
    have : 0 < 1 - ε := by linarith
    positivity
  norm_num at h1
  linarith

/-! ### A witness in `ℝ³` -/

/-- The raw rows `e₁, e₁, e₂` on `ℝ³`. -/
noncomputable def rawRows : EuclideanSpace ℝ (Fin 3) →ₗ[ℝ] EuclideanSpace ℝ (Fin 3) where
  toFun x := WithLp.toLp 2 ![x 0, x 0, x 1]
  map_add' x y := by
    ext i
    fin_cases i <;> simp
  map_smul' c x := by
    ext i
    fin_cases i <;> simp

/-- The whitened rows `e₁, e₂`. -/
noncomputable def whiteRows : EuclideanSpace ℝ (Fin 3) →ₗ[ℝ] EuclideanSpace ℝ (Fin 2) where
  toFun x := WithLp.toLp 2 ![x 0, x 1]
  map_add' x y := by
    ext i
    fin_cases i <;> simp
  map_smul' c x := by
    ext i
    fin_cases i <;> simp

/-- Its adjoint. -/
noncomputable def whiteCols : EuclideanSpace ℝ (Fin 2) →ₗ[ℝ] EuclideanSpace ℝ (Fin 3) where
  toFun y := WithLp.toLp 2 ![y 0, y 1, 0]
  map_add' x y := by
    ext i
    fin_cases i <;> simp
  map_smul' c x := by
    ext i
    fin_cases i <;> simp

/-- The map `M` with `whiteRows = M ∘ rawRows`. -/
noncomputable def mixRows : EuclideanSpace ℝ (Fin 3) →ₗ[ℝ] EuclideanSpace ℝ (Fin 2) where
  toFun y := WithLp.toLp 2 ![y 0, y 2]
  map_add' x y := by
    ext i
    fin_cases i <;> simp
  map_smul' c x := by
    ext i
    fin_cases i <;> simp

theorem whiteRows_isWhitening : IsWhitening rawRows whiteRows := by
  have hadj : adjoint whiteRows = whiteCols := by
    symm
    rw [eq_adjoint_iff]
    intro y x
    simp [whiteCols, whiteRows, PiLp.inner_apply, Fin.sum_univ_three, Fin.sum_univ_two]
  refine ⟨⟨mixRows, ?_, ?_⟩, ?_⟩
  · ext x i
    fin_cases i <;> simp [mixRows, rawRows, whiteRows]
  · rintro _ ⟨x, rfl⟩ _ ⟨y, rfl⟩ hxy
    have h0 := congrArg (fun z : EuclideanSpace ℝ (Fin 2) => z 0) hxy
    have h1 := congrArg (fun z : EuclideanSpace ℝ (Fin 2) => z 1) hxy
    simp [mixRows, rawRows] at h0 h1
    ext i
    fin_cases i <;> simp [rawRows, h0, h1]
  · unfold OrthonormalRows
    rw [hadj]
    ext y i
    fin_cases i <;> simp [whiteRows, whiteCols]

theorem norm_sq_three (x : EuclideanSpace ℝ (Fin 3)) : ‖x‖ ^ 2 = x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 := by
  rw [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_three]

theorem norm_sq_two (x : EuclideanSpace ℝ (Fin 2)) : ‖x‖ ^ 2 = x 0 ^ 2 + x 1 ^ 2 := by
  rw [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_two]

/-- **S37, the witness.** On `S = {e₁, e₂}` the raw rows give `‖Ae₁‖² = 2` and `‖Ae₂‖² = 1`, so
one scale serves exactly when `ε ≥ 1/3`; the whitened rows serve with `ε = 0`. -/
theorem whitening_witness :
    (∀ ε : ℝ, 0 ≤ ε → ε < 1 →
      ((∃ g > 0, ∀ v ∈ ({EuclideanSpace.single 0 1, EuclideanSpace.single 1 1} :
          Set (EuclideanSpace ℝ (Fin 3))),
        (1 - ε) * g * ‖v‖ ^ 2 ≤ ‖rawRows v‖ ^ 2 ∧ ‖rawRows v‖ ^ 2 ≤ (1 + ε) * g * ‖v‖ ^ 2) ↔
        1 / 3 ≤ ε)) ∧
      ∃ g > 0, ∀ v ∈ ({EuclideanSpace.single 0 1, EuclideanSpace.single 1 1} :
          Set (EuclideanSpace ℝ (Fin 3))),
        (1 - 0) * g * ‖v‖ ^ 2 ≤ ‖whiteRows v‖ ^ 2 ∧ ‖whiteRows v‖ ^ 2 ≤ (1 + 0) * g * ‖v‖ ^ 2 := by
  have n0 : ‖(EuclideanSpace.single 0 1 : EuclideanSpace ℝ (Fin 3))‖ ^ 2 = 1 := by
    rw [norm_sq_three]; simp
  have n1 : ‖(EuclideanSpace.single 1 1 : EuclideanSpace ℝ (Fin 3))‖ ^ 2 = 1 := by
    rw [norm_sq_three]; simp
  have r0 : ‖rawRows (EuclideanSpace.single 0 1)‖ ^ 2 = 2 := by
    rw [norm_sq_three]; simp [rawRows]; norm_num
  have r1 : ‖rawRows (EuclideanSpace.single 1 1)‖ ^ 2 = 1 := by
    rw [norm_sq_three]; simp [rawRows]
  have w0 : ‖whiteRows (EuclideanSpace.single 0 1)‖ ^ 2 = 1 := by
    rw [norm_sq_two]; simp [whiteRows]
  have w1 : ‖whiteRows (EuclideanSpace.single 1 1)‖ ^ 2 = 1 := by
    rw [norm_sq_two]; simp [whiteRows]
  refine ⟨fun ε hε0 hε1 => ?_, ⟨1, one_pos, ?_⟩⟩
  · have key : (∃ g > 0, (1 - ε) * g ≤ 1 ∧ 2 ≤ (1 + ε) * g) ↔ 2 - 1 ≤ ε * (2 + 1) :=
      scale_iff zero_le_one two_pos hε0 hε1
    constructor
    · rintro ⟨g, hg, h⟩
      have h0 := h _ (Set.mem_insert _ _)
      have h1 := h _ (Set.mem_insert_of_mem _ rfl)
      rw [n0, r0] at h0
      rw [n1, r1] at h1
      have := key.1 ⟨g, hg, by linarith [h1.1], by linarith [h0.2]⟩
      linarith
    · intro hε
      obtain ⟨g, hg, h1, h2⟩ := key.2 (by linarith)
      refine ⟨g, hg, fun v hv => ?_⟩
      rcases hv with rfl | hv
      · rw [n0, r0]
        constructor <;> nlinarith
      · rw [Set.mem_singleton_iff] at hv
        subst hv
        rw [n1, r1]
        constructor <;> nlinarith
  · intro v hv
    rcases hv with rfl | hv
    · rw [n0, w0]
      norm_num
    · rw [Set.mem_singleton_iff] at hv
      subst hv
      rw [n1, w1]
      norm_num

#print axioms OrthonormalRows.adjoint_comp_apply
#print axioms OrthonormalRows.norm_eq
#print axioms OrthonormalRows.inner_eq
#print axioms ker_eq_of_factor
#print axioms whitening_unique
#print axioms exists_whitening
#print axioms scale_iff
#print axioms whitening_distortion
#print axioms whitening_distortion_rowSpace
#print axioms whitening_distortion_kernel
#print axioms whiteRows_isWhitening
#print axioms whitening_witness

end GenerativePrior
