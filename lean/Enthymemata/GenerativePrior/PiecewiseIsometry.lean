import Enthymemata.GenerativePrior.IsometryFromNet
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

/-!
# A generator with many linear pieces (S41)

A family of subspaces `V i` covers `G` when every `G x` lies in some `V i`. The range restricted
isometry condition needs the isometry on the four-fold spans `V i₁ ⊔ V i₂ ⊔ V i₃ ⊔ V i₄`; the
one-sided bound that uniqueness and stability use needs only the pair spans `V i ⊔ V j`.

* `rric_of_fourSpans`, `rric_of_fourSpan_nets`: the two-sided condition from the four-fold spans,
  directly or through nets (S36).
* `lower_of_pairSpans`, `separates_of_pairSpans`, `stable_of_pairSpans`: the one-sided bound from
  the pair spans.
* `count_spans`: `P` pieces of dimension `≤ k` give `≤ P⁴` four-fold spans of dimension `≤ 4k` and
  `≤ P²` pair spans of dimension `≤ 2k`.
* `pair_spans_not_enough`: in `ℝ⁴`, four lines and a shear `A` with defect `≤ (3/5)s²` on every pair
  span, for which the condition fails below `(3/5)(1 + c)/2`.
-/

open RealInnerProductSpace Module

namespace GenerativePrior

variable {X ι E F : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [NormedAddCommGroup F]
  [InnerProductSpace ℝ F]

/-- The four-fold span `V i₁ ⊔ V i₂ ⊔ V i₃ ⊔ V i₄`. -/
def fourSpan (V : ι → Submodule ℝ E) (i₁ i₂ i₃ i₄ : ι) : Submodule ℝ E :=
  V i₁ ⊔ V i₂ ⊔ V i₃ ⊔ V i₄

/-- The pair span `V i ⊔ V j`. -/
def pairSpan (V : ι → Submodule ℝ E) (i j : ι) : Submodule ℝ E := V i ⊔ V j

/-- The family `V` covers `G`: every `G x` lies in some `V i`. -/
def Covers (V : ι → Submodule ℝ E) (G : X → E) : Prop := ∀ x, ∃ i, G x ∈ V i

/-- A diagonal bound on a subspace bounds every value of the isometry form there. -/
theorem isoForm_bilin_on {W : Submodule ℝ E} {A : E →ₗ[ℝ] F} {δ : ℝ}
    (h : ∀ w ∈ W, |‖A w‖ ^ 2 - ‖w‖ ^ 2| ≤ δ * ‖w‖ ^ 2) {u v : E} (hu : u ∈ W) (hv : v ∈ W) :
    |⟪A u, A v⟫ - ⟪u, v⟫| ≤ δ * ‖u‖ * ‖v‖ := by
  have hq : QuadBound (isoForm (A ∘ₗ W.subtype)) δ := fun w => by
    rw [isoForm_self]
    simpa using h w w.2
  have hb : ∀ x y, isoForm (A ∘ₗ W.subtype) x y = isoForm (A ∘ₗ W.subtype) y x := fun x y => by
    rw [isoForm_apply, isoForm_apply, real_inner_comm ((A ∘ₗ W.subtype) x), real_inner_comm x]
  have := hq.bilin hb ⟨u, hu⟩ ⟨v, hv⟩
  rw [isoForm_apply] at this
  simpa using this

theorem le_fourSpan (V : ι → Submodule ℝ E) (i₁ i₂ i₃ i₄ : ι) :
    V i₁ ≤ fourSpan V i₁ i₂ i₃ i₄ ∧ V i₂ ≤ fourSpan V i₁ i₂ i₃ i₄ ∧
      V i₃ ≤ fourSpan V i₁ i₂ i₃ i₄ ∧ V i₄ ≤ fourSpan V i₁ i₂ i₃ i₄ :=
  ⟨le_sup_left.trans (le_sup_left.trans le_sup_left),
    le_sup_right.trans (le_sup_left.trans le_sup_left), le_sup_right.trans le_sup_left,
    le_sup_right⟩

/-- **S41, two-sided.** If the isometry holds to `δ` on every four-fold span of a covering family,
then `RangeRestrictedIsometry A G δ`. -/
theorem rric_of_fourSpans (V : ι → Submodule ℝ E) {G : X → E} (hG : Covers V G)
    {A : E →ₗ[ℝ] F} {δ : ℝ}
    (h : ∀ i₁ i₂ i₃ i₄, ∀ w ∈ fourSpan V i₁ i₂ i₃ i₄, |‖A w‖ ^ 2 - ‖w‖ ^ 2| ≤ δ * ‖w‖ ^ 2) :
    RangeRestrictedIsometry A G δ := by
  intro x₁ x₂ x₃ x₄
  obtain ⟨i₁, h₁⟩ := hG x₁
  obtain ⟨i₂, h₂⟩ := hG x₂
  obtain ⟨i₃, h₃⟩ := hG x₃
  obtain ⟨i₄, h₄⟩ := hG x₄
  obtain ⟨l₁, l₂, l₃, l₄⟩ := le_fourSpan V i₁ i₂ i₃ i₄
  exact isoForm_bilin_on (h i₁ i₂ i₃ i₄) (Submodule.sub_mem _ (l₁ h₁) (l₂ h₂))
    (Submodule.sub_mem _ (l₃ h₃) (l₄ h₄))

/-- **S41, with nets.** If every four-fold span is finite-dimensional and carries a `ρ`-net of its
ball, `0 ≤ ρ < 1/2`, on which `|‖Au‖² − ‖u‖²| ≤ t`, then
`RangeRestrictedIsometry A G (t/(1 − 2ρ))`. -/
theorem rric_of_fourSpan_nets (V : ι → Submodule ℝ E) {G : X → E} (hG : Covers V G)
    {A : E →ₗ[ℝ] F} {ρ t : ℝ} (hρ0 : 0 ≤ ρ) (hρ : ρ < 1 / 2) (ht : 0 ≤ t)
    (hfin : ∀ i₁ i₂ i₃ i₄, FiniteDimensional ℝ (fourSpan V i₁ i₂ i₃ i₄))
    (hnet : ∀ i₁ i₂ i₃ i₄, ∃ U : Set (fourSpan V i₁ i₂ i₃ i₄), IsBallNet U ρ ∧
      ∀ u ∈ U, |‖A u‖ ^ 2 - ‖u‖ ^ 2| ≤ t) :
    RangeRestrictedIsometry A G (t / (1 - 2 * ρ)) := by
  refine rric_of_fourSpans V hG fun i₁ i₂ i₃ i₄ w hw => ?_
  haveI := hfin i₁ i₂ i₃ i₄
  obtain ⟨U, hU, hAU⟩ := hnet i₁ i₂ i₃ i₄
  have := (isometry_of_net (A ∘ₗ (fourSpan V i₁ i₂ i₃ i₄).subtype) hU hρ0 hρ ht
    (by simpa using hAU)).1 ⟨w, hw⟩
  simpa using this

/-- **S41, one-sided.** A lower bound `c·‖w‖ ≤ ‖Aw‖` on every pair span gives
`c·‖Gx₁ − Gx₂‖ ≤ ‖A(Gx₁) − A(Gx₂)‖`. -/
theorem lower_of_pairSpans (V : ι → Submodule ℝ E) {G : X → E} (hG : Covers V G)
    {A : E →ₗ[ℝ] F} {c : ℝ} (h : ∀ i j, ∀ w ∈ pairSpan V i j, c * ‖w‖ ≤ ‖A w‖) (x₁ x₂ : X) :
    c * ‖G x₁ - G x₂‖ ≤ ‖A (G x₁) - A (G x₂)‖ := by
  obtain ⟨i, hi⟩ := hG x₁
  obtain ⟨j, hj⟩ := hG x₂
  rw [← map_sub]
  exact h i j _ (Submodule.sub_mem _ (Submodule.mem_sup_left hi) (Submodule.mem_sup_right hj))

/-- **S41, one-sided.** For `c > 0`, `A∘G` separates what `G` separates. -/
theorem separates_of_pairSpans (V : ι → Submodule ℝ E) {G : X → E} (hG : Covers V G)
    {A : E →ₗ[ℝ] F} {c : ℝ} (hc : 0 < c) (h : ∀ i j, ∀ w ∈ pairSpan V i j, c * ‖w‖ ≤ ‖A w‖)
    {x₁ x₂ : X} (hne : G x₁ ≠ G x₂) : A (G x₁) ≠ A (G x₂) := by
  intro he
  have := lower_of_pairSpans V hG h x₁ x₂
  rw [he, sub_self, norm_zero] at this
  have hpos : 0 < ‖G x₁ - G x₂‖ := norm_pos_iff.2 (sub_ne_zero.2 hne)
  nlinarith

/-- **S41, one-sided.** For `c > 0` and every `z`,
`‖Gx₁ − Gx₂‖ ≤ (‖A(Gx₁) − z‖ + ‖A(Gx₂) − z‖)/c`. -/
theorem stable_of_pairSpans (V : ι → Submodule ℝ E) {G : X → E} (hG : Covers V G)
    {A : E →ₗ[ℝ] F} {c : ℝ} (hc : 0 < c) (h : ∀ i j, ∀ w ∈ pairSpan V i j, c * ‖w‖ ≤ ‖A w‖)
    (x₁ x₂ : X) (z : F) : ‖G x₁ - G x₂‖ ≤ (‖A (G x₁) - z‖ + ‖A (G x₂) - z‖) / c := by
  rw [le_div_iff₀ hc]
  have h1 := lower_of_pairSpans V hG h x₁ x₂
  have h2 : ‖A (G x₁) - A (G x₂)‖ ≤ ‖A (G x₁) - z‖ + ‖A (G x₂) - z‖ := by
    calc ‖A (G x₁) - A (G x₂)‖ = ‖(A (G x₁) - z) - (A (G x₂) - z)‖ := by congr 1; abel
      _ ≤ ‖A (G x₁) - z‖ + ‖A (G x₂) - z‖ := norm_sub_le _ _
  linarith

open Classical in
/-- **S41, counting.** `P` pieces of dimension `≤ k` give at most `P⁴` four-fold spans, each of
dimension `≤ 4k`, and at most `P²` pair spans, each of dimension `≤ 2k`. -/
theorem count_spans [Fintype ι] (V : ι → Submodule ℝ E) [∀ i, FiniteDimensional ℝ (V i)]
    {k : ℕ} (hk : ∀ i, finrank ℝ (V i) ≤ k) :
    (Finset.univ.image fun q : ι × ι × ι × ι => fourSpan V q.1 q.2.1 q.2.2.1 q.2.2.2).card ≤
        Fintype.card ι ^ 4 ∧
      (∀ i₁ i₂ i₃ i₄, finrank ℝ (fourSpan V i₁ i₂ i₃ i₄) ≤ 4 * k) ∧
      (Finset.univ.image fun q : ι × ι => pairSpan V q.1 q.2).card ≤ Fintype.card ι ^ 2 ∧
      ∀ i j, finrank ℝ (pairSpan V i j) ≤ 2 * k := by
  refine ⟨?_, fun i₁ i₂ i₃ i₄ => ?_, ?_, fun i j => ?_⟩
  · refine Finset.card_image_le.trans (le_of_eq ?_)
    simp [Fintype.card_prod]
    ring
  · unfold fourSpan
    have a1 := Submodule.finrank_add_le_finrank_add_finrank (V i₁) (V i₂)
    have a2 := Submodule.finrank_add_le_finrank_add_finrank (V i₁ ⊔ V i₂) (V i₃)
    have a3 := Submodule.finrank_add_le_finrank_add_finrank (V i₁ ⊔ V i₂ ⊔ V i₃) (V i₄)
    have := hk i₁
    have := hk i₂
    have := hk i₃
    have := hk i₄
    omega
  · refine Finset.card_image_le.trans (le_of_eq ?_)
    simp [Fintype.card_prod]
    ring
  · unfold pairSpan
    have a1 := Submodule.finrank_add_le_finrank_add_finrank (V i) (V j)
    have := hk i
    have := hk j
    omega

/-! ### Pair spans do not give the two-sided condition -/

/-- The shear `A e₄ = (3/5)e₂ + (4/5)e₄`, the identity on `e₁, e₂, e₃`. -/
noncomputable def shearMap : EuclideanSpace ℝ (Fin 4) →ₗ[ℝ] EuclideanSpace ℝ (Fin 4) where
  toFun x := WithLp.toLp 2 ![x 0, x 1 + 3 / 5 * x 3, x 2, 4 / 5 * x 3]
  map_add' x y := by
    ext i
    fin_cases i <;> simp <;> ring
  map_smul' c x := by
    ext i
    fin_cases i <;> simp <;> ring

theorem norm_sq_four (x : EuclideanSpace ℝ (Fin 4)) :
    ‖x‖ ^ 2 = x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 := by
  rw [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_four]

theorem inner_four (x y : EuclideanSpace ℝ (Fin 4)) :
    ⟪x, y⟫ = x 0 * y 0 + x 1 * y 1 + x 2 * y 2 + x 3 * y 3 := by
  simp [PiLp.inner_apply, Fin.sum_univ_four]
  ring

theorem shear_defect (x : EuclideanSpace ℝ (Fin 4)) :
    ‖shearMap x‖ ^ 2 - ‖x‖ ^ 2 = 6 / 5 * x 1 * x 3 := by
  rw [norm_sq_four, norm_sq_four]
  simp [shearMap]
  ring

theorem shear_inner_defect (x y : EuclideanSpace ℝ (Fin 4)) :
    ⟪shearMap x, shearMap y⟫ - ⟪x, y⟫ = 3 / 5 * (x 1 * y 3 + x 3 * y 1) := by
  rw [inner_four, inner_four]
  simp [shearMap]
  ring

/-- `c = (1 − τ²)/(1 + τ²)`. -/
noncomputable def cosOf (τ : ℝ) : ℝ := (1 - τ ^ 2) / (1 + τ ^ 2)

/-- `s = 2τ/(1 + τ²)`. -/
noncomputable def sinOf (τ : ℝ) : ℝ := 2 * τ / (1 + τ ^ 2)

theorem cos_sq_add_sin_sq (τ : ℝ) : cosOf τ ^ 2 + sinOf τ ^ 2 = 1 := by
  have : 0 < 1 + τ ^ 2 := by positivity
  unfold cosOf sinOf
  field_simp
  ring

/-- The four directions `e₁`, `c·e₁ + s·e₂`, `e₃`, `c·e₃ + s·e₄`. -/
noncomputable def pieceDir (τ : ℝ) : Fin 4 → EuclideanSpace ℝ (Fin 4) :=
  ![WithLp.toLp 2 ![1, 0, 0, 0], WithLp.toLp 2 ![cosOf τ, sinOf τ, 0, 0],
    WithLp.toLp 2 ![0, 0, 1, 0], WithLp.toLp 2 ![0, 0, cosOf τ, sinOf τ]]

/-- The four lines through `pieceDir τ`. -/
noncomputable def pieceLines (τ : ℝ) : Fin 4 → Submodule ℝ (EuclideanSpace ℝ (Fin 4)) :=
  fun i => Submodule.span ℝ {pieceDir τ i}

theorem pieceLines_cover (τ : ℝ) : Covers (pieceLines τ) (pieceDir τ) :=
  fun i => ⟨i, Submodule.mem_span_singleton_self _⟩

/-- On every pair span the defect is at most `(3/5)·s²·‖w‖²`. -/
theorem pair_defect (τ : ℝ) (i j : Fin 4) (w : EuclideanSpace ℝ (Fin 4))
    (hw : w ∈ pairSpan (pieceLines τ) i j) :
    |‖shearMap w‖ ^ 2 - ‖w‖ ^ 2| ≤ 3 / 5 * sinOf τ ^ 2 * ‖w‖ ^ 2 := by
  have hcs := cos_sq_add_sin_sq τ
  obtain ⟨y, hy, z, hz, rfl⟩ := Submodule.mem_sup.1 hw
  obtain ⟨α, rfl⟩ := Submodule.mem_span_singleton.1 hy
  obtain ⟨β, rfl⟩ := Submodule.mem_span_singleton.1 hz
  rw [shear_defect, norm_sq_four]
  fin_cases i <;> fin_cases j <;>
    simp only [Fin.isValue, pieceDir, Fin.mk_one, Fin.zero_eta, Fin.reduceFinMk, Matrix.cons_val,
      Matrix.cons_val_zero, Matrix.cons_val_one, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul,
      mul_zero, zero_mul, mul_one, add_zero, zero_add, abs_zero, abs_mul, ne_eq,
      OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, ge_iff_le] <;>
    first
    | positivity
    | (have h1 := sq_abs α
       have h2 := sq_abs β
       have h3 := abs_mul_abs_self (sinOf τ)
       nlinarith [mul_nonneg (sq_nonneg (sinOf τ)) (sq_nonneg (|α| - |β|)), abs_nonneg α,
         abs_nonneg β, abs_nonneg (sinOf τ), sq_nonneg (cosOf τ)])

/-- On all of `ℝ⁴` the defect is at most `(3/5)·‖w‖²`. -/
theorem full_defect (w : EuclideanSpace ℝ (Fin 4)) :
    |‖shearMap w‖ ^ 2 - ‖w‖ ^ 2| ≤ 3 / 5 * ‖w‖ ^ 2 := by
  rw [shear_defect, norm_sq_four, abs_le]
  constructor <;> nlinarith [sq_nonneg (w 1 + w 3), sq_nonneg (w 1 - w 3), sq_nonneg (w 0),
    sq_nonneg (w 2)]

/-- **S41, pair spans do not give the two-sided condition.** For `τ > 0`, with
`c = (1 − τ²)/(1 + τ²)` and `s = 2τ/(1 + τ²)`: the defect is `≤ (3/5)s²‖w‖²` on every pair span,
the condition fails for every `ε < (3/5)(1 + c)/2`, and the four-fold spans give it with `3/5`. -/
theorem pair_spans_not_enough {τ : ℝ} (hτ0 : 0 < τ) :
    (∀ i j, ∀ w ∈ pairSpan (pieceLines τ) i j,
        |‖shearMap w‖ ^ 2 - ‖w‖ ^ 2| ≤ 3 / 5 * sinOf τ ^ 2 * ‖w‖ ^ 2) ∧
      (∀ ε, ε < 3 / 5 * (1 + cosOf τ) / 2 → ¬ RangeRestrictedIsometry shearMap (pieceDir τ) ε) ∧
      RangeRestrictedIsometry shearMap (pieceDir τ) (3 / 5) := by
  have hcs := cos_sq_add_sin_sq τ
  have hc1 : cosOf τ < 1 := by
    unfold cosOf
    rw [div_lt_one (by positivity)]
    nlinarith
  refine ⟨pair_defect τ, fun ε hε hR => ?_, rric_of_fourSpans _ (pieceLines_cover τ)
    fun _ _ _ _ w _ => full_defect w⟩
  have h := hR 0 1 2 3
  rw [shear_inner_defect] at h
  have hu : ‖pieceDir τ 0 - pieceDir τ 1‖ ^ 2 = 2 * (1 - cosOf τ) := by
    rw [norm_sq_four]
    simp [pieceDir]
    nlinarith
  have hv : ‖pieceDir τ 2 - pieceDir τ 3‖ ^ 2 = 2 * (1 - cosOf τ) := by
    rw [norm_sq_four]
    simp [pieceDir]
    nlinarith
  have huv : ‖pieceDir τ 0 - pieceDir τ 1‖ = ‖pieceDir τ 2 - pieceDir τ 3‖ :=
    (pow_left_inj₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 (hu.trans hv.symm)
  rw [mul_assoc, ← huv, ← sq, hu] at h
  simp only [Fin.isValue, pieceDir, Matrix.cons_val_zero, Matrix.cons_val_one, PiLp.sub_apply,
    zero_sub, Matrix.cons_val, mul_neg, neg_mul, neg_neg, sub_self, mul_zero, add_zero, abs_mul,
    abs_mul_abs_self] at h
  have hs2 : sinOf τ ^ 2 = (1 - cosOf τ) * (1 + cosOf τ) := by nlinarith
  have hpos : 0 < 1 - cosOf τ := by linarith
  have h' : 3 / 5 * sinOf τ ^ 2 ≤ ε * (2 * (1 - cosOf τ)) := by
    have e : |(3 : ℝ) / 5| = 3 / 5 := abs_of_pos (by norm_num)
    rw [e] at h
    nlinarith [h]
  rw [hs2] at h'
  nlinarith [mul_lt_mul_of_pos_right hε hpos]

/-- **S41, the ratio.** The constant the condition needs over the constant on pair spans is
`(1 + τ²)/(4τ²)`; at `τ = 1/3` the two constants are `27/50` and `27/125`. -/
theorem pair_ratio {τ : ℝ} (hτ0 : 0 < τ) :
    (3 / 5 * (1 + cosOf τ) / 2) / (3 / 5 * sinOf τ ^ 2) = (1 + τ ^ 2) / (4 * τ ^ 2) ∧
      3 / 5 * (1 + cosOf (1 / 3)) / 2 = 27 / 50 ∧ 3 / 5 * sinOf (1 / 3) ^ 2 = 27 / 125 := by
  refine ⟨?_, by unfold cosOf; norm_num, by unfold sinOf; norm_num⟩
  unfold cosOf sinOf
  have : 0 < 1 + τ ^ 2 := by positivity
  field_simp
  ring

/-! ### Witnesses -/

/-- **S41, witnesses on the pair-span family.** At `τ = 1/3` the four lines instantiate the
two-sided bullet (constant `3/5`), the one-sided bullet (with `c = √(2/5)`) and the counting
bullet (four pieces of dimension at most `1`, four-fold spans of dimension at most `4`). -/
theorem piece_family_witness :
    RangeRestrictedIsometry shearMap (pieceDir (1 / 3)) (3 / 5) ∧
      (∀ x₁ x₂ : Fin 4, √(2 / 5) * ‖pieceDir (1 / 3) x₁ - pieceDir (1 / 3) x₂‖ ≤
        ‖shearMap (pieceDir (1 / 3) x₁) - shearMap (pieceDir (1 / 3) x₂)‖) ∧
      ∀ i₁ i₂ i₃ i₄, finrank ℝ (fourSpan (pieceLines (1 / 3)) i₁ i₂ i₃ i₄) ≤ 4 * 1 := by
  have hcs := cos_sq_add_sin_sq (1 / 3)
  refine ⟨(pair_spans_not_enough (by norm_num)).2.2, fun x₁ x₂ => ?_, fun i₁ i₂ i₃ i₄ => ?_⟩
  · refine lower_of_pairSpans _ (pieceLines_cover _) (fun i j w hw => ?_) x₁ x₂
    have h := pair_defect (1 / 3) i j w hw
    rw [abs_le] at h
    have hs : sinOf (1 / 3) ^ 2 ≤ 1 := by nlinarith [sq_nonneg (cosOf (1 / 3))]
    have h2 : 2 / 5 * ‖w‖ ^ 2 ≤ ‖shearMap w‖ ^ 2 := by
      nlinarith [h.1, sq_nonneg ‖w‖, mul_le_mul_of_nonneg_right hs (sq_nonneg ‖w‖)]
    calc √(2 / 5) * ‖w‖ = √(2 / 5 * ‖w‖ ^ 2) := by
          rw [Real.sqrt_mul (by norm_num), Real.sqrt_sq (norm_nonneg _)]
      _ ≤ √(‖shearMap w‖ ^ 2) := Real.sqrt_le_sqrt h2
      _ = ‖shearMap w‖ := Real.sqrt_sq (norm_nonneg _)
  · refine (count_spans (pieceLines (1 / 3)) (k := 1) fun i => ?_).2.1 i₁ i₂ i₃ i₄
    exact (finrank_span_le_card ({pieceDir (1 / 3) i} : Set _)).trans (by simp)

/-- **S41, with nets: a witness.** The family `V () = ⊤` on `ℝ`, the five-point net and
`A = √(5/4)·I` meet the hypotheses of `rric_of_fourSpan_nets`. -/
theorem fourSpan_nets_witness :
    RangeRestrictedIsometry (√(5 / 4) • LinearMap.id : ℝ →ₗ[ℝ] ℝ) (fun x : ℝ => x)
      (1 / 4 / (1 - 2 * (1 / 4))) := by
  have hall : ∀ (W : Submodule ℝ ℝ), (∀ r : ℝ, r ∈ W) →
      IsBallNet {v : W | (v : ℝ) ∈ ({-1, -1 / 2, 0, 1 / 2, 1} : Set ℝ)} (1 / 4) := by
    intro W hW
    obtain ⟨h1, h2⟩ := isBallNet_five
    refine ⟨fun v hv => ?_, fun x hx => ?_⟩
    · have := h1 hv
      rw [mem_closedBall_zero_iff] at this ⊢
      simpa using this
    · rw [mem_closedBall_zero_iff] at hx
      obtain ⟨u, hu, hxu⟩ := h2 (x : ℝ) (by rw [mem_closedBall_zero_iff]; simpa using hx)
      exact ⟨⟨u, hW u⟩, hu, by simpa using hxu⟩
  have htop : ∀ r : ℝ, r ∈ fourSpan (fun _ : Unit => (⊤ : Submodule ℝ ℝ)) () () () () :=
    fun r => (le_fourSpan _ () () () ()).1 Submodule.mem_top
  refine rric_of_fourSpan_nets (fun _ : Unit => (⊤ : Submodule ℝ ℝ)) (fun _ => ⟨(), trivial⟩)
    (by norm_num) (by norm_num) (by norm_num) (fun _ _ _ _ => inferInstance) fun _ _ _ _ =>
      ⟨_, hall _ htop, fun u hu => by simpa using isometry_of_net_witness.1 (u : ℝ) hu⟩

#print axioms piece_family_witness
#print axioms fourSpan_nets_witness
#print axioms rric_of_fourSpans
#print axioms rric_of_fourSpan_nets
#print axioms lower_of_pairSpans
#print axioms separates_of_pairSpans
#print axioms stable_of_pairSpans
#print axioms count_spans
#print axioms pair_spans_not_enough
#print axioms pair_ratio

end GenerativePrior
