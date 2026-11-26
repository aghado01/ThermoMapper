import Enthymemata.TimeFrequency.MixtureLawRoots
import Mathlib.Analysis.Fourier.ZMod

/-! # Idempotents of the real group algebra of a cyclic group, and the twins of a unit law

On `ZMod n` the discrete Fourier transform takes convolution to the pointwise product and is
injective, so an idempotent `e` of `ℝ[ZMod n]` is fixed by the set of frequencies where its
transform is `1`. That set is closed under `k ↦ −k` (an idempotent is symmetric), and every such
set comes from a real idempotent (the inverse transform of an even `0/1` pattern is real). The
patterns are fixed by their values on `0, …, ⌊n/2⌋`, so `ℝ[ZMod n]` has `2^(⌊n/2⌋ + 1)` idempotents,
`2^⌊n/2⌋` of mass `0`. A unit law within the stated distance of the uniform law therefore has
exactly `2^⌊n/2⌋ − 1` twins. -/

open AddMonoidAlgebra Finset ZMod ComplexConjugate

open scoped AddMonoidAlgebra

namespace TimeFrequency.MixtureLawRoots

variable {n : ℕ} [NeZero n]

/-- The discrete Fourier transform of the values of `f`. -/
noncomputable def transform (f : ℝ[ZMod n]) : ZMod n → ℂ := 𝓕 fun j => (f.coeff j : ℂ)

/-- **The transform takes convolution to the pointwise product.** -/
theorem transform_mul (f g : ℝ[ZMod n]) : transform (f * g) = transform f * transform g := by
  funext k
  simp only [transform, dft_apply, Pi.mul_apply, smul_eq_mul, coeff_mul_eq_sum,
    Complex.ofReal_sum, Complex.ofReal_mul]
  rw [Finset.sum_mul_sum]
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [← Equiv.sum_comp (Equiv.addRight a)]
  refine Finset.sum_congr rfl fun b _ => ?_
  simp only [Equiv.coe_addRight, add_sub_cancel_right]
  rw [show -((b + a) * k) = -(a * k) + -(b * k) by ring, AddChar.map_add_eq_mul]
  ring

theorem transform_injective : Function.Injective (transform (n := n)) := by
  intro f g h
  have h1 := dft.injective h
  exact ext_coeff fun j => Complex.ofReal_injective (congrFun h1 j)

/-- **The transform at `0` is the mass.** -/
theorem transform_zero (f : ℝ[ZMod n]) : transform f 0 = mass f := by
  rw [transform, dft_apply_zero, mass_eq_sum, Complex.ofReal_sum]

/-- **`e` is idempotent exactly when its transform takes only the values `0` and `1`.** -/
theorem isIdempotentElem_iff_transform {e : ℝ[ZMod n]} :
    IsIdempotentElem e ↔ ∀ k, transform e k = 0 ∨ transform e k = 1 := by
  constructor
  · intro he k
    have := congrFun (transform_mul e e) k
    rw [he.eq, Pi.mul_apply] at this
    exact IsIdempotentElem.iff_eq_zero_or_one.1 this.symm
  · intro h
    apply transform_injective
    rw [transform_mul]
    funext k
    rcases h k with h | h <;> simp [Pi.mul_apply, h]

/-- **The transform of an idempotent is even**, an idempotent being symmetric. -/
theorem transform_even {e : ℝ[ZMod n]} (he : IsIdempotentElem e) : (transform e).Even := by
  rw [transform, dft_even_iff]
  intro j
  have := congrArg (fun x => x.coeff j) (refl_eq_of_idempotent he)
  simp only [coeff_refl] at this
  simp [this]

/-- **The inverse transform of an even real pattern is real.** -/
theorem conj_invDFT {S : ZMod n → ℂ} (hS : S.Even) (hreal : ∀ k, conj (S k) = S k)
    (j : ZMod n) : conj (𝓕⁻ S j) = 𝓕⁻ S j := by
  have h1 : 𝓕⁻ S j = (n : ℂ)⁻¹ • 𝓕 S j := by rw [invDFT_apply', (dft_even_iff.2 hS) j]
  have h2 : conj (𝓕⁻ S j) = (n : ℂ)⁻¹ • 𝓕 S j := by
    rw [invDFT_apply, dft_apply]
    simp only [smul_eq_mul, map_mul, map_sum, map_inv₀, map_natCast, hreal,
      ← AddChar.map_neg_eq_conj]
  rw [h2, h1]

/-- The element of `ℝ[ZMod n]` with values the real parts of the inverse transform of `S`. -/
noncomputable def ofTransform (S : ZMod n → ℂ) : ℝ[ZMod n] :=
  ofCoeff (Finsupp.equivFunOnFinite.symm fun j => (𝓕⁻ S j).re)

theorem transform_ofTransform {S : ZMod n → ℂ} (hS : S.Even) (hreal : ∀ k, conj (S k) = S k) :
    transform (ofTransform S) = S := by
  have : (fun j => ((ofTransform S).coeff j : ℂ)) = 𝓕⁻ S := funext fun j => by
    have hc : (ofTransform S).coeff j = (𝓕⁻ S j).re := by simp [ofTransform]
    rw [hc]
    exact Complex.conj_eq_iff_re.1 (conj_invDFT hS hreal j)
  rw [transform, this, LinearEquiv.apply_symm_apply]

/-- The `0/1` pattern of a Boolean function. -/
def pattern (T : ZMod n → Bool) : ZMod n → ℂ := fun k => if T k then 1 else 0

/-- **The idempotents of `ℝ[ZMod n]` correspond to the even Boolean patterns on `ZMod n`.** -/
noncomputable def idempotentEquivPattern :
    {e : ℝ[ZMod n] // IsIdempotentElem e} ≃ {T : ZMod n → Bool // ∀ k, T (-k) = T k} where
  toFun e := ⟨fun k => decide (transform e.1 k = 1), fun k => by
    change decide (transform e.1 (-k) = 1) = decide (transform e.1 k = 1)
    rw [transform_even e.2 k]⟩
  invFun T := ⟨ofTransform (pattern T.1), by
    have hS : (pattern T.1).Even := fun k => by simp [pattern, T.2 k]
    have hreal : ∀ k, conj (pattern T.1 k) = pattern T.1 k := fun k => by
      unfold pattern; split_ifs <;> simp
    rw [isIdempotentElem_iff_transform, transform_ofTransform hS hreal]
    intro k
    unfold pattern
    split_ifs <;> simp⟩
  left_inv e := by
    apply Subtype.ext
    apply transform_injective
    have hS : (pattern fun k => decide (transform e.1 k = 1)).Even := fun k => by
      simp [pattern, transform_even e.2 k]
    have hreal : ∀ k, conj (pattern (fun k => decide (transform e.1 k = 1)) k) =
        pattern (fun k => decide (transform e.1 k = 1)) k := fun k => by
      unfold pattern; split_ifs <;> simp
    simp only
    rw [transform_ofTransform hS hreal]
    funext k
    unfold pattern
    rcases isIdempotentElem_iff_transform.1 e.2 k with h | h <;> simp [h]
  right_inv T := by
    apply Subtype.ext
    funext k
    have hS : (pattern T.1).Even := fun k => by simp [pattern, T.2 k]
    have hreal : ∀ k, conj (pattern T.1 k) = pattern T.1 k := fun k => by
      unfold pattern; split_ifs <;> simp
    simp only [transform_ofTransform hS hreal, pattern]
    cases T.1 k <;> simp

theorem idempotentEquivPattern_zero (e : {e : ℝ[ZMod n] // IsIdempotentElem e}) :
    (idempotentEquivPattern e).1 0 = false ↔ mass e.1 = 0 := by
  change decide (transform e.1 0 = 1) = false ↔ _
  rw [transform_zero]
  rcases mass_idempotent e.2 with h | h <;> simp [h]

/-- The representative `min (k, n − k)` of the class `{k, −k}`. -/
def rep (k : ZMod n) : Fin (n / 2 + 1) :=
  ⟨min k.val (n - k.val), by have := k.val_lt; omega⟩

theorem rep_neg (k : ZMod n) : rep (-k) = rep k := by
  by_cases hk : k = 0
  · rw [hk, neg_zero]
  · apply Fin.ext
    simp only [rep, ZMod.neg_val, if_neg hk]
    have := k.val_lt
    omega

theorem natCast_rep (k : ZMod n) : ((rep k : ℕ) : ZMod n) = k ∨ ((rep k : ℕ) : ZMod n) = -k := by
  simp only [rep]
  by_cases h : k.val ≤ n - k.val
  · left
    rw [min_eq_left h, ZMod.natCast_zmod_val]
  · right
    rw [min_eq_right (by omega), Nat.cast_sub k.val_lt.le, ZMod.natCast_self, ZMod.natCast_zmod_val,
      zero_sub]

theorem rep_natCast (r : Fin (n / 2 + 1)) : rep ((r : ℕ) : ZMod n) = r := by
  have hr := r.isLt
  have hn : (r : ℕ) < n := by have := NeZero.pos n; omega
  apply Fin.ext
  simp only [rep, ZMod.val_natCast_of_lt hn]
  omega

/-- **An even Boolean function on `ZMod n` is fixed by its values on `0, …, ⌊n/2⌋`.** -/
def evenEquiv : {T : ZMod n → Bool // ∀ k, T (-k) = T k} ≃ (Fin (n / 2 + 1) → Bool) where
  toFun T r := T.1 ((r : ℕ) : ZMod n)
  invFun U := ⟨fun k => U (rep k), fun k => by
    change U (rep (-k)) = U (rep k)
    rw [rep_neg]⟩
  left_inv T := by
    apply Subtype.ext
    funext k
    rcases natCast_rep k with h | h
    · simp only; rw [h]
    · simp only; rw [h, T.2 k]
  right_inv U := by
    funext r
    simp only [rep_natCast]

/-- **`ℝ[ZMod n]` has exactly `2^(⌊n/2⌋ + 1)` idempotents.** -/
theorem card_idempotents : Nat.card {e : ℝ[ZMod n] // IsIdempotentElem e} = 2 ^ (n / 2 + 1) := by
  rw [Nat.card_congr (idempotentEquivPattern.trans evenEquiv), Nat.card_eq_fintype_card,
    Fintype.card_fun, Fintype.card_bool, Fintype.card_fin]

/-- Boolean functions on `Fin (m + 1)` that vanish at `0` are the functions on `Fin m`. -/
def zeroFalseEquiv (m : ℕ) : {U : Fin (m + 1) → Bool // U 0 = false} ≃ (Fin m → Bool) where
  toFun U := Fin.tail U.1
  invFun V := ⟨Fin.cons false V, rfl⟩
  left_inv U := by
    apply Subtype.ext
    conv_rhs => rw [← Fin.cons_self_tail U.1, U.2]
  right_inv V := Fin.tail_cons _ _

/-- **`2^⌊n/2⌋` of them have mass `0`.** -/
theorem card_idempotents_mass_zero :
    Nat.card {e : ℝ[ZMod n] // IsIdempotentElem e ∧ mass e = 0} = 2 ^ (n / 2) := by
  let e1 : {e : ℝ[ZMod n] // IsIdempotentElem e ∧ mass e = 0} ≃
      {e : {e : ℝ[ZMod n] // IsIdempotentElem e} // mass e.1 = 0} :=
    (Equiv.subtypeSubtypeEquivSubtypeInter (fun e => IsIdempotentElem e)
      (fun e => mass e = 0)).symm
  let e2 : {e : {e : ℝ[ZMod n] // IsIdempotentElem e} // mass e.1 = 0} ≃
      {U : Fin (n / 2 + 1) → Bool // U 0 = false} :=
    (idempotentEquivPattern.trans evenEquiv).subtypeEquiv fun e => by
      change _ ↔ (idempotentEquivPattern e).1 ((0 : ℕ) : ZMod n) = false
      rw [Nat.cast_zero, idempotentEquivPattern_zero]
  rw [Nat.card_congr ((e1.trans e2).trans (zeroFalseEquiv (n / 2))), Nat.card_eq_fintype_card,
    Fintype.card_fun, Fintype.card_bool, Fintype.card_fin]

/-- **A unit law within the stated distance of the uniform law on `ZMod n` has exactly
`2^⌊n/2⌋ − 1` twins.** -/
theorem card_twins_near_unif {p : ℝ[ZMod n]} (hp : IsLaw p) (hu : IsUnit p)
    (hnear : ∀ g, |p.coeff g - 1 / Fintype.card (ZMod n)| ≤
      1 / (Fintype.card (ZMod n) * (1 + 2 * √(Fintype.card (ZMod n))))) :
    {q | IsTwin p q}.ncard = 2 ^ (n / 2) - 1 := by
  set A := {e : ℝ[ZMod n] | IsIdempotentElem e ∧ mass e = 0}
  have hA : A.ncard = 2 ^ (n / 2) := by
    rw [← Nat.card_coe_set_eq]
    exact card_idempotents_mass_zero
  have h0 : (0 : ℝ[ZMod n]) ∈ A := ⟨IsIdempotentElem.zero, map_zero _⟩
  have himage : {q | IsTwin p q} = (fun e => (1 - 2 * e) * p) '' (A \ {0}) := by
    ext q
    simp only [Set.mem_setOf_eq, Set.mem_image, Set.mem_sdiff, Set.mem_singleton_iff]
    constructor
    · rintro ⟨hq, hne, hqq⟩
      obtain ⟨e, ⟨he, rfl⟩, -⟩ := (unit_law_roots hu).1 hqq
      refine ⟨e, ⟨⟨he, (mass_root_eq_one_iff e hp.2).1 hq.2⟩, fun h => hne ?_⟩, rfl⟩
      rw [h, mul_zero, sub_zero, one_mul]
    · rintro ⟨e, ⟨⟨he, he0⟩, hne⟩, rfl⟩
      exact twin_near_unif hp hu he he0 hne hnear
  have hinj : Set.InjOn (fun e => (1 - 2 * e) * p) (A \ {0}) := by
    intro e he e' he' h
    have h1 := hu.mul_left_inj.1 h
    have h2 : 2 * e = 2 * e' := by linear_combination -h1
    exact isUnit_two.mul_right_inj.1 h2
  rw [himage, hinj.ncard_image, Set.ncard_sdiff_singleton_of_mem h0, hA]

/-- **Instance**: for every `n ≥ 1` the unit law `(1 − ε) u + ε δ_0` with `ε = 1/(n(1 + 2√n))`
meets the hypotheses, so it has exactly `2^⌊n/2⌋ − 1` twins. -/
theorem card_twins_nearUnif :
    let ε := 1 / (Fintype.card (ZMod n) * (1 + 2 * √(Fintype.card (ZMod n))))
    {q | IsTwin (nearUnif (G := ZMod n) ε) q}.ncard = 2 ^ (n / 2) - 1 := by
  intro ε
  have hN : (1 : ℝ) ≤ Fintype.card (ZMod n) := by exact_mod_cast Fintype.card_pos
  have hε0 : 0 < ε := by positivity
  have hε1 : ε ≤ 1 := by
    rw [div_le_one (by positivity)]
    nlinarith [Real.sqrt_nonneg (Fintype.card (ZMod n) : ℝ)]
  exact card_twins_near_unif (isLaw_nearUnif hε0.le hε1) (isUnit_nearUnif hε0.ne')
    (nearUnif_near hε0.le)

#print axioms transform_mul
#print axioms transform_injective
#print axioms transform_zero
#print axioms isIdempotentElem_iff_transform
#print axioms transform_even
#print axioms conj_invDFT
#print axioms transform_ofTransform
#print axioms idempotentEquivPattern_zero
#print axioms rep_neg
#print axioms natCast_rep
#print axioms rep_natCast
#print axioms card_idempotents
#print axioms card_idempotents_mass_zero
#print axioms card_twins_near_unif
#print axioms card_twins_nearUnif

end TimeFrequency.MixtureLawRoots
