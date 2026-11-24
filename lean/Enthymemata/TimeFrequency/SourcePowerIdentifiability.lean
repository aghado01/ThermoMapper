import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.Dimension.StrongRankCondition
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.LinearAlgebra.Matrix.Notation

/-!
# Which source powers a covariance determines (speech-hearing slice 5)

Sources `i ∈ I` add at one time-frequency point, each with a known Hermitian `M × M` spatial
covariance `R_i` and an unknown real power `v_i`; the mixture's covariance is `Φ(v) = Σ_i v_i·R_i`
(Ogunfunmi et al. 2015, (9.58)–(9.63)). In that local model the covariance is the whole law.

* Part 1: `mix_injective_iff`, `card_le_sq`: `Φ` is injective exactly when the `R_i` are linearly
  independent over `ℝ`, which forces `|I| ≤ M²`.
* Part 2: `positive_not_determined`, `one_channel_not_injective`, `one_channel_witness`: when `Φ` is
  not injective no vector of positive powers is determined; one channel with two sources is never
  injective.
* Part 3: `count_attained_two`: the four rank-one matrices on two channels are independent.
* Part 4: `lags_determine`, `lag_bound`, `array_two_attained`, `sparse_unique`,
  `array_two_sparse`, `array_two_sharp`: on a line array `Φ` factors through the `M` lags, so at
  most `2M − 1` powers are determined, attained at `M = 2`; `k`-sparse powers are determined when
  every `2k` covariances are independent, which at `M = 2` gives `k = 1`, and `k = M` fails.
-/

open Matrix Complex Finset
open scoped Real

namespace TimeFrequency.SourcePowerIdentifiability

noncomputable section

variable {M : ℕ} {ι : Type*} [Fintype ι]

/-! ### Part 1: the count -/

/-- **The mixture covariance** `Φ(v) = Σ_i v_i·R_i`, real-linear in the powers. -/
def mix (C : ι → Matrix (Fin M) (Fin M) ℂ) : (ι → ℝ) →ₗ[ℝ] Matrix (Fin M) (Fin M) ℂ :=
  Fintype.linearCombination ℝ C

theorem mix_apply (C : ι → Matrix (Fin M) (Fin M) ℂ) (v : ι → ℝ) :
    mix C v = ∑ i, v i • C i := by
  simp [mix, Fintype.linearCombination_apply]

/-- **`Φ` is injective exactly when the `R_i` are linearly independent over `ℝ`.** -/
theorem mix_injective_iff (C : ι → Matrix (Fin M) (Fin M) ℂ) :
    Function.Injective (mix C) ↔ LinearIndependent ℝ C :=
  linearIndependent_iff_injective_fintypeLinearCombination.symm

/-- The real coordinates of a matrix: real parts on and above the diagonal, and below it the
imaginary parts of the entries above. -/
def herCoords : Matrix (Fin M) (Fin M) ℂ →ₗ[ℝ] (Fin M × Fin M → ℝ) where
  toFun A p := if p.1 ≤ p.2 then (A p.1 p.2).re else (A p.2 p.1).im
  map_add' A B := by
    funext p
    simp only [Matrix.add_apply, Complex.add_re, Complex.add_im, Pi.add_apply]
    split_ifs <;> rfl
  map_smul' c A := by
    funext p
    simp only [Matrix.smul_apply, RingHom.id_apply, Pi.smul_apply, smul_eq_mul]
    split_ifs <;> simp

/-- **The coordinates are injective on Hermitian matrices.** -/
theorem herCoords_eq_zero {A : Matrix (Fin M) (Fin M) ℂ} (hA : A.IsHermitian)
    (h : herCoords A = 0) : A = 0 := by
  have hc : ∀ j k : Fin M, (if j ≤ k then (A j k).re else (A k j).im) = 0 := fun j k =>
    congrFun h (j, k)
  have upper : ∀ j k : Fin M, j < k → A j k = 0 := fun j k hjk => by
    have h1 := hc j k
    have h2 := hc k j
    rw [if_pos hjk.le] at h1
    rw [if_neg (not_le.2 hjk)] at h2
    exact Complex.ext h1 h2
  ext j k
  rcases lt_trichotomy j k with hjk | rfl | hjk
  · exact upper j k hjk
  · have h1 := hc j j
    rw [if_pos le_rfl] at h1
    have h2 := hA.apply j j
    have him : (A j j).im = 0 := by
      have := congrArg Complex.im h2
      simp only [Complex.star_def, Complex.conj_im] at this
      linarith
    exact Complex.ext h1 him
  · rw [← hA.apply j k, upper k j hjk, star_zero, Matrix.zero_apply]

/-- **Independence forces `|I| ≤ M²`.** -/
theorem card_le_sq (C : ι → Matrix (Fin M) (Fin M) ℂ) (hC : ∀ i, (C i).IsHermitian)
    (h : LinearIndependent ℝ C) : Fintype.card ι ≤ M ^ 2 := by
  have hE : LinearIndependent ℝ (fun i => herCoords (C i)) := by
    rw [Fintype.linearIndependent_iff] at h ⊢
    intro g hg
    apply h g
    have hherm : (∑ i, g i • C i).IsHermitian := by
      unfold IsHermitian
      rw [conjTranspose_sum]
      exact sum_congr rfl fun i _ => by rw [conjTranspose_smul, (hC i).eq, star_trivial]
    apply herCoords_eq_zero hherm
    rw [map_sum]
    simpa only [map_smul] using hg
  have := hE.fintype_card_le_finrank
  rwa [Module.finrank_fintype_fun_eq_card, Fintype.card_prod, Fintype.card_fin, ← sq] at this

/-- **One source of nonzero covariance is always determined.** -/
theorem single_source_determined [Unique ι] (C : ι → Matrix (Fin M) (Fin M) ℂ)
    (h : C default ≠ 0) : Function.Injective (mix C) :=
  (mix_injective_iff C).2 (linearIndependent_unique_iff.2 h)

/-! ### Part 2: positive powers -/

/-- **No vector of positive powers is determined when `Φ` is not injective.** -/
theorem positive_not_determined (C : ι → Matrix (Fin M) (Fin M) ℂ)
    (hnot : ¬ Function.Injective (mix C)) (v : ι → ℝ) (hv : ∀ i, 0 < v i) :
    ∃ v' : ι → ℝ, v' ≠ v ∧ (∀ i, 0 < v' i) ∧ mix C v' = mix C v := by
  obtain ⟨a, b, hab, hne⟩ : ∃ a b, mix C a = mix C b ∧ a ≠ b := by
    simp only [Function.Injective, not_forall] at hnot
    obtain ⟨a, b, h, hne⟩ := hnot
    exact ⟨a, b, h, hne⟩
  set d := a - b with hd_def
  have hd : mix C d = 0 := by rw [hd_def, map_sub, hab, sub_self]
  have hd0 : d ≠ 0 := sub_ne_zero.2 hne
  obtain ⟨j, -⟩ : ∃ j, d j ≠ 0 := by
    by_contra h
    push Not at h
    exact hd0 (funext h)
  obtain ⟨i0, -, hi0⟩ := Finset.exists_min_image Finset.univ v ⟨j, Finset.mem_univ j⟩
  set S := ∑ i, |d i| with hS_def
  have hS : 0 ≤ S := sum_nonneg fun i _ => abs_nonneg (d i)
  set ε := v i0 / (1 + S) with hε_def
  have hε : 0 < ε := div_pos (hv i0) (by linarith)
  have hεS : ε * S < v i0 := by
    rw [hε_def, div_mul_eq_mul_div, div_lt_iff₀ (by linarith)]
    nlinarith [hv i0]
  refine ⟨v + ε • d, fun h => hd0 ?_, fun i => ?_, ?_⟩
  · have h' : ε • d = 0 := by
      have := congrArg (· - v) h
      simpa using this
    exact (smul_eq_zero.1 h').resolve_left hε.ne'
  · have hdi : |d i| ≤ S := single_le_sum (fun i _ => abs_nonneg (d i)) (mem_univ i)
    have h1 : ε * |d i| ≤ ε * S := mul_le_mul_of_nonneg_left hdi hε.le
    have h2 := hi0 i (mem_univ i)
    have h3 : -(ε * |d i|) ≤ ε * d i := by
      have := neg_abs_le (d i)
      nlinarith
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    linarith
  · rw [map_add, map_smul, hd, smul_zero, add_zero]

/-- **One channel and two or more sources: `Φ` is never injective.** -/
theorem one_channel_not_injective (C : ι → Matrix (Fin 1) (Fin 1) ℂ)
    (hC : ∀ i, (C i).IsHermitian) (hI : 2 ≤ Fintype.card ι) : ¬ Function.Injective (mix C) :=
  fun h => by
    have := card_le_sq C hC ((mix_injective_iff C).1 h)
    norm_num at this
    omega

/-- **On one channel only `Σ_i v_i·r_i` is determined.** -/
theorem one_channel_value (C : ι → Matrix (Fin 1) (Fin 1) ℂ) (v : ι → ℝ) :
    mix C v 0 0 = ∑ i, v i • C i 0 0 := by
  rw [mix_apply, Matrix.sum_apply]
  rfl

/-- **The one-channel witness:** `r = (1, 1)` with powers `(1, 1)` and `(2, 0)`. -/
theorem one_channel_witness :
    mix (fun _ : Fin 2 => (1 : Matrix (Fin 1) (Fin 1) ℂ)) ![1, 1] =
      mix (fun _ : Fin 2 => (1 : Matrix (Fin 1) (Fin 1) ℂ)) ![2, 0] := by
  rw [mix_apply, mix_apply, Fin.sum_univ_two, Fin.sum_univ_two]
  ext i j
  simp only [Matrix.add_apply, Matrix.smul_apply]
  norm_num [two_mul]

/-! ### Part 3: the count is attained at two channels -/

/-- The rank-one covariance `h·hᴴ`. -/
def rankOne (h : Fin M → ℂ) : Matrix (Fin M) (Fin M) ℂ := vecMulVec h (star h)

theorem rankOne_isHermitian (h : Fin M → ℂ) : (rankOne h).IsHermitian := by
  ext i j
  simp [rankOne, vecMulVec_apply, conjTranspose_apply, mul_comm]

/-- The vectors `e₀`, `e₁`, `e₀ + e₁`, `e₀ + i·e₁`. -/
def twoChannelVectors : Fin 4 → Fin 2 → ℂ := ![![1, 0], ![0, 1], ![1, 1], ![1, I]]

/-- **The count `M² = 4` is attained on two channels.** -/
theorem count_attained_two :
    LinearIndependent ℝ (fun k : Fin 4 => rankOne (twoChannelVectors k)) ∧
      ∀ k, (rankOne (twoChannelVectors k)).IsHermitian := by
  refine ⟨?_, fun k => rankOne_isHermitian _⟩
  rw [Fintype.linearIndependent_iff]
  intro g hg
  have e00 := congrFun (congrFun hg 0) 0
  have e11 := congrFun (congrFun hg 1) 1
  have e01 := congrFun (congrFun hg 0) 1
  simp [Fin.sum_univ_four, rankOne, twoChannelVectors, vecMulVec_apply, Matrix.sum_apply,
    Complex.ext_iff] at e00 e11 e01
  intro k
  fin_cases k <;> simp <;> linarith

/-! ### Part 4: a uniform line array -/

/-- The steering vector `h(φ)_m = e^{imφ}`. -/
def steer (M : ℕ) (φ : ℝ) (m : Fin M) : ℂ := exp (((m : ℝ) * φ : ℝ) * I)

/-- The array covariance `R(φ) = h(φ)·h(φ)ᴴ`. -/
def arrayCov (M : ℕ) (φ : ℝ) : Matrix (Fin M) (Fin M) ℂ := rankOne (steer M φ)

theorem star_exp_mul_I (x : ℝ) : star (exp ((x : ℂ) * I)) = exp (((-x : ℝ) : ℂ) * I) := by
  rw [Complex.star_def, ← exp_conj, map_mul, conj_ofReal, conj_I]
  congr 1
  push_cast
  ring

/-- `R(φ)_{mn} = e^{i(m−n)φ}`. -/
theorem arrayCov_apply (M : ℕ) (φ : ℝ) (m n : Fin M) :
    arrayCov M φ m n = exp (((((m : ℝ) - n) * φ : ℝ) : ℂ) * I) := by
  rw [arrayCov, rankOne, vecMulVec_apply, Pi.star_apply, steer, steer, star_exp_mul_I,
    ← exp_add]
  congr 1
  push_cast
  ring

/-- The lag `c_k = Σ_i v_i·e^{ikφ_i}`. -/
def lag (φ : ι → ℝ) (v : ι → ℝ) (k : ℕ) : ℂ := ∑ i, (v i : ℂ) * exp ((((k : ℝ) * φ i : ℝ) : ℂ) * I)

theorem lag_add (φ v w : ι → ℝ) (k : ℕ) : lag φ (v + w) k = lag φ v k + lag φ w k := by
  simp only [lag, Pi.add_apply, ofReal_add, add_mul, sum_add_distrib]

theorem lag_smul (φ v : ι → ℝ) (c : ℝ) (k : ℕ) : lag φ (c • v) k = c * lag φ v k := by
  simp only [lag, Pi.smul_apply, smul_eq_mul, ofReal_mul, mul_sum, mul_assoc]

/-- The real lag coordinates: `Re c_0, …, Re c_{M−1}` and `Im c_1, …, Im c_{M−1}`. -/
def lagMap (M : ℕ) (φ : ι → ℝ) : (ι → ℝ) →ₗ[ℝ] (Fin M → ℝ) × (Fin (M - 1) → ℝ) where
  toFun v := (fun k => (lag φ v k).re, fun k => (lag φ v (k + 1)).im)
  map_add' v w := by
    ext k <;> simp [lag_add]
  map_smul' c v := by
    ext k <;> simp [lag_smul]

omit [Fintype ι] in
/-- `c_{−k} = conj(c_k)`, termwise. -/
theorem lag_term_conj (φ v : ι → ℝ) (k : ℕ) (i : ι) :
    (starRingEnd ℂ) ((v i : ℂ) * exp ((((k : ℝ) * φ i : ℝ) : ℂ) * I)) =
      (v i : ℂ) * exp (((-((k : ℝ) * φ i) : ℝ) : ℂ) * I) := by
  rw [map_mul, conj_ofReal, ← Complex.star_def, star_exp_mul_I]

/-- **The covariance is determined by the lags:** if `c_k = 0` for `k < M`, then `Φ(v) = 0`. -/
theorem mix_eq_zero_of_lag (φ : ι → ℝ) {v : ι → ℝ} (hv : ∀ k < M, lag φ v k = 0) :
    mix (fun i => arrayCov M (φ i)) v = 0 := by
  ext m n
  rw [mix_apply, Matrix.sum_apply, Matrix.zero_apply]
  simp only [Matrix.smul_apply, arrayCov_apply, Complex.real_smul]
  rcases le_or_gt (n : ℕ) m with h | h
  · have := hv ((m : ℕ) - n) (by omega)
    rw [lag] at this
    rw [← this]
    refine sum_congr rfl fun i _ => ?_
    rw [Nat.cast_sub h]
  · have := hv ((n : ℕ) - m) (by omega)
    have hc := congrArg (starRingEnd ℂ) this
    rw [map_zero, lag, map_sum] at hc
    rw [← hc]
    refine sum_congr rfl fun i _ => ?_
    rw [lag_term_conj, Nat.cast_sub h.le]
    congr 3
    ring

theorem lag_zero_of_lagMap {φ : ι → ℝ} {v : ι → ℝ} (hv : lagMap M φ v = 0) :
    ∀ k < M, lag φ v k = 0 := by
  intro k hk
  have h1 := congrFun (congrArg Prod.fst hv) ⟨k, hk⟩
  apply Complex.ext
  · simpa [lagMap] using h1
  · rcases k with _ | k
    · simp [lag]
    · have h2 := congrFun (congrArg Prod.snd hv) ⟨k, by omega⟩
      simpa [lagMap] using h2

/-- **The lags determine `Φ`:** equal lag coordinates give equal covariances. -/
theorem lags_determine (φ : ι → ℝ) {v v' : ι → ℝ} (h : lagMap M φ v = lagMap M φ v') :
    mix (fun i => arrayCov M (φ i)) v = mix (fun i => arrayCov M (φ i)) v' := by
  have h0 : lagMap M φ (v - v') = 0 := by rw [map_sub, h, sub_self]
  have := mix_eq_zero_of_lag φ (lag_zero_of_lagMap h0)
  rw [map_sub] at this
  exact sub_eq_zero.1 this

/-- **At most `2M − 1` powers are determined on a line array,** whatever the angles. -/
theorem lag_bound (hM : 1 ≤ M) (φ : ι → ℝ)
    (h : LinearIndependent ℝ (fun i => arrayCov M (φ i))) : Fintype.card ι ≤ 2 * M - 1 := by
  have hinj : Function.Injective (lagMap M φ) := by
    rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    intro v hv
    have := mix_eq_zero_of_lag φ (lag_zero_of_lagMap hv)
    exact (mix_injective_iff _).2 h (this.trans (map_zero _).symm)
  have := LinearMap.finrank_le_finrank_of_injective hinj
  rw [Module.finrank_fintype_fun_eq_card, Module.finrank_prod, Module.finrank_fintype_fun_eq_card,
    Module.finrank_fintype_fun_eq_card, Fintype.card_fin, Fintype.card_fin] at this
  omega

/-- **At one channel the line-array count is `1`.** -/
theorem lag_bound_one (φ : ι → ℝ) (h : LinearIndependent ℝ (fun i => arrayCov 1 (φ i))) :
    Fintype.card ι ≤ 1 := by
  simpa using lag_bound le_rfl φ h

theorem arrayCov_two (φ : ℝ) :
    arrayCov 2 φ = !![1, exp (((-φ : ℝ) : ℂ) * I); exp ((φ : ℂ) * I), 1] := by
  ext m n
  fin_cases m <;> fin_cases n <;> simp [arrayCov_apply]

/-- **`2M − 1 = 3` is attained at two channels** by the angles `0`, `π/2`, `π`. -/
theorem array_two_attained :
    LinearIndependent ℝ (fun i : Fin 3 => arrayCov 2 (![0, π / 2, π] i)) := by
  rw [Fintype.linearIndependent_iff]
  intro g hg
  have e00 := congrFun (congrFun hg 0) 0
  have e10 := congrFun (congrFun hg 1) 0
  simp [Fin.sum_univ_three, arrayCov_two, Matrix.sum_apply, Complex.ext_iff,
    exp_pi_div_two_mul_I, exp_pi_mul_I] at e00 e10
  intro k
  fin_cases k <;> simp <;> linarith

/-! #### Few active sources -/

/-- A sum over a finset's subtype, extended by zero. -/
theorem sum_extend [DecidableEq ι] {α : Type*} [AddCommMonoid α] [Module ℝ α] (s : Finset ι)
    (g : s → ℝ) (f : ι → α) :
    ∑ j : s, g j • f j = ∑ x, (if h : x ∈ s then g ⟨x, h⟩ else 0) • f x := by
  rw [← sum_subset (subset_univ s) fun x _ hx => by rw [dif_neg hx, zero_smul]]
  rw [← sum_coe_sort s]
  exact sum_congr rfl fun j _ => by rw [dif_pos j.2]

/-- **Sparse powers are determined.** If every `2k` of the `R_i` are linearly independent over
`ℝ`, two power vectors with at most `k` nonzero entries each and the same image are equal. -/
theorem sparse_unique (C : ι → Matrix (Fin M) (Fin M) ℂ) (k : ℕ)
    (hC : ∀ s : Finset ι, s.card ≤ 2 * k → LinearIndependent ℝ (fun i : s => C i))
    {v v' : ι → ℝ} (hv : (univ.filter fun i => v i ≠ 0).card ≤ k)
    (hv' : (univ.filter fun i => v' i ≠ 0).card ≤ k) (h : mix C v = mix C v') : v = v' := by
  classical
  set w := v - v' with hw
  set S := univ.filter fun i => w i ≠ 0 with hS
  have hSsub : S ⊆ (univ.filter fun i => v i ≠ 0) ∪ (univ.filter fun i => v' i ≠ 0) := by
    intro i hi
    simp only [hS, mem_filter, mem_univ, true_and, hw, Pi.sub_apply] at hi
    simp only [mem_union, mem_filter, mem_univ, true_and]
    by_contra hc
    push Not at hc
    exact hi (by rw [hc.1, hc.2, sub_zero])
  have hcard : S.card ≤ 2 * k := (card_le_card hSsub).trans ((card_union_le _ _).trans (by omega))
  have hsum : ∑ j : S, (fun j : S => w j) j • C j = mix C w := by
    rw [sum_extend S (fun j : S => w j) C, mix_apply]
    refine sum_congr rfl fun x _ => ?_
    by_cases hx : x ∈ S
    · rw [dif_pos hx]
    · rw [dif_neg hx]
      simp only [hS, mem_filter, mem_univ, true_and, not_not] at hx
      rw [hx]
  have hmix : mix C w = 0 := by rw [hw, map_sub, h, sub_self]
  have hind := Fintype.linearIndependent_iff.1 (hC S hcard) (fun j => w j) (hsum.trans hmix)
  have hw0 : w = 0 := funext fun x => by
    by_contra hx
    have hxS : x ∈ S := by
      simp only [hS, mem_filter, mem_univ, true_and]
      exact hx
    exact hx (hind ⟨x, hxS⟩)
  exact sub_eq_zero.1 hw0

/-- **Two channels: every two array covariances at distinct angles are independent.** -/
theorem array_two_sparse_injective (φ : ι → ℝ)
    (hφ : ∀ i j, exp ((φ i : ℂ) * I) = exp ((φ j : ℂ) * I) → i = j) {w : ι → ℝ}
    (hw : (univ.filter fun i => w i ≠ 0).card ≤ 2) (h0 : mix (fun i => arrayCov 2 (φ i)) w = 0) :
    w = 0 := by
  classical
  set S := univ.filter fun i => w i ≠ 0 with hS
  have hsum : ∀ f : ι → ℂ, ∑ x, (w x : ℂ) * f x = ∑ x ∈ S, (w x : ℂ) * f x := fun f =>
    (sum_subset (subset_univ S) fun x _ hx => by
      simp only [hS, mem_filter, mem_univ, true_and, not_not] at hx
      rw [hx, ofReal_zero, zero_mul]).symm
  have e00 := congrFun (congrFun h0 0) 0
  have e10 := congrFun (congrFun h0 1) 0
  rw [mix_apply, Matrix.sum_apply] at e00 e10
  simp only [Matrix.smul_apply, arrayCov_two, Complex.real_smul] at e00 e10
  simp only [of_apply, cons_val', cons_val_zero, cons_val_one, empty_val', cons_val_fin_one,
    mul_one] at e00 e10
  have e00' : ∑ x ∈ S, (w x : ℂ) * 1 = 0 := by rw [← hsum]; simpa using e00
  have e10' : ∑ x ∈ S, (w x : ℂ) * exp ((φ x : ℂ) * I) = 0 := by rw [← hsum]; exact e10
  have hmem : ∀ x, x ∈ S ↔ w x ≠ 0 := fun x => by simp [hS]
  funext x
  by_contra hx
  have hxS : x ∈ S := (hmem x).2 hx
  interval_cases hc : S.card
  · rw [Finset.card_eq_zero] at hc
    rw [hc] at hxS
    simp at hxS
  · obtain ⟨a, ha⟩ := card_eq_one.1 hc
    rw [ha, sum_singleton] at e00'
    rw [ha, mem_singleton] at hxS
    subst hxS
    rw [mul_one] at e00'
    exact hx (by exact_mod_cast e00')
  · obtain ⟨a, b, hab, hS2⟩ := card_eq_two.1 hc
    rw [hS2, sum_pair hab] at e00' e10'
    have ha : w a ≠ 0 := (hmem a).1 (by rw [hS2]; simp)
    have hb' : (w b : ℂ) = -(w a : ℂ) := by linear_combination e00'
    rw [hb'] at e10'
    have hz : (w a : ℂ) * (exp ((φ a : ℂ) * I) - exp ((φ b : ℂ) * I)) = 0 := by
      linear_combination e10'
    rcases mul_eq_zero.1 hz with h1 | h1
    · exact ha (by exact_mod_cast h1)
    · exact hab (hφ a b (sub_eq_zero.1 h1))

omit [Fintype ι] in
/-- **The array covariances at distinct angles, every two independent,** on two channels. -/
theorem array_two_pairs [Finite ι] (φ : ι → ℝ)
    (hφ : ∀ i j, exp ((φ i : ℂ) * I) = exp ((φ j : ℂ) * I) → i = j) (s : Finset ι)
    (hs : s.card ≤ 2) : LinearIndependent ℝ (fun i : s => arrayCov 2 (φ i)) := by
  have := Fintype.ofFinite ι
  classical
  rw [Fintype.linearIndependent_iff]
  intro g hg
  set w : ι → ℝ := fun x => if h : x ∈ s then g ⟨x, h⟩ else 0 with hw
  have hsupp : (univ.filter fun i => w i ≠ 0) ⊆ s := fun x hx => by
    simp only [mem_filter, mem_univ, true_and, hw] at hx
    by_contra hxs
    exact hx (dif_neg hxs)
  have h0 : mix (fun i => arrayCov 2 (φ i)) w = 0 := by
    rw [mix_apply, ← hg, sum_extend s g (fun i => arrayCov 2 (φ i))]
  have hw0 := array_two_sparse_injective φ hφ ((card_le_card hsupp).trans hs) h0
  intro j
  have := congrFun hw0 j.1
  rw [hw] at this
  simp only [dif_pos j.2, Subtype.coe_eta, Pi.zero_apply] at this
  exact this

/-- **On two channels one active source among any distinct candidate angles is determined**
(`k = M − 1 = 1`). -/
theorem array_two_sparse (φ : ι → ℝ)
    (hφ : ∀ i j, exp ((φ i : ℂ) * I) = exp ((φ j : ℂ) * I) → i = j) {v v' : ι → ℝ}
    (hv : (univ.filter fun i => v i ≠ 0).card ≤ 1) (hv' : (univ.filter fun i => v' i ≠ 0).card ≤ 1)
    (h : mix (fun i => arrayCov 2 (φ i)) v = mix (fun i => arrayCov 2 (φ i)) v') : v = v' :=
  sparse_unique (fun i => arrayCov 2 (φ i)) 1
    (fun s hs => array_two_pairs φ hφ s (le_trans hs (by norm_num))) hv hv' h

/-- **`k = M` fails on two channels, with nonnegative powers:** the angles `{0, π}` and
`{π/2, 3π/2}` with unit powers both give `2·I`. -/
theorem array_two_sharp :
    mix (fun i : Fin 4 => arrayCov 2 (![0, π / 2, π, 3 * π / 2] i)) ![1, 0, 1, 0] = 2 • 1 ∧
      mix (fun i : Fin 4 => arrayCov 2 (![0, π / 2, π, 3 * π / 2] i)) ![0, 1, 0, 1] = 2 • 1 := by
  have hC : exp (3 * (π : ℂ) / 2 * I) = -I := by
    rw [show 3 * (π : ℂ) / 2 * I = π * I + π / 2 * I by ring, exp_add, exp_pi_mul_I,
      exp_pi_div_two_mul_I]
    ring
  have hA : exp (-((π : ℂ) / 2 * I)) = -I := by rw [exp_neg, exp_pi_div_two_mul_I, inv_I]
  have hB : exp (-(3 * (π : ℂ) / 2 * I)) = I := by rw [exp_neg, hC, inv_neg, inv_I, neg_neg]
  have hD : exp (-((π : ℂ) * I)) = -1 := by rw [exp_neg, exp_pi_mul_I]; norm_num
  constructor <;>
  · rw [mix_apply, Fin.sum_univ_four]
    ext m n
    fin_cases m <;> fin_cases n <;>
      simp [arrayCov_two, hA, hB, hC, hD, exp_pi_div_two_mul_I] <;> norm_num

#print axioms mix_injective_iff
#print axioms card_le_sq
#print axioms single_source_determined
#print axioms positive_not_determined
#print axioms one_channel_not_injective
#print axioms one_channel_value
#print axioms one_channel_witness
#print axioms count_attained_two
#print axioms arrayCov_apply
#print axioms mix_eq_zero_of_lag
#print axioms lags_determine
#print axioms lag_bound
#print axioms lag_bound_one
#print axioms array_two_attained
#print axioms sparse_unique
#print axioms array_two_sparse_injective
#print axioms array_two_pairs
#print axioms array_two_sparse
#print axioms array_two_sharp

end

end TimeFrequency.SourcePowerIdentifiability
