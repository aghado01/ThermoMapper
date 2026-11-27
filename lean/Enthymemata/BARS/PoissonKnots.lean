import Mathlib.Probability.Independence.Integration
import Mathlib.Analysis.SpecialFunctions.Exponential
import Mathlib.Data.Nat.Choose.Multinomial
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic

/-!
# The prior's knots as Poisson points, and second moments (S129)

Statement S129 of `issues/lean/knot-identification-and-innovation-statements-brief.md`, after Dadi,
Aziznejad and Unser (2020), § II.A, § III.A, Propositions 1 and 2, with erratum 9.

* `poissonP`, `hasSum_poissonP`, `hasSum_mul_poissonP`: the Poisson probabilities and their mean.
* `poisson_split`, `poisson_split_multinomial`, `poisson_thinning` (a): splitting, and the count in
  a cell of share `p` Poisson of mean `Λp`.
* `second_moment_fixed_count` (b): `E[(Σ A_k g(τ_k))(Σ A_k g′(τ_k))] = K·σ²·∫ g·g′ dν`.
  `second_moment_witness`: Rademacher amplitudes and locations of any law, as product coordinates.
* `poisson_mixture_second_moment`, `jump_covariance_order_one` (c): Proposition 2's content, and the
  covariance `σ_w²·min(t, u)` at `m = 1`.
* `erratum9_ineq`, `compound_poisson_not_gaussian` (d): the compound-Poisson variable agrees with
  the Gaussian in two moments and not in law.
-/

open Finset MeasureTheory ProbabilityTheory

namespace BARS

/-- The Poisson probability `P_Λ(n) = e^{−Λ}·Λⁿ/n!`. -/
noncomputable def poissonP (Λ : ℝ) (n : ℕ) : ℝ := Real.exp (-Λ) * Λ ^ n / n.factorial

theorem hasSum_poissonP (Λ : ℝ) : HasSum (poissonP Λ) 1 := by
  have h : HasSum (fun n : ℕ => Λ ^ n / (n.factorial : ℝ)) (Real.exp Λ) := by
    rw [Real.exp_eq_exp_ℝ]; exact NormedSpace.expSeries_div_hasSum_exp Λ
  have h2 := h.mul_left (Real.exp (-Λ))
  rw [← Real.exp_add, neg_add_cancel, Real.exp_zero] at h2
  have heq : poissonP Λ = fun n : ℕ => Real.exp (-Λ) * (Λ ^ n / (n.factorial : ℝ)) := by
    funext n; unfold poissonP; ring
  rw [heq]
  exact h2

/-- The Poisson mean: `Σ n·P_Λ(n) = Λ`. -/
theorem hasSum_mul_poissonP (Λ : ℝ) : HasSum (fun n : ℕ => (n : ℝ) * poissonP Λ n) Λ := by
  rw [← hasSum_nat_add_iff' 1]
  have h0 : (Λ - ∑ i ∈ range 1, (i : ℝ) * poissonP Λ i) = Λ := by simp
  have h := (hasSum_poissonP Λ).mul_left Λ
  rw [mul_one] at h
  have heq : (fun n : ℕ => ((n + 1 : ℕ) : ℝ) * poissonP Λ (n + 1)) =
      fun n => Λ * poissonP Λ n := by
    funext n
    unfold poissonP
    rw [Nat.factorial_succ]
    push_cast
    have : (n.factorial : ℝ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
    field_simp
    ring
  rw [h0, heq]
  exact h

/-! ### S129 (a): splitting -/

/-- **S129 (a), splitting.** `P_Λ(j + k)·C(j + k, j)·pʲ·(1 − p)ᵏ = P_{Λp}(j)·P_{Λ(1−p)}(k)`. -/
theorem poisson_split (Λ p : ℝ) (j k : ℕ) :
    poissonP Λ (j + k) * (j + k).choose j * p ^ j * (1 - p) ^ k =
      poissonP (Λ * p) j * poissonP (Λ * (1 - p)) k := by
  unfold poissonP
  have hexp : Real.exp (-Λ) = Real.exp (-(Λ * p)) * Real.exp (-(Λ * (1 - p))) := by
    rw [← Real.exp_add]; ring_nf
  have hc : ((j + k).choose j : ℝ) * k.factorial * j.factorial = (j + k).factorial := by
    have := Nat.add_choose_mul_factorial_mul_factorial k j
    rw [add_comm k j] at this
    exact_mod_cast this
  have hj : (j.factorial : ℝ) ≠ 0 := by exact_mod_cast j.factorial_ne_zero
  have hk : (k.factorial : ℝ) ≠ 0 := by exact_mod_cast k.factorial_ne_zero
  have hjk : ((j + k).factorial : ℝ) ≠ 0 := by exact_mod_cast (j + k).factorial_ne_zero
  have hC : ((j + k).choose j : ℝ) ≠ 0 := by exact_mod_cast (Nat.choose_pos (by omega)).ne'
  rw [hexp, ← hc, mul_pow, mul_pow]
  field_simp
  ring

/-- **S129 (a), over `r` cells.** With the cells' shares summing to `1`,
`P_Λ(Σ nᵢ)·multinomial(n)·Π pᵢ^{nᵢ} = Π P_{Λpᵢ}(nᵢ)`. -/
theorem poisson_split_multinomial {r : ℕ} (Λ : ℝ) (p : Fin r → ℝ) (hp : ∑ i, p i = 1)
    (n : Fin r → ℕ) :
    poissonP Λ (∑ i, n i) * (Nat.multinomial univ n) * ∏ i, p i ^ n i =
      ∏ i, poissonP (Λ * p i) (n i) := by
  unfold poissonP
  have hexp : Real.exp (-Λ) = ∏ i, Real.exp (-(Λ * p i)) := by
    rw [← Real.exp_sum]; congr 1
    rw [sum_neg_distrib, ← mul_sum, hp, mul_one]
  have hfac : ∀ i, ((n i).factorial : ℝ) ≠ 0 := fun i => by exact_mod_cast (n i).factorial_ne_zero
  have hprod : (∏ i, ((n i).factorial : ℝ)) ≠ 0 := prod_ne_zero_iff.2 fun i _ => hfac i
  have hM : (Nat.multinomial univ n : ℝ) * ∏ i, ((n i).factorial : ℝ) =
      ((∑ i, n i).factorial : ℝ) := by
    have := Nat.multinomial_spec univ n
    rw [mul_comm] at this
    exact_mod_cast this
  have hsum : ((∑ i, n i).factorial : ℝ) ≠ 0 := by exact_mod_cast (∑ i, n i).factorial_ne_zero
  have hMne : (Nat.multinomial univ n : ℝ) ≠ 0 := by
    exact_mod_cast (Nat.multinomial_pos univ n).ne'
  rw [hexp, ← hM]
  simp only [mul_pow, prod_mul_distrib, prod_div_distrib, prod_pow_eq_pow_sum]
  field_simp

/-- **S129 (a), the count in a cell.** A Poisson number of points of mean `Λ`, each in a cell of
share `p` independently, puts a Poisson number of mean `Λ·p` in the cell. -/
theorem poisson_thinning (Λ p : ℝ) (j : ℕ) :
    HasSum (fun k => poissonP Λ (j + k) * (j + k).choose j * p ^ j * (1 - p) ^ k)
      (poissonP (Λ * p) j) := by
  have h := (hasSum_poissonP (Λ * (1 - p))).mul_left (poissonP (Λ * p) j)
  rw [mul_one] at h
  have heq : (fun k => poissonP Λ (j + k) * (j + k).choose j * p ^ j * (1 - p) ^ k) =
      fun k => poissonP (Λ * p) j * poissonP (Λ * (1 - p)) k := by
    funext k; exact poisson_split Λ p j k
  rw [heq]
  exact h

/-! ### S129 (b): second moments at a fixed count -/

/-- **S129 (b), second moments at a fixed count.** `K` amplitudes `A_k` and locations `τ_k`, all
`2K` mutually independent, with `E A_k = 0`, `E A_k² = σ²` and the locations of one law `ν`. For
bounded measurable `g`, `g′`: `E[(Σ A_k·g(τ_k))·(Σ A_k·g′(τ_k))] = K·σ²·∫ g·g′ dν`. -/
theorem second_moment_fixed_count {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}
    {K : ℕ} (A τ : Fin K → Ω → ℝ) (hind : iIndepFun (Sum.elim A τ) μ)
    (hAm : ∀ k, Measurable (A k)) (hτm : ∀ k, Measurable (τ k))
    (hA2 : ∀ k, MemLp (A k) 2 μ) (hA0 : ∀ k, ∫ ω, A k ω ∂μ = 0) {σ2 : ℝ}
    (hAσ : ∀ k, ∫ ω, A k ω ^ 2 ∂μ = σ2) (ν : Measure ℝ) (hτ : ∀ k, μ.map (τ k) = ν)
    (g g' : ℝ → ℝ) (hg : Measurable g) (hg' : Measurable g') {C : ℝ} (hgC : ∀ x, |g x| ≤ C)
    (hg'C : ∀ x, |g' x| ≤ C) :
    ∫ ω, (∑ k, A k ω * g (τ k ω)) * (∑ k, A k ω * g' (τ k ω)) ∂μ =
      K * σ2 * ∫ x, g x * g' x ∂ν := by
  classical
  have hmeasZ : ∀ i, Measurable (Sum.elim A τ i) := by
    rintro (k | k)
    · exact hAm k
    · exact hτm k
  have hC0 : 0 ≤ C := (abs_nonneg _).trans (hgC 0)
  -- every term is integrable
  have hint : ∀ k l, Integrable (fun ω => A k ω * g (τ k ω) * (A l ω * g' (τ l ω))) μ := by
    intro k l
    have hAA : Integrable (A k * A l) μ := (hA2 k).integrable_mul (hA2 l)
    have h := hAA.mul_bdd (c := C * C)
      ((hg.comp (hτm k)).mul (hg'.comp (hτm l))).aestronglyMeasurable
      (ae_of_all _ fun ω => by
        rw [Real.norm_eq_abs]
        simp only [Pi.mul_apply, Function.comp_apply, abs_mul]
        exact mul_le_mul (hgC _) (hg'C _) (abs_nonneg _) hC0)
    exact h.congr (ae_of_all _ fun ω => by simp only [Pi.mul_apply, Function.comp]; ring)
  -- the off-diagonal terms vanish
  have hoff : ∀ k l, k ≠ l →
      ∫ ω, A k ω * g (τ k ω) * (A l ω * g' (τ l ω)) ∂μ = 0 := by
    intro k l hkl
    have hI := hind.indepFun_finset {Sum.inl k} {Sum.inr k, Sum.inl l, Sum.inr l}
      (by simp [hkl]) hmeasZ
    have hψ : Measurable fun v : ({Sum.inr k, Sum.inl l, Sum.inr l} : Finset (Fin K ⊕ Fin K)) →
        ℝ => g (v ⟨Sum.inr k, by simp⟩) * (v ⟨Sum.inl l, by simp⟩ * g' (v ⟨Sum.inr l, by simp⟩)) :=
      (hg.comp (measurable_pi_apply _)).mul
        ((measurable_pi_apply _).mul (hg'.comp (measurable_pi_apply _)))
    have hφ : Measurable fun v : ({Sum.inl k} : Finset (Fin K ⊕ Fin K)) → ℝ =>
        v ⟨Sum.inl k, by simp⟩ := measurable_pi_apply _
    have hI' : IndepFun (A k) (fun ω => g (τ k ω) * (A l ω * g' (τ l ω))) μ := hI.comp hφ hψ
    have h := hI'.integral_fun_mul_eq_mul_integral (hAm k).aestronglyMeasurable
      ((hg.comp (hτm k)).mul ((hAm l).mul (hg'.comp (hτm l)))).aestronglyMeasurable
    have heq : (fun ω => A k ω * g (τ k ω) * (A l ω * g' (τ l ω))) =
        fun ω => A k ω * (g (τ k ω) * (A l ω * g' (τ l ω))) := by
      funext ω; ring
    rw [heq]
    exact h.trans (by rw [show (∫ ω, A k ω ∂μ) = 0 from hA0 k, zero_mul])
  -- the diagonal terms
  have hdiag : ∀ k, ∫ ω, A k ω * g (τ k ω) * (A k ω * g' (τ k ω)) ∂μ =
      σ2 * ∫ x, g x * g' x ∂ν := by
    intro k
    have hI := (hind.indepFun (show (Sum.inl k : Fin K ⊕ Fin K) ≠ Sum.inr k from
      Sum.inl_ne_inr)).comp (φ := fun x : ℝ => x ^ 2) (ψ := fun x => g x * g' x)
      (measurable_id.pow_const 2) (hg.mul hg')
    have h : ∫ ω, A k ω ^ 2 * (g (τ k ω) * g' (τ k ω)) ∂μ =
        (∫ ω, A k ω ^ 2 ∂μ) * ∫ ω, g (τ k ω) * g' (τ k ω) ∂μ :=
      hI.integral_fun_mul_eq_mul_integral ((hAm k).pow_const 2).aestronglyMeasurable
        ((hg.comp (hτm k)).mul (hg'.comp (hτm k))).aestronglyMeasurable
    have heq : (fun ω => A k ω * g (τ k ω) * (A k ω * g' (τ k ω))) =
        fun ω => A k ω ^ 2 * (g (τ k ω) * g' (τ k ω)) := by
      funext ω; ring
    rw [heq, h, hAσ k, ← hτ k, integral_map (f := fun x => g x * g' x) (hτm k).aemeasurable
      (hg.mul hg').aestronglyMeasurable]
  -- the sum
  simp_rw [Finset.sum_mul_sum]
  rw [integral_finsetSum _ fun k _ => integrable_finsetSum _ fun l _ => hint k l]
  simp_rw [integral_finsetSum _ fun l _ => hint _ l]
  rw [sum_congr rfl fun k _ => sum_eq_single k (fun l _ hlk => hoff k l (Ne.symm hlk))
    (by simp)]
  rw [sum_congr rfl fun k _ => hdiag k, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
  ring

/-- The Rademacher law `(δ₋₁ + δ₁)/2`. -/
noncomputable def rademacher : Measure ℝ := (2 : ENNReal)⁻¹ • (Measure.dirac (-1) + Measure.dirac 1)

instance : IsProbabilityMeasure rademacher := ⟨by
  simp only [rademacher, Measure.smul_apply, Measure.add_apply, measure_univ, smul_eq_mul]
  rw [one_add_one_eq_two, ENNReal.inv_mul_cancel two_ne_zero ENNReal.ofNat_ne_top]⟩

theorem integral_rademacher (f : ℝ → ℝ) : ∫ x, f x ∂rademacher = (f (-1) + f 1) / 2 := by
  have hi : ∀ a : ℝ, Integrable f (Measure.dirac a) := fun a =>
    (integrable_const (f a)).congr (ae_eq_dirac f).symm
  rw [rademacher, integral_smul_measure, integral_add_measure (hi _) (hi _), integral_dirac,
    integral_dirac, ENNReal.toReal_inv, ENNReal.toReal_ofNat, smul_eq_mul]
  ring

/-- **S129 (b)'s witness.** Rademacher amplitudes and locations of any law `ν`, the coordinates of a
product space, meet every hypothesis of `second_moment_fixed_count` with `σ² = 1`. -/
theorem second_moment_witness (K : ℕ) (ν : Measure ℝ) [IsProbabilityMeasure ν] :
    let μ := Measure.pi (Sum.elim (fun _ : Fin K => rademacher) (fun _ : Fin K => ν))
    let A : Fin K → ((Fin K ⊕ Fin K) → ℝ) → ℝ := fun k ω => ω (Sum.inl k)
    let τ : Fin K → ((Fin K ⊕ Fin K) → ℝ) → ℝ := fun k ω => ω (Sum.inr k)
    iIndepFun (Sum.elim A τ) μ ∧ (∀ k, MemLp (A k) 2 μ) ∧ (∀ k, ∫ ω, A k ω ∂μ = 0) ∧
      (∀ k, ∫ ω, A k ω ^ 2 ∂μ = 1) ∧ ∀ k, μ.map (τ k) = ν := by
  intro μ A τ
  haveI : ∀ i, IsProbabilityMeasure
      (Sum.elim (fun _ : Fin K => rademacher) (fun _ : Fin K => ν) i) := by
    rintro (k | k) <;> simp only [Sum.elim_inl, Sum.elim_inr] <;> infer_instance
  have hZ : Sum.elim A τ = fun i (ω : (Fin K ⊕ Fin K) → ℝ) => id (ω i) := by
    funext i; cases i <;> rfl
  have hmarg : ∀ i, μ.map (fun ω => ω i) =
      Sum.elim (fun _ : Fin K => rademacher) (fun _ : Fin K => ν) i := fun i =>
    (measurePreserving_eval _ i).map_eq
  have hint : ∀ k (f : ℝ → ℝ), Measurable f →
      ∫ ω, f (A k ω) ∂μ = (f (-1) + f 1) / 2 := fun k f hf => by
    rw [← integral_rademacher f, ← Sum.elim_inl (f := fun _ : Fin K => rademacher)
      (g := fun _ : Fin K => ν) k, ← hmarg (Sum.inl k),
      integral_map (measurable_pi_apply _).aemeasurable hf.aestronglyMeasurable]
  have hae : ∀ᵐ x ∂rademacher, ‖x‖ ≤ 1 := by
    have hs : MeasurableSet {x : ℝ | ‖x‖ ≤ 1} := measurableSet_le measurable_norm measurable_const
    refine Measure.ae_smul_measure (ae_add_measure_iff.2 ⟨?_, ?_⟩) _
    · exact (ae_dirac_iff hs).2 (by norm_num)
    · exact (ae_dirac_iff hs).2 (by norm_num)
  refine ⟨by rw [hZ]; exact iIndepFun_pi fun _ => measurable_id.aemeasurable, fun k => ?_,
    fun k => ?_, fun k => ?_, fun k => hmarg (Sum.inr k)⟩
  · exact (MemLp.of_bound aestronglyMeasurable_id 1 hae).comp_measurePreserving
      (measurePreserving_eval _ (Sum.inl k))
  · have h := hint k (fun x => x) measurable_id
    rw [show (∫ ω, A k ω ∂μ) = ∫ ω, (fun x => x) (A k ω) ∂μ from rfl, h]; norm_num
  · rw [hint k (fun x => x ^ 2) (measurable_id.pow_const 2)]; norm_num

/-! ### S129 (c): Proposition 2's content -/

/-- **S129 (c), Proposition 2's content.** Mixing the fixed-count second moment `K·σ²·m₂` over a
Poisson count of mean `n·T`, with `σ² = σ_w²/n` and `m₂ = (1/T)·I`, `I = ∫₀ᵀ g·g′` for uniform
locations on `[0, T]`, gives `σ_w²·I`, the same at every rate `n`. -/
theorem poisson_mixture_second_moment {n T : ℝ} (hn : n ≠ 0) (hT : T ≠ 0) (σw I : ℝ) :
    HasSum (fun K : ℕ => poissonP (n * T) K * (K * (σw ^ 2 / n) * (I / T))) (σw ^ 2 * I) := by
  have h := (hasSum_mul_poissonP (n * T)).mul_right (σw ^ 2 / n * (I / T))
  have heq : (fun K : ℕ => poissonP (n * T) K * (K * (σw ^ 2 / n) * (I / T))) =
      fun K : ℕ => (K : ℝ) * poissonP (n * T) K * (σw ^ 2 / n * (I / T)) := by
    funext K; ring
  have hval : σw ^ 2 * I = n * T * (σw ^ 2 / n * (I / T)) := by
    field_simp
  rw [heq, hval]
  exact h

/-- **S129 (c) at `m = 1`.** With `ρ` the truncated power of order 1, `ρ(x) = 1` for `x ≥ 0`, the
jump process's covariance at `t, u ∈ [0, T]` is `σ_w²·∫₀ᵀ ρ(t − s)·ρ(u − s) ds = σ_w²·min(t, u)`. -/
theorem jump_covariance_order_one {T t u : ℝ} (ht0 : 0 ≤ t) (htT : t ≤ T) (hu0 : 0 ≤ u) :
    ∫ s in (0 : ℝ)..T, (if s ≤ t then (1 : ℝ) else 0) * (if s ≤ u then 1 else 0) = min t u := by
  have hc0 : 0 ≤ min t u := le_min ht0 hu0
  have hcT : min t u ≤ T := (min_le_left _ _).trans htT
  have hfun : (fun s : ℝ => (if s ≤ t then (1 : ℝ) else 0) * (if s ≤ u then 1 else 0)) =
      Set.indicator (Set.Iic (min t u)) (fun _ => 1) := by
    funext s
    simp only [Set.indicator, Set.mem_Iic, le_min_iff]
    split_ifs <;> simp_all
  rw [hfun, intervalIntegral.integral_of_le (by linarith), integral_indicator measurableSet_Iic,
    Measure.restrict_restrict measurableSet_Iic, setIntegral_const, smul_eq_mul, mul_one,
    show Set.Iic (min t u) ∩ Set.Ioc 0 T = Set.Ioc 0 (min t u) by
      ext s; simp only [Set.mem_inter_iff, Set.mem_Iic, Set.mem_Ioc]; constructor
      · rintro ⟨h1, h2, -⟩; exact ⟨h2, h1⟩
      · rintro ⟨h1, h2⟩; exact ⟨h2, h1, h2.trans hcT⟩]
  simp [hc0]

/-! ### S129 (d): erratum 9 as a statement -/

/-- **S129 (d), erratum 9.** For `y > 0` and `n > 0`, `n·(e^{−y/n} − 1) > −y`. -/
theorem erratum9_ineq {y n : ℝ} (hy : 0 < y) (hn : 0 < n) : -y < n * (Real.exp (-y / n) - 1) := by
  have hne : -y / n ≠ 0 := div_ne_zero (neg_ne_zero.2 hy.ne') hn.ne'
  have h := Real.add_one_lt_exp hne
  have h2 := mul_lt_mul_of_pos_left (show -y / n < Real.exp (-y / n) - 1 by linarith) hn
  rwa [mul_div_cancel₀ _ hn.ne'] at h2

/-- **S129 (d), not in law.** The compound-Poisson variable of rate `n` with `N(0, σ²/n)` amplitudes
has characteristic function `exp(n·(e^{−σ²ξ²/(2n)} − 1))`, the Gaussian `N(0, σ²)` has
`exp(−σ²ξ²/2)`, and at every `ξ ≠ 0` the first is the larger. The compound variable is zero with
probability at least `P_n(0) = e^{−n} > 0`. -/
theorem compound_poisson_not_gaussian {σ n ξ : ℝ} (hσ : σ ≠ 0) (hn : 0 < n) (hξ : ξ ≠ 0) :
    Real.exp (-(σ ^ 2 * ξ ^ 2 / 2)) < Real.exp (n * (Real.exp (-(σ ^ 2 / n * ξ ^ 2 / 2)) - 1)) ∧
      poissonP n 0 = Real.exp (-n) ∧ 0 < Real.exp (-n) := by
  refine ⟨Real.exp_lt_exp.2 ?_, by simp [poissonP], Real.exp_pos _⟩
  have hy : 0 < σ ^ 2 * ξ ^ 2 / 2 := by positivity
  have h := erratum9_ineq hy hn
  have he : -(σ ^ 2 / n * ξ ^ 2 / 2) = -(σ ^ 2 * ξ ^ 2 / 2) / n := by field_simp
  rw [he]
  linarith

end BARS
