import Enthymemata.TimeFrequency.MixtureLawStability
import Mathlib.Probability.Moments.Variance
import Mathlib.Algebra.QuadraticDiscriminant
import Mathlib.Analysis.InnerProductSpace.Adjoint

/-! # Stability by frequency: the talker law in a distance that samples converge in

The characteristic function of the mixture law `c_w(μ) = Σ_k w_k·μ^{∗k}` is the polynomial
`Σ_k w_k·φ^k` in that of the talker law, so the margin bound of `MixtureLawStability` holds at every
frequency, for complex numbers in the unit disc.

* At each frequency `κ(w)·|φ_μ − φ_ν| ≤ |φ_{c_w μ} − φ_{c_w ν}|`, for any number of talkers, so
  `κ(w) > 0` identifies the talker law. For two talkers, real parts above `−ρ` give the margin
  `l − 2mρ`, which no larger constant improves; for laws with nonnegative characteristic function
  single talk of any positive weight suffices. Additive noise costs the factor `|φ_θ|`.
* In `D_κ(ρ, σ) = (∫|φ_ρ − φ_σ|² dκ)^{1/2}`, for any finite `κ`, the bound, approximate matching and
  the triangle inequality hold, and noise reweights `κ` by `|φ_θ|²`.
* For `n` pairwise independent draws with law `μ`, the empirical characteristic function has
  mean-square error `(1 − |φ_μ|²)/n` at each frequency, in any dimension, so
  `𝔼 D_κ(μ_n, μ)² ≤ κ(E)/n`, and by Chebyshev's inequality a law matched to an empirical mixture law
  within `δ` is within `(δ + √(κ(E)/(nη)))/κ(w)` of the truth with probability `1 − η`.
* `D_κ²` is a kernel sum with `k(x, y) = Re φ_κ(x − y)`; `D_κ` separates when `κ` charges every
  open set; mixtures commute with a linear channel; and symmetrized laws `η ∗ (−η)` have
  characteristic function `|φ_η|² ≥ 0`, so for them the two-talker margin is `l`. -/

open MeasureTheory ProbabilityTheory Finset

open TimeFrequency.MixtureLawMeasures TimeFrequency.CompoundMixtureLaws
  TimeFrequency.MixtureLawStability

open scoped NNReal ENNReal ComplexConjugate

namespace TimeFrequency.MixtureLawSpectral

/-! ### One frequency: complex numbers -/

/-- **Powers in the unit disc**: `|a^k − b^k| ≤ k·|a − b|`. -/
theorem norm_pow_sub_pow_le {a b : ℂ} (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1) (k : ℕ) :
    ‖a ^ k - b ^ k‖ ≤ k * ‖a - b‖ := by
  induction k with
  | zero => simp
  | succ k ih =>
    have h : a ^ (k + 1) - b ^ (k + 1) = a * (a ^ k - b ^ k) + (a - b) * b ^ k := by ring
    have hbk : ‖b ^ k‖ ≤ 1 := by rw [norm_pow]; exact pow_le_one₀ (norm_nonneg _) hb
    rw [h]
    calc ‖a * (a ^ k - b ^ k) + (a - b) * b ^ k‖
        ≤ ‖a‖ * ‖a ^ k - b ^ k‖ + ‖a - b‖ * ‖b ^ k‖ := by
          refine (norm_add_le _ _).trans ?_
          rw [norm_mul, norm_mul]
      _ ≤ 1 * (k * ‖a - b‖) + ‖a - b‖ * 1 :=
          add_le_add (mul_le_mul ha ih (norm_nonneg _) zero_le_one)
            (mul_le_mul_of_nonneg_left hbk (norm_nonneg _))
      _ = ((k + 1 : ℕ) : ℝ) * ‖a - b‖ := by push_cast; ring

/-- **The margin bound in the unit disc**: for `m ≥ 1` and `w_k ≥ 0` for `k ≥ 2`,
`κ(w)·|a − b| ≤ |Σ_k w_k·a^k − Σ_k w_k·b^k|`. -/
theorem margin_bound_complex {m : ℕ} (hm : 1 ≤ m) {w : ℕ → ℝ}
    (hw : ∀ k ∈ Icc 2 m, 0 ≤ w k) {a b : ℂ} (ha : ‖a‖ ≤ 1) (hb : ‖b‖ ≤ 1) :
    margin m w * ‖a - b‖ ≤
      ‖∑ k ∈ range (m + 1), (w k : ℂ) * a ^ k - ∑ k ∈ range (m + 1), (w k : ℂ) * b ^ k‖ := by
  obtain ⟨R, hR⟩ : ∃ R, R = ∑ k ∈ Icc 2 m, (w k : ℂ) * (a ^ k - b ^ k) := ⟨_, rfl⟩
  have hdiff : ∑ k ∈ range (m + 1), (w k : ℂ) * a ^ k - ∑ k ∈ range (m + 1), (w k : ℂ) * b ^ k =
      (w 1 : ℂ) * (a - b) + R := by
    rw [← Finset.sum_sub_distrib, sum_range_split hm, hR]
    simp only [pow_zero, pow_one, mul_sub]
    ring
  have hRle : ‖R‖ ≤ (∑ k ∈ Icc 2 m, (k : ℝ) * w k) * ‖a - b‖ := by
    rw [hR, Finset.sum_mul]
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k hk => ?_)
    rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg (hw k hk)]
    calc w k * ‖a ^ k - b ^ k‖ ≤ w k * (k * ‖a - b‖) :=
          mul_le_mul_of_nonneg_left (norm_pow_sub_pow_le ha hb k) (hw k hk)
      _ = k * w k * ‖a - b‖ := by ring
  have h1 : w 1 * ‖a - b‖ ≤ ‖(w 1 : ℂ) * (a - b)‖ := by
    rw [norm_mul, Complex.norm_real, Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_right (le_abs_self _) (norm_nonneg _)
  have h2 := norm_add_le ((w 1 : ℂ) * (a - b) + R) (-R)
  rw [add_neg_cancel_right, norm_neg] at h2
  rw [hdiff, margin, sub_mul]
  linarith

/-- **Two talkers with a floor on real parts**: for `Re a, Re b ≥ −ρ`, of any modulus, and
`m ≥ 0`, `(l − 2mρ)·|a − b| ≤ |(l·a + m·a²) − (l·b + m·b²)|`. -/
theorem floor_bound_complex {l m ρ : ℝ} (hm : 0 ≤ m) {a b : ℂ} (ha : -ρ ≤ a.re)
    (hb : -ρ ≤ b.re) :
    (l - 2 * m * ρ) * ‖a - b‖ ≤ ‖((l : ℂ) * a + m * a ^ 2) - ((l : ℂ) * b + m * b ^ 2)‖ := by
  have e : ((l : ℂ) * a + m * a ^ 2) - ((l : ℂ) * b + m * b ^ 2) =
      (a - b) * ((l : ℂ) + m * (a + b)) := by ring
  rw [e, norm_mul, mul_comm]
  refine mul_le_mul_of_nonneg_left (le_trans ?_ (Complex.re_le_norm _)) (norm_nonneg _)
  simp only [Complex.add_re, Complex.ofReal_re, Complex.mul_re, Complex.ofReal_im, zero_mul,
    sub_zero]
  nlinarith [mul_le_mul_of_nonneg_left (add_le_add ha hb) hm]

/-- **The pair at the floor**: at `a = −ρ`, `b = −ρ + η` the right side is
`|a − b|·|l − 2mρ + m·η|`. -/
theorem floor_pair (l m ρ η : ℝ) :
    ‖((l : ℂ) * ((-ρ : ℝ) : ℂ) + m * ((-ρ : ℝ) : ℂ) ^ 2) -
        ((l : ℂ) * ((-ρ + η : ℝ) : ℂ) + m * ((-ρ + η : ℝ) : ℂ) ^ 2)‖ =
      ‖((-ρ : ℝ) : ℂ) - ((-ρ + η : ℝ) : ℂ)‖ * |l - 2 * m * ρ + m * η| := by
  have e : ((l : ℂ) * ((-ρ : ℝ) : ℂ) + m * ((-ρ : ℝ) : ℂ) ^ 2) -
      ((l : ℂ) * ((-ρ + η : ℝ) : ℂ) + m * ((-ρ + η : ℝ) : ℂ) ^ 2) =
      (((-ρ - (-ρ + η)) * (l - 2 * m * ρ + m * η) : ℝ) : ℂ) := by
    push_cast
    ring
  rw [e, Complex.norm_real, Real.norm_eq_abs, abs_mul, ← Complex.ofReal_sub, Complex.norm_real,
    Real.norm_eq_abs]

/-- **…so when `l ≥ 2mρ` no larger constant holds.** -/
theorem floor_sharp {l m ρ : ℝ} (hm : 0 ≤ m) (hl : 2 * m * ρ ≤ l) {K : ℝ}
    (hK : l - 2 * m * ρ < K) :
    ∃ a b : ℂ, -ρ ≤ a.re ∧ -ρ ≤ b.re ∧ a ≠ b ∧
      ‖((l : ℂ) * a + m * a ^ 2) - ((l : ℂ) * b + m * b ^ 2)‖ < K * ‖a - b‖ := by
  obtain ⟨d, hd⟩ : ∃ d, d = K - (l - 2 * m * ρ) := ⟨_, rfl⟩
  have hd0 : 0 < d := by rw [hd]; linarith
  have hη : 0 < d / (m + 1) := by positivity
  have hmη : m * (d / (m + 1)) < d := by
    rw [← mul_div_assoc, div_lt_iff₀ (by linarith)]
    nlinarith
  have hn : ‖((-ρ : ℝ) : ℂ) - ((-ρ + d / (m + 1) : ℝ) : ℂ)‖ = d / (m + 1) := by
    rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs,
      show -ρ - (-ρ + d / (m + 1)) = -(d / (m + 1)) by ring, abs_neg, abs_of_pos hη]
  refine ⟨((-ρ : ℝ) : ℂ), ((-ρ + d / (m + 1) : ℝ) : ℂ), by simp,
    by rw [Complex.ofReal_re]; linarith, fun h => ?_, ?_⟩
  · have := congrArg Complex.re h
    simp only [Complex.ofReal_re] at this
    linarith
  · rw [floor_pair, hn, abs_of_nonneg (by nlinarith), mul_comm K]
    exact mul_lt_mul_of_pos_left (by linarith) hη

/-! ### One frequency: characteristic functions -/

section Measures

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

theorem integrable_exp_inner (ρ : Measure E) [IsFiniteMeasure ρ] (t : E) :
    Integrable (fun x : E => Complex.exp (↑(inner ℝ x t) * Complex.I)) ρ :=
  (integrable_const (1 : ℝ)).mono (by fun_prop) (by simp)

theorem charFun_add' (ρ σ : Measure E) [IsFiniteMeasure ρ] [IsFiniteMeasure σ] (t : E) :
    charFun (ρ + σ) t = charFun ρ t + charFun σ t := by
  rw [charFun_apply, integral_add_measure (integrable_exp_inner ρ t) (integrable_exp_inner σ t),
    ← charFun_apply, ← charFun_apply]

omit [FiniteDimensional ℝ E] [BorelSpace E] in
theorem charFun_smul' (c : ℝ≥0) (ρ : Measure E) (t : E) :
    charFun (c • ρ) t = ((c : ℝ) : ℂ) * charFun ρ t := by
  rw [charFun_apply, integral_smul_nnreal_measure, ← charFun_apply, NNReal.smul_def,
    Complex.real_smul]

/-- **The characteristic function of a weighted sum of finite measures.** -/
theorem charFun_finset_sum {ι : Type*} (s : Finset ι) (c : ι → ℝ≥0) (ρ : ι → Measure E)
    [∀ i, IsFiniteMeasure (ρ i)] (t : E) :
    charFun (∑ i ∈ s, c i • ρ i) t = ∑ i ∈ s, ((c i : ℝ) : ℂ) * charFun (ρ i) t := by
  rw [charFun_apply, integral_finsetSum_measure fun i _ => integrable_exp_inner _ t]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [integral_smul_nnreal_measure, ← charFun_apply, NNReal.smul_def, Complex.real_smul]

omit [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [BorelSpace E] in
theorem isFiniteMeasure_finset_sum {ι : Type*} (s : Finset ι) (ρ : ι → Measure E)
    (h : ∀ i ∈ s, IsFiniteMeasure (ρ i)) : IsFiniteMeasure (∑ i ∈ s, ρ i) := by
  classical
  induction s using Finset.induction_on with
  | empty => rw [Finset.sum_empty]; infer_instance
  | insert a s ha ih =>
    rw [Finset.sum_insert ha]
    haveI := h a (Finset.mem_insert_self a s)
    haveI := ih fun i hi => h i (Finset.mem_insert_of_mem hi)
    infer_instance

/-- The mixture law `c_w(μ) = Σ_{k=0}^{m} w_k • μ^{∗k}`, with `μ^{∗0} = δ₀`. -/
noncomputable def mixMeasure (m : ℕ) (w : ℕ → ℝ≥0) (μ : Measure E) : Measure E :=
  ∑ k ∈ range (m + 1), w k • convPow μ k

instance isFiniteMeasure_mixMeasure (m : ℕ) (w : ℕ → ℝ≥0) (μ : Measure E)
    [IsProbabilityMeasure μ] : IsFiniteMeasure (mixMeasure m w μ) :=
  isFiniteMeasure_finset_sum _ _ fun _ _ => inferInstance

/-- **The characteristic function of the mixture is a polynomial in that of the talker**:
`φ_{c_w μ}(t) = Σ_k w_k·φ_μ(t)^k`. -/
theorem charFun_mixMeasure (m : ℕ) (w : ℕ → ℝ≥0) (μ : Measure E) [IsProbabilityMeasure μ]
    (t : E) :
    charFun (mixMeasure m w μ) t = ∑ k ∈ range (m + 1), ((w k : ℝ) : ℂ) * charFun μ t ^ k := by
  rw [mixMeasure, charFun_finset_sum]
  simp only [charFun_convPow]

/-- **The margin bound at each frequency**, for any number of talkers. -/
theorem charFun_margin_bound {m : ℕ} (hm : 1 ≤ m) (w : ℕ → ℝ≥0) (μ ν : Measure E)
    [IsProbabilityMeasure μ] [IsProbabilityMeasure ν] (t : E) :
    margin m (fun k => (w k : ℝ)) * ‖charFun μ t - charFun ν t‖ ≤
      ‖charFun (mixMeasure m w μ) t - charFun (mixMeasure m w ν) t‖ := by
  rw [charFun_mixMeasure, charFun_mixMeasure]
  exact margin_bound_complex hm (fun k _ => (w k).2) (norm_charFun_le_one t)
    (norm_charFun_le_one t)

/-- **Two talkers with a floor at `t`**: if `Re φ_μ(t), Re φ_ν(t) ≥ −ρ`, then
`(l − 2mρ)·|φ_μ(t) − φ_ν(t)| ≤ |φ_{c μ}(t) − φ_{c ν}(t)|` with `c(μ) = l•μ + m•(μ ∗ μ)`. -/
theorem charFun_floor_bound {l m : ℝ≥0} {ρ : ℝ} (μ ν : Measure E) [IsFiniteMeasure μ]
    [IsFiniteMeasure ν] {t : E} (hμ : -ρ ≤ (charFun μ t).re) (hν : -ρ ≤ (charFun ν t).re) :
    ((l : ℝ) - 2 * m * ρ) * ‖charFun μ t - charFun ν t‖ ≤
      ‖charFun (l • μ + m • (μ ∗ μ)) t - charFun (l • ν + m • (ν ∗ ν)) t‖ := by
  rw [charFun_add_smul, charFun_add_smul, charFun_conv, charFun_conv]
  have h := floor_bound_complex (l := l) (m := m) m.2 hμ hν
  rwa [sq, sq] at h

/-- **The two-talker margin `l − 2m` at each frequency**, as the floor `ρ = 1`. -/
theorem charFun_compound_bound (l m : ℝ≥0) (μ ν : Measure E) [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] (t : E) :
    ((l : ℝ) - 2 * m) * ‖charFun μ t - charFun ν t‖ ≤
      ‖charFun (l • μ + m • (μ ∗ μ)) t - charFun (l • ν + m • (ν ∗ ν)) t‖ := by
  have hre : ∀ ρ : Measure E, IsProbabilityMeasure ρ → -1 ≤ (charFun ρ t).re := fun ρ _ => by
    have h1 := Complex.abs_re_le_norm (charFun ρ t)
    have h2 := norm_charFun_le_one (μ := ρ) t
    rw [abs_le] at h1
    linarith
  simpa using charFun_floor_bound (l := l) (m := m) (ρ := 1) μ ν (hre μ inferInstance)
    (hre ν inferInstance)

/-- **Identification, frequency by frequency**: with `κ(w) > 0`, equal mixture characteristic
functions at `t` give equal talker characteristic functions at `t`. -/
theorem charFun_eq_of_mix {m : ℕ} (hm : 1 ≤ m) (w : ℕ → ℝ≥0)
    (hκ : 0 < margin m (fun k => (w k : ℝ))) {μ ν : Measure E} [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] {t : E}
    (h : charFun (mixMeasure m w μ) t = charFun (mixMeasure m w ν) t) :
    charFun μ t = charFun ν t := by
  have hb := charFun_margin_bound hm w μ ν t
  rw [h, sub_self, norm_zero] at hb
  have h0 : ‖charFun μ t - charFun ν t‖ ≤ 0 := le_of_mul_le_mul_left (by rwa [mul_zero]) hκ
  exact sub_eq_zero.1 (norm_le_zero_iff.1 h0)

/-- **…so `c_w μ = c_w ν` forces `μ = ν`, for any number of talkers.** -/
theorem eq_of_mixMeasure_eq {m : ℕ} (hm : 1 ≤ m) (w : ℕ → ℝ≥0)
    (hκ : 0 < margin m (fun k => (w k : ℝ))) {μ ν : Measure E} [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] (h : mixMeasure m w μ = mixMeasure m w ν) : μ = ν :=
  Measure.ext_of_charFun (funext fun _ => charFun_eq_of_mix hm w hκ (by rw [h]))

/-- **Identification beyond the threshold**: if `Re φ_μ, Re φ_ν ≥ −ρ` everywhere and `l > 2mρ`,
then `l•μ + m•(μ ∗ μ) = l•ν + m•(ν ∗ ν)` forces `μ = ν`. -/
theorem eq_of_floor {l m : ℝ≥0} {ρ : ℝ} {μ ν : Measure E} [IsFiniteMeasure μ]
    [IsFiniteMeasure ν] (hμ : ∀ t, -ρ ≤ (charFun μ t).re) (hν : ∀ t, -ρ ≤ (charFun ν t).re)
    (hl : 2 * m * ρ < l) (h : l • μ + m • (μ ∗ μ) = l • ν + m • (ν ∗ ν)) : μ = ν := by
  refine Measure.ext_of_charFun (funext fun t => ?_)
  have hb := charFun_floor_bound (l := l) (m := m) μ ν (hμ t) (hν t)
  rw [h, sub_self, norm_zero] at hb
  have h0 : ‖charFun μ t - charFun ν t‖ ≤ 0 :=
    le_of_mul_le_mul_left (by rwa [mul_zero]) (by linarith)
  exact sub_eq_zero.1 (norm_le_zero_iff.1 h0)

theorem charFun_conv_sub (θ ρ σ : Measure E) [IsFiniteMeasure θ] [IsFiniteMeasure ρ]
    [IsFiniteMeasure σ] (t : E) :
    charFun (θ ∗ ρ) t - charFun (θ ∗ σ) t = charFun θ t * (charFun ρ t - charFun σ t) := by
  rw [charFun_conv, charFun_conv, mul_sub]

/-- **Noise as a factor**:
`|φ_θ(t)|·κ(w)·|φ_μ(t) − φ_ν(t)| ≤ |φ_{θ ∗ c_w μ}(t) − φ_{θ ∗ c_w ν}(t)|`. -/
theorem noise_bound_freq {m : ℕ} (hm : 1 ≤ m) (w : ℕ → ℝ≥0) (θ : Measure E) [IsFiniteMeasure θ]
    (μ ν : Measure E) [IsProbabilityMeasure μ] [IsProbabilityMeasure ν] (t : E) :
    ‖charFun θ t‖ * margin m (fun k => (w k : ℝ)) * ‖charFun μ t - charFun ν t‖ ≤
      ‖charFun (θ ∗ mixMeasure m w μ) t - charFun (θ ∗ mixMeasure m w ν) t‖ := by
  rw [charFun_conv_sub, norm_mul, mul_assoc]
  exact mul_le_mul_of_nonneg_left (charFun_margin_bound hm w μ ν t) (norm_nonneg _)

/-! ### A distance -/

/-- `D_κ(ρ, σ) = (∫ |φ_ρ − φ_σ|² dκ)^{1/2}`. -/
noncomputable def specDist (κ ρ σ : Measure E) : ℝ :=
  Real.sqrt (∫ t, ‖charFun ρ t - charFun σ t‖ ^ 2 ∂κ)

omit [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] in
theorem integrable_of_continuous_bdd {κ : Measure E} [IsFiniteMeasure κ] {f : E → ℝ}
    (hf : Continuous f) {C : ℝ} (hC : ∀ t, |f t| ≤ C) : Integrable f κ :=
  Integrable.of_bound hf.aestronglyMeasurable C
    (ae_of_all _ fun t => by rw [Real.norm_eq_abs]; exact hC t)

omit [FiniteDimensional ℝ E] [BorelSpace E] in
theorem norm_charFun_sub_le (ρ σ : Measure E) [IsFiniteMeasure ρ] [IsFiniteMeasure σ] (t : E) :
    ‖charFun ρ t - charFun σ t‖ ≤ ρ.real Set.univ + σ.real Set.univ :=
  (norm_sub_le _ _).trans (add_le_add (norm_charFun_le t) (norm_charFun_le t))

theorem continuous_norm_charFun_sub (ρ σ : Measure E) [IsFiniteMeasure ρ] [IsFiniteMeasure σ] :
    Continuous fun t => ‖charFun ρ t - charFun σ t‖ :=
  (continuous_charFun.sub continuous_charFun).norm

theorem integrable_sq_charFun_sub (κ ρ σ : Measure E) [IsFiniteMeasure κ] [IsFiniteMeasure ρ]
    [IsFiniteMeasure σ] : Integrable (fun t => ‖charFun ρ t - charFun σ t‖ ^ 2) κ :=
  integrable_of_continuous_bdd ((continuous_norm_charFun_sub ρ σ).pow 2) fun t => by
    rw [abs_of_nonneg (sq_nonneg _)]
    exact pow_le_pow_left₀ (norm_nonneg _) (norm_charFun_sub_le ρ σ t) 2

omit [FiniteDimensional ℝ E] [BorelSpace E] in
theorem specDist_nonneg (κ ρ σ : Measure E) : 0 ≤ specDist κ ρ σ := Real.sqrt_nonneg _

omit [FiniteDimensional ℝ E] [BorelSpace E] in
theorem specDist_self (κ ρ : Measure E) : specDist κ ρ ρ = 0 := by
  simp [specDist]

omit [FiniteDimensional ℝ E] [BorelSpace E] in
theorem specDist_comm (κ ρ σ : Measure E) : specDist κ ρ σ = specDist κ σ ρ := by
  simp only [specDist, norm_sub_rev]

omit [FiniteDimensional ℝ E] [BorelSpace E] in
theorem specDist_sq (κ ρ σ : Measure E) :
    specDist κ ρ σ ^ 2 = ∫ t, ‖charFun ρ t - charFun σ t‖ ^ 2 ∂κ :=
  Real.sq_sqrt (integral_nonneg fun _ => sq_nonneg _)

omit [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [BorelSpace E] in
/-- **Cauchy–Schwarz for real functions**, through the discriminant of `∫ (s·F − G)²`. -/
theorem sq_integral_mul_le {κ : Measure E} {F G : E → ℝ}
    (hF : Integrable (fun t => F t ^ 2) κ) (hG : Integrable (fun t => G t ^ 2) κ)
    (hFG : Integrable (fun t => F t * G t) κ) :
    (∫ t, F t * G t ∂κ) ^ 2 ≤ (∫ t, F t ^ 2 ∂κ) * ∫ t, G t ^ 2 ∂κ := by
  have h : ∀ s : ℝ, 0 ≤ (∫ t, F t ^ 2 ∂κ) * (s * s) + (-2 * ∫ t, F t * G t ∂κ) * s +
      ∫ t, G t ^ 2 ∂κ := fun s => by
    have ex : ∀ t, (s * F t - G t) ^ 2 =
        (s * s) * F t ^ 2 + (-2 * s) * (F t * G t) + G t ^ 2 := fun t => by ring
    have e : ∫ t, (s * F t - G t) ^ 2 ∂κ = (∫ t, F t ^ 2 ∂κ) * (s * s) +
        (-2 * ∫ t, F t * G t ∂κ) * s + ∫ t, G t ^ 2 ∂κ := by
      simp_rw [ex]
      rw [integral_add (f := fun t => s * s * F t ^ 2 + -2 * s * (F t * G t))
        (g := fun t => G t ^ 2) ((hF.const_mul _).add (hFG.const_mul _)) hG,
        integral_add (f := fun t => s * s * F t ^ 2) (g := fun t => -2 * s * (F t * G t))
        (hF.const_mul _) (hFG.const_mul _), integral_const_mul, integral_const_mul]
      ring
    rw [← e]
    exact integral_nonneg fun t => sq_nonneg _
  have hd := discrim_le_zero h
  rw [discrim] at hd
  nlinarith

/-- **The triangle inequality** `D_κ(ρ, τ) ≤ D_κ(ρ, σ) + D_κ(σ, τ)`. -/
theorem specDist_triangle (κ ρ σ τ : Measure E) [IsFiniteMeasure κ] [IsFiniteMeasure ρ]
    [IsFiniteMeasure σ] [IsFiniteMeasure τ] :
    specDist κ ρ τ ≤ specDist κ ρ σ + specDist κ σ τ := by
  obtain ⟨u, hu⟩ : ∃ u : E → ℝ, u = fun t => ‖charFun ρ t - charFun σ t‖ := ⟨_, rfl⟩
  obtain ⟨v, hv⟩ : ∃ v : E → ℝ, v = fun t => ‖charFun σ t - charFun τ t‖ := ⟨_, rfl⟩
  have hu2 : Integrable (fun t => u t ^ 2) κ := by rw [hu]; exact integrable_sq_charFun_sub κ ρ σ
  have hv2 : Integrable (fun t => v t ^ 2) κ := by rw [hv]; exact integrable_sq_charFun_sub κ σ τ
  have huv : Integrable (fun t => u t * v t) κ := by
    rw [hu, hv]
    refine integrable_of_continuous_bdd ((continuous_norm_charFun_sub ρ σ).mul
      (continuous_norm_charFun_sub σ τ))
      (C := (ρ.real Set.univ + σ.real Set.univ) * (σ.real Set.univ + τ.real Set.univ))
      fun t => ?_
    rw [abs_of_nonneg (mul_nonneg (norm_nonneg _) (norm_nonneg _))]
    exact mul_le_mul (norm_charFun_sub_le ρ σ t) (norm_charFun_sub_le σ τ t) (norm_nonneg _)
      (by positivity)
  have hA : 0 ≤ ∫ t, u t ^ 2 ∂κ := integral_nonneg fun _ => sq_nonneg _
  have hB : 0 ≤ ∫ t, v t ^ 2 ∂κ := integral_nonneg fun _ => sq_nonneg _
  have hCS : ∫ t, u t * v t ∂κ ≤ Real.sqrt (∫ t, u t ^ 2 ∂κ) * Real.sqrt (∫ t, v t ^ 2 ∂κ) := by
    rw [← Real.sqrt_mul hA]
    exact (le_abs_self _).trans (Real.abs_le_sqrt (sq_integral_mul_le hu2 hv2 huv))
  have hpt : ∀ t, ‖charFun ρ t - charFun τ t‖ ^ 2 ≤ u t ^ 2 + 2 * (u t * v t) + v t ^ 2 :=
    fun t => by
      have h := norm_add_le (charFun ρ t - charFun σ t) (charFun σ t - charFun τ t)
      rw [sub_add_sub_cancel] at h
      rw [hu, hv]
      nlinarith [norm_nonneg (charFun ρ t - charFun τ t)]
  have hint : ∫ t, ‖charFun ρ t - charFun τ t‖ ^ 2 ∂κ ≤
      (Real.sqrt (∫ t, u t ^ 2 ∂κ) + Real.sqrt (∫ t, v t ^ 2 ∂κ)) ^ 2 := by
    calc ∫ t, ‖charFun ρ t - charFun τ t‖ ^ 2 ∂κ
        ≤ ∫ t, (u t ^ 2 + 2 * (u t * v t) + v t ^ 2) ∂κ :=
          integral_mono (integrable_sq_charFun_sub κ ρ τ)
            ((hu2.add (huv.const_mul 2)).add hv2) hpt
      _ = (∫ t, u t ^ 2 ∂κ) + 2 * (∫ t, u t * v t ∂κ) + ∫ t, v t ^ 2 ∂κ := by
          rw [integral_add (f := fun t => u t ^ 2 + 2 * (u t * v t)) (g := fun t => v t ^ 2)
            (hu2.add (huv.const_mul 2)) hv2,
            integral_add (f := fun t => u t ^ 2) (g := fun t => 2 * (u t * v t)) hu2
            (huv.const_mul 2), integral_const_mul]
      _ ≤ _ := by
          rw [add_sq, Real.sq_sqrt hA, Real.sq_sqrt hB]
          linarith
  have hsu : specDist κ ρ σ = Real.sqrt (∫ t, u t ^ 2 ∂κ) := by rw [hu]; rfl
  have hsv : specDist κ σ τ = Real.sqrt (∫ t, v t ^ 2 ∂κ) := by rw [hv]; rfl
  rw [hsu, hsv, specDist]
  calc Real.sqrt (∫ t, ‖charFun ρ t - charFun τ t‖ ^ 2 ∂κ)
      ≤ Real.sqrt ((Real.sqrt (∫ t, u t ^ 2 ∂κ) + Real.sqrt (∫ t, v t ^ 2 ∂κ)) ^ 2) :=
        Real.sqrt_le_sqrt hint
    _ = _ := Real.sqrt_sq (by positivity)

omit [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [BorelSpace E] in
/-- `c·√(∫f) ≤ √(∫g)` from `c²·f ≤ g` almost everywhere when `c ≥ 0`. -/
theorem mul_sqrt_integral_le {κ : Measure E} {f g : E → ℝ} {c : ℝ} (hf : Integrable f κ)
    (hg : Integrable g κ) (h : 0 ≤ c → ∀ᵐ t ∂κ, c ^ 2 * f t ≤ g t) :
    c * Real.sqrt (∫ t, f t ∂κ) ≤ Real.sqrt (∫ t, g t ∂κ) := by
  rcases le_or_gt c 0 with hc | hc
  · nlinarith [Real.sqrt_nonneg (∫ t, f t ∂κ), Real.sqrt_nonneg (∫ t, g t ∂κ)]
  · have hle : c ^ 2 * ∫ t, f t ∂κ ≤ ∫ t, g t ∂κ := by
      rw [← integral_const_mul]
      exact integral_mono_ae (hf.const_mul _) hg (h hc.le)
    calc c * Real.sqrt (∫ t, f t ∂κ) = Real.sqrt (c ^ 2 * ∫ t, f t ∂κ) := by
          rw [Real.sqrt_mul (sq_nonneg c), Real.sqrt_sq hc.le]
      _ ≤ Real.sqrt (∫ t, g t ∂κ) := Real.sqrt_le_sqrt hle

/-- **The bound in `D_κ`**: `κ(w)·D_κ(μ, ν) ≤ D_κ(c_w μ, c_w ν)`. -/
theorem specDist_margin_bound {m : ℕ} (hm : 1 ≤ m) (w : ℕ → ℝ≥0) (κ : Measure E)
    [IsFiniteMeasure κ] (μ ν : Measure E) [IsProbabilityMeasure μ] [IsProbabilityMeasure ν] :
    margin m (fun k => (w k : ℝ)) * specDist κ μ ν ≤
      specDist κ (mixMeasure m w μ) (mixMeasure m w ν) :=
  mul_sqrt_integral_le (integrable_sq_charFun_sub κ μ ν) (integrable_sq_charFun_sub κ _ _)
    fun hc => ae_of_all _ fun t => by
      rw [← mul_pow]
      exact pow_le_pow_left₀ (mul_nonneg hc (norm_nonneg _)) (charFun_margin_bound hm w μ ν t) 2

/-- **With a floor that holds `κ`-almost everywhere**: `(l − 2mρ)·D_κ(μ, ν) ≤ D_κ(c μ, c ν)`. -/
theorem specDist_floor_bound {l m : ℝ≥0} {ρ : ℝ} (κ : Measure E) [IsFiniteMeasure κ]
    (μ ν : Measure E) [IsFiniteMeasure μ] [IsFiniteMeasure ν]
    (hfl : ∀ᵐ t ∂κ, -ρ ≤ (charFun μ t).re ∧ -ρ ≤ (charFun ν t).re) :
    ((l : ℝ) - 2 * m * ρ) * specDist κ μ ν ≤
      specDist κ (l • μ + m • (μ ∗ μ)) (l • ν + m • (ν ∗ ν)) :=
  mul_sqrt_integral_le (integrable_sq_charFun_sub κ μ ν) (integrable_sq_charFun_sub κ _ _)
    fun hc => hfl.mono fun t ht => by
      rw [← mul_pow]
      exact pow_le_pow_left₀ (mul_nonneg hc (norm_nonneg _))
        (charFun_floor_bound μ ν ht.1 ht.2) 2

/-- **Approximate matching in `D_κ`**: with `κ(w) > 0`, `D_κ(c_w q, r) ≤ δ₁` and
`D_κ(c_w p, r) ≤ δ₂` give `D_κ(p, q) ≤ (δ₁ + δ₂)/κ(w)`. -/
theorem specDist_approx {m : ℕ} (hm : 1 ≤ m) (w : ℕ → ℝ≥0)
    (hκ : 0 < margin m (fun k => (w k : ℝ))) (κ : Measure E) [IsFiniteMeasure κ]
    {p q r : Measure E} [IsProbabilityMeasure p] [IsProbabilityMeasure q] [IsFiniteMeasure r]
    {δ₁ δ₂ : ℝ} (h₁ : specDist κ (mixMeasure m w q) r ≤ δ₁)
    (h₂ : specDist κ (mixMeasure m w p) r ≤ δ₂) :
    specDist κ p q ≤ (δ₁ + δ₂) / margin m (fun k => (w k : ℝ)) := by
  rw [le_div_iff₀ hκ, mul_comm]
  have hb := specDist_margin_bound hm w κ p q
  have ht := specDist_triangle κ (mixMeasure m w p) r (mixMeasure m w q)
  rw [specDist_comm κ r] at ht
  linarith

/-- The frequency weight `κ_θ`, with density `|φ_θ(t)|²` with respect to `κ`. -/
noncomputable def noiseWeight (κ θ : Measure E) : Measure E :=
  κ.withDensity fun t => ENNReal.ofReal (‖charFun θ t‖ ^ 2)

instance isFiniteMeasure_noiseWeight (κ θ : Measure E) [IsFiniteMeasure κ] [IsFiniteMeasure θ] :
    IsFiniteMeasure (noiseWeight κ θ) :=
  isFiniteMeasure_withDensity_ofReal
    (integrable_of_continuous_bdd (continuous_charFun.norm.pow 2) fun t => by
      rw [abs_of_nonneg (sq_nonneg _)]
      exact pow_le_pow_left₀ (norm_nonneg _) (norm_charFun_le t) 2).hasFiniteIntegral

theorem specDist_noiseWeight (κ θ ρ σ : Measure E) [IsFiniteMeasure θ] :
    specDist (noiseWeight κ θ) ρ σ =
      Real.sqrt (∫ t, ‖charFun θ t‖ ^ 2 * ‖charFun ρ t - charFun σ t‖ ^ 2 ∂κ) := by
  have hmeas : Measurable fun t => (‖charFun θ t‖ ^ 2).toNNReal :=
    (continuous_charFun.norm.pow 2).measurable.real_toNNReal
  rw [specDist, noiseWeight]
  change Real.sqrt (∫ t, ‖charFun ρ t - charFun σ t‖ ^ 2
    ∂(κ.withDensity fun t => (((‖charFun θ t‖ ^ 2).toNNReal : ℝ≥0) : ℝ≥0∞))) = _
  rw [integral_withDensity_eq_integral_smul hmeas]
  congr 1
  refine integral_congr_ae (ae_of_all _ fun t => ?_)
  simp only [NNReal.smul_def, smul_eq_mul, Real.coe_toNNReal _ (sq_nonneg _)]

/-- **Noise reweights the frequencies**: `κ(w)·D_{κ_θ}(μ, ν) ≤ D_κ(θ ∗ c_w μ, θ ∗ c_w ν)`. -/
theorem specDist_noise {m : ℕ} (hm : 1 ≤ m) (w : ℕ → ℝ≥0) (κ θ : Measure E) [IsFiniteMeasure κ]
    [IsFiniteMeasure θ] (μ ν : Measure E) [IsProbabilityMeasure μ] [IsProbabilityMeasure ν] :
    margin m (fun k => (w k : ℝ)) * specDist (noiseWeight κ θ) μ ν ≤
      specDist κ (θ ∗ mixMeasure m w μ) (θ ∗ mixMeasure m w ν) := by
  rw [specDist_noiseWeight, specDist]
  refine mul_sqrt_integral_le ?_ (integrable_sq_charFun_sub κ _ _) fun hc => ae_of_all _ fun t => ?_
  · refine integrable_of_continuous_bdd ((continuous_charFun.norm.pow 2).mul
      ((continuous_norm_charFun_sub μ ν).pow 2)) (C := θ.real Set.univ ^ 2 * 2 ^ 2) fun t => ?_
    rw [abs_of_nonneg (by positivity)]
    refine mul_le_mul (pow_le_pow_left₀ (norm_nonneg _) (norm_charFun_le t) 2)
      (pow_le_pow_left₀ (norm_nonneg _) ?_ 2) (by positivity) (by positivity)
    simpa [one_add_one_eq_two] using norm_charFun_sub_le μ ν t
  · rw [charFun_conv_sub, norm_mul, mul_pow]
    have hb := pow_le_pow_left₀ (mul_nonneg hc (norm_nonneg _))
      (charFun_margin_bound hm w μ ν t) 2
    rw [mul_pow] at hb
    nlinarith [sq_nonneg ‖charFun θ t‖]

end Measures

/-! ### Samples -/

section Samples

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω}
  [IsProbabilityMeasure P]

/-- The empirical measure `(1/n)·Σ_j δ_{x_j}`. -/
noncomputable def empMeasure {n : ℕ} (x : Fin n → E) : Measure E :=
  ∑ j, ((n : ℝ≥0)⁻¹) • Measure.dirac (x j)

instance isFiniteMeasure_empMeasure {n : ℕ} (x : Fin n → E) : IsFiniteMeasure (empMeasure x) :=
  isFiniteMeasure_finset_sum _ _ fun _ _ => inferInstance

theorem charFun_empMeasure {n : ℕ} (x : Fin n → E) (t : E) :
    charFun (empMeasure x) t =
      ((1 / n : ℝ) : ℂ) * ∑ j, Complex.exp (↑(inner ℝ (x j) t) * Complex.I) := by
  rw [empMeasure, charFun_finset_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [charFun_dirac]
  push_cast
  ring

theorem re_charFun (μ : Measure E) [IsFiniteMeasure μ] (t : E) :
    (charFun μ t).re = ∫ x, Real.cos (inner ℝ x t) ∂μ := by
  have h := integral_re (𝕜 := ℂ) (integrable_exp_inner μ t)
  simp only [RCLike.re_to_complex, Complex.exp_ofReal_mul_I_re] at h
  rw [charFun_apply, ← h]

theorem im_charFun (μ : Measure E) [IsFiniteMeasure μ] (t : E) :
    (charFun μ t).im = ∫ x, Real.sin (inner ℝ x t) ∂μ := by
  have h := integral_im (𝕜 := ℂ) (integrable_exp_inner μ t)
  simp only [RCLike.im_to_complex, Complex.exp_ofReal_mul_I_im] at h
  rw [charFun_apply, ← h]

omit [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [BorelSpace E] in
/-- **The mean-square deviation of a sample mean**: for `n` pairwise independent draws with law
`μ` and `f` measurable with `|f| ≤ 1`, `𝔼((1/n)Σ_j f(X_j) − 𝔼f)² = (𝔼f² − (𝔼f)²)/n`. -/
theorem mean_sq_dev {μ : Measure E} {n : ℕ} (hn : 0 < n) {X : Fin n → Ω → E}
    (hX : ∀ j, Measurable (X j)) (hlaw : ∀ j, P.map (X j) = μ)
    (hind : Pairwise fun j k => IndepFun (X j) (X k) P) {f : E → ℝ} (hf : Measurable f)
    (hfb : ∀ x, |f x| ≤ 1) :
    ∫ ω, ((1 / n : ℝ) * ∑ j, f (X j ω) - ∫ x, f x ∂μ) ^ 2 ∂P =
      ((∫ x, f x ^ 2 ∂μ) - (∫ x, f x ∂μ) ^ 2) / n := by
  have hmeas : ∀ j, Measurable fun ω => f (X j ω) := fun j => hf.comp (hX j)
  have hL2 : ∀ j, MemLp (fun ω => f (X j ω)) 2 P := fun j =>
    MemLp.of_bound (hmeas j).aestronglyMeasurable 1
      (ae_of_all _ fun ω => by rw [Real.norm_eq_abs]; exact hfb _)
  have hE : ∀ j, ∫ ω, f (X j ω) ∂P = ∫ x, f x ∂μ := fun j => by
    rw [← hlaw j, integral_map (hX j).aemeasurable hf.aestronglyMeasurable]
  have hE2 : ∀ j, ∫ ω, f (X j ω) ^ 2 ∂P = ∫ x, f x ^ 2 ∂μ := fun j => by
    rw [← hlaw j, integral_map (hX j).aemeasurable (hf.pow_const 2).aestronglyMeasurable]
  have hvar : ∀ j, variance (fun ω => f (X j ω)) P = ∫ x, f x ^ 2 ∂μ - (∫ x, f x ∂μ) ^ 2 :=
    fun j => by
      rw [variance_eq_sub (hL2 j)]
      simp only [Pi.pow_apply]
      rw [hE2, hE]
  have hsum : variance (∑ j, fun ω => f (X j ω)) P = ∑ j, variance (fun ω => f (X j ω)) P :=
    IndepFun.variance_sum (fun j _ => hL2 j) fun j _ k _ hjk => (hind hjk).comp hf hf
  have hn' : (n : ℝ) ≠ 0 := by exact_mod_cast hn.ne'
  have hmean : ∫ ω, (1 / n : ℝ) * ∑ j, f (X j ω) ∂P = ∫ x, f x ∂μ := by
    rw [integral_const_mul, integral_finsetSum _ fun j _ => (hL2 j).integrable one_le_two,
      Finset.sum_congr rfl fun j _ => hE j, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
      nsmul_eq_mul]
    field_simp
  have hAmeas : Measurable fun ω => (1 / n : ℝ) * ∑ j, f (X j ω) :=
    (Finset.measurable_sum _ fun j _ => hmeas j).const_mul _
  have hv := variance_eq_integral (μ := P) hAmeas.aemeasurable
  rw [hmean] at hv
  have hA : (fun ω => (1 / n : ℝ) * ∑ j, f (X j ω)) =
      fun ω => (1 / n : ℝ) * (∑ j, fun ω => f (X j ω)) ω := by
    funext ω
    rw [Finset.sum_apply]
  rw [← hv, hA, variance_const_mul, hsum, Finset.sum_congr rfl fun j _ => hvar j,
    Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  field_simp

/-- **The mean-square error at one frequency**: for `n` pairwise independent draws with law `μ`,
`𝔼|φ_n(t) − φ_μ(t)|² = (1 − |φ_μ(t)|²)/n`. -/
theorem mse_one_freq {μ : Measure E} {n : ℕ} (hn : 0 < n) {X : Fin n → Ω → E}
    (hX : ∀ j, Measurable (X j)) (hlaw : ∀ j, P.map (X j) = μ)
    (hind : Pairwise fun j k => IndepFun (X j) (X k) P) (t : E) :
    ∫ ω, ‖charFun (empMeasure fun j => X j ω) t - charFun μ t‖ ^ 2 ∂P =
      (1 - ‖charFun μ t‖ ^ 2) / n := by
  haveI : IsProbabilityMeasure μ := by
    rw [← hlaw ⟨0, hn⟩]
    exact Measure.isProbabilityMeasure_map (hX _).aemeasurable
  have hin : Measurable fun x : E => inner ℝ x t :=
    (continuous_id.inner continuous_const).measurable
  have hc := mean_sq_dev (f := fun x => Real.cos (inner ℝ x t)) hn hX hlaw hind
    (Real.measurable_cos.comp hin) fun x => Real.abs_cos_le_one _
  have hs := mean_sq_dev (f := fun x => Real.sin (inner ℝ x t)) hn hX hlaw hind
    (Real.measurable_sin.comp hin) fun x => Real.abs_sin_le_one _
  have hpt : ∀ ω, ‖charFun (empMeasure fun j => X j ω) t - charFun μ t‖ ^ 2 =
      ((1 / n : ℝ) * ∑ j, Real.cos (inner ℝ (X j ω) t) - ∫ x, Real.cos (inner ℝ x t) ∂μ) ^ 2 +
      ((1 / n : ℝ) * ∑ j, Real.sin (inner ℝ (X j ω) t) - ∫ x, Real.sin (inner ℝ x t) ∂μ) ^ 2 :=
    fun ω => by
      rw [Complex.sq_norm, Complex.normSq_apply, Complex.sub_re, Complex.sub_im,
        charFun_empMeasure, re_charFun μ, im_charFun μ, Complex.re_ofReal_mul,
        Complex.im_ofReal_mul, Complex.re_sum, Complex.im_sum]
      simp only [Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]
      ring
  have hbdd : ∀ g : ℝ → ℝ, Measurable g → (∀ y, |g y| ≤ 1) →
      Integrable (fun ω => ((1 / n : ℝ) * ∑ j, g (inner ℝ (X j ω) t) -
        ∫ x, g (inner ℝ x t) ∂μ) ^ 2) P := fun g hg hgb => by
    refine (MemLp.of_bound ?_ (((1 / n : ℝ) * n + 1) ^ 2) ?_).integrable le_rfl
    · exact (((Finset.measurable_sum _ fun j _ => (hg.comp (hin.comp (hX j)))).const_mul _).sub
        measurable_const).pow_const 2 |>.aestronglyMeasurable
    · refine ae_of_all _ fun ω => ?_
      rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
      refine pow_le_pow_left₀ (abs_nonneg _) ?_ 2 |>.trans' (sq_abs _).symm.le
      refine (abs_sub _ _).trans (add_le_add ?_ ?_)
      · rw [abs_mul, abs_of_nonneg (by positivity)]
        refine mul_le_mul_of_nonneg_left ((Finset.abs_sum_le_sum_abs _ _).trans ?_)
          (by positivity)
        refine (Finset.sum_le_sum fun j _ => hgb _).trans ?_
        simp
      · refine (abs_integral_le_integral_abs).trans ?_
        refine (integral_mono_of_nonneg (ae_of_all _ fun _ => abs_nonneg _)
          (integrable_const 1) (ae_of_all _ fun x => hgb _)).trans ?_
        simp
  rw [integral_congr_ae (ae_of_all _ hpt), integral_add (hbdd _ Real.measurable_cos
    Real.abs_cos_le_one) (hbdd _ Real.measurable_sin Real.abs_sin_le_one), hc, hs]
  have hone : ∫ x, Real.cos (inner ℝ x t) ^ 2 ∂μ + ∫ x, Real.sin (inner ℝ x t) ^ 2 ∂μ = 1 := by
    have hci : Integrable (fun x : E => Real.cos (inner ℝ x t) ^ 2) μ :=
      integrable_of_continuous_bdd ((Real.continuous_cos.comp
        (continuous_id.inner continuous_const)).pow 2) fun x => by
          rw [abs_of_nonneg (sq_nonneg _)]
          exact (sq_le_one_iff_abs_le_one _).2 (Real.abs_cos_le_one _)
    have hsi : Integrable (fun x : E => Real.sin (inner ℝ x t) ^ 2) μ :=
      integrable_of_continuous_bdd ((Real.continuous_sin.comp
        (continuous_id.inner continuous_const)).pow 2) fun x => by
          rw [abs_of_nonneg (sq_nonneg _)]
          exact (sq_le_one_iff_abs_le_one _).2 (Real.abs_sin_le_one _)
    rw [← integral_add hci hsi]
    simp [Real.cos_sq_add_sin_sq]
  have hnorm : ‖charFun μ t‖ ^ 2 =
      (∫ x, Real.cos (inner ℝ x t) ∂μ) ^ 2 + (∫ x, Real.sin (inner ℝ x t) ∂μ) ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply, re_charFun, im_charFun]
    ring
  rw [hnorm, ← hone]
  ring

/-- **…in particular at most `1/n`.** -/
theorem mse_one_freq_le {μ : Measure E} {n : ℕ} (hn : 0 < n) {X : Fin n → Ω → E}
    (hX : ∀ j, Measurable (X j)) (hlaw : ∀ j, P.map (X j) = μ)
    (hind : Pairwise fun j k => IndepFun (X j) (X k) P) (t : E) :
    ∫ ω, ‖charFun (empMeasure fun j => X j ω) t - charFun μ t‖ ^ 2 ∂P ≤ 1 / n := by
  rw [mse_one_freq hn hX hlaw hind]
  exact div_le_div_of_nonneg_right (by nlinarith [sq_nonneg ‖charFun μ t‖]) (by positivity)

end Samples


/-! ### Attempts: all frequencies and a sample size -/

section AllFrequencies

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E] {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω}
  [IsProbabilityMeasure P]

theorem norm_charFun_empMeasure_le {n : ℕ} (hn : 0 < n) (x : Fin n → E) (t : E) :
    ‖charFun (empMeasure x) t‖ ≤ 1 := by
  rw [charFun_empMeasure, norm_mul, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
  calc (1 / n : ℝ) * ‖∑ j, Complex.exp (↑(inner ℝ (x j) t) * Complex.I)‖
      ≤ (1 / n : ℝ) * ∑ j, ‖Complex.exp (↑(inner ℝ (x j) t) * Complex.I)‖ :=
        mul_le_mul_of_nonneg_left (norm_sum_le _ _) (by positivity)
    _ = 1 := by
        simp only [Complex.norm_exp_ofReal_mul_I, Finset.sum_const, Finset.card_univ,
          Fintype.card_fin, nsmul_eq_mul, mul_one]
        field_simp

theorem measurable_sq_empCharFun_sub (μ : Measure E) [IsFiniteMeasure μ] {n : ℕ}
    {X : Fin n → Ω → E} (hX : ∀ j, Measurable (X j)) :
    Measurable fun p : Ω × E =>
      ‖charFun (empMeasure fun j => X j p.1) p.2 - charFun μ p.2‖ ^ 2 := by
  simp_rw [charFun_empMeasure]
  refine ((Measurable.sub ?_ (continuous_charFun.measurable.comp measurable_snd)).norm).pow_const 2
  refine Measurable.const_mul (Finset.measurable_sum _ fun j _ => ?_) _
  exact Complex.measurable_exp.comp ((Complex.measurable_ofReal.comp
    (continuous_inner.measurable.comp
      (((hX j).comp measurable_fst).prodMk measurable_snd))).mul_const _)

/-- **Attempt, all frequencies**: `𝔼[D_κ(μ_n, μ)²] = (1/n)·∫(1 − |φ_μ|²) dκ ≤ κ(E)/n`. -/
theorem mse_all_freq {μ : Measure E} {n : ℕ} (hn : 0 < n) {X : Fin n → Ω → E}
    (hX : ∀ j, Measurable (X j)) (hlaw : ∀ j, P.map (X j) = μ)
    (hind : Pairwise fun j k => IndepFun (X j) (X k) P) (κ : Measure E) [IsFiniteMeasure κ] :
    ∫ ω, specDist κ (empMeasure fun j => X j ω) μ ^ 2 ∂P =
        (1 / n) * ∫ t, (1 - ‖charFun μ t‖ ^ 2) ∂κ ∧
      ∫ ω, specDist κ (empMeasure fun j => X j ω) μ ^ 2 ∂P ≤ κ.real Set.univ / n := by
  haveI : IsProbabilityMeasure μ := by
    rw [← hlaw ⟨0, hn⟩]
    exact Measure.isProbabilityMeasure_map (hX _).aemeasurable
  have hint : Integrable (Function.uncurry fun ω t =>
      ‖charFun (empMeasure fun j => X j ω) t - charFun μ t‖ ^ 2) (P.prod κ) := by
    refine Integrable.of_bound (measurable_sq_empCharFun_sub μ hX).aestronglyMeasurable (2 ^ 2)
      (ae_of_all _ fun p => ?_)
    rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
    refine pow_le_pow_left₀ (norm_nonneg _) ((norm_sub_le _ _).trans ?_) 2
    linarith [norm_charFun_empMeasure_le hn (fun j => X j p.1) p.2,
      norm_charFun_le_one (μ := μ) p.2]
  have e1 : ∫ ω, specDist κ (empMeasure fun j => X j ω) μ ^ 2 ∂P =
      ∫ ω, ∫ t, ‖charFun (empMeasure fun j => X j ω) t - charFun μ t‖ ^ 2 ∂κ ∂P :=
    integral_congr_ae (ae_of_all _ fun ω => specDist_sq _ _ _)
  have hfi : Integrable (fun t => 1 - ‖charFun μ t‖ ^ 2) κ :=
    integrable_of_continuous_bdd (continuous_const.sub (continuous_charFun.norm.pow 2))
      (C := 1) fun t => by
        have h := norm_charFun_le_one (μ := μ) t
        rw [abs_le]
        constructor <;> nlinarith [norm_nonneg (charFun μ t)]
  have e2 : ∫ ω, specDist κ (empMeasure fun j => X j ω) μ ^ 2 ∂P =
      (1 / n) * ∫ t, (1 - ‖charFun μ t‖ ^ 2) ∂κ := by
    rw [e1, integral_integral_swap hint,
      integral_congr_ae (ae_of_all _ fun t => mse_one_freq hn hX hlaw hind t), integral_div]
    ring
  have hle : ∫ t, (1 - ‖charFun μ t‖ ^ 2) ∂κ ≤ κ.real Set.univ := by
    calc ∫ t, (1 - ‖charFun μ t‖ ^ 2) ∂κ ≤ ∫ _, (1 : ℝ) ∂κ :=
          integral_mono hfi (integrable_const 1) fun t => by
            linarith [sq_nonneg ‖charFun μ t‖]
      _ = κ.real Set.univ := by simp
  refine ⟨e2, ?_⟩
  rw [e2]
  calc (1 / n : ℝ) * ∫ t, (1 - ‖charFun μ t‖ ^ 2) ∂κ ≤ (1 / n : ℝ) * κ.real Set.univ :=
        mul_le_mul_of_nonneg_left hle (by positivity)
    _ = κ.real Set.univ / n := by ring

/-- **Attempt, a sample size**: for `n` pairwise independent draws with law `c_w p`, `κ(w) > 0` and
`η > 0`, there is a measurable event of probability at least `1 − η` on which every probability
measure `q` with `D_κ(c_w q, c_n) ≤ δ` has `D_κ(p, q) ≤ (δ + √(κ(E)/(nη)))/κ(w)`. -/
theorem sample_size {m : ℕ} (hm : 1 ≤ m) (w : ℕ → ℝ≥0) (hκ : 0 < margin m (fun k => (w k : ℝ)))
    (κ : Measure E) [IsFiniteMeasure κ] {p : Measure E} [IsProbabilityMeasure p] {n : ℕ}
    (hn : 0 < n) {Y : Fin n → Ω → E} (hY : ∀ j, Measurable (Y j))
    (hlaw : ∀ j, P.map (Y j) = mixMeasure m w p)
    (hind : Pairwise fun j k => IndepFun (Y j) (Y k) P) {η : ℝ} (hη : 0 < η) (δ : ℝ) :
    ∃ G : Set Ω, MeasurableSet G ∧ 1 - η ≤ P.real G ∧ ∀ ω ∈ G, ∀ q : Measure E,
      IsProbabilityMeasure q →
      specDist κ (mixMeasure m w q) (empMeasure fun j => Y j ω) ≤ δ →
      specDist κ p q ≤ (δ + Real.sqrt (κ.real Set.univ / (n * η))) /
        margin m (fun k => (w k : ℝ)) := by
  obtain ⟨a, ha⟩ : ∃ a, a = κ.real Set.univ / (n * η) := ⟨_, rfl⟩
  obtain ⟨D, hD⟩ : ∃ D : Ω → ℝ, D = fun ω =>
      ∫ t, ‖charFun (empMeasure fun j => Y j ω) t - charFun (mixMeasure m w p) t‖ ^ 2 ∂κ :=
    ⟨_, rfl⟩
  have hDmeas : Measurable D := by
    rw [hD]
    exact ((measurable_sq_empCharFun_sub (mixMeasure m w p) hY).stronglyMeasurable
      |>.integral_prod_right' (ν := κ)).measurable
  have hDsq : ∀ ω, D ω = specDist κ (empMeasure fun j => Y j ω) (mixMeasure m w p) ^ 2 :=
    fun ω => by rw [hD, specDist_sq]
  have hD0 : ∀ ω, 0 ≤ D ω := fun ω => by rw [hDsq]; exact sq_nonneg _
  refine ⟨{ω | D ω ≤ a}, measurableSet_le hDmeas measurable_const, ?_, ?_⟩
  · have hn' : (0 : ℝ) < n := by exact_mod_cast hn
    rcases (measureReal_nonneg : (0 : ℝ) ≤ κ.real Set.univ).lt_or_eq with hpos | hzero
    · have ha0 : 0 < a := by rw [ha]; positivity
      have hmean := (mse_all_freq hn hY hlaw hind κ).2
      have hint : Integrable D P := by
        refine Integrable.of_bound hDmeas.aestronglyMeasurable (κ.real Set.univ * 2 ^ 2)
          (ae_of_all _ fun ω => ?_)
        rw [Real.norm_eq_abs, abs_of_nonneg (hD0 ω), hD]
        refine (integral_mono (integrable_sq_charFun_sub κ _ _) (integrable_const (2 ^ 2))
          fun t => ?_).trans (by simp [mul_comm])
        refine pow_le_pow_left₀ (norm_nonneg _) ((norm_sub_le _ _).trans ?_) 2
        haveI : IsProbabilityMeasure (mixMeasure m w p) := by
          rw [← hlaw ⟨0, hn⟩]
          exact Measure.isProbabilityMeasure_map (hY _).aemeasurable
        linarith [norm_charFun_empMeasure_le hn (fun j => Y j ω) t,
          norm_charFun_le_one (μ := mixMeasure m w p) t]
      have hmk := mul_meas_ge_le_integral_of_nonneg (ae_of_all _ hD0) hint a
      have hED : ∫ ω, D ω ∂P ≤ κ.real Set.univ / n := by
        rw [integral_congr_ae (ae_of_all _ hDsq)]
        exact hmean
      have hbad : P.real {ω | a ≤ D ω} ≤ η := by
        have h1 : a * P.real {ω | a ≤ D ω} ≤ κ.real Set.univ / n := hmk.trans hED
        have h2 : κ.real Set.univ / n = a * η := by
          rw [ha]
          field_simp
        rw [h2] at h1
        exact le_of_mul_le_mul_left h1 ha0
      have hsub : {ω | D ω ≤ a}ᶜ ⊆ {ω | a ≤ D ω} := fun ω hω => by
        simp only [Set.mem_compl_iff, Set.mem_setOf_eq, not_le] at hω
        exact hω.le
      have hc := measureReal_compl (μ := P) (s := {ω | D ω ≤ a})
        (measurableSet_le hDmeas measurable_const)
      rw [probReal_univ] at hc
      have := (measureReal_mono hsub).trans hbad
      linarith
    · have hk : κ = 0 := by
        rw [← Measure.measure_univ_eq_zero]
        rw [eq_comm, measureReal_eq_zero_iff] at hzero
        exact hzero
      have hall : {ω | D ω ≤ a} = Set.univ := by
        ext ω
        simp only [Set.mem_setOf_eq, Set.mem_univ, iff_true]
        rw [hD]
        simp only [hk, integral_zero_measure]
        simp [ha, ← hzero]
      rw [hall, probReal_univ]
      linarith
  · intro ω hω q _ hq
    have hle : specDist κ (mixMeasure m w p) (empMeasure fun j => Y j ω) ≤ Real.sqrt a := by
      rw [specDist_comm, ← Real.sqrt_sq (specDist_nonneg _ _ _), ← hDsq]
      exact Real.sqrt_le_sqrt hω
    rw [← ha]
    exact specDist_approx hm w hκ κ hq hle

end AllFrequencies

/-! ### Further attempts -/

section Further

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-- **The product of two characteristic functions as a kernel integral**:
`∫ φ_ρ·conj φ_σ dκ = ∬ φ_κ(x − y) d(ρ ⊗ σ)`. -/
theorem integral_charFun_mul_conj (κ ρ σ : Measure E) [IsFiniteMeasure κ] [IsFiniteMeasure ρ]
    [IsFiniteMeasure σ] :
    ∫ t, charFun ρ t * conj (charFun σ t) ∂κ = ∫ z, charFun κ (z.1 - z.2) ∂(ρ.prod σ) := by
  have hpt : ∀ t, charFun ρ t * conj (charFun σ t) =
      ∫ z, Complex.exp (↑(inner ℝ (z.1 - z.2) t) * Complex.I) ∂(ρ.prod σ) := fun t => by
    rw [charFun_apply, charFun_apply, ← integral_conj, ← integral_prod_mul]
    refine integral_congr_ae (ae_of_all _ fun z => ?_)
    dsimp only
    rw [← Complex.exp_conj, ← Complex.exp_add, inner_sub_left]
    congr 1
    simp only [map_mul, Complex.conj_ofReal, Complex.conj_I]
    push_cast
    ring
  have hcont : Continuous fun q : E × (E × E) =>
      Complex.exp (↑(inner ℝ (q.2.1 - q.2.2) q.1) * Complex.I) := by fun_prop
  have hint : Integrable (Function.uncurry fun t (z : E × E) =>
      Complex.exp (↑(inner ℝ (z.1 - z.2) t) * Complex.I)) (κ.prod (ρ.prod σ)) :=
    (integrable_const (1 : ℝ)).mono hcont.aestronglyMeasurable
      (ae_of_all _ fun q => by simp [Function.uncurry, Complex.norm_exp_ofReal_mul_I])
  rw [integral_congr_ae (ae_of_all _ hpt), integral_integral_swap hint]
  refine integral_congr_ae (ae_of_all _ fun z => ?_)
  dsimp only
  rw [charFun_apply]
  refine integral_congr_ae (ae_of_all _ fun t => ?_)
  dsimp only
  rw [real_inner_comm]

/-- **Attempt, the kernel form**: with `k(x, y) = Re φ_κ(x − y)`,
`D_κ(ρ, σ)² = ∬k d(ρ ⊗ ρ) + ∬k d(σ ⊗ σ) − 2·∬k d(ρ ⊗ σ)`. -/
theorem specDist_sq_kernel (κ ρ σ : Measure E) [IsFiniteMeasure κ] [IsFiniteMeasure ρ]
    [IsFiniteMeasure σ] :
    specDist κ ρ σ ^ 2 = ∫ z, (charFun κ (z.1 - z.2)).re ∂(ρ.prod ρ) +
      ∫ z, (charFun κ (z.1 - z.2)).re ∂(σ.prod σ) -
        2 * ∫ z, (charFun κ (z.1 - z.2)).re ∂(ρ.prod σ) := by
  have hci : ∀ (α β : Measure E) [IsFiniteMeasure α] [IsFiniteMeasure β],
      Integrable (fun t => charFun α t * conj (charFun β t)) κ := fun α β _ _ =>
    (integrable_const ((α.real Set.univ) * (β.real Set.univ))).mono
      ((continuous_charFun.mul (continuous_charFun.star)).aestronglyMeasurable)
      (ae_of_all _ fun t => by
        rw [norm_mul, Complex.norm_conj, Real.norm_of_nonneg (by positivity)]
        exact mul_le_mul (norm_charFun_le t) (norm_charFun_le t) (norm_nonneg _)
          (by positivity))
  have hki : ∀ (α β : Measure E) [IsFiniteMeasure α] [IsFiniteMeasure β],
      Integrable (fun z : E × E => charFun κ (z.1 - z.2)) (α.prod β) := fun α β _ _ =>
    (integrable_const (κ.real Set.univ)).mono
      ((continuous_charFun.comp (continuous_fst.sub continuous_snd)).aestronglyMeasurable)
      (ae_of_all _ fun z => by
        rw [Real.norm_of_nonneg (by positivity)]
        exact norm_charFun_le _)
  obtain ⟨A, hA⟩ : ∃ A : E → ℂ, A = fun t => charFun ρ t * conj (charFun ρ t) := ⟨_, rfl⟩
  obtain ⟨B, hB⟩ : ∃ B : E → ℂ, B = fun t => charFun σ t * conj (charFun σ t) := ⟨_, rfl⟩
  obtain ⟨C, hC⟩ : ∃ C : E → ℂ, C = fun t => charFun ρ t * conj (charFun σ t) := ⟨_, rfl⟩
  obtain ⟨D, hD⟩ : ∃ D : E → ℂ, D = fun t => charFun σ t * conj (charFun ρ t) := ⟨_, rfl⟩
  have iA : Integrable A κ := by rw [hA]; exact hci ρ ρ
  have iB : Integrable B κ := by rw [hB]; exact hci σ σ
  have iC : Integrable C κ := by rw [hC]; exact hci ρ σ
  have iD : Integrable D κ := by rw [hD]; exact hci σ ρ
  have hpt : ∀ t, ‖charFun ρ t - charFun σ t‖ ^ 2 = (A t + B t - C t - D t).re := fun t => by
    rw [hA, hB, hC, hD, Complex.sq_norm, Complex.normSq_apply]
    simp only [Complex.sub_re, Complex.add_re, Complex.mul_re, Complex.conj_re, Complex.conj_im,
      Complex.sub_im]
    ring
  have hswap : ∫ z, charFun κ (z.1 - z.2) ∂(σ.prod ρ) =
      conj (∫ z, charFun κ (z.1 - z.2) ∂(ρ.prod σ)) := by
    rw [← integral_conj, ← integral_prod_swap]
    refine integral_congr_ae (ae_of_all _ fun z => ?_)
    dsimp only
    rw [Prod.fst_swap, Prod.snd_swap, ← charFun_neg, neg_sub]
  have hre : ∀ f : E → ℂ, Integrable f κ → ∫ t, (f t).re ∂κ = (∫ t, f t ∂κ).re := fun f hf => by
    have h := integral_re (𝕜 := ℂ) hf
    simpa only [RCLike.re_to_complex] using h
  have hreP : ∀ (α β : Measure E) [IsFiniteMeasure α] [IsFiniteMeasure β],
      ∫ z, (charFun κ (z.1 - z.2)).re ∂(α.prod β) =
        (∫ z, charFun κ (z.1 - z.2) ∂(α.prod β)).re := fun α β _ _ => by
    have h := integral_re (𝕜 := ℂ) (hki α β)
    simpa only [RCLike.re_to_complex] using h
  have eA : ∫ t, A t ∂κ = ∫ z, charFun κ (z.1 - z.2) ∂(ρ.prod ρ) := by
    rw [hA]; exact integral_charFun_mul_conj κ ρ ρ
  have eB : ∫ t, B t ∂κ = ∫ z, charFun κ (z.1 - z.2) ∂(σ.prod σ) := by
    rw [hB]; exact integral_charFun_mul_conj κ σ σ
  have eC : ∫ t, C t ∂κ = ∫ z, charFun κ (z.1 - z.2) ∂(ρ.prod σ) := by
    rw [hC]; exact integral_charFun_mul_conj κ ρ σ
  have eD : ∫ t, D t ∂κ = conj (∫ z, charFun κ (z.1 - z.2) ∂(ρ.prod σ)) := by
    rw [hD, ← hswap]; exact integral_charFun_mul_conj κ σ ρ
  rw [specDist_sq, integral_congr_ae (ae_of_all _ hpt),
    hre (fun t => A t + B t - C t - D t) (((iA.add iB).sub iC).sub iD),
    integral_sub (f := fun t => A t + B t - C t) (g := D) ((iA.add iB).sub iC) iD,
    integral_sub (f := fun t => A t + B t) (g := C) (iA.add iB) iC,
    integral_add (f := A) (g := B) iA iB, eA, eB, eC, eD, hreP, hreP, hreP]
  simp only [Complex.sub_re, Complex.add_re, Complex.conj_re]
  ring

/-- **Attempt, `D_κ` separates**: if `κ` gives positive mass to every nonempty open set and
`D_κ(ρ, σ) = 0`, then `ρ = σ`. -/
theorem eq_of_specDist_eq_zero (κ : Measure E) [IsFiniteMeasure κ] [κ.IsOpenPosMeasure]
    {ρ σ : Measure E} [IsFiniteMeasure ρ] [IsFiniteMeasure σ] (h : specDist κ ρ σ = 0) :
    ρ = σ := by
  have h2 : ∫ t, ‖charFun ρ t - charFun σ t‖ ^ 2 ∂κ = 0 := by
    rw [← specDist_sq, h]
    ring
  have hae : (fun t => ‖charFun ρ t - charFun σ t‖ ^ 2) =ᵐ[κ] 0 :=
    (integral_eq_zero_iff_of_nonneg (fun t => sq_nonneg _)
      (integrable_sq_charFun_sub κ ρ σ)).1 h2
  have heq : (fun t => ‖charFun ρ t - charFun σ t‖ ^ 2) = 0 :=
    (((continuous_norm_charFun_sub ρ σ).pow 2).ae_eq_iff_eq κ continuous_const).1 hae
  refine Measure.ext_of_charFun (funext fun t => ?_)
  have ht := congrFun heq t
  simp only [Pi.zero_apply, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, pow_eq_zero_iff,
    norm_eq_zero] at ht
  exact sub_eq_zero.1 ht

/-- The characteristic function through a linear channel: `φ_{M_*ρ}(t) = φ_ρ(Mᵀt)`. -/
theorem charFun_map_clm (M : E →L[ℝ] E) (ρ : Measure E) (t : E) :
    charFun (ρ.map M) t = charFun ρ (ContinuousLinearMap.adjoint M t) := by
  rw [charFun_apply, charFun_apply, integral_map M.measurable.aemeasurable
    (Continuous.aestronglyMeasurable (by fun_prop))]
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  dsimp only
  rw [ContinuousLinearMap.adjoint_inner_right]

/-- **Attempt, a linear channel**: `c_w(M_*μ) = M_*(c_w μ)` for a continuous linear map `M`. -/
theorem mixMeasure_map (m : ℕ) (w : ℕ → ℝ≥0) (M : E →L[ℝ] E) (μ : Measure E)
    [IsProbabilityMeasure μ] : mixMeasure m w (μ.map M) = (mixMeasure m w μ).map M := by
  haveI : IsProbabilityMeasure (μ.map M) :=
    Measure.isProbabilityMeasure_map M.measurable.aemeasurable
  refine Measure.ext_of_charFun (funext fun t => ?_)
  rw [charFun_mixMeasure, charFun_map_clm, charFun_map_clm, charFun_mixMeasure]

/-- The law of the difference of two independent draws from `η`. -/
noncomputable def symmLaw (η : Measure E) : Measure E := η ∗ η.map (fun x => -x)

instance isFiniteMeasure_symmLaw (η : Measure E) [IsFiniteMeasure η] :
    IsFiniteMeasure (symmLaw η) := by
  unfold symmLaw
  infer_instance

/-- **Attempt, symmetrized laws**: `φ_{η ∗ (−η)}(t) = |φ_η(t)|²`, which is nonnegative. -/
theorem charFun_symmLaw (η : Measure E) [IsFiniteMeasure η] (t : E) :
    charFun (symmLaw η) t = ((‖charFun η t‖ ^ 2 : ℝ) : ℂ) := by
  have hneg : charFun (η.map (fun x => -x)) t = conj (charFun η t) := by
    rw [← charFun_neg, charFun_apply, charFun_apply, integral_map measurable_neg.aemeasurable
      (Continuous.aestronglyMeasurable (by fun_prop))]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    dsimp only
    rw [inner_neg_left, inner_neg_right]
  rw [symmLaw, charFun_conv, hneg, Complex.mul_conj, Complex.normSq_eq_norm_sq]

/-- **…so for symmetrized laws the two-talker margin is `l`**, with no threshold. -/
theorem symm_bound (l m : ℝ≥0) (η ζ : Measure E) [IsFiniteMeasure η] [IsFiniteMeasure ζ]
    (t : E) :
    (l : ℝ) * ‖charFun (symmLaw η) t - charFun (symmLaw ζ) t‖ ≤
      ‖charFun (l • symmLaw η + m • (symmLaw η ∗ symmLaw η)) t -
        charFun (l • symmLaw ζ + m • (symmLaw ζ ∗ symmLaw ζ)) t‖ := by
  have h := charFun_floor_bound (l := l) (m := m) (ρ := 0) (t := t) (symmLaw η) (symmLaw ζ)
    (by rw [charFun_symmLaw, Complex.ofReal_re, neg_zero]; positivity)
    (by rw [charFun_symmLaw, Complex.ofReal_re, neg_zero]; positivity)
  simpa using h

/-- **…and single talk of any positive weight identifies a symmetrized law.** -/
theorem eq_of_symm {l m : ℝ≥0} (hl : 0 < l) {η ζ : Measure E} [IsFiniteMeasure η]
    [IsFiniteMeasure ζ]
    (h : l • symmLaw η + m • (symmLaw η ∗ symmLaw η) =
      l • symmLaw ζ + m • (symmLaw ζ ∗ symmLaw ζ)) :
    symmLaw η = symmLaw ζ :=
  eq_of_floor (ρ := 0)
    (fun t => by rw [charFun_symmLaw, Complex.ofReal_re, neg_zero]; positivity)
    (fun t => by rw [charFun_symmLaw, Complex.ofReal_re, neg_zero]; positivity)
    (by simpa using hl) h

end Further


/-! ### Instances -/

section Instances

theorem charFun_dirac_real (x t : ℝ) :
    charFun (Measure.dirac x) t = Complex.exp (↑(x * t) * Complex.I) := by
  rw [charFun_dirac, Real.inner_apply]

/-- The weights `(0, 1, 1/4)`: one talker alone with weight `1`, two with weight `1/4`. -/
noncomputable def wInst : ℕ → ℝ≥0 := fun k => if k = 1 then 1 else if k = 2 then 1 / 4 else 0

/-- **Instance, the bound**: on `ℝ`, `δ₀` and `δ₁` at `t = π` have characteristic functions `1` and
`−1`, the margin of `(0, 1, 1/4)` is `1/2`, and the mixtures take the values `5/4` and `−3/4`. -/
theorem bound_instance :
    charFun (Measure.dirac (0 : ℝ)) Real.pi = 1 ∧ charFun (Measure.dirac (1 : ℝ)) Real.pi = -1 ∧
      margin 2 (fun k => (wInst k : ℝ)) = 1 / 2 ∧
      charFun (mixMeasure 2 wInst (Measure.dirac (0 : ℝ))) Real.pi = 5 / 4 ∧
      charFun (mixMeasure 2 wInst (Measure.dirac (1 : ℝ))) Real.pi = -3 / 4 ∧
      margin 2 (fun k => (wInst k : ℝ)) *
          ‖charFun (Measure.dirac (0 : ℝ)) Real.pi - charFun (Measure.dirac (1 : ℝ)) Real.pi‖ ≤
        ‖charFun (mixMeasure 2 wInst (Measure.dirac (0 : ℝ))) Real.pi -
          charFun (mixMeasure 2 wInst (Measure.dirac (1 : ℝ))) Real.pi‖ := by
  have h0 : charFun (Measure.dirac (0 : ℝ)) Real.pi = 1 := by
    rw [charFun_dirac_real, zero_mul, Complex.ofReal_zero, zero_mul, Complex.exp_zero]
  have h1 : charFun (Measure.dirac (1 : ℝ)) Real.pi = -1 := by
    rw [charFun_dirac_real, one_mul, Complex.exp_pi_mul_I]
  refine ⟨h0, h1, ?_, ?_, ?_, charFun_margin_bound (by norm_num) wInst _ _ _⟩
  · simp [margin, wInst]
    norm_num
  · rw [charFun_mixMeasure, h0]
    simp [Finset.sum_range_succ, wInst]
    norm_num
  · rw [charFun_mixMeasure, h1]
    simp [Finset.sum_range_succ, wInst]
    norm_num

/-- The law `(1/4)·δ₋₁ + (1/2)·δ₀ + (1/4)·δ₁` on `ℝ`. -/
noncomputable def mu0 : Measure ℝ :=
  (1 / 4 : ℝ≥0) • Measure.dirac (-1) + (1 / 2 : ℝ≥0) • Measure.dirac 0 +
    (1 / 4 : ℝ≥0) • Measure.dirac 1

instance isFiniteMeasure_mu0 : IsFiniteMeasure mu0 := by
  unfold mu0
  infer_instance

/-- **A law with nonnegative characteristic function**: `φ_{μ₀}(t) = (1 + cos t)/2`. -/
theorem charFun_mu0 (t : ℝ) : charFun mu0 t = (((1 + Real.cos t) / 2 : ℝ) : ℂ) := by
  rw [mu0, charFun_add', charFun_add', charFun_smul', charFun_smul', charFun_smul',
    charFun_dirac_real, charFun_dirac_real, charFun_dirac_real, Complex.ofReal_div,
    Complex.ofReal_add, Complex.ofReal_one, Complex.ofReal_cos, Complex.cos]
  push_cast
  simp only [one_mul, zero_mul, Complex.exp_zero, neg_mul]
  ring

/-- **Instance, the floor**: `μ₀` and `δ₀` with `ρ = 0`, `l = 1/2`, `m = 1` and `t = π`. Here
`l < 2m`, the characteristic functions are `0` and `1` with nonnegative real parts everywhere, and
the mixtures take the values `0` and `3/2`. -/
theorem floor_instance :
    ((1 / 2 : ℝ≥0) : ℝ) < 2 * ((1 : ℝ≥0) : ℝ) ∧ charFun mu0 Real.pi = 0 ∧
      charFun (Measure.dirac (0 : ℝ)) Real.pi = 1 ∧
      (∀ t, 0 ≤ (charFun mu0 t).re) ∧ (∀ t, 0 ≤ (charFun (Measure.dirac (0 : ℝ)) t).re) ∧
      charFun ((1 / 2 : ℝ≥0) • mu0 + (1 : ℝ≥0) • (mu0 ∗ mu0)) Real.pi = 0 ∧
      charFun ((1 / 2 : ℝ≥0) • Measure.dirac (0 : ℝ) +
        (1 : ℝ≥0) • (Measure.dirac 0 ∗ Measure.dirac 0)) Real.pi = 3 / 2 ∧
      (((1 / 2 : ℝ≥0) : ℝ) - 2 * ((1 : ℝ≥0) : ℝ) * 0) *
          ‖charFun mu0 Real.pi - charFun (Measure.dirac (0 : ℝ)) Real.pi‖ ≤
        ‖charFun ((1 / 2 : ℝ≥0) • mu0 + (1 : ℝ≥0) • (mu0 ∗ mu0)) Real.pi -
          charFun ((1 / 2 : ℝ≥0) • Measure.dirac (0 : ℝ) +
            (1 : ℝ≥0) • (Measure.dirac 0 ∗ Measure.dirac 0)) Real.pi‖ := by
  have hd : ∀ t : ℝ, charFun (Measure.dirac (0 : ℝ)) t = 1 := fun t => by
    rw [charFun_dirac_real, zero_mul, Complex.ofReal_zero, zero_mul, Complex.exp_zero]
  have hm0 : charFun mu0 Real.pi = 0 := by
    rw [charFun_mu0, Real.cos_pi]
    norm_num
  have hre : ∀ t, 0 ≤ (charFun mu0 t).re := fun t => by
    rw [charFun_mu0, Complex.ofReal_re]
    linarith [Real.neg_one_le_cos t]
  have hre0 : ∀ t, 0 ≤ (charFun (Measure.dirac (0 : ℝ)) t).re := fun t => by
    rw [hd]
    norm_num
  refine ⟨by norm_num, hm0, hd _, hre, hre0, ?_, ?_, ?_⟩
  · rw [charFun_add_smul, charFun_conv, hm0]
    simp
  · rw [charFun_add_smul, charFun_conv, hd]
    norm_num
  · exact charFun_floor_bound (ρ := 0) mu0 (Measure.dirac 0) (by rw [neg_zero]; exact hre _)
      (by rw [neg_zero]; exact hre0 _)

/-- **Instance, the distance**: for `κ = δ_π` on `ℝ`, `D_κ` is the modulus of the difference at
`π`. -/
theorem specDist_dirac (ρ σ : Measure ℝ) :
    specDist (Measure.dirac Real.pi) ρ σ = ‖charFun ρ Real.pi - charFun σ Real.pi‖ := by
  rw [specDist, integral_dirac, Real.sqrt_sq (norm_nonneg _)]

/-- The law `±1` with probability `1/2` each. -/
noncomputable def pm1 : Measure ℝ :=
  (1 / 2 : ℝ≥0) • Measure.dirac (-1) + (1 / 2 : ℝ≥0) • Measure.dirac 1

instance isProbabilityMeasure_pm1 : IsProbabilityMeasure pm1 :=
  ⟨by simp [pm1, ENNReal.inv_two_add_inv_two]⟩

theorem charFun_pm1 (t : ℝ) : charFun pm1 t = (Real.cos t : ℂ) := by
  rw [pm1, charFun_add', charFun_smul', charFun_smul', charFun_dirac_real, charFun_dirac_real,
    Complex.ofReal_cos, Complex.cos]
  push_cast
  simp only [one_mul, neg_mul]
  ring

/-- The two coordinates of `ℝ × ℝ`. -/
def coords : Fin 2 → ℝ × ℝ → ℝ := ![Prod.fst, Prod.snd]

/-- **Instance, samples**: two independent draws of `±1` at `t = π/2`, where the characteristic
function is `0` and `𝔼|φ₂|² = 1/2`. -/
theorem samples_instance :
    charFun pm1 (Real.pi / 2) = 0 ∧
      ∫ ω, ‖charFun (empMeasure fun j => coords j ω) (Real.pi / 2)‖ ^ 2 ∂(pm1.prod pm1) =
        1 / 2 := by
  have hc : charFun pm1 (Real.pi / 2) = 0 := by
    rw [charFun_pm1, Real.cos_pi_div_two, Complex.ofReal_zero]
  have hX : ∀ j, Measurable (coords j) := fun j => by
    fin_cases j
    · exact measurable_fst
    · exact measurable_snd
  have hlaw : ∀ j, (pm1.prod pm1).map (coords j) = pm1 := fun j => by
    fin_cases j
    · simp [coords, Measure.map_fst_prod]
    · simp [coords, Measure.map_snd_prod]
  have h01 : IndepFun (coords 0) (coords 1) (pm1.prod pm1) :=
    indepFun_prod₀ (X := id) (Y := id) aemeasurable_id aemeasurable_id
  have hind : Pairwise fun j k => IndepFun (coords j) (coords k) (pm1.prod pm1) := by
    intro j k hjk
    fin_cases j <;> fin_cases k
    · exact absurd rfl hjk
    · exact h01
    · exact h01.symm
    · exact absurd rfl hjk
  refine ⟨hc, ?_⟩
  have h := mse_one_freq (by norm_num) hX hlaw hind (Real.pi / 2)
  simp only [hc, sub_zero, norm_zero] at h
  rw [h]
  norm_num

end Instances

#print axioms norm_pow_sub_pow_le
#print axioms margin_bound_complex
#print axioms floor_bound_complex
#print axioms floor_pair
#print axioms floor_sharp
#print axioms integrable_exp_inner
#print axioms charFun_add'
#print axioms charFun_smul'
#print axioms charFun_finset_sum
#print axioms isFiniteMeasure_finset_sum
#print axioms isFiniteMeasure_mixMeasure
#print axioms charFun_mixMeasure
#print axioms charFun_margin_bound
#print axioms charFun_floor_bound
#print axioms charFun_compound_bound
#print axioms charFun_eq_of_mix
#print axioms eq_of_mixMeasure_eq
#print axioms eq_of_floor
#print axioms charFun_conv_sub
#print axioms noise_bound_freq
#print axioms integrable_of_continuous_bdd
#print axioms norm_charFun_sub_le
#print axioms continuous_norm_charFun_sub
#print axioms integrable_sq_charFun_sub
#print axioms specDist_nonneg
#print axioms specDist_self
#print axioms specDist_comm
#print axioms specDist_sq
#print axioms sq_integral_mul_le
#print axioms specDist_triangle
#print axioms mul_sqrt_integral_le
#print axioms specDist_margin_bound
#print axioms specDist_floor_bound
#print axioms specDist_approx
#print axioms isFiniteMeasure_noiseWeight
#print axioms specDist_noiseWeight
#print axioms specDist_noise
#print axioms isFiniteMeasure_empMeasure
#print axioms charFun_empMeasure
#print axioms re_charFun
#print axioms im_charFun
#print axioms mean_sq_dev
#print axioms mse_one_freq
#print axioms mse_one_freq_le
#print axioms norm_charFun_empMeasure_le
#print axioms measurable_sq_empCharFun_sub
#print axioms mse_all_freq
#print axioms sample_size
#print axioms integral_charFun_mul_conj
#print axioms specDist_sq_kernel
#print axioms eq_of_specDist_eq_zero
#print axioms charFun_map_clm
#print axioms mixMeasure_map
#print axioms isFiniteMeasure_symmLaw
#print axioms charFun_symmLaw
#print axioms symm_bound
#print axioms eq_of_symm
#print axioms charFun_dirac_real
#print axioms bound_instance
#print axioms isFiniteMeasure_mu0
#print axioms charFun_mu0
#print axioms floor_instance
#print axioms specDist_dirac
#print axioms isProbabilityMeasure_pm1
#print axioms charFun_pm1
#print axioms samples_instance

end TimeFrequency.MixtureLawSpectral
