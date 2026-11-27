import Enthymemata.TimeFrequency.TwoChannelCovariances

/-! # One window, two statistics: a linear filter gives the second covariance

Two sources `s₁, s₂` on a window `I` reach two microphones as `x_k = a₁(k)·s₁ + a₂(k)·s₂`. A
`ℂ`-linear map `T` applied to both channels gives `T x_k = a₁(k)·T s₁ + a₂(k)·T s₂`, so when the
sources are orthogonal over the window and so are their images, the covariances of the channels and
of the filtered channels are `C = P₁·A(a₁) + P₂·A(a₂)` and `C′ = P₁ᵀ·A(a₁) + P₂ᵀ·A(a₂)`. The
results of `TwoChannelCovariances` for two windows then hold for one window and a filter, with the
ratios `ρ_k = P_kᵀ/P_k` of filtered power to power in place of the changes of power.

* The output `y = Σ_k conj w(k)·x_k` is `⟨w, a₁⟩·s₁ + ⟨w, a₂⟩·s₂`, its power is `u₁ + u₂` with
  `u_k = P_k·|⟨a_k, w⟩|²`, and its filtered power is `ρ₁u₁ + ρ₂u₂`. So `ρ_T(y)` is the mean of
  `ρ₁, ρ₂` weighted by `u₁, u₂`: the slowest output is source 1 alone and the fastest source 2.
* On `ZMod n`, sources orthogonal at every lag stay so under every filter `Σ_j c_j·shift j`, which
  gives both orthogonality hypotheses at once.
* For `T = shift 1 − 1`, `0 ≤ ρ_T(s) ≤ 4`, with `0` exactly for constant `s`.
* With `M` microphones and `M` sources the covariances are `mixCov B P` and `mixCov B Pᵀ`, and a
  vector orthogonal to every column but the `k`-th is a generalized eigenvector for `ρ_k`. -/

open Matrix ComplexConjugate TimeFrequency.TwoChannelCovariances TimeFrequency.SharedKernelViews

namespace TimeFrequency.SlownessExtraction

section Window

variable {I J : Type*} [Fintype I] [Fintype J]

/-- The power `Σ_i |s(i)|²` of a window. -/
noncomputable def power (s : I → ℂ) : ℝ := ∑ i, ‖s i‖ ^ 2

/-- The ratio `ρ_T(s) = Σ|T s|²/Σ|s|²` of filtered power to power. -/
noncomputable def ratio (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) (s : I → ℂ) : ℝ := power (T s) / power s

/-- The two channels `x_k = a₁(k)·s₁ + a₂(k)·s₂`. -/
def channels (a₁ a₂ : Fin 2 → ℂ) (s₁ s₂ : I → ℂ) : Fin 2 → I → ℂ :=
  fun k i => a₁ k * s₁ i + a₂ k * s₂ i

/-- The output `y(i) = Σ_k conj w(k)·x_k(i)` of `w ∈ ℂ²`. -/
def output (w : Fin 2 → ℂ) (x : Fin 2 → I → ℂ) : I → ℂ := fun i => ∑ k, conj (w k) * x k i

theorem power_nonneg (s : I → ℂ) : 0 ≤ power s :=
  Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem power_pos {s : I → ℂ} (hs : s ≠ 0) : 0 < power s := sum_norm_sq_pos hs

omit [Fintype I] in
theorem channels_eq (a₁ a₂ : Fin 2 → ℂ) (s₁ s₂ : I → ℂ) (k : Fin 2) :
    channels a₁ a₂ s₁ s₂ k = a₁ k • s₁ + a₂ k • s₂ := by
  funext i
  simp [channels]

omit [Fintype I] [Fintype J] in
/-- **The filter acts on the sources**: `T x_k = a₁(k)·T s₁ + a₂(k)·T s₂`. -/
theorem filter_channels (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) (a₁ a₂ : Fin 2 → ℂ) (s₁ s₂ : I → ℂ) :
    (fun k => T (channels a₁ a₂ s₁ s₂ k)) = channels a₁ a₂ (T s₁) (T s₂) := by
  funext k
  rw [channels_eq, channels_eq, map_add, map_smul, map_smul]

theorem cov_channels (a₁ a₂ : Fin 2 → ℂ) {s₁ s₂ : I → ℂ} (h : ∑ i, s₁ i * conj (s₂ i) = 0) :
    Cov (channels a₁ a₂ s₁ s₂) = (power s₁ : ℂ) • A a₁ + (power s₂ : ℂ) • A a₂ :=
  cov_mix_orth a₁ a₂ h

omit [Fintype I] in
/-- **The second covariance from one window**: if `Σ T s₁·conj T s₂ = 0`, the covariance of the
filtered channels is `P₁ᵀ·A(a₁) + P₂ᵀ·A(a₂)`. -/
theorem cov_filter (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) (a₁ a₂ : Fin 2 → ℂ) {s₁ s₂ : I → ℂ}
    (h : ∑ j, T s₁ j * conj (T s₂ j) = 0) :
    Cov (fun k => T (channels a₁ a₂ s₁ s₂ k)) =
      (power (T s₁) : ℂ) • A a₁ + (power (T s₂) : ℂ) • A a₂ := by
  rw [filter_channels]
  exact cov_channels a₁ a₂ h

/-- **Extraction from one window**: a vector orthogonal to `a₂` satisfies `C′·w = ρ₁·C·w`. -/
theorem extract_filtered (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) {a₁ a₂ w : Fin 2 → ℂ} {s₁ s₂ : I → ℂ}
    (hs₁ : s₁ ≠ 0) (ho : ∑ i, s₁ i * conj (s₂ i) = 0) (hoT : ∑ j, T s₁ j * conj (T s₂ j) = 0)
    (hw : ip a₂ w = 0) :
    Cov (fun k => T (channels a₁ a₂ s₁ s₂ k)) *ᵥ w =
      (ratio T s₁ : ℂ) • (Cov (channels a₁ a₂ s₁ s₂) *ᵥ w) := by
  rw [cov_filter T a₁ a₂ hoT, cov_channels a₁ a₂ ho]
  exact (extract_one (power_pos hs₁).ne' hw).1

/-- **…and the same with the indices exchanged.** -/
theorem extract_filtered_two (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) {a₁ a₂ w : Fin 2 → ℂ} {s₁ s₂ : I → ℂ}
    (hs₂ : s₂ ≠ 0) (ho : ∑ i, s₁ i * conj (s₂ i) = 0) (hoT : ∑ j, T s₁ j * conj (T s₂ j) = 0)
    (hw : ip a₁ w = 0) :
    Cov (fun k => T (channels a₁ a₂ s₁ s₂ k)) *ᵥ w =
      (ratio T s₂ : ℂ) • (Cov (channels a₁ a₂ s₁ s₂) *ᵥ w) := by
  rw [cov_filter T a₁ a₂ hoT, cov_channels a₁ a₂ ho]
  exact (extract_two (power_pos hs₂).ne' hw).1

/-- **Every generalized eigenvector picks out one source**: with `ρ₁ ≠ ρ₂`, `w ≠ 0` and
`C′·w = λ·C·w`, either `λ = ρ₁` and `⟨a₂, w⟩ = 0`, or `λ = ρ₂` and `⟨a₁, w⟩ = 0`. -/
theorem eigen_filtered (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) {a₁ a₂ w : Fin 2 → ℂ} {s₁ s₂ : I → ℂ}
    (hD : D a₁ a₂ ≠ 0) (hs₁ : s₁ ≠ 0) (hs₂ : s₂ ≠ 0) (ho : ∑ i, s₁ i * conj (s₂ i) = 0)
    (hoT : ∑ j, T s₁ j * conj (T s₂ j) = 0) (hρ : ratio T s₁ ≠ ratio T s₂) (hw : w ≠ 0)
    {lam : ℂ}
    (he : Cov (fun k => T (channels a₁ a₂ s₁ s₂ k)) *ᵥ w =
      lam • (Cov (channels a₁ a₂ s₁ s₂) *ᵥ w)) :
    (lam = ratio T s₁ ∧ ip a₂ w = 0) ∨ (lam = ratio T s₂ ∧ ip a₁ w = 0) := by
  rw [cov_filter T a₁ a₂ hoT, cov_channels a₁ a₂ ho] at he
  exact eigen_picks hD (power_pos hs₁) (power_pos hs₂) hρ hw he

/-- **The ratios are read without the directions**: `tr(C⁻¹·C′) = ρ₁ + ρ₂` and
`det(C⁻¹·C′) = ρ₁·ρ₂`. -/
theorem trace_det_filtered (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) {a₁ a₂ : Fin 2 → ℂ} {s₁ s₂ : I → ℂ}
    (hD : D a₁ a₂ ≠ 0) (hs₁ : s₁ ≠ 0) (hs₂ : s₂ ≠ 0) (ho : ∑ i, s₁ i * conj (s₂ i) = 0)
    (hoT : ∑ j, T s₁ j * conj (T s₂ j) = 0) :
    ((Cov (channels a₁ a₂ s₁ s₂))⁻¹ * Cov (fun k => T (channels a₁ a₂ s₁ s₂ k))).trace =
        ((ratio T s₁ + ratio T s₂ : ℝ) : ℂ) ∧
      ((Cov (channels a₁ a₂ s₁ s₂))⁻¹ * Cov (fun k => T (channels a₁ a₂ s₁ s₂ k))).det =
        ((ratio T s₁ * ratio T s₂ : ℝ) : ℂ) := by
  rw [cov_filter T a₁ a₂ hoT, cov_channels a₁ a₂ ho]
  exact trace_det_ratio hD (power_pos hs₁).ne' (power_pos hs₂).ne'

/-! ### The output's ratio is a weighted mean -/

omit [Fintype I] in
theorem output_channels (w a₁ a₂ : Fin 2 → ℂ) (s₁ s₂ : I → ℂ) :
    output w (channels a₁ a₂ s₁ s₂) = ip w a₁ • s₁ + ip w a₂ • s₂ := by
  funext i
  simp only [output, channels, ip, Fin.sum_univ_two, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  ring

omit [Fintype I] [Fintype J] in
theorem filter_output (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) (w a₁ a₂ : Fin 2 → ℂ) (s₁ s₂ : I → ℂ) :
    T (output w (channels a₁ a₂ s₁ s₂)) = ip w a₁ • T s₁ + ip w a₂ • T s₂ := by
  rw [output_channels, map_add, map_smul, map_smul]

/-- **The power of a combination of orthogonal windows**:
`Σ|α·u + β·v|² = |α|²·Σ|u|² + |β|²·Σ|v|²` when `Σ u·conj v = 0`. -/
theorem power_comb {u v : J → ℂ} (h : ∑ j, u j * conj (v j) = 0) (α β : ℂ) :
    power (α • u + β • v) = ‖α‖ ^ 2 * power u + ‖β‖ ^ 2 * power v := by
  have h' : ∑ j, v j * conj (u j) = 0 := by
    have hc := congrArg conj h
    rw [map_sum, map_zero] at hc
    rw [← hc]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [map_mul, Complex.conj_conj, mul_comm]
  have hn : ∀ z : ℂ, ((‖z‖ ^ 2 : ℝ) : ℂ) = z * conj z := fun z => by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
  apply Complex.ofReal_injective
  simp only [power]
  rw [Complex.ofReal_add, Complex.ofReal_mul, Complex.ofReal_mul, ← sum_mul_conj, ← sum_mul_conj,
    ← sum_mul_conj, hn, hn]
  have e : ∀ j, (α • u + β • v) j * conj ((α • u + β • v) j) =
      α * conj α * (u j * conj (u j)) + β * conj β * (v j * conj (v j)) +
        (α * conj β * (u j * conj (v j)) + β * conj α * (v j * conj (u j))) := fun j => by
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, map_add, map_mul]
    ring
  rw [Finset.sum_congr rfl fun j _ => e j, Finset.sum_add_distrib, Finset.sum_add_distrib,
    Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum,
    ← Finset.mul_sum, h, h', mul_zero, mul_zero, add_zero, add_zero]

theorem norm_ip_swap (a w : Fin 2 → ℂ) : ‖ip w a‖ = ‖ip a w‖ := by
  rw [ip_swap, Complex.norm_conj]

/-- **The output's powers**: with `u_k = P_k·|⟨a_k, w⟩|²`, `Σ|y|² = u₁ + u₂` and
`Σ|T y|² = P₁ᵀ·|⟨a₁, w⟩|² + P₂ᵀ·|⟨a₂, w⟩|²`. -/
theorem output_powers (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) {a₁ a₂ : Fin 2 → ℂ} {s₁ s₂ : I → ℂ}
    (ho : ∑ i, s₁ i * conj (s₂ i) = 0) (hoT : ∑ j, T s₁ j * conj (T s₂ j) = 0)
    (w : Fin 2 → ℂ) :
    power (output w (channels a₁ a₂ s₁ s₂)) =
        power s₁ * ‖ip a₁ w‖ ^ 2 + power s₂ * ‖ip a₂ w‖ ^ 2 ∧
      power (T (output w (channels a₁ a₂ s₁ s₂))) =
        power (T s₁) * ‖ip a₁ w‖ ^ 2 + power (T s₂) * ‖ip a₂ w‖ ^ 2 := by
  refine ⟨?_, ?_⟩
  · rw [output_channels, power_comb ho, norm_ip_swap a₁ w, norm_ip_swap a₂ w]
    ring
  · rw [filter_output, power_comb hoT, norm_ip_swap a₁ w, norm_ip_swap a₂ w]
    ring

/-- **The output's ratio is a weighted mean**: for `y ≠ 0`,
`ρ_T(y) = (ρ₁·u₁ + ρ₂·u₂)/(u₁ + u₂)` with `u_k = P_k·|⟨a_k, w⟩|²`. -/
theorem output_ratio (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) {a₁ a₂ : Fin 2 → ℂ} {s₁ s₂ : I → ℂ}
    (hs₁ : s₁ ≠ 0) (hs₂ : s₂ ≠ 0) (ho : ∑ i, s₁ i * conj (s₂ i) = 0)
    (hoT : ∑ j, T s₁ j * conj (T s₂ j) = 0) (w : Fin 2 → ℂ) :
    ratio T (output w (channels a₁ a₂ s₁ s₂)) =
      (ratio T s₁ * (power s₁ * ‖ip a₁ w‖ ^ 2) + ratio T s₂ * (power s₂ * ‖ip a₂ w‖ ^ 2)) /
        (power s₁ * ‖ip a₁ w‖ ^ 2 + power s₂ * ‖ip a₂ w‖ ^ 2) := by
  obtain ⟨h1, h2⟩ := output_powers T ho hoT w
  have p1 := (power_pos hs₁).ne'
  have p2 := (power_pos hs₂).ne'
  rw [ratio, h1, h2, ratio, ratio]
  congr 1
  field_simp

/-- **The slowest output is one source**: if `ρ₁ < ρ₂`, every output `y ≠ 0` has `ρ_T(y) ≥ ρ₁`,
with equality exactly when `⟨a₂, w⟩ = 0`, and then `y = ⟨w, a₁⟩·s₁`. -/
theorem slowest_output (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) {a₁ a₂ : Fin 2 → ℂ} {s₁ s₂ : I → ℂ}
    (hs₁ : s₁ ≠ 0) (hs₂ : s₂ ≠ 0) (ho : ∑ i, s₁ i * conj (s₂ i) = 0)
    (hoT : ∑ j, T s₁ j * conj (T s₂ j) = 0) (hlt : ratio T s₁ < ratio T s₂) {w : Fin 2 → ℂ}
    (hy : output w (channels a₁ a₂ s₁ s₂) ≠ 0) :
    ratio T s₁ ≤ ratio T (output w (channels a₁ a₂ s₁ s₂)) ∧
      (ratio T (output w (channels a₁ a₂ s₁ s₂)) = ratio T s₁ ↔ ip a₂ w = 0) ∧
      (ip a₂ w = 0 → output w (channels a₁ a₂ s₁ s₂) = ip w a₁ • s₁) := by
  have hP := power_pos hy
  rw [(output_powers T ho hoT w).1] at hP
  have hu₁ : 0 ≤ power s₁ * ‖ip a₁ w‖ ^ 2 := mul_nonneg (power_nonneg _) (sq_nonneg _)
  have hu₂ : 0 ≤ power s₂ * ‖ip a₂ w‖ ^ 2 := mul_nonneg (power_nonneg _) (sq_nonneg _)
  have hR := output_ratio T (a₁ := a₁) (a₂ := a₂) hs₁ hs₂ ho hoT w
  have hdiff : ratio T (output w (channels a₁ a₂ s₁ s₂)) - ratio T s₁ =
      (ratio T s₂ - ratio T s₁) * (power s₂ * ‖ip a₂ w‖ ^ 2) /
        (power s₁ * ‖ip a₁ w‖ ^ 2 + power s₂ * ‖ip a₂ w‖ ^ 2) := by
    rw [hR]
    field_simp
    ring
  refine ⟨?_, ⟨fun h => ?_, fun h => ?_⟩, fun h => ?_⟩
  · have : 0 ≤ ratio T (output w (channels a₁ a₂ s₁ s₂)) - ratio T s₁ := by
      rw [hdiff]
      exact div_nonneg (mul_nonneg (by linarith) hu₂) hP.le
    linarith
  · rw [h, sub_self, eq_comm, div_eq_zero_iff] at hdiff
    rcases hdiff with h0 | h0
    · rcases mul_eq_zero.1 h0 with h1 | h1
      · exact absurd h1 (by linarith)
      · rcases mul_eq_zero.1 h1 with h2 | h2
        · exact absurd h2 (power_pos hs₂).ne'
        · exact norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h2)
    · exact absurd h0 hP.ne'
  · have hu : power s₂ * ‖ip a₂ w‖ ^ 2 = 0 := by rw [h, norm_zero]; ring
    rw [hu, mul_zero, zero_div, sub_eq_zero] at hdiff
    exact hdiff
  · rw [output_channels, ip_swap a₂ w, h, map_zero, zero_smul, add_zero]

/-- **…and the fastest output is the other source**: `ρ_T(y) ≤ ρ₂`, with equality exactly when
`⟨a₁, w⟩ = 0`, and then `y = ⟨w, a₂⟩·s₂`. -/
theorem fastest_output (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) {a₁ a₂ : Fin 2 → ℂ} {s₁ s₂ : I → ℂ}
    (hs₁ : s₁ ≠ 0) (hs₂ : s₂ ≠ 0) (ho : ∑ i, s₁ i * conj (s₂ i) = 0)
    (hoT : ∑ j, T s₁ j * conj (T s₂ j) = 0) (hlt : ratio T s₁ < ratio T s₂) {w : Fin 2 → ℂ}
    (hy : output w (channels a₁ a₂ s₁ s₂) ≠ 0) :
    ratio T (output w (channels a₁ a₂ s₁ s₂)) ≤ ratio T s₂ ∧
      (ratio T (output w (channels a₁ a₂ s₁ s₂)) = ratio T s₂ ↔ ip a₁ w = 0) ∧
      (ip a₁ w = 0 → output w (channels a₁ a₂ s₁ s₂) = ip w a₂ • s₂) := by
  have hP := power_pos hy
  rw [(output_powers T ho hoT w).1] at hP
  have hu₁ : 0 ≤ power s₁ * ‖ip a₁ w‖ ^ 2 := mul_nonneg (power_nonneg _) (sq_nonneg _)
  have hu₂ : 0 ≤ power s₂ * ‖ip a₂ w‖ ^ 2 := mul_nonneg (power_nonneg _) (sq_nonneg _)
  have hR := output_ratio T (a₁ := a₁) (a₂ := a₂) hs₁ hs₂ ho hoT w
  have hdiff : ratio T s₂ - ratio T (output w (channels a₁ a₂ s₁ s₂)) =
      (ratio T s₂ - ratio T s₁) * (power s₁ * ‖ip a₁ w‖ ^ 2) /
        (power s₁ * ‖ip a₁ w‖ ^ 2 + power s₂ * ‖ip a₂ w‖ ^ 2) := by
    rw [hR]
    field_simp
    ring
  refine ⟨?_, ⟨fun h => ?_, fun h => ?_⟩, fun h => ?_⟩
  · have : 0 ≤ ratio T s₂ - ratio T (output w (channels a₁ a₂ s₁ s₂)) := by
      rw [hdiff]
      exact div_nonneg (mul_nonneg (by linarith) hu₁) hP.le
    linarith
  · rw [h, sub_self, eq_comm, div_eq_zero_iff] at hdiff
    rcases hdiff with h0 | h0
    · rcases mul_eq_zero.1 h0 with h1 | h1
      · exact absurd h1 (by linarith)
      · rcases mul_eq_zero.1 h1 with h2 | h2
        · exact absurd h2 (power_pos hs₁).ne'
        · exact norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h2)
    · exact absurd h0 hP.ne'
  · have hu : power s₁ * ‖ip a₁ w‖ ^ 2 = 0 := by rw [h, norm_zero]; ring
    rw [hu, mul_zero, zero_div, sub_eq_zero] at hdiff
    exact hdiff.symm
  · rw [output_channels, ip_swap a₁ w, h, map_zero, zero_smul, zero_add]

end Window

/-! ### Filters on `ZMod n` -/

section Lags

variable {n : ℕ} [NeZero n]

/-- Sources orthogonal at every lag: `Σ_i s₁(i + j)·conj s₂(i) = 0` for every `j`. -/
def OrthAllLags (s₁ s₂ : ZMod n → ℂ) : Prop := ∀ j : ZMod n, ∑ i, s₁ (i + j) * conj (s₂ i) = 0

/-- The filter `Σ_j c_j·shift j`; every finite sum of shifts is one of these. -/
noncomputable def filter (c : ZMod n → ℂ) : (ZMod n → ℂ) →ₗ[ℂ] (ZMod n → ℂ) := ∑ j, c j • shift j

theorem filter_apply (c s : ZMod n → ℂ) (i : ZMod n) : filter c s i = ∑ j, c j * s (i + j) := by
  simp [filter, LinearMap.sum_apply, Finset.sum_apply, shift_apply]

/-- **Filters keep orthogonality at every lag.** -/
theorem filter_orth (c : ZMod n → ℂ) {s₁ s₂ : ZMod n → ℂ} (h : OrthAllLags s₁ s₂) :
    OrthAllLags (filter c s₁) (filter c s₂) := by
  intro l
  have hin : ∀ j j' : ZMod n, ∑ i, s₁ (i + l + j) * conj (s₂ (i + j')) = 0 := fun j j' => by
    rw [← h (l + j - j')]
    calc ∑ i, s₁ (i + l + j) * conj (s₂ (i + j'))
        = ∑ i, (fun k => s₁ (k + (l + j - j')) * conj (s₂ k)) ((Equiv.addRight j') i) := by
          refine Finset.sum_congr rfl fun i _ => ?_
          simp only [Equiv.coe_addRight]
          rw [show i + j' + (l + j - j') = i + l + j by ring]
      _ = ∑ k, s₁ (k + (l + j - j')) * conj (s₂ k) :=
          Equiv.sum_comp (Equiv.addRight j') fun k => s₁ (k + (l + j - j')) * conj (s₂ k)
  simp only [filter_apply]
  have expand : ∀ i, (∑ j, c j * s₁ (i + l + j)) * conj (∑ j, c j * s₂ (i + j)) =
      ∑ j, ∑ j', c j * conj (c j') * (s₁ (i + l + j) * conj (s₂ (i + j'))) := fun i => by
    rw [map_sum, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun j' _ => ?_
    rw [map_mul]
    ring
  rw [Finset.sum_congr rfl fun i _ => expand i, Finset.sum_comm]
  refine Finset.sum_eq_zero fun j _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_eq_zero fun j' _ => ?_
  rw [← Finset.mul_sum, hin j j', mul_zero]

/-- **So both orthogonality hypotheses of the extraction hold for every filter at once.** -/
theorem filter_orth_both (c : ZMod n → ℂ) {s₁ s₂ : ZMod n → ℂ} (h : OrthAllLags s₁ s₂) :
    ∑ i, s₁ i * conj (s₂ i) = 0 ∧ ∑ i, filter c s₁ i * conj (filter c s₂ i) = 0 := by
  have h0 := h 0
  have h1 := filter_orth c h 0
  simp only [add_zero] at h0 h1
  exact ⟨h0, h1⟩

/-- The difference `shift 1 − 1`, `(T s)(i) = s(i + 1) − s(i)`. -/
noncomputable def diff : (ZMod n → ℂ) →ₗ[ℂ] (ZMod n → ℂ) := shift 1 - LinearMap.id

omit [NeZero n] in
theorem diff_apply (s : ZMod n → ℂ) (i : ZMod n) : diff s i = s (i + 1) - s i := rfl

/-- **The difference is a filter.** -/
theorem diff_eq_filter : (diff : (ZMod n → ℂ) →ₗ[ℂ] (ZMod n → ℂ)) =
    filter (Pi.single 1 1 - Pi.single 0 1) := by
  refine LinearMap.ext fun s => funext fun i => ?_
  rw [diff_apply, filter_apply]
  simp [sub_mul, Finset.sum_sub_distrib, Pi.single_apply]

/-- **Slowness proper**: for `s ≠ 0`, `0 ≤ ρ_T(s) ≤ 4` for `T = shift 1 − 1`. -/
theorem ratio_diff_le {s : ZMod n → ℂ} (hs : s ≠ 0) : 0 ≤ ratio diff s ∧ ratio diff s ≤ 4 := by
  have hp := power_pos hs
  refine ⟨div_nonneg (power_nonneg _) hp.le, ?_⟩
  rw [ratio, div_le_iff₀ hp]
  have hshift : ∑ i, ‖s (i + 1)‖ ^ 2 = power s :=
    Equiv.sum_comp (Equiv.addRight (1 : ZMod n)) fun k => ‖s k‖ ^ 2
  have hle : ∀ i, ‖s (i + 1) - s i‖ ^ 2 ≤ 2 * ‖s (i + 1)‖ ^ 2 + 2 * ‖s i‖ ^ 2 := fun i => by
    have h := norm_sub_le (s (i + 1)) (s i)
    have h0 := norm_nonneg (s (i + 1) - s i)
    nlinarith [mul_self_le_mul_self h0 h, sq_nonneg (‖s (i + 1)‖ - ‖s i‖)]
  calc power (diff s) = ∑ i, ‖s (i + 1) - s i‖ ^ 2 := rfl
    _ ≤ ∑ i, (2 * ‖s (i + 1)‖ ^ 2 + 2 * ‖s i‖ ^ 2) := Finset.sum_le_sum fun i _ => hle i
    _ = 4 * power s := by
        rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hshift, power]
        ring

/-- **…and `ρ_T(s) = 0` exactly when `s` is constant.** -/
theorem ratio_diff_eq_zero_iff {s : ZMod n → ℂ} (hs : s ≠ 0) :
    ratio diff s = 0 ↔ ∃ c : ℂ, ∀ i, s i = c := by
  have hp := power_pos hs
  rw [ratio, div_eq_zero_iff, or_iff_left hp.ne']
  constructor
  · intro h
    have hstep : ∀ i, s (i + 1) = s i := fun i => by
      have h' := (Finset.sum_eq_zero_iff_of_nonneg fun _ _ => sq_nonneg _).1 h i
        (Finset.mem_univ _)
      rw [diff_apply] at h'
      exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h'))
    have hnat : ∀ k : ℕ, s (k : ZMod n) = s 0 := fun k => by
      induction k with
      | zero => rw [Nat.cast_zero]
      | succ k ih => rw [Nat.cast_succ, hstep, ih]
    exact ⟨s 0, fun i => by rw [← ZMod.natCast_zmod_val i, hnat]⟩
  · rintro ⟨c, hc⟩
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [diff_apply, hc, hc, sub_self, norm_zero]
    ring

end Lags

/-! ### Instance -/

/-- The source `(1, 1, 1, 1)` on `ZMod 4`. -/
def src₁ : ZMod 4 → ℂ := fun _ => 1

/-- The source `(1, −1, 1, −1)` on `ZMod 4`. -/
def src₂ : ZMod 4 → ℂ := ![1, -1, 1, -1]

theorem src₂_succ (i : ZMod 4) : src₂ (i + 1) = -src₂ i := by
  fin_cases i
  · rfl
  · exact (neg_neg (1 : ℂ)).symm
  · rfl
  · exact (neg_neg (1 : ℂ)).symm

theorem sum_zmod4 {M : Type*} [AddCommMonoid M] (f : ZMod 4 → M) :
    ∑ i, f i = f 0 + f 1 + f 2 + f 3 :=
  Fin.sum_univ_four f

theorem sum_src₂ : ∑ i, src₂ i = 0 := by
  rw [sum_zmod4]
  exact (by norm_num : (1 : ℂ) + -1 + 1 + -1 = 0)

theorem power_src₂ : power src₂ = 4 := by
  rw [power, sum_zmod4, show src₂ 0 = 1 from rfl, show src₂ 1 = -1 from rfl,
    show src₂ 2 = 1 from rfl, show src₂ 3 = -1 from rfl]
  norm_num

/-- **Instance**: on `ZMod 4` the sources `(1, 1, 1, 1)` and `(1, −1, 1, −1)` are orthogonal at
every lag, so their images under `T = shift 1 − 1` are orthogonal too; `ρ₁ = 0` and `ρ₂ = 4`;
with `a₁ = (1, 0)`, `a₂ = (1, 1)`, `D(a₁, a₂) ≠ 0`, and `w = (1, −1)` has `⟨a₂, w⟩ = 0` and output
`s₁`. -/
theorem slowness_instance :
    OrthAllLags src₁ src₂ ∧ src₁ ≠ 0 ∧ src₂ ≠ 0 ∧ ∑ i, diff src₁ i * conj (diff src₂ i) = 0 ∧
      ratio diff src₁ = 0 ∧ ratio diff src₂ = 4 ∧
      D ![1, 0] ![1, 1] ≠ 0 ∧ ip ![1, 1] ![1, -1] = 0 ∧
      output ![1, -1] (channels ![1, 0] ![1, 1] src₁ src₂) = src₁ := by
  have h1 : src₁ ≠ 0 := fun h => by simpa [src₁] using congrFun h 0
  have h2 : src₂ ≠ 0 := fun h => by
    have := congrFun h 0
    simp only [Pi.zero_apply] at this
    exact one_ne_zero (show (1 : ℂ) = 0 from this)
  have ho : OrthAllLags src₁ src₂ := fun j => by
    simp only [src₁, one_mul]
    rw [← map_sum, sum_src₂, map_zero]
  refine ⟨ho, h1, h2, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [diff_eq_filter]
    exact (filter_orth_both _ ho).2
  · rw [(ratio_diff_eq_zero_iff h1)]
    exact ⟨1, fun _ => rfl⟩
  · have hd : power (diff src₂) = 4 * power src₂ := by
      rw [power, power, Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [diff_apply, src₂_succ, show -src₂ i - src₂ i = (-2 : ℂ) * src₂ i by ring, norm_mul,
        mul_pow]
      norm_num
    rw [ratio, hd, power_src₂]
    norm_num
  · simp [D]
  · simp [ip]
  · funext i
    simp [output, channels, src₁, Fin.sum_univ_two]

/-! ### Attempt: `M` microphones -/

section Many

variable {ι I J : Type*} [Fintype ι] [DecidableEq ι] [Fintype I] [Fintype J]

/-- The covariance `C_jk = Σ_i x_j(i)·conj x_k(i)` of `M` channels. -/
def covM (x : ι → I → ℂ) : Matrix ι ι ℂ := Matrix.of fun j k => ∑ i, x j i * conj (x k i)

/-- The channels `x_r = Σ_k B(r, k)·s_k`. -/
def mixChannels (B : Matrix ι ι ℂ) (s : ι → I → ℂ) : ι → I → ℂ := fun r i => ∑ k, B r k * s k i

omit [DecidableEq ι] [Fintype I] [Fintype J] in
theorem filter_mixChannels (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) (B : Matrix ι ι ℂ) (s : ι → I → ℂ) :
    (fun r => T (mixChannels B s r)) = mixChannels B fun k => T (s k) := by
  funext r
  have e : mixChannels B s r = ∑ k, B r k • s k := by
    funext i
    simp [mixChannels, Finset.sum_apply]
  rw [e, map_sum]
  funext j
  simp [mixChannels, Finset.sum_apply]

/-- **The covariance of `M` mixed sources**: for pairwise orthogonal sources,
`C = B·diag(P)·Bᴴ = mixCov B P`. -/
theorem covM_mix (B : Matrix ι ι ℂ) {s : ι → I → ℂ}
    (h : ∀ k l, k ≠ l → ∑ i, s k i * conj (s l i) = 0) :
    covM (mixChannels B s) = mixCov B fun k => (power (s k) : ℂ) := by
  ext r r'
  rw [mixCov_apply]
  simp only [covM, mixChannels, of_apply, power]
  have e : ∀ i, (∑ k, B r k * s k i) * conj (∑ l, B r' l * s l i) =
      ∑ k, ∑ l, B r k * conj (B r' l) * (s k i * conj (s l i)) := fun i => by
    rw [map_sum, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => ?_
    rw [map_mul]
    ring
  rw [Finset.sum_congr rfl fun i _ => e i, Finset.sum_comm]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Finset.sum_comm, Finset.sum_eq_single k (fun l _ hl => ?_) (by simp)]
  · rw [← Finset.mul_sum, sum_mul_conj]
    ring
  · rw [← Finset.mul_sum, h k l (Ne.symm hl), mul_zero]

/-- **Attempt, `M` microphones**: for pairwise orthogonal sources with pairwise orthogonal
`T s_k`, `C = mixCov B P`, `C′ = mixCov B Pᵀ`, and `C′·w = ρ_k·C·w` whenever `s_k ≠ 0` and
`⟨b_j, w⟩ = 0` for every column `b_j` with `j ≠ k`. -/
theorem many_extract (T : (I → ℂ) →ₗ[ℂ] (J → ℂ)) (B : Matrix ι ι ℂ) {s : ι → I → ℂ}
    (ho : ∀ k l, k ≠ l → ∑ i, s k i * conj (s l i) = 0)
    (hoT : ∀ k l, k ≠ l → ∑ j, T (s k) j * conj (T (s l) j) = 0) {k : ι} (hk : s k ≠ 0)
    {w : ι → ℂ} (hw : ∀ j, j ≠ k → ∑ i, conj (B i j) * w i = 0) :
    covM (mixChannels B s) = mixCov B (fun k => (power (s k) : ℂ)) ∧
      covM (fun r => T (mixChannels B s r)) = mixCov B (fun k => (power (T (s k)) : ℂ)) ∧
      covM (fun r => T (mixChannels B s r)) *ᵥ w =
        (ratio T (s k) : ℂ) • (covM (mixChannels B s) *ᵥ w) := by
  have hC := covM_mix B ho
  have hC' : covM (fun r => T (mixChannels B s r)) =
      mixCov B (fun k => (power (T (s k)) : ℂ)) := by
    rw [filter_mixChannels]
    exact covM_mix B hoT
  refine ⟨hC, hC', ?_⟩
  have hk' : (power (s k) : ℂ) ≠ 0 := by exact_mod_cast (power_pos hk).ne'
  rw [hC, hC', mixCov_eigen B (P := fun k => (power (s k) : ℂ))
    (P' := fun k => (power (T (s k)) : ℂ)) hk' hw, ratio, Complex.ofReal_div]

end Many

#print axioms power_nonneg
#print axioms power_pos
#print axioms channels_eq
#print axioms filter_channels
#print axioms cov_channels
#print axioms cov_filter
#print axioms extract_filtered
#print axioms extract_filtered_two
#print axioms eigen_filtered
#print axioms trace_det_filtered
#print axioms output_channels
#print axioms filter_output
#print axioms power_comb
#print axioms norm_ip_swap
#print axioms output_powers
#print axioms output_ratio
#print axioms slowest_output
#print axioms fastest_output
#print axioms filter_apply
#print axioms filter_orth
#print axioms filter_orth_both
#print axioms diff_apply
#print axioms diff_eq_filter
#print axioms ratio_diff_le
#print axioms ratio_diff_eq_zero_iff
#print axioms src₂_succ
#print axioms sum_zmod4
#print axioms sum_src₂
#print axioms power_src₂
#print axioms slowness_instance
#print axioms filter_mixChannels
#print axioms covM_mix
#print axioms many_extract

end TimeFrequency.SlownessExtraction
