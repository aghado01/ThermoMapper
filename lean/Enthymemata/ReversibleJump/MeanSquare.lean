import Enthymemata.ReversibleJump.ProductScan

/-!
# Draw averages converge in mean square at rate 1/n (S102)

Statement S102 of `issues/lean/scan-convergence-and-landscape-statements-brief.md`, after Meyn and
Tweedie, Theorems 17.0.1 and 17.1.7, and Aldous and Fill, Theorem 2.1. The readout estimates a
posterior probability by the share of draws in an event; this is the statement that the share
converges to it, in mean square, from any admitted start.

* `MixingBound`: S99a's conclusion, the hypothesis here. `P` stochastic, `μ` a probability
  vector, `A` a set `P` does not leave, and `Σ_y |Pᵏ(x, y) − μ(y)| ≤ 2·ρ^⌊k/r⌋` on `A`, with
  `r ≥ 1` and `0 ≤ ρ < 1`. `mean μ g = μ(g)`, `centered μ g = g − μ(g)`.
* `one_time` (S102a), `moment2`, `moment2_le` (S102b), `mseMatrix`, `mse_le` (S102c).
* `autocov`, `autocov_le`, `autocov_summable`, `asymptotic_variance_le` (S102e).
* `ReachHyp.mixingBound`, `ReachHyp.mse_le`, `ReachHyp.share_mse_le`, `scan_mixingBound`,
  `scan_mse_le` (S102f): the chain of S99b and the scan of S99c.
* `iid_witness`: the two-state chain that redraws uniformly, with mean-square error `1/(4n)`
  against the bound `8/n`.
-/

open Finset

namespace ReversibleJump

/-! ### Geometric sums at rate `⌊k/r⌋` -/

section Geometric

variable {r : ℕ} {ρ : ℝ}

theorem geom_le (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1) (m : ℕ) : ∑ q ∈ range m, ρ ^ q ≤ 1 / (1 - ρ) := by
  have h := geom_sum_mul ρ m
  rw [le_div_iff₀ (by linarith)]
  nlinarith [pow_nonneg hρ0 m]

theorem sum_range_mul_pow_div (hr : 1 ≤ r) (ρ : ℝ) :
    ∀ m, ∑ d ∈ range (r * m), ρ ^ (d / r) = r * ∑ q ∈ range m, ρ ^ q
  | 0 => by simp
  | m + 1 => by
    rw [mul_add, mul_one, sum_range_add, sum_range_mul_pow_div hr ρ m, sum_range_succ]
    have : ∀ j ∈ range r, ρ ^ ((r * m + j) / r) = ρ ^ m := fun j hj => by
      rw [Nat.mul_add_div (by omega), Nat.div_eq_of_lt (mem_range.1 hj), add_zero]
    rw [sum_congr rfl this, sum_const, card_range, nsmul_eq_mul]
    ring

/-- `Σ_{d<m} ρ^⌊d/r⌋ ≤ r/(1 − ρ)`. -/
theorem sum_pow_div_le (hr : 1 ≤ r) (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1) (m : ℕ) :
    ∑ d ∈ range m, ρ ^ (d / r) ≤ r / (1 - ρ) := by
  have hsub : range m ⊆ range (r * m) := fun d hd => mem_range.2
    ((mem_range.1 hd).trans_le (Nat.le_mul_of_pos_left m (show 0 < r by omega)))
  calc ∑ d ∈ range m, ρ ^ (d / r) ≤ ∑ d ∈ range (r * m), ρ ^ (d / r) :=
        sum_le_sum_of_subset_of_nonneg hsub fun _ _ _ => pow_nonneg hρ0 _
    _ = r * ∑ q ∈ range m, ρ ^ q := sum_range_mul_pow_div hr ρ m
    _ ≤ r * (1 / (1 - ρ)) := mul_le_mul_of_nonneg_left (geom_le hρ0 hρ1 m) (Nat.cast_nonneg r)
    _ = r / (1 - ρ) := by ring

/-- Summed over the second time, the decay in the gap is at most `2r/(1 − ρ)`. -/
theorem sum_dist_le (hr : 1 ≤ r) (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1) (s n : ℕ) :
    ∑ t ∈ range n, ρ ^ ((max s t - min s t) / r) ≤ 2 * (r / (1 - ρ)) := by
  set f : ℕ → ℝ := fun d => ρ ^ (d / r) with hf
  have hf0 : ∀ d, 0 ≤ f d := fun d => pow_nonneg hρ0 _
  have h1 : ∑ t ∈ (range n).filter (· ≤ s), ρ ^ ((max s t - min s t) / r) ≤ r / (1 - ρ) := by
    calc ∑ t ∈ (range n).filter (· ≤ s), ρ ^ ((max s t - min s t) / r)
        = ∑ t ∈ (range n).filter (· ≤ s), f (s + 1 - 1 - t) := sum_congr rfl fun t ht => by
          have := (mem_filter.1 ht).2
          simp only [hf, max_eq_left this, min_eq_right this, Nat.add_sub_cancel]
      _ ≤ ∑ t ∈ range (s + 1), f (s + 1 - 1 - t) :=
          sum_le_sum_of_subset_of_nonneg (fun t ht => mem_range.2 (by
            have := (mem_filter.1 ht).2; omega)) fun _ _ _ => hf0 _
      _ = ∑ d ∈ range (s + 1), f d := sum_range_reflect f (s + 1)
      _ ≤ r / (1 - ρ) := sum_pow_div_le hr hρ0 hρ1 _
  have h2 : ∑ t ∈ (range n).filter (fun t => ¬ t ≤ s), ρ ^ ((max s t - min s t) / r) ≤
      r / (1 - ρ) := by
    calc ∑ t ∈ (range n).filter (fun t => ¬ t ≤ s), ρ ^ ((max s t - min s t) / r)
        = ∑ t ∈ (range n).filter (fun t => ¬ t ≤ s), f (t - s) := sum_congr rfl fun t ht => by
          have := (mem_filter.1 ht).2
          simp only [hf, max_eq_right (by omega : s ≤ t), min_eq_left (by omega : s ≤ t)]
      _ ≤ ∑ t ∈ Ico (s + 1) (s + 1 + n), f (t - s) :=
          sum_le_sum_of_subset_of_nonneg (fun t ht => by
            obtain ⟨h1, h2⟩ := mem_filter.1 ht
            exact mem_Ico.2 ⟨by omega, by have := mem_range.1 h1; omega⟩) fun _ _ _ => hf0 _
      _ = ∑ e ∈ range n, f (e + 1) := by
          rw [sum_Ico_eq_sum_range, show s + 1 + n - (s + 1) = n by omega]
          exact sum_congr rfl fun e _ => by congr 1; omega
      _ ≤ ∑ d ∈ range (n + 1), f d := by rw [sum_range_succ']; linarith [hf0 0]
      _ ≤ r / (1 - ρ) := sum_pow_div_le hr hρ0 hρ1 _
  calc ∑ t ∈ range n, ρ ^ ((max s t - min s t) / r)
      = ∑ t ∈ (range n).filter (· ≤ s), ρ ^ ((max s t - min s t) / r) +
          ∑ t ∈ (range n).filter (fun t => ¬ t ≤ s), ρ ^ ((max s t - min s t) / r) :=
        (sum_filter_add_sum_filter_not _ _ _).symm
    _ ≤ r / (1 - ρ) + r / (1 - ρ) := add_le_add h1 h2
    _ = 2 * (r / (1 - ρ)) := by ring

theorem summable_pow_div (hr : 1 ≤ r) (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1) :
    Summable fun k : ℕ => ρ ^ (k / r) :=
  summable_of_sum_range_le (fun _ => pow_nonneg hρ0 _) fun m => sum_pow_div_le hr hρ0 hρ1 m

theorem tsum_pow_div_le (hr : 1 ≤ r) (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1) :
    ∑' k : ℕ, ρ ^ (k / r) ≤ r / (1 - ρ) :=
  Real.tsum_le_of_sum_range_le (fun _ => pow_nonneg hρ0 _) fun m => sum_pow_div_le hr hρ0 hρ1 m

end Geometric

/-! ### The setting -/

section Bound

variable {X : Type*} [Fintype X] [DecidableEq X]

/-- **S102's setting: S99a's conclusion as the hypothesis.** `P` is a stochastic matrix, `μ` a
probability vector, `A` a set `P` does not leave, and from every `x ∈ A` the law after `k` steps is
within `2·ρ^⌊k/r⌋` of `μ` in total variation, with `r ≥ 1` and `0 ≤ ρ < 1`. -/
structure MixingBound (P : Matrix X X ℝ) (μ : X → ℝ) (A : Set X) (r : ℕ) (ρ : ℝ) : Prop where
  nonneg : ∀ x y, 0 ≤ P x y
  row_sum : ∀ x, ∑ y, P x y = 1
  mu_nonneg : ∀ y, 0 ≤ μ y
  mu_sum : ∑ y, μ y = 1
  closed : ∀ x ∈ A, ∀ y, P x y ≠ 0 → y ∈ A
  r_pos : 1 ≤ r
  rho_nonneg : 0 ≤ ρ
  rho_lt : ρ < 1
  bound : ∀ x ∈ A, ∀ k, ∑ y, |(P ^ k) x y - μ y| ≤ 2 * ρ ^ (k / r)

/-- `μ(g)`. -/
def mean (μ g : X → ℝ) : ℝ := ∑ y, μ y * g y

/-- `ḡ = g − μ(g)`. -/
def centered (μ g : X → ℝ) (y : X) : ℝ := g y - mean μ g

/-- **The two-time moment from `x`:** `M(s, t) = Σ_y Pˢ(x, y)·ḡ(y)·Σ_z Pᵗ⁻ˢ(y, z)·ḡ(z)`. -/
noncomputable def moment2 (P : Matrix X X ℝ) (μ g : X → ℝ) (x : X) (s t : ℕ) : ℝ :=
  ∑ y, (P ^ s) x y * centered μ g y * ∑ z, (P ^ (t - s)) y z * centered μ g z

/-- **The mean-square error of the average of the first `n` states from `x`**, in matrix form:
`(1/n²)·Σ_{s,t<n} M(min(s, t), max(s, t))`. -/
noncomputable def mseMatrix (P : Matrix X X ℝ) (μ g : X → ℝ) (x : X) (n : ℕ) : ℝ :=
  (∑ s ∈ range n, ∑ t ∈ range n, moment2 P μ g x (min s t) (max s t)) / n ^ 2

/-- **The stationary autocovariance at lag `k`:** `γ_k = Σ_x μ(x)·ḡ(x)·Σ_z Pᵏ(x, z)·ḡ(z)`. -/
noncomputable def autocov (P : Matrix X X ℝ) (μ g : X → ℝ) (k : ℕ) : ℝ :=
  ∑ x, μ x * centered μ g x * ∑ z, (P ^ k) x z * centered μ g z

variable {P : Matrix X X ℝ} {μ : X → ℝ} {A : Set X} {r : ℕ} {ρ : ℝ} {g : X → ℝ} {G : ℝ}

omit [DecidableEq X] in
theorem abs_mean_le (hμ0 : ∀ y, 0 ≤ μ y) (hμ1 : ∑ y, μ y = 1) (hg : ∀ y, |g y| ≤ G) :
    |mean μ g| ≤ G := by
  unfold mean
  calc |∑ y, μ y * g y| ≤ ∑ y, μ y * G := (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun y _ => by
        rw [abs_mul, abs_of_nonneg (hμ0 y)]
        exact mul_le_mul_of_nonneg_left (hg y) (hμ0 y))
    _ = G := by rw [← sum_mul, hμ1, one_mul]

omit [DecidableEq X] in
theorem abs_centered_le (hμ0 : ∀ y, 0 ≤ μ y) (hμ1 : ∑ y, μ y = 1) (hg : ∀ y, |g y| ≤ G)
    (y : X) : |centered μ g y| ≤ 2 * G := by
  unfold centered
  have := abs_mean_le hμ0 hμ1 hg
  calc |g y - mean μ g| ≤ |g y| + |mean μ g| := abs_sub _ _
    _ ≤ 2 * G := by linarith [hg y]

/-- **S102a, one time.** `|Σ_y Pᵏ(x, y)·g(y) − μ(g)| ≤ 2·G·ρ^⌊k/r⌋` for `x ∈ A`. -/
theorem one_time (hb : MixingBound P μ A r ρ) (hg : ∀ y, |g y| ≤ G) {x : X} (hx : x ∈ A)
    (k : ℕ) : |∑ y, (P ^ k) x y * g y - mean μ g| ≤ 2 * G * ρ ^ (k / r) := by
  have hG : 0 ≤ G := (abs_nonneg _).trans (hg x)
  have e : ∑ y, (P ^ k) x y * g y - mean μ g = ∑ y, ((P ^ k) x y - μ y) * g y := by
    unfold mean
    rw [← sum_sub_distrib]
    exact sum_congr rfl fun y _ => by ring
  rw [e]
  calc |∑ y, ((P ^ k) x y - μ y) * g y| ≤ ∑ y, |(P ^ k) x y - μ y| * G :=
        (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun y _ => by
          rw [abs_mul]
          exact mul_le_mul_of_nonneg_left (hg y) (abs_nonneg _))
    _ = G * ∑ y, |(P ^ k) x y - μ y| := by
        rw [mul_sum]
        exact sum_congr rfl fun y _ => by ring
    _ ≤ G * (2 * ρ ^ (k / r)) := mul_le_mul_of_nonneg_left (hb.bound x hx k) hG
    _ = 2 * G * ρ ^ (k / r) := by ring

/-- The centered form of (a): the rows of `Pᵏ` sum to one. -/
theorem centered_time (hb : MixingBound P μ A r ρ) (hg : ∀ y, |g y| ≤ G) {y : X} (hy : y ∈ A)
    (k : ℕ) : |∑ z, (P ^ k) y z * centered μ g z| ≤ 2 * G * ρ ^ (k / r) := by
  have e : ∑ z, (P ^ k) y z * centered μ g z = ∑ z, (P ^ k) y z * g z - mean μ g := by
    unfold centered
    simp_rw [mul_sub]
    rw [sum_sub_distrib, ← sum_mul, matPow_row_sum hb.row_sum k y, one_mul]
  rw [e]
  exact one_time hb hg hy k

/-- **S102b, two times.** `|M(s, t)| ≤ 4·G²·ρ^⌊(t − s)/r⌋` for `x ∈ A`. -/
theorem moment2_le (hb : MixingBound P μ A r ρ) (hg : ∀ y, |g y| ≤ G) {x : X} (hx : x ∈ A)
    (s t : ℕ) : |moment2 P μ g x s t| ≤ 4 * G ^ 2 * ρ ^ ((t - s) / r) := by
  have hG : 0 ≤ G := (abs_nonneg _).trans (hg x)
  unfold moment2
  calc |∑ y, (P ^ s) x y * centered μ g y * ∑ z, (P ^ (t - s)) y z * centered μ g z|
      ≤ ∑ y, (P ^ s) x y * (4 * G ^ 2 * ρ ^ ((t - s) / r)) :=
        (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun y _ => ?_)
    _ = 4 * G ^ 2 * ρ ^ ((t - s) / r) := by
        rw [← sum_mul, matPow_row_sum hb.row_sum s x, one_mul]
  have hp := matPow_nonneg hb.nonneg s x y
  by_cases hy : (P ^ s) x y = 0
  · rw [hy]
    simp
  · have hyA := matPow_closed hb.nonneg hb.closed s x hx y hy
    rw [abs_mul, abs_mul, abs_of_nonneg hp]
    have h1 := abs_centered_le hb.mu_nonneg hb.mu_sum hg y
    have h2 := centered_time hb hg hyA (t - s)
    calc (P ^ s) x y * |centered μ g y| * |∑ z, (P ^ (t - s)) y z * centered μ g z|
        ≤ (P ^ s) x y * (2 * G) * (2 * G * ρ ^ ((t - s) / r)) :=
          mul_le_mul (mul_le_mul_of_nonneg_left h1 hp) h2 (abs_nonneg _)
            (mul_nonneg hp (by linarith))
      _ = (P ^ s) x y * (4 * G ^ 2 * ρ ^ ((t - s) / r)) := by ring

/-- **S102c, the average.** The mean-square error of the average of the first `n` states from
`x ∈ A` is at most `8·G²·r/((1 − ρ)·n)`. -/
theorem mse_le (hb : MixingBound P μ A r ρ) (hg : ∀ y, |g y| ≤ G) {x : X} (hx : x ∈ A)
    (n : ℕ) : |mseMatrix P μ g x n| ≤ 8 * G ^ 2 * r / ((1 - ρ) * n) := by
  have hρ1 : 0 < 1 - ρ := by linarith [hb.rho_lt]
  unfold mseMatrix
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp
  have hn' : (0 : ℝ) < n := Nat.cast_pos.2 hn
  have hsum : |∑ s ∈ range n, ∑ t ∈ range n, moment2 P μ g x (min s t) (max s t)| ≤
      n * (4 * G ^ 2 * (2 * (r / (1 - ρ)))) := by
    calc _ ≤ ∑ s ∈ range n, ∑ t ∈ range n, |moment2 P μ g x (min s t) (max s t)| :=
          (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun s _ => abs_sum_le_sum_abs _ _)
      _ ≤ ∑ s ∈ range n, ∑ t ∈ range n, 4 * G ^ 2 * ρ ^ ((max s t - min s t) / r) :=
          sum_le_sum fun s _ => sum_le_sum fun t _ => moment2_le hb hg hx _ _
      _ = ∑ s ∈ range n, 4 * G ^ 2 * ∑ t ∈ range n, ρ ^ ((max s t - min s t) / r) :=
          sum_congr rfl fun s _ => (mul_sum _ _ _).symm
      _ ≤ ∑ s ∈ range n, 4 * G ^ 2 * (2 * (r / (1 - ρ))) := sum_le_sum fun s _ =>
          mul_le_mul_of_nonneg_left (sum_dist_le hb.r_pos hb.rho_nonneg hb.rho_lt s n)
            (by positivity)
      _ = n * (4 * G ^ 2 * (2 * (r / (1 - ρ)))) := by rw [sum_const, card_range, nsmul_eq_mul]
  rw [abs_div, abs_of_pos (pow_pos hn' 2)]
  calc |∑ s ∈ range n, ∑ t ∈ range n, moment2 P μ g x (min s t) (max s t)| / n ^ 2
      ≤ n * (4 * G ^ 2 * (2 * (r / (1 - ρ)))) / n ^ 2 :=
        div_le_div_of_nonneg_right hsum (by positivity)
    _ = 8 * G ^ 2 * r / ((1 - ρ) * n) := by
        field_simp
        ring

/-- **S102e, the autocovariances.** With `μ` zero off `A`, `|γ_k| ≤ 4·G²·ρ^⌊k/r⌋`. -/
theorem autocov_le (hb : MixingBound P μ A r ρ) (hg : ∀ y, |g y| ≤ G)
    (hμA : ∀ x, x ∉ A → μ x = 0) (k : ℕ) : |autocov P μ g k| ≤ 4 * G ^ 2 * ρ ^ (k / r) := by
  unfold autocov
  calc |∑ x, μ x * centered μ g x * ∑ z, (P ^ k) x z * centered μ g z|
      ≤ ∑ x, μ x * (4 * G ^ 2 * ρ ^ (k / r)) :=
        (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun x _ => ?_)
    _ = 4 * G ^ 2 * ρ ^ (k / r) := by rw [← sum_mul, hb.mu_sum, one_mul]
  by_cases hx : x ∈ A
  · have hμx := hb.mu_nonneg x
    have hG : 0 ≤ G := (abs_nonneg _).trans (hg x)
    rw [abs_mul, abs_mul, abs_of_nonneg hμx]
    have h1 := abs_centered_le hb.mu_nonneg hb.mu_sum hg x
    have h2 := centered_time hb hg hx k
    calc μ x * |centered μ g x| * |∑ z, (P ^ k) x z * centered μ g z|
        ≤ μ x * (2 * G) * (2 * G * ρ ^ (k / r)) :=
          mul_le_mul (mul_le_mul_of_nonneg_left h1 hμx) h2 (abs_nonneg _)
            (mul_nonneg hμx (by linarith))
      _ = μ x * (4 * G ^ 2 * ρ ^ (k / r)) := by ring
  · rw [hμA x hx]
    simp

/-- **S102e.** The autocovariances are absolutely summable. -/
theorem autocov_summable (hb : MixingBound P μ A r ρ) (hg : ∀ y, |g y| ≤ G)
    (hμA : ∀ x, x ∉ A → μ x = 0) : Summable fun k => |autocov P μ g k| :=
  Summable.of_nonneg_of_le (fun _ => abs_nonneg _) (fun k => autocov_le hb hg hμA k)
    ((summable_pow_div hb.r_pos hb.rho_nonneg hb.rho_lt).mul_left (4 * G ^ 2))

/-- **S102e, the asymptotic variance.** Meyn and Tweedie's (17.3), `γ₀ + 2·Σ_{k≥1} γ_k`, is at
most `8·G²·r/(1 − ρ)` in size. -/
theorem asymptotic_variance_le (hb : MixingBound P μ A r ρ) (hg : ∀ y, |g y| ≤ G)
    (hμA : ∀ x, x ∉ A → μ x = 0) :
    |autocov P μ g 0 + 2 * ∑' k, autocov P μ g (k + 1)| ≤ 8 * G ^ 2 * r / (1 - ρ) := by
  have hs := summable_pow_div hb.r_pos hb.rho_nonneg hb.rho_lt
  have hA1 : Summable fun k => |autocov P μ g (k + 1)| :=
    (summable_nat_add_iff (f := fun k => |autocov P μ g k|) 1).2 (autocov_summable hb hg hμA)
  have hs1 : Summable fun k : ℕ => ρ ^ ((k + 1) / r) :=
    (summable_nat_add_iff (f := fun k : ℕ => ρ ^ (k / r)) 1).2 hs
  have hG2 : 0 ≤ 4 * G ^ 2 := by positivity
  have hf0 : 0 ≤ ρ ^ (0 / r) := pow_nonneg hb.rho_nonneg _
  have habs : |∑' k, autocov P μ g (k + 1)| ≤ ∑' k, |autocov P μ g (k + 1)| := by
    simpa only [Real.norm_eq_abs] using
      norm_tsum_le_tsum_norm (f := fun k => autocov P μ g (k + 1))
        (by simpa only [Real.norm_eq_abs] using hA1)
  have hcmp : ∑' k, |autocov P μ g (k + 1)| ≤ ∑' k, 4 * G ^ 2 * ρ ^ ((k + 1) / r) :=
    hA1.tsum_le_tsum (fun k => autocov_le hb hg hμA (k + 1)) (hs1.mul_left _)
  rw [tsum_mul_left] at hcmp
  have h0 := autocov_le hb hg hμA 0
  have hsplit := hs.tsum_eq_zero_add
  have htot := tsum_pow_div_le hb.r_pos hb.rho_nonneg hb.rho_lt
  have hρ1 : 0 < 1 - ρ := by linarith [hb.rho_lt]
  calc |autocov P μ g 0 + 2 * ∑' k, autocov P μ g (k + 1)|
      ≤ |autocov P μ g 0| + 2 * |∑' k, autocov P μ g (k + 1)| := by
        refine (abs_add_le _ _).trans (le_of_eq ?_)
        rw [abs_mul, abs_two]
    _ ≤ 2 * (4 * G ^ 2) * ∑' k : ℕ, ρ ^ (k / r) := by
        rw [hsplit]
        linarith [mul_nonneg hG2 hf0]
    _ ≤ 2 * (4 * G ^ 2) * (r / (1 - ρ)) := mul_le_mul_of_nonneg_left htot (by positivity)
    _ = 8 * G ^ 2 * r / (1 - ρ) := by ring

end Bound

/-! ### S102f, the instances -/

section Chain

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {π : Finset C → ℝ} {w : J → Finset C → ℝ} {q : J → Finset C → Finset C → ℝ} {rev : J → J}
  {F : Set (Finset C)} {b d : J}

/-- **S102f at S99b's chain.** S99b's conclusion is `MixingBound` with `ρ = 1 − δ`,
`r = 2·|C| + 1`, the normalized target and the admitted family. -/
theorem ReachHyp.mixingBound (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (hstay : 0 < kernelMatrix π w q rev ∅ ∅) (h0 : ∅ ∈ F) :
    ∃ δ > 0, MixingBound (kernelMatrix π w q rev) (fun t => π t / ∑ u, π u) F
      (2 * Fintype.card C + 1) (1 - δ) := by
  obtain ⟨δ, hδ, hconv⟩ := h.converges hrev hstay h0
  have hZpos : 0 < ∑ u, π u := lt_of_lt_of_le ((h.target_pos ∅).2 h0)
    (single_le_sum (fun u _ => h.target_nonneg u) (mem_univ ∅))
  have hδ1 : δ ≤ 1 := by
    have := (sum_nonneg fun t _ => abs_nonneg _).trans (hconv (2 * Fintype.card C + 1) ∅ h0)
    rw [Nat.div_self (by omega), pow_one] at this
    linarith
  refine ⟨δ, hδ, ⟨h.kernel_nonneg, fun x => moveKernel_row_sum x,
    fun y => div_nonneg (h.target_nonneg y) hZpos.le,
    by rw [← sum_div, div_self hZpos.ne'], fun x hx y hy => ?_, by omega, by linarith,
    by linarith, fun x hx k => hconv k x hx⟩⟩
  by_cases hxy : y = x
  · exact hxy ▸ hx
  · by_contra hyF
    have hπy : π y = 0 := le_antisymm (not_lt.1 fun h' => hyF ((h.target_pos y).1 h'))
      (h.target_nonneg y)
    exact hy (moveKernel_eq_zero_of_target_zero hxy hπy)

/-- **S102f at S99b's chain, the draws.** For `|g| ≤ G`, the average of `g` over `n` draws from an
admitted start is within mean-square `8·G²·r/(δ·n)` of its mean under the target. -/
theorem ReachHyp.mse_le (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (hstay : 0 < kernelMatrix π w q rev ∅ ∅) (h0 : ∅ ∈ F) :
    ∃ δ > 0, ∀ (g : Finset C → ℝ) (G : ℝ), (∀ t, |g t| ≤ G) → ∀ s ∈ F, ∀ n : ℕ,
      |mseMatrix (kernelMatrix π w q rev) (fun t => π t / ∑ u, π u) g s n| ≤
        8 * G ^ 2 * ((2 * Fintype.card C + 1 : ℕ) : ℝ) / (δ * n) := by
  obtain ⟨δ, hδ, hb⟩ := h.mixingBound hrev hstay h0
  refine ⟨δ, hδ, fun g G hg s hs n => ?_⟩
  have := ReversibleJump.mse_le hb hg hs n
  rwa [sub_sub_cancel] at this

/-- **S102f at S99b's chain, the share.** For an event `E`, `G = 1`: the share of `n` draws in `E`
is within mean-square `8·r/(δ·n)` of `E`'s probability under the target. -/
theorem ReachHyp.share_mse_le (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (hstay : 0 < kernelMatrix π w q rev ∅ ∅) (h0 : ∅ ∈ F) :
    ∃ δ > 0, ∀ (E : Set (Finset C)), ∀ s ∈ F, ∀ n : ℕ,
      |mseMatrix (kernelMatrix π w q rev) (fun t => π t / ∑ u, π u) (E.indicator fun _ => 1)
        s n| ≤ 8 * ((2 * Fintype.card C + 1 : ℕ) : ℝ) / (δ * n) := by
  obtain ⟨δ, hδ, hmse⟩ := h.mse_le hrev hstay h0
  refine ⟨δ, hδ, fun E s hs n => ?_⟩
  have := hmse (E.indicator fun _ => 1) 1 (fun t => by
    unfold Set.indicator; split_ifs <;> norm_num) s hs n
  simpa using this

end Chain

section Scan

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J] {L : ℕ}
  {F : Fin L → Set (Finset C)} {π : Fin L → Finset C → ℝ} {w : Fin L → J → Finset C → ℝ}
  {q : Fin L → J → Finset C → Finset C → ℝ} {rev : Fin L → J → J} {b d : Fin L → J}

/-- **S102f at S99c's scan.** S99c's conclusion is `MixingBound` with `ρ = 1 − δ`, `r = |C| + 1`,
the normalized product target and the admitted configurations. -/
theorem scan_mixingBound (h : ∀ i, ReachHyp (F i) (π i) (w i) (q i) (rev i) (b i) (d i))
    (hstay : ∀ i, 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅)
    (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∀ i, ∅ ∈ F i)
    (pairs : List (Fin L × Fin L)) :
    ∃ δ > 0, MixingBound (Matrix.of (prodScanKernel π (rungKernel π w q rev) pairs))
      (fun y => prodTarget π y / ∑ u, prodTarget π u) {x | ∀ i, x i ∈ F i}
      (Fintype.card C + 1) (1 - δ) := by
  obtain ⟨δ, hδ, hconv⟩ := scan_converges h hstay hrev h0 pairs
  have hπ : ∀ i s, 0 ≤ π i s := fun i => (h i).target_nonneg
  have hT0 := prodTarget_nonneg hπ
  have hpos0 : 0 < prodTarget π fun _ => ∅ := (prodTarget_pos_iff h _).2 h0
  have hZpos : 0 < ∑ u, prodTarget π u :=
    lt_of_lt_of_le hpos0 (single_le_sum (fun u _ => hT0 u) (mem_univ _))
  have hδ1 : δ ≤ 1 := by
    have := (sum_nonneg fun t _ => abs_nonneg _).trans
      (hconv (Fintype.card C + 1) (fun _ => ∅) h0)
    rw [Nat.div_self (by omega), pow_one] at this
    linarith
  have hk : ∀ i, Stationary (π i) (rungKernel π w q rev i) := fun i y =>
    moveKernel_stationary (hrev i) (h i).target_nonneg (h i).w_nonneg (h i).q_nonneg y
  have hnn := prodScan_nonneg hπ (rungKernel_nonneg h) pairs
  refine ⟨δ, hδ, ⟨hnn, prodScan_stochastic π (fun _ x => moveKernel_row_sum x) pairs,
    fun y => div_nonneg (hT0 y) hZpos.le, by rw [← sum_div, div_self hZpos.ne'],
    fun x hx y hy => ?_, by omega, by linarith, by linarith, fun x hx k => hconv k x hx⟩⟩
  exact (prodTarget_pos_iff h y).1 (Stationary.pos_of_pos (prodScan_stationary hπ hk pairs) hT0
    hnn ((prodTarget_pos_iff h x).2 hx) (lt_of_le_of_ne (hnn x y) (Ne.symm hy)))

/-- **S102f at S99c's scan, the draws.** -/
theorem scan_mse_le (h : ∀ i, ReachHyp (F i) (π i) (w i) (q i) (rev i) (b i) (d i))
    (hstay : ∀ i, 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅)
    (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∀ i, ∅ ∈ F i)
    (pairs : List (Fin L × Fin L)) :
    ∃ δ > 0, ∀ (g : (Fin L → Finset C) → ℝ) (G : ℝ), (∀ y, |g y| ≤ G) →
      ∀ x : Fin L → Finset C, (∀ i, x i ∈ F i) → ∀ n : ℕ,
        |mseMatrix (Matrix.of (prodScanKernel π (rungKernel π w q rev) pairs))
          (fun y => prodTarget π y / ∑ u, prodTarget π u) g x n| ≤
          8 * G ^ 2 * ((Fintype.card C + 1 : ℕ) : ℝ) / (δ * n) := by
  obtain ⟨δ, hδ, hb⟩ := scan_mixingBound h hstay hrev h0 pairs
  refine ⟨δ, hδ, fun g G hg x hx n => ?_⟩
  have := mse_le hb hg hx n
  rwa [sub_sub_cancel] at this

end Scan

/-! ### The witness -/

/-- The two-state chain that redraws uniformly at every step. -/
noncomputable def iidMatrix : Matrix (Fin 2) (Fin 2) ℝ := Matrix.of fun _ _ => 1 / 2

noncomputable def iidMu : Fin 2 → ℝ := fun _ => 1 / 2

/-- The indicator of the first state. -/
def iidG : Fin 2 → ℝ := ![1, 0]

theorem iid_row_sum (x : Fin 2) : ∑ y, iidMatrix x y = 1 := by
  simp [iidMatrix]

theorem iid_pow : ∀ k : ℕ, 1 ≤ k → iidMatrix ^ k = iidMatrix
  | 0, h => absurd h (by omega)
  | 1, _ => pow_one _
  | k + 2, _ => by
    rw [pow_succ, iid_pow (k + 1) (by omega)]
    ext i j
    simp [iidMatrix, Matrix.mul_apply]

theorem iid_mixingBound : MixingBound iidMatrix iidMu Set.univ 1 0 where
  nonneg _ _ := by simp [iidMatrix]
  row_sum := iid_row_sum
  mu_nonneg _ := by simp [iidMu]
  mu_sum := by simp [iidMu]
  closed _ _ _ _ := trivial
  r_pos := le_rfl
  rho_nonneg := le_rfl
  rho_lt := one_pos
  bound x _ k := by
    rcases Nat.eq_zero_or_pos k with rfl | hk
    · fin_cases x <;> simp [Matrix.one_apply, iidMu, Fin.sum_univ_two] <;> norm_num
    · rw [iid_pow k hk]
      simp [iidMatrix, iidMu, hk.ne']

theorem iid_centered_sq (y : Fin 2) : centered iidMu iidG y * centered iidMu iidG y = 1 / 4 := by
  fin_cases y <;> simp [centered, mean, iidMu, iidG, Fin.sum_univ_two] <;> norm_num

theorem iid_centered_sum : ∑ z, iidMatrix 0 z * centered iidMu iidG z = 0 := by
  simp [iidMatrix, centered, mean, iidMu, iidG, Fin.sum_univ_two]
  norm_num

/-- At equal times the moment is `¼`; at different times it is `0`. -/
theorem iid_moment (x : Fin 2) (s t : ℕ) :
    moment2 iidMatrix iidMu iidG x (min s t) (max s t) = if s = t then 1 / 4 else 0 := by
  unfold moment2
  split_ifs with hst
  · subst hst
    simp only [min_self, max_self, Nat.sub_self, pow_zero, Matrix.one_apply, ite_mul, one_mul,
      zero_mul, sum_ite_eq, mem_univ, ↓reduceIte]
    calc ∑ y, (iidMatrix ^ s) x y * centered iidMu iidG y * centered iidMu iidG y
        = ∑ y, (iidMatrix ^ s) x y * (1 / 4) :=
          sum_congr rfl fun y _ => by rw [mul_assoc, iid_centered_sq]
      _ = 1 / 4 := by rw [← sum_mul, matPow_row_sum iid_row_sum s x, one_mul]
  · have hk : 1 ≤ max s t - min s t := by omega
    rw [iid_pow _ hk]
    have hz : ∀ y, ∑ z, iidMatrix y z * centered iidMu iidG z = 0 := fun y => by
      rw [← iid_centered_sum]
      rfl
    simp [hz]

/-- **The witness's mean-square error**: `1/(4n)`. -/
theorem iid_mse (x : Fin 2) (n : ℕ) : mseMatrix iidMatrix iidMu iidG x n = 1 / (4 * n) := by
  unfold mseMatrix
  simp_rw [iid_moment, sum_ite_eq, mem_range]
  rw [sum_congr rfl fun s hs => if_pos (mem_range.1 hs), sum_const, card_range, nsmul_eq_mul]
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp
  · have : (n : ℝ) ≠ 0 := Nat.cast_ne_zero.2 hn.ne'
    field_simp

/-- **S102's witness.** The two-state chain that redraws uniformly meets `MixingBound` with `r = 1`
and `ρ = 0`; the mean-square error of the share of `n` draws in the first state is `1/(4n)`,
against the bound `8/n`. -/
theorem iid_witness (x : Fin 2) (n : ℕ) :
    mseMatrix iidMatrix iidMu iidG x n = 1 / (4 * n) ∧
      |mseMatrix iidMatrix iidMu iidG x n| ≤ 8 / n := by
  refine ⟨iid_mse x n, ?_⟩
  have := mse_le iid_mixingBound (g := iidG) (G := 1) (fun y => by fin_cases y <;> simp [iidG])
    (Set.mem_univ x) n
  simpa using this

end ReversibleJump
