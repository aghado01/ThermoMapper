import Enthymemata.ReversibleJump.CanonicalPaths

/-!
# Draw averages with a Poincaré constant (S106)

Statement S106 of `issues/lean/dirichlet-form-and-poincare-statements-brief.md`, after Levin and
Peres, Lemma 12.22 with (12.31) and Theorem 12.21. The source proves (12.31) by eigenfunctions; the
route here is the Poisson equation `g − Pg = f`, asked only at states of positive mass, and nothing
uses an eigenvalue. Parts (b), (c), (e) and (g) are not in the source.

* `RevChain`: `P` stochastic with nonnegative entries, reversible for a probability vector `μ`.
  `SolvesPoisson`, `sigma2` (`σ² = 2⟨f, g⟩ − ‖f‖²`), `statSum` (`Σ_{s,u<t} γ_{|s−u|}`).
* `RevChain.selfAdj`, `RevChain.norm_mulVec_le`, `RevChain.form_le_two_var`,
  `RevChain.poincare_le_two` (S106a).
* `RevChain.autocov_partial`, `RevChain.statSum_eq` (S106b): the two identities.
* `RevChain.sigma2_nonneg`, `RevChain.statSum_le`, `statSum_one` (S106c).
* `RevChain.inner_fg_le`, `RevChain.sigma2_le`, `RevChain.statSum_le_poincare`,
  `stationary_mse`, `RevChain.stationary_mse_le` (S106d).
* `RevChain.sigma2_floor`, `RevChain.sigma2_floor_ind` (S106e).
* `poissonSeries`, `poissonSeries_solves`, `poissonSeries_sigma2`,
  `RevChain.asymptotic_variance_le_poincare`, `RevChain.exists_poisson` (S106f).
* `moment2_shift`, `RevChain.burnin_mse_le`, `RevChain.burnin_mse_le_mixing` (S106g).
* `ReachHyp.revChain`, `ReachHyp.share_poincare` (S106h).
* `two_revChain`, `two_poisson`, `two_autocov`, `two_sigma2`, `two_floor` (the witness).
-/

open Finset

namespace ReversibleJump

section Setting

variable {X : Type*} [Fintype X] [DecidableEq X]

/-- **The setting of S106.** `P` stochastic with nonnegative entries, reversible for a probability
vector `μ`. -/
structure RevChain (P : Matrix X X ℝ) (μ : X → ℝ) : Prop where
  nonneg : ∀ x y, 0 ≤ P x y
  row_sum : ∀ x, ∑ y, P x y = 1
  mu_nonneg : ∀ x, 0 ≤ μ x
  mu_sum : ∑ x, μ x = 1
  rev : ∀ x y, μ x * P x y = μ y * P y x

/-- **A solution of the Poisson equation**: `g(x) − Σ_y P(x, y)·g(y) = f(x)` at every state of
positive mass. -/
def SolvesPoisson (P : Matrix X X ℝ) (μ f g : X → ℝ) : Prop :=
  ∀ x, 0 < μ x → g x - P.mulVec g x = f x

/-- `σ² = 2·⟨f, g⟩ − ‖f‖²`. -/
def sigma2 (μ f g : X → ℝ) : ℝ := 2 * wInner μ f g - wInner μ f f

/-- `Σ_{s,u<t} γ_{|s−u|}`, the stationary double sum of S102's autocovariances. -/
noncomputable def statSum (P : Matrix X X ℝ) (μ h : X → ℝ) (t : ℕ) : ℝ :=
  ∑ s ∈ range t, ∑ u ∈ range t, autocov P μ h (max s u - min s u)

variable {P : Matrix X X ℝ} {μ : X → ℝ}

omit [DecidableEq X] in
theorem mulVec_eq_sum (M : Matrix X X ℝ) (v : X → ℝ) (x : X) :
    M.mulVec v x = ∑ y, M x y * v y := rfl

omit [DecidableEq X] in
theorem wInner_self_nonneg (hμ0 : ∀ x, 0 ≤ μ x) (u : X → ℝ) : 0 ≤ wInner μ u u :=
  sum_nonneg fun x _ => by rw [mul_assoc]; exact mul_nonneg (hμ0 x) (mul_self_nonneg _)

omit [DecidableEq X] in
theorem wInner_lin (μ u v : X → ℝ) (a b : ℝ) :
    wInner μ (fun x => a * u x + b * v x) (fun x => a * u x + b * v x) =
      a ^ 2 * wInner μ u u + 2 * a * b * wInner μ u v + b ^ 2 * wInner μ v v := by
  simp only [wInner, mul_sum, ← sum_add_distrib]
  exact sum_congr rfl fun x _ => by ring

omit [DecidableEq X] in
/-- `‖u − μ(u)‖² = Var_μ(u)`. -/
theorem wInner_centered (hμ1 : ∑ x, μ x = 1) (u : X → ℝ) :
    wInner μ (centered μ u) (centered μ u) = variance μ u := by
  have e : ∀ x, μ x * centered μ u x * centered μ u x =
      μ x * u x * u x - 2 * mean μ u * (μ x * u x) + mean μ u ^ 2 * μ x := fun x => by
    unfold centered; ring
  simp only [wInner, e, sum_add_distrib, sum_sub_distrib, ← mul_sum, hμ1, variance]
  unfold mean
  ring

omit [DecidableEq X] in
theorem mean_centered (hμ1 : ∑ x, μ x = 1) (u : X → ℝ) : mean μ (centered μ u) = 0 := by
  have : mean μ (centered μ u) = mean μ u - (∑ x, μ x) * mean μ u := by
    simp only [mean, centered, mul_sub, sum_sub_distrib, sum_mul]
  rw [this, hμ1, one_mul, sub_self]

omit [DecidableEq X] in
/-- The form does not see a constant shift: `ℰ(u − μ(u)) = ℰ(u)`. -/
theorem form_centered (Q : X → X → ℝ) (μ u : X → ℝ) :
    dirichletForm Q (centered μ u) = dirichletForm Q u := by
  unfold dirichletForm centered
  congr 1
  exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring

omit [DecidableEq X] in
/-- The form expanded along `u − l·v`. -/
theorem form_sub_smul (Q : X → X → ℝ) (u v : X → ℝ) (l : ℝ) :
    dirichletForm Q (fun x => u x - l * v x) =
      dirichletForm Q u - 2 * l * dirichletPair Q u v + l ^ 2 * dirichletForm Q v := by
  unfold dirichletForm dirichletPair
  have e : ∀ x y, (u x - l * v x - (u y - l * v y)) ^ 2 * Q x y =
      (u x - u y) ^ 2 * Q x y - 2 * l * ((u x - u y) * (v x - v y) * Q x y) +
        l ^ 2 * ((v x - v y) ^ 2 * Q x y) := fun x y => by ring
  simp only [e, sum_add_distrib, sum_sub_distrib, ← mul_sum]
  ring

omit [DecidableEq X] in
/-- Jensen's inequality for a probability vector: `(Σ p·u)² ≤ Σ p·u²`. -/
theorem sq_avg_le (p u : X → ℝ) (hp : ∀ y, 0 ≤ p y) (h1 : ∑ y, p y = 1) :
    (∑ y, p y * u y) ^ 2 ≤ ∑ y, p y * u y ^ 2 := by
  set m := ∑ y, p y * u y with hm
  have h0 : 0 ≤ ∑ y, p y * (u y - m) ^ 2 :=
    sum_nonneg fun y _ => mul_nonneg (hp y) (sq_nonneg _)
  have e : ∀ y, p y * (u y - m) ^ 2 = p y * u y ^ 2 - 2 * m * (p y * u y) + m ^ 2 * p y :=
    fun y => by ring
  simp only [e, sum_add_distrib, sum_sub_distrib, ← mul_sum, h1, ← hm] at h0
  nlinarith

end Setting

/-! ### S106a: symmetry and contraction -/

section Chain

variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ} {μ : X → ℝ}

omit [DecidableEq X] in
theorem RevChain.stochastic (hP : RevChain P μ) : Stochastic P := hP.row_sum

omit [DecidableEq X] in
theorem RevChain.reversible (hP : RevChain P μ) : Reversible μ P := hP.rev

omit [DecidableEq X] in
theorem RevChain.stationary (hP : RevChain P μ) (y : X) : ∑ x, μ x * P x y = μ y := by
  rw [sum_congr rfl fun x _ => hP.rev x y, ← mul_sum, hP.row_sum, mul_one]

omit [DecidableEq X] in
/-- **S106a, symmetry.** `⟨u, Pv⟩ = ⟨Pu, v⟩`. -/
theorem RevChain.selfAdj (hP : RevChain P μ) (u v : X → ℝ) :
    wInner μ u (P.mulVec v) = wInner μ (P.mulVec u) v := by
  calc wInner μ u (P.mulVec v) = ∑ x, ∑ y, μ x * P x y * u x * v y := by
        simp only [wInner, mulVec_eq_sum, mul_sum]
        exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring
    _ = ∑ x, ∑ y, μ y * P y x * u x * v y :=
        sum_congr rfl fun x _ => sum_congr rfl fun y _ => by rw [hP.rev]
    _ = ∑ y, ∑ x, μ y * P y x * u x * v y := sum_comm
    _ = wInner μ (P.mulVec u) v := by
        simp only [wInner, mulVec_eq_sum, mul_sum, sum_mul]
        exact sum_congr rfl fun y _ => sum_congr rfl fun x _ => by ring

theorem RevChain.selfAdj_pow (hP : RevChain P μ) : ∀ (k : ℕ) (u v : X → ℝ),
    wInner μ u ((P ^ k).mulVec v) = wInner μ ((P ^ k).mulVec u) v
  | 0, u, v => by simp only [pow_zero, Matrix.one_mulVec]
  | k + 1, u, v => by
      have e1 : (P ^ (k + 1)).mulVec v = (P ^ k).mulVec (P.mulVec v) := by
        rw [pow_succ, Matrix.mulVec_mulVec]
      have e2 : (P ^ (k + 1)).mulVec u = P.mulVec ((P ^ k).mulVec u) := by
        rw [pow_succ', Matrix.mulVec_mulVec]
      rw [e1, e2, hP.selfAdj_pow k u (P.mulVec v), hP.selfAdj]

omit [DecidableEq X] in
/-- **S106a, contraction.** `‖Pu‖² ≤ ‖u‖²`. -/
theorem RevChain.norm_mulVec_le (hP : RevChain P μ) (v : X → ℝ) :
    wInner μ (P.mulVec v) (P.mulVec v) ≤ wInner μ v v := by
  calc wInner μ (P.mulVec v) (P.mulVec v) = ∑ x, μ x * (∑ y, P x y * v y) ^ 2 := by
        simp only [wInner, mulVec_eq_sum]
        exact sum_congr rfl fun x _ => by ring
    _ ≤ ∑ x, μ x * ∑ y, P x y * v y ^ 2 := sum_le_sum fun x _ =>
        mul_le_mul_of_nonneg_left (sq_avg_le (P x) v (hP.nonneg x) (hP.row_sum x))
          (hP.mu_nonneg x)
    _ = ∑ y, (∑ x, μ x * P x y) * v y ^ 2 := by
        simp only [mul_sum, sum_mul]
        rw [sum_comm]
        exact sum_congr rfl fun y _ => sum_congr rfl fun x _ => by ring
    _ = wInner μ v v := by
        simp only [hP.stationary, wInner]
        exact sum_congr rfl fun y _ => by ring

omit [DecidableEq X] in
/-- S103a in the inner product: `ℰ(v) = ‖v‖² − ⟨v, Pv⟩`. -/
theorem RevChain.form_eq (hP : RevChain P μ) (v : X → ℝ) :
    dirichletForm (flow μ P) v = wInner μ v v - wInner μ v (P.mulVec v) := by
  rw [form_kernel (K := P) hP.row_sum hP.rev v]
  simp only [wInner, mulVec_eq_sum, mul_sum]
  congr 1
  · exact sum_congr rfl fun x _ => by ring
  · exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring

omit [DecidableEq X] in
/-- S103a, two functions: `ℰ(u, v) = ⟨u, v⟩ − ⟨Pu, v⟩`. -/
theorem RevChain.pair_eq (hP : RevChain P μ) (u v : X → ℝ) :
    dirichletPair (flow μ P) u v = wInner μ u v - wInner μ (P.mulVec u) v := by
  rw [pair_kernel (K := P) hP.row_sum hP.rev u v]
  simp only [wInner, mulVec_eq_sum, ← sum_sub_distrib]
  exact sum_congr rfl fun x _ => by ring

omit [DecidableEq X] in
theorem RevChain.inner_le (hP : RevChain P μ) (v : X → ℝ) :
    wInner μ v (P.mulVec v) ≤ wInner μ v v := by
  have := form_nonneg (Q := flow μ P) (fun x y _ => mul_nonneg (hP.mu_nonneg x) (hP.nonneg x y)) v
  rw [hP.form_eq] at this
  linarith

omit [DecidableEq X] in
/-- **S106a, the form.** `ℰ(v) ≤ 2·Var_μ(v)`. -/
theorem RevChain.form_le_two_var (hP : RevChain P μ) (v : X → ℝ) :
    dirichletForm (flow μ P) v ≤ 2 * variance μ v := by
  rw [← form_centered (flow μ P) μ v, hP.form_eq, ← wInner_centered hP.mu_sum v]
  set w := centered μ v
  have h1 := wInner_self_nonneg hP.mu_nonneg (fun x => 1 * w x + 1 * P.mulVec w x)
  rw [wInner_lin] at h1
  have h2 := hP.norm_mulVec_le w
  linarith

omit [DecidableEq X] in
/-- A Poincaré constant `c` gives `c·Var ≤ 2·Var`. -/
theorem RevChain.poincare_var_le (hP : RevChain P μ) {c : ℝ} (hc : Poincare (flow μ P) μ c)
    (v : X → ℝ) : c * variance μ v ≤ 2 * variance μ v :=
  (hc.2 v).trans (hP.form_le_two_var v)

omit [DecidableEq X] in
/-- **S106a.** A Poincaré constant is at most `2` unless every function has variance zero. -/
theorem RevChain.poincare_le_two (hP : RevChain P μ) {c : ℝ} (hc : Poincare (flow μ P) μ c)
    {v : X → ℝ} (hv : 0 < variance μ v) : c ≤ 2 :=
  le_of_mul_le_mul_right (hP.poincare_var_le hc v) hv

/-! ### S106b and S106c -/

omit [DecidableEq X] in
theorem wInner_poisson_left (hμ0 : ∀ x, 0 ≤ μ x) {f g : X → ℝ} (hg : SolvesPoisson P μ f g)
    (w : X → ℝ) : wInner μ f w = wInner μ g w - wInner μ (P.mulVec g) w := by
  unfold wInner
  rw [← sum_sub_distrib]
  refine sum_congr rfl fun x _ => ?_
  rcases (hμ0 x).eq_or_lt with h0 | h0
  · rw [← h0]; ring
  · rw [← hg x h0]; ring

omit [DecidableEq X] in
theorem wInner_poisson_right (hμ0 : ∀ x, 0 ≤ μ x) {f g : X → ℝ} (hg : SolvesPoisson P μ f g)
    (w : X → ℝ) : wInner μ w f = wInner μ w g - wInner μ w (P.mulVec g) := by
  rw [wInner_comm, wInner_poisson_left hμ0 hg, wInner_comm μ g, wInner_comm μ (P.mulVec g)]

variable {h g : X → ℝ}

theorem autocov_eq (P : Matrix X X ℝ) (μ h : X → ℝ) (k : ℕ) :
    autocov P μ h k = wInner μ (centered μ h) ((P ^ k).mulVec (centered μ h)) := rfl

theorem autocov_zero (P : Matrix X X ℝ) (μ h : X → ℝ) :
    autocov P μ h 0 = wInner μ (centered μ h) (centered μ h) := by
  rw [autocov_eq, pow_zero, Matrix.one_mulVec]

/-- `γ_k = ⟨f, Pᵏg⟩ − ⟨f, Pᵏ⁺¹g⟩`. -/
theorem RevChain.autocov_poisson (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    (k : ℕ) : autocov P μ h k = wInner μ (centered μ h) ((P ^ k).mulVec g) -
      wInner μ (centered μ h) ((P ^ (k + 1)).mulVec g) := by
  rw [autocov_eq, hP.selfAdj_pow k (centered μ h) (centered μ h),
    wInner_poisson_right hP.mu_nonneg hg, ← hP.selfAdj_pow k (centered μ h) g,
    ← hP.selfAdj_pow k (centered μ h) (P.mulVec g), pow_succ, ← Matrix.mulVec_mulVec]

/-- `⟨f, Pᵏg⟩ = ⟨g, Pᵏg⟩ − ⟨g, Pᵏ⁺¹g⟩`. -/
theorem RevChain.a_poisson (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    (k : ℕ) : wInner μ (centered μ h) ((P ^ k).mulVec g) =
      wInner μ g ((P ^ k).mulVec g) - wInner μ g ((P ^ (k + 1)).mulVec g) := by
  rw [wInner_poisson_left hP.mu_nonneg hg, ← hP.selfAdj g ((P ^ k).mulVec g),
    Matrix.mulVec_mulVec, ← pow_succ']

theorem RevChain.autocov_zero_poisson (hP : RevChain P μ)
    (hg : SolvesPoisson P μ (centered μ h) g) :
    autocov P μ h 0 = wInner μ (centered μ h) g - wInner μ (centered μ h) (P.mulVec g) := by
  have := hP.autocov_poisson hg 0
  rwa [pow_zero, Matrix.one_mulVec, zero_add, pow_one] at this

omit [DecidableEq X] in
theorem RevChain.inner_fg (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g) :
    wInner μ (centered μ h) g = wInner μ g g - wInner μ g (P.mulVec g) := by
  classical
  have := hP.a_poisson hg 0
  rwa [pow_zero, Matrix.one_mulVec, zero_add, pow_one] at this

omit [DecidableEq X] in
theorem RevChain.inner_fPg (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g) :
    wInner μ (centered μ h) (P.mulVec g) =
      wInner μ g (P.mulVec g) - wInner μ (P.mulVec g) (P.mulVec g) := by
  classical
  have := hP.a_poisson hg 1
  rw [pow_one] at this
  rw [this, pow_succ, pow_one, ← Matrix.mulVec_mulVec, hP.selfAdj g (P.mulVec g)]

/-- **S106b, the series.** `γ₀ + 2·Σ_{k=1}^{n} γ_k = σ² − 2·⟨f, Pⁿ⁺¹g⟩`. -/
theorem RevChain.autocov_partial (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    (n : ℕ) : autocov P μ h 0 + 2 * ∑ j ∈ range n, autocov P μ h (j + 1) =
      sigma2 μ (centered μ h) g - 2 * wInner μ (centered μ h) ((P ^ (n + 1)).mulVec g) := by
  induction n with
  | zero =>
    have h0 := hP.autocov_zero_poisson hg
    rw [sigma2, ← autocov_zero P μ h, range_zero, sum_empty, mul_zero, add_zero, zero_add,
      pow_one]
    linarith
  | succ n ih =>
    rw [sum_range_succ, mul_add, ← add_assoc, ih, hP.autocov_poisson hg (n + 1)]
    ring

/-- `Σ_{s<t} γ(t − s) = Σ_{j<t} γ(j + 1)`. -/
theorem sum_reflect_succ (γ : ℕ → ℝ) (t : ℕ) :
    ∑ s ∈ range t, γ (t - s) = ∑ j ∈ range t, γ (j + 1) := by
  have := sum_range_reflect (fun s => γ (t - s)) t
  rw [← this]
  exact sum_congr rfl fun j hj => by
    have := mem_range.1 hj
    congr 1
    omega

/-- One more time adds the diagonal and twice the new row. -/
theorem double_sum_succ (γ : ℕ → ℝ) (t : ℕ) :
    ∑ s ∈ range (t + 1), ∑ u ∈ range (t + 1), γ (max s u - min s u) =
      ∑ s ∈ range t, ∑ u ∈ range t, γ (max s u - min s u) + γ 0 +
        2 * ∑ j ∈ range t, γ (j + 1) := by
  have h1 : ∀ s ∈ range t, ∑ u ∈ range (t + 1), γ (max s u - min s u) =
      ∑ u ∈ range t, γ (max s u - min s u) + γ (t - s) := by
    intro s hs
    rw [sum_range_succ, max_eq_right (mem_range.1 hs).le, min_eq_left (mem_range.1 hs).le]
  have h2 : ∑ u ∈ range (t + 1), γ (max t u - min t u) = ∑ u ∈ range t, γ (t - u) + γ 0 := by
    rw [sum_range_succ, max_self, min_self, Nat.sub_self]
    congr 1
    exact sum_congr rfl fun u hu => by
      rw [max_eq_left (mem_range.1 hu).le, min_eq_right (mem_range.1 hu).le]
  rw [sum_range_succ (fun s => ∑ u ∈ range (t + 1), γ (max s u - min s u)) t,
    sum_congr rfl h1, sum_add_distrib, h2, sum_reflect_succ]
  ring

theorem statSum_succ (P : Matrix X X ℝ) (μ h : X → ℝ) (t : ℕ) :
    statSum P μ h (t + 1) = statSum P μ h t + autocov P μ h 0 +
      2 * ∑ j ∈ range t, autocov P μ h (j + 1) :=
  double_sum_succ _ t

/-- **S106b, the double sum.** `Σ_{s,u<t} γ_{|s−u|} = t·σ² − 2·⟨g, Pg⟩ + 2·⟨g, Pᵗ⁺¹g⟩`. -/
theorem RevChain.statSum_eq (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    (t : ℕ) : statSum P μ h t = t * sigma2 μ (centered μ h) g - 2 * wInner μ g (P.mulVec g) +
      2 * wInner μ g ((P ^ (t + 1)).mulVec g) := by
  induction t with
  | zero =>
    simp only [statSum, range_zero, sum_empty, Nat.cast_zero, zero_mul, zero_add, pow_one]
    ring
  | succ t ih =>
    rw [statSum_succ, add_assoc, hP.autocov_partial hg t, ih, hP.a_poisson hg (t + 1)]
    push_cast
    ring

omit [DecidableEq X] in
/-- `σ² = ‖g‖² − ‖Pg‖²`. -/
theorem RevChain.sigma2_eq (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g) :
    sigma2 μ (centered μ h) g = wInner μ g g - wInner μ (P.mulVec g) (P.mulVec g) := by
  classical
  have h0 := hP.autocov_zero_poisson hg
  rw [autocov_zero] at h0
  rw [sigma2, h0, hP.inner_fg hg, hP.inner_fPg hg]
  ring

omit [DecidableEq X] in
/-- **S106c, the sign.** `‖f‖² ≤ 2·⟨f, g⟩`, so `σ² ≥ 0`. -/
theorem RevChain.sigma2_nonneg (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g) :
    0 ≤ sigma2 μ (centered μ h) g := by
  rw [hP.sigma2_eq hg]
  linarith [hP.norm_mulVec_le g]

theorem RevChain.normPow_le (hP : RevChain P μ) (g : X → ℝ) : ∀ m : ℕ,
    wInner μ ((P ^ (m + 1)).mulVec g) ((P ^ (m + 1)).mulVec g) ≤
      wInner μ (P.mulVec g) (P.mulVec g)
  | 0 => le_of_eq (by rw [zero_add, pow_one])
  | m + 1 => by
      have e : (P ^ (m + 1 + 1)).mulVec g = P.mulVec ((P ^ (m + 1)).mulVec g) := by
        rw [pow_succ' P (m + 1), Matrix.mulVec_mulVec]
      rw [e]
      exact (hP.norm_mulVec_le _).trans (hP.normPow_le g m)

/-- `⟨g, Pʲg⟩ ≤ ‖Pg‖²` for `j ≥ 2`: even powers by contraction, odd ones by S103b. -/
theorem RevChain.b_le (hP : RevChain P μ) (g : X → ℝ) {j : ℕ} (hj : 2 ≤ j) :
    wInner μ g ((P ^ j).mulVec g) ≤ wInner μ (P.mulVec g) (P.mulVec g) := by
  obtain ⟨m, rfl | rfl⟩ := Nat.even_or_odd' j
  · obtain ⟨k, rfl⟩ : ∃ k, m = k + 1 := ⟨m - 1, by omega⟩
    rw [two_mul, pow_add, ← Matrix.mulVec_mulVec, hP.selfAdj_pow]
    exact hP.normPow_le g k
  · obtain ⟨k, rfl⟩ : ∃ k, m = k + 1 := ⟨m - 1, by omega⟩
    have e : 2 * (k + 1) + 1 = (k + 1) + (k + 1 + 1) := by ring
    rw [e, pow_add, ← Matrix.mulVec_mulVec, hP.selfAdj_pow, pow_succ' P (k + 1),
      ← Matrix.mulVec_mulVec]
    exact (hP.inner_le _).trans (hP.normPow_le g k)

/-- **S106c, the double sum.** For `t ≥ 1`, `Σ_{s,u<t} γ_{|s−u|} ≤ (t − 1)·σ² + ‖f‖²`. -/
theorem RevChain.statSum_le (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    {t : ℕ} (ht : 1 ≤ t) : statSum P μ h t ≤
      (t - 1) * sigma2 μ (centered μ h) g + wInner μ (centered μ h) (centered μ h) := by
  have hb := hP.b_le g (show 2 ≤ t + 1 by omega)
  rw [hP.statSum_eq hg t, ← autocov_zero P μ h, hP.autocov_zero_poisson hg, hP.inner_fg hg,
    hP.inner_fPg hg, hP.sigma2_eq hg]
  nlinarith

/-- **S106c, equality at `t = 1`.** -/
theorem statSum_one (P : Matrix X X ℝ) (μ h : X → ℝ) :
    statSum P μ h 1 = wInner μ (centered μ h) (centered μ h) := by
  simp [statSum, autocov_zero]

/-! ### S106d: with a Poincaré constant -/

omit [DecidableEq X] in
/-- **S106d.** `c·⟨f, g⟩ ≤ ‖f‖²` for a Poincaré constant `c` of `P`'s flow. -/
theorem RevChain.inner_fg_le (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    {c : ℝ} (hc : Poincare (flow μ P) μ c) :
    c * wInner μ (centered μ h) g ≤ wInner μ (centered μ h) (centered μ h) := by
  set f := centered μ h with hfdef
  have hE : dirichletForm (flow μ P) g = wInner μ f g := by
    rw [form_eq_pair, hP.pair_eq, wInner_poisson_left hP.mu_nonneg hg]
  have hfw : wInner μ f (centered μ g) = wInner μ f g := by
    have e : ∀ x, μ x * f x * centered μ g x = μ x * f x * g x - mean μ g * (μ x * f x) :=
      fun x => by unfold centered; ring
    have hm : ∑ x, μ x * f x = 0 := mean_centered hP.mu_sum h
    rw [wInner, sum_congr rfl fun x _ => e x, sum_sub_distrib, ← mul_sum, hm, mul_zero, sub_zero]
    rfl
  have hvar : c * wInner μ (centered μ g) (centered μ g) ≤ wInner μ f g := by
    rw [wInner_centered hP.mu_sum, ← hE]
    exact hc.2 g
  have hq := wInner_self_nonneg hP.mu_nonneg (fun x => 1 * f x + (-c) * centered μ g x)
  rw [wInner_lin, hfw] at hq
  have hcc := mul_le_mul_of_nonneg_left hvar hc.1
  nlinarith

omit [DecidableEq X] in
/-- **S106d, the asymptotic variance.** `σ² ≤ (2/c − 1)·‖f‖²`. -/
theorem RevChain.sigma2_le (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    {c : ℝ} (hc : Poincare (flow μ P) μ c) (hc0 : 0 < c) :
    sigma2 μ (centered μ h) g ≤ (2 / c - 1) * wInner μ (centered μ h) (centered μ h) := by
  have hA := hP.inner_fg_le hg hc
  have h1 : wInner μ (centered μ h) g ≤ wInner μ (centered μ h) (centered μ h) / c := by
    rw [le_div_iff₀ hc0]; linarith
  have h2 : (2 / c - 1) * wInner μ (centered μ h) (centered μ h) =
      2 * (wInner μ (centered μ h) (centered μ h) / c) -
        wInner μ (centered μ h) (centered μ h) := by ring
  rw [sigma2, h2]
  linarith

/-- **S106d, (12.31).** `Σ_{s,u<t} γ_{|s−u|} ≤ 2·t·‖f‖²/c`. -/
theorem RevChain.statSum_le_poincare (hP : RevChain P μ)
    (hg : SolvesPoisson P μ (centered μ h) g) {c : ℝ} (hc : Poincare (flow μ P) μ c)
    (hc0 : 0 < c) (t : ℕ) :
    statSum P μ h t ≤ 2 * t * wInner μ (centered μ h) (centered μ h) / c := by
  rcases Nat.eq_zero_or_pos t with rfl | ht
  · simp [statSum]
  have hS := hP.statSum_le hg ht
  have hA := hP.inner_fg_le hg hc
  have hc2 : c * wInner μ (centered μ h) (centered μ h) ≤
      2 * wInner μ (centered μ h) (centered μ h) := by
    have := hP.poincare_var_le hc h
    rwa [← wInner_centered hP.mu_sum] at this
  have hF0 := wInner_self_nonneg hP.mu_nonneg (centered μ h)
  have ht1 : (1 : ℝ) ≤ t := by exact_mod_cast ht
  rw [sigma2] at hS
  rw [le_div_iff₀ hc0]
  have p1 := mul_le_mul_of_nonneg_left hS hc0.le
  have p2 := mul_le_mul_of_nonneg_left hA (sub_nonneg.2 ht1)
  have p3 := mul_nonneg (sub_nonneg.2 ht1) (mul_nonneg hc0.le hF0)
  nlinarith

/-- A stationary start: `Σ_x μ(x)·M_x(a, b) = γ_{b−a}`. -/
theorem stationary_moment2 (hstat : ∀ y, ∑ x, μ x * P x y = μ y) (a b : ℕ) :
    ∑ x, μ x * moment2 P μ h x a b = autocov P μ h (b - a) := by
  unfold moment2 autocov
  calc ∑ x, μ x * ∑ y, (P ^ a) x y * centered μ h y *
        ∑ z, (P ^ (b - a)) y z * centered μ h z
      = ∑ x, ∑ y, μ x * (P ^ a) x y *
          (centered μ h y * ∑ z, (P ^ (b - a)) y z * centered μ h z) :=
        sum_congr rfl fun x _ => by
          rw [mul_sum]
          exact sum_congr rfl fun y _ => by ring
    _ = ∑ y, ∑ x, μ x * (P ^ a) x y *
          (centered μ h y * ∑ z, (P ^ (b - a)) y z * centered μ h z) := sum_comm
    _ = ∑ y, μ y * centered μ h y * ∑ z, (P ^ (b - a)) y z * centered μ h z :=
        sum_congr rfl fun y _ => by
          rw [← sum_mul, matPow_stationary hstat a y]
          ring

/-- **The stationary chain's mean-square error** in S102's matrix form is
`Σ_{s,u<t} γ_{|s−u|}/t²`. -/
theorem stationary_mse (hstat : ∀ y, ∑ x, μ x * P x y = μ y) (t : ℕ) :
    ∑ x, μ x * mseMatrix P μ h x t = statSum P μ h t / t ^ 2 := by
  unfold mseMatrix statSum
  simp only [mul_div_assoc', ← sum_div]
  congr 1
  simp only [mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun s _ => ?_
  rw [sum_comm]
  exact sum_congr rfl fun u _ => stationary_moment2 hstat _ _

/-- **S106d, the draws.** The mean-square error of the average of `t ≥ 1` draws of the stationary
chain is at most `2·Var_μ(h)/(c·t)`. -/
theorem RevChain.stationary_mse_le (hP : RevChain P μ)
    (hg : SolvesPoisson P μ (centered μ h) g) {c : ℝ} (hc : Poincare (flow μ P) μ c)
    (hc0 : 0 < c) {t : ℕ} (ht : 1 ≤ t) :
    ∑ x, μ x * mseMatrix P μ h x t ≤ 2 * variance μ h / (c * t) := by
  have htpos : (0 : ℝ) < t := by exact_mod_cast ht
  rw [stationary_mse hP.stationary, div_le_div_iff₀ (by positivity) (by positivity)]
  have := hP.statSum_le_poincare hg hc hc0 t
  rw [wInner_centered hP.mu_sum, le_div_iff₀ hc0] at this
  nlinarith

/-! ### S106e: a floor -/

omit [DecidableEq X] in
/-- **S106e.** When `ℰ(f) > 0`, `σ² ≥ ‖f‖²·(2·‖f‖²/ℰ(f) − 1)`, by the Cauchy–Schwarz inequality
for the two-function form. -/
theorem RevChain.sigma2_floor (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    (hE : 0 < dirichletForm (flow μ P) (centered μ h)) :
    wInner μ (centered μ h) (centered μ h) *
        (2 * wInner μ (centered μ h) (centered μ h) / dirichletForm (flow μ P) (centered μ h) - 1)
      ≤ sigma2 μ (centered μ h) g := by
  set f := centered μ h with hfdef
  set E := dirichletForm (flow μ P) f
  set F := wInner μ f f
  have hEg : dirichletForm (flow μ P) g = wInner μ f g := by
    rw [form_eq_pair, hP.pair_eq, wInner_poisson_left hP.mu_nonneg hg]
  have hpair : dirichletPair (flow μ P) g f = F := by
    rw [hP.pair_eq, wInner_comm μ g f, wInner_comm μ (P.mulVec g) f,
      ← wInner_poisson_right hP.mu_nonneg hg f]
  have hq := form_nonneg (Q := flow μ P)
    (fun x y _ => mul_nonneg (hP.mu_nonneg x) (hP.nonneg x y)) (fun x => g x - F / E * f x)
  rw [form_sub_smul, hEg, hpair] at hq
  have e1 : (F / E) ^ 2 * E = F ^ 2 / E := by field_simp
  have e2 : F * (2 * F / E - 1) = 2 * (F ^ 2 / E) - F := by ring
  have e3 : 2 * (F / E) * F = 2 * (F ^ 2 / E) := by ring
  rw [sigma2, e2]
  linarith

/-- **S106e at an indicator.** `σ² ≥ μ(S)·μ(Sᶜ)·(2·μ(S)·μ(Sᶜ)/Q(S, Sᶜ) − 1)`. -/
theorem RevChain.sigma2_floor_ind (hP : RevChain P μ) {S : Finset X}
    (hg : SolvesPoisson P μ (centered μ (ind S)) g) (hcut : 0 < cut (flow μ P) S Sᶜ) :
    mass μ S * mass μ Sᶜ * (2 * (mass μ S * mass μ Sᶜ) / cut (flow μ P) S Sᶜ - 1) ≤
      sigma2 μ (centered μ (ind S)) g := by
  have hF : wInner μ (centered μ (ind S)) (centered μ (ind S)) = mass μ S * mass μ Sᶜ := by
    rw [wInner_centered hP.mu_sum, variance_ind hP.mu_sum]
  have hE : dirichletForm (flow μ P) (centered μ (ind S)) = cut (flow μ P) S Sᶜ := by
    rw [form_centered, form_ind_symm (flow_symm hP.reversible)]
  have := hP.sigma2_floor hg (by rw [hE]; exact hcut)
  rwa [hF, hE] at this

/-! ### S106f: a solution exists, and `σ²` is S102e's variance -/

/-- `g(x) = Σ_{k≥0} (Pᵏf)(x)`. -/
noncomputable def poissonSeries (P : Matrix X X ℝ) (μ h : X → ℝ) (x : X) : ℝ :=
  ∑' k, (P ^ k).mulVec (centered μ h) x

variable {A : Set X} {r₀ : ℕ} {ρ G : ℝ}

theorem series_summable (hb : MixingBound P μ A r₀ ρ) (hh : ∀ y, |h y| ≤ G) {x : X} (hx : x ∈ A) :
    Summable fun k => (P ^ k).mulVec (centered μ h) x :=
  summable_abs_iff.1 (Summable.of_nonneg_of_le (fun _ => abs_nonneg _)
    (fun k => centered_time hb hh hx k)
    ((summable_pow_div hb.r_pos hb.rho_nonneg hb.rho_lt).mul_left (2 * G)))

/-- **S106f, existence.** Under `MixingBound` on a set `A` that carries `μ`, the series solves the
Poisson equation. -/
theorem poissonSeries_solves (hb : MixingBound P μ A r₀ ρ) (hh : ∀ y, |h y| ≤ G)
    (hμA : ∀ x, x ∉ A → μ x = 0) :
    SolvesPoisson P μ (centered μ h) (poissonSeries P μ h) := by
  intro x hx0
  have hx : x ∈ A := by
    by_contra hxA
    rw [hμA x hxA] at hx0
    exact lt_irrefl _ hx0
  have hsum : ∀ y, Summable fun k => P x y * (P ^ k).mulVec (centered μ h) y := by
    intro y
    by_cases hxy : P x y = 0
    · simp [hxy]
    · exact (series_summable hb hh (hb.closed x hx y hxy)).mul_left (P x y)
  have hPg : P.mulVec (poissonSeries P μ h) x =
      ∑' k, (P ^ (k + 1)).mulVec (centered μ h) x := by
    calc P.mulVec (poissonSeries P μ h) x
        = ∑ y, P x y * ∑' k, (P ^ k).mulVec (centered μ h) y := rfl
      _ = ∑ y, ∑' k, P x y * (P ^ k).mulVec (centered μ h) y :=
          sum_congr rfl fun y _ => tsum_mul_left.symm
      _ = ∑' k, ∑ y, P x y * (P ^ k).mulVec (centered μ h) y :=
          (Summable.tsum_finsetSum fun y _ => hsum y).symm
      _ = ∑' k, (P ^ (k + 1)).mulVec (centered μ h) x := tsum_congr fun k => by
          change P.mulVec ((P ^ k).mulVec (centered μ h)) x = _
          rw [Matrix.mulVec_mulVec, ← pow_succ']
  have h0 : poissonSeries P μ h x = (P ^ 0).mulVec (centered μ h) x +
      ∑' k, (P ^ (k + 1)).mulVec (centered μ h) x :=
    (series_summable hb hh hx).tsum_eq_zero_add
  rw [hPg, h0, pow_zero, Matrix.one_mulVec]
  ring

/-- **S106f, the variance.** With the series, `σ² = γ₀ + 2·Σ_{k≥1} γ_k`, S102e's quantity. -/
theorem poissonSeries_sigma2 (hb : MixingBound P μ A r₀ ρ) (hh : ∀ y, |h y| ≤ G)
    (hμA : ∀ x, x ∉ A → μ x = 0) :
    sigma2 μ (centered μ h) (poissonSeries P μ h) =
      autocov P μ h 0 + 2 * ∑' k, autocov P μ h (k + 1) := by
  have hs : ∀ x, Summable fun k =>
      μ x * centered μ h x * (P ^ k).mulVec (centered μ h) x := by
    intro x
    by_cases hxA : x ∈ A
    · exact (series_summable hb hh hxA).mul_left _
    · simp [hμA x hxA]
  have hfg : wInner μ (centered μ h) (poissonSeries P μ h) = ∑' k, autocov P μ h k := by
    calc wInner μ (centered μ h) (poissonSeries P μ h)
        = ∑ x, ∑' k, μ x * centered μ h x * (P ^ k).mulVec (centered μ h) x :=
          sum_congr rfl fun x _ => tsum_mul_left.symm
      _ = ∑' k, ∑ x, μ x * centered μ h x * (P ^ k).mulVec (centered μ h) x :=
          (Summable.tsum_finsetSum fun x _ => hs x).symm
      _ = ∑' k, autocov P μ h k := tsum_congr fun k => rfl
  have hγ : Summable fun k => autocov P μ h k :=
    summable_abs_iff.1 (autocov_summable hb hh hμA)
  rw [sigma2, hfg, hγ.tsum_eq_zero_add, ← autocov_zero P μ h]
  ring

/-- **S106f with a Poincaré constant.** Under both hypotheses, the asymptotic variance of S102e is
at most `(2/c − 1)·Var_μ(h)`. -/
theorem RevChain.asymptotic_variance_le_poincare (hP : RevChain P μ)
    (hb : MixingBound P μ A r₀ ρ) (hh : ∀ y, |h y| ≤ G) (hμA : ∀ x, x ∉ A → μ x = 0) {c : ℝ}
    (hc : Poincare (flow μ P) μ c) (hc0 : 0 < c) :
    autocov P μ h 0 + 2 * ∑' k, autocov P μ h (k + 1) ≤ (2 / c - 1) * variance μ h := by
  rw [← poissonSeries_sigma2 hb hh hμA, ← wInner_centered hP.mu_sum]
  exact hP.sigma2_le (poissonSeries_solves hb hh hμA) hc hc0

omit [DecidableEq X] in
/-- `μ(Pv) = μ(v)`. -/
theorem RevChain.mean_mulVec (hP : RevChain P μ) (v : X → ℝ) : mean μ (P.mulVec v) = mean μ v := by
  simp only [mean, mulVec_eq_sum, mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun y _ => ?_
  rw [← hP.stationary y, sum_mul]
  exact sum_congr rfl fun x _ => by ring

omit [DecidableEq X] in
theorem mean_add (μ u v : X → ℝ) : mean μ (u + v) = mean μ u + mean μ v := by
  simp only [mean, Pi.add_apply, mul_add, sum_add_distrib]

omit [DecidableEq X] in
theorem mean_smul (μ u : X → ℝ) (a : ℝ) : mean μ (a • u) = a * mean μ u := by
  simp only [mean, Pi.smul_apply, smul_eq_mul, mul_sum]
  exact sum_congr rfl fun y _ => by ring

omit [DecidableEq X] in
/-- **S106f from `c > 0` alone.** When `μ` is positive everywhere, a positive Poincaré constant
makes `I − P` injective on the functions of mean zero, so every `f` of mean zero has a solution. -/
theorem RevChain.exists_poisson (hP : RevChain P μ) (hμpos : ∀ x, 0 < μ x) {c : ℝ}
    (hc : Poincare (flow μ P) μ c) (hc0 : 0 < c) {f : X → ℝ} (hf : mean μ f = 0) :
    ∃ g, SolvesPoisson P μ f g := by
  let T : (X → ℝ) →ₗ[ℝ] (X → ℝ) :=
    { toFun := fun u x => u x - P.mulVec u x + mean μ u
      map_add' := fun u v => by
        funext x
        simp only [Matrix.mulVec_add, mean_add, Pi.add_apply]
        ring
      map_smul' := fun a u => by
        funext x
        simp only [Matrix.mulVec_smul, mean_smul, Pi.smul_apply, smul_eq_mul, RingHom.id_apply]
        ring }
  have hT : ∀ u x, T u x = u x - P.mulVec u x + mean μ u := fun _ _ => rfl
  have hmeanT : ∀ u, mean μ (T u) = mean μ u := by
    intro u
    have e : T u = u - P.mulVec u + fun _ => mean μ u := by
      funext x; simp only [hT, Pi.add_apply, Pi.sub_apply]
    rw [e, mean_add, sub_eq_add_neg, mean_add, ← neg_one_smul ℝ (P.mulVec u), mean_smul,
      hP.mean_mulVec]
    simp only [mean, ← sum_mul, hP.mu_sum, one_mul]
    ring
  have hinj : Function.Injective T := by
    rw [← LinearMap.ker_eq_bot, LinearMap.ker_eq_bot']
    intro u hu
    have hm : mean μ u = 0 := by rw [← hmeanT u, hu]; simp [mean]
    have hPu : ∀ x, P.mulVec u x = u x := fun x => by
      have := congrFun hu x
      rw [hT, hm] at this
      simp only [Pi.zero_apply] at this
      linarith
    have hE : dirichletForm (flow μ P) u = 0 := by
      rw [hP.form_eq]
      have : P.mulVec u = u := funext hPu
      rw [this, sub_self]
    have hV : variance μ u ≤ 0 := by
      have := hc.2 u
      rw [hE] at this
      exact nonpos_of_mul_nonpos_right this hc0 |>.trans_eq rfl
    have hW : wInner μ u u = 0 := by
      have h1 : variance μ u = wInner μ u u := by rw [variance, hm]; ring
      linarith [wInner_self_nonneg hP.mu_nonneg u]
    funext x
    have hx := (sum_eq_zero_iff_of_nonneg fun y _ => by
      rw [mul_assoc]; exact mul_nonneg (hP.mu_nonneg y) (mul_self_nonneg (u y))).1 hW x
      (mem_univ x)
    rw [mul_assoc] at hx
    rcases mul_eq_zero.1 hx with h0 | h0
    · exact absurd h0 (hμpos x).ne'
    · exact mul_self_eq_zero.1 h0
  obtain ⟨g, hg⟩ := (LinearMap.injective_iff_surjective.1 hinj) f
  have hmg : mean μ g = 0 := by rw [← hmeanT g, hg, hf]
  refine ⟨g, fun x _ => ?_⟩
  have := congrFun hg x
  rw [hT, hmg, add_zero] at this
  exact this

/-! ### S106g: from a start, after a burn-in -/

/-- The Markov property in matrix form: `M_x(r + a, r + b) = Σ_w Pʳ(x, w)·M_w(a, b)`. -/
theorem moment2_shift (x : X) (r a b : ℕ) :
    moment2 P μ h x (r + a) (r + b) = ∑ w, (P ^ r) x w * moment2 P μ h w a b := by
  unfold moment2
  rw [Nat.add_sub_add_left]
  calc ∑ y, (P ^ (r + a)) x y * centered μ h y * ∑ z, (P ^ (b - a)) y z * centered μ h z
      = ∑ y, ∑ w, (P ^ r) x w * ((P ^ a) w y * centered μ h y *
          ∑ z, (P ^ (b - a)) y z * centered μ h z) :=
        sum_congr rfl fun y _ => by
          rw [pow_add, Matrix.mul_apply, sum_mul, sum_mul]
          exact sum_congr rfl fun w _ => by ring
    _ = ∑ w, ∑ y, (P ^ r) x w * ((P ^ a) w y * centered μ h y *
          ∑ z, (P ^ (b - a)) y z * centered μ h z) := sum_comm
    _ = _ := sum_congr rfl fun w _ => (mul_sum _ _ _).symm

theorem RevChain.abs_moment2_le (hP : RevChain P μ) (hh : ∀ y, |h y| ≤ G) (w : X) (a b : ℕ) :
    |moment2 P μ h w a b| ≤ 4 * G ^ 2 := by
  have hG : 0 ≤ G := (abs_nonneg _).trans (hh w)
  have hf : ∀ y, |centered μ h y| ≤ 2 * G := abs_centered_le hP.mu_nonneg hP.mu_sum hh
  have hrow := matPow_row_sum hP.row_sum
  have hnn := matPow_nonneg hP.nonneg
  have hS : ∀ y, |∑ z, (P ^ (b - a)) y z * centered μ h z| ≤ 2 * G := fun y =>
    calc _ ≤ ∑ z, (P ^ (b - a)) y z * (2 * G) :=
          (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun z _ => by
            rw [abs_mul, abs_of_nonneg (hnn _ y z)]
            exact mul_le_mul_of_nonneg_left (hf z) (hnn _ y z))
      _ = 2 * G := by rw [← sum_mul, hrow, one_mul]
  unfold moment2
  calc _ ≤ ∑ y, (P ^ a) w y * (2 * G * (2 * G)) :=
        (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun y _ => by
          rw [abs_mul, abs_mul, abs_of_nonneg (hnn _ w y), mul_assoc]
          exact mul_le_mul_of_nonneg_left
            (mul_le_mul (hf y) (hS y) (abs_nonneg _) (by linarith)) (hnn _ w y))
    _ = 4 * G ^ 2 := by rw [← sum_mul, hrow, one_mul]; ring

/-- The double sum of two-time moments from `x` after a burn-in `r` is the stationary one plus at
most `t²·4G²·Σ_y |Pʳ(x, y) − μ(y)|`. -/
theorem RevChain.burnin_le (hP : RevChain P μ) (hh : ∀ y, |h y| ≤ G) (x : X) (r t : ℕ) :
    ∑ s ∈ range t, ∑ u ∈ range t, moment2 P μ h x (r + min s u) (r + max s u) ≤
      statSum P μ h t + t ^ 2 * (4 * G ^ 2 * ∑ y, |(P ^ r) x y - μ y|) := by
  have key : ∀ s u, moment2 P μ h x (r + min s u) (r + max s u) ≤
      autocov P μ h (max s u - min s u) + 4 * G ^ 2 * ∑ y, |(P ^ r) x y - μ y| := by
    intro s u
    rw [moment2_shift, ← stationary_moment2 hP.stationary (min s u) (max s u),
      ← sub_le_iff_le_add', ← sum_sub_distrib, mul_sum]
    refine sum_le_sum fun w _ => ?_
    have hm := hP.abs_moment2_le hh w (min s u) (max s u)
    calc (P ^ r) x w * moment2 P μ h w (min s u) (max s u) -
          μ w * moment2 P μ h w (min s u) (max s u)
        = ((P ^ r) x w - μ w) * moment2 P μ h w (min s u) (max s u) := by ring
      _ ≤ |((P ^ r) x w - μ w) * moment2 P μ h w (min s u) (max s u)| := le_abs_self _
      _ = |(P ^ r) x w - μ w| * |moment2 P μ h w (min s u) (max s u)| := abs_mul _ _
      _ ≤ |(P ^ r) x w - μ w| * (4 * G ^ 2) := mul_le_mul_of_nonneg_left hm (abs_nonneg _)
      _ = 4 * G ^ 2 * |(P ^ r) x w - μ w| := by ring
  calc _ ≤ ∑ s ∈ range t, ∑ u ∈ range t,
        (autocov P μ h (max s u - min s u) + 4 * G ^ 2 * ∑ y, |(P ^ r) x y - μ y|) :=
        sum_le_sum fun s _ => sum_le_sum fun u _ => key s u
    _ = _ := by
        simp only [sum_add_distrib, sum_const, card_range, nsmul_eq_mul, statSum]
        ring

/-- **S106g** (Theorem 12.21 in mean square). From any state `x`, after a burn-in `r`, the
mean-square error of the average of `t ≥ 1` states in S102's matrix form is at most
`2·Var_μ(h)/(c·t) + 4·G²·Σ_y |Pʳ(x, y) − μ(y)|`. -/
theorem RevChain.burnin_mse_le (hP : RevChain P μ) (hg : SolvesPoisson P μ (centered μ h) g)
    {c : ℝ} (hc : Poincare (flow μ P) μ c) (hc0 : 0 < c) (hh : ∀ y, |h y| ≤ G) (x : X)
    (r : ℕ) {t : ℕ} (ht : 1 ≤ t) :
    (∑ s ∈ range t, ∑ u ∈ range t, moment2 P μ h x (r + min s u) (r + max s u)) / t ^ 2 ≤
      2 * variance μ h / (c * t) + 4 * G ^ 2 * ∑ y, |(P ^ r) x y - μ y| := by
  have h1 := hP.burnin_le hh x r t
  have h2 := hP.statSum_le_poincare hg hc hc0 t
  rw [wInner_centered hP.mu_sum] at h2
  have htpos : (0 : ℝ) < t := by exact_mod_cast ht
  rw [div_le_iff₀ (by positivity)]
  have e : (2 * variance μ h / (c * t) + 4 * G ^ 2 * ∑ y, |(P ^ r) x y - μ y|) * t ^ 2 =
      2 * t * variance μ h / c + t ^ 2 * (4 * G ^ 2 * ∑ y, |(P ^ r) x y - μ y|) := by
    field_simp
  rw [e]
  linarith

/-- **S106g under `MixingBound`.** From `x ∈ A`, the burn-in term is at most `8·G²·ρ^⌊r/r₀⌋`. -/
theorem RevChain.burnin_mse_le_mixing (hP : RevChain P μ)
    (hg : SolvesPoisson P μ (centered μ h) g) {c : ℝ} (hc : Poincare (flow μ P) μ c)
    (hc0 : 0 < c) (hh : ∀ y, |h y| ≤ G) (hb : MixingBound P μ A r₀ ρ) {x : X} (hx : x ∈ A)
    (r : ℕ) {t : ℕ} (ht : 1 ≤ t) :
    (∑ s ∈ range t, ∑ u ∈ range t, moment2 P μ h x (r + min s u) (r + max s u)) / t ^ 2 ≤
      2 * variance μ h / (c * t) + 8 * G ^ 2 * ρ ^ (r / r₀) := by
  have h1 := hP.burnin_mse_le hg hc hc0 hh x r ht
  have h2 := hb.bound x hx r
  have hG2 : 0 ≤ 4 * G ^ 2 := by positivity
  nlinarith [mul_le_mul_of_nonneg_left h2 hG2]

end Chain

/-! ### S106h: S99b's chain -/

section Instance

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {π : Finset C → ℝ} {w : J → Finset C → ℝ} {q : J → Finset C → Finset C → ℝ} {rev : J → J}
  {F : Set (Finset C)} {b d : J}

/-- S99b's chain under its normalized target is a `RevChain`. -/
theorem ReachHyp.revChain (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (h0 : ∅ ∈ F) : RevChain (kernelMatrix π w q rev) (fun s => π s / ∑ v, π v) := by
  have hf := h.flow_facts hrev h0
  exact ⟨h.kernel_nonneg, fun x => moveKernel_row_sum x, hf.1, hf.2.1, hf.2.2.2.2⟩

/-- **S106h.** On S99b's chain with `|C| ≥ 1`, `q₀` as in S105c and an event `E`: the share of `t`
stationary draws in `E` is within mean square `4·|C|·μ(E)·(1 − μ(E))/(q₀·t)` of `μ(E)`, which is at
most `|C|/(q₀·t)`; and from an admitted start after a burn-in `r`, within that plus
`8·(1 − δ)^⌊r/(2·|C| + 1)⌋`, `δ` from S99b. -/
theorem ReachHyp.share_poincare (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (hstay : 0 < kernelMatrix π w q rev ∅ ∅) (h0 : ∅ ∈ F) (hC : 0 < Fintype.card C)
    (μ : Finset C → ℝ) (hμ : μ = fun s => π s / ∑ v, π v) {q₀ : ℝ} (hq₀ : 0 < q₀)
    (hq : ∀ s ∈ F, ∀ x ∈ s, q₀ ≤ flow μ (kernelMatrix π w q rev) s (s.erase x)) :
    ∃ δ > 0, ∀ (E : Finset (Finset C)) (t : ℕ), 1 ≤ t →
      ∑ s, μ s * mseMatrix (kernelMatrix π w q rev) μ (ind E) s t ≤
          4 * Fintype.card C * (mass μ E * mass μ Eᶜ) / (q₀ * t) ∧
        4 * Fintype.card C * (mass μ E * mass μ Eᶜ) / (q₀ * t) ≤ Fintype.card C / (q₀ * t) ∧
        ∀ s ∈ F, ∀ r : ℕ,
          (∑ a ∈ range t, ∑ u ∈ range t,
              moment2 (kernelMatrix π w q rev) μ (ind E) s (r + min a u) (r + max a u)) / t ^ 2 ≤
            4 * Fintype.card C * (mass μ E * mass μ Eᶜ) / (q₀ * t) +
              8 * (1 - δ) ^ (r / (2 * Fintype.card C + 1)) := by
  subst hμ
  have hP := h.revChain hrev h0
  obtain ⟨δ, hδ, hb⟩ := h.mixingBound hrev hstay h0
  have hμF : ∀ x, x ∉ F → π x / ∑ v, π v = 0 := fun x hx => by
    have : π x = 0 := le_antisymm (not_lt.1 fun h' => hx ((h.target_pos x).1 h'))
      (h.target_nonneg x)
    rw [this, zero_div]
  have hc := h.q0_poincare_const hrev h0 hq₀ hq
  have hCr : (0 : ℝ) < Fintype.card C := by exact_mod_cast hC
  have hc0 : 0 < q₀ / (2 * Fintype.card C) := by positivity
  refine ⟨δ, hδ, fun E t ht => ?_⟩
  have hh : ∀ y, |ind E y| ≤ 1 := fun y => by unfold ind; split_ifs <;> norm_num
  have hg := poissonSeries_solves hb hh hμF
  have htpos : (0 : ℝ) < t := by exact_mod_cast ht
  have hvar : variance (fun s => π s / ∑ v, π v) (ind E) =
      mass (fun s => π s / ∑ v, π v) E * mass (fun s => π s / ∑ v, π v) Eᶜ :=
    variance_ind hP.mu_sum E
  have hconst : 2 * variance (fun s => π s / ∑ v, π v) (ind E) /
      (q₀ / (2 * Fintype.card C) * t) =
      4 * Fintype.card C * (mass (fun s => π s / ∑ v, π v) E *
        mass (fun s => π s / ∑ v, π v) Eᶜ) / (q₀ * t) := by
    rw [hvar]; field_simp; ring
  refine ⟨?_, ?_, fun s hs r => ?_⟩
  · rw [← hconst]
    exact hP.stationary_mse_le hg hc hc0 ht
  · have hm0 : 0 ≤ mass (fun s => π s / ∑ v, π v) E := sum_nonneg fun x _ => hP.mu_nonneg x
    rw [mass_compl hP.mu_sum]
    rw [div_le_div_iff_of_pos_right (by positivity)]
    nlinarith [sq_nonneg (mass (fun s => π s / ∑ v, π v) E - 1 / 2)]
  · have := hP.burnin_mse_le_mixing hg hc hc0 hh hb hs r ht
    rw [hconst] at this
    simpa using this

end Instance

/-! ### The witness: the two-state kernel of S104 -/

section Two

variable {a b : ℝ}

theorem two_revChain (ha : 0 < a) (hb : 0 < b) (ha1 : a ≤ 1) (hb1 : b ≤ 1) :
    RevChain (twoKernel a b) (twoLaw a b) :=
  ⟨twoKernel_nonneg ha.le hb.le ha1 hb1, twoKernel_stochastic, twoLaw_nonneg ha.le hb.le,
    twoLaw_sum (by linarith), twoLaw_reversible⟩

theorem two_centered_rel (hab : 0 < a + b) (h : Fin 2 → ℝ) :
    b * centered (twoLaw a b) h 0 + a * centered (twoLaw a b) h 1 = 0 := by
  have hne : a + b ≠ 0 := hab.ne'
  simp [centered, mean, twoLaw, Fin.sum_univ_two]
  field_simp
  ring

/-- On functions of mean zero the two-state kernel multiplies by `1 − a − b`. -/
theorem two_mulVec_centered (hab : 0 < a + b) (h : Fin 2 → ℝ) :
    (twoKernel a b).mulVec (centered (twoLaw a b) h) =
      fun x => (1 - a - b) * centered (twoLaw a b) h x := by
  have := two_centered_rel hab h
  funext x
  fin_cases x <;> simp [twoKernel, mulVec_eq_sum, Fin.sum_univ_two] <;> linarith

theorem two_pow_centered (hab : 0 < a + b) (h : Fin 2 → ℝ) : ∀ k : ℕ,
    (twoKernel a b ^ k).mulVec (centered (twoLaw a b) h) =
      fun x => (1 - a - b) ^ k * centered (twoLaw a b) h x
  | 0 => by funext x; simp
  | k + 1 => by
      rw [pow_succ', ← Matrix.mulVec_mulVec, two_pow_centered hab h k]
      have e : (fun x => (1 - a - b) ^ k * centered (twoLaw a b) h x) =
          (1 - a - b) ^ k • centered (twoLaw a b) h := rfl
      rw [e, Matrix.mulVec_smul, two_mulVec_centered hab h]
      funext x
      simp only [Pi.smul_apply, smul_eq_mul]
      ring

/-- `γ_k = ‖f‖²·(1 − a − b)ᵏ`. -/
theorem two_autocov (hab : 0 < a + b) (h : Fin 2 → ℝ) (k : ℕ) :
    autocov (twoKernel a b) (twoLaw a b) h k =
      (1 - a - b) ^ k *
        wInner (twoLaw a b) (centered (twoLaw a b) h) (centered (twoLaw a b) h) := by
  rw [autocov_eq, two_pow_centered hab h k]
  simp only [wInner, mul_sum]
  exact sum_congr rfl fun x _ => by ring

/-- `g = f/(a + b)` solves the Poisson equation. -/
theorem two_poisson (hab : 0 < a + b) (h : Fin 2 → ℝ) :
    SolvesPoisson (twoKernel a b) (twoLaw a b) (centered (twoLaw a b) h)
      (fun x => centered (twoLaw a b) h x / (a + b)) := by
  intro x _
  have hne : a + b ≠ 0 := hab.ne'
  have e : (fun x => centered (twoLaw a b) h x / (a + b)) =
      (1 / (a + b)) • centered (twoLaw a b) h := by
    funext y; simp only [Pi.smul_apply, smul_eq_mul]; ring
  rw [e, Matrix.mulVec_smul, two_mulVec_centered hab h]
  simp only [Pi.smul_apply, smul_eq_mul]
  field_simp
  ring

/-- `σ² = (2/(a + b) − 1)·‖f‖²`: (d)'s bound with `c = a + b`, attained. -/
theorem two_sigma2 (h : Fin 2 → ℝ) :
    sigma2 (twoLaw a b) (centered (twoLaw a b) h) (fun x => centered (twoLaw a b) h x / (a + b)) =
      (2 / (a + b) - 1) *
        wInner (twoLaw a b) (centered (twoLaw a b) h) (centered (twoLaw a b) h) := by
  have e : wInner (twoLaw a b) (centered (twoLaw a b) h)
      (fun x => centered (twoLaw a b) h x / (a + b)) =
      wInner (twoLaw a b) (centered (twoLaw a b) h) (centered (twoLaw a b) h) / (a + b) := by
    simp only [wInner, sum_div]
    exact sum_congr rfl fun x _ => by ring
  rw [sigma2, e]
  ring

/-- **S106's witness.** On the two-state kernel, (e)'s floor is attained too: with `ℰ(f) > 0`,
`‖f‖²·(2·‖f‖²/ℰ(f) − 1) = σ²`. -/
theorem two_floor (hab : 0 < a + b) (h : Fin 2 → ℝ)
    (hF : 0 < wInner (twoLaw a b) (centered (twoLaw a b) h) (centered (twoLaw a b) h)) :
    wInner (twoLaw a b) (centered (twoLaw a b) h) (centered (twoLaw a b) h) *
        (2 * wInner (twoLaw a b) (centered (twoLaw a b) h) (centered (twoLaw a b) h) /
          dirichletForm (flow (twoLaw a b) (twoKernel a b)) (centered (twoLaw a b) h) - 1) =
      sigma2 (twoLaw a b) (centered (twoLaw a b) h)
        (fun x => centered (twoLaw a b) h x / (a + b)) := by
  have hne : a + b ≠ 0 := hab.ne'
  have hvar : variance (twoLaw a b) (centered (twoLaw a b) h) =
      wInner (twoLaw a b) (centered (twoLaw a b) h) (centered (twoLaw a b) h) := by
    rw [variance, mean_centered (twoLaw_sum hab)]
    ring
  have hE := two_poincare_eq hab (centered (twoLaw a b) h)
  rw [hvar] at hE
  rw [← hE, two_sigma2 h]
  field_simp

end Two

end ReversibleJump
