import Enthymemata.ReversibleJump.EigenLowerBound

/-!
# The gap is an eigenvalue (S116), and it bounds mixing from below (S119d)

Statement S116 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, after Levin and
Peres, Lemma 13.7 and Remark 13.8, for a chain `RevChain P μ` with `μ` positive everywhere and two
states at least. The form is minimized over the mean-zero functions of unit norm, a compact set;
the minimum is the largest Poincaré constant `c*`, and a minimizer is an eigenfunction for `1 − c*`.
No spectral decomposition is used.

* `unitSphere_compact`, `unitSphere_nonempty`, `RevChain.exists_gap` (S116a).
* `RevChain.gap_eigen` (S116b): a mean-zero function attaining `ℰ(f) = c·‖f‖²` for a Poincaré
  constant `c` has `Pf = (1 − c)·f`.
* `RevChain.eigen_le_gap` (S116c): every eigenvalue `λ ≠ 1` has a mean-zero eigenfunction and
  `λ ≤ 1 − c*`.
* `RevChain.gap_pos_iff` (S116d): `c* > 0` exactly when every `g` with `Pg = g` is constant.
* `eigen_lower_of_mean`, `RevChain.gap_lower` (S119d): `(1 − c*)ᵗ ≤ Σ_y |Pᵗ(x, y) − μ(y)|` from
  some state, at every `t`.
* `two_gap`: the two-state kernel, `c* = a + b` with the eigenvalue `1 − a − b`.
-/

open Finset

namespace ReversibleJump

section Gap

variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ} {μ : X → ℝ}

omit [DecidableEq X] in
theorem form_mul_left (Q : X → X → ℝ) (a : ℝ) (w : X → ℝ) :
    dirichletForm Q (fun x => a * w x) = a ^ 2 * dirichletForm Q w := by
  unfold dirichletForm
  have e : ∀ x y, (a * w x - a * w y) ^ 2 * Q x y = a ^ 2 * ((w x - w y) ^ 2 * Q x y) :=
    fun x y => by ring
  simp only [e, ← mul_sum]
  ring

omit [DecidableEq X] in
theorem wInner_mul_left (μ : X → ℝ) (a : ℝ) (w : X → ℝ) :
    wInner μ (fun x => a * w x) (fun x => a * w x) = a ^ 2 * wInner μ w w := by
  simp only [wInner, mul_sum]
  exact sum_congr rfl fun x _ => by ring

omit [DecidableEq X] in
theorem mean_mul_left (μ : X → ℝ) (a : ℝ) (w : X → ℝ) :
    mean μ (fun x => a * w x) = a * mean μ w := by
  simp only [mean, mul_sum]
  exact sum_congr rfl fun x _ => by ring

omit [DecidableEq X] in
theorem continuous_mean (μ : X → ℝ) : Continuous fun f : X → ℝ => mean μ f := by
  change Continuous fun f : X → ℝ => ∑ y, μ y * f y
  exact continuous_finsetSum _ fun y _ => continuous_const.mul (continuous_apply y)

omit [DecidableEq X] in
theorem continuous_wInner_self (μ : X → ℝ) : Continuous fun f : X → ℝ => wInner μ f f := by
  change Continuous fun f : X → ℝ => ∑ y, μ y * f y * f y
  exact continuous_finsetSum _ fun y _ =>
    (continuous_const.mul (continuous_apply y)).mul (continuous_apply y)

omit [DecidableEq X] in
theorem continuous_form (Q : X → X → ℝ) : Continuous fun f : X → ℝ => dirichletForm Q f := by
  change Continuous fun f : X → ℝ => (1 / 2) * ∑ x, ∑ y, (f x - f y) ^ 2 * Q x y
  exact continuous_const.mul (continuous_finsetSum _ fun x _ => continuous_finsetSum _
    fun y _ => (((continuous_apply x).sub (continuous_apply y)).pow 2).mul continuous_const)

omit [DecidableEq X] in
/-- The mean-zero functions of unit norm form a compact set when `μ` is positive. -/
theorem unitSphere_compact (hμpos : ∀ x, 0 < μ x) :
    IsCompact {f : X → ℝ | mean μ f = 0 ∧ wInner μ f f = 1} := by
  refine Metric.isCompact_of_isClosed_isBounded
    ((isClosed_eq (continuous_mean μ) continuous_const).inter
      (isClosed_eq (continuous_wInner_self μ) continuous_const)) ?_
  rw [Metric.isBounded_iff_subset_closedBall 0]
  refine ⟨∑ x, Real.sqrt (1 / μ x), fun f hf => ?_⟩
  rw [mem_closedBall_zero_iff, pi_norm_le_iff_of_nonneg (by positivity)]
  intro x
  have hf1 : ∑ y, μ y * f y * f y = 1 := hf.2
  have hle : μ x * f x * f x ≤ 1 := by
    rw [← hf1]
    exact single_le_sum (f := fun y => μ y * f y * f y)
      (fun y _ => by rw [mul_assoc]; exact mul_nonneg (hμpos y).le (mul_self_nonneg _))
      (mem_univ x)
  have h2 : |f x| ≤ Real.sqrt (1 / μ x) := Real.abs_le_sqrt (by
    rw [le_div_iff₀ (hμpos x)]; nlinarith)
  rw [Real.norm_eq_abs]
  exact h2.trans (single_le_sum (f := fun y => Real.sqrt (1 / μ y))
    (fun y _ => Real.sqrt_nonneg _) (mem_univ x))

omit [DecidableEq X] in
/-- With two states, a mean-zero function of unit norm exists. -/
theorem unitSphere_nonempty (hμpos : ∀ x, 0 < μ x) {x₁ x₂ : X} (hne : x₁ ≠ x₂) :
    {f : X → ℝ | mean μ f = 0 ∧ wInner μ f f = 1}.Nonempty := by
  classical
  set N := 1 / μ x₁ + 1 / μ x₂ with hN
  have hNpos : 0 < N := by have := hμpos x₁; have := hμpos x₂; positivity
  set f₀ : X → ℝ := fun y => (if y = x₁ then 1 / μ x₁ else 0) - (if y = x₂ then 1 / μ x₂ else 0)
  have hm : ∀ y, μ y * f₀ y = (if y = x₁ then 1 else 0) - (if y = x₂ then 1 else 0) := fun y => by
    by_cases h1 : y = x₁
    · subst h1
      simp [f₀, hne, (hμpos y).ne']
    · by_cases h2 : y = x₂
      · subst h2
        simp [f₀, h1, (hμpos y).ne']
      · simp [f₀, h1, h2]
  have hq : ∀ y, μ y * f₀ y * f₀ y =
      (if y = x₁ then 1 / μ x₁ else 0) + (if y = x₂ then 1 / μ x₂ else 0) := fun y => by
    rw [hm]
    simp only [f₀]
    by_cases h1 : y = x₁
    · subst h1; simp [hne]
    · by_cases h2 : y = x₂
      · subst h2; simp [h1]
      · simp [h1, h2]
  have hmean : mean μ f₀ = 0 := by
    simp only [mean, hm, sum_sub_distrib, sum_ite_eq', mem_univ, if_true, sub_self]
  have hnorm : wInner μ f₀ f₀ = N := by
    simp only [wInner, hq, sum_add_distrib, sum_ite_eq', mem_univ, if_true]
    exact hN.symm
  refine ⟨fun y => (1 / Real.sqrt N) * f₀ y, ?_, ?_⟩
  · rw [mean_mul_left, hmean, mul_zero]
  · rw [wInner_mul_left, hnorm, div_pow, Real.sq_sqrt hNpos.le]
    field_simp

omit [DecidableEq X] in
/-- **S116a.** The Poincaré constants of `P`'s flow have a largest element `c*`, attained: some
mean-zero `f` of unit norm has `ℰ(f) = c*`. -/
theorem RevChain.exists_gap (hP : RevChain P μ) (hμpos : ∀ x, 0 < μ x) {x₁ x₂ : X}
    (hne : x₁ ≠ x₂) :
    ∃ c, IsGreatest {c | Poincare (flow μ P) μ c} c ∧
      ∃ f, mean μ f = 0 ∧ wInner μ f f = 1 ∧ dirichletForm (flow μ P) f = c := by
  obtain ⟨f, hfS, hmin⟩ := (unitSphere_compact hμpos).exists_isMinOn
    (unitSphere_nonempty hμpos hne) (continuous_form (flow μ P)).continuousOn
  have hQ0 : ∀ x y, x ≠ y → 0 ≤ flow μ P x y := fun x y _ =>
    mul_nonneg (hP.mu_nonneg x) (hP.nonneg x y)
  refine ⟨dirichletForm (flow μ P) f, ⟨⟨form_nonneg hQ0 f, fun g => ?_⟩, fun c hc => ?_⟩,
    f, hfS.1, hfS.2, rfl⟩
  · set w := centered μ g
    have hV : variance μ g = wInner μ w w := (wInner_centered hP.mu_sum g).symm
    have hE : dirichletForm (flow μ P) g = dirichletForm (flow μ P) w :=
      (form_centered (flow μ P) μ g).symm
    rw [hV, hE]
    have hV0 := wInner_self_nonneg hP.mu_nonneg w
    rcases hV0.eq_or_lt with h0 | h0
    · rw [← h0, mul_zero]
      exact form_nonneg hQ0 w
    · set a := 1 / Real.sqrt (wInner μ w w)
      have hu : (fun x => a * w x) ∈ {f : X → ℝ | mean μ f = 0 ∧ wInner μ f f = 1} := by
        refine ⟨by rw [mean_mul_left, mean_centered hP.mu_sum, mul_zero], ?_⟩
        rw [wInner_mul_left, div_pow, Real.sq_sqrt h0.le]
        field_simp
      have hm := hmin hu
      change dirichletForm (flow μ P) f ≤ dirichletForm (flow μ P) (fun x => a * w x) at hm
      rw [form_mul_left, div_pow, one_pow, Real.sq_sqrt h0.le] at hm
      calc dirichletForm (flow μ P) f * wInner μ w w
          ≤ (1 / wInner μ w w * dirichletForm (flow μ P) w) * wInner μ w w :=
            mul_le_mul_of_nonneg_right hm h0.le
        _ = dirichletForm (flow μ P) w := by field_simp
  · have h1 := hc.2 f
    have hvar : variance μ f = 1 := by rw [variance, hfS.1]; simp [hfS.2]
    rw [hvar, mul_one] at h1
    exact h1

omit [DecidableEq X] in
/-- **S116b.** If `c` is a Poincaré constant and a mean-zero `f` attains `ℰ(f) = c·‖f‖²`, then
`Pf = (1 − c)·f`: `ℰ(u) − c·‖u‖²` is nonnegative on the functions of mean zero and vanishes at `f`,
so its two-function form vanishes at `(f, u)` for every such `u`. -/
theorem RevChain.gap_eigen (hP : RevChain P μ) (hμpos : ∀ x, 0 < μ x) {c : ℝ}
    (hc : Poincare (flow μ P) μ c) {f : X → ℝ} (hf0 : mean μ f = 0)
    (hfE : dirichletForm (flow μ P) f = c * wInner μ f f) : P.mulVec f = (1 - c) • f := by
  classical
  have hq : ∀ v : X → ℝ, mean μ v = 0 → c * wInner μ v v ≤ dirichletForm (flow μ P) v :=
    fun v hv => by
      have := hc.2 v
      rwa [variance, hv, sq, mul_zero, sub_zero] at this
  -- the two-function form vanishes against every mean-zero `u`
  have hB : ∀ u : X → ℝ, mean μ u = 0 →
      dirichletPair (flow μ P) f u - c * wInner μ f u = 0 := by
    intro u hu
    set B := dirichletPair (flow μ P) f u - c * wInner μ f u
    set qu := dirichletForm (flow μ P) u - c * wInner μ u u
    have hqu : 0 ≤ qu := sub_nonneg.2 (hq u hu)
    have hs : ∀ s : ℝ, 0 ≤ -2 * s * B + s ^ 2 * qu := fun s => by
      have hmean : mean μ (fun x => f x - s * u x) = 0 := by
        simp only [mean, mul_sub, sum_sub_distrib]
        have h1 : ∑ y, μ y * f y = 0 := hf0
        have h2 : ∑ y, μ y * (s * u y) = s * mean μ u := by
          simp only [mean, mul_sum]; exact sum_congr rfl fun y _ => by ring
        rw [h1, h2, hu]; ring
      have h := hq _ hmean
      rw [form_sub_smul] at h
      have hw : wInner μ (fun x => f x - s * u x) (fun x => f x - s * u x) =
          wInner μ f f - 2 * s * wInner μ f u + s ^ 2 * wInner μ u u := by
        have := wInner_lin μ f u 1 (-s)
        simp only [one_mul, neg_mul] at this
        simp only [sub_eq_add_neg]
        rw [this]
        ring
      rw [hw, hfE] at h
      simp only [B, qu]
      nlinarith
    have h1 := hs (B / (qu + 1))
    have hpos : 0 < qu + 1 := by linarith
    have h2 : 0 ≤ -(B ^ 2 * (qu + 2)) := by
      have e2 : -2 * (B / (qu + 1)) * B + (B / (qu + 1)) ^ 2 * qu =
          -(B ^ 2 * (qu + 2)) / (qu + 1) ^ 2 := by
        field_simp
        ring
      rw [e2] at h1
      exact (div_nonneg_iff.1 h1).elim (fun h => h.1) fun h => by
        have := h.2
        nlinarith [sq_nonneg (qu + 1)]
    have hB2 : B ^ 2 = 0 := by nlinarith [sq_nonneg B]
    exact pow_eq_zero_iff (by norm_num) |>.1 hB2
  -- so `R = f − Pf − c·f` is orthogonal to every indicator less its mean
  funext x
  set R : X → ℝ := fun y => f y - P.mulVec f y - c * f y with hR
  have hRmean : ∑ y, μ y * R y = 0 := by
    have h1 : ∑ y, μ y * f y = 0 := hf0
    have h2 : ∑ y, μ y * P.mulVec f y = 0 := by
      have := hP.mean_mulVec f
      unfold mean at this
      rw [this, h1]
    simp only [hR, mul_sub, sum_sub_distrib, h1, h2]
    have h3 : ∑ y, μ y * (c * f y) = c * ∑ y, μ y * f y := by
      rw [mul_sum]; exact sum_congr rfl fun y _ => by ring
    rw [h3, h1]; ring
  set u : X → ℝ := fun y => (if y = x then 1 else 0) - μ x with hu
  have hu0 : mean μ u = 0 := by
    simp only [mean, hu, mul_sub, sum_sub_distrib, mul_ite, mul_one, mul_zero, sum_ite_eq',
      mem_univ, if_true, ← sum_mul, hP.mu_sum, one_mul, sub_self]
  have hBu := hB u hu0
  rw [hP.pair_eq] at hBu
  have hRu : wInner μ R u = μ x * R x := by
    simp only [wInner, hu, mul_sub, sum_sub_distrib, mul_ite, mul_one, mul_zero, sum_ite_eq',
      mem_univ, if_true]
    rw [← sum_mul, hRmean, zero_mul, sub_zero]
  have hlin : wInner μ R u = wInner μ f u - wInner μ (P.mulVec f) u - c * wInner μ f u := by
    simp only [wInner, hR, ← sum_sub_distrib, mul_sum]
    exact sum_congr rfl fun y _ => by ring
  have hx0 : μ x * R x = 0 := by rw [← hRu, hlin]; linarith
  have hRx : R x = 0 := (mul_eq_zero.1 hx0).resolve_left (hμpos x).ne'
  simp only [hR] at hRx
  simp only [Pi.smul_apply, smul_eq_mul]
  linarith

omit [DecidableEq X] in
/-- **S116c.** Every eigenvalue `λ ≠ 1` has a mean-zero eigenfunction and lies at or below
`1 − c` for every Poincaré constant `c`; with S116b, `1 − c*` is the largest eigenvalue of `P` on
the functions of mean zero, the source's `λ₂`. -/
theorem RevChain.eigen_le_gap (hP : RevChain P μ) (hμpos : ∀ x, 0 < μ x) {c : ℝ}
    (hc : Poincare (flow μ P) μ c) {g : X → ℝ} {lam : ℝ} (hg : P.mulVec g = lam • g)
    (hlam : lam ≠ 1) (hne : ∃ x, g x ≠ 0) : mean μ g = 0 ∧ lam ≤ 1 - c := by
  have h0 := eigen_mean_zero hP.stationary hg hlam
  refine ⟨h0, ?_⟩
  have hE : dirichletForm (flow μ P) g = (1 - lam) * wInner μ g g := by
    rw [hP.form_eq, hg]
    simp only [wInner, Pi.smul_apply, smul_eq_mul, mul_sum, sub_mul, ← sum_sub_distrib]
    exact sum_congr rfl fun y _ => by ring
  have hV : variance μ g = wInner μ g g := by rw [variance, h0]; ring
  have h1 := hc.2 g
  rw [hV, hE] at h1
  obtain ⟨x, hx⟩ := hne
  have hpos : 0 < wInner μ g g := lt_of_lt_of_le
    (by rw [mul_assoc]; exact mul_pos (hμpos x) (mul_self_pos.2 hx) : 0 < μ x * g x * g x)
    (single_le_sum (f := fun y => μ y * g y * g y)
      (fun y _ => by rw [mul_assoc]; exact mul_nonneg (hμpos y).le (mul_self_nonneg _))
      (mem_univ x))
  have := le_of_mul_le_mul_right h1 hpos
  linarith

omit [DecidableEq X] in
/-- **S116d.** For the largest Poincaré constant `c*`: `c* > 0` exactly when every `g` with
`Pg = g` is constant. -/
theorem RevChain.gap_pos_iff (hP : RevChain P μ) (hμpos : ∀ x, 0 < μ x) {x₁ x₂ : X}
    (hne : x₁ ≠ x₂) {c : ℝ} (hc : IsGreatest {c | Poincare (flow μ P) μ c} c) :
    0 < c ↔ ∀ g : X → ℝ, P.mulVec g = g → ∀ x y, g x = g y := by
  constructor
  · intro hc0 g hg x y
    have hE : dirichletForm (flow μ P) g = 0 := by
      rw [hP.form_eq, hg, sub_self]
    have h1 := hc.1.2 g
    rw [hE] at h1
    have hV : variance μ g = 0 :=
      le_antisymm (nonpos_of_mul_nonpos_right h1 hc0) (variance_nonneg hP.mu_nonneg hP.mu_sum g)
    rw [variance_eq_form hP.mu_sum] at hV
    unfold dirichletForm at hV
    have hsum : ∑ a, ∑ b, (g a - g b) ^ 2 * flow μ (fun _ y => μ y) a b = 0 := by linarith
    have hnn : ∀ a b, 0 ≤ (g a - g b) ^ 2 * flow μ (fun _ y => μ y) a b := fun a b =>
      mul_nonneg (sq_nonneg _) (mul_nonneg (hP.mu_nonneg a) (hP.mu_nonneg b))
    have hx := (sum_eq_zero_iff_of_nonneg fun a _ => sum_nonneg fun b _ => hnn a b).1 hsum x
      (mem_univ x)
    have hxy := (sum_eq_zero_iff_of_nonneg fun b _ => hnn x b).1 hx y (mem_univ y)
    have hμxy : flow μ (fun _ y => μ y) x y ≠ 0 :=
      (mul_pos (hμpos x) (hμpos y)).ne'
    have := (mul_eq_zero.1 hxy).resolve_right hμxy
    nlinarith [sq_nonneg (g x - g y)]
  · intro hconst
    obtain ⟨c', hc', f, hf0, hf1, hfE⟩ := hP.exists_gap hμpos hne
    have hcc : c = c' := hc.unique hc'
    subst hcc
    by_contra hle
    push Not at hle
    have hc0 : c = 0 := le_antisymm hle hc.1.1
    have hfE' : dirichletForm (flow μ P) f = c * wInner μ f f := by rw [hfE, hf1, mul_one]
    have heig := hP.gap_eigen hμpos hc.1 hf0 hfE'
    rw [hc0, sub_zero, one_smul] at heig
    have hk := hconst f heig
    -- `f` is constant with mean zero, so zero, against `‖f‖ = 1`
    have hf0' : ∀ x, f x = 0 := fun x => by
      have hm : ∑ y, μ y * f y = 0 := hf0
      have : ∑ y, μ y * f y = f x := by
        rw [sum_congr rfl fun y _ => by rw [hk y x], ← sum_mul, hP.mu_sum, one_mul]
      linarith
    have : wInner μ f f = 0 := sum_eq_zero fun y _ => by rw [hf0' y]; ring
    linarith

/-- With mean zero instead of `λ ≠ 1`: `|λ|ᵗ ≤ Σ_y |Pᵗ(x, y) − μ(y)|` where `|f|` is largest. -/
theorem eigen_lower_of_mean {f : X → ℝ} {lam : ℝ} (hf : P.mulVec f = lam • f)
    (hmean : mean μ f = 0) {x : X} (hx : ∀ y, |f y| ≤ |f x|) (hfx : f x ≠ 0) (t : ℕ) :
    |lam| ^ t ≤ ∑ y, |(P ^ t) x y - μ y| := by
  have he : lam ^ t * f x = ∑ y, ((P ^ t) x y - μ y) * f y := by
    have h1 := congrFun (mulVec_pow_eigen hf t) x
    simp only [Pi.smul_apply, smul_eq_mul, mulVec_eq_sum] at h1
    rw [← h1]
    simp only [sub_mul, sum_sub_distrib]
    have : ∑ y, μ y * f y = 0 := hmean
    rw [this, sub_zero]
  have hpos : 0 < |f x| := abs_pos.2 hfx
  have hb : |lam| ^ t * |f x| ≤ (∑ y, |(P ^ t) x y - μ y|) * |f x| := by
    calc |lam| ^ t * |f x| = |∑ y, ((P ^ t) x y - μ y) * f y| := by
          rw [← he, abs_mul, abs_pow]
      _ ≤ ∑ y, |((P ^ t) x y - μ y) * f y| := abs_sum_le_sum_abs _ _
      _ ≤ ∑ y, |(P ^ t) x y - μ y| * |f x| := sum_le_sum fun y _ => by
          rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hx y) (abs_nonneg _)
      _ = (∑ y, |(P ^ t) x y - μ y|) * |f x| := (sum_mul _ _ _).symm
  exact le_of_mul_le_mul_right hb hpos

/-- **S119d.** With `c*` the largest Poincaré constant, from some state, at every `t`,
`(1 − c*)ᵗ ≤ Σ_y |Pᵗ(x, y) − μ(y)|`: no bound on mixing beats the gap. -/
theorem RevChain.gap_lower (hP : RevChain P μ) (hμpos : ∀ x, 0 < μ x) {x₁ x₂ : X}
    (hne : x₁ ≠ x₂) :
    ∃ c, IsGreatest {c | Poincare (flow μ P) μ c} c ∧
      ∃ x, ∀ t : ℕ, (1 - c) ^ t ≤ ∑ y, |(P ^ t) x y - μ y| := by
  obtain ⟨c, hc, f, hf0, hf1, hfE⟩ := hP.exists_gap hμpos hne
  have hfE' : dirichletForm (flow μ P) f = c * wInner μ f f := by rw [hfE, hf1, mul_one]
  have heig := hP.gap_eigen hμpos hc.1 hf0 hfE'
  obtain ⟨x, -, hx⟩ := exists_max_image univ (fun y => |f y|) ⟨x₁, mem_univ _⟩
  have hfx : f x ≠ 0 := fun h0 => by
    have hall : ∀ y, f y = 0 := fun y => by
      have := hx y (mem_univ y)
      rw [h0, abs_zero] at this
      exact abs_nonpos_iff.1 this
    have : wInner μ f f = 0 := sum_eq_zero fun y _ => by rw [hall y]; ring
    linarith
  refine ⟨c, hc, x, fun t => ?_⟩
  exact (le_abs_self _).trans ((abs_pow (1 - c) t).symm ▸
    eigen_lower_of_mean heig hf0 (fun y => hx y (mem_univ y)) hfx t)

end Gap

/-! ### The witness -/

/-- **S116's witness.** For the two-state kernel the largest Poincaré constant is `a + b`, with
the eigenvalue `1 − a − b` on the functions of mean zero. -/
theorem two_gap {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    IsGreatest {c | Poincare (flow (twoLaw a b) (twoKernel a b)) (twoLaw a b) c} (a + b) ∧
      ∀ h : Fin 2 → ℝ, (twoKernel a b).mulVec (centered (twoLaw a b) h) =
        (1 - (a + b)) • centered (twoLaw a b) h := by
  have hab : 0 < a + b := by linarith
  refine ⟨⟨two_poincare hab, fun c hc => ?_⟩, fun h => ?_⟩
  · have h1 := hc.2 ![1, 0]
    rw [← two_poincare_eq hab, two_variance hab] at h1
    have hv : 0 < a * b / (a + b) ^ 2 *
        (((![1, 0] : Fin 2 → ℝ) 0 - (![1, 0] : Fin 2 → ℝ) 1)) ^ 2 := by
      simp only [Matrix.cons_val_zero, Matrix.cons_val_one]
      positivity
    exact le_of_mul_le_mul_right h1 hv
  · rw [two_mulVec_centered hab h]
    funext x
    simp only [Pi.smul_apply, smul_eq_mul]
    ring

end ReversibleJump
