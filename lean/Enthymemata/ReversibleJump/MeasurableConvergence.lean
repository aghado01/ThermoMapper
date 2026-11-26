import Mathlib.Probability.Kernel.Composition.Comp
import Mathlib.Probability.Kernel.Invariance
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.MeasureTheory.Integral.IntegrableOn
import Enthymemata.Spline.GateFamily

/-!
# Convergence on a measurable space (S114)

Statement S114 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, after Meyn and
Tweedie, Theorem 16.2.4: a minorization `δ·ν ≤ κʳ(x, ·)` at every `x` contracts the oscillation of
`κⁿ(·, B)` by `1 − δ` every `r` steps. Knots live in `ℝ`, so the chain lives on a measurable space;
this is the one statement of the brief that needs measures and kernels.

* `kpow`: `κⁿ`, the first step taken first; `kpow_add`, `kpow_toReal_add`.
* `minor_lintegral`, `minor_integral`, `osc_le` (S114a): `∫ f dκ(x, ·) − ∫ f dκ(y, ·) ≤
  (1 − δ)·(b − a)` for `a ≤ f ≤ b`.
* `kpow_osc_step`, `kpow_osc_le`, `lintegral_kpow_invariant`, `kpow_dist_le` (S114b):
  `|κⁿ(x, B) − κⁿ(y, B)| ≤ (1 − δ)^⌊n/r⌋` and the same to an invariant probability `π`.
* `atom_reach`, `atom_kpow`, `atom_minor`, `atom_osc_le`, `atom_dist_le` (S114c): a level that
  falls by one with probability at least `ε` and an atom that holds with probability at least `ε`
  give `κᴷ(x, {o}) ≥ εᴷ`, so (b) with the point mass at `o`, `δ = εᴷ` and `r = K`.
* `Spline.clamped_sum_one`, `Spline.gate_count_le`, `Spline.gateFamily_card_le` (S114e): the
  clamped basis sums to one on `[lo, hi]`, so a configuration passing `Gate … c` with `c > 0` has
  at most `(Σ_i wᵢ)/c` basis functions, and one of the gate family at most `(Σ_i wᵢ)/c − m` knots.
* `const_witness`, `Spline.gate_count_witness`: the hypotheses of (b) and (c) hold together at the
  constant kernel to a point; (e)'s bound is attained by the order-one basis.

S114d, a stochastic matrix as a kernel on a finite type, is left; the stage report says why.
-/

open MeasureTheory ProbabilityTheory
open scoped ENNReal

namespace ReversibleJump

section Kernels

variable {E : Type*} [MeasurableSpace E]

/-- **`κⁿ`**: `n` steps of `κ`, the first step taken first: `κ⁰ = id`, `κⁿ⁺¹ = κⁿ ∘ₖ κ`. -/
noncomputable def kpow (κ : Kernel E E) : ℕ → Kernel E E
  | 0 => Kernel.id
  | n + 1 => kpow κ n ∘ₖ κ

theorem kpow_zero (κ : Kernel E E) : kpow κ 0 = Kernel.id := rfl

theorem kpow_succ (κ : Kernel E E) (n : ℕ) : kpow κ (n + 1) = kpow κ n ∘ₖ κ := rfl

instance isMarkovKernel_kpow (κ : Kernel E E) [IsMarkovKernel κ] (n : ℕ) :
    IsMarkovKernel (kpow κ n) := by
  induction n with
  | zero => rw [kpow_zero]; infer_instance
  | succ n ih => rw [kpow_succ]; infer_instance

/-- `κᵐ⁺ⁿ = κᵐ ∘ₖ κⁿ`: `n` steps, then `m`. -/
theorem kpow_add (κ : Kernel E E) (m : ℕ) : ∀ n, kpow κ (m + n) = kpow κ m ∘ₖ kpow κ n
  | 0 => by rw [Nat.add_zero, kpow_zero, Kernel.comp_id]
  | n + 1 => by
      rw [← Nat.add_assoc, kpow_succ, kpow_add κ m n, kpow_succ, Kernel.comp_assoc]

theorem toReal_prob_le_one (μ : Measure E) [IsProbabilityMeasure μ] (B : Set E) :
    (μ B).toReal ≤ 1 :=
  ENNReal.toReal_le_of_le_ofReal zero_le_one (by rw [ENNReal.ofReal_one]; exact prob_le_one)

/-- `κᵐ⁺ⁿ(x, B) = ∫ κᵐ(z, B) dκⁿ(x, dz)`, in real numbers. -/
theorem kpow_toReal_add (κ : Kernel E E) [IsMarkovKernel κ] {B : Set E} (hB : MeasurableSet B)
    (m n : ℕ) (x : E) :
    (kpow κ (m + n) x B).toReal = ∫ z, (kpow κ m z B).toReal ∂(kpow κ n x) := by
  rw [kpow_add, Kernel.comp_apply' _ _ _ hB, integral_toReal
    (Kernel.measurable_coe _ hB).aemeasurable (ae_of_all _ fun z => measure_lt_top _ _)]

/-! ### S114a -/

/-- A minorization `δ·ν ≤ μ` passes to the integral of every `g ≥ 0`. -/
theorem minor_lintegral {μ ν : Measure E} {δ : ℝ≥0∞} (h : δ • ν ≤ μ) (g : E → ℝ≥0∞) :
    δ * ∫⁻ z, g z ∂ν ≤ ∫⁻ z, g z ∂μ :=
  calc δ * ∫⁻ z, g z ∂ν = ∫⁻ z, g z ∂(δ • ν) := by rw [lintegral_smul_measure, smul_eq_mul]
    _ ≤ ∫⁻ z, g z ∂μ := lintegral_mono' h le_rfl

/-- The same for a bounded measurable `g ≥ 0`, in real numbers. -/
theorem minor_integral {μ ν : Measure E} [IsFiniteMeasure μ] {δ : ℝ≥0∞} (h : δ • ν ≤ μ)
    {g : E → ℝ} (hg : Measurable g) (hg0 : ∀ z, 0 ≤ g z) {C : ℝ} (hgC : ∀ z, g z ≤ C) :
    δ.toReal * ∫ z, g z ∂ν ≤ ∫ z, g z ∂μ := by
  have hfin : ∫⁻ z, ENNReal.ofReal (g z) ∂μ ≠ ∞ := by
    refine ne_top_of_le_ne_top ?_ (lintegral_mono fun z => ENNReal.ofReal_le_ofReal (hgC z))
    rw [lintegral_const]
    exact ENNReal.mul_ne_top ENNReal.ofReal_ne_top (measure_ne_top μ _)
  rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ hg0) hg.aestronglyMeasurable,
    integral_eq_lintegral_of_nonneg_ae (ae_of_all _ hg0) hg.aestronglyMeasurable,
    ← ENNReal.toReal_mul]
  exact ENNReal.toReal_mono hfin (minor_lintegral h _)

/-- **S114a** (Meyn and Tweedie, Theorem 16.2.4, one step). Two probability measures above
`δ·ν`, with `ν` a probability: for measurable `f` with `a ≤ f ≤ b`,
`∫ f dμ₁ − ∫ f dμ₂ ≤ (1 − δ)·(b − a)`. At `μ₁ = κ(x, ·)` and `μ₂ = κ(y, ·)` it is the posed form.
-/
theorem osc_le {μ₁ μ₂ ν : Measure E} [IsProbabilityMeasure μ₁] [IsProbabilityMeasure μ₂]
    [IsProbabilityMeasure ν] {δ : ℝ≥0∞} (h₁ : δ • ν ≤ μ₁) (h₂ : δ • ν ≤ μ₂) {f : E → ℝ}
    (hf : Measurable f) {a b : ℝ} (ha : ∀ z, a ≤ f z) (hb : ∀ z, f z ≤ b) :
    ∫ z, f z ∂μ₁ - ∫ z, f z ∂μ₂ ≤ (1 - δ.toReal) * (b - a) := by
  have hbd : ∀ z, ‖f z‖ ≤ |a| + |b| := fun z => by
    rw [Real.norm_eq_abs]
    exact abs_le.2 ⟨by linarith [ha z, neg_abs_le a, abs_nonneg b],
      by linarith [hb z, le_abs_self b, abs_nonneg a]⟩
  have hI : ∀ (ρ : Measure E) [IsFiniteMeasure ρ], Integrable f ρ := fun ρ _ =>
    Integrable.of_bound hf.aestronglyMeasurable (|a| + |b|) (ae_of_all _ hbd)
  have e1 : ∀ (ρ : Measure E) [IsProbabilityMeasure ρ] (c : ℝ),
      ∫ z, (f z - c) ∂ρ = ∫ z, f z ∂ρ - c := fun ρ _ c => by
    rw [integral_sub (hI ρ) (integrable_const c), integral_const, probReal_univ, one_smul]
  have e2 : ∀ (ρ : Measure E) [IsProbabilityMeasure ρ] (c : ℝ),
      ∫ z, (c - f z) ∂ρ = c - ∫ z, f z ∂ρ := fun ρ _ c => by
    rw [integral_sub (integrable_const c) (hI ρ), integral_const, probReal_univ, one_smul]
  have g2 := minor_integral h₂ (g := fun z => f z - a) (by fun_prop)
    (fun z => by linarith [ha z]) (C := b - a) (fun z => by linarith [hb z])
  have g1 := minor_integral h₁ (g := fun z => b - f z) (by fun_prop)
    (fun z => by linarith [hb z]) (C := b - a) (fun z => by linarith [ha z])
  beta_reduce at g1 g2
  rw [e1 μ₂, e1 ν] at g2
  rw [e2 μ₁, e2 ν] at g1
  nlinarith

/-! ### S114b -/

/-- **S114b, the step.** If `κⁿ(·, B)` varies by at most `c` and `δ·ν ≤ κʳ(x, ·)` at every `x`,
then `κⁿ⁺ʳ(·, B)` varies by at most `(1 − δ)·c`. -/
theorem kpow_osc_step (κ : Kernel E E) [IsMarkovKernel κ] {ν : Measure E} [IsProbabilityMeasure ν]
    {δ : ℝ≥0∞} {r : ℕ} (hmin : ∀ x, δ • ν ≤ kpow κ r x) {B : Set E} (hB : MeasurableSet B)
    {n : ℕ} {c : ℝ} (hc : ∀ x y, (kpow κ n x B).toReal - (kpow κ n y B).toReal ≤ c) (x y : E) :
    (kpow κ (n + r) x B).toReal - (kpow κ (n + r) y B).toReal ≤ (1 - δ.toReal) * c := by
  rw [kpow_toReal_add κ hB, kpow_toReal_add κ hB]
  have hbdd : BddBelow (Set.range fun z => (kpow κ n z B).toReal) :=
    ⟨0, by rintro _ ⟨z, rfl⟩; exact ENNReal.toReal_nonneg⟩
  haveI : Nonempty E := ⟨x⟩
  have ha : ∀ z, ⨅ w, (kpow κ n w B).toReal ≤ (kpow κ n z B).toReal := fun z => ciInf_le hbdd z
  have hb : ∀ z, (kpow κ n z B).toReal ≤ (⨅ w, (kpow κ n w B).toReal) + c := fun z => by
    have : (kpow κ n z B).toReal - c ≤ ⨅ w, (kpow κ n w B).toReal :=
      le_ciInf fun w => by linarith [hc z w]
    linarith
  have := osc_le (hmin x) (hmin y) (Kernel.measurable_coe _ hB).ennreal_toReal ha hb
  rwa [add_sub_cancel_left] at this

/-- **S114b** (Meyn and Tweedie, Theorem 16.2.4). If `δ·ν ≤ κʳ(x, ·)` at every `x`, then
`|κⁿ(x, B) − κⁿ(y, B)| ≤ (1 − δ)^⌊n/r⌋` for every measurable `B`. -/
theorem kpow_osc_le (κ : Kernel E E) [IsMarkovKernel κ] {ν : Measure E} [IsProbabilityMeasure ν]
    {δ : ℝ≥0∞} {r : ℕ} (hmin : ∀ x, δ • ν ≤ kpow κ r x) {B : Set E} (hB : MeasurableSet B)
    (n : ℕ) (x y : E) :
    |(kpow κ n x B).toReal - (kpow κ n y B).toReal| ≤ (1 - δ.toReal) ^ (n / r) := by
  have key : ∀ q s : ℕ, ∀ x y : E,
      (kpow κ (s + q * r) x B).toReal - (kpow κ (s + q * r) y B).toReal ≤
        (1 - δ.toReal) ^ q := by
    intro q s
    induction q with
    | zero =>
      intro x y
      simp only [zero_mul, add_zero, pow_zero]
      linarith [toReal_prob_le_one (kpow κ s x) B, (ENNReal.toReal_nonneg :
        0 ≤ (kpow κ s y B).toReal)]
    | succ q ih =>
      intro x y
      rw [show s + (q + 1) * r = (s + q * r) + r by ring]
      calc _ ≤ (1 - δ.toReal) * (1 - δ.toReal) ^ q := kpow_osc_step κ hmin hB ih x y
        _ = (1 - δ.toReal) ^ (q + 1) := by ring
  have hn : n % r + n / r * r = n := Nat.mod_add_div' n r
  have h1 := key (n / r) (n % r) x y
  have h2 := key (n / r) (n % r) y x
  rw [hn] at h1 h2
  rw [abs_le]
  constructor <;> linarith

/-- An invariant measure is invariant under every power: `∫ κⁿ(z, B) dπ(z) = π(B)`. -/
theorem lintegral_kpow_invariant (κ : Kernel E E) [IsMarkovKernel κ] {π : Measure E}
    (hπ : κ.Invariant π) {B : Set E} (hB : MeasurableSet B) :
    ∀ n, ∫⁻ z, kpow κ n z B ∂π = π B
  | 0 => by
      simp only [kpow_zero, Kernel.id_apply, Measure.dirac_apply' _ hB]
      exact lintegral_indicator_one hB
  | n + 1 => by
      calc ∫⁻ z, kpow κ (n + 1) z B ∂π = ∫⁻ z, ∫⁻ w, kpow κ n w B ∂(κ z) ∂π :=
            lintegral_congr fun z => by rw [kpow_succ, Kernel.comp_apply' _ _ _ hB]
        _ = ∫⁻ w, kpow κ n w B ∂(π.bind κ) :=
            (Measure.lintegral_bind (Kernel.aemeasurable _)
              (Kernel.measurable_coe _ hB).aemeasurable).symm
        _ = π B := by rw [hπ.def, lintegral_kpow_invariant κ hπ hB n]

/-- **S114b, the limit.** For a probability `π` invariant under `κ`,
`|κⁿ(x, B) − π(B)| ≤ (1 − δ)^⌊n/r⌋`. -/
theorem kpow_dist_le (κ : Kernel E E) [IsMarkovKernel κ] {ν : Measure E} [IsProbabilityMeasure ν]
    {δ : ℝ≥0∞} {r : ℕ} (hmin : ∀ x, δ • ν ≤ kpow κ r x) {π : Measure E} [IsProbabilityMeasure π]
    (hπ : κ.Invariant π) {B : Set E} (hB : MeasurableSet B) (n : ℕ) (x : E) :
    |(kpow κ n x B).toReal - (π B).toReal| ≤ (1 - δ.toReal) ^ (n / r) := by
  have hm : Measurable fun z => (kpow κ n z B).toReal :=
    (Kernel.measurable_coe _ hB).ennreal_toReal
  have hπB : (π B).toReal = ∫ z, (kpow κ n z B).toReal ∂π := by
    rw [integral_toReal (Kernel.measurable_coe _ hB).aemeasurable
      (ae_of_all _ fun z => measure_lt_top _ _), lintegral_kpow_invariant κ hπ hB n]
  have hint : Integrable (fun z => (kpow κ n z B).toReal) π :=
    Integrable.of_bound hm.aestronglyMeasurable 1 (ae_of_all _ fun z => by
      rw [Real.norm_eq_abs, abs_of_nonneg ENNReal.toReal_nonneg]
      exact toReal_prob_le_one _ B)
  have hosc := fun z => abs_le.1 (kpow_osc_le κ hmin hB n x z)
  rw [hπB, abs_le]
  constructor
  · have : ∫ z, (kpow κ n z B).toReal ∂π ≤
        ∫ _, ((kpow κ n x B).toReal + (1 - δ.toReal) ^ (n / r)) ∂π :=
      integral_mono hint (integrable_const _) fun z => by linarith [(hosc z).1]
    rw [integral_const, probReal_univ, one_smul] at this
    linarith
  · have : ∫ _, ((kpow κ n x B).toReal - (1 - δ.toReal) ^ (n / r)) ∂π ≤
        ∫ z, (kpow κ n z B).toReal ∂π :=
      integral_mono (integrable_const _) hint fun z => by linarith [(hosc z).2]
    rw [integral_const, probReal_univ, one_smul] at this
    linarith

/-! ### S114c -/

variable {κ : Kernel E E} [IsMarkovKernel κ] {o : E} {k : E → ℕ} {ε : ℝ≥0∞}

omit [IsMarkovKernel κ] in
/-- **S114c, the count.** A measurable level `k`, zero exactly at `o`, that falls by one with
probability at least `ε` where it is positive, with `κ(o, {o}) ≥ ε`: from `x`, `n` steps reach the
level `k(x) − n` (zero once reached) with probability at least `εⁿ`. -/
theorem atom_reach (hk : Measurable k) (hko : ∀ x, k x = 0 ↔ x = o)
    (hstep : ∀ x, 1 ≤ k x → ε ≤ κ x {z | k z = k x - 1}) (hstay : ε ≤ κ o {o}) :
    ∀ n x, ε ^ n ≤ kpow κ n x {z | k z = k x - n} := by
  have hL : ∀ m : ℕ, MeasurableSet {z | k z = m} := fun m => hk (measurableSet_singleton m)
  have hone : ∀ x, ε ≤ κ x {z | k z = k x - 1} := fun x => by
    rcases Nat.eq_zero_or_pos (k x) with h0 | hpos
    · have hx : x = o := (hko x).1 h0
      have : {z | k z = k x - 1} = {o} := by
        ext z
        rw [Set.mem_setOf_eq, Set.mem_singleton_iff, h0, Nat.zero_sub]
        exact hko z
      rw [this, hx]
      exact hstay
    · exact hstep x hpos
  intro n
  induction n with
  | zero =>
    intro x
    rw [pow_zero, kpow_zero, Kernel.id_apply, Measure.dirac_apply_of_mem (by simp)]
  | succ n ih =>
    intro x
    rw [kpow_succ, Kernel.comp_apply' _ _ _ (hL _)]
    calc ε ^ (n + 1) = ε ^ n * ε := pow_succ ε n
      _ ≤ ε ^ n * κ x {z | k z = k x - 1} := by gcongr; exact hone x
      _ = ∫⁻ z, {z | k z = k x - 1}.indicator (fun _ => ε ^ n) z ∂κ x := by
          rw [lintegral_indicator_const (hL _), mul_comm]
      _ ≤ ∫⁻ z, kpow κ n z {w | k w = k x - (n + 1)} ∂κ x := lintegral_mono fun z => by
          by_cases hz : z ∈ {z | k z = k x - 1}
          · rw [Set.indicator_of_mem hz]
            have hzL : k z = k x - 1 := hz
            have e : k x - (n + 1) = k z - n := by rw [hzL]; omega
            rw [e]
            exact ih z
          · rw [Set.indicator_of_notMem hz]
            exact zero_le

omit [IsMarkovKernel κ] in
/-- **S114c.** With the level at most `K`, `κᴷ(x, {o}) ≥ εᴷ` from every `x`. -/
theorem atom_kpow (hk : Measurable k) (hko : ∀ x, k x = 0 ↔ x = o)
    (hstep : ∀ x, 1 ≤ k x → ε ≤ κ x {z | k z = k x - 1}) (hstay : ε ≤ κ o {o}) {K : ℕ}
    (hK : ∀ x, k x ≤ K) (x : E) : ε ^ K ≤ kpow κ K x {o} := by
  have h := atom_reach hk hko hstep hstay K x
  have e : {z | k z = k x - K} = {o} := by
    ext z
    rw [Set.mem_setOf_eq, Set.mem_singleton_iff, Nat.sub_eq_zero_of_le (hK x)]
    exact hko z
  rwa [e] at h

omit [IsMarkovKernel κ] in
/-- **S114c, the minorization.** `εᴷ·δ_o ≤ κᴷ(x, ·)` at every `x`. -/
theorem atom_minor (hk : Measurable k) (hko : ∀ x, k x = 0 ↔ x = o)
    (hstep : ∀ x, 1 ≤ k x → ε ≤ κ x {z | k z = k x - 1}) (hstay : ε ≤ κ o {o}) {K : ℕ}
    (hK : ∀ x, k x ≤ K) (x : E) : ε ^ K • Measure.dirac o ≤ kpow κ K x := by
  rw [Measure.le_iff]
  intro B hB
  rw [Measure.smul_apply, smul_eq_mul, Measure.dirac_apply' _ hB]
  by_cases hoB : o ∈ B
  · rw [Set.indicator_of_mem hoB, Pi.one_apply, mul_one]
    exact (atom_kpow hk hko hstep hstay hK x).trans
      (measure_mono (Set.singleton_subset_iff.2 hoB))
  · rw [Set.indicator_of_notMem hoB, mul_zero]
    exact zero_le

/-- **S114c with (b).** `|κⁿ(x, B) − κⁿ(y, B)| ≤ (1 − εᴷ)^⌊n/K⌋`. -/
theorem atom_osc_le (hk : Measurable k) (hko : ∀ x, k x = 0 ↔ x = o)
    (hstep : ∀ x, 1 ≤ k x → ε ≤ κ x {z | k z = k x - 1}) (hstay : ε ≤ κ o {o}) {K : ℕ}
    (hK : ∀ x, k x ≤ K) {B : Set E} (hB : MeasurableSet B) (n : ℕ) (x y : E) :
    |(kpow κ n x B).toReal - (kpow κ n y B).toReal| ≤ (1 - ε.toReal ^ K) ^ (n / K) := by
  rw [← ENNReal.toReal_pow]
  exact kpow_osc_le κ (atom_minor hk hko hstep hstay hK) hB n x y

/-- **S114c with (b), the limit.** For a probability `π` invariant under `κ`,
`|κⁿ(x, B) − π(B)| ≤ (1 − εᴷ)^⌊n/K⌋`. -/
theorem atom_dist_le (hk : Measurable k) (hko : ∀ x, k x = 0 ↔ x = o)
    (hstep : ∀ x, 1 ≤ k x → ε ≤ κ x {z | k z = k x - 1}) (hstay : ε ≤ κ o {o}) {K : ℕ}
    (hK : ∀ x, k x ≤ K) {π : Measure E} [IsProbabilityMeasure π] (hπ : κ.Invariant π)
    {B : Set E} (hB : MeasurableSet B) (n : ℕ) (x : E) :
    |(kpow κ n x B).toReal - (π B).toReal| ≤ (1 - ε.toReal ^ K) ^ (n / K) := by
  rw [← ENNReal.toReal_pow]
  exact kpow_dist_le κ (atom_minor hk hko hstep hstay hK) hπ hB n x

end Kernels

/-! ### The witness for (b) and (c) -/

/-- **S114's witness for (b) and (c).** On `Fin 2` the kernel that moves to `0` from every state:
with the level `k = val`, `ε = 1` and `K = 1` the hypotheses of (c) hold, `δ_0` is invariant, and
(c) gives the distance `0` after one step. -/
theorem const_witness :
    let κ : Kernel (Fin 2) (Fin 2) := Kernel.const (Fin 2) (Measure.dirac 0)
    (∀ x : Fin 2, 1 ≤ x.val → (1 : ℝ≥0∞) ≤ κ x {z | z.val = x.val - 1}) ∧
      (1 : ℝ≥0∞) ≤ κ 0 {0} ∧ κ.Invariant (Measure.dirac 0) ∧
      ∀ (B : Set (Fin 2)) (n : ℕ) (x : Fin 2), 1 ≤ n →
        (kpow κ n x B).toReal = (Measure.dirac (0 : Fin 2) B).toReal := by
  intro κ
  have hko : ∀ x : Fin 2, x.val = 0 ↔ x = 0 := fun x => by
    constructor
    · intro h; exact Fin.ext h
    · rintro rfl; rfl
  have hstep : ∀ x : Fin 2, 1 ≤ x.val → (1 : ℝ≥0∞) ≤ κ x {z | z.val = x.val - 1} := by
    intro x hx
    have hx1 : x.val - 1 = 0 := by have := x.isLt; omega
    rw [hx1]
    simp only [κ, Kernel.const_apply]
    rw [Measure.dirac_apply_of_mem (by simp)]
  have hstay : (1 : ℝ≥0∞) ≤ κ 0 {0} := by
    simp only [κ, Kernel.const_apply]
    rw [Measure.dirac_apply_of_mem (Set.mem_singleton 0)]
  have hπ : κ.Invariant (Measure.dirac 0) := by
    ext B hB
    rw [Measure.bind_apply hB (Kernel.aemeasurable _)]
    simp only [κ, Kernel.const_apply, lintegral_const, measure_univ, mul_one]
  refine ⟨hstep, hstay, hπ, fun B n x hn => ?_⟩
  have h := atom_dist_le (κ := κ) (o := 0) (k := Fin.val) (ε := 1) (K := 1)
    (measurable_of_finite _) hko hstep hstay
    (fun x => by have := x.isLt; omega) hπ (MeasurableSet.of_discrete (s := B)) n x
  rw [ENNReal.toReal_one, one_pow, sub_self, Nat.div_one, zero_pow (by omega)] at h
  have := abs_nonneg ((kpow κ n x B).toReal - (Measure.dirac (0 : Fin 2) B).toReal)
  have h0 : |(kpow κ n x B).toReal - (Measure.dirac (0 : Fin 2) B).toReal| = 0 :=
    le_antisymm h this
  linarith [abs_eq_zero.1 h0]

end ReversibleJump

/-! ### S114e: the gate bounds the count -/

namespace Spline

variable {t : ℕ → ℝ} {m n : ℕ} {lo hi : ℝ}

/-- The clamped basis sums to one on `[lo, hi]`: S85c's partition of unity below `hi`, and the last
span's polynomials at `hi`. -/
theorem clamped_sum_one (hc : ClampedKnots t m n lo hi) {y : ℝ} (hy : y ∈ Set.Icc lo hi) :
    ∑ j ∈ Finset.range n, clamped t m n j y = 1 := by
  by_cases hyn : y = t n
  · simp only [clamped, if_pos hyn]
    rw [← Polynomial.eval_finsetSum, sum_bsplinePoly_last hc, Polynomial.eval_one]
  · simp only [clamped, if_neg hyn]
    have hthi : t n = hi := hc.high n le_rfl
    rw [Finset.range_eq_Ico]
    refine sum_bspline_Ico hc.mono m hc.order_pos 0 n y ?_ ?_
    · rw [zero_add, hc.low _ (by have := hc.order_pos; omega)]
      exact hy.1
    · rw [hthi] at hyn ⊢
      exact lt_of_le_of_ne hy.2 hyn

/-- **S114e.** If the sites lie in `[lo, hi]`, a configuration passing `Gate … c` with `c > 0` has
at most `(Σ_i wᵢ)/c` basis functions: each holds mass at least `c`, and the masses add up to
`Σ_i wᵢ`. -/
theorem gate_count_le {ι : Type*} {s : Finset ι} {u : ℕ → ℝ} (hc : ClampedKnots u m n lo hi)
    {x w : ι → ℝ} (hx : ∀ i ∈ s, x i ∈ Set.Icc lo hi) {c : ℝ} (hcpos : 0 < c)
    (hg : Gate s u m n x w c) : (n : ℝ) ≤ (∑ i ∈ s, w i) / c := by
  rw [le_div_iff₀ hcpos]
  calc (n : ℝ) * c = ∑ _j ∈ Finset.range n, c := by
        rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
    _ ≤ ∑ j ∈ Finset.range n, ∑ i ∈ s, w i * clamped u m n j (x i) :=
        Finset.sum_le_sum fun j hj => hg j (Finset.mem_range.1 hj)
    _ = ∑ i ∈ s, w i * ∑ j ∈ Finset.range n, clamped u m n j (x i) := by
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun i _ => by rw [Finset.mul_sum]
    _ = ∑ i ∈ s, w i := Finset.sum_congr rfl fun i hi => by
        rw [clamped_sum_one hc (hx i hi), mul_one]

/-- **S114e at the gate family.** A configuration of the gate family at a level `c > 0` holds at
most `(Σ_i wᵢ)/c − m` knots, so S114c's bound `K` on the level exists with no cap in the prior. -/
theorem gateFamily_card_le {cands : Finset ℝ} {ι : Type*} {s : Finset ι} {x w : ι → ℝ} {c : ℝ}
    (hm : 1 ≤ m) (hlh : lo < hi) (hcands : ∀ z ∈ cands, z ∈ Set.Ioo lo hi)
    (hx : ∀ i ∈ s, x i ∈ Set.Icc lo hi) (hcpos : 0 < c) {ξ : Finset ℝ}
    (hξ : ξ ∈ gateFamily cands lo hi m s x w c) :
    (ξ.card : ℝ) ≤ (∑ i ∈ s, w i) / c - m := by
  have h := gate_count_le (knotSeq_clamped hm hlh fun z hz => hcands z (hξ.1 hz)) hx hcpos hξ.2
  push_cast at h
  linarith

/-- The knots `0, 1`: the order-one basis on `[0, 1]`. -/
theorem clampedKnots_order_one :
    ClampedKnots (fun k => if k = 0 then (0 : ℝ) else 1) 1 1 0 1 where
  mono a b hab := by dsimp only; split_ifs <;> first | omega | norm_num
  order_pos := le_rfl
  order_le := le_rfl
  lo_lt_hi := one_pos
  low k hk := by simp [show k = 0 by omega]
  high k hk := by simp [show k ≠ 0 by omega]
  inner k h1 h2 := by omega

/-- **S114e's witness.** The order-one basis, one site at `½` with weight 1 and `c = 1`: the gate
passes and the bound `1 ≤ 1/1` is attained. -/
theorem gate_count_witness :
    Gate {()} (fun k => if k = 0 then (0 : ℝ) else 1) 1 1 (fun _ => 1 / 2) (fun _ => 1) 1 ∧
      ((1 : ℕ) : ℝ) = (∑ _i ∈ ({()} : Finset Unit), (1 : ℝ)) / 1 := by
  refine ⟨fun j hj => ?_, by simp⟩
  have hj0 : j = 0 := by omega
  subst hj0
  rw [Finset.sum_singleton, clamped_order_one, if_pos ⟨by norm_num, by norm_num⟩, mul_one]

end Spline
