import Enthymemata.TimeFrequency.ConversationBand
import Enthymemata.TimeFrequency.AmbiguitySetSize
import Mathlib.Probability.Kernel.Composition.MeasureCompProd

/-!
# When synthetic latent coverage transfers to real audio (conformal-audio slice 3)

A unit is the whole ranked object: its observations `X` and its latent `Z`. The synthetic joint
law is `Pₓ(dx) K(x, dz)`, the real one `Qₓ(dx) K(x, dz)` with the same conditional law `K`, and
`Qₓ = w·Pₓ` for a true density `w ≥ 0`.

* Part 1. `compProd_tilt`: `(w·Pₓ) ⊗ K = (Pₓ ⊗ K) tilted by w(x)`. `change_of_law`:
  `E_real[f(X, Z)] = E_synthetic[w(X) f(X, Z)]`. `change_of_law_finite`: the finite-sum control.
* Part 2. `pooled_tilt`: synthetic calibration units and a real test unit at `t`, all independent,
  have the pooled law of `G + 1` synthetic units tilted by the test unit's weight.
  `weighted_target_coverage`: the weighted rule, the test candidate's weight in the
  normalization, refuses the real test unit with probability at most `α`. `denominator_pos_ae`:
  the normalizing total is positive almost surely under the target experiment.
  `latent_transfer_coverage`: the public form, with `Pₓ`, `Qₓ` and the common `K` explicit.
  `transfer_witness`: the premises hold with a fair input and a nonconstant weight with zeros.
* Part 3. `equal_inputs_fail`: all source mass on `(1, 0, 1)`, all target mass on `(1, 0, −1)`,
  `X` the short views of slice 2 and `Z` the relative sign `x₀x₂`: the input laws coincide, the
  weight is identically one, and `{+1}` covers with probability one in the source and zero in the
  target. `no_common_kernel`: no conditional law serves both.
-/

open MeasureTheory ProbabilityTheory Finset
open scoped ENNReal NNReal

namespace TimeFrequency.ConformalAudio

noncomputable section

/-! ### Part 1: the change of law -/

section ChangeOfLaw

variable {X L : Type*} [MeasurableSpace X] [MeasurableSpace L]

/-- **Slice 3, part 1, the joint tilt.** Tilting the input law by `ρ` and composing with a common
conditional law equals tilting the composed law by `ρ(x)`. -/
theorem compProd_tilt (Px : Measure X) [SFinite Px] (K : Kernel X L) [IsSFiniteKernel K]
    {ρ : X → ℝ≥0∞} (hρ : Measurable ρ) :
    (Px.withDensity ρ) ⊗ₘ K = (Px ⊗ₘ K).withDensity fun p => ρ p.1 := by
  ext s hs
  rw [Measure.compProd_apply hs, withDensity_apply _ hs,
    lintegral_withDensity_eq_lintegral_mul _ hρ (Kernel.measurable_kernel_prodMk_left hs),
    ← lintegral_indicator hs, Measure.lintegral_compProd (f := s.indicator fun p : X × L => ρ p.1)
      ((hρ.comp measurable_fst).indicator hs)]
  refine lintegral_congr fun a => ?_
  have e : (fun b => s.indicator (fun p : X × L => ρ p.1) (a, b)) =
      (Prod.mk a ⁻¹' s).indicator fun _ => ρ a := by
    funext b
    by_cases h : (a, b) ∈ s
    · simp [Set.indicator, h]
    · simp [Set.indicator, h]
  rw [e, lintegral_indicator_const (hs.preimage measurable_prodMk_left), Pi.mul_apply]

/-- **Slice 3, part 1, the change of measure.** With a common conditional law `K` and the real
input law `Qₓ = w·Pₓ`, `E_real[f(X, Z)] = E_synthetic[w(X) f(X, Z)]` for every `f`, bounded
measurable ones among them. -/
theorem change_of_law (Px : Measure X) [SFinite Px] (K : Kernel X L) [IsSFiniteKernel K]
    {w : X → ℝ≥0} (hw : Measurable w) (Qx : Measure X)
    (hQ : Qx = Px.withDensity fun x => (w x : ℝ≥0∞)) (f : X × L → ℝ) :
    ∫ p, f p ∂(Qx ⊗ₘ K) = ∫ p, (w p.1 : ℝ) * f p ∂(Px ⊗ₘ K) := by
  subst hQ
  rw [compProd_tilt Px K hw.coe_nnreal_ennreal,
    integral_withDensity_eq_integral_smul (f := fun p : X × L => w p.1) (hw.comp measurable_fst)]
  simp only [NNReal.smul_def, smul_eq_mul]

end ChangeOfLaw

/-- **Slice 3, part 1, the finite control.** For finite inputs and latents with synthetic input
probabilities `p`, real ones `w·p` and a common conditional table `k`, the real expectation of `f`
is the synthetic expectation of `w·f`, term by term. -/
theorem change_of_law_finite {X L : Type*} [Fintype X] [Fintype L] (p w : X → ℝ)
    (k : X → L → ℝ) (f : X → L → ℝ) :
    ∑ x, w x * p x * ∑ z, k x z * f x z = ∑ x, p x * ∑ z, k x z * (w x * f x z) := by
  simp only [mul_sum]
  exact sum_congr rfl fun x _ => sum_congr rfl fun z _ => by ring

/-! ### Part 2: weighted coverage on the target -/

section Weighted

variable {ι E : Type*} [Fintype ι] [DecidableEq ι] [MeasurableSpace E]

/-- **Slice 3, part 2, the pooled law.** Independent units, synthetic everywhere but the test
coordinate `t`, which is real: the law is the product of synthetic laws tilted by the test unit's
weight `ρ(z_t)`. -/
theorem pooled_tilt (P : Measure E) [IsProbabilityMeasure P] {ρ : E → ℝ≥0∞} (hρ : Measurable ρ)
    [IsProbabilityMeasure (P.withDensity ρ)] (t : ι) :
    (Measure.pi fun j => if j = t then P.withDensity ρ else P) =
      (Measure.pi fun _ : ι => P).withDensity fun z => ρ (z t) := by
  haveI : ∀ j, SigmaFinite (if j = t then P.withDensity ρ else P) := fun j => by
    split_ifs <;> infer_instance
  refine Measure.pi_eq fun s hs => ?_
  have hev : (Measure.pi fun i => P.restrict (s i)).map (fun f : ι → E => f t) =
      (∏ j ∈ univ.erase t, P (s j)) • P.restrict (s t) := by
    have h := Measure.pi_map_eval (μ := fun i => P.restrict (s i)) t
    simp only [Measure.restrict_apply_univ] at h
    exact h
  rw [withDensity_apply _ (MeasurableSet.univ_pi hs), Measure.restrict_pi_pi,
    ← lintegral_map hρ (measurable_pi_apply t), hev, lintegral_smul_measure,
    ← withDensity_apply _ (hs t), ← Finset.mul_prod_erase univ _ (mem_univ t), if_pos rfl,
    smul_eq_mul, mul_comm]
  congr 1
  refine prod_congr rfl fun j hj => ?_
  rw [if_neg (ne_of_mem_erase hj)]

/-- The weighted rule's refusal event for the test coordinate `t`: the normalized weight of the
units scoring at most the test unit, itself included, is at most `α`. -/
def refuses (S : (ι → E) → ι → ℝ) (w : E → ℝ≥0) (α : ℝ) (t : ι) : Set (ι → E) :=
  {z | Conformal.weightLe univ (S z) (fun j => (w (z j) : ℝ) / ∑ i, (w (z i) : ℝ)) t ≤ α}

/-- **Slice 3, part 2, the denominator.** Under the target experiment the normalizing total of
the weights is positive almost surely: the test unit's weight vanishes with probability zero. -/
theorem denominator_pos_ae (P : Measure E) [IsProbabilityMeasure P] {w : E → ℝ≥0}
    (hw : Measurable w) [IsProbabilityMeasure (P.withDensity fun e => (w e : ℝ≥0∞))] (t : ι) :
    ∀ᵐ z ∂(Measure.pi fun j => if j = t then P.withDensity (fun e => (w e : ℝ≥0∞)) else P),
      0 < ∑ i, (w (z i) : ℝ) := by
  rw [pooled_tilt P hw.coe_nnreal_ennreal t,
    ae_withDensity_iff (f := fun z : ι → E => (w (z t) : ℝ≥0∞))
      (hw.coe_nnreal_ennreal.comp (measurable_pi_apply t))]
  refine ae_of_all _ fun z hz => ?_
  have hpos : (0 : ℝ) < w (z t) := by
    have : w (z t) ≠ 0 := fun h => hz (by simp [h])
    exact_mod_cast pos_iff_ne_zero.2 this
  exact hpos.trans_le (single_le_sum (f := fun i => (w (z i) : ℝ))
    (fun i _ => NNReal.coe_nonneg _) (mem_univ t))

/-- **Slice 3, part 2, weighted coverage.** Independent synthetic calibration units, a real test
unit at `t` with law `w·P`, and an equivariant conformity score: the weighted rule, normalizing
by the total weight with the test candidate's included, refuses the test unit with probability at
most `α`. Ties and zero weights are allowed. -/
theorem weighted_target_coverage (P : Measure E) [IsProbabilityMeasure P] {w : E → ℝ≥0}
    (hw : Measurable w) [IsProbabilityMeasure (P.withDensity fun e => (w e : ℝ≥0∞))] (t : ι)
    {S : (ι → E) → ι → ℝ} (hS : Conformal.Equivariant (univ : Finset ι) S) {α : ℝ} (hα : 0 ≤ α)
    (hmeas : MeasurableSet (refuses S w α t)) :
    (Measure.pi fun j => if j = t then P.withDensity (fun e => (w e : ℝ≥0∞)) else P).real
      (refuses S w α t) ≤ α := by
  set μ := Measure.pi fun _ : ι => P with hμ
  set A := refuses S w α t with hA
  have hwm : Measurable fun e => (w e : ℝ) := hw.coe_nnreal_real
  -- the weight integrates to one under the synthetic law
  have hP1 : ∫⁻ e, (w e : ℝ≥0∞) ∂P = 1 := by
    have h := measure_univ (μ := P.withDensity fun e => (w e : ℝ≥0∞))
    rwa [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ] at h
  have hwi : Integrable (fun e => (w e : ℝ)) P := by
    have h := integrable_toReal_of_lintegral_ne_top hw.coe_nnreal_ennreal.aemeasurable
      (by rw [hP1]; exact ENNReal.one_ne_top)
    simpa using h
  have hwint : ∫ e, (w e : ℝ) ∂P = 1 := by
    have h := integral_toReal (μ := P) hw.coe_nnreal_ennreal.aemeasurable
      (ae_of_all _ fun e => ENNReal.coe_lt_top (r := w e))
    simp only [ENNReal.coe_toReal] at h
    rw [h, hP1, ENNReal.toReal_one]
  -- the test coordinate of the synthetic product has the synthetic law
  have hmapt : μ.map (Function.eval t) = P := by
    rw [hμ, Measure.pi_map_eval]
    simp
  have hmapt' : μ.map (fun z : ι → E => z t) = P := hmapt
  have hhi : Integrable (fun z : ι → E => (w (z t) : ℝ)) μ := by
    have h : Integrable (fun e => (w e : ℝ)) (μ.map fun z : ι → E => z t) := by
      rw [hmapt']; exact hwi
    exact (integrable_map_measure h.aestronglyMeasurable (measurable_pi_apply t).aemeasurable).1 h
  have hhint : ∫ z, (w (z t) : ℝ) ∂μ = 1 := by
    have h : AEStronglyMeasurable (fun e => (w e : ℝ)) (μ.map fun z : ι → E => z t) := by
      rw [hmapt']; exact hwi.aestronglyMeasurable
    have h2 := integral_map (μ := μ) (φ := fun z : ι → E => z t)
      (measurable_pi_apply t).aemeasurable h
    rw [hmapt', hwint] at h2
    exact h2.symm
  -- pointwise: the weighted rank theorem over the orderings
  have hpu : Conformal.permsOn (univ : Finset ι) = univ :=
    eq_univ_of_forall fun σ => Conformal.mem_permsOn_univ σ
  have hpt : ∀ z : ι → E, ∑ σ ∈ (univ : Finset (Equiv.Perm ι)),
      A.indicator (fun z => (w (z t) : ℝ)) (z ∘ σ) ≤
        α * ∑ σ ∈ (univ : Finset (Equiv.Perm ι)), (w ((z ∘ σ) t) : ℝ) := by
    intro z
    have hcw := Conformal.coverage_weighted (mem_univ t) hS z (fun e => (w e : ℝ))
      (fun e => NNReal.coe_nonneg _) hα
    rw [hpu] at hcw
    refine (sum_congr rfl fun σ _ => ?_).trans_le hcw
    have hsum : ∑ i, (w (z (σ i)) : ℝ) = ∑ i, (w (z i) : ℝ) :=
      Equiv.sum_comp σ fun i => (w (z i) : ℝ)
    simp only [hA, refuses, Set.indicator, Set.mem_setOf_eq, Function.comp_apply, hsum]
    split_ifs with h1 h2 h2
    · exact absurd h1 (not_le.2 h2)
    · rfl
    · rfl
    · exact absurd (not_lt.1 h2) h1
  -- the target miscoverage is the synthetic expectation of the tilted refusal indicator
  rw [pooled_tilt P hw.coe_nnreal_ennreal t, ← integral_indicator_one hmeas,
    integral_withDensity_eq_integral_smul (f := fun z : ι → E => w (z t))
      (hw.comp (measurable_pi_apply t))]
  have hg : ∀ z : ι → E, w (z t) • A.indicator (1 : (ι → E) → ℝ) z =
      A.indicator (fun z => (w (z t) : ℝ)) z := fun z => by
    by_cases h : z ∈ A
    · simp [Set.indicator, h, NNReal.smul_def]
    · simp [Set.indicator, h]
  simp only [hg]
  have hperm : ∀ σ ∈ (univ : Finset (Equiv.Perm ι)), Measurable fun z : ι → E => z ∘ σ :=
    fun σ _ => measurable_pi_lambda _ fun i => measurable_pi_apply (σ i)
  have hinv : ∀ σ ∈ (univ : Finset (Equiv.Perm ι)), μ.map (fun z => z ∘ σ) = μ :=
    fun σ _ => TimeFrequency.Crossing.iid_invariant P σ
  have hle := integral_le_mul_of_orbit ⟨1, mem_univ _⟩ hperm hinv (hhi.indicator hmeas) hhi hpt
  rwa [hhint, mul_one] at hle

/-- **Slice 3, part 2, the public form.** Synthetic units `Pₓ ⊗ K`, a real test unit `Qₓ ⊗ K` with
the same conditional law `K`, and `Qₓ = w·Pₓ` for the true input density `w`: the weighted rule
with the units' input weights `w(xⱼ)` refuses the real test unit with probability at most `α`. -/
theorem latent_transfer_coverage {X L : Type*} [MeasurableSpace X] [MeasurableSpace L]
    (Px Qx : Measure X) [IsProbabilityMeasure Px] [IsProbabilityMeasure Qx] (K : Kernel X L)
    [IsMarkovKernel K] {w : X → ℝ≥0} (hw : Measurable w)
    (hQ : Qx = Px.withDensity fun x => (w x : ℝ≥0∞)) (t : ι)
    {S : (ι → X × L) → ι → ℝ} (hS : Conformal.Equivariant (univ : Finset ι) S) {α : ℝ}
    (hα : 0 ≤ α) (hmeas : MeasurableSet (refuses S (fun p => w p.1) α t)) :
    (Measure.pi fun j => if j = t then Qx ⊗ₘ K else Px ⊗ₘ K).real
      (refuses S (fun p => w p.1) α t) ≤ α := by
  have e : Qx ⊗ₘ K = (Px ⊗ₘ K).withDensity fun p => (w p.1 : ℝ≥0∞) := by
    rw [hQ, compProd_tilt Px K hw.coe_nnreal_ennreal]
  haveI : IsProbabilityMeasure ((Px ⊗ₘ K).withDensity fun p => (w p.1 : ℝ≥0∞)) := by
    rw [← e]; infer_instance
  rw [e]
  exact weighted_target_coverage (Px ⊗ₘ K) (w := fun p : X × L => w p.1) (hw.comp measurable_fst) t
    hS hα hmeas

end Weighted

/-- A fair coin. -/
def fairCoin : Measure Bool := (2 : ℝ≥0∞)⁻¹ • (Measure.dirac true + Measure.dirac false)

instance : IsProbabilityMeasure fairCoin := by
  constructor
  rw [fairCoin, Measure.smul_apply, Measure.add_apply, measure_univ, measure_univ, smul_eq_mul,
    one_add_one_eq_two, ENNReal.inv_mul_cancel two_ne_zero ENNReal.ofNat_ne_top]

/-- **Witness for part 2.** A fair synthetic input and the weight `2` on `true`, `0` on `false`
(zero weights included): the real input law `w·Pₓ` is a probability law, always `true`. With
units `(input, latent)`, two of them and the score reading the latent, every premise of
`latent_transfer_coverage` holds, for any Markov kernel `K`. -/
theorem transfer_witness :
    let w : Bool → ℝ≥0 := fun b => if b then 2 else 0
    Measurable w ∧ IsProbabilityMeasure (fairCoin.withDensity fun x => (w x : ℝ≥0∞)) ∧
      Conformal.Equivariant (univ : Finset (Fin 2))
        (Conformal.splitScore (fun (_ : Unit) (p : Bool × Bool) => if p.2 then (1 : ℝ) else 0) ())
      ∧ ∀ α : ℝ, MeasurableSet (refuses (ι := Fin 2)
        (Conformal.splitScore (fun (_ : Unit) (p : Bool × Bool) => if p.2 then (1 : ℝ) else 0) ())
        (fun p => w p.1) α 0) := by
  intro w
  refine ⟨measurable_of_finite _, ⟨?_⟩, Conformal.splitScore_equivariant _ _ _,
    fun α => (Set.toFinite _).measurableSet⟩
  have h2 : (w true : ℝ≥0∞) + (w false : ℝ≥0∞) = 2 := by simp [w]
  rw [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ, fairCoin,
    lintegral_smul_measure, lintegral_add_measure, lintegral_dirac, lintegral_dirac, h2,
    smul_eq_mul, ENNReal.inv_mul_cancel two_ne_zero ENNReal.ofNat_ne_top]

/-! ### Part 3: equal input laws, different latent laws -/

/-- The relative sign across the gap: `x₀·x₂`. -/
def relSign (x : Fin 3 → ℝ) : ℝ := x 0 * x 2

/-- **Slice 3, part 3.** All source mass on `(1, 0, 1)`, all target mass on `(1, 0, −1)`, the
input the short views of slice 2 and the latent the relative sign. The input laws coincide, so
the input weight is identically one, and the singleton `{+1}` covers the latent with probability
one in the source and zero in the target. -/
theorem equal_inputs_fail :
    let src : Measure (((Fin 3 → ℝ) × (Fin 2 → Fin 2 → ℝ)) × ℝ) :=
      Measure.dirac (shortView (wave true), relSign (wave true))
    let tgt : Measure (((Fin 3 → ℝ) × (Fin 2 → Fin 2 → ℝ)) × ℝ) :=
      Measure.dirac (shortView (wave false), relSign (wave false))
    src.map Prod.fst = tgt.map Prod.fst ∧
      (tgt.map Prod.fst = (src.map Prod.fst).withDensity 1) ∧
      src {p | p.2 = 1} = 1 ∧ tgt {p | p.2 = 1} = 0 := by
  intro src tgt
  have hs1 : relSign (wave true) = 1 := by
    norm_num [relSign, wave, Matrix.cons_val_two, Matrix.vecHead, Matrix.vecTail]
  have hs2 : relSign (wave false) = -1 := by
    norm_num [relSign, wave, Matrix.cons_val_two, Matrix.vecHead, Matrix.vecTail]
  have hset : MeasurableSet {p : ((Fin 3 → ℝ) × (Fin 2 → Fin 2 → ℝ)) × ℝ | p.2 = 1} :=
    measurableSet_eq_fun measurable_snd measurable_const
  have hmarg : src.map Prod.fst = tgt.map Prod.fst := by
    simp only [src, tgt, Measure.map_dirac' measurable_fst, shortView_eq]
  refine ⟨hmarg, by rw [withDensity_one, hmarg], ?_, ?_⟩
  · simp only [src]
    rw [Measure.dirac_apply' _ hset]
    simp [Set.indicator, hs1]
  · simp only [tgt]
    rw [Measure.dirac_apply' _ hset]
    norm_num [Set.indicator, hs2]

/-- **Slice 3, part 3, the failing premise.** No conditional law `K` reproduces both joint laws
from their common input law: the common-conditional premise of part 1 fails. -/
theorem no_common_kernel :
    ¬∃ K : Kernel ((Fin 3 → ℝ) × (Fin 2 → Fin 2 → ℝ)) ℝ,
      Measure.dirac (shortView (wave true), relSign (wave true)) =
          Measure.dirac (shortView (wave true)) ⊗ₘ K ∧
        Measure.dirac (shortView (wave false), relSign (wave false)) =
          Measure.dirac (shortView (wave false)) ⊗ₘ K := by
  rintro ⟨K, h1, h2⟩
  obtain ⟨-, -, hsrc, htgt⟩ := equal_inputs_fail
  rw [h1] at hsrc
  rw [h2, ← shortView_eq] at htgt
  rw [hsrc] at htgt
  exact one_ne_zero htgt

#print axioms compProd_tilt
#print axioms change_of_law
#print axioms change_of_law_finite
#print axioms pooled_tilt
#print axioms denominator_pos_ae
#print axioms weighted_target_coverage
#print axioms latent_transfer_coverage
#print axioms transfer_witness
#print axioms equal_inputs_fail
#print axioms no_common_kernel

end

end TimeFrequency.ConformalAudio
