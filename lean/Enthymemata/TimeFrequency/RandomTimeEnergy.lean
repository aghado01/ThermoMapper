import Enthymemata.TimeFrequency.AdditiveEnergyCounts
import Mathlib.Probability.HasLaw
import Mathlib.Probability.Independence.Basic
import Mathlib.Probability.Moments.Variance
import Mathlib.Probability.UniformOn

/-!
# The energy of a flat spectrum at random times (S45)

Let `f` be the flat-spectrum signal of S40 on a set `S` of `s` frequencies, and `t₁, …, t_m`
independent uniform times on `ZMod N`. The sampled energy `Y = (1/m)·Σₗ |f(tₗ)|²` has mean `1`
and variance `(E[S]/s² − 1)/m` (`sampledEnergy_mean`, `sampledEnergy_variance`), so Chebyshev's
inequality bounds `P(|Y − 1| ≥ τ)` by `(E[S]/s² − 1)/(m τ²)` (`sampledEnergy_chebyshev`).

* `sampledEnergy_variance_interval`: `((2s² + 1)/(3s) − 1)/m` for an interval with `2s − 1 ≤ N`.
* `sampledEnergy_variance_sidon`: `(1 − 1/s)/m` when all pairwise sums are distinct.
* `uniform_times_witness`: the coordinates of a product of uniform laws meet the hypotheses.
-/

open Finset MeasureTheory ProbabilityTheory
open scoped Combinatorics.Additive

namespace TimeFrequency.SampleEnergy

variable {N : ℕ} [NeZero N] {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}

/-- A uniform time averages: `𝔼 g(t) = (1/N)·Σₖ g(k)`. -/
theorem integral_uniform {t : Ω → ZMod N} (ht : HasLaw t (uniformOn Set.univ) μ)
    (g : ZMod N → ℝ) : ∫ ω, g (t ω) ∂μ = (∑ k, g k) / N := by
  have h := ht.integral_comp (f := g) (measurable_of_finite g).aestronglyMeasurable
  simp only [Function.comp_def] at h
  have hk : ∀ k : ZMod N, (uniformOn Set.univ : Measure (ZMod N)).real {k} = 1 / N := by
    intro k
    rw [measureReal_def, uniformOn_univ, Measure.count_singleton, ZMod.card, ENNReal.toReal_div]
    simp
  rw [h, integral_fintype Integrable.of_finite]
  simp only [hk, smul_eq_mul, ← Finset.mul_sum]
  ring

/-- The sampled energy `Y = (1/m)·Σₗ |f(tₗ)|²` of the flat spectrum on `S`. -/
noncomputable def sampledEnergy {m : ℕ} (S : Finset (ZMod N)) (t : Fin m → Ω → ZMod N) (ω : Ω) :
    ℝ :=
  (1 / (m : ℝ)) * ∑ l, ‖synth (flat S) (t l ω)‖ ^ 2

omit [MeasurableSpace Ω] in
theorem sampledEnergy_eq {m : ℕ} (S : Finset (ZMod N)) (t : Fin m → Ω → ZMod N) :
    sampledEnergy S t = (1 / (m : ℝ)) • ∑ l, fun ω => ‖synth (flat S) (t l ω)‖ ^ 2 := by
  funext ω
  simp [sampledEnergy, Finset.sum_apply]

theorem memLp_energy {t : Ω → ZMod N} (ht : AEMeasurable t μ) [IsFiniteMeasure μ]
    (S : Finset (ZMod N)) : MemLp (fun ω => ‖synth (flat S) (t ω)‖ ^ 2) 2 μ := by
  have hm : AEMeasurable (fun ω => ‖synth (flat S) (t ω)‖ ^ 2) μ :=
    (measurable_of_finite fun k => ‖synth (flat S) k‖ ^ 2).comp_aemeasurable ht
  refine MemLp.of_bound hm.aestronglyMeasurable (∑ k, ‖synth (flat S) k‖ ^ 2)
    (ae_of_all _ fun ω => ?_)
  rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  exact Finset.single_le_sum (f := fun k => ‖synth (flat S) k‖ ^ 2)
    (fun k _ => by positivity) (mem_univ (t ω))

/-- **S45, mean.** `𝔼 Y = 1`. -/
theorem sampledEnergy_mean [IsProbabilityMeasure μ] {m : ℕ} (hm : 0 < m) {S : Finset (ZMod N)}
    (hS : S.Nonempty) {t : Fin m → Ω → ZMod N} (ht : ∀ l, HasLaw (t l) (uniformOn Set.univ) μ) :
    μ[sampledEnergy S t] = 1 := by
  have hmR : (m : ℝ) ≠ 0 := by exact_mod_cast hm.ne'
  unfold sampledEnergy
  rw [integral_const_mul, integral_finsetSum _ fun l _ =>
    (memLp_energy (ht l).aemeasurable S).integrable one_le_two]
  have h1 : ∀ l, ∫ ω, ‖synth (flat S) (t l ω)‖ ^ 2 ∂μ = 1 := fun l => by
    rw [integral_uniform (ht l) (fun k => ‖synth (flat S) k‖ ^ 2), flat_mean_sq hS]
  simp only [h1, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one]
  field_simp

/-- **S45, variance.** `Var Y = (E[S]/s² − 1)/m`. -/
theorem sampledEnergy_variance [IsProbabilityMeasure μ] {m : ℕ} (hm : 0 < m)
    {S : Finset (ZMod N)} (hS : S.Nonempty) {t : Fin m → Ω → ZMod N}
    (ht : ∀ l, HasLaw (t l) (uniformOn Set.univ) μ) (hind : iIndepFun t μ) :
    Var[sampledEnergy S t; μ] = ((E[S] : ℝ) / (S.card : ℝ) ^ 2 - 1) / m := by
  have hmR : (m : ℝ) ≠ 0 := by exact_mod_cast hm.ne'
  set X : Fin m → Ω → ℝ := fun l ω => ‖synth (flat S) (t l ω)‖ ^ 2 with hX
  have hXL : ∀ l, MemLp (X l) 2 μ := fun l => memLp_energy (ht l).aemeasurable S
  have hXind : iIndepFun X μ :=
    hind.comp (fun _ k => ‖synth (flat S) k‖ ^ 2) (fun _ => measurable_of_finite _)
  have hvar : ∀ l, Var[X l; μ] = (E[S] : ℝ) / (S.card : ℝ) ^ 2 - 1 := by
    intro l
    rw [variance_eq_integral (hXL l).aemeasurable]
    have hmean : μ[X l] = 1 := by
      simp only [hX]
      rw [integral_uniform (ht l) (fun k => ‖synth (flat S) k‖ ^ 2), flat_mean_sq hS]
    rw [hmean, integral_uniform (ht l) (fun k => (‖synth (flat S) k‖ ^ 2 - 1) ^ 2),
      flat_variance hS]
  rw [sampledEnergy_eq, variance_smul, IndepFun.variance_sum (fun l _ => hXL l)
    (fun i _ j _ hij => hXind.indepFun hij)]
  simp only [hvar, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  field_simp

/-- **S45, Chebyshev.** `P(|Y − 1| ≥ τ) ≤ (E[S]/s² − 1)/(m τ²)`. -/
theorem sampledEnergy_chebyshev [IsProbabilityMeasure μ] {m : ℕ} (hm : 0 < m)
    {S : Finset (ZMod N)} (hS : S.Nonempty) {t : Fin m → Ω → ZMod N}
    (ht : ∀ l, HasLaw (t l) (uniformOn Set.univ) μ) (hind : iIndepFun t μ) {τ : ℝ} (hτ : 0 < τ) :
    μ {ω | τ ≤ |sampledEnergy S t ω - 1|} ≤
      ENNReal.ofReal (((E[S] : ℝ) / (S.card : ℝ) ^ 2 - 1) / (m * τ ^ 2)) := by
  have hY : MemLp (sampledEnergy S t) 2 μ :=
    (memLp_finsetSum univ fun l _ => memLp_energy (ht l).aemeasurable S).const_mul (1 / (m : ℝ))
  have h := meas_ge_le_variance_div_sq hY hτ
  rw [sampledEnergy_mean hm hS ht, sampledEnergy_variance hm hS ht hind, div_div] at h
  exact h

/-- **S45, an interval.** For `S = {0, …, s − 1}` with `2s − 1 ≤ N`,
`Var Y = ((2s² + 1)/(3s) − 1)/m`. -/
theorem sampledEnergy_variance_interval [IsProbabilityMeasure μ] {m s : ℕ} (hm : 0 < m)
    (hs : 0 < s) (hN : 2 * s - 1 ≤ N) {t : Fin m → Ω → ZMod N}
    (ht : ∀ l, HasLaw (t l) (uniformOn Set.univ) μ) (hind : iIndepFun t μ) :
    Var[sampledEnergy ((range s).image fun i : ℕ => (i : ZMod N)) t; μ] =
      ((2 * (s : ℝ) ^ 2 + 1) / (3 * s) - 1) / m := by
  have hS : ((range s).image fun i : ℕ => (i : ZMod N)).Nonempty :=
    (nonempty_range_iff.2 hs.ne').image _
  rw [sampledEnergy_variance hm hS ht hind, ← flat_mean_fourth hS, flat_fourth_interval s hs hN]

/-- **S45, all pairwise sums distinct.** `Var Y = (1 − 1/s)/m`. -/
theorem sampledEnergy_variance_sidon [IsProbabilityMeasure μ] {m : ℕ} (hm : 0 < m)
    {S : Finset (ZMod N)} (hS : S.Nonempty)
    (hsid : ∀ a ∈ S, ∀ b ∈ S, ∀ c ∈ S, ∀ d ∈ S, a + b = c + d → (a = c ∧ b = d) ∨ (a = d ∧ b = c))
    {t : Fin m → Ω → ZMod N} (ht : ∀ l, HasLaw (t l) (uniformOn Set.univ) μ)
    (hind : iIndepFun t μ) :
    Var[sampledEnergy S t; μ] = (1 - 1 / (S.card : ℝ)) / m := by
  have hs : (0 : ℝ) < S.card := by exact_mod_cast hS.card_pos
  have hle : S.card ≤ 2 * S.card ^ 2 := by nlinarith [hS.card_pos]
  rw [sampledEnergy_variance hm hS ht hind, addEnergy_sidon S hsid, Nat.cast_sub hle]
  push_cast
  congr 1
  field_simp
  ring

/-- Independent uniform times exist: the coordinates of the product of `m` uniform laws on
`ZMod N`. -/
theorem uniform_times_witness (m : ℕ) :
    let P := Measure.pi fun _ : Fin m => (uniformOn Set.univ : Measure (ZMod N))
    (∀ l, HasLaw (fun z : Fin m → ZMod N => z l) (uniformOn Set.univ) P) ∧
      iIndepFun (fun l (z : Fin m → ZMod N) => z l) P := by
  intro P
  refine ⟨fun l => ⟨(measurable_pi_apply l).aemeasurable,
    (measurePreserving_eval (fun _ : Fin m => (uniformOn Set.univ : Measure (ZMod N))) l).map_eq⟩,
    ?_⟩
  exact iIndepFun_pi fun _ => aemeasurable_id

/-- `{0, 1, 3}` has all pairwise sums distinct in `ZMod 7`, so its variance is `(2/3)/m`. -/
theorem sidon_seven :
    ∀ a ∈ ({0, 1, 3} : Finset (ZMod 7)), ∀ b ∈ ({0, 1, 3} : Finset (ZMod 7)),
      ∀ c ∈ ({0, 1, 3} : Finset (ZMod 7)), ∀ d ∈ ({0, 1, 3} : Finset (ZMod 7)),
        a + b = c + d → (a = c ∧ b = d) ∨ (a = d ∧ b = c) := by
  decide

#print axioms sampledEnergy_mean
#print axioms sampledEnergy_variance
#print axioms sampledEnergy_chebyshev
#print axioms sampledEnergy_variance_interval
#print axioms sampledEnergy_variance_sidon
#print axioms uniform_times_witness
#print axioms sidon_seven

end TimeFrequency.SampleEnergy
