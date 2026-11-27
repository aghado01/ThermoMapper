import Enthymemata.BARS.PoissonKnots

/-!
# S129b under the hypotheses as posed (S135)

Statement S135 of `issues/lean/open-remainder-statements-brief.md`. The `K` pairs `(A_k, τ_k)`
mutually independent, and each amplitude independent of its location, give the mutual
independence of all `2K` variables that `second_moment_fixed_count` assumes.

* `iIndepFun_sumElim_of_pairs`: the pairs' independence and the independence within each pair
  give `iIndepFun (Sum.elim A τ)`.
* `second_moment_fixed_count_pairs`: S129b under the posed hypotheses.
* `pairs_witness`: one pair, a Rademacher amplitude and a location of any law, on a product
  space, meets both hypotheses.
-/

open Finset MeasureTheory ProbabilityTheory

namespace BARS

variable {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}

/-- **S135.** If the pairs `(A_k, τ_k)` are mutually independent and each `A_k` is independent of
`τ_k`, then all `2K` variables are mutually independent. -/
theorem iIndepFun_sumElim_of_pairs {K : ℕ} {A τ : Fin K → Ω → ℝ}
    (hpair : iIndepFun (fun k ω => (A k ω, τ k ω)) μ) (hwithin : ∀ k, IndepFun (A k) (τ k) μ) :
    iIndepFun (Sum.elim A τ) μ := by
  classical
  haveI := hpair.isProbabilityMeasure
  rw [iIndepFun_iff_measure_inter_preimage_eq_mul]
  intro S sets hS
  -- the constraints on each pair, `univ` where there is none
  set s : Fin K → Set ℝ := fun k => if k ∈ S.toLeft then sets (Sum.inl k) else Set.univ with hs
  set u : Fin K → Set ℝ := fun k => if k ∈ S.toRight then sets (Sum.inr k) else Set.univ with hu
  have hsm : ∀ k, MeasurableSet (s k) := fun k => by
    simp only [hs]; split_ifs with h
    · exact hS _ (mem_toLeft.1 h)
    · exact MeasurableSet.univ
  have hum : ∀ k, MeasurableSet (u k) := fun k => by
    simp only [hu]; split_ifs with h
    · exact hS _ (mem_toRight.1 h)
    · exact MeasurableSet.univ
  have hinter : (⋂ i ∈ S, Sum.elim A τ i ⁻¹' sets i) =
      ⋂ k ∈ (univ : Finset (Fin K)), (fun ω => (A k ω, τ k ω)) ⁻¹' (s k ×ˢ u k) := by
    ext ω
    simp only [Set.mem_iInter, Set.mem_preimage, Set.mem_prod, mem_univ, forall_const, hs, hu]
    constructor
    · intro h k
      refine ⟨?_, ?_⟩
      · split_ifs with hk
        · exact h _ (mem_toLeft.1 hk)
        · trivial
      · split_ifs with hk
        · exact h _ (mem_toRight.1 hk)
        · trivial
    · rintro h (k | k) hk
      · have := (h k).1
        rwa [if_pos (mem_toLeft.2 hk)] at this
      · have := (h k).2
        rwa [if_pos (mem_toRight.2 hk)] at this
  rw [hinter, hpair.measure_inter_preimage_eq_mul univ fun k _ => (hsm k).prod (hum k)]
  have hfac : ∀ k, μ ((fun ω => (A k ω, τ k ω)) ⁻¹' (s k ×ˢ u k)) =
      μ (A k ⁻¹' s k) * μ (τ k ⁻¹' u k) := fun k => by
    rw [show (fun ω => (A k ω, τ k ω)) ⁻¹' (s k ×ˢ u k) = A k ⁻¹' s k ∩ τ k ⁻¹' u k from rfl]
    exact (hwithin k).measure_inter_preimage_eq_mul _ _ (hsm k) (hum k)
  rw [prod_congr rfl fun k _ => hfac k, prod_mul_distrib, ← toLeft_disjSum_toRight (u := S),
    prod_disjSum]
  congr 1
  · simp only [Sum.elim_inl]
    rw [← univ_inter S.toLeft, ← prod_ite_mem]
    refine prod_congr rfl fun k _ => ?_
    simp only [hs]
    split_ifs
    · rfl
    · rw [Set.preimage_univ, measure_univ]
  · simp only [Sum.elim_inr]
    rw [← univ_inter S.toRight, ← prod_ite_mem]
    refine prod_congr rfl fun k _ => ?_
    simp only [hu]
    split_ifs
    · rfl
    · rw [Set.preimage_univ, measure_univ]

/-- **S135, S129b as posed.** With the pairs mutually independent and each amplitude independent of
its location, the second moment at a fixed count is `K·σ²·∫ g·g′ dν`. -/
theorem second_moment_fixed_count_pairs {K : ℕ} (A τ : Fin K → Ω → ℝ)
    (hpair : iIndepFun (fun k ω => (A k ω, τ k ω)) μ) (hwithin : ∀ k, IndepFun (A k) (τ k) μ)
    (hAm : ∀ k, Measurable (A k)) (hτm : ∀ k, Measurable (τ k))
    (hA2 : ∀ k, MemLp (A k) 2 μ) (hA0 : ∀ k, ∫ ω, A k ω ∂μ = 0) {σ2 : ℝ}
    (hAσ : ∀ k, ∫ ω, A k ω ^ 2 ∂μ = σ2) (ν : Measure ℝ) (hτ : ∀ k, μ.map (τ k) = ν)
    (g g' : ℝ → ℝ) (hg : Measurable g) (hg' : Measurable g') {C : ℝ} (hgC : ∀ x, |g x| ≤ C)
    (hg'C : ∀ x, |g' x| ≤ C) :
    ∫ ω, (∑ k, A k ω * g (τ k ω)) * (∑ k, A k ω * g' (τ k ω)) ∂μ =
      K * σ2 * ∫ x, g x * g' x ∂ν :=
  second_moment_fixed_count A τ (iIndepFun_sumElim_of_pairs hpair hwithin) hAm hτm hA2
    hA0 hAσ ν hτ g g' hg hg' hgC hg'C

/-- **S135's witness.** One pair on `ℝ × ℝ` under `rademacher ⊗ ν`: the amplitude is the first
coordinate and the location the second, so the pair family is independent and the amplitude is
independent of its location. -/
theorem pairs_witness (ν : Measure ℝ) [IsProbabilityMeasure ν] :
    iIndepFun (fun (_ : Fin 1) (ω : ℝ × ℝ) => (ω.1, ω.2)) (rademacher.prod ν) ∧
      IndepFun (fun ω : ℝ × ℝ => ω.1) (fun ω => ω.2) (rademacher.prod ν) := by
  refine ⟨?_, indepFun_prod measurable_id measurable_id⟩
  rw [iIndepFun_iff_measure_inter_preimage_eq_mul]
  intro S sets _
  rcases Finset.eq_empty_or_nonempty S with rfl | hS
  · simp
  · have hS1 : S = {0} := by
      ext k; simp only [mem_singleton, Fin.fin_one_eq_zero k, iff_true]
      obtain ⟨j, hj⟩ := hS
      rwa [Fin.fin_one_eq_zero j] at hj
    subst hS1
    simp

end BARS
