import Enthymemata.GenerativePrior.SignPatterns
import Mathlib.Topology.Baire.Lemmas
import Mathlib.Topology.Baire.CompleteMetrizable
import Mathlib.Topology.Algebra.Module.FiniteDimension

/-!
# The linear pieces of one ReLU layer (S41)

For rows `a i` and the layer `L x = (max 0 (a i x))ᵢ`:

* `relu_eq_masked_closure`: `L` agrees with the masked linear map `M_s` on the closure of the
  sign cell `s` (the closed cell `weakCell` contains it).
* `mem_closure_signCell`: when every row is nonzero, every point lies in the closure of some
  nonempty sign cell, because the complement of the hyperplanes is dense.
* `relu_range_cover`: so the range of `L` lies in the union of the ranges of `M_s` over the strict
  patterns, at most `2·Σ_{j<k} C(n − 1, j)` subspaces, each of dimension at most `k`.
* `zero_row_facts`: a zero row has no strict cells and a zero output; the closed cells of all
  `2ⁿ` patterns still cover the range.
-/

open Finset Module Topology

namespace GenerativePrior

variable {ι E : Type*} [Fintype ι] [DecidableEq ι] [NormedAddCommGroup E] [NormedSpace ℝ E]
  [FiniteDimensional ℝ E] (A : ι → E →ₗ[ℝ] ℝ)

/-- The masked linear map `M_s`: row `i` if `i ∈ s`, zero otherwise. -/
noncomputable def maskedMap (s : Finset ι) : E →ₗ[ℝ] ι → ℝ :=
  LinearMap.pi fun i => if i ∈ s then A i else 0

/-- The closed cell of a pattern: weak signs. -/
def weakCell (s : Finset ι) : Set E := {x | ∀ i, if i ∈ s then 0 ≤ A i x else A i x ≤ 0}

omit [Fintype ι] [FiniteDimensional ℝ E] in
theorem relu_eq_masked_weak {s : Finset ι} {x : E} (hx : x ∈ weakCell A s) :
    (fun i => max 0 (A i x)) = maskedMap A s x := by
  funext i
  have h := hx i
  change max 0 (A i x) = (if i ∈ s then A i else 0) x
  split_ifs with hi
  · rw [if_pos hi] at h
    exact max_eq_right h
  · rw [if_neg hi] at h
    exact max_eq_left h

omit [Fintype ι] in
theorem isClosed_weakCell (s : Finset ι) : IsClosed (weakCell A s) := by
  have hc : ∀ i, Continuous (A i) := fun i => LinearMap.continuous_of_finiteDimensional _
  have : weakCell A s = ⋂ i, {x | if i ∈ s then 0 ≤ A i x else A i x ≤ 0} := by
    ext x
    simp [weakCell]
  rw [this]
  refine isClosed_iInter fun i => ?_
  by_cases hi : i ∈ s
  · simp only [hi, if_true]
    exact isClosed_le continuous_const (hc i)
  · simp only [hi, if_false]
    exact isClosed_le (hc i) continuous_const

omit [Fintype ι] in
theorem closure_signCell_subset (s : Finset ι) : closure (signCell A s) ⊆ weakCell A s := by
  refine closure_minimal (fun x hx i => ?_) (isClosed_weakCell A s)
  have h := hx i
  split_ifs at h ⊢
  · exact h.le
  · exact h.le

omit [Fintype ι] in
/-- **S41, one ReLU layer.** `L = M_s` on the closure of the sign cell `s`. -/
theorem relu_eq_masked_closure {s : Finset ι} {x : E} (hx : x ∈ closure (signCell A s)) :
    (fun i => max 0 (A i x)) = maskedMap A s x :=
  relu_eq_masked_weak A (closure_signCell_subset A s hx)

omit [FiniteDimensional ℝ E] in
theorem mem_signCell_pattern {x : E} (hx : x ∈ offHyperplanes A) :
    x ∈ signCell A (univ.filter fun i => 0 < A i x) := by
  intro i
  have h := hx i
  by_cases hi : 0 < A i x
  · simp [hi]
  · simp only [Finset.mem_filter, Finset.mem_univ, true_and, hi, if_false]
    exact lt_of_le_of_ne (not_lt.1 hi) h

omit [Fintype ι] [DecidableEq ι] in
theorem dense_offHyperplanes [Finite ι] (hA : ∀ i, A i ≠ 0) : Dense (offHyperplanes A) := by
  have hc : ∀ i, Continuous (A i) := fun i => LinearMap.continuous_of_finiteDimensional _
  have e : offHyperplanes A = ⋂ i, {x | A i x ≠ 0} := by
    ext x
    simp [offHyperplanes]
  rw [e]
  refine dense_iInter_of_isOpen (fun i => isOpen_ne_fun (hc i) continuous_const) fun i => ?_
  have hker : {x | A i x ≠ 0} = ((LinearMap.ker (A i) : Submodule ℝ E) : Set E)ᶜ := by
    ext x
    simp
  rw [hker, ← interior_eq_empty_iff_dense_compl]
  by_contra hne
  have := Submodule.eq_top_of_nonempty_interior' _ (Set.nonempty_iff_ne_empty.2 hne)
  exact hA i (LinearMap.ker_eq_top.1 this)

/-- **S41, one ReLU layer.** With every row nonzero, every point lies in the closure of some
nonempty sign cell. -/
theorem mem_closure_signCell (hA : ∀ i, A i ≠ 0) (x : E) :
    ∃ s ∈ strictPatterns A, x ∈ closure (signCell A s) := by
  have hcov : offHyperplanes A ⊆ ⋃ s : Finset ι, signCell A s := fun y hy =>
    Set.mem_iUnion.2 ⟨_, mem_signCell_pattern A hy⟩
  have hx : x ∈ closure (⋃ s : Finset ι, signCell A s) := by
    have h1 : x ∈ closure (offHyperplanes A) := by
      rw [(dense_offHyperplanes A hA).closure_eq]
      trivial
    exact closure_mono hcov h1
  rw [closure_iUnion_of_finite] at hx
  obtain ⟨s, hs⟩ := Set.mem_iUnion.1 hx
  refine ⟨s, (mem_strictPatterns A).2 ?_, hs⟩
  by_contra hne
  rw [Set.not_nonempty_iff_eq_empty] at hne
  rw [hne, closure_empty] at hs
  exact hs

/-- **S41, one ReLU layer.** With every row nonzero, the range of the layer lies in the union of
the ranges of the masked maps over the strict patterns: at most `2·Σ_{j<k} C(n − 1, j)` subspaces,
each of dimension at most `k = dim E`. -/
theorem relu_range_cover (hA : ∀ i, A i ≠ 0) (a : ι) :
    (∀ x : E, ∃ s ∈ strictPatterns A,
        (fun i => max 0 (A i x)) ∈ LinearMap.range (maskedMap A s)) ∧
      (strictPatterns A).card ≤ 2 * ∑ j ∈ range (finrank ℝ E), (Fintype.card ι - 1).choose j ∧
      ∀ s, finrank ℝ (LinearMap.range (maskedMap A s)) ≤ finrank ℝ E := by
  refine ⟨fun x => ?_, strictPatterns_bound A a, fun s => LinearMap.finrank_range_le _⟩
  obtain ⟨s, hs, hx⟩ := mem_closure_signCell A hA x
  exact ⟨s, hs, ⟨x, (relu_eq_masked_closure A hx).symm⟩⟩

omit [FiniteDimensional ℝ E] in
/-- **S41, a zero row.** A zero row has no strict cells, so the strict-pattern cover says nothing,
and its output is always `0`. The closed cells of all `2ⁿ` patterns still cover the range:
`L x = M_s x` for `s = {i | 0 < a i x}`. -/
theorem zero_row_facts {a : ι} (ha : A a = 0) :
    strictPatterns A = ∅ ∧ (∀ x : E, max 0 (A a x) = 0) ∧
      ∀ x : E, (fun i => max 0 (A i x)) = maskedMap A (univ.filter fun i => 0 < A i x) x := by
  refine ⟨?_, fun x => by simp [ha], fun x => relu_eq_masked_weak A fun i => ?_⟩
  · rw [Finset.eq_empty_iff_forall_notMem]
    intro s hs
    obtain ⟨x, hx⟩ := (mem_strictPatterns A).1 hs
    have h := hx a
    split_ifs at h <;> simp [ha] at h
  · by_cases hi : 0 < A i x
    · simp [hi, hi.le]
    · simp only [Finset.mem_filter, Finset.mem_univ, true_and, hi, if_false]
      exact not_lt.1 hi

/-- The coordinate rows of the plane are nonzero, so `relu_range_cover` applies to them. -/
theorem relu_cover_witness :
    ∀ x : Fin 2 → ℝ, ∃ s ∈ strictPatterns
      (fun i : Fin 2 ↦ LinearMap.proj i : Fin 2 → (Fin 2 → ℝ) →ₗ[ℝ] ℝ),
        (fun i => max 0 (x i)) ∈ LinearMap.range (maskedMap
          (fun i : Fin 2 ↦ LinearMap.proj i : Fin 2 → (Fin 2 → ℝ) →ₗ[ℝ] ℝ) s) := by
  intro x
  have h := (relu_range_cover (fun i : Fin 2 ↦ LinearMap.proj i : Fin 2 → (Fin 2 → ℝ) →ₗ[ℝ] ℝ)
    (fun i hi => by
      have := congrArg (fun f => f (fun j => if j = i then (1 : ℝ) else 0)) hi
      simp at this) 0).1 x
  simpa using h

#print axioms relu_eq_masked_closure
#print axioms mem_closure_signCell
#print axioms relu_range_cover
#print axioms zero_row_facts
#print axioms relu_cover_witness

end GenerativePrior
