import Enthymemata.BAMRS.SurfaceCarrier
import Enthymemata.Spline.Enumeration
import Mathlib.Topology.Instances.Real.Lemmas

/-!
# The stratified candidate set (S58)

Statement S58 of `issues/lean/free-knot-spline-statements-brief.md`, on the surface carrier
`BoxSurface` of `SurfaceCarrier.lean`, over a domain box whose ends are breaks.

* `axisDeriv_eq_zero`: at a local maximum relative to the domain box, the derivative along every
  axis whose coordinate is not on a break vanishes. `localMax_strata` (S58a) is its reading in two
  variables: a lattice vertex, a point of a cell edge where the derivative along the edge
  vanishes, or a point inside a cell where both partial derivatives vanish.
* `candidates_finite` (S58b): the candidate set is finite when no edge restriction is flat and the
  cells hold finitely many interior critical points. `diagonal_maxima_infinite`: `−(u − v)²`
  has a local maximum at every point of the diagonal, so the second hypothesis can fail.
* `enclosure` (S58c): discarding only cells certified to hold no interior critical point (S50c's
  certificate) keeps every interior critical point in a returned cell.
-/

open Set Filter Topology Polynomial

namespace BAMRS

namespace BoxSurface

variable {d : ℕ} {κ : Type*} (S : BoxSurface d κ)

/-- The derivative along axis `j` at `y` of the polynomial in force. -/
noncomputable def axisDeriv (j : Fin d) (y : Fin d → ℝ) : ℝ :=
  (derivative ((S.restrictAxis j y).piece (y j))).eval (y j)

/-- At a local maximum relative to a domain box whose ends are breaks, the derivative along every
axis whose coordinate is not on a break vanishes. -/
theorem axisDeriv_eq_zero {L U y : Fin d → ℝ} (hL : ∀ i, L i ∈ S.breaks i)
    (hU : ∀ i, U i ∈ S.breaks i) (hy : y ∈ Icc L U) (h : IsLocalMaxOn S.eval (Icc L U) y)
    {j : Fin d} (hj : y j ∉ S.breaks j) : S.axisDeriv j y = 0 := by
  have hLj : L j < y j := lt_of_le_of_ne (hy.1 j) fun e => hj (e ▸ hL j)
  have hUj : y j < U j := lt_of_le_of_ne (hy.2 j) fun e => hj (e.symm ▸ hU j)
  set g : ℝ → (Fin d → ℝ) := fun t => Function.update y j t
  have hg : Continuous g := continuous_const.update j continuous_id
  have hgy : g (y j) = y := Function.update_eq_self j y
  have hmem : ∀ᶠ t in 𝓝 (y j), g t ∈ Icc L U := by
    filter_upwards [Ioo_mem_nhds hLj hUj] with t ht
    refine ⟨fun i => ?_, fun i => ?_⟩
    · by_cases hi : i = j
      · subst hi; simp only [g, Function.update_self]; exact ht.1.le
      · simp only [g, Function.update_of_ne hi]; exact hy.1 i
    · by_cases hi : i = j
      · subst hi; simp only [g, Function.update_self]; exact ht.2.le
      · simp only [g, Function.update_of_ne hi]; exact hy.2 i
  have ht : Tendsto g (𝓝 (y j)) (𝓝[Icc L U] y) :=
    tendsto_nhdsWithin_iff.2 ⟨by simpa [hgy] using hg.tendsto (y j), hmem⟩
  have h1 : ∀ᶠ t in 𝓝 (y j), S.eval (g t) ≤ S.eval y := ht.eventually h
  set c := S.restrictAxis j y
  have hc : ∀ t, c.eval t = S.eval (g t) := fun t => S.restrictAxis_eval j y t
  have he := c.eval_eventuallyEq_of_notMem (show y j ∉ c.breaks from hj)
  have h2 : IsLocalMax (fun t => (c.piece (y j)).eval t) (y j) := by
    filter_upwards [h1, he] with t ht het
    calc (c.piece (y j)).eval t = c.eval t := het.symm
      _ = S.eval (g t) := hc t
      _ ≤ S.eval y := ht
      _ = S.eval (g (y j)) := by rw [hgy]
      _ = c.eval (y j) := (hc _).symm
      _ = (c.piece (y j)).eval (y j) := he.eq_of_nhds
  exact h2.hasDerivAt_eq_zero ((c.piece (y j)).hasDerivAt (y j))

/-- **S58a.** In two variables, a local maximum relative to the domain box is a lattice vertex, or
a point of a cell edge where the derivative along the edge vanishes, or a point inside a cell
where both partial derivatives vanish. -/
theorem localMax_strata (S : BoxSurface 2 κ) {L U y : Fin 2 → ℝ} (hL : ∀ i, L i ∈ S.breaks i)
    (hU : ∀ i, U i ∈ S.breaks i) (hy : y ∈ Icc L U) (h : IsLocalMaxOn S.eval (Icc L U) y) :
    (y 0 ∈ S.breaks 0 ∧ y 1 ∈ S.breaks 1) ∨
      (y 0 ∈ S.breaks 0 ∧ y 1 ∉ S.breaks 1 ∧ S.axisDeriv 1 y = 0) ∨
      (y 0 ∉ S.breaks 0 ∧ y 1 ∈ S.breaks 1 ∧ S.axisDeriv 0 y = 0) ∨
      (y 0 ∉ S.breaks 0 ∧ y 1 ∉ S.breaks 1 ∧ S.axisDeriv 0 y = 0 ∧ S.axisDeriv 1 y = 0) := by
  have hz := fun j (hj : y j ∉ S.breaks j) => S.axisDeriv_eq_zero hL hU hy h hj
  by_cases h0 : y 0 ∈ S.breaks 0 <;> by_cases h1 : y 1 ∈ S.breaks 1
  · exact Or.inl ⟨h0, h1⟩
  · exact Or.inr (Or.inl ⟨h0, h1, hz 1 h1⟩)
  · exact Or.inr (Or.inr (Or.inl ⟨h0, h1, hz 0 h0⟩))
  · exact Or.inr (Or.inr (Or.inr ⟨h0, h1, hz 0 h0, hz 1 h1⟩))

/-- The candidate set: the points of the box at which the derivative along every axis whose
coordinate is not on a break vanishes. -/
def candidateSet (L U : Fin d → ℝ) : Set (Fin d → ℝ) :=
  {y | y ∈ Icc L U ∧ ∀ j, y j ∉ S.breaks j → S.axisDeriv j y = 0}

theorem restrictAxis_update (j : Fin d) (y : Fin d → ℝ) (s : ℝ) :
    S.restrictAxis j (Function.update y j s) = S.restrictAxis j y := by
  unfold restrictAxis
  simp only [Function.update_idem]

/-- **S58b.** In two variables the candidate set is finite when no edge restriction is flat and
the cells hold finitely many interior critical points. -/
theorem candidates_finite (S : BoxSurface 2 κ) {L U : Fin 2 → ℝ}
    (hedge : ∀ j : Fin 2, ∀ x : Fin 2 → ℝ, x (1 - j) ∈ S.breaks (1 - j) →
      ∀ t ∈ Ioo (L j) (U j), derivative ((S.restrictAxis j x).piece t) ≠ 0)
    (hint : {y | y ∈ Icc L U ∧ y 0 ∉ S.breaks 0 ∧ y 1 ∉ S.breaks 1 ∧
      S.axisDeriv 0 y = 0 ∧ S.axisDeriv 1 y = 0}.Finite) :
    (S.candidateSet L U).Finite := by
  classical
  have hvert : {y : Fin 2 → ℝ | y 0 ∈ S.breaks 0 ∧ y 1 ∈ S.breaks 1}.Finite := by
    refine ((S.breaks 0 ×ˢ S.breaks 1).finite_toSet.image fun p => ![p.1, p.2]).subset ?_
    rintro y ⟨h0, h1⟩
    exact ⟨(y 0, y 1), Finset.mem_product.2 ⟨h0, h1⟩, by ext i; fin_cases i <;> rfl⟩
  have hedge' : ∀ j : Fin 2, {y : Fin 2 → ℝ | y ∈ Icc L U ∧ y (1 - j) ∈ S.breaks (1 - j) ∧
      y j ∉ S.breaks j ∧ S.axisDeriv j y = 0}.Finite := by
    intro j
    refine (Set.Finite.biUnion (S.breaks (1 - j)).finite_toSet fun b hb =>
      (Spline.PiecewisePoly.candidates_finite _ (hedge j (Function.update (0 : Fin 2 → ℝ) (1 - j) b)
        (by rw [Function.update_self]; exact hb))).image
        fun t => Function.update (Function.update (0 : Fin 2 → ℝ) (1 - j) b) j t).subset ?_
    rintro y ⟨hy, hb, hj, hd⟩
    have hy' :
        Function.update (Function.update (0 : Fin 2 → ℝ) (1 - j) (y (1 - j))) j (y j) = y := by
      ext i
      by_cases hi : i = j
      · subst hi
        rw [Function.update_self]
      · have : i = 1 - j := by fin_cases i <;> fin_cases j <;> simp_all
        subst this
        rw [Function.update_of_ne hi, Function.update_self]
    have hrest : S.restrictAxis j y =
        S.restrictAxis j (Function.update (0 : Fin 2 → ℝ) (1 - j) (y (1 - j))) := by
      conv_lhs => rw [← hy']
      exact S.restrictAxis_update j _ _
    refine mem_iUnion₂.2 ⟨y (1 - j), hb, y j, ?_, hy'⟩
    rcases eq_or_lt_of_le (hy.1 j) with hl | hl
    · exact Or.inl (Or.inl (Or.inl hl.symm))
    rcases eq_or_lt_of_le (hy.2 j) with hu | hu
    · exact Or.inl (Or.inl (Or.inr hu))
    refine Or.inr ⟨⟨hl, hu⟩, hj, ?_⟩
    unfold axisDeriv at hd
    rw [hrest] at hd
    exact hd
  refine (((hvert.union (hedge' 0)).union (hedge' 1)).union hint).subset ?_
  rintro y ⟨hy, hz⟩
  by_cases h0 : y 0 ∈ S.breaks 0 <;> by_cases h1 : y 1 ∈ S.breaks 1
  · exact Or.inl (Or.inl (Or.inl ⟨h0, h1⟩))
  · exact Or.inl (Or.inr ⟨hy, by simpa using h0, h1, hz 1 h1⟩)
  · exact Or.inl (Or.inl (Or.inr ⟨hy, by simpa using h1, h0, hz 0 h0⟩))
  · exact Or.inr ⟨hy, h0, h1, hz 0 h0, hz 1 h1⟩


/-! ### Witnesses -/

section Witnesses

/-- `x₀x₁` as one cell, with breaks `±1` on both axes. -/
noncomputable def xySurface : BoxSurface 2 ℕ where
  breaks := fun _ => {-1, 1}
  factor := fun _ k => X ^ k
  cell := fun _ => ({fun _ => 1}, fun _ => 1)
  cell_eq := fun _ _ _ => rfl

theorem xySurface_eval (x : Fin 2 → ℝ) : xySurface.eval x = x 0 * x 1 := by
  simp [BoxSurface.eval, cellExpansion, xySurface, Fin.prod_univ_two]

/-- S55b on `x₀x₁`: the restriction along an axis has degree at most one. -/
example (y : Fin 2 → ℝ) : (xySurface.restrictAxis 0 y).DegreeLE 1 :=
  xySurface.restrictAxis_degreeLE 0 y fun x α hα => by
    simp only [xySurface, Finset.mem_singleton] at hα
    subst hα
    simp [xySurface]

/-- S55c on `x₀x₁` along the diagonal: degree at most two, and the value `t²`. -/
example : (xySurface.restrictLine 0 (fun _ => 1)).DegreeLE 2 ∧
    ∀ t, (xySurface.restrictLine 0 (fun _ => 1)).eval t = t ^ 2 := by
  refine ⟨?_, fun t => ?_⟩
  · have := xySurface.restrictLine_degreeLE 0 (fun _ => 1) (fun _ => 1) fun x α hα j => by
      simp only [xySurface, Finset.mem_singleton] at hα
      subst hα
      simp [xySurface]
    simpa using this
  · rw [xySurface.restrictLine_eval_of_nonneg (fun _ => zero_le_one), xySurface_eval]
    simp only [Pi.zero_apply, zero_add, mul_one]
    ring

/-- S55d on `x₀x₁`: the contrast between `x₀ = 1` and `x₀ = −1` along axis 1. -/
example : ∃ c : Spline.PiecewisePoly, c.breaks = xySurface.breaks 1 ∧
    ∀ t, c.eval t = xySurface.eval (Function.update ![1, 0] 1 t) -
      xySurface.eval (Function.update ![-1, 0] 1 t) :=
  xySurface.contrast 1 _ _

/-- `x₀ + x₁` as one cell, with breaks `±1` on both axes. -/
noncomputable def sumSurface : BoxSurface 2 ℕ where
  breaks := fun _ => {-1, 1}
  factor := fun _ k => X ^ k
  cell := fun _ => ({![1, 0], ![0, 1]}, fun _ => 1)
  cell_eq := fun _ _ _ => rfl

theorem sumSurface_eval (x : Fin 2 → ℝ) : sumSurface.eval x = x 0 + x 1 := by
  have hne : (![1, 0] : Fin 2 → ℕ) ≠ ![0, 1] := by decide
  simp [BoxSurface.eval, cellExpansion, sumSurface, Finset.sum_pair hne, Fin.prod_univ_two]

theorem sumSurface_axisDeriv (j : Fin 2) (y : Fin 2 → ℝ) : sumSurface.axisDeriv j y = 1 := by
  have hne : (![1, 0] : Fin 2 → ℕ) ≠ ![0, 1] := by decide
  have e0 : (Finset.univ.erase (0 : Fin 2)) = {1} := by decide
  have e1 : (Finset.univ.erase (1 : Fin 2)) = {0} := by decide
  fin_cases j <;>
    simp [BoxSurface.axisDeriv, BoxSurface.restrictAxis, BoxSurface.axisPoly, sumSurface,
      Finset.sum_pair hne, e0, e1]

theorem sumSurface_localMax :
    IsLocalMaxOn sumSurface.eval (Icc ![-1, -1] ![1, 1]) ![1, 1] :=
  Filter.eventually_of_mem self_mem_nhdsWithin fun z hz => by
    rw [sumSurface_eval, sumSurface_eval]
    have h0 := hz.2 0
    have h1 := hz.2 1
    simp at h0 h1 ⊢
    linarith

/-- S58a on `x₀ + x₁` over `[−1, 1]²`: the hypotheses hold at its maximum, the vertex `(1, 1)`. -/
example := localMax_strata sumSurface (L := ![-1, -1]) (U := ![1, 1])
  (fun i => by fin_cases i <;> simp [sumSurface]) (fun i => by fin_cases i <;> simp [sumSurface])
  ⟨fun i => by fin_cases i <;> norm_num, fun i => by fin_cases i <;> norm_num⟩ sumSurface_localMax

/-- S58b on `x₀ + x₁` over `[−1, 1]²`: no edge restriction is flat and no cell holds a critical
point, so the candidate set is finite. -/
example : (sumSurface.candidateSet ![-1, -1] ![1, 1]).Finite := by
  refine candidates_finite sumSurface (fun j x _ t _ h => ?_) ?_
  · have := sumSurface_axisDeriv j (Function.update x j t)
    unfold BoxSurface.axisDeriv at this
    rw [sumSurface.restrictAxis_update, Function.update_self, h] at this
    simp at this
  · refine Set.finite_empty.subset fun y hy => ?_
    have := hy.2.2.2.1
    rw [sumSurface_axisDeriv] at this
    exact absurd this one_ne_zero

end Witnesses
end BoxSurface

/-- **S58b, the second hypothesis can fail.** `−(u − v)²` has a local maximum at every point of
the diagonal, infinitely many: the surface counterpart of a flat span. -/
theorem diagonal_maxima_infinite :
    {y : Fin 2 → ℝ | IsLocalMax (fun z : Fin 2 → ℝ => -(z 0 - z 1) ^ 2) y}.Infinite := by
  refine Set.infinite_of_injective_forall_mem (f := fun t : ℝ => ![t, t]) (fun a b h => ?_)
    fun t => ?_
  · have := congrFun h 0
    simpa using this
  · refine Filter.Eventually.of_forall fun z => ?_
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, sub_self]
    nlinarith [sq_nonneg (z 0 - z 1)]

/-- **S58c, the enclosure.** If a family of cells covers the box and only cells certified to hold
no interior critical point are discarded, every interior critical point of the box lies in a
returned cell. S50c's `no_zero_on_cell` is such a certificate, applied to a partial derivative. -/
theorem enclosure {ι : Type*} {crit : (Fin 2 → ℝ) → Prop} {box : Set (Fin 2 → ℝ)}
    (cells : ι → Set (Fin 2 → ℝ)) (hcover : box ⊆ ⋃ k, cells k) (discard : ι → Prop)
    (hcert : ∀ k, discard k → ∀ y ∈ cells k, ¬ crit y) :
    ∀ y ∈ box, crit y → ∃ k, ¬ discard k ∧ y ∈ cells k := by
  intro y hy hc
  obtain ⟨k, hk⟩ := mem_iUnion.1 (hcover hy)
  exact ⟨k, fun hd => hcert k hd y hk hc, hk⟩

/-- S58c's hypotheses hold for the single cell `univ` and nothing discarded. -/
example : ∀ y ∈ (univ : Set (Fin 2 → ℝ)), (fun _ => True) y →
    ∃ k : Unit, ¬ (fun _ => False) k ∧ y ∈ (fun _ => (univ : Set (Fin 2 → ℝ))) k :=
  enclosure _ (fun y _ => mem_iUnion.2 ⟨(), mem_univ y⟩) _ fun _ h => h.elim

end BAMRS
