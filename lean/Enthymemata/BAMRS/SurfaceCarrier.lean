import Enthymemata.Spline.PiecewisePoly
import Mathlib.Algebra.Polynomial.Eval.Coeff

/-!
# The surface carrier and its restrictions (S55)

Statement S55 of `issues/lean/free-knot-spline-statements-brief.md`, on BAMRS's own surface
carrier (the user's decision 4 of 2026-11-24).

* `BoxSurface d κ`: a function on `Fin d → ℝ` over a box partition, the product of one finite
  break set per axis, with cells half-open on the right as the curve carrier's spans are. On each
  cell it is a finite tensor expansion `Σ_{α ∈ S} a_α Π_i P_i(α_i)(x_i)` over a family of
  polynomial factors per axis (`cellExpansion`). BASS's `tensorExpansion` is `cellExpansion` with
  the Legendre factors on every axis; that lemma is left to the module that holds it, which is not
  edited here.
* `sum_exchange` (S55a): the exchange of sums, for any two finite families of functions.
* `restrictAxis` (S55b): the restriction to a line parallel to axis `i` is a curve of the carrier
  on that axis's breaks, of that axis's degree.
* `contrast` (S55d): the difference of two parallel restrictions is a curve on the same breaks.
* `argmax_jump` (S55e): along `T ∈ [−2, 2]`, `T³ − 3T + θT` has its maximiser near `−1` for
  `θ < 0` and at `2` for `θ > 0`.
-/

open Polynomial Finset

namespace BAMRS

/-- A finite tensor expansion over a family of polynomial factors per axis. -/
noncomputable def cellExpansion {d : ℕ} {κ : Type*} (P : Fin d → κ → ℝ[X])
    (S : Finset (Fin d → κ)) (a : (Fin d → κ) → ℝ) (x : Fin d → ℝ) : ℝ :=
  ∑ α ∈ S, a α * ∏ i, (P i (α i)).eval (x i)

/-- A surface over a box partition of `Fin d → ℝ`, each cell a finite tensor expansion. -/
structure BoxSurface (d : ℕ) (κ : Type*) where
  /-- The breaks of each axis. -/
  breaks : Fin d → Finset ℝ
  /-- The factor family of each axis. -/
  factor : Fin d → κ → ℝ[X]
  /-- The terms and coefficients in force at a point. -/
  cell : (Fin d → ℝ) → Finset (Fin d → κ) × ((Fin d → κ) → ℝ)
  /-- They are the same at two points on the same side of every break of every axis. -/
  cell_eq : ∀ y z : Fin d → ℝ, (∀ i, ∀ c ∈ breaks i, c ≤ y i ↔ c ≤ z i) → cell z = cell y

namespace BoxSurface

variable {d : ℕ} {κ : Type*} (S : BoxSurface d κ)

/-- The surface's value. -/
noncomputable def eval (x : Fin d → ℝ) : ℝ :=
  cellExpansion S.factor (S.cell x).1 (S.cell x).2 x

/-- **S55a.** The exchange of sums, for any two finite families of functions. -/
theorem sum_exchange {ι μ : Type*} (s : Finset ι) (t : Finset μ) (β : ι → μ → ℝ)
    (B : ι → ℝ) (C : μ → ℝ) :
    ∑ j ∈ s, ∑ l ∈ t, β j l * B j * C l = ∑ j ∈ s, (∑ l ∈ t, β j l * C l) * B j := by
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Finset.sum_mul]
  exact Finset.sum_congr rfl fun l _ => by ring

/-- The polynomial in `x_i` of the cell at `y`, the other coordinates fixed at `y`'s. -/
noncomputable def axisPoly (i : Fin d) (y : Fin d → ℝ) : ℝ[X] :=
  ∑ α ∈ (S.cell y).1, C ((S.cell y).2 α * ∏ j ∈ univ.erase i, (S.factor j (α j)).eval (y j)) *
    S.factor i (α i)

/-- **S55b.** The restriction to the line through `y` parallel to axis `i`: a curve of the carrier
on axis `i`'s breaks. -/
noncomputable def restrictAxis (i : Fin d) (y : Fin d → ℝ) : Spline.PiecewisePoly where
  breaks := S.breaks i
  piece t := S.axisPoly i (Function.update y i t)
  piece_eq t t' htt h := by
    have hc : S.cell (Function.update y i t') = S.cell (Function.update y i t) := by
      refine S.cell_eq _ _ fun j c hc => ?_
      by_cases hj : j = i
      · subst hj
        simp only [Function.update_self]
        rcases h c hc with h' | h'
        · exact ⟨fun _ => h'.trans htt, fun _ => h'⟩
        · exact ⟨fun h'' => absurd (lt_of_le_of_lt h'' (lt_of_le_of_lt htt h')) (lt_irrefl c),
            fun h'' => absurd (lt_of_le_of_lt h'' h') (lt_irrefl c)⟩
      · simp only [Function.update_of_ne hj]
    unfold axisPoly
    rw [hc]
    refine Finset.sum_congr rfl fun α _ => ?_
    congr 3
    refine Finset.prod_congr rfl fun j hj => ?_
    rw [Function.update_of_ne (Finset.ne_of_mem_erase hj), Function.update_of_ne
      (Finset.ne_of_mem_erase hj)]

theorem restrictAxis_eval (i : Fin d) (y : Fin d → ℝ) (t : ℝ) :
    (S.restrictAxis i y).eval t = S.eval (Function.update y i t) := by
  change (S.axisPoly i (Function.update y i t)).eval t = _
  unfold axisPoly eval cellExpansion
  rw [Polynomial.eval_finsetSum]
  refine Finset.sum_congr rfl fun α _ => ?_
  rw [Polynomial.eval_mul, Polynomial.eval_C, ← Finset.mul_prod_erase univ _ (mem_univ i),
    Function.update_self]
  ring

/-- **S55b, the degree.** If every factor of axis `i` in force has degree at most `p`, the
restriction has degree at most `p`. -/
theorem restrictAxis_degreeLE (i : Fin d) (y : Fin d → ℝ) {p : ℕ}
    (hp : ∀ x : Fin d → ℝ, ∀ α ∈ (S.cell x).1, (S.factor i (α i)).natDegree ≤ p) :
    (S.restrictAxis i y).DegreeLE p := by
  intro t
  change (S.axisPoly i (Function.update y i t)).natDegree ≤ p
  unfold axisPoly
  refine (Polynomial.natDegree_sum_le_of_forall_le _ _ fun α hα => ?_)
  exact (natDegree_C_mul_le _ _).trans (hp _ α hα)

/-- The breaks of the restriction are axis `i`'s. -/
theorem restrictAxis_breaks (i : Fin d) (y : Fin d → ℝ) :
    (S.restrictAxis i y).breaks = S.breaks i := rfl

/-- **S55d.** The contrast between two lines parallel to axis `i` is a curve on axis `i`'s
breaks. -/
theorem contrast (i : Fin d) (yp ym : Fin d → ℝ) :
    ∃ c : Spline.PiecewisePoly, c.breaks = S.breaks i ∧
      ∀ t, c.eval t = S.eval (Function.update yp i t) - S.eval (Function.update ym i t) := by
  refine ⟨(S.restrictAxis i yp).sub (S.restrictAxis i ym), ?_, fun t => ?_⟩
  · change S.breaks i ∪ S.breaks i = S.breaks i
    exact Finset.union_self _
  · rw [Spline.PiecewisePoly.eval_sub, restrictAxis_eval, restrictAxis_eval]

end BoxSurface


/-! ### S55c: the restriction to an oblique line -/

/-- A parameter just past `t`, before the next element of `M` above `t`. -/
noncomputable def probe (M : Finset ℝ) (t : ℝ) : ℝ :=
  if h : (M.filter (t < ·)).Nonempty then (t + (M.filter (t < ·)).min' h) / 2 else t + 1

theorem lt_probe (M : Finset ℝ) (t : ℝ) : t < probe M t := by
  unfold probe
  split_ifs with h
  · have := (Finset.mem_filter.1 ((M.filter (t < ·)).min'_mem h)).2
    linarith
  · linarith

theorem probe_gap (M : Finset ℝ) (t : ℝ) : ∀ m ∈ M, m ≤ t ∨ probe M t < m := by
  intro m hm
  by_cases hmt : m ≤ t
  · exact Or.inl hmt
  · right
    have hmem : m ∈ M.filter (t < ·) := Finset.mem_filter.2 ⟨hm, not_le.1 hmt⟩
    unfold probe
    rw [dif_pos ⟨m, hmem⟩]
    have h1 := (M.filter (t < ·)).min'_le m hmem
    have h2 := (Finset.mem_filter.1 ((M.filter (t < ·)).min'_mem ⟨m, hmem⟩)).2
    linarith

theorem probe_gap' (M : Finset ℝ) {t t' : ℝ} (htt : t ≤ t') (h : ∀ m ∈ M, m ≤ t ∨ t' < m) :
    ∀ m ∈ M, m < min (probe M t) (probe M t') ∨ max (probe M t) (probe M t') < m := by
  intro m hm
  rcases h m hm with h1 | h1
  · exact Or.inl (lt_min (h1.trans_lt (lt_probe M t)) ((h1.trans htt).trans_lt (lt_probe M t')))
  · refine Or.inr (max_lt ?_ ?_)
    · exact ((probe_gap M t m hm).resolve_left (by linarith))
    · exact ((probe_gap M t' m hm).resolve_left (by linarith))

namespace BoxSurface

variable {d : ℕ} {κ : Type*} (S : BoxSurface d κ)

/-- The breaks of the line `t ↦ y + t·w`: where a moving coordinate meets a break of its axis. -/
noncomputable def lineBreaks (y w : Fin d → ℝ) : Finset ℝ :=
  univ.biUnion fun j => if w j = 0 then ∅ else (S.breaks j).image fun c => (c - y j) / w j

/-- Two points of the line with no break between them, ends included, are in one cell. -/
theorem cell_line_eq {y w : Fin d → ℝ} {s s' : ℝ} (hss : s ≤ s')
    (h : ∀ m ∈ S.lineBreaks y w, m < s ∨ s' < m) :
    S.cell (fun j => y j + s' * w j) = S.cell (fun j => y j + s * w j) := by
  refine S.cell_eq _ _ fun j c hc => ?_
  by_cases hw : w j = 0
  · simp only [hw, mul_zero]
  · have hm : (c - y j) / w j ∈ S.lineBreaks y w := by
      simp only [lineBreaks, Finset.mem_biUnion, Finset.mem_univ, true_and]
      exact ⟨j, by rw [if_neg hw]; exact Finset.mem_image_of_mem _ hc⟩
    have hτ : c = y j + (c - y j) / w j * w j := by field_simp; ring
    set τ := (c - y j) / w j
    rw [hτ]
    rcases lt_or_gt_of_ne hw with hneg | hpos <;> rcases h τ hm with hl | hr
    · exact iff_of_false (by nlinarith) (by nlinarith)
    · exact iff_of_true (by nlinarith) (by nlinarith)
    · exact iff_of_true (by nlinarith) (by nlinarith)
    · exact iff_of_false (by nlinarith) (by nlinarith)

/-- The polynomial in `t` of a cell's expansion along the line `t ↦ y + t·w`. -/
noncomputable def linePoly (y w : Fin d → ℝ) (cd : Finset (Fin d → κ) × ((Fin d → κ) → ℝ)) :
    ℝ[X] :=
  ∑ α ∈ cd.1, C (cd.2 α) * ∏ j, (S.factor j (α j)).comp (C (y j) + X * C (w j))

theorem linePoly_eval (y w : Fin d → ℝ) (cd : Finset (Fin d → κ) × ((Fin d → κ) → ℝ)) (t : ℝ) :
    (S.linePoly y w cd).eval t = cellExpansion S.factor cd.1 cd.2 (fun j => y j + t * w j) := by
  unfold linePoly cellExpansion
  rw [Polynomial.eval_finsetSum]
  refine Finset.sum_congr rfl fun α _ => ?_
  rw [Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_prod]
  congr 1
  refine Finset.prod_congr rfl fun j _ => ?_
  rw [Polynomial.eval_comp]
  simp only [Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_X]

/-- **S55c.** The restriction to the line `t ↦ y + t·w`: a curve of the carrier on the merged
breaks. The cell in force at `t` is the one just past `t`, as the carrier's spans are half-open on
the right. -/
noncomputable def restrictLine (y w : Fin d → ℝ) : Spline.PiecewisePoly where
  breaks := S.lineBreaks y w
  piece t := S.linePoly y w (S.cell fun j => y j + probe (S.lineBreaks y w) t * w j)
  piece_eq t t' htt h := by
    have hg := probe_gap' (S.lineBreaks y w) htt h
    congr 1
    rcases le_total (probe (S.lineBreaks y w) t) (probe (S.lineBreaks y w) t') with hp | hp
    · exact S.cell_line_eq hp fun m hm => by
        rcases hg m hm with h1 | h1
        · exact Or.inl (h1.trans_le (min_le_left _ _))
        · exact Or.inr ((le_max_right _ _).trans_lt h1)
    · exact (S.cell_line_eq hp fun m hm => by
        rcases hg m hm with h1 | h1
        · exact Or.inl (h1.trans_le (min_le_right _ _))
        · exact Or.inr ((le_max_left _ _).trans_lt h1)).symm

/-- Off the merged breaks the restriction is the surface on the line. -/
theorem restrictLine_eval_of_notMem {y w : Fin d → ℝ} {t : ℝ} (ht : t ∉ S.lineBreaks y w) :
    (S.restrictLine y w).eval t = S.eval (fun j => y j + t * w j) := by
  change (S.linePoly y w _).eval t = _
  rw [linePoly_eval, S.cell_line_eq (lt_probe _ t).le fun m hm => by
    rcases probe_gap _ t m hm with h | h
    · exact Or.inl (lt_of_le_of_ne h fun e => ht (e ▸ hm))
    · exact Or.inr h]
  rfl

/-- On a line whose direction has no negative coordinate, the restriction is the surface on the
line everywhere. -/
theorem restrictLine_eval_of_nonneg {y w : Fin d → ℝ} (hw : ∀ j, 0 ≤ w j) (t : ℝ) :
    (S.restrictLine y w).eval t = S.eval (fun j => y j + t * w j) := by
  change (S.linePoly y w _).eval t = _
  have hs := lt_probe (S.lineBreaks y w) t
  have hc : S.cell (fun j => y j + probe (S.lineBreaks y w) t * w j) =
      S.cell (fun j => y j + t * w j) := by
    refine S.cell_eq _ _ fun j c hc => ⟨fun h => h.trans (by nlinarith [hw j]), fun h => ?_⟩
    by_contra hct
    push Not at hct
    have hwj : 0 < w j := lt_of_le_of_ne (hw j) fun e => by rw [← e] at h hct; linarith
    have hm : (c - y j) / w j ∈ S.lineBreaks y w := by
      simp only [lineBreaks, Finset.mem_biUnion, Finset.mem_univ, true_and]
      exact ⟨j, by rw [if_neg hwj.ne']; exact Finset.mem_image_of_mem _ hc⟩
    rcases probe_gap _ t _ hm with h1 | h1
    · rw [div_le_iff₀ hwj] at h1
      linarith
    · rw [lt_div_iff₀ hwj] at h1
      linarith
  rw [linePoly_eval, hc]
  rfl

theorem natDegree_line_le (P : ℝ[X]) (a b : ℝ) :
    (P.comp (C a + X * C b)).natDegree ≤ P.natDegree := by
  refine (natDegree_comp_le).trans ?_
  have : (C a + X * C b).natDegree ≤ 1 :=
    (natDegree_add_le _ _).trans (max_le (by simp) ((natDegree_mul_le).trans (by simp)))
  calc P.natDegree * (C a + X * C b).natDegree ≤ P.natDegree * 1 := Nat.mul_le_mul_left _ this
    _ = P.natDegree := mul_one _

/-- **S55c, the degree.** If the factors of axis `j` in force have degree at most `p j`, the
restriction to any line has degree at most `Σ p j`: 6 for a bicubic surface. -/
theorem restrictLine_degreeLE (y w : Fin d → ℝ) (p : Fin d → ℕ)
    (hp : ∀ x : Fin d → ℝ, ∀ α ∈ (S.cell x).1, ∀ j, (S.factor j (α j)).natDegree ≤ p j) :
    (S.restrictLine y w).DegreeLE (∑ j, p j) := by
  intro t
  change (S.linePoly y w _).natDegree ≤ _
  unfold linePoly
  refine Polynomial.natDegree_sum_le_of_forall_le _ _ fun α hα => ?_
  refine (natDegree_C_mul_le _ _).trans ((natDegree_prod_le _ _).trans ?_)
  exact Finset.sum_le_sum fun j _ => (natDegree_line_le _ _ _).trans (hp _ α hα j)

end BoxSurface

/-! ### Agreement across the breaks -/

namespace BoxSurface

variable {d : ℕ} {κ : Type*} (S : BoxSurface d κ)

/-- **Agreement of order `r` along axis `i`.** At each break of axis `i`, the polynomial in force
along the axis just left of the break and the one at the break have equal derivatives of orders
`0, …, r` there, whatever the other coordinates. -/
def AgreeAxis (i : Fin d) (r : ℕ) : Prop :=
  ∀ (y : Fin d → ℝ) (x : ℝ), x < y i → (∀ c ∈ S.breaks i, c ≤ x ∨ y i ≤ c) → ∀ j ≤ r,
    (derivative^[j] (S.axisPoly i (Function.update y i x))).eval (y i) =
      (derivative^[j] (S.axisPoly i y)).eval (y i)

/-- Under agreement of order `r` along axis `i`, every restriction along that axis is a curve of
the carrier of order `r`. -/
theorem restrictAxis_agreeOrder {i : Fin d} {r : ℕ} (h : S.AgreeAxis i r) (y : Fin d → ℝ) :
    (S.restrictAxis i y).AgreeOrder r := by
  intro x b hxb hgap j hj
  have h' := h (Function.update y i b) x (by rw [Function.update_self]; exact hxb)
    (by rw [Function.update_self]; exact hgap) j hj
  rw [Function.update_self, Function.update_idem] at h'
  exact h'

/-- A continuous surface agrees to order 0 along every axis. -/
theorem agreeAxis_zero_of_continuous (hc : Continuous S.eval) (i : Fin d) : S.AgreeAxis i 0 := by
  intro y x hx hgap j hj
  rw [Nat.le_zero.1 hj]
  simp only [Function.iterate_zero, id]
  set P := S.axisPoly i (Function.update y i x)
  have hg : Continuous fun t => S.eval (Function.update y i t) :=
    hc.comp (continuous_const.update i continuous_id)
  have heq : Set.EqOn (fun t => P.eval t) (fun t => S.eval (Function.update y i t))
      (Set.Ioo x (y i)) := fun t ht => by
    have hp : (S.restrictAxis i y).piece t = (S.restrictAxis i y).piece x :=
      (S.restrictAxis i y).piece_eq x t ht.1.le fun c hc => by
        rcases hgap c hc with h1 | h1
        · exact Or.inl h1
        · exact Or.inr (ht.2.trans_le h1)
    have := S.restrictAxis_eval i y t
    change (S.axisPoly i (Function.update y i t)).eval t = _ at this
    change S.axisPoly i (Function.update y i t) = S.axisPoly i (Function.update y i x) at hp
    rw [hp] at this
    exact this
  have hcl := heq.closure (P.continuous) hg
  rw [closure_Ioo hx.ne] at hcl
  have hy := hcl ⟨hx.le, le_rfl⟩
  simp only [Function.update_eq_self] at hy
  rw [hy]
  have := S.restrictAxis_eval i y (y i)
  change (S.axisPoly i (Function.update y i (y i))).eval (y i) = _ at this
  rw [Function.update_eq_self] at this
  exact this.symm

/-- On a continuous surface, the restriction to any line equals the surface on the line at every
parameter, for every direction. -/
theorem restrictLine_eval_of_continuous (hc : Continuous S.eval) (y w : Fin d → ℝ) (t : ℝ) :
    (S.restrictLine y w).eval t = S.eval (fun j => y j + t * w j) := by
  set M := S.lineBreaks y w
  set q := probe M t
  set P := S.linePoly y w (S.cell fun j => y j + q * w j)
  have hq := lt_probe M t
  have hline : Continuous fun s : ℝ => S.eval (fun j => y j + s * w j) :=
    hc.comp (continuous_pi fun j => continuous_const.add (continuous_id.mul continuous_const))
  have heq : Set.EqOn (fun s => P.eval s) (fun s => S.eval (fun j => y j + s * w j))
      (Set.Ioc t q) := fun s hs => by
    have hcell : S.cell (fun j => y j + q * w j) = S.cell (fun j => y j + s * w j) :=
      S.cell_line_eq hs.2 fun m hm => by
        rcases probe_gap M t m hm with h1 | h1
        · exact Or.inl (h1.trans_lt hs.1)
        · exact Or.inr h1
    change (S.linePoly y w _).eval s = _
    rw [linePoly_eval, hcell]
    rfl
  have hcl := heq.closure (P.continuous) hline
  rw [closure_Ioc hq.ne] at hcl
  exact hcl ⟨le_rfl, hq.le⟩

end BoxSurface
/-! ### S55e: the argmax along `T` is not continuous in `θ` -/

/-- The family `T³ − 3T + θT`. -/
def jumpFamily (θ T : ℝ) : ℝ := T ^ 3 - 3 * T + θ * T

/-- **S55e.** For `θ > 0` the maximum over `[−2, 2]` is at the right end `2` and nowhere else.
For `θ ∈ (−1/2, 0)` every point outside `[−3/2, −1/2]` is below the value at `−1`, so every
maximiser lies there. At `θ = 0` the interior maximum at `−1` and the right end tie at `2`. -/
theorem argmax_jump :
    (∀ θ > 0, ∀ T ∈ Set.Icc (-2 : ℝ) 2, T ≠ 2 → jumpFamily θ T < jumpFamily θ 2) ∧
      (∀ θ ∈ Set.Ioo (-1 / 2 : ℝ) 0, ∀ T ∈ Set.Icc (-2 : ℝ) 2,
        T ∉ Set.Icc (-3 / 2 : ℝ) (-1 / 2) → jumpFamily θ T < jumpFamily θ (-1)) ∧
      jumpFamily 0 (-1) = jumpFamily 0 2 := by
  unfold jumpFamily
  refine ⟨fun θ hθ T hT hne => ?_, fun θ hθ T hT hTn => ?_, by norm_num⟩
  · have h2 : T < 2 := lt_of_le_of_ne hT.2 hne
    have key : (2 : ℝ) ^ 3 - 3 * 2 + θ * 2 - (T ^ 3 - 3 * T + θ * T) =
        (T + 1) ^ 2 * (2 - T) + θ * (2 - T) := by ring
    nlinarith [mul_nonneg (sq_nonneg (T + 1)) (by linarith : (0 : ℝ) ≤ 2 - T),
      mul_pos hθ (by linarith : (0 : ℝ) < 2 - T)]
  · have key : (-1 : ℝ) ^ 3 - 3 * (-1) + θ * (-1) - (T ^ 3 - 3 * T + θ * T) =
        (T + 1) ^ 2 * (2 - T) - θ * (1 + T) := by ring
    rw [Set.mem_Icc, not_and_or, not_le, not_le] at hTn
    rcases hTn with h | h
    · have h1 : 1 / 4 < (T + 1) ^ 2 := by nlinarith
      have h2 : (7 : ℝ) / 2 < 2 - T := by linarith
      have h3 : 1 / 4 * (7 / 2) < (T + 1) ^ 2 * (2 - T) :=
        mul_lt_mul'' h1 h2 (by norm_num) (by norm_num)
      have h4 : (-θ) * (-(1 + T)) ≤ 1 / 2 * 1 :=
        mul_le_mul (by linarith [hθ.1]) (by linarith [hT.1]) (by linarith) (by norm_num)
      nlinarith
    · nlinarith [mul_nonneg (sq_nonneg (T + 1)) (by linarith [hT.2] : (0 : ℝ) ≤ 2 - T),
        mul_pos (by linarith [hθ.2] : (0 : ℝ) < -θ) (by linarith : (0 : ℝ) < 1 + T)]

end BAMRS
