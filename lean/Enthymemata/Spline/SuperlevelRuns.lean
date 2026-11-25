import Enthymemata.Spline.FeatureCounts

/-!
# A candidate list is faithful to its curve (S67)

Statement S67 of `issues/lean/peak-prominence-statements-brief.md`. For a continuous function on
`[lo, hi]` that is strictly monotone between consecutive points of a sorted list
`lo = x₀ < … < xₙ = hi`, and any level `t`:

* `superlevel_mem_run` (a): every point of the superlevel set `{F ≥ t}` is joined, within it, to a
  point of the list in it;
* `superlevel_segment_iff` (b): two points of the list in it are joined within it exactly when
  every point of the list between them is in it.

So the components of `{F ≥ t}` correspond one to one to the maximal runs of consecutive points of
the list with value at least `t`, and lowering `t` only merges runs. `superlevel_runs_carrier` is
the statement on a continuous curve of the carrier with its candidate list (S53, O2.3).
-/

open Set

namespace Spline

namespace PiecewisePoly

theorem le_of_monotone_span {F : ℝ → ℝ} {a b z : ℝ} (hz : z ∈ Icc a b)
    (h : StrictMonoOn F (Icc a b) ∨ StrictAntiOn F (Icc a b)) : min (F a) (F b) ≤ F z := by
  rcases h with hm | ha
  · exact (min_le_left _ _).trans (hm.monotoneOn ⟨le_rfl, hz.1.trans hz.2⟩ hz hz.1)
  · exact (min_le_right _ _).trans (ha.antitoneOn hz ⟨hz.1.trans hz.2, le_rfl⟩ hz.2)

variable {F : ℝ → ℝ} {n : ℕ} {x : Fin (n + 1) → ℝ}

/-- **S67b.** Two points of the list in the superlevel set are joined within it exactly when every
point of the list between them is in it. -/
theorem superlevel_segment_iff (hx : StrictMono x)
    (hmono : ∀ i : Fin n, StrictMonoOn F (Icc (x i.castSucc) (x i.succ)) ∨
      StrictAntiOn F (Icc (x i.castSucc) (x i.succ))) (t : ℝ) {a b : Fin (n + 1)} :
    (∀ z ∈ Icc (x a) (x b), t ≤ F z) ↔ ∀ c, a ≤ c → c ≤ b → t ≤ F (x c) := by
  constructor
  · intro h c hac hcb
    exact h (x c) ⟨hx.monotone hac, hx.monotone hcb⟩
  · intro h z hz
    by_contra hlt
    push Not at hlt
    classical
    have hne : (Finset.univ.filter fun c : Fin (n + 1) => a ≤ c ∧ x c ≤ z).Nonempty :=
      ⟨a, Finset.mem_filter.2 ⟨Finset.mem_univ _, le_rfl, hz.1⟩⟩
    set i := (Finset.univ.filter fun c : Fin (n + 1) => a ≤ c ∧ x c ≤ z).max' hne
    obtain ⟨hai, hiz⟩ := (Finset.mem_filter.1 (Finset.max'_mem _ hne)).2
    have hib : i ≤ b := by
      by_contra hbi
      push Not at hbi
      have := hx hbi
      exact absurd (lt_of_lt_of_le this hiz) (not_lt.2 hz.2)
    have hiz' : x i < z := lt_of_le_of_ne hiz fun he => absurd (h i hai hib) (by rw [he]; linarith)
    have hib' : i < b := lt_of_le_of_ne hib fun he => by rw [he] at hiz'; linarith [hz.2]
    have hin : (i : ℕ) < n := by have := Fin.lt_def.1 hib'; have := b.isLt; omega
    set j : Fin n := ⟨i, hin⟩
    have hjc : j.castSucc = i := Fin.ext rfl
    have hzj : z < x j.succ := by
      by_contra hge
      push Not at hge
      have hmem : j.succ ∈ Finset.univ.filter fun c : Fin (n + 1) => a ≤ c ∧ x c ≤ z :=
        Finset.mem_filter.2 ⟨Finset.mem_univ _,
          hai.trans (hjc.symm.trans_le (Fin.castSucc_le_succ j)), hge⟩
      have := Finset.le_max' _ _ hmem
      have : (j.succ : ℕ) ≤ i := this
      simp [j] at this
    have hsb : j.succ ≤ b := by
      rw [Fin.le_def]
      have := Fin.lt_def.1 hib'
      simp [j]
      omega
    have := le_of_monotone_span ⟨hjc ▸ hiz'.le, hzj.le⟩ (hmono j)
    rw [hjc] at this
    have h1 := h i hai hib
    have h2 := h j.succ (hai.trans (hjc.symm.trans_le (Fin.castSucc_le_succ j))) hsb
    have := le_min h1 h2
    linarith

/-- **S67a.** Every point of the superlevel set is joined, within it, to a point of the list in
it. -/
theorem superlevel_mem_run
    (hmono : ∀ i : Fin n, StrictMonoOn F (Icc (x i.castSucc) (x i.succ)) ∨
      StrictAntiOn F (Icc (x i.castSucc) (x i.succ))) (t : ℝ) {y : ℝ}
    (hy : y ∈ Icc (x 0) (x (Fin.last n))) (hty : t ≤ F y) :
    ∃ i, t ≤ F (x i) ∧ ∀ z ∈ uIcc y (x i), t ≤ F z := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · have : y = x 0 := le_antisymm hy.2 hy.1
    refine ⟨0, this ▸ hty, fun z hz => ?_⟩
    rw [this, uIcc_self, mem_singleton_iff] at hz
    rw [hz, ← this]
    exact hty
  · obtain ⟨i, hi⟩ := exists_span_mem x hn hy
    rcases hmono i with hm | ha
    · refine ⟨i.succ, hty.trans (hm.monotoneOn hi ⟨hi.1.trans hi.2, le_rfl⟩ hi.2), fun z hz => ?_⟩
      rw [uIcc_of_le hi.2] at hz
      exact hty.trans (hm.monotoneOn hi ⟨hi.1.trans hz.1, hz.2⟩ hz.1)
    · refine ⟨i.castSucc, hty.trans (ha.antitoneOn ⟨le_rfl, hi.1.trans hi.2⟩ hi hi.1),
        fun z hz => ?_⟩
      rw [uIcc_of_ge hi.1] at hz
      exact hty.trans (ha.antitoneOn ⟨hz.1, hz.2.trans hi.2⟩ hi hz.2)

/-- **S67** on the carrier: a continuous curve with its candidate list on a window. -/
theorem superlevel_runs_carrier (f : PiecewisePoly) (h0 : f.AgreeOrder 0) {lo hi : ℝ}
    (hx : StrictMono x) (hlo : x 0 = lo) (hhi : x (Fin.last n) = hi)
    (hgap : ∀ i : Fin n, ∀ y ∈ Ioo (x i.castSucc) (x i.succ), y ∉ f.candidates lo hi)
    (t : ℝ) :
    (∀ y ∈ Icc lo hi, t ≤ f.eval y → ∃ i, t ≤ f.eval (x i) ∧ ∀ z ∈ uIcc y (x i), t ≤ f.eval z) ∧
      ∀ a b : Fin (n + 1),
        ((∀ z ∈ Icc (x a) (x b), t ≤ f.eval z) ↔ ∀ c, a ≤ c → c ≤ b → t ≤ f.eval (x c)) := by
  have hmono : ∀ i : Fin n, StrictMonoOn f.eval (Icc (x i.castSucc) (x i.succ)) ∨
      StrictAntiOn f.eval (Icc (x i.castSucc) (x i.succ)) := fun i =>
    f.strictMonoOn_or_strictAntiOn_between h0 (hx Fin.castSucc_lt_succ)
      (hlo ▸ hx.monotone (Fin.zero_le _)) (hhi ▸ hx.monotone (Fin.le_last _)) (hgap i)
  exact ⟨fun y hy hty => superlevel_mem_run hmono t (by rwa [hlo, hhi]) hty,
    fun a b => superlevel_segment_iff hx hmono t⟩

open Polynomial in
/-- The witness: the line `x` on `[0, 1]`, whose candidates are the two ends. -/
example (t : ℝ) :
    (∀ y ∈ Icc (0 : ℝ) 1, t ≤ (ofPoly X).eval y →
      ∃ i, t ≤ (ofPoly X).eval (![0, 1] i) ∧ ∀ z ∈ uIcc y (![0, 1] i), t ≤ (ofPoly X).eval z) ∧
      ∀ a b : Fin 2, ((∀ z ∈ Icc (![(0 : ℝ), 1] a) (![0, 1] b), t ≤ (ofPoly X).eval z) ↔
        ∀ c, a ≤ c → c ≤ b → t ≤ (ofPoly X).eval (![0, 1] c)) :=
  superlevel_runs_carrier (ofPoly X) (ofPoly_agreeOrder _ 0)
    (by intro i j hij; fin_cases i <;> fin_cases j <;> simp_all) (by simp) (by simp)
    (fun i y hy => notMem_candidates_ofPoly (by simp) (by fin_cases i; simpa using hy)) t

end PiecewisePoly

end Spline
