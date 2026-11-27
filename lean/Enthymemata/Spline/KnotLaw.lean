import Enthymemata.Spline.KnotInsertionRepeated
import Enthymemata.Spline.KnotSplitting

/-!
# Nested spaces, and the space identifies its knots (S126)

Statement S126 of `issues/lean/knot-identification-and-innovation-statements-brief.md`, after
Yuan, Chen and Zhou (2013), Appendix A, property 5, Lemma A1, and Lemma 1 and Theorem 1 in their
corrected reading.

* `IsKnotLaw`, `InKnotSpace`: a knot law `ν` of order `m`, zero off a finite set with values at
  most `m`, and the space with knots `ν`, beside `InSpace`. `piece_eq_of_knotLaw_zero`: where
  `ν b = 0` the two pieces at `b` are equal. `InSpace.inKnotSpace`: a member of `InSpace` lies in
  the space with its multiplicities on its breaks.
* `InKnotSpace.mono` (a): nested.
* `truncPow`, `truncPow_inKnotSpace`, `truncPow_not_inKnotSpace` (b): the exact member.
* `inKnotSpace_subset_iff` (c): Lemma A1.
* `Refines`, `bspline_mem_span_of_refines` (d): after finitely many insertions every B-spline on
  the first sequence lies in the span of those on the last.
* `combo_mem_span_of_refines` (e): the corrected Lemma 1. `lemma1_printed_fails`: the printed form
  fails on the clamped cubic knots with no interior knot.
-/

open Finset Polynomial

namespace Spline

/-- **S126, a knot law** of order `m`: zero off a finite set, with values at most `m`. -/
def IsKnotLaw (m : ℕ) (ν : ℝ → ℕ) : Prop :=
  (∃ S : Finset ℝ, ∀ x ∉ S, ν x = 0) ∧ ∀ x, ν x ≤ m

namespace PiecewisePoly

/-- **S126, the space of order `m` with knots `ν`**: pieces of degree below `m`, agreeing across
every point `b` to the orders `0, …, m − 1 − ν b`. The breaks do not enter. -/
def InKnotSpace (f : PiecewisePoly) (m : ℕ) (ν : ℝ → ℕ) : Prop :=
  (∀ x, (f.piece x).natDegree < m) ∧ f.AgreeMult m ν

/-- Where the knot law is zero the two pieces at the point are equal. -/
theorem piece_eq_of_knotLaw_zero {f : PiecewisePoly} {m : ℕ} {ν : ℝ → ℕ} (hf : f.InKnotSpace m ν)
    {x b : ℝ} (hxb : x < b) (hgap : f.NoBreakBetween x b) (hb : ν b = 0) :
    f.piece x = f.piece b := by
  apply Polynomial.funext
  intro y
  have hdeg : (f.piece b - f.piece x).natDegree < m :=
    (natDegree_sub_le _ _).trans_lt (max_lt (hf.1 b) (hf.1 x))
  have h := knot_expansion (f.piece x) (f.piece b) b hdeg y
  rw [sum_eq_zero fun i hi => by
    rw [hf.2 x b hxb hgap i (by rw [hb]; simpa using mem_range.1 hi), sub_self, zero_mul,
      zero_div]] at h
  linarith

/-- A member of `InSpace` lies in the space with its multiplicities on its breaks and `0` off
them. -/
theorem InSpace.inKnotSpace {f : PiecewisePoly} {m : ℕ} {μ : ℝ → ℕ} (hf : f.InSpace m μ) :
    f.InKnotSpace m (fun x => if x ∈ f.breaks then μ x else 0) := by
  refine ⟨hf.1, fun x b hxb hgap j hj => ?_⟩
  by_cases hb : b ∈ f.breaks
  · exact hf.2.2 x b hxb hgap j (by simpa [hb] using hj)
  · rw [f.piece_eq_of_notMem hb hxb.le hgap]

/-- **S126 (a), nested.** If `ν ≤ ν′` everywhere, the space with `ν` lies in that with `ν′`. -/
theorem InKnotSpace.mono {f : PiecewisePoly} {m : ℕ} {ν ν' : ℝ → ℕ} (hf : f.InKnotSpace m ν)
    (h : ∀ x, ν x ≤ ν' x) : f.InKnotSpace m ν' :=
  ⟨hf.1, fun x b hxb hgap j hj => hf.2 x b hxb hgap j (by have := h b; omega)⟩

/-- The truncated power `(x − ξ)₊^p` as a curve: `0` left of `ξ` and `(x − ξ)^p` from `ξ` on. -/
noncomputable def truncPow (ξ : ℝ) (p : ℕ) : PiecewisePoly where
  breaks := {ξ}
  piece x := if x < ξ then 0 else (X - C ξ) ^ p
  piece_eq x y hxy h := by
    rcases h ξ (Finset.mem_singleton_self ξ) with h0 | h0
    · simp [not_lt.2 h0, not_lt.2 (h0.trans hxy)]
    · simp [h0, lt_of_le_of_lt hxy h0]

/-- The knot law `k` at `ξ` and `0` elsewhere. -/
noncomputable def knotAt (ξ : ℝ) (k : ℕ) (x : ℝ) : ℕ := if x = ξ then k else 0

theorem isKnotLaw_knotAt {m k : ℕ} (hk : k ≤ m) (ξ : ℝ) : IsKnotLaw m (knotAt ξ k) :=
  ⟨⟨{ξ}, fun x hx => by
    unfold knotAt
    rw [if_neg fun (h : x = ξ) => hx (by rw [h]; exact Finset.mem_singleton_self ξ)]⟩,
    fun x => by unfold knotAt; split_ifs <;> omega⟩

/-- **S126 (b), an exact member.** For `1 ≤ k ≤ m`, `(x − ξ)₊^{m−k}` lies in the space with
`ν(ξ) = k`. -/
theorem truncPow_inKnotSpace {m k : ℕ} (hk1 : 1 ≤ k) (hkm : k ≤ m) (ξ : ℝ) :
    (truncPow ξ (m - k)).InKnotSpace m (knotAt ξ k) := by
  refine ⟨fun x => ?_, fun x b hxb hgap j hj => ?_⟩
  · change (if x < ξ then 0 else (X - C ξ) ^ (m - k)).natDegree < m
    split_ifs
    · rw [natDegree_zero]; omega
    · rw [natDegree_pow, natDegree_X_sub_C, mul_one]; omega
  · by_cases hb : b = ξ
    · subst hb
      have hj' : j < m - k := by unfold knotAt at hj; rw [if_pos rfl] at hj; omega
      change (derivative^[j] (if x < b then 0 else (X - C b) ^ (m - k))).eval b =
        (derivative^[j] (if b < b then 0 else (X - C b) ^ (m - k))).eval b
      rw [if_pos hxb, if_neg (lt_irrefl b), iterate_derivative_zero, Polynomial.eval_zero,
        iterate_derivative_X_sub_pow, Polynomial.eval_smul, Polynomial.eval_pow,
        Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C, sub_self, zero_pow (by omega),
        smul_zero]
    · have hnb : b ∉ (truncPow ξ (m - k)).breaks := fun h => hb (Finset.mem_singleton.1 h)
      rw [(truncPow ξ (m - k)).piece_eq_of_notMem hnb hxb.le hgap]

/-- **S126 (b), and no smaller.** `(x − ξ)₊^{m−k}` lies in no space with `ν′(ξ) < k`. -/
theorem truncPow_not_inKnotSpace {m k : ℕ} (hkm : k ≤ m) (ξ : ℝ) {ν : ℝ → ℕ} (hν : ν ξ < k) :
    ¬ (truncPow ξ (m - k)).InKnotSpace m ν := by
  rintro ⟨-, hag⟩
  have h := hag (ξ - 1) ξ (by linarith)
    (fun c hc => by rw [Finset.mem_singleton.1 hc]; exact Or.inr le_rfl) (m - k) (by omega)
  change (derivative^[m - k] (if ξ - 1 < ξ then 0 else (X - C ξ) ^ (m - k))).eval ξ =
    (derivative^[m - k] (if ξ < ξ then 0 else (X - C ξ) ^ (m - k))).eval ξ at h
  rw [if_pos (by linarith), if_neg (lt_irrefl ξ), iterate_derivative_zero, Polynomial.eval_zero,
    iterate_derivative_X_sub_pow, Nat.sub_self, pow_zero, Polynomial.eval_smul,
    Polynomial.eval_one, Nat.descFactorial_self] at h
  have hf : ((m - k).factorial : ℝ) ≠ 0 := by exact_mod_cast (m - k).factorial_ne_zero
  apply hf
  simpa using h.symm

/-- **S126 (c), Lemma A1.** For a knot law `ν` of order `m`, the space with `ν` lies in the space
with `ν′` exactly when `ν ≤ ν′` everywhere. -/
theorem inKnotSpace_subset_iff {m : ℕ} {ν ν' : ℝ → ℕ} (hν : IsKnotLaw m ν) :
    (∀ f : PiecewisePoly, f.InKnotSpace m ν → f.InKnotSpace m ν') ↔ ∀ x, ν x ≤ ν' x := by
  refine ⟨fun h x => ?_, fun h f hf => hf.mono h⟩
  by_contra hlt
  have hlt' : ν' x < ν x := lt_of_not_ge hlt
  have hk1 : 1 ≤ ν x := by omega
  have hkm := hν.2 x
  have hmem := (truncPow_inKnotSpace hk1 hkm x).mono (ν' := ν) fun y => by
    unfold knotAt
    split_ifs with hy
    · rw [hy]
    · exact Nat.zero_le _
  exact truncPow_not_inKnotSpace hkm x hlt' (h _ hmem)

end PiecewisePoly

/-! ### S126 (d), (e): the bases -/

/-- `u` refines `t`: it is reached from `t` by finitely many insertions `t_ℓ ≤ z < t_{ℓ+1}` into
monotone sequences. -/
inductive Refines : (ℕ → ℝ) → (ℕ → ℝ) → Prop
  | refl (t : ℕ → ℝ) : Refines t t
  | insert {t u : ℕ → ℝ} (ℓ : ℕ) (z : ℝ) (ht : Monotone t) (hlz : t ℓ ≤ z) (hzr : z < t (ℓ + 1))
      (h : Refines (insertKnot t ℓ z) u) : Refines t u

/-- **S126 (d).** After finitely many insertions, every B-spline on the first sequence lies in the
span of the B-splines on the last, by `knot_insertion_le` at each step. -/
theorem bspline_mem_span_of_refines {t u : ℕ → ℝ} (h : Refines t u) {m : ℕ} (hm : 1 ≤ m)
    (j : ℕ) : bspline t m j ∈ Submodule.span ℝ (Set.range fun k : ℕ => bspline u m k) := by
  induction h generalizing j with
  | refl t => exact Submodule.subset_span ⟨j, rfl⟩
  | @insert t u ℓ z ht hlz hzr h ih =>
    have heq : bspline t m j = boehm t m z j • bspline (insertKnot t ℓ z) m j +
        (1 - boehm t m z (j + 1)) • bspline (insertKnot t ℓ z) m (j + 1) := by
      funext x
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
      exact knot_insertion_le ht hlz hzr m hm j x
    rw [heq]
    exact Submodule.add_mem _ (Submodule.smul_mem _ _ (ih j)) (Submodule.smul_mem _ _ (ih (j + 1)))

/-- **S126 (e), the corrected Lemma 1.** For a finite selection of B-splines, each on a sequence
that `u` refines, every combination lies in the span of the B-splines on `u`. -/
theorem combo_mem_span_of_refines {ι : Type*} (s : Finset ι) (ts : ι → ℕ → ℝ) (js : ι → ℕ)
    {u : ℕ → ℝ} (h : ∀ i ∈ s, Refines (ts i) u) {m : ℕ} (hm : 1 ≤ m) (c : ι → ℝ) :
    (∑ i ∈ s, c i • bspline (ts i) m (js i)) ∈
      Submodule.span ℝ (Set.range fun k : ℕ => bspline u m k) :=
  Submodule.sum_mem _ fun i hi =>
    Submodule.smul_mem _ _ (bspline_mem_span_of_refines (h i hi) hm (js i))

theorem knotFree_mono : Monotone (knotFree (0 : ℝ) 1 4) := fun a b hab => by
  unfold knotFree
  split_ifs <;> first | omega | norm_num

/-- **S126 (d)'s witness.** The clamped cubic knots with `½` inserted refine those with no interior
knot, so the first basis lies in the span of the second. -/
theorem refines_witness :
    Refines (knotFree 0 1 4) (insertKnot (knotFree 0 1 4) 3 (1 / 2)) ∧
      ∀ j, bspline (knotFree 0 1 4) 4 j ∈
        Submodule.span ℝ
          (Set.range fun k : ℕ => bspline (insertKnot (knotFree 0 1 4) 3 (1 / 2)) 4 k) := by
  have hr : Refines (knotFree 0 1 4) (insertKnot (knotFree 0 1 4) 3 (1 / 2)) :=
    Refines.insert 3 (1 / 2) knotFree_mono (by norm_num [knotFree]) (by norm_num [knotFree])
      (Refines.refl _)
  exact ⟨hr, fun j => bspline_mem_span_of_refines hr (by norm_num) j⟩

/-- **S126 (e)'s witness that Lemma 1 fails as printed.** On the clamped cubic knots with no
interior knot the basis reproduces `1` on `[0, 1)`, while the first B-spline is `1` at `0` and
`⅛` at `½`, so no multiple of it is the constant `1` there. -/
theorem lemma1_printed_fails :
    (∀ x ∈ Set.Ico (0 : ℝ) 1, ∑ j ∈ Finset.range 4, bspline (knotFree 0 1 4) 4 j x = 1) ∧
      ¬ ∃ c : ℝ, ∀ x ∈ Set.Ico (0 : ℝ) 1, c * bspline (knotFree 0 1 4) 4 0 x = 1 := by
  refine ⟨fun x hx => ?_, ?_⟩
  · rw [range_eq_Ico]
    exact sum_bspline_Ico knotFree_mono 4 (by norm_num) 0 4 x
      (by norm_num [knotFree]; exact hx.1) (by norm_num [knotFree]; exact hx.2)
  · rintro ⟨c, hc⟩
    have h0 : bspline (knotFree 0 1 4) 4 0 0 = 1 := by norm_num [bspline, bweight, knotFree]
    have h1 : bspline (knotFree 0 1 4) 4 0 (1 / 2) = 1 / 8 := by
      norm_num [bspline, bweight, knotFree]
    have e0 := hc 0 ⟨le_rfl, one_pos⟩
    have e1 := hc (1 / 2) ⟨by norm_num, by norm_num⟩
    rw [h0] at e0
    rw [h1] at e1
    linarith

end Spline
