import Enthymemata.BAMRS.StratifiedCandidates

/-!
# A cell's Bernstein coefficients (S87)

Statement S87 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`.

* `pow_eq_sum_bernstein`: on the unit interval `s^j = Σₖ (C(k, j)/C(n, j)) bₙ,ₖ(s)` for `j ≤ n`.
* `eval_eq_bernstein`: a polynomial of degree at most `n` is, on any interval `[c, d]`, the
  Bernstein form of `bernCoeff P c d n` in the interval's coordinate.
* `tensor_eq_bernsteinForm₂` (S87): a finite sum of products `a·P(x)·Q(y)`, `P` of degree at most
  `n` and `Q` at most `m`, which includes every tensor expansion over monomials, is on any box the
  tensor Bernstein form of explicit coefficients.
* `enclosure_tensor` (S87): so `enclosure_bernstein` applies to any function given on each cell of
  a subdivision by such a sum, the partial derivatives of a `BoxSurface`'s cells among them
  (`cellPartial₀`): the kept cells hold every zero.
-/

open Set Finset Polynomial

namespace BAMRS

/-- **Monomials in the Bernstein basis.** For `j ≤ n`,
`s^j = Σ_{k ≤ n} (C(k, j)/C(n, j))·C(n, k)·s^k·(1 − s)^{n−k}`. -/
theorem pow_eq_sum_bernstein {n j : ℕ} (hj : j ≤ n) (s : ℝ) :
    s ^ j = ∑ k ∈ range (n + 1), ((k.choose j : ℝ) / n.choose j) *
      ((n.choose k : ℝ) * s ^ k * (1 - s) ^ (n - k)) := by
  have hnj : (n.choose j : ℝ) ≠ 0 := by exact_mod_cast (Nat.choose_pos hj).ne'
  have hsplit : n + 1 = j + (n + 1 - j) := by omega
  rw [hsplit, Finset.sum_range_add]
  have h0 : ∑ k ∈ range j, ((k.choose j : ℝ) / n.choose j) *
      ((n.choose k : ℝ) * s ^ k * (1 - s) ^ (n - k)) = 0 :=
    Finset.sum_eq_zero fun k hk => by
      rw [Nat.choose_eq_zero_of_lt (mem_range.1 hk), Nat.cast_zero, zero_div, zero_mul]
  rw [h0, zero_add]
  have hpow : s ^ j = s ^ j * (s + (1 - s)) ^ (n - j) := by
    rw [show s + (1 - s) = 1 by ring, one_pow, mul_one]
  rw [hpow, add_pow, Finset.mul_sum, show n + 1 - j = n - j + 1 by omega]
  refine Finset.sum_congr rfl fun i hi => ?_
  have hc : (n.choose (j + i) : ℝ) * ((j + i).choose j) = n.choose j * (n - j).choose i := by
    have := Nat.choose_mul (n := n) (k := j + i) (s := j) (by omega)
    rw [show j + i - j = i by omega] at this
    exact_mod_cast this
  have key : ((j + i).choose j : ℝ) / n.choose j * n.choose (j + i) = (n - j).choose i := by
    rw [div_mul_eq_mul_div, div_eq_iff hnj]
    linear_combination hc
  rw [show n - (j + i) = n - j - i by omega, pow_add]
  calc s ^ j * (s ^ i * (1 - s) ^ (n - j - i) * ((n - j).choose i : ℝ))
      = ((n - j).choose i : ℝ) * (s ^ j * s ^ i * (1 - s) ^ (n - j - i)) := by ring
    _ = _ := by rw [← key]; ring

/-- The coefficients of `P` in the Bernstein basis of degree `n` on `[c, d]`. -/
noncomputable def bernCoeff (P : ℝ[X]) (c d : ℝ) (n k : ℕ) : ℝ :=
  ∑ j ∈ range (n + 1), (P.comp (C c + C (d - c) * X)).coeff j * ((k.choose j : ℝ) / n.choose j)

/-- **One variable.** A polynomial of degree at most `n` is, on `[c, d]`, the Bernstein form of
its coefficients `bernCoeff`, in the coordinate `s ↦ c + (d − c)s`. -/
theorem eval_eq_bernstein {P : ℝ[X]} {n : ℕ} (hP : P.natDegree ≤ n) (c d s : ℝ) :
    P.eval (c + (d - c) * s) = ∑ k ∈ range (n + 1),
      ((n.choose k : ℝ) * s ^ k * (1 - s) ^ (n - k)) * bernCoeff P c d n k := by
  set Q := P.comp (C c + C (d - c) * X)
  have hQ : Q.natDegree ≤ n := natDegree_comp_le.trans (by
    have : (C c + C (d - c) * X).natDegree ≤ 1 :=
      (natDegree_add_le _ _).trans
        (max_le (by simp) ((natDegree_C_mul_le _ _).trans natDegree_X_le))
    nlinarith)
  have heval : P.eval (c + (d - c) * s) = Q.eval s := by simp [Q, eval_comp]
  rw [heval, eval_eq_sum_range' (n := n + 1) (by omega)]
  unfold bernCoeff
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j hj => ?_
  rw [pow_eq_sum_bernstein (Nat.lt_succ_iff.1 (mem_range.1 hj)) s, Finset.mul_sum]
  exact Finset.sum_congr rfl fun k _ => by ring

/-- One variable, with Mathlib's `bernstein` on the unit interval. -/
theorem eval_eq_bernstein_fin {P : ℝ[X]} {n : ℕ} (hP : P.natDegree ≤ n) (c d : ℝ)
    (s : unitInterval) : P.eval (c + (d - c) * s) =
      ∑ k : Fin (n + 1), bernstein n k s * bernCoeff P c d n k := by
  rw [eval_eq_bernstein hP, ← Fin.sum_univ_eq_sum_range
    (fun k => ((n.choose k : ℝ) * (s : ℝ) ^ k * (1 - s) ^ (n - k)) * bernCoeff P c d n k)]
  simp only [bernstein_apply]

/-- **S87.** A finite sum of products `a·P(x)·Q(y)` with `P` of degree at most `n` and `Q` at most
`m` is, on any box `[c₀, d₀] × [c₁, d₁]`, the tensor Bernstein form of the coefficients
`Σ a·bernCoeff P·bernCoeff Q`. A tensor expansion over monomials is such a sum. -/
theorem tensor_eq_bernsteinForm₂ {τ : Type*} (T : Finset τ) (a : τ → ℝ) (P Q : τ → ℝ[X])
    {n m : ℕ} (hP : ∀ α ∈ T, (P α).natDegree ≤ n) (hQ : ∀ α ∈ T, (Q α).natDegree ≤ m)
    (c₀ d₀ c₁ d₁ : ℝ) (s t : unitInterval) :
    ∑ α ∈ T, a α * (P α).eval (c₀ + (d₀ - c₀) * s) * (Q α).eval (c₁ + (d₁ - c₁) * t) =
      BARS.bernsteinForm₂ n m (fun k l => ∑ α ∈ T, a α * bernCoeff (P α) c₀ d₀ n k *
        bernCoeff (Q α) c₁ d₁ m l) s t := by
  unfold BARS.bernsteinForm₂
  rw [Fintype.sum_prod_type]
  symm
  calc ∑ k : Fin (n + 1), ∑ l : Fin (m + 1), bernstein n k s * bernstein m l t *
        ∑ α ∈ T, a α * bernCoeff (P α) c₀ d₀ n k * bernCoeff (Q α) c₁ d₁ m l
      = ∑ k : Fin (n + 1), ∑ l : Fin (m + 1), ∑ α ∈ T, a α * (bernstein n k s *
          bernCoeff (P α) c₀ d₀ n k) * (bernstein m l t * bernCoeff (Q α) c₁ d₁ m l) :=
        Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => by
          rw [Finset.mul_sum]
          exact Finset.sum_congr rfl fun α _ => by ring
    _ = ∑ k : Fin (n + 1), ∑ α ∈ T, ∑ l : Fin (m + 1), a α * (bernstein n k s *
          bernCoeff (P α) c₀ d₀ n k) * (bernstein m l t * bernCoeff (Q α) c₁ d₁ m l) :=
        Finset.sum_congr rfl fun k _ => Finset.sum_comm
    _ = ∑ α ∈ T, ∑ k : Fin (n + 1), ∑ l : Fin (m + 1), a α * (bernstein n k s *
          bernCoeff (P α) c₀ d₀ n k) * (bernstein m l t * bernCoeff (Q α) c₁ d₁ m l) :=
        Finset.sum_comm
    _ = _ := Finset.sum_congr rfl fun α hα => by
        rw [eval_eq_bernstein_fin (hP α hα), eval_eq_bernstein_fin (hQ α hα), mul_assoc,
          Finset.sum_mul_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl fun k _ => ?_
        rw [Finset.mul_sum]
        exact Finset.sum_congr rfl fun l _ => by ring

/-- **S87, the enclosure on any subdivision.** If on each closed cell of a subdivision covering a
box a function is a finite sum of products `a·P(x)·Q(y)` of degrees at most `n` and `m`, the cells
whose Bernstein coefficients do not share a strict sign hold every zero of the function in the
box. -/
theorem enclosure_tensor {ι τ : Type*} {F : (Fin 2 → ℝ) → ℝ} {box : Set (Fin 2 → ℝ)}
    (c₀ d₀ c₁ d₁ : ι → ℝ) (h₀ : ∀ k, c₀ k < d₀ k) (h₁ : ∀ k, c₁ k < d₁ k) (T : ι → Finset τ)
    (a : ι → τ → ℝ) (P Q : ι → τ → ℝ[X]) {n m : ℕ}
    (hP : ∀ k, ∀ α ∈ T k, (P k α).natDegree ≤ n) (hQ : ∀ k, ∀ α ∈ T k, (Q k α).natDegree ≤ m)
    (hF : ∀ k, ∀ y : Fin 2 → ℝ, y 0 ∈ Icc (c₀ k) (d₀ k) → y 1 ∈ Icc (c₁ k) (d₁ k) →
      F y = ∑ α ∈ T k, a k α * (P k α).eval (y 0) * (Q k α).eval (y 1))
    (hcover : box ⊆ ⋃ k, {y | y 0 ∈ Icc (c₀ k) (d₀ k) ∧ y 1 ∈ Icc (c₁ k) (d₁ k)}) :
    ∀ y ∈ box, F y = 0 → ∃ k, ¬ ((∀ (i : Fin (n + 1)) (j : Fin (m + 1)), 0 < ∑ α ∈ T k,
        a k α * bernCoeff (P k α) (c₀ k) (d₀ k) n i * bernCoeff (Q k α) (c₁ k) (d₁ k) m j) ∨
        ∀ (i : Fin (n + 1)) (j : Fin (m + 1)), ∑ α ∈ T k,
          a k α * bernCoeff (P k α) (c₀ k) (d₀ k) n i *
          bernCoeff (Q k α) (c₁ k) (d₁ k) m j < 0) ∧
      y ∈ {y | y 0 ∈ Icc (c₀ k) (d₀ k) ∧ y 1 ∈ Icc (c₁ k) (d₁ k)} := by
  refine enclosure_bernstein c₀ d₀ c₁ d₁ h₀ h₁ n m _ (fun k s t => ?_) hcover
  have hs : c₀ k + (d₀ k - c₀ k) * s ∈ Icc (c₀ k) (d₀ k) :=
    ⟨by nlinarith [s.2.1, h₀ k], by nlinarith [s.2.2, h₀ k]⟩
  have ht : c₁ k + (d₁ k - c₁ k) * t ∈ Icc (c₁ k) (d₁ k) :=
    ⟨by nlinarith [t.2.1, h₁ k], by nlinarith [t.2.2, h₁ k]⟩
  rw [hF k _ (by simpa using hs) (by simpa using ht)]
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one]
  exact tensor_eq_bernsteinForm₂ (T k) (a k) (P k) (Q k) (hP k) (hQ k) _ _ _ _ s t

/-- **S87 on a `BoxSurface`.** If the factors have degree at most `n + 1` on the first axis and
`m` on the second, and a function is on each closed cell of a subdivision the first partial
derivative of a cell of the surface (the cell at `z k`), then the cells whose Bernstein
coefficients for that partial do not share a strict sign hold every zero of the function in the
box: every point where the surface's first partial vanishes, off no cell. -/
theorem enclosure_partial₀ {ι κ : Type*} (S : BoxSurface 2 κ) {n m : ℕ}
    (hdeg₀ : ∀ k, (S.factor 0 k).natDegree ≤ n + 1) (hdeg₁ : ∀ k, (S.factor 1 k).natDegree ≤ m)
    {F : (Fin 2 → ℝ) → ℝ} {box : Set (Fin 2 → ℝ)} (z : ι → Fin 2 → ℝ)
    (c₀ d₀ c₁ d₁ : ι → ℝ) (h₀ : ∀ k, c₀ k < d₀ k) (h₁ : ∀ k, c₁ k < d₁ k)
    (hF : ∀ k, ∀ y : Fin 2 → ℝ, y 0 ∈ Icc (c₀ k) (d₀ k) → y 1 ∈ Icc (c₁ k) (d₁ k) →
      F y = ∑ α ∈ (S.cell (z k)).1, (S.cell (z k)).2 α *
        (derivative (S.factor 0 (α 0))).eval (y 0) * (S.factor 1 (α 1)).eval (y 1))
    (hcover : box ⊆ ⋃ k, {y | y 0 ∈ Icc (c₀ k) (d₀ k) ∧ y 1 ∈ Icc (c₁ k) (d₁ k)}) :
    ∀ y ∈ box, F y = 0 → ∃ k, ¬ ((∀ (i : Fin (n + 1)) (j : Fin (m + 1)), 0 <
        ∑ α ∈ (S.cell (z k)).1, (S.cell (z k)).2 α *
          bernCoeff (derivative (S.factor 0 (α 0))) (c₀ k) (d₀ k) n i *
          bernCoeff (S.factor 1 (α 1)) (c₁ k) (d₁ k) m j) ∨
        ∀ (i : Fin (n + 1)) (j : Fin (m + 1)), ∑ α ∈ (S.cell (z k)).1, (S.cell (z k)).2 α *
          bernCoeff (derivative (S.factor 0 (α 0))) (c₀ k) (d₀ k) n i *
          bernCoeff (S.factor 1 (α 1)) (c₁ k) (d₁ k) m j < 0) ∧
      y ∈ {y | y 0 ∈ Icc (c₀ k) (d₀ k) ∧ y 1 ∈ Icc (c₁ k) (d₁ k)} :=
  enclosure_tensor c₀ d₀ c₁ d₁ h₀ h₁ (fun k => (S.cell (z k)).1) (fun k => (S.cell (z k)).2)
    (fun _ α => derivative (S.factor 0 (α 0))) (fun _ α => S.factor 1 (α 1))
    (fun _ α _ => (natDegree_derivative_le _).trans (by have := hdeg₀ (α 0); omega))
    (fun _ α _ => hdeg₁ (α 1)) hF hcover

/-- The witness: the line `x` on `[2, 4]` in the Bernstein basis of degree 1, whose coefficients
are the end values `2` and `4`. -/
theorem bernCoeff_line : bernCoeff X 2 4 1 0 = 2 ∧ bernCoeff X 2 4 1 1 = 4 := by
  simp [bernCoeff, Finset.sum_range_succ, coeff_X, coeff_C]

end BAMRS
