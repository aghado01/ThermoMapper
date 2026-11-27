import Enthymemata.ReversibleJump.MeasurableConvergence
import Enthymemata.ReversibleJump.Convergence
import Enthymemata.ReversibleJump.Bottleneck

/-!
# The finite case of S114, and a witness that is not degenerate (S132)

Statement S132 of `issues/lean/open-remainder-statements-brief.md`: S114d, and a witness for S114c
with `ε < 1`.

* `vecMeasure`, `matKernel`, `isMarkovKernel_matKernel` (a): a stochastic matrix as the Markov
  kernel `x ↦ Σ_y P(x, y)·δ_y` on a finite discrete space.
* `kpow_matKernel` (b): `κⁿ(x, {y}) = Pⁿ(x, y)`.
* `tv_eq_twice_best` (c): `Σ_y |p(y) − q(y)| = 2·(p(B) − q(B))` at `B = {p > q}`, and no set does
  better.
* `matKernel_invariant`, `convergence_of_kpow` (d): S99a's bound recovered from `kpow_dist_le`;
  `convergence_witness`: `!![¾, ¼; ¼, ¾]` with `δ = ½` and `r = 1`.
* `twoState_atom` (e): S104's two-state kernel meets `atom_dist_le`'s hypotheses with
  `ε = min(b, 1 − a)` and `K = 1`; `twoState_half`: at `a = b = ½`, `ε = ½`.
-/

open MeasureTheory ProbabilityTheory Finset
open scoped ENNReal

namespace ReversibleJump

variable {X : Type*} [Fintype X] [DecidableEq X] [MeasurableSpace X] [DiscreteMeasurableSpace X]

/-- The measure `Σ_y p(y)·δ_y` of a vector. -/
noncomputable def vecMeasure (p : X → ℝ) : Measure X :=
  ∑ y, ENNReal.ofReal (p y) • Measure.dirac y

omit [DecidableEq X] in
theorem vecMeasure_singleton (p : X → ℝ) (y : X) : vecMeasure p {y} = ENNReal.ofReal (p y) := by
  rw [vecMeasure, Measure.finsetSum_apply]
  simp only [Measure.smul_apply, smul_eq_mul]
  rw [sum_eq_single y (fun z _ hz => by
    rw [Measure.dirac_apply' _ (measurableSet_singleton y), Set.indicator_of_notMem
      (by simpa using hz), mul_zero]) (by simp),
    Measure.dirac_apply_of_mem (Set.mem_singleton y), mul_one]

omit [DecidableEq X] in
/-- A measure on a finite discrete space is the sum of its masses at the points. -/
theorem measure_eq_sum (m : Measure X) (B : Set X) [DecidablePred (· ∈ B)] :
    m B = ∑ y ∈ univ.filter (· ∈ B), m {y} := by
  rw [sum_measure_singleton]
  congr 1
  ext y
  simp

omit [DecidableEq X] in
theorem vecMeasure_isProb {p : X → ℝ} (hp0 : ∀ y, 0 ≤ p y) (hp1 : ∑ y, p y = 1) :
    IsProbabilityMeasure (vecMeasure p) := ⟨by
  rw [measure_eq_sum _ Set.univ, filter_true_of_mem fun _ _ => Set.mem_univ _]
  simp only [vecMeasure_singleton]
  rw [← ENNReal.ofReal_sum_of_nonneg fun y _ => hp0 y, hp1, ENNReal.ofReal_one]⟩

/-- **S132 (a).** A matrix as the kernel `x ↦ Σ_y P(x, y)·δ_y`. -/
noncomputable def matKernel (P : Matrix X X ℝ) : Kernel X X where
  toFun x := vecMeasure (P x)
  measurable' := Measurable.of_discrete

omit [DecidableEq X] in
theorem matKernel_singleton (P : Matrix X X ℝ) (x y : X) :
    matKernel P x {y} = ENNReal.ofReal (P x y) := vecMeasure_singleton (P x) y

omit [DecidableEq X] in
/-- **S132 (a).** For a stochastic matrix with nonnegative entries, a Markov kernel. -/
theorem isMarkovKernel_matKernel {P : Matrix X X ℝ} (hP0 : ∀ x y, 0 ≤ P x y)
    (hP1 : ∀ x, ∑ y, P x y = 1) : IsMarkovKernel (matKernel P) :=
  ⟨fun x => vecMeasure_isProb (hP0 x) (hP1 x)⟩

/-- **S132 (b).** `κⁿ(x, {y}) = Pⁿ(x, y)`. -/
theorem kpow_matKernel {P : Matrix X X ℝ} (hP0 : ∀ x y, 0 ≤ P x y) :
    ∀ n x y, kpow (matKernel P) n x {y} = ENNReal.ofReal ((P ^ n) x y) := by
  intro n
  induction n with
  | zero =>
    intro x y
    rw [kpow_zero, Kernel.id_apply, pow_zero, Matrix.one_apply,
      Measure.dirac_apply' _ (measurableSet_singleton y)]
    by_cases h : x = y
    · rw [if_pos h, h]; simp
    · rw [if_neg h, Set.indicator_of_notMem (by simpa using h)]; simp
  | succ n ih =>
    intro x y
    rw [kpow_succ, Kernel.comp_apply' _ _ _ (measurableSet_singleton y)]
    change ∫⁻ z, kpow (matKernel P) n z {y} ∂(vecMeasure (P x)) = _
    rw [vecMeasure, lintegral_finsetSum_measure]
    simp only [lintegral_smul_measure, lintegral_dirac, ih, smul_eq_mul]
    rw [← sum_congr rfl fun z _ => ENNReal.ofReal_mul (hP0 x z),
      ← ENNReal.ofReal_sum_of_nonneg fun z _ => mul_nonneg (hP0 x z) (matPow_nonneg hP0 n z y),
      pow_succ', Matrix.mul_apply]

omit [DecidableEq X] [MeasurableSpace X] [DiscreteMeasurableSpace X] in
/-- **S132 (c).** For two vectors of equal total, `Σ_y |p(y) − q(y)| = 2·(p(B) − q(B))` at
`B = {p > q}`, and no set does better. -/
theorem tv_eq_twice_best {p q : X → ℝ} (hpq : ∑ y, p y = ∑ y, q y) :
    ∑ y, |p y - q y| = 2 * ∑ y ∈ univ.filter (fun y => q y < p y), (p y - q y) ∧
      ∀ A : Finset X, ∑ y ∈ A, (p y - q y) ≤
        ∑ y ∈ univ.filter (fun y => q y < p y), (p y - q y) := by
  constructor
  · have h0 : ∑ y ∈ univ.filter (fun y => q y < p y), (p y - q y) +
        ∑ y ∈ univ.filter (fun y => ¬ q y < p y), (p y - q y) = 0 := by
      rw [sum_filter_add_sum_filter_not, sum_sub_distrib, hpq, sub_self]
    have hsplit := sum_filter_add_sum_filter_not univ (fun y => q y < p y) (fun y => |p y - q y|)
    have e1 : ∑ y ∈ univ.filter (fun y => q y < p y), |p y - q y| =
        ∑ y ∈ univ.filter (fun y => q y < p y), (p y - q y) :=
      sum_congr rfl fun y hy => abs_of_pos (sub_pos.2 (mem_filter.1 hy).2)
    have e2 : ∑ y ∈ univ.filter (fun y => ¬ q y < p y), |p y - q y| =
        -∑ y ∈ univ.filter (fun y => ¬ q y < p y), (p y - q y) := by
      rw [← sum_neg_distrib]
      exact sum_congr rfl fun y hy => abs_of_nonpos (by linarith [not_lt.1 (mem_filter.1 hy).2])
    rw [← hsplit, e1, e2]
    linarith
  · intro A
    have hA := sum_filter_add_sum_filter_not A (fun y => q y < p y) (fun y => p y - q y)
    have h1 : ∑ y ∈ A.filter (fun y => ¬ q y < p y), (p y - q y) ≤ 0 :=
      sum_nonpos fun y hy => by linarith [not_lt.1 (mem_filter.1 hy).2]
    have h2 : ∑ y ∈ A.filter (fun y => q y < p y), (p y - q y) ≤
        ∑ y ∈ univ.filter (fun y => q y < p y), (p y - q y) :=
      sum_le_sum_of_subset_of_nonneg (filter_subset_filter _ (subset_univ A))
        fun y hy _ => (sub_pos.2 (mem_filter.1 hy).2).le
    linarith

omit [DecidableEq X] in
/-- A stationary probability vector gives an invariant measure. -/
theorem matKernel_invariant {P : Matrix X X ℝ} (hP0 : ∀ x y, 0 ≤ P x y) {μ : X → ℝ}
    (hμ0 : ∀ y, 0 ≤ μ y) (hμP : ∀ y, ∑ x, μ x * P x y = μ y) :
    (matKernel P).Invariant (vecMeasure μ) := by
  unfold Kernel.Invariant
  rw [Measure.ext_iff_singleton]
  intro y
  rw [Measure.bind_apply (measurableSet_singleton y) (Kernel.aemeasurable _), vecMeasure,
    lintegral_finsetSum_measure]
  simp only [lintegral_smul_measure, lintegral_dirac, matKernel_singleton, smul_eq_mul]
  rw [← sum_congr rfl fun x _ => ENNReal.ofReal_mul (hμ0 x),
    ← ENNReal.ofReal_sum_of_nonneg fun x _ => mul_nonneg (hμ0 x) (hP0 x y), hμP,
    ← vecMeasure_singleton μ y, vecMeasure]

/-- **S132 (d), S99a recovered from `kpow_dist_le`.** Under `Pʳ(x, y) ≥ δ·ν(y)` for every `x` and
`y`, `Σ_y |Pⁿ(x, y) − μ(y)| ≤ 2·(1 − δ)^⌊n/r⌋` for the stationary probability vector `μ`. -/
theorem convergence_of_kpow {P : Matrix X X ℝ} (hP0 : ∀ x y, 0 ≤ P x y)
    (hP1 : ∀ x, ∑ y, P x y = 1) {ν : X → ℝ} (hν0 : ∀ y, 0 ≤ ν y) (hν1 : ∑ y, ν y = 1)
    {δ : ℝ} (hδ0 : 0 ≤ δ) {r : ℕ} (hmin : ∀ x y, δ * ν y ≤ (P ^ r) x y) {μ : X → ℝ}
    (hμ0 : ∀ y, 0 ≤ μ y) (hμ1 : ∑ y, μ y = 1) (hμP : ∀ y, ∑ x, μ x * P x y = μ y) (n : ℕ)
    (x : X) : ∑ y, |(P ^ n) x y - μ y| ≤ 2 * (1 - δ) ^ (n / r) := by
  haveI := isMarkovKernel_matKernel hP0 hP1
  haveI := vecMeasure_isProb hν0 hν1
  haveI := vecMeasure_isProb hμ0 hμ1
  have hmin' : ∀ z, ENNReal.ofReal δ • vecMeasure ν ≤ kpow (matKernel P) r z := fun z => by
    classical
    rw [Measure.le_iff]
    intro B _
    rw [Measure.smul_apply, smul_eq_mul, measure_eq_sum (vecMeasure ν) B,
      measure_eq_sum (kpow _ r z) B, mul_sum]
    exact sum_le_sum fun y _ => by
      rw [vecMeasure_singleton, kpow_matKernel hP0, ← ENNReal.ofReal_mul hδ0]
      exact ENNReal.ofReal_le_ofReal (hmin z y)
  have hd := kpow_dist_le (matKernel P) hmin' (matKernel_invariant hP0 hμ0 hμP)
    (B := {y | μ y < (P ^ n) x y}) (MeasurableSet.of_discrete) n x
  rw [ENNReal.toReal_ofReal hδ0] at hd
  have hk : (kpow (matKernel P) n x {y | μ y < (P ^ n) x y}).toReal =
      ∑ y ∈ univ.filter (fun y => μ y < (P ^ n) x y), (P ^ n) x y := by
    rw [measure_eq_sum, ENNReal.toReal_sum fun y _ => measure_ne_top _ _]
    refine sum_congr (by ext; simp) fun y _ => ?_
    rw [kpow_matKernel hP0, ENNReal.toReal_ofReal (matPow_nonneg hP0 n x y)]
  have hm : (vecMeasure μ {y | μ y < (P ^ n) x y}).toReal =
      ∑ y ∈ univ.filter (fun y => μ y < (P ^ n) x y), μ y := by
    rw [measure_eq_sum, ENNReal.toReal_sum fun y _ => measure_ne_top _ _]
    refine sum_congr (by ext; simp) fun y _ => ?_
    rw [vecMeasure_singleton, ENNReal.toReal_ofReal (hμ0 y)]
  have htv := (tv_eq_twice_best (p := fun y => (P ^ n) x y) (q := μ)
    (by rw [matPow_row_sum hP1 n x, hμ1])).1
  rw [htv, sum_sub_distrib, ← hk, ← hm]
  have := (abs_le.1 hd).2
  linarith

/-- **S132 (d)'s witness.** The kernel `!![¾, ¼; ¼, ¾]` with `ν = μ = (½, ½)`, `δ = ½` and `r = 1`
meets the minorization, so `Σ_y |Pⁿ(x, y) − ½| ≤ 2·(½)ⁿ`. -/
theorem convergence_witness (n : ℕ) (x : Fin 2) :
    ∑ y, |(twoKernel (1 / 4) (1 / 4) ^ n) x y - twoLaw (1 / 4) (1 / 4) y| ≤
      2 * (1 - 1 / 2) ^ n := by
  have hP0 := twoKernel_nonneg (a := 1 / 4) (b := 1 / 4) (by norm_num) (by norm_num)
    (by norm_num) (by norm_num)
  have hμ0 := twoLaw_nonneg (a := 1 / 4) (b := 1 / 4) (by norm_num) (by norm_num)
  have hμ1 := twoLaw_sum (a := 1 / 4) (b := 1 / 4) (by norm_num)
  have h := convergence_of_kpow hP0 twoKernel_stochastic hμ0 hμ1 (δ := 1 / 2) (by norm_num)
    (r := 1) (fun x y => by fin_cases x <;> fin_cases y <;> norm_num [twoKernel, twoLaw, pow_one])
    hμ0 hμ1 (twoLaw_reversible.stationary twoKernel_stochastic) n x
  rwa [Nat.div_one] at h

/-! ### S132 (e): a witness with `ε < 1` -/

/-- **S132 (e).** S104's two-state kernel `!![1 − a, a; b, 1 − b]` as a measurable kernel, with the
level the state's value and `o = 0`: the hypotheses of `atom_dist_le` hold with
`ε = min(b, 1 − a)` and `K = 1`, and its law `twoLaw a b` is invariant. -/
theorem twoState_atom {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (ha1 : a ≤ 1) (hb1 : b ≤ 1) :
    (∀ x : Fin 2, x.val = 0 ↔ x = 0) ∧
      (∀ x : Fin 2, 1 ≤ x.val →
        ENNReal.ofReal (min b (1 - a)) ≤ matKernel (twoKernel a b) x {z | z.val = x.val - 1}) ∧
      ENNReal.ofReal (min b (1 - a)) ≤ matKernel (twoKernel a b) 0 {0} ∧
      (∀ x : Fin 2, x.val ≤ 1) ∧
      (matKernel (twoKernel a b)).Invariant (vecMeasure (twoLaw a b)) := by
  refine ⟨fun x => ⟨fun h => Fin.ext h, fun h => by rw [h]; rfl⟩, fun x hx => ?_, ?_,
    fun x => by have := x.isLt; omega, ?_⟩
  · have hx1 : x = 1 := Fin.ext (by have := x.isLt; omega)
    subst hx1
    rw [show {z : Fin 2 | z.val = (1 : Fin 2).val - 1} = {0} by
      ext z; simp only [Set.mem_setOf_eq, Set.mem_singleton_iff]
      constructor
      · intro h; exact Fin.ext h
      · rintro rfl; rfl, matKernel_singleton]
    exact ENNReal.ofReal_le_ofReal (by simp [twoKernel])
  · rw [matKernel_singleton]
    exact ENNReal.ofReal_le_ofReal (by simp [twoKernel])
  · exact matKernel_invariant (twoKernel_nonneg ha hb ha1 hb1) (twoLaw_nonneg ha hb)
      (twoLaw_reversible.stationary twoKernel_stochastic)

/-- **S132 (e) with S114c.** At `a = b = ½` the atom bound holds with `ε = ½ < 1`:
`|κⁿ(x, B) − π(B)| ≤ (1 − ½)ⁿ` for the invariant law `π = (½, ½)`. -/
theorem twoState_half (B : Set (Fin 2)) (n : ℕ) (x : Fin 2) :
    |(kpow (matKernel (twoKernel (1 / 2) (1 / 2))) n x B).toReal -
      (vecMeasure (twoLaw (1 / 2) (1 / 2)) B).toReal| ≤ (1 - 1 / 2) ^ n := by
  obtain ⟨hko, hstep, hstay, hK, hinv⟩ := twoState_atom (a := 1 / 2) (b := 1 / 2)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  haveI := isMarkovKernel_matKernel (twoKernel_nonneg (a := 1 / 2) (b := 1 / 2) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num)) twoKernel_stochastic
  haveI := vecMeasure_isProb (twoLaw_nonneg (a := 1 / 2) (b := 1 / 2) (by norm_num) (by norm_num))
    (twoLaw_sum (by norm_num))
  have h := atom_dist_le (k := fun z : Fin 2 => z.val) (K := 1) (B := B) Measurable.of_discrete hko
    hstep hstay hK hinv MeasurableSet.of_discrete n x
  rwa [pow_one, Nat.div_one, ENNReal.toReal_ofReal (by norm_num),
    show min (1 / 2 : ℝ) (1 - 1 / 2) = 1 / 2 by norm_num] at h

end ReversibleJump
