import Enthymemata.ReversibleJump.TwoStepMixing
import Enthymemata.ReversibleJump.ComposedLifts

/-!
# The scan's rate in L² (S120)

Statement S120 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`. Rungs
`RevChain (k i) (μ i)`, each contracting the functions of mean zero by `ρᵢ`; `Π` the product target.
The product step contracts `L²(Π)`'s functions of mean zero by the largest `ρᵢ`, by an induction
over the rungs that step, with the conditional expectations `Eᵢ` (redraw rung `i` from `μᵢ`) as
the bookkeeping. The exchanges keep `Π` and contract `L²(Π)`, so the scan inherits the rate, and
the reversed scan is its adjoint.

* `of_comp`, `mulVec_comp`, `comp_assoc'`, `idK_comp`, `compList_append`, `contract_of_stationary`,
  `adjoint_comp`, `adjoint_compList`, `adjoint_pow`: kernel algebra.
* `mulVec_liftRung`, `revChain_liftRung`, `lift_step`, `partProd_comm_lift`, `partProd_contract`,
  `prodKernel_contract` (S120a): `‖(⊗kᵢ)u‖² ≤ ρ²·‖u‖²` for `Π(u) = 0`.
* `revScanKernel`, `scan_contract`, `revScan_contract`, `scan_adjoint` (S120b).
* `scan_tv_sq_le` (S120c): `(Σ_y |Kⁿ(x, y) − Π(y)|)² ≤ ρ²ⁿ·(1/Π(x) − 1)`.
* `scan_autocov_le`, `geom_double_sum_le`, `scan_mse_le_rate` (S120d).
* `acceptProb_smul`, `moveKernel_smul`, `prodScan_div`, `rung_rate`, `ReachHyp.scan_tv_sq_le`,
  `ReachHyp.scan_mse_le_rate`: (c) and (d) at S99c's scan, each rung at S118d's rate.
* `two_rate`, `scan_witness`: the two-state rung contracts by `|1 − a − b|`, with equality, and
  two such rungs meet (b)'s hypotheses.
-/

open Finset

namespace ReversibleJump

/-! ### Kernel algebra -/

section Algebra

variable {X : Type*} [Fintype X] [DecidableEq X]

omit [DecidableEq X] in
theorem of_comp (K₁ K₂ : X → X → ℝ) : Matrix.of (comp K₁ K₂) = Matrix.of K₁ * Matrix.of K₂ := by
  ext x z
  simp [comp, Matrix.mul_apply]

omit [DecidableEq X] in
theorem mulVec_comp (K₁ K₂ : X → X → ℝ) (u : X → ℝ) :
    (Matrix.of (comp K₁ K₂)).mulVec u = (Matrix.of K₁).mulVec ((Matrix.of K₂).mulVec u) := by
  rw [of_comp, Matrix.mulVec_mulVec]

omit [DecidableEq X] in
theorem comp_assoc' (K₁ K₂ K₃ : X → X → ℝ) : comp (comp K₁ K₂) K₃ = comp K₁ (comp K₂ K₃) :=
  Matrix.of.injective (by rw [of_comp, of_comp, of_comp, of_comp, Matrix.mul_assoc])

theorem idK_comp (K : X → X → ℝ) : comp idK K = K := by
  funext x z
  simp [comp, idK]

theorem compList_append (A B : List (X → X → ℝ)) :
    compList (A ++ B) = comp (compList A) (compList B) := by
  induction A with
  | nil => simp only [List.nil_append, compList, idK_comp]
  | cons K A ih => simp only [List.cons_append, compList, ih, comp_assoc']

theorem compList_single (K : X → X → ℝ) : compList [K] = K := comp_idK K

theorem mulVec_idK (u : X → ℝ) : (Matrix.of (idK : X → X → ℝ)).mulVec u = u := by
  funext x
  simp [mulVec_eq_sum, idK]

omit [DecidableEq X] in
/-- A nonnegative stochastic kernel that keeps `μ` contracts `L²(μ)`. -/
theorem contract_of_stationary {μ : X → ℝ} (hμ0 : ∀ x, 0 ≤ μ x) {K : X → X → ℝ}
    (hK0 : ∀ x y, 0 ≤ K x y) (hK1 : Stochastic K) (hst : Stationary μ K) (v : X → ℝ) :
    wInner μ ((Matrix.of K).mulVec v) ((Matrix.of K).mulVec v) ≤ wInner μ v v := by
  calc wInner μ ((Matrix.of K).mulVec v) ((Matrix.of K).mulVec v) =
        ∑ x, μ x * (∑ y, K x y * v y) ^ 2 := by
        simp only [wInner, mulVec_eq_sum, Matrix.of_apply]
        exact sum_congr rfl fun x _ => by ring
    _ ≤ ∑ x, μ x * ∑ y, K x y * v y ^ 2 := sum_le_sum fun x _ =>
        mul_le_mul_of_nonneg_left (sq_avg_le (K x) v (hK0 x) (hK1 x)) (hμ0 x)
    _ = ∑ y, (∑ x, μ x * K x y) * v y ^ 2 := by
        simp only [mul_sum, sum_mul]
        rw [sum_comm]
        exact sum_congr rfl fun y _ => sum_congr rfl fun x _ => by ring
    _ = wInner μ v v := by
        simp only [show ∀ y, ∑ x, μ x * K x y = μ y from hst, wInner]
        exact sum_congr rfl fun y _ => by ring

omit [DecidableEq X] in
/-- The adjoint of a composition is the composition of the adjoints, reversed. -/
theorem adjoint_comp {T : X → ℝ} {A A' B B' : X → X → ℝ} (hA : ∀ x y, T x * A x y = T y * A' y x)
    (hB : ∀ x y, T x * B x y = T y * B' y x) (x z : X) :
    T x * comp A B x z = T z * comp B' A' z x := by
  simp only [comp, mul_sum]
  refine sum_congr rfl fun y _ => ?_
  calc T x * (A x y * B y z) = (T x * A x y) * B y z := by ring
    _ = A' y x * (T y * B y z) := by rw [hA]; ring
    _ = A' y x * (T z * B' z y) := by rw [hB]
    _ = T z * (B' z y * A' y x) := by ring

/-- A list of kernels each reversible for `T` composes to a kernel whose `T`-adjoint is the list
reversed. -/
theorem adjoint_compList {T : X → ℝ} : ∀ Ks : List (X → X → ℝ), (∀ K ∈ Ks, Reversible T K) →
    ∀ x y, T x * compList Ks x y = T y * compList Ks.reverse y x
  | [], _, x, y => by
      simp only [compList, List.reverse_nil, idK]
      by_cases h : x = y
      · subst h; rfl
      · rw [if_neg h, if_neg (Ne.symm h), mul_zero, mul_zero]
  | K :: Ks, h, x, y => by
      rw [List.reverse_cons, compList_append, compList_single]
      exact adjoint_comp (h K List.mem_cons_self)
        (adjoint_compList Ks fun K' hK' => h K' (List.mem_cons_of_mem _ hK')) x y

/-- The adjoint relation passes to powers. -/
theorem adjoint_pow {T : X → ℝ} {K K' : X → X → ℝ} (h : ∀ x y, T x * K x y = T y * K' y x) :
    ∀ n x y, T x * (Matrix.of K ^ n) x y = T y * (Matrix.of K' ^ n) y x
  | 0, x, y => by
      simp only [pow_zero, Matrix.one_apply]
      by_cases hxy : x = y
      · subst hxy; rfl
      · rw [if_neg hxy, if_neg (Ne.symm hxy), mul_zero, mul_zero]
  | n + 1, x, z => by
      rw [pow_succ, pow_succ', Matrix.mul_apply, Matrix.mul_apply, mul_sum, mul_sum]
      refine sum_congr rfl fun y _ => ?_
      calc T x * ((Matrix.of K ^ n) x y * Matrix.of K y z)
          = (T x * (Matrix.of K ^ n) x y) * K y z := by rw [Matrix.of_apply]; ring
        _ = (Matrix.of K' ^ n) y x * (T y * K y z) := by rw [adjoint_pow h n x y]; ring
        _ = (Matrix.of K' ^ n) y x * (T z * K' z y) := by rw [h]
        _ = T z * (Matrix.of K' z y * (Matrix.of K' ^ n) y x) := by rw [Matrix.of_apply]; ring

omit [DecidableEq X] in
theorem of_stationary {T : X → ℝ} {K : X → X → ℝ} (h : Stationary T K) :
    ∀ y, ∑ x, T x * Matrix.of K x y = T y := fun y => by
  simp only [Matrix.of_apply]
  exact h y

omit [DecidableEq X] in
theorem of_stochastic {K : X → X → ℝ} (h : Stochastic K) : ∀ x, ∑ y, Matrix.of K x y = 1 :=
  fun x => by
    simp only [Matrix.of_apply]
    exact h x

omit [DecidableEq X] in
theorem wInner_add_self (μ a b : X → ℝ) :
    wInner μ (a + b) (a + b) = wInner μ a a + 2 * wInner μ a b + wInner μ b b := by
  unfold wInner
  rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib]
  exact sum_congr rfl fun x _ => by simp only [Pi.add_apply]; ring

end Algebra

/-! ### S120a: the product step -/

section Lifts

variable {L : ℕ} {S : Type*} [Fintype S] [DecidableEq S] {μ : Fin L → S → ℝ}

omit [DecidableEq S] in
theorem prodTarget_sum (hμ1 : ∀ i, ∑ s, μ i s = 1) : ∑ x, prodTarget μ x = 1 := by
  unfold prodTarget
  calc ∑ x : Fin L → S, ∏ i, μ i (x i) = ∏ i, ∑ s, μ i s :=
        (Fintype.prod_sum fun i s => μ i s).symm
    _ = 1 := prod_eq_one fun i _ => hμ1 i

omit [Fintype S] [DecidableEq S] in
theorem prodKernel_reversible {k : Fin L → S → S → ℝ} (hk : ∀ i, Reversible (μ i) (k i)) :
    Reversible (prodTarget μ) (prodKernel k) := fun x y => by
  unfold prodTarget prodKernel
  rw [← prod_mul_distrib, ← prod_mul_distrib]
  exact prod_congr rfl fun i _ => hk i (x i) (y i)

/-- A lifted step acts on rung `i` alone: `(Kᵢu)(x) = Σ_a K(xᵢ, a)·u(x with a at i)`. -/
theorem mulVec_liftRung (i : Fin L) (K : S → S → ℝ) (u : (Fin L → S) → ℝ) (x : Fin L → S) :
    (Matrix.of (liftRung i K)).mulVec u x = ∑ a, K (x i) a * u (Function.update x i a) := by
  simp only [mulVec_eq_sum, Matrix.of_apply, liftRung, ite_mul, zero_mul]
  rw [sum_agree' x i (fun y => K (x i) (y i) * u y)]
  simp only [Function.update_self]

/-- The redraw from `μᵢ` on every rung: `νᵢ(a, b) = μᵢ(b)`. -/
def redrawFam (μ : Fin L → S → ℝ) : Fin L → S → S → ℝ := fun i _ b => μ i b

theorem revChain_liftRung (hμ0 : ∀ i s, 0 ≤ μ i s) (hμ1 : ∀ i, ∑ s, μ i s = 1) (i : Fin L)
    {K : S → S → ℝ} (hK0 : ∀ a b, 0 ≤ K a b) (hK1 : Stochastic K) (hKr : Reversible (μ i) K) :
    RevChain (Matrix.of (liftRung i K)) (prodTarget μ) where
  nonneg x y := by
    simp only [Matrix.of_apply, liftRung]
    split_ifs
    · exact hK0 _ _
    · exact le_rfl
  row_sum x := liftRung_stochastic i hK1 x
  mu_nonneg := prodTarget_nonneg hμ0
  mu_sum := prodTarget_sum hμ1
  rev x y := liftRung_reversible i hKr x y

theorem revChain_redraw (hμ0 : ∀ i s, 0 ≤ μ i s) (hμ1 : ∀ i, ∑ s, μ i s = 1) (i : Fin L) :
    RevChain (Matrix.of (liftRung i (redrawFam μ i))) (prodTarget μ) :=
  revChain_liftRung hμ0 hμ1 i (fun _ b => hμ0 i b) (fun _ => hμ1 i) (fun _ _ => mul_comm _ _)

/-- `partProd` on `s` commutes with a lift on a rung outside `s`. -/
theorem partProd_comm_lift (kk : Fin L → S → S → ℝ) {s : Finset (Fin L)} {i : Fin L} (hi : i ∉ s)
    (K : S → S → ℝ) :
    comp (partProd kk s) (liftRung i K) = comp (liftRung i K) (partProd kk s) := by
  set k' := Function.update kk i K with hk'
  have hs : partProd kk s = partProd k' s := by
    funext x y
    unfold partProd
    refine prod_congr rfl fun j _ => ?_
    by_cases hj : j ∈ s
    · rw [if_pos hj, if_pos hj, hk', Function.update_of_ne (by rintro rfl; exact hi hj)]
    · rw [if_neg hj, if_neg hj]
  have hK : liftRung i K = liftRung i (k' i) := by rw [hk', Function.update_self]
  rw [hs, hK, comp_lift_partProd k' hi]
  have hnd : (s.toList ++ [i]).Nodup := by simp [List.nodup_append, Finset.nodup_toList, hi]
  have hl := compList_lifts k' (s.toList ++ [i]) hnd
  rw [List.map_append, compList_append, compList_lifts k' s.toList s.nodup_toList,
    Finset.toList_toFinset, List.map_singleton, compList_single] at hl
  rw [hl]
  congr 1
  ext j
  simp

/-- `partProd` of nonnegative, stochastic, `μ`-stationary steps is all three for `Π`. -/
theorem partProd_facts {kk : Fin L → S → S → ℝ} (hk0 : ∀ i a b, 0 ≤ kk i a b)
    (hk1 : ∀ i, Stochastic (kk i)) (hkst : ∀ i, Stationary (μ i) (kk i)) (s : Finset (Fin L)) :
    (∀ x y, 0 ≤ partProd kk s x y) ∧ Stochastic (partProd kk s) ∧
      Stationary (prodTarget μ) (partProd kk s) := by
  have h := compList_lifts kk s.toList s.nodup_toList
  rw [Finset.toList_toFinset] at h
  refine ⟨fun x y => prod_nonneg fun j _ => ?_, ?_, ?_⟩
  · split_ifs
    · exact hk0 _ _ _
    · unfold idK; split_ifs <;> norm_num
  · rw [← h]
    exact stochastic_compList _ fun K hK => by
      obtain ⟨j, -, rfl⟩ := List.mem_map.1 hK
      exact liftRung_stochastic j (hk1 j)
  · rw [← h]
    exact stationary_compList _ fun K hK => by
      obtain ⟨j, -, rfl⟩ := List.mem_map.1 hK
      exact liftRung_stationary j (hkst j)

variable {k : Fin L → Matrix S S ℝ}

/-- **S120a, one rung.** If `kᵢ` contracts the functions of mean zero in `L²(μᵢ)` by `r` in the
square, its lift satisfies `‖Kᵢv‖² ≤ (1 − r)·‖Eᵢv‖² + r·‖v‖²` for every `v`. -/
theorem lift_step (hP : ∀ i, RevChain (k i) (μ i)) (i : Fin L) {r : ℝ}
    (hr : ∀ f : S → ℝ, mean (μ i) f = 0 →
      wInner (μ i) ((k i).mulVec f) ((k i).mulVec f) ≤ r * wInner (μ i) f f)
    (v : (Fin L → S) → ℝ) :
    wInner (prodTarget μ) ((Matrix.of (liftRung i (k i))).mulVec v)
        ((Matrix.of (liftRung i (k i))).mulVec v) ≤
      (1 - r) * wInner (prodTarget μ) ((Matrix.of (liftRung i (redrawFam μ i))).mulVec v)
          ((Matrix.of (liftRung i (redrawFam μ i))).mulVec v) +
        r * wInner (prodTarget μ) v v := by
  have hμ0 : ∀ j s, 0 ≤ μ j s := fun j => (hP j).mu_nonneg
  have hμ1 : ∀ j, ∑ s, μ j s = 1 := fun j => (hP j).mu_sum
  have hPc := revChain_liftRung hμ0 hμ1 i (hP i).nonneg (hP i).row_sum (hP i).rev
  have hEc := revChain_redraw hμ0 hμ1 i
  set T := prodTarget μ
  set Pm := Matrix.of (liftRung i (k i))
  set Em := Matrix.of (liftRung i (redrawFam μ i))
  set m := Em.mulVec v with hm
  set w := v - m with hw
  -- `m` does not see rung `i`
  have hmconst : ∀ a x, m (Function.update x i a) = m x := fun a x => by
    simp only [hm, Em, mulVec_liftRung, Function.update_idem, redrawFam]
  have hEm : Em.mulVec m = m := funext fun x => by
    simp only [Em, mulVec_liftRung, redrawFam, hmconst, ← sum_mul, hμ1, one_mul]
  have hPm : Pm.mulVec m = m := funext fun x => by
    simp only [Pm, mulVec_liftRung, hmconst, ← sum_mul, (hP i).row_sum, one_mul]
  have hEw : Em.mulVec w = 0 := by rw [hw, Matrix.mulVec_sub, hEm, sub_self]
  have hmw : wInner T m w = 0 := by
    rw [hm, ← hEc.selfAdj v w, hEw]
    simp [wInner]
  have hPv : Pm.mulVec v = m + Pm.mulVec w := by
    rw [hw, Matrix.mulVec_sub, hPm, add_sub_cancel]
  have hcross : wInner T m (Pm.mulVec w) = 0 := by rw [hPc.selfAdj, hPm, hmw]
  have hv : wInner T v v = wInner T m m + wInner T w w := by
    have : v = m + w := by rw [hw, add_sub_cancel]
    rw [this, wInner_add_self, hmw]
    ring
  -- the fibers of rung `i`
  have hfib : wInner T (Pm.mulVec w) (Pm.mulVec w) ≤ r * wInner T w w := by
    have hsq : ∀ g : (Fin L → S) → ℝ, wInner T g g = mean T (fun x => g x * g x) := fun g =>
      sum_congr rfl fun x _ => by ring
    have hpt : ∀ x, Em.mulVec (fun y => Pm.mulVec w y * Pm.mulVec w y) x ≤
        r * Em.mulVec (fun y => w y * w y) x := fun x => by
      set f : S → ℝ := fun b => w (Function.update x i b) with hf
      have hf0 : mean (μ i) f = 0 := by
        have := congrFun hEw x
        simpa [Em, mulVec_liftRung, redrawFam, mean, hf] using this
      have hPf : ∀ a, Pm.mulVec w (Function.update x i a) = (k i).mulVec f a := fun a => by
        rw [show Pm = Matrix.of (liftRung i (k i)) from rfl, mulVec_liftRung]
        simp only [Function.update_self, Function.update_idem, hf, mulVec_eq_sum]
      have h1 : Em.mulVec (fun y => Pm.mulVec w y * Pm.mulVec w y) x =
          wInner (μ i) ((k i).mulVec f) ((k i).mulVec f) := by
        simp only [Em, mulVec_liftRung, redrawFam, hPf, wInner]
        exact sum_congr rfl fun a _ => by ring
      have h2 : Em.mulVec (fun y => w y * w y) x = wInner (μ i) f f := by
        simp only [Em, mulVec_liftRung, redrawFam, hf, wInner]
        exact sum_congr rfl fun a _ => by ring
      rw [h1, h2]
      exact hr f hf0
    rw [hsq, hsq, ← mean_mulVec_of_stationary hEc.stationary,
      ← mean_mulVec_of_stationary hEc.stationary (fun y => w y * w y), mean, mean, mul_sum]
    exact sum_le_sum fun x _ => by
      calc T x * Em.mulVec (fun y => Pm.mulVec w y * Pm.mulVec w y) x
          ≤ T x * (r * Em.mulVec (fun y => w y * w y) x) :=
            mul_le_mul_of_nonneg_left (hpt x) (prodTarget_nonneg hμ0 x)
        _ = r * (T x * Em.mulVec (fun y => w y * w y) x) := by ring
  rw [hPv, wInner_add_self, hcross]
  have : wInner T w w = wInner T v v - wInner T m m := by linarith
  rw [this] at hfib
  linarith

/-- `Eᵢ` is idempotent. -/
theorem redraw_idem (hμ1 : ∀ i, ∑ s, μ i s = 1) (i : Fin L) (z : (Fin L → S) → ℝ) :
    (Matrix.of (liftRung i (redrawFam μ i))).mulVec
        ((Matrix.of (liftRung i (redrawFam μ i))).mulVec z) =
      (Matrix.of (liftRung i (redrawFam μ i))).mulVec z := by
  funext x
  simp only [mulVec_liftRung, redrawFam, Function.update_idem]
  rw [← sum_mul, hμ1, one_mul]

/-- `‖z‖² = ‖Eᵢz‖² + ‖z − Eᵢz‖²`. -/
theorem redraw_pyth (hμ0 : ∀ i s, 0 ≤ μ i s) (hμ1 : ∀ i, ∑ s, μ i s = 1) (i : Fin L)
    (z : (Fin L → S) → ℝ) :
    wInner (prodTarget μ) z z =
      wInner (prodTarget μ) ((Matrix.of (liftRung i (redrawFam μ i))).mulVec z)
          ((Matrix.of (liftRung i (redrawFam μ i))).mulVec z) +
        wInner (prodTarget μ) (z - (Matrix.of (liftRung i (redrawFam μ i))).mulVec z)
          (z - (Matrix.of (liftRung i (redrawFam μ i))).mulVec z) := by
  have hEc := revChain_redraw hμ0 hμ1 i
  have h0 : wInner (prodTarget μ) ((Matrix.of (liftRung i (redrawFam μ i))).mulVec z)
      (z - (Matrix.of (liftRung i (redrawFam μ i))).mulVec z) = 0 := by
    rw [← hEc.selfAdj, Matrix.mulVec_sub, redraw_idem hμ1 i z, sub_self]
    simp [wInner]
  have e : z = (Matrix.of (liftRung i (redrawFam μ i))).mulVec z +
      (z - (Matrix.of (liftRung i (redrawFam μ i))).mulVec z) := (add_sub_cancel _ _).symm
  conv_lhs => rw [e]
  rw [wInner_add_self, h0]
  ring

omit [DecidableEq S] in
theorem redrawFam_stationary (hμ1 : ∀ i, ∑ s, μ i s = 1) (i : Fin L) :
    Stationary (μ i) (redrawFam μ i) := fun b => by
  simp only [redrawFam]
  rw [← sum_mul, hμ1, one_mul]

/-- **S120a, the rungs in `s`.** With every `ρᵢ ≤ ρ ≤ 1`,
`‖Kₛu‖² ≤ (1 − ρ²)·‖Eₛu‖² + ρ²·‖u‖²` for every `u`, `Kₛ` the rungs in `s` stepping and `Eₛ` their
redraw. -/
theorem partProd_contract (hP : ∀ i, RevChain (k i) (μ i)) {ρ : Fin L → ℝ} {ρ' : ℝ}
    (hrate : ∀ i (f : S → ℝ), mean (μ i) f = 0 →
      wInner (μ i) ((k i).mulVec f) ((k i).mulVec f) ≤ ρ i ^ 2 * wInner (μ i) f f)
    (hρ0 : ∀ i, 0 ≤ ρ i) (hρ : ∀ i, ρ i ≤ ρ') (hρ1 : ρ' ≤ 1) (s : Finset (Fin L))
    (u : (Fin L → S) → ℝ) :
    wInner (prodTarget μ) ((Matrix.of (partProd k s)).mulVec u)
        ((Matrix.of (partProd k s)).mulVec u) ≤
      (1 - ρ' ^ 2) * wInner (prodTarget μ) ((Matrix.of (partProd (redrawFam μ) s)).mulVec u)
          ((Matrix.of (partProd (redrawFam μ) s)).mulVec u) +
        ρ' ^ 2 * wInner (prodTarget μ) u u := by
  have hμ0 : ∀ j s, 0 ≤ μ j s := fun j => (hP j).mu_nonneg
  have hμ1 : ∀ j, ∑ s, μ j s = 1 := fun j => (hP j).mu_sum
  induction s using Finset.induction_on generalizing u with
  | empty =>
    rw [partProd_empty, partProd_empty, mulVec_idK]
    exact le_of_eq (by ring)
  | @insert i s hi ih =>
    have hA : (Matrix.of (partProd k (insert i s))).mulVec u =
        (Matrix.of (liftRung i (k i))).mulVec ((Matrix.of (partProd k s)).mulVec u) := by
      rw [← comp_lift_partProd k hi, mulVec_comp]
    have hE : (Matrix.of (partProd (redrawFam μ) (insert i s))).mulVec u =
        (Matrix.of (liftRung i (redrawFam μ i))).mulVec
          ((Matrix.of (partProd (redrawFam μ) s)).mulVec u) := by
      rw [← comp_lift_partProd (redrawFam μ) hi, mulVec_comp]
    have hc1 : (Matrix.of (liftRung i (redrawFam μ i))).mulVec
        ((Matrix.of (partProd k s)).mulVec u) =
        (Matrix.of (partProd k s)).mulVec
          ((Matrix.of (liftRung i (redrawFam μ i))).mulVec u) := by
      rw [← mulVec_comp, ← mulVec_comp, partProd_comm_lift k hi]
    have hc2 : ∀ z, (Matrix.of (liftRung i (redrawFam μ i))).mulVec
        ((Matrix.of (partProd (redrawFam μ) s)).mulVec z) =
        (Matrix.of (partProd (redrawFam μ) s)).mulVec
          ((Matrix.of (liftRung i (redrawFam μ i))).mulVec z) := fun z => by
      rw [← mulVec_comp, ← mulVec_comp, partProd_comm_lift (redrawFam μ) hi]
    have step := lift_step hP i (r := ρ i ^ 2) (hrate i) ((Matrix.of (partProd k s)).mulVec u)
    rw [hc1] at step
    have ih1 := ih ((Matrix.of (liftRung i (redrawFam μ i))).mulVec u)
    rw [← hc2 u] at ih1
    have ih2 := ih u
    obtain ⟨hEs0, hEs1, hEsst⟩ := partProd_facts (μ := μ) (kk := redrawFam μ)
      (fun j _ b => hμ0 j b) (fun j _ => hμ1 j) (fun j => redrawFam_stationary hμ1 j) s
    have p1 := redraw_pyth hμ0 hμ1 i ((Matrix.of (partProd (redrawFam μ) s)).mulVec u)
    have p2 := redraw_pyth hμ0 hμ1 i u
    have hsub : (Matrix.of (partProd (redrawFam μ) s)).mulVec u -
        (Matrix.of (liftRung i (redrawFam μ i))).mulVec
          ((Matrix.of (partProd (redrawFam μ) s)).mulVec u) =
        (Matrix.of (partProd (redrawFam μ) s)).mulVec
          (u - (Matrix.of (liftRung i (redrawFam μ i))).mulVec u) := by
      rw [hc2, Matrix.mulVec_sub]
    rw [hsub] at p1
    have hcon := contract_of_stationary (prodTarget_nonneg hμ0) hEs0 hEs1 hEsst
      (u - (Matrix.of (liftRung i (redrawFam μ i))).mulVec u)
    have hq0 := wInner_self_nonneg (prodTarget_nonneg hμ0)
      ((Matrix.of (partProd (redrawFam μ) s)).mulVec
        (u - (Matrix.of (liftRung i (redrawFam μ i))).mulVec u))
    have hq'0 := wInner_self_nonneg (prodTarget_nonneg hμ0)
      (u - (Matrix.of (liftRung i (redrawFam μ i))).mulVec u)
    rw [hA, hE]
    rw [p1, p2] at ih2
    conv_rhs => rw [p2]
    have hr0 : 0 ≤ ρ i ^ 2 := sq_nonneg _
    have hrR : ρ i ^ 2 ≤ ρ' ^ 2 := pow_le_pow_left₀ (hρ0 i) (hρ i) 2
    have hR1 : ρ' ^ 2 ≤ 1 := pow_le_one₀ ((hρ0 i).trans (hρ i)) hρ1
    set r := ρ i ^ 2
    set R := ρ' ^ 2
    have t1 := mul_le_mul_of_nonneg_left ih1 (show 0 ≤ 1 - r by linarith)
    have t2 := mul_le_mul_of_nonneg_left ih2 hr0
    have t3 := mul_le_mul_of_nonneg_left hcon (mul_nonneg hr0 (show 0 ≤ 1 - R by linarith))
    have t4 := mul_le_mul_of_nonneg_right (show r * (1 - R) ≤ (1 - r) * R by nlinarith) hq'0
    linarith [step, t1, t2, t3, t4]

omit [Fintype S] in
theorem partProd_univ (kk : Fin L → S → S → ℝ) : partProd kk univ = prodKernel kk := by
  funext x y
  simp [partProd, prodKernel]

omit [DecidableEq S] in
/-- **S120a** (tensorization). Rungs `RevChain (k i) (μ i)` contracting their functions of mean
zero by `ρᵢ ≤ ρ ≤ 1`: the product step contracts `L²(Π)`'s functions of mean zero by `ρ`,
`‖(⊗kᵢ)u‖² ≤ ρ²·‖u‖²` for `Π(u) = 0`. -/
theorem prodKernel_contract (hP : ∀ i, RevChain (k i) (μ i)) {ρ : Fin L → ℝ} {ρ' : ℝ}
    (hrate : ∀ i (f : S → ℝ), mean (μ i) f = 0 →
      wInner (μ i) ((k i).mulVec f) ((k i).mulVec f) ≤ ρ i ^ 2 * wInner (μ i) f f)
    (hρ0 : ∀ i, 0 ≤ ρ i) (hρ : ∀ i, ρ i ≤ ρ') (hρ1 : ρ' ≤ 1) {u : (Fin L → S) → ℝ}
    (hu : mean (prodTarget μ) u = 0) :
    wInner (prodTarget μ) ((Matrix.of (prodKernel k)).mulVec u)
        ((Matrix.of (prodKernel k)).mulVec u) ≤ ρ' ^ 2 * wInner (prodTarget μ) u u := by
  classical
  have h := partProd_contract hP hrate hρ0 hρ hρ1 univ u
  have h2 : (Matrix.of (partProd (redrawFam μ) univ)).mulVec u = 0 := by
    funext x
    simp only [mulVec_eq_sum, Matrix.of_apply, partProd, mem_univ, if_true, redrawFam,
      Pi.zero_apply]
    exact hu
  rw [partProd_univ, h2] at h
  simpa [wInner] using h

/-! ### S120b: the scan and the reversed scan -/

/-- **The reversed scan:** the exchanges of the list in reverse order, then the product step. -/
noncomputable def revScanKernel (π : Fin L → S → ℝ) (kk : Fin L → S → S → ℝ)
    (pairs : List (Fin L × Fin L)) : (Fin L → S) → (Fin L → S) → ℝ :=
  comp (compList (pairs.reverse.map fun p => exchangeKernel π p.1 p.2)) (prodKernel kk)

theorem exch_facts (hμ0 : ∀ i s, 0 ≤ μ i s) (pairs : List (Fin L × Fin L)) :
    (∀ x y, 0 ≤ compList (pairs.map fun p => exchangeKernel μ p.1 p.2) x y) ∧
      Stochastic (compList (pairs.map fun p => exchangeKernel μ p.1 p.2)) ∧
      Stationary (prodTarget μ) (compList (pairs.map fun p => exchangeKernel μ p.1 p.2)) :=
  ⟨exchanges_nonneg hμ0 pairs,
    stochastic_compList _ fun K hK => by
      obtain ⟨p, -, rfl⟩ := List.mem_map.1 hK
      exact exchange_stochastic μ p.1 p.2,
    stationary_compList _ fun K hK => by
      obtain ⟨p, -, rfl⟩ := List.mem_map.1 hK
      exact exchange_stationary hμ0 p.1 p.2⟩

/-- **S120b, the scan.** `‖Ku‖² ≤ ρ²·‖u‖²` for `Π(u) = 0`, `K` the scan with any list of
exchanges. -/
theorem scan_contract (hP : ∀ i, RevChain (k i) (μ i)) {ρ : Fin L → ℝ} {ρ' : ℝ}
    (hrate : ∀ i (f : S → ℝ), mean (μ i) f = 0 →
      wInner (μ i) ((k i).mulVec f) ((k i).mulVec f) ≤ ρ i ^ 2 * wInner (μ i) f f)
    (hρ0 : ∀ i, 0 ≤ ρ i) (hρ : ∀ i, ρ i ≤ ρ') (hρ1 : ρ' ≤ 1) (pairs : List (Fin L × Fin L))
    {u : (Fin L → S) → ℝ} (hu : mean (prodTarget μ) u = 0) :
    wInner (prodTarget μ) ((Matrix.of (prodScanKernel μ k pairs)).mulVec u)
        ((Matrix.of (prodScanKernel μ k pairs)).mulVec u) ≤ ρ' ^ 2 * wInner (prodTarget μ) u u := by
  have hμ0 : ∀ j s, 0 ≤ μ j s := fun j => (hP j).mu_nonneg
  obtain ⟨hX0, hX1, hXst⟩ := exch_facts hμ0 pairs
  rw [show prodScanKernel μ k pairs = comp (prodKernel k)
    (compList (pairs.map fun p => exchangeKernel μ p.1 p.2)) from rfl, mulVec_comp]
  have hm : mean (prodTarget μ)
      ((Matrix.of (compList (pairs.map fun p => exchangeKernel μ p.1 p.2))).mulVec u) = 0 := by
    rw [mean_mulVec_of_stationary (of_stationary hXst), hu]
  calc _ ≤ ρ' ^ 2 * wInner (prodTarget μ)
          ((Matrix.of (compList (pairs.map fun p => exchangeKernel μ p.1 p.2))).mulVec u)
          ((Matrix.of (compList (pairs.map fun p => exchangeKernel μ p.1 p.2))).mulVec u) :=
        prodKernel_contract hP hrate hρ0 hρ hρ1 hm
    _ ≤ ρ' ^ 2 * wInner (prodTarget μ) u u :=
        mul_le_mul_of_nonneg_left (contract_of_stationary (prodTarget_nonneg hμ0) hX0 hX1 hXst u)
          (sq_nonneg _)

/-- **S120b, the reversed scan.** The same for the reversed scan. -/
theorem revScan_contract (hP : ∀ i, RevChain (k i) (μ i)) {ρ : Fin L → ℝ} {ρ' : ℝ}
    (hrate : ∀ i (f : S → ℝ), mean (μ i) f = 0 →
      wInner (μ i) ((k i).mulVec f) ((k i).mulVec f) ≤ ρ i ^ 2 * wInner (μ i) f f)
    (hρ0 : ∀ i, 0 ≤ ρ i) (hρ : ∀ i, ρ i ≤ ρ') (hρ1 : ρ' ≤ 1) (pairs : List (Fin L × Fin L))
    {u : (Fin L → S) → ℝ} (hu : mean (prodTarget μ) u = 0) :
    wInner (prodTarget μ) ((Matrix.of (revScanKernel μ k pairs)).mulVec u)
        ((Matrix.of (revScanKernel μ k pairs)).mulVec u) ≤ ρ' ^ 2 * wInner (prodTarget μ) u u := by
  have hμ0 : ∀ j s, 0 ≤ μ j s := fun j => (hP j).mu_nonneg
  obtain ⟨hX0, hX1, hXst⟩ := exch_facts hμ0 pairs.reverse
  rw [revScanKernel, mulVec_comp]
  exact (contract_of_stationary (prodTarget_nonneg hμ0) hX0 hX1 hXst _).trans
    (prodKernel_contract hP hrate hρ0 hρ hρ1 hu)

theorem revScan_stationary (hP : ∀ i, RevChain (k i) (μ i)) (pairs : List (Fin L × Fin L)) :
    Stationary (prodTarget μ) (revScanKernel μ k pairs) ∧ Stochastic (revScanKernel μ k pairs) := by
  have hμ0 : ∀ j s, 0 ≤ μ j s := fun j => (hP j).mu_nonneg
  obtain ⟨-, hX1, hXst⟩ := exch_facts hμ0 pairs.reverse
  exact ⟨hXst.comp (prodKernel_stationary fun i => (hP i).stationary),
    hX1.comp (prodKernel_stochastic fun i => (hP i).row_sum)⟩

/-- **S120b, the adjoint.** `Π(x)·K(x, y) = Π(y)·K*(y, x)`, `K*` the reversed scan. -/
theorem scan_adjoint (hP : ∀ i, RevChain (k i) (μ i)) (pairs : List (Fin L × Fin L))
    (x y : Fin L → S) :
    prodTarget μ x * prodScanKernel μ k pairs x y =
      prodTarget μ y * revScanKernel μ k pairs y x := by
  have hμ0 : ∀ j s, 0 ≤ μ j s := fun j => (hP j).mu_nonneg
  have hX := adjoint_compList (T := prodTarget μ) (pairs.map fun p => exchangeKernel μ p.1 p.2)
    (fun K hK => by
      obtain ⟨p, -, rfl⟩ := List.mem_map.1 hK
      exact exchange_reversible hμ0 p.1 p.2)
  rw [← List.map_reverse] at hX
  exact adjoint_comp (prodKernel_reversible fun i => (hP i).rev) hX x y

/-! ### S120c -/

/-- **S120c.** From `x` of positive mass, `(Σ_y |Kⁿ(x, y) − Π(y)|)² ≤ ρ²ⁿ·(1/Π(x) − 1)`, through the
reversed scan. -/
theorem scan_tv_sq_le (hP : ∀ i, RevChain (k i) (μ i)) {ρ : Fin L → ℝ} {ρ' : ℝ}
    (hrate : ∀ i (f : S → ℝ), mean (μ i) f = 0 →
      wInner (μ i) ((k i).mulVec f) ((k i).mulVec f) ≤ ρ i ^ 2 * wInner (μ i) f f)
    (hρ0 : ∀ i, 0 ≤ ρ i) (hρ : ∀ i, ρ i ≤ ρ') (hρ1 : ρ' ≤ 1) (pairs : List (Fin L × Fin L))
    {x : Fin L → S} (hx : 0 < prodTarget μ x) (n : ℕ) :
    (∑ y, |(Matrix.of (prodScanKernel μ k pairs) ^ n) x y - prodTarget μ y|) ^ 2 ≤
      ρ' ^ (2 * n) * (1 / prodTarget μ x - 1) := by
  have hμ0 : ∀ j s, 0 ≤ μ j s := fun j => (hP j).mu_nonneg
  have hμ1 : ∀ j, ∑ s, μ j s = 1 := fun j => (hP j).mu_sum
  have hT0 := prodTarget_nonneg hμ0
  have hT1 := prodTarget_sum hμ1
  obtain ⟨hst', hsto'⟩ := revScan_stationary hP pairs
  have hadj := adjoint_pow (scan_adjoint hP pairs) n x
  have hrow := matPow_row_sum (of_stochastic hsto') n
  set T := prodTarget μ
  set M' := Matrix.of (revScanKernel μ k pairs)
  set g : (Fin L → S) → ℝ := fun z => (if z = x then 1 / T x else 0) - 1 with hg
  have hgmean : mean T g = 0 := by
    simp only [mean, hg, mul_sub, sum_sub_distrib, mul_ite, mul_zero, sum_ite_eq', mem_univ,
      if_true, mul_one, hT1]
    field_simp
    ring
  have hgnorm : wInner T g g = 1 / T x - 1 := by
    have e : ∀ z, T z * g z * g z = (if z = x then 1 / T x - 2 else 0) + T z := fun z => by
      simp only [hg]
      split_ifs with h
      · subst h; field_simp; ring
      · ring
    simp only [wInner, e, sum_add_distrib, sum_ite_eq', mem_univ, if_true, hT1]
    ring
  have hpt : ∀ y, (Matrix.of (prodScanKernel μ k pairs) ^ n) x y - T y =
      T y * (M' ^ n).mulVec g y := fun y => by
    simp only [mulVec_eq_sum, hg, mul_sub, sum_sub_distrib, mul_ite, mul_zero, sum_ite_eq',
      mem_univ, if_true, mul_one, hrow y]
    have := hadj y
    field_simp
    linarith
  have hmean : ∀ m, mean T ((M' ^ m).mulVec g) = 0 := fun m => by
    rw [mean_mulVec_of_stationary (fun y => matPow_stationary (of_stationary hst') m y), hgmean]
  have hit : ∀ m, wInner T ((M' ^ m).mulVec g) ((M' ^ m).mulVec g) ≤
      (ρ' ^ 2) ^ m * wInner T g g := by
    intro m
    induction m with
    | zero => simp
    | succ m ih =>
      rw [pow_succ', ← Matrix.mulVec_mulVec, pow_succ]
      calc wInner T (M'.mulVec ((M' ^ m).mulVec g)) (M'.mulVec ((M' ^ m).mulVec g))
          ≤ ρ' ^ 2 * wInner T ((M' ^ m).mulVec g) ((M' ^ m).mulVec g) :=
            revScan_contract hP hrate hρ0 hρ hρ1 pairs (hmean m)
        _ ≤ ρ' ^ 2 * ((ρ' ^ 2) ^ m * wInner T g g) :=
            mul_le_mul_of_nonneg_left ih (sq_nonneg _)
        _ = (ρ' ^ 2) ^ m * ρ' ^ 2 * wInner T g g := by ring
  have hcs := weighted_cs (univ : Finset (Fin L → S)) (w := T) (a := fun _ => 1)
    (b := fun y => |(M' ^ n).mulVec g y|) fun y _ => hT0 y
  simp only [mul_one, one_pow, sq_abs, hT1, one_mul] at hcs
  have hsum : ∑ y, |(Matrix.of (prodScanKernel μ k pairs) ^ n) x y - T y| =
      ∑ y, T y * |(M' ^ n).mulVec g y| :=
    sum_congr rfl fun y _ => by rw [hpt, abs_mul, abs_of_nonneg (hT0 y)]
  have hnorm : ∑ y, T y * (M' ^ n).mulVec g y ^ 2 =
      wInner T ((M' ^ n).mulVec g) ((M' ^ n).mulVec g) := sum_congr rfl fun y _ => by
    simp only [sq, mul_assoc]
  rw [hsum, pow_mul]
  calc (∑ y, T y * |(M' ^ n).mulVec g y|) ^ 2 ≤ ∑ y, T y * (M' ^ n).mulVec g y ^ 2 := hcs
    _ = wInner T ((M' ^ n).mulVec g) ((M' ^ n).mulVec g) := hnorm
    _ ≤ (ρ' ^ 2) ^ n * wInner T g g := hit n
    _ = (ρ' ^ 2) ^ n * (1 / T x - 1) := by rw [hgnorm]

/-! ### S120d -/

/-- **S120d, the autocovariances.** `|γ_j| ≤ ρʲ·Var_Π(h)` for the scan. -/
theorem scan_autocov_le (hP : ∀ i, RevChain (k i) (μ i)) {ρ : Fin L → ℝ} {ρ' : ℝ}
    (hrate : ∀ i (f : S → ℝ), mean (μ i) f = 0 →
      wInner (μ i) ((k i).mulVec f) ((k i).mulVec f) ≤ ρ i ^ 2 * wInner (μ i) f f)
    (hρ0 : ∀ i, 0 ≤ ρ i) (hρ : ∀ i, ρ i ≤ ρ') (hρ'0 : 0 ≤ ρ') (hρ1 : ρ' ≤ 1)
    (pairs : List (Fin L × Fin L)) (h : (Fin L → S) → ℝ) (j : ℕ) :
    |autocov (Matrix.of (prodScanKernel μ k pairs)) (prodTarget μ) h j| ≤
      ρ' ^ j * variance (prodTarget μ) h := by
  have hμ0 : ∀ i s, 0 ≤ μ i s := fun i => (hP i).mu_nonneg
  have hμ1 : ∀ i, ∑ s, μ i s = 1 := fun i => (hP i).mu_sum
  have hT0 := prodTarget_nonneg hμ0
  have hT1 := prodTarget_sum hμ1
  have hst := prodScan_stationary hμ0 (fun i => (hP i).stationary) pairs
  set T := prodTarget μ
  set M := Matrix.of (prodScanKernel μ k pairs)
  set f := centered T h
  have hf : mean T f = 0 := mean_centered hT1 h
  have hit : ∀ m, wInner T ((M ^ m).mulVec f) ((M ^ m).mulVec f) ≤ (ρ' ^ 2) ^ m * wInner T f f := by
    intro m
    induction m with
    | zero => simp
    | succ m ih =>
      have hm : mean T ((M ^ m).mulVec f) = 0 := by
        rw [mean_mulVec_of_stationary (fun y => matPow_stationary (of_stationary hst) m y), hf]
      rw [pow_succ', ← Matrix.mulVec_mulVec, pow_succ]
      calc wInner T (M.mulVec ((M ^ m).mulVec f)) (M.mulVec ((M ^ m).mulVec f))
          ≤ ρ' ^ 2 * wInner T ((M ^ m).mulVec f) ((M ^ m).mulVec f) :=
            scan_contract hP hrate hρ0 hρ hρ1 pairs hm
        _ ≤ ρ' ^ 2 * ((ρ' ^ 2) ^ m * wInner T f f) := mul_le_mul_of_nonneg_left ih (sq_nonneg _)
        _ = (ρ' ^ 2) ^ m * ρ' ^ 2 * wInner T f f := by ring
  have hcs := weighted_cs (univ : Finset (Fin L → S)) (w := T) (a := f)
    (b := (M ^ j).mulVec f) fun x _ => hT0 x
  have e1 : ∑ x, T x * f x ^ 2 = wInner T f f := sum_congr rfl fun x _ => by
    simp only [sq, mul_assoc]
  have e2 : ∑ x, T x * (M ^ j).mulVec f x ^ 2 = wInner T ((M ^ j).mulVec f) ((M ^ j).mulVec f) :=
    sum_congr rfl fun x _ => by simp only [sq, mul_assoc]
  rw [e1, e2] at hcs
  have hff := wInner_self_nonneg hT0 f
  rw [autocov_eq, ← wInner_centered hT1 h]
  refine abs_le_of_sq_le_sq ?_ (mul_nonneg (pow_nonneg hρ'0 j) hff)
  calc wInner T f ((M ^ j).mulVec f) ^ 2
      ≤ wInner T f f * wInner T ((M ^ j).mulVec f) ((M ^ j).mulVec f) := hcs
    _ ≤ wInner T f f * ((ρ' ^ 2) ^ j * wInner T f f) := mul_le_mul_of_nonneg_left (hit j) hff
    _ = (ρ' ^ j * wInner T f f) ^ 2 := by ring

theorem geom_tail_le {ρ : ℝ} (h0 : 0 ≤ ρ) (h1 : ρ < 1) :
    ∀ t : ℕ, ∑ s ∈ range t, ρ ^ (t - s) ≤ ρ / (1 - ρ)
  | 0 => by simp only [range_zero, sum_empty]; exact div_nonneg h0 (by linarith)
  | t + 1 => by
      have ih := geom_tail_le h0 h1 t
      have e : ∑ s ∈ range (t + 1), ρ ^ (t + 1 - s) = ρ * (∑ s ∈ range t, ρ ^ (t - s) + 1) := by
        rw [sum_range_succ, mul_add, mul_sum, mul_one]
        congr 1
        · exact sum_congr rfl fun s hs => by
            rw [show t + 1 - s = (t - s) + 1 by have := mem_range.1 hs; omega, pow_succ]
            ring
        · rw [show t + 1 - t = 1 by omega, pow_one]
      rw [e]
      have h1' : 0 < 1 - ρ := by linarith
      calc ρ * (∑ s ∈ range t, ρ ^ (t - s) + 1) ≤ ρ * (ρ / (1 - ρ) + 1) :=
            mul_le_mul_of_nonneg_left (by linarith) h0
        _ = ρ / (1 - ρ) := by field_simp; ring

/-- `Σ_{s,u<t} ρ^|s−u| ≤ t·(1 + ρ)/(1 − ρ)` for `0 ≤ ρ < 1`. -/
theorem geom_double_sum_le {ρ : ℝ} (h0 : 0 ≤ ρ) (h1 : ρ < 1) :
    ∀ t : ℕ, ∑ s ∈ range t, ∑ u ∈ range t, ρ ^ (max s u - min s u) ≤ t * ((1 + ρ) / (1 - ρ))
  | 0 => by simp
  | t + 1 => by
      have ih := geom_double_sum_le h0 h1 t
      have ht := geom_tail_le h0 h1 t
      have e1 : ∀ s ∈ range t, ρ ^ (max s t - min s t) = ρ ^ (t - s) := fun s hs => by
        have := mem_range.1 hs
        rw [max_eq_right this.le, min_eq_left this.le]
      have e2 : ∀ u ∈ range t, ρ ^ (max t u - min t u) = ρ ^ (t - u) := fun u hu => by
        have := mem_range.1 hu
        rw [max_eq_left this.le, min_eq_right this.le]
      rw [sum_range_succ, sum_range_succ, max_self, min_self, Nat.sub_self, pow_zero]
      simp only [sum_range_succ]
      rw [sum_add_distrib, sum_congr rfl e1, sum_congr rfl e2]
      have h1' : 0 < 1 - ρ := by linarith
      have hC : (1 + ρ) / (1 - ρ) = 2 * (ρ / (1 - ρ)) + 1 := by field_simp; ring
      rw [hC] at ih ⊢
      push_cast
      nlinarith [ih, ht]

/-- **S120d.** For `ρ < 1`, the stationary mean-square error of `t ≥ 1` draws of the scan is at
most `(1 + ρ)/(1 − ρ)·Var_Π(h)/t`. -/
theorem scan_mse_le_rate (hP : ∀ i, RevChain (k i) (μ i)) {ρ : Fin L → ℝ} {ρ' : ℝ}
    (hrate : ∀ i (f : S → ℝ), mean (μ i) f = 0 →
      wInner (μ i) ((k i).mulVec f) ((k i).mulVec f) ≤ ρ i ^ 2 * wInner (μ i) f f)
    (hρ0 : ∀ i, 0 ≤ ρ i) (hρ : ∀ i, ρ i ≤ ρ') (hρ'0 : 0 ≤ ρ') (hρ1 : ρ' < 1)
    (pairs : List (Fin L × Fin L)) (h : (Fin L → S) → ℝ) {t : ℕ} (ht : 1 ≤ t) :
    ∑ x, prodTarget μ x * mseMatrix (Matrix.of (prodScanKernel μ k pairs)) (prodTarget μ) h x t ≤
      (1 + ρ') / (1 - ρ') * variance (prodTarget μ) h / t := by
  have hμ0 : ∀ i s, 0 ≤ μ i s := fun i => (hP i).mu_nonneg
  have hμ1 : ∀ i, ∑ s, μ i s = 1 := fun i => (hP i).mu_sum
  have hst := prodScan_stationary hμ0 (fun i => (hP i).stationary) pairs
  rw [stationary_mse (of_stationary hst) t]
  have hV : 0 ≤ variance (prodTarget μ) h :=
    variance_nonneg (prodTarget_nonneg hμ0) (prodTarget_sum hμ1) h
  have hS : statSum (Matrix.of (prodScanKernel μ k pairs)) (prodTarget μ) h t ≤
      t * ((1 + ρ') / (1 - ρ')) * variance (prodTarget μ) h := by
    unfold statSum
    calc ∑ s ∈ range t, ∑ u ∈ range t,
          autocov (Matrix.of (prodScanKernel μ k pairs)) (prodTarget μ) h (max s u - min s u)
        ≤ ∑ s ∈ range t, ∑ u ∈ range t, ρ' ^ (max s u - min s u) * variance (prodTarget μ) h :=
          sum_le_sum fun s _ => sum_le_sum fun u _ => (le_abs_self _).trans
            (scan_autocov_le hP hrate hρ0 hρ hρ'0 hρ1.le pairs h _)
      _ = (∑ s ∈ range t, ∑ u ∈ range t, ρ' ^ (max s u - min s u)) *
            variance (prodTarget μ) h := by
          rw [sum_mul]
          exact sum_congr rfl fun s _ => by rw [sum_mul]
      _ ≤ t * ((1 + ρ') / (1 - ρ')) * variance (prodTarget μ) h :=
          mul_le_mul_of_nonneg_right (geom_double_sum_le hρ'0 hρ1 t) hV
  have htpos : (0 : ℝ) < t := by exact_mod_cast ht
  calc statSum (Matrix.of (prodScanKernel μ k pairs)) (prodTarget μ) h t / (t : ℝ) ^ 2
      ≤ t * ((1 + ρ') / (1 - ρ')) * variance (prodTarget μ) h / (t : ℝ) ^ 2 :=
        div_le_div_of_nonneg_right hS (by positivity)
    _ = (1 + ρ') / (1 - ρ') * variance (prodTarget μ) h / t := by field_simp

end Lifts

/-! ### The witness -/

/-- **S120's witness, a rung.** The two-state kernel contracts its functions of mean zero by
`|1 − a − b|`, with equality. -/
theorem two_rate {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (f : Fin 2 → ℝ)
    (hf : mean (twoLaw a b) f = 0) :
    wInner (twoLaw a b) ((twoKernel a b).mulVec f) ((twoKernel a b).mulVec f) =
      |1 - a - b| ^ 2 * wInner (twoLaw a b) f f := by
  have hc : centered (twoLaw a b) f = f := funext fun x => by simp [centered, hf]
  have h := two_mulVec_centered (show 0 < a + b by linarith) f
  rw [hc] at h
  rw [h, wInner_mul_left, sq_abs]

/-- **S120's witness.** Two rungs, each the two-state kernel: (b)'s hypotheses hold with
`ρ = |1 − a − b|`, so every scan of the two contracts `L²(Π)`'s functions of mean zero by it. -/
theorem scan_witness {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (ha1 : a ≤ 1) (hb1 : b ≤ 1)
    (pairs : List (Fin 2 × Fin 2)) {u : (Fin 2 → Fin 2) → ℝ}
    (hu : mean (prodTarget fun _ : Fin 2 => twoLaw a b) u = 0) :
    wInner (prodTarget fun _ : Fin 2 => twoLaw a b)
        ((Matrix.of (prodScanKernel (fun _ => twoLaw a b) (fun _ => twoKernel a b) pairs)).mulVec u)
        ((Matrix.of
          (prodScanKernel (fun _ => twoLaw a b) (fun _ => twoKernel a b) pairs)).mulVec u) ≤
      |1 - a - b| ^ 2 * wInner (prodTarget fun _ : Fin 2 => twoLaw a b) u u :=
  scan_contract (k := fun _ => twoKernel a b) (fun _ => two_revChain ha hb ha1 hb1)
    (ρ := fun _ => |1 - a - b|) (fun _ f hf => (two_rate ha hb f hf).le) (fun _ => abs_nonneg _)
    (fun _ => le_rfl) (abs_le.2 ⟨by linarith, by linarith⟩) pairs hu

/-! ### S120 at the scan that runs -/

section Engine

/-- The acceptance probability sees the target only through ratios. -/
theorem acceptProb_smul {S J : Type*} {π : S → ℝ} {c : ℝ} (hc : c ≠ 0) (w : J → S → ℝ)
    (q : J → S → S → ℝ) (rev : J → J) :
    acceptProb (fun s => c * π s) w q rev = acceptProb π w q rev := by
  funext j s t
  simp only [acceptProb, mul_assoc, mul_div_mul_left _ _ hc]

/-- So does the move kernel: a positive scaling of the target leaves it unchanged. -/
theorem moveKernel_smul {S J : Type*} [Fintype S] [DecidableEq S] [Fintype J] {π : S → ℝ} {c : ℝ}
    (hc : c ≠ 0) (w : J → S → ℝ) (q : J → S → S → ℝ) (rev : J → J) :
    moveKernel (fun s => c * π s) w q rev = moveKernel π w q rev := by
  funext s t
  simp only [moveKernel, offKernel, acceptProb_smul hc]

variable {L : ℕ} {S : Type*} [Fintype S] [DecidableEq S]

omit [Fintype S] [DecidableEq S] in
theorem prodTarget_div (π : Fin L → S → ℝ) (Z : Fin L → ℝ) (x : Fin L → S) :
    prodTarget (fun i s => π i s / Z i) x = (∏ i, (Z i)⁻¹) * prodTarget π x := by
  unfold prodTarget
  rw [← prod_mul_distrib]
  exact prod_congr rfl fun i _ => by ring

/-- Scaling each rung's target leaves the exchanges unchanged, and so the scan. -/
theorem prodScan_div (π : Fin L → S → ℝ) {Z : Fin L → ℝ} (hZ : ∀ i, Z i ≠ 0)
    (k : Fin L → S → S → ℝ) (pairs : List (Fin L × Fin L)) :
    prodScanKernel (fun i s => π i s / Z i) k pairs = prodScanKernel π k pairs := by
  have hc : (∏ i, (Z i)⁻¹) ≠ 0 := prod_ne_zero_iff.2 fun i _ => inv_ne_zero (hZ i)
  have hex : ∀ i j : Fin L, exchangeKernel (fun i s => π i s / Z i) i j = exchangeKernel π i j :=
    fun i j => by
      unfold exchangeKernel
      rw [show prodTarget (fun i s => π i s / Z i) = fun x => (∏ i, (Z i)⁻¹) * prodTarget π x
        from funext (prodTarget_div π Z), moveKernel_smul hc]
  unfold prodScanKernel
  simp only [hex]

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {F : Fin L → Set (Finset C)} {π : Fin L → Finset C → ℝ} {w : Fin L → J → Finset C → ℝ}
  {q : Fin L → J → Finset C → Finset C → ℝ} {rev : Fin L → J → J} {b d : Fin L → J}

/-- Each rung of S99c's scan contracts its functions of mean zero by S118d's rate. -/
theorem rung_rate (h : ∀ i, ReachHyp (F i) (π i) (w i) (q i) (rev i) (b i) (d i))
    (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∀ i, ∅ ∈ F i)
    (hσ : ∀ i, 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅) {q₀ : Fin L → ℝ}
    (hq₀ : ∀ i, 0 < q₀ i)
    (hq : ∀ i, ∀ s ∈ F i, ∀ x ∈ s, q₀ i ≤
      flow (fun s => π i s / ∑ v, π i v) (kernelMatrix (π i) (w i) (q i) (rev i)) s (s.erase x))
    {ρ' : ℝ} (hρ' : ∀ i, 1 - q₀ i * min (q₀ i) (kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅) /
      (Fintype.card C + 1) ≤ ρ' ^ 2)
    (i : Fin L) (f : Finset C → ℝ) (hf : mean (fun s => π i s / ∑ v, π i v) f = 0) :
    wInner (fun s => π i s / ∑ v, π i v) ((kernelMatrix (π i) (w i) (q i) (rev i)).mulVec f)
        ((kernelMatrix (π i) (w i) (q i) (rev i)).mulVec f) ≤
      ρ' ^ 2 * wInner (fun s => π i s / ∑ v, π i v) f f := by
  have hP := (h i).revChain (hrev i) (h0 i)
  have hc := (h i).two_step_poincare (hrev i) (h0 i) (hq₀ i) (hq i) (hσ i)
  exact (hP.contract_one hc hf).trans
    (mul_le_mul_of_nonneg_right (hρ' i) (wInner_self_nonneg hP.mu_nonneg f))

/-- **S120c at the scan that runs.** For S99c's scan `prodScanKernel π (rungKernel π w q rev)`,
with every rung under `ReachHyp`, an involutive reverse, `∅` admitted, a stay `σᵢ` at `∅`, `q₀ᵢ` as
in S105c and `ρ ≤ 1` with `ρ² ≥ 1 − q₀ᵢ·min(q₀ᵢ, σᵢ)/(|C| + 1)` at every rung: from every admitted
start, `(Σ_y |Kⁿ(x, y) − Π(y)|)² ≤ ρ²ⁿ·(1/Π(x) − 1)`, `Π` the normalized product target. -/
theorem ReachHyp.scan_tv_sq_le (h : ∀ i, ReachHyp (F i) (π i) (w i) (q i) (rev i) (b i) (d i))
    (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∀ i, ∅ ∈ F i)
    (hσ : ∀ i, 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅) {q₀ : Fin L → ℝ}
    (hq₀ : ∀ i, 0 < q₀ i)
    (hq : ∀ i, ∀ s ∈ F i, ∀ x ∈ s, q₀ i ≤
      flow (fun s => π i s / ∑ v, π i v) (kernelMatrix (π i) (w i) (q i) (rev i)) s (s.erase x))
    {ρ' : ℝ} (hρ'0 : 0 ≤ ρ') (hρ'1 : ρ' ≤ 1)
    (hρ' : ∀ i, 1 - q₀ i * min (q₀ i) (kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅) /
      (Fintype.card C + 1) ≤ ρ' ^ 2)
    (pairs : List (Fin L × Fin L)) {x : Fin L → Finset C} (hx : ∀ i, x i ∈ F i) (n : ℕ) :
    (∑ y, |(Matrix.of (prodScanKernel π (rungKernel π w q rev) pairs) ^ n) x y -
        prodTarget (fun i s => π i s / ∑ v, π i v) y|) ^ 2 ≤
      ρ' ^ (2 * n) * (1 / prodTarget (fun i s => π i s / ∑ v, π i v) x - 1) := by
  have hZ : ∀ i, 0 < ∑ v, π i v := fun i => lt_of_lt_of_le (((h i).target_pos ∅).2 (h0 i))
    (single_le_sum (fun u _ => (h i).target_nonneg u) (mem_univ ∅))
  have hx' : 0 < prodTarget (fun i s => π i s / ∑ v, π i v) x :=
    prod_pos fun i _ => div_pos (((h i).target_pos _).2 (hx i)) (hZ i)
  rw [← prodScan_div π (Z := fun i => ∑ v, π i v) fun i => (hZ i).ne']
  exact _root_.ReversibleJump.scan_tv_sq_le
    (k := fun i => kernelMatrix (π i) (w i) (q i) (rev i))
    (fun i => (h i).revChain (hrev i) (h0 i)) (ρ := fun _ => ρ')
    (rung_rate h hrev h0 hσ hq₀ hq hρ') (fun _ => hρ'0) (fun _ => le_rfl) hρ'1 pairs hx' n

/-- **S120d at the scan that runs.** Under the same hypotheses with `ρ < 1`, the stationary
mean-square error of `t ≥ 1` draws of S99c's scan is at most `(1 + ρ)/(1 − ρ)·Var_Π(h)/t`. -/
theorem ReachHyp.scan_mse_le_rate (h : ∀ i, ReachHyp (F i) (π i) (w i) (q i) (rev i) (b i) (d i))
    (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∀ i, ∅ ∈ F i)
    (hσ : ∀ i, 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅) {q₀ : Fin L → ℝ}
    (hq₀ : ∀ i, 0 < q₀ i)
    (hq : ∀ i, ∀ s ∈ F i, ∀ x ∈ s, q₀ i ≤
      flow (fun s => π i s / ∑ v, π i v) (kernelMatrix (π i) (w i) (q i) (rev i)) s (s.erase x))
    {ρ' : ℝ} (hρ'0 : 0 ≤ ρ') (hρ'1 : ρ' < 1)
    (hρ' : ∀ i, 1 - q₀ i * min (q₀ i) (kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅) /
      (Fintype.card C + 1) ≤ ρ' ^ 2)
    (pairs : List (Fin L × Fin L)) (g : (Fin L → Finset C) → ℝ) {t : ℕ} (ht : 1 ≤ t) :
    ∑ x, prodTarget (fun i s => π i s / ∑ v, π i v) x *
        mseMatrix (Matrix.of (prodScanKernel π (rungKernel π w q rev) pairs))
          (prodTarget (fun i s => π i s / ∑ v, π i v)) g x t ≤
      (1 + ρ') / (1 - ρ') * variance (prodTarget (fun i s => π i s / ∑ v, π i v)) g / t := by
  have hZ : ∀ i, 0 < ∑ v, π i v := fun i => lt_of_lt_of_le (((h i).target_pos ∅).2 (h0 i))
    (single_le_sum (fun u _ => (h i).target_nonneg u) (mem_univ ∅))
  rw [← prodScan_div π (Z := fun i => ∑ v, π i v) fun i => (hZ i).ne']
  exact _root_.ReversibleJump.scan_mse_le_rate
    (k := fun i => kernelMatrix (π i) (w i) (q i) (rev i))
    (fun i => (h i).revChain (hrev i) (h0 i)) (ρ := fun _ => ρ')
    (rung_rate h hrev h0 hσ hq₀ hq hρ') (fun _ => hρ'0) (fun _ => le_rfl) hρ'0 hρ'1 pairs g ht

end Engine

end ReversibleJump
