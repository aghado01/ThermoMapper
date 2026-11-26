import Enthymemata.ReversibleJump.ProductScan

/-!
# The product kernel is the composed lifts (S108)

Statement S108 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`. S98d's scan
composes the rungs' lifted steps in the order of `Fin L`; S99c's scan uses the product kernel.
Lifted steps on distinct rungs compose to the kernel in which those rungs step and the rest stay,
in any order, so the two scans are one kernel.

* `partProd`: the rungs of a set step, the others stay. `idK_pi`, `partProd_empty`.
* `comp_lift_partProd`, `compList_lifts`: lifts on a list of distinct rungs compose to `partProd`
  on its set.
* `compList_lifts_perm`, `compList_lifts_finRange`: over all rungs, in any order, the product
  kernel.
* `scanKernel_eq`: S98d's `scanKernel` is S99c's `prodScanKernel`.
* `lifts_two_orders`: the witness, two rungs in both orders.
-/

open Finset

namespace ReversibleJump

section Lifts

variable {L : ℕ} {S : Type*} [Fintype S] [DecidableEq S]

/-- The rungs in `s` step by `k`, the others stay. -/
noncomputable def partProd (k : Fin L → S → S → ℝ) (s : Finset (Fin L)) (x y : Fin L → S) : ℝ :=
  ∏ j, if j ∈ s then k j (x j) (y j) else idK (x j) (y j)

omit [Fintype S] in
/-- Staying put on configurations is staying put on every rung. -/
theorem idK_pi (x y : Fin L → S) : (idK x y : ℝ) = ∏ j, (idK (x j) (y j) : ℝ) := by
  unfold idK
  by_cases h : x = y
  · subst h
    simp
  · rw [if_neg h]
    have hne : ¬ ∀ j, x j = y j := fun hc => h (funext hc)
    obtain ⟨j, hj⟩ := not_forall.1 hne
    exact (prod_eq_zero (mem_univ j) (if_neg hj)).symm

omit [Fintype S] in
theorem partProd_empty (k : Fin L → S → S → ℝ) : partProd k ∅ = idK := by
  funext x y
  rw [idK_pi]
  simp [partProd]

/-- A lift on a rung outside `s`, followed by `partProd` on `s`, is `partProd` on `insert i s`. -/
theorem comp_lift_partProd (k : Fin L → S → S → ℝ) {s : Finset (Fin L)} {i : Fin L}
    (hi : i ∉ s) : comp (liftRung i (k i)) (partProd k s) = partProd k (insert i s) := by
  funext x z
  set R := ∏ j ∈ univ.erase i, (if j ∈ s then k j (x j) (z j) else idK (x j) (z j)) with hR
  have hsplit : ∀ a, partProd k s (Function.update x i a) z = idK a (z i) * R := by
    intro a
    unfold partProd
    rw [← mul_prod_erase univ _ (mem_univ i), if_neg hi, Function.update_self]
    congr 1
    exact prod_congr rfl fun j hj => by rw [Function.update_of_ne (ne_of_mem_erase hj)]
  have hlhs : comp (liftRung i (k i)) (partProd k s) x z =
      ∑ a, k i (x i) a * (idK a (z i) * R) := by
    unfold comp liftRung
    simp only [ite_mul, zero_mul]
    rw [sum_agree' x i (fun y => k i (x i) (y i) * partProd k s y z)]
    exact sum_congr rfl fun a _ => by rw [Function.update_self, hsplit]
  rw [hlhs]
  unfold partProd
  rw [← mul_prod_erase univ _ (mem_univ i), if_pos (mem_insert_self i s)]
  have hrest : ∏ j ∈ univ.erase i, (if j ∈ insert i s then k j (x j) (z j) else idK (x j) (z j)) =
      R := prod_congr rfl fun j hj => by
    simp only [mem_insert, ne_of_mem_erase hj, false_or]
  rw [hrest]
  simp only [idK, ite_mul, one_mul, zero_mul, mul_ite, mul_zero, sum_ite_eq', mem_univ, if_true]

/-- **S108.** Lifts on a list of distinct rungs compose to `partProd` on its set. -/
theorem compList_lifts (k : Fin L → S → S → ℝ) : ∀ l : List (Fin L), l.Nodup →
    compList (l.map fun i => liftRung i (k i)) = partProd k l.toFinset
  | [], _ => by simp only [List.map_nil, compList, List.toFinset_nil, partProd_empty]
  | i :: l, hl => by
      rw [List.nodup_cons] at hl
      simp only [List.map_cons, compList, List.toFinset_cons]
      rw [compList_lifts k l hl.2, comp_lift_partProd k (by simpa using hl.1)]

/-- **S108, any order.** Lifts on every rung, each once, in any order, compose to the product
kernel. -/
theorem compList_lifts_perm (k : Fin L → S → S → ℝ) {l : List (Fin L)} (hl : l.Nodup)
    (hall : ∀ i, i ∈ l) : compList (l.map fun i => liftRung i (k i)) = prodKernel k := by
  rw [compList_lifts k l hl]
  funext x y
  unfold partProd prodKernel
  exact prod_congr rfl fun j _ => if_pos (List.mem_toFinset.2 (hall j))

/-- **S108, the order of `Fin L`.** -/
theorem compList_lifts_finRange (k : Fin L → S → S → ℝ) :
    compList ((List.finRange L).map fun i => liftRung i (k i)) = prodKernel k :=
  compList_lifts_perm k (List.nodup_finRange L) List.mem_finRange

/-- **S108.** S98d's scan is S99c's: `scanKernel π k pairs = prodScanKernel π k pairs`. -/
theorem scanKernel_eq (π : Fin L → S → ℝ) (k : Fin L → S → S → ℝ)
    (pairs : List (Fin L × Fin L)) : scanKernel π k pairs = prodScanKernel π k pairs := by
  unfold scanKernel prodScanKernel
  rw [compList_lifts_finRange]

/-- **S108's witness.** On two rungs the lifts compose to the same kernel in both orders. -/
theorem lifts_two_orders (k : Fin 2 → S → S → ℝ) :
    compList [liftRung 0 (k 0), liftRung 1 (k 1)] = prodKernel k ∧
      compList [liftRung 1 (k 1), liftRung 0 (k 0)] = prodKernel k := by
  have h01 := compList_lifts_perm k (l := [0, 1]) (by decide) (fun i => by fin_cases i <;> simp)
  have h10 := compList_lifts_perm k (l := [1, 0]) (by decide) (fun i => by fin_cases i <;> simp)
  exact ⟨h01, h10⟩

end Lifts

end ReversibleJump
