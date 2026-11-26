import Enthymemata.ReversibleJump.MovePairs
import Enthymemata.ReversibleJump.CountSchedule

/-!
# The usual acceptance, the mixed proposal and the schedule, ordered by flow (S101)

Statement S101 of `issues/lean/scan-convergence-and-landscape-statements-brief.md`. Flows off the
diagonal compare kernels with the same target; a kernel with larger flows has fewer stays.

* `Balances`, `flow_le_moveFlow`, `offKernelWith_le` (S101a; Aldous and Fill, Lemma 11.1, first
  half; Tierney (1998) § 3): every acceptance at most one that balances every move pair of S62's
  model has flow at most `moveFlow`, so `offKernel` dominates every such kernel off the diagonal.
  `usual_balances`: the usual acceptance is in the class. `barker_balances`, `barker_le_one`:
  so is Barker's, and `barker_flow_half` is the strict case.
* `sum_mul_min_le` (S101b; Tierney § 4): `Σ βᵢ·min(aᵢ, bᵢ) ≤ min(Σ βᵢaᵢ, Σ βᵢbᵢ)` for
  `βᵢ ≥ 0`. `mixture_flow_eq`, `mixed_flow_eq`, `mixture_flow_le_mixed`: so the kernel built on
  the proposal `Σ βᵢQᵢ` has flow at least that of the mixture `Σ βᵢPᵢ`. `sum_mul_min_strict` and
  `mixed_flow_strict`: strict cases.
* `dmgk_flow`, `const_flow`, `dmgk_flow_le_const`, `dmgk_flow_eq_const`, `dmgk_flow_strict`
  (S101c; `DmgkSchedule`'s docstring): under S61's schedule the birth–death flow is
  `c·min(p_k, p_{k+1})·min(A_f, A_r)`; under the constant schedule it is
  `c·min(p_k·A_f, p_{k+1}·A_r)`; the first is at most the second, equal when `A_f = A_r`.
-/

open Finset

namespace ReversibleJump

/-! ### S101a -/

section Usual

variable {S J : Type*} {π : S → ℝ} {w : J → S → ℝ} {q : J → S → S → ℝ} {rev : J → J}

/-- An acceptance `a` balances every move pair of S62's model. -/
def Balances (π : S → ℝ) (w : J → S → ℝ) (q : J → S → S → ℝ) (rev : J → J)
    (a : J → S → S → ℝ) : Prop :=
  ∀ j s t, π s * (w j s * q j s t * a j s t) = π t * (w (rev j) t * q (rev j) t s * a (rev j) t s)

/-- **S101a, one pair.** An acceptance at most one that balances every move pair has flow at most
`moveFlow`. -/
theorem flow_le_moveFlow (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s)
    (hq : ∀ j s t, 0 ≤ q j s t) {a : J → S → S → ℝ} (ha : ∀ j s t, a j s t ≤ 1)
    (hbal : Balances π w q rev a) (j : J) (s t : S) :
    π s * (w j s * q j s t * a j s t) ≤ moveFlow π w q rev j s t := by
  rw [moveFlow_eq_min hπ hw hq]
  have hF : 0 ≤ π s * (w j s * q j s t) := mul_nonneg (hπ s) (mul_nonneg (hw j s) (hq j s t))
  have hR : 0 ≤ π t * (w (rev j) t * q (rev j) t s) :=
    mul_nonneg (hπ t) (mul_nonneg (hw _ t) (hq _ t s))
  refine le_min ?_ ?_
  · calc π s * (w j s * q j s t * a j s t) = π s * (w j s * q j s t) * a j s t := by ring
      _ ≤ π s * (w j s * q j s t) * 1 := mul_le_mul_of_nonneg_left (ha j s t) hF
      _ = _ := mul_one _
  · rw [hbal j s t]
    calc π t * (w (rev j) t * q (rev j) t s * a (rev j) t s)
        = π t * (w (rev j) t * q (rev j) t s) * a (rev j) t s := by ring
      _ ≤ π t * (w (rev j) t * q (rev j) t s) * 1 := mul_le_mul_of_nonneg_left (ha _ t s) hR
      _ = _ := mul_one _

/-- The usual acceptance balances every move pair. -/
theorem usual_balances (hrev : Function.Involutive rev) (hπ : ∀ s, 0 ≤ π s)
    (hw : ∀ j s, 0 ≤ w j s) (hq : ∀ j s t, 0 ≤ q j s t) :
    Balances π w q rev (acceptProb π w q rev) :=
  fun j s t => moveFlow_pair hrev hπ hw hq j s t

variable [Fintype J]

/-- The chain's transition from `s` to `t ≠ s` with acceptance `a`. -/
noncomputable def offKernelWith (w : J → S → ℝ) (q : J → S → S → ℝ) (a : J → S → S → ℝ)
    (s t : S) : ℝ :=
  ∑ j, w j s * q j s t * a j s t

/-- **S101a.** `offKernel`'s flow dominates the flow of every kernel whose acceptance is at most
one and balances every move pair. -/
theorem flow_le_offKernel (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s)
    (hq : ∀ j s t, 0 ≤ q j s t) {a : J → S → S → ℝ} (ha : ∀ j s t, a j s t ≤ 1)
    (hbal : Balances π w q rev a) (s t : S) :
    π s * offKernelWith w q a s t ≤ π s * offKernel π w q rev s t := by
  unfold offKernelWith offKernel
  rw [mul_sum, mul_sum]
  exact sum_le_sum fun j _ => flow_le_moveFlow hπ hw hq ha hbal j s t

/-- **S101a, the entries.** At a state of positive target, off the diagonal. -/
theorem offKernelWith_le (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s)
    (hq : ∀ j s t, 0 ≤ q j s t) {a : J → S → S → ℝ} (ha : ∀ j s t, a j s t ≤ 1)
    (hbal : Balances π w q rev a) {s : S} (hs : 0 < π s) (t : S) :
    offKernelWith w q a s t ≤ offKernel π w q rev s t :=
  le_of_mul_le_mul_left (flow_le_offKernel hπ hw hq ha hbal s t) hs

end Usual

section Barker

variable {S J : Type*} {π : S → ℝ} {w : J → S → ℝ} {q : J → S → S → ℝ} {rev : J → J}

/-- Barker's acceptance: the reverse mass over the sum of both masses. -/
noncomputable def barkerAccept (π : S → ℝ) (w : J → S → ℝ) (q : J → S → S → ℝ) (rev : J → J)
    (j : J) (s t : S) : ℝ :=
  π t * (w (rev j) t * q (rev j) t s) /
    (π s * (w j s * q j s t) + π t * (w (rev j) t * q (rev j) t s))

theorem barker_balances (hrev : Function.Involutive rev) :
    Balances π w q rev (barkerAccept π w q rev) := by
  intro j s t
  unfold barkerAccept
  rw [hrev j]
  have e : π t * (w (rev j) t * q (rev j) t s) + π s * (w j s * q j s t) =
      π s * (w j s * q j s t) + π t * (w (rev j) t * q (rev j) t s) := add_comm _ _
  rw [e]
  ring

theorem barker_le_one (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s)
    (hq : ∀ j s t, 0 ≤ q j s t) (j : J) (s t : S) : barkerAccept π w q rev j s t ≤ 1 := by
  unfold barkerAccept
  have hF : 0 ≤ π s * (w j s * q j s t) := mul_nonneg (hπ s) (mul_nonneg (hw j s) (hq j s t))
  have hR : 0 ≤ π t * (w (rev j) t * q (rev j) t s) :=
    mul_nonneg (hπ t) (mul_nonneg (hw _ t) (hq _ t s))
  exact div_le_one_of_le₀ (le_add_of_nonneg_left hF) (add_nonneg hF hR)

end Barker

/-- The target `1` on two states. -/
def unitTarget : Bool → ℝ := fun _ => 1

/-- **S101a's witness.** On two states with target, selection and proposal all `1`, Barker's
acceptance carries flow `½` from one state to the other, against `1` for the usual one. -/
theorem barker_flow_half :
    unitTarget false * ((fun (_ : Unit) (_ : Bool) => (1 : ℝ)) () false *
        (fun (_ : Unit) (_ _ : Bool) => (1 : ℝ)) () false true *
        barkerAccept unitTarget (fun _ _ => 1) (fun _ _ _ => 1) id () false true) = 1 / 2 ∧
      moveFlow unitTarget (fun (_ : Unit) _ => (1 : ℝ)) (fun _ _ _ => 1) id () false true = 1 := by
  constructor
  · simp only [barkerAccept, unitTarget]; norm_num
  · rw [moveFlow_eq_min (π := unitTarget) (fun _ => zero_le_one) (fun _ _ => zero_le_one)
      (fun _ _ _ => zero_le_one)]
    simp only [unitTarget]; norm_num

/-! ### S101b -/

/-- **S101b** (Tierney § 4). For nonnegative weights, `Σ βᵢ·min(aᵢ, bᵢ) ≤ min(Σ βᵢaᵢ, Σ βᵢbᵢ)`. -/
theorem sum_mul_min_le {ι : Type*} (s : Finset ι) {β a b : ι → ℝ} (hβ : ∀ i ∈ s, 0 ≤ β i) :
    ∑ i ∈ s, β i * min (a i) (b i) ≤ min (∑ i ∈ s, β i * a i) (∑ i ∈ s, β i * b i) :=
  le_min (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (min_le_left _ _) (hβ i hi))
    (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (min_le_right _ _) (hβ i hi))

/-- **S101b's witness.** Two halves, one with all its mass forward and one with all its mass in
reverse: `0 < ½`. -/
theorem sum_mul_min_strict :
    ∑ i : Bool, (1 / 2 : ℝ) * min (if i then 0 else 1) (if i then 1 else 0) = 0 ∧
      min (∑ i : Bool, (1 / 2 : ℝ) * (if i then 0 else 1))
        (∑ i : Bool, (1 / 2 : ℝ) * (if i then 1 else 0)) = 1 / 2 := by
  constructor <;> norm_num [Fintype.sum_bool]

section Mixed

variable {S ι : Type*} [Fintype ι] {π : S → ℝ} {β : ι → ℝ} {Q : ι → S → S → ℝ}

/-- The mixture `Σ βᵢPᵢ` of the Metropolis–Hastings kernels `Pᵢ` on the proposals `Qᵢ` has flow
`Σ βᵢ·min(π(s)Qᵢ(s, t), π(t)Qᵢ(t, s))`. -/
theorem mixture_flow_eq (hπ : ∀ s, 0 ≤ π s) (hβ : ∀ i, 0 ≤ β i) (hQ : ∀ i s t, 0 ≤ Q i s t)
    (s t : S) :
    π s * offKernel π (fun i _ => β i) Q id s t =
      ∑ i, β i * min (π s * Q i s t) (π t * Q i t s) := by
  calc π s * offKernel π (fun i _ => β i) Q id s t =
        ∑ i, moveFlow π (fun i _ => β i) Q id i s t := by
        rw [offKernel, mul_sum]; rfl
    _ = ∑ i, β i * min (π s * Q i s t) (π t * Q i t s) := sum_congr rfl fun i _ => by
        rw [moveFlow_eq_min hπ (fun i _ => hβ i) hQ, mul_min_of_nonneg _ _ (hβ i)]
        simp only [id_eq]
        congr 1 <;> ring

/-- The one kernel on the mixed proposal `Σ βᵢQᵢ` has flow
`min(π(s)·Σ βᵢQᵢ(s, t), π(t)·Σ βᵢQᵢ(t, s))`. -/
theorem mixed_flow_eq (hπ : ∀ s, 0 ≤ π s) (hβ : ∀ i, 0 ≤ β i) (hQ : ∀ i s t, 0 ≤ Q i s t)
    (s t : S) :
    π s * offKernel π (fun (_ : Unit) _ => (1 : ℝ)) (fun _ s t => ∑ i, β i * Q i s t) id s t =
      min (π s * ∑ i, β i * Q i s t) (π t * ∑ i, β i * Q i t s) := by
  have hq : ∀ (_ : Unit) s t, 0 ≤ ∑ i, β i * Q i s t := fun _ s t =>
    sum_nonneg fun i _ => mul_nonneg (hβ i) (hQ i s t)
  calc π s * offKernel π (fun (_ : Unit) _ => (1 : ℝ)) (fun _ s t => ∑ i, β i * Q i s t) id s t
      = moveFlow π (fun (_ : Unit) _ => (1 : ℝ)) (fun _ s t => ∑ i, β i * Q i s t) id () s t := by
        rw [offKernel, Fintype.sum_unique]; rfl
    _ = _ := by
        rw [moveFlow_eq_min hπ (fun _ _ => zero_le_one) hq]
        simp only [one_mul]

/-- **S101b.** The kernel on the mixed proposal has flow at least that of the mixture of kernels. -/
theorem mixture_flow_le_mixed (hπ : ∀ s, 0 ≤ π s) (hβ : ∀ i, 0 ≤ β i)
    (hQ : ∀ i s t, 0 ≤ Q i s t) (s t : S) :
    π s * offKernel π (fun i _ => β i) Q id s t ≤
      π s * offKernel π (fun (_ : Unit) _ => (1 : ℝ)) (fun _ s t => ∑ i, β i * Q i s t) id s t := by
  rw [mixture_flow_eq hπ hβ hQ, mixed_flow_eq hπ hβ hQ, mul_sum, mul_sum]
  refine (sum_mul_min_le (a := fun i => π s * Q i s t) (b := fun i => π t * Q i t s) univ
    fun i _ => hβ i).trans (le_of_eq ?_)
  congr 1 <;> exact sum_congr rfl fun i _ => by ring

end Mixed

/-- Two one-way proposals on two states: proposal `i` moves only from state `i`. -/
def oneWayQ (i s t : Bool) : ℝ := if s ≠ t ∧ i = s then 1 else 0

/-- **S101b's witness, on kernels.** Each one-way proposal alone is always rejected, so the mixture
has flow `0`; on the mixed proposal the flow is `½`. -/
theorem mixed_flow_strict :
    unitTarget false * offKernel unitTarget (fun _ _ => (1 / 2 : ℝ)) oneWayQ id false true = 0 ∧
      unitTarget false * offKernel unitTarget (fun (_ : Unit) _ => (1 : ℝ))
        (fun _ s t => ∑ i, (1 / 2 : ℝ) * oneWayQ i s t) id false true = 1 / 2 := by
  have hπ : ∀ s, 0 ≤ unitTarget s := fun _ => zero_le_one
  have hβ : ∀ _ : Bool, (0 : ℝ) ≤ 1 / 2 := fun _ => by norm_num
  have hQ : ∀ i s t, 0 ≤ oneWayQ i s t := fun i s t => by
    unfold oneWayQ; split_ifs <;> norm_num
  constructor
  · rw [mixture_flow_eq hπ hβ hQ]
    norm_num [Fintype.sum_bool, oneWayQ, unitTarget]
  · rw [mixed_flow_eq hπ hβ hQ]
    norm_num [Fintype.sum_bool, oneWayQ, unitTarget]

/-! ### S101c -/

section Schedule

variable {c : ℝ} {p : ℕ → ℝ} {k : ℕ}

/-- **S101c, the schedule's flow.** With S61's birth probability at `k` knots and death probability
at `k + 1`, forward mass `p_k·b_k·A_f` and reverse mass `p_{k+1}·d_{k+1}·A_r`, the flow is
`c·min(p_k, p_{k+1})·min(A_f, A_r)`. -/
theorem dmgk_flow (hc : 0 ≤ c) (hk : 0 < p k) (hk1 : 0 < p (k + 1)) (Af Ar : ℝ) :
    min (p k * birthProb c p k * Af) (p (k + 1) * deathProb c p k * Ar) =
      c * min (p k) (p (k + 1)) * min Af Ar := by
  have hb : p k * birthProb c p k = c * min (p k) (p (k + 1)) := by
    rw [birthProb, mul_comm (p k), mul_assoc, min_mul_of_nonneg _ _ hk.le, one_mul,
      div_mul_cancel₀ _ hk.ne']
  have hd : p (k + 1) * deathProb c p k = c * min (p k) (p (k + 1)) := by
    rw [deathProb, mul_comm (p (k + 1)), mul_assoc, min_mul_of_nonneg _ _ hk1.le, one_mul,
      div_mul_cancel₀ _ hk1.ne', min_comm]
  rw [hb, hd, ← mul_min_of_nonneg _ _ (mul_nonneg hc (le_min hk.le hk1.le))]

/-- **S101c, the constant schedule.** With `b = d = c` the flow is `c·min(p_k·A_f, p_{k+1}·A_r)`. -/
theorem const_flow (hc : 0 ≤ c) (Af Ar : ℝ) :
    min (p k * c * Af) (p (k + 1) * c * Ar) = c * min (p k * Af) (p (k + 1) * Ar) := by
  rw [mul_min_of_nonneg _ _ hc]
  congr 1 <;> ring

/-- **S101c.** The schedule's flow is at most the constant schedule's. -/
theorem dmgk_flow_le_const (hc : 0 ≤ c) (hk : 0 ≤ p k) (hk1 : 0 ≤ p (k + 1)) {Af Ar : ℝ}
    (hAf : 0 ≤ Af) (hAr : 0 ≤ Ar) :
    c * min (p k) (p (k + 1)) * min Af Ar ≤ c * min (p k * Af) (p (k + 1) * Ar) := by
  rw [mul_assoc]
  refine mul_le_mul_of_nonneg_left (le_min ?_ ?_) hc
  · exact mul_le_mul (min_le_left _ _) (min_le_left _ _) (le_min hAf hAr) hk
  · exact mul_le_mul (min_le_right _ _) (min_le_right _ _) (le_min hAf hAr) hk1

/-- **S101c, equality.** When `A_f = A_r` the two flows agree. -/
theorem dmgk_flow_eq_const {A : ℝ} (hA : 0 ≤ A) :
    c * min (p k) (p (k + 1)) * min A A = c * min (p k * A) (p (k + 1) * A) := by
  rw [min_self, ← min_mul_of_nonneg _ _ hA, mul_assoc]

end Schedule

/-- The count law `p(k) = k + 1`. -/
def linLaw (k : ℕ) : ℝ := k + 1

/-- **S101c's witness.** With `c = 1`, `p_0 = 1`, `p_1 = 2`, `A_f = 2` and `A_r = 1`, the
schedule's flow is `1` and the constant schedule's is `2`. -/
theorem dmgk_flow_strict :
    min (linLaw 0 * birthProb 1 linLaw 0 * 2) (linLaw 1 * deathProb 1 linLaw 0 * 1) = 1 ∧
      min (linLaw 0 * 1 * 2) (linLaw 1 * 1 * 1) = 2 := by
  constructor <;> norm_num [birthProb, deathProb, linLaw, min_def]

end ReversibleJump
