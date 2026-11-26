import Enthymemata.ReversibleJump.FlowOrder
import Enthymemata.ReversibleJump.MeanSquare

/-!
# The flows are a Dirichlet form (S103)

Statement S103 of `issues/lean/dirichlet-form-and-poincare-statements-brief.md`, after Levin and
Peres, Lemma 13.6, Remarks 13.8 and 13.9, and Lemma 13.18. The flow `μ(x)·K(x, y)` of a kernel is
the weight of its Dirichlet form, so an order of flows is an order of forms, and a Poincaré
constant passes from the smaller flow to the larger. Everything is stated on a Poincaré constant,
`c·Var_μ(f) ≤ ℰ_Q(f)`, with no eigenvalue.

* `dirichletForm`, `dirichletPair`, `wInner`, `variance`, `Poincare`, `flow`.
* `dirichletPair_eq`, `pair_kernel`, `form_kernel`, `pair_comm`, `kernel_selfAdjoint` (S103a).
* `variance_eq_form`, `form_add_const`, `form_nonneg`, `variance_nonneg` (S103b).
* `form_mono`, `Poincare.mono` (S103c).
* `poincare_offKernel`, `poincare_mixed` (S103d): the variance side of S101a and S101b.
* `form_level_mono`, `level_poincare_mono`, `level_witness` (S103e): an order of flows across the
  levels orders the forms on the functions of the level, and no further.
-/

open Finset

namespace ReversibleJump

section Form

variable {X : Type*} [Fintype X]

/-- **The Dirichlet form** of a flow `Q`: `ℰ_Q(f) = ½·Σ_{x,y} (f(x) − f(y))²·Q(x, y)`. -/
noncomputable def dirichletForm (Q : X → X → ℝ) (f : X → ℝ) : ℝ :=
  (1 / 2) * ∑ x, ∑ y, (f x - f y) ^ 2 * Q x y

/-- The two-function form `½·Σ_{x,y} (u(x) − u(y))·(v(x) − v(y))·Q(x, y)`. -/
noncomputable def dirichletPair (Q : X → X → ℝ) (u v : X → ℝ) : ℝ :=
  (1 / 2) * ∑ x, ∑ y, (u x - u y) * (v x - v y) * Q x y

/-- `⟨u, v⟩ = Σ_x μ(x)·u(x)·v(x)`. -/
def wInner (μ u v : X → ℝ) : ℝ := ∑ x, μ x * u x * v x

/-- `Var_μ(f) = ‖f‖² − μ(f)²`. -/
def variance (μ f : X → ℝ) : ℝ := wInner μ f f - mean μ f ^ 2

/-- **A Poincaré constant** of `(Q, μ)`: a `c ≥ 0` with `c·Var_μ(f) ≤ ℰ_Q(f)` for every `f`. -/
def Poincare (Q : X → X → ℝ) (μ : X → ℝ) (c : ℝ) : Prop :=
  0 ≤ c ∧ ∀ f, c * variance μ f ≤ dirichletForm Q f

/-- The flow `μ(x)·K(x, y)` of a kernel `K` with weights `μ`. -/
def flow (μ : X → ℝ) (K : X → X → ℝ) (x y : X) : ℝ := μ x * K x y

variable {Q Q' : X → X → ℝ} {μ : X → ℝ} {K : X → X → ℝ} {c : ℝ}

theorem form_eq_pair (Q : X → X → ℝ) (f : X → ℝ) : dirichletForm Q f = dirichletPair Q f f := by
  unfold dirichletForm dirichletPair
  congr 1
  exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring

theorem pair_comm (Q : X → X → ℝ) (u v : X → ℝ) : dirichletPair Q u v = dirichletPair Q v u := by
  unfold dirichletPair
  congr 1
  exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring

theorem wInner_comm (μ u v : X → ℝ) : wInner μ u v = wInner μ v u :=
  sum_congr rfl fun x _ => by ring

/-- The two-function form of a symmetric flow:
`Σ_x (Σ_y Q(x, y))·u(x)·v(x) − Σ_{x,y} Q(x, y)·u(y)·v(x)`. -/
theorem dirichletPair_eq (hQ : ∀ x y, Q x y = Q y x) (u v : X → ℝ) :
    dirichletPair Q u v = ∑ x, (∑ y, Q x y) * u x * v x - ∑ x, ∑ y, Q x y * u y * v x := by
  have h1 : ∑ x, ∑ y, Q x y * u y * v y = ∑ x, (∑ y, Q x y) * u x * v x := by
    rw [sum_comm]
    refine sum_congr rfl fun x _ => ?_
    rw [sum_mul, sum_mul]
    exact sum_congr rfl fun y _ => by rw [hQ]
  have h2 : ∑ x, ∑ y, Q x y * u x * v y = ∑ x, ∑ y, Q x y * u y * v x := by
    rw [sum_comm]
    exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by rw [hQ]
  have h3 : ∑ x, ∑ y, Q x y * u x * v x = ∑ x, (∑ y, Q x y) * u x * v x :=
    sum_congr rfl fun x _ => by rw [sum_mul, sum_mul]
  have hpt : ∀ x y, (u x - u y) * (v x - v y) * Q x y =
      Q x y * u x * v x + Q x y * u y * v y - Q x y * u x * v y - Q x y * u y * v x :=
    fun x y => by ring
  unfold dirichletPair
  simp only [hpt, sum_add_distrib, sum_sub_distrib]
  rw [h1, h2, h3]
  ring

omit [Fintype X] in
theorem flow_symm (hr : Reversible μ K) (x y : X) : flow μ K x y = flow μ K y x := hr x y

theorem flow_row (hK : Stochastic K) (x : X) : ∑ y, flow μ K x y = μ x := by
  simp only [flow, ← mul_sum, hK x, mul_one]

/-- **S103a, two functions** (Levin and Peres, Lemma 13.6). For `K` stochastic and reversible for
`μ`, the two-function form of its flow is `⟨(I − K)u, v⟩`. -/
theorem pair_kernel (hK : Stochastic K) (hr : Reversible μ K) (u v : X → ℝ) :
    dirichletPair (flow μ K) u v = wInner μ (fun x => u x - ∑ y, K x y * u y) v := by
  rw [dirichletPair_eq (flow_symm hr)]
  simp only [flow_row hK, wInner]
  rw [← sum_sub_distrib]
  refine sum_congr rfl fun x _ => ?_
  have : ∑ y, flow μ K x y * u y * v x = μ x * (∑ y, K x y * u y) * v x := by
    rw [mul_sum, sum_mul]
    exact sum_congr rfl fun y _ => by simp only [flow]; ring
  rw [this]
  ring

/-- **S103a** (Levin and Peres, Lemma 13.6).
`ℰ(f) = Σ_x μ(x)·f(x)² − Σ_{x,y} μ(x)·K(x, y)·f(x)·f(y)`, which is `⟨(I − K)f, f⟩`. -/
theorem form_kernel (hK : Stochastic K) (hr : Reversible μ K) (f : X → ℝ) :
    dirichletForm (flow μ K) f = ∑ x, μ x * f x ^ 2 - ∑ x, ∑ y, μ x * K x y * f x * f y := by
  rw [form_eq_pair, dirichletPair_eq (flow_symm hr)]
  simp only [flow_row hK]
  simp only [flow]
  congr 1
  · exact sum_congr rfl fun x _ => by ring
  · exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring

/-- **S103a, symmetry.** `⟨(I − K)u, v⟩ = ⟨u, (I − K)v⟩`. -/
theorem kernel_selfAdjoint (hK : Stochastic K) (hr : Reversible μ K) (u v : X → ℝ) :
    wInner μ (fun x => u x - ∑ y, K x y * u y) v =
      wInner μ u (fun x => v x - ∑ y, K x y * v y) := by
  rw [← pair_kernel hK hr, pair_comm, pair_kernel hK hr, wInner_comm]

/-- **S103b** (Levin and Peres, Remark 13.9, (13.5)). For a probability vector `μ`,
`Var_μ(f) = ½·Σ_{x,y} (f(x) − f(y))²·μ(x)·μ(y)`: the form of the kernel that draws afresh from
`μ`. -/
theorem variance_eq_form (hμ : ∑ x, μ x = 1) (f : X → ℝ) :
    variance μ f = dirichletForm (flow μ fun _ y => μ y) f := by
  rw [form_eq_pair, dirichletPair_eq fun x y => by simp only [flow]; ring]
  simp only [flow, ← mul_sum, hμ, mul_one, variance, wInner, mean]
  congr 1
  rw [sq, sum_mul_sum]
  exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring

/-- **S103b, constants.** `ℰ_Q(f + a) = ℰ_Q(f)`. -/
theorem form_add_const (Q : X → X → ℝ) (f : X → ℝ) (a : ℝ) :
    dirichletForm Q (fun x => f x + a) = dirichletForm Q f := by
  unfold dirichletForm
  congr 1
  exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring

/-- **S103b, sign.** `0 ≤ ℰ_Q(f)` for a flow nonnegative off the diagonal. -/
theorem form_nonneg (hQ : ∀ x y, x ≠ y → 0 ≤ Q x y) (f : X → ℝ) : 0 ≤ dirichletForm Q f := by
  refine mul_nonneg (by norm_num) (sum_nonneg fun x _ => sum_nonneg fun y _ => ?_)
  by_cases hxy : x = y
  · subst hxy; simp
  · exact mul_nonneg (sq_nonneg _) (hQ x y hxy)

theorem variance_nonneg (hμ0 : ∀ x, 0 ≤ μ x) (hμ : ∑ x, μ x = 1) (f : X → ℝ) :
    0 ≤ variance μ f := by
  rw [variance_eq_form hμ]
  exact form_nonneg (fun x y _ => mul_nonneg (hμ0 x) (hμ0 y)) f

/-- **S103c** (Levin and Peres, Lemma 13.18). Flows ordered off the diagonal order the forms. -/
theorem form_mono (h : ∀ x y, x ≠ y → Q x y ≤ Q' x y) (f : X → ℝ) :
    dirichletForm Q f ≤ dirichletForm Q' f := by
  unfold dirichletForm
  refine mul_le_mul_of_nonneg_left (sum_le_sum fun x _ => sum_le_sum fun y _ => ?_) (by norm_num)
  by_cases hxy : x = y
  · subst hxy; simp
  · exact mul_le_mul_of_nonneg_left (h x y hxy) (sq_nonneg _)

/-- **S103c.** A Poincaré constant of the smaller flow is one of the larger. -/
theorem Poincare.mono (hc : Poincare Q μ c) (h : ∀ x y, x ≠ y → Q x y ≤ Q' x y) :
    Poincare Q' μ c :=
  ⟨hc.1, fun f => (hc.2 f).trans (form_mono h f)⟩

/-- **S103e.** Flows ordered across the levels of `ℓ` order the forms on the functions of the
level. -/
theorem form_level_mono {ι : Type*} (ℓ : X → ι) (h : ∀ x y, ℓ x ≠ ℓ y → Q x y ≤ Q' x y)
    (φ : ι → ℝ) : dirichletForm Q (φ ∘ ℓ) ≤ dirichletForm Q' (φ ∘ ℓ) := by
  unfold dirichletForm
  refine mul_le_mul_of_nonneg_left (sum_le_sum fun x _ => sum_le_sum fun y _ => ?_) (by norm_num)
  by_cases hxy : ℓ x = ℓ y
  · simp [Function.comp, hxy]
  · exact mul_le_mul_of_nonneg_left (h x y hxy) (sq_nonneg _)

/-- **S103e.** A constant that serves `(Q, μ)` on the functions of the level serves `(Q′, μ)` on
them. -/
theorem level_poincare_mono {ι : Type*} (ℓ : X → ι) (h : ∀ x y, ℓ x ≠ ℓ y → Q x y ≤ Q' x y)
    (hc : ∀ φ : ι → ℝ, c * variance μ (φ ∘ ℓ) ≤ dirichletForm Q (φ ∘ ℓ)) (φ : ι → ℝ) :
    c * variance μ (φ ∘ ℓ) ≤ dirichletForm Q' (φ ∘ ℓ) :=
  (hc φ).trans (form_level_mono ℓ h φ)

end Form

/-! ### S103d: the variance side of S101a and S101b -/

section AtS101

variable {S J : Type*} [Fintype S] [Fintype J] {π : S → ℝ} {w : J → S → ℝ}
  {q : J → S → S → ℝ} {rev : J → J} {κ c : ℝ} {ν : S → ℝ}

/-- **S103d at S101a.** With weights `κ·π`, `κ ≥ 0` (the target normalized when `κ = 1/Σπ`), a
Poincaré constant for the flow of the kernel with any balancing acceptance at most one is one for
`offKernel`'s flow. The diagonal does not enter a form, so the off-diagonal kernel stands for the
kernel with its stays. -/
theorem poincare_offKernel (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s)
    (hq : ∀ j s t, 0 ≤ q j s t) {a : J → S → S → ℝ} (ha : ∀ j s t, a j s t ≤ 1)
    (hbal : Balances π w q rev a) (hκ : 0 ≤ κ)
    (hc : Poincare (flow (fun s => κ * π s) (offKernelWith w q a)) ν c) :
    Poincare (flow (fun s => κ * π s) (offKernel π w q rev)) ν c :=
  hc.mono fun s t _ => by
    simp only [flow, mul_assoc]
    exact mul_le_mul_of_nonneg_left (flow_le_offKernel hπ hw hq ha hbal s t) hκ

/-- **S103d at S101b.** A Poincaré constant for the mixture `Σ βᵢPᵢ` of the kernels on the
proposals `Rᵢ` is one for the kernel on the mixed proposal `Σ βᵢRᵢ`. -/
theorem poincare_mixed {ι : Type*} [Fintype ι] {β : ι → ℝ} {R : ι → S → S → ℝ}
    (hπ : ∀ s, 0 ≤ π s) (hβ : ∀ i, 0 ≤ β i) (hR : ∀ i s t, 0 ≤ R i s t) (hκ : 0 ≤ κ)
    (hc : Poincare (flow (fun s => κ * π s) (offKernel π (fun i _ => β i) R id)) ν c) :
    Poincare (flow (fun s => κ * π s)
      (offKernel π (fun (_ : Unit) _ => (1 : ℝ)) (fun _ s t => ∑ i, β i * R i s t) id)) ν c :=
  hc.mono fun s t _ => by
    simp only [flow, mul_assoc]
    exact mul_le_mul_of_nonneg_left (mixture_flow_le_mixed hπ hβ hR s t) hκ

end AtS101

/-! ### S103e's witness -/

/-- Levels on three states: `0` and `1` share a level, `2` has its own. -/
def levelOf : Fin 3 → ℕ := ![0, 0, 1]

/-- The uniform target on three states. -/
noncomputable def unif3 : Fin 3 → ℝ := fun _ => 1 / 3

/-- A kernel that moves within the level more than across it. -/
noncomputable def withinK : Fin 3 → Fin 3 → ℝ :=
  ![![1 / 4, 1 / 2, 1 / 4], ![1 / 2, 1 / 2, 0], ![1 / 4, 0, 3 / 4]]

/-- A kernel that moves only across the level. -/
noncomputable def acrossK : Fin 3 → Fin 3 → ℝ :=
  ![![1 / 2, 0, 1 / 2], ![0, 1, 0], ![1 / 2, 0, 1 / 2]]

/-- **S103e's witness.** Two stochastic kernels with nonnegative entries, both reversible for the
uniform target, whose flows are ordered across the levels, and the indicator of state `1`, a
function that is not one of the level, whose form under the smaller flow exceeds its form under
the larger: `1/6 > 0`. So the order of S103e stops at the functions of the level. -/
theorem level_witness :
    Stochastic withinK ∧ Reversible unif3 withinK ∧ (∀ x y, 0 ≤ withinK x y) ∧
      Stochastic acrossK ∧ Reversible unif3 acrossK ∧ (∀ x y, 0 ≤ acrossK x y) ∧
      (∀ x y, levelOf x ≠ levelOf y → flow unif3 withinK x y ≤ flow unif3 acrossK x y) ∧
      dirichletForm (flow unif3 withinK) (fun x => if x = 1 then 1 else 0) = 1 / 6 ∧
      dirichletForm (flow unif3 acrossK) (fun x => if x = 1 then 1 else 0) = 0 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro x; fin_cases x <;> simp [withinK, Fin.sum_univ_three] <;> norm_num
  · intro x y; fin_cases x <;> fin_cases y <;> simp [withinK, unif3]
  · intro x y; fin_cases x <;> fin_cases y <;> norm_num [withinK]
  · intro x; fin_cases x <;> simp [acrossK, Fin.sum_univ_three] <;> norm_num
  · intro x y; fin_cases x <;> fin_cases y <;> simp [acrossK, unif3]
  · intro x y; fin_cases x <;> fin_cases y <;> simp [acrossK]
  · intro x y hxy
    fin_cases x <;> fin_cases y <;> simp [levelOf, flow, withinK, acrossK, unif3] at hxy ⊢ <;>
      norm_num
  · simp [dirichletForm, flow, withinK, unif3, Fin.sum_univ_three]
    norm_num
  · simp [dirichletForm, flow, acrossK, unif3, Fin.sum_univ_three]

end ReversibleJump
