import Enthymemata.ReversibleJump.Irreducible

/-!
# Convergence on a finite candidate set (S99)

Statement S99 of `issues/lean/scan-convergence-and-landscape-statements-brief.md`.

* `convergence` (S99a, Levin and Peres, Theorem 4.9, by its proof): for a stochastic matrix `P`
  with a stationary probability vector `μ`, a set `A` that `P` does not leave, and a minorization
  `P^r(x, y) ≥ δ·μ(y)` on `A`, `Σ_y |Pⁿ(x, y) − μ(y)| ≤ 2·(1 − δ)^⌊n/r⌋` for every `x ∈ A`. No
  reversibility is assumed.
* `convergence_doeblin` (S99a for any minorizing measure, Doeblin's condition): the same bound
  for `P^r(x, y) ≥ δ·ν(y)` with any `ν` summing to one, given `μ` zero off `A`. `doeblin_witness`,
  `doeblin_converges`: a two-state chain that no `δ > 0` minorizes by its stationary vector at
  `r = 1`, and the bound with `ν = (1, 0)`. `convergence_minorize`: Meyn and Tweedie's form,
  `P^r(x, y) ≥ ν(y)` with `ν` of total mass `δ > 0`.
* `ReachHyp.converges` (S99b): one chain under S97's `ReachHyp` with a positive stay at `∅`
  converges to its normalized target from every admitted start, with `r = 2·|C| + 1`.
* `moveKernel_self_ge`, `twoPoint_stay`, `twoPoint_aperiodic`, `twoPoint_converges`: S97c's and
  S99b's instance, the two-point chain, whose stay at `∅` is at least `½`.
-/

open Finset

namespace ReversibleJump

section Convergence

variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ}

theorem matPow_row_sum (hP1 : ∀ x, ∑ y, P x y = 1) : ∀ (n : ℕ) (x : X), ∑ y, (P ^ n) x y = 1
  | 0, x => by simp [Matrix.one_apply]
  | n + 1, x => by
    simp_rw [pow_succ, Matrix.mul_apply]
    rw [sum_comm]
    simp_rw [← mul_sum, hP1, mul_one]
    exact matPow_row_sum hP1 n x

theorem matPow_stationary {μ : X → ℝ} (hμP : ∀ y, ∑ x, μ x * P x y = μ y) :
    ∀ (n : ℕ) (y : X), ∑ x, μ x * (P ^ n) x y = μ y
  | 0, y => by simp [Matrix.one_apply]
  | n + 1, y => by
    simp_rw [pow_succ', Matrix.mul_apply, mul_sum]
    rw [sum_comm]
    calc ∑ z, ∑ x, μ x * (P x z * (P ^ n) z y) = ∑ z, (∑ x, μ x * P x z) * (P ^ n) z y :=
          sum_congr rfl fun z _ => by rw [sum_mul]; exact sum_congr rfl fun x _ => by ring
      _ = ∑ z, μ z * (P ^ n) z y := sum_congr rfl fun z _ => by rw [hμP z]
      _ = μ y := matPow_stationary hμP n y

/-- A set that `P` does not leave is not left by its powers. -/
theorem matPow_closed (hP0 : ∀ x y, 0 ≤ P x y) {A : Set X}
    (hA : ∀ x ∈ A, ∀ y, P x y ≠ 0 → y ∈ A) :
    ∀ (n : ℕ) (x : X), x ∈ A → ∀ y, (P ^ n) x y ≠ 0 → y ∈ A
  | 0, x, hx, y, h => by
    rw [pow_zero, Matrix.one_apply] at h
    split_ifs at h with hxy
    · exact hxy ▸ hx
    · exact absurd rfl h
  | n + 1, x, hx, y, h => by
    rw [pow_succ, Matrix.mul_apply] at h
    obtain ⟨z, -, hz⟩ := exists_ne_zero_of_sum_ne_zero h
    exact hA z (matPow_closed hP0 hA n x hx z (left_ne_zero_of_mul hz)) y
      (right_ne_zero_of_mul hz)

/-- **S99a, the convergence theorem** (Levin and Peres, Theorem 4.9, by its proof). Let `P` be a
stochastic matrix with a stationary probability vector `μ`, let `A` be a set that `P` does not
leave, and suppose `P^r(x, y) ≥ δ·μ(y)` for every `x ∈ A` and every `y`, with `r ≥ 1` and
`0 < δ` (which forces `δ ≤ 1` when `A` is nonempty). Then
`Σ_y |Pⁿ(x, y) − μ(y)| ≤ 2·(1 − δ)^⌊n/r⌋` for every `x ∈ A` and every `n`. -/
theorem convergence (hP0 : ∀ x y, 0 ≤ P x y) (hP1 : ∀ x, ∑ y, P x y = 1) {μ : X → ℝ}
    (hμ0 : ∀ y, 0 ≤ μ y) (hμ1 : ∑ y, μ y = 1) (hμP : ∀ y, ∑ x, μ x * P x y = μ y) {A : Set X}
    (hA : ∀ x ∈ A, ∀ y, P x y ≠ 0 → y ∈ A) {r : ℕ} (hr : 1 ≤ r) {δ : ℝ} (hδ : 0 < δ)
    (hmin : ∀ x ∈ A, ∀ y, δ * μ y ≤ (P ^ r) x y) :
    ∀ (n : ℕ) (x : X), x ∈ A → ∑ y, |(P ^ n) x y - μ y| ≤ 2 * (1 - δ) ^ (n / r) := by
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
  intro x hx
  rcases lt_or_ge n r with hnr | hnr
  · rw [Nat.div_eq_of_lt hnr, pow_zero, mul_one]
    calc ∑ y, |(P ^ n) x y - μ y| ≤ ∑ y, ((P ^ n) x y + μ y) :=
          sum_le_sum fun y _ => (abs_sub _ _).trans (by
            rw [abs_of_nonneg (matPow_nonneg hP0 n x y), abs_of_nonneg (hμ0 y)])
      _ = 2 := by rw [sum_add_distrib, matPow_row_sum hP1, hμ1]; norm_num
  -- the remainder of `P^r(x, ·)` past the minorization
  set R : X → ℝ := fun z => (P ^ r) x z - δ * μ z with hRdef
  have hR0 : ∀ z, 0 ≤ R z := fun z => sub_nonneg.2 (hmin x hx z)
  have hRsum : ∑ z, R z = 1 - δ := by
    simp only [R, sum_sub_distrib, matPow_row_sum hP1, ← mul_sum, hμ1, mul_one]
  have hRA : ∀ z, z ∉ A → R z = 0 := fun z hz => by
    have hP : (P ^ r) x z = 0 := by
      by_contra h
      exact hz (matPow_closed hP0 hA r x hx z h)
    have := hR0 z
    simp only [R, hP] at this ⊢
    linarith [mul_nonneg hδ.le (hμ0 z)]
  have hsplit : ∀ y, (P ^ n) x y - μ y = ∑ z, R z * ((P ^ (n - r)) z y - μ y) := fun y => by
    have hpow : (P ^ n) x y = ∑ z, (P ^ r) x z * (P ^ (n - r)) z y := by
      rw [← Matrix.mul_apply, ← pow_add, Nat.add_sub_cancel' hnr]
    have hst := matPow_stationary hμP (n - r) y
    have hrow : ∑ z, (P ^ r) x z = 1 := matPow_row_sum hP1 r x
    have e1 : ∑ z, R z * ((P ^ (n - r)) z y - μ y) =
        ∑ z, ((P ^ r) x z * (P ^ (n - r)) z y - (P ^ r) x z * μ y -
          δ * (μ z * (P ^ (n - r)) z y) + δ * μ y * μ z) :=
      sum_congr rfl fun z _ => by simp only [R]; ring
    rw [e1, sum_add_distrib, sum_sub_distrib, sum_sub_distrib, ← sum_mul, ← mul_sum, ← mul_sum,
      hst, hrow, hμ1, ← hpow]
    ring
  have hk : (n - r) / r + 1 = n / r := by
    rw [Nat.div_eq_sub_div (by omega) hnr]
  calc ∑ y, |(P ^ n) x y - μ y| = ∑ y, |∑ z, R z * ((P ^ (n - r)) z y - μ y)| :=
        sum_congr rfl fun y _ => by rw [hsplit y]
    _ ≤ ∑ y, ∑ z, R z * |(P ^ (n - r)) z y - μ y| := sum_le_sum fun y _ =>
        (abs_sum_le_sum_abs _ _).trans (le_of_eq (sum_congr rfl fun z _ => by
          rw [abs_mul, abs_of_nonneg (hR0 z)]))
    _ = ∑ z, R z * ∑ y, |(P ^ (n - r)) z y - μ y| := by
        rw [sum_comm]; exact sum_congr rfl fun z _ => (mul_sum _ _ _).symm
    _ ≤ ∑ z, R z * (2 * (1 - δ) ^ ((n - r) / r)) := sum_le_sum fun z _ => by
        by_cases hz : z ∈ A
        · exact mul_le_mul_of_nonneg_left (ih (n - r) (by omega) z hz) (hR0 z)
        · rw [hRA z hz, zero_mul, zero_mul]
    _ = 2 * (1 - δ) ^ (n / r) := by
        rw [← sum_mul, hRsum, ← hk, pow_succ]; ring

/-- **S99a for any minorizing measure** (Doeblin's condition; Levin and Peres, § 4.3, by
contraction). Let `P` be a stochastic matrix with a stationary probability vector `μ`, let `A` be a
set that `P` does not leave and off which `μ` vanishes, and suppose `P^r(x, y) ≥ δ·ν(y)` for every
`x ∈ A` and every `y`, for some `ν` summing to one and `r ≥ 1`. Then
`Σ_y |Pⁿ(x, y) − μ(y)| ≤ 2·(1 − δ)^⌊n/r⌋` for every `x ∈ A` and every `n`. -/
theorem convergence_doeblin (hP0 : ∀ x y, 0 ≤ P x y) (hP1 : ∀ x, ∑ y, P x y = 1) {μ : X → ℝ}
    (hμ0 : ∀ y, 0 ≤ μ y) (hμ1 : ∑ y, μ y = 1) (hμP : ∀ y, ∑ x, μ x * P x y = μ y) {A : Set X}
    (hA : ∀ x ∈ A, ∀ y, P x y ≠ 0 → y ∈ A) (hμA : ∀ y, y ∉ A → μ y = 0) {ν : X → ℝ}
    (hν1 : ∑ y, ν y = 1) {r : ℕ} (hr : 1 ≤ r) {δ : ℝ}
    (hmin : ∀ x ∈ A, ∀ y, δ * ν y ≤ (P ^ r) x y) :
    ∀ (n : ℕ) (x : X), x ∈ A → ∑ y, |(P ^ n) x y - μ y| ≤ 2 * (1 - δ) ^ (n / r) := by
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
  intro x hx
  have hδ1 : δ ≤ 1 := by
    have := sum_le_sum fun y (_ : y ∈ univ) => hmin x hx y
    rwa [← mul_sum, hν1, mul_one, matPow_row_sum hP1] at this
  rcases lt_or_ge n r with hnr | hnr
  · rw [Nat.div_eq_of_lt hnr, pow_zero, mul_one]
    calc ∑ y, |(P ^ n) x y - μ y| ≤ ∑ y, ((P ^ n) x y + μ y) :=
          sum_le_sum fun y _ => (abs_sub _ _).trans (by
            rw [abs_of_nonneg (matPow_nonneg hP0 n x y), abs_of_nonneg (hμ0 y)])
      _ = 2 := by rw [sum_add_distrib, matPow_row_sum hP1, hμ1]; norm_num
  -- the signed vector `P^(n−r)(x, ·) − μ`: it sums to zero and lives on `A`
  set v : X → ℝ := fun z => (P ^ (n - r)) x z - μ z with hv
  have hvA : ∀ z, z ∉ A → v z = 0 := fun z hz => by
    have hP : (P ^ (n - r)) x z = 0 := by
      by_contra h
      exact hz (matPow_closed hP0 hA (n - r) x hx z h)
    simp only [v, hP, hμA z hz, sub_zero]
  have hvsum : ∑ z, v z = 0 := by
    simp only [v, sum_sub_distrib, matPow_row_sum hP1, hμ1, sub_self]
  have hsplit : ∀ y, (P ^ n) x y - μ y = ∑ z, v z * ((P ^ r) z y - δ * ν y) := fun y => by
    have hpow : (P ^ n) x y = ∑ z, (P ^ (n - r)) x z * (P ^ r) z y := by
      rw [← Matrix.mul_apply, ← pow_add, Nat.sub_add_cancel hnr]
    have hst := matPow_stationary hμP r y
    have e1 : ∑ z, v z * ((P ^ r) z y - δ * ν y) =
        ∑ z, ((P ^ (n - r)) x z * (P ^ r) z y - μ z * (P ^ r) z y) - (∑ z, v z) * (δ * ν y) := by
      rw [sum_mul, ← sum_sub_distrib]
      exact sum_congr rfl fun z _ => by simp only [v]; ring
    rw [e1, hvsum, zero_mul, sub_zero, sum_sub_distrib, hst, ← hpow]
  have hk : (n - r) / r + 1 = n / r := by
    rw [Nat.div_eq_sub_div (by omega) hnr]
  calc ∑ y, |(P ^ n) x y - μ y| = ∑ y, |∑ z, v z * ((P ^ r) z y - δ * ν y)| :=
        sum_congr rfl fun y _ => by rw [hsplit y]
    _ ≤ ∑ y, ∑ z, |v z| * ((P ^ r) z y - δ * ν y) := sum_le_sum fun y _ =>
        (abs_sum_le_sum_abs _ _).trans (le_of_eq (sum_congr rfl fun z _ => by
          rw [abs_mul]
          by_cases hz : z ∈ A
          · rw [abs_of_nonneg (sub_nonneg.2 (hmin z hz y))]
          · rw [hvA z hz, abs_zero, zero_mul, zero_mul]))
    _ = ∑ z, |v z| * (1 - δ) := by
        rw [sum_comm]
        exact sum_congr rfl fun z _ => by
          rw [← mul_sum, sum_sub_distrib, matPow_row_sum hP1, ← mul_sum, hν1, mul_one]
    _ ≤ 2 * (1 - δ) ^ ((n - r) / r) * (1 - δ) := by
        rw [← sum_mul]
        exact mul_le_mul_of_nonneg_right (ih (n - r) (by omega) x hx) (by linarith)
    _ = 2 * (1 - δ) ^ (n / r) := by rw [← hk, pow_succ]; ring

/-- **S99a in Meyn and Tweedie's form** (Theorem 16.2.4): the minorizing measure is any `ν` of total
mass `δ > 0`, `P^r(x, y) ≥ ν(y)` for `x ∈ A`. `convergence` is the case `ν = δ·μ`. -/
theorem convergence_minorize (hP0 : ∀ x y, 0 ≤ P x y) (hP1 : ∀ x, ∑ y, P x y = 1) {μ : X → ℝ}
    (hμ0 : ∀ y, 0 ≤ μ y) (hμ1 : ∑ y, μ y = 1) (hμP : ∀ y, ∑ x, μ x * P x y = μ y) {A : Set X}
    (hA : ∀ x ∈ A, ∀ y, P x y ≠ 0 → y ∈ A) (hμA : ∀ y, y ∉ A → μ y = 0) {ν : X → ℝ} {δ : ℝ}
    (hδ : 0 < δ) (hνδ : ∑ y, ν y = δ) {r : ℕ} (hr : 1 ≤ r)
    (hmin : ∀ x ∈ A, ∀ y, ν y ≤ (P ^ r) x y) :
    ∀ (n : ℕ) (x : X), x ∈ A → ∑ y, |(P ^ n) x y - μ y| ≤ 2 * (1 - δ) ^ (n / r) :=
  convergence_doeblin hP0 hP1 hμ0 hμ1 hμP hA hμA (ν := fun y => ν y / δ)
    (by rw [← sum_div, hνδ, div_self hδ.ne']) hr fun x hx y => by
      have e : δ * (ν y / δ) = ν y := by field_simp
      rw [e]
      exact hmin x hx y

end Convergence

/-! ### S99a for any minorizing measure, the witness -/

/-- The two-state matrix with rows `(½, ½)` and `(1, 0)`. -/
noncomputable def doeblinMatrix : Matrix (Fin 2) (Fin 2) ℝ := !![1 / 2, 1 / 2; 1, 0]

/-- Its stationary vector `(⅔, ⅓)`. -/
noncomputable def doeblinStationary : Fin 2 → ℝ := ![2 / 3, 1 / 3]

/-- **The witness.** The first column minorizes every row at `r = 1` with `δ = ½` and `ν = (1, 0)`,
while no `δ > 0` minorizes by the stationary vector at `r = 1`, since `P(1, 1) = 0`. -/
theorem doeblin_witness :
    (∀ y, ∑ x, doeblinStationary x * doeblinMatrix x y = doeblinStationary y) ∧
      (∀ x y, 1 / 2 * ![(1 : ℝ), 0] y ≤ (doeblinMatrix ^ 1) x y) ∧
      ∀ δ > 0, ¬ ∀ x y, δ * doeblinStationary y ≤ (doeblinMatrix ^ 1) x y := by
  refine ⟨fun y => ?_, fun x y => ?_, fun δ hδ h => ?_⟩
  · fin_cases y <;> simp [doeblinStationary, doeblinMatrix, Fin.sum_univ_two] <;> norm_num
  · fin_cases x <;> fin_cases y <;> norm_num [doeblinMatrix]
  · have := h 1 1
    simp [doeblinStationary, doeblinMatrix] at this
    linarith

/-- **The instance.** The two-state chain converges to `(⅔, ⅓)` at rate `½`, from either state. -/
theorem doeblin_converges (n : ℕ) (x : Fin 2) :
    ∑ y, |(doeblinMatrix ^ n) x y - doeblinStationary y| ≤ 2 * (1 - 1 / 2) ^ (n / 1) := by
  obtain ⟨hst, hmin, -⟩ := doeblin_witness
  refine convergence_doeblin (A := Set.univ) (ν := ![1, 0]) (fun x y => ?_) (fun x => ?_)
    (fun y => ?_) ?_ hst (fun _ _ _ _ => trivial) (fun y hy => absurd trivial hy) ?_ le_rfl
    (fun x _ y => hmin x y) n x trivial
  · fin_cases x <;> fin_cases y <;> simp [doeblinMatrix]
  · fin_cases x <;> norm_num [doeblinMatrix, Fin.sum_univ_two]
  · fin_cases y <;> norm_num [doeblinStationary]
  · simp [doeblinStationary, Fin.sum_univ_two]; norm_num
  · simp [Fin.sum_univ_two]

/-! ### S99b, one chain -/

section OneChain

variable {S J : Type*} [Fintype S] [DecidableEq S] [Fintype J]
  {π : S → ℝ} {w : J → S → ℝ} {q : J → S → S → ℝ} {rev : J → J}

/-- A state stays with at least the selection mass that proposes nothing. -/
theorem moveKernel_self_ge (hπ : ∀ s, 0 ≤ π s) (hw : ∀ j s, 0 ≤ w j s)
    (hq : ∀ j s t, 0 ≤ q j s t) (s : S) :
    1 - ∑ j, w j s * ∑ u, q j s u ≤ moveKernel π w q rev s s := by
  have hoff : ∀ u, 0 ≤ offKernel π w q rev s u := fun u => sum_nonneg fun j _ =>
    mul_nonneg (mul_nonneg (hw j s) (hq j s u)) (acceptProb_nonneg hπ hw hq j s u)
  have h1 : ∑ u ∈ univ.erase s, offKernel π w q rev s u ≤ ∑ u, offKernel π w q rev s u :=
    sum_le_sum_of_subset_of_nonneg (erase_subset _ _) fun u _ _ => hoff u
  have h2 : ∑ u, offKernel π w q rev s u ≤ ∑ j, w j s * ∑ u, q j s u := by
    unfold offKernel
    rw [sum_comm]
    refine sum_le_sum fun j _ => ?_
    rw [mul_sum]
    exact sum_le_sum fun u _ => mul_le_of_le_one_right (mul_nonneg (hw j s) (hq j s u))
      (acceptProb_le_one j s u)
  unfold moveKernel
  rw [if_pos rfl]
  linarith

end OneChain

section ChainConvergence

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J]
  {π : Finset C → ℝ} {w : J → Finset C → ℝ} {q : J → Finset C → Finset C → ℝ} {rev : J → J}
  {F : Set (Finset C)} {b d : J}

/-- **S99b.** Under S97's `ReachHyp` with an involutive reverse and a positive stay at `∅`, on a
finite candidate set `C`, there is `δ > 0` with which S99a applies to the kernel, the normalized
target `π/Σπ`, the admitted family and `r = 2·|C| + 1`: from every admitted start the chain
converges to its restricted target. -/
theorem ReachHyp.converges (h : ReachHyp F π w q rev b d) (hrev : Function.Involutive rev)
    (hstay : 0 < kernelMatrix π w q rev ∅ ∅) (h0 : ∅ ∈ F) :
    ∃ δ > 0, ∀ (n : ℕ), ∀ s ∈ F, ∑ t, |(kernelMatrix π w q rev ^ n) s t - π t / ∑ u, π u| ≤
      2 * (1 - δ) ^ (n / (2 * Fintype.card C + 1)) := by
  classical
  set P := kernelMatrix π w q rev with hPdef
  set r := 2 * Fintype.card C + 1 with hr
  set Z := ∑ u, π u with hZ
  have hZpos : 0 < Z := lt_of_lt_of_le ((h.target_pos ∅).2 h0)
    (single_le_sum (fun u _ => h.target_nonneg u) (mem_univ ∅))
  -- the admitted states and a positive lower bound on the minorization ratio
  set Fs := (univ : Finset (Finset C)).filter (· ∈ F) with hFs
  have hFsne : (Fs ×ˢ Fs).Nonempty := ⟨(∅, ∅), mem_product.2 ⟨mem_filter.2 ⟨mem_univ _, h0⟩,
    mem_filter.2 ⟨mem_univ _, h0⟩⟩⟩
  have hpos : ∀ s ∈ F, ∀ t ∈ F, 0 < (P ^ r) s t := fun s hs t ht =>
    h.aperiodic hstay hs ht (by
      have := card_le_univ s; have := card_le_univ t; omega)
  set δ₀ := (Fs ×ˢ Fs).inf' hFsne (fun p => (P ^ r) p.1 p.2 * Z / π p.2) with hδ₀
  have hδ₀pos : 0 < δ₀ := by
    rw [hδ₀, lt_inf'_iff]
    rintro ⟨s, t⟩ hst
    obtain ⟨hs, ht⟩ := mem_product.1 hst
    exact div_pos (mul_pos (hpos s (mem_filter.1 hs).2 t (mem_filter.1 ht).2) hZpos)
      ((h.target_pos t).2 (mem_filter.1 ht).2)
  refine ⟨δ₀, hδ₀pos, fun n s hs => ?_⟩
  refine convergence (μ := fun t => π t / Z) (A := F) h.kernel_nonneg
    (fun x => moveKernel_row_sum x) (fun y => div_nonneg (h.target_nonneg y) hZpos.le)
    (by rw [← sum_div, div_self hZpos.ne']) (fun y => ?_) (fun x hx y hy => ?_)
    (by omega) hδ₀pos (fun x hx y => ?_) n s hs
  · -- stationarity of the normalized target
    have := moveKernel_stationary hrev h.target_nonneg h.w_nonneg h.q_nonneg y
    calc ∑ x, π x / Z * P x y = (∑ x, π x * moveKernel π w q rev x y) / Z := by
          rw [sum_div]
          refine sum_congr rfl fun x _ => ?_
          change π x / Z * moveKernel π w q rev x y = _
          ring
      _ = π y / Z := by rw [this]
  · -- the admitted family is not left
    by_cases hxy : y = x
    · exact hxy ▸ hx
    · by_contra hyF
      have hπy : π y = 0 := le_antisymm (not_lt.1 fun h' => hyF ((h.target_pos y).1 h'))
        (h.target_nonneg y)
      exact hy (moveKernel_eq_zero_of_target_zero hxy hπy)
  · -- the minorization
    by_cases hy : y ∈ F
    · have hmem : (x, y) ∈ Fs ×ˢ Fs :=
        mem_product.2 ⟨mem_filter.2 ⟨mem_univ _, hx⟩, mem_filter.2 ⟨mem_univ _, hy⟩⟩
      have hle := inf'_le (fun p => (P ^ r) p.1 p.2 * Z / π p.2) hmem
      have hπy := (h.target_pos y).2 hy
      calc δ₀ * (π y / Z) ≤ (P ^ r) x y * Z / π y * (π y / Z) :=
            mul_le_mul_of_nonneg_right hle (div_nonneg hπy.le hZpos.le)
        _ = (P ^ r) x y := by field_simp
    · have hπy : π y = 0 := le_antisymm (not_lt.1 fun h' => hy ((h.target_pos y).1 h'))
        (h.target_nonneg y)
      rw [hπy, zero_div, mul_zero]
      exact matPow_nonneg h.kernel_nonneg r x y

end ChainConvergence

/-! ### The two-point witness: the stay at `∅`, aperiodicity and convergence -/

/-- **S97c's instance.** In the two-point chain the knot-free state stays with probability at
least `½`: no death is proposed from `∅`, and the births carry at most half the mass. -/
theorem twoPoint_stay :
    0 < kernelMatrix twoTarget twoSelect twoPropose (fun j => !j) ∅ ∅ := by
  have h := moveKernel_self_ge (rev := fun j : Bool => !j) twoHyp.target_nonneg twoHyp.w_nonneg
    twoHyp.q_nonneg (∅ : Finset (Fin 2))
  have hdeath : ∑ u, twoPropose true ∅ u = 0 :=
    sum_eq_zero fun u _ => by simp [twoPropose, Finset.not_ssubset_empty]
  have hbirth := twoHyp.q_sum false ∅
  have hsum : ∑ j, twoSelect j ∅ * ∑ u, twoPropose j ∅ u ≤ 1 / 2 := by
    rw [Fintype.sum_bool, hdeath]
    simp only [twoSelect, mul_zero, zero_add]
    linarith
  change 0 < moveKernel twoTarget twoSelect twoPropose (fun j => !j) ∅ ∅
  linarith

/-- **S97c at the two-point chain.** Every power from `|s| + |t|` on is positive between admitted
states. -/
theorem twoPoint_aperiodic {s t : Finset (Fin 2)} (hs : s ∈ twoFamily) (ht : t ∈ twoFamily)
    {n : ℕ} (hn : s.card + t.card ≤ n) :
    0 < (kernelMatrix twoTarget twoSelect twoPropose (fun j => !j) ^ n) s t :=
  twoHyp.aperiodic twoPoint_stay hs ht hn

/-- **S99b at the two-point chain.** It converges to its normalized target from every admitted
start. -/
theorem twoPoint_converges :
    ∃ δ > 0, ∀ (n : ℕ), ∀ s ∈ twoFamily,
      ∑ t, |(kernelMatrix twoTarget twoSelect twoPropose (fun j => !j) ^ n) s t -
        twoTarget t / ∑ u, twoTarget u| ≤ 2 * (1 - δ) ^ (n / (2 * Fintype.card (Fin 2) + 1)) :=
  twoHyp.converges (fun j => Bool.not_not j) twoPoint_stay
    (by simp only [twoFamily, Set.mem_setOf_eq]; decide)

end ReversibleJump
