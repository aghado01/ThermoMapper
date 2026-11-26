import Enthymemata.ReversibleJump.PoincareVariance

/-!
# The law of a path, and S102's matrix form as an expected square (S107)

Statement S107 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, S102d of the scan
brief. A path of length `m + 1` from `x` has weight `[ω₀ = x]·∏_{i<m} P(ωᵢ, ωᵢ₊₁)`. Its one- and
two-time marginals are the matrix powers, so S102's `mseMatrix` is the expected square of the
draw average's error, and S106g's burn-in expression is that of the average over the later times.

* `pathWeight`, `pathWeight_nonneg`, `sum_pathWeight` (S107a).
* `path_one_time` (S107b), `path_two_time` (S107c).
* `path_mse`, `mseMatrix_nonneg`, `path_mse_le`, `path_scan_mse_le`, `path_stationary_mse_le`
  (S107d).
* `path_shift`, `path_burnin_mse` (S107e).
* `iid_pathWeight`: the witness.
-/

open Finset

namespace ReversibleJump

section Paths

variable {X : Type*} [Fintype X] [DecidableEq X] {P : Matrix X X ℝ}

variable (P) in
/-- **The weight of a path** `ω : Fin (m + 1) → X` from `x`:
`W_x(ω) = [ω₀ = x]·∏_{i<m} P(ωᵢ, ωᵢ₊₁)`. -/
noncomputable def pathWeight (x : X) {m : ℕ} (ω : Fin (m + 1) → X) : ℝ :=
  (if ω 0 = x then 1 else 0) * ∏ i : Fin m, P (ω i.castSucc) (ω i.succ)

omit [Fintype X] in
theorem pathWeight_nonneg (hP0 : ∀ x y, 0 ≤ P x y) (x : X) {m : ℕ} (ω : Fin (m + 1) → X) :
    0 ≤ pathWeight P x ω :=
  mul_nonneg (by split_ifs <;> norm_num) (prod_nonneg fun _ _ => hP0 _ _)

omit [Fintype X] [DecidableEq X] in
theorem snoc_zero' {m : ℕ} (ω : Fin (m + 1) → X) (z : X) :
    (Fin.snoc ω z : Fin (m + 1 + 1) → X) 0 = ω 0 :=
  Fin.snoc_castSucc (α := fun _ => X) (p := ω) (x := z) (i := 0)

omit [Fintype X] [DecidableEq X] in
theorem snoc_mk_lt {m : ℕ} (ω : Fin (m + 1) → X) (z : X) {s : ℕ} (hs : s < m + 1)
    (h : s < m + 1 + 1) : (Fin.snoc ω z : Fin (m + 1 + 1) → X) ⟨s, h⟩ = ω ⟨s, hs⟩ :=
  Fin.snoc_castSucc (α := fun _ => X) (p := ω) (x := z) (i := ⟨s, hs⟩)

omit [Fintype X] [DecidableEq X] in
theorem snoc_mk_last {m : ℕ} (ω : Fin (m + 1) → X) (z : X) (h : m + 1 < m + 1 + 1) :
    (Fin.snoc ω z : Fin (m + 1 + 1) → X) ⟨m + 1, h⟩ = z :=
  Fin.snoc_last (α := fun _ => X) (p := ω) (x := z)

omit [Fintype X] in
theorem pathWeight_snoc (x : X) {m : ℕ} (ω : Fin (m + 1) → X) (z : X) :
    pathWeight P x (Fin.snoc ω z : Fin (m + 1 + 1) → X) =
      pathWeight P x ω * P (ω (Fin.last m)) z := by
  unfold pathWeight
  rw [Fin.prod_univ_castSucc, snoc_zero']
  have e1 : ∀ i : Fin m, P ((Fin.snoc ω z : Fin (m + 1 + 1) → X) i.castSucc.castSucc)
      ((Fin.snoc ω z : Fin (m + 1 + 1) → X) i.castSucc.succ) = P (ω i.castSucc) (ω i.succ) := by
    intro i
    have hi : i.castSucc.succ = i.succ.castSucc := Fin.ext rfl
    rw [hi, Fin.snoc_castSucc, Fin.snoc_castSucc]
  have e2 : (Fin.snoc ω z : Fin (m + 1 + 1) → X) (Fin.last m).succ = z := by
    have hl : (Fin.last m).succ = Fin.last (m + 1) := Fin.ext rfl
    rw [hl, Fin.snoc_last]
  rw [prod_congr rfl fun i _ => e1 i, Fin.snoc_castSucc, e2]
  ring

omit [DecidableEq X] in
/-- A sum over paths of length `m + 2` splits off the last state. -/
theorem sum_snoc {m : ℕ} (F : (Fin (m + 1 + 1) → X) → ℝ) :
    ∑ ω, F ω = ∑ ω : Fin (m + 1) → X, ∑ z, F (Fin.snoc ω z) := by
  rw [← (Fin.snocEquiv fun _ => X).sum_comp, Fintype.sum_prod_type_right]
  rfl

theorem sum_paths_succ (x : X) {m : ℕ} (F : (Fin (m + 1 + 1) → X) → ℝ) :
    ∑ ω, pathWeight P x ω * F ω =
      ∑ ω : Fin (m + 1) → X, pathWeight P x ω *
        ∑ z, P (ω (Fin.last m)) z * F (Fin.snoc ω z) := by
  rw [sum_snoc]
  refine sum_congr rfl fun ω _ => ?_
  rw [mul_sum]
  exact sum_congr rfl fun z _ => by rw [pathWeight_snoc]; ring

theorem sum_paths_one (x : X) (G : (Fin 1 → X) → ℝ) :
    ∑ ω : Fin 1 → X, pathWeight P x ω * G ω = G (fun _ => x) := by
  rw [← (Equiv.funUnique (Fin 1) X).symm.sum_comp]
  simp [pathWeight]
  rfl

/-- **S107a.** The weights of the paths of length `m + 1` from `x` sum to one. -/
theorem sum_pathWeight (hP1 : ∀ x, ∑ y, P x y = 1) (x : X) :
    ∀ m : ℕ, ∑ ω : Fin (m + 1) → X, pathWeight P x ω = 1
  | 0 => by simpa using sum_paths_one (P := P) x (fun _ => 1)
  | m + 1 => by
      have := sum_paths_succ (P := P) x (m := m) (fun _ => (1 : ℝ))
      simp only [mul_one] at this
      rw [this]
      simp only [hP1, mul_one]
      exact sum_pathWeight hP1 x m

theorem matPow_succ_sum (d : ℕ) (y : X) (ψ : X → ℝ) :
    ∑ w, (P ^ (d + 1)) y w * ψ w = ∑ z, (P ^ d) y z * ∑ w, P z w * ψ w := by
  simp only [pow_succ, Matrix.mul_apply, sum_mul, mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun z _ => sum_congr rfl fun w _ => by ring

/-- **S107c.** For `s ≤ t ≤ m`:
`Σ_ω W_x(ω)·φ(ω_s)·ψ(ω_t) = Σ_y Pˢ(x, y)·φ(y)·Σ_z Pᵗ⁻ˢ(y, z)·ψ(z)`. -/
theorem path_two_time (hP1 : ∀ x, ∑ y, P x y = 1) : ∀ (m : ℕ) (x : X) (s t : ℕ) (hst : s ≤ t)
    (ht : t ≤ m) (φ ψ : X → ℝ),
    ∑ ω : Fin (m + 1) → X, pathWeight P x ω * (φ (ω ⟨s, by omega⟩) * ψ (ω ⟨t, by omega⟩)) =
      ∑ y, (P ^ s) x y * φ y * ∑ z, (P ^ (t - s)) y z * ψ z
  | 0, x, s, t, hst, ht, φ, ψ => by
      obtain rfl : t = 0 := by omega
      obtain rfl : s = 0 := by omega
      refine (sum_paths_one (P := P) x _).trans ?_
      simp [Matrix.one_apply]
  | m + 1, x, s, t, hst, ht, φ, ψ => by
      rw [sum_paths_succ, show (Fin.last m : Fin (m + 1)) = ⟨m, by omega⟩ from rfl]
      by_cases htm : t ≤ m
      · have hs' : s < m + 1 := by omega
        have ht' : t < m + 1 := by omega
        simp only [snoc_mk_lt _ _ hs', snoc_mk_lt _ _ ht', ← sum_mul, hP1, one_mul]
        exact path_two_time hP1 m x s t hst htm φ ψ
      · obtain rfl : t = m + 1 := by omega
        by_cases hsm : s ≤ m
        · have hs' : s < m + 1 := by omega
          simp only [snoc_mk_lt _ _ hs', snoc_mk_last]
          have e : ∀ ω : Fin (m + 1) → X, ∑ z, P (ω ⟨m, by omega⟩) z * (φ (ω ⟨s, hs'⟩) * ψ z) =
              φ (ω ⟨s, hs'⟩) * ∑ z, P (ω ⟨m, by omega⟩) z * ψ z := fun ω => by
            rw [mul_sum]
            exact sum_congr rfl fun z _ => by ring
          simp only [e]
          rw [path_two_time hP1 m x s m hsm le_rfl φ fun y => ∑ z, P y z * ψ z]
          refine sum_congr rfl fun y _ => ?_
          rw [show m + 1 - s = (m - s) + 1 by omega, matPow_succ_sum]
        · obtain rfl : s = m + 1 := by omega
          simp only [snoc_mk_last]
          have h1 := path_two_time hP1 m x m m le_rfl le_rfl
            (fun y => ∑ z, P y z * (φ z * ψ z)) fun _ => 1
          simp only [Nat.sub_self, pow_zero, Matrix.one_apply, mul_one, sum_ite_eq, mem_univ,
            if_true] at h1
          simp only [Nat.sub_self, pow_zero, Matrix.one_apply, ite_mul, one_mul, zero_mul,
            sum_ite_eq, mem_univ, if_true]
          rw [h1]
          have h2 := matPow_succ_sum (P := P) m x fun z => φ z * ψ z
          rw [← h2]
          exact sum_congr rfl fun y _ => by ring

/-- **S107b.** For `s ≤ m`: `Σ_ω W_x(ω)·φ(ω_s) = Σ_y Pˢ(x, y)·φ(y)`. -/
theorem path_one_time (hP1 : ∀ x, ∑ y, P x y = 1) (m : ℕ) (x : X) (s : ℕ) (hs : s ≤ m)
    (φ : X → ℝ) :
    ∑ ω : Fin (m + 1) → X, pathWeight P x ω * φ (ω ⟨s, by omega⟩) = ∑ y, (P ^ s) x y * φ y := by
  have := path_two_time hP1 m x s s le_rfl hs φ fun _ => 1
  simp only [mul_one, Nat.sub_self, pow_zero, Matrix.one_apply, sum_ite_eq, mem_univ,
    if_true] at this
  exact this

/-- **S107d, the path form.** The expected square of the error of the average of the first
`m + 1` states is S102's `mseMatrix`. -/
theorem path_mse (hP1 : ∀ x, ∑ y, P x y = 1) (μ g : X → ℝ) (x : X) (m : ℕ) :
    ∑ ω : Fin (m + 1) → X, pathWeight P x ω *
        ((1 / (m + 1 : ℝ)) * ∑ i, g (ω i) - mean μ g) ^ 2 =
      mseMatrix P μ g x (m + 1) := by
  have hn : (m + 1 : ℝ) ≠ 0 := by positivity
  have key : ∀ ω : Fin (m + 1) → X, ((1 / (m + 1 : ℝ)) * ∑ i, g (ω i) - mean μ g) ^ 2 =
      (1 / (m + 1 : ℝ)) ^ 2 * ∑ i, ∑ j, centered μ g (ω i) * centered μ g (ω j) := by
    intro ω
    have e : (1 / (m + 1 : ℝ)) * ∑ i, g (ω i) - mean μ g =
        (1 / (m + 1 : ℝ)) * ∑ i, centered μ g (ω i) := by
      simp only [centered, sum_sub_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
      push_cast
      field_simp
    rw [e, mul_pow, sq (∑ i, centered μ g (ω i)), sum_mul_sum]
  have pair : ∀ i j : Fin (m + 1), ∑ ω : Fin (m + 1) → X, pathWeight P x ω *
      (centered μ g (ω i) * centered μ g (ω j)) =
      moment2 P μ g x (min (i : ℕ) j) (max (i : ℕ) j) := by
    intro i j
    rcases le_total (i : ℕ) j with hij | hji
    · rw [min_eq_left hij, max_eq_right hij]
      have := path_two_time hP1 m x i j hij (by omega) (centered μ g) (centered μ g)
      simp only [Fin.eta] at this
      exact this
    · rw [min_eq_right hji, max_eq_left hji]
      have := path_two_time hP1 m x j i hji (by omega) (centered μ g) (centered μ g)
      simp only [Fin.eta] at this
      rw [← show ∑ ω : Fin (m + 1) → X, pathWeight P x ω *
          (centered μ g (ω j) * centered μ g (ω i)) = moment2 P μ g x j i from this]
      exact sum_congr rfl fun ω _ => by ring
  simp only [key]
  unfold mseMatrix
  calc ∑ ω : Fin (m + 1) → X, pathWeight P x ω * ((1 / (m + 1 : ℝ)) ^ 2 *
        ∑ i, ∑ j, centered μ g (ω i) * centered μ g (ω j))
      = (1 / (m + 1 : ℝ)) ^ 2 * ∑ i : Fin (m + 1), ∑ j : Fin (m + 1),
          ∑ ω : Fin (m + 1) → X, pathWeight P x ω *
            (centered μ g (ω i) * centered μ g (ω j)) := by
        rw [mul_sum]
        simp only [mul_sum]
        rw [sum_comm]
        refine sum_congr rfl fun i _ => ?_
        rw [sum_comm]
        exact sum_congr rfl fun j _ => sum_congr rfl fun ω _ => by ring
    _ = (1 / (m + 1 : ℝ)) ^ 2 * ∑ i : Fin (m + 1), ∑ j : Fin (m + 1),
          moment2 P μ g x (min (i : ℕ) j) (max (i : ℕ) j) := by
        simp only [pair]
    _ = _ := by
        rw [Fin.sum_univ_eq_sum_range (fun s => ∑ j : Fin (m + 1),
          moment2 P μ g x (min s j) (max s j)) (m + 1)]
        rw [sum_congr rfl fun s _ => Fin.sum_univ_eq_sum_range
          (fun t => moment2 P μ g x (min s t) (max s t)) (m + 1)]
        push_cast
        rw [one_div, inv_pow, div_eq_mul_inv]
        ring

/-- **S107d.** `mseMatrix` is nonnegative. -/
theorem mseMatrix_nonneg (hP0 : ∀ x y, 0 ≤ P x y) (hP1 : ∀ x, ∑ y, P x y = 1) (μ g : X → ℝ)
    (x : X) (n : ℕ) : 0 ≤ mseMatrix P μ g x n := by
  rcases n with _ | m
  · simp [mseMatrix]
  · rw [← path_mse hP1 μ g x m]
    exact sum_nonneg fun ω _ => mul_nonneg (pathWeight_nonneg hP0 x ω) (sq_nonneg _)

/-- **S107d with S102c.** Under `MixingBound`, the expected square of the draw average's error from
`x ∈ A` is at most `8·G²·r/((1 − ρ)·n)`. -/
theorem path_mse_le {μ : X → ℝ} {A : Set X} {r : ℕ} {ρ : ℝ} {g : X → ℝ} {G : ℝ}
    (hb : MixingBound P μ A r ρ) (hg : ∀ y, |g y| ≤ G) {x : X} (hx : x ∈ A) (m : ℕ) :
    ∑ ω : Fin (m + 1) → X, pathWeight P x ω *
        ((1 / (m + 1 : ℝ)) * ∑ i, g (ω i) - mean μ g) ^ 2 ≤
      8 * G ^ 2 * r / ((1 - ρ) * (m + 1 : ℕ)) := by
  rw [path_mse hb.row_sum]
  exact (le_abs_self _).trans (mse_le hb hg hx (m + 1))

/-- **S107d with S106d.** Started from `μ`, the expected square of the error of the average of
`m + 1` draws is at most `2·Var_μ(h)/(c·(m + 1))`. -/
theorem path_stationary_mse_le {μ h g : X → ℝ} (hP : RevChain P μ)
    (hg : SolvesPoisson P μ (centered μ h) g) {c : ℝ} (hc : Poincare (flow μ P) μ c)
    (hc0 : 0 < c) (m : ℕ) :
    ∑ x, μ x * ∑ ω : Fin (m + 1) → X, pathWeight P x ω *
        ((1 / (m + 1 : ℝ)) * ∑ i, h (ω i) - mean μ h) ^ 2 ≤
      2 * variance μ h / (c * (m + 1 : ℕ)) := by
  simp only [path_mse hP.row_sum]
  exact hP.stationary_mse_le hg hc hc0 (by omega)

omit [Fintype X] [DecidableEq X] in
theorem tail_snoc {r k m : ℕ} (hm : m = r + k) (ω : Fin (m + 1) → X) (z : X) :
    (fun i : Fin (k + 1 + 1) => (Fin.snoc ω z : Fin (m + 1 + 1) → X) ⟨r + i, by omega⟩) =
      Fin.snoc (fun i : Fin (k + 1) => ω ⟨r + i, by omega⟩) z := by
  funext i
  induction i using Fin.lastCases with
  | last =>
    rw [Fin.snoc_last]
    have : (⟨r + (Fin.last (k + 1) : ℕ), by omega⟩ : Fin (m + 1 + 1)) = Fin.last (m + 1) :=
      Fin.ext (by simp; omega)
    rw [this, Fin.snoc_last]
  | cast j =>
    rw [Fin.snoc_castSucc]
    exact snoc_mk_lt ω z (by have := j.isLt; simp; omega) _

theorem path_shift_aux (hP1 : ∀ x, ∑ y, P x y = 1) (x : X) (r : ℕ) :
    ∀ (k m : ℕ) (hm : m = r + k) (Φ : (Fin (k + 1) → X) → ℝ),
      ∑ ω : Fin (m + 1) → X, pathWeight P x ω * Φ (fun i => ω ⟨r + i, by omega⟩) =
        ∑ y, (P ^ r) x y * ∑ ω' : Fin (k + 1) → X, pathWeight P y ω' * Φ ω'
  | 0, m, hm, Φ => by
      have hc : ∀ ω : Fin (m + 1) → X,
          (fun i : Fin (0 + 1) => ω ⟨r + i, by omega⟩) = fun _ => ω ⟨r, by omega⟩ := by
        intro ω
        funext i
        rw [show i = 0 from Subsingleton.elim (α := Fin 1) i 0]
        simp
      simp only [hc]
      rw [path_one_time hP1 m x r (by omega) fun y => Φ fun _ => y]
      exact sum_congr rfl fun y _ => by rw [sum_paths_one]
  | k + 1, m, hm, Φ => by
      obtain ⟨m', rfl⟩ : ∃ m', m = m' + 1 := ⟨r + k, by omega⟩
      have hm' : m' = r + k := by omega
      rw [sum_paths_succ]
      simp only [tail_snoc hm']
      have hlast : ∀ ω : Fin (m' + 1) → X, ω (Fin.last m') =
          (fun i : Fin (k + 1) => ω ⟨r + i, by omega⟩) (Fin.last k) := fun ω => by
        simp only [Fin.val_last]
        congr 1
        exact Fin.ext (by simp; omega)
      simp only [hlast]
      rw [path_shift_aux hP1 x r k m' hm'
        (fun η => ∑ z, P (η (Fin.last k)) z * Φ (Fin.snoc η z))]
      exact sum_congr rfl fun y _ => by rw [sum_paths_succ]

/-- **S107e, the shift.** For a function `Φ` of the last `k + 1` states of a path of length
`r + k + 1`: `Σ_ω W_x(ω)·Φ = Σ_y Pʳ(x, y)·Σ_{ω′} W_y(ω′)·Φ(ω′)`. -/
theorem path_shift (hP1 : ∀ x, ∑ y, P x y = 1) (x : X) (r k : ℕ)
    (Φ : (Fin (k + 1) → X) → ℝ) :
    ∑ ω : Fin (r + k + 1) → X, pathWeight P x ω * Φ (fun i => ω ⟨r + i, by omega⟩) =
      ∑ y, (P ^ r) x y * ∑ ω' : Fin (k + 1) → X, pathWeight P y ω' * Φ ω' :=
  path_shift_aux hP1 x r k (r + k) rfl Φ

/-- **S107e with S106g.** S106g's burn-in expression is the expected square of the error of the
average over the times `r, …, r + k`. -/
theorem path_burnin_mse (hP1 : ∀ x, ∑ y, P x y = 1) (μ g : X → ℝ) (x : X) (r k : ℕ) :
    ∑ ω : Fin (r + k + 1) → X, pathWeight P x ω *
        ((1 / (k + 1 : ℝ)) * ∑ i : Fin (k + 1), g (ω ⟨r + i, by omega⟩) - mean μ g) ^ 2 =
      (∑ s ∈ range (k + 1), ∑ u ∈ range (k + 1),
        moment2 P μ g x (r + min s u) (r + max s u)) / ((k + 1 : ℕ) : ℝ) ^ 2 := by
  rw [path_shift hP1 x r k fun η => ((1 / (k + 1 : ℝ)) * ∑ i, g (η i) - mean μ g) ^ 2]
  simp only [path_mse hP1]
  unfold mseMatrix
  simp only [moment2_shift, mul_div_assoc', ← sum_div]
  congr 1
  simp only [mul_sum]
  rw [sum_comm]
  refine sum_congr rfl fun s _ => ?_
  rw [sum_comm]

end Paths

section Scan

variable {C : Type*} [Fintype C] [DecidableEq C] {J : Type*} [Fintype J] {L : ℕ}
  {π : Fin L → Finset C → ℝ} {w : Fin L → J → Finset C → ℝ}
  {q : Fin L → J → Finset C → Finset C → ℝ} {rev : Fin L → J → J}
  {F : Fin L → Set (Finset C)} {b d : Fin L → J}

/-- **S107d at S99c's scan.** S102f's bound is on the expected square of the error of the average
of `m + 1` draws of the scan from an admitted configuration. -/
theorem path_scan_mse_le (h : ∀ i, ReachHyp (F i) (π i) (w i) (q i) (rev i) (b i) (d i))
    (hstay : ∀ i, 0 < kernelMatrix (π i) (w i) (q i) (rev i) ∅ ∅)
    (hrev : ∀ i, Function.Involutive (rev i)) (h0 : ∀ i, ∅ ∈ F i)
    (pairs : List (Fin L × Fin L)) :
    ∃ δ > 0, ∀ (g : (Fin L → Finset C) → ℝ) (G : ℝ), (∀ y, |g y| ≤ G) →
      ∀ x : Fin L → Finset C, (∀ i, x i ∈ F i) → ∀ m : ℕ,
        ∑ ω : Fin (m + 1) → (Fin L → Finset C),
            pathWeight (Matrix.of (prodScanKernel π (rungKernel π w q rev) pairs)) x ω *
              ((1 / (m + 1 : ℝ)) * ∑ i, g (ω i) -
                mean (fun y => prodTarget π y / ∑ u, prodTarget π u) g) ^ 2 ≤
          8 * G ^ 2 * ((Fintype.card C + 1 : ℕ) : ℝ) / (δ * (m + 1 : ℕ)) := by
  obtain ⟨δ, hδ, hb⟩ := scan_mse_le h hstay hrev h0 pairs
  refine ⟨δ, hδ, fun g G hg x hx m => ?_⟩
  rw [path_mse (P := Matrix.of (prodScanKernel π (rungKernel π w q rev) pairs))
    fun x => prodScan_stochastic π (fun _ x => moveKernel_row_sum x) pairs x]
  exact (le_abs_self _).trans (hb g G hg x hx (m + 1))

end Scan

/-! ### The witness -/

/-- **S107's witness.** Under `iidMatrix`, every path of length `m + 1` from `x` has weight
`2^{−m}`. -/
theorem iid_pathWeight (x : Fin 2) {m : ℕ} (ω : Fin (m + 1) → Fin 2) (hω : ω 0 = x) :
    pathWeight iidMatrix x ω = (1 / 2) ^ m := by
  simp [pathWeight, hω, iidMatrix]

end ReversibleJump
