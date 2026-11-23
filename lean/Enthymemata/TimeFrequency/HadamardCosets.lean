import Enthymemata.TimeFrequency.FourierUncertainty
import Mathlib.Algebra.CharP.Two
import Mathlib.Data.ZMod.Basic

/-!
# Every Hadamard sampling set misses a sparse vector: subgroups and cosets (S44)

Foucart and Rauhut 2013, §12.2 (Proposition 12.7 and the vector in the proof of Theorem 12.8).
On `Γ = (ℤ/2)ⁿ` with `N = 2ⁿ`, `χ_j(t) = (−1)^(j·t)` and `x̂(j) = Σₜ x(t)·χ_j(t)`:

* `perp G` is the annihilator `G⊥ = {λ : χ_λ(g) = 1 for all g ∈ G}`, a subgroup
  (`mem_perp_iff_chi`).
* `had_ind`: the transform of the indicator of `G` is `|G|` times the indicator of `G⊥`.
* `had_had`: `x̂̂ = N·x`. `card_mul_card_perp`: `|G|·|G⊥| = N`. `perp_perp`: `(G⊥)⊥ = G`.
* `coset_kernel`: if `b + H` misses `T`, then `x = χ_b` on `H⊥` (zero elsewhere) is nonzero, has
  exactly `N/|H|` nonzeros, and `x̂` vanishes on `T`.
-/

open Finset

noncomputable section

namespace TimeFrequency.Hadamard

open TimeFrequency.Uncertainty

variable {n : ℕ}

/-- `j·t = Σᵢ jᵢ·tᵢ` in `ZMod 2`. -/
def dot (j t : Fin n → ZMod 2) : ZMod 2 := ∑ i, j i * t i

/-- The character `χ_j(t) = (−1)^(j·t)`. -/
def chi (j t : Fin n → ZMod 2) : ℂ := (-1) ^ (dot j t).val

/-- The Hadamard transform without normalisation, `x̂(j) = Σₜ x(t)·χ_j(t)`. -/
def had (x : (Fin n → ZMod 2) → ℂ) (j : Fin n → ZMod 2) : ℂ := ∑ t, x t * chi j t

theorem dot_comm (j t : Fin n → ZMod 2) : dot j t = dot t j := by
  simp only [dot, mul_comm]

theorem dot_add_right (j t t' : Fin n → ZMod 2) : dot j (t + t') = dot j t + dot j t' := by
  simp only [dot, Pi.add_apply, mul_add, sum_add_distrib]

theorem dot_add_left (j j' t : Fin n → ZMod 2) : dot (j + j') t = dot j t + dot j' t := by
  rw [dot_comm, dot_add_right, dot_comm t, dot_comm t]

theorem dot_zero_left (t : Fin n → ZMod 2) : dot 0 t = 0 := by simp [dot]

theorem dot_zero_right (t : Fin n → ZMod 2) : dot t 0 = 0 := by simp [dot]

theorem dot_single (w : Fin n → ZMod 2) (i : Fin n) : dot w (Pi.single i 1) = w i := by
  simp [dot, Pi.single_apply]

theorem zmod_two_cases (a : ZMod 2) : a = 0 ∨ a = 1 := by
  revert a
  decide

theorem neg_one_pow_val_add (a b : ZMod 2) :
    (-1 : ℂ) ^ (a + b).val = (-1) ^ a.val * (-1) ^ b.val := by
  rw [ZMod.val_add, ← pow_add, ← neg_one_pow_eq_pow_mod_two]

theorem chi_add_right (j t t' : Fin n → ZMod 2) : chi j (t + t') = chi j t * chi j t' := by
  simp only [chi, dot_add_right, neg_one_pow_val_add]

theorem chi_add_left (j j' t : Fin n → ZMod 2) : chi (j + j') t = chi j t * chi j' t := by
  simp only [chi, dot_add_left, neg_one_pow_val_add]

theorem chi_comm (j t : Fin n → ZMod 2) : chi j t = chi t j := by
  rw [chi, chi, dot_comm]

theorem chi_zero_right (j : Fin n → ZMod 2) : chi j 0 = 1 := by
  simp [chi, dot_zero_right]

theorem chi_zero_left (t : Fin n → ZMod 2) : chi 0 t = 1 := by
  simp [chi, dot_zero_left]

theorem chi_eq_one_iff (j t : Fin n → ZMod 2) : chi j t = 1 ↔ dot j t = 0 := by
  unfold chi
  rcases zmod_two_cases (dot j t) with h | h <;> rw [h]
  · simp
  · have : (1 : ZMod 2).val = 1 := rfl
    rw [this]
    norm_num

theorem chi_of_ne_one {j t : Fin n → ZMod 2} (h : chi j t ≠ 1) : chi j t = -1 := by
  unfold chi at h ⊢
  rcases zmod_two_cases (dot j t) with e | e <;> rw [e] at h ⊢
  · simp at h
  · have : (1 : ZMod 2).val = 1 := rfl
    rw [this]
    norm_num

theorem chi_ne_zero (j t : Fin n → ZMod 2) : chi j t ≠ 0 := by
  unfold chi
  exact pow_ne_zero _ (by norm_num)

theorem add_self_zero (t : Fin n → ZMod 2) : t + t = 0 := by
  funext i
  exact CharTwo.add_self_eq_zero (t i)

theorem eq_of_add_eq_zero {t u : Fin n → ZMod 2} (h : t + u = 0) : t = u := by
  have := congrArg (· + u) h
  simpa [add_assoc, add_self_zero] using this

/-- The annihilator `G⊥ = {λ : λ·g = 0 for all g ∈ G}`. -/
def perp (G : AddSubgroup (Fin n → ZMod 2)) : AddSubgroup (Fin n → ZMod 2) where
  carrier := {l | ∀ g ∈ G, dot l g = 0}
  zero_mem' := fun g _ => dot_zero_left g
  add_mem' := fun ha hb g hg => by rw [dot_add_left, ha g hg, hb g hg, add_zero]
  neg_mem' := fun {a} ha g hg => by
    have : -a = a := by
      funext i
      exact CharTwo.neg_eq (a i)
    rw [this]
    exact ha g hg

theorem mem_perp (G : AddSubgroup (Fin n → ZMod 2)) (l : Fin n → ZMod 2) :
    l ∈ perp G ↔ ∀ g ∈ G, dot l g = 0 := Iff.rfl

/-- **S44, the posed annihilator.** `λ ∈ G⊥` iff `χ_λ(g) = 1` for all `g ∈ G`. -/
theorem mem_perp_iff_chi (G : AddSubgroup (Fin n → ZMod 2)) (l : Fin n → ZMod 2) :
    l ∈ perp G ↔ ∀ g ∈ G, chi l g = 1 := by
  simp only [mem_perp, chi_eq_one_iff]

open Classical in
/-- The number of elements of a subgroup. -/
def size (G : AddSubgroup (Fin n → ZMod 2)) : ℕ := #{t | t ∈ G}

open Classical in
/-- The indicator of a subgroup. -/
def ind (G : AddSubgroup (Fin n → ZMod 2)) (t : Fin n → ZMod 2) : ℂ := if t ∈ G then 1 else 0

open Classical in
/-- The character sum over a subgroup: `|G|` on `G⊥`, zero off it. -/
theorem sum_chi_subgroup (G : AddSubgroup (Fin n → ZMod 2)) (l : Fin n → ZMod 2) :
    ∑ g ∈ univ.filter (· ∈ G), chi l g = if l ∈ perp G then (size G : ℂ) else 0 := by
  split_ifs with hl
  · rw [sum_congr rfl fun g hg => (chi_eq_one_iff l g).2 (hl g (mem_filter.1 hg).2), sum_const,
      nsmul_eq_mul, mul_one, size]
  · obtain ⟨g0, hg0, hne⟩ : ∃ g0 ∈ G, chi l g0 ≠ 1 := by
      by_contra h
      exact hl ((mem_perp_iff_chi G l).2 fun g hg => by
        by_contra hne
        exact h ⟨g, hg, hne⟩)
    have hm := chi_of_ne_one hne
    set S := ∑ g ∈ univ.filter (· ∈ G), chi l g with hS
    have hshift : S = ∑ g ∈ univ.filter (· ∈ G), chi l (g + g0) := by
      refine sum_nbij' (· + g0) (· + g0) ?_ ?_ ?_ ?_ ?_
      · intro g hg
        simp only [mem_filter, mem_univ, true_and] at hg ⊢
        exact G.add_mem hg hg0
      · intro g hg
        simp only [mem_filter, mem_univ, true_and] at hg ⊢
        exact G.add_mem hg hg0
      · intro g _
        simp [add_assoc, add_self_zero]
      · intro g _
        simp [add_assoc, add_self_zero]
      · intro g _
        simp [add_assoc, add_self_zero]
    have h2 : S = -S :=
      calc S = ∑ g ∈ univ.filter (· ∈ G), chi l (g + g0) := hshift
        _ = ∑ g ∈ univ.filter (· ∈ G), -chi l g := by
          simp only [chi_add_right, hm, mul_neg, mul_one]
        _ = -S := by rw [sum_neg_distrib]
    linear_combination h2 / 2

open Classical in
/-- **S44, the transform of a subgroup's indicator** is `|G|` times the indicator of `G⊥`. -/
theorem had_ind (G : AddSubgroup (Fin n → ZMod 2)) :
    had (ind G) = fun l => (size G : ℂ) * ind (perp G) l := by
  funext l
  rw [had]
  have : ∑ t, ind G t * chi l t = ∑ g ∈ univ.filter (· ∈ G), chi l g := by
    rw [sum_filter]
    refine sum_congr rfl fun t _ => ?_
    simp only [ind]
    split_ifs <;> simp
  rw [this, sum_chi_subgroup, ind]
  split_ifs <;> simp

theorem card_univ_cube : Fintype.card (Fin n → ZMod 2) = 2 ^ n := by
  simp [ZMod.card]

open Classical in
/-- Orthogonality: `Σ_j χ_j(w) = N·[w = 0]`. -/
theorem sum_chi (w : Fin n → ZMod 2) :
    ∑ j, chi j w = if w = 0 then ((2 ^ n : ℕ) : ℂ) else 0 := by
  have h := sum_chi_subgroup ⊤ w
  simp only [AddSubgroup.mem_top, filter_true_of_mem, implies_true] at h
  simp_rw [chi_comm _ w]
  rw [h]
  have hperp : w ∈ perp ⊤ ↔ w = 0 := by
    refine ⟨fun hw => ?_, fun hw => hw ▸ (perp ⊤).zero_mem⟩
    funext i
    rw [← dot_single w i]
    exact hw _ (AddSubgroup.mem_top _)
  have hsize : size (⊤ : AddSubgroup (Fin n → ZMod 2)) = 2 ^ n := by
    simp only [size, AddSubgroup.mem_top, filter_true_of_mem, implies_true, card_univ,
      card_univ_cube]
  simp only [hperp, hsize]

/-- **S44, inversion.** `x̂̂ = N·x`. -/
theorem had_had (x : (Fin n → ZMod 2) → ℂ) (u : Fin n → ZMod 2) :
    had (had x) u = ((2 ^ n : ℕ) : ℂ) * x u := by
  simp only [had, sum_mul]
  rw [sum_comm]
  have : ∀ t, ∑ j, x t * chi j t * chi u j = x t * ∑ j, chi j (t + u) := by
    intro t
    rw [mul_sum]
    refine sum_congr rfl fun j _ => ?_
    rw [chi_comm u j, chi_add_right, mul_assoc]
  simp only [this, sum_chi]
  rw [sum_eq_single u]
  · rw [if_pos (add_self_zero u), mul_comm]
  · intro t _ htu
    rw [if_neg (fun h => htu (eq_of_add_eq_zero h)), mul_zero]
  · simp

theorem had_smul (c : ℂ) (x : (Fin n → ZMod 2) → ℂ) :
    had (fun t => c * x t) = fun j => c * had x j := by
  funext j
  simp only [had, mul_sum, mul_assoc]

open Classical in
/-- **S44, sizes and the double annihilator.** `|G|·|G⊥| = N` and `(G⊥)⊥ = G`. -/
theorem card_mul_card_perp (G : AddSubgroup (Fin n → ZMod 2)) :
    size G * size (perp G) = 2 ^ n ∧ perp (perp G) = G := by
  have key : ∀ u, ((2 ^ n : ℕ) : ℂ) * ind G u =
      (size G : ℂ) * (size (perp G) : ℂ) * ind (perp (perp G)) u := by
    intro u
    have e := had_had (ind G) u
    simp only [had_ind, had_smul] at e
    linear_combination -e
  have h0 := key 0
  simp only [ind, G.zero_mem, (perp (perp G)).zero_mem, if_true, mul_one] at h0
  have hc : size G * size (perp G) = 2 ^ n := by exact_mod_cast h0.symm
  refine ⟨hc, ?_⟩
  ext u
  have hu := key u
  rw [← h0] at hu
  have hN : ((2 ^ n : ℕ) : ℂ) ≠ 0 := by exact_mod_cast (pow_pos two_pos n).ne'
  have := mul_left_cancel₀ hN hu
  simp only [ind] at this
  constructor
  · intro h
    by_contra hG
    rw [if_neg hG, if_pos h] at this
    exact one_ne_zero this.symm
  · intro h
    by_contra hG
    rw [if_pos h, if_neg hG] at this
    exact one_ne_zero this

open Classical in
/-- The kernel vector of a coset: `χ_b` on `H⊥`, zero elsewhere. -/
def cosetVec (H : AddSubgroup (Fin n → ZMod 2)) (b : Fin n → ZMod 2) (k : Fin n → ZMod 2) : ℂ :=
  if k ∈ perp H then chi b k else 0

open Classical in
theorem had_cosetVec (H : AddSubgroup (Fin n → ZMod 2)) (b j : Fin n → ZMod 2) :
    had (cosetVec H b) j = if b + j ∈ H then (size (perp H) : ℂ) else 0 := by
  have h := sum_chi_subgroup (perp H) (b + j)
  rw [(card_mul_card_perp H).2] at h
  rw [← h, had, sum_filter]
  refine sum_congr rfl fun k _ => ?_
  simp only [cosetVec]
  split_ifs
  · rw [chi_add_left]
  · rw [zero_mul]

open Classical in
/-- **S44, the kernel vector of a coset.** If `b + H` misses `T`, the vector `χ_b·1_{H⊥}` is
nonzero, has exactly `N/|H|` nonzeros, and its transform vanishes on `T`. -/
theorem coset_kernel (T : Finset (Fin n → ZMod 2)) (H : AddSubgroup (Fin n → ZMod 2))
    (b : Fin n → ZMod 2) (hT : ∀ h ∈ H, b + h ∉ T) :
    cosetVec H b ≠ 0 ∧ l0 (cosetVec H b) = size (perp H) ∧ size (perp H) = 2 ^ n / size H ∧
      ∀ j ∈ T, had (cosetVec H b) j = 0 := by
  have hsz := (card_mul_card_perp H).1
  have hpos : 0 < size H := by
    unfold size
    exact card_pos.2 ⟨0, by simp [H.zero_mem]⟩
  refine ⟨fun h => ?_, ?_, ?_, fun j hj => ?_⟩
  · have := congrFun h 0
    simp only [cosetVec, (perp H).zero_mem, if_true, chi_zero_right, Pi.zero_apply] at this
    exact one_ne_zero this
  · unfold l0 size
    congr 1
    ext k
    simp only [mem_filter, mem_univ, true_and, cosetVec]
    split_ifs with hk
    · exact ⟨fun _ => hk, fun _ => chi_ne_zero b k⟩
    · simp [hk]
  · rw [← hsz, Nat.mul_div_cancel_left _ hpos]
  · have hnot : b + j ∉ H := by
      intro hbj
      have e : b + (b + j) = j := by rw [← add_assoc, add_self_zero, zero_add]
      have := hT _ hbj
      rw [e] at this
      exact this hj
    rw [had_cosetVec, if_neg hnot]

/-- Witness for the coset bullet: in `(ℤ/2)²`, `H = {0}` and `b = 0` with `T` the three nonzero
frequencies; the kernel vector is `χ_0 = 1` on all of `Γ`, with four nonzeros. -/
theorem coset_witness :
    let T : Finset (Fin 2 → ZMod 2) := univ.erase 0
    ∀ h ∈ (⊥ : AddSubgroup (Fin 2 → ZMod 2)), (0 : Fin 2 → ZMod 2) + h ∉ T := by
  intro T h hh
  rw [AddSubgroup.mem_bot] at hh
  simp [T, hh]

#print axioms mem_perp_iff_chi
#print axioms sum_chi_subgroup
#print axioms had_ind
#print axioms had_had
#print axioms card_mul_card_perp
#print axioms coset_kernel
#print axioms coset_witness

end TimeFrequency.Hadamard
