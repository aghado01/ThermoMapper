import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Pi
import Mathlib.Tactic.Ring

/-!
# Path sums of a chain are products of its step matrices

The finite-sum identities behind S24 and S26. A chain on a finite state space `ι` runs through
sites `0, …, n`. Site `s` carries a weight `w s : ι → R` (the prior at `s = 0`, the observation
weights after) and step `s` carries a matrix `M s` (the transition into site `s`). A path
`x : Fin (n + 1) → ι` has weight `∏_s w_s(x_s) · ∏_{s<n} M_{s+1}(x_s, x_{s+1})` (`pathWeight`).

* `sum_pathWeight_mul`: summing the weight against a function `v` of the last state gives the
  forward vector, `Σ_x pathWeight(x)·v(x_n) = Σ_j α_n(j)·v(j)`, where `α_0 = w_0` and
  `α_{s+1}(j) = (Σ_i α_s(i)·M_{s+1}(i, j))·w_{s+1}(j)` (`fwd`).
* `sum_fwd_mul_eq`: the forward vector at `t + L` against `v` equals the forward vector at `t`
  against the backward vector `β`, with `β_{t,0} = v` and
  `β_{t,L+1}(i) = Σ_j M_{t+1}(i, j)·w_{t+1}(j)·β_{t+1,L}(j)` (`bwd`).
* `sum_pathWeight_mul_site`: marking site `t` by `c`,
  `Σ_x pathWeight(x)·c(x_t)·v(x_{t+L}) = Σ_i α_t(i)·c(i)·β_{t,L}(i)`.
  With `c` an indicator this is the smoothing posterior of the state at `t`.
-/

open Finset

namespace HiddenState

variable {ι R : Type*} [Fintype ι] [CommSemiring R]

/-- The weight of a path `x` through sites `0, …, n`. -/
def pathWeight (w : ℕ → ι → R) (M : ℕ → ι → ι → R) (n : ℕ) (x : Fin (n + 1) → ι) : R :=
  (∏ s : Fin (n + 1), w s (x s)) * ∏ s : Fin n, M ((s : ℕ) + 1) (x s.castSucc) (x s.succ)

/-- The forward vector: `α_0 = w_0`, `α_{s+1}(j) = (Σ_i α_s(i)·M_{s+1}(i, j))·w_{s+1}(j)`. -/
def fwd (w : ℕ → ι → R) (M : ℕ → ι → ι → R) : ℕ → ι → R
  | 0 => w 0
  | n + 1 => fun j => (∑ i, fwd w M n i * M (n + 1) i j) * w (n + 1) j

/-- The backward vector from site `t` over `L` further sites, ending in `v`. -/
def bwd (w : ℕ → ι → R) (M : ℕ → ι → ι → R) (v : ι → R) : ℕ → ℕ → ι → R
  | _, 0 => v
  | t, L + 1 => fun i => ∑ j, M (t + 1) i j * w (t + 1) j * bwd w M v (t + 1) L j

/-- The chain seen from site 1: the first step folded into the first site weight. -/
def shiftW (w : ℕ → ι → R) (M : ℕ → ι → ι → R) : ℕ → ι → R
  | 0 => fun j => (∑ i, w 0 i * M 1 i j) * w 1 j
  | k + 1 => w (k + 1 + 1)

theorem fwd_succ_eq_shift (w : ℕ → ι → R) (M : ℕ → ι → ι → R) (n : ℕ) :
    fwd w M (n + 1) = fwd (shiftW w M) (fun k => M (k + 1)) n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    funext j
    change (∑ i, fwd w M (n + 1) i * M (n + 2) i j) * w (n + 2) j =
      (∑ i, fwd (shiftW w M) (fun k => M (k + 1)) n i * M (n + 1 + 1) i j) * shiftW w M (n + 1) j
    rw [ih]
    rfl

/-- Summing out the first state of a path. -/
theorem sum_pathWeight_cons (w : ℕ → ι → R) (M : ℕ → ι → ι → R) (n : ℕ) (y : Fin (n + 1) → ι) :
    ∑ a, pathWeight w M (n + 1) (Fin.cons a y : Fin (n + 2) → ι) =
      pathWeight (shiftW w M) (fun k => M (k + 1)) n y := by
  set K := w 1 (y 0) * (∏ s : Fin n, w ((s : ℕ) + 1 + 1) (y s.succ)) *
    ∏ s : Fin n, M ((s : ℕ) + 1 + 1) (y s.castSucc) (y s.succ)
  have hL : ∀ a, pathWeight w M (n + 1) (Fin.cons a y : Fin (n + 2) → ι) =
      w 0 a * M 1 a (y 0) * K := fun a => by
    unfold pathWeight
    rw [Fin.prod_univ_succ (n := n), Fin.prod_univ_succ (n := n + 1), Fin.prod_univ_succ (n := n)]
    simp only [Fin.cons_zero, Fin.cons_succ, Fin.val_zero, Fin.val_succ, Fin.castSucc_zero,
      ← Fin.succ_castSucc, zero_add, K]
    ring
  have hR : pathWeight (shiftW w M) (fun k => M (k + 1)) n y = (∑ a, w 0 a * M 1 a (y 0)) * K := by
    unfold pathWeight
    rw [Fin.prod_univ_succ (n := n)]
    simp only [shiftW, Fin.val_zero, Fin.val_succ, K]
    ring
  rw [hR, Finset.sum_mul]
  exact Finset.sum_congr rfl fun a _ => hL a

/-- **Path sums are forward products.** `Σ_x pathWeight(x)·v(x_n) = Σ_j α_n(j)·v(j)`. -/
theorem sum_pathWeight_mul (w : ℕ → ι → R) (M : ℕ → ι → ι → R) (n : ℕ) (v : ι → R) :
    ∑ x : Fin (n + 1) → ι, pathWeight w M n x * v (x (Fin.last n)) =
      ∑ j, fwd w M n j * v j := by
  induction n generalizing w M with
  | zero =>
    refine Fintype.sum_equiv (Equiv.funUnique (Fin 1) ι) _ _ fun x => ?_
    simp [pathWeight, fwd]
  | succ n ih =>
    have hcons : ∀ p : ι × (Fin (n + 1) → ι),
        (Fin.consEquiv fun _ : Fin (n + 2) => ι) p = Fin.cons p.1 p.2 := fun _ => rfl
    rw [← (Fin.consEquiv fun _ : Fin (n + 2) => ι).sum_comp, Fintype.sum_prod_type,
      Finset.sum_comm]
    simp only [hcons, ← Fin.succ_last, Fin.cons_succ]
    simp only [← Finset.sum_mul, sum_pathWeight_cons]
    rw [ih, fwd_succ_eq_shift]

/-- **Forward and backward products meet.** `Σ_j α_{t+L}(j)·v(j) = Σ_i α_t(i)·β_{t,L}(i)`. -/
theorem sum_fwd_mul_eq (w : ℕ → ι → R) (M : ℕ → ι → ι → R) (v : ι → R) (t L : ℕ) :
    ∑ j, fwd w M (t + L) j * v j = ∑ i, fwd w M t i * bwd w M v t L i := by
  induction L generalizing t with
  | zero => rfl
  | succ L ih =>
    rw [show t + (L + 1) = t + 1 + L by omega, ih (t + 1)]
    simp only [fwd, bwd, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun k _ => ?_
    ring

/-- Multiply the weight of site `t` by `c`. -/
def markSite (w : ℕ → ι → R) (t : ℕ) (c : ι → R) : ℕ → ι → R :=
  fun s => if s = t then fun a => w s a * c a else w s

omit [Fintype ι] in
theorem pathWeight_markSite (w : ℕ → ι → R) (M : ℕ → ι → ι → R) {n t : ℕ} (ht : t < n + 1)
    (c : ι → R) (x : Fin (n + 1) → ι) :
    pathWeight (markSite w t c) M n x = pathWeight w M n x * c (x ⟨t, ht⟩) := by
  unfold pathWeight
  have hsplit : ∀ s : Fin (n + 1), markSite w t c s (x s) =
      w s (x s) * (if (s : ℕ) = t then c (x s) else 1) := fun s => by
    unfold markSite
    split_ifs <;> simp
  have hc : ∏ s : Fin (n + 1), (if (s : ℕ) = t then c (x s) else 1) = c (x ⟨t, ht⟩) := by
    rw [Finset.prod_eq_single (⟨t, ht⟩ : Fin (n + 1))]
    · exact if_pos rfl
    · intro s _ hs
      exact if_neg fun h => hs (Fin.ext h)
    · intro h
      exact absurd (Finset.mem_univ _) h
  simp only [hsplit, Finset.prod_mul_distrib, hc]
  ring

theorem fwd_congr {w w' : ℕ → ι → R} (M : ℕ → ι → ι → R) {n : ℕ} (h : ∀ s ≤ n, w s = w' s) :
    fwd w M n = fwd w' M n := by
  induction n with
  | zero => exact h 0 le_rfl
  | succ n ih =>
    funext j
    simp only [fwd]
    rw [ih fun s hs => h s (by omega), h (n + 1) le_rfl]

theorem bwd_congr {w w' : ℕ → ι → R} (M : ℕ → ι → ι → R) (v : ι → R) {t L : ℕ}
    (h : ∀ s, t < s → w s = w' s) : bwd w M v t L = bwd w' M v t L := by
  induction L generalizing t with
  | zero => rfl
  | succ L ih =>
    funext i
    simp only [bwd]
    rw [ih fun s hs => h s (by omega), h (t + 1) (by omega)]

theorem fwd_markSite (w : ℕ → ι → R) (M : ℕ → ι → ι → R) (t : ℕ) (c : ι → R) (j : ι) :
    fwd (markSite w t c) M t j = fwd w M t j * c j := by
  cases t with
  | zero => simp [fwd, markSite]
  | succ k =>
    have hk : fwd (markSite w (k + 1) c) M k = fwd w M k :=
      fwd_congr M fun s hs => by simp [markSite, show s ≠ k + 1 by omega]
    have hm : markSite w (k + 1) c (k + 1) = fun a => w (k + 1) a * c a := if_pos rfl
    simp only [fwd, hk, hm]
    ring

theorem bwd_markSite (w : ℕ → ι → R) (M : ℕ → ι → ι → R) (v : ι → R) (t L : ℕ) (c : ι → R) :
    bwd (markSite w t c) M v t L = bwd w M v t L :=
  bwd_congr M v fun s hs => by simp [markSite, show s ≠ t by omega]

/-- **The smoothing identity.** Marking site `t` by `c`,
`Σ_x pathWeight(x)·c(x_t)·v(x_{t+L}) = Σ_i α_t(i)·c(i)·β_{t,L}(i)`. -/
theorem sum_pathWeight_mul_site (w : ℕ → ι → R) (M : ℕ → ι → ι → R) (t L : ℕ) (c v : ι → R) :
    ∑ x : Fin (t + L + 1) → ι,
        pathWeight w M (t + L) x * c (x ⟨t, by omega⟩) * v (x (Fin.last (t + L))) =
      ∑ i, fwd w M t i * c i * bwd w M v t L i := by
  have h := sum_pathWeight_mul (markSite w t c) M (t + L) v
  simp only [pathWeight_markSite w M (show t < t + L + 1 by omega)] at h
  rw [h, sum_fwd_mul_eq]
  simp only [fwd_markSite, bwd_markSite]

#print axioms sum_pathWeight_mul
#print axioms sum_fwd_mul_eq
#print axioms sum_pathWeight_mul_site

end HiddenState
