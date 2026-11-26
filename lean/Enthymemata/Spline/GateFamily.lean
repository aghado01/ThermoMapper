import Enthymemata.Spline.KnotInsertion
import Enthymemata.ReversibleJump.Irreducible

/-!
# The gate's family is closed under subsets (the seam between S95 and S97)

S95d removes knots from sequences indexed by `ℕ`, and S97's `ReachHyp.down` asks a family of finite
sets to be closed under subsets. This module joins them, as the supervising session asked with
S99: for a finite set of distinct candidate locations inside `(lo, hi)`, with the clamped sequence
built from a subset in increasing order (`knotSeq`), the family of subsets that pass the gate at
level `c` (`gateFamily`) is `DownClosed`.

* `knotSeq_clamped`, `knotSeq_distinct`: the sequence is clamped with distinct interior knots.
* `removeAt_knotSeq`: removing the `i`-th smallest location is removing the knot at index `m + i`.
* `gate_erase`, `gateFamily_downClosed`.
-/

open Set Finset

namespace Spline

/-- The clamped knot sequence of order `m` on `[lo, hi]` with the interior knots `ξ` in increasing
order. -/
noncomputable def knotSeq (lo hi : ℝ) (m : ℕ) (ξ : Finset ℝ) (k : ℕ) : ℝ :=
  if k < m then lo else if h : k - m < ξ.card then ξ.orderEmbOfFin rfl ⟨k - m, h⟩ else hi

variable {lo hi : ℝ} {m : ℕ} {ξ : Finset ℝ}

theorem knotSeq_of_lt {k : ℕ} (hk : k < m) : knotSeq lo hi m ξ k = lo := if_pos hk

theorem knotSeq_of_mem {k : ℕ} (h1 : m ≤ k) (h2 : k - m < ξ.card) :
    knotSeq lo hi m ξ k = ξ.orderEmbOfFin rfl ⟨k - m, h2⟩ := by
  unfold knotSeq; rw [if_neg (by omega), dif_pos h2]

theorem knotSeq_of_ge {k : ℕ} (h : m + ξ.card ≤ k) : knotSeq lo hi m ξ k = hi := by
  unfold knotSeq; rw [if_neg (by omega), dif_neg (by omega)]

/-- The sequence is clamped. -/
theorem knotSeq_clamped (hm : 1 ≤ m) (hlh : lo < hi) (hξ : ∀ z ∈ ξ, z ∈ Ioo lo hi) :
    ClampedKnots (knotSeq lo hi m ξ) m (m + ξ.card) lo hi where
  mono a b hab := by
    have hmem : ∀ j, ξ.orderEmbOfFin rfl j ∈ Ioo lo hi := fun j =>
      hξ _ (ξ.orderEmbOfFin_mem rfl j)
    rcases lt_or_ge a m with ha | ha
    · rw [knotSeq_of_lt ha]
      rcases lt_or_ge b m with hb | hb
      · rw [knotSeq_of_lt hb]
      rcases lt_or_ge (b - m) ξ.card with hb' | hb'
      · rw [knotSeq_of_mem hb hb']; exact (hmem _).1.le
      · rw [knotSeq_of_ge (by omega)]; exact hlh.le
    rcases lt_or_ge (a - m) ξ.card with ha' | ha'
    · rw [knotSeq_of_mem ha ha']
      rcases lt_or_ge (b - m) ξ.card with hb' | hb'
      · rw [knotSeq_of_mem (by omega) hb']
        exact (ξ.orderEmbOfFin rfl).monotone (Fin.mk_le_mk.2 (by omega))
      · rw [knotSeq_of_ge (by omega)]; exact (hmem _).2.le
    · rw [knotSeq_of_ge (by omega), knotSeq_of_ge (by omega)]
  order_pos := hm
  order_le := by omega
  lo_lt_hi := hlh
  low k hk := knotSeq_of_lt hk
  high k hk := knotSeq_of_ge hk
  inner k h1 h2 := by
    rw [knotSeq_of_mem h1 (by omega)]
    exact hξ _ (ξ.orderEmbOfFin_mem rfl _)

/-- Its interior knots are distinct. -/
theorem knotSeq_distinct : DistinctInterior (knotSeq lo hi m ξ) m (m + ξ.card - 1) := by
  intro k h1 h2
  rw [knotSeq_of_mem h1 (by omega), knotSeq_of_mem (by omega) (by omega)]
  exact (ξ.orderEmbOfFin rfl).strictMono (Fin.mk_lt_mk.2 (by omega))

/-- The `j`-th smallest of `ξ` without its `i`-th smallest. -/
theorem orderEmbOfFin_erase (i : Fin ξ.card) (j : Fin (ξ.erase (ξ.orderEmbOfFin rfl i)).card) :
    (ξ.erase (ξ.orderEmbOfFin rfl i)).orderEmbOfFin rfl j =
      ξ.orderEmbOfFin rfl (if (j : ℕ) < i then ⟨j, by
        have := card_erase_of_mem (ξ.orderEmbOfFin_mem rfl i); omega⟩ else ⟨j + 1, by
        have := card_erase_of_mem (ξ.orderEmbOfFin_mem rfl i); omega⟩) := by
  have hc := card_erase_of_mem (ξ.orderEmbOfFin_mem rfl i)
  set g : Fin (ξ.erase (ξ.orderEmbOfFin rfl i)).card → ℝ := fun j =>
    ξ.orderEmbOfFin rfl (if (j : ℕ) < i then ⟨j, by omega⟩ else ⟨j + 1, by omega⟩) with hg
  have hgs : ∀ j, g j ∈ ξ.erase (ξ.orderEmbOfFin rfl i) := fun j => by
    refine mem_erase.2 ⟨fun he => ?_, ξ.orderEmbOfFin_mem rfl _⟩
    have := (ξ.orderEmbOfFin rfl).injective he
    split_ifs at this with h
    · exact absurd (congrArg Fin.val this) (by simp; omega)
    · exact absurd (congrArg Fin.val this) (by simp; omega)
  have hmono : StrictMono g := fun a b hab => by
    simp only [hg]
    refine (ξ.orderEmbOfFin rfl).strictMono ?_
    have hab' : (a : ℕ) < b := hab
    split_ifs <;> exact Fin.mk_lt_mk.2 (by omega)
  have := orderEmbOfFin_unique rfl hgs hmono
  exact (congrFun this j).symm

/-- Removing the `i`-th smallest location is removing the knot at index `m + i`. -/
theorem removeAt_knotSeq (i : Fin ξ.card) :
    removeAt (knotSeq lo hi m ξ) (m + i) =
      knotSeq lo hi m (ξ.erase (ξ.orderEmbOfFin rfl i)) := by
  have hc := card_erase_of_mem (ξ.orderEmbOfFin_mem rfl i)
  funext k
  unfold removeAt
  rcases lt_or_ge k m with hk | hk
  · rw [if_pos (by omega), knotSeq_of_lt hk, knotSeq_of_lt hk]
  split_ifs with h
  · rw [knotSeq_of_mem hk (by omega), knotSeq_of_mem hk (by omega), orderEmbOfFin_erase,
      if_pos (by simp; omega)]
  · rcases lt_or_ge (k + 1 - m) ξ.card with h' | h'
    · rw [knotSeq_of_mem (by omega) h', knotSeq_of_mem hk (by omega), orderEmbOfFin_erase,
        if_neg (by simp; omega)]
      congr 1
      exact Fin.ext (by simp; omega)
    · rw [knotSeq_of_ge (by omega), knotSeq_of_ge (by omega)]

/-- **One location removed.** If the configuration `ξ` passes the gate, so does `ξ` without `z`. -/
theorem gate_erase {ι : Type*} (s : Finset ι) (hm : 1 ≤ m) (hlh : lo < hi)
    (hξ : ∀ z ∈ ξ, z ∈ Ioo lo hi) {x w : ι → ℝ} (hw : ∀ i ∈ s, 0 ≤ w i) {c : ℝ} {z : ℝ}
    (hz : z ∈ ξ) (hg : Gate s (knotSeq lo hi m ξ) m (m + ξ.card) x w c) :
    Gate s (knotSeq lo hi m (ξ.erase z)) m (m + (ξ.erase z).card) x w c := by
  obtain ⟨i, rfl⟩ : ∃ i, ξ.orderEmbOfFin rfl i = z := by
    have := ξ.range_orderEmbOfFin rfl
    rw [Set.ext_iff] at this
    exact (this z).2 hz
  have hcard : 1 ≤ ξ.card := i.pos
  have hc := card_erase_of_mem (ξ.orderEmbOfFin_mem rfl i)
  have hcl := knotSeq_clamped (lo := lo) (hi := hi) hm hlh hξ
  rw [show m + ξ.card = (m + ξ.card - 1) + 1 by omega] at hcl hg
  obtain ⟨-, -, hrg⟩ := gate_removeAt s hcl knotSeq_distinct (p := m + i) (by omega)
    (by have := i.2; omega) hw hg
  rw [removeAt_knotSeq] at hrg
  rw [hc, show m + (ξ.card - 1) = m + ξ.card - 1 by omega]
  exact hrg

/-- The configurations of candidate locations that pass the gate at level `c`. -/
def gateFamily (cands : Finset ℝ) (lo hi : ℝ) (m : ℕ) {ι : Type*} (s : Finset ι)
    (x w : ι → ℝ) (c : ℝ) : Set (Finset ℝ) :=
  {ξ | ξ ⊆ cands ∧ Gate s (knotSeq lo hi m ξ) m (m + ξ.card) x w c}

/-- **The seam.** For candidate locations inside `(lo, hi)`, nonnegative weights and order
`m ≥ 1`, the family of subsets that pass the gate is closed under subsets, so it meets
`ReachHyp.down`. -/
theorem gateFamily_downClosed {cands : Finset ℝ} (hm : 1 ≤ m) (hlh : lo < hi)
    (hcands : ∀ z ∈ cands, z ∈ Ioo lo hi) {ι : Type*} {s : Finset ι} {x w : ι → ℝ}
    (hw : ∀ i ∈ s, 0 ≤ w i) {c : ℝ} :
    ReversibleJump.DownClosed (gateFamily cands lo hi m s x w c) := by
  intro ξ hξ η hηξ
  obtain ⟨hξc, hξg⟩ := hξ
  suffices key : ∀ (k : ℕ) (ξ : Finset ℝ), (ξ \ η).card = k → η ⊆ ξ → ξ ⊆ cands →
      Gate s (knotSeq lo hi m ξ) m (m + ξ.card) x w c →
      Gate s (knotSeq lo hi m η) m (m + η.card) x w c from
    ⟨hηξ.trans hξc, key _ ξ rfl hηξ hξc hξg⟩
  intro k
  induction k with
  | zero =>
    intro ξ hk hηξ _ hg
    have : ξ = η := Subset.antisymm (fun a ha => by
      by_contra hna
      have : a ∈ ξ \ η := mem_sdiff.2 ⟨ha, hna⟩
      rw [card_eq_zero.1 hk] at this
      exact absurd this (notMem_empty a)) hηξ
    rwa [← this]
  | succ k ih =>
    intro ξ hk hηξ hξc hg
    obtain ⟨z, hz⟩ : (ξ \ η).Nonempty := card_pos.1 (by omega)
    obtain ⟨hzξ, hzη⟩ := mem_sdiff.1 hz
    refine ih (ξ.erase z) ?_ (fun a ha => mem_erase.2 ⟨fun h => hzη (h ▸ ha), hηξ ha⟩)
      ((erase_subset z ξ).trans hξc)
      (gate_erase s hm hlh (fun a ha => hcands a (hξc ha)) hw hzξ hg)
    have : (ξ.erase z) \ η = (ξ \ η).erase z := by
      ext a; simp only [Finset.mem_sdiff, Finset.mem_erase]; tauto
    rw [this, card_erase_of_mem hz, hk]; rfl

end Spline
