import Lemmas.IntervalDecomposition
import Mathlib.Data.Real.Basic
import Mathlib.Data.Prod.Lex
import Mathlib.Topology.Instances.Real.Lemmas

/-!
# The path filtration of a value list, and its barcode (S68, S69, S74)

Statements S68, S69 and S74 of `issues/lean/peak-prominence-statements-brief.md`, on the verified
persistence foundation (`Lemmas/RelativePersistence.lean`, `RelativeHomology.lean`,
`IntervalDecomposition.lean`), which is imported and not edited.

* `PathOrder n`: a linear order on the cells of the path on `n + 1` vertices (the vertices and the
  edges `{j, j + 1}`) in which each edge comes after both of its ends. `filtration` is the path as a
  `SimplicialFiltration` in that order, and `complex` its ℤ/2 chain complex.
* `graded`: an explicit reduction of the boundary. The column of an edge `j` adds the edges
  strictly between `left j` and `right j`, the oldest vertices of the two runs that `j` joins, so
  the reduced column is `left j + right j`.
* `isLow_iff` (the elder rule): for any reduction of the boundary, the bars are the pairs
  (`younger j`, `j`), where `younger j` is the later of `left j` and `right j`; vertices outside
  them never die. `survivor_iff`: exactly one vertex never dies, the oldest.
-/

open RelativePersistence Finset Topology

namespace PathPersistence

/-- The cells of the path on `n + 1` vertices: the vertices, and the edges `{j, j + 1}`. -/
abbrev Cell (n : ℕ) := Fin (n + 1) ⊕ Fin n

/-- The vertices of a cell. -/
def Cell.verts {n : ℕ} : Cell n → Finset (Fin (n + 1))
  | Sum.inl v => {v}
  | Sum.inr j => {j.castSucc, j.succ}

theorem Cell.mem_verts_inl {n : ℕ} {v w : Fin (n + 1)} :
    v ∈ Cell.verts (Sum.inl w : Cell n) ↔ v = w :=
  Finset.mem_singleton

theorem Cell.mem_verts_inr {n : ℕ} {v : Fin (n + 1)} {k : Fin n} :
    v ∈ Cell.verts (Sum.inr k : Cell n) ↔ v = k.castSucc ∨ v = k.succ := by
  simp [Cell.verts]

theorem castSucc_ne_succ {n : ℕ} (k : Fin n) : k.castSucc ≠ k.succ :=
  (Fin.castSucc_lt_succ (i := k)).ne

/-- A filtration order on the path: a linear order on the cells in which each edge comes after
both of its ends. -/
structure PathOrder (n : ℕ) where
  /-- The order. -/
  ord : LinearOrder (Cell n)
  left_lt : ∀ j : Fin n, ord.lt (Sum.inl j.castSucc) (Sum.inr j)
  right_lt : ∀ j : Fin n, ord.lt (Sum.inl j.succ) (Sum.inr j)

namespace PathOrder

variable {n : ℕ} (O : PathOrder n)

/-- The cells, in the order `O`. -/
def Index (_ : PathOrder n) : Type := Cell n

instance : LinearOrder O.Index := O.ord

instance : Fintype O.Index := inferInstanceAs (Fintype (Cell n))

/-- The vertex `v` as a cell. -/
def vtx (v : Fin (n + 1)) : O.Index := Sum.inl v

/-- The edge `{j, j + 1}` as a cell. -/
def edg (j : Fin n) : O.Index := Sum.inr j

theorem vtx_castSucc_lt (j : Fin n) : O.vtx j.castSucc < O.edg j := O.left_lt j

theorem vtx_succ_lt (j : Fin n) : O.vtx j.succ < O.edg j := O.right_lt j

theorem vtx_injective : Function.Injective O.vtx := fun _ _ h => Sum.inl_injective h

theorem edg_injective : Function.Injective O.edg := fun _ _ h => Sum.inr_injective h

theorem vtx_ne_edg (v : Fin (n + 1)) (j : Fin n) : O.vtx v ≠ O.edg j := Sum.inl_ne_inr

theorem sum_index {M : Type*} [AddCommMonoid M] (g : O.Index → M) :
    ∑ c, g c = ∑ v, g (O.vtx v) + ∑ j, g (O.edg j) :=
  Fintype.sum_sum_type g

/-! ### The filtration -/

/-- The path as a simplicial filtration in the order `O`. -/
def filtration : SimplicialFiltration O.Index (Fin (n + 1)) where
  cell := Cell.verts
  injective := by
    have key : ∀ (v : Fin (n + 1)) (k : Fin n),
        Cell.verts (Sum.inl v : Cell n) ≠ Cell.verts (Sum.inr k : Cell n) := fun v k h => by
      have h1 : k.castSucc ∈ Cell.verts (Sum.inl v : Cell n) :=
        h ▸ Cell.mem_verts_inr.2 (Or.inl rfl)
      have h2 : k.succ ∈ Cell.verts (Sum.inl v : Cell n) := h ▸ Cell.mem_verts_inr.2 (Or.inr rfl)
      rw [Cell.mem_verts_inl] at h1 h2
      exact castSucc_ne_succ k (h1.trans h2.symm)
    intro a b h
    change Cell n at a b
    rcases a with v | j <;> rcases b with w | k
    · have := Cell.mem_verts_inl.1
        (h ▸ Cell.mem_verts_inl.2 rfl : v ∈ Cell.verts (Sum.inl w : Cell n))
      rw [this]
    · exact absurd h (key v k)
    · exact absurd h.symm (key w j)
    · have h1 := Cell.mem_verts_inr.1 (h ▸ Cell.mem_verts_inr.2 (Or.inl rfl) :
        j.castSucc ∈ Cell.verts (Sum.inr k : Cell n))
      have h2 := Cell.mem_verts_inr.1 (h.symm ▸ Cell.mem_verts_inr.2 (Or.inl rfl) :
        k.castSucc ∈ Cell.verts (Sum.inr j : Cell n))
      simp only [Fin.ext_iff, Fin.val_castSucc, Fin.val_succ] at h1 h2
      have : j = k := Fin.ext (by omega)
      rw [this]
  nonempty := by
    intro a
    change Cell n at a
    rcases a with v | k
    · exact ⟨v, Cell.mem_verts_inl.2 rfl⟩
    · exact ⟨k.castSucc, Cell.mem_verts_inr.2 (Or.inl rfl)⟩
  face := by
    intro c s hs hss
    change Cell n at c
    rcases c with v | k
    · exact absurd (Finset.ssubset_singleton_iff.1 hss) hs.ne_empty
    · obtain ⟨x, hx⟩ := hs
      have hxk := Cell.mem_verts_inr.1 (hss.1 hx)
      have hsx : s = {x} := by
        refine Finset.eq_singleton_iff_unique_mem.2 ⟨hx, fun y hy => ?_⟩
        by_contra hyx
        have hyk := Cell.mem_verts_inr.1 (hss.1 hy)
        refine hss.2 fun z hz => ?_
        have hzk := Cell.mem_verts_inr.1 hz
        rcases hxk with rfl | rfl <;> rcases hyk with rfl | rfl <;> rcases hzk with rfl | rfl <;>
          first | assumption | exact absurd rfl hyx
      refine ⟨O.vtx x, hsx.symm, ?_⟩
      rcases hxk with rfl | rfl
      · exact O.vtx_castSucc_lt k
      · exact O.vtx_succ_lt k

/-- The path's ℤ/2 chain complex in the order `O`. -/
def complex : FilteredComplex O.Index (ZMod 2) := O.filtration.toComplex

theorem card_verts_vtx (v : Fin (n + 1)) : (O.filtration.cell (O.vtx v)).card = 1 :=
  Finset.card_singleton v

theorem card_verts_edg (k : Fin n) : (O.filtration.cell (O.edg k)).card = 2 :=
  Finset.card_pair (castSucc_ne_succ k)

theorem boundary_vtx_edg (v : Fin (n + 1)) (k : Fin n) :
    O.complex.boundary (O.vtx v) (O.edg k) = if v = k.castSucc ∨ v = k.succ then 1 else 0 := by
  change O.filtration.boundary (O.vtx v) (O.edg k) = _
  unfold SimplicialFiltration.boundary
  rw [O.card_verts_vtx, O.card_verts_edg]
  by_cases hv : v = k.castSucc ∨ v = k.succ
  · rw [if_pos hv, if_pos]
    refine ⟨Finset.ssubset_iff_subset_ne.2 ⟨?_, ?_⟩, rfl⟩
    · exact Finset.singleton_subset_iff.2 (Cell.mem_verts_inr.2 hv)
    · intro h
      have := congrArg Finset.card h
      rw [O.card_verts_vtx, O.card_verts_edg] at this
      exact absurd this (by norm_num)
  · rw [if_neg hv, if_neg]
    rintro ⟨h, -⟩
    exact hv (Cell.mem_verts_inr.1 (h.1 (Finset.mem_singleton_self v)))

theorem boundary_edg (k : Fin n) (c : O.Index) : O.complex.boundary (O.edg k) c = 0 := by
  change O.filtration.boundary (O.edg k) c = 0
  unfold SimplicialFiltration.boundary
  rw [if_neg]
  rintro ⟨-, h⟩
  rw [O.card_verts_edg] at h
  change Cell n at c
  rcases c with v | j
  · exact absurd (h.trans (O.card_verts_vtx v)) (by norm_num)
  · exact absurd (h.trans (O.card_verts_edg j)) (by norm_num)

theorem boundary_vtx_vtx (c : O.Index) (w : Fin (n + 1)) :
    O.complex.boundary c (O.vtx w) = 0 := by
  change O.filtration.boundary c (O.vtx w) = 0
  unfold SimplicialFiltration.boundary
  rw [if_neg]
  rintro ⟨-, h⟩
  rw [O.card_verts_vtx] at h
  have := (O.filtration.nonempty c).card_pos
  omega

theorem deg_vtx (v : Fin (n + 1)) : O.complex.deg (O.vtx v) = 0 := by
  change (O.filtration.cell (O.vtx v)).card - 1 = 0
  rw [O.card_verts_vtx]

theorem deg_edg (k : Fin n) : O.complex.deg (O.edg k) = 1 := by
  change (O.filtration.cell (O.edg k)).card - 1 = 1
  rw [O.card_verts_edg]

/-! ### The runs an edge joins -/

/-- `ℓ` starts a left run of the edge `j`: every edge from `ℓ` up to `j`, excluded, comes before
`j`. -/
def LeftRun (j : Fin n) (ℓ : ℕ) : Prop :=
  ℓ ≤ j ∧ ∀ k : Fin n, ℓ ≤ (k : ℕ) → (k : ℕ) < j → O.edg k < O.edg j

theorem leftRun_self (j : Fin n) : O.LeftRun j j :=
  ⟨le_rfl, fun _ h1 h2 => absurd h2 (not_lt.2 h1)⟩

open Classical in
/-- The first vertex of the left run of `j`. -/
noncomputable def lo (j : Fin n) : ℕ := Nat.find (⟨j, O.leftRun_self j⟩ : ∃ ℓ, O.LeftRun j ℓ)

theorem lo_spec (j : Fin n) : O.LeftRun j (O.lo j) := by
  classical exact Nat.find_spec (⟨j, O.leftRun_self j⟩ : ∃ ℓ, O.LeftRun j ℓ)

theorem lo_min {j : Fin n} {ℓ : ℕ} (h : O.LeftRun j ℓ) : O.lo j ≤ ℓ := by
  classical exact Nat.find_min' (⟨j, O.leftRun_self j⟩ : ∃ ℓ, O.LeftRun j ℓ) h

/-- `ρ` ends a right run of the edge `j`: every edge from `j + 1` up to `ρ`, excluded, comes
before `j`. -/
def RightRun (j : Fin n) (ρ : ℕ) : Prop :=
  (j : ℕ) + 1 ≤ ρ ∧ ρ ≤ n ∧ ∀ k : Fin n, (j : ℕ) + 1 ≤ k → (k : ℕ) < ρ → O.edg k < O.edg j

theorem rightRun_succ (j : Fin n) : O.RightRun j (j + 1) :=
  ⟨le_rfl, j.isLt, fun _ h1 h2 => absurd h2 (not_lt.2 h1)⟩

open Classical in
/-- The last vertex of the right run of `j`. -/
noncomputable def hi (j : Fin n) : ℕ := Nat.findGreatest (O.RightRun j) n

theorem hi_spec (j : Fin n) : O.RightRun j (O.hi j) := by
  classical exact Nat.findGreatest_spec (P := O.RightRun j) j.isLt (O.rightRun_succ j)

theorem hi_max {j : Fin n} {ρ : ℕ} (h : O.RightRun j ρ) : ρ ≤ O.hi j := by
  classical exact Nat.le_findGreatest h.2.1 h

theorem edg_le_of_run {j k : Fin n} (h1 : O.lo j ≤ k) (h2 : (k : ℕ) < O.hi j) :
    O.edg k ≤ O.edg j := by
  rcases lt_trichotomy (k : ℕ) j with h | h | h
  · exact ((O.lo_spec j).2 k h1 h).le
  · rw [Fin.ext h]
  · exact ((O.hi_spec j).2.2 k h h2).le

/-! ### Roots -/

/-- The vertices from `a` to `b`. -/
def segment (n a b : ℕ) : Finset (Fin (n + 1)) := univ.filter fun v => a ≤ (v : ℕ) ∧ (v : ℕ) ≤ b

theorem mem_segment {a b : ℕ} {v : Fin (n + 1)} : v ∈ segment n a b ↔ a ≤ v ∧ (v : ℕ) ≤ b := by
  simp [segment]

theorem segment_nonempty {a b : ℕ} (hab : a ≤ b) (hb : b ≤ n) : (segment n a b).Nonempty :=
  ⟨⟨a, by omega⟩, mem_segment.2 ⟨le_rfl, hab⟩⟩

open Classical in
/-- The oldest vertex from `a` to `b`. -/
noncomputable def root (a b : ℕ) : Fin (n + 1) :=
  if h : (segment n a b).Nonempty then (exists_min_image _ O.vtx h).choose else 0

theorem root_spec {a b : ℕ} (hab : a ≤ b) (hb : b ≤ n) :
    O.root a b ∈ segment n a b ∧ ∀ w ∈ segment n a b, O.vtx (O.root a b) ≤ O.vtx w := by
  classical
  have h := segment_nonempty hab hb
  unfold root
  rw [dif_pos h]
  exact (exists_min_image _ O.vtx h).choose_spec

/-- The oldest vertex of the left run of `j`. -/
noncomputable def left (j : Fin n) : Fin (n + 1) := O.root (O.lo j) j

/-- The oldest vertex of the right run of `j`. -/
noncomputable def right (j : Fin n) : Fin (n + 1) := O.root (j + 1) (O.hi j)

theorem left_spec (j : Fin n) :
    O.lo j ≤ O.left j ∧ (O.left j : ℕ) ≤ j ∧
      ∀ w : Fin (n + 1), O.lo j ≤ w → (w : ℕ) ≤ j → O.vtx (O.left j) ≤ O.vtx w := by
  have h := O.root_spec (O.lo_spec j).1 (by omega : (j : ℕ) ≤ n)
  rw [mem_segment] at h
  exact ⟨h.1.1, h.1.2, fun w h1 h2 => h.2 w (mem_segment.2 ⟨h1, h2⟩)⟩

theorem right_spec (j : Fin n) :
    (j : ℕ) + 1 ≤ O.right j ∧ (O.right j : ℕ) ≤ O.hi j ∧
      ∀ w : Fin (n + 1), (j : ℕ) + 1 ≤ w → (w : ℕ) ≤ O.hi j → O.vtx (O.right j) ≤ O.vtx w := by
  have h := O.root_spec (O.hi_spec j).1 (O.hi_spec j).2.1
  rw [mem_segment] at h
  exact ⟨h.1.1, h.1.2, fun w h1 h2 => h.2 w (mem_segment.2 ⟨h1, h2⟩)⟩

theorem left_ne_right (j : Fin n) : O.left j ≠ O.right j := fun h => by
  have h1 := (O.left_spec j).2.1
  have h2 := (O.right_spec j).1
  rw [h] at h1
  omega

open Classical in
/-- The younger of the two roots: the vertex whose class the edge `j` kills. -/
noncomputable def younger (j : Fin n) : Fin (n + 1) :=
  if O.vtx (O.left j) < O.vtx (O.right j) then O.right j else O.left j

open Classical in
/-- The older of the two roots. -/
noncomputable def older (j : Fin n) : Fin (n + 1) :=
  if O.vtx (O.left j) < O.vtx (O.right j) then O.left j else O.right j

theorem older_lt_younger (j : Fin n) : O.vtx (O.older j) < O.vtx (O.younger j) := by
  unfold older younger
  split_ifs with h
  · exact h
  · exact lt_of_le_of_ne (not_lt.1 h) fun e => O.left_ne_right j (O.vtx_injective e).symm

theorem younger_eq_or (j : Fin n) : O.younger j = O.left j ∨ O.younger j = O.right j := by
  unfold younger; split_ifs <;> simp

theorem older_eq_or (j : Fin n) : O.older j = O.left j ∨ O.older j = O.right j := by
  unfold older; split_ifs <;> simp

theorem left_right_eq (j : Fin n) :
    (O.younger j = O.left j ∧ O.older j = O.right j) ∨
      (O.younger j = O.right j ∧ O.older j = O.left j) := by
  unfold older younger; split_ifs <;> simp

/-- An edge's roots both lie in its runs. -/
theorem roots_mem (j : Fin n) {v : Fin (n + 1)} (hv : v = O.left j ∨ v = O.right j) :
    O.lo j ≤ v ∧ (v : ℕ) ≤ O.hi j := by
  obtain ⟨hl1, hl2, -⟩ := O.left_spec j
  obtain ⟨hr1, hr2, -⟩ := O.right_spec j
  have := (O.hi_spec j).1
  rcases hv with rfl | rfl <;> constructor <;> omega

/-- **The roots move only to older vertices.** A vertex that is the younger root of an edge is
the root of neither run of any later edge: the later edge's run holding it holds the earlier
edge's whole run, and so the older root as well. -/
theorem younger_ne_of_lt {j₁ j₂ : Fin n} (h : O.edg j₁ < O.edg j₂) :
    O.younger j₁ ≠ O.younger j₂ := by
  intro hv
  set v := O.younger j₁
  set o := O.older j₁
  have hov : O.vtx o < O.vtx v := O.older_lt_younger j₁
  obtain ⟨hvm1, hvm2⟩ := O.roots_mem j₁ (O.younger_eq_or j₁)
  obtain ⟨hom1, hom2⟩ := O.roots_mem j₁ (O.older_eq_or j₁)
  have hrun : ∀ k : Fin n, O.lo j₁ ≤ k → (k : ℕ) < O.hi j₁ → O.edg k < O.edg j₂ :=
    fun k h1 h2 => (O.edg_le_of_run h1 h2).trans_lt h
  have hj₂ : ¬ (O.lo j₁ ≤ j₂ ∧ (j₂ : ℕ) < O.hi j₁) := fun ⟨h1, h2⟩ =>
    lt_irrefl _ (hrun j₂ h1 h2)
  rcases O.younger_eq_or j₂ with hl | hr
  · -- `v` is the root of the left run of `j₂`
    have hvl := O.left_spec j₂
    rw [← hl, ← hv] at hvl
    obtain ⟨hvl1, hvl2, hvl3⟩ := hvl
    have hhi : O.hi j₁ ≤ j₂ := by
      by_contra hc
      exact hj₂ ⟨by omega, by omega⟩
    have hlo : O.lo j₂ ≤ O.lo j₁ := O.lo_min ⟨by omega, fun k h1 h2 => by
      by_cases hk : (k : ℕ) < O.hi j₁
      · exact hrun k h1 hk
      · exact (O.lo_spec j₂).2 k (by omega) h2⟩
    have := hvl3 o (by omega) (by omega)
    exact absurd hov (not_lt.2 this)
  · -- `v` is the root of the right run of `j₂`
    have hvr := O.right_spec j₂
    rw [← hr, ← hv] at hvr
    obtain ⟨hvr1, hvr2, hvr3⟩ := hvr
    have hlo : (j₂ : ℕ) + 1 ≤ O.lo j₁ := by
      by_contra hc
      exact hj₂ ⟨by omega, by omega⟩
    have hhi : O.hi j₁ ≤ O.hi j₂ := O.hi_max ⟨by omega, (O.hi_spec j₁).2.1, fun k h1 h2 => by
      by_cases hk : O.lo j₁ ≤ (k : ℕ)
      · exact hrun k hk h2
      · exact (O.hi_spec j₂).2.2 k h1 (by omega)⟩
    have := hvr3 o (by omega) (by omega)
    exact absurd hov (not_lt.2 this)

theorem younger_injective : Function.Injective O.younger := fun j₁ j₂ h => by
  rcases lt_trichotomy (O.edg j₁) (O.edg j₂) with hlt | heq | hgt
  · exact absurd h (O.younger_ne_of_lt hlt)
  · exact O.edg_injective heq
  · exact absurd h.symm (O.younger_ne_of_lt hgt)


theorem le_younger (j : Fin n) :
    O.vtx (O.left j) ≤ O.vtx (O.younger j) ∧ O.vtx (O.right j) ≤ O.vtx (O.younger j) := by
  unfold younger
  split_ifs with h
  · exact ⟨h.le, le_rfl⟩
  · exact ⟨le_rfl, not_lt.1 h⟩

/-! ### The reduction -/

/-- The column operations: the column of an edge `j` adds the edges from `left j` to `right j`,
`j` among them. -/
noncomputable def cellV : Cell n → Cell n → ZMod 2
  | Sum.inl v, Sum.inl w => if v = w then 1 else 0
  | Sum.inr k, Sum.inr j => if (O.left j : ℕ) ≤ k ∧ (k : ℕ) < O.right j then 1 else 0
  | _, _ => 0

/-- The column operations as a matrix. -/
noncomputable def V₀ : Matrix O.Index O.Index (ZMod 2) := O.cellV

/-- The reduced boundary. -/
noncomputable def R₀ : Matrix O.Index O.Index (ZMod 2) := O.complex.boundary * O.V₀

theorem V₀_vtx_vtx (v w : Fin (n + 1)) : O.V₀ (O.vtx v) (O.vtx w) = if v = w then 1 else 0 :=
  rfl

theorem V₀_vtx_edg (v : Fin (n + 1)) (j : Fin n) : O.V₀ (O.vtx v) (O.edg j) = 0 := rfl

theorem V₀_edg_vtx (k : Fin n) (w : Fin (n + 1)) : O.V₀ (O.edg k) (O.vtx w) = 0 := rfl

theorem V₀_edg_edg (k j : Fin n) :
    O.V₀ (O.edg k) (O.edg j) = if (O.left j : ℕ) ≤ k ∧ (k : ℕ) < O.right j then 1 else 0 := rfl

theorem R₀_vtx (c : O.Index) (w : Fin (n + 1)) : O.R₀ c (O.vtx w) = 0 := by
  rw [R₀, Matrix.mul_apply, sum_index]
  simp [boundary_vtx_vtx, V₀_edg_vtx]

theorem R₀_edg (k : Fin n) (c : O.Index) : O.R₀ (O.edg k) c = 0 := by
  rw [R₀, Matrix.mul_apply]
  exact Finset.sum_eq_zero fun d _ => by rw [boundary_edg, zero_mul]

/-- Over ℤ/2, the edges from `A` to `B` meeting the vertex `v` number one exactly when `v` is an
end of the stretch. -/
theorem sum_indicator (n v A B : ℕ) (hAB : A < B) (hB : B ≤ n) :
    (∑ k : Fin n, if ((v = k ∨ v = (k : ℕ) + 1) ∧ (A ≤ k ∧ (k : ℕ) < B)) then (1 : ZMod 2)
      else 0) = if v = A ∨ v = B then 1 else 0 := by
  rw [Fin.sum_univ_eq_sum_range
    (fun k => if ((v = k ∨ v = k + 1) ∧ (A ≤ k ∧ k < B)) then (1 : ZMod 2) else 0) n]
  rcases lt_trichotomy v A with h | h | h
  · rw [if_neg (by omega)]
    exact Finset.sum_eq_zero fun k _ => if_neg (by omega)
  · rw [if_pos (Or.inl h), Finset.sum_eq_single v]
    · rw [if_pos ⟨Or.inl rfl, by omega, by omega⟩]
    · intro k _ hk; exact if_neg (by omega)
    · intro h'; exact absurd (Finset.mem_range.2 (by omega)) h'
  · rcases lt_trichotomy v B with h' | h' | h'
    · rw [if_neg (by omega), Finset.sum_eq_add (v - 1) v (by omega)]
      · rw [if_pos ⟨Or.inr (by omega), by omega, by omega⟩, if_pos ⟨Or.inl rfl, by omega, h'⟩]
        decide
      · intro k _ hk; exact if_neg (by omega)
      · intro h''; exact absurd (Finset.mem_range.2 (by omega)) h''
      · intro h''; exact absurd (Finset.mem_range.2 (by omega)) h''
    · rw [if_pos (Or.inr h'), Finset.sum_eq_single (v - 1)]
      · rw [if_pos ⟨Or.inr (by omega), by omega, by omega⟩]
      · intro k _ hk; exact if_neg (by omega)
      · intro h''; exact absurd (Finset.mem_range.2 (by omega)) h''
    · rw [if_neg (by omega)]
      exact Finset.sum_eq_zero fun k _ => if_neg (by omega)

/-- The reduced column of an edge is the sum of its two roots. -/
theorem R₀_vtx_edg (v : Fin (n + 1)) (j : Fin n) :
    O.R₀ (O.vtx v) (O.edg j) = if v = O.left j ∨ v = O.right j then 1 else 0 := by
  rw [R₀, Matrix.mul_apply, sum_index]
  simp only [V₀_vtx_edg, mul_zero, Finset.sum_const_zero, zero_add, boundary_vtx_edg,
    V₀_edg_edg, ite_mul, one_mul, zero_mul, ← ite_and]
  have hA := (O.left_spec j).2.1
  have hB := (O.right_spec j).1
  have hBn := (O.right_spec j).2.1.trans (O.hi_spec j).2.1
  have := sum_indicator n v (O.left j) (O.right j) (by omega) hBn
  simp only [Fin.ext_iff, Fin.val_castSucc, Fin.val_succ] at this ⊢
  exact this

theorem isLow_R₀ (a b : O.Index) :
    IsLow O.R₀ a b ↔ ∃ j, a = O.vtx (O.younger j) ∧ b = O.edg j := by
  constructor
  · rintro ⟨hne, htop⟩
    change Cell n at a b
    rcases b with w | j
    · exact absurd (O.R₀_vtx a w) hne
    rcases a with v | k
    · refine ⟨j, ?_, rfl⟩
      change O.R₀ (O.vtx v) (O.edg j) ≠ 0 at hne
      rw [R₀_vtx_edg] at hne
      have hv : v = O.left j ∨ v = O.right j := by
        by_contra h
        exact hne (if_neg h)
      by_contra hvy
      have hvo : O.vtx v < O.vtx (O.younger j) := by
        have hvy' : v ≠ O.younger j := fun h => hvy (by rw [h]; rfl)
        rcases O.left_right_eq j with ⟨h1, h2⟩ | ⟨h1, h2⟩ <;> rcases hv with rfl | rfl
        · exact absurd h1.symm hvy'
        · rw [← h2]; exact O.older_lt_younger j
        · rw [← h2]; exact O.older_lt_younger j
        · exact absurd h1.symm hvy'
      have := htop (O.vtx (O.younger j)) hvo
      change O.R₀ (O.vtx (O.younger j)) (O.edg j) = 0 at this
      rw [R₀_vtx_edg, if_pos (O.younger_eq_or j)] at this
      exact absurd this (by decide)
    · exact absurd (O.R₀_edg k (Sum.inr j)) hne
  · rintro ⟨j, rfl, rfl⟩
    refine ⟨?_, fun r hr => ?_⟩
    · rw [R₀_vtx_edg, if_pos (O.younger_eq_or j)]
      decide
    · change Cell n at r
      rcases r with w | k
      · change O.R₀ (O.vtx w) (O.edg j) = 0
        rw [R₀_vtx_edg, if_neg]
        rintro (rfl | rfl)
        · exact absurd hr (not_lt.2 (O.le_younger j).1)
        · exact absurd hr (not_lt.2 (O.le_younger j).2)
      · exact O.R₀_edg k _

/-- An explicit graded reduction of the path's boundary. -/
theorem graded : O.complex.GradedReduction O.R₀ O.V₀ where
  mul := rfl
  reduced := by
    intro i j₁ j₂ h₁ h₂
    obtain ⟨k₁, hi₁, rfl⟩ := (O.isLow_R₀ i j₁).1 h₁
    obtain ⟨k₂, hi₂, rfl⟩ := (O.isLow_R₀ i j₂).1 h₂
    rw [O.younger_injective (O.vtx_injective (hi₁.symm.trans hi₂))]
  upper := by
    intro a b hab
    change Cell n at a b
    rcases a with v | k <;> rcases b with w | j
    · change (if v = w then (1 : ZMod 2) else 0) = 0
      rw [if_neg]
      rintro rfl
      exact lt_irrefl _ hab
    · rfl
    · rfl
    · change (if (O.left j : ℕ) ≤ k ∧ (k : ℕ) < O.right j then (1 : ZMod 2) else 0) = 0
      rw [if_neg]
      rintro ⟨h1, h2⟩
      have hl := (O.left_spec j).1
      have hr := (O.right_spec j).2.1
      exact absurd hab (not_lt.2 (O.edg_le_of_run (j := j) (k := k) (by omega) (by omega)))
  diag := by
    intro a
    change Cell n at a
    rcases a with v | j
    · change (if v = v then (1 : ZMod 2) else 0) ≠ 0
      rw [if_pos rfl]
      decide
    · change (if (O.left j : ℕ) ≤ j ∧ (j : ℕ) < O.right j then (1 : ZMod 2) else 0) ≠ 0
      have := (O.right_spec j).1
      rw [if_pos ⟨(O.left_spec j).2.1, by omega⟩]
      decide
  homog := by
    intro a b hab
    change Cell n at a b
    rcases a with v | k <;> rcases b with w | j
    · exact (O.deg_vtx v).trans (O.deg_vtx w).symm
    · exact absurd rfl hab
    · exact absurd rfl hab
    · exact (O.deg_edg k).trans (O.deg_edg j).symm

theorem isReduction : IsReduction O.complex.boundary O.R₀ O.V₀⁻¹ := O.graded.toIsReduction

/-- **The elder rule.** For any reduction of the path's boundary, the bars are the pairs of an
edge `j` and the younger of the roots of the two runs it joins. -/
theorem isLow_iff {R U : Matrix O.Index O.Index (ZMod 2)} (h : IsReduction O.complex.boundary R U)
    (a b : O.Index) : IsLow R a b ↔ ∃ j, a = O.vtx (O.younger j) ∧ b = O.edg j :=
  (isLow_iff_of_reductions h O.isReduction a b).trans (O.isLow_R₀ a b)

/-! ### One survivor -/

/-- The oldest vertex. -/
noncomputable def oldest : Fin (n + 1) := (exists_min_image univ O.vtx univ_nonempty).choose

theorem oldest_le (w : Fin (n + 1)) : O.vtx O.oldest ≤ O.vtx w :=
  (exists_min_image univ O.vtx univ_nonempty).choose_spec.2 w (mem_univ w)

theorem younger_ne_oldest (j : Fin n) : O.younger j ≠ O.oldest := fun h => by
  have := O.older_lt_younger j
  rw [h] at this
  exact absurd (O.oldest_le _) (not_le.2 this)

theorem exists_younger_eq {v : Fin (n + 1)} (hv : v ≠ O.oldest) : ∃ j, O.younger j = v := by
  classical
  let g : Fin n → {w : Fin (n + 1) // w ≠ O.oldest} := fun j =>
    ⟨O.younger j, O.younger_ne_oldest j⟩
  have hg : Function.Injective g := fun a b h => O.younger_injective (congrArg Subtype.val h)
  have hcard : Fintype.card (Fin n) = Fintype.card {w : Fin (n + 1) // w ≠ O.oldest} := by
    rw [Fintype.card_subtype_compl, Fintype.card_subtype_eq, Fintype.card_fin, Fintype.card_fin]
    omega
  obtain ⟨j, hj⟩ := ((Fintype.bijective_iff_injective_and_card g).2 ⟨hg, hcard⟩).2 ⟨v, hv⟩
  exact ⟨j, congrArg Subtype.val hj⟩

/-- **One survivor.** For any reduction, a vertex dies exactly when it is not the oldest. -/
theorem dies_iff {R U : Matrix O.Index O.Index (ZMod 2)} (h : IsReduction O.complex.boundary R U)
    (v : Fin (n + 1)) : (∃ b, IsLow R (O.vtx v) b) ↔ v ≠ O.oldest := by
  constructor
  · rintro ⟨b, hb⟩ rfl
    obtain ⟨j, hj, -⟩ := (O.isLow_iff h _ _).1 hb
    exact O.younger_ne_oldest j (O.vtx_injective hj).symm
  · intro hv
    obtain ⟨j, hj⟩ := O.exists_younger_eq hv
    exact ⟨O.edg j, (O.isLow_iff h _ _).2 ⟨j, by rw [hj], rfl⟩⟩

end PathOrder


/-! ## The filtration of a value list -/

section List

variable {n : ℕ} (f : Fin (n + 1) → ℝ) (E : Finset (Fin (n + 1)))

/-- A vertex of `E` ranks `0`, every other cell `1`. -/
def cutRank : Cell n → ℕ
  | Sum.inl v => if v ∈ E then 0 else 1
  | Sum.inr _ => 1

/-- The level of a cell: a vertex's value, and the lower of an edge's two values. -/
def level : Cell n → ℝ
  | Sum.inl v => f v
  | Sum.inr j => min (f j.castSucc) (f j.succ)

/-- A vertex ranks `0`, an edge `1`. -/
def kind : Cell n → ℕ
  | Sum.inl _ => 0
  | Sum.inr _ => 1

/-- The index of a cell. -/
def idx : Cell n → ℕ
  | Sum.inl v => v
  | Sum.inr j => j

/-- The filtration key: the vertices of `E` first, then by falling level, a vertex before an edge
at one level, then by index. -/
def key (c : Cell n) : Lex (ℕ × Lex (ℝ × Lex (ℕ × ℕ))) :=
  toLex (cutRank E c, toLex (-level f c, toLex (kind c, idx c)))

theorem key_injective : Function.Injective (key f E) := by
  intro a b h
  have h3 := congrArg (fun x => ofLex (ofLex (ofLex x).2).2) h
  simp only [key, ofLex_toLex, Prod.mk.injEq] at h3
  rcases a with v | j <;> rcases b with w | k
  · have : (v : ℕ) = w := h3.2
    rw [Fin.ext this]
  · exact absurd h3.1 (by simp [kind])
  · exact absurd h3.1 (by simp [kind])
  · have : (j : ℕ) = k := h3.2
    rw [Fin.ext this]

/-- The level of the edge `{j, j + 1}`. -/
def edgeLevel (j : Fin n) : ℝ := min (f j.castSucc) (f j.succ)

/-- The filtration order of the list `f` with the cut ends `E`. -/
noncomputable def pathOrder : PathOrder n where
  ord := LinearOrder.lift' (key f E) (key_injective f E)
  left_lt j := by
    change key f E (Sum.inl j.castSucc) < key f E (Sum.inr j)
    simp only [key, cutRank, level, kind, idx, Prod.Lex.toLex_lt_toLex]
    split_ifs
    · exact Or.inl zero_lt_one
    · refine Or.inr ⟨rfl, ?_⟩
      rcases (min_le_left (f j.castSucc) (f j.succ)).lt_or_eq with h | h
      · exact Or.inl (neg_lt_neg h)
      · exact Or.inr ⟨by rw [h], Or.inl zero_lt_one⟩
  right_lt j := by
    change key f E (Sum.inl j.succ) < key f E (Sum.inr j)
    simp only [key, cutRank, level, kind, idx, Prod.Lex.toLex_lt_toLex]
    split_ifs
    · exact Or.inl zero_lt_one
    · refine Or.inr ⟨rfl, ?_⟩
      rcases (min_le_right (f j.castSucc) (f j.succ)).lt_or_eq with h | h
      · exact Or.inl (neg_lt_neg h)
      · exact Or.inr ⟨by rw [h], Or.inl zero_lt_one⟩

variable {f E}

/-- Older vertices: those of `E`, then the higher ones. -/
theorem vtx_lt_vtx_iff (hf : Function.Injective f) {u v : Fin (n + 1)} (hv : v ∉ E) :
    (pathOrder f E).vtx u < (pathOrder f E).vtx v ↔ u ∈ E ∨ f v < f u := by
  change key f E (Sum.inl u) < key f E (Sum.inl v) ↔ _
  simp only [key, cutRank, level, kind, idx, Prod.Lex.toLex_lt_toLex, if_neg hv]
  by_cases hu : u ∈ E
  · rw [if_pos hu]
    exact ⟨fun _ => Or.inl hu, fun _ => Or.inl zero_lt_one⟩
  · rw [if_neg hu]
    constructor
    · rintro (h | ⟨-, h | ⟨h, h'⟩⟩)
      · exact absurd h (lt_irrefl 1)
      · exact Or.inr (by linarith)
      · have : u = v := hf (by linarith)
        subst this
        rcases h' with h' | ⟨-, h'⟩ <;> exact absurd h' (lt_irrefl _)
    · rintro (h | h)
      · exact absurd h hu
      · exact Or.inr ⟨rfl, Or.inl (by linarith)⟩

theorem edgeLevel_le_of_lt {k j : Fin n} (h : (pathOrder f E).edg k < (pathOrder f E).edg j) :
    edgeLevel f j ≤ edgeLevel f k := by
  change key f E (Sum.inr k) < key f E (Sum.inr j) at h
  simp only [key, cutRank, level, kind, idx, Prod.Lex.toLex_lt_toLex] at h
  rcases h with h | ⟨-, h | ⟨h, -⟩⟩
  · exact absurd h (lt_irrefl 1)
  · exact (neg_lt_neg_iff.1 h).le
  · exact (neg_inj.1 h).ge

theorem edgeLevel_le_of_le {k j : Fin n} (h : (pathOrder f E).edg k ≤ (pathOrder f E).edg j) :
    edgeLevel f j ≤ edgeLevel f k := by
  rcases h.lt_or_eq with h | h
  · exact edgeLevel_le_of_lt h
  · rw [(pathOrder f E).edg_injective h]

/-- Every vertex of the runs an edge joins is at least as high as the edge. -/
theorem edgeLevel_le_of_run {j : Fin n} {w : Fin (n + 1)} (hw1 : (pathOrder f E).lo j ≤ w)
    (hw2 : (w : ℕ) ≤ (pathOrder f E).hi j) : edgeLevel f j ≤ f w := by
  set O := pathOrder f E
  have hjn := j.isLt
  have hhi := (O.hi_spec j).1
  have hhn := (O.hi_spec j).2.1
  have hlo := (O.lo_spec j).1
  by_cases hwj : (w : ℕ) ≤ j
  · have hk : O.edg ⟨w, by omega⟩ ≤ O.edg j :=
      O.edg_le_of_run (j := j) (k := ⟨w, by omega⟩) (by simpa using hw1) (by simp; omega)
    calc edgeLevel f j ≤ edgeLevel f ⟨w, by omega⟩ := edgeLevel_le_of_le hk
      _ ≤ f (Fin.castSucc ⟨w, by omega⟩) := min_le_left _ _
      _ = f w := by congr 1
  · have hk : O.edg ⟨w - 1, by omega⟩ ≤ O.edg j :=
      O.edg_le_of_run (j := j) (k := ⟨w - 1, by omega⟩) (by simp; omega) (by simp; omega)
    calc edgeLevel f j ≤ edgeLevel f ⟨w - 1, by omega⟩ := edgeLevel_le_of_le hk
      _ ≤ f (Fin.succ ⟨w - 1, by omega⟩) := min_le_right _ _
      _ = f w := by congr 1; ext; simp; omega

/-- The edge just left of the left run comes after the edge, so it is no higher. -/
theorem edgeLevel_lo_pred {j : Fin n} (h : 0 < (pathOrder f E).lo j) :
    edgeLevel f ⟨(pathOrder f E).lo j - 1, by
      have := ((pathOrder f E).lo_spec j).1; have := j.isLt; omega⟩ ≤
      edgeLevel f j := by
  have hlo := ((pathOrder f E).lo_spec j).1
  have hjn := j.isLt
  refine edgeLevel_le_of_lt (E := E) (lt_of_le_of_ne (not_lt.1 fun hk => ?_) fun he => ?_)
  · have := (pathOrder f E).lo_min (j := j) (ℓ := (pathOrder f E).lo j - 1)
      ⟨by omega, fun k h1 h2 => by
      by_cases hk' : (k : ℕ) = (pathOrder f E).lo j - 1
      · have : k = ⟨(pathOrder f E).lo j - 1, by omega⟩ := Fin.ext hk'
        rw [this]
        exact hk
      · exact ((pathOrder f E).lo_spec j).2 k (by omega) h2⟩
    omega
  · have := congrArg Fin.val ((pathOrder f E).edg_injective he)
    simp at this
    omega

/-- The edge just right of the right run comes after the edge, so it is no higher. -/
theorem edgeLevel_hi {j : Fin n} (h : (pathOrder f E).hi j < n) :
    edgeLevel f ⟨(pathOrder f E).hi j, h⟩ ≤ edgeLevel f j := by
  have hhi := ((pathOrder f E).hi_spec j).1
  refine edgeLevel_le_of_lt (E := E) (lt_of_le_of_ne (not_lt.1 fun hk => ?_) fun he => ?_)
  · have := (pathOrder f E).hi_max (j := j) (ρ := (pathOrder f E).hi j + 1)
      ⟨by omega, by omega, fun k h1 h2 => by
      by_cases hk' : (k : ℕ) = (pathOrder f E).hi j
      · have : k = ⟨(pathOrder f E).hi j, h⟩ := Fin.ext hk'
        rw [this]
        exact hk
      · exact ((pathOrder f E).hi_spec j).2.2 k h1 (by omega)⟩
    omega
  · have := congrArg Fin.val ((pathOrder f E).edg_injective he)
    simp at this
    omega

/-! ### The scan -/

variable (f E)

/-- The right scan from `i`: the vertices from `i` up to, and excluding, the first higher one. -/
noncomputable def scanR (i : Fin (n + 1)) : Finset (Fin (n + 1)) :=
  univ.filter fun v => (i : ℕ) ≤ v ∧ ∀ u : Fin (n + 1), (i : ℕ) < u → (u : ℕ) ≤ v → f u ≤ f i

/-- The left scan from `i`. -/
noncomputable def scanL (i : Fin (n + 1)) : Finset (Fin (n + 1)) :=
  univ.filter fun v => (v : ℕ) ≤ i ∧ ∀ u : Fin (n + 1), (v : ℕ) ≤ u → (u : ℕ) < i → f u ≤ f i

theorem self_mem_scanR (i : Fin (n + 1)) : i ∈ scanR f i := by
  simp only [scanR, mem_filter, mem_univ, true_and]
  exact ⟨le_rfl, fun u h1 h2 => absurd h2 (not_le.2 h1)⟩

theorem self_mem_scanL (i : Fin (n + 1)) : i ∈ scanL f i := by
  simp only [scanL, mem_filter, mem_univ, true_and]
  exact ⟨le_rfl, fun u h1 h2 => absurd h2 (not_lt.2 h1)⟩

/-- The right floor: the least value of the right scan. -/
noncomputable def floorR (i : Fin (n + 1)) : ℝ := (scanR f i).inf' ⟨i, self_mem_scanR f i⟩ f

/-- The left floor. -/
noncomputable def floorL (i : Fin (n + 1)) : ℝ := (scanL f i).inf' ⟨i, self_mem_scanL f i⟩ f

/-- The right side reaches higher ground. -/
def ReachesR (i : Fin (n + 1)) : Prop := ∃ w : Fin (n + 1), (i : ℕ) < w ∧ f i < f w

/-- The left side reaches higher ground. -/
def ReachesL (i : Fin (n + 1)) : Prop := ∃ w : Fin (n + 1), (w : ℕ) < i ∧ f i < f w

/-- The right side binds: it reaches, or it is not empty and its end is cut. -/
def BindsR (i : Fin (n + 1)) : Prop := ReachesR f i ∨ ((i : ℕ) < n ∧ Fin.last n ∈ E)

/-- The left side binds. -/
def BindsL (i : Fin (n + 1)) : Prop := ReachesL f i ∨ (0 < (i : ℕ) ∧ (0 : Fin (n + 1)) ∈ E)

open Classical in
/-- The death level: the greatest floor over the sides that bind, or none. -/
noncomputable def deathLevel (i : Fin (n + 1)) : Option ℝ :=
  if BindsL f E i then
    (if BindsR f E i then some (max (floorL f i) (floorR f i)) else some (floorL f i))
  else (if BindsR f E i then some (floorR f i) else none)

variable {f E}

theorem mem_scanR {i v : Fin (n + 1)} : v ∈ scanR f i ↔
    (i : ℕ) ≤ v ∧ ∀ u : Fin (n + 1), (i : ℕ) < u → (u : ℕ) ≤ v → f u ≤ f i := by
  simp [scanR]

theorem mem_scanL {i v : Fin (n + 1)} : v ∈ scanL f i ↔
    (v : ℕ) ≤ i ∧ ∀ u : Fin (n + 1), (v : ℕ) ≤ u → (u : ℕ) < i → f u ≤ f i := by
  simp [scanL]

theorem floorR_le {i v : Fin (n + 1)} (h : v ∈ scanR f i) : floorR f i ≤ f v :=
  Finset.inf'_le _ h

theorem floorL_le {i v : Fin (n + 1)} (h : v ∈ scanL f i) : floorL f i ≤ f v :=
  Finset.inf'_le _ h

theorem le_floorR {i : Fin (n + 1)} {a : ℝ} (h : ∀ v ∈ scanR f i, a ≤ f v) : a ≤ floorR f i :=
  Finset.le_inf' _ _ h

theorem le_floorL {i : Fin (n + 1)} {a : ℝ} (h : ∀ v ∈ scanL f i, a ≤ f v) : a ≤ floorL f i :=
  Finset.le_inf' _ _ h

theorem floorR_le_self (i : Fin (n + 1)) : floorR f i ≤ f i := floorR_le (self_mem_scanR f i)

theorem floorL_le_self (i : Fin (n + 1)) : floorL f i ≤ f i := floorL_le (self_mem_scanL f i)

theorem isSome_deathLevel {i : Fin (n + 1)} :
    (deathLevel f E i).isSome ↔ BindsL f E i ∨ BindsR f E i := by
  unfold deathLevel
  split_ifs with h1 h2 h2 <;> simp [*]

/-! ### The scan reads the barcode (S69) -/

/-- **The death level of a killed vertex.** If the edge `j` kills the vertex `i ∉ E`, then some
side of `i` binds, and the greatest floor over the binding sides is `j`'s level. -/
theorem deathLevel_of_younger (hf : Function.Injective f)
    (hE : ∀ v ∈ E, v = 0 ∨ v = Fin.last n) {j : Fin n} {i : Fin (n + 1)} (hi : i ∉ E)
    (hy : (pathOrder f E).younger j = i) : deathLevel f E i = some (edgeLevel f j) := by
  set O := pathOrder f E with hO
  have hjn := j.isLt
  obtain ⟨hlo, hlj, hlmin⟩ := O.left_spec j
  obtain ⟨hrj, hrhi, hrmin⟩ := O.right_spec j
  have hloj := (O.lo_spec j).1
  obtain ⟨hhij, hhin, -⟩ := O.hi_spec j
  have hold := O.older_lt_younger j
  rw [hy] at hold
  have hrun : ∀ w : Fin (n + 1), O.lo j ≤ w → (w : ℕ) ≤ O.hi j → edgeLevel f j ≤ f w :=
    fun w h1 h2 => edgeLevel_le_of_run h1 h2
  have h0 : ((0 : Fin (n + 1)) : ℕ) = 0 := rfl
  have hlast : ((Fin.last n : Fin (n + 1)) : ℕ) = n := Fin.val_last n
  rcases O.left_right_eq j with ⟨h1, h2⟩ | ⟨h1, h2⟩
  · -- `i` is the root of the left run, and the right root is older
    rw [hy] at h1
    rw [h2] at hold
    set o := O.right j
    have hyoung : ∀ w : Fin (n + 1), O.lo j ≤ w → (w : ℕ) ≤ j → w ∉ E ∧ f w ≤ f i := by
      intro w hw1 hw2
      have := hlmin w hw1 hw2
      rw [← h1] at this
      have hn : ¬ (O.vtx w < O.vtx i) := not_lt.2 this
      rw [vtx_lt_vtx_iff hf hi] at hn
      push Not at hn
      exact hn
    have ho : o ∈ E ∨ f i < f o := (vtx_lt_vtx_iff hf hi).1 hold
    have hil : O.lo j ≤ i := h1 ▸ hlo
    have hij : (i : ℕ) ≤ j := h1 ▸ hlj
    have hfi : edgeLevel f j ≤ f i := hrun i hil (by omega)
    have hoE : o ∈ E → (o : ℕ) = n := fun hoE => by
      rcases hE o hoE with h | h
      · rw [h] at hrj; omega
      · rw [h, hlast]
    have hbR : BindsR f E i := by
      rcases ho with hoE' | hgt
      · have hol : o = Fin.last n := Fin.ext ((hoE hoE').trans hlast.symm)
        exact Or.inr ⟨by omega, hol ▸ hoE'⟩
      · exact Or.inl ⟨o, by omega, hgt⟩
    have hfR : floorR f i = edgeLevel f j := by
      apply le_antisymm
      · have hjc : j.castSucc ∈ scanR f i := mem_scanR.2 ⟨by simp; omega,
          fun u _ hu2 => (hyoung u (by omega) hu2).2⟩
        by_cases hs : f j.succ ≤ f i
        · have hjs : j.succ ∈ scanR f i := mem_scanR.2 ⟨by simp; omega, fun u hu1 hu2 => by
            by_cases hu : (u : ℕ) ≤ j
            · exact (hyoung u (by omega) hu).2
            · have : u = j.succ := Fin.ext (by simp at hu2 ⊢; omega)
              rw [this]
              exact hs⟩
          exact le_min (floorR_le hjc) (floorR_le hjs)
        · have hc := (hyoung j.castSucc (by simp; omega) (by simp)).2
          have : edgeLevel f j = f j.castSucc := min_eq_left (by linarith)
          rw [this]
          exact floorR_le hjc
      · refine le_floorR fun v hv => ?_
        obtain ⟨hv1, hv2⟩ := mem_scanR.1 hv
        by_cases hvh : (v : ℕ) ≤ O.hi j
        · exact hrun v (by omega) hvh
        · exfalso
          have hoi : f o ≤ f i := hv2 o (by omega) (by omega)
          rcases ho with hoE' | hgt
          · have := hoE hoE'
            have := v.isLt
            omega
          · linarith
    have hfL : ¬ BindsL f E i ∨ floorL f i ≤ edgeLevel f j := by
      by_cases hl0 : O.lo j = 0
      · left
        rintro (⟨w, hw, hgt⟩ | ⟨-, h0E⟩)
        · have := (hyoung w (by omega) (by omega)).2
          linarith
        · exact (hyoung 0 (by omega) (by omega)).1 h0E
      · right
        have hk := edgeLevel_lo_pred (f := f) (E := E) (j := j) (show 0 < O.lo j by omega)
        have hlo1 : O.lo j - 1 < n := by omega
        have hmem1 : (⟨O.lo j, by omega⟩ : Fin (n + 1)) ∈ scanL f i :=
          mem_scanL.2 ⟨show O.lo j ≤ (i : ℕ) by omega,
            fun u hu1 hu2 => (hyoung u hu1 (by omega)).2⟩
        have he : (⟨O.lo j, by omega⟩ : Fin (n + 1)) = Fin.succ ⟨O.lo j - 1, hlo1⟩ :=
          Fin.ext (by simp only [Fin.val_succ]; omega)
        rcases min_le_iff.1 hk with hc | hs
        · have hmem0 : (Fin.castSucc ⟨O.lo j - 1, hlo1⟩ : Fin (n + 1)) ∈ scanL f i :=
            mem_scanL.2 ⟨by simp only [Fin.val_castSucc]; omega, fun u hu1 hu2 => by
              by_cases hu : O.lo j ≤ (u : ℕ)
              · exact (hyoung u hu (by omega)).2
              · have : u = Fin.castSucc ⟨O.lo j - 1, hlo1⟩ :=
                  Fin.ext (by simp only [Fin.val_castSucc] at hu1 ⊢; omega)
                rw [this]
                exact hc.trans hfi⟩
          exact (floorL_le hmem0).trans hc
        · rw [he] at hmem1
          exact (floorL_le hmem1).trans hs
    unfold deathLevel
    by_cases hbL : BindsL f E i
    · rw [if_pos hbL, if_pos hbR]
      rcases hfL with hn | hle
      · exact absurd hbL hn
      · rw [hfR, max_eq_right hle]
    · rw [if_neg hbL, if_pos hbR, hfR]
  · -- `i` is the root of the right run, and the left root is older
    rw [hy] at h1
    rw [h2] at hold
    set o := O.left j
    have hyoung : ∀ w : Fin (n + 1), (j : ℕ) + 1 ≤ w → (w : ℕ) ≤ O.hi j → w ∉ E ∧ f w ≤ f i := by
      intro w hw1 hw2
      have := hrmin w hw1 hw2
      rw [← h1] at this
      have hn : ¬ (O.vtx w < O.vtx i) := not_lt.2 this
      rw [vtx_lt_vtx_iff hf hi] at hn
      push Not at hn
      exact hn
    have ho : o ∈ E ∨ f i < f o := (vtx_lt_vtx_iff hf hi).1 hold
    have hil : (j : ℕ) + 1 ≤ i := h1 ▸ hrj
    have hih : (i : ℕ) ≤ O.hi j := h1 ▸ hrhi
    have hoE : o ∈ E → (o : ℕ) = 0 := fun hoE => by
      rcases hE o hoE with h | h
      · rw [h]; rfl
      · rw [h, hlast] at hlj; omega
    have hbL : BindsL f E i := by
      rcases ho with hoE' | hgt
      · have ho0 : o = 0 := Fin.ext ((hoE hoE').trans h0.symm)
        exact Or.inr ⟨by omega, ho0 ▸ hoE'⟩
      · exact Or.inl ⟨o, by omega, hgt⟩
    have hfL : floorL f i = edgeLevel f j := by
      apply le_antisymm
      · have hjs : j.succ ∈ scanL f i := mem_scanL.2 ⟨by simp; omega,
          fun u hu1 hu2 => (hyoung u hu1 (by omega)).2⟩
        by_cases hs : f j.castSucc ≤ f i
        · have hjc : j.castSucc ∈ scanL f i := mem_scanL.2 ⟨by simp; omega, fun u hu1 hu2 => by
            by_cases hu : (j : ℕ) + 1 ≤ u
            · exact (hyoung u hu (by omega)).2
            · have : u = j.castSucc := Fin.ext (by simp at hu1 ⊢; omega)
              rw [this]
              exact hs⟩
          exact le_min (floorL_le hjc) (floorL_le hjs)
        · have hc := (hyoung j.succ (by simp) (by simp; omega)).2
          have : edgeLevel f j = f j.succ := min_eq_right (by linarith)
          rw [this]
          exact floorL_le hjs
      · refine le_floorL fun v hv => ?_
        obtain ⟨hv1, hv2⟩ := mem_scanL.1 hv
        by_cases hvl : O.lo j ≤ (v : ℕ)
        · exact hrun v hvl (by omega)
        · exfalso
          have hoi : f o ≤ f i := hv2 o (by omega) (by omega)
          rcases ho with hoE' | hgt
          · have := hoE hoE'
            omega
          · linarith
    have hfR : ¬ BindsR f E i ∨ floorR f i ≤ edgeLevel f j := by
      by_cases hhn : O.hi j = n
      · left
        rintro (⟨w, hw, hgt⟩ | ⟨-, hlE⟩)
        · have := (hyoung w (by omega) (by have := w.isLt; omega)).2
          linarith
        · exact (hyoung (Fin.last n) (by rw [hlast]; omega) (by rw [hlast]; omega)).1 hlE
      · right
        have hhn' : O.hi j < n := by omega
        have hk := edgeLevel_hi (f := f) (E := E) (j := j) hhn'
        have hfi : edgeLevel f j ≤ f i := hrun i (by omega) hih
        have hmem1 : (⟨O.hi j, by omega⟩ : Fin (n + 1)) ∈ scanR f i :=
          mem_scanR.2 ⟨show (i : ℕ) ≤ O.hi j by omega,
            fun u hu1 hu2 => (hyoung u (by omega) hu2).2⟩
        rcases min_le_iff.1 hk with hc | hs
        · exact (floorR_le hmem1).trans hc
        · have hmem2 : (⟨O.hi j + 1, by omega⟩ : Fin (n + 1)) ∈ scanR f i :=
            mem_scanR.2 ⟨show (i : ℕ) ≤ O.hi j + 1 by omega, fun u hu1 hu2 => by
              by_cases hu : (u : ℕ) ≤ O.hi j
              · exact (hyoung u (by omega) hu).2
              · have : u = ⟨O.hi j + 1, by omega⟩ := Fin.ext (by simp only at hu2 ⊢; omega)
                rw [this]
                exact hs.trans hfi⟩
          exact (floorR_le hmem2).trans hs
    unfold deathLevel
    rw [if_pos hbL]
    by_cases hbR : BindsR f E i
    · rw [if_pos hbR]
      rcases hfR with hn | hle
      · exact absurd hbR hn
      · rw [hfL, max_eq_left hle]
    · rw [if_neg hbR, hfL]

/-- A side that binds names an older vertex. -/
theorem not_oldest_of_binds (hf : Function.Injective f) {i : Fin (n + 1)} (hi : i ∉ E)
    (h : BindsL f E i ∨ BindsR f E i) : i ≠ (pathOrder f E).oldest := by
  intro he
  have key : ∀ w, ¬ ((pathOrder f E).vtx w < (pathOrder f E).vtx i) := fun w hw =>
    absurd ((pathOrder f E).oldest_le w) (by rw [← he]; exact not_le.2 hw)
  rcases h with (⟨w, -, hgt⟩ | ⟨-, h0⟩) | (⟨w, -, hgt⟩ | ⟨-, hl⟩)
  · exact key w ((vtx_lt_vtx_iff hf hi).2 (Or.inr hgt))
  · exact key 0 ((vtx_lt_vtx_iff hf hi).2 (Or.inl h0))
  · exact key w ((vtx_lt_vtx_iff hf hi).2 (Or.inr hgt))
  · exact key _ ((vtx_lt_vtx_iff hf hi).2 (Or.inl hl))

/-- **S69, the scan computes the barcode.** For a regular list, cut ends `E ⊆ {0, n}`, any
reduction of the boundary of its filtration and any vertex `i ∉ E`: `i` dies exactly when some
side binds, and the edge that kills it has the greatest floor over the binding sides as its
level. -/
theorem barcode_eq_scan (hf : Function.Injective f) (hE : ∀ v ∈ E, v = 0 ∨ v = Fin.last n)
    {R U : Matrix (pathOrder f E).Index (pathOrder f E).Index (ZMod 2)}
    (h : IsReduction (pathOrder f E).complex.boundary R U) {i : Fin (n + 1)} (hi : i ∉ E) :
    ((∃ b, IsLow R ((pathOrder f E).vtx i) b) ↔ (deathLevel f E i).isSome) ∧
      ∀ b, IsLow R ((pathOrder f E).vtx i) b →
        ∃ j, b = (pathOrder f E).edg j ∧ deathLevel f E i = some (edgeLevel f j) := by
  have hkill : ∀ b, IsLow R ((pathOrder f E).vtx i) b →
      ∃ j, b = (pathOrder f E).edg j ∧ deathLevel f E i = some (edgeLevel f j) := by
    intro b hb
    obtain ⟨j, hj, rfl⟩ := ((pathOrder f E).isLow_iff h _ _).1 hb
    exact ⟨j, rfl, deathLevel_of_younger hf hE hi ((pathOrder f E).vtx_injective hj).symm⟩
  refine ⟨⟨fun ⟨b, hb⟩ => ?_, fun hs => ?_⟩, hkill⟩
  · obtain ⟨j, -, hd⟩ := hkill b hb
    rw [hd]
    rfl
  · exact ((pathOrder f E).dies_iff h i).2 (not_oldest_of_binds hf hi (isSome_deathLevel.1 hs))

/-- **S69, both ends cut:** an interior vertex dies at the greater of its two floors. -/
theorem deathLevel_both_cut {i : Fin (n + 1)} (h0 : 0 < (i : ℕ)) (hn : (i : ℕ) < n) :
    deathLevel f {0, Fin.last n} i = some (max (floorL f i) (floorR f i)) := by
  unfold deathLevel
  rw [if_pos (show BindsL f {0, Fin.last n} i from Or.inr ⟨h0, by simp⟩),
    if_pos (show BindsR f {0, Fin.last n} i from Or.inr ⟨hn, by simp⟩)]

/-- **S69, both ends closed:** a side binds exactly when it reaches. -/
theorem bindsL_closed {i : Fin (n + 1)} : BindsL f ∅ i ↔ ReachesL f i := by
  simp [BindsL]

theorem bindsR_closed {i : Fin (n + 1)} : BindsR f ∅ i ↔ ReachesR f i := by
  simp [BindsR]

end List


namespace PathOrder

variable {n : ℕ} (O : PathOrder n)

/-- For any reduction, the edge `j` kills the vertex `v` exactly when `v` is its younger root. -/
theorem isLow_vtx_edg_iff {R U : Matrix O.Index O.Index (ZMod 2)}
    (h : IsReduction O.complex.boundary R U) (v : Fin (n + 1)) (j : Fin n) :
    IsLow R (O.vtx v) (O.edg j) ↔ O.younger j = v := by
  rw [O.isLow_iff h]
  constructor
  · rintro ⟨k, hk, he⟩
    rw [O.edg_injective he]
    exact (O.vtx_injective hk).symm
  · rintro rfl
    exact ⟨j, rfl, rfl⟩

/-- Two orders with the same underlying order are equal. -/
theorem ext' {O₁ O₂ : PathOrder n} (h : O₁.ord = O₂.ord) : O₁ = O₂ := by
  cases O₁
  cases O₂
  cases h
  rfl

end PathOrder

section List

variable {n : ℕ} {f : Fin (n + 1) → ℝ} {E : Finset (Fin (n + 1))}

/-! ### S68: the filtration and its two ends -/

/-- The cut vertices as a set of cells. -/
def IsCut (E : Finset (Fin (n + 1))) (c : (pathOrder f E).Index) : Prop :=
  ∃ v ∈ E, c = (pathOrder f E).vtx v

/-- **S68a.** The cut vertices come first, and they form a subcomplex, so the persistence of the
pair is read from one run of the filtration (`RelativePersistence.relative_barcode`). -/
theorem isFirstSubcomplex_cut :
    IsFirstSubcomplex (pathOrder f E).complex.boundary (IsCut (f := f) E) where
  initial := by
    rintro a b hab ⟨v, hv, rfl⟩
    change Cell n at a
    have hk : key f E a ≤ key f E (Sum.inl v) := hab
    rcases a with w | k
    · by_cases hw : w ∈ E
      · exact ⟨w, hw, rfl⟩
      · simp only [key, Prod.Lex.toLex_le_toLex, cutRank, if_pos hv, if_neg hw] at hk
        rcases hk with h | ⟨h, -⟩ <;> omega
    · simp only [key, Prod.Lex.toLex_le_toLex, cutRank, if_pos hv] at hk
      rcases hk with h | ⟨h, -⟩ <;> omega
  closed := by
    rintro i l ⟨v, -, rfl⟩ -
    exact (pathOrder f E).boundary_vtx_vtx i v

/-- **S68b, both ends closed.** With `E` empty exactly one vertex never dies, the global maximum. -/
theorem survives_iff_closed (hf : Function.Injective f)
    {R U : Matrix (pathOrder f ∅).Index (pathOrder f ∅).Index (ZMod 2)}
    (h : IsReduction (pathOrder f ∅).complex.boundary R U) (v : Fin (n + 1)) :
    (¬ ∃ b, IsLow R ((pathOrder f ∅).vtx v) b) ↔ ∀ w, f w ≤ f v := by
  rw [(pathOrder f ∅).dies_iff h v, not_not]
  have key : ∀ u w : Fin (n + 1), (pathOrder f ∅).vtx u < (pathOrder f ∅).vtx w ↔ f w < f u :=
    fun u w => by simp [vtx_lt_vtx_iff hf (Finset.notMem_empty w)]
  constructor
  · rintro rfl w
    rcases eq_or_ne w (pathOrder f ∅).oldest with rfl | hw
    · exact le_rfl
    · exact ((key _ w).1 (lt_of_le_of_ne ((pathOrder f ∅).oldest_le w)
        fun e => hw ((pathOrder f ∅).vtx_injective e).symm)).le
  · intro hv
    by_contra hne
    have := (key _ v).1 (lt_of_le_of_ne ((pathOrder f ∅).oldest_le v)
      fun e => hne ((pathOrder f ∅).vtx_injective e).symm)
    exact absurd (hv _) (not_le.2 this)

/-- **S68b, a cut end.** With `E` not empty, every vertex outside `E` dies. -/
theorem dies_of_cut (hf : Function.Injective f) (hE : E.Nonempty)
    {R U : Matrix (pathOrder f E).Index (pathOrder f E).Index (ZMod 2)}
    (h : IsReduction (pathOrder f E).complex.boundary R U) {v : Fin (n + 1)} (hv : v ∉ E) :
    ∃ b, IsLow R ((pathOrder f E).vtx v) b := by
  rw [(pathOrder f E).dies_iff h v]
  rintro rfl
  obtain ⟨u, hu⟩ := hE
  have := (vtx_lt_vtx_iff hf hv).2 (Or.inl hu)
  exact absurd ((pathOrder f E).oldest_le u) (not_le.2 this)

/-! ### Prominence, read from the barcode -/

variable (f E)

/-- The range of the list. -/
noncomputable def range : ℝ := univ.sup' univ_nonempty f - univ.inf' univ_nonempty f

open Classical in
/-- The prominence of the vertex `i` relative to `E`, read from the barcode: its level less the
level of the edge that kills it, or the range if nothing does (`prominence_eq_of_isLow`,
`prominence_eq_range`). -/
noncomputable def prominence (i : Fin (n + 1)) : ℝ :=
  if h : ∃ j, (pathOrder f E).younger j = i then f i - edgeLevel f h.choose else range f

variable {f E}

theorem prominence_eq_of_isLow {R U : Matrix (pathOrder f E).Index (pathOrder f E).Index (ZMod 2)}
    (h : IsReduction (pathOrder f E).complex.boundary R U) {i : Fin (n + 1)} {j : Fin n}
    (hl : IsLow R ((pathOrder f E).vtx i) ((pathOrder f E).edg j)) :
    prominence f E i = f i - edgeLevel f j := by
  have hj := ((pathOrder f E).isLow_vtx_edg_iff h i j).1 hl
  have hex : ∃ j, (pathOrder f E).younger j = i := ⟨j, hj⟩
  unfold prominence
  rw [dif_pos hex, (pathOrder f E).younger_injective (hex.choose_spec.trans hj.symm)]

theorem prominence_eq_range {R U : Matrix (pathOrder f E).Index (pathOrder f E).Index (ZMod 2)}
    (h : IsReduction (pathOrder f E).complex.boundary R U) {i : Fin (n + 1)}
    (hn : ¬ ∃ b, IsLow R ((pathOrder f E).vtx i) b) : prominence f E i = range f := by
  unfold prominence
  rw [dif_neg]
  rintro ⟨j, hj⟩
  exact hn ⟨_, ((pathOrder f E).isLow_vtx_edg_iff h i j).2 hj⟩

/-- **S69, in terms of prominence.** -/
theorem prominence_eq_deathLevel (hf : Function.Injective f)
    (hE : ∀ v ∈ E, v = 0 ∨ v = Fin.last n) {i : Fin (n + 1)} (hi : i ∉ E) :
    prominence f E i = match deathLevel f E i with
      | some d => f i - d
      | none => range f := by
  have h := (pathOrder f E).isReduction
  obtain ⟨hiff, hkill⟩ := barcode_eq_scan hf hE h hi
  by_cases hd : ∃ b, IsLow (pathOrder f E).R₀ ((pathOrder f E).vtx i) b
  · obtain ⟨b, hb⟩ := hd
    obtain ⟨j, rfl, hj⟩ := hkill b hb
    simp only [prominence_eq_of_isLow h hb, hj]
  · have hs : deathLevel f E i = none := by
      rw [← Option.not_isSome_iff_eq_none]
      exact fun hs => hd (hiff.2 hs)
    simp only [prominence_eq_range h hd, hs]

/-- A strict local maximum of the list: every neighbour is lower. -/
def IsPeak (f : Fin (n + 1) → ℝ) (i : Fin (n + 1)) : Prop :=
  ∀ w : Fin (n + 1), ((w : ℕ) + 1 = i ∨ (w : ℕ) = i + 1) → f w < f i

theorem floorR_eq_self {i w : Fin (n + 1)} (hw : (w : ℕ) = i + 1) (hgt : f i < f w) :
    floorR f i = f i := by
  refine le_antisymm (floorR_le_self i) (le_floorR fun v hv => ?_)
  obtain ⟨hv1, hv2⟩ := mem_scanR.1 hv
  rcases eq_or_ne (v : ℕ) i with he | hne
  · rw [Fin.ext he]
  · exact absurd (hv2 w (by omega) (by omega)) (not_le.2 hgt)

theorem floorL_eq_self {i w : Fin (n + 1)} (hw : (w : ℕ) + 1 = i) (hgt : f i < f w) :
    floorL f i = f i := by
  refine le_antisymm (floorL_le_self i) (le_floorL fun v hv => ?_)
  obtain ⟨hv1, hv2⟩ := mem_scanL.1 hv
  rcases eq_or_ne (v : ℕ) i with he | hne
  · rw [Fin.ext he]
  · exact absurd (hv2 w (by omega) (by omega)) (not_le.2 hgt)

/-- **S68c.** A vertex outside `E` that is not a strict local maximum has prominence zero. -/
theorem prominence_eq_zero (hf : Function.Injective f) (hE : ∀ v ∈ E, v = 0 ∨ v = Fin.last n)
    {i : Fin (n + 1)} (hi : i ∉ E) (hp : ¬ IsPeak f i) : prominence f E i = 0 := by
  unfold IsPeak at hp
  push Not at hp
  obtain ⟨w, hw, hle⟩ := hp
  have hgt : f i < f w := lt_of_le_of_ne hle fun e => by
    have := hf e
    rw [this] at hw
    omega
  have hL := floorL_le_self (f := f) i
  have hR := floorR_le_self (f := f) i
  have hd : deathLevel f E i = some (f i) := by
    unfold deathLevel
    rcases hw with hw | hw
    · have hb : BindsL f E i := Or.inl ⟨w, by omega, hgt⟩
      have hfl := floorL_eq_self hw hgt
      rw [if_pos hb]
      by_cases hbR : BindsR f E i
      · rw [if_pos hbR, hfl, max_eq_left hR]
      · rw [if_neg hbR, hfl]
    · have hb : BindsR f E i := Or.inl ⟨w, by omega, hgt⟩
      have hfr := floorR_eq_self hw hgt
      by_cases hbL : BindsL f E i
      · rw [if_pos hbL, if_pos hb, hfr, max_eq_right hL]
      · rw [if_neg hbL, if_pos hb, hfr]
  rw [prominence_eq_deathLevel hf hE hi, hd]
  exact sub_self (f i)

/-! ### S74: the pairing depends only on the order of the values -/

/-- `f` and `g` have the same order type. -/
def SameOrder (f g : Fin (n + 1) → ℝ) : Prop := ∀ a b, f a < f b ↔ g a < g b

theorem SameOrder.le_iff {g : Fin (n + 1) → ℝ} (h : SameOrder f g) (a b : Fin (n + 1)) :
    f a ≤ f b ↔ g a ≤ g b := by
  rw [← not_lt, ← not_lt, h b a]

theorem SameOrder.eq_iff {g : Fin (n + 1) → ℝ} (h : SameOrder f g) (a b : Fin (n + 1)) :
    f a = f b ↔ g a = g b := by
  rw [le_antisymm_iff, le_antisymm_iff, h.le_iff, h.le_iff]

/-- The vertex at which a cell's level is attained. -/
noncomputable def lowEnd (f : Fin (n + 1) → ℝ) : Cell n → Fin (n + 1)
  | Sum.inl v => v
  | Sum.inr j => if f j.castSucc ≤ f j.succ then j.castSucc else j.succ

theorem level_eq_lowEnd (c : Cell n) : level f c = f (lowEnd f c) := by
  rcases c with v | j
  · rfl
  · simp only [level, lowEnd]
    split_ifs with h
    · exact min_eq_left h
    · exact min_eq_right (not_le.1 h).le

theorem lowEnd_eq {g : Fin (n + 1) → ℝ} (h : SameOrder f g) (c : Cell n) :
    lowEnd f c = lowEnd g c := by
  rcases c with v | j
  · rfl
  · simp only [lowEnd, h.le_iff]

/-- **S74a, the order.** Lists of one order type have one filtration order. -/
theorem pathOrder_eq {g : Fin (n + 1) → ℝ} (h : SameOrder f g) : pathOrder f E = pathOrder g E := by
  refine PathOrder.ext' (LinearOrder.ext_lt fun x y => ?_)
  change key f E x < key f E y ↔ key g E x < key g E y
  have h' : ∀ a b, f a < f b ↔ g a < g b := h
  simp only [key, Prod.Lex.toLex_lt_toLex, level_eq_lowEnd, lowEnd_eq h, neg_lt_neg_iff,
    neg_inj, h', h.eq_iff]

/-- **S74a.** Under every `E`, two lists of one order type have the same pairs of vertex and death
edge, for any reductions of their boundaries. -/
theorem isLow_iff_of_sameOrder {g : Fin (n + 1) → ℝ} (h : SameOrder f g)
    {Rf Uf : Matrix (pathOrder f E).Index (pathOrder f E).Index (ZMod 2)}
    {Rg Ug : Matrix (pathOrder g E).Index (pathOrder g E).Index (ZMod 2)}
    (hRf : IsReduction (pathOrder f E).complex.boundary Rf Uf)
    (hRg : IsReduction (pathOrder g E).complex.boundary Rg Ug) (v : Fin (n + 1)) (j : Fin n) :
    IsLow Rf ((pathOrder f E).vtx v) ((pathOrder f E).edg j) ↔
      IsLow Rg ((pathOrder g E).vtx v) ((pathOrder g E).edg j) := by
  rw [(pathOrder f E).isLow_vtx_edg_iff hRf, (pathOrder g E).isLow_vtx_edg_iff hRg,
    pathOrder_eq (E := E) h]

variable (f E)

/-- The vertex attaining the maximum. -/
noncomputable def argmax : Fin (n + 1) := (exists_max_image univ f univ_nonempty).choose

/-- The vertex attaining the minimum. -/
noncomputable def argmin : Fin (n + 1) := (exists_min_image univ f univ_nonempty).choose

open Classical in
/-- The upper coordinate of the prominence of `i`: `i` itself if it dies, the maximum if not. -/
noncomputable def promTop (i : Fin (n + 1)) : Fin (n + 1) :=
  if ∃ j, (pathOrder f E).younger j = i then i else argmax f

open Classical in
/-- The lower coordinate: where the killing edge's level is attained, or the minimum. -/
noncomputable def promBot (i : Fin (n + 1)) : Fin (n + 1) :=
  if h : ∃ j, (pathOrder f E).younger j = i then lowEnd f (Sum.inr h.choose) else argmin f

variable {f E}

theorem range_eq_of_sameOrder {g : Fin (n + 1) → ℝ} (h : SameOrder f g) :
    range g = g (argmax f) - g (argmin f) := by
  have hmax := (exists_max_image univ f univ_nonempty).choose_spec.2
  have hmin := (exists_min_image univ f univ_nonempty).choose_spec.2
  unfold range
  congr 1
  · refine le_antisymm (Finset.sup'_le _ _ fun w _ => ?_) (Finset.le_sup' g (mem_univ _))
    exact (h.le_iff w (argmax f)).1 (hmax w (mem_univ w))
  · refine le_antisymm (Finset.inf'_le g (mem_univ _)) (Finset.le_inf' _ _ fun w _ => ?_)
    exact (h.le_iff (argmin f) w).1 (hmin w (mem_univ w))

/-- **S74b, the coordinates.** On the lists of one order type, each prominence is the difference
of two fixed coordinates. -/
theorem prominence_eq_coords {g : Fin (n + 1) → ℝ} (h : SameOrder f g) (i : Fin (n + 1)) :
    prominence g E i = g (promTop f E i) - g (promBot f E i) := by
  have hO := pathOrder_eq (E := E) h
  unfold prominence promTop promBot
  rw [← hO]
  by_cases hex : ∃ j, (pathOrder f E).younger j = i
  · rw [dif_pos hex, if_pos hex, dif_pos hex]
    congr 1
    rw [lowEnd_eq h]
    exact level_eq_lowEnd (f := g) (Sum.inr _)
  · rw [dif_neg hex, if_neg hex, dif_neg hex, range_eq_of_sameOrder h]


theorem SameOrder.rfl : SameOrder f f := fun _ _ => Iff.rfl

variable (f E) in
open Classical in
/-- The number of vertices outside `E` whose prominence reaches `θ` times the range. -/
noncomputable def gatedCount (θ : ℝ) : ℕ :=
  (univ.filter fun i => i ∉ E ∧ θ * range f ≤ prominence f E i).card

/-- **S74b, local constancy.** At a regular list where no prominence equals the gate, the gated
count is locally constant. -/
theorem gatedCount_eventually_eq (hf : Function.Injective f) (θ : ℝ)
    (hθ : ∀ i, i ∉ E → prominence f E i ≠ θ * range f) :
    ∀ᶠ g in 𝓝 f, gatedCount g E θ = gatedCount f E θ := by
  classical
  have hmono : ∀ᶠ g in 𝓝 f, ∀ a b : Fin (n + 1), f a < f b → g a < g b := by
    refine Filter.eventually_all.2 fun a => Filter.eventually_all.2 fun b => ?_
    by_cases hab : f a < f b
    · exact ((continuous_apply a).continuousAt.eventually_lt
        (continuous_apply b).continuousAt hab).mono fun g hg _ => hg
    · exact Filter.Eventually.of_forall fun g h => absurd h hab
  have hsame : ∀ᶠ g in 𝓝 f, SameOrder f g := by
    refine hmono.mono fun g hg a b => ⟨hg a b, fun h => ?_⟩
    by_contra hn
    rcases lt_or_eq_of_le (not_lt.1 hn) with hlt | heq
    · exact lt_asymm h (hg b a hlt)
    · rw [hf heq] at h
      exact lt_irrefl _ h
  have hgate : ∀ i, i ∉ E → ∀ᶠ g in 𝓝 f,
      (θ * (g (argmax f) - g (argmin f)) ≤ g (promTop f E i) - g (promBot f E i) ↔
        θ * range f ≤ prominence f E i) := by
    intro i hi
    have h1 := hθ i hi
    rw [prominence_eq_coords SameOrder.rfl i, range_eq_of_sameOrder SameOrder.rfl] at h1 ⊢
    have hc1 : Continuous fun g : Fin (n + 1) → ℝ => θ * (g (argmax f) - g (argmin f)) := by
      fun_prop
    have hc2 : Continuous fun g : Fin (n + 1) → ℝ => g (promTop f E i) - g (promBot f E i) := by
      fun_prop
    rcases lt_or_gt_of_ne h1 with hlt | hgt
    · exact (hc2.continuousAt.eventually_lt hc1.continuousAt hlt).mono fun g hg =>
        ⟨fun h => absurd h (not_le.2 hg), fun h => absurd h (not_le.2 hlt)⟩
    · exact (hc1.continuousAt.eventually_lt hc2.continuousAt hgt).mono fun g hg =>
        ⟨fun _ => hgt.le, fun _ => hg.le⟩
  have hall : ∀ᶠ g in 𝓝 f, ∀ i, i ∉ E →
      (θ * (g (argmax f) - g (argmin f)) ≤ g (promTop f E i) - g (promBot f E i) ↔
        θ * range f ≤ prominence f E i) := by
    refine Filter.eventually_all.2 fun i => ?_
    by_cases hi : i ∈ E
    · exact Filter.Eventually.of_forall fun _ h => absurd hi h
    · exact (hgate i hi).mono fun _ hg _ => hg
  filter_upwards [hsame, hall] with g hg hgall
  unfold gatedCount
  congr 1
  refine Finset.filter_congr fun i _ => ?_
  by_cases hi : i ∈ E
  · simp [hi]
  · rw [prominence_eq_coords hg i, range_eq_of_sameOrder hg]
    exact and_congr_right fun _ => hgall i hi

/-- **S68a, the pair.** For any reduction of the relative matrix, with the cut vertices' rows and
columns deleted, an edge kills a vertex outside `E` exactly when it is the vertex's younger root.
So the relative barcode is the one `barcode_eq_scan` reads. -/
theorem relative_isLow_iff [DecidablePred (IsCut (f := f) E)]
    {R' U' : Matrix {x // ¬ IsCut (f := f) E x} {x // ¬ IsCut (f := f) E x} (ZMod 2)}
    (h' : IsReduction (rel (IsCut (f := f) E) (pathOrder f E).complex.boundary) R' U')
    (a b : {x // ¬ IsCut (f := f) E x}) (v : Fin (n + 1)) (j : Fin n)
    (ha : a.1 = (pathOrder f E).vtx v) (hb : b.1 = (pathOrder f E).edg j) :
    IsLow R' a b ↔ (pathOrder f E).younger j = v := by
  rw [(relative_barcode (pathOrder f E).complex.boundary_sq isFirstSubcomplex_cut
    (pathOrder f E).isReduction h' a b).1, ha, hb,
    (pathOrder f E).isLow_vtx_edg_iff (pathOrder f E).isReduction]

/-- **S69 for the pair.** For any reduction of the relative matrix (the cut vertices' rows and
columns deleted) and a vertex `i ∉ E`: `i` dies in the pair exactly when some side binds, and the
edge that kills it has the greatest floor over the binding sides as its level. -/
theorem relative_barcode_eq_scan (hf : Function.Injective f)
    (hE : ∀ v ∈ E, v = 0 ∨ v = Fin.last n) [DecidablePred (IsCut (f := f) E)]
    {R' U' : Matrix {x // ¬ IsCut (f := f) E x} {x // ¬ IsCut (f := f) E x} (ZMod 2)}
    (h' : IsReduction (rel (IsCut (f := f) E) (pathOrder f E).complex.boundary) R' U')
    {i : Fin (n + 1)} (hi : i ∉ E) (a : {x // ¬ IsCut (f := f) E x})
    (ha : a.1 = (pathOrder f E).vtx i) :
    ((∃ b, IsLow R' a b) ↔ (deathLevel f E i).isSome) ∧
      ∀ b, IsLow R' a b →
        ∃ j, b.1 = (pathOrder f E).edg j ∧ deathLevel f E i = some (edgeLevel f j) := by
  have hR := (pathOrder f E).isReduction
  have hrel : ∀ b, IsLow R' a b ↔ IsLow (pathOrder f E).R₀ ((pathOrder f E).vtx i) b.1 :=
    fun b => by
      rw [(relative_barcode (pathOrder f E).complex.boundary_sq isFirstSubcomplex_cut hR h' a b).1,
        ha]
  obtain ⟨hiff, hkill⟩ := barcode_eq_scan hf hE hR hi
  refine ⟨⟨fun ⟨b, hb⟩ => hiff.1 ⟨b.1, (hrel b).1 hb⟩, fun hs => ?_⟩,
    fun b hb => hkill b.1 ((hrel b).1 hb)⟩
  obtain ⟨b', hb'⟩ := hiff.2 hs
  obtain ⟨j, -, rfl⟩ := ((pathOrder f E).isLow_iff hR _ _).1 hb'
  have hnc : ¬ IsCut (f := f) E ((pathOrder f E).edg j) := fun ⟨v, _, hv⟩ =>
    (pathOrder f E).vtx_ne_edg v j hv.symm
  exact ⟨⟨_, hnc⟩, (hrel _).2 hb'⟩

end List

end PathPersistence
