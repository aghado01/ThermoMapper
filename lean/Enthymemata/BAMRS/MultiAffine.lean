import Mathlib.Data.Fintype.Pi
import Mathlib.Order.Interval.Set.Pi
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Topology.Algebra.Order.Field
import Mathlib.Topology.Order.LocalExtr
import Mathlib.Topology.Constructions
import Mathlib.Topology.Instances.Real.Lemmas

/-!
# Degree-1 surfaces (S56)

Statement S56 of `issues/lean/free-knot-spline-statements-brief.md` (Tier 2). A surface of degree
1 in each coordinate on every cell of a box partition: at degree 1 peak inference is knot
inference. Points are `Fin d → ℝ`; the brief's two-variable statements are at `d = 2`.

* `IsMultiAffine`: affine in each coordinate with the others held fixed.
* `multiAffine_le_vertex`, `multiAffine_exists_vertex_max`, `multiAffine_exists_vertex_min`
  (S56a): on a box such a function attains its maximum and its minimum at a vertex, by fixing
  the coordinates one at a time.
* `strictLocalMaxOn_mem_breaks`, `strictLocalMinOn_mem_breaks` (S56b): on a surface affine in
  each coordinate on every cell of the lattice of axis breaks, a strict local extremum relative to
  the domain box is a lattice vertex. The domain's ends are breaks, so the boundary lattice is
  included. The surface need not be continuous for this.
* `weak_max_fills_line` (S56c): `1 − |T − ½|` has a weak local maximum at every point of the line
  `T = ½`, none strict; so the predicate is strict, as O3 asks for curves.
* `bilinear_critical_iff`, `bilinear_saddle` (S56d): for `d ≠ 0`, the one critical point of
  `a + bx + cy + dxy` is `(−c/d, −b/d)`, where the surface is `f₀ + d·s·t`: a saddle.
-/

open Set Filter Topology Function

namespace BAMRS

variable {d : ℕ}

/-- Affine in each coordinate, the others held fixed. -/
def IsMultiAffine (g : (Fin d → ℝ) → ℝ) : Prop :=
  ∀ x i, ∃ a c : ℝ, ∀ s, g (update x i s) = a + c * s

theorem IsMultiAffine.neg {g : (Fin d → ℝ) → ℝ} (hg : IsMultiAffine g) :
    IsMultiAffine fun x => -g x := fun x i => by
  obtain ⟨a, c, h⟩ := hg x i
  exact ⟨-a, -c, fun s => by change -g (update x i s) = _; rw [h]; ring⟩

/-- A strict local maximum relative to `D`. -/
def IsStrictLocalMaxOn (f : (Fin d → ℝ) → ℝ) (D : Set (Fin d → ℝ)) (x : Fin d → ℝ) : Prop :=
  ∀ᶠ y in 𝓝[D \ {x}] x, f y < f x

/-- A strict local minimum relative to `D`. -/
def IsStrictLocalMinOn (f : (Fin d → ℝ) → ℝ) (D : Set (Fin d → ℝ)) (x : Fin d → ℝ) : Prop :=
  ∀ᶠ y in 𝓝[D \ {x}] x, f x < f y

theorem affine_le_max_ends {a c L U s : ℝ} (hs : s ∈ Icc L U) :
    a + c * s ≤ max (a + c * L) (a + c * U) := by
  rcases le_total 0 c with hc | hc
  · exact le_max_of_le_right (by nlinarith [hs.2])
  · exact le_max_of_le_left (by nlinarith [hs.1])

/-! ### S56a -/

/-- Fixing the coordinates of `S` one at a time at an end of the box does not lower `g`. -/
theorem multiAffine_le_vertex_on {g : (Fin d → ℝ) → ℝ} (hg : IsMultiAffine g) {L U x : Fin d → ℝ}
    (hx : x ∈ Icc L U) (S : Finset (Fin d)) :
    ∃ v ∈ Icc L U, (∀ i ∈ S, v i = L i ∨ v i = U i) ∧ (∀ i ∉ S, v i = x i) ∧ g x ≤ g v := by
  classical
  induction S using Finset.induction_on with
  | empty => exact ⟨x, hx, fun _ h => absurd h (Finset.notMem_empty _), fun _ _ => rfl, le_rfl⟩
  | insert i S hiS ih =>
    obtain ⟨v, hv, hvS, hvx, hle⟩ := ih
    obtain ⟨a, c, hac⟩ := hg v i
    have hvi : v i ∈ Icc (L i) (U i) := ⟨hv.1 i, hv.2 i⟩
    have hend := affine_le_max_ends (a := a) (c := c) hvi
    have hgv : g v = a + c * v i := by rw [← hac, update_eq_self]
    have hLU : L i ≤ U i := hvi.1.trans hvi.2
    have hmem : ∀ e ∈ Icc (L i) (U i), update v i e ∈ Icc L U := fun e he =>
      ⟨fun j => by
        by_cases hj : j = i
        · subst hj; simpa using he.1
        · simpa [hj] using hv.1 j,
       fun j => by
        by_cases hj : j = i
        · subst hj; simpa using he.2
        · simpa [hj] using hv.2 j⟩
    rcases le_total (a + c * L i) (a + c * U i) with hm | hm
    · refine ⟨update v i (U i), hmem _ ⟨hLU, le_rfl⟩, fun j hj => ?_, fun j hj => ?_, ?_⟩
      · rcases Finset.mem_insert.1 hj with rfl | hjS
        · simp
        · rw [update_of_ne (by rintro rfl; exact hiS hjS)]; exact hvS j hjS
      · rw [update_of_ne (by rintro rfl; exact hj (Finset.mem_insert_self _ _))]
        exact hvx j fun h => hj (Finset.mem_insert_of_mem h)
      · rw [hac]; rw [max_eq_right hm] at hend; linarith
    · refine ⟨update v i (L i), hmem _ ⟨le_rfl, hLU⟩, fun j hj => ?_, fun j hj => ?_, ?_⟩
      · rcases Finset.mem_insert.1 hj with rfl | hjS
        · simp
        · rw [update_of_ne (by rintro rfl; exact hiS hjS)]; exact hvS j hjS
      · rw [update_of_ne (by rintro rfl; exact hj (Finset.mem_insert_self _ _))]
        exact hvx j fun h => hj (Finset.mem_insert_of_mem h)
      · rw [hac]; rw [max_eq_left hm] at hend; linarith

/-- **S56a.** Every value on the box is at most a value at a vertex. -/
theorem multiAffine_le_vertex {g : (Fin d → ℝ) → ℝ} (hg : IsMultiAffine g) {L U x : Fin d → ℝ}
    (hx : x ∈ Icc L U) : ∃ v ∈ Icc L U, (∀ i, v i = L i ∨ v i = U i) ∧ g x ≤ g v := by
  obtain ⟨v, hv, hvS, -, hle⟩ := multiAffine_le_vertex_on hg hx Finset.univ
  exact ⟨v, hv, fun i => hvS i (Finset.mem_univ i), hle⟩

/-- The vertex of the box picked by a choice of end per coordinate. -/
def vertexOf (L U : Fin d → ℝ) (b : Fin d → Bool) : Fin d → ℝ := fun i => if b i then U i else L i

/-- **S56a.** A multi-affine function attains its maximum on a box at a vertex. -/
theorem multiAffine_exists_vertex_max {g : (Fin d → ℝ) → ℝ} (hg : IsMultiAffine g)
    {L U : Fin d → ℝ} :
    ∃ v, (∀ i, v i = L i ∨ v i = U i) ∧ IsMaxOn g (Icc L U) v := by
  classical
  obtain ⟨b, -, hb⟩ := Finset.exists_max_image Finset.univ (fun b => g (vertexOf L U b))
    Finset.univ_nonempty
  refine ⟨vertexOf L U b, fun i => ?_, fun x hx => ?_⟩
  · unfold vertexOf; split_ifs <;> simp
  · obtain ⟨v, -, hv, hle⟩ := multiAffine_le_vertex hg hx
    have hvb : v = vertexOf L U (fun i => decide (v i = U i)) := by
      funext i
      unfold vertexOf
      by_cases h : v i = U i
      · simp [h]
      · simp only [h, decide_false, Bool.false_eq_true, if_false]
        exact (hv i).resolve_right h
    have := hb (fun i => decide (v i = U i)) (Finset.mem_univ _)
    rw [← hvb] at this
    exact hle.trans this

/-- **S56a.** And its minimum. -/
theorem multiAffine_exists_vertex_min {g : (Fin d → ℝ) → ℝ} (hg : IsMultiAffine g)
    {L U : Fin d → ℝ} :
    ∃ v, (∀ i, v i = L i ∨ v i = U i) ∧ IsMinOn g (Icc L U) v := by
  obtain ⟨v, hv, hmax⟩ := multiAffine_exists_vertex_max hg.neg (L := L) (U := U)
  exact ⟨v, hv, fun x hx => by have := hmax hx; simp only [mem_setOf_eq] at this ⊢; linarith⟩

/-! ### S56b -/

/-- The surface is affine in each coordinate on every cell of the lattice of axis breaks `B`: on
any box whose sides hold no break in their interiors, it agrees with a multi-affine function. -/
def CellwiseMultiAffine (B : Fin d → Finset ℝ) (f : (Fin d → ℝ) → ℝ) : Prop :=
  ∀ L U : Fin d → ℝ, (∀ i, L i < U i ∧ ∀ b ∈ B i, b ≤ L i ∨ U i ≤ b) →
    ∃ g, IsMultiAffine g ∧ ∀ x ∈ Icc L U, f x = g x

theorem CellwiseMultiAffine.neg {B : Fin d → Finset ℝ} {f : (Fin d → ℝ) → ℝ}
    (hf : CellwiseMultiAffine B f) : CellwiseMultiAffine B fun x => -f x := fun L U h => by
  obtain ⟨g, hg, hfg⟩ := hf L U h
  exact ⟨fun x => -g x, hg.neg, fun x hx => by change -f x = -g x; rw [hfg x hx]⟩

/-- The span of axis `B` around `t`: `t` itself when it is a break, the gap otherwise, with the
next break above (or `t + 1`) as its top. -/
theorem exists_axis_span (B : Finset ℝ) (t : ℝ) :
    ∃ l u, l ≤ t ∧ t < u ∧ (t ∉ B → l < t) ∧ ∀ b ∈ B, b ≤ l ∨ u ≤ b := by
  classical
  obtain ⟨u, htu, hu⟩ : ∃ u, t < u ∧ ∀ b ∈ B, b ≤ t ∨ u ≤ b := by
    by_cases h : (B.filter (t < ·)).Nonempty
    · refine ⟨(B.filter (t < ·)).min' h, (Finset.mem_filter.1 (Finset.min'_mem _ h)).2,
        fun b hb => ?_⟩
      by_cases htb : t < b
      · exact Or.inr (Finset.min'_le _ b (Finset.mem_filter.2 ⟨hb, htb⟩))
      · exact Or.inl (not_lt.1 htb)
    · refine ⟨t + 1, by linarith, fun b hb => Or.inl ?_⟩
      by_contra htb
      exact h ⟨b, Finset.mem_filter.2 ⟨hb, not_le.1 htb⟩⟩
  by_cases htB : t ∈ B
  · exact ⟨t, u, le_rfl, htu, fun h => absurd htB h, hu⟩
  · obtain ⟨l, hlt, hl⟩ : ∃ l, l < t ∧ ∀ b ∈ B, b ≤ l ∨ t ≤ b := by
      by_cases h : (B.filter (· < t)).Nonempty
      · refine ⟨(B.filter (· < t)).max' h, (Finset.mem_filter.1 (Finset.max'_mem _ h)).2,
          fun b hb => ?_⟩
        by_cases hbt : b < t
        · exact Or.inl (Finset.le_max' _ b (Finset.mem_filter.2 ⟨hb, hbt⟩))
        · exact Or.inr (not_lt.1 hbt)
      · refine ⟨t - 1, by linarith, fun b hb => Or.inr ?_⟩
        by_contra hbt
        exact h ⟨b, Finset.mem_filter.2 ⟨hb, not_le.1 hbt⟩⟩
    refine ⟨l, u, hlt.le, htu, fun _ => hlt, fun b hb => ?_⟩
    rcases hl b hb with h | h
    · exact Or.inl h
    · rcases hu b hb with h' | h'
      · exact absurd (le_antisymm h' h ▸ hb) htB
      · exact Or.inr h'

/-- **S56b.** On a surface affine in each coordinate on every cell, a strict local maximum
relative to the domain box `Icc Lo Hi`, whose ends are breaks, has every coordinate at a break:
it is a lattice vertex. -/
theorem strictLocalMaxOn_mem_breaks {B : Fin d → Finset ℝ} {f : (Fin d → ℝ) → ℝ}
    (hf : CellwiseMultiAffine B f) {Lo Hi x : Fin d → ℝ}
    (hLo : ∀ i, Lo i ∈ B i) (hHi : ∀ i, Hi i ∈ B i) (hx : x ∈ Icc Lo Hi)
    (hmax : IsStrictLocalMaxOn f (Icc Lo Hi) x) : ∀ i, x i ∈ B i := by
  classical
  intro i
  by_contra hxi
  choose l u hlx hxu hlt hgap using fun j => exists_axis_span (B j) (x j)
  obtain ⟨g, hg, hfg⟩ := hf l u fun j => ⟨(hlx j).trans_lt (hxu j), hgap j⟩
  obtain ⟨a, c, hac⟩ := hg x i
  have hLoi : Lo i < x i := lt_of_le_of_ne (hx.1 i) fun h => hxi (h ▸ hLo i)
  have hHii : x i < Hi i := lt_of_le_of_ne (hx.2 i) fun h => hxi (h.symm ▸ hHi i)
  have hli : l i < x i := hlt i hxi
  -- Along coordinate `i`, near `x i`, the surface is `a + c·s` and stays in the domain.
  have hline : ∀ s ∈ Ioo (max (l i) (Lo i)) (min (u i) (Hi i)),
      update x i s ∈ Icc Lo Hi ∧ f (update x i s) = a + c * s := by
    intro s hs
    have hs1 := (max_lt_iff.1 hs.1)
    have hs2 := (lt_min_iff.1 hs.2)
    refine ⟨⟨fun j => ?_, fun j => ?_⟩, ?_⟩
    · by_cases hj : j = i
      · subst hj; simpa using hs1.2.le
      · simpa [hj] using hx.1 j
    · by_cases hj : j = i
      · subst hj; simpa using hs2.2.le
      · simpa [hj] using hx.2 j
    · rw [hfg _ ⟨fun j => ?_, fun j => ?_⟩, hac]
      · by_cases hj : j = i
        · subst hj; simpa using hs1.1.le
        · simpa [hj] using hlx j
      · by_cases hj : j = i
        · subst hj; simpa using hs2.1.le
        · simpa [hj] using (hxu j).le
  have hxval : f x = a + c * x i := by
    have := (hline (x i) ⟨max_lt hli hLoi, lt_min (hxu i) hHii⟩).2
    rwa [update_eq_self] at this
  have hIoo : Ioo (max (l i) (Lo i)) (min (u i) (Hi i)) ∈ 𝓝 (x i) :=
    Ioo_mem_nhds (max_lt hli hLoi) (lt_min (hxu i) hHii)
  have htend : Tendsto (fun s => update x i s) (𝓝[≠] (x i)) (𝓝[Icc Lo Hi \ {x}] x) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have hc : Continuous fun s => update x i s := continuous_const.update i continuous_id
      exact (hc.tendsto' (x i) x (update_eq_self i x)).mono_left nhdsWithin_le_nhds
    · filter_upwards [nhdsWithin_le_nhds hIoo, self_mem_nhdsWithin] with s hs hsx
      refine ⟨(hline s hs).1, fun heq => hsx ?_⟩
      have := congrFun heq i
      simpa using this
  have hev : ∀ᶠ s in 𝓝[≠] (x i), c * (s - x i) < 0 := by
    filter_upwards [htend.eventually hmax, nhdsWithin_le_nhds hIoo] with s hs hsI
    rw [(hline s hsI).2, hxval] at hs
    linarith
  have hgt : ∀ᶠ s in 𝓝[>] (x i), c * (s - x i) < 0 :=
    hev.filter_mono (nhdsWithin_mono _ fun s hs => ne_of_gt hs)
  have hlt' : ∀ᶠ s in 𝓝[<] (x i), c * (s - x i) < 0 :=
    hev.filter_mono (nhdsWithin_mono _ fun s hs => ne_of_lt hs)
  obtain ⟨s₁, hs₁, hs₁'⟩ := (hgt.and self_mem_nhdsWithin).exists
  obtain ⟨s₂, hs₂, hs₂'⟩ := (hlt'.and self_mem_nhdsWithin).exists
  have h1 : 0 < s₁ - x i := sub_pos.2 hs₁'
  have h2 : s₂ - x i < 0 := sub_neg.2 hs₂'
  nlinarith

/-- **S56b**, minima. -/
theorem strictLocalMinOn_mem_breaks {B : Fin d → Finset ℝ} {f : (Fin d → ℝ) → ℝ}
    (hf : CellwiseMultiAffine B f) {Lo Hi x : Fin d → ℝ}
    (hLo : ∀ i, Lo i ∈ B i) (hHi : ∀ i, Hi i ∈ B i) (hx : x ∈ Icc Lo Hi)
    (hmin : IsStrictLocalMinOn f (Icc Lo Hi) x) : ∀ i, x i ∈ B i :=
  strictLocalMaxOn_mem_breaks hf.neg hLo hHi hx (hmin.mono fun _ h => neg_lt_neg h)

/-! ### S56c -/

/-- The ridge `1 − |T − ½|`, constant in `θ`. -/
noncomputable def ridgeLine (x : Fin 2 → ℝ) : ℝ := 1 - |x 0 - 1 / 2|

/-- **S56c.** A weak maximum can fill a line: every point with `T = ½` is a local maximum of the
ridge, and none is strict. -/
theorem weak_max_fills_line (θ : ℝ) :
    IsLocalMax ridgeLine ![1 / 2, θ] ∧
      ∀ U ∈ 𝓝 (![1 / 2, θ] : Fin 2 → ℝ), ∃ y ∈ U, y ≠ ![1 / 2, θ] ∧
        ridgeLine y = ridgeLine ![1 / 2, θ] := by
  refine ⟨Eventually.of_forall fun y => ?_, fun U hU => ?_⟩
  · simp only [ridgeLine, Matrix.cons_val_zero, sub_self, abs_zero, sub_zero]
    linarith [abs_nonneg (y 0 - 1 / 2)]
  · have hc : Continuous fun t : ℝ => (![1 / 2, t] : Fin 2 → ℝ) := by
      refine continuous_pi fun j => ?_
      fin_cases j
      · exact continuous_const
      · exact continuous_id
    have hev : ∀ᶠ t in 𝓝[≠] θ, (![1 / 2, t] : Fin 2 → ℝ) ∈ U :=
      (hc.tendsto θ).eventually (mem_of_superset hU fun _ h => h) |>.filter_mono
        nhdsWithin_le_nhds
    obtain ⟨t, htU, htθ⟩ := (hev.and self_mem_nhdsWithin).exists
    refine ⟨![1 / 2, t], htU, fun h => htθ ?_, by simp [ridgeLine]⟩
    simpa using congrFun h 1

/-- The ridge is affine in each coordinate on each side of `T = ½`. -/
example : IsMultiAffine (fun x : Fin 2 → ℝ => 1 / 2 + x 0) ∧
    IsMultiAffine (fun x : Fin 2 → ℝ => 3 / 2 - x 0) := by
  refine ⟨fun x i => ?_, fun x i => ?_⟩ <;> fin_cases i
  · exact ⟨1 / 2, 1, fun s => by simp⟩
  · exact ⟨1 / 2 + x 0, 0, fun s => by simp⟩
  · exact ⟨3 / 2, -1, fun s => by simp; ring⟩
  · exact ⟨3 / 2 - x 0, 0, fun s => by simp⟩

/-! ### S56d -/

/-- **S56d.** For `d ≠ 0`, `(x, y)` is a critical point of `a + bx + cy + dxy` exactly at
`(−c/d, −b/d)`. -/
theorem bilinear_critical_iff {b c d' : ℝ} (hd : d' ≠ 0) (x y : ℝ) :
    (b + d' * y = 0 ∧ c + d' * x = 0) ↔ (x = -c / d' ∧ y = -b / d') := by
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨?_, ?_⟩ <;> field_simp <;> linarith
  · rintro ⟨rfl, rfl⟩
    constructor <;> field_simp <;> ring

/-- **S56d.** About the critical point the surface is `f₀ + d·s·t`. -/
theorem bilinear_about_critical {a b c d' : ℝ} (hd : d' ≠ 0) (s t : ℝ) :
    a + b * (-c / d' + s) + c * (-b / d' + t) + d' * (-c / d' + s) * (-b / d' + t) =
      (a + b * (-c / d') + c * (-b / d') + d' * (-c / d') * (-b / d')) + d' * s * t := by
  field_simp
  ring

/-- **S56d.** So it is a saddle: along `s = t` and `s = −t` the surface leaves `f₀` on opposite
sides, at every distance. -/
theorem bilinear_saddle {a b c d' : ℝ} (hd : d' ≠ 0) {s : ℝ} (hs : s ≠ 0) :
    let F := fun x y => a + b * x + c * y + d' * x * y
    (F (-c / d' + s) (-b / d' + s) - F (-c / d') (-b / d')) *
      (F (-c / d' + s) (-b / d' - s) - F (-c / d') (-b / d')) < 0 := by
  intro F
  have h1 : F (-c / d' + s) (-b / d' + s) - F (-c / d') (-b / d') = d' * s * s := by
    simp only [F]; field_simp; ring
  have h2 : F (-c / d' + s) (-b / d' - s) - F (-c / d') (-b / d') = -(d' * s * s) := by
    simp only [F]; field_simp; ring
  rw [h1, h2, mul_neg]
  have : 0 < d' * s * s * (d' * s * s) := mul_self_pos.2 (mul_ne_zero (mul_ne_zero hd hs) hs)
  linarith

/-! ### Witnesses -/

/-- S56a on `x₀x₁` over `[−1, 2]²`: its maximum is at a vertex. -/
example : ∃ v, (∀ i, v i = (fun _ : Fin 2 => (-1 : ℝ)) i ∨ v i = (fun _ : Fin 2 => (2 : ℝ)) i) ∧
    IsMaxOn (fun x : Fin 2 → ℝ => x 0 * x 1) (Icc (fun _ => -1) fun _ => 2) v := by
  refine multiAffine_exists_vertex_max (fun x i => ?_)
  fin_cases i
  · exact ⟨0, x 1, fun s => by simp [mul_comm]⟩
  · exact ⟨0, x 0, fun s => by simp⟩

/-- S56b's hypotheses on `x₀x₁`, a single cell with breaks `{−1, 2}` on each axis. -/
example : CellwiseMultiAffine (fun _ : Fin 2 => ({-1, 2} : Finset ℝ))
    (fun x : Fin 2 → ℝ => x 0 * x 1) := fun _ _ _ =>
  ⟨fun x => x 0 * x 1, fun x i => by
    fin_cases i
    · exact ⟨0, x 1, fun s => by simp [mul_comm]⟩
    · exact ⟨0, x 0, fun s => by simp⟩, fun _ _ => rfl⟩

/-- S56d at `a = 0, b = 1, c = 2, d = 1`: the saddle is at `(−2, −1)`. -/
example : (1 + 1 * (-1 : ℝ) = 0 ∧ 2 + 1 * (-2 : ℝ) = 0) := by
  rw [bilinear_critical_iff one_ne_zero]; norm_num

end BAMRS
