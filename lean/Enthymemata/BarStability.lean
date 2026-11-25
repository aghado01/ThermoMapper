import Enthymemata.BarMultiset
import Mathlib.Tactic.LinearCombination

/-!
# Stability of the bar multiset on lists (S77)

Statement S77 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, on the bar
multiset of `BarMultiset.lean`.

* `BarClose ε`: two bars within `ε`, births within `ε` and deaths within `ε`, or both never dying.
* `barMultiset_stable` (S77): for lists `f`, `h` of one length with `|fᵢ − hᵢ| ≤ ε` and any cut set
  `E`, there is a bijection between the bars of `f` and of `h`, zero lengths included, matching
  each bar to one within `ε` (`Multiset.Rel (BarClose ε)`), so the bar that never dies goes to the
  bar that never dies.

The proof follows the straight path `lerp f h t` from `f` to `h`. Two vertex values cross at most
once along it unless they agree all the way, so the crossings are finitely many (`crossings`).
Between two consecutive crossings one filtration order is level-compatible with every list of the
closed stretch (`levelCompatible_lerp`), so by S75a it reads the bars of each, and with the order
fixed every bar moves no faster than the list (`bars_close`). The stretches compose.
-/

open Finset

namespace PathPersistence

variable {n : ℕ}

/-! ### Close bars -/

/-- Two bars are within `ε`: their births, and their deaths, differ by at most `ε`, a death `none`
matching only `none`. -/
def BarClose (ε : ℝ) (x y : ℝ × Option ℝ) : Prop :=
  |x.1 - y.1| ≤ ε ∧ Option.Rel (fun d d' => |d - d'| ≤ ε) x.2 y.2

theorem barClose_refl {ε : ℝ} (hε : 0 ≤ ε) (x : ℝ × Option ℝ) : BarClose ε x x := by
  refine ⟨by simpa using hε, ?_⟩
  rcases x with ⟨b, _ | d⟩
  · exact Option.Rel.none
  · exact Option.Rel.some (by simpa using hε)

theorem BarClose.trans {ε ε' : ℝ} {x y z : ℝ × Option ℝ} (h₁ : BarClose ε x y)
    (h₂ : BarClose ε' y z) : BarClose (ε + ε') x z := by
  obtain ⟨xb, xd⟩ := x
  obtain ⟨yb, yd⟩ := y
  obtain ⟨zb, zd⟩ := z
  simp only [BarClose] at h₁ h₂ ⊢
  refine ⟨(abs_sub_le _ _ _).trans (add_le_add h₁.1 h₂.1), ?_⟩
  rcases h₁ with ⟨-, h₁⟩
  rcases h₂ with ⟨-, h₂⟩
  cases h₁ with
  | none => cases h₂; exact Option.Rel.none
  | some h₁ =>
    cases h₂ with
    | some h₂ => exact Option.Rel.some ((abs_sub_le _ _ _).trans (add_le_add h₁ h₂))

theorem BarClose.mono {ε ε' : ℝ} {x y : ℝ × Option ℝ} (h : BarClose ε x y) (hε : ε ≤ ε') :
    BarClose ε' x y := by
  obtain ⟨xb, xd⟩ := x
  obtain ⟨yb, yd⟩ := y
  simp only [BarClose] at h ⊢
  refine ⟨h.1.trans hε, ?_⟩
  rcases h with ⟨-, h⟩
  cases h with
  | none => exact Option.Rel.none
  | some h => exact Option.Rel.some (h.trans hε)

/-- Matchings compose. -/
theorem rel_comp {α β γ : Type*} {r : α → β → Prop} {p : β → γ → Prop} {s : Multiset α}
    {t : Multiset β} {u : Multiset γ} (h₁ : Multiset.Rel r s t) (h₂ : Multiset.Rel p t u) :
    Multiset.Rel (fun a c => ∃ b, r a b ∧ p b c) s u := by
  induction t using Multiset.induction_on generalizing s u with
  | empty =>
    rw [Multiset.rel_zero_right.1 h₁, Multiset.rel_zero_left.1 h₂]
    exact Multiset.Rel.zero
  | cons b t ih =>
    obtain ⟨a, s', hab, hs', rfl⟩ := Multiset.rel_cons_right.1 h₁
    obtain ⟨c, u', hbc, hu', rfl⟩ := Multiset.rel_cons_left.1 h₂
    exact Multiset.Rel.cons ⟨b, hab, hbc⟩ (ih hs' hu')

/-- Matchings within `ε` and `ε'` compose to one within `ε + ε'`. -/
theorem rel_barClose_trans {ε ε' : ℝ} {A B C : Multiset (ℝ × Option ℝ)}
    (h₁ : Multiset.Rel (BarClose ε) A B) (h₂ : Multiset.Rel (BarClose ε') B C) :
    Multiset.Rel (BarClose (ε + ε')) A C :=
  (rel_comp h₁ h₂).mono fun _ _ _ _ ⟨_, hab, hbc⟩ => hab.trans hbc

/-! ### With the order fixed -/

/-- **With the order fixed, every bar moves no faster than the list:** births are values of
vertices and deaths minima of two. -/
theorem bars_close (O : PathOrder n) (E : Finset (Fin (n + 1))) {g g' : Fin (n + 1) → ℝ}
    {δ : ℝ} (h : ∀ i, |g i - g' i| ≤ δ) :
    Multiset.Rel (BarClose δ) (O.bars g E) (O.bars g' E) := by
  unfold PathOrder.bars
  rw [Multiset.rel_map]
  refine Multiset.rel_refl_of_refl_on fun v _ => ⟨h v, ?_⟩
  cases O.killer v with
  | none => exact Option.Rel.none
  | some j =>
    exact Option.Rel.some ((abs_min_sub_min_le_max _ _ _ _).trans (max_le (h _) (h _)))

/-! ### The straight path -/

/-- The straight path from `f` to `h`. -/
def lerp (f h : Fin (n + 1) → ℝ) (t : ℝ) : Fin (n + 1) → ℝ := fun i => f i + t * (h i - f i)

/-- The parameters at which two vertex values may cross on the straight path. -/
noncomputable def crossings (f h : Fin (n + 1) → ℝ) : Finset ℝ :=
  (univ ×ˢ univ).image fun uw : Fin (n + 1) × Fin (n + 1) =>
    (f uw.1 - f uw.2) / ((f uw.1 - f uw.2) - (h uw.1 - h uw.2))

/-- Two values that do not agree all the way meet only at a crossing. -/
theorem mem_crossings {f h : Fin (n + 1) → ℝ} {u w : Fin (n + 1)} {ξ : ℝ}
    (heq : lerp f h ξ u = lerp f h ξ w) (hne : ¬ (f u = f w ∧ h u = h w)) :
    ξ ∈ crossings f h := by
  refine mem_image.2 ⟨(u, w), mem_product.2 ⟨mem_univ _, mem_univ _⟩, ?_⟩
  simp only [lerp] at heq
  have hd : (f u - f w) - (h u - h w) ≠ 0 := by
    intro hd
    have h1 : f u - f w + ξ * ((h u - h w) - (f u - f w)) = 0 := by linear_combination heq
    rw [show (h u - h w) - (f u - f w) = 0 by linarith, mul_zero, add_zero] at h1
    exact hne ⟨by linarith, by linarith⟩
  change (f u - f w) / ((f u - f w) - (h u - h w)) = ξ
  rw [div_eq_iff hd]
  linear_combination heq

/-- An affine function negative at `x` and not negative at `y` vanishes strictly past `x` toward
`y`, at `y` or before. -/
theorem exists_zero_affine {α β x y : ℝ} (hx : α + β * x < 0) (hy : 0 ≤ α + β * y) :
    ∃ ξ, α + β * ξ = 0 ∧ (x < ξ ∧ ξ ≤ y ∨ y ≤ ξ ∧ ξ < x) := by
  have hβ : β ≠ 0 := by rintro rfl; linarith
  refine ⟨-α / β, by field_simp; ring, ?_⟩
  rcases lt_or_gt_of_ne hβ with hb | hb
  · right
    constructor
    · rw [le_div_iff_of_neg hb]; linarith
    · rw [div_lt_iff_of_neg hb]; linarith
  · left
    constructor
    · rw [lt_div_iff₀ hb]; linarith
    · rw [div_le_iff₀ hb]; linarith

/-- **One order for a stretch with no crossing inside:** the filtration order of the stretch's
midpoint is level-compatible with the list at every point of the closed stretch. -/
theorem levelCompatible_lerp {f h : Fin (n + 1) → ℝ} (E : Finset (Fin (n + 1))) {a b t : ℝ}
    (ht : t ∈ Set.Icc a b) (hZ : ∀ z ∈ crossings f h, z ∉ Set.Ioo a b) :
    (pathOrder (lerp f h ((a + b) / 2)) E).LevelCompatible (lerp f h t) E := by
  have hmono : ∀ u w, lerp f h t u < lerp f h t w →
      lerp f h ((a + b) / 2) u < lerp f h ((a + b) / 2) w := by
    intro u w hlt
    by_contra hge
    push Not at hge
    have key : ∀ s, lerp f h s u - lerp f h s w =
        (f u - f w) + ((h u - f u) - (h w - f w)) * s := fun s => by simp only [lerp]; ring
    obtain ⟨ξ, hξ, hpos⟩ := exists_zero_affine (x := t) (y := (a + b) / 2)
      (by rw [← key]; linarith) (by rw [← key]; linarith)
    have hξI : ξ ∈ Set.Ioo a b := by
      obtain ⟨h1, h2⟩ := ht
      rcases hpos with ⟨p1, p2⟩ | ⟨p1, p2⟩
      · exact ⟨by linarith, by linarith⟩
      · exact ⟨by linarith, by linarith⟩
    refine hZ ξ (mem_crossings (u := u) (w := w) ?_ fun ⟨e1, e2⟩ => ?_) hξI
    · linarith [key ξ]
    · have := key t
      rw [e1, e2] at this
      linarith
  exact ⟨(pathOrder_levelCompatible _ E).1, fun c d hc hd hl =>
    (pathOrder_levelCompatible _ E).2 c d hc hd (level_lt_of_refines hmono hl)⟩

/-- **The interpolation argument.** Along the straight path, the bars at `a` and at `b` are matched
within `(b − a) ε`. -/
theorem bars_rel_lerp {f h : Fin (n + 1) → ℝ} (E : Finset (Fin (n + 1))) {ε : ℝ}
    (hε : ∀ i, |h i - f i| ≤ ε) {a b : ℝ} (_hab : a ≤ b) :
    Multiset.Rel (BarClose ((b - a) * ε)) (barMultiset (lerp f h a) E)
      (barMultiset (lerp f h b) E) := by
  classical
  induction hk : ((crossings f h).filter (· ∈ Set.Ioo a b)).card using Nat.strong_induction_on
    generalizing a b with
  | _ k ih =>
    by_cases hZ : ∃ z ∈ crossings f h, z ∈ Set.Ioo a b
    · obtain ⟨z, hz, hzab⟩ := hZ
      have hlt : ∀ a' b', a ≤ a' → b' ≤ b → z ∉ Set.Ioo a' b' →
          ((crossings f h).filter (· ∈ Set.Ioo a' b')).card < k := by
        intro a' b' ha hb hzn
        rw [← hk]
        refine card_lt_card ⟨fun y hy => ?_, fun hsub => ?_⟩
        · obtain ⟨hy, h1, h2⟩ := mem_filter.1 hy
          exact mem_filter.2 ⟨hy, lt_of_le_of_lt ha h1, lt_of_lt_of_le h2 hb⟩
        · exact hzn (mem_filter.1 (hsub (mem_filter.2 ⟨hz, hzab⟩))).2
      have h1 := ih _ (hlt a z le_rfl hzab.2.le fun h => lt_irrefl z h.2) hzab.1.le rfl
      have h2 := ih _ (hlt z b hzab.1.le le_rfl fun h => lt_irrefl z h.1) hzab.2.le rfl
      have := rel_barClose_trans h1 h2
      rwa [← add_mul, sub_add_sub_cancel'] at this
    · push Not at hZ
      have hδ : ∀ i, |lerp f h a i - lerp f h b i| ≤ (b - a) * ε := fun i => by
        have : lerp f h a i - lerp f h b i = (a - b) * (h i - f i) := by simp only [lerp]; ring
        rw [this, abs_mul, abs_of_nonpos (by linarith), neg_sub]
        exact mul_le_mul_of_nonneg_left (hε i) (by linarith)
      rcases _hab.lt_or_eq with hab | rfl
      · rw [← (levelCompatible_lerp E ⟨le_rfl, hab.le⟩ hZ).bars_eq,
          ← (levelCompatible_lerp E ⟨hab.le, le_rfl⟩ hZ).bars_eq]
        exact bars_close _ E hδ
      · rw [sub_self, zero_mul]
        exact Multiset.rel_refl_of_refl_on fun x _ => barClose_refl le_rfl x

/-- **S77, stability on lists of one length, under any cut set.** If `|fᵢ − hᵢ| ≤ ε` at every
`i`, the bars of `f` and of `h` under `E` are matched one to one, zero lengths included, each bar
to one whose birth and death differ by at most `ε`, the bar that never dies to the bar that never
dies. -/
theorem barMultiset_stable (E : Finset (Fin (n + 1))) {f h : Fin (n + 1) → ℝ} {ε : ℝ}
    (hε : ∀ i, |f i - h i| ≤ ε) :
    Multiset.Rel (BarClose ε) (barMultiset f E) (barMultiset h E) := by
  have := bars_rel_lerp E (f := f) (h := h) (fun i => by rw [abs_sub_comm]; exact hε i)
    zero_le_one
  have h0 : lerp f h 0 = f := funext fun i => by simp [lerp]
  have h1 : lerp f h 1 = h := funext fun i => by simp [lerp]
  rwa [h0, h1, sub_zero, one_mul] at this

end PathPersistence
