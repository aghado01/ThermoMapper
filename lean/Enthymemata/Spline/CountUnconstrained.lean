import Enthymemata.BARS
import Enthymemata.Spline.PiecewisePoly

/-!
# Any three counts (S51c)

Statement S51c of `issues/lean/free-knot-spline-statements-brief.md`, the revisions note's
`count_of_mean_unconstrained (m n k)`: any three peak counts are attained by two curves and their
mean. The gluing is the carrier's.

* `hatAt`, `hatSum`: hats of half-base one at the integers, and their sums `Σ vᵢ·hatᵢ`, curves of
  the carrier of order 0. On `[j, j + 1]` a sum is the chord through `v j` and `v (j + 1)`
  (`hatSum_eval_span`), and at a node it is the node's value (`hatSum_eval_node`).
* `peakCount_eq_of_deriv_hatSum`: a function whose derivative is such a sum, with every node value
  nonzero, has on `[0, N − 1]` exactly one local maximum for each `+ → −` change in the node
  values, and none other.
* `count_of_mean_unconstrained`: with the antiderivatives of three hat sums whose node sequences
  are laid out in blocks (one block per wanted maximum of `f`, of `g`, or of the mean), the counts
  are `m`, `n` and `k`. The mean's derivative is the hat sum of the averaged nodes, so its count
  is read the same way.
-/

open Set Filter Topology Polynomial

namespace Spline

namespace PiecewisePoly

/-! ### Hats -/

/-- The hat of half-base one at `j`. -/
noncomputable def hatAt (j : ℝ) : PiecewisePoly where
  breaks := {j - 1, j, j + 1}
  piece x := if x < j - 1 then 0 else if x < j then X - C (j - 1)
    else if x < j + 1 then C (j + 1) - X else 0
  piece_eq x y hxy h := by
    have key : ∀ τ ∈ ({j - 1, j, j + 1} : Finset ℝ), (x < τ ↔ y < τ) := fun τ hτ => by
      rcases h τ hτ with h' | h'
      · exact ⟨fun hx => absurd h' (not_le.2 hx), fun hy => absurd (h'.trans hxy) (not_le.2 hy)⟩
      · exact ⟨fun _ => h', fun _ => lt_of_le_of_lt hxy h'⟩
    simp only [key (j - 1) (by simp), key j (by simp), key (j + 1) (by simp)]

theorem hatAt_eval (j x : ℝ) : (hatAt j).eval x = max 0 (1 - |x - j|) := by
  simp only [eval, hatAt]
  split_ifs with h1 h2 h3
  · rw [eval_zero, max_eq_left (by rw [abs_of_neg (by linarith)]; linarith)]
  · rw [abs_of_neg (by linarith), max_eq_right (by linarith)]
    simp only [Polynomial.eval_sub, eval_X, eval_C]; ring
  · rw [abs_of_nonneg (by linarith), max_eq_right (by linarith)]
    simp only [Polynomial.eval_sub, eval_X, eval_C]; ring
  · rw [eval_zero, max_eq_left (by rw [abs_of_nonneg (by linarith)]; linarith)]

theorem hatAt_agreeOrder (j : ℝ) : (hatAt j).AgreeOrder 0 := by
  have hb : ∀ c ∈ (hatAt j).breaks, c = j - 1 ∨ c = j ∨ c = j + 1 := fun c hc => by
    simpa [hatAt] using hc
  refine (hatAt j).agreeOrder_of_breaks fun b hbm => ?_
  have hcont : ∀ x, ∀ y, x < y → (hatAt j).NoBreakBetween x y →
      (hatAt j).eval y = ((hatAt j).piece x).eval y → ∀ i ≤ 0,
        (derivative^[i] ((hatAt j).piece x)).eval y =
          (derivative^[i] ((hatAt j).piece y)).eval y := fun x y _ _ hv i hi => by
    rw [Nat.le_zero.1 hi]; exact hv.symm
  refine ⟨b - 1 / 2, by linarith, fun c hc => ?_, hcont _ _ (by linarith) ?_ ?_⟩
  · rcases hb b hbm with rfl | rfl | rfl <;> rcases hb c hc with rfl | rfl | rfl <;>
      first | (left; linarith) | (right; linarith)
  · intro c hc
    rcases hb b hbm with rfl | rfl | rfl <;> rcases hb c hc with rfl | rfl | rfl <;>
      first | (left; linarith) | (right; linarith)
  · rw [hatAt_eval]
    rcases hb b hbm with rfl | rfl | rfl
    · simp only [hatAt]
      rw [if_pos (by linarith)]
      rw [abs_of_nonpos (by linarith), max_eq_left (by linarith), eval_zero]
    · simp only [hatAt]
      rw [if_neg (by linarith), if_pos (by linarith)]
      simp only [Polynomial.eval_sub, eval_X, eval_C]
      rw [abs_of_nonpos (by linarith), max_eq_right (by linarith)]; ring
    · simp only [hatAt]
      rw [if_neg (by linarith), if_neg (by linarith), if_pos (by linarith)]
      simp only [Polynomial.eval_sub, eval_X, eval_C]
      rw [abs_of_nonneg (by linarith), max_eq_left (by linarith)]; ring

/-- `Σ_{i < N} vᵢ·hatᵢ`. -/
noncomputable def hatSum (v : ℕ → ℝ) : ℕ → PiecewisePoly
  | 0 => ⟨∅, fun _ => 0, fun _ _ _ _ => rfl⟩
  | N + 1 => lincomb 1 (v N) (hatSum v N) (hatAt N)

theorem hatSum_eval (v : ℕ → ℝ) (N : ℕ) (x : ℝ) :
    (hatSum v N).eval x = ∑ i ∈ Finset.range N, v i * max 0 (1 - |x - i|) := by
  induction N with
  | zero => simp [hatSum, eval]
  | succ N ih => rw [hatSum, eval_lincomb, ih, Finset.sum_range_succ, hatAt_eval]; ring

theorem hatSum_agreeOrder (v : ℕ → ℝ) (N : ℕ) : (hatSum v N).AgreeOrder 0 := by
  induction N with
  | zero => exact fun _ _ _ _ _ _ => rfl
  | succ N ih => exact agreeOrder_lincomb _ _ ih (hatAt_agreeOrder _)

theorem hat_eq_zero {x : ℝ} {i : ℕ} (h : 1 ≤ |x - i|) : max 0 (1 - |x - i|) = 0 :=
  max_eq_left (by linarith)

/-- At a node the sum is the node's value. -/
theorem hatSum_eval_node (v : ℕ → ℝ) {N i : ℕ} (hi : i < N) : (hatSum v N).eval i = v i := by
  rw [hatSum_eval, Finset.sum_eq_single i]
  · simp
  · intro k _ hki
    rw [hat_eq_zero, mul_zero]
    have : (1 : ℝ) ≤ |(i : ℝ) - k| := by
      have hz : (i : ℤ) - k ≠ 0 := by omega
      have := Int.one_le_abs hz
      exact_mod_cast this
    exact this
  · intro h; exact absurd (Finset.mem_range.2 hi) h

/-- On `[j, j + 1]` the sum is the chord through `v j` and `v (j + 1)`. -/
theorem hatSum_eval_span (v : ℕ → ℝ) {N j : ℕ} (hj : j + 1 < N) {x : ℝ}
    (hx : x ∈ Icc (j : ℝ) (j + 1)) :
    (hatSum v N).eval x = v j * (1 - (x - j)) + v (j + 1) * (x - j) := by
  rw [hatSum_eval, Finset.sum_eq_add j (j + 1) (by omega)]
  · rw [abs_of_nonneg (by linarith [hx.1]), max_eq_right (by linarith [hx.2])]
    push_cast
    rw [abs_of_nonpos (by linarith [hx.2]), max_eq_right (by linarith [hx.1])]
    ring
  · intro c _ hc
    rw [hat_eq_zero, mul_zero]
    rcases lt_or_gt_of_ne hc.1 with hlt | hgt
    · have : (c : ℝ) + 1 ≤ j := by exact_mod_cast hlt
      rw [abs_of_nonneg (by linarith [hx.1])]; linarith [hx.1]
    · have : (j : ℝ) + 2 ≤ c := by
        have : j + 2 ≤ c := by omega
        exact_mod_cast this
      rw [abs_of_nonpos (by linarith [hx.2])]; linarith [hx.2]
  · intro h; exact absurd (Finset.mem_range.2 (by omega)) h
  · intro h; exact absurd (Finset.mem_range.2 hj) h

/-! ### Counting the maxima of an antiderivative of a hat sum -/

/-- On a span whose node values have opposite signs, the sum vanishes at `j + v j/(v j − v (j+1))`
and has the sign of `v j` before it and of `v (j + 1)` after it. -/
theorem hatSum_sign_on_span (v : ℕ → ℝ) {N j : ℕ} (hj : j + 1 < N) {x : ℝ}
    (hx : x ∈ Icc (j : ℝ) (j + 1)) :
    (hatSum v N).eval x * (v j - v (j + 1)) = (v j - v (j + 1)) * (v j - v (j + 1)) *
      ((j : ℝ) + v j / (v j - v (j + 1)) - x) ∨ v j = v (j + 1) := by
  by_cases h : v j = v (j + 1)
  · exact Or.inr h
  · left
    rw [hatSum_eval_span v hj hx]
    have : v j - v (j + 1) ≠ 0 := sub_ne_zero.2 h
    field_simp
    ring

/-- The local maxima of a function whose derivative is a hat sum with nonzero nodes: one inside
each span where the nodes go from positive to negative, at the chord's zero. -/
theorem peakCount_eq_of_deriv_hatSum (v : ℕ → ℝ) {N : ℕ} (hN : 1 ≤ N)
    (hv : ∀ i < N, v i ≠ 0) {F : ℝ → ℝ} (hF : ∀ x, HasDerivAt F ((hatSum v N).eval x) x) :
    BARS.peakCount F 0 ((N - 1 : ℕ) : ℝ) =
      ((Finset.range (N - 1)).filter fun j => 0 < v j ∧ v (j + 1) < 0).card := by
  classical
  set L := (hatSum v N).eval
  set z : ℕ → ℝ := fun j => (j : ℝ) + v j / (v j - v (j + 1))
  have hFc : Continuous F := continuous_iff_continuousAt.2 fun x => (hF x).continuousAt
  have hmono : ∀ {a b : ℝ}, a ≤ b → (∀ y ∈ Ioo a b, 0 < L y) → StrictMonoOn F (Icc a b) :=
    fun _ h => strictMonoOn_of_deriv_pos (convex_Icc _ _) hFc.continuousOn fun y hy => by
      rw [interior_Icc] at hy; rw [(hF y).deriv]; exact h y hy
  have hanti : ∀ {a b : ℝ}, a ≤ b → (∀ y ∈ Ioo a b, L y < 0) → StrictAntiOn F (Icc a b) :=
    fun _ h => strictAntiOn_of_deriv_neg (convex_Icc _ _) hFc.continuousOn fun y hy => by
      rw [interior_Icc] at hy; rw [(hF y).deriv]; exact h y hy
  -- The chord's zero and the signs about it.
  have hspan : ∀ j, j + 1 < N → v j * v (j + 1) < 0 →
      z j ∈ Ioo (j : ℝ) (j + 1) ∧ (∀ y ∈ Ico (j : ℝ) (z j), 0 < L y * v j) ∧
        (∀ y ∈ Ioc (z j) ((j : ℝ) + 1), L y * v j < 0) := fun j hj hs => by
    have hd : v j - v (j + 1) ≠ 0 := fun h => by
      have : v j = v (j + 1) := by linarith
      rw [this] at hs; nlinarith [mul_self_nonneg (v (j + 1))]
    have hq : 0 < v j / (v j - v (j + 1)) ∧ v j / (v j - v (j + 1)) < 1 := by
      rcases lt_or_gt_of_ne (hv j (by omega)) with hn | hp
      · have : 0 < v (j + 1) := by nlinarith
        constructor
        · exact div_pos_of_neg_of_neg hn (by linarith)
        · rw [div_lt_one_of_neg (by linarith)]; linarith
      · have : v (j + 1) < 0 := by nlinarith
        constructor
        · exact div_pos hp (by linarith)
        · rw [div_lt_one (by linarith)]; linarith
    have hform : ∀ y ∈ Icc (j : ℝ) (j + 1),
        L y * v j = v j * (v j - v (j + 1)) * (z j - y) := fun y hy => by
      simp only [L, z]
      rw [hatSum_eval_span v hj hy]
      field_simp
      ring
    have hsign : 0 < v j * (v j - v (j + 1)) := by
      rcases lt_or_gt_of_ne (hv j (by omega)) with hn | hp
      · have : 0 < v (j + 1) := by nlinarith
        nlinarith
      · have : v (j + 1) < 0 := by nlinarith
        nlinarith
    refine ⟨⟨by simp only [z]; linarith [hq.1], by simp only [z]; linarith [hq.2]⟩,
      fun y hy => ?_, fun y hy => ?_⟩
    · rw [hform y ⟨hy.1, by simp only [z] at hy; linarith [hy.2, hq.2]⟩]
      exact mul_pos hsign (by linarith [hy.2])
    · rw [hform y ⟨by simp only [z] at hy; linarith [hy.1, hq.1], hy.2⟩]
      exact mul_neg_of_pos_of_neg hsign (by linarith [hy.1])
  -- The local maxima are the images of the `+ → −` spans.
  have hset : {x | x ∈ Icc (0 : ℝ) (N - 1 : ℕ) ∧ IsLocalMax F x} =
      ((Finset.range (N - 1)).filter fun j => 0 < v j ∧ v (j + 1) < 0).image z := by
    ext x
    simp only [mem_setOf_eq, Finset.coe_image, Finset.coe_filter, Finset.mem_range,
      Set.mem_image, Set.mem_setOf_eq]
    constructor
    · rintro ⟨hx, hmax⟩
      have hL0 : L x = 0 := hmax.hasDerivAt_eq_zero (hF x)
      have hcast : ((N - 1 : ℕ) : ℝ) = (N : ℝ) - 1 := by
        rw [Nat.cast_sub hN]; simp
      rw [hcast] at hx
      set j := ⌊x⌋₊
      have hj0 : (j : ℝ) ≤ x := Nat.floor_le hx.1
      have hj1 : x < j + 1 := Nat.lt_floor_add_one x
      -- `x` is not a node.
      have hnode : (j : ℝ) ≠ x := fun h => by
        have hjN : j < N := by
          have : (j : ℝ) < N := by linarith [hx.2]
          exact_mod_cast this
        have := hatSum_eval_node v hjN
        rw [h] at this
        exact hv j hjN (this ▸ hL0)
      have hjx : (j : ℝ) < x := lt_of_le_of_ne hj0 hnode
      have hjN : j + 1 < N := by
        have : (j : ℝ) + 1 < N := by
          by_contra hge
          push Not at hge
          have : x ≤ (j : ℝ) := by linarith [hx.2]
          linarith
        exact_mod_cast this
      have hs : v j * v (j + 1) < 0 := by
        have hform := hatSum_eval_span v hjN ⟨hjx.le, hj1.le⟩
        rw [show L x = _ from hform] at hL0
        rcases lt_or_gt_of_ne (hv j (by omega)) with hn | hp <;>
          rcases lt_or_gt_of_ne (hv (j + 1) hjN) with hn' | hp' <;> nlinarith
      obtain ⟨hz, hpos, hneg⟩ := hspan j hjN hs
      have hxz : x = z j := by
        by_contra hne
        rcases lt_or_gt_of_ne hne with hlt | hgt
        · have := hpos x ⟨hjx.le, hlt⟩; rw [hL0, zero_mul] at this; exact lt_irrefl _ this
        · have := hneg x ⟨hgt, hj1.le⟩; rw [hL0, zero_mul] at this; exact lt_irrefl _ this
      refine ⟨j, ⟨by omega, ?_⟩, hxz.symm⟩
      by_contra hns
      have hvn : v j < 0 := by
        rcases lt_or_gt_of_ne (hv j (by omega)) with h | h
        · exact h
        · exfalso; exact hns ⟨h, by nlinarith⟩
      -- With `v j < 0` the function falls into `x`, so `x` is no maximum.
      have hfall : StrictAntiOn F (Icc (j : ℝ) x) := hanti hjx.le fun y hy => by
        have := hpos y ⟨hy.1.le, hxz ▸ hy.2⟩
        nlinarith
      exact BARS.not_isLocalMax_of_strictAntiOn hfall ⟨hjx, le_rfl⟩ hmax
    · rintro ⟨j, ⟨hjN, hvp, hvn⟩, rfl⟩
      have hj1 : j + 1 < N := by omega
      obtain ⟨hz, hpos, hneg⟩ := hspan j hj1 (mul_neg_of_pos_of_neg hvp hvn)
      refine ⟨⟨by linarith [hz.1, (Nat.cast_nonneg j : (0 : ℝ) ≤ j)], ?_⟩, ?_⟩
      · have : ((j : ℝ) + 1) ≤ ((N - 1 : ℕ) : ℝ) := by
          have : j + 1 ≤ N - 1 := by omega
          exact_mod_cast this
        linarith [hz.2]
      · exact BARS.isLocalMax_of_strictMonoOn_strictAntiOn hz.1 hz.2
          (hmono hz.1.le fun y hy => by
            have := hpos y ⟨hy.1.le, hy.2⟩
            exact pos_of_mul_pos_left this hvp.le)
          (hanti hz.2.le fun y hy => by
            have := hneg y ⟨hy.1, hy.2.le⟩
            nlinarith)
  rw [BARS.peakCount]
  rw [show {x | x ∈ Icc (0 : ℝ) ((N - 1 : ℕ) : ℝ) ∧ IsLocalMax F x} = _ from hset,
    Set.ncard_coe_finset, Finset.card_image_of_injOn]
  intro a ha b hb hab
  simp only [Finset.coe_filter, Finset.mem_range, mem_setOf_eq] at ha hb
  obtain ⟨hza, -, -⟩ := hspan a (by omega) (mul_neg_of_pos_of_neg ha.2.1 ha.2.2)
  obtain ⟨hzb, -, -⟩ := hspan b (by omega) (mul_neg_of_pos_of_neg hb.2.1 hb.2.2)
  have hab' : z a = z b := hab
  have h1 : (a : ℝ) < b + 1 := by linarith [hza.1, hzb.2]
  have h2 : (b : ℝ) < a + 1 := by linarith [hzb.1, hza.2]
  have : a < b + 1 := by exact_mod_cast h1
  have : b < a + 1 := by exact_mod_cast h2
  omega

/-! ### The three counts -/

/-- Nodes of `f′`: `3` through the `k` mean-blocks and the separator, then `−3, 3` in each of the
`m` blocks for `f`, then `3`. -/
noncomputable def nodesF (k m : ℕ) (j : ℕ) : ℝ :=
  if j ≤ 2 * k then 3 else if j ≤ 2 * k + 2 * m then (if (j - (2 * k + 1)) % 2 = 0 then -3 else 3)
  else 3

/-- Nodes of `g′`: `−4, −2` in each mean-block, `−4` at the separator, `−10` through the blocks
for `f`, then `1, −1` in each of the blocks for `g`. -/
noncomputable def nodesG (k m : ℕ) (j : ℕ) : ℝ :=
  if j < 2 * k then (if j % 2 = 0 then -4 else -2) else if j = 2 * k then -4
  else if j ≤ 2 * k + 2 * m then -10 else (if (j - (2 * k + 2 * m + 1)) % 2 = 0 then 1 else -1)

/-- The averaged nodes, those of the mean's derivative. -/
noncomputable def nodesM (k m : ℕ) (j : ℕ) : ℝ := (nodesF k m j + nodesG k m j) / 2

theorem hatSum_eval_avg (u w : ℕ → ℝ) (N : ℕ) (x : ℝ) :
    ((hatSum u N).eval x + (hatSum w N).eval x) / 2 =
      (hatSum (fun j => (u j + w j) / 2) N).eval x := by
  rw [hatSum_eval, hatSum_eval, hatSum_eval, ← Finset.sum_add_distrib, Finset.sum_div]
  exact Finset.sum_congr rfl fun i _ => by ring

theorem nodesF_ne (k m j : ℕ) : nodesF k m j ≠ 0 := by
  unfold nodesF; split_ifs <;> norm_num

theorem nodesG_ne (k m j : ℕ) : nodesG k m j ≠ 0 := by
  unfold nodesG; split_ifs <;> norm_num

theorem nodesM_ne (k m j : ℕ) : nodesM k m j ≠ 0 := by
  unfold nodesM nodesF nodesG; split_ifs <;> norm_num

theorem filter_nodesF (k m n : ℕ) :
    (Finset.range (2 * k + 2 * m + 2 * n + 1)).filter
        (fun j => 0 < nodesF k m j ∧ nodesF k m (j + 1) < 0) =
      (Finset.range m).image fun a => 2 * k + 2 * a := by
  ext j
  simp only [Finset.mem_filter, Finset.mem_range, Finset.mem_image, nodesF]
  constructor
  · rintro ⟨hj, h1, h2⟩
    split_ifs at h2 with ha hb hc <;> norm_num at h2
    refine ⟨(j - 2 * k) / 2, by omega, by omega⟩
  · rintro ⟨a, ha, rfl⟩
    refine ⟨by omega, ?_, ?_⟩
    · split_ifs <;> first | (exfalso; omega) | norm_num
    · rw [if_neg (by omega), if_pos (by omega), if_pos (by omega)]; norm_num

theorem filter_nodesG (k m n : ℕ) :
    (Finset.range (2 * k + 2 * m + 2 * n + 1)).filter
        (fun j => 0 < nodesG k m j ∧ nodesG k m (j + 1) < 0) =
      (Finset.range n).image fun c => 2 * k + 2 * m + 1 + 2 * c := by
  ext j
  simp only [Finset.mem_filter, Finset.mem_range, Finset.mem_image, nodesG]
  constructor
  · rintro ⟨hj, h1, h2⟩
    split_ifs at h1 with ha hb hc hd he <;> norm_num at h1
    refine ⟨(j - (2 * k + 2 * m + 1)) / 2, by omega, by omega⟩
  · rintro ⟨c, hc, rfl⟩
    refine ⟨by omega, ?_, ?_⟩
    · rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_pos (by omega)]; norm_num
    · rw [if_neg (by omega), if_neg (by omega), if_neg (by omega), if_neg (by omega)]; norm_num

theorem filter_nodesM (k m n : ℕ) :
    (Finset.range (2 * k + 2 * m + 2 * n + 1)).filter
        (fun j => 0 < nodesM k m j ∧ nodesM k m (j + 1) < 0) =
      (Finset.range k).image fun b => 2 * b + 1 := by
  ext j
  simp only [Finset.mem_filter, Finset.mem_range, Finset.mem_image, nodesM, nodesF, nodesG]
  constructor
  · rintro ⟨hj, h1, h2⟩
    have hjk : j < 2 * k := by
      by_contra hge
      split_ifs at h1 h2 <;> (try norm_num at h1) <;> (try norm_num at h2) <;> omega
    have hodd : j % 2 = 1 := by
      by_contra hev
      split_ifs at h1 h2 <;> (try norm_num at h1) <;> (try norm_num at h2) <;> omega
    exact ⟨j / 2, by omega, by omega⟩
  · rintro ⟨b, hb, rfl⟩
    refine ⟨by omega, ?_, ?_⟩
    · rw [if_pos (by omega), if_pos (by omega), if_neg (by omega)]; norm_num
    · rw [if_pos (by omega)]
      by_cases hlt : 2 * b + 1 + 1 < 2 * k
      · rw [if_pos hlt, if_pos (by omega)]; norm_num
      · rw [if_neg hlt, if_pos (by omega)]; norm_num

/-- **S51c.** Any three peak counts are attained by two curves and their mean. -/
theorem count_of_mean_unconstrained (m n k : ℕ) :
    ∃ (f g : ℝ → ℝ) (a b : ℝ), a < b ∧
      BARS.peakCount f a b = m ∧ BARS.peakCount g a b = n ∧
      BARS.peakCount (fun x => (f x + g x) / 2) a b = k := by
  set N := 2 * k + 2 * m + 2 * n + 2
  have hN : 1 ≤ N := by omega
  have hNm : N - 1 = 2 * k + 2 * m + 2 * n + 1 := by omega
  set f := (hatSum (nodesF k m) N).antiderivative.eval
  set g := (hatSum (nodesG k m) N).antiderivative.eval
  have hf : ∀ x, HasDerivAt f ((hatSum (nodesF k m) N).eval x) x :=
    (hatSum (nodesF k m) N).hasDerivAt_antiderivative (hatSum_agreeOrder _ _)
  have hg : ∀ x, HasDerivAt g ((hatSum (nodesG k m) N).eval x) x :=
    (hatSum (nodesG k m) N).hasDerivAt_antiderivative (hatSum_agreeOrder _ _)
  have hmean : ∀ x, HasDerivAt (fun x => (f x + g x) / 2)
      ((hatSum (nodesM k m) N).eval x) x := fun x => by
    have := ((hf x).add (hg x)).div_const 2
    rw [hatSum_eval_avg] at this
    exact this
  refine ⟨f, g, 0, ((N - 1 : ℕ) : ℝ), by rw [hNm]; positivity, ?_, ?_, ?_⟩
  · rw [peakCount_eq_of_deriv_hatSum _ hN (fun i _ => nodesF_ne k m i) hf, hNm, filter_nodesF,
      Finset.card_image_of_injective _ (fun a b h => by omega), Finset.card_range]
  · rw [peakCount_eq_of_deriv_hatSum _ hN (fun i _ => nodesG_ne k m i) hg, hNm, filter_nodesG,
      Finset.card_image_of_injective _ (fun a b h => by omega), Finset.card_range]
  · rw [peakCount_eq_of_deriv_hatSum _ hN (fun i _ => nodesM_ne k m i) hmean, hNm, filter_nodesM,
      Finset.card_image_of_injective _ (fun a b h => by omega), Finset.card_range]

/-- The memorable case `(0, 0, 3)`: two curves with no peaks whose mean has three. -/
example : ∃ (f g : ℝ → ℝ) (a b : ℝ), a < b ∧
    BARS.peakCount f a b = 0 ∧ BARS.peakCount g a b = 0 ∧
    BARS.peakCount (fun x => (f x + g x) / 2) a b = 3 :=
  count_of_mean_unconstrained 0 0 3

end PiecewisePoly

end Spline
