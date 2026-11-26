import Enthymemata.ReversibleJump.SpectralGap

/-!
# The lower half of the bottleneck theorem (S117)

Statement S117 of `issues/lean/follow-ups-and-levin-peres-statements-brief.md`, after Levin and
Peres, Theorem 13.10 and Lemma 13.11. `Q` is a symmetric flow with `Σ_y Q(x, y) ≤ μ(x)` and `φ ≥ 0`
bounds the flow out of every set of mass at most `½` from below, `φ·μ(S) ≤ Q(S, Sᶜ)`. Then `φ²/2` is
a Poincaré constant. The source's route through an eigenfunction is replaced by a median: the
positive and negative parts of `f − M` each live on a set of mass at most `½`.

* `coarea_ge`: `Σ_{x,y} Q(x, y)·|g(x) − g(y)| ≥ 2·φ·Σ_x μ(x)·g(x)` for `g ≥ 0` positive on mass at
  most `½`, by induction on the size of the positive set, peeling off the smallest positive level.
* `lemma1311` (S117a): `(φ²/2)·‖ψ‖² ≤ ℰ_Q(ψ)` for `ψ ≥ 0` positive on mass at most `½`.
* `form_parts` (S117b): `ℰ(f₊) + ℰ(f₋) ≤ ℰ(f)` for the parts of `f − M`.
* `exists_median`, `bottleneck_poincare` (S117c), and `bottleneck_sandwich`: with S104, at a set
  where the bound is attained, every Poincaré constant lies at or below `2·φ`.
* `bottleneck_lower_witness`: the two-state kernel with `a ≤ b`, `φ = b`, `c* = a + b ∈ [b²/2, 2b]`.
-/

open Finset

namespace ReversibleJump

section Lower

variable {X : Type*} [Fintype X] [DecidableEq X] {Q : X → X → ℝ} {μ : X → ℝ} {φ : ℝ}

omit [DecidableEq X] in
/-- Weighted Cauchy–Schwarz on a finite set. -/
theorem weighted_cs {ι : Type*} (s : Finset ι) {w a b : ι → ℝ} (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i * a i * b i) ^ 2 ≤ (∑ i ∈ s, w i * a i ^ 2) * ∑ i ∈ s, w i * b i ^ 2 :=
  sum_sq_le_sum_mul_sum_of_sq_le_mul s (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
    (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)) fun i _ => by nlinarith [sq_nonneg (w i)]

/-- `Σ_{x,y} Q(x, y)·|1_S(x) − 1_S(y)| = 2·Q(S, Sᶜ)` for a symmetric flow. -/
theorem sum_abs_ind (hQs : ∀ x y, Q x y = Q y x) (S : Finset X) :
    ∑ x, ∑ y, Q x y * |ind S x - ind S y| = 2 * cut Q S Sᶜ := by
  have h := form_ind_symm hQs S
  unfold dirichletForm at h
  have e : ∀ x y, Q x y * |ind S x - ind S y| = (ind S x - ind S y) ^ 2 * Q x y := fun x y => by
    unfold ind; split_ifs <;> norm_num [mul_comm]
  simp only [e]
  linarith

/-- **The co-area bound.** For `g ≥ 0` whose positive set has mass at most `½`,
`2·φ·Σ_x μ(x)·g(x) ≤ Σ_{x,y} Q(x, y)·|g(x) − g(y)|`. -/
theorem coarea_ge (hQs : ∀ x y, Q x y = Q y x) (hμ0 : ∀ x, 0 ≤ μ x)
    (hφ : ∀ S : Finset X, mass μ S ≤ 1 / 2 → φ * mass μ S ≤ cut Q S Sᶜ) :
    ∀ (n : ℕ) (g : X → ℝ), (∀ x, 0 ≤ g x) → (univ.filter fun x => 0 < g x).card ≤ n →
      mass μ (univ.filter fun x => 0 < g x) ≤ 1 / 2 →
      2 * φ * ∑ x, μ x * g x ≤ ∑ x, ∑ y, Q x y * |g x - g y| := by
  intro n
  induction n with
  | zero =>
    intro g hg hcard _
    have hz : ∀ x, g x = 0 := fun x => by
      have : x ∉ univ.filter fun x => 0 < g x := by
        rw [card_eq_zero.1 (Nat.le_zero.1 hcard)]; exact notMem_empty x
      simp only [mem_filter, mem_univ, true_and, not_lt] at this
      exact le_antisymm this (hg x)
    simp [hz]
  | succ n ih =>
    intro g hg hcard hmass
    set S := univ.filter fun x => 0 < g x with hS
    rcases S.eq_empty_or_nonempty with hS0 | hne
    · have hz : ∀ x, g x = 0 := fun x => by
        have : x ∉ S := by rw [hS0]; exact notMem_empty x
        simp only [hS, mem_filter, mem_univ, true_and, not_lt] at this
        exact le_antisymm this (hg x)
      simp [hz]
    obtain ⟨x₀, hx₀S, hx₀min⟩ := S.exists_min_image g hne
    set v := g x₀ with hv
    have hvpos : 0 < v := (mem_filter.1 hx₀S).2
    have hgS : ∀ x, x ∉ S → g x = 0 := fun x hx => by
      simp only [hS, mem_filter, mem_univ, true_and, not_lt] at hx
      exact le_antisymm hx (hg x)
    set h : X → ℝ := fun x => g x - v * ind S x with hh
    have hh0 : ∀ x, 0 ≤ h x := fun x => by
      simp only [hh, ind]
      split_ifs with hx
      · linarith [hx₀min x hx]
      · rw [hgS x hx]; norm_num
    have hsub : (univ.filter fun x => 0 < h x) ⊆ S.erase x₀ := by
      intro x hx
      have hx' : 0 < h x := (mem_filter.1 hx).2
      have hxS : x ∈ S := by
        by_contra hxS
        simp only [hh, ind, if_neg hxS, hgS x hxS] at hx'
        norm_num at hx'
      refine mem_erase.2 ⟨fun hx0 => ?_, hxS⟩
      subst hx0
      simp only [hh, ind, if_pos hxS, ← hv] at hx'
      norm_num at hx'
    have hcard' : (univ.filter fun x => 0 < h x).card ≤ n := by
      have := card_le_card hsub
      rw [card_erase_of_mem hx₀S] at this
      omega
    have hmass' : mass μ (univ.filter fun x => 0 < h x) ≤ 1 / 2 :=
      le_trans (sum_le_sum_of_subset_of_nonneg (hsub.trans (erase_subset _ _))
        fun x _ _ => hμ0 x) hmass
    have hIH := ih h hh0 hcard' hmass'
    have hsplit : ∀ x y, |g x - g y| = |h x - h y| + v * |ind S x - ind S y| := fun x y => by
      simp only [hh, ind]
      by_cases hx : x ∈ S <;> by_cases hy : y ∈ S
      · rw [if_pos hx, if_pos hy]; norm_num
      · rw [if_pos hx, if_neg hy, hgS y hy]
        have := hx₀min x hx
        rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]
        norm_num
      · rw [if_neg hx, if_pos hy, hgS x hx]
        have := hx₀min y hy
        rw [abs_of_nonpos (by linarith), abs_of_nonpos (by linarith)]
        norm_num
      · rw [if_neg hx, if_neg hy, hgS x hx, hgS y hy]; norm_num
    have hcut := hφ S hmass
    have hind := sum_abs_ind hQs S
    have hmean : ∑ x, μ x * g x = ∑ x, μ x * h x + v * mass μ S := by
      rw [← sum_mul_ind μ S, mul_sum, ← sum_add_distrib]
      exact sum_congr rfl fun x _ => by simp only [hh]; ring
    calc 2 * φ * ∑ x, μ x * g x = 2 * φ * ∑ x, μ x * h x + v * (2 * (φ * mass μ S)) := by
          rw [hmean]; ring
      _ ≤ ∑ x, ∑ y, Q x y * |h x - h y| + v * (2 * cut Q S Sᶜ) := by
          have := mul_le_mul_of_nonneg_left hcut (by linarith : (0 : ℝ) ≤ 2 * v)
          nlinarith
      _ = ∑ x, ∑ y, Q x y * |g x - g y| := by
          rw [← hind, mul_sum]
          simp only [mul_sum, ← sum_add_distrib, hsplit]
          exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring

/-- **S117a, Lemma 13.11.** For `ψ ≥ 0` positive on a set of mass at most `½`,
`(φ²/2)·‖ψ‖² ≤ ℰ_Q(ψ)`. -/
theorem lemma1311 (hQs : ∀ x y, Q x y = Q y x) (hQ0 : ∀ x y, 0 ≤ Q x y)
    (hQrow : ∀ x, ∑ y, Q x y ≤ μ x) (hμ0 : ∀ x, 0 ≤ μ x) (hφ0 : 0 ≤ φ)
    (hφ : ∀ S : Finset X, mass μ S ≤ 1 / 2 → φ * mass μ S ≤ cut Q S Sᶜ) {ψ : X → ℝ}
    (hψ0 : ∀ x, 0 ≤ ψ x) (hψS : mass μ (univ.filter fun x => 0 < ψ x) ≤ 1 / 2) :
    φ ^ 2 / 2 * wInner μ ψ ψ ≤ dirichletForm Q ψ := by
  set N := wInner μ ψ ψ with hN
  set E := dirichletForm Q ψ with hE
  have hN0 : 0 ≤ N := wInner_self_nonneg hμ0 ψ
  have hE0 : 0 ≤ E := form_nonneg (fun x y _ => hQ0 x y) ψ
  have hpos : (univ.filter fun x => 0 < ψ x ^ 2) = univ.filter fun x => 0 < ψ x := by
    ext x
    simp only [mem_filter, mem_univ, true_and]
    constructor
    · intro h
      rcases (hψ0 x).eq_or_lt with h0 | h0
      · rw [← h0] at h; norm_num at h
      · exact h0
    · intro h; positivity
  have hco := coarea_ge hQs hμ0 hφ _ (fun x => ψ x ^ 2) (fun x => sq_nonneg _) le_rfl
    (by rw [hpos]; exact hψS)
  have hNsum : ∑ x, μ x * ψ x ^ 2 = N := sum_congr rfl fun x _ => by ring
  rw [hNsum] at hco
  -- Cauchy–Schwarz on the pairs
  have habs : ∀ x y, |ψ x ^ 2 - ψ y ^ 2| = |ψ x - ψ y| * (ψ x + ψ y) := fun x y => by
    rw [show ψ x ^ 2 - ψ y ^ 2 = (ψ x - ψ y) * (ψ x + ψ y) by ring, abs_mul,
      abs_of_nonneg (by linarith [hψ0 x, hψ0 y] : 0 ≤ ψ x + ψ y)]
  have hcs := weighted_cs (univ : Finset (X × X)) (w := fun p => Q p.1 p.2)
    (a := fun p => |ψ p.1 - ψ p.2|) (b := fun p => ψ p.1 + ψ p.2) fun p _ => hQ0 p.1 p.2
  simp only [Fintype.sum_prod_type, sq_abs] at hcs
  have h2E : ∑ x, ∑ y, Q x y * (ψ x - ψ y) ^ 2 = 2 * E := by
    rw [hE, dirichletForm, ← mul_assoc, show (2 : ℝ) * (1 / 2) = 1 by norm_num, one_mul]
    exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by ring
  have hsym : ∑ x, ∑ y, Q x y * ψ y ^ 2 = ∑ x, ∑ y, Q x y * ψ x ^ 2 := by
    rw [sum_comm]
    exact sum_congr rfl fun x _ => sum_congr rfl fun y _ => by rw [hQs]
  have hrow : ∑ x, ∑ y, Q x y * ψ x ^ 2 ≤ N := by
    rw [← hNsum]
    refine sum_le_sum fun x _ => ?_
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hQrow x) (sq_nonneg _)
  have h4N : ∑ x, ∑ y, Q x y * (ψ x + ψ y) ^ 2 ≤ 4 * N := by
    have hle : ∀ x y, Q x y * (ψ x + ψ y) ^ 2 ≤ 2 * (Q x y * ψ x ^ 2) + 2 * (Q x y * ψ y ^ 2) :=
      fun x y => by nlinarith [mul_nonneg (hQ0 x y) (sq_nonneg (ψ x - ψ y))]
    calc ∑ x, ∑ y, Q x y * (ψ x + ψ y) ^ 2
        ≤ ∑ x, ∑ y, (2 * (Q x y * ψ x ^ 2) + 2 * (Q x y * ψ y ^ 2)) :=
          sum_le_sum fun x _ => sum_le_sum fun y _ => hle x y
      _ = 2 * ∑ x, ∑ y, Q x y * ψ x ^ 2 + 2 * ∑ x, ∑ y, Q x y * ψ y ^ 2 := by
          simp only [sum_add_distrib, mul_sum]
      _ ≤ 4 * N := by rw [hsym]; linarith
  have hlhs : ∑ x, ∑ y, Q x y * |ψ x ^ 2 - ψ y ^ 2| =
      ∑ x, ∑ y, Q x y * |ψ x - ψ y| * (ψ x + ψ y) :=
    sum_congr rfl fun x _ => sum_congr rfl fun y _ => by rw [habs]; ring
  rw [hlhs] at hco
  have hsq : (2 * φ * N) ^ 2 ≤ 2 * E * (4 * N) := by
    have h1 : 0 ≤ 2 * φ * N := by positivity
    have h2 := pow_le_pow_left₀ h1 hco 2
    have h3 : (∑ x, ∑ y, Q x y * (ψ x - ψ y) ^ 2) * ∑ x, ∑ y, Q x y * (ψ x + ψ y) ^ 2 ≤
        2 * E * (4 * N) := by
      rw [h2E]
      exact mul_le_mul_of_nonneg_left h4N (by linarith)
    linarith
  rcases hN0.eq_or_lt with h0 | h0
  · rw [← h0, mul_zero]; exact hE0
  · have : φ ^ 2 * N ≤ 2 * E := by nlinarith
    linarith

omit [DecidableEq X] in
/-- **S117b.** The parts `f₊ = max(f − M, 0)` and `f₋ = max(M − f, 0)` have
`ℰ(f₊) + ℰ(f₋) ≤ ℰ(f)`. -/
theorem form_parts (hQ0 : ∀ x y, 0 ≤ Q x y) (f : X → ℝ) (M : ℝ) :
    dirichletForm Q (fun x => max (f x - M) 0) + dirichletForm Q (fun x => max (M - f x) 0) ≤
      dirichletForm Q f := by
  have hpt : ∀ u v : ℝ, (max u 0 - max v 0) ^ 2 + (max (-u) 0 - max (-v) 0) ^ 2 ≤ (u - v) ^ 2 := by
    intro u v
    rcases le_total 0 u with hu | hu <;> rcases le_total 0 v with hv | hv
    · rw [max_eq_left hu, max_eq_left hv, max_eq_right (by linarith), max_eq_right (by linarith)]
      nlinarith
    · rw [max_eq_left hu, max_eq_right hv, max_eq_right (by linarith), max_eq_left (by linarith)]
      nlinarith
    · rw [max_eq_right hu, max_eq_left hv, max_eq_left (by linarith), max_eq_right (by linarith)]
      nlinarith
    · rw [max_eq_right hu, max_eq_right hv, max_eq_left (by linarith), max_eq_left (by linarith)]
      nlinarith
  unfold dirichletForm
  rw [← mul_add, ← sum_add_distrib]
  refine mul_le_mul_of_nonneg_left (sum_le_sum fun x _ => ?_) (by norm_num)
  rw [← sum_add_distrib]
  refine sum_le_sum fun y _ => ?_
  have := hpt (f x - M) (f y - M)
  have hn : ∀ z, M - f z = -(f z - M) := fun z => by ring
  change (max (f x - M) 0 - max (f y - M) 0) ^ 2 * Q x y +
      (max (M - f x) 0 - max (M - f y) 0) ^ 2 * Q x y ≤ (f x - f y) ^ 2 * Q x y
  rw [hn x, hn y]
  have e : f x - M - (f y - M) = f x - f y := by ring
  rw [e] at this
  nlinarith [hQ0 x y]

omit [DecidableEq X] in
/-- A median: `μ{f > M} ≤ ½` and `μ{f < M} ≤ ½`. -/
theorem exists_median (hμ1 : ∑ x, μ x = 1) (f : X → ℝ) :
    ∃ M, mass μ (univ.filter fun x => M < f x) ≤ 1 / 2 ∧
      mass μ (univ.filter fun x => f x < M) ≤ 1 / 2 := by
  classical
  rcases isEmpty_or_nonempty X with hX | hX
  · exact ⟨0, by simp [mass], by simp [mass]⟩
  set T := univ.image f
  set T' := T.filter fun v => 1 / 2 ≤ mass μ (univ.filter fun x => f x ≤ v)
  have hT : T.Nonempty := univ_nonempty.image f
  have hT' : T'.Nonempty := by
    refine ⟨T.max' hT, mem_filter.2 ⟨max'_mem T hT, ?_⟩⟩
    have : (univ.filter fun x => f x ≤ T.max' hT) = univ :=
      filter_true_of_mem fun x _ => le_max' T _ (mem_image_of_mem f (mem_univ x))
    rw [this, mass, hμ1]
    norm_num
  set M := T'.min' hT'
  have hMmem := mem_filter.1 (min'_mem T' hT')
  refine ⟨M, ?_, ?_⟩
  · have hc : (univ.filter fun x => M < f x) = (univ.filter fun x => f x ≤ M)ᶜ := by
      ext x; simp
    rw [hc, mass_compl hμ1]
    linarith [hMmem.2]
  · by_contra hlt
    push Not at hlt
    have hne : (univ.filter fun x => f x < M).Nonempty := by
      by_contra h0
      rw [not_nonempty_iff_eq_empty.1 h0] at hlt
      simp [mass] at hlt
      linarith
    set v := ((univ.filter fun x => f x < M).image f).max' (hne.image f)
    have hvmem := mem_image.1 (max'_mem _ (hne.image f))
    obtain ⟨x₀, hx₀, hx₀v⟩ := hvmem
    have hv : f x₀ = v := hx₀v
    have hvM : v < M := by rw [← hv]; exact (mem_filter.1 hx₀).2
    have hset : (univ.filter fun x => f x ≤ v) = univ.filter fun x => f x < M := by
      ext x
      simp only [mem_filter, mem_univ, true_and]
      constructor
      · intro h; linarith
      · intro h
        exact le_max' _ _ (mem_image_of_mem f (mem_filter.2 ⟨mem_univ _, h⟩))
    have hvT' : v ∈ T' := mem_filter.2 ⟨by rw [← hv]; exact mem_image_of_mem f (mem_univ _),
      by rw [hset]; linarith⟩
    have := min'_le T' v hvT'
    linarith

/-- **S117c.** `φ²/2` is a Poincaré constant of `(Q, μ)`, by (a) and (b) at a median of `f`. -/
theorem bottleneck_poincare (hQs : ∀ x y, Q x y = Q y x) (hQ0 : ∀ x y, 0 ≤ Q x y)
    (hQrow : ∀ x, ∑ y, Q x y ≤ μ x) (hμ0 : ∀ x, 0 ≤ μ x) (hμ1 : ∑ x, μ x = 1) (hφ0 : 0 ≤ φ)
    (hφ : ∀ S : Finset X, mass μ S ≤ 1 / 2 → φ * mass μ S ≤ cut Q S Sᶜ) :
    Poincare Q μ (φ ^ 2 / 2) := by
  refine ⟨by positivity, fun f => ?_⟩
  obtain ⟨M, hM1, hM2⟩ := exists_median hμ1 f
  set fp : X → ℝ := fun x => max (f x - M) 0
  set fm : X → ℝ := fun x => max (M - f x) 0
  have hp : (univ.filter fun x => 0 < fp x) = univ.filter fun x => M < f x := by
    ext x; simp only [fp, mem_filter, mem_univ, true_and, lt_max_iff, lt_irrefl, or_false, sub_pos]
  have hm : (univ.filter fun x => 0 < fm x) = univ.filter fun x => f x < M := by
    ext x; simp only [fm, mem_filter, mem_univ, true_and, lt_max_iff, lt_irrefl, or_false, sub_pos]
  have ha := lemma1311 hQs hQ0 hQrow hμ0 hφ0 hφ (ψ := fp) (fun x => le_max_right _ _)
    (by rw [hp]; exact hM1)
  have hb := lemma1311 hQs hQ0 hQrow hμ0 hφ0 hφ (ψ := fm) (fun x => le_max_right _ _)
    (by rw [hm]; exact hM2)
  have hparts := form_parts hQ0 f M
  -- `‖f₊‖² + ‖f₋‖² = Σ μ (f − M)² ≥ Var(f)`
  have hsq : wInner μ fp fp + wInner μ fm fm = ∑ x, μ x * (f x - M) ^ 2 := by
    simp only [wInner, ← sum_add_distrib]
    refine sum_congr rfl fun x _ => ?_
    simp only [fp, fm]
    rcases le_total 0 (f x - M) with h | h
    · rw [max_eq_left h, max_eq_right (by linarith)]; ring
    · rw [max_eq_right h, max_eq_left (by linarith)]; ring
  have hvar : variance μ f ≤ ∑ x, μ x * (f x - M) ^ 2 := by
    have e : ∑ x, μ x * (f x - M) ^ 2 = variance μ f + (mean μ f - M) ^ 2 := by
      have e1 : ∀ x, μ x * (f x - M) ^ 2 = μ x * f x * f x - 2 * M * (μ x * f x) + M ^ 2 * μ x :=
        fun x => by ring
      simp only [e1, sum_add_distrib, sum_sub_distrib, ← mul_sum, hμ1, variance, wInner, mean]
      ring
    rw [e]
    nlinarith [sq_nonneg (mean μ f - M)]
  have hc0 : 0 ≤ φ ^ 2 / 2 := by positivity
  calc φ ^ 2 / 2 * variance μ f ≤ φ ^ 2 / 2 * (wInner μ fp fp + wInner μ fm fm) := by
        rw [hsq]; exact mul_le_mul_of_nonneg_left hvar hc0
    _ ≤ dirichletForm Q fp + dirichletForm Q fm := by linarith
    _ ≤ dirichletForm Q f := hparts

/-- **S117c with S104.** If the bound is attained at a set `S₀` of positive mass at most `½`,
every Poincaré constant lies at or below `2·φ`: the largest lies in `[φ²/2, 2·φ]`. -/
theorem bottleneck_sandwich (hQs : ∀ x y, Q x y = Q y x) (hQ0 : ∀ x y, 0 ≤ Q x y)
    (hQrow : ∀ x, ∑ y, Q x y ≤ μ x) (hμ0 : ∀ x, 0 ≤ μ x) (hμ1 : ∑ x, μ x = 1) (hφ0 : 0 ≤ φ)
    (hφ : ∀ S : Finset X, mass μ S ≤ 1 / 2 → φ * mass μ S ≤ cut Q S Sᶜ) {S₀ : Finset X}
    (hS₀ : mass μ S₀ ≤ 1 / 2) (hpos : 0 < mass μ S₀) (heq : cut Q S₀ S₀ᶜ = φ * mass μ S₀) :
    Poincare Q μ (φ ^ 2 / 2) ∧ ∀ c, Poincare Q μ c → c ≤ 2 * φ := by
  refine ⟨bottleneck_poincare hQs hQ0 hQrow hμ0 hμ1 hφ0 hφ, fun c hc => ?_⟩
  have := hc.mass_le hQs hμ0 hμ1 hS₀
  rw [heq] at this
  nlinarith

end Lower

/-! ### The witness -/

/-- **S117's witness.** For the two-state kernel with `0 < a ≤ b ≤ 1`, `φ = b` bounds every set of
mass at most `½`, with equality at `{1}`, and the largest Poincaré constant `a + b` lies in
`[b²/2, 2b]`. -/
theorem bottleneck_lower_witness {a b : ℝ} (ha : 0 < a) (hab : a ≤ b) (hb1 : b ≤ 1) :
    (∀ S : Finset (Fin 2), mass (twoLaw a b) S ≤ 1 / 2 →
      b * mass (twoLaw a b) S ≤ cut (flow (twoLaw a b) (twoKernel a b)) S Sᶜ) ∧
      cut (flow (twoLaw a b) (twoKernel a b)) {1} {1}ᶜ = b * mass (twoLaw a b) {1} ∧
      b ^ 2 / 2 ≤ a + b ∧ a + b ≤ 2 * b := by
  have hb : 0 < b := lt_of_lt_of_le ha hab
  have hs : 0 < a + b := by linarith
  have hc1 : ({1} : Finset (Fin 2))ᶜ = {0} := by decide
  have hc0 : ({0} : Finset (Fin 2))ᶜ = {1} := by decide
  have hcu : (∅ : Finset (Fin 2))ᶜ = univ := by decide
  have hcv : (univ : Finset (Fin 2))ᶜ = ∅ := by decide
  have hm1 : mass (twoLaw a b) {1} = a / (a + b) := by simp [mass, twoLaw]
  have hm0 : mass (twoLaw a b) {0} = b / (a + b) := by simp [mass, twoLaw]
  have hk1 : cut (flow (twoLaw a b) (twoKernel a b)) {1} {0} = a / (a + b) * b := by
    simp [cut, flow, twoLaw, twoKernel]
  have hk0 : cut (flow (twoLaw a b) (twoKernel a b)) {0} {1} = b / (a + b) * a := by
    simp [cut, flow, twoLaw, twoKernel]
  refine ⟨fun S hS => ?_, by rw [hc1, hk1, hm1]; ring, by nlinarith, by linarith⟩
  have hSc : ∀ T : Finset (Fin 2), T = ∅ ∨ T = {0} ∨ T = {1} ∨ T = univ := by decide
  rcases hSc S with rfl | rfl | rfl | rfl
  · simp [mass, cut]
  · rw [hc0, hk0, hm0]
    rw [hm0, div_le_iff₀ hs] at hS
    have : b ≤ a := by linarith
    have e1 : b * (b / (a + b)) = b * b / (a + b) := by ring
    have e2 : b / (a + b) * a = b * a / (a + b) := by ring
    rw [e1, e2]
    exact div_le_div_of_nonneg_right (by nlinarith) hs.le
  · rw [hc1, hk1, hm1]; ring_nf; exact le_rfl
  · have : mass (twoLaw a b) univ = 1 := twoLaw_sum hs
    rw [this] at hS
    norm_num at hS

end ReversibleJump
