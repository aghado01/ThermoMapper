import Enthymemata.Spline.ZeroCountBound

/-!
# Rolle for continuous splines (S82, Theorem 4.50)

Statement S82 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, after
Schumaker, *Spline Functions: Basic Theory*, Theorem 4.50, on the carrier with simple knots.

The local half: at each zero set of a continuous curve `s`, its derivative curve `D₊s` has a zero
set counted one less.

* `ruleMult`, `ruleMult_pred`: the parity rule of Definitions 4.45 and 4.46, and its value one order
  down when the sign test is negated.
* `rootMultiplicity_derivative`, `cofactorAt_derivative`: at a root of order `l ≥ 1` the derivative
  has order `l − 1` and cofactor `l·Q(t)`.
* `isolatedMult_derivative`: an isolated zero of `s` is one of `D₊s` with multiplicity one less.
* `intervalMult_derivCurve`, `leftEndMult_derivCurve`: a zero interval of `s`, interior, right end
  or left end, is one of `D₊s` on the same breaks with count one less.
-/

open Set Finset Polynomial

namespace Spline.PiecewisePoly

/-! ### The parity rule -/

/-- The parity rule of Definitions 4.45 and 4.46: `n + 1` when `n` is even and the sign test
`s < 0` holds, or `n` is odd and it fails; `n` otherwise. -/
noncomputable def ruleMult (n : ℕ) (s : ℝ) : ℕ :=
  if (Even n ∧ s < 0) ∨ (¬ Even n ∧ ¬ s < 0) then n + 1 else n

theorem isolatedMult_eq_ruleMult (L R : ℝ[X]) (t : ℝ) :
    isolatedMult L R t = ruleMult (max (L.rootMultiplicity t) (R.rootMultiplicity t))
      ((-1 : ℝ) ^ L.rootMultiplicity t * cofactorAt L t * cofactorAt R t) := rfl

theorem le_ruleMult (n : ℕ) (s : ℝ) : n ≤ ruleMult n s := by
  unfold ruleMult; split_ifs <;> omega

/-- **The parity rule one order down.** With the sign test negated and scaled by `k > 0`, the count
at `n − 1` is one less than at `n`. -/
theorem ruleMult_pred {n : ℕ} (hn : 1 ≤ n) {s k : ℝ} (hs : s ≠ 0) (hk : 0 < k) :
    ruleMult (n - 1) (-(k * s)) + 1 = ruleMult n s := by
  have hev : Even (n - 1) ↔ ¬ Even n := by
    obtain ⟨n', rfl⟩ : ∃ n', n = n' + 1 := ⟨n - 1, by omega⟩
    rw [Nat.add_sub_cancel, Nat.even_add_one, not_not]
  have hneg : -(k * s) < 0 ↔ ¬ s < 0 := by
    constructor
    · intro h h'
      nlinarith
    · intro h
      have : 0 < s := lt_of_le_of_ne (not_lt.1 h) (Ne.symm hs)
      nlinarith
  unfold ruleMult
  simp only [hev, hneg]
  by_cases he : Even n <;> by_cases hs' : s < 0 <;> simp [he, hs'] <;> omega

/-- The sign test one order down: `(−1)^{l−1}(l·a)(r·b) = −(l·r)·((−1)^l·a·b)`. -/
theorem sign_pred {l : ℕ} (hl : 1 ≤ l) (r : ℕ) (a b : ℝ) :
    (-1 : ℝ) ^ (l - 1) * ((l : ℝ) * a) * ((r : ℝ) * b) =
      -(((l : ℝ) * r) * ((-1 : ℝ) ^ l * a * b)) := by
  obtain ⟨l', rfl⟩ : ∃ l', l = l' + 1 := ⟨l - 1, by omega⟩
  rw [Nat.add_sub_cancel, pow_succ]
  ring

/-! ### A root and its derivative -/

theorem rootMultiplicity_derivative {P : ℝ[X]} {t : ℝ} (hP : P.IsRoot t) :
    (derivative P).rootMultiplicity t = P.rootMultiplicity t - 1 :=
  derivative_rootMultiplicity_of_root hP

theorem cofactorAt_ne_zero {P : ℝ[X]} (hP : P ≠ 0) (t : ℝ) : cofactorAt P t ≠ 0 :=
  eval_divByMonic_pow_rootMultiplicity_ne_zero t hP

/-- At a root of order `l`, with `P = (X − t)^l·Q`, the derivative's cofactor is `l·Q(t)`. -/
theorem cofactorAt_derivative {P : ℝ[X]} {t : ℝ} (hP0 : P ≠ 0) (hP : P.IsRoot t) :
    cofactorAt (derivative P) t = P.rootMultiplicity t * cofactorAt P t := by
  have hl : 0 < P.rootMultiplicity t := (rootMultiplicity_pos hP0).2 hP
  have hPQ := pow_mul_divByMonic_rootMultiplicity_eq P t
  unfold cofactorAt
  rw [rootMultiplicity_derivative hP]
  generalize P /ₘ (X - C t) ^ P.rootMultiplicity t = Q at hPQ ⊢
  obtain ⟨l, hl'⟩ : ∃ l, P.rootMultiplicity t = l + 1 := ⟨_, (Nat.succ_pred_eq_of_pos hl).symm⟩
  rw [hl'] at hPQ ⊢
  have hD : derivative P =
      (X - C t) ^ l * (C ((l + 1 : ℕ) : ℝ) * Q + (X - C t) * derivative Q) := by
    rw [← hPQ, derivative_mul, derivative_X_sub_C_pow, Nat.add_sub_cancel]
    ring
  rw [Nat.add_sub_cancel, hD, mul_divByMonic_cancel_left _ ((monic_X_sub_C t).pow l)]
  simp

/-- A nonzero polynomial with a root is not constant. -/
theorem derivative_ne_zero_of_isRoot {P : ℝ[X]} (hP : P ≠ 0) {t : ℝ} (ht : P.IsRoot t) :
    derivative P ≠ 0 := by
  intro h
  have h0 := derivative_eq_zero.1 h
  rw [eq_C_of_natDegree_eq_zero h0] at ht hP
  simp only [IsRoot, eval_C] at ht
  exact hP (by rw [ht, C_0])

/-- **An isolated zero, one order down.** For nonzero pieces `L`, `R` vanishing at `t`, the
derivatives' multiplicity at `t` is one less. -/
theorem isolatedMult_derivative {L R : ℝ[X]} {t : ℝ} (hL : L ≠ 0) (hR : R ≠ 0)
    (hLt : L.IsRoot t) (hRt : R.IsRoot t) :
    isolatedMult (derivative L) (derivative R) t + 1 = isolatedMult L R t := by
  have hl := (rootMultiplicity_pos hL).2 hLt
  have hr := (rootMultiplicity_pos hR).2 hRt
  rw [isolatedMult_eq_ruleMult, isolatedMult_eq_ruleMult, rootMultiplicity_derivative hLt,
    rootMultiplicity_derivative hRt, cofactorAt_derivative hL hLt, cofactorAt_derivative hR hRt,
    sign_pred hl, show max (L.rootMultiplicity t - 1) (R.rootMultiplicity t - 1) =
      max (L.rootMultiplicity t) (R.rootMultiplicity t) - 1 by omega]
  refine ruleMult_pred (by omega) ?_ (by positivity)
  exact mul_ne_zero (mul_ne_zero (pow_ne_zero _ (by norm_num)) (cofactorAt_ne_zero hL t))
    (cofactorAt_ne_zero hR t)

/-! ### The derivative curve's pieces -/

variable {f : PiecewisePoly}

theorem derivCurve_leftPiece (t : ℝ) : f.derivCurve.leftPiece t = derivative (f.leftPiece t) :=
  rfl

theorem derivCurve_lowPoint : f.derivCurve.lowPoint = f.lowPoint := rfl

/-- On a continuous curve the piece just left of a zero vanishes there too. -/
theorem leftPiece_isRoot (h0 : f.AgreeOrder 0) {t : ℝ} (ht : (f.piece t).IsRoot t) :
    (f.leftPiece t).IsRoot t := by
  have := h0 _ t (f.leftStart_lt t) (f.leftStart_gap t) 0 le_rfl
  simp only [Function.iterate_zero, id] at this
  exact this.trans ht

theorem piece_isRoot_of_left (h0 : f.AgreeOrder 0) {t : ℝ} (ht : (f.leftPiece t).IsRoot t) :
    (f.piece t).IsRoot t := by
  have := h0 _ t (f.leftStart_lt t) (f.leftStart_gap t) 0 le_rfl
  simp only [Function.iterate_zero, id] at this
  exact this.symm.trans ht

/-! ### Zero intervals, one order down -/

/-- A zero interval from `p` up to the break `q`, its count read through `ruleMult`. -/
theorem intervalMult_eq {m : ℕ} {μ : ℝ → ℕ} {p q : ℝ} (hq : q ∈ f.breaks) (hpq : p < q)
    (hq0 : f.piece q ≠ 0) (hmin : ∀ c ∈ f.breaks, p < c → f.piece c ≠ 0 → q ≤ c) :
    f.intervalMult m μ p = ruleMult (m + ∑ c ∈ f.breaks.filter (fun c => p < c ∧ c < q), μ c)
      ((-1 : ℝ) ^ (f.leftPiece p).rootMultiplicity p * cofactorAt (f.leftPiece p) p *
        cofactorAt (f.piece q) q) := by
  classical
  have hmem : q ∈ f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0 := mem_filter.2 ⟨hq, hpq, hq0⟩
  have hne : (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).Nonempty := ⟨q, hmem⟩
  have hmin' : (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' hne = q :=
    le_antisymm (min'_le _ _ hmem) (le_min' _ _ _ fun c hc => by
      obtain ⟨h1, h2, h3⟩ := mem_filter.1 hc
      exact hmin c h1 h2 h3)
  unfold intervalMult ruleMult
  rw [dif_pos hne, hmin']

/-- A zero interval from `p` to the right end. -/
theorem intervalMult_eq_of_none {m : ℕ} {μ : ℝ → ℕ} {p : ℝ}
    (h : ∀ c ∈ f.breaks, p < c → f.piece c = 0) :
    f.intervalMult m μ p = m + ∑ c ∈ f.breaks.filter (fun c => p < c), μ c := by
  classical
  unfold intervalMult
  rw [dif_neg]
  rintro ⟨c, hc⟩
  obtain ⟨h1, h2, h3⟩ := mem_filter.1 hc
  exact h3 (h c h1 h2)

/-- **A zero interval, one order down.** On a continuous curve, a zero interval starting at the
break `p` is one of the derivative curve with count one less, at order `m − 1`. -/
theorem intervalMult_derivCurve (h0 : f.AgreeOrder 0) {m : ℕ} (hm : 1 ≤ m) {μ : ℝ → ℕ} {p : ℝ}
    (hp : p ∈ f.breaks) (hL : f.leftPiece p ≠ 0) (hp0 : f.piece p = 0) :
    f.derivCurve.intervalMult (m - 1) μ p + 1 = f.intervalMult m μ p := by
  classical
  have hLp : (f.leftPiece p).IsRoot p :=
    leftPiece_isRoot h0 (by rw [hp0]; exact eval_zero)
  by_cases hne : ∃ c ∈ f.breaks, p < c ∧ f.piece c ≠ 0
  · have hF : (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).Nonempty := by
      obtain ⟨c, hc, h⟩ := hne
      exact ⟨c, mem_filter.2 ⟨hc, h⟩⟩
    obtain ⟨hqB, hpq, hq0⟩ := mem_filter.1 (min'_mem _ hF)
    have hmin : ∀ c ∈ f.breaks, p < c → f.piece c ≠ 0 →
        (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' hF ≤ c :=
      fun c hc h1 h2 => min'_le _ _ (mem_filter.2 ⟨hc, h1, h2⟩)
    generalize (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' hF = q at hqB hpq hq0 hmin
    have hLq : f.leftPiece q = 0 := leftPiece_eq_zero_of_run hp hpq fun b hb hpb hbq => by
      rcases hpb.lt_or_eq with hpb | rfl
      · by_contra hb0
        exact absurd (hmin b hb hpb hb0) (not_le.2 hbq)
      · exact hp0
    have hRq : (f.piece q).IsRoot q :=
      piece_isRoot_of_left h0 (by rw [hLq]; exact eval_zero)
    have hq0' : f.derivCurve.piece q ≠ 0 := derivative_ne_zero_of_isRoot hq0 hRq
    have hmin' : ∀ c ∈ f.derivCurve.breaks, p < c → f.derivCurve.piece c ≠ 0 → q ≤ c :=
      fun c hc h1 h2 => hmin c hc h1 fun h => h2 (by
        change derivative (f.piece c) = 0
        rw [h, derivative_zero])
    rw [intervalMult_eq hqB hpq hq0 hmin, intervalMult_eq (f := f.derivCurve) hqB hpq hq0' hmin',
      derivCurve_leftPiece, rootMultiplicity_derivative hLp, cofactorAt_derivative hL hLp]
    change ruleMult (m - 1 + ∑ c ∈ f.breaks.filter (fun c => p < c ∧ c < q), μ c)
      ((-1 : ℝ) ^ ((f.leftPiece p).rootMultiplicity p - 1) *
        ((f.leftPiece p).rootMultiplicity p * cofactorAt (f.leftPiece p) p) *
        cofactorAt (derivative (f.piece q)) q) + 1 = _
    rw [cofactorAt_derivative hq0 hRq, sign_pred ((rootMultiplicity_pos hL).2 hLp),
      show m - 1 + ∑ c ∈ f.breaks.filter (fun c => p < c ∧ c < q), μ c =
        m + ∑ c ∈ f.breaks.filter (fun c => p < c ∧ c < q), μ c - 1 by omega]
    refine ruleMult_pred (by omega) ?_ ?_
    · exact mul_ne_zero (mul_ne_zero (pow_ne_zero _ (by norm_num)) (cofactorAt_ne_zero hL p))
        (cofactorAt_ne_zero hq0 q)
    · have := (rootMultiplicity_pos hL).2 hLp
      have := (rootMultiplicity_pos hq0).2 hRq
      positivity
  · push Not at hne
    rw [intervalMult_eq_of_none hne, intervalMult_eq_of_none (f := f.derivCurve) fun c hc h1 => by
      change derivative (f.piece c) = 0
      rw [hne c hc h1, derivative_zero]]
    change m - 1 + ∑ c ∈ f.breaks.filter (fun c => p < c), μ c + 1 = _
    omega

/-- The zero interval at the left end, up to the break `q`, its count. -/
theorem leftEndMult_eq {m : ℕ} {μ : ℝ → ℕ} (hlow : f.piece f.lowPoint = 0) {q : ℝ}
    (hq : q ∈ f.breaks) (hq0 : f.piece q ≠ 0) (hmin : ∀ c ∈ f.breaks, f.piece c ≠ 0 → q ≤ c) :
    f.leftEndMult m μ = m + ∑ c ∈ f.breaks.filter (· < q), μ c := by
  classical
  have hmem : q ∈ f.breaks.filter fun c => f.piece c ≠ 0 := mem_filter.2 ⟨hq, hq0⟩
  have hne : (f.breaks.filter fun c => f.piece c ≠ 0).Nonempty := ⟨q, hmem⟩
  have hmin' : (f.breaks.filter fun c => f.piece c ≠ 0).min' hne = q :=
    le_antisymm (min'_le _ _ hmem) (le_min' _ _ _ fun c hc => by
      obtain ⟨h1, h2⟩ := mem_filter.1 hc
      exact hmin c h1 h2)
  unfold leftEndMult
  rw [if_pos hlow, dif_pos hne, hmin']

/-- **The left-end interval, one order down.** On a continuous curve that is not zero everywhere,
a zero interval at the left end is one of the derivative curve with count one less. -/
theorem leftEndMult_derivCurve (h0 : f.AgreeOrder 0) {m : ℕ} (hm : 1 ≤ m) {μ : ℝ → ℕ}
    (hlow : f.piece f.lowPoint = 0) (hne : ∃ c ∈ f.breaks, f.piece c ≠ 0) :
    f.derivCurve.leftEndMult (m - 1) μ + 1 = f.leftEndMult m μ := by
  classical
  have hF : (f.breaks.filter fun c => f.piece c ≠ 0).Nonempty := by
    obtain ⟨c, hc, h⟩ := hne
    exact ⟨c, mem_filter.2 ⟨hc, h⟩⟩
  obtain ⟨hqB, hq0⟩ := mem_filter.1 (min'_mem _ hF)
  have hmin : ∀ c ∈ f.breaks, f.piece c ≠ 0 →
      (f.breaks.filter fun c => f.piece c ≠ 0).min' hF ≤ c :=
    fun c hc h => min'_le _ _ (mem_filter.2 ⟨hc, h⟩)
  generalize (f.breaks.filter fun c => f.piece c ≠ 0).min' hF = q at hqB hq0 hmin
  have hLq : f.leftPiece q = 0 := leftPiece_eq_zero_of_low hlow fun b hb hbq => by
    by_contra hb0
    exact absurd (hmin b hb hb0) (not_le.2 hbq)
  have hRq : (f.piece q).IsRoot q := piece_isRoot_of_left h0 (by rw [hLq]; exact eval_zero)
  have hq0' : f.derivCurve.piece q ≠ 0 := derivative_ne_zero_of_isRoot hq0 hRq
  have hlow' : f.derivCurve.piece f.derivCurve.lowPoint = 0 := by
    change derivative (f.piece f.lowPoint) = 0
    rw [hlow, derivative_zero]
  rw [leftEndMult_eq hlow hqB hq0 hmin, leftEndMult_eq hlow' hqB hq0' fun c hc h =>
    hmin c hc fun h' => h (by change derivative (f.piece c) = 0; rw [h', derivative_zero])]
  change m - 1 + ∑ c ∈ f.breaks.filter (· < q), μ c + 1 = _
  omega

/-! ### The global half: helpers -/

theorem eval_def (x : ℝ) : f.eval x = (f.piece x).eval x := rfl

/-- On a continuous curve the piece just left of `t` takes the value there. -/
theorem leftPiece_eval (h0 : f.AgreeOrder 0) (t : ℝ) : (f.leftPiece t).eval t = f.eval t := by
  have := h0 _ t (f.leftStart_lt t) (f.leftStart_gap t) 0 le_rfl
  simp only [Function.iterate_zero, id] at this
  exact this

/-- Away from a zero of a continuous curve there is no isolated zero. -/
theorem isolatedMult_eq_zero_of_eval_ne (h0 : f.AgreeOrder 0) {t : ℝ} (ht : f.eval t ≠ 0) :
    isolatedMult (f.leftPiece t) (f.piece t) t = 0 := by
  have hL : ¬ (f.leftPiece t).IsRoot t := by
    rw [IsRoot, leftPiece_eval h0]; exact ht
  have hR : ¬ (f.piece t).IsRoot t := ht
  have hl := rootMultiplicity_eq_zero hL
  have hr := rootMultiplicity_eq_zero hR
  rw [isolatedMult_eq_ruleMult, hl, hr, cofactorAt_of_rootMultiplicity_zero hl,
    cofactorAt_of_rootMultiplicity_zero hr, leftPiece_eval h0,
    show (f.piece t).eval t = f.eval t from rfl]
  unfold ruleMult
  simp [mul_self_nonneg]

/-- The count of a zero interval is at least the order. -/
theorem le_intervalMult (m : ℕ) (μ : ℝ → ℕ) (p : ℝ) : m ≤ f.intervalMult m μ p := by
  unfold intervalMult; split_ifs <;> omega

/-- **Walking left along a zero run.** If the piece just left of `x` is zero, the run of zero
pieces ending at `x` starts at a break whose left piece is not zero, or reaches the left end. -/
theorem walk_left (F : PiecewisePoly) (n : ℕ) : ∀ x : ℝ, (F.breaks.filter (· < x)).card = n →
    F.leftPiece x = 0 → (∀ y < x, F.piece y = 0) ∨
      ∃ p ∈ F.breaks, p < x ∧ F.leftPiece p ≠ 0 ∧ ∀ y ∈ Ico p x, F.piece y = 0 := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
  intro x hn hx
  by_cases hB : (F.breaks.filter (· < x)).Nonempty
  · obtain ⟨hcB, hcx⟩ := mem_filter.1 (max'_mem _ hB)
    have hmax : ∀ d ∈ F.breaks, d < x → d ≤ (F.breaks.filter (· < x)).max' hB :=
      fun d hd h => le_max' _ d (mem_filter.2 ⟨hd, h⟩)
    have hcard : (F.breaks.filter (· < (F.breaks.filter (· < x)).max' hB)).card < n := by
      rw [← hn]
      refine card_lt_card ⟨fun d hd => ?_, fun h => ?_⟩
      · obtain ⟨h1, h2⟩ := mem_filter.1 hd
        exact mem_filter.2 ⟨h1, h2.trans hcx⟩
      · exact lt_irrefl _ (mem_filter.1 (h (max'_mem _ hB))).2
    generalize (F.breaks.filter (· < x)).max' hB = c at hcB hcx hmax hcard
    have hgap : F.NoBreakBetween c x := fun d hd => by
      by_cases h : d < x
      · exact Or.inl (hmax d hd h)
      · exact Or.inr (not_lt.1 h)
    have hc0 : F.piece c = 0 := by rw [← leftPiece_eq hcx hgap, hx]
    have hrun : ∀ y ∈ Ico c x, F.piece y = 0 := fun y hy => by
      rw [F.piece_eq_of_gap hgap hy.1 hy.2, hc0]
    by_cases hLc : F.leftPiece c = 0
    · rcases ih _ hcard c rfl hLc with h | ⟨p, hp, hpc, hLp, hrun'⟩
      · left
        intro y hy
        by_cases hyc : y < c
        · exact h y hyc
        · exact hrun y ⟨not_lt.1 hyc, hy⟩
      · right
        refine ⟨p, hp, hpc.trans hcx, hLp, fun y hy => ?_⟩
        by_cases hyc : y < c
        · exact hrun' y ⟨hy.1, hyc⟩
        · exact hrun y ⟨not_lt.1 hyc, hy.2⟩
    · exact Or.inr ⟨c, hcB, hcx, hLc, hrun⟩
  · left
    intro y hy
    have hgap : F.NoBreakBetween y x := fun d hd =>
      Or.inr (not_lt.1 fun h => hB ⟨d, mem_filter.2 ⟨hd, h⟩⟩)
    rw [← leftPiece_eq hy hgap, hx]

/-- A continuous curve is constant across a run of zero right derivatives. -/
theorem eval_eq_of_run (h0 : f.AgreeOrder 0) {p x : ℝ} (hpx : p ≤ x)
    (hz : ∀ y ∈ Ico p x, f.derivCurve.piece y = 0) : f.eval x = f.eval p :=
  constant_of_has_deriv_right_zero (f.continuous_eval h0).continuousOn
    (fun y hy => by
      have := f.hasDerivWithinAt_Ici y
      rwa [show f.derivCurve.eval y = 0 by
        change (f.derivCurve.piece y).eval y = 0; rw [hz y hy, eval_zero]] at this)
    x ⟨hpx, le_rfl⟩

/-- A polynomial at most its value just right of `x` has derivative at most `0` there. -/
theorem deriv_nonpos_of_right {P : ℝ[X]} {x δ : ℝ} (hδ : 0 < δ)
    (h : ∀ y ∈ Ioo x (x + δ), P.eval y ≤ P.eval x) : (derivative P).eval x ≤ 0 := by
  by_contra hpos
  push Not at hpos
  obtain ⟨ε, hε, hεP⟩ := Metric.eventually_nhds_iff.1
    ((derivative P).continuous.tendsto x |>.eventually (lt_mem_nhds hpos))
  have hmono : StrictMonoOn (fun y => P.eval y) (Icc x (x + min ε δ / 2)) :=
    strictMonoOn_of_deriv_pos (convex_Icc _ _) P.continuous.continuousOn fun y hy => by
      rw [interior_Icc] at hy
      rw [Polynomial.deriv]
      refine hεP ?_
      rw [Real.dist_eq, abs_lt]
      constructor <;> linarith [hy.1, hy.2, min_le_left ε δ]
  have hy : x + min ε δ / 2 ∈ Ioo x (x + δ) :=
    ⟨by linarith [lt_min hε hδ], by linarith [min_le_right ε δ, lt_min hε hδ]⟩
  have := hmono ⟨le_rfl, by linarith [lt_min hε hδ]⟩ ⟨by linarith [lt_min hε hδ], le_rfl⟩
    (by linarith [lt_min hε hδ])
  exact absurd (h _ hy) (not_le.2 this)

/-- A polynomial at most its value just left of `x` has derivative at least `0` there. -/
theorem deriv_nonneg_of_left {P : ℝ[X]} {x δ : ℝ} (hδ : 0 < δ)
    (h : ∀ y ∈ Ioo (x - δ) x, P.eval y ≤ P.eval x) : 0 ≤ (derivative P).eval x := by
  by_contra hneg
  push Not at hneg
  obtain ⟨ε, hε, hεP⟩ := Metric.eventually_nhds_iff.1
    ((derivative P).continuous.tendsto x |>.eventually (gt_mem_nhds hneg))
  have hanti : StrictAntiOn (fun y => P.eval y) (Icc (x - min ε δ / 2) x) :=
    strictAntiOn_of_deriv_neg (convex_Icc _ _) P.continuous.continuousOn fun y hy => by
      rw [interior_Icc] at hy
      rw [Polynomial.deriv]
      refine hεP ?_
      rw [Real.dist_eq, abs_lt]
      constructor <;> linarith [hy.1, hy.2, min_le_left ε δ]
  have hy : x - min ε δ / 2 ∈ Ioo (x - δ) x :=
    ⟨by linarith [min_le_right ε δ, lt_min hε hδ], by linarith [lt_min hε hδ]⟩
  have := hanti ⟨le_rfl, by linarith [lt_min hε hδ]⟩ ⟨by linarith [lt_min hε hδ], le_rfl⟩
    (by linarith [lt_min hε hδ])
  exact absurd (h _ hy) (not_le.2 this)

/-- **Rolle across a gap.** Between two zeros `b < a` of a continuous curve with none between,
the derivative curve has, strictly between, an isolated zero of multiplicity at least one, or the
start of a zero interval. -/
theorem exists_rolle_point (h0 : f.AgreeOrder 0) {b a : ℝ} (hba : b < a) (hb : f.eval b = 0)
    (ha : f.eval a = 0) (hne : ∀ x ∈ Ioo b a, f.eval x ≠ 0) :
    ∃ d ∈ Ioo b a, (f.derivCurve.leftPiece d ≠ 0 ∧ f.derivCurve.piece d ≠ 0 ∧
        1 ≤ isolatedMult (f.derivCurve.leftPiece d) (f.derivCurve.piece d) d) ∨
      (d ∈ f.breaks ∧ f.derivCurve.leftPiece d ≠ 0 ∧ f.derivCurve.piece d = 0) := by
  have hcont := f.continuous_eval h0
  obtain ⟨x, hxI, hxmax⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.2 hba.le)
    (continuous_abs.comp hcont).continuousOn
  have hmid : (b + a) / 2 ∈ Ioo b a := ⟨by linarith, by linarith⟩
  have hmid0 := hne _ hmid
  have hx : x ∈ Ioo b a := by
    have hle : |f.eval ((b + a) / 2)| ≤ |f.eval x| := hxmax (Ioo_subset_Icc_self hmid)
    refine ⟨lt_of_le_of_ne hxI.1 ?_, lt_of_le_of_ne hxI.2 ?_⟩
    · rintro rfl
      rw [hb, abs_zero] at hle
      exact hmid0 (abs_nonpos_iff.1 hle)
    · rintro rfl
      rw [ha, abs_zero] at hle
      exact hmid0 (abs_nonpos_iff.1 hle)
  have hs : f.eval x ≠ 0 := hne x hx
  obtain ⟨σ, hσ, hσx⟩ : ∃ σ : ℝ, (σ = 1 ∨ σ = -1) ∧ σ * f.eval x = |f.eval x| := by
    rcases le_or_gt 0 (f.eval x) with h | h
    · exact ⟨1, Or.inl rfl, by rw [one_mul, abs_of_nonneg h]⟩
    · exact ⟨-1, Or.inr rfl, by rw [abs_of_neg h]; ring⟩
  have hle : ∀ y ∈ Icc b a, σ * f.eval y ≤ σ * f.eval x := fun y hy => by
    rw [hσx]
    calc σ * f.eval y ≤ |σ * f.eval y| := le_abs_self _
      _ = |f.eval y| := by rcases hσ with rfl | rfl <;> simp
      _ ≤ |f.eval x| := hxmax hy
  -- the slope of the piece at `x`
  have hR : σ * (derivative (f.piece x)).eval x ≤ 0 := by
    obtain ⟨y, hxy, hgap⟩ := f.exists_gap_right x
    have := deriv_nonpos_of_right (P := C σ * f.piece x) (x := x) (δ := min (y - x) (a - x))
      (lt_min (by linarith) (by linarith [hx.2])) fun z hz => by
        have hz1 : z < y := by linarith [hz.2, min_le_left (y - x) (a - x)]
        have hz2 : z < a := by linarith [hz.2, min_le_right (y - x) (a - x)]
        have hpz : f.piece z = f.piece x := f.piece_eq_of_gap (b := y)
          (fun c hc => (hgap c hc).imp id id) hz.1.le hz1
        simp only [eval_mul, eval_C]
        rw [show (f.piece x).eval z = f.eval z by rw [eval_def, hpz],
          show (f.piece x).eval x = f.eval x from rfl]
        exact hle z ⟨by linarith [hx.1, hz.1], hz2.le⟩
    simpa [derivative_mul] using this
  -- the slope of the piece just left of `x`
  have hL : 0 ≤ σ * (derivative (f.leftPiece x)).eval x := by
    have := deriv_nonneg_of_left (P := C σ * f.leftPiece x) (x := x)
      (δ := min (x - f.leftStart x) (x - b))
      (lt_min (by linarith [f.leftStart_lt x]) (by linarith [hx.1])) fun z hz => by
        have hz1 : f.leftStart x < z := by
          linarith [hz.1, min_le_left (x - f.leftStart x) (x - b)]
        have hz2 : b < z := by linarith [hz.1, min_le_right (x - f.leftStart x) (x - b)]
        have hpz : f.piece z = f.leftPiece x :=
          f.piece_eq_of_gap (f.leftStart_gap x) hz1.le hz.2
        simp only [eval_mul, eval_C]
        rw [show (f.leftPiece x).eval z = f.eval z by rw [eval_def, hpz], leftPiece_eval h0]
        exact hle z ⟨hz2.le, by linarith [hz.2, hx.2]⟩
    simpa [derivative_mul] using this
  -- a zero run of the derivative curve ending at `x` starts inside the gap
  have hrun : f.derivCurve.leftPiece x = 0 → ∃ p ∈ f.breaks, b < p ∧ p < x ∧
      f.derivCurve.leftPiece p ≠ 0 ∧ f.derivCurve.piece p = 0 := by
    intro hL0
    rcases walk_left f.derivCurve _ x rfl hL0 with h | ⟨p, hp, hpx, hLp, hz⟩
    · exact absurd (by rw [eval_eq_of_run h0 hx.1.le fun y hy => h y hy.2, hb]) hs
    · refine ⟨p, hp, lt_of_not_ge fun hpb => hs ?_, hpx, hLp, hz p ⟨le_rfl, hpx⟩⟩
      rw [eval_eq_of_run h0 hx.1.le fun y hy => hz y ⟨hpb.trans hy.1, hy.2⟩, hb]
  by_cases hL0 : f.derivCurve.leftPiece x = 0
  · obtain ⟨p, hp, hbp, hpx, hLp, hp0⟩ := hrun hL0
    exact ⟨p, ⟨hbp, hpx.trans hx.2⟩, Or.inr ⟨hp, hLp, hp0⟩⟩
  by_cases hR0 : f.derivCurve.piece x = 0
  · refine ⟨x, hx, Or.inr ⟨?_, hL0, hR0⟩⟩
    by_contra hxB
    exact hL0 (by rw [derivCurve_leftPiece, f.leftPiece_eq_of_notMem hxB]; exact hR0)
  refine ⟨x, hx, Or.inl ⟨hL0, hR0, ?_⟩⟩
  change 1 ≤ isolatedMult (derivative (f.leftPiece x)) (derivative (f.piece x)) x
  by_cases hroot : (derivative (f.leftPiece x)).IsRoot x ∨ (derivative (f.piece x)).IsRoot x
  · refine le_trans ?_ (le_isolatedMult _ _ _)
    rcases hroot with h | h
    · exact le_max_of_le_left ((rootMultiplicity_pos hL0).2 h)
    · exact le_max_of_le_right ((rootMultiplicity_pos hR0).2 h)
  · push Not at hroot
    have hl := rootMultiplicity_eq_zero hroot.1
    have hr := rootMultiplicity_eq_zero hroot.2
    rw [isolatedMult_eq_ruleMult, hl, hr, cofactorAt_of_rootMultiplicity_zero hl,
      cofactorAt_of_rootMultiplicity_zero hr]
    have hl' : σ * (derivative (f.leftPiece x)).eval x ≠ 0 :=
      mul_ne_zero (by rcases hσ with rfl | rfl <;> norm_num) hroot.1
    have hr' : σ * (derivative (f.piece x)).eval x ≠ 0 :=
      mul_ne_zero (by rcases hσ with rfl | rfl <;> norm_num) hroot.2
    have hneg : (-1 : ℝ) ^ 0 * (derivative (f.leftPiece x)).eval x *
        (derivative (f.piece x)).eval x < 0 := by
      have h1 : 0 < σ * (derivative (f.leftPiece x)).eval x := lt_of_le_of_ne hL (Ne.symm hl')
      have h2 : σ * (derivative (f.piece x)).eval x < 0 := lt_of_le_of_ne hR hr'
      have hσ2 : σ * σ = 1 := by rcases hσ with rfl | rfl <;> norm_num
      nlinarith [mul_neg_of_pos_of_neg h1 h2]
    rw [pow_zero, one_mul] at hneg
    unfold ruleMult
    simp [hneg]

end Spline.PiecewisePoly
