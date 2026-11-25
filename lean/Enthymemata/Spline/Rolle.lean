import Enthymemata.Spline.ZeroCountBound

/-!
# Rolle for continuous splines (S82, Theorem 4.50)

Statement S82 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, after
Schumaker, *Spline Functions: Basic Theory*, Theorem 4.50, on the carrier with simple knots.

On a continuous curve `s`, not zero everywhere, at order `m ≥ 2` and with any multiplicities:
`Z(s) ≤ Z(D₊s) + 1`, with `D₊s` counted at order `m − 1` (`zeroCount_le_derivCurve`). Hence
`rolle450` for every `m ≥ 2`, Theorem 4.53 for simple knots at every order with no premise
(`theorem453_simple_of_rolle`), and S53's cubic bound with none
(`cubic_critical_ncard_le_of_rolle`).

The local half: at each zero set of `s`, the derivative curve has a zero set counted one less.

* `ruleMult`, `ruleMult_pred`: the parity rule of Definitions 4.45 and 4.46, and its value one order
  down when the sign test is negated.
* `rootMultiplicity_derivative`, `cofactorAt_derivative`: at a root of order `l ≥ 1` the derivative
  has order `l − 1` and cofactor `l·Q(t)`.
* `isolatedMult_derivative`: an isolated zero of `s` is one of `D₊s` with multiplicity one less.
* `intervalMult_derivCurve`, `leftEndMult_derivCurve`: a zero interval of `s`, interior, right end
  or left end, is one of `D₊s` on the same breaks with count one less.

The global half: between consecutive zero sets, a zero of `D₊s` counted at least once.

* `exists_rolle_point`: at the extremum of `|s|` in a gap the one-sided slopes have opposite weak
  signs, so `D₊s` has an isolated zero there, or the start of a zero interval (`walk_left`), inside
  the gap since `s` is constant and nonzero along it (`eval_eq_of_run`).
* `rightEnds`, `card_zeroSets_le`: each zero set but an unbounded one has a right end, a zero with a
  nonzero piece; all but the last right end have a zero after them.
* `exists_next_zero`, `exists_gap_points`: those right ends give distinct points of `D₊s`, one per
  gap, apart from the zero sets of `s`.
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

/-! ### The global half: the zero sets and their gaps -/

open Classical in
/-- The isolated zeros: points of the support where neither adjacent piece is zero and the curve
vanishes. -/
noncomputable def isoZeros (f : PiecewisePoly) : Finset ℝ :=
  f.zeroSupport.filter fun t => f.leftPiece t ≠ 0 ∧ f.piece t ≠ 0 ∧ f.eval t = 0

open Classical in
/-- The starts of the zero intervals. -/
noncomputable def starts (f : PiecewisePoly) : Finset ℝ :=
  f.breaks.filter fun p => f.leftPiece p ≠ 0 ∧ f.piece p = 0

open Classical in
/-- The right ends of the zero sets: zeros where the piece is not zero, so that the curve does
not vanish just to the right. -/
noncomputable def rightEnds (f : PiecewisePoly) : Finset ℝ :=
  f.zeroSupport.filter fun b => f.eval b = 0 ∧ f.piece b ≠ 0

theorem mem_zeroSupport {b : ℝ} (hb : f.piece b ≠ 0) (h : f.eval b = 0) : b ∈ f.zeroSupport := by
  classical
  unfold zeroSupport
  exact mem_union_right _ (mem_biUnion.2 ⟨f.piece b, mem_filter.2 ⟨f.piece_mem_pieceValues b, hb⟩,
    Multiset.mem_toFinset.2 ((mem_roots hb).2 h)⟩)

theorem mem_rightEnds {b : ℝ} : b ∈ f.rightEnds ↔ f.eval b = 0 ∧ f.piece b ≠ 0 := by
  classical
  unfold rightEnds
  rw [mem_filter]
  exact ⟨fun h => h.2, fun h => ⟨mem_zeroSupport h.2 h.1, h⟩⟩

theorem mem_starts {p : ℝ} : p ∈ f.starts ↔ p ∈ f.breaks ∧ f.leftPiece p ≠ 0 ∧ f.piece p = 0 := by
  classical
  unfold starts
  rw [mem_filter]

theorem mem_isoZeros {t : ℝ} : t ∈ f.isoZeros ↔
    t ∈ f.zeroSupport ∧ f.leftPiece t ≠ 0 ∧ f.piece t ≠ 0 ∧ f.eval t = 0 := by
  classical
  unfold isoZeros
  rw [mem_filter]

/-- On a continuous curve the isolated part is the sum over the isolated zeros. -/
theorem isolatedPart_eq (h0 : f.AgreeOrder 0) :
    f.isolatedPart = ∑ t ∈ f.isoZeros, isolatedMult (f.leftPiece t) (f.piece t) t := by
  classical
  unfold isolatedPart isoZeros
  rw [sum_filter]
  refine sum_congr rfl fun t _ => ?_
  by_cases h : f.leftPiece t ≠ 0 ∧ f.piece t ≠ 0
  · by_cases ht : f.eval t = 0
    · rw [if_pos h, if_pos ⟨h.1, h.2, ht⟩]
    · rw [if_pos h, if_neg (fun h' => ht h'.2.2), isolatedMult_eq_zero_of_eval_ne h0 ht]
  · rw [if_neg h, if_neg (fun h' => h ⟨h'.1, h'.2.1⟩)]

open Classical in
/-- A sum of the isolated contributions over any finite set is at most the isolated part. -/
theorem sum_le_isolatedPart (F : PiecewisePoly) (U : Finset ℝ) :
    ∑ t ∈ U, (if F.leftPiece t ≠ 0 ∧ F.piece t ≠ 0 then
      isolatedMult (F.leftPiece t) (F.piece t) t else 0) ≤ F.isolatedPart := by
  unfold isolatedPart
  calc ∑ t ∈ U, (if F.leftPiece t ≠ 0 ∧ F.piece t ≠ 0 then
          isolatedMult (F.leftPiece t) (F.piece t) t else 0)
      = ∑ t ∈ U.filter (· ∈ F.zeroSupport), (if F.leftPiece t ≠ 0 ∧ F.piece t ≠ 0 then
          isolatedMult (F.leftPiece t) (F.piece t) t else 0) := by
        rw [sum_filter]
        refine sum_congr rfl fun t _ => ?_
        by_cases ht : t ∈ F.zeroSupport
        · rw [if_pos ht]
        · rw [if_neg ht]
          split_ifs with h
          · exact F.isolatedMult_eq_zero_of_notMem ht h.2
          · rfl
    _ ≤ _ := sum_le_sum_of_subset_of_nonneg (fun t ht => (mem_filter.1 ht).2)
        fun _ _ _ => Nat.zero_le _

/-- Between two starts of zero intervals there is a break with a nonzero piece. -/
theorem exists_nonzero_between {p₁ p₂ : ℝ} (hp₁ : p₁ ∈ f.starts) (hp₂ : p₂ ∈ f.starts)
    (h : p₁ < p₂) : ∃ c ∈ f.breaks, p₁ < c ∧ c < p₂ ∧ f.piece c ≠ 0 := by
  obtain ⟨hB₁, -, h₁⟩ := mem_starts.1 hp₁
  obtain ⟨-, hL₂, -⟩ := mem_starts.1 hp₂
  by_contra hcon
  push Not at hcon
  refine hL₂ (leftPiece_eq_zero_of_run hB₁ h fun b hb hpb hbp => ?_)
  rcases hpb.lt_or_eq with hpb | rfl
  · exact hcon b hb hpb hbp
  · exact h₁

/-- A curve whose piece is zero at `lowPoint` and at every break is zero. -/
theorem exists_nonzero_break (hlow : f.piece f.lowPoint = 0) (hne : ∃ x, f.eval x ≠ 0) :
    ∃ c ∈ f.breaks, f.piece c ≠ 0 := by
  classical
  by_contra hcon
  push Not at hcon
  obtain ⟨x, hx⟩ := hne
  apply hx
  rw [eval_def]
  by_cases h : (f.breaks.filter (· ≤ x)).Nonempty
  · rw [piece_eq_lastBreak h, hcon _ (mem_filter.1 (max'_mem _ h)).1, eval_zero]
  · rw [piece_eq_lowPoint fun c hc => lt_of_not_ge fun h' => h ⟨c, mem_filter.2 ⟨hc, h'⟩⟩,
      hlow, eval_zero]

open Classical in
/-- **Counting the zero sets.** The isolated zeros, the zero intervals and the left-end interval
number at most one more than the right ends that have a zero after them. -/
theorem card_zeroSets_le (h0 : f.AgreeOrder 0) (hne : ∃ x, f.eval x ≠ 0) :
    f.isoZeros.card + f.starts.card + (if f.piece f.lowPoint = 0 then 1 else 0) ≤
      (f.rightEnds.filter fun b => ∃ x, b < x ∧ f.eval x = 0).card + 1 := by
  classical
  have hroot : ∀ q, f.leftPiece q = 0 → f.eval q = 0 := fun q hq => by
    rw [← leftPiece_eval h0, hq, eval_zero]
  -- the bounded and the unbounded starts
  set Bb := f.starts.filter fun p => ∃ c ∈ f.breaks, p < c ∧ f.piece c ≠ 0 with hBb
  set Bu := f.starts.filter fun p => ¬ ∃ c ∈ f.breaks, p < c ∧ f.piece c ≠ 0 with hBu
  have hsplit : f.starts.card = Bb.card + Bu.card :=
    (card_filter_add_card_filter_not _).symm
  -- the end of the zero interval of a bounded start
  have hq : ∀ p, ∃ q, p ∈ Bb → q ∈ f.breaks ∧ p < q ∧ f.piece q ≠ 0 ∧ f.leftPiece q = 0 ∧
      ∀ c ∈ f.breaks, p < c → f.piece c ≠ 0 → q ≤ c := fun p => by
    by_cases hp : p ∈ Bb
    · obtain ⟨hpS, hex⟩ := mem_filter.1 hp
      obtain ⟨hpB, -, hp0⟩ := mem_starts.1 hpS
      have hF : (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).Nonempty := by
        obtain ⟨c, hc, h⟩ := hex
        exact ⟨c, mem_filter.2 ⟨hc, h⟩⟩
      obtain ⟨hqB, hpq, hq0⟩ := mem_filter.1 (min'_mem _ hF)
      have hmin : ∀ c ∈ f.breaks, p < c → f.piece c ≠ 0 →
          (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' hF ≤ c :=
        fun c hc h1 h2 => min'_le _ _ (mem_filter.2 ⟨hc, h1, h2⟩)
      refine ⟨_, fun _ => ⟨hqB, hpq, hq0, leftPiece_eq_zero_of_run hpB hpq
        fun b hb hpb hbq => ?_, hmin⟩⟩
      rcases hpb.lt_or_eq with hpb | rfl
      · by_contra hb0
        exact absurd (hmin b hb hpb hb0) (not_le.2 hbq)
      · exact hp0
    · exact ⟨0, fun h => absurd h hp⟩
  choose qf hqf using hq
  have hqRE : ∀ p ∈ Bb, qf p ∈ f.rightEnds := fun p hp =>
    mem_rightEnds.2 ⟨hroot _ (hqf p hp).2.2.2.1, (hqf p hp).2.2.1⟩
  have hqinj : Set.InjOn qf Bb := by
    have hlt : ∀ p₁ ∈ Bb, ∀ p₂ ∈ Bb, p₁ < p₂ → qf p₁ < qf p₂ := fun p₁ h₁ p₂ h₂ h => by
      obtain ⟨c, hc, h1, h2, h3⟩ :=
        exists_nonzero_between (mem_filter.1 h₁).1 (mem_filter.1 h₂).1 h
      exact ((hqf p₁ h₁).2.2.2.2 c hc h1 h3).trans_lt (h2.trans (hqf p₂ h₂).2.1)
    intro p₁ h₁ p₂ h₂ he
    rcases lt_trichotomy p₁ p₂ with h | h | h
    · exact absurd he (hlt p₁ h₁ p₂ h₂ h).ne
    · exact h
    · exact absurd he (hlt p₂ h₂ p₁ h₁ h).ne'
  have hdisj : Disjoint f.isoZeros (Bb.image qf) := by
    rw [Finset.disjoint_left]
    intro t ht ht'
    obtain ⟨p, hp, rfl⟩ := mem_image.1 ht'
    exact (mem_isoZeros.1 ht).2.1 (hqf p hp).2.2.2.1
  have hsub : f.isoZeros ∪ Bb.image qf ⊆ f.rightEnds := by
    intro t ht
    rcases mem_union.1 ht with ht | ht
    · obtain ⟨-, -, h1, h2⟩ := mem_isoZeros.1 ht
      exact mem_rightEnds.2 ⟨h2, h1⟩
    · obtain ⟨p, hp, rfl⟩ := mem_image.1 ht
      exact hqRE p hp
  have hcardU : (f.isoZeros ∪ Bb.image qf).card = f.isoZeros.card + Bb.card := by
    rw [card_union_of_disjoint hdisj, card_image_of_injOn hqinj]
  -- the left-end interval's right end
  have hinj : f.isoZeros.card + Bb.card + (if f.piece f.lowPoint = 0 then 1 else 0) ≤
      f.rightEnds.card := by
    by_cases hlow : f.piece f.lowPoint = 0
    · rw [if_pos hlow]
      obtain ⟨c, hc, hc0⟩ := exists_nonzero_break hlow hne
      have hF : (f.breaks.filter fun c => f.piece c ≠ 0).Nonempty := ⟨c, mem_filter.2 ⟨hc, hc0⟩⟩
      obtain ⟨hqB, hq0⟩ := mem_filter.1 (min'_mem _ hF)
      have hmin : ∀ c ∈ f.breaks, f.piece c ≠ 0 →
          (f.breaks.filter fun c => f.piece c ≠ 0).min' hF ≤ c :=
        fun c hc h => min'_le _ _ (mem_filter.2 ⟨hc, h⟩)
      generalize (f.breaks.filter fun c => f.piece c ≠ 0).min' hF = q at hqB hq0 hmin
      have hLq : ∀ c, c ≤ q → f.leftPiece c = 0 := fun c hcq =>
        leftPiece_eq_zero_of_low hlow fun b hb hbc => by
          by_contra hb0
          exact absurd (hmin b hb hb0) (not_le.2 (hbc.trans_le hcq))
      have hqn : q ∉ f.isoZeros ∪ Bb.image qf := by
        intro h
        rcases mem_union.1 h with h | h
        · exact (mem_isoZeros.1 h).2.1 (hLq q le_rfl)
        · obtain ⟨p, hp, hpq⟩ := mem_image.1 h
          have := (hqf p hp).2.1
          rw [hpq] at this
          exact (mem_starts.1 (mem_filter.1 hp).1).2.1 (hLq p this.le)
      have := card_le_card (insert_subset (mem_rightEnds.2 ⟨hroot q (hLq q le_rfl), hq0⟩) hsub)
      rw [card_insert_of_notMem hqn, hcardU] at this
      exact this
    · rw [if_neg hlow, add_zero, ← hcardU]
      exact card_le_card hsub
  -- at most one unbounded start, and with one every right end has a zero after it
  have hBu : Bu.card ≤ 1 := by
    refine card_le_one.2 fun p₁ h₁ p₂ h₂ => ?_
    by_contra hne'
    rcases lt_or_gt_of_ne hne' with h | h
    · obtain ⟨c, hc, h1, -, h3⟩ :=
        exists_nonzero_between (mem_filter.1 h₁).1 (mem_filter.1 h₂).1 h
      exact (mem_filter.1 h₁).2 ⟨c, hc, h1, h3⟩
    · obtain ⟨c, hc, h1, -, h3⟩ :=
        exists_nonzero_between (mem_filter.1 h₂).1 (mem_filter.1 h₁).1 h
      exact (mem_filter.1 h₂).2 ⟨c, hc, h1, h3⟩
  have hlast : (f.rightEnds.filter fun b => ¬ ∃ x, b < x ∧ f.eval x = 0).card ≤ 1 := by
    refine card_le_one.2 fun b₁ h₁ b₂ h₂ => ?_
    by_contra hne'
    rcases lt_or_gt_of_ne hne' with h | h
    · exact (mem_filter.1 h₁).2 ⟨b₂, h, (mem_rightEnds.1 (mem_filter.1 h₂).1).1⟩
    · exact (mem_filter.1 h₂).2 ⟨b₁, h, (mem_rightEnds.1 (mem_filter.1 h₁).1).1⟩
  have hnone : Bu.Nonempty →
      (f.rightEnds.filter fun b => ¬ ∃ x, b < x ∧ f.eval x = 0).card = 0 := by
    rintro ⟨p, hp⟩
    obtain ⟨hpS, hpu⟩ := mem_filter.1 hp
    obtain ⟨hpB, -, hp0⟩ := mem_starts.1 hpS
    push Not at hpu
    rw [card_eq_zero, filter_eq_empty_iff]
    intro b hb hcon
    obtain ⟨hb0, hbp⟩ := mem_rightEnds.1 hb
    refine hcon ⟨p, lt_of_not_ge fun hpb => hbp ?_, by rw [eval_def, hp0, eval_zero]⟩
    have hF : (f.breaks.filter (· ≤ b)).Nonempty := ⟨p, mem_filter.2 ⟨hpB, hpb⟩⟩
    rw [piece_eq_lastBreak hF]
    obtain ⟨h1, h2⟩ := mem_filter.1 (max'_mem _ hF)
    have hple : p ≤ (f.breaks.filter (· ≤ b)).max' hF := le_max' _ p (mem_filter.2 ⟨hpB, hpb⟩)
    rcases hple.lt_or_eq with h | h
    · exact hpu _ h1 h
    · rw [← h]; exact hp0
  have hRE : f.rightEnds.card = (f.rightEnds.filter fun b => ∃ x, b < x ∧ f.eval x = 0).card +
      (f.rightEnds.filter fun b => ¬ ∃ x, b < x ∧ f.eval x = 0).card :=
    (card_filter_add_card_filter_not _).symm
  by_cases hBu0 : Bu.Nonempty
  · have := hnone hBu0
    omega
  · rw [Finset.not_nonempty_iff_eq_empty] at hBu0
    rw [hBu0, Finset.card_empty] at hsplit
    omega

/-- The next zero right of a right end. -/
theorem exists_next_zero (h0 : f.AgreeOrder 0) {b : ℝ} (hb : f.piece b ≠ 0)
    (hz : ∃ x, b < x ∧ f.eval x = 0) :
    ∃ a, b < a ∧ f.eval a = 0 ∧ ∀ x ∈ Ioo b a, f.eval x ≠ 0 := by
  classical
  obtain ⟨y, hby, hgap⟩ := f.exists_gap_right b
  obtain ⟨δ, hδ, hδz⟩ : ∃ δ > 0, ∀ x ∈ Ioo b (b + δ), f.eval x ≠ 0 := by
    set S := (f.piece b).roots.toFinset.filter (b < ·) with hS
    refine ⟨min (y - b) (if h : S.Nonempty then S.min' h - b else 1),
      lt_min (by linarith) ?_, fun x hx hx0 => ?_⟩
    · split_ifs with h
      · linarith [(mem_filter.1 (S.min'_mem h)).2]
      · norm_num
    · have hx1 : x < y := by
        linarith [hx.2, min_le_left (y - b) (if h : S.Nonempty then S.min' h - b else 1)]
      have hpx : f.piece x = f.piece b :=
        f.piece_eq_of_gap (b := y) (fun c hc => (hgap c hc).imp id id) hx.1.le hx1
      have hxS : x ∈ S := mem_filter.2 ⟨Multiset.mem_toFinset.2 ((mem_roots hb).2
        (by rw [IsRoot, ← hpx]; exact hx0)), hx.1⟩
      have hSne : S.Nonempty := ⟨x, hxS⟩
      have h1 : S.min' hSne ≤ x := S.min'_le x hxS
      have h2 := min_le_right (y - b) (if h : S.Nonempty then S.min' h - b else 1)
      have hx2 := hx.2
      rw [dif_pos hSne] at h2 hx2
      linarith
  have hZc : IsClosed {x | b + δ ≤ x ∧ f.eval x = 0} :=
    isClosed_Ici.inter (isClosed_eq (f.continuous_eval h0) continuous_const)
  have hZne : ({x | b + δ ≤ x ∧ f.eval x = 0} : Set ℝ).Nonempty := by
    obtain ⟨x, hbx, hx⟩ := hz
    exact ⟨x, le_of_not_gt fun h => hδz x ⟨hbx, h⟩ hx, hx⟩
  have hZb : BddBelow {x | b + δ ≤ x ∧ f.eval x = 0} := ⟨b + δ, fun x hx => hx.1⟩
  have ha := hZc.csInf_mem hZne hZb
  refine ⟨sInf {x | b + δ ≤ x ∧ f.eval x = 0}, by linarith [ha.1], ha.2, fun x hx hx0 => ?_⟩
  by_cases hxδ : x < b + δ
  · exact hδz x ⟨hx.1, hxδ⟩ hx0
  · exact absurd (csInf_le hZb ⟨not_lt.1 hxδ, hx0⟩) (not_le.2 hx.2)

open Classical in
/-- **A zero of the derivative curve in every gap.** For each right end with a zero after it, the
derivative curve has, before the next zero, an isolated zero or the start of a zero interval, at a
point where the curve is not zero; distinct right ends give distinct points. -/
theorem exists_gap_points (h0 : f.AgreeOrder 0) :
    ∃ Di Ds : Finset ℝ,
      Di.card + Ds.card = (f.rightEnds.filter fun b => ∃ x, b < x ∧ f.eval x = 0).card ∧
      (∀ t ∈ Di, f.eval t ≠ 0 ∧ f.derivCurve.leftPiece t ≠ 0 ∧ f.derivCurve.piece t ≠ 0 ∧
        1 ≤ isolatedMult (f.derivCurve.leftPiece t) (f.derivCurve.piece t) t) ∧
      (∀ p ∈ Ds, f.eval p ≠ 0 ∧ p ∈ f.derivCurve.starts) := by
  set R := f.rightEnds.filter fun b => ∃ x, b < x ∧ f.eval x = 0 with hR
  have key : ∀ b, ∃ d, b ∈ R → b < d ∧ (∀ b' ∈ R, b < b' → d < b') ∧ f.eval d ≠ 0 ∧
      ((f.derivCurve.leftPiece d ≠ 0 ∧ f.derivCurve.piece d ≠ 0 ∧
        1 ≤ isolatedMult (f.derivCurve.leftPiece d) (f.derivCurve.piece d) d) ∨
      (d ∈ f.breaks ∧ f.derivCurve.leftPiece d ≠ 0 ∧ f.derivCurve.piece d = 0)) := fun b => by
    by_cases hb : b ∈ R
    · obtain ⟨hbR, hz⟩ := mem_filter.1 hb
      obtain ⟨hb0, hbp⟩ := mem_rightEnds.1 hbR
      obtain ⟨a, hba, ha, hgap⟩ := exists_next_zero h0 hbp hz
      obtain ⟨d, hd, hkind⟩ := exists_rolle_point h0 hba hb0 ha hgap
      refine ⟨d, fun _ => ⟨hd.1, fun b' hb' hbb' => hd.2.trans_le ?_, hgap d hd, hkind⟩⟩
      by_contra hcon
      push Not at hcon
      exact hgap b' ⟨hbb', hcon⟩ (mem_rightEnds.1 (mem_filter.1 hb').1).1
    · exact ⟨0, fun h => absurd h hb⟩
  choose d hd using key
  have hinj : Set.InjOn d R := by
    have hlt : ∀ b₁ ∈ R, ∀ b₂ ∈ R, b₁ < b₂ → d b₁ < d b₂ := fun b₁ h₁ b₂ h₂ h =>
      ((hd b₁ h₁).2.1 b₂ h₂ h).trans (hd b₂ h₂).1
    intro b₁ h₁ b₂ h₂ he
    rcases lt_trichotomy b₁ b₂ with h | h | h
    · exact absurd he (hlt b₁ h₁ b₂ h₂ h).ne
    · exact h
    · exact absurd he (hlt b₂ h₂ b₁ h₁ h).ne'
  refine ⟨(R.filter fun b => f.derivCurve.leftPiece (d b) ≠ 0 ∧ f.derivCurve.piece (d b) ≠ 0 ∧
      1 ≤ isolatedMult (f.derivCurve.leftPiece (d b)) (f.derivCurve.piece (d b)) (d b)).image d,
    (R.filter fun b => ¬ (f.derivCurve.leftPiece (d b) ≠ 0 ∧ f.derivCurve.piece (d b) ≠ 0 ∧
      1 ≤ isolatedMult (f.derivCurve.leftPiece (d b)) (f.derivCurve.piece (d b)) (d b))).image d,
    ?_, ?_, ?_⟩
  · rw [card_image_of_injOn (hinj.mono fun b hb => (mem_filter.1 hb).1),
      card_image_of_injOn (hinj.mono fun b hb => (mem_filter.1 hb).1)]
    exact card_filter_add_card_filter_not _
  · intro t ht
    obtain ⟨b, hb, rfl⟩ := mem_image.1 ht
    obtain ⟨hbR, hk⟩ := mem_filter.1 hb
    exact ⟨(hd b hbR).2.2.1, hk⟩
  · intro p hp
    obtain ⟨b, hb, rfl⟩ := mem_image.1 hp
    obtain ⟨hbR, hk⟩ := mem_filter.1 hb
    refine ⟨(hd b hbR).2.2.1, ?_⟩
    rcases (hd b hbR).2.2.2 with h | h
    · exact absurd h hk
    · exact mem_starts.2 h

/-- **S82, Rolle for continuous splines** (Theorem 4.50), for any multiplicities: a continuous
curve that is not zero everywhere has, at order `m ≥ 2`, at most one zero more than its
derivative curve at order `m − 1`, both counted by Definition 4.47 with the same multiplicities. -/
theorem zeroCount_le_derivCurve (h0 : f.AgreeOrder 0) {m : ℕ} (hm : 2 ≤ m) (μ : ℝ → ℕ)
    (hne : ∃ x, f.eval x ≠ 0) : f.zeroCount m μ ≤ f.derivCurve.zeroCount (m - 1) μ + 1 := by
  classical
  obtain ⟨Di, Ds, hcard, hDi, hDs⟩ := exists_gap_points h0
  have h6 := card_zeroSets_le h0 hne
  -- the isolated zeros, one order down
  have hiso : ∀ t ∈ f.isoZeros, f.derivCurve.leftPiece t ≠ 0 ∧ f.derivCurve.piece t ≠ 0 ∧
      isolatedMult (f.derivCurve.leftPiece t) (f.derivCurve.piece t) t + 1 =
        isolatedMult (f.leftPiece t) (f.piece t) t := fun t ht => by
    obtain ⟨-, hL, hR, ht0⟩ := mem_isoZeros.1 ht
    have hRt : (f.piece t).IsRoot t := ht0
    have hLt : (f.leftPiece t).IsRoot t := leftPiece_isRoot h0 hRt
    exact ⟨derivative_ne_zero_of_isRoot hL hLt, derivative_ne_zero_of_isRoot hR hRt,
      isolatedMult_derivative hL hR hLt hRt⟩
  -- the zero intervals, one order down
  have hst : ∀ p ∈ f.starts, p ∈ f.derivCurve.starts ∧
      f.derivCurve.intervalMult (m - 1) μ p + 1 = f.intervalMult m μ p := fun p hp => by
    obtain ⟨hpB, hL, hp0⟩ := mem_starts.1 hp
    have hLp : (f.leftPiece p).IsRoot p := leftPiece_isRoot h0 (by rw [hp0]; exact eval_zero)
    refine ⟨mem_starts.2 ⟨hpB, derivative_ne_zero_of_isRoot hL hLp, ?_⟩,
      intervalMult_derivCurve h0 (by omega) hpB hL hp0⟩
    change derivative (f.piece p) = 0
    rw [hp0, derivative_zero]
  -- the left-end interval, one order down
  have hle : f.leftEndMult m μ ≤
      f.derivCurve.leftEndMult (m - 1) μ + (if f.piece f.lowPoint = 0 then 1 else 0) := by
    by_cases hlow : f.piece f.lowPoint = 0
    · rw [if_pos hlow, leftEndMult_derivCurve h0 (by omega) hlow (exists_nonzero_break hlow hne)]
    · unfold leftEndMult
      rw [if_neg hlow]
      exact Nat.zero_le _
  -- the sums
  obtain ⟨I', hI'⟩ : ∃ I' : ℝ → ℕ, ∀ t, I' t =
      if f.derivCurve.leftPiece t ≠ 0 ∧ f.derivCurve.piece t ≠ 0 then
        isolatedMult (f.derivCurve.leftPiece t) (f.derivCurve.piece t) t else 0 :=
    ⟨_, fun _ => rfl⟩
  have hA : ∑ t ∈ f.isoZeros, isolatedMult (f.leftPiece t) (f.piece t) t =
      ∑ t ∈ f.isoZeros, I' t + f.isoZeros.card := by
    rw [card_eq_sum_ones, ← sum_add_distrib]
    refine sum_congr rfl fun t ht => ?_
    obtain ⟨h1, h2, h3⟩ := hiso t ht
    rw [hI' t, if_pos ⟨h1, h2⟩, h3]
  have hB : ∑ p ∈ f.starts, f.intervalMult m μ p =
      ∑ p ∈ f.starts, f.derivCurve.intervalMult (m - 1) μ p + f.starts.card := by
    rw [card_eq_sum_ones, ← sum_add_distrib]
    exact sum_congr rfl fun p hp => (hst p hp).2.symm
  have hdA : Disjoint f.isoZeros Di := Finset.disjoint_left.2 fun t ht ht' =>
    (hDi t ht').1 (mem_isoZeros.1 ht).2.2.2
  have hdB : Disjoint f.starts Ds := Finset.disjoint_left.2 fun p hp hp' =>
    (hDs p hp').1 (by rw [eval_def, (mem_starts.1 hp).2.2, eval_zero])
  have hDi1 : Di.card ≤ ∑ t ∈ Di, I' t := by
    rw [card_eq_sum_ones]
    exact sum_le_sum fun t ht => by
      obtain ⟨-, h1, h2, h3⟩ := hDi t ht
      rw [hI' t, if_pos ⟨h1, h2⟩]
      exact h3
  have hDs1 : Ds.card ≤ ∑ p ∈ Ds, f.derivCurve.intervalMult (m - 1) μ p := by
    rw [card_eq_sum_ones]
    exact sum_le_sum fun p _ => le_trans (by omega) (le_intervalMult (m - 1) μ p)
  have hisoD : ∑ t ∈ f.isoZeros ∪ Di, I' t ≤ f.derivCurve.isolatedPart := by
    have := sum_le_isolatedPart f.derivCurve (f.isoZeros ∪ Di)
    rwa [← sum_congr rfl fun t _ => hI' t] at this
  rw [sum_union hdA] at hisoD
  have hstD : ∑ p ∈ f.starts ∪ Ds, f.derivCurve.intervalMult (m - 1) μ p ≤
      ∑ p ∈ f.derivCurve.starts, f.derivCurve.intervalMult (m - 1) μ p :=
    sum_le_sum_of_subset_of_nonneg (union_subset (fun p hp => (hst p hp).1)
      fun p hp => (hDs p hp).2) fun _ _ _ => Nat.zero_le _
  rw [sum_union hdB] at hstD
  have hZ : f.zeroCount m μ = ∑ t ∈ f.isoZeros, isolatedMult (f.leftPiece t) (f.piece t) t +
      ∑ p ∈ f.starts, f.intervalMult m μ p + f.leftEndMult m μ := by
    unfold zeroCount
    rw [isolatedPart_eq h0]
    rfl
  have hZ' : f.derivCurve.zeroCount (m - 1) μ = f.derivCurve.isolatedPart +
      ∑ p ∈ f.derivCurve.starts, f.derivCurve.intervalMult (m - 1) μ p +
        f.derivCurve.leftEndMult (m - 1) μ := rfl
  rw [hZ, hZ', hA, hB]
  have : ∑ t ∈ f.isoZeros, I' t + ∑ t ∈ Di, I' t ≤ f.derivCurve.isolatedPart := hisoD
  omega

/-- **S82 as posed** (`Rolle450`): Theorem 4.50 for simple knots, at every order `m ≥ 2`. -/
theorem rolle450 {m : ℕ} (hm : 2 ≤ m) : Rolle450 m := fun g hg hne =>
  zeroCount_le_derivCurve (((g.inSpace_simple_iff hm).1 hg).2.mono (Nat.zero_le _)) hm _ hne

/-- **S83 with no premise:** Theorem 4.53 for simple knots, at every order `m ≥ 1`. -/
theorem theorem453_simple_of_rolle {m : ℕ} (hm : 1 ≤ m) : Theorem453 m fun _ => 1 :=
  theorem453_simple (fun _ hm => rolle450 hm) m hm

/-- **S53's global bound with no premise.** A cubic with `k` simple knots whose derivative is not
identically zero has at most `k + 2` critical points inside its spans that are not flat. -/
theorem cubic_critical_ncard_le_of_rolle (hf : f.InSpace 4 fun _ => 1)
    (hD : ∃ x, f.derivCurve.eval x ≠ 0) :
    {x | x ∉ f.breaks ∧ derivative (f.piece x) ≠ 0 ∧ (derivative (f.piece x)).eval x = 0}.ncard ≤
      f.breaks.card + 2 :=
  f.cubic_critical_ncard_le (theorem453_cubic fun _ hm => rolle450 hm) hf hD

end Spline.PiecewisePoly
