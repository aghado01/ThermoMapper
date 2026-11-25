import Enthymemata.Spline.ZeroCount
import Mathlib.Analysis.Calculus.MeanValue

/-!
# Theorem 4.53 at order 1 (S81)

Statement S81 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`, on the zero
count of `ZeroCount.lean` (Schumaker, *Spline Functions: Basic Theory*, Definitions 4.45 to 4.47).

* `theorem453_one`: a piecewise constant with `K` breaks has at most `K` zeros in Schumaker's count,
  `Theorem453 1 fun _ => 1`. Each zero is charged to breaks of its own: an isolated zero, a jump
  through zero, to its break (`isolatedPart_le_one`); a zero interval from the break `p` to the next
  break `q` with a nonzero piece, to the breaks from `p` to `q` (`zeroBlock`,
  `intervalMult_le_one`);
  the zero interval at the left end, to the breaks up to its first nonzero break (`leftBlock`,
  `leftEndMult_le_one`). The charged sets are disjoint.
-/

open Polynomial Finset

namespace Spline

namespace PiecewisePoly

variable {f : PiecewisePoly}

/-! ### Pieces read at breaks -/

/-- With a break at or below `y`, the piece at `y` is the piece at the last such break. -/
theorem piece_eq_lastBreak {y : ℝ} (h : (f.breaks.filter (· ≤ y)).Nonempty) :
    f.piece y = f.piece ((f.breaks.filter (· ≤ y)).max' h) := by
  have hm := mem_filter.1 (max'_mem _ h)
  refine f.piece_eq _ y hm.2 fun c hc => ?_
  by_cases hcy : c ≤ y
  · exact Or.inl (le_max' _ c (mem_filter.2 ⟨hc, hcy⟩))
  · exact Or.inr (lt_of_not_ge hcy)

/-- Below every break the piece is the piece at `lowPoint`. -/
theorem piece_eq_lowPoint {y : ℝ} (h : ∀ c ∈ f.breaks, y < c) : f.piece y = f.piece f.lowPoint := by
  have hlow : ∀ c ∈ f.breaks, f.lowPoint < c := fun c hc => by
    unfold lowPoint
    rw [dif_pos ⟨c, hc⟩]
    linarith [Finset.min'_le f.breaks c hc]
  rcases le_total f.lowPoint y with hle | hle
  · exact f.piece_eq _ y hle fun c hc => Or.inr (h c hc)
  · exact (f.piece_eq y _ hle fun c hc => Or.inr (hlow c hc)).symm

/-- The piece just left of `c` is the piece at any point left of `c` with no break between. -/
theorem leftPiece_eq {x c : ℝ} (hxc : x < c) (hgap : f.NoBreakBetween x c) :
    f.leftPiece c = f.piece x :=
  f.piece_eq_of_gaps (f.leftStart_lt c) (f.leftStart_gap c) hxc hgap

/-- If the piece is zero at the break `p` and at each break from `p` up to `c`, excluded, then the
piece just left of `c` is zero. -/
theorem leftPiece_eq_zero_of_run {p c : ℝ} (hp : p ∈ f.breaks) (hpc : p < c)
    (hz : ∀ b ∈ f.breaks, p ≤ b → b < c → f.piece b = 0) : f.leftPiece c = 0 := by
  have hL : (f.breaks.filter (· < c)).Nonempty := ⟨p, mem_filter.2 ⟨hp, hpc⟩⟩
  have hm := mem_filter.1 (max'_mem _ hL)
  have hpm : p ≤ (f.breaks.filter (· < c)).max' hL := le_max' _ p (mem_filter.2 ⟨hp, hpc⟩)
  rw [f.leftPiece_eq hm.2 fun b hb => ?_]
  · exact hz _ hm.1 hpm hm.2
  · by_cases hbc : b < c
    · exact Or.inl (le_max' _ b (mem_filter.2 ⟨hb, hbc⟩))
    · exact Or.inr (not_lt.1 hbc)

/-- If the piece is zero at `lowPoint` and at each break below `c`, it is zero just left of `c`. -/
theorem leftPiece_eq_zero_of_low {c : ℝ} (hlow : f.piece f.lowPoint = 0)
    (hz : ∀ b ∈ f.breaks, b < c → f.piece b = 0) : f.leftPiece c = 0 := by
  unfold leftPiece
  by_cases h : (f.breaks.filter (· ≤ f.leftStart c)).Nonempty
  · rw [piece_eq_lastBreak h]
    have hm := mem_filter.1 (max'_mem _ h)
    exact hz _ hm.1 (hm.2.trans_lt (f.leftStart_lt c))
  · rw [piece_eq_lowPoint fun b hb => lt_of_not_ge fun hb' => h ⟨b, mem_filter.2 ⟨hb, hb'⟩⟩,
      hlow]

/-! ### Order one -/

/-- A curve of order 1 is piecewise constant. -/
theorem piece_eq_C_of_order_one {μ : ℝ → ℕ} (h : f.InSpace 1 μ) (x : ℝ) :
    f.piece x = C ((f.piece x).coeff 0) :=
  eq_C_of_natDegree_eq_zero (Nat.lt_one_iff.1 (h.1 x))

theorem rootMultiplicity_C_ne {a : ℝ} (ha : a ≠ 0) (t : ℝ) : (C a).rootMultiplicity t = 0 :=
  rootMultiplicity_eq_zero (by simp [ha])

theorem cofactorAt_C {a : ℝ} (ha : a ≠ 0) (t : ℝ) : cofactorAt (C a) t = a := by
  simp [cofactorAt, rootMultiplicity_C_ne ha]

/-- Between two nonzero constants the isolated multiplicity is at most one. -/
theorem isolatedMult_C_le {a b : ℝ} (ha : a ≠ 0) (hb : b ≠ 0) (t : ℝ) :
    isolatedMult (C a) (C b) t ≤ 1 := by
  unfold isolatedMult
  rw [rootMultiplicity_C_ne ha, rootMultiplicity_C_ne hb]
  split_ifs <;> simp

/-- Between equal nonzero constants there is no isolated zero. -/
theorem isolatedMult_C_self {a : ℝ} (ha : a ≠ 0) (t : ℝ) : isolatedMult (C a) (C a) t = 0 := by
  unfold isolatedMult
  rw [rootMultiplicity_C_ne ha, cofactorAt_C ha]
  simp [mul_self_nonneg]

/-- The leftmost piece is a piece. -/
theorem leftPiece_eq_C_of_order_one {μ : ℝ → ℕ} (h : f.InSpace 1 μ) (t : ℝ) :
    f.leftPiece t = C ((f.leftPiece t).coeff 0) :=
  piece_eq_C_of_order_one h _

/-- **Isolated zeros of a piecewise constant** are jumps through zero at breaks: their part of the
count is at most the number of breaks with nonzero pieces on both sides. -/
theorem isolatedPart_le_one {μ : ℝ → ℕ} (h : f.InSpace 1 μ) :
    f.isolatedPart ≤ (f.breaks.filter fun t => f.leftPiece t ≠ 0 ∧ f.piece t ≠ 0).card := by
  classical
  unfold isolatedPart
  calc _ ≤ ∑ t ∈ f.zeroSupport,
        if t ∈ f.breaks.filter (fun t => f.leftPiece t ≠ 0 ∧ f.piece t ≠ 0) then 1 else 0 :=
        sum_le_sum fun t _ => ?_
    _ = (f.zeroSupport.filter
        (· ∈ f.breaks.filter (fun t => f.leftPiece t ≠ 0 ∧ f.piece t ≠ 0))).card :=
        (card_filter _ _).symm
    _ ≤ _ := card_le_card fun t ht => (mem_filter.1 ht).2
  by_cases h1 : f.leftPiece t ≠ 0 ∧ f.piece t ≠ 0
  · rw [if_pos h1]
    have ha : (f.leftPiece t).coeff 0 ≠ 0 := fun e =>
      h1.1 (by rw [leftPiece_eq_C_of_order_one h t, e, C_0])
    have hb : (f.piece t).coeff 0 ≠ 0 := fun e => h1.2 (by rw [piece_eq_C_of_order_one h t, e, C_0])
    by_cases ht : t ∈ f.breaks
    · rw [if_pos (mem_filter.2 ⟨ht, h1⟩), leftPiece_eq_C_of_order_one h t,
        piece_eq_C_of_order_one h t]
      exact isolatedMult_C_le ha hb t
    · rw [f.leftPiece_eq_of_notMem ht, piece_eq_C_of_order_one h t,
        isolatedMult_C_self hb]
      exact Nat.zero_le _
  · rw [if_neg h1]
    exact Nat.zero_le _

/-- Two points of a finset outside a subset add two to its size. -/
theorem card_add_two_le {s t : Finset ℝ} {a b : ℝ} (hst : s ⊆ t) (ha : a ∈ t) (hb : b ∈ t)
    (hab : a ≠ b) (has : a ∉ s) (hbs : b ∉ s) : s.card + 2 ≤ t.card := by
  have h := card_le_card (insert_subset ha (insert_subset hb hst))
  rw [card_insert_of_notMem (by simp [hab, has]), card_insert_of_notMem hbs] at h
  omega

/-- A point of a finset outside a subset adds one to its size. -/
theorem card_add_one_le {s t : Finset ℝ} {a : ℝ} (hst : s ⊆ t) (ha : a ∈ t) (has : a ∉ s) :
    s.card + 1 ≤ t.card := by
  have h := card_le_card (insert_subset ha hst)
  rwa [card_insert_of_notMem has] at h

/-! ### The breaks a zero interval is charged to -/

variable (f) in
open Classical in
/-- The breaks a zero interval starting at `p` is charged to: from `p` up to the next break with a
nonzero piece, or to the right end. -/
noncomputable def zeroBlock (p : ℝ) : Finset ℝ :=
  if h : (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).Nonempty then
    f.breaks.filter fun c => p ≤ c ∧ c ≤ (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h
  else f.breaks.filter fun c => p ≤ c

theorem mem_zeroBlock {p c : ℝ} : c ∈ f.zeroBlock p ↔
    c ∈ f.breaks ∧ p ≤ c ∧ ∀ d ∈ f.breaks, p < d → f.piece d ≠ 0 → c ≤ d := by
  classical
  unfold zeroBlock
  split_ifs with h
  · simp only [mem_filter, le_min'_iff, and_imp]
  · rw [mem_filter]
    refine ⟨fun ⟨a, b⟩ => ⟨a, b, fun d hd h1 h2 => absurd ⟨d, ?_⟩ h⟩, fun ⟨a, b, _⟩ => ⟨a, b⟩⟩
    exact mem_filter.2 ⟨hd, h1, h2⟩

/-- Inside the block of a zero interval, past its start, the piece just left is zero. -/
theorem leftPiece_eq_zero_of_mem_zeroBlock {p c : ℝ} (hp : p ∈ f.breaks) (hp0 : f.piece p = 0)
    (hc : c ∈ f.zeroBlock p) (hpc : p < c) : f.leftPiece c = 0 := by
  obtain ⟨-, -, hc⟩ := mem_zeroBlock.1 hc
  refine leftPiece_eq_zero_of_run hp hpc fun b hb hpb hbc => ?_
  rcases hpb.lt_or_eq with hpb | rfl
  · by_contra hb0
    exact absurd (hc b hb hpb hb0) (not_le.2 hbc)
  · exact hp0

/-- A zero interval counts at most the breaks of its block. -/
theorem intervalMult_le_one {p : ℝ} (hp : p ∈ f.breaks) :
    f.intervalMult 1 (fun _ => 1) p ≤ (f.zeroBlock p).card := by
  classical
  unfold intervalMult zeroBlock
  simp only [sum_const, smul_eq_mul, mul_one]
  split_ifs with h hpar
  · set q := (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h
    obtain ⟨hqB, hpq, -⟩ := mem_filter.1 (min'_mem _ h)
    have := card_add_two_le (s := f.breaks.filter fun c => p < c ∧ c < q)
      (t := f.breaks.filter fun c => p ≤ c ∧ c ≤ q)
      (fun c hc => by
        simp only [mem_filter] at hc ⊢; exact ⟨hc.1, hc.2.1.le, hc.2.2.le⟩)
      (mem_filter.2 ⟨hp, le_rfl, hpq.le⟩) (mem_filter.2 ⟨hqB, hpq.le, le_rfl⟩) hpq.ne
      (fun hc => lt_irrefl p (mem_filter.1 hc).2.1) (fun hc => lt_irrefl q (mem_filter.1 hc).2.2)
    omega
  · set q := (f.breaks.filter fun c => p < c ∧ f.piece c ≠ 0).min' h
    obtain ⟨hqB, hpq, -⟩ := mem_filter.1 (min'_mem _ h)
    have := card_add_one_le (s := f.breaks.filter fun c => p < c ∧ c < q)
      (t := f.breaks.filter fun c => p ≤ c ∧ c ≤ q)
      (fun c hc => by
        simp only [mem_filter] at hc ⊢; exact ⟨hc.1, hc.2.1.le, hc.2.2.le⟩)
      (mem_filter.2 ⟨hp, le_rfl, hpq.le⟩) (fun hc => lt_irrefl p (mem_filter.1 hc).2.1)
    omega
  · have := card_add_one_le (s := f.breaks.filter fun c => p < c)
      (t := f.breaks.filter fun c => p ≤ c)
      (fun c hc => by
        simp only [mem_filter] at hc ⊢; exact ⟨hc.1, hc.2.le⟩)
      (mem_filter.2 ⟨hp, le_rfl⟩) (fun hc => lt_irrefl p (mem_filter.1 hc).2)
    omega

variable (f) in
open Classical in
/-- The breaks the zero interval at the left end is charged to: those up to the first break with a
nonzero piece. -/
noncomputable def leftBlock : Finset ℝ :=
  if f.piece f.lowPoint = 0 then f.breaks.filter fun c => ∀ d ∈ f.breaks, f.piece d ≠ 0 → c ≤ d
  else ∅

theorem mem_leftBlock {c : ℝ} : c ∈ f.leftBlock ↔
    f.piece f.lowPoint = 0 ∧ c ∈ f.breaks ∧ ∀ d ∈ f.breaks, f.piece d ≠ 0 → c ≤ d := by
  classical
  unfold leftBlock
  split_ifs with h <;> simp [h]

/-- Inside the left block the piece just left is zero. -/
theorem leftPiece_eq_zero_of_mem_leftBlock {c : ℝ} (hc : c ∈ f.leftBlock) : f.leftPiece c = 0 := by
  obtain ⟨hlow, -, hc⟩ := mem_leftBlock.1 hc
  refine leftPiece_eq_zero_of_low hlow fun b hb hbc => ?_
  by_contra hb0
  exact absurd (hc b hb hb0) (not_le.2 hbc)

/-- The zero interval at the left end counts at most the breaks of its block. -/
theorem leftEndMult_le_one : f.leftEndMult 1 (fun _ => 1) ≤ f.leftBlock.card := by
  classical
  unfold leftEndMult leftBlock
  simp only [sum_const, smul_eq_mul, mul_one]
  split_ifs with hlow h
  · set q := (f.breaks.filter fun c => f.piece c ≠ 0).min' h
    obtain ⟨hqB, -⟩ := mem_filter.1 (min'_mem _ h)
    have hmin : ∀ d ∈ f.breaks, f.piece d ≠ 0 → q ≤ d := fun d hd hd0 =>
      min'_le _ d (mem_filter.2 ⟨hd, hd0⟩)
    have := card_add_one_le (s := f.breaks.filter fun c => c < q)
      (t := f.breaks.filter fun c => ∀ d ∈ f.breaks, f.piece d ≠ 0 → c ≤ d) (fun c hc => by
        simp only [mem_filter] at hc ⊢
        exact ⟨hc.1, fun d hd hd0 => hc.2.le.trans (hmin d hd hd0)⟩)
      (mem_filter.2 ⟨hqB, hmin⟩) (fun hc => lt_irrefl q (mem_filter.1 hc).2)
    omega
  · exact Nat.zero_le _
  · exact Nat.zero_le _

/-! ### S81 -/

/-- **S81, Theorem 4.53 at order 1.** A piecewise constant with `K` simple breaks has at most `K`
zeros in Schumaker's count. -/
theorem theorem453_one : Theorem453 1 fun _ => 1 := by
  intro g hg _
  classical
  unfold zeroCount
  refine (add_le_add (add_le_add (isolatedPart_le_one hg)
    (sum_le_sum fun p hp => intervalMult_le_one (mem_filter.1 hp).1)) leftEndMult_le_one).trans ?_
  set S := g.breaks.filter fun p => g.leftPiece p ≠ 0 ∧ g.piece p = 0
  set I := g.breaks.filter fun t => g.leftPiece t ≠ 0 ∧ g.piece t ≠ 0
  have hS : ∀ p ∈ S, p ∈ g.breaks ∧ g.leftPiece p ≠ 0 ∧ g.piece p = 0 := fun p hp => by
    simpa [S] using hp
  -- a break of a block that is a start is the block's own start
  have hblock : ∀ p ∈ S, ∀ c ∈ g.zeroBlock p, g.leftPiece c ≠ 0 → c = p := by
    intro p hp c hc hc0
    obtain ⟨hpB, -, hp0⟩ := hS p hp
    by_contra hne
    have hpc : p < c := lt_of_le_of_ne (mem_zeroBlock.1 hc).2.1 (Ne.symm hne)
    exact hc0 (leftPiece_eq_zero_of_mem_zeroBlock hpB hp0 hc hpc)
  have hdisj : (S : Set ℝ).PairwiseDisjoint g.zeroBlock := by
    intro p hp p' hp' hne
    refine disjoint_left.2 fun c hc hc' => ?_
    have key : ∀ a ∈ S, ∀ a' ∈ S, a < a' → c ∈ g.zeroBlock a → c ∈ g.zeroBlock a' → False := by
      intro a ha a' ha' haa hca hca'
      obtain ⟨-, h1, h2⟩ := mem_zeroBlock.1 hca
      obtain ⟨hc'B, h1', -⟩ := mem_zeroBlock.1 hca'
      have ha'B : a' ∈ g.zeroBlock a := mem_zeroBlock.2 ⟨(hS a' ha').1, haa.le,
        fun d hd h3 h4 => h1'.trans (h2 d hd h3 h4)⟩
      exact absurd (hblock a ha a' ha'B (hS a' ha').2.1) (ne_of_lt haa).symm
    rcases lt_or_gt_of_ne hne with h | h
    · exact key p hp p' hp' h hc hc'
    · exact key p' hp' p hp h hc' hc
  have hd1 : Disjoint I (S.biUnion g.zeroBlock) := by
    refine disjoint_left.2 fun c hcI hcU => ?_
    obtain ⟨p, hp, hc⟩ := mem_biUnion.1 hcU
    have hcI' := (mem_filter.1 hcI).2
    have := hblock p hp c hc hcI'.1
    subst this
    exact hcI'.2 (hS c hp).2.2
  have hd2 : Disjoint (I ∪ S.biUnion g.zeroBlock) g.leftBlock := by
    refine disjoint_left.2 fun c hc hcL => ?_
    rcases mem_union.1 hc with hcI | hcU
    · exact (mem_filter.1 hcI).2.1 (leftPiece_eq_zero_of_mem_leftBlock hcL)
    · obtain ⟨p, hp, hcp⟩ := mem_biUnion.1 hcU
      obtain ⟨hlow, -, hcL'⟩ := mem_leftBlock.1 hcL
      have hpL : p ∈ g.leftBlock := mem_leftBlock.2 ⟨hlow, (hS p hp).1,
        fun d hd hd0 => (mem_zeroBlock.1 hcp).2.1.trans (hcL' d hd hd0)⟩
      exact (hS p hp).2.1 (leftPiece_eq_zero_of_mem_leftBlock hpL)
  rw [← card_biUnion hdisj, ← card_union_of_disjoint hd1, ← card_union_of_disjoint hd2]
  have hsub : I ∪ S.biUnion g.zeroBlock ∪ g.leftBlock ⊆ g.breaks := by
    intro c hc
    rcases mem_union.1 hc with hc | hc
    · rcases mem_union.1 hc with hc | hc
      · exact (mem_filter.1 hc).1
      · obtain ⟨p, -, hcp⟩ := mem_biUnion.1 hc
        exact (mem_zeroBlock.1 hcp).1
    · exact (mem_leftBlock.1 hc).2.1
  refine (card_le_card hsub).trans ?_
  simp

/-! ### S83 from Rolle's theorem for continuous splines -/

/-- **Theorem 4.50, Rolle for continuous splines**, at order `m` with simple knots: a nonzero
member's derivative, in its own space of order `m − 1` with simple knots (Theorem 4.49), has at
most one zero fewer. For `m ≥ 2` simple knots make the member continuous. Proved for every `m ≥ 2`
in `Spline/Rolle.lean` (`rolle450`, S82). -/
def Rolle450 (m : ℕ) : Prop :=
  ∀ g : PiecewisePoly, g.InSpace m (fun _ => 1) → (∃ x, g.eval x ≠ 0) →
    g.zeroCount m (fun _ => 1) ≤ g.derivCurve.zeroCount (m - 1) (fun _ => 1) + 1

/-- A curve constant on the line has that constant as every piece. -/
theorem piece_eq_C_of_eval_const {c : ℝ} (hc : ∀ x, f.eval x = c) (x : ℝ) : f.piece x = C c := by
  obtain ⟨y, hxy, hgap⟩ := f.exists_gap_right x
  refine eq_of_infinite_eval_eq _ _ ((Set.Ico_infinite hxy).mono fun z hz => ?_)
  have hpz : f.piece z = f.piece x := f.piece_eq x z hz.1 fun b hb =>
    (hgap b hb).imp id fun h => hz.2.trans_le h
  have := hc z
  simp only [eval, hpz] at this
  simpa using this

/-- **A nonzero constant has no zeros** in Schumaker's count. -/
theorem zeroCount_eq_zero_of_const {c : ℝ} (hc : ∀ x, f.eval x = c) (hc0 : c ≠ 0) (m : ℕ)
    (μ : ℝ → ℕ) : f.zeroCount m μ = 0 := by
  classical
  have hp := piece_eq_C_of_eval_const hc
  have hl : ∀ t, f.leftPiece t = C c := fun t => hp _
  have hC : C c ≠ 0 := fun e => hc0 (C_eq_zero.1 e)
  unfold zeroCount isolatedPart leftEndMult
  rw [sum_eq_zero fun t _ => by rw [hl, hp, isolatedMult_C_self hc0]; simp,
    filter_false_of_mem fun p _ => by rw [hp]; exact fun h => hC h.2, sum_empty,
    if_neg (by rw [hp]; exact hC)]
  rfl

/-- A continuous curve whose derivative curve vanishes is constant. -/
theorem eval_eq_of_derivCurve_zero (h0 : f.AgreeOrder 0) (hd : ∀ x, f.derivCurve.eval x = 0)
    (x y : ℝ) : f.eval x = f.eval y := by
  have key : ∀ a b, a ≤ b → f.eval b = f.eval a := fun a b hab =>
    constant_of_has_deriv_right_zero (f.continuous_eval h0).continuousOn
      (fun z _ => hd z ▸ f.hasDerivWithinAt_Ici z) b ⟨hab, le_rfl⟩
  rcases le_total x y with h | h
  · exact (key x y h).symm
  · exact key y x h

/-- The derivative of a member of the simple-knot space of order `m + 1` lies in the simple-knot
space of order `m`. -/
theorem InSpace.derivCurve_simple {g : PiecewisePoly} {m : ℕ} (hg : g.InSpace (m + 1) fun _ => 1)
    (hm : 1 ≤ m) : g.derivCurve.InSpace m fun _ => 1 := by
  have := hg.derivCurve (by omega)
  simp only [Nat.add_sub_cancel] at this
  have he : (fun b : ℝ => min m ((fun _ : ℝ => 1) b)) = fun _ => 1 := funext fun _ => by
    simp only; omega
  rwa [he] at this

/-- **S83, Theorem 4.53 for simple knots at every order**, by induction on the order from S81
(`theorem453_one`), through Rolle's theorem for continuous splines (`Rolle450`). A member with
too many zeros has a derivative with too many zeros; that derivative vanishes by the bound one
order down, so the member is constant, and a nonzero constant has no zeros. -/
theorem theorem453_simple (hR : ∀ m, 2 ≤ m → Rolle450 m) :
    ∀ m, 1 ≤ m → Theorem453 m fun _ => 1 := by
  intro m hm
  induction m, hm using Nat.le_induction with
  | base => exact theorem453_one
  | succ m hm ih =>
    intro g hg hne
    by_contra hlt
    push Not at hlt
    have hroll := hR (m + 1) (by omega) g hg hne
    simp only [Nat.add_sub_cancel] at hroll
    have hg' := InSpace.derivCurve_simple hg hm
    by_cases hz : ∃ x, g.derivCurve.eval x ≠ 0
    · have := ih g.derivCurve hg' hz
      have hb : g.derivCurve.breaks = g.breaks := rfl
      rw [hb] at this
      simp only [sum_const, smul_eq_mul, mul_one] at this hlt
      omega
    · push Not at hz
      have h0 : g.AgreeOrder 0 :=
        ((g.inSpace_simple_iff (by omega)).1 hg).2.mono (Nat.zero_le _)
      obtain ⟨x, hx⟩ := hne
      have hconst : ∀ y, g.eval y = g.eval x := fun y => eval_eq_of_derivCurve_zero h0 hz y x
      rw [zeroCount_eq_zero_of_const hconst hx] at hlt
      omega

/-- **S83 at order 3, the derivative of a cubic.** With Rolle's theorem, a cubic with `k` simple
knots has at most `k + 2` critical points inside its spans: `cubic_critical_ncard_le` with its
premise discharged. -/
theorem theorem453_cubic (hR : ∀ m, 2 ≤ m → Rolle450 m) : Theorem453 3 fun _ => 1 :=
  theorem453_simple hR 3 (by norm_num)

/-! ### Witnesses -/

/-- **`Rolle450`'s instance at the line** `x`, order 2, no knots: one zero, and its derivative,
the constant `1`, has none, so the inequality holds with equality. -/
theorem rolle450_ofPoly_X :
    (ofPoly X).zeroCount 2 (fun _ => 1) ≤ (ofPoly X).derivCurve.zeroCount 1 (fun _ => 1) + 1 := by
  have hd : ∀ x, (ofPoly X).derivCurve.eval x = 1 := fun x => by
    simp [eval, derivCurve, ofPoly]
  rw [zeroCount_ofPoly_X, zeroCount_eq_zero_of_const hd one_ne_zero]

/-- S81 is sharp: the piecewise constant `1, 0, 1` with two knots has two zeros
(`gapCurve_zeroCount`), and the bound gives two. -/
theorem theorem453_one_gapCurve :
    gapCurve.zeroCount 1 (fun _ => 1) ≤ 1 + (∑ b ∈ gapCurve.breaks, (fun _ => 1) b) - 1 :=
  theorem453_one gapCurve gapCurve_inSpace ⟨-1, by norm_num [gapCurve, eval]⟩

end PiecewisePoly

end Spline
