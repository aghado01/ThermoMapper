import Enthymemata.TimeFrequency.ConversationAlarm
import Mathlib.MeasureTheory.Function.Floor

/-!
# The conversation alarm from the scored observations (conformal-audio slice 5, the join)

One sample space carries the conversations `x`, the tie uniforms `θ` and the jitters `u`
(`scoreSpace`): the conversations follow an exchangeable law (`Exchangeable`: every finite prefix
law is invariant under permutations), the tie uniforms and the jitters are i.i.d. uniform on
`[0, 1]`, and the three are independent.

* `seqRank`: the randomized rank of conversation `i` among the first `i + 1`, read from their
  scores, newest first, and the tie uniform `θ i`: the count strictly below it plus a draw among
  those tied with it, itself included (`tieDraw`). `unif_rank_step`: the draw realises
  `Conformal.tieRankProb`.
* `tie_prefix`: given the conversations, the first `n` ranks equal `r` with probability
  `Conformal.seqRankProb`. `seqRank_prefix_law`: every prefix of the ranks has the product of the
  uniform rank laws, through `seqRank_law_invariant`.
* `alarm_from_scores`: `P(∃ n, Kₙ ≥ 1/δ) ≤ δ` for this process. `iid_exchangeable` and `alarm_iid`:
  i.i.d. conversations scored by a measurable frozen fit meet every premise.
-/

open MeasureTheory ProbabilityTheory Finset
open scoped ENNReal

namespace TimeFrequency.ConformalAudio

open TimeFrequency.Crossing (unif unif_real_Iic)

noncomputable section

/-! ### The tie draw -/

/-- The tie draw `min T (⌊tT⌋ + 1)`: uniform on `1, …, T` for `t` uniform on `[0, 1]`. -/
def tieDraw (T : ℕ) (t : ℝ) : ℕ := min T (⌊t * T⌋₊ + 1)

theorem measurable_tieDraw (T : ℕ) : Measurable (tieDraw T) :=
  (measurable_from_nat (f := fun m : ℕ => min T (m + 1))).comp
    ((Nat.measurable_floor (R := ℝ)).comp (measurable_id.mul_const _))

theorem one_le_tieDraw {T : ℕ} (hT : 1 ≤ T) (t : ℝ) : 1 ≤ tieDraw T t :=
  le_min hT (Nat.le_add_left 1 _)

theorem tieDraw_le (T : ℕ) (t : ℝ) : tieDraw T t ≤ T := min_le_left _ _

theorem unif_tieDraw_le {T k : ℕ} (hT : 1 ≤ T) (hk : k ≤ T) :
    unif.real {t | tieDraw T t ≤ k} = k / T := by
  have hTpos : (0 : ℝ) < T := by exact_mod_cast hT
  rcases Nat.eq_zero_or_pos k with rfl | hk0
  · have e : {t : ℝ | tieDraw T t ≤ 0} = ∅ := by
      ext t
      simp only [Set.mem_setOf_eq, Set.mem_empty_iff_false, iff_false, not_le]
      exact one_le_tieDraw hT t
    rw [e, measureReal_empty]
    simp
  rcases hk.lt_or_eq with hlt | heq
  · have e : {t : ℝ | tieDraw T t ≤ k} = Set.Iio ((k : ℝ) / T) := by
      ext t
      simp only [Set.mem_setOf_eq, Set.mem_Iio, tieDraw, min_le_iff, lt_div_iff₀ hTpos]
      constructor
      · rintro (h | h)
        · omega
        · exact (Nat.floor_lt' hk0.ne').1 (by omega)
      · intro h
        right
        have := (Nat.floor_lt' hk0.ne').2 h
        omega
    rw [e, measureReal_congr Iio_ae_eq_Iic, unif_real_Iic]
    unfold Conformal.unitClamp
    rw [min_eq_right ((div_le_one hTpos).2 (by exact_mod_cast hlt.le)),
      max_eq_right (by positivity)]
  · rw [heq]
    have e : {t : ℝ | tieDraw T t ≤ T} = Set.univ := by
      ext t
      simp [tieDraw_le]
    rw [e, probReal_univ, div_self hTpos.ne']

/-- **The tie draw is uniform on `1, …, T`.** -/
theorem unif_tieDraw_eq {T : ℕ} (hT : 1 ≤ T) (k : ℕ) :
    unif.real {t | tieDraw T t = k} = if 1 ≤ k ∧ k ≤ T then 1 / (T : ℝ) else 0 := by
  split_ifs with h
  · obtain ⟨h1, h2⟩ := h
    have e : {t : ℝ | tieDraw T t = k} =
        {t | tieDraw T t ≤ k} \ {t | tieDraw T t ≤ k - 1} := by
      ext t
      simp only [Set.mem_setOf_eq, Set.mem_sdiff, not_le]
      omega
    have hsub : {t : ℝ | tieDraw T t ≤ k - 1} ⊆ {t | tieDraw T t ≤ k} := fun t ht => by
      simp only [Set.mem_setOf_eq] at ht ⊢
      omega
    rw [e, measureReal_sdiff hsub ((measurable_tieDraw T) measurableSet_Iic),
      unif_tieDraw_le hT h2, unif_tieDraw_le hT (by omega), Nat.cast_sub h1, Nat.cast_one]
    ring
  · have e : {t : ℝ | tieDraw T t = k} = ∅ := by
      ext t
      simp only [Set.mem_setOf_eq, Set.mem_empty_iff_false, iff_false]
      intro hk
      exact h ⟨hk ▸ one_le_tieDraw hT t, hk ▸ tieDraw_le T t⟩
    simp [e]

/-- **The draw realises the tie probability.** The count strictly below plus the tie draw among
the tied units, itself included, takes the value `r` with probability `Conformal.tieRankProb`. -/
theorem unif_rank_step {m : ℕ} (s : Fin m → ℝ) (u : Fin m) (r : ℕ) :
    unif.real {t | Conformal.rankLt univ s u +
      tieDraw (Conformal.rankLe univ s u - Conformal.rankLt univ s u) t = r} =
      Conformal.tieRankProb univ s u r := by
  have hab : Conformal.rankLt univ s u < Conformal.rankLe univ s u := by
    have h := Conformal.rankLe_eq_rankLt_add univ s u
    have : 0 < #(univ.filter fun j => s j = s u) := card_pos.2 ⟨u, by simp⟩
    omega
  unfold Conformal.tieRankProb
  set a := Conformal.rankLt univ s u with ha
  set b := Conformal.rankLe univ s u with hb
  have hT : 1 ≤ b - a := by omega
  rcases lt_or_ge r a with hr | hr
  · have e : {t : ℝ | a + tieDraw (b - a) t = r} = ∅ := by
      ext t
      simp only [Set.mem_setOf_eq, Set.mem_empty_iff_false, iff_false]
      omega
    rw [e, measureReal_empty, if_neg (show ¬(a < r ∧ r ≤ b) by omega)]
  · have e : {t : ℝ | a + tieDraw (b - a) t = r} = {t | tieDraw (b - a) t = r - a} := by
      ext t
      simp only [Set.mem_setOf_eq]
      omega
    rw [e, unif_tieDraw_eq hT]
    by_cases hc : a < r ∧ r ≤ b
    · rw [if_pos hc, if_pos (show 1 ≤ r - a ∧ r - a ≤ b - a by omega)]
    · rw [if_neg hc, if_neg (show ¬(1 ≤ r - a ∧ r - a ≤ b - a) by omega)]

/-! ### Measurability of the ranks -/

theorem measurableSet_rank_step (a T r : ℕ) : MeasurableSet {t : ℝ | a + tieDraw T t = r} :=
  ((measurable_from_nat (f := fun m => a + m)).comp (measurable_tieDraw T))
    (measurableSet_singleton r)

theorem measurable_ranks {E : Type*} [MeasurableSpace E] {m : ℕ} {s : E → Fin m → ℝ}
    (hs : Measurable s) (u : Fin m) :
    Measurable fun e => (Conformal.rankLt univ (s e) u, Conformal.rankLe univ (s e) u) := by
  have hc : ∀ j, Measurable fun e => s e j := fun j => (measurable_pi_apply j).comp hs
  have hb : Measurable fun e => ((fun j => decide (s e j < s e u)),
      (fun j => decide (s e j ≤ s e u))) := by
    refine Measurable.prodMk (measurable_pi_lambda _ fun j => ?_)
      (measurable_pi_lambda _ fun j => ?_)
    · refine measurable_to_bool ?_
      have e : (fun e => decide (s e j < s e u)) ⁻¹' {true} = {e | s e j < s e u} := by
        ext e
        simp
      rw [e]
      exact measurableSet_lt (hc j) (hc u)
    · refine measurable_to_bool ?_
      have e : (fun e => decide (s e j ≤ s e u)) ⁻¹' {true} = {e | s e j ≤ s e u} := by
        ext e
        simp
      rw [e]
      exact measurableSet_le (hc j) (hc u)
  have e : (fun e => (Conformal.rankLt univ (s e) u, Conformal.rankLe univ (s e) u)) =
      (fun p : (Fin m → Bool) × (Fin m → Bool) =>
        (#(univ.filter fun j => p.1 j = true), #(univ.filter fun j => p.2 j = true))) ∘
      fun e => ((fun j => decide (s e j < s e u)), (fun j => decide (s e j ≤ s e u))) := by
    funext e
    simp [Conformal.rankLt, Conformal.rankLe]
  rw [e]
  exact (measurable_of_finite _).comp hb

variable {Z : Type*} [MeasurableSpace Z]

theorem measurable_seqRankProb (S : (n : ℕ) → (Fin n → Z) → Fin n → ℝ)
    (hSm : ∀ n, Measurable (S n)) :
    ∀ (n : ℕ) (r : List ℕ), Measurable fun z : Fin n → Z => Conformal.seqRankProb S n z r
  | 0, r => by
    simp only [Conformal.seqRankProb]
    exact measurable_const
  | _ + 1, [] => by
    simp only [Conformal.seqRankProb]
    exact measurable_const
  | n + 1, r₀ :: r' => by
    simp only [Conformal.seqRankProb]
    have h1 : Measurable fun z : Fin (n + 1) → Z => Conformal.tieRankProb univ (S (n + 1) z) 0 r₀ :=
      (measurable_of_countable (fun p : ℕ × ℕ =>
        if p.1 < r₀ ∧ r₀ ≤ p.2 then 1 / ((p.2 - p.1 : ℕ) : ℝ) else 0)).comp
        (measurable_ranks (hSm (n + 1)) 0)
    have hsucc : Measurable fun z : Fin (n + 1) → Z => fun i : Fin n => z i.succ :=
      measurable_pi_lambda _ fun i => measurable_pi_apply _
    exact h1.mul ((measurable_seqRankProb S hSm n r').comp hsucc)

omit [MeasurableSpace Z] in
theorem seqRankProb_le_one {α : Type*} [LinearOrder α] (S : (n : ℕ) → (Fin n → Z) → Fin n → α)
    (hS : ∀ n, Conformal.Equivariant (univ : Finset (Fin n)) (S n)) {n : ℕ} (z : Fin n → Z)
    {r : List ℕ} (hr : Conformal.ValidRanks n r) : Conformal.seqRankProb S n z r ≤ 1 := by
  have h := Finset.single_le_sum (f := fun σ : Equiv.Perm (Fin n) =>
    Conformal.seqRankProb S n (z ∘ σ) r) (fun σ _ => seqRankProb_nonneg S n _ r)
    (Finset.mem_univ 1)
  rw [Conformal.seqRank_uniform S hS n z r hr] at h
  simpa using h

/-! ### The ranks on one sample space -/

/-- The first `n` conversations, newest first: `x (n − 1), …, x 0`. -/
def newest (x : ℕ → Z) (n : ℕ) : Fin n → Z := fun j => x (n - 1 - j)

theorem measurable_newest (n : ℕ) : Measurable fun x : ℕ → Z => newest x n :=
  measurable_pi_lambda _ fun _ => measurable_pi_apply _

omit [MeasurableSpace Z] in
theorem newest_succ (x : ℕ → Z) (n : ℕ) :
    (fun j : Fin n => newest x (n + 1) j.succ) = newest x n := by
  funext j
  simp only [newest, Fin.val_succ]
  congr 1
  omega

/-- The ranks `r (n − 1), …, r 0`, newest first, as `Conformal.seqRankProb` reads them. -/
def revList (r : ℕ → ℕ) : ℕ → List ℕ
  | 0 => []
  | n + 1 => r n :: revList r n

theorem validRanks_revList (r : ℕ → ℕ) :
    ∀ n, Conformal.ValidRanks n (revList r n) ↔ ∀ i < n, 1 ≤ r i ∧ r i ≤ i + 1
  | 0 => by simp [revList, Conformal.ValidRanks]
  | n + 1 => by
    simp only [revList, Conformal.ValidRanks, validRanks_revList r n]
    constructor
    · rintro ⟨h1, h2, h⟩ i hi
      rcases Nat.lt_succ_iff_lt_or_eq.1 hi with hi | rfl
      · exact h i hi
      · exact ⟨h1, h2⟩
    · intro h
      exact ⟨(h n (by omega)).1, (h n (by omega)).2, fun i hi => h i (by omega)⟩

omit [MeasurableSpace Z] in
/-- Reading the newest-first prefix, `Conformal.seqRankProb` is the product of the step
probabilities. -/
theorem seqRankProb_newest (S : (n : ℕ) → (Fin n → Z) → Fin n → ℝ) (x : ℕ → Z) (r : ℕ → ℕ) :
    ∀ n, Conformal.seqRankProb S n (newest x n) (revList r n) =
      ∏ i ∈ range n, Conformal.tieRankProb univ (S (i + 1) (newest x (i + 1))) 0 (r i)
  | 0 => by simp [Conformal.seqRankProb, revList]
  | n + 1 => by
    simp only [revList, Conformal.seqRankProb]
    rw [newest_succ, seqRankProb_newest S x r n, prod_range_succ, mul_comm]

variable (S : (n : ℕ) → (Fin n → Z) → Fin n → ℝ)

/-- **The randomized rank** of conversation `i` among the first `i + 1`: the conversations scoring
strictly below it plus the tie draw `θ i` among those tied with it, itself included. -/
def seqRank (x : ℕ → Z) (θ : ℕ → ℝ) (i : ℕ) : ℕ :=
  Conformal.rankLt univ (S (i + 1) (newest x (i + 1))) 0 +
    tieDraw (Conformal.rankLe univ (S (i + 1) (newest x (i + 1))) 0 -
      Conformal.rankLt univ (S (i + 1) (newest x (i + 1))) 0) (θ i)

theorem measurable_seqRank (hSm : ∀ n, Measurable (S n)) (i : ℕ) :
    Measurable fun p : (ℕ → Z) × (ℕ → ℝ) => seqRank S p.1 p.2 i := by
  have hr := measurable_ranks ((hSm (i + 1)).comp (measurable_newest (i + 1))) 0
  have hH : Measurable fun q : (ℕ × ℕ) × ℝ => q.1.1 + tieDraw (q.1.2 - q.1.1) q.2 :=
    measurable_from_prod_countable_right fun ab =>
      (measurable_from_nat (f := fun m => ab.1 + m)).comp (measurable_tieDraw (ab.2 - ab.1))
  exact hH.comp ((hr.comp measurable_fst).prodMk ((measurable_pi_apply i).comp measurable_snd))

omit [MeasurableSpace Z] in
/-- **Given the conversations**, the first `n` ranks take the values `r` with probability
`Conformal.seqRankProb`: the tie draws are independent across steps, and each realises the tie
probability. -/
theorem tie_prefix (x : ℕ → Z) (r : ℕ → ℕ) (n : ℕ) :
    (Measure.infinitePi fun _ : ℕ => unif) {θ | ∀ i : Fin n, seqRank S x θ i = r i} =
      ENNReal.ofReal (Conformal.seqRankProb S n (newest x n) (revList r n)) := by
  have e : {θ : ℕ → ℝ | ∀ i : Fin n, seqRank S x θ i = r i} =
      Set.pi ↑(range n) fun i => {t | Conformal.rankLt univ (S (i + 1) (newest x (i + 1))) 0 +
        tieDraw (Conformal.rankLe univ (S (i + 1) (newest x (i + 1))) 0 -
          Conformal.rankLt univ (S (i + 1) (newest x (i + 1))) 0) t = r i} := by
    ext θ
    simp only [Set.mem_setOf_eq, Set.mem_pi, coe_range, Set.mem_Iio]
    constructor
    · intro h i hi
      exact h ⟨i, hi⟩
    · intro h i
      exact h i i.2
  rw [e, Measure.infinitePi_pi (fun _ : ℕ => unif) fun i _ => measurableSet_rank_step _ _ _]
  have hstep : ∀ i ∈ range n, unif {t | Conformal.rankLt univ (S (i + 1) (newest x (i + 1))) 0 +
      tieDraw (Conformal.rankLe univ (S (i + 1) (newest x (i + 1))) 0 -
        Conformal.rankLt univ (S (i + 1) (newest x (i + 1))) 0) t = r i} =
      ENNReal.ofReal (Conformal.tieRankProb univ (S (i + 1) (newest x (i + 1))) 0 (r i)) :=
    fun i _ => by rw [← ofReal_measureReal (measure_ne_top _ _), unif_rank_step]
  rw [prod_congr rfl hstep, ← ENNReal.ofReal_prod_of_nonneg fun i _ => tieRankProb_nonneg _ _ _ _,
    seqRankProb_newest]

/-- Every finite prefix law of the conversations is invariant under permutations. -/
def Exchangeable (μX : Measure (ℕ → Z)) : Prop :=
  ∀ (n : ℕ) (σ : Equiv.Perm (Fin n)),
    (μX.map fun x (i : Fin n) => x i).map (fun z => z ∘ σ) = μX.map fun x (i : Fin n) => x i

omit [MeasurableSpace Z] in
theorem newest_eq_rev (n : ℕ) :
    (fun x : ℕ → Z => newest x n) =
      (fun z : Fin n → Z => z ∘ Fin.revPerm) ∘ fun x (i : Fin n) => x i := by
  funext x j
  simp only [newest, Function.comp_apply, Fin.revPerm_apply, Fin.val_rev]
  congr 1
  omega

/-- Under exchangeability the newest-first prefix has the prefix law. -/
theorem law_newest {μX : Measure (ℕ → Z)} (hX : Exchangeable μX) (n : ℕ) :
    μX.map (fun x => newest x n) = μX.map fun x (i : Fin n) => x i := by
  rw [newest_eq_rev, ← Measure.map_map (g := fun z : Fin n → Z => z ∘ Fin.revPerm)
    (f := fun (x : ℕ → Z) (i : Fin n) => x i)
    (measurable_pi_lambda _ fun i => measurable_pi_apply (Fin.revPerm i))
    (measurable_pi_lambda _ fun _ => measurable_pi_apply _), hX n Fin.revPerm]

theorem rankLaw_singleton_zero {i k : ℕ} (hk : ¬(1 ≤ k ∧ k ≤ i + 1)) : rankLaw i {k} = 0 := by
  simp only [rankLaw, Measure.smul_apply, Measure.coe_finsetSum, Finset.sum_apply, smul_eq_mul]
  rw [Finset.sum_eq_zero fun j hj => ?_, mul_zero]
  have hj' := mem_range.1 hj
  rw [Measure.dirac_apply' _ (measurableSet_singleton k)]
  simp only [Set.indicator, Set.mem_singleton_iff, Pi.one_apply]
  rw [if_neg (by omega)]

/-- The sample space: conversations with law `μX`, then the tie uniforms, then the jitters, the
three independent. -/
def scoreSpace (μX : Measure (ℕ → Z)) : Measure (((ℕ → Z) × (ℕ → ℝ)) × (ℕ → ℝ)) :=
  (μX.prod (Measure.infinitePi fun _ => unif)).prod (Measure.infinitePi fun _ => unif)

instance (μX : Measure (ℕ → Z)) [IsProbabilityMeasure μX] :
    IsProbabilityMeasure (scoreSpace μX) := by
  unfold scoreSpace
  infer_instance

/-- **Slice 5, the joined rank law.** On the one sample space, with an exchangeable law of the
conversations and a scorer equivariant and measurable at every prefix, every prefix of the
randomized ranks has the product of the uniform rank laws. -/
theorem seqRank_prefix_law (hS : ∀ n, Conformal.Equivariant (univ : Finset (Fin n)) (S n))
    (hSm : ∀ n, Measurable (S n)) (μX : Measure (ℕ → Z)) [IsProbabilityMeasure μX]
    (hX : Exchangeable μX) (n : ℕ) :
    (scoreSpace μX).map (fun ω (i : Fin n) => seqRank S ω.1.1 ω.1.2 i) =
      Measure.pi fun i : Fin n => rankLaw i := by
  have hg : Measurable fun p : (ℕ → Z) × (ℕ → ℝ) => fun i : Fin n => seqRank S p.1 p.2 i :=
    measurable_pi_lambda _ fun i => measurable_seqRank S hSm i
  have e : (fun ω : ((ℕ → Z) × (ℕ → ℝ)) × (ℕ → ℝ) => fun i : Fin n => seqRank S ω.1.1 ω.1.2 i) =
      (fun p : (ℕ → Z) × (ℕ → ℝ) => fun i : Fin n => seqRank S p.1 p.2 i) ∘ Prod.fst := rfl
  rw [scoreSpace, e, ← Measure.map_map hg measurable_fst, Measure.map_fst_prod, measure_univ,
    one_smul]
  refine Measure.ext_iff_singleton.2 fun r => ?_
  set r' : ℕ → ℕ := fun i => if h : i < n then r ⟨i, h⟩ else 0 with hr'
  have hslice : ∀ x, Prod.mk x ⁻¹' ((fun p : (ℕ → Z) × (ℕ → ℝ) =>
      fun i : Fin n => seqRank S p.1 p.2 i) ⁻¹' {r}) =
        {θ | ∀ i : Fin n, seqRank S x θ i = r' i} := by
    intro x
    ext θ
    simp only [Set.mem_preimage, Set.mem_singleton_iff, Set.mem_setOf_eq, funext_iff, hr',
      Fin.is_lt, dif_pos, Fin.eta]
  rw [Measure.map_apply hg (measurableSet_singleton r),
    Measure.prod_apply (hg (measurableSet_singleton r))]
  simp only [hslice, tie_prefix]
  haveI : IsProbabilityMeasure (μX.map fun x (i : Fin n) => x i) :=
    Measure.isProbabilityMeasure_map
      (measurable_pi_lambda _ fun _ => measurable_pi_apply _).aemeasurable
  by_cases hv : ∀ i : Fin n, 1 ≤ r i ∧ r i ≤ (i : ℕ) + 1
  · have hV : Conformal.ValidRanks n (revList r' n) := (validRanks_revList r' n).2 fun i hi => by
      have := hv ⟨i, hi⟩
      simpa [hr', hi] using this
    have hF : Measurable fun z : Fin n → Z => Conformal.seqRankProb S n z (revList r' n) :=
      measurable_seqRankProb S hSm n _
    have hint : Integrable (fun z : Fin n → Z => Conformal.seqRankProb S n z (revList r' n))
        (μX.map fun x (i : Fin n) => x i) :=
      Integrable.of_bound hF.aestronglyMeasurable 1 (ae_of_all _ fun z => by
        rw [Real.norm_eq_abs, abs_of_nonneg (seqRankProb_nonneg S n z _)]
        exact seqRankProb_le_one S hS z hV)
    rw [← lintegral_map (f := fun z => ENNReal.ofReal (Conformal.seqRankProb S n z (revList r' n)))
      hF.ennreal_ofReal (measurable_newest n), law_newest hX n,
      ← ofReal_integral_eq_lintegral_ofReal hint (ae_of_all _ fun z => seqRankProb_nonneg S n z _),
      seqRank_law_invariant S hS n (hX n) hV hF, ← pi_rankLaw_real_singleton r hv,
      ofReal_measureReal (measure_ne_top _ _)]
  · have hV : ¬Conformal.ValidRanks n (revList r' n) := fun h => hv fun i => by
      have := (validRanks_revList r' n).1 h i i.2
      simpa [hr'] using this
    have h0 : ∀ z : Fin n → Z, Conformal.seqRankProb S n z (revList r' n) = 0 := fun z =>
      seqRankProb_invalid S n z _ hV
    obtain ⟨i, hi⟩ := not_forall.1 hv
    simp only [h0, ENNReal.ofReal_zero, lintegral_zero]
    rw [← Set.univ_pi_singleton, Measure.pi_pi]
    exact (prod_eq_zero (mem_univ i) (rankLaw_singleton_zero hi)).symm

/-- **Slice 5, end to end.** Conversations from an exchangeable law, scored by a scorer equivariant
and measurable at every prefix, ranked with i.i.d. uniform tie draws and smoothed with i.i.d.
uniform jitters, the three independent: starting from capital one, with measurable nonnegative
bets each chosen from the past p-values and integrating to at most one against the uniform law,
the capital of the single run ever reaches `1/δ` with probability at most `δ`. -/
theorem alarm_from_scores (hS : ∀ n, Conformal.Equivariant (univ : Finset (Fin n)) (S n))
    (hSm : ∀ n, Measurable (S n)) (μX : Measure (ℕ → Z)) [IsProbabilityMeasure μX]
    (hX : Exchangeable μX) {f : (n : ℕ) → (Fin n → ℝ) → ℝ → ℝ≥0∞}
    (hf : ∀ n, Measurable (Function.uncurry (f n))) (h1 : ∀ n hist, ∫⁻ x, f n hist x ∂unif ≤ 1)
    {δ : ℝ} (hδ : 0 < δ) :
    scoreSpace μX {ω | ∃ n, ENNReal.ofReal (1 / δ) ≤ Conformal.capital f n (fun i : Fin n =>
      pval (fun j ω => seqRank S ω.1.1 ω.1.2 j) (fun j ω => ω.2 j) i ω)} ≤
      ENNReal.ofReal δ := by
  have hX' : ∀ m, Measurable fun x : ℕ → ℝ => fun i : Fin m => x i := fun m =>
    measurable_pi_lambda _ fun _ => measurable_pi_apply _
  have hg : ∀ m, Measurable fun p : (ℕ → Z) × (ℕ → ℝ) => fun i : Fin m => seqRank S p.1 p.2 i :=
    fun m => measurable_pi_lambda _ fun i => measurable_seqRank S hSm i
  refine alarm_ville (fun i => (measurable_seqRank S hSm i).comp measurable_fst)
    (fun i => (measurable_pi_apply i).comp measurable_snd)
    (seqRank_prefix_law S hS hSm μX hX) (fun m => ?_) (fun m => ?_) hf h1 hδ
  · have e : (fun ω : ((ℕ → Z) × (ℕ → ℝ)) × (ℕ → ℝ) => fun i : Fin m => ω.2 i) =
        (fun x : ℕ → ℝ => fun i : Fin m => x i) ∘ Prod.snd := rfl
    rw [scoreSpace, e, ← Measure.map_map (hX' m) measurable_snd, Measure.map_snd_prod,
      measure_univ, one_smul, infinitePi_map_prefix]
  · exact indepFun_prod (hg m) (hX' m)

/-- **Witness.** Independent identically distributed conversations are exchangeable. -/
theorem iid_exchangeable (ν : Measure Z) [IsProbabilityMeasure ν] :
    Exchangeable (Measure.infinitePi fun _ : ℕ => ν) := by
  intro n σ
  rw [infinitePi_map_prefix]
  exact TimeFrequency.Crossing.iid_invariant ν σ

/-- **Witness, end to end.** I.i.d. conversations from any law, each scored by a measurable frozen
fit: the anytime bound holds. -/
theorem alarm_iid (ν : Measure Z) [IsProbabilityMeasure ν] {score : Z → ℝ}
    (hscore : Measurable score) {f : (n : ℕ) → (Fin n → ℝ) → ℝ → ℝ≥0∞}
    (hf : ∀ n, Measurable (Function.uncurry (f n))) (h1 : ∀ n hist, ∫⁻ x, f n hist x ∂unif ≤ 1)
    {δ : ℝ} (hδ : 0 < δ) :
    scoreSpace (Measure.infinitePi fun _ : ℕ => ν)
      {ω | ∃ n, ENNReal.ofReal (1 / δ) ≤ Conformal.capital f n (fun i : Fin n =>
        pval (fun j ω => seqRank (fun m => Conformal.splitScore (ι := Fin m)
          (fun (_ : Unit) => score) ()) ω.1.1 ω.1.2 j) (fun j ω => ω.2 j) i ω)} ≤
      ENNReal.ofReal δ :=
  alarm_from_scores _ (fun m => heldBack_equivariant _ () m)
    (fun _ => measurable_pi_lambda _ fun i => hscore.comp (measurable_pi_apply i)) _
    (iid_exchangeable ν) hf h1 hδ

#print axioms unif_tieDraw_eq
#print axioms unif_rank_step
#print axioms tie_prefix
#print axioms seqRank_prefix_law
#print axioms alarm_from_scores
#print axioms iid_exchangeable
#print axioms alarm_iid

end

end TimeFrequency.ConformalAudio
