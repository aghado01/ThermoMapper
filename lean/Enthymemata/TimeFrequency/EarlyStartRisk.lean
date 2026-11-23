import Enthymemata.TimeFrequency.ConversationBand

/-!
# Expected early-start loss on a recorded conversation (conformal-audio slice 4)

* `earlyLoss` (part 1): the fraction of eligible turns whose proposed start precedes the annotated
  completion, `0` on an empty eligible set; `earlyLoss_mem`, `earlyLoss_antitone`,
  `earlyLoss_last`.
* `crc_expected_loss` (part 2): with `crcRule` at `B = 1`, the new conversation's expected loss at
  the selected policy is at most `α`, by slice 1's averaging lift `integral_le_of_orbit` with the
  permutations of the conversations as the maps. `crc_witness`: i.i.d. conversations, two policies.
* `denominator_witness` (part 3): the eligible-turn loss is `1/2` at both policies while the early
  fraction among actual starts rises from `1/2` to `1`; the all-abstain and empty cases.
-/

open MeasureTheory ProbabilityTheory Finset
open scoped ENNReal

namespace TimeFrequency.ConformalAudio

noncomputable section

/-! ### Part 1: the loss -/

/-- One recorded conversation: its eligible turns, each turn's reference completion `e t` and
proposed start `d t λ` under the policies `λ = 0, …, K`. -/
structure Conversation (T : Type*) (K : ℕ) where
  elig : Finset T
  e : T → ℝ
  d : T → Fin (K + 1) → ℝ

variable {T : Type*} {K : ℕ}

open Classical in
/-- The early-start loss: the mean over eligible turns of `1{d_t(λ) < e_t}` (a start at the
completion is on time), `0` for an empty eligible set. -/
def earlyLoss (c : Conversation T K) (l : Fin (K + 1)) : ℝ :=
  if c.elig = ∅ then 0 else (#(c.elig.filter fun t => c.d t l < c.e t) : ℝ) / #c.elig

/-- **Part 1.** `0 ≤ L ≤ 1`. -/
theorem earlyLoss_mem (c : Conversation T K) (l : Fin (K + 1)) :
    0 ≤ earlyLoss c l ∧ earlyLoss c l ≤ 1 := by
  unfold earlyLoss
  split_ifs with h
  · norm_num
  · have hpos : (0 : ℝ) < #c.elig := by exact_mod_cast card_pos.2 (nonempty_iff_ne_empty.2 h)
    refine ⟨by positivity, (div_le_one hpos).2 ?_⟩
    exact_mod_cast card_filter_le _ _

/-- **Part 1.** With starts moving weakly later as `λ` increases, the loss is antitone in `λ`. -/
theorem earlyLoss_antitone (c : Conversation T K) (hd : ∀ t, Monotone (c.d t)) :
    Antitone (earlyLoss c) := by
  intro l l' hll'
  unfold earlyLoss
  split_ifs with h
  · exact le_rfl
  · have hpos : (0 : ℝ) < #c.elig := by exact_mod_cast card_pos.2 (nonempty_iff_ne_empty.2 h)
    refine div_le_div_of_nonneg_right ?_ hpos.le
    exact_mod_cast card_le_card fun t ht => by
      rw [mem_filter] at ht ⊢
      exact ⟨ht.1, lt_of_le_of_lt (hd t hll') ht.2⟩

/-- **Part 1.** The last policy abstains, later than every completion: zero loss. -/
theorem earlyLoss_last (c : Conversation T K) (habs : ∀ t, c.e t ≤ c.d t (Fin.last K)) :
    earlyLoss c (Fin.last K) = 0 := by
  unfold earlyLoss
  split_ifs
  · rfl
  · rw [filter_false_of_mem fun t _ => not_lt.2 (habs t)]
    simp

/-! ### Part 2: the risk rule and the population expectation -/

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- **Part 2.** `crcRule` at `B = 1` (the calibration inequality `(1 + Σ calibration losses)/(G+1)
≤ α`, the last policy when none is feasible) on losses in `[0, 1]`, antitone in the policy and zero
at the last: under a law invariant under permutations of the conversations, the new conversation's
expected loss at the selected policy is at most `α`. -/
theorem crc_expected_loss {Z : Type*} [MeasurableSpace Z] {μ : Measure (ι → Z)}
    [IsProbabilityMeasure μ] {C : Finset ι} {t : ι} (ht : t ∈ C)
    (hinv : ∀ σ ∈ Conformal.permsOn C, μ.map (fun z => z ∘ σ) = μ) (ℓ : Z → Fin (K + 1) → ℝ)
    (hanti : ∀ v, Antitone (ℓ v)) (h01 : ∀ v l, 0 ≤ ℓ v l ∧ ℓ v l ≤ 1)
    (hlast : ∀ v, ℓ v (Fin.last K) = 0) {α : ℝ} (hα : 0 ≤ α)
    (hmeas : Measurable fun z : ι → Z => ℓ (z t) (Conformal.crcRule C t ℓ 1 α z)) :
    ∫ z, ℓ (z t) (Conformal.crcRule C t ℓ 1 α z) ∂μ ≤ α := by
  have hint : Integrable (fun z : ι → Z => ℓ (z t) (Conformal.crcRule C t ℓ 1 α z)) μ :=
    Integrable.of_bound hmeas.aestronglyMeasurable 1 (ae_of_all _ fun z => by
      rw [Real.norm_eq_abs, abs_le]
      constructor <;> linarith [(h01 (z t) (Conformal.crcRule C t ℓ 1 α z)).1,
        (h01 (z t) (Conformal.crcRule C t ℓ 1 α z)).2])
  exact integral_le_of_orbit ⟨1, Conformal.one_mem_permsOn C⟩
    (fun σ _ => measurable_pi_lambda _ fun i => measurable_pi_apply (σ i)) hinv hint
    fun z => Conformal.crc_orderings ht ℓ hanti (fun v l => (h01 v l).2)
      (fun v => by rw [hlast v]; exact hα) z

/-- The early-start loss of a conversation type `v`, as a loss on the policy grid. -/
theorem earlyLoss_is_loss {V : Type*} (conv : V → Conversation T K)
    (hd : ∀ v t, Monotone ((conv v).d t)) (habs : ∀ v t, (conv v).e t ≤ (conv v).d t (Fin.last K)) :
    (∀ v, Antitone (fun l => earlyLoss (conv v) l)) ∧
      (∀ v l, 0 ≤ earlyLoss (conv v) l ∧ earlyLoss (conv v) l ≤ 1) ∧
      ∀ v, earlyLoss (conv v) (Fin.last K) = 0 :=
  ⟨fun v => earlyLoss_antitone _ (hd v), fun _ l => earlyLoss_mem _ l,
    fun v => earlyLoss_last _ (habs v)⟩

omit [DecidableEq ι] in
/-- I.i.d. conversations: the product law is invariant under every permutation. -/
theorem iid_perm_invariant {Z : Type*} [MeasurableSpace Z] (ν : Measure Z)
    [IsProbabilityMeasure ν] (σ : Equiv.Perm ι) :
    (Measure.pi fun _ : ι => ν).map (fun z => z ∘ σ) = Measure.pi fun _ : ι => ν :=
  TimeFrequency.Crossing.iid_invariant ν σ

/-- **Part 2, witness.** Conversations drawn i.i.d. from any law on a finite set of conversation
types, each scored by its early-start loss under monotone starts with an abstaining last policy:
the expected loss at the selected policy is at most `α`. -/
theorem crc_witness {V : Type*} [Finite V] [MeasurableSpace V] [MeasurableSingletonClass V]
    (conv : V → Conversation T K) (hd : ∀ v t, Monotone ((conv v).d t))
    (habs : ∀ v t, (conv v).e t ≤ (conv v).d t (Fin.last K)) (ν : Measure V)
    [IsProbabilityMeasure ν] {C : Finset ι} {t : ι} (ht : t ∈ C) {α : ℝ} (hα : 0 ≤ α) :
    ∫ z, earlyLoss (conv (z t))
        (Conformal.crcRule C t (fun v l => earlyLoss (conv v) l) 1 α z)
        ∂(Measure.pi fun _ : ι => ν) ≤ α := by
  obtain ⟨h1, h2, h3⟩ := earlyLoss_is_loss conv hd habs
  exact crc_expected_loss ht (fun σ _ => iid_perm_invariant ν σ) _ h1 h2 h3 hα
    (measurable_of_finite _)

/-! ### Part 3: the denominator -/

open Classical in
/-- The early fraction among actual starts, abstentions (`d = A`) excluded; `0` when every turn
abstains. -/
def startFraction (c : Conversation T K) (A : ℝ) (l : Fin (K + 1)) : ℝ :=
  if (c.elig.filter fun t => c.d t l ≠ A) = ∅ then 0
  else (#(c.elig.filter fun t => c.d t l < c.e t) : ℝ) / #(c.elig.filter fun t => c.d t l ≠ A)

/-- The two-turn witness: completions at `1`, abstention at `2`; under the first policy turn `0`
starts early (`0`) and turn `1` on time (`1`); under the second turn `0` is still early and turn `1`
abstains. -/
def twoTurn : Conversation (Fin 2) 1 where
  elig := univ
  e := fun _ => 1
  d := fun t l => if t = 0 then 0 else if l = 0 then 1 else 2

/-- **Part 3.** The eligible-turn loss is `1/2` at both policies, while the early fraction among
actual starts rises from `1/2` to `1`. All abstaining gives loss `0` and no starts; an empty
conversation has loss `0`. -/
theorem denominator_witness :
    earlyLoss twoTurn 0 = 1 / 2 ∧ earlyLoss twoTurn 1 = 1 / 2 ∧
      startFraction twoTurn 2 0 = 1 / 2 ∧ startFraction twoTurn 2 1 = 1 ∧
      (∀ t, Monotone (twoTurn.d t)) ∧
      (∀ (c : Conversation (Fin 2) 1) (l : Fin 2), (∀ t ∈ c.elig, c.d t l = 2) →
        (∀ t, c.e t ≤ 1) → earlyLoss c l = 0 ∧ startFraction c 2 l = 0) ∧
      ∀ (c : Conversation (Fin 2) 1) (l : Fin 2), c.elig = ∅ → earlyLoss c l = 0 := by
  have hf0 : (univ.filter fun t : Fin 2 => twoTurn.d t 0 < twoTurn.e t) = {0} := by
    ext t
    fin_cases t <;> simp [twoTurn]
  have hf1 : (univ.filter fun t : Fin 2 => twoTurn.d t 1 < twoTurn.e t) = {0} := by
    ext t
    fin_cases t <;> simp [twoTurn]
  have hs0 : (univ.filter fun t : Fin 2 => twoTurn.d t 0 ≠ 2) = univ := by
    ext t
    fin_cases t <;> norm_num [twoTurn]
  have hs1 : (univ.filter fun t : Fin 2 => twoTurn.d t 1 ≠ 2) = {0} := by
    ext t
    fin_cases t <;> norm_num [twoTurn]
  have hne : (univ : Finset (Fin 2)) ≠ ∅ := univ_nonempty.ne_empty
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp only [earlyLoss, show twoTurn.elig = univ from rfl, if_neg hne, hf0]
    norm_num
  · simp only [earlyLoss, show twoTurn.elig = univ from rfl, if_neg hne, hf1]
    norm_num
  · simp only [startFraction, show twoTurn.elig = univ from rfl, hs0, if_neg hne, hf0]
    norm_num
  · have h1 : ({0} : Finset (Fin 2)) ≠ ∅ := singleton_ne_empty 0
    simp only [startFraction, show twoTurn.elig = univ from rfl, hs1, if_neg h1, hf1]
    norm_num
  · intro t a b hab
    fin_cases t
    · simp [twoTurn]
    · fin_cases a <;> fin_cases b <;> simp_all [twoTurn]
  · intro c l hall he
    constructor
    · unfold earlyLoss
      split_ifs
      · rfl
      · rw [filter_false_of_mem (p := fun t => c.d t l < c.e t) fun t ht => by
          rw [hall t ht]; linarith [he t]]
        simp
    · unfold startFraction
      rw [filter_false_of_mem (p := fun t => c.d t l ≠ 2) fun t ht => by simp [hall t ht],
        if_pos rfl]
  · intro c l h
    simp [earlyLoss, h]

#print axioms earlyLoss_mem
#print axioms earlyLoss_antitone
#print axioms earlyLoss_last
#print axioms crc_expected_loss
#print axioms earlyLoss_is_loss
#print axioms crc_witness
#print axioms denominator_witness

end

end TimeFrequency.ConformalAudio
