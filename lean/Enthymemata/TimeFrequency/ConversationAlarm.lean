import Enthymemata.TimeFrequency.ConversationBand
import Enthymemata.TimeFrequency.ContinuationForecast

/-!
# An anytime alarm on a stream of conversation scores (conformal-audio slice 5)

Ranks count from the lowest score: a conversation's rank among the first `m` is the number of
conversations scoring strictly below it plus a uniform draw among those tied with it, itself
included (`Conformal.tieRankProb`). Feed the negated nonconformity score to alarm on large ones.

* Part 1. `seqRank_law_invariant`: under a law on `n` conversations invariant under every
  permutation and a scorer equivariant at every prefix, each rank sequence the conversations can
  produce has probability `1/n!`, which is `∏_{m ≤ n} 1/m` (`inv_factorial_eq_prod`); every other
  sequence has probability `0` (`seqRankProb_invalid`). `seqRankProb_allTied`: with every score
  tied the law holds on every data set. `heldBack_equivariant`: a frozen fit read conversation by
  conversation, with any fixed aggregation, is equivariant at every prefix.
  `pi_rankLaw_real_singleton`: the product of the uniform rank laws gives each valid sequence the
  same `1/n!`.
* Part 2. `rankJitter_map`: a rank uniform on `1, …, m` and an independent uniform jitter give a
  uniform `(R − 1 + U)/m`. `pvalue_joint_uniform`: with the ranks' product law, jitters i.i.d.
  uniform and independent of the ranks, every prefix of p-values has the product uniform law.
  `alarm_ville`: from capital one, the capital ever reaches `1/δ` with probability at most `δ`.
  `alarm_witness`: the premises hold on a product space.
* Part 3. `repeated_pvalue`: one uniform reported as every p-value and two bets `2·1{p ≤ 1/2}`:
  each p-value is uniform, each bet integrates to one, the capital reaches `4` with probability
  `1/2 > 1/4`. `repeated_not_joint`: the joint-law premise fails.
-/

open MeasureTheory ProbabilityTheory Finset
open scoped ENNReal

namespace TimeFrequency.ConformalAudio

open TimeFrequency.Crossing (unif unif_real_affine unif_real_Iic)

noncomputable section

/-! ### Part 1: the joint law of the sequential randomized ranks -/

section Ranks

variable {Z α : Type*} [LinearOrder α]

theorem tieRankProb_nonneg {ι : Type*} (C : Finset ι) (s : ι → α) (u : ι) (r : ℕ) :
    0 ≤ Conformal.tieRankProb C s u r := by
  unfold Conformal.tieRankProb
  split_ifs <;> positivity

theorem seqRankProb_nonneg (S : (n : ℕ) → (Fin n → Z) → Fin n → α) :
    ∀ (n : ℕ) (z : Fin n → Z) (r : List ℕ), 0 ≤ Conformal.seqRankProb S n z r
  | 0, _, r => by
    simp only [Conformal.seqRankProb]
    split_ifs <;> norm_num
  | _ + 1, _, [] => by simp [Conformal.seqRankProb]
  | n + 1, z, _ :: r' => by
    simp only [Conformal.seqRankProb]
    exact mul_nonneg (tieRankProb_nonneg _ _ _ _) (seqRankProb_nonneg S n _ r')

/-- Rank sequences that no `n` conversations can produce have probability zero. -/
theorem seqRankProb_invalid (S : (n : ℕ) → (Fin n → Z) → Fin n → α) :
    ∀ (n : ℕ) (z : Fin n → Z) (r : List ℕ), ¬Conformal.ValidRanks n r →
      Conformal.seqRankProb S n z r = 0
  | 0, _, r, h => by
    simp only [Conformal.ValidRanks] at h
    simp [Conformal.seqRankProb, h]
  | _ + 1, _, [], _ => by simp [Conformal.seqRankProb]
  | n + 1, z, r₀ :: r', h => by
    simp only [Conformal.seqRankProb]
    by_cases hr' : Conformal.ValidRanks n r'
    · have hle : Conformal.rankLe univ (S (n + 1) z) 0 ≤ n + 1 := by
        unfold Conformal.rankLe
        exact (card_filter_le _ _).trans (by simp)
      have hout : ¬(1 ≤ r₀ ∧ r₀ ≤ n + 1) := fun h' => h ⟨h'.1, h'.2, hr'⟩
      have hc : ¬(Conformal.rankLt univ (S (n + 1) z) 0 < r₀ ∧
          r₀ ≤ Conformal.rankLe univ (S (n + 1) z) 0) := by
        rintro ⟨h1, h2⟩
        omega
      unfold Conformal.tieRankProb
      rw [if_neg hc, zero_mul]
    · rw [seqRankProb_invalid S n _ r' hr', mul_zero]

/-- `1/n!` is the product of the uniform rank probabilities `1/m`, `m = 1, …, n`. -/
theorem inv_factorial_eq_prod : ∀ n : ℕ,
    (1 : ℝ) / n.factorial = ∏ i ∈ range n, (1 : ℝ) / (i + 1)
  | 0 => by simp
  | n + 1 => by
    rw [prod_range_succ, ← inv_factorial_eq_prod n, Nat.factorial_succ]
    push_cast
    field_simp

/-- **Slice 5, part 1, all scores tied.** The tie draw alone gives each valid rank sequence
probability `1/n!`, on every data set. -/
theorem seqRankProb_allTied (c : α) :
    ∀ (n : ℕ) (z : Fin n → Z) (r : List ℕ), Conformal.ValidRanks n r →
      Conformal.seqRankProb (fun _ _ _ => c) n z r = 1 / n.factorial
  | 0, _, r, h => by
    simp only [Conformal.ValidRanks] at h
    subst h
    simp [Conformal.seqRankProb]
  | _ + 1, _, [], h => absurd h (by simp [Conformal.ValidRanks])
  | n + 1, z, r₀ :: r', h => by
    obtain ⟨h1, h2, h'⟩ := h
    simp only [Conformal.seqRankProb]
    rw [seqRankProb_allTied c n _ r' h']
    have hlt : Conformal.rankLt univ (fun _ : Fin (n + 1) => c) 0 = 0 := by
      simp [Conformal.rankLt]
    have hle : Conformal.rankLe univ (fun _ : Fin (n + 1) => c) 0 = n + 1 := by
      simp [Conformal.rankLe]
    unfold Conformal.tieRankProb
    rw [hlt, hle, if_pos ⟨by omega, h2⟩, Nat.sub_zero, Nat.factorial_succ]
    push_cast
    field_simp

omit [LinearOrder α] in
/-- A frozen fit read conversation by conversation, whatever fixed aggregation turns a
conversation's turns into its one score (the held-back-view score of slice 1 among them), is
equivariant at every prefix. -/
theorem heldBack_equivariant {W : Type*} (score : W → Z → α) (w : W) (n : ℕ) :
    Conformal.Equivariant (univ : Finset (Fin n)) (Conformal.splitScore score w) :=
  Conformal.splitScore_equivariant score w univ

/-- **Slice 5, part 1.** Under a law on `n` conversations invariant under every permutation, with
a scorer equivariant at every prefix and a measurable rank probability, each rank sequence the
conversations can produce has probability `1/n!`: the invariant-law averaging lift applied to
`Conformal.seqRank_uniform`. -/
theorem seqRank_law_invariant [MeasurableSpace Z] (S : (n : ℕ) → (Fin n → Z) → Fin n → α)
    (hS : ∀ n, Conformal.Equivariant (univ : Finset (Fin n)) (S n)) (n : ℕ)
    {μ : Measure (Fin n → Z)} [IsProbabilityMeasure μ]
    (hinv : ∀ σ : Equiv.Perm (Fin n), μ.map (fun z => z ∘ σ) = μ) {r : List ℕ}
    (hr : Conformal.ValidRanks n r) (hm : Measurable fun z => Conformal.seqRankProb S n z r) :
    ∫ z, Conformal.seqRankProb S n z r ∂μ = 1 / n.factorial := by
  have hsum : ∀ z : Fin n → Z,
      ∑ σ : Equiv.Perm (Fin n), Conformal.seqRankProb S n (z ∘ σ) r = 1 := fun z =>
    Conformal.seqRank_uniform S hS n z r hr
  have hbd : ∀ z, |Conformal.seqRankProb S n z r| ≤ 1 := fun z => by
    rw [abs_of_nonneg (seqRankProb_nonneg S n z r)]
    have h := Finset.single_le_sum (f := fun σ : Equiv.Perm (Fin n) =>
      Conformal.seqRankProb S n (z ∘ σ) r) (fun σ _ => seqRankProb_nonneg S n _ r)
      (Finset.mem_univ 1)
    rw [hsum z] at h
    simpa using h
  have hint : Integrable (fun z => Conformal.seqRankProb S n z r) μ :=
    Integrable.of_bound hm.aestronglyMeasurable 1 (ae_of_all _ fun z => by
      rw [Real.norm_eq_abs]; exact hbd z)
  have hc := card_mul_integral_orbit (Pm := (univ : Finset (Equiv.Perm (Fin n))))
    (φ := fun σ z => z ∘ σ) (fun σ _ => measurable_pi_lambda _ fun i => measurable_pi_apply (σ i))
    (fun σ _ => hinv σ) hint
  simp only [hsum, integral_const, probReal_univ, one_smul, card_univ, Fintype.card_perm,
    Fintype.card_fin] at hc
  have hf : (0 : ℝ) < n.factorial := by exact_mod_cast n.factorial_pos
  rw [eq_div_iff hf.ne']
  linear_combination hc

end Ranks

/-- **Witness for part 1.** Conversations drawn as i.i.d. fair coins and scored by a frozen fit
that reads the coin, so ties are frequent: each valid rank sequence has probability `1/n!`. -/
theorem seqRank_witness (n : ℕ) {r : List ℕ} (hr : Conformal.ValidRanks n r) :
    haveI : IsProbabilityMeasure (TimeFrequency.Crossing.bern (1 / 2)) :=
      TimeFrequency.Crossing.bern_isProb (by norm_num)
    ∫ z, Conformal.seqRankProb (fun m => Conformal.splitScore (ι := Fin m)
        (fun (_ : Unit) (b : Bool) => if b then (1 : ℝ) else 0) ()) n z r
      ∂(Measure.pi fun _ : Fin n => TimeFrequency.Crossing.bern (1 / 2)) =
      1 / n.factorial := by
  haveI : IsProbabilityMeasure (TimeFrequency.Crossing.bern (1 / 2)) :=
    TimeFrequency.Crossing.bern_isProb (by norm_num)
  exact seqRank_law_invariant _ (fun m => heldBack_equivariant _ () m) n
    (fun σ => TimeFrequency.Crossing.iid_invariant _ σ) hr (measurable_of_finite _)

/-- The uniform law on the ranks `1, …, i + 1`: the rank of the conversation at step `i`, counted
from zero, among the `i + 1` so far. -/
def rankLaw (i : ℕ) : Measure ℕ :=
  ((i + 1 : ℕ) : ℝ≥0∞)⁻¹ • ∑ j ∈ range (i + 1), Measure.dirac (j + 1)

instance (i : ℕ) : IsProbabilityMeasure (rankLaw i) := by
  constructor
  simp only [rankLaw, Measure.smul_apply, Measure.coe_finsetSum, Finset.sum_apply, measure_univ,
    sum_const, card_range, nsmul_eq_mul, mul_one, smul_eq_mul]
  exact ENNReal.inv_mul_cancel (by exact_mod_cast i.succ_ne_zero) (ENNReal.natCast_ne_top _)

theorem rankLaw_real_singleton {i j : ℕ} (hj : j ≤ i) :
    (rankLaw i).real {j + 1} = 1 / (i + 1) := by
  have h : rankLaw i {j + 1} = ((i + 1 : ℕ) : ℝ≥0∞)⁻¹ := by
    simp only [rankLaw, Measure.smul_apply, Measure.coe_finsetSum, Finset.sum_apply, smul_eq_mul]
    rw [Finset.sum_eq_single j]
    · simp
    · intro b _ hb
      simp [hb]
    · intro h
      exact absurd (mem_range.2 (by omega)) h
  rw [measureReal_def, h, ENNReal.toReal_inv, ENNReal.toReal_natCast, one_div, Nat.cast_add,
    Nat.cast_one]

/-- The product of the uniform rank laws gives each valid rank sequence, in time order,
probability `1/n!`: the law of part 1. -/
theorem pi_rankLaw_real_singleton {n : ℕ} (r : Fin n → ℕ)
    (hr : ∀ i : Fin n, 1 ≤ r i ∧ r i ≤ i + 1) :
    (Measure.pi fun i : Fin n => rankLaw i).real {r} = 1 / n.factorial := by
  rw [← Set.univ_pi_singleton, measureReal_def, Measure.pi_pi, ENNReal.toReal_prod]
  have h : ∀ i : Fin n, (rankLaw i {r i}).toReal = 1 / ((i : ℕ) + 1 : ℝ) := fun i => by
    obtain ⟨j, hj⟩ : ∃ j, r i = j + 1 := ⟨r i - 1, by have := (hr i).1; omega⟩
    rw [← measureReal_def, hj, rankLaw_real_singleton (by have := (hr i).2; omega)]
  simp only [h]
  rw [Fin.prod_univ_eq_prod_range (fun i => 1 / ((i : ℝ) + 1)) n, inv_factorial_eq_prod]

/-! ### Part 2: the product-uniform p-values and the anytime bound -/

/-- The smoothed p-value at step `i`, counted from zero: `(R − 1 + U)/(i + 1)`. -/
def pStep (i : ℕ) (x : ℕ × ℝ) : ℝ := ((x.1 : ℝ) - 1 + x.2) / (i + 1)

theorem measurable_pStep (i : ℕ) : Measurable (pStep i) := by
  have h1 : Measurable fun x : ℕ × ℝ => (x.1 : ℝ) :=
    (measurable_from_nat (f := fun k : ℕ => (k : ℝ))).comp measurable_fst
  exact ((h1.sub_const 1).add measurable_snd).div_const _

/-- Clamps add along the unit split of `[0, m]`. -/
theorem sum_unitClamp (y : ℝ) : ∀ m : ℕ,
    ∑ j ∈ range m, Conformal.unitClamp (y - j) = max 0 (min (m : ℝ) y)
  | 0 => by simp
  | m + 1 => by
    rw [sum_range_succ, sum_unitClamp y m]
    unfold Conformal.unitClamp
    push_cast
    exact Conformal.clamp_add (Nat.cast_nonneg m) zero_le_one

/-- **Slice 5, part 2, one step.** A rank uniform on `1, …, i + 1` and an independent uniform
jitter give a uniform p-value. -/
theorem rankJitter_map (i : ℕ) : ((rankLaw i).prod unif).map (pStep i) = unif := by
  haveI : IsProbabilityMeasure (((rankLaw i).prod unif).map (pStep i)) :=
    Measure.isProbabilityMeasure_map (measurable_pStep i).aemeasurable
  refine Measure.ext_of_Iic _ _ fun x => ?_
  have hpos : (0 : ℝ) < i + 1 := by positivity
  have hterm : ∀ j : ℕ, unif (Prod.mk (j + 1) ⁻¹' (pStep i ⁻¹' Set.Iic x)) =
      ENNReal.ofReal (Conformal.unitClamp ((i + 1) * x - j)) := by
    intro j
    have e : Prod.mk (j + 1) ⁻¹' (pStep i ⁻¹' Set.Iic x) =
        {v : ℝ | (j : ℝ) + 1 * v ≤ (i + 1) * x} := by
      ext v
      simp only [Set.mem_preimage, Set.mem_Iic, pStep, Set.mem_setOf_eq, div_le_iff₀ hpos]
      push_cast
      constructor <;> intro h <;> linarith
    rw [e, ← ofReal_measureReal (measure_ne_top _ _), unif_real_affine _ _ _ one_pos, div_one]
  have hsum : ∑ j ∈ range (i + 1), Conformal.unitClamp ((i + 1) * x - j) =
      (i + 1) * Conformal.unitClamp x := by
    rw [sum_unitClamp, Nat.cast_add, Nat.cast_one, ← Conformal.mul_unitClamp_div hpos,
      mul_div_cancel_left₀ _ hpos.ne']
  rw [Measure.map_apply (measurable_pStep i) measurableSet_Iic,
    Measure.prod_apply (measurable_pStep i measurableSet_Iic), rankLaw, lintegral_smul_measure,
    lintegral_finsetSum_measure]
  have hnn : ∀ j ∈ range (i + 1), 0 ≤ Conformal.unitClamp (((i : ℝ) + 1) * x - j) :=
    fun j _ => le_max_left _ _
  simp only [lintegral_dirac, hterm, smul_eq_mul]
  rw [← ofReal_measureReal (measure_ne_top _ _), unif_real_Iic,
    ← ENNReal.ofReal_sum_of_nonneg hnn, hsum, ENNReal.ofReal_mul hpos.le, ← mul_assoc]
  have hone : ((i + 1 : ℕ) : ℝ≥0∞)⁻¹ * ENNReal.ofReal ((i : ℝ) + 1) = 1 := by
    rw [show ((i : ℝ) + 1) = ((i + 1 : ℕ) : ℝ) by norm_num, ENNReal.ofReal_natCast]
    exact ENNReal.inv_mul_cancel (by exact_mod_cast i.succ_ne_zero) (ENNReal.natCast_ne_top _)
  rw [hone, one_mul]

variable {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω}

/-- The p-value process `pᵢ = (Rᵢ − 1 + Uᵢ)/(i + 1)`, steps counted from zero. -/
def pval (R : ℕ → Ω → ℕ) (U : ℕ → Ω → ℝ) (i : ℕ) (ω : Ω) : ℝ := pStep i (R i ω, U i ω)

theorem measurable_pval {R : ℕ → Ω → ℕ} {U : ℕ → Ω → ℝ} (hRm : ∀ i, Measurable (R i))
    (hUm : ∀ i, Measurable (U i)) (i : ℕ) : Measurable (pval R U i) :=
  (measurable_pStep i).comp ((hRm i).prodMk (hUm i))

/-- **Slice 5, part 2, the prefix law.** Ranks whose every prefix has the product of the uniform
rank laws (part 1's law), jitters whose every prefix is i.i.d. uniform, and the two prefixes
independent: every prefix of p-values has the product uniform law, the joint-law premise of
`Conformal.ville`. -/
theorem pvalue_joint_uniform [IsProbabilityMeasure P] {R : ℕ → Ω → ℕ} {U : ℕ → Ω → ℝ}
    (hRm : ∀ i, Measurable (R i)) (hUm : ∀ i, Measurable (U i))
    (hR : ∀ n, P.map (fun ω (i : Fin n) => R i ω) = Measure.pi fun i : Fin n => rankLaw i)
    (hU : ∀ n, P.map (fun ω (i : Fin n) => U i ω) = Measure.pi fun _ : Fin n => unif)
    (hRU : ∀ n, (fun ω (i : Fin n) => R i ω) ⟂ᵢ[P] fun ω (i : Fin n) => U i ω) (n : ℕ) :
    P.map (fun ω (i : Fin n) => pval R U i ω) = Measure.pi fun _ => unif := by
  have hRv : Measurable fun ω (i : Fin n) => R i ω := measurable_pi_lambda _ fun i => hRm i
  have hUv : Measurable fun ω (i : Fin n) => U i ω := measurable_pi_lambda _ fun i => hUm i
  have hpair : P.map (fun ω => ((fun i : Fin n => R i ω), (fun i : Fin n => U i ω))) =
      (Measure.pi fun i : Fin n => rankLaw i).prod (Measure.pi fun _ : Fin n => unif) := by
    have h := (indepFun_iff_map_prod_eq_prod_map_map hRv.aemeasurable hUv.aemeasurable).1 (hRU n)
    rw [hR n, hU n] at h
    exact h
  have hE := measurePreserving_arrowProdEquivProdArrow ℕ ℝ (Fin n)
    (fun i : Fin n => rankLaw i) (fun _ => unif)
  set Ψ : (Fin n → ℕ) × (Fin n → ℝ) → (Fin n → ℝ) := fun x i => pStep i (x.1 i, x.2 i) with hΨdef
  have hΨ : Measurable Ψ := measurable_pi_lambda _ fun i => (measurable_pStep i).comp
    (((measurable_pi_apply i).comp measurable_fst).prodMk ((measurable_pi_apply i).comp
      measurable_snd))
  have e : (fun ω (i : Fin n) => pval R U i ω) =
      Ψ ∘ fun ω => ((fun i : Fin n => R i ω), (fun i : Fin n => U i ω)) := rfl
  rw [e, ← Measure.map_map hΨ (hRv.prodMk hUv), hpair, ← hE.map_eq,
    Measure.map_map hΨ hE.measurable]
  have e2 : Ψ ∘ (MeasurableEquiv.arrowProdEquivProdArrow ℕ ℝ (Fin n)) =
      fun y (i : Fin n) => pStep i (y i) := rfl
  rw [e2, Measure.pi_map_pi fun i : Fin n => (measurable_pStep i).aemeasurable]
  congr 1
  funext i
  exact rankJitter_map i

/-- **Slice 5, part 2, the anytime alarm.** Starting from capital one, with measurable nonnegative
bets each chosen from the past p-values and integrating to at most one against the uniform law,
the capital of the single run ever reaches `1/δ` with probability at most `δ`. -/
theorem alarm_ville [IsProbabilityMeasure P] {R : ℕ → Ω → ℕ} {U : ℕ → Ω → ℝ}
    (hRm : ∀ i, Measurable (R i)) (hUm : ∀ i, Measurable (U i))
    (hR : ∀ n, P.map (fun ω (i : Fin n) => R i ω) = Measure.pi fun i : Fin n => rankLaw i)
    (hU : ∀ n, P.map (fun ω (i : Fin n) => U i ω) = Measure.pi fun _ : Fin n => unif)
    (hRU : ∀ n, (fun ω (i : Fin n) => R i ω) ⟂ᵢ[P] fun ω (i : Fin n) => U i ω)
    {f : (n : ℕ) → (Fin n → ℝ) → ℝ → ℝ≥0∞} (hf : ∀ n, Measurable (Function.uncurry (f n)))
    (h1 : ∀ n hist, ∫⁻ x, f n hist x ∂unif ≤ 1) {δ : ℝ} (hδ : 0 < δ) :
    P {ω | ∃ n, ENNReal.ofReal (1 / δ) ≤
        Conformal.capital f n (fun i : Fin n => pval R U i ω)} ≤ ENNReal.ofReal δ := by
  have := Conformal.ville unif hf h1 P (pval R U) (measurable_pval hRm hUm)
    (pvalue_joint_uniform hRm hUm hR hU hRU) (ENNReal.ofReal (1 / δ))
  have hc : ENNReal.ofReal (1 / δ) = (ENNReal.ofReal δ)⁻¹ := by
    rw [one_div, ENNReal.ofReal_inv_of_pos hδ]
  exact this.trans_eq (by rw [hc, inv_inv])

/-- The prefix of an infinite product has the finite product law. -/
theorem infinitePi_map_prefix {X : Type*} [MeasurableSpace X] (μ : ℕ → Measure X)
    [∀ i, IsProbabilityMeasure (μ i)] (n : ℕ) :
    (Measure.infinitePi μ).map (fun x (i : Fin n) => x i) = Measure.pi fun i : Fin n => μ i := by
  have hφ : Measurable fun x : ℕ → X => fun i : Fin n => x i :=
    measurable_pi_lambda _ fun i => measurable_pi_apply _
  symm
  refine Measure.pi_eq fun s hs => ?_
  rw [Measure.map_apply hφ (MeasurableSet.univ_pi hs)]
  set s' : ℕ → Set X := fun i => if hi : i < n then s ⟨i, hi⟩ else Set.univ with hs'def
  have e1 : (fun x : ℕ → X => fun i : Fin n => x i) ⁻¹' Set.univ.pi s =
      Set.pi (↑(Finset.range n)) s' := by
    ext x
    simp only [Set.mem_preimage, Set.mem_pi, Finset.coe_range, Set.mem_Iio, hs'def]
    constructor
    · intro hx i hi
      simpa [hi] using hx ⟨i, hi⟩
    · intro hx i
      simpa [i.2] using hx i i.2
  have e2 : ∏ i : Fin n, μ i (s i) = ∏ i ∈ Finset.range n, μ i (s' i) := by
    rw [Finset.prod_range (fun i => μ i (s' i))]
    refine Finset.prod_congr rfl fun i _ => ?_
    simp [hs'def, i.2]
  rw [e1, e2, Measure.infinitePi_pi]
  intro i _
  simp only [hs'def]
  split_ifs
  exacts [hs _, MeasurableSet.univ]

/-- **Witness for part 2.** Ranks drawn independently from the uniform rank laws and jitters drawn
i.i.d. uniform, the two sequences independent: every premise of `pvalue_joint_uniform` holds. -/
theorem alarm_witness :
    let P : Measure ((ℕ → ℕ) × (ℕ → ℝ)) :=
      (Measure.infinitePi rankLaw).prod (Measure.infinitePi fun _ => unif)
    let R : ℕ → (ℕ → ℕ) × (ℕ → ℝ) → ℕ := fun i ω => ω.1 i
    let U : ℕ → (ℕ → ℕ) × (ℕ → ℝ) → ℝ := fun i ω => ω.2 i
    (∀ i, Measurable (R i)) ∧ (∀ i, Measurable (U i)) ∧
      (∀ n, P.map (fun ω (i : Fin n) => R i ω) = Measure.pi fun i : Fin n => rankLaw i) ∧
      (∀ n, P.map (fun ω (i : Fin n) => U i ω) = Measure.pi fun _ : Fin n => unif) ∧
      ∀ n, (fun ω (i : Fin n) => R i ω) ⟂ᵢ[P] fun ω (i : Fin n) => U i ω := by
  intro P R U
  have hX : ∀ n, Measurable fun x : ℕ → ℕ => fun i : Fin n => x i := fun n =>
    measurable_pi_lambda _ fun i => measurable_pi_apply _
  have hY : ∀ n, Measurable fun x : ℕ → ℝ => fun i : Fin n => x i := fun n =>
    measurable_pi_lambda _ fun i => measurable_pi_apply _
  refine ⟨fun i => (measurable_pi_apply i).comp measurable_fst,
    fun i => (measurable_pi_apply i).comp measurable_snd, fun n => ?_, fun n => ?_, fun n => ?_⟩
  · have e : (fun ω (i : Fin n) => R i ω) = (fun x : ℕ → ℕ => fun i : Fin n => x i) ∘ Prod.fst :=
      rfl
    rw [e, ← Measure.map_map (hX n) measurable_fst, Measure.map_fst_prod, measure_univ, one_smul,
      infinitePi_map_prefix]
  · have e : (fun ω (i : Fin n) => U i ω) = (fun x : ℕ → ℝ => fun i : Fin n => x i) ∘ Prod.snd :=
      rfl
    rw [e, ← Measure.map_map (hY n) measurable_snd, Measure.map_snd_prod, measure_univ, one_smul,
      infinitePi_map_prefix]
  · exact indepFun_prod (hX n) (hY n)

/-! ### Part 3: marginal uniformity is not enough -/

/-- Two bets `2·1{p ≤ 1/2}`, then no bet. -/
def twiceBet (n : ℕ) (_ : Fin n → ℝ) (x : ℝ) : ℝ≥0∞ :=
  if n < 2 then (Set.Iic (1 / 2 : ℝ)).indicator (fun _ => 2) x else 1

theorem measurable_twiceBet (n : ℕ) : Measurable (Function.uncurry (twiceBet n)) := by
  by_cases h : n < 2
  · have e : Function.uncurry (twiceBet n) =
        fun p : (Fin n → ℝ) × ℝ => (Set.Iic (1 / 2 : ℝ)).indicator (fun _ => (2 : ℝ≥0∞)) p.2 := by
      funext p
      simp only [Function.uncurry, twiceBet, if_pos h]
    rw [e]
    exact (measurable_const.indicator measurableSet_Iic).comp measurable_snd
  · have e : Function.uncurry (twiceBet n) = fun _ => (1 : ℝ≥0∞) := by
      funext p
      simp only [Function.uncurry, twiceBet, if_neg h]
    rw [e]
    exact measurable_const

theorem unif_Iic_half : unif (Set.Iic (1 / 2 : ℝ)) = 2⁻¹ := by
  rw [← ofReal_measureReal (measure_ne_top _ _), unif_real_Iic]
  have h : Conformal.unitClamp (1 / 2) = 2⁻¹ := by norm_num [Conformal.unitClamp]
  rw [h, ENNReal.ofReal_inv_of_pos (by norm_num), ENNReal.ofReal_ofNat]

theorem lintegral_twiceBet (n : ℕ) (h : Fin n → ℝ) : ∫⁻ x, twiceBet n h x ∂unif = 1 := by
  by_cases hn : n < 2
  · simp only [twiceBet, if_pos hn]
    rw [lintegral_indicator_const measurableSet_Iic, unif_Iic_half]
    exact ENNReal.mul_inv_cancel (by norm_num) (by norm_num)
  · simp [twiceBet, hn]

theorem capital_twiceBet_two (ω : ℝ) :
    Conformal.capital twiceBet 2 (fun _ => ω) = if ω ≤ 1 / 2 then 4 else 0 := by
  by_cases h : ω ≤ 1 / 2
  · norm_num [Conformal.capital, twiceBet, Set.indicator, Fin.init, h]
  · norm_num [Conformal.capital, twiceBet, Set.indicator, Fin.init, h]

theorem capital_twiceBet (ω : ℝ) : ∀ n,
    Conformal.capital twiceBet (n + 2) (fun _ => ω) = if ω ≤ 1 / 2 then 4 else 0
  | 0 => capital_twiceBet_two ω
  | n + 1 => by
    change Conformal.capital twiceBet (n + 2 + 1) (fun _ => ω) = _
    rw [Conformal.capital, twiceBet, if_neg (show ¬(n + 2 < 2) by omega), mul_one]
    exact capital_twiceBet ω n

theorem repeated_event :
    {ω : ℝ | ∃ n, (4 : ℝ≥0∞) ≤ Conformal.capital twiceBet n (fun _ : Fin n => ω)} =
      Set.Iic (1 / 2) := by
  ext ω
  simp only [Set.mem_setOf_eq, Set.mem_Iic]
  constructor
  · rintro ⟨n, hn⟩
    by_contra h
    match n, hn with
    | 0, hn => norm_num [Conformal.capital] at hn
    | 1, hn => norm_num [Conformal.capital, twiceBet, Set.indicator, h] at hn
    | n + 2, hn =>
      rw [capital_twiceBet, if_neg h] at hn
      norm_num at hn
  · intro h
    exact ⟨2, le_of_eq (by rw [capital_twiceBet_two, if_pos h])⟩

/-- **Slice 5, part 3.** One uniform `U` reported as every p-value, and two bets `2·1{p ≤ 1/2}`:
each reported p-value is uniform, each bet integrates to one, and the capital reaches `4` with
probability `1/2`, above the `1/4` Ville's inequality allows for independent p-values. -/
theorem repeated_pvalue :
    (∀ _ : ℕ, unif.map (fun ω : ℝ => ω) = unif) ∧
      (∀ n h, ∫⁻ x, twiceBet n h x ∂unif = 1) ∧
      unif {ω : ℝ | ∃ n, (4 : ℝ≥0∞) ≤ Conformal.capital twiceBet n (fun _ : Fin n => ω)} = 2⁻¹ ∧
      (4 : ℝ≥0∞)⁻¹ < 2⁻¹ := by
  refine ⟨fun _ => Measure.map_id', lintegral_twiceBet, ?_, ?_⟩
  · rw [repeated_event, unif_Iic_half]
  · exact ENNReal.inv_lt_inv.2 (by norm_num)

/-- **Slice 5, part 3, the failing premise.** For the repeated uniform the joint law of the
p-values is not the product uniform law at every horizon: otherwise `Conformal.ville` would bound
the probability by `1/4`. -/
theorem repeated_not_joint :
    ¬∀ n, unif.map (fun ω (_ : Fin n) => ω) = Measure.pi fun _ : Fin n => unif := by
  intro hlaw
  have hv := Conformal.ville unif measurable_twiceBet (fun n h => (lintegral_twiceBet n h).le)
    unif (fun _ ω => ω) (fun _ => measurable_id) hlaw 4
  obtain ⟨-, -, he, hlt⟩ := repeated_pvalue
  have h2 : unif {ω : ℝ | ∃ n, (4 : ℝ≥0∞) ≤ Conformal.capital twiceBet n (fun _ : Fin n => ω)} ≤
      4⁻¹ := hv
  rw [he] at h2
  exact absurd h2 (not_le.2 hlt)

#print axioms seqRankProb_invalid
#print axioms inv_factorial_eq_prod
#print axioms seqRankProb_allTied
#print axioms heldBack_equivariant
#print axioms seqRank_law_invariant
#print axioms seqRank_witness
#print axioms pi_rankLaw_real_singleton
#print axioms rankJitter_map
#print axioms pvalue_joint_uniform
#print axioms alarm_ville
#print axioms alarm_witness
#print axioms repeated_pvalue
#print axioms repeated_not_joint

end

end TimeFrequency.ConformalAudio
