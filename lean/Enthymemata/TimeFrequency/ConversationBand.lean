import Enthymemata.TimeFrequency.CrossingResolution
import Mathlib.Probability.UniformOn

/-!
# A held-back spectral band on a new conversation (conformal-audio slice 1)

* `binScore_le_iff` (part 1): the score `s = max_b |Y_b − m_b(X)|/a_b(X)` is at most `q` exactly
  when every bin lies in the closed band `m_b(X) ± q·a_b(X)`.
* `accepts_iff_orderStat` (part 1): the repository's rule, applied to `−s`, accepts the new unit
  exactly when its score is at most the calibration order statistic `G + 1 − k`, counted from one,
  ties included; `accepts_zero` is the full space at `k = 0`.
* `card_mul_integral_orbit`: the invariant-law averaging lift, `|Pm|·∫ g = ∫ Σ_σ g ∘ φ σ` for
  any finite family of law-preserving maps and any integrable `g`; `integral_le_mul_of_orbit`,
  `integral_le_of_orbit` and `le_integral_of_orbit` turn pointwise orbit bounds into bounds on
  expectations. Slices 3, 4 and 5 use it as well.
* `coverage_law_fit` (part 2): with a random frozen fit, under a law invariant under permutations of
  the units that fix the fit, acceptance has probability at least `1 − k/|C|`, the lift's indicator
  instance. `fit_iid_invariant` and `coverage_fit_iid` witness it with a random fit and
  independent identically distributed conversations.
* `simultaneous_iff` (part 3): the maximum over evaluated turns covers every turn and bin at once.
* `dup_failure`, `group_whole_space`, `first_exclusion` (part 4): duplicating one conversation's bit
  over 20 frames fails with probability `1/4` at `α = 0.05`; with `G = 1` group rank the set is the
  whole space; `G = 19` is the first count allowing an exclusion.
-/

open MeasureTheory ProbabilityTheory Finset
open scoped ENNReal

namespace TimeFrequency.ConformalAudio

noncomputable section

/-! ### Part 1: acceptance in physical units -/

/-- The nonconformity of one turn: the largest scaled deviation over a nonempty set of bins. -/
def binScore {X B : Type*} (bins : Finset B) (hb : bins.Nonempty) (m a : B → X → ℝ) (x : X)
    (y : B → ℝ) : ℝ :=
  bins.sup' hb fun b => |y b - m b x| / a b x

/-- **Part 1, band membership.** With every fitted scale positive, `s ≤ q` exactly when every bin
falls in the closed band `m_b(X) ± q·a_b(X)`. -/
theorem binScore_le_iff {X B : Type*} {bins : Finset B} (hb : bins.Nonempty) {m a : B → X → ℝ}
    {x : X} (ha : ∀ b ∈ bins, 0 < a b x) (y : B → ℝ) (q : ℝ) :
    binScore bins hb m a x y ≤ q ↔
      ∀ b ∈ bins, y b ∈ Set.Icc (m b x - q * a b x) (m b x + q * a b x) := by
  unfold binScore
  rw [Finset.sup'_le_iff]
  exact forall₂_congr fun b hb' => TimeFrequency.Crossing.band_iff (ha b hb')

variable {ι : Type*} [DecidableEq ι]

/-- The values among the calibration scores with at least `i` scores at most themselves. -/
def candidates (D : Finset ι) (r : ι → ℝ) (i : ℕ) : Finset ℝ :=
  (D.image r).filter fun v => i ≤ #(D.filter fun j => r j ≤ v)

omit [DecidableEq ι] in
theorem candidates_nonempty {D : Finset ι} (hD : D.Nonempty) (r : ι → ℝ) {i : ℕ} (hi : i ≤ #D) :
    (candidates D r i).Nonempty := by
  obtain ⟨j0, hj0, hmax⟩ := D.exists_max_image r hD
  refine ⟨r j0, mem_filter.2 ⟨mem_image_of_mem r hj0, ?_⟩⟩
  rw [filter_true_of_mem fun j hj => hmax j hj]
  exact hi

/-- **The calibration order statistic** `i`, counted from one, ties repeated: the least
calibration score with at least `i` calibration scores at most it. -/
def orderStat (D : Finset ι) (r : ι → ℝ) (i : ℕ) (h : (candidates D r i).Nonempty) : ℝ :=
  (candidates D r i).min' h

omit [DecidableEq ι] in
/-- `x` is at most the `i`-th order statistic exactly when fewer than `i` scores lie below `x`. -/
theorem le_orderStat_iff {D : Finset ι} {r : ι → ℝ} {i : ℕ} (hi : 1 ≤ i)
    (h : (candidates D r i).Nonempty) (x : ℝ) :
    x ≤ orderStat D r i h ↔ #(D.filter fun j => r j < x) < i := by
  constructor
  · intro hx
    by_contra hcount
    push Not at hcount
    have hS : (D.filter fun j => r j < x).Nonempty := by
      rw [← card_pos]
      omega
    obtain ⟨j1, hj1, hmax⟩ := (D.filter fun j => r j < x).exists_max_image r hS
    have hj1' := mem_filter.1 hj1
    have hcand : r j1 ∈ candidates D r i := by
      refine mem_filter.2 ⟨mem_image_of_mem r hj1'.1, le_trans hcount (card_le_card ?_)⟩
      intro j hj
      have hj' := mem_filter.1 hj
      exact mem_filter.2 ⟨hj'.1, hmax j hj⟩
    have := (candidates D r i).min'_le _ hcand
    unfold orderStat at hx
    linarith [hj1'.2]
  · intro hcount
    by_contra hx
    push Not at hx
    have hmem := (candidates D r i).min'_mem h
    have hc := (mem_filter.1 hmem).2
    have hsub : (D.filter fun j => r j ≤ (candidates D r i).min' h) ⊆
        D.filter fun j => r j < x := by
      intro j hj
      have hj' := mem_filter.1 hj
      exact mem_filter.2 ⟨hj'.1, lt_of_le_of_lt hj'.2 hx⟩
    have := card_le_card hsub
    omega

omit [DecidableEq ι] in
/-- The repository's rule at `k = 0` accepts every candidate: the full space. -/
theorem accepts_zero {C : Finset ι} {t : ι} (ht : t ∈ C) (s : ι → ℝ) :
    Conformal.Accepts 0 C s t :=
  card_pos.2 ⟨t, mem_filter.2 ⟨ht, le_rfl⟩⟩

/-- **Part 1, the order statistic.** With calibration units `D`, the new unit `t ∉ D`, nonconformity
`r` and `k ≤ |D|`, the repository's rule on `−r` accepts `t` exactly when `r t` is at most the
calibration order statistic `|D| + 1 − k`, counted from one. Ties count for `t`. At `k = 0` the
order statistic `|D| + 1` does not exist and `accepts_zero` gives the full space. -/
theorem accepts_iff_orderStat {D : Finset ι} {t : ι} (htD : t ∉ D) (r : ι → ℝ) {k : ℕ}
    (hkD : k ≤ #D) (h : (candidates D r (#D + 1 - k)).Nonempty) :
    Conformal.Accepts k (insert t D) (fun j => -r j) t ↔ r t ≤ orderStat D r (#D + 1 - k) h := by
  rw [le_orderStat_iff (by omega)]
  have hsplit : #(D.filter fun j => r j < r t) + #(D.filter fun j => ¬ r j < r t) = #D :=
    card_filter_add_card_filter_not _
  have hrank : Conformal.rankLe (insert t D) (fun j => -r j) t =
      #(D.filter fun j => ¬ r j < r t) + 1 := by
    unfold Conformal.rankLe
    rw [filter_insert, if_pos le_rfl, card_insert_of_notMem (fun h => htD (mem_filter.1 h).1)]
    congr 2
    ext j
    simp only [mem_filter, neg_le_neg_iff, not_lt]
  unfold Conformal.Accepts
  rw [hrank]
  omega

/-! ### The invariant-law averaging lift -/

section Lift

variable {E G : Type*} [MeasurableSpace E] {μ : Measure E} {Pm : Finset G} {φ : G → E → E}

/-- An integrable quantity read through a law-preserving map stays integrable. -/
theorem orbit_comp_integrable (hφ : ∀ σ ∈ Pm, Measurable (φ σ))
    (hinv : ∀ σ ∈ Pm, μ.map (φ σ) = μ) {g : E → ℝ} (hg : Integrable g μ) {σ : G} (hσ : σ ∈ Pm) :
    Integrable (fun x => g (φ σ x)) μ := by
  have h : Integrable g (μ.map (φ σ)) := by rw [hinv σ hσ]; exact hg
  exact (integrable_map_measure h.aestronglyMeasurable (hφ σ hσ).aemeasurable).1 h

/-- **The invariant-law averaging lift.** For a finite family of measurable maps `φ σ`, each
preserving the law `μ`, an integrable `g` has `|Pm|·∫ g = ∫ Σ_σ g ∘ φ σ`. -/
theorem card_mul_integral_orbit (hφ : ∀ σ ∈ Pm, Measurable (φ σ))
    (hinv : ∀ σ ∈ Pm, μ.map (φ σ) = μ) {g : E → ℝ} (hg : Integrable g μ) :
    (Pm.card : ℝ) * ∫ x, g x ∂μ = ∫ x, ∑ σ ∈ Pm, g (φ σ x) ∂μ := by
  have hshift : ∀ σ ∈ Pm, ∫ x, g (φ σ x) ∂μ = ∫ x, g x ∂μ := fun σ hσ => by
    have h : AEStronglyMeasurable g (μ.map (φ σ)) := by
      rw [hinv σ hσ]; exact hg.aestronglyMeasurable
    rw [← integral_map (hφ σ hσ).aemeasurable h, hinv σ hσ]
  rw [integral_finsetSum _ fun σ hσ => orbit_comp_integrable hφ hinv hg hσ,
    sum_congr rfl hshift, sum_const, nsmul_eq_mul]

/-- **The lift, comparing two quantities.** Orbit sums of `g` at most `c` times those of `h`
everywhere give `∫ g ≤ c·∫ h`. -/
theorem integral_le_mul_of_orbit (hPm : Pm.Nonempty) (hφ : ∀ σ ∈ Pm, Measurable (φ σ))
    (hinv : ∀ σ ∈ Pm, μ.map (φ σ) = μ) {g h : E → ℝ} (hg : Integrable g μ)
    (hh : Integrable h μ) {c : ℝ}
    (hpt : ∀ x, ∑ σ ∈ Pm, g (φ σ x) ≤ c * ∑ σ ∈ Pm, h (φ σ x)) :
    ∫ x, g x ∂μ ≤ c * ∫ x, h x ∂μ := by
  have hN : (0 : ℝ) < Pm.card := by exact_mod_cast hPm.card_pos
  have hle := integral_mono (integrable_finsetSum _ fun σ hσ => orbit_comp_integrable hφ hinv hg hσ)
    ((integrable_finsetSum _ fun σ hσ => orbit_comp_integrable hφ hinv hh hσ).const_mul c) hpt
  rw [integral_const_mul, ← card_mul_integral_orbit hφ hinv hg,
    ← card_mul_integral_orbit hφ hinv hh] at hle
  nlinarith

/-- The lift, upper bound: an orbit sum at most `c·|Pm|` everywhere gives `∫ g ≤ c`. -/
theorem integral_le_of_orbit [IsProbabilityMeasure μ] (hPm : Pm.Nonempty)
    (hφ : ∀ σ ∈ Pm, Measurable (φ σ)) (hinv : ∀ σ ∈ Pm, μ.map (φ σ) = μ) {g : E → ℝ}
    (hg : Integrable g μ) {c : ℝ} (hpt : ∀ x, ∑ σ ∈ Pm, g (φ σ x) ≤ c * Pm.card) :
    ∫ x, g x ∂μ ≤ c := by
  have h := integral_le_mul_of_orbit hPm hφ hinv hg (integrable_const (1 : ℝ)) (c := c)
    fun x => by rw [sum_const, nsmul_eq_mul, mul_one]; exact hpt x
  simpa using h

/-- The lift, lower bound: an orbit sum at least `c·|Pm|` everywhere gives `c ≤ ∫ g`. -/
theorem le_integral_of_orbit [IsProbabilityMeasure μ] (hPm : Pm.Nonempty)
    (hφ : ∀ σ ∈ Pm, Measurable (φ σ)) (hinv : ∀ σ ∈ Pm, μ.map (φ σ) = μ) {g : E → ℝ}
    (hg : Integrable g μ) {c : ℝ} (hpt : ∀ x, c * Pm.card ≤ ∑ σ ∈ Pm, g (φ σ x)) :
    c ≤ ∫ x, g x ∂μ := by
  have h := integral_le_mul_of_orbit hPm hφ hinv (integrable_const c) hg (c := 1)
    fun x => by rw [sum_const, nsmul_eq_mul, one_mul, mul_comm]; exact hpt x
  simpa using h

end Lift

/-! ### Part 2: the lift to the sampling law, with a random frozen fit -/

/-- **Part 2, the lift.** A law `μ` on (fit, data set) invariant under every permutation of the
units of `C` that fixes the fit, an equivariant score for every fit and a measurable acceptance
event: the test unit is accepted with probability at least `1 − k/|C|`. -/
theorem coverage_law_fit {W Z α : Type*} [Fintype ι] [MeasurableSpace W] [MeasurableSpace Z]
    [LinearOrder α] {μ : Measure (W × (ι → Z))} [IsProbabilityMeasure μ] {C : Finset ι} {t : ι}
    (ht : t ∈ C) {S : W → (ι → Z) → ι → α} (hS : ∀ w, Conformal.Equivariant C (S w)) (k : ℕ)
    (hinv : ∀ σ ∈ Conformal.permsOn C, μ.map (fun p : W × (ι → Z) => (p.1, p.2 ∘ σ)) = μ)
    (hmeas : MeasurableSet {p : W × (ι → Z) | Conformal.Accepts k C (S p.1 p.2) t}) :
    1 - (k : ℝ) / C.card ≤ μ.real {p | Conformal.Accepts k C (S p.1 p.2) t} := by
  classical
  set A := {p : W × (ι → Z) | Conformal.Accepts k C (S p.1 p.2) t} with hAdef
  have hPm : (Conformal.permsOn C).Nonempty := ⟨1, Conformal.one_mem_permsOn C⟩
  have hN : (0 : ℝ) < (Conformal.permsOn C).card := by exact_mod_cast hPm.card_pos
  have hφ : ∀ σ ∈ Conformal.permsOn C, Measurable fun p : W × (ι → Z) => (p.1, p.2 ∘ σ) :=
    fun σ _ => measurable_fst.prodMk ((measurable_pi_lambda _ fun i =>
      measurable_pi_apply (σ i)).comp measurable_snd)
  rw [← integral_indicator_one hmeas]
  refine le_integral_of_orbit hPm hφ hinv ((integrable_const (1 : ℝ)).indicator hmeas)
    fun p => ?_
  have hc := Conformal.coverage_orderings ht (hS p.1) p.2 k
  rw [le_div_iff₀ hN] at hc
  have e : (((Conformal.permsOn C).filter fun σ : Equiv.Perm ι =>
      Conformal.Accepts k C (S p.1 (p.2 ∘ σ)) t).card : ℝ) =
      ∑ σ ∈ Conformal.permsOn C, A.indicator 1 (p.1, p.2 ∘ σ) := by
    rw [card_filter, Nat.cast_sum]
    refine sum_congr rfl fun σ _ => ?_
    by_cases h : Conformal.Accepts k C (S p.1 (p.2 ∘ σ)) t
    · simp [Set.indicator, hAdef, h]
    · simp [Set.indicator, hAdef, h]
  exact hc.trans_eq e

omit [DecidableEq ι] in
/-- A random fit independent of i.i.d. units: the law is invariant under every permutation of the
units, the fit held. -/
theorem fit_iid_invariant {W Z : Type*} [Fintype ι] [MeasurableSpace W] [MeasurableSpace Z]
    (ρ : Measure W) [IsProbabilityMeasure ρ] (ν : Measure Z) [IsProbabilityMeasure ν]
    (σ : Equiv.Perm ι) :
    (ρ.prod (Measure.pi fun _ : ι => ν)).map (fun p : W × (ι → Z) => (p.1, p.2 ∘ σ)) =
      ρ.prod (Measure.pi fun _ : ι => ν) := by
  have hσ : Measurable fun z : ι → Z => z ∘ σ :=
    measurable_pi_lambda _ fun i => measurable_pi_apply (σ i)
  have e : (fun p : W × (ι → Z) => (p.1, p.2 ∘ σ)) = Prod.map id fun z : ι → Z => z ∘ σ := rfl
  rw [e, ← Measure.map_prod_map _ _ measurable_id hσ, Measure.map_id,
    TimeFrequency.Crossing.iid_invariant ν σ]

/-- **Part 2, witness with a random fit.** A fit drawn from `ρ`, independent of i.i.d. units, and
any equivariant score with measurable acceptance: coverage at least `1 − k/|C|`. -/
theorem coverage_fit_iid {W Z α : Type*} [Fintype ι] [MeasurableSpace W] [MeasurableSpace Z]
    [LinearOrder α] (ρ : Measure W) [IsProbabilityMeasure ρ] (ν : Measure Z)
    [IsProbabilityMeasure ν] {C : Finset ι} {t : ι} (ht : t ∈ C) {S : W → (ι → Z) → ι → α}
    (hS : ∀ w, Conformal.Equivariant C (S w)) (k : ℕ)
    (hmeas : MeasurableSet {p : W × (ι → Z) | Conformal.Accepts k C (S p.1 p.2) t}) :
    1 - (k : ℝ) / C.card ≤
      (ρ.prod (Measure.pi fun _ : ι => ν)).real {p | Conformal.Accepts k C (S p.1 p.2) t} :=
  coverage_law_fit ht hS k (fun σ _ => fit_iid_invariant ρ ν σ) hmeas

/-! ### Part 3: the covered events -/

/-- **Part 3.** The conversation's score is the largest turn score over its evaluated turns; it is
at most `q` exactly when every evaluated turn has every bin in its band, whatever the dependence
among turns. A sampled turn's score covers that turn's bins. -/
theorem simultaneous_iff {X B T : Type*} {bins : Finset B} (hb : bins.Nonempty)
    {m a : B → X → ℝ} {turns : Finset T} (hT : turns.Nonempty) (x : T → X) (y : T → B → ℝ)
    (ha : ∀ τ ∈ turns, ∀ b ∈ bins, 0 < a b (x τ)) (q : ℝ) :
    turns.sup' hT (fun τ => binScore bins hb m a (x τ) (y τ)) ≤ q ↔
      ∀ τ ∈ turns, ∀ b ∈ bins,
        y τ b ∈ Set.Icc (m b (x τ) - q * a b (x τ)) (m b (x τ) + q * a b (x τ)) := by
  rw [Finset.sup'_le_iff]
  exact forall₂_congr fun τ hτ => binScore_le_iff hb (ha τ hτ) (y τ) q

/-! ### Part 4: frame-level calibration refuted by duplication -/

/-- The frame scores of the duplication witness, negated for the repository's rule: the 20
calibration frames all carry the calibration conversation's bit `b.1`, the test frame (index 20)
carries the new conversation's bit `b.2`. -/
def dupScore (b : Bool × Bool) (j : Fin 21) : ℝ :=
  -(if j = Fin.last 20 then (if b.2 then 1 else 0) else (if b.1 then 1 else 0))

theorem dup_rank (b : Bool × Bool) :
    Conformal.rankLe univ (dupScore b) (Fin.last 20) =
      if b.2 = true ∧ b.1 = false then 1 else 21 := by
  rcases b with ⟨b1, b2⟩
  unfold Conformal.rankLe
  have hl : (Fin.last 20 : Fin 21) = 20 := rfl
  cases b1 <;> cases b2
  · rw [filter_true_of_mem fun j _ => by simp [dupScore]]
    simp
  · have e : (univ.filter fun j : Fin 21 => dupScore (false, true) j ≤ dupScore (false, true)
        (Fin.last 20)) = {Fin.last 20} := by
      ext j
      by_cases hj : j = (20 : Fin 21)
      · simp [hj, hl]
      · simp [dupScore, hl, hj]
    rw [e]
    simp
  · rw [filter_true_of_mem fun j _ => by
      by_cases hj : j = (20 : Fin 21) <;> simp [dupScore, hl, hj]]
    simp
  · rw [filter_true_of_mem fun j _ => by
      by_cases hj : j = (20 : Fin 21) <;> simp [dupScore, hl, hj]]
    simp

/-- The rule at `k = ⌊0.05·21⌋ = 1` refuses the test frame exactly when the calibration bit is `0`
and the new bit is `1`. -/
theorem dup_accepts_iff (b : Bool × Bool) :
    Conformal.Accepts 1 univ (dupScore b) (Fin.last 20) ↔ ¬ (b.2 = true ∧ b.1 = false) := by
  unfold Conformal.Accepts
  rw [dup_rank]
  split_ifs with h <;> simp [h]

/-- **Part 4.** With fair independent bits, the frame-level rule fails with probability `1/4`,
above the `1/21` its rank bound would promise, at `k = ⌊0.05·21⌋ = 1`. -/
theorem dup_failure :
    (uniformOn (Set.univ : Set (Bool × Bool))).real
        {b | ¬ Conformal.Accepts 1 univ (dupScore b) (Fin.last 20)} = 1 / 4 ∧
      (21 : ℕ) / 20 = 1 ∧ (1 : ℝ) / 21 < 1 / 4 := by
  refine ⟨?_, by norm_num, by norm_num⟩
  have e : {b : Bool × Bool | ¬ Conformal.Accepts 1 univ (dupScore b) (Fin.last 20)} =
      {(false, true)} := by
    ext b
    rcases b with ⟨b1, b2⟩
    simp only [Set.mem_setOf_eq, dup_accepts_iff, not_not, Set.mem_singleton_iff, Prod.mk.injEq]
    constructor
    · rintro ⟨h2, h1⟩
      exact ⟨h1, h2⟩
    · rintro ⟨h1, h2⟩
      exact ⟨h2, h1⟩
  rw [e, measureReal_def, uniformOn_univ, Measure.count_singleton]
  simp

/-- **Part 4, the group rank.** With `G = 1` calibration conversation, `k = ⌊0.05·2⌋ = 0` and the
set is the whole space. -/
theorem group_whole_space (s : Fin 2 → ℝ) :
    (2 : ℕ) / 20 = 0 ∧ Conformal.Accepts ((2 : ℕ) / 20) univ s 1 := by
  refine ⟨by norm_num, ?_⟩
  norm_num
  exact accepts_zero (mem_univ 1) s

/-- **Part 4.** `G = 19` is the first count allowing an exclusion at `α = 0.05`:
`⌊0.05·(G + 1)⌋ = 0` for `G < 19` and `1` at `G = 19`. -/
theorem first_exclusion : (∀ G < 19, (G + 1) / 20 = 0) ∧ (19 + 1) / 20 = 1 := by
  refine ⟨fun G hG => ?_, by norm_num⟩
  omega

#print axioms binScore_le_iff
#print axioms le_orderStat_iff
#print axioms accepts_iff_orderStat
#print axioms accepts_zero
#print axioms card_mul_integral_orbit
#print axioms integral_le_mul_of_orbit
#print axioms integral_le_of_orbit
#print axioms le_integral_of_orbit
#print axioms coverage_law_fit
#print axioms fit_iid_invariant
#print axioms coverage_fit_iid
#print axioms simultaneous_iff
#print axioms dup_rank
#print axioms dup_failure
#print axioms group_whole_space
#print axioms first_exclusion

end

end TimeFrequency.ConformalAudio
