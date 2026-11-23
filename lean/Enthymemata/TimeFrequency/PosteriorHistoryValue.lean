import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fin.Tuple.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Order.Interval.Set.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# What is the value of hearing one more crossing before choosing a history weight? (slice 8)

At a fixed acoustic gap, `Z = RY ∈ {−1, 1}`. A predictive model with initial mean `a₀ ∈ [−1, 1]`
and evidence weight `κ > 0` issues `P(Z_{n+1} = 1) = (1 + aₙ)/2` and updates
`a_{n+1} = ((κ + n)aₙ + Z_{n+1})/(κ + n + 1)`.

* `postMean_closed`: `aₙ = (κa₀ + Σᵢ Zᵢ)/(κ + n)`; `postMean_mem`: `aₙ ∈ [−1, 1]`.
* `prefixLaw`: the law of the first `n` signs, built from the issued probabilities.
  `prefixLaw_snoc`, `sum_prefixLaw`: it is consistent and has mass one. `martingale_step`: under it
  `𝔼[a_{n+1} | Z₁, …, Zₙ] = aₙ`, the bounded martingale.
* `decision_values`: at `a₀ = 1/25` both teachers (`κ = 5`, `κ = 50`) issue `13/25`; zero strength
  is optimal before the next crossing; one more crossing moves `κ = 5` to `1/5` or `−2/15` and
  `κ = 50` to `1/17` or `1/51`; the ex ante value of adapting once is `13/625` and `0`.
-/

open Finset

namespace TimeFrequency.Crossing

noncomputable section

/-- The predictive mean: `a₀`, then `a_{n+1} = ((κ + n)aₙ + Z_{n+1})/(κ + n + 1)`, with `Z_{n+1}`
the sequence's entry `z n`. -/
def postMean (κ a0 : ℝ) (z : ℕ → ℝ) : ℕ → ℝ
  | 0 => a0
  | n + 1 => ((κ + n) * postMean κ a0 z n + z n) / (κ + n + 1)

variable {κ a0 : ℝ}

/-- **Slice 8, part 1, the running sum.** `aₙ = (κa₀ + Σ_{i<n} Zᵢ)/(κ + n)`. -/
theorem postMean_closed (hκ : 0 < κ) (z : ℕ → ℝ) (n : ℕ) :
    postMean κ a0 z n = (κ * a0 + ∑ i ∈ range n, z i) / (κ + n) := by
  induction n with
  | zero => simp [postMean]; field_simp
  | succ n ih =>
    have h1 : (κ + n) ≠ 0 := by positivity
    have h2 : (κ + n + 1) ≠ 0 := by positivity
    change ((κ + n) * postMean κ a0 z n + z n) / (κ + n + 1) = _
    rw [ih, sum_range_succ]
    push_cast
    field_simp
    ring

/-- The predictive mean stays in `[−1, 1]`. -/
theorem postMean_mem (hκ : 0 < κ) (ha : a0 ∈ Set.Icc (-1 : ℝ) 1) {z : ℕ → ℝ}
    (hz : ∀ i, z i ∈ Set.Icc (-1 : ℝ) 1) (n : ℕ) : postMean κ a0 z n ∈ Set.Icc (-1 : ℝ) 1 := by
  rw [postMean_closed hκ]
  have hpos : (0 : ℝ) < κ + n := by positivity
  have hs1 : ∑ i ∈ range n, z i ≤ n := by
    calc ∑ i ∈ range n, z i ≤ ∑ _i ∈ range n, (1 : ℝ) := sum_le_sum fun i _ => (hz i).2
      _ = n := by simp
  have hs2 : -(n : ℝ) ≤ ∑ i ∈ range n, z i := by
    calc -(n : ℝ) = ∑ _i ∈ range n, (-1 : ℝ) := by simp
      _ ≤ ∑ i ∈ range n, z i := sum_le_sum fun i _ => (hz i).1
  obtain ⟨ha1, ha2⟩ := ha
  constructor
  · rw [le_div_iff₀ hpos]; nlinarith
  · rw [div_le_iff₀ hpos]; nlinarith

/-- The predictive mean at `n` reads only the first `n` signs. -/
theorem postMean_congr {z z' : ℕ → ℝ} {n : ℕ} (h : ∀ i < n, z i = z' i) :
    postMean κ a0 z n = postMean κ a0 z' n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change ((κ + n) * postMean κ a0 z n + z n) / (κ + n + 1) =
      ((κ + n) * postMean κ a0 z' n + z' n) / (κ + n + 1)
    rw [ih fun i hi => h i (by omega), h n (by omega)]

/-- **Slice 8, part 1, the martingale step.** Under the issued probabilities,
`P(Z = 1)·a_{n+1}(1) + P(Z = −1)·a_{n+1}(−1) = aₙ`. -/
theorem martingale_step (hκ : 0 < κ) (a : ℝ) (n : ℕ) :
    (1 + a) / 2 * (((κ + n) * a + 1) / (κ + n + 1)) +
      (1 - a) / 2 * (((κ + n) * a + -1) / (κ + n + 1)) = a := by
  have h2 : (κ + n + 1) ≠ 0 := by positivity
  field_simp
  ring

/-- The sign sequence of a vector of agreement bits, `0` past its length. -/
def signs {n : ℕ} (b : Fin n → Bool) (i : ℕ) : ℝ :=
  if h : i < n then (if b ⟨i, h⟩ then 1 else -1) else 0

/-- The issued probability of the observed sign at step `i`: `(1 + Zᵢ·aᵢ)/2`. -/
def stepProb (κ a0 : ℝ) (z : ℕ → ℝ) (i : ℕ) : ℝ := (1 + z i * postMean κ a0 z i) / 2

/-- **The prefix law** of the first `n` signs, the product of the issued probabilities. -/
def prefixLaw (κ a0 : ℝ) (n : ℕ) (b : Fin n → Bool) : ℝ := ∏ i : Fin n, stepProb κ a0 (signs b) i

theorem signs_snoc_lt {n : ℕ} (b : Fin n → Bool) (y : Bool) {i : ℕ} (hi : i < n) :
    signs (Fin.snoc b y : Fin (n + 1) → Bool) i = signs b i := by
  have hi' : i < n + 1 := by omega
  simp only [signs, dif_pos hi, dif_pos hi']
  have e : (⟨i, hi'⟩ : Fin (n + 1)) = Fin.castSucc ⟨i, hi⟩ := rfl
  rw [e, Fin.snoc_castSucc]

theorem signs_snoc_last {n : ℕ} (b : Fin n → Bool) (y : Bool) :
    signs (Fin.snoc b y : Fin (n + 1) → Bool) n = if y then 1 else -1 := by
  simp only [signs, dif_pos (Nat.lt_succ_self n)]
  have e : (⟨n, Nat.lt_succ_self n⟩ : Fin (n + 1)) = Fin.last n := rfl
  rw [e, Fin.snoc_last]

theorem postMean_snoc {n : ℕ} (b : Fin n → Bool) (y : Bool) {i : ℕ} (hi : i ≤ n) :
    postMean κ a0 (signs (Fin.snoc b y : Fin (n + 1) → Bool)) i = postMean κ a0 (signs b) i :=
  postMean_congr fun j hj => signs_snoc_lt b y (by omega)

/-- **Slice 8, part 1, consistency.** The law of `n + 1` signs extends the law of `n`, by the issued
probability of the last sign. -/
theorem prefixLaw_snoc (n : ℕ) (b : Fin n → Bool) (y : Bool) :
    prefixLaw κ a0 (n + 1) (Fin.snoc b y) =
      prefixLaw κ a0 n b * ((1 + (if y then 1 else -1) * postMean κ a0 (signs b) n) / 2) := by
  unfold prefixLaw
  rw [Fin.prod_univ_castSucc]
  congr 1
  · refine prod_congr rfl fun i _ => ?_
    simp only [stepProb, Fin.val_castSucc]
    rw [signs_snoc_lt b y i.2, postMean_snoc b y i.2.le]
  · simp only [stepProb, Fin.val_last]
    rw [signs_snoc_last, postMean_snoc b y le_rfl]

theorem prefixLaw_nonneg (hκ : 0 < κ) (ha : a0 ∈ Set.Icc (-1 : ℝ) 1) (n : ℕ) (b : Fin n → Bool) :
    0 ≤ prefixLaw κ a0 n b := by
  refine prod_nonneg fun i _ => ?_
  have hz : ∀ j, signs b j ∈ Set.Icc (-1 : ℝ) 1 := fun j => by
    unfold signs
    split_ifs <;> norm_num
  have hm := postMean_mem hκ ha hz i
  have : |signs b i * postMean κ a0 (signs b) i| ≤ 1 := by
    rw [abs_mul]
    exact mul_le_one₀ (abs_le.2 ⟨(hz i).1, (hz i).2⟩) (abs_nonneg _) (abs_le.2 ⟨hm.1, hm.2⟩)
  unfold stepProb
  have := (abs_le.1 this).1
  linarith

/-- **Slice 8, part 1, mass one.** -/
theorem sum_prefixLaw (n : ℕ) : ∑ b : Fin n → Bool, prefixLaw κ a0 n b = 1 := by
  induction n with
  | zero => simp [prefixLaw]
  | succ n ih =>
    rw [← (Fin.snocEquiv fun _ => Bool).sum_comp, Fintype.sum_prod_type]
    simp only [Fin.snocEquiv, Equiv.coe_fn_mk]
    rw [sum_comm]
    have : ∀ b : Fin n → Bool, ∑ y : Bool, prefixLaw κ a0 (n + 1) (Fin.snoc b y) =
        prefixLaw κ a0 n b := fun b => by
      simp only [prefixLaw_snoc, Fintype.univ_bool, mem_singleton, Bool.true_eq_false,
        not_false_eq_true, sum_insert, sum_singleton, if_true, Bool.false_eq_true, if_false]
      ring
    simp only [this, ih]

/-- **Slice 8, part 1, the martingale.** Averaged against the prefix law of `n + 1` signs given the
first `n`, the predictive mean `a_{n+1}` is `aₙ`. -/
theorem martingale_prefix (hκ : 0 < κ) (n : ℕ) (b : Fin n → Bool) :
    ∑ y : Bool, prefixLaw κ a0 (n + 1) (Fin.snoc b y) *
        postMean κ a0 (signs (Fin.snoc b y : Fin (n + 1) → Bool)) (n + 1) =
      prefixLaw κ a0 n b * postMean κ a0 (signs b) n := by
  simp only [prefixLaw_snoc, Fintype.univ_bool, mem_singleton, Bool.true_eq_false,
    not_false_eq_true, sum_insert, sum_singleton, if_true, Bool.false_eq_true, if_false]
  have e : ∀ y : Bool, postMean κ a0 (signs (Fin.snoc b y : Fin (n + 1) → Bool)) (n + 1) =
      ((κ + n) * postMean κ a0 (signs b) n + (if y then 1 else -1)) / (κ + n + 1) := fun y => by
    change ((κ + n) * postMean κ a0 _ n + signs (Fin.snoc b y : Fin (n + 1) → Bool) n) /
      (κ + n + 1) = _
    rw [postMean_snoc b y le_rfl, signs_snoc_last]
  rw [e true, e false]
  simp only [if_true, Bool.false_eq_true, if_false]
  have h := martingale_step hκ (postMean κ a0 (signs b) n) n
  have h' : (1 + 1 * postMean κ a0 (signs b) n) / 2 = (1 + postMean κ a0 (signs b) n) / 2 := by
    ring
  have h'' : (1 + -1 * postMean κ a0 (signs b) n) / 2 = (1 - postMean κ a0 (signs b) n) / 2 := by
    ring
  rw [h', h'']
  calc prefixLaw κ a0 n b * ((1 + postMean κ a0 (signs b) n) / 2) *
        (((κ + n) * postMean κ a0 (signs b) n + 1) / (κ + n + 1)) +
      prefixLaw κ a0 n b * ((1 - postMean κ a0 (signs b) n) / 2) *
        (((κ + n) * postMean κ a0 (signs b) n + -1) / (κ + n + 1))
      = prefixLaw κ a0 n b * ((1 + postMean κ a0 (signs b) n) / 2 *
          (((κ + n) * postMean κ a0 (signs b) n + 1) / (κ + n + 1)) +
        (1 - postMean κ a0 (signs b) n) / 2 *
          (((κ + n) * postMean κ a0 (signs b) n + -1) / (κ + n + 1))) := by ring
    _ = prefixLaw κ a0 n b * postMean κ a0 (signs b) n := by rw [h]

/-- The expected gain of strength `s` on the next crossing when the predictive mean of `Z` is `a`:
`(1 + a)/2·(2s − s²) + (1 − a)/2·(−2s − s²) = 2sa − s²`. -/
def nextGain (a s : ℝ) : ℝ := 2 * s * a - s ^ 2

theorem nextGain_eq (a s : ℝ) :
    (1 + a) / 2 * (2 * s * 1 - s ^ 2) + (1 - a) / 2 * (2 * s * (-1) - s ^ 2) = nextGain a s := by
  unfold nextGain
  ring

/-- The ex ante value of adapting once between strength `s` and zero, against the best fixed
choice: `𝔼[max(0, gain after one crossing)] − max(0, gain now)`. -/
def adaptValue (κ a0 s : ℝ) : ℝ :=
  (1 + a0) / 2 * max 0 (nextGain (postMean κ a0 (fun _ => 1) 1) s) +
    (1 - a0) / 2 * max 0 (nextGain (postMean κ a0 (fun _ => -1) 1) s) -
    max 0 (nextGain a0 s)

/-- **Slice 8, part 2.** At `a₀ = 1/25` both teachers issue `13/25`. Before the next crossing,
zero strength beats `1/5`. One crossing moves `κ = 5` to `1/5` or `−2/15` and `κ = 50` to `1/17`
or `1/51`. The ex ante value of adapting once is `13/625` for `κ = 5` and `0` for `κ = 50`. -/
theorem decision_values :
    (1 + (1 / 25 : ℝ)) / 2 = 13 / 25 ∧
      nextGain (1 / 25) (1 / 5) < nextGain (1 / 25) 0 ∧
      postMean 5 (1 / 25) (fun _ => 1) 1 = 1 / 5 ∧
      postMean 5 (1 / 25) (fun _ => -1) 1 = -2 / 15 ∧
      postMean 50 (1 / 25) (fun _ => 1) 1 = 1 / 17 ∧
      postMean 50 (1 / 25) (fun _ => -1) 1 = 1 / 51 ∧
      0 < nextGain (1 / 5) (1 / 5) ∧ nextGain (-2 / 15) (1 / 5) < 0 ∧
      nextGain (1 / 17) (1 / 5) < 0 ∧
      adaptValue 5 (1 / 25) (1 / 5) = 13 / 625 ∧ adaptValue 50 (1 / 25) (1 / 5) = 0 := by
  have p5 : postMean 5 (1 / 25) (fun _ => 1) 1 = 1 / 5 := by norm_num [postMean]
  have m5 : postMean 5 (1 / 25) (fun _ => -1) 1 = -2 / 15 := by norm_num [postMean]
  have p50 : postMean 50 (1 / 25) (fun _ => 1) 1 = 1 / 17 := by norm_num [postMean]
  have m50 : postMean 50 (1 / 25) (fun _ => -1) 1 = 1 / 51 := by norm_num [postMean]
  refine ⟨by norm_num, by norm_num [nextGain], p5, m5, p50, m50, by norm_num [nextGain],
    by norm_num [nextGain], by norm_num [nextGain], ?_, ?_⟩
  · unfold adaptValue
    rw [p5, m5]
    norm_num [nextGain]
  · unfold adaptValue
    rw [p50, m50]
    norm_num [nextGain]

#print axioms postMean_closed
#print axioms postMean_mem
#print axioms martingale_step
#print axioms prefixLaw_snoc
#print axioms prefixLaw_nonneg
#print axioms sum_prefixLaw
#print axioms martingale_prefix
#print axioms nextGain_eq
#print axioms decision_values

end

end TimeFrequency.Crossing
