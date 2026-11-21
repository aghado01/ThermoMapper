import Mathlib.Analysis.Fourier.ZMod
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-! # Rectangular Fourier measurements of a 64-sample acoustic crossing -/

namespace TimeFrequency.Crossing
open Finset Complex
open scoped ComplexConjugate
noncomputable section

abbrev Bin := ZMod 64
abbrev Block := Bin → ℝ

def carrier (k n : Bin) : ℂ := ZMod.stdAddChar (k * n)
def tone (k n : Bin) : ℝ := (carrier k n).re

theorem tone_cos (k n : ℕ) : tone k n = Real.cos (2 * Real.pi * k * n / 64) := by
  have e := ZMod.stdAddChar_coe (N := 64) (k*n : ℤ)
  push_cast at e
  unfold tone carrier
  rw [e]
  simp [Complex.exp_re]
  congr 1
  ring

def coefficient (x : Block) (k : Bin) := (∑ n, carrier (-k) n * (x n : ℂ)) / 32
def power (x : Block) (k : Bin) := normSq (coefficient x k)

theorem coefficient_dft (x : Block) (k : Bin) :
    coefficient x k = ZMod.dft (fun n ↦ (x n : ℂ)) k / 32 := by
  simp [coefficient, ZMod.dft_apply, carrier, mul_comm k]

private theorem carrier_sum (k : Bin) :
    ∑ n, carrier k n = if k = 0 then 64 else 0 := by
  split_ifs with h
  · simp [h, carrier, ZMod.card]
  · exact AddChar.sum_eq_zero_of_ne_one (ZMod.isPrimitive_stdAddChar 64 h)

private theorem carrier_mul (k l n : Bin) :
    carrier k n * carrier l n = carrier (k+l) n := by
  simp [carrier, add_mul, AddChar.map_add_eq_mul]

private theorem two_tone (j n : Bin) : 2 * (tone j n : ℂ) = carrier j n + carrier (-j) n := by
  simp [tone, carrier, AddChar.map_neg_eq_conj, Complex.add_conj, two_mul]

theorem coefficient_tone (j k : Bin) :
    coefficient (tone j) k = (if j = k then 1 else 0) + (if -j = k then 1 else 0) := by
  have h (n : Bin) : 2 * (carrier (-k) n * (tone j n : ℂ)) =
      carrier (-k+j) n + carrier (-k + -j) n := by
    rw [mul_left_comm, two_tone, mul_add, carrier_mul, carrier_mul]
  have hs := congrArg (fun f : Bin → ℂ ↦ ∑ n, f n) (funext h)
  simp only [← mul_sum, sum_add_distrib, carrier_sum] at hs
  have eqv (v : Bin) : -k + v = 0 ↔ v = k := by rw [add_comm, ← sub_eq_add_neg, sub_eq_zero]
  simp only [eqv] at hs
  unfold coefficient
  split_ifs at * <;> linear_combination hs / 64

/-- Two equal fundamentals plus a possibly absent harmonic. -/
def mix (a b j : Bin) (γ : ℝ) (n : Bin) := tone a n + tone b n + γ * tone j n

theorem coefficient_mix (a b j k : Bin) (γ : ℝ) :
    coefficient (mix a b j γ) k =
      coefficient (tone a) k + coefficient (tone b) k + γ * coefficient (tone j) k := by
  simp [coefficient, mix, mul_add, mul_left_comm (carrier _ _) (γ : ℂ), ← mul_sum,
    sum_add_distrib]
  ring

def blockEnergy (x : Block) := (∑ n, x n ^ 2) / 64

private theorem coefficient_re (x : Block) (k : Bin) :
    (coefficient x k).re = (∑ n, x n * tone k n) / 32 := by
  simp [coefficient, carrier, tone, AddChar.map_neg_eq_conj, Complex.div_ofNat_re,
    Complex.re_sum, mul_comm]

theorem mix_energy (a b j : Bin) (γ : ℝ) :
    blockEnergy (mix a b j γ) =
      ((coefficient (mix a b j γ) a).re + (coefficient (mix a b j γ) b).re +
        γ * (coefficient (mix a b j γ) j).re) / 2 := by
  simp only [coefficient_re, blockEnergy, ← Finset.sum_add_distrib,
    ← add_div, ← mul_div_assoc]
  field_simp
  simp only [Finset.mul_sum, ← Finset.sum_add_distrib, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro n _
  unfold mix
  ring

def orientation (r : Bool) : ℝ := if r then 1 else -1

structure Available where
  oldest : Block
  previous : Block
  before : Block
  now : Block

structure Recording where
  input : Available
  withheld : Block

/-- Historical and future branches can be selected independently for the misleading-cue control. -/
def recording (past future : Bool) (γ : ℝ) : Recording where
  input := ⟨mix 5 11 (if past then 10 else 22) γ, mix 6 10 (if past then 12 else 20) γ,
    mix 7 9 0 0, mix 8 8 16 γ⟩
  withheld := mix 9 7 (if future then 18 else 14) γ

def erase (x : Recording) : Recording :=
  {x with input := {x.input with oldest := mix 5 11 0 0, previous := mix 6 10 0 0}}

def target (γ : ℝ) (x : Recording) := (power x.withheld 18 - power x.withheld 14) / γ^2

theorem common_present (r s : Bool) (γ : ℝ) (n : Bin) :
    (recording r s γ).input.before n = tone 7 n + tone 9 n ∧
    (recording r s γ).input.now n = 2 * tone 8 n + γ * tone 16 n := by
  simp [recording, mix, two_mul]

/-- Reduce the Fourier coefficients of concrete bins by the two character tests. -/
macro "bins" : tactic => `(tactic|
  (simp only [power, coefficient_mix, coefficient_tone]
   norm_num (config := { decide := true }) [Complex.normSq_ofReal, Complex.normSq_apply]))

theorem history_energy (r s : Bool) (γ : ℝ) :
    blockEnergy (recording r s γ).input.oldest = 1 + γ^2/2 ∧
    blockEnergy (recording r s γ).input.previous = 1 + γ^2/2 := by
  cases r <;> simp only [recording, Bool.false_eq_true, if_false, if_true, mix_energy,
    coefficient_mix, coefficient_tone] <;>
    norm_num (config := { decide := true }) <;> ring

theorem target_eq (r s : Bool) {γ : ℝ} (hγ : 0 < γ) :
    target γ (recording r s γ) = orientation s := by
  cases s <;> unfold target <;> simp only [recording, orientation, Bool.false_eq_true,
    if_false, if_true] <;> bins <;> field_simp

theorem erased_input (r s : Bool) (γ : ℝ) :
    (erase (recording r s γ)).input = (erase (recording true true γ)).input := rfl

#print axioms tone_cos
#print axioms coefficient_dft
#print axioms coefficient_tone
#print axioms coefficient_mix
#print axioms mix_energy
#print axioms common_present
#print axioms history_energy
#print axioms target_eq
#print axioms erased_input

end
end TimeFrequency.Crossing
