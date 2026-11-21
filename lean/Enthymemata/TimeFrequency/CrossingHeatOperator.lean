import Mathlib.Analysis.Normed.Algebra.MatrixExponential
import Mathlib.Analysis.SpecialFunctions.Exponential
import Mathlib.LinearAlgebra.Matrix.Notation

/-! # Spectral resolution of the three-vertex reduced star before GP conditioning -/

namespace TimeFrequency.Crossing
open Matrix NormedSpace
open scoped Matrix.Norms.Operator
noncomputable section

abbrev StarMatrix := Matrix (Fin 3) (Fin 3) ℝ

def lap (c g : ℝ) : StarMatrix :=
  !![2*c+g, -(c+g), -c; -(c+g), c+g, 0; -c, 0, c]

def constProj : StarMatrix := fun _ _ ↦ 1/3
def gap (c g : ℝ) := Real.sqrt (c^2+c*g+g^2)
def slow (c g : ℝ) := 2*c+g-gap c g
def fast (c g : ℝ) := 2*c+g+gap c g

def fastProj (c g d : ℝ) : StarMatrix :=
  (2*d)⁻¹ • (lap c g - (2*c+g-d) • (1-constProj))
def slowProj (c g d : ℝ) : StarMatrix := 1-constProj-fastProj c g d

def spectralKernel (c g d E F : ℝ) := constProj + E • slowProj c g d + F • fastProj c g d
def heat (c g t : ℝ) : StarMatrix := NormedSpace.exp ((-t) • lap c g)

theorem gap_pos {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) : 0 < gap c g := by
  unfold gap
  positivity

theorem gap_sq {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) : (gap c g)^2 = c^2+c*g+g^2 :=
  Real.sq_sqrt (by positivity)

theorem eigen_rates {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) :
    0 < slow c g ∧ slow c g < fast c g := by
  have hd := gap_pos hc hg
  have h := gap_sq hc hg
  unfold slow fast
  constructor
  · by_contra! hn
    nlinarith [mul_nonneg (by linarith : 0 ≤ gap c g - (2*c+g))
      (by linarith : 0 ≤ gap c g + (2*c+g)),
      sq_pos_of_pos hc, mul_nonneg hc.le hg]
  · linarith

/-- Expand an entry of these explicit 3-by-3 matrices. -/
macro "star_entries" : tactic => `(tactic|
  simp [spectralKernel, slowProj, fastProj, lap, constProj, Matrix.mul_apply,
    Matrix.one_apply, Fin.sum_univ_succ, Matrix.cons_val_two, Matrix.vecHead, Matrix.vecTail])

private theorem projector_relations (c g d : ℝ) (hd : d ≠ 0)
    (hs : d ^ 2 = c ^ 2 + c * g + g ^ 2) :
    lap c g * constProj = 0 ∧
    lap c g * slowProj c g d = (2*c+g-d) • slowProj c g d ∧
    lap c g * fastProj c g d = (2*c+g+d) • fastProj c g d := by
  refine ⟨?_, ?_, ?_⟩ <;> ext i j <;> fin_cases i <;> fin_cases j <;> star_entries <;>
    field_simp <;> ring_nf <;> simp only [hs] <;> ring

/-- Exponentiation preserves a matrix intertwiner into a scalar eigenspace. -/
private theorem exp_on (A P : StarMatrix) (t l : ℝ) (h : A * P = l • P) :
    NormedSpace.exp ((-t) • A) * P = Real.exp (-t*l) • P := by
  have he : SemiconjBy P (algebraMap ℝ StarMatrix (-t*l)) ((-t) • A) := by
    change P * _ = _ * P
    rw [Algebra.algebraMap_eq_smul_one, Matrix.mul_smul, Matrix.mul_one, Matrix.smul_mul,
      h, smul_smul]
  have e := he.exp_right
  change P * NormedSpace.exp (algebraMap ℝ StarMatrix (-t*l)) = _ at e
  have scalar : NormedSpace.exp (algebraMap ℝ StarMatrix (-t*l)) =
      algebraMap ℝ StarMatrix (Real.exp (-t*l)) := by
    rw [Real.exp_eq_exp_ℝ]
    exact (NormedSpace.map_exp (algebraMap ℝ StarMatrix) (continuous_algebraMap _ _) (-t*l)).symm
  rw [scalar, Algebra.algebraMap_eq_smul_one, Matrix.mul_smul, Matrix.mul_one] at e
  exact e.symm

theorem heat_spectral {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) (t : ℝ) :
    heat c g t = spectralKernel c g (gap c g)
      (Real.exp (-t*slow c g)) (Real.exp (-t*fast c g)) := by
  let d := gap c g
  obtain ⟨h₀,h₁,h₂⟩ := projector_relations c g d (gap_pos hc hg).ne' (gap_sq hc hg)
  have hI : constProj + slowProj c g d + fastProj c g d = 1 := by unfold slowProj; abel
  have hconst := exp_on (lap c g) constProj t 0 (by simpa using h₀)
  simp only [mul_zero, Real.exp_zero, one_smul] at hconst
  unfold heat
  conv_lhs => rw [← Matrix.mul_one (NormedSpace.exp _), ← hI, Matrix.mul_add, Matrix.mul_add]
  rw [hconst, exp_on _ _ t _ h₁, exp_on _ _ t _ h₂]
  rfl

def fastQuery (c g d : ℝ) := (2*c+g+2*d)/(6*d)

def anchorMinor (K : StarMatrix) (η : ℝ) :=
  (K 1 1 + η)*(K 2 2 + η)-K 1 2 * K 2 1

def minorValue (f E F η : ℝ) :=
  E*F/3 + E*f + F*(2/3-f) + η*(2/3 + E*(1-(2/3-f)) + F*(1-f)) + η^2

theorem spectral_entries (c g d E F : ℝ) (hd : d ≠ 0) (hs : d ^ 2 = c ^ 2 + c * g + g ^ 2) :
    let K := spectralKernel c g d E F
    K 0 1 - K 0 2 = g*(E-F)/(2*d) ∧
    K 0 1 + K 1 1 + K 1 2 = 1 ∧ K 0 2 + K 2 1 + K 2 2 = 1 ∧
    K 1 2 = K 2 1 ∧ fastProj c g d 0 0 = fastQuery c g d ∧
    ∀ η, anchorMinor K η = minorValue (fastQuery c g d) E F η := by
  dsimp only
  refine ⟨?_,?_,?_,?_,?_,?_⟩
  all_goals try intro η
  all_goals try simp only [anchorMinor, minorValue, fastQuery]
  all_goals star_entries <;> field_simp <;> ring_nf <;> simp only [hs] <;> ring

theorem projector_bounds {c g : ℝ} (hc : 0 < c) (hg : 0 ≤ g) :
    0 < fastQuery c g (gap c g) ∧ fastQuery c g (gap c g) ≤ 2/3 := by
  have hd := gap_pos hc hg
  have hs := gap_sq hc hg
  constructor
  · unfold fastQuery
    positivity
  · apply (div_le_iff₀ (by positivity : 0 < 6*gap c g)).mpr
    by_contra! h
    nlinarith [mul_pos (by linarith : 0 < 2*c+g-2*gap c g)
      (by linarith : 0 < 2*c+g+2*gap c g), sq_nonneg g]

#print axioms gap_pos
#print axioms gap_sq
#print axioms eigen_rates
#print axioms heat_spectral
#print axioms spectral_entries
#print axioms projector_bounds

end
end TimeFrequency.Crossing
