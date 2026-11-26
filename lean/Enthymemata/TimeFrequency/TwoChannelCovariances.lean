import Enthymemata.TimeFrequency.SourcesAlone
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Algebra.QuadraticDiscriminant
import Mathlib.LinearAlgebra.Matrix.Rank

/-! # Two microphones: what the covariance of a window says about two talkers

In the Stokes numbers of a Hermitian 2×2 matrix, `4·det = S0² − S1² − S2² − S3²` and positive
semidefiniteness is `S0 ≥ 0` with `S1² + S2² + S3² ≤ S0²`. A single source is a point of the unit
sphere, fixed by its direction up to a scalar. The covariance of a window of two sources orthogonal
over it is `P₁·A(a₁) + P₂·A(a₂)`, whose normalized point lies on the chord between the two source
points; the determinant of such a combination is `x·y·|det[a₁ a₂]|²`, so the only rank-one members
are the single sources. Two windows with different power ratios therefore fix both directions, and
the generalized eigenvectors of the two covariances unmix every cell. Three sources are not fixed by
three windows, and without orthogonality a covariance fixes nothing.

Attempts: for `M` microphones and `M` sources the rank of `B·diag(x)·Bᴴ` counts the sources, `M`
windows with an invertible weight matrix put each column of `B` on a line of `B′`, and a vector
orthogonal to the other columns extracts one source (`mixCov_lines`, `mixCov_eigen`); and `A(b)` is
in the real span of the `A(a_k)` exactly when `n(b)` is an affine combination of the points `n(a_k)`
(`span_iff_affine`). -/

open Matrix ComplexConjugate

open scoped ComplexOrder

namespace TimeFrequency.TwoChannelCovariances

/-- `A(a)`, with entries `a(j)·conj a(k)`. -/
def A (a : Fin 2 → ℂ) : Matrix (Fin 2) (Fin 2) ℂ := Matrix.of fun j k => a j * conj (a k)

/-- `⟨a, w⟩ = Σ conj a(j)·w(j)`. -/
def ip (a w : Fin 2 → ℂ) : ℂ := conj (a 0) * w 0 + conj (a 1) * w 1

/-- The Stokes numbers of a 2×2 matrix. -/
def S0 (H : Matrix (Fin 2) (Fin 2) ℂ) : ℝ := (H 0 0).re + (H 1 1).re
def S1 (H : Matrix (Fin 2) (Fin 2) ℂ) : ℝ := (H 0 0).re - (H 1 1).re
def S2 (H : Matrix (Fin 2) (Fin 2) ℂ) : ℝ := 2 * (H 0 1).re
def S3 (H : Matrix (Fin 2) (Fin 2) ℂ) : ℝ := 2 * (H 0 1).im

/-- The normalized point `(S1, S2, S3)/S0`. -/
noncomputable def normPt (H : Matrix (Fin 2) (Fin 2) ℂ) : Fin 3 → ℝ :=
  ![S1 H / S0 H, S2 H / S0 H, S3 H / S0 H]

/-- The squared length of a point of `ℝ³`. -/
def sq3 (x : Fin 3 → ℝ) : ℝ := x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2

theorem sq3_normPt (H : Matrix (Fin 2) (Fin 2) ℂ) :
    sq3 (normPt H) = (S1 H ^ 2 + S2 H ^ 2 + S3 H ^ 2) / S0 H ^ 2 := by
  simp only [sq3, normPt, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.head_cons, Matrix.tail_cons, div_pow]
  ring

theorem herm_diag {H : Matrix (Fin 2) (Fin 2) ℂ} (hH : H.IsHermitian) (i : Fin 2) :
    H i i = ((H i i).re : ℂ) := by
  have := hH.apply i i
  exact (Complex.conj_eq_iff_re.1 this).symm

theorem herm_off {H : Matrix (Fin 2) (Fin 2) ℂ} (hH : H.IsHermitian) : H 1 0 = conj (H 0 1) :=
  (hH.apply 1 0).symm

/-- **A Hermitian 2×2 matrix is fixed by its Stokes numbers.** -/
theorem herm_ext {H H' : Matrix (Fin 2) (Fin 2) ℂ} (hH : H.IsHermitian) (hH' : H'.IsHermitian)
    (h0 : S0 H = S0 H') (h1 : S1 H = S1 H') (h2 : S2 H = S2 H') (h3 : S3 H = S3 H') : H = H' := by
  have e00 : (H 0 0).re = (H' 0 0).re := by simp only [S0, S1] at h0 h1; linarith
  have e11 : (H 1 1).re = (H' 1 1).re := by simp only [S0, S1] at h0 h1; linarith
  have e01 : H 0 1 = H' 0 1 := by
    simp only [S2, S3] at h2 h3
    exact Complex.ext (by linarith) (by linarith)
  ext i j
  fin_cases i <;> fin_cases j
  · simp only [Fin.zero_eta, Fin.isValue]
    rw [herm_diag hH, herm_diag hH', e00]
  · exact e01
  · simp only [Fin.mk_one, Fin.zero_eta, Fin.isValue]
    rw [herm_off hH, herm_off hH', e01]
  · simp only [Fin.mk_one, Fin.isValue]
    rw [herm_diag hH 1, herm_diag hH' 1, e11]

/-! ### Part 1, first bullet: the determinant and positive semidefiniteness -/

/-- **`4·det H = S0² − S1² − S2² − S3²`** for Hermitian `H`. -/
theorem four_det {H : Matrix (Fin 2) (Fin 2) ℂ} (hH : H.IsHermitian) :
    4 * H.det = ((S0 H ^ 2 - S1 H ^ 2 - S2 H ^ 2 - S3 H ^ 2 : ℝ) : ℂ) := by
  have e0 := herm_diag hH 0
  have e1 := herm_diag hH 1
  rw [det_fin_two, herm_off hH]
  apply Complex.ext
  · rw [Complex.ofReal_re]
    simp only [S0, S1, S2, S3, Complex.mul_re, Complex.sub_re, Complex.conj_re, Complex.conj_im,
      Complex.re_ofNat, Complex.im_ofNat]
    rw [e0, e1]
    simp only [Complex.ofReal_re, Complex.ofReal_im]
    ring
  · rw [Complex.ofReal_im]
    simp only [Complex.mul_im, Complex.sub_im, Complex.conj_re, Complex.conj_im,
      Complex.re_ofNat, Complex.im_ofNat]
    rw [e0, e1]
    simp only [Complex.ofReal_re, Complex.ofReal_im]
    ring

theorem quad_re {H : Matrix (Fin 2) (Fin 2) ℂ} (hH : H.IsHermitian) (v : Fin 2 → ℂ) :
    (star v ⬝ᵥ (H *ᵥ v)).re = (H 0 0).re * ((v 0).re ^ 2 + (v 0).im ^ 2) +
      (H 1 1).re * ((v 1).re ^ 2 + (v 1).im ^ 2) +
      2 * ((v 0).re * ((H 0 1).re * (v 1).re - (H 0 1).im * (v 1).im) +
        (v 0).im * ((H 0 1).re * (v 1).im + (H 0 1).im * (v 1).re)) ∧
    (star v ⬝ᵥ (H *ᵥ v)).im = 0 := by
  have e := herm_off hH
  have d0 := herm_diag hH 0
  have d1 := herm_diag hH 1
  simp only [dotProduct, mulVec, Fin.sum_univ_two, Pi.star_apply, Complex.star_def]
  rw [e]
  conv_lhs => rw [d0, d1]
  conv_rhs => rw [d0, d1]
  constructor <;> simp [Complex.mul_re, Complex.mul_im] <;> ring

/-- **Positive semidefiniteness in Stokes numbers**: a Hermitian 2×2 matrix is positive semidefinite
exactly when `S0 ≥ 0` and `S1² + S2² + S3² ≤ S0²`. -/
theorem posSemidef_iff {H : Matrix (Fin 2) (Fin 2) ℂ} (hH : H.IsHermitian) :
    H.PosSemidef ↔ 0 ≤ S0 H ∧ S1 H ^ 2 + S2 H ^ 2 + S3 H ^ 2 ≤ S0 H ^ 2 := by
  set x := (H 0 0).re
  set y := (H 1 1).re
  set z1 := (H 0 1).re
  set z2 := (H 0 1).im
  have hS : S1 H ^ 2 + S2 H ^ 2 + S3 H ^ 2 ≤ S0 H ^ 2 ↔ z1 ^ 2 + z2 ^ 2 ≤ x * y := by
    simp only [S0, S1, S2, S3]
    constructor <;> intro h <;> nlinarith
  rw [hS, posSemidef_iff_dotProduct_mulVec]
  constructor
  · rintro ⟨-, hq⟩
    have hq' : ∀ v, 0 ≤ (star v ⬝ᵥ (H *ᵥ v)).re := fun v => (Complex.nonneg_iff.1 (hq v)).1
    have hx : 0 ≤ x := by
      have := hq' ![1, 0]
      rw [(quad_re hH _).1] at this
      simpa using this
    have hy : 0 ≤ y := by
      have := hq' ![0, 1]
      rw [(quad_re hH _).1] at this
      simpa using this
    have hdisc : discrim x (-2 * (z1 ^ 2 + z2 ^ 2)) (y * (z1 ^ 2 + z2 ^ 2)) ≤ 0 := by
      refine discrim_le_zero fun s => ?_
      have := hq' ![(s : ℂ), -conj (H 0 1)]
      rw [(quad_re hH _).1] at this
      simp at this
      nlinarith [this]
    simp only [discrim] at hdisc
    refine ⟨by simp only [S0]; linarith, ?_⟩
    by_cases hz : z1 ^ 2 + z2 ^ 2 = 0
    · rw [hz]; positivity
    · have hz' : 0 < z1 ^ 2 + z2 ^ 2 := lt_of_le_of_ne (by positivity) (Ne.symm hz)
      nlinarith
  · rintro ⟨h0, hle⟩
    have hx : 0 ≤ x := by
      by_contra hc
      push Not at hc
      have : y ≤ 0 := by nlinarith [sq_nonneg z1, sq_nonneg z2]
      simp only [S0] at h0
      linarith
    have hy : 0 ≤ y := by
      by_contra hc
      push Not at hc
      have : x ≤ 0 := by nlinarith [sq_nonneg z1, sq_nonneg z2]
      simp only [S0] at h0
      linarith
    refine ⟨hH, fun v => Complex.nonneg_iff.2 ⟨?_, (quad_re hH v).2.symm⟩⟩
    rw [(quad_re hH v).1]
    set u1 := (v 0).re
    set u2 := (v 0).im
    set w1 := (v 1).re
    set w2 := (v 1).im
    change 0 ≤ x * (u1 ^ 2 + u2 ^ 2) + y * (w1 ^ 2 + w2 ^ 2) +
      2 * (u1 * (z1 * w1 - z2 * w2) + u2 * (z1 * w2 + z2 * w1))
    rcases eq_or_lt_of_le hx with hx0 | hxp
    · have hz1 : z1 = 0 := by nlinarith [sq_nonneg z1, sq_nonneg z2]
      have hz2 : z2 = 0 := by nlinarith [sq_nonneg z1, sq_nonneg z2]
      rw [← hx0, hz1, hz2]
      nlinarith [sq_nonneg w1, sq_nonneg w2]
    · have key : x * (x * (u1 ^ 2 + u2 ^ 2) + y * (w1 ^ 2 + w2 ^ 2) +
          2 * (u1 * (z1 * w1 - z2 * w2) + u2 * (z1 * w2 + z2 * w1))) =
          (x * u1 + z1 * w1 - z2 * w2) ^ 2 + (x * u2 + z1 * w2 + z2 * w1) ^ 2 +
            (x * y - z1 ^ 2 - z2 ^ 2) * (w1 ^ 2 + w2 ^ 2) := by ring
      have hrhs : 0 ≤ (x * u1 + z1 * w1 - z2 * w2) ^ 2 + (x * u2 + z1 * w2 + z2 * w1) ^ 2 +
          (x * y - z1 ^ 2 - z2 ^ 2) * (w1 ^ 2 + w2 ^ 2) := by
        have : 0 ≤ x * y - z1 ^ 2 - z2 ^ 2 := by linarith
        positivity
      by_contra hc
      push Not at hc
      nlinarith

/-! ### Single sources: points of the unit sphere -/

/-- The squared norm `|a|² = |a(1)|² + |a(2)|²`. -/
noncomputable def nsq (a : Fin 2 → ℂ) : ℝ := ‖a 0‖ ^ 2 + ‖a 1‖ ^ 2

theorem A_isHermitian (a : Fin 2 → ℂ) : (A a).IsHermitian := by
  ext i j
  simp [A, mul_comm]

theorem stokes_A (a : Fin 2 → ℂ) :
    S0 (A a) = (a 0).re ^ 2 + (a 0).im ^ 2 + ((a 1).re ^ 2 + (a 1).im ^ 2) ∧
    S1 (A a) = (a 0).re ^ 2 + (a 0).im ^ 2 - ((a 1).re ^ 2 + (a 1).im ^ 2) ∧
    S2 (A a) = 2 * ((a 0).re * (a 1).re + (a 0).im * (a 1).im) ∧
    S3 (A a) = 2 * ((a 0).im * (a 1).re - (a 0).re * (a 1).im) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [S0, S1, S2, S3, A, Complex.mul_re, Complex.mul_im] <;> ring

theorem S0_A (a : Fin 2 → ℂ) : S0 (A a) = nsq a := by
  rw [(stokes_A a).1, nsq, Complex.sq_norm, Complex.sq_norm, Complex.normSq_apply,
    Complex.normSq_apply]
  ring

theorem nsq_pos {a : Fin 2 → ℂ} (ha : a ≠ 0) : 0 < nsq a := by
  have : a 0 ≠ 0 ∨ a 1 ≠ 0 := by
    by_contra h
    push Not at h
    exact ha (funext fun i => by fin_cases i <;> simp [h.1, h.2])
  unfold nsq
  rcases this with h | h
  · have := norm_pos_iff.2 h; positivity
  · have := norm_pos_iff.2 h; positivity

/-- **A single source is a point of the unit sphere.** -/
theorem sq3_normPt_A {a : Fin 2 → ℂ} (ha : a ≠ 0) : sq3 (normPt (A a)) = 1 := by
  rw [sq3_normPt]
  have h0 := S0_A a
  have hpos := nsq_pos ha
  obtain ⟨e0, e1, e2, e3⟩ := stokes_A a
  rw [div_eq_one_iff_eq (by rw [h0]; positivity), e0, e1, e2, e3]
  ring

theorem A_smul (r : ℂ) (a : Fin 2 → ℂ) : A (r • a) = ((Complex.normSq r : ℝ) : ℂ) • A a := by
  ext i j
  simp only [A, of_apply, Matrix.smul_apply, Pi.smul_apply, smul_eq_mul, map_mul,
    Complex.normSq_eq_conj_mul_self]
  ring

theorem smul_A_isHermitian (t : ℝ) (a : Fin 2 → ℂ) : ((t : ℂ) • A a).IsHermitian := by
  ext i j
  simp [A, mul_comm]

theorem stokes_smul (t : ℝ) (H : Matrix (Fin 2) (Fin 2) ℂ) :
    S0 ((t : ℂ) • H) = t * S0 H ∧ S1 ((t : ℂ) • H) = t * S1 H ∧ S2 ((t : ℂ) • H) = t * S2 H ∧
      S3 ((t : ℂ) • H) = t * S3 H := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [S0, S1, S2, S3] <;> ring

/-- `A(b) = c·A(a)` with `b ≠ 0` makes `b` a multiple of `a`. -/
theorem eq_smul_of_A_eq {a b : Fin 2 → ℂ} (hb : b ≠ 0) {c : ℂ} (h : A b = c • A a) :
    ∃ r : ℂ, b = r • a := by
  obtain ⟨k, hk⟩ : ∃ k, b k ≠ 0 := by
    by_contra hc
    push Not at hc
    exact hb (funext hc)
  have hck : conj (b k) ≠ 0 := by simpa using hk
  refine ⟨c * conj (a k) / conj (b k), funext fun j => ?_⟩
  have := congrFun (congrFun h j) k
  simp only [A, of_apply, Matrix.smul_apply, smul_eq_mul] at this
  simp only [Pi.smul_apply, smul_eq_mul]
  field_simp
  linear_combination this

/-- **A source's point fixes its direction**: `n(a) = n(b)` exactly when `b = r·a` with `r ≠ 0`. -/
theorem normPt_eq_iff {a b : Fin 2 → ℂ} (ha : a ≠ 0) (hb : b ≠ 0) :
    normPt (A a) = normPt (A b) ↔ ∃ r : ℂ, r ≠ 0 ∧ b = r • a := by
  constructor
  · intro h
    have ha0 : S0 (A a) ≠ 0 := by rw [S0_A]; exact (nsq_pos ha).ne'
    have hb0 : S0 (A b) ≠ 0 := by rw [S0_A]; exact (nsq_pos hb).ne'
    set t := S0 (A b) / S0 (A a)
    have hc : ∀ i, normPt (A a) i = normPt (A b) i := fun i => congrFun h i
    have h1 := hc 0
    have h2 := hc 1
    have h3 := hc 2
    simp only [normPt, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons] at h1 h2 h3
    obtain ⟨s0, s1, s2, s3⟩ := stokes_smul t (A a)
    have heq : A b = (t : ℂ) • A a := by
      refine herm_ext (A_isHermitian b) (smul_A_isHermitian t a) ?_ ?_ ?_ ?_
      · rw [s0]; simp only [t]; field_simp
      · rw [s1]; simp only [t]; field_simp at h1 ⊢; linarith
      · rw [s2]; simp only [t]; field_simp at h2 ⊢; linarith
      · rw [s3]; simp only [t]; field_simp at h3 ⊢; linarith
    obtain ⟨r, hr⟩ := eq_smul_of_A_eq hb heq
    exact ⟨r, fun h0 => hb (by rw [hr, h0, zero_smul]), hr⟩
  · rintro ⟨r, hr, rfl⟩
    rw [A_smul]
    have hpos : 0 < Complex.normSq r := Complex.normSq_pos.2 hr
    obtain ⟨s0, s1, s2, s3⟩ := stokes_smul (Complex.normSq r) (A a)
    funext i
    fin_cases i <;>
      simp only [normPt, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.head_cons, Matrix.tail_cons, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, s0, s1, s2,
        s3, mul_div_mul_left _ _ hpos.ne']

#print axioms sq3_normPt
#print axioms herm_diag
#print axioms herm_off
#print axioms herm_ext
#print axioms four_det
#print axioms quad_re
#print axioms posSemidef_iff
#print axioms A_isHermitian
#print axioms stokes_A
#print axioms S0_A
#print axioms nsq_pos
#print axioms sq3_normPt_A
#print axioms A_smul
#print axioms smul_A_isHermitian
#print axioms stokes_smul
#print axioms eq_smul_of_A_eq
#print axioms normPt_eq_iff

/-! ### Windows: coherence, cross terms and the chord -/

section Window

variable {I : Type*} [Fintype I]

/-- The covariance of a window of two channels, `C_jk = Σ x_j·conj x_k`. -/
def Cov (x : Fin 2 → I → ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  Matrix.of fun j k => ∑ i, x j i * conj (x k i)

theorem sum_mul_conj (s : I → ℂ) :
    ∑ i, s i * conj (s i) = ((∑ i, ‖s i‖ ^ 2 : ℝ) : ℂ) := by
  rw [Complex.ofReal_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]

theorem sum_norm_sq_pos {s : I → ℂ} (hs : s ≠ 0) : 0 < ∑ i, ‖s i‖ ^ 2 := by
  obtain ⟨i, hi⟩ : ∃ i, s i ≠ 0 := by
    by_contra h
    push Not at h
    exact hs (funext h)
  exact Finset.sum_pos' (fun j _ => by positivity) ⟨i, Finset.mem_univ _, by positivity⟩

/-- **The point of a window and its coherence**: for nonzero channels the normalized point of the
covariance has squared length `1 − 4·C₁₁·C₂₂·(1 − coherence)/(C₁₁ + C₂₂)²`. -/
theorem sq3_normPt_cov {x : Fin 2 → I → ℂ} (h0 : x 0 ≠ 0) (h1 : x 1 ≠ 0) :
    sq3 (normPt (Cov x)) = 1 - 4 * (∑ i, ‖x 0 i‖ ^ 2) * (∑ i, ‖x 1 i‖ ^ 2) *
      (1 - SourcesAlone.coherence (x 0) (x 1)) / ((∑ i, ‖x 0 i‖ ^ 2) + ∑ i, ‖x 1 i‖ ^ 2) ^ 2 := by
  have c0 := sum_norm_sq_pos h0
  have c1 := sum_norm_sq_pos h1
  have e00 : Cov x 0 0 = ((∑ i, ‖x 0 i‖ ^ 2 : ℝ) : ℂ) := sum_mul_conj (x 0)
  have e11 : Cov x 1 1 = ((∑ i, ‖x 1 i‖ ^ 2 : ℝ) : ℂ) := sum_mul_conj (x 1)
  have hz : ‖∑ i, x 0 i * conj (x 1 i)‖ ^ 2 =
      (Cov x 0 1).re ^ 2 + (Cov x 0 1).im ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]
    simp only [Cov, of_apply]
    ring
  rw [sq3_normPt]
  simp only [S0, S1, S2, S3, e00, e11, Complex.ofReal_re]
  unfold SourcesAlone.coherence
  rw [hz]
  field_simp
  ring

/-- **The point is on the sphere exactly when the coherence is `1`.** -/
theorem on_sphere_iff {x : Fin 2 → I → ℂ} (h0 : x 0 ≠ 0) (h1 : x 1 ≠ 0) :
    sq3 (normPt (Cov x)) = 1 ↔ SourcesAlone.coherence (x 0) (x 1) = 1 := by
  rw [sq3_normPt_cov h0 h1]
  have c0 := sum_norm_sq_pos h0
  have c1 := sum_norm_sq_pos h1
  have hden : 0 < ((∑ i, ‖x 0 i‖ ^ 2) + ∑ i, ‖x 1 i‖ ^ 2) ^ 2 := by positivity
  constructor
  · intro h
    have : 4 * (∑ i, ‖x 0 i‖ ^ 2) * (∑ i, ‖x 1 i‖ ^ 2) *
        (1 - SourcesAlone.coherence (x 0) (x 1)) = 0 := by
      have h' := h
      rw [sub_eq_self, div_eq_zero_iff] at h'
      exact h'.resolve_right hden.ne'
    have hpos : 0 < 4 * (∑ i, ‖x 0 i‖ ^ 2) * (∑ i, ‖x 1 i‖ ^ 2) := by positivity
    rcases mul_eq_zero.1 this with h2 | h2
    · exact absurd h2 hpos.ne'
    · linarith
  · intro h
    rw [h, sub_self, mul_zero, zero_div, sub_zero]

/-- The cross matrix `M`, with entries `a₁(j)·conj a₂(k)`. -/
def crossM (a₁ a₂ : Fin 2 → ℂ) : Matrix (Fin 2) (Fin 2) ℂ := Matrix.of fun j k => a₁ j * conj (a₂ k)

/-- **The covariance of a mixture**: `C(x) = P₁·A(a₁) + P₂·A(a₂) + γ·M + conj γ·Mᴴ`. -/
theorem cov_mix (a₁ a₂ : Fin 2 → ℂ) (s₁ s₂ : I → ℂ) :
    Cov (fun k i => a₁ k * s₁ i + a₂ k * s₂ i) =
      ((∑ i, ‖s₁ i‖ ^ 2 : ℝ) : ℂ) • A a₁ + ((∑ i, ‖s₂ i‖ ^ 2 : ℝ) : ℂ) • A a₂ +
        (∑ i, s₁ i * conj (s₂ i)) • crossM a₁ a₂ +
          conj (∑ i, s₁ i * conj (s₂ i)) • (crossM a₁ a₂)ᴴ := by
  rw [← sum_mul_conj, ← sum_mul_conj]
  ext j k
  simp only [Cov, A, crossM, of_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    conjTranspose_apply, Complex.star_def, map_sum, map_mul, map_add, Complex.conj_conj,
    Finset.sum_mul, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  ring

/-- **Orthogonal over the window**: `C(x) = P₁·A(a₁) + P₂·A(a₂)`. -/
theorem cov_mix_orth (a₁ a₂ : Fin 2 → ℂ) {s₁ s₂ : I → ℂ} (h : ∑ i, s₁ i * conj (s₂ i) = 0) :
    Cov (fun k i => a₁ k * s₁ i + a₂ k * s₂ i) =
      ((∑ i, ‖s₁ i‖ ^ 2 : ℝ) : ℂ) • A a₁ + ((∑ i, ‖s₂ i‖ ^ 2 : ℝ) : ℂ) • A a₂ := by
  rw [cov_mix, h, map_zero, zero_smul, zero_smul, add_zero, add_zero]

end Window

theorem stokes_add (H H' : Matrix (Fin 2) (Fin 2) ℂ) :
    S0 (H + H') = S0 H + S0 H' ∧ S1 (H + H') = S1 H + S1 H' ∧ S2 (H + H') = S2 H + S2 H' ∧
      S3 (H + H') = S3 H + S3 H' := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [S0, S1, S2, S3] <;> ring

/-- **The chord**: the normalized point of `P₁·A(a₁) + P₂·A(a₂)` is `w·n(a₁) + (1 − w)·n(a₂)` with
`w = P₁|a₁|²/(P₁|a₁|² + P₂|a₂|²)`. -/
theorem normPt_chord {a₁ a₂ : Fin 2 → ℂ} (h₁ : a₁ ≠ 0) (h₂ : a₂ ≠ 0) {P₁ P₂ : ℝ} (hP₁ : 0 ≤ P₁)
    (hP₂ : 0 ≤ P₂) (hP : P₁ ≠ 0 ∨ P₂ ≠ 0) :
    normPt ((P₁ : ℂ) • A a₁ + (P₂ : ℂ) • A a₂) =
      (P₁ * nsq a₁ / (P₁ * nsq a₁ + P₂ * nsq a₂)) • normPt (A a₁) +
        (1 - P₁ * nsq a₁ / (P₁ * nsq a₁ + P₂ * nsq a₂)) • normPt (A a₂) := by
  have n1 := nsq_pos h₁
  have n2 := nsq_pos h₂
  have hden : 0 < P₁ * nsq a₁ + P₂ * nsq a₂ := by
    rcases hP with h | h
    · have : 0 < P₁ := lt_of_le_of_ne hP₁ (Ne.symm h); positivity
    · have : 0 < P₂ := lt_of_le_of_ne hP₂ (Ne.symm h); positivity
  obtain ⟨a0, a1, a2, a3⟩ := stokes_add ((P₁ : ℂ) • A a₁) ((P₂ : ℂ) • A a₂)
  obtain ⟨b0, b1, b2, b3⟩ := stokes_smul P₁ (A a₁)
  obtain ⟨c0, c1, c2, c3⟩ := stokes_smul P₂ (A a₂)
  have d1 := S0_A a₁
  have d2 := S0_A a₂
  have hS0 : S0 ((P₁ : ℂ) • A a₁ + (P₂ : ℂ) • A a₂) = P₁ * nsq a₁ + P₂ * nsq a₂ := by
    rw [a0, b0, c0, d1, d2]
  funext i
  fin_cases i <;>
    simp only [normPt, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Pi.add_apply,
      Pi.smul_apply, smul_eq_mul, hS0, a1, a2, a3, b1, b2, b3, c1, c2, c3, d1, d2] <;>
    field_simp <;> ring

/-! ### The determinant of a combination, and what it fixes -/

/-- `a₁(1)·a₂(2) − a₁(2)·a₂(1)`. -/
def D (a b : Fin 2 → ℂ) : ℂ := a 0 * b 1 - a 1 * b 0

/-- **`det(x·A(a₁) + y·A(a₂)) = x·y·|a₁(1)a₂(2) − a₁(2)a₂(1)|²`.** -/
theorem det_comb (x y : ℝ) (a₁ a₂ : Fin 2 → ℂ) :
    ((x : ℂ) • A a₁ + (y : ℂ) • A a₂).det = (x * y : ℂ) * (D a₁ a₂ * conj (D a₁ a₂)) := by
  rw [det_fin_two]
  simp only [A, D, of_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, map_sub, map_mul]
  ring

theorem D_conj_ne_zero {a₁ a₂ : Fin 2 → ℂ} (h : D a₁ a₂ ≠ 0) : D a₁ a₂ * conj (D a₁ a₂) ≠ 0 :=
  mul_ne_zero h (by simpa using h)

/-- **The only singular members of the span of two independent sources are the single sources.** -/
theorem det_comb_eq_zero_iff {a₁ a₂ : Fin 2 → ℂ} (h : D a₁ a₂ ≠ 0) (x y : ℝ) :
    ((x : ℂ) • A a₁ + (y : ℂ) • A a₂).det = 0 ↔ x = 0 ∨ y = 0 := by
  rw [det_comb, mul_eq_zero, or_iff_left (D_conj_ne_zero h), mul_eq_zero]
  simp

theorem ne_zero_of_D_left {a b : Fin 2 → ℂ} (h : D a b ≠ 0) : a ≠ 0 := by
  rintro rfl; exact h (by simp [D])

theorem ne_zero_of_D_right {a b : Fin 2 → ℂ} (h : D a b ≠ 0) : b ≠ 0 := by
  rintro rfl; exact h (by simp [D])

theorem A_ne_zero {a : Fin 2 → ℂ} (ha : a ≠ 0) : A a ≠ 0 := by
  intro h
  obtain ⟨k, hk⟩ : ∃ k, a k ≠ 0 := by
    by_contra hc
    push Not at hc
    exact ha (funext hc)
  have := congrFun (congrFun h k) k
  simp only [A, of_apply, Matrix.zero_apply, Complex.mul_conj] at this
  exact hk (Complex.normSq_eq_zero.1 (by exact_mod_cast this))

theorem det_A (a : Fin 2 → ℂ) : (A a).det = 0 := by
  rw [det_fin_two]
  simp only [A, of_apply]
  ring

theorem D_smul (r r' : ℂ) (a b : Fin 2 → ℂ) : D (r • a) (r' • b) = r * r' * D a b := by
  simp only [D, Pi.smul_apply, smul_eq_mul]
  ring

/-- A nonzero vector proportional to both members of an independent pair is impossible. -/
theorem not_both {a₁ a₂ b : Fin 2 → ℂ} (h : D a₁ a₂ ≠ 0) (hb : b ≠ 0) {r r' : ℂ}
    (h1 : b = r • a₁) (h2 : b = r' • a₂) : False := by
  have hr : r ≠ 0 := by rintro rfl; exact hb (by rw [h1, zero_smul])
  have hr' : r' ≠ 0 := by rintro rfl; exact hb (by rw [h2, zero_smul])
  have h0 : D b b = 0 := by simp [D]; ring
  have := D_smul r r' a₁ a₂
  rw [← h1, ← h2, h0] at this
  exact h (by
    rcases mul_eq_zero.1 this.symm with h3 | h3
    · exact absurd h3 (mul_ne_zero hr hr')
    · exact h3)

/-- From a combination equation with real coefficients, the direction of a source in a
singular member. -/
theorem source_of_comb {a b₁ b₂ : Fin 2 → ℂ} (ha : a ≠ 0) (hb : D b₁ b₂ ≠ 0) {Δ α β : ℝ}
    (hΔ : Δ ≠ 0) (h : (Δ : ℂ) • A a = (α : ℂ) • A b₁ + (β : ℂ) • A b₂) :
    (∃ r : ℂ, b₁ = r • a) ∨ ∃ r : ℂ, b₂ = r • a := by
  have hdet : ((α : ℂ) • A b₁ + (β : ℂ) • A b₂).det = 0 := by
    rw [← h, det_smul, det_A, mul_zero]
  rcases (det_comb_eq_zero_iff hb α β).1 hdet with h0 | h0
  · right
    rw [h0, Complex.ofReal_zero, zero_smul, zero_add] at h
    have hβ : (β : ℂ) ≠ 0 := by
      intro hβ
      rw [hβ, zero_smul] at h
      exact A_ne_zero ha ((smul_eq_zero.1 h).resolve_left (by exact_mod_cast hΔ))
    refine eq_smul_of_A_eq (ne_zero_of_D_right hb) (c := Δ / β) ?_
    rw [div_eq_mul_inv, mul_comm, mul_smul, h, smul_smul, inv_mul_cancel₀ hβ, one_smul]
  · left
    rw [h0, Complex.ofReal_zero, zero_smul, add_zero] at h
    have hα : (α : ℂ) ≠ 0 := by
      intro hα
      rw [hα, zero_smul] at h
      exact A_ne_zero ha ((smul_eq_zero.1 h).resolve_left (by exact_mod_cast hΔ))
    refine eq_smul_of_A_eq (ne_zero_of_D_left hb) (c := Δ / α) ?_
    rw [div_eq_mul_inv, mul_comm, mul_smul, h, smul_smul, inv_mul_cancel₀ hα, one_smul]

/-- **Two windows fix both directions.** With independent `a₁, a₂` and `b₁, b₂` and power vectors
with `P₁P₂′ ≠ P₂P₁′`, two covariance equations make the lines through `b₁, b₂` those through
`a₁, a₂`, in some order. -/
theorem two_windows {a₁ a₂ b₁ b₂ : Fin 2 → ℂ} (ha : D a₁ a₂ ≠ 0) (hb : D b₁ b₂ ≠ 0)
    {P₁ P₂ P₁' P₂' Q₁ Q₂ Q₁' Q₂' : ℝ} (hP : P₁ * P₂' ≠ P₂ * P₁')
    (h : (P₁ : ℂ) • A a₁ + (P₂ : ℂ) • A a₂ = (Q₁ : ℂ) • A b₁ + (Q₂ : ℂ) • A b₂)
    (h' : (P₁' : ℂ) • A a₁ + (P₂' : ℂ) • A a₂ = (Q₁' : ℂ) • A b₁ + (Q₂' : ℂ) • A b₂) :
    ((∃ r : ℂ, b₁ = r • a₁) ∧ ∃ r : ℂ, b₂ = r • a₂) ∨
      ((∃ r : ℂ, b₁ = r • a₂) ∧ ∃ r : ℂ, b₂ = r • a₁) := by
  have hΔ : P₁ * P₂' - P₂ * P₁' ≠ 0 := sub_ne_zero.2 hP
  have e1 : ((P₁ * P₂' - P₂ * P₁' : ℝ) : ℂ) • A a₁ =
      ((P₂' * Q₁ - P₂ * Q₁' : ℝ) : ℂ) • A b₁ + ((P₂' * Q₂ - P₂ * Q₂' : ℝ) : ℂ) • A b₂ := by
    ext j k
    have u := congrFun (congrFun h j) k
    have u' := congrFun (congrFun h' j) k
    simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul] at u u' ⊢
    push_cast
    linear_combination (P₂' : ℂ) * u - (P₂ : ℂ) * u'
  have e2 : ((P₁ * P₂' - P₂ * P₁' : ℝ) : ℂ) • A a₂ =
      ((P₁ * Q₁' - P₁' * Q₁ : ℝ) : ℂ) • A b₁ + ((P₁ * Q₂' - P₁' * Q₂ : ℝ) : ℂ) • A b₂ := by
    ext j k
    have u := congrFun (congrFun h j) k
    have u' := congrFun (congrFun h' j) k
    simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul] at u u' ⊢
    push_cast
    linear_combination (P₁ : ℂ) * u' - (P₁' : ℂ) * u
  have hb₁ := ne_zero_of_D_left hb
  have hb₂ := ne_zero_of_D_right hb
  rcases source_of_comb (ne_zero_of_D_left ha) hb hΔ e1 with ⟨r, hr⟩ | ⟨r, hr⟩ <;>
    rcases source_of_comb (ne_zero_of_D_right ha) hb hΔ e2 with ⟨r', hr'⟩ | ⟨r', hr'⟩
  · exact (not_both ha hb₁ hr hr').elim
  · exact Or.inl ⟨⟨r, hr⟩, ⟨r', hr'⟩⟩
  · exact Or.inr ⟨⟨r', hr'⟩, ⟨r, hr⟩⟩
  · exact (not_both ha hb₂ hr hr').elim

/-! ### Extraction by generalized eigenvectors -/

theorem A_mulVec (a w : Fin 2 → ℂ) : A a *ᵥ w = ip a w • a := by
  funext j
  simp only [A, mulVec, dotProduct, of_apply, Fin.sum_univ_two, ip, Pi.smul_apply, smul_eq_mul]
  ring

theorem comb_mulVec (P₁ P₂ : ℝ) (a₁ a₂ w : Fin 2 → ℂ) :
    ((P₁ : ℂ) • A a₁ + (P₂ : ℂ) • A a₂) *ᵥ w =
      ((P₁ : ℂ) * ip a₁ w) • a₁ + ((P₂ : ℂ) * ip a₂ w) • a₂ := by
  rw [add_mulVec, smul_mulVec, smul_mulVec, A_mulVec, A_mulVec, smul_smul, smul_smul]

theorem ip_swap (a w : Fin 2 → ℂ) : ip w a = conj (ip a w) := by
  simp only [ip, map_add, map_mul, Complex.conj_conj]
  ring

/-- **A vector orthogonal to source 2 is a generalized eigenvector for `ρ₁` and returns source 1
from every cell.** -/
theorem extract_one {a₁ a₂ w : Fin 2 → ℂ} {P₁ P₂ P₁' P₂' : ℝ} (hP₁ : P₁ ≠ 0) (hw : ip a₂ w = 0) :
    ((P₁' : ℂ) • A a₁ + (P₂' : ℂ) • A a₂) *ᵥ w =
        ((P₁' / P₁ : ℝ) : ℂ) • (((P₁ : ℂ) • A a₁ + (P₂ : ℂ) • A a₂) *ᵥ w) ∧
      ∀ s₁ s₂ : ℂ, ip w (s₁ • a₁ + s₂ • a₂) = s₁ * ip w a₁ := by
  refine ⟨?_, fun s₁ s₂ => ?_⟩
  · have hc : (P₁ : ℂ) ≠ 0 := by exact_mod_cast hP₁
    rw [comb_mulVec, comb_mulVec, hw, mul_zero, mul_zero, zero_smul, add_zero, add_zero,
      smul_smul]
    congr 1
    push_cast
    rw [← mul_assoc, div_mul_cancel₀ _ hc]
  · have h2 : ip w a₂ = 0 := by rw [ip_swap, hw, map_zero]
    simp only [ip, Pi.add_apply, Pi.smul_apply, smul_eq_mul] at h2 ⊢
    linear_combination s₂ * h2

/-- **…and the same with the indices exchanged.** -/
theorem extract_two {a₁ a₂ w : Fin 2 → ℂ} {P₁ P₂ P₁' P₂' : ℝ} (hP₂ : P₂ ≠ 0) (hw : ip a₁ w = 0) :
    ((P₁' : ℂ) • A a₁ + (P₂' : ℂ) • A a₂) *ᵥ w =
        ((P₂' / P₂ : ℝ) : ℂ) • (((P₁ : ℂ) • A a₁ + (P₂ : ℂ) • A a₂) *ᵥ w) ∧
      ∀ s₁ s₂ : ℂ, ip w (s₁ • a₁ + s₂ • a₂) = s₂ * ip w a₂ := by
  obtain ⟨h1, h2⟩ := extract_one (a₁ := a₂) (a₂ := a₁) (P₁ := P₂) (P₂ := P₁) (P₁' := P₂')
    (P₂' := P₁') hP₂ hw
  exact ⟨by rw [add_comm ((P₁' : ℂ) • A a₁), add_comm ((P₁ : ℂ) • A a₁)]; exact h1,
    fun s₁ s₂ => by rw [add_comm]; exact h2 s₂ s₁⟩

theorem indep_coeffs {a₁ a₂ : Fin 2 → ℂ} (h : D a₁ a₂ ≠ 0) {α β : ℂ}
    (hab : α • a₁ + β • a₂ = 0) : α = 0 ∧ β = 0 := by
  have h0 := congrFun hab 0
  have h1 := congrFun hab 1
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply] at h0 h1
  constructor
  · have : α * D a₁ a₂ = 0 := by simp only [D]; linear_combination a₂ 1 * h0 - a₂ 0 * h1
    exact (mul_eq_zero.1 this).resolve_right h
  · have : β * D a₁ a₂ = 0 := by simp only [D]; linear_combination a₁ 0 * h1 - a₁ 1 * h0
    exact (mul_eq_zero.1 this).resolve_right h

theorem ip_not_both {a₁ a₂ w : Fin 2 → ℂ} (h : D a₁ a₂ ≠ 0) (hw : w ≠ 0) :
    ip a₁ w ≠ 0 ∨ ip a₂ w ≠ 0 := by
  by_contra hc
  push Not at hc
  obtain ⟨h1, h2⟩ := hc
  have hc' : conj (D a₁ a₂) ≠ 0 := by simpa using h
  simp only [ip] at h1 h2
  have w0 : conj (D a₁ a₂) * w 0 = 0 := by
    simp only [D, map_sub, map_mul]
    linear_combination conj (a₂ 1) * h1 - conj (a₁ 1) * h2
  have w1 : conj (D a₁ a₂) * w 1 = 0 := by
    simp only [D, map_sub, map_mul]
    linear_combination conj (a₁ 0) * h2 - conj (a₂ 0) * h1
  apply hw
  funext i
  fin_cases i
  · exact (mul_eq_zero.1 w0).resolve_left hc'
  · exact (mul_eq_zero.1 w1).resolve_left hc'

/-- **Every generalized eigenvector picks out one source.** With `ρ₁ ≠ ρ₂`, `w ≠ 0` and
`C′·w = λ·C·w`: either `λ = ρ₁` and `⟨a₂, w⟩ = 0`, or `λ = ρ₂` and `⟨a₁, w⟩ = 0`. -/
theorem eigen_picks {a₁ a₂ w : Fin 2 → ℂ} (h : D a₁ a₂ ≠ 0) {P₁ P₂ P₁' P₂' : ℝ} (hP₁ : 0 < P₁)
    (hP₂ : 0 < P₂) (hρ : P₁' / P₁ ≠ P₂' / P₂) (hw : w ≠ 0) {lam : ℂ}
    (he : ((P₁' : ℂ) • A a₁ + (P₂' : ℂ) • A a₂) *ᵥ w =
      lam • (((P₁ : ℂ) • A a₁ + (P₂ : ℂ) • A a₂) *ᵥ w)) :
    (lam = ((P₁' / P₁ : ℝ) : ℂ) ∧ ip a₂ w = 0) ∨ (lam = ((P₂' / P₂ : ℝ) : ℂ) ∧ ip a₁ w = 0) := by
  rw [comb_mulVec, comb_mulVec, smul_add, smul_smul, smul_smul] at he
  have hz : ((P₁' : ℂ) * ip a₁ w - lam * ((P₁ : ℂ) * ip a₁ w)) • a₁ +
      ((P₂' : ℂ) * ip a₂ w - lam * ((P₂ : ℂ) * ip a₂ w)) • a₂ = 0 := by
    rw [sub_smul, sub_smul, sub_add_sub_comm, he, sub_self]
  obtain ⟨c1, c2⟩ := indep_coeffs h hz
  have hP₁' : (P₁ : ℂ) ≠ 0 := by exact_mod_cast hP₁.ne'
  have hP₂' : (P₂ : ℂ) ≠ 0 := by exact_mod_cast hP₂.ne'
  rcases ip_not_both h hw with h1 | h1
  · have hA : (P₁' : ℂ) - lam * P₁ = 0 := by
      have : ((P₁' : ℂ) - lam * P₁) * ip a₁ w = 0 := by linear_combination c1
      exact (mul_eq_zero.1 this).resolve_right h1
    refine Or.inl ⟨by push_cast; rw [eq_div_iff hP₁']; linear_combination -hA, ?_⟩
    have : ((P₂' : ℂ) - lam * P₂) * ip a₂ w = 0 := by linear_combination c2
    refine (mul_eq_zero.1 this).resolve_left fun h0 => hρ ?_
    have hc : ((P₁' * P₂ : ℝ) : ℂ) = ((P₂' * P₁ : ℝ) : ℂ) := by
      push_cast; linear_combination (P₂ : ℂ) * hA - (P₁ : ℂ) * h0
    rw [div_eq_div_iff hP₁.ne' hP₂.ne']
    exact_mod_cast hc
  · have hA : (P₂' : ℂ) - lam * P₂ = 0 := by
      have : ((P₂' : ℂ) - lam * P₂) * ip a₂ w = 0 := by linear_combination c2
      exact (mul_eq_zero.1 this).resolve_right h1
    refine Or.inr ⟨by push_cast; rw [eq_div_iff hP₂']; linear_combination -hA, ?_⟩
    have : ((P₁' : ℂ) - lam * P₁) * ip a₁ w = 0 := by linear_combination c1
    refine (mul_eq_zero.1 this).resolve_left fun h0 => hρ ?_
    have hc : ((P₁' * P₂ : ℝ) : ℂ) = ((P₂' * P₁ : ℝ) : ℂ) := by
      push_cast; linear_combination (P₂ : ℂ) * h0 - (P₁ : ℂ) * hA
    rw [div_eq_div_iff hP₁.ne' hP₂.ne']
    exact_mod_cast hc

/-- The trace of `adj(x·A(a₁) + y·A(a₂))·(x′·A(a₁) + y′·A(a₂))` is `(x·y′ + y·x′)·|D|²`. -/
theorem trace_adjugate_comb (x y x' y' : ℝ) (a₁ a₂ : Fin 2 → ℂ) :
    (adjugate ((x : ℂ) • A a₁ + (y : ℂ) • A a₂) * ((x' : ℂ) • A a₁ + (y' : ℂ) • A a₂)).trace =
      ((x * y' + y * x' : ℝ) : ℂ) * (D a₁ a₂ * conj (D a₁ a₂)) := by
  rw [adjugate_fin_two, trace_fin_two]
  simp only [mul_apply, Fin.sum_univ_two, of_apply, cons_val', cons_val_zero, cons_val_one,
    empty_val', cons_val_fin_one, A, D, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    map_sub, map_mul]
  push_cast
  ring

/-- **The two changes of power are read without the directions**: the trace of `C⁻¹·C′` is
`ρ₁ + ρ₂` and its determinant is `ρ₁·ρ₂`. -/
theorem trace_det_ratio {a₁ a₂ : Fin 2 → ℂ} (h : D a₁ a₂ ≠ 0) {P₁ P₂ P₁' P₂' : ℝ} (hP₁ : P₁ ≠ 0)
    (hP₂ : P₂ ≠ 0) :
    (((P₁ : ℂ) • A a₁ + (P₂ : ℂ) • A a₂)⁻¹ * ((P₁' : ℂ) • A a₁ + (P₂' : ℂ) • A a₂)).trace =
        ((P₁' / P₁ + P₂' / P₂ : ℝ) : ℂ) ∧
      (((P₁ : ℂ) • A a₁ + (P₂ : ℂ) • A a₂)⁻¹ * ((P₁' : ℂ) • A a₁ + (P₂' : ℂ) • A a₂)).det =
        ((P₁' / P₁ * (P₂' / P₂) : ℝ) : ℂ) := by
  have hdC := det_comb P₁ P₂ a₁ a₂
  have hdC' := det_comb P₁' P₂' a₁ a₂
  have hN := D_conj_ne_zero h
  have hD' : conj (D a₁ a₂) ≠ 0 := by simpa using h
  have hP₁c : (P₁ : ℂ) ≠ 0 := by exact_mod_cast hP₁
  have hP₂c : (P₂ : ℂ) ≠ 0 := by exact_mod_cast hP₂
  constructor
  · rw [inv_def, Ring.inverse_eq_inv', smul_mul, trace_smul, smul_eq_mul, hdC,
      trace_adjugate_comb]
    push_cast
    field_simp
    ring
  · rw [det_mul, det_nonsing_inv, Ring.inverse_eq_inv', hdC, hdC']
    push_cast
    field_simp

/-! ### Any number of sources -/

/-- **The determinant of a sum of sources**:
`det(Σ_k P_k·A(a_k)) = Σ_{j<k} P_j·P_k·|a_j(1)a_k(2) − a_j(2)a_k(1)|²`. -/
theorem det_sum {N : ℕ} (P : Fin N → ℝ) (a : Fin N → Fin 2 → ℂ) :
    (∑ k, (P k : ℂ) • A (a k)).det =
      ∑ j, ∑ k ∈ Finset.Ioi j, ((P j * P k : ℝ) : ℂ) * (D (a j) (a k) * conj (D (a j) (a k))) := by
  have hentry : ∀ i l, (∑ k, (P k : ℂ) • A (a k)) i l = ∑ k, (P k : ℂ) * (a k i * conj (a k l)) :=
    fun i l => by simp [Matrix.sum_apply, A]
  obtain ⟨f, hf⟩ : ∃ f : Fin N → Fin N → ℂ, f = fun j k =>
      (P j : ℂ) * (a j 0 * conj (a j 0)) * ((P k : ℂ) * (a k 1 * conj (a k 1))) -
        (P j : ℂ) * (a j 0 * conj (a j 1)) * ((P k : ℂ) * (a k 1 * conj (a k 0))) := ⟨_, rfl⟩
  have hdet : (∑ k, (P k : ℂ) • A (a k)).det = ∑ j, ∑ k, f j k := by
    rw [det_fin_two, hentry, hentry, hentry, hentry, Finset.sum_mul_sum, Finset.sum_mul_sum,
      ← Finset.sum_sub_distrib, hf]
    simp only [← Finset.sum_sub_distrib]
  rw [hdet]
  have hsplit : ∀ j, ∑ k, f j k =
      ∑ k ∈ Finset.Iio j, f j k + f j j + ∑ k ∈ Finset.Ioi j, f j k := by
    intro j
    rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun k => k < j)]
    have h2 : Finset.univ.filter (fun k : Fin N => ¬ k < j) = insert j (Finset.Ioi j) := by
      ext k
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, not_lt, Finset.mem_insert,
        Finset.mem_Ioi]
      constructor
      · intro h; rcases eq_or_lt_of_le h with h | h
        · exact Or.inl h.symm
        · exact Or.inr h
      · rintro (rfl | h)
        · exact le_rfl
        · exact h.le
    have h1 : Finset.univ.filter (fun k : Fin N => k < j) = Finset.Iio j := by
      ext k; simp
    rw [h1, h2, Finset.sum_insert (by simp)]
    ring
  have hdiag : ∀ j, f j j = 0 := fun j => by simp only [hf]; ring
  have hswap : ∑ j, ∑ k ∈ Finset.Iio j, f j k = ∑ j, ∑ k ∈ Finset.Ioi j, f k j := by
    rw [Finset.sum_sigma', Finset.sum_sigma']
    refine Finset.sum_bij' (fun x _ => ⟨x.2, x.1⟩) (fun x _ => ⟨x.2, x.1⟩) ?_ ?_ ?_ ?_ ?_ <;>
      simp
  simp_rw [hsplit, hdiag, add_zero, Finset.sum_add_distrib, hswap, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => ?_
  simp only [hf, D, map_sub, map_mul]
  push_cast
  ring

/-- **The windows of rank one are the windows with one source**: for `P_k ≥ 0` and pairwise
independent `a_k`, the determinant vanishes exactly when at most one `P_k` is nonzero. -/
theorem det_sum_eq_zero_iff {N : ℕ} {P : Fin N → ℝ} (hP : ∀ k, 0 ≤ P k) {a : Fin N → Fin 2 → ℂ}
    (ha : ∀ j k, j ≠ k → D (a j) (a k) ≠ 0) :
    (∑ k, (P k : ℂ) • A (a k)).det = 0 ↔ ∀ j k, j ≠ k → P j = 0 ∨ P k = 0 := by
  have hreal : ∀ j k, ((P j * P k : ℝ) : ℂ) * (D (a j) (a k) * conj (D (a j) (a k))) =
      ((P j * P k * Complex.normSq (D (a j) (a k)) : ℝ) : ℂ) := by
    intro j k
    rw [Complex.mul_conj]
    push_cast
    ring
  rw [det_sum]
  simp_rw [hreal]
  simp only [← Complex.ofReal_sum, Complex.ofReal_eq_zero]
  have hnn : ∀ j k, 0 ≤ P j * P k * Complex.normSq (D (a j) (a k)) := fun j k =>
    mul_nonneg (mul_nonneg (hP j) (hP k)) (Complex.normSq_nonneg _)
  rw [Finset.sum_eq_zero_iff_of_nonneg fun j _ => Finset.sum_nonneg fun k _ => hnn j k]
  simp only [Finset.mem_univ, true_implies]
  constructor
  · intro h j k hjk
    have key : ∀ j k, j < k → P j = 0 ∨ P k = 0 := by
      intro j k hlt
      have := (Finset.sum_eq_zero_iff_of_nonneg fun k _ => hnn j k).1 (h j) k (by simpa using hlt)
      have hD : Complex.normSq (D (a j) (a k)) ≠ 0 := by
        rw [Ne, Complex.normSq_eq_zero]; exact ha j k hlt.ne
      rcases mul_eq_zero.1 this with h1 | h1
      · exact mul_eq_zero.1 h1
      · exact absurd h1 hD
    rcases lt_or_gt_of_ne hjk with hlt | hlt
    · exact key j k hlt
    · exact (key k j hlt).symm
  · intro h j
    refine Finset.sum_eq_zero fun k hk => ?_
    have hjk : j ≠ k := (Finset.mem_Ioi.1 hk).ne
    rcases h j k hjk with h1 | h1 <;> simp [h1]

/-! ### Three sources are not fixed by three windows -/

/-- The first triple of sources, `(1, 1)`, `(1, −1)`, `(1, −i)`. -/
def tripleOne : Fin 3 → Fin 2 → ℂ := ![![1, 1], ![1, -1], ![1, -Complex.I]]

/-- The second triple, `(1, −i)`, `(1, i)`, `(1, 1)`. -/
def tripleTwo : Fin 3 → Fin 2 → ℂ := ![![1, -Complex.I], ![1, Complex.I], ![1, 1]]

/-- The covariance of a window with real weights on a triple. -/
def window3 (w : Fin 3 → ℝ) (t : Fin 3 → Fin 2 → ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  ∑ k, (w k : ℂ) • A (t k)

/-- **Three sources are not fixed by three windows.** The two triples with their weights give the
same three covariances; both weight matrices are invertible; and `(1, −1)` and `(1, i)` are
proportional to no member of the other triple. -/
theorem three_sources :
    window3 ![4, 2, 2] tripleOne = window3 ![4, 2, 2] tripleTwo ∧
      window3 ![5, 1, 2] tripleOne = window3 ![3, 1, 4] tripleTwo ∧
      window3 ![3, 1, 4] tripleOne = window3 ![5, 1, 2] tripleTwo ∧
      Matrix.det !![(4 : ℝ), 2, 2; 5, 1, 2; 3, 1, 4] ≠ 0 ∧
      Matrix.det !![(4 : ℝ), 2, 2; 3, 1, 4; 5, 1, 2] ≠ 0 ∧
      (∀ k (r : ℂ), tripleOne 1 ≠ r • tripleTwo k) ∧
        ∀ k (r : ℂ), tripleTwo 1 ≠ r • tripleOne k := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [window3, tripleOne, tripleTwo, A, Fin.sum_univ_three, Complex.ext_iff] <;> norm_num
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [window3, tripleOne, tripleTwo, A, Fin.sum_univ_three, Complex.ext_iff] <;> norm_num
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [window3, tripleOne, tripleTwo, A, Fin.sum_univ_three, Complex.ext_iff] <;> norm_num
  · norm_num [det_fin_three, Matrix.cons_val_two, Matrix.vecHead, Matrix.vecTail]
  · norm_num [det_fin_three, Matrix.cons_val_two, Matrix.vecHead, Matrix.vecTail]
  · intro k r h
    have h0 := congrFun h 0
    have h1 := congrFun h 1
    fin_cases k <;> simp [tripleOne, tripleTwo, Complex.ext_iff] at h0 h1 <;>
      nlinarith [h0, h1]
  · intro k r h
    have h0 := congrFun h 0
    have h1 := congrFun h 1
    fin_cases k <;> simp [tripleOne, tripleTwo, Complex.ext_iff] at h0 h1 <;>
      nlinarith [h0, h1]

/-! ### Without orthogonality, and a change of mixing -/

/-- **Without orthogonality nothing is fixed**: for invertible `B` and positive semidefinite `C`,
`G = B⁻¹·C·(Bᴴ)⁻¹` is positive semidefinite and `C = B·G·Bᴴ`. -/
theorem no_orthogonality {n : Type*} [Fintype n] [DecidableEq n] (B C : Matrix n n ℂ)
    (hB : IsUnit B.det) (hC : C.PosSemidef) :
    (B⁻¹ * C * (Bᴴ)⁻¹).PosSemidef ∧ C = B * (B⁻¹ * C * (Bᴴ)⁻¹) * Bᴴ := by
  have hBH : IsUnit Bᴴ.det := by rw [det_conjTranspose]; exact hB.star
  refine ⟨?_, ?_⟩
  · have := hC.mul_mul_conjTranspose_same B⁻¹
    rwa [conjTranspose_nonsing_inv] at this
  · rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, mul_nonsing_inv B hB, Matrix.one_mul,
      Matrix.mul_assoc, nonsing_inv_mul _ hBH, Matrix.mul_one]

/-- **A change of mixing carries single sources to single sources**: `M·A(a)·Mᴴ = A(M·a)`. -/
theorem mixing_A (M : Matrix (Fin 2) (Fin 2) ℂ) (a : Fin 2 → ℂ) : M * A a * Mᴴ = A (M *ᵥ a) := by
  ext i j
  simp only [A, mul_apply, of_apply, conjTranspose_apply, Complex.star_def, mulVec, dotProduct,
    Fin.sum_univ_two, map_add, map_mul]
  ring

/-- **…and scales determinants by `|det M|²`.** -/
theorem mixing_det (M C : Matrix (Fin 2) (Fin 2) ℂ) :
    (M * C * Mᴴ).det = M.det * conj M.det * C.det := by
  rw [det_mul, det_mul, det_conjTranspose, Complex.star_def]
  ring

/-- **…so it carries chords to chords**: `M·(P₁·A(a₁) + P₂·A(a₂))·Mᴴ = P₁·A(M·a₁) + P₂·A(M·a₂)`. -/
theorem mixing_comb (M : Matrix (Fin 2) (Fin 2) ℂ) (P₁ P₂ : ℝ) (a₁ a₂ : Fin 2 → ℂ) :
    M * ((P₁ : ℂ) • A a₁ + (P₂ : ℂ) • A a₂) * Mᴴ =
      (P₁ : ℂ) • A (M *ᵥ a₁) + (P₂ : ℂ) • A (M *ᵥ a₂) := by
  rw [Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.mul_smul, Matrix.smul_mul,
    Matrix.smul_mul, mixing_A, mixing_A]

/-! ### Attempt: `M` microphones and `M` sources -/

section Many

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The covariance `B·diag(x)·Bᴴ` of sources with powers `x` mixed by `B`. -/
def mixCov (B : Matrix ι ι ℂ) (x : ι → ℂ) : Matrix ι ι ℂ := B * diagonal x * Bᴴ

theorem mixCov_apply (B : Matrix ι ι ℂ) (x : ι → ℂ) (i j : ι) :
    mixCov B x i j = ∑ k, B i k * x k * conj (B j k) := by
  rw [mixCov, Matrix.mul_assoc, mul_apply]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [diagonal_mul, conjTranspose_apply, Complex.star_def, mul_assoc]

/-- **The rank of `B·diag(x)·Bᴴ` is the number of nonzero `x_k`** for invertible `B`. -/
theorem rank_mixCov {B : Matrix ι ι ℂ} (hB : IsUnit B.det) (x : ι → ℂ) :
    (mixCov B x).rank = Fintype.card {k // x k ≠ 0} := by
  have hBH : IsUnit Bᴴ.det := by rw [det_conjTranspose]; exact hB.star
  rw [mixCov, rank_mul_eq_left_of_isUnit_det _ _ hBH, rank_mul_eq_right_of_isUnit_det _ _ hB,
    rank_diagonal]

/-- **Extraction with `M` sources**: if `⟨b_j, w⟩ = 0` for every column `b_j` with `j ≠ k` and
`P_k ≠ 0`, then `C′·w = (P′_k/P_k)·C·w`. -/
theorem mixCov_eigen (B : Matrix ι ι ℂ) {P P' : ι → ℂ} {k : ι} (hk : P k ≠ 0) {w : ι → ℂ}
    (hw : ∀ j, j ≠ k → ∑ i, conj (B i j) * w i = 0) :
    mixCov B P' *ᵥ w = (P' k / P k) • (mixCov B P *ᵥ w) := by
  have hv : ∀ j, j ≠ k → (Bᴴ *ᵥ w) j = 0 := fun j hj => by
    rw [← hw j hj]
    simp only [mulVec, dotProduct, conjTranspose_apply, Complex.star_def]
  have hd : diagonal P' *ᵥ (Bᴴ *ᵥ w) = (P' k / P k) • (diagonal P *ᵥ (Bᴴ *ᵥ w)) := by
    funext j
    simp only [mulVec_diagonal, Pi.smul_apply, smul_eq_mul]
    by_cases hj : j = k
    · subst hj
      rw [← mul_assoc, div_mul_cancel₀ _ hk]
    · rw [hv j hj]
      simp
  simp only [mixCov, ← mulVec_mulVec, hd, mulVec_smul]

/-- `B·diag(c ᵥ* W)·Bᴴ = Σ_r c_r·B·diag(W_r)·Bᴴ`. -/
theorem mixCov_vecMul (B W : Matrix ι ι ℂ) (c : ι → ℂ) :
    mixCov B (c ᵥ* W) = ∑ r, c r • mixCov B (W r) := by
  ext i j
  simp only [mixCov_apply, Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul, vecMul, dotProduct,
    Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun r _ => Finset.sum_congr rfl fun l _ => ?_
  ring

theorem mixCov_single (B : Matrix ι ι ℂ) (k : ι) (q : ℂ) (i j : ι) :
    mixCov B (Pi.single k q) i j = q * (B i k * conj (B j k)) := by
  rw [mixCov_apply, Finset.sum_eq_single k]
  · rw [Pi.single_eq_same]
    ring
  · intro l _ hl
    rw [Pi.single_eq_of_ne hl, mul_zero, zero_mul]
  · intro hk
    exact absurd (Finset.mem_univ k) hk

/-- **Attempt, `M` windows fix the `M` lines.** Let `B, B′` be invertible and let the `M` windows
have weights `W_r` and `Q_r`, with `W` invertible. If the covariances agree window by window, each
column of `B` is proportional to a column of `B′`. -/
theorem mixCov_lines {B B' : Matrix ι ι ℂ} (hB : IsUnit B.det) (hB' : IsUnit B'.det)
    {W Q : Matrix ι ι ℂ} (hW : IsUnit W.det) (h : ∀ r, mixCov B (W r) = mixCov B' (Q r))
    (k : ι) : ∃ m, ∃ c : ℂ, (fun i => B' i m) = c • fun i => B i k := by
  obtain ⟨c, hc⟩ : ∃ c : ι → ℂ, c = Pi.single k 1 ᵥ* W⁻¹ := ⟨_, rfl⟩
  have hcW : c ᵥ* W = Pi.single k 1 := by
    rw [hc, vecMul_vecMul, nonsing_inv_mul W hW, vecMul_one]
  have heq : mixCov B (Pi.single k 1) = mixCov B' (c ᵥ* Q) := by
    rw [← hcW, mixCov_vecMul, mixCov_vecMul]
    exact Finset.sum_congr rfl fun r _ => by rw [h r]
  have hr1 : Fintype.card {l // (c ᵥ* Q) l ≠ 0} = 1 := by
    rw [← rank_mixCov hB', ← heq, rank_mixCov hB, Fintype.card_eq_one_iff]
    refine ⟨⟨k, by simp⟩, fun ⟨l, hl⟩ => ?_⟩
    have : l = k := by
      by_contra hlk
      exact hl (Pi.single_eq_of_ne hlk _)
    exact Subtype.ext this
  obtain ⟨⟨m, _hm⟩, hu⟩ := Fintype.card_eq_one_iff.1 hr1
  obtain ⟨q, hq⟩ : ∃ q, q = (c ᵥ* Q) m := ⟨_, rfl⟩
  have hy : c ᵥ* Q = Pi.single m q := by
    funext l
    by_cases hl : l = m
    · rw [hl, Pi.single_eq_same, hq]
    · rw [Pi.single_eq_of_ne hl]
      by_contra h0
      exact hl (congrArg Subtype.val (hu ⟨l, h0⟩))
  obtain ⟨j₀, hj₀⟩ : ∃ j₀, B j₀ k ≠ 0 := by
    by_contra hc0
    push Not at hc0
    exact hB.ne_zero (det_eq_zero_of_column_eq_zero k hc0)
  have he : ∀ i, B i k * conj (B j₀ k) = q * (B' i m * conj (B' j₀ m)) := fun i => by
    have := congrFun (congrFun heq i) j₀
    rwa [hy, mixCov_single, mixCov_single, one_mul] at this
  have hden : q * conj (B' j₀ m) ≠ 0 := by
    have h0 : B j₀ k * conj (B j₀ k) ≠ 0 := mul_ne_zero hj₀ (by simpa using hj₀)
    rw [he j₀] at h0
    exact mul_ne_zero (left_ne_zero_of_mul h0) (right_ne_zero_of_mul (right_ne_zero_of_mul h0))
  refine ⟨m, conj (B j₀ k) / (q * conj (B' j₀ m)), funext fun i => ?_⟩
  simp only [Pi.smul_apply, smul_eq_mul]
  rw [div_mul_eq_mul_div, eq_div_iff hden]
  linear_combination (-1 : ℂ) * he i

/-- **Instance**: the identity mixing, unit weights. -/
theorem mixCov_instance :
    IsUnit (1 : Matrix (Fin 3) (Fin 3) ℂ).det ∧
      ∀ r, mixCov (1 : Matrix (Fin 3) (Fin 3) ℂ) ((1 : Matrix (Fin 3) (Fin 3) ℂ) r) =
        mixCov 1 ((1 : Matrix (Fin 3) (Fin 3) ℂ) r) := by
  refine ⟨by simp, fun r => rfl⟩

end Many

/-! ### Attempt: three sources seen as a circle -/

theorem stokes_sum {N : ℕ} (μ : Fin N → ℝ) (H : Fin N → Matrix (Fin 2) (Fin 2) ℂ) :
    S0 (∑ k, (μ k : ℂ) • H k) = ∑ k, μ k * S0 (H k) ∧
      S1 (∑ k, (μ k : ℂ) • H k) = ∑ k, μ k * S1 (H k) ∧
        S2 (∑ k, (μ k : ℂ) • H k) = ∑ k, μ k * S2 (H k) ∧
          S3 (∑ k, (μ k : ℂ) • H k) = ∑ k, μ k * S3 (H k) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    simp only [S0, S1, S2, S3, Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul, Complex.re_sum,
      Complex.im_sum, Complex.re_ofReal_mul, Complex.im_ofReal_mul, Finset.mul_sum,
      ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib] <;>
    exact Finset.sum_congr rfl fun k _ => by ring

theorem normPt_apply (H : Matrix (Fin 2) (Fin 2) ℂ) :
    normPt H 0 = S1 H / S0 H ∧ normPt H 1 = S2 H / S0 H ∧ normPt H 2 = S3 H / S0 H :=
  ⟨rfl, rfl, rfl⟩

/-- **Attempt, the circle.** For nonzero `a_k` and `b`, `A(b)` is in the real span of the `A(a_k)`
exactly when `n(b)` is an affine combination of the points `n(a_k)`. -/
theorem span_iff_affine {N : ℕ} {a : Fin N → Fin 2 → ℂ} (ha : ∀ k, a k ≠ 0) {b : Fin 2 → ℂ}
    (hb : b ≠ 0) :
    (∃ μ : Fin N → ℝ, A b = ∑ k, (μ k : ℂ) • A (a k)) ↔
      ∃ lam : Fin N → ℝ, ∑ k, lam k = 1 ∧ normPt (A b) = ∑ k, lam k • normPt (A (a k)) := by
  have hn : ∀ k, nsq (a k) ≠ 0 := fun k => (nsq_pos (ha k)).ne'
  have hnb := (nsq_pos hb).ne'
  have hpt : ∀ (lam : Fin N → ℝ) (i : Fin 3),
      (∑ k, lam k • normPt (A (a k))) i = ∑ k, lam k * normPt (A (a k)) i := fun lam i => by
    simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
  constructor
  · rintro ⟨μ, hμ⟩
    obtain ⟨e0, e1, e2, e3⟩ := stokes_sum μ fun k => A (a k)
    rw [← hμ] at e0 e1 e2 e3
    have key : ∀ T : Matrix (Fin 2) (Fin 2) ℂ → ℝ, T (A b) = ∑ k, μ k * T (A (a k)) →
        T (A b) / S0 (A b) = ∑ k, μ k * nsq (a k) / nsq b * (T (A (a k)) / S0 (A (a k))) := by
      intro T hT
      rw [hT, S0_A, Finset.sum_div]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [S0_A]
      field_simp [hn k]
    refine ⟨fun k => μ k * nsq (a k) / nsq b, ?_, ?_⟩
    · rw [← Finset.sum_div, div_eq_one_iff_eq hnb, ← S0_A b, e0]
      exact Finset.sum_congr rfl fun k _ => by rw [S0_A]
    · funext i
      rw [hpt]
      fin_cases i
      · exact key S1 e1
      · exact key S2 e2
      · exact key S3 e3
  · rintro ⟨lam, hsum, hp⟩
    refine ⟨fun k => lam k * nsq b / nsq (a k), ?_⟩
    have hH : (∑ k, ((lam k * nsq b / nsq (a k) : ℝ) : ℂ) • A (a k)).IsHermitian := by
      rw [IsHermitian, conjTranspose_sum]
      exact Finset.sum_congr rfl fun k _ => (smul_A_isHermitian _ _).eq
    obtain ⟨e0, e1, e2, e3⟩ := stokes_sum (fun k => lam k * nsq b / nsq (a k)) fun k => A (a k)
    have key : ∀ T : Matrix (Fin 2) (Fin 2) ℂ → ℝ,
        T (A b) / S0 (A b) = ∑ k, lam k * (T (A (a k)) / S0 (A (a k))) →
          T (A b) = ∑ k, lam k * nsq b / nsq (a k) * T (A (a k)) := by
      intro T hT
      rw [S0_A, div_eq_iff hnb] at hT
      rw [hT, Finset.sum_mul]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [S0_A]
      field_simp [hn k]
    refine herm_ext (A_isHermitian b) hH ?_ ?_ ?_ ?_
    · have h0 : ∀ k, lam k * nsq b / nsq (a k) * S0 (A (a k)) = lam k * nsq b := fun k => by
        rw [S0_A, div_mul_cancel₀ _ (hn k)]
      rw [e0, S0_A]
      simp only [h0]
      rw [← Finset.sum_mul, hsum, one_mul]
    · rw [e1]
      exact key S1 (by rw [← (normPt_apply _).1, hp, hpt]; rfl)
    · rw [e2]
      exact key S2 (by rw [← (normPt_apply _).2.1, hp, hpt]; rfl)
    · rw [e3]
      exact key S3 (by rw [← (normPt_apply _).2.2, hp, hpt]; rfl)

/-- Pairwise independent sources have distinct points. -/
theorem normPt_ne_of_D {a b : Fin 2 → ℂ} (h : D a b ≠ 0) : normPt (A a) ≠ normPt (A b) := by
  intro he
  obtain ⟨r, -, rfl⟩ := (normPt_eq_iff (ne_zero_of_D_left h) (ne_zero_of_D_right h)).1 he
  exact h (by simp only [D, Pi.smul_apply, smul_eq_mul]; ring)

/-! ### Instances -/

/-- **Instance, two windows and extraction**: `a₁ = (1, 0)`, `a₂ = (1, 1)`, powers `(1, 1)` and
`(1, 2)`; `w = (0, 1)` is orthogonal to source 1 and `w = (1, −1)` to source 2. -/
theorem windows_instance :
    D ![1, 0] ![1, 1] ≠ 0 ∧ (1 : ℝ) * 2 ≠ 1 * 1 ∧
      ip ![1, 1] ![1, -1] = 0 ∧ ip ![1, 0] ![0, 1] = 0 ∧
      ip ![1, -1] ![1, 0] ≠ 0 ∧ ip ![0, 1] ![1, 1] ≠ 0 ∧ (1 : ℝ) / 1 ≠ 2 / 1 := by
  refine ⟨?_, by norm_num, ?_, ?_, ?_, ?_, by norm_num⟩ <;> simp [D, ip]

#print axioms sum_mul_conj
#print axioms sum_norm_sq_pos
#print axioms sq3_normPt_cov
#print axioms on_sphere_iff
#print axioms cov_mix
#print axioms cov_mix_orth
#print axioms stokes_add
#print axioms normPt_chord
#print axioms det_comb
#print axioms D_conj_ne_zero
#print axioms det_comb_eq_zero_iff
#print axioms ne_zero_of_D_left
#print axioms ne_zero_of_D_right
#print axioms A_ne_zero
#print axioms det_A
#print axioms D_smul
#print axioms not_both
#print axioms source_of_comb
#print axioms two_windows
#print axioms A_mulVec
#print axioms comb_mulVec
#print axioms ip_swap
#print axioms extract_one
#print axioms extract_two
#print axioms indep_coeffs
#print axioms ip_not_both
#print axioms eigen_picks
#print axioms trace_adjugate_comb
#print axioms trace_det_ratio
#print axioms det_sum
#print axioms det_sum_eq_zero_iff
#print axioms three_sources
#print axioms no_orthogonality
#print axioms mixing_A
#print axioms mixing_det
#print axioms mixing_comb
#print axioms mixCov_apply
#print axioms rank_mixCov
#print axioms mixCov_eigen
#print axioms mixCov_vecMul
#print axioms mixCov_single
#print axioms mixCov_lines
#print axioms mixCov_instance
#print axioms stokes_sum
#print axioms normPt_apply
#print axioms span_iff_affine
#print axioms normPt_ne_of_D
#print axioms windows_instance


end TimeFrequency.TwoChannelCovariances
