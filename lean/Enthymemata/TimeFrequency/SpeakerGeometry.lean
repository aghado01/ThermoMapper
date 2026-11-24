import Enthymemata.TimeFrequency.PredictiveActivityProjection
import Enthymemata.TimeFrequency.HaarGeometry
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# What speaker geometry must a predictive encoder preserve? (wavelet-speakers slice 4)

A balanced two-source model on finite spaces. The reference snippet `X` has a positive law and the
posterior mean `m_X = E[S | X]` of the source sign `S = ±1`; a context `V` is drawn independently
with positive weights; the measured response `T` has a finite conditional law with mean
`μ_v + S a_v`. A frozen code `Z = f(X)` is read by heads `g_v`.

* `risk_eq`, `bayes_optimal`: the best full-snippet predictor is `μ_v + a_v m_X`.
* `code_excess`: for any heads, the excess squared loss above the full-snippet Bayes risk is
  `A·E[(m_X − m_Z)²] + E[(g_V(Z) − μ_V − a_V m_Z)²]`, `A = Σ_v w_v a_v²`; `code_optimal`,
  `info_loss_le`, `zero_contrast_optimal`.
* `decoded_distance`, `profile_segment`, `fitted_distance_error`: the decoded pseudometric is
  `√A·|m_Z(z) − m_Z(z′)|`, the decoded profiles lie on the segment between the two source profiles,
  and a distance computed with fitted heads errs by at most four times the excess in mean square
  over two draws.
* `match_posterior`, `code_match_posterior`, `brier_excess`, `brier_excess_le`: the match
  probabilities `(1 + m m′)/2`, the excess Brier risk `(K² − L²)/4 ≤ η/(2A)`.
* `euclidean_margin`, `pointwise_from_mean`: a Euclidean margin under a Lipschitz decoder and a
  uniform prediction error; what a mean excess says about one snippet.
* `oracle_gap`, `listening_bound`, `listening_sharp`: the gap to an oracle told the speaker is
  `A·E[1 − m_X²]`, and with `n` independent draws `E[1 − m_X²] ≤ ρⁿ`, with equality when each
  draw is shared or revealing.
-/

open Finset hiding expect
open TimeFrequency.ContextTree.DepthEvidence (Law expect)
open TimeFrequency.PredictiveActivity (conditionalMean codeMass fiberSum projection_identity
  encoded_expect code_mass_pos fiber_encoded)

namespace TimeFrequency.SpeakerGeometry

noncomputable section

/-- The source sign `S = ±1`. -/
def sgn (s : Bool) : ℝ := if s then 1 else -1

@[simp] theorem sgn_true : sgn true = 1 := rfl
@[simp] theorem sgn_false : sgn false = -1 := rfl

/-- A balanced two-source reference model: the positive law of the reference snippet and the
posterior mean `m_X = E[S | X]` of the source sign. -/
structure SourceModel (X : Type*) [Fintype X] where
  ref : Law X
  post : X → ℝ
  post_mem : ∀ x, post x ∈ Set.Icc (-1 : ℝ) 1
  balanced : expect ref post = 0

/-- The measured response: a finite conditional law given source, snippet and context. -/
structure Response (X V T : Type*) [Fintype T] where
  mass : Bool → X → V → T → ℝ
  nonneg : ∀ s x v t, 0 ≤ mass s x v t
  total : ∀ s x v, ∑ t, mass s x v t = 1
  value : T → ℝ

variable {X V T : Type*} [Fintype X] [Fintype V] [Fintype T]

/-- The joint mass of the source and the snippet. -/
def joint (M : SourceModel X) (s : Bool) (x : X) : ℝ :=
  M.ref.mass x * (1 + sgn s * M.post x) / 2

theorem joint_snippet (M : SourceModel X) (x : X) : ∑ s, joint M s x = M.ref.mass x := by
  simp only [Fintype.sum_bool, joint, sgn_true, sgn_false]
  ring

/-- The source is balanced: each sign has probability one half. -/
theorem joint_source (M : SourceModel X) (s : Bool) : ∑ x, joint M s x = 1 / 2 := by
  have hb := M.balanced
  have ht := M.ref.total
  unfold expect at hb
  have e : ∑ x, joint M s x = (∑ x, M.ref.mass x + sgn s * ∑ x, M.ref.mass x * M.post x) / 2 := by
    rw [mul_sum, ← sum_add_distrib, sum_div]
    exact sum_congr rfl fun x _ => by unfold joint; ring
  rw [e, ht, hb]
  ring

/-- The posterior mean of the source given the snippet is `m_X`. -/
theorem joint_posterior (M : SourceModel X) (x : X) :
    ∑ s, joint M s x * sgn s = M.ref.mass x * M.post x := by
  simp only [Fintype.sum_bool, joint, sgn_true, sgn_false]
  ring

theorem joint_nonneg (M : SourceModel X) (s : Bool) (x : X) : 0 ≤ joint M s x := by
  have h := M.post_mem x
  have hp := (M.ref.positive x).le
  unfold joint sgn
  split_ifs
  · exact div_nonneg (mul_nonneg hp (by linarith [h.1])) (by norm_num)
  · exact div_nonneg (mul_nonneg hp (by linarith [h.2])) (by norm_num)

/-- The response has conditional mean `μ_v + S a_v`. -/
def Response.Linear (R : Response X V T) (μ a : V → ℝ) : Prop :=
  ∀ s x v, ∑ t, R.mass s x v t * R.value t = μ v + sgn s * a v

/-- The contrast `A = Σ_v w_v a_v²`. -/
def contrast (W : Law V) (a : V → ℝ) : ℝ := ∑ v, W.mass v * a v ^ 2

theorem contrast_nonneg (W : Law V) (a : V → ℝ) : 0 ≤ contrast W a :=
  sum_nonneg fun v _ => mul_nonneg (W.positive v).le (sq_nonneg _)

variable (M : SourceModel X) (W : Law V) (R : Response X V T)

/-- The squared-loss risk of a predictor that sees the snippet and the context. -/
def risk (h : X → V → ℝ) : ℝ :=
  ∑ x, ∑ s, ∑ v, joint M s x * W.mass v * ∑ t, R.mass s x v t * (R.value t - h x v) ^ 2

/-- The response's spread about its conditional mean, common to every predictor. -/
def noise (μ a : V → ℝ) : ℝ :=
  ∑ x, ∑ s, ∑ v, joint M s x * W.mass v *
    ∑ t, R.mass s x v t * (R.value t - (μ v + sgn s * a v)) ^ 2

/-- The full-snippet Bayes predictor `μ_v + a_v m_X`. -/
def bayes (μ a : V → ℝ) (x : X) (v : V) : ℝ := μ v + a v * M.post x

/-- **The risk of any full-snippet predictor.** -/
theorem risk_eq {μ a : V → ℝ} (hR : R.Linear μ a) (h : X → V → ℝ) :
    risk M W R h = noise M W R μ a + ∑ x, M.ref.mass x * ∑ v, W.mass v *
      (a v ^ 2 * (1 - M.post x ^ 2) + (bayes M μ a x v - h x v) ^ 2) := by
  have hstep : ∀ s x v (c : ℝ), ∑ t, R.mass s x v t * (R.value t - c) ^ 2 =
      ∑ t, R.mass s x v t * (R.value t - (μ v + sgn s * a v)) ^ 2 +
        (μ v + sgn s * a v - c) ^ 2 := by
    intro s x v c
    have e : ∀ t, R.mass s x v t * (R.value t - c) ^ 2 =
        R.mass s x v t * (R.value t - (μ v + sgn s * a v)) ^ 2 +
          2 * (μ v + sgn s * a v - c) * (R.mass s x v t * R.value t) -
          (2 * (μ v + sgn s * a v - c) * (μ v + sgn s * a v) - (μ v + sgn s * a v - c) ^ 2) *
            R.mass s x v t := fun t => by ring
    rw [sum_congr rfl fun t _ => e t, sum_sub_distrib, sum_add_distrib, ← mul_sum, ← mul_sum,
      R.total s x v, hR s x v]
    ring
  have hmix : ∀ x v (c : ℝ), ∑ s, joint M s x * (μ v + sgn s * a v - c) ^ 2 =
      M.ref.mass x * (a v ^ 2 * (1 - M.post x ^ 2) + (μ v + a v * M.post x - c) ^ 2) := by
    intro x v c
    simp only [Fintype.sum_bool, joint, sgn_true, sgn_false]
    ring
  have hsplit : risk M W R h = noise M W R μ a +
      ∑ x, ∑ s, ∑ v, joint M s x * W.mass v * (μ v + sgn s * a v - h x v) ^ 2 := by
    unfold risk noise
    rw [← sum_add_distrib]
    refine sum_congr rfl fun x _ => ?_
    rw [← sum_add_distrib]
    refine sum_congr rfl fun s _ => ?_
    rw [← sum_add_distrib]
    refine sum_congr rfl fun v _ => ?_
    rw [hstep s x v (h x v)]
    ring
  rw [hsplit]
  congr 1
  refine sum_congr rfl fun x _ => ?_
  rw [sum_comm, mul_sum]
  refine sum_congr rfl fun v _ => ?_
  calc ∑ s, joint M s x * W.mass v * (μ v + sgn s * a v - h x v) ^ 2
      = W.mass v * ∑ s, joint M s x * (μ v + sgn s * a v - h x v) ^ 2 := by
        rw [mul_sum]
        exact sum_congr rfl fun s _ => by ring
    _ = _ := by
        rw [hmix x v (h x v), bayes]
        ring

/-- The risk excess of a predictor over the Bayes predictor. -/
theorem risk_sub_bayes {μ a : V → ℝ} (hR : R.Linear μ a) (h : X → V → ℝ) :
    risk M W R h - risk M W R (bayes M μ a) =
      ∑ x, M.ref.mass x * ∑ v, W.mass v * (bayes M μ a x v - h x v) ^ 2 := by
  rw [risk_eq M W R hR, risk_eq M W R hR]
  simp only [sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, add_zero]
  rw [add_sub_add_left_eq_sub, ← sum_sub_distrib]
  refine sum_congr rfl fun x _ => ?_
  rw [← mul_sub, ← sum_sub_distrib]
  congr 1
  exact sum_congr rfl fun v _ => by ring

/-- **The best full-snippet predictor** is `μ_v + a_v m_X`. -/
theorem bayes_optimal {μ a : V → ℝ} (hR : R.Linear μ a) (h : X → V → ℝ) :
    risk M W R (bayes M μ a) ≤ risk M W R h := by
  have e := risk_sub_bayes M W R hR h
  have : 0 ≤ ∑ x, M.ref.mass x * ∑ v, W.mass v * (bayes M μ a x v - h x v) ^ 2 :=
    sum_nonneg fun x _ => mul_nonneg (M.ref.positive x).le
      (sum_nonneg fun v _ => mul_nonneg (W.positive v).le (sq_nonneg _))
  linarith

/-- The Bayes risk: the noise plus `A·E[1 − m_X²]`. -/
theorem bayes_risk {μ a : V → ℝ} (hR : R.Linear μ a) :
    risk M W R (bayes M μ a) =
      noise M W R μ a + contrast W a * expect M.ref (fun x => 1 - M.post x ^ 2) := by
  rw [risk_eq M W R hR]
  congr 1
  unfold contrast expect
  rw [sum_mul]
  simp only [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun x _ => sum_congr rfl fun v _ => by simp only [sub_self]; ring

/-! ### The frozen code -/

variable {Z : Type*} [Finite Z] [DecidableEq Z]

/-- The code's posterior mean `m_Z = E[S | Z]`. -/
def codePost (f : X → Z) (z : Z) : ℝ := conditionalMean M.ref f M.post z

omit [Finite Z] in
theorem conditionalMean_affine (P : Law X) (f : X → Z) (hf : Function.Surjective f) (c d : ℝ)
    (g : X → ℝ) (z : Z) :
    conditionalMean P f (fun x => c + d * g x) z = c + d * conditionalMean P f g z := by
  have hpos := code_mass_pos P f hf z
  unfold conditionalMean
  have e : fiberSum P f (fun x => c + d * g x) z = c * codeMass P f z + d * fiberSum P f g z := by
    unfold codeMass fiberSum
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    refine sum_congr rfl fun x _ => ?_
    split_ifs <;> ring
  rw [e]
  field_simp

omit [Finite Z] in
/-- The code's posterior mean lies in `[−1, 1]`. -/
theorem codePost_mem (f : X → Z) (hf : Function.Surjective f) (z : Z) :
    codePost M f z ∈ Set.Icc (-1 : ℝ) 1 := by
  have hpos := code_mass_pos M.ref f hf z
  unfold codePost conditionalMean
  have hle : fiberSum M.ref f M.post z ≤ codeMass M.ref f z := by
    unfold codeMass fiberSum
    refine sum_le_sum fun x _ => ?_
    split_ifs
    · exact mul_le_mul_of_nonneg_left (by linarith [(M.post_mem x).2]) (M.ref.positive x).le
    · exact le_rfl
  have hge : -codeMass M.ref f z ≤ fiberSum M.ref f M.post z := by
    unfold codeMass fiberSum
    rw [← sum_neg_distrib]
    refine sum_le_sum fun x _ => ?_
    split_ifs
    · nlinarith [(M.post_mem x).1, M.ref.positive x]
    · simp
  constructor
  · rw [le_div_iff₀ hpos]
    linarith
  · rw [div_le_iff₀ hpos]
    linarith

/-- **The excess of a code-based predictor.** For any heads `g_v` on a frozen code `f`, the excess
squared loss above the full-snippet Bayes risk is
`A·E[(m_X − m_Z)²] + E[(g_V(Z) − μ_V − a_V m_Z)²]`. -/
theorem code_excess {μ a : V → ℝ} (hR : R.Linear μ a) (f : X → Z)
    (hf : Function.Surjective f) (g : V → Z → ℝ) :
    risk M W R (fun x v => g v (f x)) - risk M W R (bayes M μ a) =
      contrast W a * expect M.ref (fun x => (M.post x - codePost M f (f x)) ^ 2) +
      ∑ v, W.mass v *
        expect M.ref (fun x => (g v (f x) - (μ v + a v * codePost M f (f x))) ^ 2) := by
  rw [risk_sub_bayes M W R hR]
  have hv : ∀ v, expect M.ref (fun x => (bayes M μ a x v - g v (f x)) ^ 2) =
      a v ^ 2 * expect M.ref (fun x => (M.post x - codePost M f (f x)) ^ 2) +
      expect M.ref (fun x => (g v (f x) - (μ v + a v * codePost M f (f x))) ^ 2) := by
    intro v
    have h := projection_identity M.ref f hf (fun x => μ v + a v * M.post x) (g v)
    simp only [conditionalMean_affine M.ref f hf] at h
    unfold bayes codePost
    rw [h]
    unfold expect
    rw [mul_sum]
    congr 1 <;> exact sum_congr rfl fun x _ => by ring
  have e : ∑ x, M.ref.mass x * ∑ v, W.mass v * (bayes M μ a x v - g v (f x)) ^ 2 =
      ∑ v, W.mass v * expect M.ref (fun x => (bayes M μ a x v - g v (f x)) ^ 2) := by
    unfold expect
    simp only [mul_sum]
    rw [sum_comm]
    exact sum_congr rfl fun v _ => sum_congr rfl fun x _ => by ring
  rw [e]
  simp only [hv, mul_add, sum_add_distrib]
  unfold contrast
  rw [sum_mul]
  congr 1
  exact sum_congr rfl fun v _ => by ring

theorem expect_sq_nonneg (P : Law X) (u : X → ℝ) : 0 ≤ expect P (fun x => u x ^ 2) :=
  sum_nonneg fun x _ => mul_nonneg (P.positive x).le (sq_nonneg _)

/-- **The best code-based predictor** is `μ_v + a_v m_Z`. -/
theorem code_optimal {μ a : V → ℝ} (hR : R.Linear μ a) (f : X → Z)
    (hf : Function.Surjective f) (g : V → Z → ℝ) :
    risk M W R (fun x v => μ v + a v * codePost M f (f x)) ≤ risk M W R (fun x v => g v (f x)) := by
  have h1 := code_excess M W R hR f hf g
  have h2 := code_excess M W R hR f hf (fun v z => μ v + a v * codePost M f z)
  have hz : ∑ v, W.mass v * expect M.ref (fun x =>
      (μ v + a v * codePost M f (f x) - (μ v + a v * codePost M f (f x))) ^ 2) = 0 := by
    simp [expect]
  have hn : 0 ≤ ∑ v, W.mass v * expect M.ref (fun x =>
      (g v (f x) - (μ v + a v * codePost M f (f x))) ^ 2) :=
    sum_nonneg fun v _ => mul_nonneg (W.positive v).le (expect_sq_nonneg _ _)
  rw [hz, add_zero] at h2
  linarith

/-- **Information loss.** With `A > 0`, an excess of at most `η` limits the loss of source
information in posterior-mean squared error to `η/A`. -/
theorem info_loss_le {μ a : V → ℝ} (hR : R.Linear μ a) (f : X → Z) (hf : Function.Surjective f)
    (g : V → Z → ℝ) (hA : 0 < contrast W a) {η : ℝ}
    (hη : risk M W R (fun x v => g v (f x)) - risk M W R (bayes M μ a) ≤ η) :
    expect M.ref (fun x => (M.post x - codePost M f (f x)) ^ 2) ≤ η / contrast W a := by
  rw [code_excess M W R hR f hf g] at hη
  have hn : 0 ≤ ∑ v, W.mass v * expect M.ref (fun x =>
      (g v (f x) - (μ v + a v * codePost M f (f x))) ^ 2) :=
    sum_nonneg fun v _ => mul_nonneg (W.positive v).le (expect_sq_nonneg _ _)
  rw [le_div_iff₀ hA]
  linarith

omit [Finite Z] [DecidableEq Z] in
/-- **Zero contrast.** If every context has zero contrast, any encoder with the heads `μ_v`, a
constant encoder included, attains the full-snippet Bayes risk. -/
theorem zero_contrast_optimal {μ a : V → ℝ} (hR : R.Linear μ a) (ha : ∀ v, a v = 0) :
    risk M W R (fun _ v => μ v) = risk M W R (bayes M μ a) := by
  have e := risk_sub_bayes M W R hR (fun _ v => μ v)
  have hz : ∑ x, M.ref.mass x * ∑ v, W.mass v * (bayes M μ a x v - μ v) ^ 2 = 0 := by
    simp [bayes, ha]
  linarith

/-! ### Geometry of the decoded profiles -/

/-- The decoded profile at posterior mean `m`: `v ↦ μ_v + a_v m`. -/
def profile (μ a : V → ℝ) (m : ℝ) (v : V) : ℝ := μ v + a v * m

/-- The weighted RMS distance between two profiles. -/
def rms (W : Law V) (p q : V → ℝ) : ℝ := Real.sqrt (∑ v, W.mass v * (p v - q v) ^ 2)

/-- **The decoded distance** is `√A·|m − m′|`. -/
theorem decoded_distance (μ a : V → ℝ) (m m' : ℝ) :
    rms W (profile μ a m) (profile μ a m') = Real.sqrt (contrast W a) * |m - m'| := by
  unfold rms profile contrast
  have e : ∑ v, W.mass v * (μ v + a v * m - (μ v + a v * m')) ^ 2 =
      (∑ v, W.mass v * a v ^ 2) * (m - m') ^ 2 := by
    rw [sum_mul]
    exact sum_congr rfl fun v _ => by ring
  rw [e, Real.sqrt_mul (sum_nonneg fun v _ => mul_nonneg (W.positive v).le (sq_nonneg _)),
    Real.sqrt_sq_eq_abs]

omit [Fintype V] in
/-- **The decoded profiles lie on the segment** between the two source profiles. -/
theorem profile_segment (μ a : V → ℝ) (m : ℝ) (v : V) :
    profile μ a m v = (1 + m) / 2 * profile μ a 1 v + (1 - m) / 2 * profile μ a (-1) v := by
  unfold profile
  ring

omit [Fintype V] in
/-- An ambiguous snippet's profile is an interior point of the segment. -/
theorem profile_interior {m : ℝ} (hm : m ∈ Set.Ioo (-1 : ℝ) 1) :
    0 < (1 + m) / 2 ∧ (1 + m) / 2 < 1 := by
  constructor <;> linarith [hm.1, hm.2]

omit [Finite Z] in
/-- The code pseudometric: the decoded distance between two codes. -/
theorem code_distance {μ a : V → ℝ} (f : X → Z) (z z' : Z) :
    rms W (profile μ a (codePost M f z)) (profile μ a (codePost M f z')) =
      Real.sqrt (contrast W a) * |codePost M f z - codePost M f z'| :=
  decoded_distance W μ a _ _

/-- The weighted profile embedding into Euclidean space. -/
def emb (W : Law V) (p : V → ℝ) : EuclideanSpace ℝ V :=
  WithLp.toLp 2 fun v => Real.sqrt (W.mass v) * p v

theorem rms_eq_dist (W : Law V) (p q : V → ℝ) : rms W p q = dist (emb W p) (emb W q) := by
  rw [EuclideanSpace.dist_eq, rms]
  congr 1
  refine sum_congr rfl fun v _ => ?_
  simp only [emb, PiLp.toLp_apply, Real.dist_eq, sq_abs]
  rw [← mul_sub, mul_pow, Real.sq_sqrt (W.positive v).le]

theorem rms_sq (W : Law V) (p q : V → ℝ) : rms W p q ^ 2 = ∑ v, W.mass v * (p v - q v) ^ 2 :=
  Real.sq_sqrt (sum_nonneg fun v _ => mul_nonneg (W.positive v).le (sq_nonneg _))

/-- Fitted versus optimal decoded distance at one pair, both endpoints counted. -/
theorem fitted_pair_error (W : Law V) (p p' q q' : V → ℝ) :
    (rms W p p' - rms W q q') ^ 2 ≤ 2 * rms W p q ^ 2 + 2 * rms W p' q' ^ 2 := by
  have h := dist_dist_dist_le (emb W p) (emb W p') (emb W q) (emb W q')
  rw [← rms_eq_dist, ← rms_eq_dist, ← rms_eq_dist, ← rms_eq_dist, Real.dist_eq] at h
  have h0 : 0 ≤ rms W p q := Real.sqrt_nonneg _
  have h1 : 0 ≤ rms W p' q' := Real.sqrt_nonneg _
  have habs : |rms W p p' - rms W q q'| ≤ rms W p q + rms W p' q' := h
  have hsq : (rms W p p' - rms W q q') ^ 2 ≤ (rms W p q + rms W p' q') ^ 2 := by
    rw [← sq_abs]
    exact pow_le_pow_left₀ (abs_nonneg _) habs 2
  nlinarith [sq_nonneg (rms W p q - rms W p' q')]

/-- **Fitted heads.** Over two independent snippet draws, the mean-square error of the distance
computed with fitted heads `g` is at most four times their excess risk. -/
theorem fitted_distance_error {μ a : V → ℝ} (hR : R.Linear μ a) (f : X → Z)
    (hf : Function.Surjective f) (g : V → Z → ℝ) :
    ∑ x, ∑ x', M.ref.mass x * M.ref.mass x' *
        (rms W (fun v => g v (f x)) (fun v => g v (f x')) -
          rms W (profile μ a (codePost M f (f x))) (profile μ a (codePost M f (f x')))) ^ 2 ≤
      4 * (risk M W R (fun x v => g v (f x)) - risk M W R (bayes M μ a)) := by
  obtain ⟨e, he⟩ : ∃ e : X → ℝ,
      e = fun x => ∑ v, W.mass v * (g v (f x) - (μ v + a v * codePost M f (f x))) ^ 2 := ⟨_, rfl⟩
  have hpt : ∀ x x', (rms W (fun v => g v (f x)) (fun v => g v (f x')) -
      rms W (profile μ a (codePost M f (f x))) (profile μ a (codePost M f (f x')))) ^ 2 ≤
      2 * e x + 2 * e x' := by
    intro x x'
    have h := fitted_pair_error W (fun v => g v (f x)) (fun v => g v (f x'))
      (profile μ a (codePost M f (f x))) (profile μ a (codePost M f (f x')))
    rw [rms_sq, rms_sq] at h
    simpa [he, profile] using h
  have htot : ∑ x, M.ref.mass x = 1 := M.ref.total
  have hsum : ∑ x, ∑ x', M.ref.mass x * M.ref.mass x' * (2 * e x + 2 * e x') =
      4 * ∑ x, M.ref.mass x * e x := by
    have e1 : ∑ x, ∑ x', M.ref.mass x * M.ref.mass x' * (2 * e x + 2 * e x') =
        2 * ∑ x, ∑ x', (M.ref.mass x * e x) * M.ref.mass x' +
          2 * ∑ x, ∑ x', M.ref.mass x * (M.ref.mass x' * e x') := by
      rw [mul_sum, mul_sum, ← sum_add_distrib]
      refine sum_congr rfl fun x _ => ?_
      rw [mul_sum, mul_sum, ← sum_add_distrib]
      exact sum_congr rfl fun x' _ => by ring
    rw [e1, ← Fintype.sum_mul_sum, ← Fintype.sum_mul_sum, htot]
    ring
  have hexc := code_excess M W R hR f hf g
  have hE : ∑ x, M.ref.mass x * e x =
      ∑ v, W.mass v *
        expect M.ref (fun x => (g v (f x) - (μ v + a v * codePost M f (f x))) ^ 2) := by
    simp only [he, expect, mul_sum]
    rw [sum_comm]
    exact sum_congr rfl fun v _ => sum_congr rfl fun x _ => by ring
  have hA : 0 ≤ contrast W a * expect M.ref (fun x => (M.post x - codePost M f (f x)) ^ 2) :=
    mul_nonneg (contrast_nonneg W a) (expect_sq_nonneg _ _)
  calc _ ≤ ∑ x, ∑ x', M.ref.mass x * M.ref.mass x' * (2 * e x + 2 * e x') :=
        sum_le_sum fun x _ => sum_le_sum fun x' _ =>
          mul_le_mul_of_nonneg_left (hpt x x')
            (mul_nonneg (M.ref.positive x).le (M.ref.positive x').le)
    _ = 4 * ∑ x, M.ref.mass x * e x := hsum
    _ ≤ _ := by rw [hE, hexc]; linarith

/-! ### Source matches -/

/-- **The posterior probability of a match** for two independent snippets is `(1 + m m′)/2`. -/
theorem match_posterior (x x' : X) :
    ∑ s, joint M s x * joint M s x' =
      M.ref.mass x * M.ref.mass x' * ((1 + M.post x * M.post x') / 2) := by
  simp only [Fintype.sum_bool, joint, sgn_true, sgn_false]
  ring

omit [Fintype X] in
theorem sum_sum_half [Fintype X] (u u' w w' : X → ℝ) :
    ∑ x, ∑ x', (u x * u' x' + w x * w' x') / 2 =
      ((∑ x, u x) * (∑ x, u' x) + (∑ x, w x) * (∑ x, w' x)) / 2 := by
  rw [Fintype.sum_mul_sum, Fintype.sum_mul_sum, ← sum_add_distrib, sum_div]
  exact sum_congr rfl fun x _ => by rw [← sum_add_distrib, sum_div]

omit [Finite Z] in
/-- **The code-based match probability** is `(1 + m_Z m_Z′)/2`, with the codes' masses. -/
theorem code_match_posterior (f : X → Z) (hf : Function.Surjective f) (z z' : Z) :
    ∑ x, ∑ x', (if f x = z then 1 else 0) * (if f x' = z' then 1 else 0) *
        (M.ref.mass x * M.ref.mass x' * ((1 + M.post x * M.post x') / 2)) =
      codeMass M.ref f z * codeMass M.ref f z' *
        ((1 + codePost M f z * codePost M f z') / 2) := by
  have hu : ∀ w, (∑ x, if f x = w then M.ref.mass x else 0) = codeMass M.ref f w := fun w => by
    unfold codeMass fiberSum
    simp only [mul_one]
  have hv : ∀ w, (∑ x, if f x = w then M.ref.mass x * M.post x else 0) =
      codeMass M.ref f w * codePost M f w := fun w => by
    have hpos := code_mass_pos M.ref f hf w
    have h : codeMass M.ref f w * codePost M f w = fiberSum M.ref f M.post w := by
      unfold codePost conditionalMean
      field_simp
    rw [h]
    rfl
  have e : ∀ x x', (if f x = z then (1 : ℝ) else 0) * (if f x' = z' then 1 else 0) *
      (M.ref.mass x * M.ref.mass x' * ((1 + M.post x * M.post x') / 2)) =
      ((if f x = z then M.ref.mass x else 0) * (if f x' = z' then M.ref.mass x' else 0) +
        (if f x = z then M.ref.mass x * M.post x else 0) *
          (if f x' = z' then M.ref.mass x' * M.post x' else 0)) / 2 := by
    intro x x'
    split_ifs <;> ring
  rw [sum_congr rfl fun x _ => sum_congr rfl fun x' _ => e x x', sum_sum_half, hu, hu, hv, hv]
  ring

/-- The Brier risk of a match forecast `π` for two independent snippets. -/
def brier (π : X → X → ℝ) : ℝ :=
  ∑ x, ∑ x', ∑ s, ∑ s', joint M s x * joint M s' x' * ((if s = s' then 1 else 0) - π x x') ^ 2

theorem brier_eq (π : X → X → ℝ) :
    brier M π = ∑ x, ∑ x', M.ref.mass x * M.ref.mass x' *
      ((1 + M.post x * M.post x') / 2 * (1 - (1 + M.post x * M.post x') / 2) +
        ((1 + M.post x * M.post x') / 2 - π x x') ^ 2) := by
  unfold brier
  refine sum_congr rfl fun x _ => sum_congr rfl fun x' _ => ?_
  simp only [Fintype.sum_bool, joint, sgn_true, sgn_false]
  norm_num
  ring

/-- **The excess Brier risk** of the code-based match probability is `(K² − L²)/4`,
`K = E[m_X²]`, `L = E[m_Z²]`. -/
theorem brier_excess (f : X → Z) (hf : Function.Surjective f) :
    brier M (fun x x' => (1 + codePost M f (f x) * codePost M f (f x')) / 2) -
        brier M (fun x x' => (1 + M.post x * M.post x') / 2) =
      (expect M.ref (fun x => M.post x ^ 2) ^ 2 -
        expect M.ref (fun x => codePost M f (f x) ^ 2) ^ 2) / 4 := by
  have hL : expect M.ref (fun x => M.post x * codePost M f (f x)) =
      expect M.ref (fun x => codePost M f (f x) ^ 2) := by
    have h := encoded_expect M.ref f hf M.post (codePost M f)
    simp only [sq]
    exact h
  have hfac : ∀ u : X → ℝ, ∑ x, ∑ x', M.ref.mass x * M.ref.mass x' * (u x * u x') =
      expect M.ref u ^ 2 := by
    intro u
    unfold expect
    rw [sq, Fintype.sum_mul_sum]
    exact sum_congr rfl fun x _ => sum_congr rfl fun x' _ => by ring
  rw [brier_eq, brier_eq, ← sum_sub_distrib]
  calc _ = ∑ x, ∑ x', (1 / 4 * (M.ref.mass x * M.ref.mass x' * (M.post x ^ 2 * M.post x' ^ 2)) -
        1 / 2 * (M.ref.mass x * M.ref.mass x' * ((M.post x * codePost M f (f x)) *
          (M.post x' * codePost M f (f x')))) +
        1 / 4 * (M.ref.mass x * M.ref.mass x' *
          (codePost M f (f x) ^ 2 * codePost M f (f x') ^ 2))) := by
        refine sum_congr rfl fun x _ => ?_
        rw [← sum_sub_distrib]
        exact sum_congr rfl fun x' _ => by ring
    _ = 1 / 4 * ∑ x, ∑ x', M.ref.mass x * M.ref.mass x' * (M.post x ^ 2 * M.post x' ^ 2) -
        1 / 2 * ∑ x, ∑ x', M.ref.mass x * M.ref.mass x' * ((M.post x * codePost M f (f x)) *
          (M.post x' * codePost M f (f x'))) +
        1 / 4 * ∑ x, ∑ x', M.ref.mass x * M.ref.mass x' *
          (codePost M f (f x) ^ 2 * codePost M f (f x') ^ 2) := by
        simp only [sum_add_distrib, sum_sub_distrib, ← mul_sum]
    _ = _ := by
        rw [hfac (fun x => M.post x ^ 2), hfac (fun x => M.post x * codePost M f (f x)),
          hfac (fun x => codePost M f (f x) ^ 2), hL]
        ring

/-- **The match bound.** With `A > 0` and code excess at most `η`, the excess Brier risk of the
code-based match probability is at most `η/(2A)`. -/
theorem brier_excess_le {μ a : V → ℝ} (hR : R.Linear μ a) (f : X → Z)
    (hf : Function.Surjective f) (g : V → Z → ℝ) (hA : 0 < contrast W a) {η : ℝ}
    (hη : risk M W R (fun x v => g v (f x)) - risk M W R (bayes M μ a) ≤ η) :
    (expect M.ref (fun x => M.post x ^ 2) ^ 2 -
        expect M.ref (fun x => codePost M f (f x) ^ 2) ^ 2) / 4 ≤ η / (2 * contrast W a) := by
  set K := expect M.ref (fun x => M.post x ^ 2) with hK
  set L := expect M.ref (fun x => codePost M f (f x) ^ 2) with hL
  have hloss := info_loss_le M W R hR f hf g hA hη
  have hKL : expect M.ref (fun x => (M.post x - codePost M f (f x)) ^ 2) = K - L := by
    have h := encoded_expect M.ref f hf M.post (codePost M f)
    have e : expect M.ref (fun x => (M.post x - codePost M f (f x)) ^ 2) =
        K - 2 * expect M.ref (fun x => M.post x * codePost M f (f x)) + L := by
      simp only [hK, hL, expect, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
      exact sum_congr rfl fun x _ => by ring
    rw [e]
    have h' : expect M.ref (fun x => M.post x * codePost M f (f x)) = L := by
      rw [hL]
      simp only [sq]
      exact h
    rw [h']
    ring
  have hK1 : K ≤ 1 := by
    have : K ≤ expect M.ref (fun _ => 1) :=
      sum_le_sum fun x _ => mul_le_mul_of_nonneg_left
        (by nlinarith [(M.post_mem x).1, (M.post_mem x).2]) (M.ref.positive x).le
    simpa [expect, M.ref.total] using this
  have hL1 : L ≤ 1 := by
    have : L ≤ expect M.ref (fun _ => 1) :=
      sum_le_sum fun x _ => mul_le_mul_of_nonneg_left
        (by nlinarith [(codePost_mem M f hf (f x)).1, (codePost_mem M f hf (f x)).2])
        (M.ref.positive x).le
    simpa [expect, M.ref.total] using this
  have hL0 : 0 ≤ L := expect_sq_nonneg _ _
  have hKL0 : 0 ≤ K - L := hKL ▸ expect_sq_nonneg _ _
  rw [hKL] at hloss
  rw [le_div_iff₀ (by positivity)]
  have hsum : K + L ≤ 2 := by linarith
  have hprod : (K - L) * (K + L) ≤ η / contrast W a * 2 :=
    mul_le_mul hloss hsum (by linarith) (le_trans hKL0 hloss)
  have hη' : η / contrast W a * contrast W a = η := div_mul_cancel₀ η hA.ne'
  nlinarith

/-! ### Euclidean shape -/

omit [Fintype V] in
/-- **A Euclidean margin** under a declared Lipschitz decoder and a uniform prediction error. -/
theorem euclidean_margin {μ a : V → ℝ} {f : X → ℝ} {g : V → ℝ → ℝ} {Lip ε : ℝ}
    (hL : ∀ v z z', |g v z - g v z'| ≤ Lip * |z - z'|)
    (hε : ∀ x v, |g v (f x) - bayes M μ a x v| ≤ ε) (x x' : X) (v : V) :
    |a v| * |M.post x - M.post x'| - 2 * ε ≤ Lip * |f x - f x'| := by
  have h1 := hε x v
  have h2 := hε x' v
  have h3 := hL v (f x) (f x')
  have e : |a v| * |M.post x - M.post x'| = |bayes M μ a x v - bayes M μ a x' v| := by
    rw [← abs_mul]
    congr 1
    unfold bayes
    ring
  have htri : |bayes M μ a x v - bayes M μ a x' v| ≤
      |g v (f x) - bayes M μ a x v| + |g v (f x) - g v (f x')| +
        |g v (f x') - bayes M μ a x' v| := by
    calc |bayes M μ a x v - bayes M μ a x' v|
        = |(-(g v (f x) - bayes M μ a x v)) + (g v (f x) - g v (f x')) +
            (g v (f x') - bayes M μ a x' v)| := by congr 1; ring
      _ ≤ |-(g v (f x) - bayes M μ a x v)| + |g v (f x) - g v (f x')| +
            |g v (f x') - bayes M μ a x' v| := abs_add_three _ _ _
      _ = _ := by rw [abs_neg]
  linarith

/-- What a mean excess says about one snippet: `p(x) w_v (g_v(f x) − μ_v − a_v m_X(x))²` is at most
the excess, so a rare snippet can stay ambiguous while the mean risk is small. -/
theorem pointwise_from_mean {μ a : V → ℝ} (hR : R.Linear μ a) (h : X → V → ℝ) (x : X) (v : V) :
    M.ref.mass x * W.mass v * (bayes M μ a x v - h x v) ^ 2 ≤
      risk M W R h - risk M W R (bayes M μ a) := by
  rw [risk_sub_bayes M W R hR]
  have hx : M.ref.mass x * (W.mass v * (bayes M μ a x v - h x v) ^ 2) ≤
      M.ref.mass x * ∑ v, W.mass v * (bayes M μ a x v - h x v) ^ 2 :=
    mul_le_mul_of_nonneg_left
      (single_le_sum (f := fun v => W.mass v * (bayes M μ a x v - h x v) ^ 2)
      (fun v _ => mul_nonneg (W.positive v).le (sq_nonneg _)) (mem_univ v))
      (M.ref.positive x).le
  have hall := single_le_sum (f := fun x => M.ref.mass x * ∑ v, W.mass v *
      (bayes M μ a x v - h x v) ^ 2)
    (fun x _ => mul_nonneg (M.ref.positive x).le
      (sum_nonneg fun v _ => mul_nonneg (W.positive v).le (sq_nonneg _))) (mem_univ x)
  calc M.ref.mass x * W.mass v * (bayes M μ a x v - h x v) ^ 2
      = M.ref.mass x * (W.mass v * (bayes M μ a x v - h x v) ^ 2) := by ring
    _ ≤ _ := hx.trans hall

/-! ### How much listening supplies evidence -/

/-- The oracle told the speaker predicts `μ_v + S a_v`; its risk is the noise. -/
def oracleRisk (μ a : V → ℝ) : ℝ :=
  ∑ x, ∑ s, ∑ v, joint M s x * W.mass v *
    ∑ t, R.mass s x v t * (R.value t - (μ v + sgn s * a v)) ^ 2

/-- **The gap to the oracle** is `A·E[1 − m_X²]`. -/
theorem oracle_gap {μ a : V → ℝ} (hR : R.Linear μ a) :
    risk M W R (bayes M μ a) - oracleRisk M W R μ a =
      contrast W a * expect M.ref (fun x => 1 - M.post x ^ 2) := by
  rw [bayes_risk M W R hR]
  unfold oracleRisk noise
  ring

/-- `(p + q)/2·(1 − m²)` with `m = (p − q)/(p + q)`: the harmonic mean `2pq/(p + q)`. -/
def harm (p q : ℝ) : ℝ := 2 * p * q / (p + q)

theorem harm_eq {p q : ℝ} (hpq : 0 < p + q) :
    (p + q) / 2 * (1 - ((p - q) / (p + q)) ^ 2) = harm p q := by
  unfold harm
  field_simp
  ring

theorem harm_le_sqrt {p q : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q) : harm p q ≤ Real.sqrt (p * q) := by
  unfold harm
  rcases (add_nonneg hp hq).eq_or_lt with h0 | hpos
  · rw [← h0, div_zero]
    exact Real.sqrt_nonneg _
  rw [div_le_iff₀ hpos]
  have hs := Real.sq_sqrt (mul_nonneg hp hq)
  have hamgm : 2 * Real.sqrt (p * q) ≤ p + q := by
    nlinarith [sq_nonneg (Real.sqrt p - Real.sqrt q), Real.sq_sqrt hp, Real.sq_sqrt hq,
      Real.sqrt_mul hp q, Real.sqrt_nonneg p, Real.sqrt_nonneg q]
  nlinarith [Real.sqrt_nonneg (p * q)]

/-- **The listening bound.** For `n` conditionally independent draws with one-draw laws `P₊, P₋`,
the reference-weighted `1 − m_X²`, summed over all draw sequences, is at most `ρⁿ`,
`ρ = Σ_y √(P₊(y) P₋(y))`. -/
theorem listening_bound {Y : Type*} [Fintype Y] (P Q : Y → ℝ) (hP : ∀ y, 0 ≤ P y)
    (hQ : ∀ y, 0 ≤ Q y) (n : ℕ) :
    ∑ ys : Fin n → Y, harm (∏ i, P (ys i)) (∏ i, Q (ys i)) ≤
      (∑ y, Real.sqrt (P y * Q y)) ^ n := by
  have hpow : (∑ y, Real.sqrt (P y * Q y)) ^ n =
      ∑ ys : Fin n → Y, ∏ i, Real.sqrt (P (ys i) * Q (ys i)) := by
    rw [sum_pow', Fintype.piFinset_univ]
  rw [hpow]
  refine sum_le_sum fun ys _ => ?_
  have hp : 0 ≤ ∏ i, P (ys i) := prod_nonneg fun i _ => hP _
  have hq : 0 ≤ ∏ i, Q (ys i) := prod_nonneg fun i _ => hQ _
  calc harm (∏ i, P (ys i)) (∏ i, Q (ys i)) ≤ Real.sqrt ((∏ i, P (ys i)) * ∏ i, Q (ys i)) :=
        harm_le_sqrt hp hq
    _ = ∏ i, Real.sqrt (P (ys i) * Q (ys i)) := by
        rw [← prod_mul_distrib, Real.sqrt_prod _ fun i _ => mul_nonneg (hP _) (hQ _)]

/-- **Sharpness.** If each draw is either shared by the two voices or reveals its source, the
listening bound holds with equality. -/
theorem listening_sharp {Y : Type*} [Fintype Y] (P Q : Y → ℝ) (hP : ∀ y, 0 ≤ P y)
    (hQ : ∀ y, 0 ≤ Q y) (hshare : ∀ y, P y = Q y ∨ P y * Q y = 0) (n : ℕ) :
    ∑ ys : Fin n → Y, harm (∏ i, P (ys i)) (∏ i, Q (ys i)) =
      (∑ y, Real.sqrt (P y * Q y)) ^ n := by
  rw [sum_pow', Fintype.piFinset_univ]
  refine sum_congr rfl fun ys _ => ?_
  rw [← Real.sqrt_prod _ fun i _ => mul_nonneg (hP _) (hQ _), prod_mul_distrib]
  by_cases hall : ∀ i, P (ys i) = Q (ys i)
  · have e : ∏ i, P (ys i) = ∏ i, Q (ys i) := prod_congr rfl fun i _ => hall i
    rw [← e]
    set p := ∏ i, P (ys i)
    have hp : 0 ≤ p := prod_nonneg fun i _ => hP _
    rw [Real.sqrt_mul_self hp]
    unfold harm
    rcases hp.eq_or_lt with h0 | hpos
    · rw [← h0]
      simp
    · field_simp
      ring
  · obtain ⟨i, hi⟩ := not_forall.1 hall
    have h0 : P (ys i) * Q (ys i) = 0 := (hshare (ys i)).resolve_left hi
    have hz : (∏ j, P (ys j)) * ∏ j, Q (ys j) = 0 := by
      rw [← prod_mul_distrib]
      exact prod_eq_zero (mem_univ i) h0
    rw [hz, Real.sqrt_zero]
    unfold harm
    rw [mul_assoc, hz, mul_zero, zero_div]

/-! ### Label exchange -/

/-- Exchanging the source labels: the posterior mean changes sign. -/
def SourceModel.flip : SourceModel X where
  ref := M.ref
  post x := -M.post x
  post_mem x := ⟨by linarith [(M.post_mem x).2], by linarith [(M.post_mem x).1]⟩
  balanced := by
    have h := M.balanced
    unfold expect at h ⊢
    simp only [mul_neg, sum_neg_distrib, h, neg_zero]

/-- **Label exchange.** The flipped model's joint law is the original with the labels exchanged. -/
theorem joint_flip (s : Bool) (x : X) : joint M.flip s x = joint M (!s) x := by
  cases s <;> simp only [joint, SourceModel.flip, sgn_true, sgn_false, Bool.not_true,
    Bool.not_false] <;> ring

omit [Fintype V] in
/-- Negating the contrasts and the posterior mean leaves every decoded profile unchanged. -/
theorem profile_exchange (μ a : V → ℝ) (m : ℝ) :
    profile μ (fun v => -a v) (-m) = profile μ a m := by
  funext v
  unfold profile
  ring

theorem contrast_exchange (a : V → ℝ) : contrast W (fun v => -a v) = contrast W a := by
  unfold contrast
  simp

omit [Finite Z] in
/-- A posterior mean that factors through the code is the code's posterior mean. -/
theorem codePost_of_factor (f : X → Z) (hf : Function.Surjective f) (q : Z → ℝ)
    (hq : ∀ x, M.post x = q (f x)) (z : Z) : codePost M f z = q z := by
  have hpos := code_mass_pos M.ref f hf z
  unfold codePost conditionalMean
  have e : M.post = fun x => q (f x) := funext hq
  rw [e, fiber_encoded]
  field_simp

/-! ### Harmonic blocks -/

/-- The pitch of a reference block: pitch three or pitch four. -/
def pitchOf (b : Bool) : Haar.Pitch := if b then .four else .three

/-- The second-harmonic power fraction of the three levels: `1/4`, `1/2` (shared), `3/4`. -/
def level (l : Fin 3) : ℝ := (1 + (l : ℕ)) / 4

/-- A reference snippet: a pitch and a level. -/
abbrev Snippet := Bool × Fin 3

/-- The actual harmonic block of a snippet. -/
def block (x : Snippet) : Haar.Site → ℝ := Haar.signal (pitchOf x.1) (level x.2) 0 0

theorem level_mem (l : Fin 3) : level l ∈ Set.Icc (0 : ℝ) 1 := by
  have h := l.isLt
  have h2 : ((l : ℕ) : ℝ) ≤ 2 := by exact_mod_cast (by omega : (l : ℕ) ≤ 2)
  unfold level
  constructor
  · positivity
  · linarith

theorem level_injective : Function.Injective level := by
  intro l l' h
  unfold level at h
  have e : ((l : ℕ) : ℝ) = (l' : ℕ) := by linarith
  exact Fin.ext (by exact_mod_cast e)

theorem pitchOf_injective : Function.Injective pitchOf := by
  intro b b' h
  cases b <;> cases b' <;> simp_all [pitchOf]

/-- Distinct snippets are distinct waveforms, read apart by the Haar measurement. -/
theorem block_injective : Function.Injective block := by
  intro x y h
  have hm : Haar.measured (block x) = Haar.measured (block y) := by rw [h]
  obtain ⟨hp, ht⟩ := Haar.three_scale_identification (pitchOf x.1) (pitchOf y.1)
    (level_mem x.2) (level_mem y.2) 0 0 0 0 hm
  exact Prod.ext (pitchOf_injective hp) (level_injective ht)

/-- The reference law: each source draws a pitch uniformly; source `+` then the high or shared
level, source `−` the low or shared level, each with probability one half. -/
def snippetMass (x : Snippet) : ℝ := if (x.2 : ℕ) = 1 then 1 / 4 else 1 / 8

def snippetLaw : Law Snippet where
  mass := snippetMass
  positive x := by
    unfold snippetMass
    split_ifs <;> norm_num
  total := by
    norm_num [Fintype.sum_prod_type, Fin.sum_univ_three, Fintype.sum_bool, snippetMass]

/-- The harmonic-block model: posterior mean `−1, 0, 1` on the low, shared and high levels. -/
def harmonicModel : SourceModel Snippet where
  ref := snippetLaw
  post x := ((x.2 : ℕ) : ℝ) - 1
  post_mem x := by
    have h := x.2.isLt
    have h2 : ((x.2 : ℕ) : ℝ) ≤ 2 := by exact_mod_cast (by omega : (x.2 : ℕ) ≤ 2)
    have h0 : (0 : ℝ) ≤ ((x.2 : ℕ) : ℝ) := Nat.cast_nonneg _
    constructor <;> linarith
  balanced := by
    norm_num [expect, snippetLaw, Fintype.sum_prod_type, Fin.sum_univ_three, Fintype.sum_bool,
      snippetMass]

/-- Two contexts with equal weight. -/
def contextLaw : Law Bool where
  mass _ := 1 / 2
  positive _ := by norm_num
  total := by norm_num [Fintype.sum_bool]

def center (_ : Bool) : ℝ := 1 / 2

/-- The contrasts `1/8` and `1/16` of the second-harmonic fraction across the sources. -/
def harmonicContrast (v : Bool) : ℝ := if v then 1 / 16 else 1 / 8

/-- The measured response: the second-harmonic fraction `3/4` or `1/4` of a fresh block from the
same source, with mean `1/2 + S a_v`. -/
def harmonicResponse (a : Bool → ℝ) (ha : ∀ v, |a v| ≤ 1 / 4) : Response Snippet Bool Bool where
  mass s _ v t := if t then 1 / 2 + 2 * sgn s * a v else 1 / 2 - 2 * sgn s * a v
  nonneg s _ v t := by
    rcases abs_le.1 (ha v) with ⟨h1, h2⟩
    cases s <;> cases t <;> simp <;> linarith
  total s _ v := by
    simp only [Fintype.sum_bool, if_true, Bool.false_eq_true, if_false]
    ring
  value t := if t then 3 / 4 else 1 / 4

theorem harmonicResponse_linear (a : Bool → ℝ) (ha : ∀ v, |a v| ≤ 1 / 4) :
    (harmonicResponse a ha).Linear center a := by
  intro s x v
  simp only [harmonicResponse, center, Fintype.sum_bool, if_true, Bool.false_eq_true, if_false]
  ring

theorem harmonicContrast_bound (v : Bool) : |harmonicContrast v| ≤ 1 / 4 := by
  unfold harmonicContrast
  split_ifs <;> norm_num [abs_of_pos]

/-- The informative response. -/
def informativeResponse : Response Snippet Bool Bool :=
  harmonicResponse harmonicContrast harmonicContrast_bound

theorem harmonic_contrast : contrast contextLaw harmonicContrast = 5 / 512 := by
  norm_num [contrast, contextLaw, harmonicContrast, Fintype.sum_bool]

/-- The shared level is an ambiguous reference: its posterior mean is strictly inside `(−1, 1)`,
while the low and high levels identify the source. -/
theorem harmonic_posteriors (b : Bool) :
    harmonicModel.post (b, 0) = -1 ∧ harmonicModel.post (b, 1) = 0 ∧
      harmonicModel.post (b, 2) = 1 ∧ harmonicModel.post (b, 1) ∈ Set.Ioo (-1 : ℝ) 1 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num [harmonicModel]

theorem snd_surjective : Function.Surjective (Prod.snd : Snippet → Fin 3) :=
  fun l => ⟨(false, l), rfl⟩

theorem fst_surjective : Function.Surjective (Prod.fst : Snippet → Bool) :=
  fun b => ⟨(b, 0), rfl⟩

/-- Keeping the level and dropping the pitch keeps the posterior mean: the pitch is a nuisance. -/
theorem level_code_post (l : Fin 3) : codePost harmonicModel Prod.snd l = ((l : ℕ) : ℝ) - 1 :=
  codePost_of_factor harmonicModel Prod.snd snd_surjective (fun l => ((l : ℕ) : ℝ) - 1)
    (fun _ => rfl) l

/-- Keeping the pitch and dropping the level loses the source: the code's posterior mean is `0`. -/
theorem pitch_code_post (b : Bool) : codePost harmonicModel Prod.fst b = 0 := by
  unfold codePost conditionalMean
  have h : fiberSum harmonicModel.ref Prod.fst harmonicModel.post b = 0 := by
    unfold fiberSum
    rw [Fintype.sum_prod_type]
    cases b <;> norm_num [Fin.sum_univ_three, Fintype.sum_bool, harmonicModel, snippetLaw,
      snippetMass]
  rw [h, zero_div]

/-- **The decomposition on harmonic blocks, informative contexts.** With the pitch-only code and
its best heads, the excess is `A·E[m_X²] = (5/512)·(1/2)`; with the level code it is zero. -/
theorem harmonic_excess :
    risk harmonicModel contextLaw informativeResponse
        (fun x v => center v + harmonicContrast v * codePost harmonicModel Prod.fst x.1) -
      risk harmonicModel contextLaw informativeResponse
        (bayes harmonicModel center harmonicContrast) = 5 / 1024 ∧
    risk harmonicModel contextLaw informativeResponse
        (fun x v => center v + harmonicContrast v * codePost harmonicModel Prod.snd x.2) =
      risk harmonicModel contextLaw informativeResponse
        (bayes harmonicModel center harmonicContrast) := by
  have hR := harmonicResponse_linear harmonicContrast harmonicContrast_bound
  constructor
  · have h := code_excess harmonicModel contextLaw informativeResponse hR Prod.fst fst_surjective
      (fun v b => center v + harmonicContrast v * codePost harmonicModel Prod.fst b)
    rw [h, harmonic_contrast]
    simp only [pitch_code_post, sub_self, mul_zero, add_zero, sub_zero]
    norm_num [expect, harmonicModel, snippetLaw, snippetMass, Fintype.sum_prod_type,
      Fin.sum_univ_three, Fintype.sum_bool]
  · have h : (fun x v => center v + harmonicContrast v * codePost harmonicModel Prod.snd x.2) =
        bayes harmonicModel center harmonicContrast := by
      funext x v
      rw [level_code_post]
      rfl
    rw [h]

/-- **The match bound on harmonic blocks.** Two pitches per speaker, two contexts: the pitch-only
code has excess Brier risk `(K² − L²)/4 = 1/16`, within the bound `η/(2A) = 1/4`. -/
theorem harmonic_match :
    brier harmonicModel (fun x x' => (1 + codePost harmonicModel Prod.fst x.1 *
        codePost harmonicModel Prod.fst x'.1) / 2) -
      brier harmonicModel (fun x x' => (1 + harmonicModel.post x * harmonicModel.post x') / 2) =
      1 / 16 ∧
    (1 / 16 : ℝ) ≤ (5 / 1024) / (2 * contrast contextLaw harmonicContrast) := by
  constructor
  · rw [brier_excess harmonicModel Prod.fst fst_surjective]
    simp only [pitch_code_post]
    norm_num [expect, harmonicModel, snippetLaw, snippetMass, Fintype.sum_prod_type,
      Fin.sum_univ_three, Fintype.sum_bool]
  · rw [harmonic_contrast]
    norm_num

/-- **Zero contrast on harmonic blocks.** With zero contrast in every context, the constant
encoder with the heads `μ_v` is optimal although the low and high blocks identify the source. -/
theorem harmonic_zero_contrast :
    risk harmonicModel contextLaw (harmonicResponse (fun _ => 0) (fun _ => by norm_num))
        (fun _ v => center v) =
      risk harmonicModel contextLaw (harmonicResponse (fun _ => 0) (fun _ => by norm_num))
        (bayes harmonicModel center fun _ => 0) ∧
    harmonicModel.post (false, 0) = -1 ∧ harmonicModel.post (false, 2) = 1 :=
  ⟨zero_contrast_optimal harmonicModel contextLaw _
      (harmonicResponse_linear (fun _ => 0) (fun _ => by norm_num)) (fun _ => rfl),
    (harmonic_posteriors false).1, (harmonic_posteriors false).2.2.1⟩

/-- **The decoded distance on harmonic blocks.** The definite low and high codes sit `2√A` apart,
at the two ends; the shared level sits at the midpoint. -/
theorem harmonic_distance :
    rms contextLaw (profile center harmonicContrast (codePost harmonicModel Prod.snd 2))
        (profile center harmonicContrast (codePost harmonicModel Prod.snd 0)) =
      2 * Real.sqrt (5 / 512) ∧
    profile center harmonicContrast (codePost harmonicModel Prod.snd 1) = fun v =>
      1 / 2 * profile center harmonicContrast 1 v +
        1 / 2 * profile center harmonicContrast (-1) v := by
  constructor
  · rw [code_distance, harmonic_contrast, level_code_post, level_code_post]
    norm_num
    ring
  · funext v
    rw [level_code_post, profile_segment]
    norm_num

/-- **Euclidean shape is not identified: scale.** Scaling the encoder by `k ≠ 0` and the decoder
slope by `1/k` leaves the held-out risk and the decoded distances unchanged, while the Euclidean
distance between the definite codes is `2|k|`. -/
theorem scale_counterexample (k : ℝ) (hk : k ≠ 0) :
    risk harmonicModel contextLaw informativeResponse
        (fun x v => center v + harmonicContrast v * (k * harmonicModel.post x / k)) =
      risk harmonicModel contextLaw informativeResponse
        (bayes harmonicModel center harmonicContrast) ∧
    rms contextLaw
        (fun v => center v + harmonicContrast v * (k * harmonicModel.post (false, 2) / k))
        (fun v => center v + harmonicContrast v * (k * harmonicModel.post (false, 0) / k)) =
      2 * Real.sqrt (5 / 512) ∧
    |k * harmonicModel.post (false, 2) - k * harmonicModel.post (false, 0)| = 2 * |k| := by
  have hc : ∀ x, k * harmonicModel.post x / k = harmonicModel.post x := fun x =>
    mul_div_cancel_left₀ _ hk
  obtain ⟨h0, -, h2, -⟩ := harmonic_posteriors false
  refine ⟨?_, ?_, ?_⟩
  · simp only [hc]
    rfl
  · simp only [hc]
    rw [h0, h2]
    have h := decoded_distance contextLaw center harmonicContrast 1 (-1)
    rw [harmonic_contrast] at h
    calc _ = rms contextLaw (profile center harmonicContrast 1)
          (profile center harmonicContrast (-1)) := rfl
      _ = _ := by rw [h]; norm_num; ring
  · rw [h0, h2]
    rw [show k * 1 - k * -1 = 2 * k by ring, abs_mul]
    norm_num

/-- **Euclidean shape is not identified: a nuisance coordinate.** A code coordinate ignored by the
decoder separates the two same-source high blocks by `|N|`, with Bayes risk and zero decoded
distance. -/
theorem nuisance_counterexample (N : ℝ) :
    risk harmonicModel contextLaw informativeResponse
        (fun x v => center v + harmonicContrast v * harmonicModel.post x) =
      risk harmonicModel contextLaw informativeResponse
        (bayes harmonicModel center harmonicContrast) ∧
    harmonicModel.post (false, 2) = 1 ∧ harmonicModel.post (true, 2) = 1 ∧
    rms contextLaw (fun v => center v + harmonicContrast v * harmonicModel.post (false, 2))
        (fun v => center v + harmonicContrast v * harmonicModel.post (true, 2)) = 0 ∧
    Real.sqrt ((harmonicModel.post (false, 2) - harmonicModel.post (true, 2)) ^ 2 +
        ((if (false, (2 : Fin 3)).1 then N else 0) -
          (if (true, (2 : Fin 3)).1 then N else 0)) ^ 2) =
      |N| := by
  obtain ⟨-, -, h2, -⟩ := harmonic_posteriors false
  obtain ⟨-, -, h2', -⟩ := harmonic_posteriors true
  refine ⟨rfl, h2, h2', ?_, ?_⟩
  · simp [rms, h2, h2']
  · rw [h2, h2']
    simp only [sub_self, Bool.false_eq_true, if_false, if_true, zero_sub, even_two, Even.neg_pow,
      ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, zero_add]
    exact Real.sqrt_sq_eq_abs N

/-- One-draw laws on the three levels: source `+` never emits low, source `−` never emits high,
both emit the shared level with probability one half. -/
def plusDraw (l : Fin 3) : ℝ := if (l : ℕ) = 0 then 0 else 1 / 2
def minusDraw (l : Fin 3) : ℝ := if (l : ℕ) = 2 then 0 else 1 / 2

/-- **The sharp listening example.** Each draw is shared or revealing, `ρ = 1/2`, and with `n`
draws the reference-weighted `1 − m_X²` is exactly `2⁻ⁿ`, so the gap to the oracle is `A·2⁻ⁿ`. -/
theorem listening_example (n : ℕ) :
    ∑ ys : Fin n → Fin 3, harm (∏ i, plusDraw (ys i)) (∏ i, minusDraw (ys i)) = (1 / 2) ^ n := by
  have hP : ∀ l, 0 ≤ plusDraw l := fun l => by unfold plusDraw; split_ifs <;> norm_num
  have hQ : ∀ l, 0 ≤ minusDraw l := fun l => by unfold minusDraw; split_ifs <;> norm_num
  have hs : ∀ l, plusDraw l = minusDraw l ∨ plusDraw l * minusDraw l = 0 := by
    intro l
    fin_cases l <;> norm_num [plusDraw, minusDraw]
  rw [listening_sharp plusDraw minusDraw hP hQ hs n]
  congr 1
  rw [Fin.sum_univ_three]
  norm_num [plusDraw, minusDraw]
  rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  norm_num

#print axioms risk_eq
#print axioms bayes_optimal
#print axioms bayes_risk
#print axioms code_excess
#print axioms code_optimal
#print axioms info_loss_le
#print axioms zero_contrast_optimal
#print axioms decoded_distance
#print axioms profile_segment
#print axioms code_distance
#print axioms fitted_distance_error
#print axioms match_posterior
#print axioms code_match_posterior
#print axioms brier_excess
#print axioms brier_excess_le
#print axioms euclidean_margin
#print axioms pointwise_from_mean
#print axioms oracle_gap
#print axioms listening_bound
#print axioms listening_sharp
#print axioms joint_flip
#print axioms profile_exchange
#print axioms contrast_exchange
#print axioms codePost_of_factor
#print axioms block_injective
#print axioms harmonicResponse_linear
#print axioms harmonic_contrast
#print axioms harmonic_posteriors
#print axioms level_code_post
#print axioms pitch_code_post
#print axioms harmonic_excess
#print axioms harmonic_match
#print axioms harmonic_zero_contrast
#print axioms harmonic_distance
#print axioms scale_counterexample
#print axioms nuisance_counterexample
#print axioms listening_example

end

end TimeFrequency.SpeakerGeometry
