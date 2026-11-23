import Lemmas.RandomClusterCut
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-!
# Temperature and the cluster weight (S31)

With `p = pe J β`, the link value across a pair of coupling `J` is
`ρ = (e^(βJ) − 1)/(e^(βJ) − 1 + q)` (`linkValue_pe`, `tempLink`).

* `tempLink_strictMonoOn`, `tempLink_zero`, `tendsto_tempLink`: it rises strictly in `β ≥ 0` from
  `0` towards `1`. `tempLink_eq_iff`: it equals `θ ∈ (0, 1)` exactly at
  `βJ = log(1 + q·θ/(1 − θ))` (`linkThreshold`); the half-point is `βJ = log(1 + q)`.
* `two_links_iff`: some `β ≥ 0` gives link `a` a value `≥ 1 − ε` and link `b` a value `≤ ε` iff
  `J_a/J_b ≥ R(q, ε) = log(1 + q(1 − ε)/ε)/log(1 + qε/(1 − ε))` (`contrastRatio`).
* `one_lt_contrastRatio`, `contrastRatio_strictAntiOn`: `R > 1`, and `R` strictly decreases in `q`.
  `contrastRatio_check`: `R(2, 1/4) ∈ (3.80, 3.82)`, `R(20, 1/4) ∈ (2.01, 2.03)`,
  `R(2, 1/10) ∈ (14.6, 14.7)`.
  `tendsto_contrastRatio_zero`, `tendsto_contrastRatio_atTop`: `R → ((1 − ε)/ε)²` as `q → 0⁺` and
  `R → 1` as `q → ∞`.
* `cutGraph_window`, `cutGraph_window_nonempty_iff`: on any graph, for `q ≥ 1`, every `β` in
  `[log(1 + qθ/(1 − θ))/J_in, −log(1 − θ)/W)` puts the edge `i–j` in the cut graph and no edge
  leaving `S`; the interval is nonempty iff `W/J_in < −log(1 − θ)/log(1 + qθ/(1 − θ))`.
-/

universe u

open Real Filter Topology

namespace Bifiltration

variable {V : Type u}

/-- The link value at `βJ = x`: `(e^x − 1)/(e^x − 1 + q)`. -/
noncomputable def tempLink (x q : ℝ) : ℝ := (exp x - 1) / (exp x - 1 + q)

/-- The `βJ` at which the link value is `θ`: `log(1 + q·θ/(1 − θ))`. -/
noncomputable def linkThreshold (q θ : ℝ) : ℝ := log (1 + q * θ / (1 - θ))

/-- The contrast two links need, `R(q, ε) = log(1 + q(1 − ε)/ε)/log(1 + qε/(1 − ε))`. -/
noncomputable def contrastRatio (q ε : ℝ) : ℝ := linkThreshold q (1 - ε) / linkThreshold q ε

theorem linkValue_one_sub_exp {x q : ℝ} (hq : 0 < q) (hx : 0 ≤ x) :
    linkValue (1 - exp (-x)) q = tempLink x q := by
  have he : 1 ≤ exp x := one_le_exp hx
  have hpos : 0 < exp x - 1 + q := by linarith
  unfold linkValue tempLink
  rw [exp_neg]
  have hex := exp_pos x
  have h1 : 1 - (exp x)⁻¹ = (exp x - 1) / exp x := by field_simp
  have h2 : 1 - (exp x)⁻¹ + q * (1 - (1 - (exp x)⁻¹)) = (exp x - 1 + q) / exp x := by
    field_simp
    ring
  rw [h2, h1, div_div_div_cancel_right₀ hex.ne']

/-- **S31.** With `p = pe J β`, the link value is `(e^(βJ) − 1)/(e^(βJ) − 1 + q)`. -/
theorem linkValue_pe (J : V → V → ℝ) {β q : ℝ} (hq : 0 < q) {i j : V} (hβJ : 0 ≤ β * J i j) :
    linkValue (pe J β i j) q = tempLink (β * J i j) q :=
  linkValue_one_sub_exp hq hβJ

theorem linkThreshold_pos {q θ : ℝ} (hq : 0 < q) (hθ0 : 0 < θ) (hθ1 : θ < 1) :
    0 < linkThreshold q θ := by
  unfold linkThreshold
  apply log_pos
  have : 0 < q * θ / (1 - θ) := div_pos (mul_pos hq hθ0) (by linarith)
  linarith

theorem tempLink_zero (q : ℝ) : tempLink 0 q = 0 := by
  simp [tempLink]

theorem tempLink_le_iff {x q θ : ℝ} (hq : 0 < q) (hx : 0 ≤ x) (hθ0 : 0 < θ) (hθ1 : θ < 1) :
    tempLink x q ≤ θ ↔ x ≤ linkThreshold q θ := by
  have he : 1 ≤ exp x := one_le_exp hx
  have hpos : 0 < exp x - 1 + q := by linarith
  have h1θ : 0 < 1 - θ := by linarith
  have hL : 0 < 1 + q * θ / (1 - θ) := by
    have : 0 < q * θ / (1 - θ) := div_pos (mul_pos hq hθ0) h1θ
    linarith
  unfold tempLink linkThreshold
  rw [div_le_iff₀ hpos, Real.le_log_iff_exp_le hL]
  have e : θ * (exp x - 1 + q) - (exp x - 1) = (1 + q * θ / (1 - θ) - exp x) * (1 - θ) := by
    field_simp
    ring
  constructor
  · intro h
    have h' : 0 ≤ (1 + q * θ / (1 - θ) - exp x) * (1 - θ) := by rw [← e]; linarith
    by_contra hc
    push Not at hc
    nlinarith [mul_neg_of_neg_of_pos (sub_neg.2 hc) h1θ]
  · intro h
    have : 0 ≤ (1 + q * θ / (1 - θ) - exp x) * (1 - θ) := mul_nonneg (by linarith) h1θ.le
    rw [← e] at this
    linarith

theorem le_tempLink_iff {x q θ : ℝ} (hq : 0 < q) (hx : 0 ≤ x) (hθ0 : 0 < θ) (hθ1 : θ < 1) :
    θ ≤ tempLink x q ↔ linkThreshold q θ ≤ x := by
  have he : 1 ≤ exp x := one_le_exp hx
  have hpos : 0 < exp x - 1 + q := by linarith
  have h1θ : 0 < 1 - θ := by linarith
  have hL : 0 < 1 + q * θ / (1 - θ) := by
    have : 0 < q * θ / (1 - θ) := div_pos (mul_pos hq hθ0) h1θ
    linarith
  unfold tempLink linkThreshold
  rw [le_div_iff₀ hpos, Real.log_le_iff_le_exp hL]
  have e : (exp x - 1) - θ * (exp x - 1 + q) = (exp x - (1 + q * θ / (1 - θ))) * (1 - θ) := by
    field_simp
    ring
  constructor
  · intro h
    have h' : 0 ≤ (exp x - (1 + q * θ / (1 - θ))) * (1 - θ) := by rw [← e]; linarith
    by_contra hc
    push Not at hc
    nlinarith [mul_neg_of_neg_of_pos (sub_neg.2 hc) h1θ]
  · intro h
    have : 0 ≤ (exp x - (1 + q * θ / (1 - θ))) * (1 - θ) := mul_nonneg (by linarith) h1θ.le
    rw [← e] at this
    linarith

/-- **S31.** The link value equals `θ ∈ (0, 1)` exactly at `βJ = log(1 + q·θ/(1 − θ))`. -/
theorem tempLink_eq_iff {x q θ : ℝ} (hq : 0 < q) (hx : 0 ≤ x) (hθ0 : 0 < θ) (hθ1 : θ < 1) :
    tempLink x q = θ ↔ x = linkThreshold q θ := by
  rw [le_antisymm_iff, le_antisymm_iff, tempLink_le_iff hq hx hθ0 hθ1,
    le_tempLink_iff hq hx hθ0 hθ1]

/-- **S31.** The half-point is `βJ = log(1 + q)`. -/
theorem tempLink_eq_half_iff {x q : ℝ} (hq : 0 < q) (hx : 0 ≤ x) :
    tempLink x q = 1 / 2 ↔ x = log (1 + q) := by
  rw [tempLink_eq_iff hq hx (by norm_num) (by norm_num), linkThreshold]
  congr! 2
  ring

/-- **S31.** The link value rises strictly in `β ≥ 0`. -/
theorem tempLink_strictMonoOn {J q : ℝ} (hJ : 0 < J) (hq : 0 < q) :
    StrictMonoOn (fun β => tempLink (β * J) q) (Set.Ici 0) := by
  intro β₁ hβ₁ β₂ _ hlt
  simp only [Set.mem_Ici] at hβ₁
  have h1 : exp (β₁ * J) < exp (β₂ * J) := exp_lt_exp.2 (by nlinarith)
  have he : 1 ≤ exp (β₁ * J) := one_le_exp (by positivity)
  simp only [tempLink]
  rw [div_lt_div_iff₀ (by linarith) (by linarith)]
  nlinarith

/-- **S31.** The link value tends to `1` as `β → ∞`. -/
theorem tendsto_tempLink {J q : ℝ} (hJ : 0 < J) :
    Tendsto (fun β => tempLink (β * J) q) atTop (𝓝 1) := by
  have h2 : Tendsto (fun β => exp (β * J)) atTop atTop :=
    (tendsto_exp_atTop.comp (tendsto_id.atTop_mul_const hJ)).congr fun β => by
      simp only [Function.comp_apply, id]
  have hexp : Tendsto (fun β => exp (β * J) - 1 + q) atTop atTop :=
    (tendsto_atTop_add_const_right _ (q - 1) h2).congr fun β => by ring
  have hinv := hexp.inv_tendsto_atTop
  have h : Tendsto (fun β => 1 - q * (exp (β * J) - 1 + q)⁻¹) atTop (𝓝 (1 - q * 0)) :=
    tendsto_const_nhds.sub (hinv.const_mul q)
  rw [mul_zero, sub_zero] at h
  refine h.congr' ?_
  filter_upwards [hexp.eventually_gt_atTop 0] with β hβ
  simp only [tempLink]
  field_simp
  ring

/-! ### Two links -/

/-- **S31, two links.** Some `β ≥ 0` gives link `a` a value of at least `1 − ε` and link `b` a value
of at most `ε` exactly when `J_a/J_b ≥ R(q, ε)`. -/
theorem two_links_iff {q ε Ja Jb : ℝ} (hq : 0 < q) (hε0 : 0 < ε) (hε : ε < 1 / 2) (ha : 0 < Ja)
    (hb : 0 < Jb) :
    (∃ β : ℝ, 0 ≤ β ∧ 1 - ε ≤ tempLink (β * Ja) q ∧ tempLink (β * Jb) q ≤ ε) ↔
      contrastRatio q ε ≤ Ja / Jb := by
  have hLlo := linkThreshold_pos hq hε0 (by linarith : ε < 1)
  have hLhi := linkThreshold_pos hq (by linarith : 0 < 1 - ε) (by linarith : 1 - ε < 1)
  unfold contrastRatio
  rw [div_le_div_iff₀ hLlo hb]
  constructor
  · rintro ⟨β, hβ, h1, h2⟩
    rw [le_tempLink_iff hq (by positivity) (by linarith) (by linarith)] at h1
    rw [tempLink_le_iff hq (by positivity) hε0 (by linarith)] at h2
    nlinarith
  · intro h
    refine ⟨linkThreshold q (1 - ε) / Ja, by positivity, ?_, ?_⟩
    · rw [le_tempLink_iff hq (by positivity) (by linarith) (by linarith), div_mul_cancel₀ _ ha.ne']
    · rw [tempLink_le_iff hq (by positivity) hε0 (by linarith), div_mul_eq_mul_div,
        div_le_iff₀ ha]
      linarith

/-- **S31.** `R(q, ε) > 1` for `0 < ε < 1/2`: equal couplings are never separated. -/
theorem one_lt_contrastRatio {q ε : ℝ} (hq : 0 < q) (hε0 : 0 < ε) (hε : ε < 1 / 2) :
    1 < contrastRatio q ε := by
  have hLlo := linkThreshold_pos hq hε0 (by linarith : ε < 1)
  unfold contrastRatio
  rw [one_lt_div hLlo, linkThreshold, linkThreshold]
  have h1 : 0 < 1 - ε := by linarith
  apply log_lt_log (by have : 0 < q * ε / (1 - ε) := div_pos (mul_pos hq hε0) h1; linarith)
  have hlt : q * ε / (1 - ε) < q * (1 - ε) / (1 - (1 - ε)) := by
    rw [show 1 - (1 - ε) = ε by ring, div_lt_div_iff₀ h1 hε0]
    nlinarith
  linarith

/-! ### `R` decreases in `q` -/

/-- `ψ(u) = (1 + u)·log(1 + u)/u` increases on `u > 0`, because `ψ′(u) = (u − log(1 + u))/u²`. -/
theorem psi_strictMonoOn :
    StrictMonoOn (fun u : ℝ => (1 + u) * log (1 + u) / u) (Set.Ioi 0) := by
  have hd : ∀ u : ℝ, 0 < u → HasDerivAt (fun u : ℝ => (1 + u) * log (1 + u) / u)
      ((u - log (1 + u)) / u ^ 2) u := fun u hu => by
    have h1 : HasDerivAt (fun u : ℝ => 1 + u) 1 u := by simpa using (hasDerivAt_id u).const_add 1
    have h2 := (h1.mul (h1.log (by linarith))).div (hasDerivAt_id u) hu.ne'
    refine h2.congr_deriv ?_
    simp only [Pi.mul_apply, id]
    field_simp
    ring
  refine strictMonoOn_of_deriv_pos (convex_Ioi 0)
    (fun u hu => (hd u hu).continuousAt.continuousWithinAt) fun u hu => ?_
  rw [interior_Ioi] at hu
  have hu' : (0 : ℝ) < u := hu
  rw [(hd u hu').deriv]
  have := log_lt_sub_one_of_pos (by linarith : (0 : ℝ) < 1 + u) (by linarith)
  exact div_pos (by linarith) (by positivity)

/-- For `A > B > 0`, `q ↦ log(1 + Aq)/log(1 + Bq)` strictly decreases on `q > 0`. -/
theorem logRatio_strictAntiOn {A B : ℝ} (hB : 0 < B) (hAB : B < A) :
    StrictAntiOn (fun q : ℝ => log (1 + A * q) / log (1 + B * q)) (Set.Ioi 0) := by
  have hA : 0 < A := hB.trans hAB
  have hdA : ∀ q : ℝ, 0 < q → HasDerivAt (fun q : ℝ => log (1 + A * q)) (A / (1 + A * q)) q :=
    fun q hq => by
      have h := (((hasDerivAt_id q).const_mul A).const_add 1).log (by positivity)
      simpa using h
  have hdB : ∀ q : ℝ, 0 < q → HasDerivAt (fun q : ℝ => log (1 + B * q)) (B / (1 + B * q)) q :=
    fun q hq => by
      have h := (((hasDerivAt_id q).const_mul B).const_add 1).log (by positivity)
      simpa using h
  have hlogB : ∀ q : ℝ, 0 < q → 0 < log (1 + B * q) := fun q hq => log_pos (by nlinarith)
  have hd : ∀ q : ℝ, 0 < q → HasDerivAt (fun q : ℝ => log (1 + A * q) / log (1 + B * q))
      ((A / (1 + A * q) * log (1 + B * q) - log (1 + A * q) * (B / (1 + B * q))) /
        log (1 + B * q) ^ 2) q :=
    fun q hq => (hdA q hq).div (hdB q hq) (hlogB q hq).ne'
  refine strictAntiOn_of_deriv_neg (convex_Ioi 0)
    (fun q hq => (hd q hq).continuousAt.continuousWithinAt) fun q hq => ?_
  rw [interior_Ioi] at hq
  have hq' : (0 : ℝ) < q := hq
  rw [(hd q hq').deriv]
  apply div_neg_of_neg_of_pos _ (pow_pos (hlogB q hq') 2)
  -- `ψ(Bq) < ψ(Aq)`
  have hψ := psi_strictMonoOn (show B * q ∈ Set.Ioi (0 : ℝ) from mul_pos hB hq')
    (show A * q ∈ Set.Ioi (0 : ℝ) from mul_pos hA hq') (by nlinarith)
  simp only at hψ
  have hBq : 0 < B * q := mul_pos hB hq'
  have hAq : 0 < A * q := mul_pos hA hq'
  rw [div_lt_div_iff₀ hBq hAq] at hψ
  have h1 : 0 < 1 + A * q := by linarith
  have h2 : 0 < 1 + B * q := by linarith
  rw [sub_neg, div_mul_eq_mul_div, mul_div_assoc', div_lt_div_iff₀ h1 h2]
  nlinarith [hψ, mul_pos hA hB]

theorem contrastRatio_eq (q ε : ℝ) :
    contrastRatio q ε =
      log (1 + (1 - ε) / ε * q) / log (1 + ε / (1 - ε) * q) := by
  unfold contrastRatio linkThreshold
  rw [show 1 - (1 - ε) = ε by ring]
  congr 3 <;> ring

/-- **S31.** `R(q, ε)` strictly decreases in `q`: a larger cluster weight narrows the contrast two
links need. -/
theorem contrastRatio_strictAntiOn {ε : ℝ} (hε0 : 0 < ε) (hε : ε < 1 / 2) :
    StrictAntiOn (fun q => contrastRatio q ε) (Set.Ioi 0) := by
  have h1 : 0 < 1 - ε := by linarith
  have hBA : ε / (1 - ε) < (1 - ε) / ε := by
    rw [div_lt_div_iff₀ h1 hε0]
    nlinarith
  intro q₁ hq₁ q₂ hq₂ hlt
  simp only [contrastRatio_eq]
  exact logRatio_strictAntiOn (div_pos hε0 h1) hBA hq₁ hq₂ hlt

/-! ### Limits in `q` -/

/-- `log(1 + c·q)/q → c` as `q → 0⁺`. -/
theorem tendsto_log_one_add_mul_div {c : ℝ} :
    Tendsto (fun q => log (1 + c * q) / q) (𝓝[>] 0) (𝓝 c) := by
  have h1 : HasDerivAt (fun q => 1 + c * q) c 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).const_mul c).const_add 1
  have hd : HasDerivAt (fun q => log (1 + c * q)) c 0 := by
    simpa using h1.log (by norm_num)
  refine hd.tendsto_slope_zero_right.congr fun t => ?_
  simp [div_eq_inv_mul]

/-- **S31.** As `q → 0⁺`, `R(q, ε) → ((1 − ε)/ε)²`. -/
theorem tendsto_contrastRatio_zero {ε : ℝ} (hε0 : 0 < ε) (hε1 : ε < 1) :
    Tendsto (fun q => contrastRatio q ε) (𝓝[>] 0) (𝓝 (((1 - ε) / ε) ^ 2)) := by
  have h1 : 0 < 1 - ε := by linarith
  have hB : ε / (1 - ε) ≠ 0 := (div_pos hε0 h1).ne'
  have h := (tendsto_log_one_add_mul_div (c := (1 - ε) / ε)).div
    (tendsto_log_one_add_mul_div (c := ε / (1 - ε))) hB
  have e : (1 - ε) / ε / (ε / (1 - ε)) = ((1 - ε) / ε) ^ 2 := by
    field_simp
  rw [e] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with q hq
  rw [Pi.div_apply, contrastRatio_eq, div_div_div_cancel_right₀ (Set.mem_Ioi.1 hq).ne']

/-- `log(1 + c·q)/log q → 1` as `q → ∞`, for `c > 0`. -/
theorem tendsto_log_one_add_mul_div_log {c : ℝ} (hc : 0 < c) :
    Tendsto (fun q => log (1 + c * q) / log q) atTop (𝓝 1) := by
  have h1 : Tendsto (fun q : ℝ => log (c + q⁻¹)) atTop (𝓝 (log c)) := by
    have := (tendsto_const_nhds (x := c)).add tendsto_inv_atTop_zero
    rw [add_zero] at this
    exact this.log hc.ne'
  have h3 : Tendsto (fun q => 1 + log (c + q⁻¹) / log q) atTop (𝓝 (1 + 0)) :=
    tendsto_const_nhds.add (h1.div_atTop tendsto_log_atTop)
  rw [add_zero] at h3
  refine h3.congr' ?_
  filter_upwards [eventually_gt_atTop 1] with q hq
  have hq0 : 0 < q := by linarith
  have hl : log q ≠ 0 := (log_pos hq).ne'
  have hm : 1 + c * q = q * (c + q⁻¹) := by
    field_simp
    ring
  rw [hm, log_mul hq0.ne' (by positivity)]
  field_simp

/-- **S31.** As `q → ∞`, `R(q, ε) → 1`. -/
theorem tendsto_contrastRatio_atTop {ε : ℝ} (hε0 : 0 < ε) (hε1 : ε < 1) :
    Tendsto (fun q => contrastRatio q ε) atTop (𝓝 1) := by
  have h1 : 0 < 1 - ε := by linarith
  have h := (tendsto_log_one_add_mul_div_log (div_pos h1 hε0)).div
    (tendsto_log_one_add_mul_div_log (div_pos hε0 h1)) one_ne_zero
  rw [div_one] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 1] with q hq
  rw [Pi.div_apply, contrastRatio_eq, div_div_div_cancel_right₀ (log_pos hq).ne']

/-! ### Check values -/

set_option exponentiation.threshold 500 in
/-- **S31, check values.** `R(2, 1/4) ∈ (3.80, 3.82)`, `R(20, 1/4) ∈ (2.01, 2.03)` and
`R(2, 1/10) ∈ (14.6, 14.7)`. -/
theorem contrastRatio_check :
    ((3.80 : ℝ) < contrastRatio 2 (1 / 4) ∧ contrastRatio 2 (1 / 4) < 3.82) ∧
      ((2.01 : ℝ) < contrastRatio 20 (1 / 4) ∧ contrastRatio 20 (1 / 4) < 2.03) ∧
      ((14.6 : ℝ) < contrastRatio 2 (1 / 10) ∧ contrastRatio 2 (1 / 10) < 14.7) := by
  have e1 : contrastRatio 2 (1 / 4) = log 7 / log (5 / 3) := by
    unfold contrastRatio linkThreshold
    norm_num
  have e2 : contrastRatio 20 (1 / 4) = log 61 / log (23 / 3) := by
    unfold contrastRatio linkThreshold
    norm_num
  have e3 : contrastRatio 2 (1 / 10) = log 19 / log (11 / 9) := by
    unfold contrastRatio linkThreshold
    norm_num
  have p1 : 0 < log (5 / 3 : ℝ) := log_pos (by norm_num)
  have p2 : 0 < log (23 / 3 : ℝ) := log_pos (by norm_num)
  have p3 : 0 < log (11 / 9 : ℝ) := log_pos (by norm_num)
  -- each bound is an integer power comparison
  have key : ∀ {a b : ℝ} {m n : ℕ}, 0 < a → 0 < b → a ^ m < b ^ n →
      (m : ℝ) * log a < n * log b := fun {a b m n} ha hb h => by
    have := log_lt_log (pow_pos ha m) h
    rwa [log_pow, log_pow] at this
  have k1 := key (m := 380) (n := 100) (a := 5 / 3) (b := 7) (by norm_num) (by norm_num)
    (by norm_num)
  have k2 := key (m := 50) (n := 191) (a := 7) (b := 5 / 3) (by norm_num) (by norm_num)
    (by norm_num)
  have k3 := key (m := 201) (n := 100) (a := 23 / 3) (b := 61) (by norm_num) (by norm_num)
    (by norm_num)
  have k4 := key (m := 100) (n := 203) (a := 61) (b := 23 / 3) (by norm_num) (by norm_num)
    (by norm_num)
  have k5 := key (m := 146) (n := 10) (a := 11 / 9) (b := 19) (by norm_num) (by norm_num)
    (by norm_num)
  have k6 := key (m := 10) (n := 147) (a := 19) (b := 11 / 9) (by norm_num) (by norm_num)
    (by norm_num)
  push_cast at k1 k2 k3 k4 k5 k6
  rw [e1, e2, e3]
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · rw [lt_div_iff₀ p1]; linarith
  · rw [div_lt_iff₀ p1]; linarith
  · rw [lt_div_iff₀ p2]; linarith
  · rw [div_lt_iff₀ p2]; linarith
  · rw [lt_div_iff₀ p3]; linarith
  · rw [div_lt_iff₀ p3]; linarith

/-! ### A window on any graph -/

/-- **S31, a window.** For `q ≥ 1`, `θ ∈ (0, 1)`, a pair `i ≠ j` inside `S` with coupling `J_in > 0`
and a cut of weight `W > 0`: every `β` with `log(1 + qθ/(1 − θ))/J_in ≤ β < −log(1 − θ)/W` puts the
edge `i–j` in the cut graph and no edge leaving `S`. -/
theorem cutGraph_window [Fintype V] (J : V → V → ℝ) (hJ : ∀ i j, 0 ≤ J i j)
    (hJs : ∀ i j, J i j = J j i) {q : ℝ} (hq : 1 ≤ q)
    (φ : (V → V → ℝ) → Set (Config V) → ℝ) (hφ : IsRandomCluster φ q) {θ : ℝ} (hθ0 : 0 < θ)
    (hθ1 : θ < 1) {S : Set V} {i j : V} (hij : i ≠ j) (hJin : 0 < J i j)
    (hW : 0 < cutWeight J hJs S) {β : ℝ} (hβlo : linkThreshold q θ / J i j ≤ β)
    (hβhi : β < -log (1 - θ) / cutWeight J hJs S) :
    (connCutGraph J φ β θ).Adj i j ∧
      ∀ u v, u ∈ S → v ∉ S → ¬ (connCutGraph J φ β θ).Adj u v := by
  have hq0 : 0 < q := zero_lt_one.trans_le hq
  have hL := linkThreshold_pos hq0 hθ0 hθ1
  have hβ : 0 ≤ β := (div_pos hL hJin).le.trans hβlo
  have hpe := pe_isEdgeParameter J hJ hJs hβ
  refine ⟨⟨hij, ?_⟩, fun u v hu hv hadj => ?_⟩
  · rw [hφ _ hpe]
    refine le_trans ?_ (linkValue_le_rcProb_conn hpe hq hij)
    rw [linkValue_pe J hq0 (mul_nonneg hβ (hJ i j)),
      le_tempLink_iff hq0 (mul_nonneg hβ (hJ i j)) hθ0 hθ1]
    rwa [div_le_iff₀ hJin] at hβlo
  · have h1 := hadj.2
    rw [hφ _ hpe] at h1
    have h2 := rcProb_conn_le_exp J hJ hJs hβ hq hu hv
    have h3 : 1 - θ < exp (-(β * cutWeight J hJs S)) := by
      rw [lt_div_iff₀ hW] at hβhi
      have := exp_lt_exp.2 (show -log (1 - θ) > β * cutWeight J hJs S by linarith)
      rw [exp_neg (log (1 - θ)), exp_log (by linarith)] at this
      calc 1 - θ = ((1 - θ)⁻¹)⁻¹ := (inv_inv _).symm
        _ < (exp (β * cutWeight J hJs S))⁻¹ :=
          inv_strictAnti₀ (exp_pos _) this
        _ = exp (-(β * cutWeight J hJs S)) := (exp_neg _).symm
    linarith

/-- **S31.** The window is nonempty exactly when `W/J_in < −log(1 − θ)/log(1 + qθ/(1 − θ))`. -/
theorem cutGraph_window_nonempty_iff {q θ Jin W : ℝ} (hq : 0 < q) (hθ0 : 0 < θ) (hθ1 : θ < 1)
    (hJin : 0 < Jin) (hW : 0 < W) :
    (∃ β, linkThreshold q θ / Jin ≤ β ∧ β < -log (1 - θ) / W) ↔
      W / Jin < -log (1 - θ) / linkThreshold q θ := by
  have hL := linkThreshold_pos hq hθ0 hθ1
  constructor
  · rintro ⟨β, h1, h2⟩
    have := h1.trans_lt h2
    rw [div_lt_div_iff₀ hJin hW] at this
    rw [div_lt_div_iff₀ hJin hL]
    linarith
  · intro h
    refine ⟨linkThreshold q θ / Jin, le_rfl, ?_⟩
    rw [div_lt_div_iff₀ hJin hL] at h
    rw [div_lt_div_iff₀ hJin hW]
    linarith

/-- **S31.** At `θ = 1/2` the window condition reads `W/J_in < log 2/log(1 + q)`. -/
theorem window_half {q : ℝ} :
    -log (1 - 1 / 2) = log 2 ∧ linkThreshold q (1 / 2) = log (1 + q) := by
  constructor
  · rw [show (1 : ℝ) - 1 / 2 = 2⁻¹ by norm_num, log_inv, neg_neg]
  · unfold linkThreshold
    congr 1
    ring

/-- For `q ≥ 1`, `−log(1 − θ) ≤ log(1 + qθ/(1 − θ))`. -/
theorem neg_log_one_sub_le_linkThreshold {q θ : ℝ} (hq : 1 ≤ q) (hθ0 : 0 < θ) (hθ1 : θ < 1) :
    -log (1 - θ) ≤ linkThreshold q θ := by
  have h1θ : 0 < 1 - θ := by linarith
  have e : -log (1 - θ) = log (1 + θ / (1 - θ)) := by
    rw [← log_inv]
    congr 1
    field_simp
    ring
  rw [e, linkThreshold]
  refine log_le_log (by positivity) ?_
  have : θ / (1 - θ) ≤ q * θ / (1 - θ) :=
    div_le_div_of_nonneg_right (by nlinarith) h1θ.le
  linarith

/-- **S31, the window when the pair crosses.** For `q ≥ 1` the window is empty when the pair
`i–j` itself crosses `S`: its coupling is part of the cut weight, so `W/J_in ≥ 1`, while
`−log(1 − θ)/log(1 + qθ/(1 − θ)) ≤ 1`. So dropping "`i` and `j` inside `S`" from `cutGraph_window`
loses nothing. -/
theorem window_empty_of_crossing [Fintype V] (J : V → V → ℝ) (hJ : ∀ i j, 0 ≤ J i j)
    (hJs : ∀ i j, J i j = J j i) {q : ℝ} (hq : 1 ≤ q) {θ : ℝ} (hθ0 : 0 < θ) (hθ1 : θ < 1)
    {S : Set V} {i j : V} (hi : i ∈ S) (hj : j ∉ S) (hJin : 0 < J i j) :
    ¬ ∃ β, linkThreshold q θ / J i j ≤ β ∧ β < -log (1 - θ) / cutWeight J hJs S := by
  classical
  rintro ⟨β, hlo, hhi⟩
  have hmem : s(i, j) ∈ cutPairs S := by
    simp only [cutPairs, Finset.mem_filter, Finset.mem_univ, true_and, crosses_mk]
    exact fun h => hj (h.1 hi)
  have hle : J i j ≤ cutWeight J hJs S := by
    unfold cutWeight
    have := Finset.single_le_sum (f := symCoupling J hJs)
      (fun e _ => by induction e using Sym2.ind with | _ u v => exact hJ u v) hmem
    simpa [symCoupling] using this
  have hW : 0 < cutWeight J hJs S := hJin.trans_le hle
  have hL := linkThreshold_pos (zero_lt_one.trans_le hq) hθ0 hθ1
  have h1 : -log (1 - θ) / cutWeight J hJs S ≤ linkThreshold q θ / cutWeight J hJs S :=
    (div_le_div_iff_of_pos_right hW).2 (neg_log_one_sub_le_linkThreshold hq hθ0 hθ1)
  have h2 : linkThreshold q θ / cutWeight J hJs S ≤ linkThreshold q θ / J i j :=
    div_le_div_of_nonneg_left hL.le hJin hle
  linarith

/-! ### Witnesses -/

/-- The three-vertex path `0 – 1 – 2` with couplings `4` and `1`. -/
noncomputable def windowCoupling : Fin 3 → Fin 3 → ℝ :=
  ![![0, 4, 0], ![4, 0, 1], ![0, 1, 0]]

theorem windowCoupling_nonneg (i j : Fin 3) : 0 ≤ windowCoupling i j := by
  fin_cases i <;> fin_cases j <;> norm_num [windowCoupling]

theorem windowCoupling_symm (i j : Fin 3) : windowCoupling i j = windowCoupling j i := by
  fin_cases i <;> fin_cases j <;> rfl

theorem cutPairs_window : cutPairs ({0, 1} : Set (Fin 3)) = {s(0, 2), s(1, 2)} := by
  classical
  ext e
  induction e using Sym2.ind with
  | _ u v =>
    simp only [cutPairs, Finset.mem_filter, Finset.mem_univ, true_and, crosses_mk,
      Finset.mem_insert, Finset.mem_singleton, Set.mem_insert_iff, Set.mem_singleton_iff]
    fin_cases u <;> fin_cases v <;> simp [Sym2.eq_swap (a := (2 : Fin 3))]

theorem cutWeight_window :
    cutWeight windowCoupling windowCoupling_symm ({0, 1} : Set (Fin 3)) = 1 := by
  rw [cutWeight, cutPairs_window, Finset.sum_pair (by decide)]
  simp [symCoupling, windowCoupling]

/-- **S31, the window's hypotheses hold together.** On the path `0 –(4)– 1 –(1)– 2` with
`S = {0, 1}`, `q = 2`, `θ = 1/2` and `φ = randomCluster 2`, the window is
`log 3/4 ≤ β < log 2`; at `β = log 3/4` the cut graph has the edge `0–1` and no edge leaving `S`. -/
theorem cutGraph_window_witness :
    (connCutGraph windowCoupling (randomCluster 2) (log 3 / 4) (1 / 2)).Adj 0 1 ∧
      ∀ u v : Fin 3, u ∈ ({0, 1} : Set (Fin 3)) → v ∉ ({0, 1} : Set (Fin 3)) →
        ¬ (connCutGraph windowCoupling (randomCluster 2) (log 3 / 4) (1 / 2)).Adj u v := by
  have hJ01 : windowCoupling 0 1 = 4 := by simp [windowCoupling]
  have hL : linkThreshold 2 (1 / 2) = log 3 := by
    unfold linkThreshold
    norm_num
  have h3 : log 3 < 4 * log 2 := by
    have := log_lt_log (by norm_num) (show (3 : ℝ) < 2 ^ 4 by norm_num)
    rwa [log_pow, Nat.cast_ofNat] at this
  have hJin : 0 < windowCoupling 0 1 := by rw [hJ01]; norm_num
  have hW : 0 < cutWeight windowCoupling windowCoupling_symm ({0, 1} : Set (Fin 3)) := by
    rw [cutWeight_window]
    norm_num
  have hlo : linkThreshold 2 (1 / 2) / windowCoupling 0 1 ≤ log 3 / 4 := by rw [hL, hJ01]
  refine cutGraph_window windowCoupling windowCoupling_nonneg windowCoupling_symm (q := 2)
    (by norm_num) (randomCluster 2) (isRandomCluster_randomCluster 2) (θ := 1 / 2) (by norm_num)
    (by norm_num) (S := {0, 1}) (i := 0) (j := 1) (β := log 3 / 4) (by decide) hJin hW hlo ?_
  rw [cutWeight_window, (window_half (q := 2)).1, div_one]
  linarith


theorem two_links_witness :
    ∃ β : ℝ, 0 ≤ β ∧ 1 - 1 / 4 ≤ tempLink (β * 4) 2 ∧ tempLink (β * 1) 2 ≤ 1 / 4 := by
  rw [two_links_iff (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)]
  have := contrastRatio_check.1.2
  norm_num
  linarith

theorem contrastRatio_strictAntiOn_witness : contrastRatio 20 (1 / 4) < contrastRatio 2 (1 / 4) :=
  contrastRatio_strictAntiOn (by norm_num) (by norm_num) (show (2 : ℝ) ∈ Set.Ioi 0 by norm_num)
    (show (20 : ℝ) ∈ Set.Ioi 0 by norm_num) (by norm_num)

/-- The limits' hypotheses hold at `ε = 1/4`, where `R → 9` as `q → 0⁺`. -/
theorem contrastRatio_limits_witness :
    Tendsto (fun q => contrastRatio q (1 / 4)) (𝓝[>] 0) (𝓝 9) ∧
      Tendsto (fun q => contrastRatio q (1 / 4)) atTop (𝓝 1) := by
  refine ⟨?_, tendsto_contrastRatio_atTop (by norm_num) (by norm_num)⟩
  have h := tendsto_contrastRatio_zero (ε := 1 / 4) (by norm_num) (by norm_num)
  rwa [show ((1 - 1 / 4 : ℝ) / (1 / 4)) ^ 2 = 9 by norm_num] at h

#print axioms linkValue_pe
#print axioms tempLink_eq_iff
#print axioms tempLink_eq_half_iff
#print axioms tempLink_strictMonoOn
#print axioms tendsto_tempLink
#print axioms two_links_iff
#print axioms one_lt_contrastRatio
#print axioms contrastRatio_strictAntiOn
#print axioms contrastRatio_check
#print axioms tendsto_contrastRatio_zero
#print axioms tendsto_contrastRatio_atTop
#print axioms contrastRatio_limits_witness
#print axioms cutGraph_window
#print axioms cutGraph_window_nonempty_iff
#print axioms window_empty_of_crossing
#print axioms cutGraph_window_witness
#print axioms window_half
#print axioms two_links_witness
#print axioms contrastRatio_strictAntiOn_witness

end Bifiltration
