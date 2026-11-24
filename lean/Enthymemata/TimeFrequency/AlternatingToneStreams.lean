import Lemmas.RandomClusterTemperature
import Mathlib.Analysis.Complex.ExponentialBounds

/-!
# One stream or two: alternating tones on the link graph (speech-hearing slice 3)

Tone `k` starts at `k·d` at log-frequency `0` (even `k`) or `Δ` (odd `k`). Two tones couple by
`exp(−|time difference|/τ_t − |log-frequency difference|/τ_f)`, so successive tones have the cross
coupling `J_x = exp(−d/τ_t − Δ/τ_f)` and tones two apart the same coupling `J_s = exp(−2d/τ_t)`.
With `s = Δ/τ_f − d/τ_t`, `J_s/J_x = e^s`; `L(q, ε) = log R(q, ε) > 0` (`band`). The theorems are
about this link model; whether hearing follows it is a hypothesis.

* Part 1: `two_streams_iff`, `one_stream_iff`, `neither_regime`, `band_pos`,
  `band_strictAntiOn`, `two_streams_iff_interval`: two streams iff `s ≥ L`, one stream iff
  `s ≤ −L`, neither for `|s| < L`; the band contains `s = 0` and narrows strictly in `q`.
* Part 2: `demonstration_iff`, `demonstration_bound`, `demonstration_values`: two streams at `d₁`
  and one at `d₂` fix the region `Δ/(d₂/τ_t − L) ≤ τ_f ≤ Δ/(d₁/τ_t + L)`, hence
  `τ_t ≤ (d₂ − d₁)/(2L)`; at `d₁ = 0.1`, `d₂ = 0.4` that bound is in `(0.111, 0.113)` for
  `(q, ε) = (2, 1/4)` and in `(0.211, 0.218)` for `(20, 1/4)`.
* Part 3: `stream_window`, `parity_components`, `streams_of_window`: for any `n ≥ 3` tones whose
  even tones have cut weight `W`, every `β` in the window of `cutGraph_window` makes the connection
  cut graph's components exactly the even and the odd tones. `cutWeight_evens_three`, `_four`,
  `_six`: `W = (n − 1)·J_x` at `n = 3, 4, 6`; `three_tone_streams`, `four_tone_streams`,
  `six_tone_streams`, `window_nonempty_iff`, `window_nonempty_iff_separation`,
  `four_tone_witness`.
-/

open Real Bifiltration

namespace TimeFrequency.AlternatingToneStreams

noncomputable section

/-! ### The couplings of the stimulus -/

/-- The cross coupling of successive tones, `J_x = exp(−d/τ_t − Δ/τ_f)`. -/
def crossCoupling (d Δ τt τf : ℝ) : ℝ := exp (-(d / τt) - Δ / τf)

/-- The same-frequency coupling of tones two apart, `J_s = exp(−2d/τ_t)`. -/
def sameCoupling (d τt : ℝ) : ℝ := exp (-(2 * d / τt))

/-- The separation `s = Δ/τ_f − d/τ_t`. -/
def separation (d Δ τt τf : ℝ) : ℝ := Δ / τf - d / τt

/-- The band half-width `L(q, ε) = log R(q, ε)`. -/
def band (q ε : ℝ) : ℝ := log (contrastRatio q ε)

theorem crossCoupling_pos (d Δ τt τf : ℝ) : 0 < crossCoupling d Δ τt τf := exp_pos _

theorem sameCoupling_pos (d τt : ℝ) : 0 < sameCoupling d τt := exp_pos _

theorem same_div_cross (d Δ τt τf : ℝ) :
    sameCoupling d τt / crossCoupling d Δ τt τf = exp (separation d Δ τt τf) := by
  rw [sameCoupling, crossCoupling, ← exp_sub, separation]
  congr 1
  ring

theorem contrastRatio_pos {q ε : ℝ} (hq : 0 < q) (hε0 : 0 < ε) (hε : ε < 1 / 2) :
    0 < contrastRatio q ε := zero_lt_one.trans (one_lt_contrastRatio hq hε0 hε)

/-- **The band contains `s = 0`:** `L > 0`. -/
theorem band_pos {q ε : ℝ} (hq : 0 < q) (hε0 : 0 < ε) (hε : ε < 1 / 2) : 0 < band q ε :=
  log_pos (one_lt_contrastRatio hq hε0 hε)

/-- **The band narrows strictly as `q` grows.** -/
theorem band_strictAntiOn {ε : ℝ} (hε0 : 0 < ε) (hε : ε < 1 / 2) :
    StrictAntiOn (fun q => band q ε) (Set.Ioi 0) := fun _ ha _ hb hab =>
  log_lt_log (contrastRatio_pos hb hε0 hε) (contrastRatio_strictAntiOn hε0 hε ha hb hab)

/-! ### Part 1: three regimes -/

/-- **Two streams.** Some `β ≥ 0` gives the same link at least `1 − ε` and the cross link at most
`ε` exactly when `s ≥ L`. -/
theorem two_streams_iff {q ε d Δ τt τf : ℝ} (hq : 0 < q) (hε0 : 0 < ε) (hε : ε < 1 / 2) :
    (∃ β : ℝ, 0 ≤ β ∧ 1 - ε ≤ tempLink (β * sameCoupling d τt) q ∧
        tempLink (β * crossCoupling d Δ τt τf) q ≤ ε) ↔ band q ε ≤ separation d Δ τt τf := by
  rw [two_links_iff hq hε0 hε (sameCoupling_pos _ _) (crossCoupling_pos _ _ _ _), same_div_cross,
    band]
  exact (log_le_iff_le_exp (contrastRatio_pos hq hε0 hε)).symm

/-- **One stream.** Some `β ≥ 0` gives the cross link at least `1 − ε` and the same link at most
`ε` exactly when `s ≤ −L`. -/
theorem one_stream_iff {q ε d Δ τt τf : ℝ} (hq : 0 < q) (hε0 : 0 < ε) (hε : ε < 1 / 2) :
    (∃ β : ℝ, 0 ≤ β ∧ 1 - ε ≤ tempLink (β * crossCoupling d Δ τt τf) q ∧
        tempLink (β * sameCoupling d τt) q ≤ ε) ↔ separation d Δ τt τf ≤ -band q ε := by
  have h : crossCoupling d Δ τt τf / sameCoupling d τt = exp (-separation d Δ τt τf) := by
    rw [← inv_div, same_div_cross, ← exp_neg]
  rw [two_links_iff hq hε0 hε (crossCoupling_pos _ _ _ _) (sameCoupling_pos _ _), h,
    ← log_le_iff_le_exp (contrastRatio_pos hq hε0 hε), ← band]
  constructor <;> intro h' <;> linarith

/-- **Neither regime inside the band.** -/
theorem neither_regime {q ε d Δ τt τf : ℝ} (hq : 0 < q) (hε0 : 0 < ε) (hε : ε < 1 / 2)
    (hs : |separation d Δ τt τf| < band q ε) :
    ¬ (∃ β : ℝ, 0 ≤ β ∧ 1 - ε ≤ tempLink (β * sameCoupling d τt) q ∧
        tempLink (β * crossCoupling d Δ τt τf) q ≤ ε) ∧
      ¬ (∃ β : ℝ, 0 ≤ β ∧ 1 - ε ≤ tempLink (β * crossCoupling d Δ τt τf) q ∧
        tempLink (β * sameCoupling d τt) q ≤ ε) := by
  rw [two_streams_iff hq hε0 hε, one_stream_iff hq hε0 hε]
  obtain ⟨h1, h2⟩ := abs_lt.1 hs
  exact ⟨fun h => by linarith, fun h => by linarith⟩

/-- **At `s = 0` neither regime holds,** for every `ε < 1/2`. -/
theorem neither_at_zero {q ε d Δ τt τf : ℝ} (hq : 0 < q) (hε0 : 0 < ε) (hε : ε < 1 / 2)
    (h0 : separation d Δ τt τf = 0) :
    ¬ (∃ β : ℝ, 0 ≤ β ∧ 1 - ε ≤ tempLink (β * sameCoupling d τt) q ∧
        tempLink (β * crossCoupling d Δ τt τf) q ≤ ε) ∧
      ¬ (∃ β : ℝ, 0 ≤ β ∧ 1 - ε ≤ tempLink (β * crossCoupling d Δ τt τf) q ∧
        tempLink (β * sameCoupling d τt) q ≤ ε) :=
  neither_regime hq hε0 hε (by rw [h0, abs_zero]; exact band_pos hq hε0 hε)

/-- **In the stimulus:** two streams exactly when `Δ ≥ τ_f·(d/τ_t + L)`, a line of slope
`τ_f/τ_t` and intercept `τ_f·L` in the plane of tone duration and interval. -/
theorem two_streams_iff_interval {q ε d Δ τt τf : ℝ} (hq : 0 < q) (hε0 : 0 < ε) (hε : ε < 1 / 2)
    (hτf : 0 < τf) :
    (∃ β : ℝ, 0 ≤ β ∧ 1 - ε ≤ tempLink (β * sameCoupling d τt) q ∧
        tempLink (β * crossCoupling d Δ τt τf) q ≤ ε) ↔ τf * (d / τt + band q ε) ≤ Δ := by
  rw [two_streams_iff hq hε0 hε, separation,
    show (band q ε ≤ Δ / τf - d / τt ↔ d / τt + band q ε ≤ Δ / τf) from
      ⟨fun h => by linarith, fun h => by linarith⟩, le_div_iff₀ hτf, mul_comm]

/-! ### Part 2: what one demonstration fixes -/

/-- **The region one demonstration fixes.** For `L > 0`, `0 < d₁` and positive `Δ`, `τ_t`, `τ_f`:
two streams at `d₁` (`s₁ ≥ L`) and one at `d₂` (`s₂ ≤ −L`) hold together exactly when
`L < d₂/τ_t` and `Δ/(d₂/τ_t − L) ≤ τ_f ≤ Δ/(d₁/τ_t + L)`. -/
theorem demonstration_iff {L d₁ d₂ Δ τt τf : ℝ} (hL : 0 < L) (hd₁ : 0 < d₁) (hΔ : 0 < Δ)
    (ht : 0 < τt) (hf : 0 < τf) :
    (L ≤ separation d₁ Δ τt τf ∧ separation d₂ Δ τt τf ≤ -L) ↔
      (L < d₂ / τt ∧ Δ / (d₂ / τt - L) ≤ τf ∧ τf ≤ Δ / (d₁ / τt + L)) := by
  have hr : 0 < Δ / τf := div_pos hΔ hf
  have ha : 0 < d₁ / τt := div_pos hd₁ ht
  unfold separation
  constructor
  · rintro ⟨h1, h2⟩
    have hb : L < d₂ / τt := by linarith
    have hb' : 0 < d₂ / τt - L := by linarith
    have ha' : 0 < d₁ / τt + L := by linarith
    have e1 : Δ / τf ≤ d₂ / τt - L := by linarith
    have e2 : d₁ / τt + L ≤ Δ / τf := by linarith
    rw [div_le_iff₀ hf] at e1
    rw [le_div_iff₀ hf] at e2
    refine ⟨hb, ?_, ?_⟩
    · rw [div_le_iff₀ hb', mul_comm]
      exact e1
    · rw [le_div_iff₀ ha', mul_comm]
      exact e2
  · rintro ⟨hb, h1, h2⟩
    rw [div_le_iff₀ (by linarith)] at h1
    rw [le_div_iff₀ (by linarith)] at h2
    have e1 : Δ / τf ≤ d₂ / τt - L := by
      rw [div_le_iff₀ hf, mul_comm]
      exact h1
    have e2 : d₁ / τt + L ≤ Δ / τf := by
      rw [le_div_iff₀ hf, mul_comm]
      exact h2
    constructor <;> linarith

/-- **The time constant is bounded:** `τ_t ≤ (d₂ − d₁)/(2L)`. -/
theorem demonstration_bound {L d₁ d₂ Δ τt τf : ℝ} (hL : 0 < L) (ht : 0 < τt)
    (h : L ≤ separation d₁ Δ τt τf ∧ separation d₂ Δ τt τf ≤ -L) :
    τt ≤ (d₂ - d₁) / (2 * L) := by
  unfold separation at h
  have h2 : 2 * L ≤ (d₂ - d₁) / τt := by
    rw [sub_div]
    linarith [h.1, h.2]
  rw [le_div_iff₀ ht] at h2
  rw [le_div_iff₀ (by linarith), mul_comm]
  exact h2

/-- **The demonstration on the link graph.** With `L = band q ε`, the model is in the two-stream
regime at `d₁` and the one-stream regime at `d₂` exactly in the region of `demonstration_iff`, and
then `τ_t ≤ (d₂ − d₁)/(2L)`. -/
theorem demonstration {q ε d₁ d₂ Δ τt τf : ℝ} (hq : 0 < q) (hε0 : 0 < ε) (hε : ε < 1 / 2)
    (hd₁ : 0 < d₁) (hΔ : 0 < Δ) (ht : 0 < τt) (hf : 0 < τf) :
    ((∃ β : ℝ, 0 ≤ β ∧ 1 - ε ≤ tempLink (β * sameCoupling d₁ τt) q ∧
        tempLink (β * crossCoupling d₁ Δ τt τf) q ≤ ε) ∧
      (∃ β : ℝ, 0 ≤ β ∧ 1 - ε ≤ tempLink (β * crossCoupling d₂ Δ τt τf) q ∧
        tempLink (β * sameCoupling d₂ τt) q ≤ ε)) ↔
      (band q ε < d₂ / τt ∧ Δ / (d₂ / τt - band q ε) ≤ τf ∧ τf ≤ Δ / (d₁ / τt + band q ε)) := by
  rw [two_streams_iff hq hε0 hε, one_stream_iff hq hε0 hε]
  exact demonstration_iff (band_pos hq hε0 hε) hd₁ hΔ ht hf

theorem band_bounds :
    (1.33 : ℝ) < band 2 (1 / 4) ∧ band 2 (1 / 4) < 1.345 ∧
      (0.69 : ℝ) < band 20 (1 / 4) ∧ band 20 (1 / 4) < 0.71 := by
  obtain ⟨⟨a1, a2⟩, ⟨b1, b2⟩, -⟩ := contrastRatio_check
  have l2a := log_two_gt_d9
  have l2b := log_two_lt_d9
  have hlog4 : log 4 = 2 * log 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, log_pow]
    norm_num
  have h38 : (1.33 : ℝ) < log 3.80 := by
    have e : log 3.80 = log 4 + log 0.95 := by
      rw [← log_mul (by norm_num) (by norm_num)]
      norm_num
    have h := one_sub_inv_le_log_of_pos (show (0 : ℝ) < 0.95 by norm_num)
    have hi : (0.95 : ℝ)⁻¹ < 1.0527 := by norm_num
    rw [e, hlog4]
    linarith
  have h382 : log 3.82 < (1.345 : ℝ) := by
    have e : log 3.82 = log 4 + log 0.955 := by
      rw [← log_mul (by norm_num) (by norm_num)]
      norm_num
    have h := log_le_sub_one_of_pos (show (0 : ℝ) < 0.955 by norm_num)
    rw [e, hlog4]
    linarith
  have h201 : (0.69 : ℝ) < log 2.01 := by
    have := log_lt_log (by norm_num) (show (2 : ℝ) < 2.01 by norm_num)
    linarith
  have h203 : log 2.03 < (0.71 : ℝ) := by
    have e : log 2.03 = log 2 + log 1.015 := by
      rw [← log_mul (by norm_num) (by norm_num)]
      norm_num
    have h := log_le_sub_one_of_pos (show (0 : ℝ) < 1.015 by norm_num)
    rw [e]
    linarith
  unfold band
  exact ⟨h38.trans (log_lt_log (by norm_num) a1), (log_lt_log (by linarith) a2).trans h382,
    h201.trans (log_lt_log (by norm_num) b1), (log_lt_log (by linarith) b2).trans h203⟩

/-- **The check values.** At `d₁ = 0.1`, `d₂ = 0.4` the bound `(d₂ − d₁)/(2L)` lies in
`(0.111, 0.113)` at `(q, ε) = (2, 1/4)` and in `(0.211, 0.218)` at `(20, 1/4)`. -/
theorem demonstration_values :
    ((0.111 : ℝ) < (0.4 - 0.1) / (2 * band 2 (1 / 4)) ∧
        (0.4 - 0.1) / (2 * band 2 (1 / 4)) < 0.113) ∧
      ((0.211 : ℝ) < (0.4 - 0.1) / (2 * band 20 (1 / 4)) ∧
        (0.4 - 0.1) / (2 * band 20 (1 / 4)) < 0.218) := by
  obtain ⟨a1, a2, b1, b2⟩ := band_bounds
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · rw [lt_div_iff₀ (by linarith)]
    linarith
  · rw [div_lt_iff₀ (by linarith)]
    linarith
  · rw [lt_div_iff₀ (by linarith)]
    linarith
  · rw [div_lt_iff₀ (by linarith)]
    linarith

/-! ### Part 3: the two streams as components -/

/-- The couplings of `n` alternating tones: `J_x` one step apart, `J_s` two steps apart, `0`
otherwise. -/
def toneCoupling (n : ℕ) (Jx Js : ℝ) (i j : Fin n) : ℝ :=
  if (i : ℕ) + 1 = j ∨ (j : ℕ) + 1 = i then Jx
  else if (i : ℕ) + 2 = j ∨ (j : ℕ) + 2 = i then Js else 0

theorem toneCoupling_symm (n : ℕ) (Jx Js : ℝ) (i j : Fin n) :
    toneCoupling n Jx Js i j = toneCoupling n Jx Js j i := by
  unfold toneCoupling
  simp only [or_comm]

theorem toneCoupling_nonneg {n : ℕ} {Jx Js : ℝ} (hx : 0 ≤ Jx) (hs : 0 ≤ Js) (i j : Fin n) :
    0 ≤ toneCoupling n Jx Js i j := by
  unfold toneCoupling
  split_ifs
  · exact hx
  · exact hs
  · exact le_rfl

theorem toneCoupling_two {n : ℕ} (Jx Js : ℝ) {i j : Fin n} (h : (i : ℕ) + 2 = j) :
    toneCoupling n Jx Js i j = Js := by
  unfold toneCoupling
  rw [if_neg (by omega), if_pos (Or.inl h)]

/-- The even tones. -/
def evens (n : ℕ) : Set (Fin n) := {i | (i : ℕ) % 2 = 0}

/-- **The window on any number of tones.** For `n ≥ 3`, if the cut weight of the even tones is
`W > 0`, then every `β` with `linkThreshold q θ/J_s ≤ β < −log(1 − θ)/W` makes the connection cut
graph join every pair two steps apart and no pair of opposite parity. -/
theorem stream_window {n : ℕ} (hn : 3 ≤ n) {Jx Js q θ β W : ℝ} (hx : 0 ≤ Jx) (hs : 0 < Js)
    (hq : 1 ≤ q) (φ : (Fin n → Fin n → ℝ) → Set (Config (Fin n)) → ℝ) (hφ : IsRandomCluster φ q)
    (hθ0 : 0 < θ) (hθ1 : θ < 1)
    (hW : cutWeight (toneCoupling n Jx Js) (toneCoupling_symm n Jx Js) (evens n) = W)
    (hW0 : 0 < W) (hlo : linkThreshold q θ / Js ≤ β) (hhi : β < -log (1 - θ) / W) :
    (∀ i j : Fin n, (i : ℕ) + 2 = j → (connCutGraph (toneCoupling n Jx Js) φ β θ).Adj i j) ∧
      ∀ u v : Fin n, (u : ℕ) % 2 ≠ (v : ℕ) % 2 →
        ¬ (connCutGraph (toneCoupling n Jx Js) φ β θ).Adj u v := by
  have hJ := toneCoupling_nonneg (n := n) hx hs.le
  have win : ∀ i j : Fin n, (i : ℕ) + 2 = j →
      (connCutGraph (toneCoupling n Jx Js) φ β θ).Adj i j ∧ ∀ u v, u ∈ evens n → v ∉ evens n →
        ¬ (connCutGraph (toneCoupling n Jx Js) φ β θ).Adj u v := by
    intro i j hij
    have hc := toneCoupling_two (n := n) Jx Js hij
    have hne : i ≠ j := fun h => by rw [h] at hij; omega
    exact cutGraph_window (toneCoupling n Jx Js) hJ (toneCoupling_symm n Jx Js) hq φ hφ hθ0 hθ1
      hne (by rw [hc]; exact hs) (by rw [hW]; exact hW0) (by rwa [hc]) (by rwa [hW])
  have hE := (win ⟨0, by omega⟩ ⟨2, by omega⟩ rfl).2
  refine ⟨fun i j hij => (win i j hij).1, fun u v huv hadj => ?_⟩
  by_cases hu : (u : ℕ) % 2 = 0
  · exact hE u v hu (by simp only [evens, Set.mem_setOf_eq]; omega) hadj
  · exact hE v u (by simp only [evens, Set.mem_setOf_eq]; omega) hu hadj.symm

/-- **The components are the parity classes.** On any graph on `n` tones that joins every pair two
steps apart and no pair of opposite parity, two tones are connected exactly when they have the same
parity. -/
theorem parity_components {n : ℕ} {G : SimpleGraph (Fin n)}
    (hadj : ∀ i j : Fin n, (i : ℕ) + 2 = j → G.Adj i j)
    (hno : ∀ u v : Fin n, (u : ℕ) % 2 ≠ (v : ℕ) % 2 → ¬ G.Adj u v) (u v : Fin n) :
    G.Reachable u v ↔ (u : ℕ) % 2 = (v : ℕ) % 2 := by
  constructor
  · intro h
    have hnc : NoCross (evens n) G := fun a b hab => by
      by_contra hc
      apply hno a b _ hab
      simp only [evens, Set.mem_setOf_eq] at hc
      omega
    have := hnc.mem_iff h
    simp only [evens, Set.mem_setOf_eq] at this
    omega
  · intro h
    have chain : ∀ k : ℕ, ∀ a : Fin n, ∀ hk : (a : ℕ) + 2 * k < n,
        G.Reachable a ⟨a + 2 * k, hk⟩ := by
      intro k
      induction k with
      | zero =>
        intro a hk
        have : (⟨a + 2 * 0, hk⟩ : Fin n) = a := Fin.ext (by simp)
        rw [this]
      | succ k ih =>
        intro a hk
        exact (ih a (by omega)).trans (hadj _ _ (by simp only; omega)).reachable
    rcases le_total (u : ℕ) v with huv | huv
    · obtain ⟨k, hk⟩ : ∃ k, (v : ℕ) = u + 2 * k := ⟨(v - u) / 2, by omega⟩
      have hv : v = ⟨u + 2 * k, by omega⟩ := Fin.ext hk
      rw [hv]
      exact chain k u _
    · obtain ⟨k, hk⟩ : ∃ k, (u : ℕ) = v + 2 * k := ⟨(u - v) / 2, by omega⟩
      have hu : u = ⟨v + 2 * k, by omega⟩ := Fin.ext hk
      rw [hu]
      exact (chain k v _).symm

/-- **The tones split into the two streams.** For `n ≥ 3` tones with even-tone cut weight `W > 0`
and any `β` in the window, the connected components of the connection cut graph are exactly the
even tones and the odd tones. -/
theorem streams_of_window {n : ℕ} (hn : 3 ≤ n) {Jx Js q θ β W : ℝ} (hx : 0 ≤ Jx) (hs : 0 < Js)
    (hq : 1 ≤ q) (φ : (Fin n → Fin n → ℝ) → Set (Config (Fin n)) → ℝ) (hφ : IsRandomCluster φ q)
    (hθ0 : 0 < θ) (hθ1 : θ < 1)
    (hW : cutWeight (toneCoupling n Jx Js) (toneCoupling_symm n Jx Js) (evens n) = W)
    (hW0 : 0 < W) (hlo : linkThreshold q θ / Js ≤ β) (hhi : β < -log (1 - θ) / W) (u v : Fin n) :
    (connCutGraph (toneCoupling n Jx Js) φ β θ).Reachable u v ↔ (u : ℕ) % 2 = (v : ℕ) % 2 :=
  have h := stream_window hn hx hs hq φ hφ hθ0 hθ1 hW hW0 hlo hhi
  parity_components h.1 h.2 u v

/-- **The window is nonempty** exactly when `J_s/J_x > c·linkThreshold q θ/(−log(1 − θ))`, for a
cut weight `c·J_x`. -/
theorem window_nonempty_iff {q θ Jx Js c : ℝ} (hq : 0 < q) (hθ0 : 0 < θ) (hθ1 : θ < 1)
    (hx : 0 < Jx) (hs : 0 < Js) (hc : 0 < c) :
    (∃ β, linkThreshold q θ / Js ≤ β ∧ β < -log (1 - θ) / (c * Jx)) ↔
      c * linkThreshold q θ / -log (1 - θ) < Js / Jx := by
  have hL := linkThreshold_pos hq hθ0 hθ1
  have hl : 0 < -log (1 - θ) := neg_pos.2 (log_neg (by linarith) (by linarith))
  rw [cutGraph_window_nonempty_iff hq hθ0 hθ1 hs (mul_pos hc hx),
    div_lt_div_iff₀ hs hL, div_lt_div_iff₀ hl hx]
  constructor <;> intro h <;> linarith

/-- **In the stimulus,** with `J_s/J_x = e^s`: the window is nonempty exactly when
`s > log c + log(linkThreshold q θ/(−log(1 − θ)))`. -/
theorem window_nonempty_iff_separation {q θ d Δ τt τf c : ℝ} (hq : 0 < q) (hθ0 : 0 < θ)
    (hθ1 : θ < 1) (hc : 0 < c) :
    (∃ β, linkThreshold q θ / sameCoupling d τt ≤ β ∧
        β < -log (1 - θ) / (c * crossCoupling d Δ τt τf)) ↔
      log c + log (linkThreshold q θ / -log (1 - θ)) < separation d Δ τt τf := by
  have hL := linkThreshold_pos hq hθ0 hθ1
  have hl : 0 < -log (1 - θ) := neg_pos.2 (log_neg (by linarith) (by linarith))
  rw [window_nonempty_iff hq hθ0 hθ1 (crossCoupling_pos _ _ _ _) (sameCoupling_pos _ _) hc,
    same_div_cross, ← log_mul hc.ne' (div_pos hL hl).ne', mul_div_assoc,
    log_lt_iff_lt_exp (mul_pos hc (div_pos hL hl))]

/-! #### Three, four and six tones -/

theorem cutPairs_evens_three :
    cutPairs (evens 3) = {s((0 : Fin 3), 1), s(1, 2)} := by
  classical
  ext e
  induction e using Sym2.ind with
  | _ u v =>
    simp only [cutPairs, Finset.mem_filter, Finset.mem_univ, true_and, crosses_mk, evens,
      Set.mem_setOf_eq]
    fin_cases u <;> fin_cases v <;> decide

theorem cutPairs_evens_four :
    cutPairs (evens 4) = {s((0 : Fin 4), 1), s(0, 3), s(1, 2), s(2, 3)} := by
  classical
  ext e
  induction e using Sym2.ind with
  | _ u v =>
    simp only [cutPairs, Finset.mem_filter, Finset.mem_univ, true_and, crosses_mk, evens,
      Set.mem_setOf_eq]
    fin_cases u <;> fin_cases v <;> decide

theorem cutPairs_evens_six :
    cutPairs (evens 6) = {s((0 : Fin 6), 1), s(0, 3), s(0, 5), s(1, 2), s(1, 4), s(2, 3),
      s(2, 5), s(3, 4), s(4, 5)} := by
  classical
  ext e
  induction e using Sym2.ind with
  | _ u v =>
    simp only [cutPairs, Finset.mem_filter, Finset.mem_univ, true_and, crosses_mk, evens,
      Set.mem_setOf_eq]
    fin_cases u <;> fin_cases v <;> decide

/-- **The cut weight of the even tones is `(n − 1)·J_x`** at `n = 3`. -/
theorem cutWeight_evens_three (Jx Js : ℝ) :
    cutWeight (toneCoupling 3 Jx Js) (toneCoupling_symm 3 Jx Js) (evens 3) = 2 * Jx := by
  rw [cutWeight, cutPairs_evens_three, Finset.sum_pair (by decide)]
  simp [symCoupling, toneCoupling]
  ring

/-- **The cut weight of the even tones is `(n − 1)·J_x`** at `n = 4`. -/
theorem cutWeight_evens_four (Jx Js : ℝ) :
    cutWeight (toneCoupling 4 Jx Js) (toneCoupling_symm 4 Jx Js) (evens 4) = 3 * Jx := by
  rw [cutWeight, cutPairs_evens_four, Finset.sum_insert (by decide), Finset.sum_insert (by decide),
    Finset.sum_pair (by decide)]
  simp [symCoupling, toneCoupling]
  ring

/-- **The cut weight of the even tones is `(n − 1)·J_x`** at `n = 6`. -/
theorem cutWeight_evens_six (Jx Js : ℝ) :
    cutWeight (toneCoupling 6 Jx Js) (toneCoupling_symm 6 Jx Js) (evens 6) = 5 * Jx := by
  rw [cutWeight, cutPairs_evens_six]
  repeat rw [Finset.sum_insert (by decide)]
  rw [Finset.sum_singleton]
  simp [symCoupling, toneCoupling]
  ring

/-- **Four tones.** For every `β` with `linkThreshold q θ/J_s ≤ β < −log(1 − θ)/(3J_x)`, the
connection cut graph joins `0–2` and `1–3`, joins no pair of opposite parity, and its components
are the even and the odd tones. -/
theorem four_tone_streams {Jx Js q θ β : ℝ} (hx : 0 < Jx) (hs : 0 < Js) (hq : 1 ≤ q)
    (φ : (Fin 4 → Fin 4 → ℝ) → Set (Config (Fin 4)) → ℝ) (hφ : IsRandomCluster φ q)
    (hθ0 : 0 < θ) (hθ1 : θ < 1) (hlo : linkThreshold q θ / Js ≤ β)
    (hhi : β < -log (1 - θ) / (3 * Jx)) :
    cutWeight (toneCoupling 4 Jx Js) (toneCoupling_symm 4 Jx Js) (evens 4) = 3 * Jx ∧
      (connCutGraph (toneCoupling 4 Jx Js) φ β θ).Adj 0 2 ∧
      (connCutGraph (toneCoupling 4 Jx Js) φ β θ).Adj 1 3 ∧
      (∀ u v : Fin 4, (u : ℕ) % 2 ≠ (v : ℕ) % 2 →
        ¬ (connCutGraph (toneCoupling 4 Jx Js) φ β θ).Adj u v) ∧
      ∀ u v : Fin 4, (connCutGraph (toneCoupling 4 Jx Js) φ β θ).Reachable u v ↔
        (u : ℕ) % 2 = (v : ℕ) % 2 := by
  have hW := cutWeight_evens_four Jx Js
  have h := stream_window (by norm_num) hx.le hs hq φ hφ hθ0 hθ1 hW (by positivity) hlo hhi
  exact ⟨hW, h.1 0 2 rfl, h.1 1 3 rfl, h.2,
    streams_of_window (by norm_num) hx.le hs hq φ hφ hθ0 hθ1 hW (by positivity) hlo hhi⟩

/-- **Three tones.** The components are `{0, 2}` and the single tone `1`. -/
theorem three_tone_streams {Jx Js q θ β : ℝ} (hx : 0 < Jx) (hs : 0 < Js) (hq : 1 ≤ q)
    (φ : (Fin 3 → Fin 3 → ℝ) → Set (Config (Fin 3)) → ℝ) (hφ : IsRandomCluster φ q)
    (hθ0 : 0 < θ) (hθ1 : θ < 1) (hlo : linkThreshold q θ / Js ≤ β)
    (hhi : β < -log (1 - θ) / (2 * Jx)) :
    cutWeight (toneCoupling 3 Jx Js) (toneCoupling_symm 3 Jx Js) (evens 3) = 2 * Jx ∧
      ∀ u v : Fin 3, (connCutGraph (toneCoupling 3 Jx Js) φ β θ).Reachable u v ↔
        (u : ℕ) % 2 = (v : ℕ) % 2 :=
  ⟨cutWeight_evens_three Jx Js, streams_of_window (by norm_num) hx.le hs hq φ hφ hθ0 hθ1
    (cutWeight_evens_three Jx Js) (by positivity) hlo hhi⟩

/-- **Six tones.** -/
theorem six_tone_streams {Jx Js q θ β : ℝ} (hx : 0 < Jx) (hs : 0 < Js) (hq : 1 ≤ q)
    (φ : (Fin 6 → Fin 6 → ℝ) → Set (Config (Fin 6)) → ℝ) (hφ : IsRandomCluster φ q)
    (hθ0 : 0 < θ) (hθ1 : θ < 1) (hlo : linkThreshold q θ / Js ≤ β)
    (hhi : β < -log (1 - θ) / (5 * Jx)) :
    cutWeight (toneCoupling 6 Jx Js) (toneCoupling_symm 6 Jx Js) (evens 6) = 5 * Jx ∧
      ∀ u v : Fin 6, (connCutGraph (toneCoupling 6 Jx Js) φ β θ).Reachable u v ↔
        (u : ℕ) % 2 = (v : ℕ) % 2 :=
  ⟨cutWeight_evens_six Jx Js, streams_of_window (by norm_num) hx.le hs hq φ hφ hθ0 hθ1
    (cutWeight_evens_six Jx Js) (by positivity) hlo hhi⟩

/-- **The witness.** Four tones, `J_s = 8`, `J_x = 1`, `q = 2`, `θ = 1/2`: the window is
`[log 3/8, log 2/3)`, nonempty because `8 > 3·log 3/log 2`; at `β = log 3/8` under the
random-cluster law the components are the even and the odd tones. -/
theorem four_tone_witness :
    linkThreshold 2 (1 / 2) / 8 = log 3 / 8 ∧ -log (1 - 1 / 2) / (3 * 1) = log 2 / 3 ∧
      3 * linkThreshold 2 (1 / 2) / -log (1 - 1 / 2) < 8 / 1 ∧
      ∀ u v : Fin 4,
        (connCutGraph (toneCoupling 4 1 8) (randomCluster 2) (log 3 / 8) (1 / 2)).Reachable u v ↔
          (u : ℕ) % 2 = (v : ℕ) % 2 := by
  have hL : linkThreshold 2 (1 / 2) = log 3 := by
    unfold linkThreshold
    norm_num
  have h2 : -log (1 - 1 / 2 : ℝ) = log 2 := (window_half (q := 2)).1
  have hlog2 : 0 < log 2 := log_pos (by norm_num)
  have h3 : 3 * log 3 < 8 * log 2 := by
    have := log_lt_log (by norm_num) (show (3 : ℝ) ^ 3 < 2 ^ 8 by norm_num)
    rwa [log_pow, log_pow, Nat.cast_ofNat, Nat.cast_ofNat] at this
  refine ⟨by rw [hL], by rw [h2]; norm_num, ?_, ?_⟩
  · rw [hL, h2, div_lt_div_iff₀ hlog2 (by norm_num)]
    linarith
  · exact (four_tone_streams (by norm_num) (by norm_num) (by norm_num) (randomCluster 2)
      (isRandomCluster_randomCluster 2) (by norm_num) (by norm_num) (by rw [hL])
      (by rw [h2, div_lt_div_iff₀ (by norm_num) (by norm_num)]; linarith)).2.2.2.2

#print axioms two_streams_iff
#print axioms one_stream_iff
#print axioms neither_regime
#print axioms neither_at_zero
#print axioms band_pos
#print axioms band_strictAntiOn
#print axioms two_streams_iff_interval
#print axioms demonstration_iff
#print axioms demonstration_bound
#print axioms demonstration
#print axioms demonstration_values
#print axioms stream_window
#print axioms parity_components
#print axioms streams_of_window
#print axioms window_nonempty_iff
#print axioms window_nonempty_iff_separation
#print axioms cutWeight_evens_three
#print axioms cutWeight_evens_four
#print axioms cutWeight_evens_six
#print axioms three_tone_streams
#print axioms four_tone_streams
#print axioms six_tone_streams
#print axioms four_tone_witness

end

end TimeFrequency.AlternatingToneStreams
