# Slice 3 — one stream or two: alternating tones on the link graph

**Question.** Two tones alternate. Listeners hear one stream when the tones are slow and two streams, one per frequency, when they are fast. Under a link model with one decay constant in time and one in log-frequency, where is the boundary, and does the cut graph of S31 return the two streams?

**Source.** McLoughlin (2009), §4.5.1 (proximity): A4 and a tone over an octave higher, alternating with no gaps, are heard as one stream at 400 ms per tone and as two at 100 ms per tone. The demonstration uses 440 Hz and 932 Hz, an interval Δ = log₂(932/440) ≈ 1.083 octaves. The link model is the coordinating session's; the theorems are about that model, and whether hearing follows it is a hypothesis.

**Conventions.** Tone k = 0, …, n − 1 starts at time k·d, with d > 0 seconds per tone, at log-frequency 0 for even k and Δ > 0 octaves for odd k. The coupling of two tones is exp(−|time difference|/τ_t − |log-frequency difference|/τ_f) with τ_t, τ_f > 0. So successive tones have the **cross** coupling J_x = exp(−d/τ_t − Δ/τ_f), and successive tones of one frequency have the **same** coupling J_s = exp(−2d/τ_t). Put s = Δ/τ_f − d/τ_t, so that J_s/J_x = e^s, and L(q, ε) = log(`contrastRatio q ε`), which is positive by `one_lt_contrastRatio`. Link values are `tempLink`.

1. **Three regimes,** from `two_links_iff`, for q > 0 and 0 < ε < 1/2.
   - Some β ≥ 0 gives the same link a value of at least 1 − ε and the cross link at most ε if and only if s ≥ L. This is the two-stream regime.
   - Some β ≥ 0 gives the cross link at least 1 − ε and the same link at most ε if and only if s ≤ −L. This is the one-stream regime.
   - For |s| < L neither holds. The band contains s = 0 and narrows strictly as q grows (`contrastRatio_strictAntiOn`).
   - In the stimulus: two streams exactly when Δ ≥ τ_f·(d/τ_t + L). In the plane of tone duration and interval the boundary is a line of slope τ_f/τ_t and intercept τ_f·L.
2. **What one demonstration fixes.** Suppose the model is in the two-stream regime at duration d₁ and in the one-stream regime at d₂ > d₁, at the same Δ. Then τ_t ≤ (d₂ − d₁)/(2L), and τ_f lies between Δ/(d₂/τ_t − L) and Δ/(d₁/τ_t + L). Conversely every pair (τ_t, τ_f) in that region puts the model in both regimes. Check values for d₁ = 0.1, d₂ = 0.4: τ_t ≤ 0.112 s at (q, ε) = (2, 1/4) and τ_t ≤ 0.214 s at (20, 1/4). State them as intervals if cheap.
3. **The two streams as components,** from `cutGraph_window`, for q ≥ 1 and θ ∈ (0, 1). Take n ≥ 3 tones with coupling J_x between tones one step apart, J_s between tones two steps apart and zero otherwise, and let S be the even tones.
   - `cutWeight` of S is (n − 1)·J_x.
   - For every β with `linkThreshold q θ`/J_s ≤ β < −log(1 − θ)/((n − 1)·J_x), the graph `connCutGraph J φ β θ` joins every pair two steps apart and joins no pair of opposite parity. Its connected components are exactly the even tones and the odd tones.
   - That interval is nonempty exactly when s > log(n − 1) + log(`linkThreshold q θ`/(−log(1 − θ))). At θ = 1/2 the last term is log(log(1 + q)/log 2).
   - Required for n = 4. A general n is the reach item; if the count of cut pairs is costly, prove n = 4 and n = 6 and say so.
   - Witness: n = 4, J_s = 8, J_x = 1, q = 2, θ = 1/2. The window is [log 3/8, log 2/3), about [0.137, 0.231), and for four tones it is nonempty exactly when J_s/J_x > 3·log 3/log 2 ≈ 4.755.
   - For the report: the window found this way asks for a separation that grows with log(n − 1). It comes from the cut bound of S30, which is an upper bound on connection across the cut, so it does not settle whether the true requirement grows with the number of tones. Say so and leave it open.

**Acceptance.** Parts 1 and 2 proved for all positive d, Δ, τ_t and τ_f. Part 3 proved at n = 4 with its witness, on a random-cluster law that meets `IsRandomCluster`. Check the trivial cases: at s = 0 neither regime holds for any ε < 1/2, and at n = 3 the odd stream is a single tone.

**Suggested module.** A sibling of [RandomClusterTemperature.lean](../../../../../lean/Lemmas/RandomClusterTemperature.lean), for example `AlternatingToneStreams.lean`, placed by the harness's promotion rule.

**For a later brief.** A lower bound on connection across the streams that uses all n − 1 cross links together, which would decide whether the requirement grows with n. Couplings at every range, where the cut weight per tone is e^(−Δ/τ_f)/sinh(d/τ_t). Couplings that decay with age, so that only a bounded stretch of the sequence is linked at once. The other grouping cues of §4.5 as link rules: common modulation, harmonic ratio within 3%, and continuity of a frequency track.

## Report (Lean chip, 2026-11-24)

Parts 1 and 2 are proved without `sorry` for all positive `d`, `Δ`, `τ_t`, `τ_f`, and the check values are stated as intervals. Part 3 is proved:
- at `n = 3`, `4` and `6`, with the `n = 4` witness;
- for every `n ≥ 3`, given the cut-weight count, so the general-`n` reach item reduces to that count.

No posed statement was false.

**Module.** `lean/Enthymemata/TimeFrequency/AlternatingToneStreams.lean`, namespace `TimeFrequency.AlternatingToneStreams`. It imports `Lemmas.RandomClusterTemperature` (S31, which imports S30) and Mathlib's exponential bounds. The module sits in `Enthymemata`, beside the other slices, and the TimeFrequency barrel imports it. By the promotion rule it is a candidate for `Lemmas/` after review.

**Checks.** All 23 results print `[propext, Classical.choice, Quot.sound]`. The TimeFrequency build has 0 warnings, meta-CI marks the module `PROOF-CLOSED`, and meta-CI passes.

### Changes from the posed form
- **Couplings.** They are `crossCoupling = exp(−d/τ_t − Δ/τ_f)` and `sameCoupling = exp(−2d/τ_t)`, with `separation s = Δ/τ_f − d/τ_t` and `band L = log R(q, ε)`.
- **Part 2 region.** It carries the side condition `L < d₂/τ_t`, without which `Δ/(d₂/τ_t − L)` is not a lower bound. It follows from the two regimes, and conversely it is part of the region.
- **Part 3, general `n`.**
  - `stream_window` and `streams_of_window` hold for every `n ≥ 3`, given the cut weight `W` of the even tones.
  - The count `W = (n − 1)·J_x` is proved at `n = 3, 4, 6` (`cutWeight_evens_*`), not for general `n`. The remaining reduction for general `n` is exactly that count.
  - The window of `cutGraph_window` joins any pair two steps apart whatever side it is on. So only the even side's cut is needed, and opposite-parity edges are excluded by symmetry.

### Results
- **Part 1, three regimes.** Take `q > 0` and `0 < ε < 1/2`.
  - `two_streams_iff`: some `β ≥ 0` gives the same link at least `1 − ε` and the cross link at most `ε` exactly when `s ≥ L`.
  - `one_stream_iff`: the same with the links exchanged holds exactly when `s ≤ −L`.
  - `neither_regime`: neither holds for `|s| < L`.
  - `neither_at_zero`, `band_pos`: the band contains `s = 0`.
  - `band_strictAntiOn`: `L` strictly decreases in `q > 0`.
  - `two_streams_iff_interval`: two streams exactly when `Δ ≥ τ_f(d/τ_t + L)`. In the plane of duration and interval, that is a line of slope `τ_f/τ_t` and intercept `τ_f·L`.
- **Part 2, one demonstration.** Take `0 < d₁` and positive `Δ`, `τ_t`, `τ_f`.
  - `demonstration` (through `demonstration_iff`): two streams at `d₁` and one stream at `d₂` hold together exactly when `L < d₂/τ_t` and `Δ/(d₂/τ_t − L) ≤ τ_f ≤ Δ/(d₁/τ_t + L)`. Both directions are proved, so every pair in the region puts the model in both regimes.
  - `demonstration_bound`: `τ_t ≤ (d₂ − d₁)/(2L)`.
  - `band_bounds`, `demonstration_values`: at `d₁ = 0.1`, `d₂ = 0.4` this bound lies in `(0.111, 0.113)` for `(q, ε) = (2, 1/4)` and in `(0.211, 0.218)` for `(20, 1/4)`.
- **Part 3, the streams as components.** Take `q ≥ 1`, `θ ∈ (0, 1)` and any `φ` meeting `IsRandomCluster`.
  - `stream_window`: for `n ≥ 3`, with even-tone cut weight `W > 0`, every `β` with `linkThreshold q θ/J_s ≤ β < −log(1 − θ)/W` makes `connCutGraph` join every pair two steps apart and no pair of opposite parity.
  - `parity_components`: on any graph with those two properties, `u` and `v` are connected exactly when they have the same parity.
  - `streams_of_window` combines the two.
  - `cutWeight_evens_three`, `_four`, `_six`: the cut weight is `2J_x`, `3J_x` and `5J_x`.
  - `three_tone_streams`: at `n = 3` the components are `{0, 2}` and the single odd tone `{1}`.
  - `four_tone_streams` adds the explicit edges `0–2` and `1–3`. `six_tone_streams` is the `n = 6` case.
  - `window_nonempty_iff`: the window for `W = c·J_x` is nonempty exactly when `J_s/J_x > c·linkThreshold q θ/(−log(1 − θ))`.
  - `window_nonempty_iff_separation`: in the stimulus that reads `s > log c + log(linkThreshold q θ/(−log(1 − θ)))`, with `c = n − 1`. At `θ = 1/2`, S31's `window_half` gives `−log(1/2) = log 2` and `linkThreshold q (1/2) = log(1 + q)`.
  - `four_tone_witness`: take `n = 4`, `J_s = 8`, `J_x = 1`, `q = 2`, `θ = 1/2`.
    - The window is `[log 3/8, log 2/3)`, about `[0.137, 0.231)`; the decimal values are not formalized.
    - It is nonempty because `8 > 3 log 3/log 2`, which comes from `3³ < 2⁸`.
    - At `β = log 3/8`, under `randomCluster 2`, the components are the even and the odd tones.
- **Open point.**
  - The window asks for a separation that grows with `log(n − 1)`, because it uses S30's cut bound `P(i ↔ j) ≤ 1 − e^{−βW}`.
  - That is an upper bound on connection across the cut.
  - So it does not decide whether the true requirement grows with the number of tones. This is left open, as the brief asks.
- **Trivial cases.** At `s = 0` neither regime holds for any `ε < 1/2` (`neither_at_zero`). At `n = 3` the odd stream is the single tone `1` (`three_tone_streams`).

### Methods

**Regimes.**
- `J_s/J_x = e^{−2d/τ_t + d/τ_t + Δ/τ_f} = e^s`.
- S31's `two_links_iff` with `(J_a, J_b) = (J_s, J_x)` reads `R ≤ e^s`, that is `L ≤ s`. With the links exchanged it reads `R ≤ e^{−s}`, that is `s ≤ −L`.
- `L > 0` because `R > 1` (`one_lt_contrastRatio`), and `L` decreases because `R` does and `log` is increasing.
- Solving `s ≥ L` for `Δ` gives the stimulus line.

**One demonstration.**
- Write `a = d₁/τ_t`, `b = d₂/τ_t` and `r = Δ/τ_f > 0`. The two regimes are `a + L ≤ r` and `r ≤ b − L`.
- Multiplying by `τ_f > 0` turns them into `τ_f ≤ Δ/(a + L)` and, once `b − L > 0` (forced by `r > 0`), `Δ/(b − L) ≤ τ_f`. Every step reverses.
- Subtracting the two regimes gives `(d₂ − d₁)/τ_t ≥ 2L`.
- For the values: `R(2, 1/4) ∈ (3.80, 3.82)` and `R(20, 1/4) ∈ (2.01, 2.03)` (S31's `contrastRatio_check`) are pushed through `log`.
  - Lower bounds use `log 2 > 0.69314718` and `log x ≥ 1 − 1/x`.
  - Upper bounds use `log x ≤ x − 1`.
  - This gives `L ∈ (1.33, 1.345)` and `L ∈ (0.69, 0.71)`.

**Cut graph.**
- For a pair `i`, `i + 2`, the coupling is `J_s > 0`. S31's `cutGraph_window` with `S` the even tones puts that pair in the cut graph, whatever its parity, and puts no edge from an even tone to an odd one.
- A connected pair stays on one side. The cut graph opens no pair across `S` (`NoCross.mem_iff`), so reachability preserves parity.
- Conversely, same-parity tones `u ≤ v` differ by `2k`. Induction on `k` links them through the chain `u, u + 2, …`.
- The cut weight is the sum of `J` over the opposite-parity pairs. At `n = 3, 4, 6` the crossing pairs are enumerated by deciding each of the `n²` cases. Only the `n − 1` adjacent pairs carry weight, `J_x` each: pairs two apart never cross, and longer pairs have coupling `0`.
- The window `[ℓ/J_s, c_θ/(cJ_x))` is nonempty exactly when `cJ_xℓ < c_θJ_s`. Taking logarithms with `J_s/J_x = e^s` gives the separation form.
