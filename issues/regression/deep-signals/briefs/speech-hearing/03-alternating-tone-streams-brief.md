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
