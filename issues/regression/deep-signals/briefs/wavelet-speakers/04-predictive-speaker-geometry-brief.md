# 4. What speaker geometry must a predictive encoder preserve?

Proposed follow-up to [profile identification](03-linked-context-profiles-brief.md) and [predictive sufficiency in audio](../predictive-information-in-audio-brief.md). A returning speaker provides a test of representation quality when an earlier snippet helps predict an acoustic measurement on a different turn.

**Experiment.** In the balanced two-source model, let \(X\) be the available reference snippet and \(Z=f(X)\) a frozen code. A fresh same-source segment has measured response \(T\) and held-out context \(V\). Draw \(V\) independently of \(S,X\) with weights \(w_v\). Assume \(\mathbb E[T\mid S,X,V=v]=\mu_v+S a_v\). This explicitly excludes persistent residual channel or content effects after conditioning. The predictor sees \(Z,V\). Define \(m_X=\mathbb E[S\mid X]\), \(m_Z=\mathbb E[S\mid Z]\), and \(A=\sum_v w_v a_v^2\). Begin on finite spaces and restrict statements about conditional laws to positive-probability inputs.

**The objective.** Prove that the best full-snippet predictor is \(\mu_v+a_v m_X\), and the best code-based predictor is \(\mu_v+a_v m_Z\). For any heads \(g_v\), the excess squared loss above the full-snippet Bayes risk should be exactly

\[
A\,\mathbb E[(m_X-m_Z)^2]
+\mathbb E[(g_V(Z)-\mu_V-a_Vm_Z)^2].
\]

For \(A>0\), excess \(\eta\) therefore limits the loss of source information in posterior-mean squared error to \(\eta/A\). If all sampled contexts have zero contrast, construct an uninformative optimal encoder despite an informative reference snippet. Instantiate both cases with actual harmonic blocks. For an ambiguous reference, explicitly allow \(m_X\) strictly between \(-1\) and \(1\).

**Geometry and discrimination.** Give codes the pseudometric obtained from the weighted RMS distance between their *optimal decoded profiles*. Prove it equals \(\sqrt A\,|m_Z(z)-m_Z(z')|\). In this finite binary model the predictive profiles lie on a line segment between the two source profiles. Definite evidence for opposite sources reaches opposite ends when the reference identifies the source. Uncertain snippets give interior points. Use held-out responses to bound the error of a distance computed with fitted heads in mean square over two draws, accounting for both endpoints.

For two independently drawn snippets and independent balanced source draws, the posterior probability of a source match is \((1+m_Xm_{X'})/2\). Derive the corresponding code-based probability. With \(K=\mathbb E[m_X^2]\) and \(L=\mathbb E[m_Z^2]\), the target excess Brier risk for a match is \((K^2-L^2)/4\le \eta/(2A)\) when \(A>0\). This is a verification trial with its own prior on a match. The same-source training pairs obey a different sampling law. Apply the bound to a small reference distribution in which more than one pitch or context occurs per speaker.

**How much listening supplies evidence?** As a follow-up corollary, let the reference contain \(n\) conditionally independent draws from the same speaker, with finite one-draw observation laws \(P_+,P_-\). Include any observed context in the draw. Define their overlap \(\rho=\sum_x\sqrt{P_+(x)P_-(x)}\). Compare the optimal full-reference predictor with an oracle told the speaker. Target a squared-loss gap of at most \(A\rho^n\). Seek a sharp waveform example in which each draw is either shared by the two voices or reveals its source. This counts independently generated segments. Translating it to milliseconds of continuous speech would require a temporal dependence model.

**Which raw shapes can training determine?** Give two codes with identical held-out risk and decoded distances but arbitrarily different Euclidean distances, by jointly changing encoder scale and decoder slope. Also exhibit a nuisance coordinate ignored by the decoder that separates same-source snippets arbitrarily far. If seeking a Euclidean margin, prove a conditional statement using a declared Lipschitz bound on the decoder and uniform prediction error on the tested support. Report when low *mean* risk can still leave an individual pair ambiguous.

**Learning consequence.** The first theorem applies to every encoder attaining a specified population excess. To claim a finite recording budget, fix a constrained encoder/head class and attainable approximation error, bound estimation and optimization errors, and count the recordings used for teacher or pair construction. Name the fixed observation and code budget when comparing a wavelet frontend to a learned frontend. [Related evidence contracts](../deep-teaching/evidence-for-memory-depth-brief.md)

**Closure.** Supply the decomposition, a physical example with informative contexts, the induced distance and a same-speaker prediction bound. Record the label-exchange symmetry and the counterexample to Euclidean shape identification. The model predicts an acoustic response conditional on source and context. Extending the identifiable profile to more speakers, continuous articulation or overlapping sources requires its own observation model.

## Queued for the Lean chip (2026-11-23)

Status: **queued at the user's request on 2026-11-23** (asked "Queue the two leftover single slices (wavelet-speakers 04, harmonic-phase alignment) next?", the user answered "Yes, queue both"). The coordinating session derived each stated formula by hand before queuing; all of them hold.

| Claim | Check |
| --- | --- |
| Excess loss = A·E[(m_X − m_Z)²] + E[(g_V(Z) − μ_V − a_V·m_Z)²] | The cross term vanishes because E[m_X given Z, V] = m_Z, and V is independent of (S, X). |
| Decoded distance = √A·\|m_Z(z) − m_Z(z′)\| | Direct from the optimal heads μ_v + a_v·m_Z. |
| Match probability (1 + m_X·m_X′)/2 | E[S·S′ given X, X′] = m_X·m_X′ for independent draws. |
| Excess Brier risk (K² − L²)/4 ≤ η/(2A) | E[m_X·m_Z] = L gives the identity; K − L = E[(m_X − m_Z)²] ≤ η/A and K + L ≤ 2 give the bound. |
| Gap to the oracle ≤ A·ρⁿ | The gap is A·E[1 − m_X²], and 1 − m_X² weighted by the reference law is the harmonic mean of the two product laws, at most their geometric mean. Equality holds when each draw is either shared or revealing. |

**Order.** After anything already queued, and before the harmonic-phase slice. It stands on slices 1–3 of this family (the `Haar…` and `Profile…` modules) and on the predictive-information modules.

**Done.**
- Proved without `sorry`, with a witness for every statement and `#print axioms` for every closed result, or returned with a counterexample and the corrected form proved. Read each hypothesis set for satisfiability, and give witnesses where something is random.
- The follow-up corollary on listening time and the Euclidean-margin statement may be returned open with what they lack; the decomposition, the distance, the match bound and the two shape counterexamples are required.
- A report appended below this section: the module, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proof concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

**Working rules.**
- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit and report the warning count.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example A = 0, a code that keeps everything, or n = 0 draws).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.

## Report (Lean chip, 2026-11-23)

All five required items are proved without `sorry`: the decomposition, the distance, the match bound and the two shape counterexamples. Both optional items are also proved: the listening-time corollary and the Euclidean margin. No posing was false. The scope notes below list what is left open.

**Module.** `lean/Enthymemata/TimeFrequency/SpeakerGeometry.lean`, namespace `TimeFrequency.SpeakerGeometry`. It imports:
- `PredictiveActivityProjection`, for finite positive laws, conditional means and the projection identity;
- `HaarGeometry`, for harmonic blocks and `three_scale_identification`;
- Mathlib's Euclidean spaces.

The TimeFrequency barrel imports it.

**Checks.** All 37 results print `[propext, Classical.choice, Quot.sound]`. The TimeFrequency build has 0 warnings, and meta-CI marks the module `PROOF-CLOSED`.

### Changes from the posed form
- **Parametrization.** A `SourceModel` is the reference law, with every snippet of positive probability, plus the posterior mean `m_X`, with `E[m_X] = 0`. The joint law is `p(x)(1 + S·m_X(x))/2`. This covers every balanced finite joint law whose snippets have positive probability (`joint_source`, `joint_posterior`).
- **Response.** The response is an arbitrary finite conditional law whose mean is `μ_v + S a_v`. The response's spread is the same for every predictor (`noise`) and cancels in every excess.
- **Fitted heads.** The distance bound for fitted heads is stated in terms of their population excess risk. That is the quantity held-out responses estimate. It is not a finite-sample bound.
- **Listening corollary.** It is stated over all sequences of `n` draws, using the summand `2P₊ⁿP₋ⁿ/(P₊ⁿ + P₋ⁿ)`.
  - On a sequence of positive probability this summand equals `p(x)(1 − m_X²)` (`harm_eq`).
  - Off the support it vanishes, as the left side does.
  - When draws can reveal the source, a sequence holding revealing draws for both voices has probability zero. A `SourceModel` over `n` draws therefore lives on the support, and that restricted model is not built.
  - The gap identity `oracle_gap` holds for any `SourceModel`.
- **Learning consequence.** The finite recording budget is not attempted. As the brief says, it needs an encoder class and bounds on estimation and optimization error.

### Results
- **The decomposition.**
  - `risk_eq`: every full-snippet predictor `h` has risk equal to the noise plus `Σ_x p(x) Σ_v w_v [a_v²(1 − m_X²) + (μ_v + a_v m_X − h)²]`.
  - `bayes_optimal`, `bayes_risk`: the best full-snippet predictor is `μ_v + a_v m_X`, and its risk is the noise plus `A·E[1 − m_X²]`.
  - `code_excess`: for any heads on a frozen code, the excess is exactly `A·E[(m_X − m_Z)²] + E[(g_V(Z) − μ_V − a_V m_Z)²]`, where `m_Z = E[S | Z]` (`codePost`).
  - `code_optimal`: the best code-based predictor is `μ_v + a_v m_Z`.
  - `info_loss_le`: with `A > 0`, an excess of `η` gives `E[(m_X − m_Z)²] ≤ η/A`.
  - `zero_contrast_optimal`: with zero contrast in every context, the heads `μ_v` on any encoder, including a constant one, attain the Bayes risk.
- **Harmonic blocks.**
  - A snippet is a pitch (three or four) and a second-harmonic fraction `1/4`, `1/2` or `3/4`. `block` is the actual `Haar.signal` waveform, and `block_injective` shows that distinct snippets are distinct waveforms, read apart by the Haar measurement.
  - Each speaker draws its pitch uniformly. Source `+` then draws the high or shared level, and source `−` the low or shared level.
  - `harmonic_posteriors`: `m_X = −1, 0, 1`. The shared level is an ambiguous reference, strictly inside `(−1, 1)`.
  - Two contexts have contrasts `1/8` and `1/16`, so `A = 5/512` (`harmonic_contrast`). The response is the harmonic fraction `3/4` or `1/4` of a fresh block, with mean `1/2 + S a_v` (`harmonicResponse_linear`).
  - `harmonic_excess`: the pitch-only code has `m_Z = 0` and excess `A·E[m_X²] = 5/1024`. The level-only code keeps the source and has excess `0`.
  - `harmonic_zero_contrast`: with zero contrast, the constant encoder is optimal although the low and high blocks identify the source.
- **Geometry.**
  - `decoded_distance`, `code_distance`: the weighted RMS distance between optimal decoded profiles is `√A·|m_Z(z) − m_Z(z′)|`.
  - `profile_segment`, `profile_interior`: the profiles lie on the segment between the source profiles `μ ± a`. A definite code (`m = ±1`) sits at an end, and an uncertain code at an interior point.
  - `harmonic_distance`: the definite codes are `2√A` apart, and the shared level is the midpoint.
  - `fitted_distance_error`: over two independent draws, `E[(d̂ − d)²] ≤ 4·(excess risk of the fitted heads)`. Both endpoints are counted through a triangle inequality in the weighted Euclidean embedding `emb`.
- **Matches.**
  - `match_posterior`: two independent snippets match with probability `(1 + m_X m_X′)/2`.
  - `code_match_posterior`: two codes match with probability `(1 + m_Z m_Z′)/2`.
  - `brier_excess`: the code-based forecast's excess Brier risk is exactly `(K² − L²)/4`, with `K = E[m_X²]` and `L = E[m_Z²]`.
  - `brier_excess_le`: with `A > 0` this is at most `η/(2A)`.
  - `harmonic_match`: in the harmonic example (two pitches per speaker, two contexts) the pitch-only code has `K = 1/2` and `L = 0`. Its excess Brier risk is `1/16`, against the bound `1/4`.
  - This is a verification trial with its own prior on a match (one half under balanced independent sources). Same-source training pairs follow a different sampling law.
- **Label exchange.**
  - `SourceModel.flip` negates `m_X`, and `joint_flip` shows this exchanges the source labels.
  - `profile_exchange`, `contrast_exchange`: negating `a` and `m` leaves every decoded profile and `A` unchanged. So the identifiable profile is determined up to the exchange of labels.
- **Shape.**
  - `scale_counterexample`: scaling the encoder by `k ≠ 0` and the decoder slope by `1/k` leaves the risk at the Bayes value and the decoded distance at `2√A`, while the Euclidean distance between the definite codes is `2|k|`.
  - `nuisance_counterexample`: a code coordinate the decoder ignores separates the two same-source high blocks by `|N|`, at Bayes risk and zero decoded distance.
  - `euclidean_margin`: with `|g_v(z) − g_v(z′)| ≤ L|z − z′|` and uniform error `ε`, the codes satisfy `L·|f(x) − f(x′)| ≥ |a_v|·|m_X(x) − m_X(x′)| − 2ε`.
  - `pointwise_from_mean`: a mean excess `η` constrains a single snippet only to `p(x) w_v (g − h*)² ≤ η`. A rare snippet can stay ambiguous while the mean risk is small.
- **Listening.**
  - `oracle_gap`: the gap to the oracle told the speaker is `A·E[1 − m_X²]`.
  - `listening_bound`: with `n` conditionally independent draws, `E[1 − m_X²] ≤ ρⁿ`, where `ρ = Σ √(P₊P₋)`.
  - `listening_sharp`: equality holds when each draw is shared or revealing.
  - `listening_example`: one-draw laws on the three levels, where the shared level is shared and the others reveal, give exactly `2⁻ⁿ`. The gap is then `A·2⁻ⁿ`.
  - This counts independent segments. Milliseconds of continuous speech would need a temporal dependence model.
- **Trivial cases.**
  - `A = 0` is `zero_contrast_optimal`.
  - A code that keeps everything has `m_Z = m_X` (`codePost_of_factor`) and zero excess.
  - At `n = 0` the bound is `1 = ρ⁰`, with equality: without listening, `m_X = 0`.

### Methods

**Risk.**
- Given the source, snippet and context, `E[(T − c)²] = E[(T − θ)²] + (θ − c)²`, where `θ = μ_v + S a_v` is the response's conditional mean.
- Averaging over the source, given the snippet: `Σ_s p(s|x)(μ + s a − c)² = (μ + a m_X − c)² + a²(1 − m_X²)`, since `E[S | x] = m_X` and `S² = 1`.
- So every predictor's risk is the common noise plus `a²(1 − m_X²)` plus its squared distance from `μ_v + a_v m_X`.

**The code.**
- The conditional mean of `μ_v + a_v m_X` given `Z` is `μ_v + a_v m_Z`, by linearity of fiber averages.
- The projection identity splits `E[(μ + a m_X − g(Z))²]` into `a²E[(m_X − m_Z)²]` plus `E[(μ + a m_Z − g(Z))²]`. The cross term vanishes because `m_X − m_Z` has zero mean on every fiber.
- Weighting by `w_v` gives the factor `A`.

**Distances.**
- `√w_v`-weighted coordinates embed profiles isometrically into Euclidean space.
- For the fitted distance: `|d̂ − d| ≤ ‖ĝ(z) − h(z)‖ + ‖ĝ(z′) − h(z′)‖`, then `(u + u′)² ≤ 2u² + 2u′²`. Averaging over two independent draws gives four times `E‖ĝ(Z) − h(Z)‖²`, which is the second term of the decomposition.

**Brier.**
- The match indicator has conditional mean `π_X = (1 + m m′)/2`, so a forecast's Brier excess is `E[(π_X − π)²]`.
- For the code forecast, independence factorizes the double sums: `E[(m m′ − m_Z m_Z′)²]/4 = (K² − 2E[m_X m_Z]² + L²)/4`.
- `E[m_X m_Z] = L`, since `m_Z` is the projection of `m_X`.
- Then `K − L = E[(m_X − m_Z)²] ≤ η/A` and `K + L ≤ 2` give the bound.

**Listening.**
- For laws `P, Q`, `p(1 − m²) = 2PQ/(P + Q) ≤ √(PQ)` by the inequality of arithmetic and geometric means.
- `Σ_{xⁿ} ∏ √(P(xᵢ)Q(xᵢ)) = ρⁿ`, since a sum of products over sequences is the power of the one-draw sum.
- Equality holds on each sequence exactly when either the two products agree or one of them vanishes. A draw that is shared or revealing makes every sequence one of these.

## Report: the listening bound on the model (Lean chip, 2026-11-24)

This join was returned in the review of ae972bf1 and 20fe0ed8: `listening_bound` was an inequality on a bare sum over sequences, and nothing tied it to a `SourceModel`. The join is now proved without `sorry`, and every posed statement holds as posed. The sharp example is also stated on a model, on the support of its one-draw laws.

**Module.** `lean/Enthymemata/TimeFrequency/SpeakerGeometry.lean`, new section "The `n`-draw two-source model". It adds no imports.

**Checks.** The module has 50 results, all printing `[propext, Classical.choice, Quot.sound]`. The 13 new ones are:
- `drawModel_joint_true`, `drawModel_joint_false`, `drawModel_evidence`, `drawModel_listening`;
- `coin_overlap`, `coin_listening`, `revealResponse_linear`, `coin_listening_witness`;
- `supportModel_joint_true`, `supportModel_joint_false`, `supportModel_evidence`, `levelModel_gap`, `levelModel_witness`.

The TimeFrequency build has 0 warnings, and meta-CI marks the module `PROOF-CLOSED`.

### Changes from the posed form
- The posed statements are unchanged. `drawModel P Q n : SourceModel (Fin n → Y)` takes `ref(ys) = (∏P + ∏Q)/2` and `post(ys) = (∏P − ∏Q)/(∏P + ∏Q)`.
- `listening_example` is left as it is, because its one-draw laws have zero masses and so are not `Law`s.
- The sharp example also gets a model, which is new. `supportModel` builds the `n`-draw model on `Support P Q n`, the subtype of sequences with positive probability. It takes nonnegative one-draw laws that sum to one. `levelModel` is this construction on the three-level laws.

### Results
- **The model.**
  - `drawModel`: the reference mass is positive and totals `(1 + 1)/2 = 1`, the posterior lies in `[−1, 1]`, and `E[post] = Σ(Pⁿ − Qⁿ)/2 = 0`.
  - `drawModel_joint_true`, `drawModel_joint_false`: `joint (drawModel P Q n) true ys = ∏ᵢ P(yᵢ)/2` and `joint … false ys = ∏ᵢ Q(yᵢ)/2`. The object is therefore the balanced source followed by `n` i.i.d. draws from that source's one-draw law.
  - `drawModel_evidence`: `E_ref[1 − post²] = Σ_ys harm(∏P, ∏Q)`, the sum that `listening_bound` bounds.
- **The bound.**
  - `drawModel_listening`: for every linear response `R` on `Fin n → Y`, `risk(bayes) − oracleRisk ≤ A·(Σ_y √(P(y)Q(y)))ⁿ`.
  - `coin_overlap`, `coin_listening`: take `Y = Bool`, `P = (9/10, 1/10)` and `Q = (1/10, 9/10)`. Then `ρ = 2√(9/100) = 3/5`, so the gap is at most `A·(3/5)ⁿ`.
  - `revealResponse_linear`, `coin_listening_witness`: the response that reports the source (`T = S`, so `μ = 0` and `a = 1`), in one context (`A = 1`), has gap at most `(3/5)ⁿ`. So the hypothesis set is satisfiable with strictly positive laws.
- **The support model.**
  - `supportModel_joint_true`, `supportModel_joint_false`, `supportModel_evidence` give the same three identities on `Support P Q n`.
  - The evidence over the support equals the full sum over sequences, since `harm` vanishes off the support.
  - `levelModel_gap`: on the three-level laws of `listening_example` (the shared level is shared, the outer levels reveal), every linear response has gap exactly `A·2⁻ⁿ`.
  - `levelModel_witness`: the response that reports the source gives exactly `2⁻ⁿ`.
- **Sharpness with positive laws.**
  - With strictly positive one-draw laws, no draw can reveal. So `listening_sharp`'s condition (every value shared or revealing) forces `P = Q`, where `ρ = 1` and the bound is the trivial `A`.
  - Equality at a rate below one therefore needs zero masses, which is why the sharp case sits on the support model.
  - It is not proved that the bound is strict for positive `P ≠ Q`.
- **Trivial cases.**
  - At `n = 0` the one empty sequence has `ref = 1` and `post = 0`. The gap is `A = A·ρ⁰`.
  - At `P = Q`, `post ≡ 0` and `ρ = Σ P = 1`, so the gap and the bound are both `A`.

### Methods

**Sequence masses.** `Σ_ys ∏ᵢ P(yᵢ) = (Σ_y P(y))ⁿ = 1`, by expanding the power over `piFinset`. This gives the mixture's total and `E[post] = (1 − 1)/2`.

**Mixture algebra.** Take `p, q ≥ 0` with `p + q > 0`.
- `(p + q)/2 · (1 ± (p − q)/(p + q))/2` equals `p/2` or `q/2`, which are the joint masses.
- `|p − q| ≤ p + q` puts the posterior in `[−1, 1]`.
- `(p + q)/2 · (1 − ((p − q)/(p + q))²) = 2pq/(p + q)`, the harmonic summand.

**The bound on the model.**
- `oracle_gap` writes the gap as `A·E[1 − m²]`.
- The evidence identity turns this into `A·Σ harm`.
- `listening_bound`, multiplied by `A ≥ 0`, finishes it.

**The support.**
- A sum over the subtype equals the sum over the corresponding filter of `univ` (`Finset.sum_subtype`).
- The filter can be dropped when the summand vanishes off it (`sum_filter_of_ne`).
- Each summand used here vanishes when `p + q = 0`: the mixture mass, `(p − q)/2` and `harm`. This is because nonnegative `p, q` with `p + q = 0` are both zero.

### Addendum: the matching lower bound (Lean chip, 2026-11-24)

The coordinator's addition to this join is proved as posed, without `sorry`. The module now has 56 results, all printing `[propext, Classical.choice, Quot.sound]`. The six new ones are `listening_lower`, `drawModel_listening_two_sided`, `coin_sum_one`, `coin_sum_two`, `coin_gap_one` and `coin_gap_two`, supported by the helpers `harm_nonneg` and `harm_mul_mean`. The TimeFrequency build has 0 warnings, and meta-CI marks the module `PROOF-CLOSED`.

**Results.**
- `listening_lower`: take `P, Q` nonnegative on a finite `Y`, each summing to one, and any `n`. Then `ρ²ⁿ ≤ Σ_ys harm(∏P, ∏Q)`.
- `drawModel_listening_two_sided`: for every linear response on `drawModel P Q n`, `A·ρ²ⁿ ≤ risk(bayes) − oracleRisk ≤ A·ρⁿ`.
- **The coin, one draw.**
  - `coin_sum_one`: the listening sum is `9/25`.
  - `coin_gap_one`: the gap is exactly `A·(3/5)² = A·9/25`, so the lower bound is attained. The upper bound gives `A·3/5`.
- **The coin, two draws.**
  - `coin_sum_two`: the listening sum is `9/41`, the four sequences giving `81/4100` (twice) and `9/100` (twice).
  - `coin_gap_two`: the gap is `A·9/41`, and `81/625 < 9/41 < 9/25`. When `A > 0`, neither bound is attained.
- **Equality in the lower bound.**
  - The characterisation (equality exactly when `pq/(p + q)²` is constant on the sequences of positive mass) is not formalized. The two instance values were enough for this join.
  - At sequence level the condition fails for the coin with `n = 2`: `HH` gives `81/6724` and `HT` gives `1/4`. This is consistent with the strict inequality proved there. With one draw the ratio is `9/100` on both outcomes, and equality holds.
- **Trivial cases.**
  - At `n = 0` both bounds equal `A`, the gap.
  - At `P = Q`, `ρ = 1` and the listening sum is `Σ_ys ∏P = 1`, so both bounds are attained.

**Methods.**
- `√(pq)` factors as `√(harm(p, q))·√((p + q)/2)`, because `harm(p, q)·(p + q)/2 = pq`. This holds also at `p = q = 0`, where both sides vanish.
- Cauchy–Schwarz over sequences, in the form `(Σ r)² ≤ (Σ f)(Σ g)` when `r² ≤ fg` with `f, g ≥ 0`, gives `(Σ_ys √(∏P ∏Q))² ≤ (Σ harm)·Σ(∏P + ∏Q)/2`.
- The second factor is `(1 + 1)/2 = 1`.
- The first sum is `ρⁿ`, because the square root of a product over draws is the product of the per-draw square roots, and a sum of products over sequences is the `n`-th power of the one-draw sum.
- On the model, `oracle_gap` and `drawModel_evidence` turn the gap into `A·Σ harm`. The lower bound, multiplied by `A ≥ 0`, gives the left side, and `drawModel_listening` the right.
- The coin sums run over `Fin 1 → Bool ≃ Bool` (`Equiv.funUnique`) and `Fin 2 → Bool ≃ Bool × Bool` (`piFinTwoEquiv`), and are then evaluated.
