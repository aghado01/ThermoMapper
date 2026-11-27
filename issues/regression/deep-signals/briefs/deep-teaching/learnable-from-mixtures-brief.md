# Learnable from mixtures: a bound for the talker law, slowness as a second window, and the cost of a token error

Posed 2026-11-26 at the user's request (asked "Pose the four candidates as a brief?", the user answered "Yes, pose it"). Queued for the Lean chip on 2026-11-27 at the user's request (asked "Queue the learnable-from-mixtures brief for the Lean chip?", the user answered "Yes, queue it").

**Question.** [The law of one source from the law of a sum of two](source-law-from-mixture-law-brief.md) and [where a source is alone](single-talk-and-non-overlap-brief.md) say when a mixture's law fixes the talker's law. [Projections and lifts](projections-and-lifts-brief.md) says when two covariances unmix two talkers on two microphones. Three things stand between those results and training on mixtures only. How closely must a model's mixture law match the observed one for its talker law to be close? Where does the second covariance come from when the powers do not change between windows? And what does a wrong token cost when the model works on codec tokens? The decision each bears on: whether matching the law of rendered mixtures to the law of recorded ones is a sound way to train a single-talker model, and with what margin; whether one stereo window is enough to unmix; whether a token predictor should be scored by a cost that knows the codebook's geometry.

**Answers posed for proof.**

- Stability. Let the mixture law be c_w(p) = Σ_k w_k·p^k, with w_k the weight of the cells where k talkers are active. Then ‖c_w(p) − c_w(q)‖₁ ≥ (w₁ − Σ_{k≥2} k·w_k)·‖p − q‖₁. So when single talk outweighs the overlaps, each counted with its number of talkers, a talker law whose mixture law is within δ of the observed one is within δ over that margin of the truth. For two talkers the margin λ − 2μ cannot be improved, and at 2μ = λ the law is still unique but no such bound holds.
- Slowness. A linear filter applied to both channels of one window gives the second covariance. The ratio of filtered power to power of any output is the mean of the two sources' ratios, weighted by their powers in that output. So the output with the smallest ratio is one source alone.
- Token cost. For a codebook of centroids, the distortion caused by confusing tokens is the quantization distortion plus a transport cost on the codebook between the intended and the emitted tokens. Cross-entropy does not see that cost.

**Source.** Part 1's statements are the coordinating session's, worked by hand. Their frame is Bora, Price and Dimakis, *AmbientGAN: generative models from lossy measurements* (ICLR 2018), read in the bibliotecha copy: Lemma 5.1 there says that when the map from the law of an object to the law of its measurement is one to one, the true law is the only optimum of law matching, and Theorem 5.4 adds a sample bound for one measurement. Two errata recorded for that paper bear on what is ported. The proof of Theorem 5.4 requires the generated measurement law to equal the empirical one, which need not be attainable, and it bounds the norm of an inverse by the reciprocal of the smallest eigenvalue of a matrix that is not normal. Part 1 ports the corrected form: approximate matching, and a bound that uses no spectrum. Part 2 starts from Huang, Zhao, Liu, Luo, Zou and Tian, *Nonlinear dimensionality reduction using a temporal coherence principle* (Information Sciences, 2011), whose first algorithm minimizes the objective of slow feature analysis by a generalized eigenproblem between the covariance of differences and the covariance. Its equation (1) is read in the corrected form, the mean of the squared difference, and its (15) as AW = BWΛ. The reading for separation is the coordinating session's. As recalled and not consulted, it is the case of Parra and Sajda (JMLR 4, 2003) in which the second matrix comes from the sources' spectra, and of the AMUSE and SOBI methods. Part 3 is Lemma 1 of Zeger and Gersho, *Pseudo-Gray coding* (IEEE Trans. Communications 38, 1990), which they credit to Totty and Clark and to Messerschmitt, read in the bibliotecha copy. Their channel adds noise to the index independently of the source, and an erratum notes that this is not every memoryless channel; part 3 states the lemma for any confusion that depends on the sample only through the intended index. The transport reading is the coordinating session's.

**Conventions.** ℝ[G], `IsLaw`, `mass` and `pt` are those of [MixtureLawRoots.lean](../../../../../lean/Enthymemata/TimeFrequency/MixtureLawRoots.lean); `compound` and `law2` those of [CompoundMixtureLaws.lean](../../../../../lean/Enthymemata/TimeFrequency/CompoundMixtureLaws.lean); `A`, `ip`, `Cov`, `D` and `mixCov` those of [TwoChannelCovariances.lean](../../../../../lean/Enthymemata/TimeFrequency/TwoChannelCovariances.lean); `shift` that of `SharedKernelViews`.

- For f in ℝ[G], ‖f‖₁ = Σ_g |f(g)| and ‖f‖_∞ = max_g |f(g)|.
- For weights w₀, …, w_m ≥ 0, c_w(f) = Σ_{k=0}^{m} w_k·f^k, with powers in ℝ[G] and f⁰ = `pt 0`. The weight w₀ is that of silence. The *margin* is κ(w) = w₁ − Σ_{k=2}^{m} k·w_k. With w = (0, λ, μ), c_w is `compound λ μ` and the margin is λ − 2μ.
- In part 2 a window is a finite index type, and for the statements about lags it is ZMod n. Channels are x_k = a₁(k)·s₁ + a₂(k)·s₂, and a linear map T on windows is applied to each channel. For s ≠ 0, ρ_T(s) = Σ|T s|²/Σ|s|². The *output* of w in ℂ² is y(i) = ⟨w, x(i)⟩ = Σ_k conj w(k)·x_k(i). A *filter* is a finite sum T = Σ_j c_j·`shift j`. Sources are *orthogonal at every lag* when Σ_i s₁(i + j)·conj s₂(i) = 0 for every j in ZMod n.
- In part 3, S is a finite set of samples with weights π_s ≥ 0 that sum to 1, X_s is a point of a real inner product space E, C : S → I assigns each sample an index in a finite set I, and y_i in E is the codevector of i. The law of intended indexes is p_i = Σ_{C(s)=i} π_s. The *centroid condition* is Σ_{C(s)=i} π_s·(X_s − y_i) = 0 for every i. A *confusion* is T : I → I → ℝ with T ≥ 0 and Σ_j T(i, j) = 1 for every i; T(i, j) is the probability that j is emitted when i was intended.

1. **Stability of the talker law.** G is a commutative group, as in the modules above.
   - ‖f·g‖₁ ≤ ‖f‖₁·‖g‖₁ for f, g in ℝ[G], and ‖p‖₁ = 1 for a law p.
   - If ‖f‖₁ ≤ 1 and ‖g‖₁ ≤ 1, then ‖f^k − g^k‖₁ ≤ k·‖f − g‖₁ for every k, by f^{k+1} − g^{k+1} = f·(f^k − g^k) + (f − g)·g^k.
   - The bound: for weights w ≥ 0 and f, g with ‖f‖₁ ≤ 1 and ‖g‖₁ ≤ 1, κ(w)·‖f − g‖₁ ≤ ‖c_w(f) − c_w(g)‖₁. For two talkers and laws p, q: (λ − 2μ)·‖p − q‖₁ ≤ ‖`compound λ μ p` − `compound λ μ q`‖₁ for λ, μ ≥ 0.
   - Exact matching: if κ(w) > 0, ‖f‖₁ ≤ 1, ‖g‖₁ ≤ 1 and c_w(f) = c_w(g), then f = g. So a law p is the only law with its mixture law, and the only element of norm at most 1 with it. This covers any number of talkers at once. The case 2μ = λ stays with `CompoundMixtureLaws`.
   - Approximate matching: if κ(w) > 0, r is any element of ℝ[G], p and q are laws, ‖c_w(q) − r‖₁ ≤ δ₁ and ‖c_w(p) − r‖₁ ≤ δ₂, then ‖p − q‖₁ ≤ (δ₁ + δ₂)/κ(w). Here r stands for an observed mixture law and q for a model's talker law.
   - Noise that mostly leaves a sample alone: for θ = (1 − ε)·`pt 0` + ε·ν with ν a law and 0 ≤ ε ≤ 1, ‖θ·f‖₁ ≥ (1 − 2ε)·‖f‖₁ for every f. So (1 − 2ε)·κ(w)·‖p − q‖₁ ≤ ‖θ·c_w(p) − θ·c_w(q)‖₁ for laws p, q. (Corrected 2026-11-27: as posed this is false when κ(w) < 0 and ε > 1/2. It holds for ε ≤ 1/2 or κ(w) ≥ 0, and the report proves both that and a counterexample. The error was the coordinating session's, and no gate covered this sentence.)
   - The noise constant is attained: on ZMod 2, with θ = `law2 (1 − ε)` and f of mass 0, ‖θ·f‖₁ = |1 − 2ε|·‖f‖₁. At ε = 1/2 the noise removes every difference. This is the binary symmetric channel of part 3's source on one bit.
   - ZMod 2 exactly: for real x, y, λ, μ, ‖`compound λ μ (law2 x)` − `compound λ μ (law2 y)`‖₁ = 2·|x − y|·|λ + 2μ·(x + y − 1)|, and ‖`law2 x` − `law2 y`‖₁ = 2·|x − y|.
     - The margin is the best constant: for 0 ≤ 2μ ≤ λ, μ > 0 and every K > λ − 2μ, there are laws p ≠ q on ZMod 2 with ‖`compound λ μ p` − `compound λ μ q`‖₁ < K·‖p − q‖₁. Take x = 0 and y small.
     - At the threshold no constant works: for 2μ = λ and 0 ≤ η ≤ 1, the two compound laws of `law2 0` and `law2 η` are at distance 4μ·η², which is μ times the squared distance of the two laws. And for all laws p, q on ZMod 2 at 2μ = λ, ‖`compound λ μ p` − `compound λ μ q`‖₁ ≥ μ·‖p − q‖₁².
     - Beyond it: for 2μ > λ ≥ 0, `law2 0` and `law2 ((2μ − λ)/(2μ))` are different laws with the same compound law.
   - Attempt: the bound in the sup norm, κ(w)·‖p − q‖_∞ ≤ ‖c_w(p) − c_w(q)‖_∞ for laws p, q. It rests on ‖p·f‖_∞ ≤ ‖f‖_∞ for a law p, which uses subtraction in G.
   - Attempt, last in order: measures. For probability measures μ, ν on E as in `MixtureLawMeasures`, let dist(μ, ν) be the supremum of |∫f dμ − ∫f dν| over measurable f with |f| ≤ 1, and the same for finite measures of equal mass. Then for weights l, m ≥ 0, (l − 2m)·dist(μ, ν) ≤ dist(l•μ + m•(μ ∗ μ), l•ν + m•(ν ∗ ν)). For a test function f, ∫f d(μ ∗ μ) − ∫f d(ν ∗ ν) is ∫F d(μ − ν) + ∫F′ d(μ − ν) with F(x) = ∫f(x + y) dμ(y) and F′(y) = ∫f(x + y) dν(x), both bounded by 1.
2. **One window, two statistics.** I and J are finite index types and T is a ℂ-linear map from functions on I to functions on J.
   - T x_k = a₁(k)·T s₁ + a₂(k)·T s₂. So if Σ (T s₁)·conj (T s₂) = 0, then `Cov` of the filtered channels is P₁ᵀ·A(a₁) + P₂ᵀ·A(a₂) with P_kᵀ = Σ|T s_k|².
   - Extraction from one window. Let s₁, s₂ ≠ 0 be orthogonal over the window with T s₁ and T s₂ orthogonal too, let D(a₁, a₂) ≠ 0, and write C for the covariance of the channels, C′ for that of the filtered channels and ρ_k = ρ_T(s_k).
     - If ⟨a₂, w⟩ = 0 then C′·w = ρ₁·C·w, and the same with the indices exchanged.
     - If ρ₁ ≠ ρ₂, w ≠ 0 and C′·w = λ·C·w, then λ = ρ₁ and ⟨a₂, w⟩ = 0, or λ = ρ₂ and ⟨a₁, w⟩ = 0.
     - The trace of C⁻¹·C′ is ρ₁ + ρ₂ and its determinant is ρ₁·ρ₂.
   - The output's ratio is a weighted mean. Under the same hypotheses, for w in ℂ² put u_k = P_k·|⟨a_k, w⟩|². Then Σ|y|² = u₁ + u₂ and Σ|T y|² = ρ₁·u₁ + ρ₂·u₂. So for y ≠ 0, ρ_T(y) = (ρ₁·u₁ + ρ₂·u₂)/(u₁ + u₂).
   - The slowest output is one source: if also ρ₁ < ρ₂, then ρ_T(y) ≥ ρ₁ for every output y ≠ 0, with equality exactly when ⟨a₂, w⟩ = 0, and then y = ⟨w, a₁⟩·s₁. Likewise ρ_T(y) ≤ ρ₂ with equality exactly when ⟨a₁, w⟩ = 0.
   - Filters keep orthogonality: on ZMod n, if s₁, s₂ are orthogonal at every lag and T is a filter, then T s₁ and T s₂ are orthogonal at every lag. So both orthogonality hypotheses of the extraction hold for every filter at once.
   - Slowness proper: for T = `shift 1` − 1 on ZMod n and s ≠ 0, 0 ≤ ρ_T(s) ≤ 4, and ρ_T(s) = 0 exactly when s is constant.
   - Attempt: M microphones. For an invertible M×M mixing B with columns b_k and sources s_k that are pairwise orthogonal with pairwise orthogonal T s_k, the covariance of the M channels is `mixCov B P` and that of the filtered channels is `mixCov B Pᵀ`. So by `mixCov_eigen`, C′·w = ρ_k·C·w whenever ⟨b_j, w⟩ = 0 for every j ≠ k.
3. **The cost of a token error.**
   - The split: under the centroid condition, for every confusion T, Σ_s π_s·Σ_j T(C(s), j)·‖X_s − y_j‖² = Σ_s π_s·‖X_s − y_{C(s)}‖² + Σ_i Σ_j p_i·T(i, j)·‖y_i − y_j‖².
   - The second term is a transport cost: γ(i, j) = p_i·T(i, j) is nonnegative, Σ_j γ(i, j) = p_i, and Σ_i γ(i, j) is the law of emitted indexes. So γ couples the intended and the emitted laws, and the excess distortion is its cost at ground cost ‖y_i − y_j‖².
   - A floor: Σ_i Σ_j γ(i, j)·‖y_i − y_j‖² ≥ ‖Σ_i p_i·y_i − Σ_j (Σ_i γ(i, j))·y_j‖². A predictor that moves the mean codevector pays at least the squared move. The excess is 0 exactly when y_i = y_j whenever γ(i, j) > 0.
   - The centroid condition is needed. In E = ℝ take two samples 0 and 2 of weight 1/2, each its own cell, and the confusion that always swaps the two indexes. With y = (0, 2) both sides are 4. With y = (1, 2) the left side is 5/2 and the right side is 3/2.
   - Cross-entropy does not see the cost: there are a codebook, a law p and two confusions T, T′ with T(i, i) = T′(i, i) for every i whose excess distortions differ. Take codevectors 0, 1, 10 on the line, all weight on the first index, and half the mass moved to the second index or to the third: the excess is 1/2 or 50.

**Checked before posing.** Gates, sizes and tolerances were fixed before the first run, with seed 20261204. All seven gates passed on the first run.

| Gate | Claim | Size |
| --- | --- | --- |
| G1 | Part 1, first two bullets, on ZMod n for n from 2 to 12 and on the symmetric group S₃ | 2,000 draws on each |
| G2 | Part 1, the bound for 2 to 5 talkers, for laws and for signed elements of norm at most 1 | 4,000 draws with laws, 2,126 of them with a positive margin; 2,000 signed. Smallest gap between the ratio and the margin: 7e-5 |
| G3 | Part 1, the ZMod 2 identity and the twin beyond the threshold | 2,000 identities, 500 twins, worst error 1e-15 |
| G4 | Part 1, the noise bound on ZMod n and S₃, and equality on ZMod 2 | 4,000 draws, 500 equalities |
| G5 | Part 1, first attempt: the bound in the sup norm on ZMod n and S₃ | 4,000 draws |
| G6 | Part 2: the filtered covariance, the eigenvalues of C⁻¹·C′, each eigenvector orthogonal to the other source, and the weighted mean, for sources with disjoint spectra on windows of 8 to 32 samples and random filters of 2 to 5 taps | 1,000 draws, worst error 2e-13 |
| G7 | Part 3: the split and the marginals of the coupling for random centroid codebooks; control with the codevectors moved off the centroids | 1,000 draws; the split fails in all 1,000 controls |

Limits of the check. G1, G2, G4 and G5 ran on a group that is not commutative as well. The arguments of part 1 use neither commutativity nor, for the ℓ¹ norm, subtraction in G, but the statements are posed for commutative groups, where the existing definitions live. The lower bound at the threshold on ZMod 2 follows from the identity of G3 and was not gated by itself. The measure attempt was not gated. In G6 the sources have disjoint discrete Fourier supports, which is one way to be orthogonal at every lag; the bullet that filters keep orthogonality was checked only through that case. Part 2's bounds on slowness proper, its M-microphone attempt, and part 3's floor and cross-entropy instance were worked by hand and not gated. Nothing was estimated from data.

**Where Mathlib stands**, as found in the repository's copy on 2026-11-26: `Finset.abs_sum_le_sum_abs`; `ConvexOn.map_sum_le` for the floor of part 3; `norm_sub_sq_real`; `MeasureTheory.Measure.conv`, already used in `MixtureLawMeasures`. Not found: a norm on `AddMonoidAlgebra`, so ‖·‖₁ is a definition of the module; an integral formula for the convolution of two measures under that name (`integral_convolution` is for functions). (The search missed it: the report uses `integral_conv`.)

**Acceptance.** Part 1 apart from its two attempts. Part 2 apart from its attempt. Part 3. Attempt and report, in this order: the sup norm; M microphones; measures. Read each hypothesis set for satisfiability and give an instance:

- Part 1, the bound: G = ZMod 2, λ = 1, μ = 1/4, p = `law2 0`, q = `law2 (1/2)`. The margin is 1/2, ‖p − q‖₁ = 1 and the two compound laws are at distance 3/4.
- Part 1, noise: θ = `law2 (3/4)`, with constant 1/2.
- Part 2: the window ZMod 4, s₁ = (1, 1, 1, 1), s₂ = (1, −1, 1, −1), a₁ = (1, 0), a₂ = (1, 1) and T = `shift 1` − 1. The sources are orthogonal at every lag, ρ₁ = 0 and ρ₂ = 4, and w = (1, −1) has ⟨a₂, w⟩ = 0 and output s₁.
- Part 3: the two-sample example of its fourth bullet with y = (0, 2).

**For the report.** Say plainly what this settles and what it leaves.

- It settles: when single talk outweighs the overlaps counted with their number of talkers, a talker law whose mixture law is within δ of the observed one, in ℓ¹, is within δ/κ(w) of the true one. This holds for any number of simultaneous talkers and with noise that leaves a sample alone more than half the time.
- It settles the edge: for two talkers the margin cannot be improved; at 2μ = λ the talker law is unique with no linear bound; beyond it two laws share a mixture law.
- It settles: one window on two microphones and any linear filter give the second covariance, and the output with the smallest ratio of filtered power to power is a single source, when the sources and their filtered copies are orthogonal over the window and their ratios differ.
- It settles: for a codebook of centroids the cost of confusing tokens is a transport cost between the intended and the emitted tokens, which cross-entropy does not see.
- It leaves: how fast an empirical mixture law approaches the mixture law, which with part 1 would give a sample size. An unknown turn-taking law w together with an unknown filter on the channel. Talkers with different laws on one mixed channel. Sources that are only nearly orthogonal over a finite window, as speech is. A mixing that varies with frequency, where within one band the filter acts across frames and the ratio is a modulation rate. Codebooks that are not centroids, such as residual stages and learned decoders. A model whose confusion depends on context and not only on the intended token.

**Suggested modules.** `Enthymemata/TimeFrequency/MixtureLawStability.lean` for part 1, importing `CompoundMixtureLaws`, and `MixtureLawMeasures` if the measure attempt is made; `Enthymemata/TimeFrequency/SlownessExtraction.lean` for part 2, importing `TwoChannelCovariances`; `Enthymemata/TimeFrequency/TokenConfusionCost.lean` for part 3.

**Working rules.** Those of the [speech and hearing sequence](../speech-hearing/README.md): the report is appended to this brief, lists each change from the posed form, gives each result's axiom set as printed, and ends in a **Methods** section; each module ends with a `#print axioms` line for every theorem and instance; no file under `docs/` is touched; each step ends with a fresh-eyes review; a result whose hypotheses cannot hold is reported as such, not as proved.

**For a later brief.** None of these is worked. The rate E‖ĉ − c‖₁ ≤ √((n − 1)/s) for the empirical law of s samples from a law on n points, and the sample size it gives with part 1, set against Theorem 5.4 of the AmbientGAN paper. Zeger and Gersho's result that with single bit errors the best assignment of binary indexes does not depend on the error rate, as a statement about token heads that predict bits. Several filters at once, as a joint diagonalization. The auditory-streaming sense of temporal coherence, after its papers are read. Row-sparse regression on an embedding (Hou, Nie, Yi and Wu, IJCAI 2011) as a way to choose the feature axes that part 3 of the projections-and-lifts brief counts.

## Report (Lean chip, 2026-11-27)

**Status: proved, with one posed statement corrected and all three attempts included.** Everything the Acceptance paragraph asks for is proved without `sorry`: part 1 apart from its attempts, part 2 apart from its attempt, and part 3. The three attempts are also proved: the sup norm, M microphones, and measures.

One posed statement is false as written. Part 1's noise bullet, (1 − 2ε)·κ(w)·‖p − q‖₁ ≤ ‖θ·c_w(p) − θ·c_w(q)‖₁ for 0 ≤ ε ≤ 1, fails when κ(w) < 0 and ε > 1/2: both factors on the left are then negative and the left side is positive. `noise_bound_needs_sign` is a counterexample with λ = 0, μ = 1 (κ = −2), ε = 1, ν = δ₀, p = `law2 0` and q = `law2 (1/2)`, where the left side is 2 and the right side is 1. `noise_bound` proves the bound under ε ≤ 1/2 or κ(w) ≥ 0, which is every case where it holds and includes the case κ(w) > 0 that the bullet is for. The factor bound ‖θ·f‖₁ ≥ (1 − 2ε)·‖f‖₁ holds as posed.

**Modules.** Each is in the TimeFrequency barrel after FeatureLifts and ends with a `#print axioms` line for every theorem and instance.
- `Enthymemata/TimeFrequency/MixtureLawStability.lean`, part 1 and its two attempts, 776 lines. It imports CompoundMixtureLaws, which brings MixtureLawMeasures.
- `Enthymemata/TimeFrequency/SlownessExtraction.lean`, part 2 and its attempt, 533 lines. It imports TwoChannelCovariances, which brings `shift` through SourcesAlone and SharedKernelViews.
- `Enthymemata/TimeFrequency/TokenConfusionCost.lean`, part 3, 309 lines. It imports only Mathlib's inner product spaces and `Real.log`.

**Checks.**
- `lake build Enthymemata.TimeFrequency` succeeds (3824 jobs) with 0 warnings, the lake-only linters included.
- Meta-CI passes and marks all three modules `PROOF-CLOSED`.

**Axioms, as printed.** All 108 theorems were printed with `#print axioms`. None uses `sorryAx` or any axiom outside the standard three, and all 108 print `[propext, Classical.choice, Quot.sound]`:
- MixtureLawStability: `l1_def`, `l1_eq_sum_of_subset`, `l1_eq_sum`, `l1_nonneg`, `l1_zero`, `l1_add_le`, `l1_neg`, `l1_sub_comm`, `l1_le_add_add`, `l1_smul`, `l1_single`, `l1_one`, `l1_sum_le`, `l1_mul_le`, `l1_of_isLaw`, `eq_zero_of_l1_eq_zero`, `l1_pow_le`, `l1_pow_sub_pow_le`, `sum_range_split`, `mixLaw_sub`, `margin_bound`, `mixLaw_twoTalk`, `margin_twoTalk`, `compound_bound`, `eq_of_mixLaw_eq`, `eq_of_mixLaw_eq_isLaw`, `approx_matching`, `l1_noise_mul_ge`, `noise_bound`, `law2_eq_noise`, `eq_law2`, `l1_law2_mul`, `law2_half_mul`, `l1_law2_sub`, `l1_compound_law2_sub`, `margin_sharp`, `threshold_pair`, `threshold_lower`, `beyond_twin`, `noise_bound_needs_sign`, `bound_instance`, `noise_instance`, `bddAbove_abs_coeff`, `abs_le_linf`, `linf_le`, `linf_nonneg`, `linf_zero`, `linf_add_le`, `linf_neg`, `linf_le_add_add`, `linf_smul`, `linf_sum_le`, `linf_mul_le`, `linf_pow_sub_pow_le`, `margin_bound_linf`, `abs_integral_le`, `integrable_of_abs_le`, `bddAbove_testDist`, `le_testDist`, `testDist_le`, `testDist_nonneg`, `conv_self_le`, `compound_measure_bound` (63).
- SlownessExtraction: `power_nonneg`, `power_pos`, `channels_eq`, `filter_channels`, `cov_channels`, `cov_filter`, `extract_filtered`, `extract_filtered_two`, `eigen_filtered`, `trace_det_filtered`, `output_channels`, `filter_output`, `power_comb`, `norm_ip_swap`, `output_powers`, `output_ratio`, `slowest_output`, `fastest_output`, `filter_apply`, `filter_orth`, `filter_orth_both`, `diff_apply`, `diff_eq_filter`, `ratio_diff_le`, `ratio_diff_eq_zero_iff`, `src₂_succ`, `sum_zmod4`, `sum_src₂`, `power_src₂`, `slowness_instance`, `filter_mixChannels`, `covM_mix`, `many_extract` (33).
- TokenConfusionCost: `sum_by_cell`, `sum_intended`, `distortion_split`, `coupling_marginals`, `emitted_intended`, `norm_sq_wsum_le`, `excess_floor`, `transportCost_eq_zero_iff`, `isConfusion_swapT`, `split_instance`, `centroid_needed`, `crossEntropy_blind` (12).

**Instances for the hypothesis sets.**
- **Part 1, the bound.** `bound_instance` takes G = ZMod 2, λ = 1, μ = 1/4, p = `law2 0` and q = `law2 (1/2)`. Both are laws, the margin is 1/2, ‖p − q‖₁ = 1, the compound laws are at distance 3/4, and the bound 1/2 ≤ 3/4 holds.
- **Part 1, noise.** `noise_instance` shows that `law2 (3/4)` = (1 − 1/4)·δ₀ + (1/4)·δ₁, with δ₁ a law and ε = 1/4 in [0, 1/2]. So `noise_bound` applies with constant 1 − 2ε = 1/2.
- **Part 2.** `slowness_instance` takes the window ZMod 4, s₁ = (1, 1, 1, 1), s₂ = (1, −1, 1, −1), a₁ = (1, 0), a₂ = (1, 1) and T = `shift 1` − 1. It checks:
  - the sources are nonzero and orthogonal at every lag;
  - T s₁ and T s₂ are orthogonal, through `diff_eq_filter` and `filter_orth_both`;
  - ρ₁ = 0 and ρ₂ = 4;
  - D(a₁, a₂) ≠ 0;
  - w = (1, −1) has ⟨a₂, w⟩ = 0 and its output is s₁.
- **Part 3.** `split_instance` takes two samples 0 and 2 of weight 1/2, each its own cell, with y = (0, 2) and the swap. The centroid condition holds, the swap is a confusion, and both sides of the split are 4.
- **Cross-entropy.** `crossEntropy_blind` is itself an instance: two confusions of the codebook 0, 1, 10 with equal diagonals.
- **The attempts.** Their hypotheses are typeclass and norm conditions met by laws and probability measures, for example any law on ZMod 2, identity mixing, or Dirac masses on ℝ. No separate Lean instance is given for them.

**Results by part.**

*Part 1.*
- `l1_mul_le` is submultiplicativity and `l1_of_isLaw` gives norm 1 for a law. `l1_pow_sub_pow_le` is the power bound.
- `margin_bound` is the bound for any number of talkers. `compound_bound` is the two-talker case, with `mixLaw_twoTalk` and `margin_twoTalk` identifying `compound λ μ` with c_w for w = (0, λ, μ) and margin λ − 2μ.
- `eq_of_mixLaw_eq` and `eq_of_mixLaw_eq_isLaw` give exact matching, and `approx_matching` approximate matching.
- `l1_noise_mul_ge` is the noise factor and `noise_bound` the bound through noise, with the correction above.
- On ZMod 2:
  - `l1_law2_mul` is the attained constant, for every real ε, and `law2_half_mul` shows that at ε = 1/2 every difference of mass 0 is removed;
  - `l1_law2_sub` and `l1_compound_law2_sub` are the closed forms;
  - `margin_sharp` shows the margin is the best constant;
  - `threshold_pair` and `threshold_lower` give the quadratic behaviour at 2μ = λ;
  - `beyond_twin` gives two laws with one compound law beyond the threshold.
- Attempt, the sup norm: `margin_bound_linf`, through `linf_mul_le`, ‖h·f‖_∞ ≤ ‖h‖₁·‖f‖_∞.
- Attempt, measures: `compound_measure_bound`, through `conv_self_le`, |∫f d(μ∗μ) − ∫f d(ν∗ν)| ≤ 2·dist(μ, ν).

*Part 2.*
- `filter_channels` and `cov_filter` give the second covariance from one window.
- `extract_filtered` and `extract_filtered_two` give C′·w = ρ_k·C·w, `eigen_filtered` shows each generalized eigenvector picks one source, and `trace_det_filtered` gives tr(C⁻¹C′) = ρ₁ + ρ₂ and det(C⁻¹C′) = ρ₁ρ₂.
- `output_channels` gives y = ⟨w, a₁⟩·s₁ + ⟨w, a₂⟩·s₂. `output_powers` gives Σ|y|² = u₁ + u₂ and Σ|T y|² = P₁ᵀ|⟨a₁, w⟩|² + P₂ᵀ|⟨a₂, w⟩|², and `output_ratio` gives the weighted mean.
- `slowest_output` and `fastest_output` give the two ends.
- `filter_orth` shows filters keep orthogonality at every lag, and `filter_orth_both` gives both hypotheses for every filter.
- `ratio_diff_le` gives 0 ≤ ρ ≤ 4, and `ratio_diff_eq_zero_iff` gives ρ = 0 exactly for constant s.
- Attempt, M microphones: `covM_mix` gives C = `mixCov B P`. `many_extract` gives that, C′ = `mixCov B Pᵀ`, and C′·w = ρ_k·C·w.

*Part 3.*
- `distortion_split` is the split.
- `coupling_marginals` and `emitted_intended` give the coupling and its marginals.
- `excess_floor` is the floor, through `norm_sq_wsum_le`, and `transportCost_eq_zero_iff` gives when the excess is 0.
- `centroid_needed` shows the centroid condition is needed: at y = (1, 2) the condition fails, the distortion is 5/2 and the right side is 3/2.
- `crossEntropy_blind` shows cross-entropy does not see the cost: equal diagonals and cross-entropies, excesses 1/2 and 50.

**Changes from the posed form.**
1. *The noise bound.* It now takes ε ≤ 1/2 or κ(w) ≥ 0, and the counterexample is proved. This is the one correction; see Status.
2. *ℓ¹ on any group.* ‖f‖₁ is the sum of |f(g)| over the support of f, so the norm and every bound hold on infinite G, as the existing modules allow. On a finite G it is the sum over G (`l1_eq_sum`). The sup norm is ⨆_g |f(g)|.
3. *The mixture law.* c_w is `mixLaw m w f` = Σ_{k ≤ m} w_k·f^k, with weights w : ℕ → ℝ, and the margin is `margin m w`.
   - The bound takes 1 ≤ m, since the margin names w₁.
   - It needs w_k ≥ 0 only for 2 ≤ k ≤ m. The weights w₀ and w₁ may have any sign.
4. *The unit ball in place of laws.* The bound, exact matching, approximate matching and the sup-norm attempt are stated for ‖f‖₁, ‖g‖₁ ≤ 1. Laws are included, since `l1_of_isLaw` gives them norm 1. The two-talker bound needs μ ≥ 0 and no sign on λ.
5. *ZMod 2.*
   - The attained noise constant holds for every real ε.
   - `margin_sharp` relaxes μ > 0 to μ ≥ 0.
   - `threshold_pair` drops η ≤ 1, which is needed only for `law2 η` to be a law. It adds μ ≥ 0, which the posed form leaves implicit: for μ < 0 the distance is 4|μ|η².
6. *The sup norm attempt.* It is proved through ‖h·f‖_∞ ≤ ‖h‖₁·‖f‖_∞ for every h, not only ‖p·f‖_∞ ≤ ‖f‖_∞ for a law p.
7. *The measure attempt.*
   - The distance is `testDist`, the supremum of |∫f dμ − ∫f dν| over measurable f with |f| ≤ 1. It is defined for any measures and bounded for finite ones, so it covers the mixtures, which are finite of equal mass l + m.
   - E is any additive monoid with measurable addition, which includes the E of `MixtureLawMeasures`.
   - The weights l and m are in ℝ≥0.
   - The second half of the split bounds ∫[∫f(x + y) dμ(y) − ∫f(x + y) dν(y)] dν(x) pointwise in x by dist(μ, ν). It does not use F′ with the order of integration exchanged, so no Fubini exchange is needed.
8. *Part 2's objects.* `channels`, `output`, `power` and `ratio` are definitions of the module, and ρ_T(s) = `power (T s) / power s`.
   - The weighted mean holds without y ≠ 0: both sides are 0 when u₁ + u₂ = 0.
   - The weighted mean, the slowest output and the fastest output do not use D(a₁, a₂) ≠ 0.
   - The fastest output also returns y = ⟨w, a₂⟩·s₂.
9. *Filters.*
   - A filter is `filter c` = Σ_{j ∈ ZMod n} c_j·`shift j`. Any finite sum of shifts gathers into this form.
   - T = `shift 1` − 1 is `diff`, and `diff_eq_filter` writes it as `filter (δ₁ − δ₀)`.
   - "Constant" is ∃ c, ∀ i, s(i) = c.
   - Windows on ZMod n take `[NeZero n]`.
10. *M microphones.* The mixing need not be invertible. The M-channel covariance `covM` and the mixed channels `mixChannels` are new definitions, the powers enter `mixCov` cast to ℂ, and the two covariance identities are part of the statement.
11. *Part 3's objects.*
    - The split needs only that the rows of T sum to 1. It does not use T ≥ 0, π ≥ 0 or Σπ = 1.
    - The coupling, the emitted law and the transport cost are defined for any p : I → ℝ. For a source, p = `intended π C`, and `emitted_intended` gives q_j = Σ_s π_s·T(C(s), j).
    - The floor is stated for a law p. For a source, its hypotheses follow from π ≥ 0 and Σπ = 1 by `sum_intended`.
    - The equality case takes p ≥ 0 and T a confusion, which make γ ≥ 0.
12. *Cross-entropy.* It is defined as −Σ_i p_i·log T(i, i), and the two values are shown equal. The instance realizes p = (1, 0, 0) as the law of a one-sample source at 0. The codebook is then a centroid codebook, so the split makes the excess the transport cost.

**What this settles.**
- When single talk outweighs the overlaps counted with their number of talkers (κ(w) > 0), a talker law whose mixture law is within δ of the observed one in ℓ¹ is within δ/κ(w) of the true one. With the observed law at δ₂ from the truth, the bound is (δ + δ₂)/κ(w).
  - This holds for any number of simultaneous talkers.
  - It holds on any commutative group, for signed elements of the unit ball as well as laws.
  - It holds in the sup norm too.
  - It holds through noise that leaves a sample alone more than half the time, at the cost of the factor 1 − 2ε.
- The edge, for two talkers:
  - the margin λ − 2μ cannot be improved;
  - at 2μ = λ the law is unique, with a quadratic and no linear bound;
  - beyond it, two laws share a compound law.
- For two talkers with laws on a measurable additive monoid, the same margin bounds the distance sup_{|f| ≤ 1} |∫f dμ − ∫f dν|.
- One window on two microphones and any linear filter give the second covariance. The output with the smallest ratio of filtered power to power is source 1 alone and the largest is source 2 alone, when the sources and their filtered copies are orthogonal over the window and the ratios differ.
  - On ZMod n, sources orthogonal at every lag satisfy both orthogonality hypotheses for every filter at once.
  - With M microphones, a vector orthogonal to all columns but the k-th is a generalized eigenvector for ρ_k.
- For a codebook of centroids, the cost of confusing tokens is a transport cost between the intended and emitted laws. It is at least the squared move of the mean codevector, it is 0 exactly when mass moves only between equal codevectors, and cross-entropy does not see it. Without centroids the split fails.

**What it leaves.**
- How fast an empirical mixture law approaches the mixture law, which with part 1 would give a sample size.
- An unknown turn-taking law w together with an unknown filter on the channel.
- Talkers with different laws on one mixed channel.
- The measure bound for more than two talkers. The power bound for convolution powers of measures was not attempted.
- Sources that are only nearly orthogonal over a finite window, as speech is.
- A mixing that varies with frequency.
- With M microphones, the converse: that every generalized eigenvector picks one column when the ρ_k differ. This is the M-source analogue of `eigen_filtered` and is not formalized.
- Codebooks that are not centroids, such as residual stages and learned decoders.
- A model whose confusion depends on context and not only on the intended token.

**Methods.**

*The ℓ¹ algebra.* The norm is the Finsupp sum of |·| over the support. Re-expressing it as a sum over any superset of the support (`Finsupp.sum_of_support_subset`) gives:
- subadditivity, over the union of supports;
- homogeneity, ‖c·f‖₁ = |c|·‖f‖₁;
- ‖δ_a·c‖₁ = |c|.

Submultiplicativity expands f·g by `AddMonoidAlgebra.mul_def` as Σ_a Σ_b δ_{a+b}·f(a)g(b). Subadditivity over the double sum gives ‖f·g‖₁ ≤ Σ_a Σ_b |f(a)||g(b)| = ‖f‖₁‖g‖₁. No subtraction in G is used.

On the unit ball, the identity f^{k+1} − g^{k+1} = f·(f^k − g^k) + (f − g)·g^k and induction give ‖f^k − g^k‖₁ ≤ k‖f − g‖₁.

For the bound, write c_w(f) − c_w(g) = w₁·(f − g) + R:
- the k = 0 term cancels;
- R = Σ_{k=2}^{m} w_k·(f^k − g^k) has ‖R‖₁ ≤ Σ k·w_k·‖f − g‖₁;
- ‖w₁·(f − g)‖₁ ≥ w₁‖f − g‖₁ for any sign of w₁, by |w₁| ≥ w₁;
- the reverse triangle inequality closes the bound.

Exact matching is the bound at distance 0 together with ‖f‖₁ = 0 ⇒ f = 0. Approximate matching is the bound plus the triangle inequality through r.

*Noise.* θ·f = (1 − ε)·f + ε·(ν·f) with ‖ν·f‖₁ ≤ ‖f‖₁, so ‖θ·f‖₁ ≥ (1 − 2ε)‖f‖₁. Since θ·c_w(f) − θ·c_w(g) = θ·(c_w(f) − c_w(g)), the bound through noise follows by multiplying the margin bound by 1 − 2ε when that factor is nonnegative. When it is negative and κ ≥ 0, the left side is nonpositive. When both factors are negative the inequality can fail, and the ZMod 2 closed form exhibits a failure.

*ZMod 2.* Every coefficient computation goes through `coeff_mul_zmod2`. The difference of two compound laws is (x − y)(λ + 2μ(x + y − 1))·(δ₀ − δ₁), which gives the closed form; every ZMod 2 statement is then an inequality in x, y, λ, μ.
- Sharpness takes x = 0 and y = min(1, d/(4μ + 1)) with d = K − (λ − 2μ) > 0. Then λ − 2μ + 2μy < K.
- The threshold lower bound reduces to |x − y| ≤ x + y for laws, after writing each law of ZMod 2 as `law2` of its mass at 0 (`eq_law2`).
- The twin beyond the threshold makes the closed form vanish.

*The sup norm.* ‖·‖_∞ is a `ciSup`, bounded above by the maximum of |f| over the support (`exists_max_abs`), with homogeneity from `Real.mul_iSup_of_nonneg`. Young's inequality ‖h·f‖_∞ ≤ ‖h‖₁‖f‖_∞ comes from (h·f)(x) = Σ_a h(a)f(−a + x), which is where subtraction in G enters. The power bound uses f^{k+1} − g^{k+1} = f·(f^k − g^k) + g^k·(f − g), with ℝ[G] commutative. The margin argument is then the ℓ¹ one, word for word.

*Measures.* `testDist` is an `sSup`.
- It is bounded for finite measures by `norm_integral_le_of_norm_le_const`.
- It is nonempty through f = 0.
- Every measurable test with |f| ≤ 1 is below it, by `le_csSup`.

For the self-convolutions, `integral_conv` turns ∫f d(μ∗μ) into ∫∫f(x + y) dμ(y) dμ(x). The difference with ν splits at ∫∫f(x + y) dμ(y) dν(x).
- The first half is a test of F(x) = ∫f(x + y) dμ(y) against μ − ν. F is measurable by `StronglyMeasurable.integral_prod_right'` and bounded by 1.
- The second half is ∫ over ν of a function bounded pointwise by dist(μ, ν), since y ↦ f(x + y) is a test.

The mixture integral splits by `integral_add_measure` and `integral_smul_nnreal_measure`, and l·|Δ₁| ≤ D + m·|Δ₂| ≤ D + 2m·dist. A supremum over tests then gives l·dist ≤ D + 2m·dist when l > 0; for l = 0 the claim is trivial.

*One window.* Linearity of T moves it inside the channels, and `cov_mix_orth` applied to (T s₁, T s₂) gives C′. The four extraction statements are `extract_one`, `extract_two`, `eigen_picks` and `trace_det_ratio`, applied with P_k = Σ|s_k|² and P_kᵀ = Σ|T s_k|². Their ratio P_kᵀ/P_k is ρ_k by definition.

The output's powers come from Σ|α u + β v|² = |α|²Σ|u|² + |β|²Σ|v|² for Σ u·conj v = 0. This is proved in ℂ by expanding the product with the conjugate and killing both cross sums, the second being the conjugate of the first. |⟨w, a⟩| = |⟨a, w⟩| comes from `ip_swap`.

The two ends follow from ρ_T(y) − ρ₁ = (ρ₂ − ρ₁)·u₂/(u₁ + u₂) and its mirror. With u₁ + u₂ = Σ|y|² > 0, this ratio is 0 exactly when u₂ = 0, that is, when ⟨a₂, w⟩ = 0, since P₂ > 0.

*Lags.* For a filter, Σ_i (T s₁)(i + l)·conj (T s₂)(i) expands to Σ_{j,j′} c_j·conj c_{j′}·Σ_i s₁(i + l + j)·conj s₂(i + j′). Reindexing i ↦ i − j′ (`Equiv.sum_comp` with `Equiv.addRight j′`) turns the inner sum into the lag-(l + j − j′) correlation, which vanishes. Lag 0 gives both orthogonality hypotheses.

For the difference T = `shift 1` − 1:
- |a − b|² ≤ 2|a|² + 2|b|², and reindexing Σ|s(i + 1)|² = Σ|s|², give ρ ≤ 4;
- ρ = 0 forces s(i + 1) = s(i) for all i, so s(k) = s(0) for every natural k by induction, and every point of ZMod n is the cast of its value (`ZMod.natCast_zmod_val`).

*The ZMod 4 instance.* Values of `![1, −1, 1, −1]` at numerals of ZMod 4 hold by `rfl`, and sums by `Fin.sum_univ_four`. The step s₂(i + 1) = −s₂(i) is shown case by case, and gives Σ|T s₂|² = 4·Σ|s₂|².

*M microphones.* The covariance of Σ_k B(r, k)·s_k expands into Σ_{k,l} B(r, k)·conj B(r′, l)·⟨s_k, s_l⟩, and only k = l survives (`Finset.sum_eq_single`). Linearity gives T applied to the mixed channels as the mixture of the T s_k, and `mixCov_eigen` finishes.

*Token cost.* The split expands ‖X_s − y_j‖² = ‖X_s − y_{C(s)}‖² + 2⟨X_s − y_{C(s)}, y_{C(s)} − y_j⟩ + ‖y_{C(s)} − y_j‖² (`norm_add_sq_real`) and sums over j with the row sums.
- The cross term, regrouped by cell (`Finset.sum_fiberwise`) and with C(s) replaced by i inside cell i, is Σ_{i,j} T(i, j)·⟨Σ_{C(s)=i} π_s(X_s − y_i), y_i − y_j⟩ = 0.
- The last term regroups to Σ_i p_i Σ_j T(i, j)‖y_i − y_j‖².

The floor applies ‖Σ w_k v_k‖² ≤ Σ w_k‖v_k‖² for weights w ≥ 0 summing to 1 over pairs (i, j), with w = γ and v = y_i − y_j. That inequality is proved from the variance identity Σ w_k‖v_k − m‖² = Σ w_k‖v_k‖² − ‖m‖². The mean Σ γ(i, j)(y_i − y_j) is Σ p_i y_i − Σ q_j y_j by the two marginals. The equality case is a double sum of nonnegative terms.

The instances are evaluated on Fin 2 and Fin 3 by `simp` and `norm_num`.
