# Stability by frequency: the talker law from mixtures, in a distance that samples converge in

Posed 2026-11-27 at the user's request (asked "Pose candidate A, the frequency-wise stability bound with its sample rate, as a brief?", the user answered "Yes, pose it"). Queued for the Lean chip on 2026-11-28 at the user's request (asked "Queue the stability-by-frequency brief for the Lean chip?", the user answered "Yes, queue it").

**Question.** [Learnable from mixtures](learnable-from-mixtures-brief.md) proved that a talker law whose mixture law is within δ of the observed one is within δ over the margin of the truth, in total variation. For amplitudes on a continuum that bound cannot be used with data: the total variation between a law without atoms and any empirical measure of it stays at its largest value however many samples are drawn. In which distance does the bound hold and do samples converge, and how many samples does it take? The decision it bears on: whether training a single-talker model by matching the law of rendered mixtures to recorded ones has a sample-size guarantee, and which loss carries it.

**Answers posed for proof.**

- By frequency. The characteristic function of a mixture law is a polynomial in that of the talker law. So at every frequency the two mixture laws differ by at least the margin times the difference of the two talker laws. This holds for any number of talkers at once.
- The threshold moves. For two talkers, if the real parts of both characteristic functions stay above −ρ, the margin is l − 2mρ in place of l − 2m. For laws whose characteristic functions have nonnegative real part the margin is l, and there is no threshold.
- In a distance. The bound therefore holds in every distance D_κ that integrates the squared difference of characteristic functions against a finite measure κ. Additive noise reweights the frequencies by the squared modulus of its own characteristic function.
- Samples. For n pairwise independent draws, the empirical characteristic function at one frequency has mean-square error (1 − |φ|²)/n, in any dimension. So the mixture law is known in D_κ to order n^(−1/2), and with it the talker law, to that order over the margin.

**Source.** The statements are the coordinating session's, worked by hand. What prompted them is Peyré and Cuturi, *Computational Optimal Transport* (Foundations and Trends in Machine Learning, 2019), read in the bibliotecha codex: section 8.2 on dual norms, where total variation, the transport distance W₁ and the kernel distances are each the supremum over a ball of test functions; Remark 8.4, that a translation-invariant kernel gives a distance for weak convergence when its Fourier transform is positive; section 8.4.1, that the total variation between empirical measures is not a consistent estimate, that transport distances converge at rate n^(−1/d) and kernel distances at n^(−1/2); and section 9.4, where fitting a generative model by such a distance to the empirical measure is called a minimum Kantorovich estimator. Three errata recorded for that chapter are respected: the dual norm of a kernel is the norm and not its square; the statement about total variation needs laws without atoms; the n^(−1/d) rate is not uniform over all laws of bounded support. The rates are quoted there from Dudley (1969) and Sriperumbudur and coauthors (2012), which were not consulted. That D_κ is a kernel distance is Bochner's theorem, recalled; no statement below depends on it, since D_κ is defined directly.

**Conventions.** E is a finite-dimensional real inner product space with its Borel sets, as in [MixtureLawMeasures.lean](../../../../../lean/Enthymemata/TimeFrequency/MixtureLawMeasures.lean), whose `convPow` and `charFun_convPow` are used, with `charFun_add_smul` of [CompoundMixtureLaws.lean](../../../../../lean/Enthymemata/TimeFrequency/CompoundMixtureLaws.lean) and `margin` of [MixtureLawStability.lean](../../../../../lean/Enthymemata/TimeFrequency/MixtureLawStability.lean). `charFun` is Mathlib's, charFun μ t = ∫ exp(i⟨x, t⟩) dμ(x).

- For weights w₀, …, w_m ≥ 0 and a measure μ on E, c_w(μ) = Σ_{k=0}^{m} w_k • `convPow μ k`, with `convPow μ 0` the unit mass at 0. The margin is κ(w) = w₁ − Σ_{k=2}^{m} k·w_k. For two talkers the weights are written l and m, and c(μ) = l•μ + m•(μ ∗ μ).
- For a finite measure κ on E and finite measures ρ, σ on E, D_κ(ρ, σ) = (∫ ‖charFun ρ t − charFun σ t‖² dκ(t))^(1/2).
- In part 3, X₁, …, X_n are measurable maps from a probability space to E, each with law μ, and pairwise independent. The empirical characteristic function is φ_n(t) = (1/n)·Σ_j exp(i⟨X_j, t⟩), the characteristic function of the empirical measure μ_n = (1/n)·Σ_j δ_{X_j}.

1. **One frequency.**
   - For complex a, b of modulus at most 1 and every k, ‖a^k − b^k‖ ≤ k·‖a − b‖.
   - For m ≥ 1, weights with w_k ≥ 0 for k ≥ 2, and complex a, b of modulus at most 1: κ(w)·‖a − b‖ ≤ ‖Σ_k w_k·a^k − Σ_k w_k·b^k‖.
   - Two talkers with a floor: for complex a, b with Re a ≥ −ρ and Re b ≥ −ρ, of any modulus, and l, m ≥ 0: (l − 2mρ)·‖a − b‖ ≤ ‖(l·a + m·a²) − (l·b + m·b²)‖. At a = −ρ and b = −ρ + η with η > 0, the right side is ‖a − b‖·|l − 2mρ + m·η|, so when l ≥ 2mρ no larger constant holds.
   - For a probability measure μ on E, charFun (c_w μ) t = Σ_k w_k·(charFun μ t)^k.
   - The bound at each frequency: for probability measures μ, ν and every t, κ(w)·‖charFun μ t − charFun ν t‖ ≤ ‖charFun (c_w μ) t − charFun (c_w ν) t‖. With a floor at t, Re charFun μ t ≥ −ρ and Re charFun ν t ≥ −ρ: (l − 2mρ)·‖charFun μ t − charFun ν t‖ ≤ ‖charFun (c μ) t − charFun (c ν) t‖.
   - Identification, frequency by frequency: if κ(w) > 0 and charFun (c_w μ) t = charFun (c_w ν) t, then charFun μ t = charFun ν t. So c_w μ = c_w ν forces μ = ν, for any number of talkers. This extends `eq_of_compound_measure_eq` beyond two talkers, in the strict case.
   - Identification beyond the threshold: if Re charFun μ t ≥ −ρ and Re charFun ν t ≥ −ρ for every t, l > 2mρ and c μ = c ν, then μ = ν. With ρ = 0 this needs only l > 0.
   - Noise: for finite measures θ, ρ, σ, charFun (θ ∗ ρ) t − charFun (θ ∗ σ) t = charFun θ t·(charFun ρ t − charFun σ t). So ‖charFun θ t‖·κ(w)·‖charFun μ t − charFun ν t‖ ≤ ‖charFun (θ ∗ c_w μ) t − charFun (θ ∗ c_w ν) t‖.
   - A law with nonnegative characteristic function: on ℝ, μ₀ = (1/4)•δ₋₁ + (1/2)•δ₀ + (1/4)•δ₁ has charFun μ₀ t = (1 + cos t)/2.
2. **A distance.** κ is a finite measure on E.
   - D_κ(ρ, σ) is finite for finite measures, D_κ(ρ, ρ) = 0, D_κ is symmetric, and D_κ(ρ, τ) ≤ D_κ(ρ, σ) + D_κ(σ, τ).
   - The bound: κ(w)·D_κ(μ, ν) ≤ D_κ(c_w μ, c_w ν) for probability measures μ, ν. With a floor that holds for κ-almost every t: (l − 2mρ)·D_κ(μ, ν) ≤ D_κ(c μ, c ν).
   - Approximate matching: if κ(w) > 0, r is any finite measure, p and q are probability measures, D_κ(c_w q, r) ≤ δ₁ and D_κ(c_w p, r) ≤ δ₂, then D_κ(p, q) ≤ (δ₁ + δ₂)/κ(w).
   - Noise reweights the frequencies: for a finite measure θ, let κ_θ be the measure with density ‖charFun θ t‖² with respect to κ. Then κ(w)·D_{κ_θ}(μ, ν) ≤ D_κ(θ ∗ c_w μ, θ ∗ c_w ν).
3. **Samples.**
   - One frequency: 𝔼‖φ_n(t) − charFun μ t‖² = (1 − ‖charFun μ t‖²)/n. In particular it is at most 1/n.
   - Attempt: all frequencies. 𝔼[D_κ(μ_n, μ)²] = (1/n)·∫ (1 − ‖charFun μ t‖²) dκ(t) ≤ κ(E)/n.
   - Attempt: a sample size. Let Σ_k w_k = 1 and κ(w) > 0, let Y₁, …, Y_n be pairwise independent with law c_w p for a probability measure p, let c_n be their empirical measure, and let 0 < η < 1. Then with probability at least 1 − η, every probability measure q with D_κ(c_w q, c_n) ≤ δ has D_κ(p, q) ≤ (δ + √(κ(E)/(n·η)))/κ(w).
4. **Further attempts**, after those of part 3 and in this order.
   - The kernel form: D_κ(ρ, σ)² = ∬k d(ρ ⊗ ρ) + ∬k d(σ ⊗ σ) − 2·∬k d(ρ ⊗ σ) with k(x, y) = Re charFun κ (x − y). So D_κ is computed from samples with no transform.
   - D_κ separates: if κ gives positive mass to every nonempty open set and D_κ(ρ, σ) = 0, then ρ = σ.
   - A linear channel: for a continuous linear map M of E, c_w(μ.map M) = (c_w μ).map M. So every statement above holds for the laws as seen through a fixed channel.
   - Symmetrized laws: for a probability measure η on E, the law of the difference of two independent draws from η has characteristic function ‖charFun η t‖², which is nonnegative.

**Checked before posing.** Gates, sizes and tolerances were fixed before the first run, with seed 20261205. All seven gates passed on the first run.

| Gate | Claim | Size |
| --- | --- | --- |
| G1 | Part 1, first two bullets, for 1 to 5 talkers | 20,000 draws, 12,560 with a positive margin |
| G2 | Part 1, the floor on real parts and the formula for its best constant | 20,000 draws, 14,977 of them with l < 2m; 2,000 for the formula |
| G3 | Part 1, the characteristic function of the mixture and the bound at each frequency, for laws of 2 to 4 atoms on ℝ² and 1 to 4 talkers | 2,000 pairs of laws, 5 frequencies each, worst error 6e-15 |
| G4 | Part 2 with κ on 6 frequencies: the bound, approximate matching, noise as a reweighting; and the kernel form of part 4 | 2,000 draws, worst error 2e-15 |
| G5 | Part 3, first bullet, by simulation: a Gaussian and a uniform law on ℝ² and a law of 3 atoms, n = 10 and 100, one frequency each, tolerance 5% | 20,000 replicates per case, worst relative error 2.1% |
| G6 | Part 4, the linear channel | 1,000 draws, 5 frequencies each |
| G7 | Part 1, the law μ₀; and for symmetrized laws the two-talker bound with margin l | 1,000 frequencies; 2,000 pairs of laws, 1,489 of them with l < 2m |

Limits of the check. Every law in G3, G4, G6 and G7 has finitely many atoms, and κ in G4 has finitely many atoms too. The two attempts of part 3 were not gated beyond the single frequencies of G5. The triangle inequality of D_κ was checked only inside approximate matching. That D_κ separates was not gated. The identification statements follow from the bound and were not gated by themselves. Samples in G5 are independent, which is stronger than the pairwise independence posed.

**Where Mathlib stands**, as found in the repository's copy on 2026-11-27: `charFun_conv`, `norm_charFun_le_one`, `Measure.ext_of_charFun`, `continuous_charFun`, `charFun_dirac`, `charFun_map_smul`, `charFun_gaussianReal`; `IndepFun.variance_sum` for real variables. Not found: empirical measures as a notion; kernel distances.

**Acceptance.** Parts 1 and 2. Part 3's first bullet. Attempt and report, in this order: all frequencies; the sample size; the kernel form; that D_κ separates; the linear channel; symmetrized laws. Read each hypothesis set for satisfiability and give an instance:

- Part 1, the bound: E = ℝ, μ the unit mass at 0, ν the unit mass at 1, l = 1, m = 1/4 and t = π. The two characteristic functions are 1 and −1, the margin is 1/2, and the mixtures' values are 5/4 and −3/4.
- Part 1, the floor: μ₀ and the unit mass at 0, with ρ = 0, l = 1/2, m = 1 and t = π. Here l < 2m, the characteristic functions are 0 and 1, and the mixtures' values are 0 and 3/2.
- Part 2: κ the unit mass at π on ℝ, where D_κ is the modulus of the difference at t = π.
- Part 3: n = 2, X₁ and X₂ independent and each ±1 with probability 1/2, t = π/2. The characteristic function is 0 there and 𝔼‖φ₂‖² = 1/2.

**For the report.** Say plainly what this settles and what it leaves.

- It settles: the margin bound holds at every frequency, so it holds in every distance D_κ, for any number of talkers at once.
- It settles: the threshold of the two-talker case depends on the laws. With real parts above −ρ the margin is l − 2mρ, and for laws with nonnegative characteristic functions single talk of any positive weight suffices.
- It settles: additive noise costs, at each frequency, the modulus of its characteristic function, and nothing is learned where that vanishes.
- It settles the rate at one frequency: mean-square error (1 − |φ|²)/n for pairwise independent draws, whatever the dimension.
- It leaves: samples that are dependent, as the frames of one recording are. The unit that can be taken as independent is the conversation. The choice of κ, and what closeness in D_κ gives in other distances. An unknown turn-taking law w. Talkers with different laws. A channel that is unknown: the talker law is learned only as seen through it.

**Suggested module.** `Enthymemata/TimeFrequency/MixtureLawSpectral.lean`, importing `MixtureLawStability`.

**Working rules.** Those of the [speech and hearing sequence](../speech-hearing/README.md): the report is appended to this brief, lists each change from the posed form, gives each result's axiom set as printed, and ends in a **Methods** section; each module ends with a `#print axioms` line for every theorem and instance; no file under `docs/` is touched; each step ends with a fresh-eyes review; a result whose hypotheses cannot hold is reported as such, not as proved.

**For a later brief.** None of these is worked. The same bound in any dual norm whose ball of test functions is closed under averaged translations, which covers the flat norm and W₁ and would extend `compound_measure_bound` from bounded tests. Transposition along log-frequency as a straight line in transport distance, with the sorted matching shown optimal by the rearrangement inequality. The rate for stationary dependent samples, where covariances between draws enter. Sinkhorn divergences as distances between transport and kernel distances.
