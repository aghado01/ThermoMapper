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

## Report (Lean chip, 2026-11-28)

**Status: proved, attempts included; no posed statement is false.** Everything the Acceptance paragraph asks for is proved without `sorry`: parts 1 and 2, and part 3's first bullet. All six attempts are also proved, in the posed order: all frequencies, the sample size, the kernel form, that D_κ separates, the linear channel, and symmetrized laws.

Every posed inequality was checked for sign cases before it was proved:
- *The margin bound* in the disc and at each frequency, in D_κ, and through noise: it holds for every sign of κ(w). When κ(w) ≤ 0 the left side is at most 0. The noise factor is |φ_θ| ≥ 0, so this noise bound, unlike the ℓ¹ one of the previous brief, needs no sign condition.
- *The floor bound*: it holds for every sign of l − 2mρ and every real ρ, given m ≥ 0. The reason is Re(l + m(a + b)) ≥ l − 2mρ together with |z| ≥ Re z.
- *Approximate matching and the sample size*: both need κ(w) > 0, as posed.
- *The two-talker identification at the threshold*: it needs l > 2mρ strictly, as posed.

**Module.** `Enthymemata/TimeFrequency/MixtureLawSpectral.lean`, 1178 lines, in the TimeFrequency barrel after TokenConfusionCost. It ends with a `#print axioms` line for every theorem and instance. It imports MixtureLawStability, which brings `margin`, `sum_range_split`, `charFun_add_smul`, `convPow` and `charFun_convPow`. It also imports Mathlib's `Probability.Moments.Variance`, `Algebra.QuadraticDiscriminant` and `Analysis.InnerProductSpace.Adjoint`.

**Checks.**
- `lake build Enthymemata.TimeFrequency` succeeds (3825 jobs) with 0 warnings, the lake-only linters included.
- Meta-CI passes and marks the module `PROOF-CLOSED`.

**Axioms, as printed.** All 66 theorems and instances were printed with `#print axioms`. None uses `sorryAx` or any axiom outside the standard three, and all 66 print `[propext, Classical.choice, Quot.sound]`: `norm_pow_sub_pow_le`, `margin_bound_complex`, `floor_bound_complex`, `floor_pair`, `floor_sharp`, `integrable_exp_inner`, `charFun_add'`, `charFun_smul'`, `charFun_finset_sum`, `isFiniteMeasure_finset_sum`, `isFiniteMeasure_mixMeasure`, `charFun_mixMeasure`, `charFun_margin_bound`, `charFun_floor_bound`, `charFun_compound_bound`, `charFun_eq_of_mix`, `eq_of_mixMeasure_eq`, `eq_of_floor`, `charFun_conv_sub`, `noise_bound_freq`, `integrable_of_continuous_bdd`, `norm_charFun_sub_le`, `continuous_norm_charFun_sub`, `integrable_sq_charFun_sub`, `specDist_nonneg`, `specDist_self`, `specDist_comm`, `specDist_sq`, `sq_integral_mul_le`, `specDist_triangle`, `mul_sqrt_integral_le`, `specDist_margin_bound`, `specDist_floor_bound`, `specDist_approx`, `isFiniteMeasure_noiseWeight`, `specDist_noiseWeight`, `specDist_noise`, `isFiniteMeasure_empMeasure`, `charFun_empMeasure`, `re_charFun`, `im_charFun`, `mean_sq_dev`, `mse_one_freq`, `mse_one_freq_le`, `norm_charFun_empMeasure_le`, `measurable_sq_empCharFun_sub`, `mse_all_freq`, `sample_size`, `integral_charFun_mul_conj`, `specDist_sq_kernel`, `eq_of_specDist_eq_zero`, `charFun_map_clm`, `mixMeasure_map`, `isFiniteMeasure_symmLaw`, `charFun_symmLaw`, `symm_bound`, `eq_of_symm`, `charFun_dirac_real`, `bound_instance`, `isFiniteMeasure_mu0`, `charFun_mu0`, `floor_instance`, `specDist_dirac`, `isProbabilityMeasure_pm1`, `charFun_pm1`, `samples_instance`.

**Instances for the hypothesis sets.**
- **Part 1, the bound.** `bound_instance` takes E = ℝ, δ₀ and δ₁, t = π and weights (0, 1, 1/4), that is l = 1 and m = 1/4. It checks:
  - the characteristic functions are 1 and −1 and the margin is 1/2;
  - the mixtures take the values 5/4 and −3/4;
  - the bound 1/2 · 2 ≤ 2 holds, as an application of `charFun_margin_bound`.
- **Part 1, the floor.** `floor_instance` takes μ₀ and δ₀ with ρ = 0, l = 1/2, m = 1 and t = π. It checks:
  - l < 2m;
  - the characteristic functions are 0 and 1, with nonnegative real parts at every t;
  - the mixtures take the values 0 and 3/2;
  - the floor bound holds, as an application of `charFun_floor_bound`.

  `charFun_mu0` gives φ_{μ₀}(t) = (1 + cos t)/2.
- **Part 2.** `specDist_dirac`: for κ = δ_π on ℝ and any measures ρ, σ, D_κ(ρ, σ) = |φ_ρ(π) − φ_σ(π)|.
- **Part 3.** `samples_instance` takes Ω = ℝ × ℝ with the product of two copies of the ±1 law and the two coordinates as X₁ and X₂, at t = π/2. In its proof the coordinates are shown measurable, independent and each of law ±1. The theorem states:
  - the characteristic function is cos(π/2) = 0 there;
  - 𝔼|φ₂|² = 1/2.
- **The attempts.** Their hypotheses are met by the same objects: any finite κ, probability measures, an invertible or identity M, any law η. For "D_κ separates", κ must charge every nonempty open set; a nondegenerate Gaussian law on E does, and no Lean instance of that is given.

**Results by part.**

*Part 1.*
- `norm_pow_sub_pow_le` and `margin_bound_complex` are the bounds in the disc. `floor_bound_complex`, `floor_pair` and `floor_sharp` give the floor and its best constant.
- `charFun_mixMeasure` writes φ_{c_w μ} = Σ w_k φ_μ^k.
- `charFun_margin_bound` is the bound at each frequency and `charFun_floor_bound` the bound with a floor. `charFun_compound_bound` is the margin l − 2m, as the floor ρ = 1.
- `charFun_eq_of_mix` and `eq_of_mixMeasure_eq` give identification for any number of talkers, and `eq_of_floor` gives it beyond the threshold.
- `charFun_conv_sub` and `noise_bound_freq` treat noise. `charFun_mu0` is the law with nonnegative characteristic function.

*Part 2.*
- D_κ is `specDist`.
  - `integrable_sq_charFun_sub` gives finiteness.
  - `specDist_self` and `specDist_comm` give D(ρ, ρ) = 0 and symmetry.
  - `specDist_triangle` is the triangle inequality, through `sq_integral_mul_le`.
- `specDist_margin_bound` is the bound and `specDist_floor_bound` the floor holding κ-almost everywhere.
- `specDist_approx` is approximate matching.
- κ_θ is `noiseWeight`, and `specDist_noise` is the reweighting.

*Part 3.*
- `empMeasure` is the empirical measure, and `charFun_empMeasure` writes φ_n = (1/n)Σ exp(i⟨X_j, t⟩).
- `mse_one_freq` gives (1 − |φ|²)/n, through `mean_sq_dev`, and `mse_one_freq_le` gives the bound by 1/n.

*Attempts.*
- `mse_all_freq` covers all frequencies and `sample_size` the sample size.
- `specDist_sq_kernel` is the kernel form, through `integral_charFun_mul_conj`, ∫φ_ρ·conj φ_σ dκ = ∬φ_κ(x − y) d(ρ ⊗ σ).
- `eq_of_specDist_eq_zero` shows D_κ separates.
- `mixMeasure_map` is the linear channel, through `charFun_map_clm`, φ_{M_*ρ}(t) = φ_ρ(Mᵀt).
- `charFun_symmLaw` treats symmetrized laws. `symm_bound` and `eq_of_symm` give the two-talker margin l and identification for l > 0.

**Changes from the posed form.**
1. *Weights.* The weights of c_w are in ℝ≥0, since measures scale by ℝ≥0. c_w μ is `mixMeasure m w μ` and κ(w) is `margin m (fun k => w k)` of MixtureLawStability. The bounds take 1 ≤ m, since the margin names w₁.
2. *The floor in ℂ.* Only m ≥ 0 is assumed: l and ρ are any reals, where the posed form had l, m ≥ 0.
   - The pair identity at a = −ρ, b = −ρ + η holds for every real η.
   - Sharpness is a theorem: for 2mρ ≤ l and every K > l − 2mρ there are a ≠ b with real parts at least −ρ and a ratio below K, taking η = d/(m + 1) with d = K − (l − 2mρ).
3. *Finite measures where probability is not needed.* The floor at each frequency, identification beyond the threshold, the noise identity and the D_κ floor bound take finite μ and ν, not probability measures. The added `charFun_compound_bound` recovers the margin l − 2m at each frequency from the floor ρ = 1.
4. *D_κ.* It is `specDist κ ρ σ` = √(∫|φ_ρ − φ_σ|² dκ), defined for any measures.
   - "Finite" is read as integrability of the integrand for finite κ, ρ, σ.
   - D(ρ, ρ) = 0 and symmetry hold for any measures.
   - κ_θ is κ with density `ENNReal.ofReal |φ_θ|²`, and it is finite (an instance).
5. *Part 3.*
   - The draws are measurable maps on a probability space with `P.map (X j) = μ` and pairwise independent, and n > 0.
   - That μ is a probability measure is derived, not assumed.
   - The empirical measure is Σ_j (1/n)·δ_{X_j}, and φ_n is its characteristic function, whose formula is `charFun_empMeasure`.
6. *The sample size.* It is stated as a measurable event of probability at least 1 − η on which the conclusion holds for every q.
   - The hypotheses η < 1 and Σ_k w_k = 1 are dropped. For η ≥ 1 the claim is trivial, and the laws of the draws being c_w p is all that is used.
   - The case κ(E) = 0 is handled: D_κ is then 0 identically.
7. *The kernel form.* It is stated with integrals over ρ ⊗ ρ, σ ⊗ σ and ρ ⊗ σ of Re φ_κ(z₁ − z₂). The complex identity behind it is a separate theorem.
8. *D_κ separates.* "κ gives positive mass to every nonempty open set" is `κ.IsOpenPosMeasure`.
9. *The linear channel.* M is a continuous linear map E →L[ℝ] E. The proof goes through the adjoint, φ_{M_*ρ}(t) = φ_ρ(Mᵀt).
10. *Symmetrized laws.* The law of the difference of two independent draws is `η ∗ η.map (−·)`, for finite η. The two-talker bound with margin l, which gate G7 checked, and identification for l > 0 are added as corollaries.
11. *The bound instance.* It uses c_w with w = (0, 1, 1/4), whose characteristic function l·φ + m·φ² is that of l•μ + m•(μ ∗ μ). This ties the instance to `charFun_margin_bound`. The floor instance uses the posed two-talker form.

**What this settles.**
- The margin bound holds at every frequency, for complex numbers in the unit disc. So it holds in every distance D_κ with κ finite, for any number of talkers at once. With κ(w) > 0 the talker law is identified, which extends `eq_of_compound_measure_eq` beyond two talkers in the strict case.
- The threshold of the two-talker case depends on the laws:
  - with real parts above −ρ the margin is l − 2mρ, and no larger constant holds when l ≥ 2mρ;
  - for laws with nonnegative characteristic functions, symmetrized laws among them, single talk of any positive weight identifies the law, with margin l.
- Additive noise costs, at each frequency, the modulus of its characteristic function. In D_κ it reweights κ by |φ_θ|², so nothing is learned where φ_θ vanishes.
- The rate:
  - at one frequency the mean-square error is (1 − |φ|²)/n for pairwise independent draws, in any dimension;
  - over all frequencies, 𝔼 D_κ(μ_n, μ)² ≤ κ(E)/n;
  - with probability 1 − η, a law whose mixture law is within δ of the empirical one is within (δ + √(κ(E)/(nη)))/κ(w) of the truth.
- D_κ is a kernel distance computed from samples with k(x, y) = Re φ_κ(x − y). It separates laws when κ charges every open set, and mixtures commute with a fixed linear channel.

**What it leaves.**
- Samples that are dependent, as the frames of one recording are. The unit that can be taken as independent is the conversation.
- The choice of κ, and what closeness in D_κ gives in other distances.
- The tail: the sample size comes from Chebyshev's inequality, so it scales as 1/η. A bounded-differences bound would give log(1/η) and was not attempted.
- An unknown turn-taking law w.
- Talkers with different laws.
- A channel that is unknown: the talker law is learned only as seen through it.

**Methods.**

*In the disc.* a^{k+1} − b^{k+1} = a(a^k − b^k) + (a − b)b^k gives |a^k − b^k| ≤ k|a − b| by induction. Splitting Σ_{k ≤ m} w_k(a^k − b^k) as w₁(a − b) + R with |R| ≤ Σ_{k≥2} k·w_k·|a − b| (`sum_range_split`) gives the margin bound, by |w₁| ≥ w₁ and the reverse triangle inequality.

For two talkers, (l·a + m·a²) − (l·b + m·b²) = (a − b)(l + m(a + b)), and |l + m(a + b)| ≥ Re(l + m(a + b)) ≥ l − 2mρ. At a = −ρ, b = −ρ + η the factor is real and equals l − 2mρ + mη, which gives sharpness.

*Characteristic functions.* φ of a finite sum of scaled finite measures is the scaled sum (`integral_finsetSum_measure`, `integral_smul_nnreal_measure`), so φ_{c_w μ} = Σ w_k φ^k by `charFun_convPow`. Each bound at a frequency is then the disc bound, with |φ| ≤ 1 for probability measures. The floor bound uses `charFun_conv` and needs only finiteness. Identification is the bound at distance 0 together with `Measure.ext_of_charFun`. The noise identity is `charFun_conv`.

*D_κ.* The integrand t ↦ |φ_ρ − φ_σ|² is continuous (`continuous_charFun`) and bounded by (ρ(E) + σ(E))², so it is integrable against a finite κ.
- *Cauchy–Schwarz* (∫FG)² ≤ ∫F²·∫G² comes from the discriminant of the nonnegative quadratic s ↦ ∫(sF − G)² (`discrim_le_zero`).
- *The triangle inequality*: |u + v|² ≤ |u|² + 2|u||v| + |v|² pointwise, then Cauchy–Schwarz on |u||v| and a square root.
- *The bounds* all follow from one lemma: c·√∫f ≤ √∫g whenever c²f ≤ g almost everywhere for c ≥ 0. The lemma is trivial for c ≤ 0 and follows from monotonicity of the integral and of √ otherwise.
- *The noise reweighting* rewrites the integral against κ_θ as ∫|φ_θ|²|φ_μ − φ_ν|² dκ (`integral_withDensity_eq_integral_smul`) and multiplies the pointwise bound by |φ_θ|².

*One frequency.* The draws are not assumed to be fully independent, so the error is taken through real variances:
- |φ_n − φ|² = ((1/n)Σ cos⟨X_j, t⟩ − ∫cos)² + ((1/n)Σ sin⟨X_j, t⟩ − ∫sin)², with Re φ = ∫cos⟨x, t⟩ dμ and Im φ = ∫sin dμ (`integral_re`, `integral_im`);
- for f measurable with |f| ≤ 1, 𝔼((1/n)Σf(X_j) − 𝔼f)² is the variance of the sample mean, equal to n⁻²·Σ Var f(X_j) by `IndepFun.variance_sum`, which needs only pairwise independence (composed with f by `IndepFun.comp`);
- each Var f(X_j) is ∫f² dμ − (∫f dμ)² through `integral_map`;
- adding the cosine and sine parts and using cos² + sin² = 1 gives (1 − |φ|²)/n.

*All frequencies.* The integrand (ω, t) ↦ |φ_n(ω, t) − φ(t)|² is jointly measurable: it is built from ω ↦ X_j(ω), from the inner product as a continuous map on E × E, and from `continuous_charFun`. It is bounded by 4, since |φ_n| ≤ 1 from its formula. `integral_integral_swap` exchanges 𝔼 and ∫dκ, and the one-frequency result integrates to (1/n)∫(1 − |φ|²) dκ ≤ κ(E)/n.

*The sample size.* The event is G = {D_κ(c_n, c_w p)² ≤ κ(E)/(nη)}. It is measurable because ω ↦ ∫(…) dκ is measurable (`StronglyMeasurable.integral_prod_right'`). Markov's inequality applied to D² (`mul_meas_ge_le_integral_of_nonneg`), with 𝔼 D² ≤ κ(E)/n from the previous attempt, gives P(Gᶜ) ≤ η when κ(E) > 0. On G, approximate matching with r = c_n and δ₂ = √(κ(E)/(nη)) gives the bound.

*The kernel form.* φ_ρ(t)·conj φ_σ(t) = ∬exp(i⟨x − y, t⟩) d(ρ ⊗ σ), by `integral_prod_mul` after conjugating under the integral. Exchanging this with ∫dκ (`integral_integral_swap`, for a bounded continuous integrand on κ ⊗ ρ ⊗ σ) gives ∬φ_κ(x − y), using ⟨x − y, t⟩ = ⟨t, x − y⟩.

Writing |φ_ρ − φ_σ|² as the real part of φ_ρ conj φ_ρ + φ_σ conj φ_σ − φ_ρ conj φ_σ − φ_σ conj φ_ρ, integrating term by term, and using ∬_{σ⊗ρ} φ_κ(x − y) = conj ∬_{ρ⊗σ} φ_κ(x − y) (`integral_prod_swap`, `charFun_neg`) gives the kernel sum.

*Separation.* D_κ = 0 gives |φ_ρ − φ_σ|² = 0 κ-almost everywhere (`integral_eq_zero_iff_of_nonneg`). It is then 0 everywhere, since the function is continuous and κ charges open sets (`Continuous.ae_eq_iff_eq`), and `Measure.ext_of_charFun` gives ρ = σ.

*The channel.* `integral_map` and ⟨Mx, t⟩ = ⟨x, Mᵀt⟩ (`adjoint_inner_right`) give φ_{M_*ρ}(t) = φ_ρ(Mᵀt). Both sides of c_w(M_*μ) = M_*(c_w μ) then have characteristic function Σ w_k φ_μ(Mᵀt)^k.

*Symmetrized laws.* φ_{(−·)_*η}(t) = φ_η(−t) = conj φ_η(t) (`charFun_neg`), so φ_{η ∗ (−η)} = φ_η·conj φ_η = |φ_η|². Its real part is nonnegative, and the floor bound with ρ = 0 gives margin l.
