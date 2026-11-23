# Hidden-state memory and lookahead statements: a Lean brief

Date: 2026-11-22. Status: **posed at the user's request on 2026-11-22** ("ok draft the lean statement briefs and send them to lean chip"). Drafted by the coordinating session. Two siblings were posed the same day: [random-cluster link statements](random-cluster-link-statements-brief.md) and [support-change recovery statements](support-change-recovery-statements-brief.md). This brief comes first of the three.

## Why

Two questions of the audio line are open in quantitative form: what a forecast loses when its history is cut to the last k steps, and what it gains from waiting L steps before it commits. Murphy and Godsill (Carmi 2014, chapter 14) put a two-state Markov chain through time on the on/off indicator of each frequency band and learn its transition probabilities per band. In that model both questions have exact answers in two numbers computed from the four transition probabilities, and the answers hold for every observation sequence and every likelihood. The scalar linear-Gaussian chain, chapter 8's setting, has the same structure with one number.

[Slice 3 of the crossing work](history-conditioned-audio/03-reliability-and-forgetting-brief.md) found that age alone supplies no forgetting half-life. Here a specified transition law supplies one, so a half-life becomes a property of a fitted band, and the same constants price latency.

The derivations are the coordinating session's. A seeded random sweep and a brute-force conditioning check found no violation of any formula below. Nothing is formal. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **Carmi 2014,** markdown under `D:\aghado01\bibliotecha\codices\Carmi2014`:
  - `carmi_ch14_structured_sparse_bayesian_modelling_for_audio_restoration.md`: §14.5 for the chain prior on the indicators, (14.26)–(14.27); §14.6 for learning p00 and p11 per band, (14.51)–(14.56); Figure 14.6 for the example chain p00 = 0.95, p11 = 0.5.
  - `carmi_ch08_optimization_viewpoint_on_kalman_smoothing.md`: (8.4) and (8.6) for the smoothing objective, (8.8)–(8.9) for its block-tridiagonal matrix, §8.2.5 for the filter and smoother as elimination and back-substitution. S27 is the scalar steady-state case of that matrix.
- **Bishop 2006,** chapter 13, under `D:\aghado01\bibliotecha\codices\Bishop2006`, for the forward–backward and Kalman–Rauch conventions wherever one needs fixing.
- **By name.** S23 is the 2×2 case of Birkhoff's contraction coefficient for positive matrices in Hilbert's projective metric, tanh(Δ/4) with Δ the projective diameter. The direct proof is short. Use Mathlib's general theorem if it holds one.
- **Existing modules to read first:** the `MemoryDepth*` family and `CrossingReliability` under `lean/Enthymemata/TimeFrequency`. Say in the report where a statement here repeats, extends or contradicts one of theirs.

## The statements

Numbering continues from S22. Each is the coordinating session's posing. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions for S23–S26.** A hidden state X_t ∈ {0, 1} with p_ij = P(X_{t+1} = j | X_t = i), so p01 = 1 − p00 and p10 = 1 − p11. All four lie in (0, 1) unless a statement says otherwise. Observation t enters through two weights g_t(0), g_t(1) > 0, arbitrary and free to change with t. Beliefs are carried as log-odds ℓ = log(π(1)/π(0)), and λ_t = log(g_t(1)/g_t(0)).

- prediction map: f(ℓ) = log((p01 + p11·e^ℓ)/(p00 + p10·e^ℓ))
- backward map: h(m) = log((p10 + p11·e^m)/(p00 + p01·e^m))
- Δ = |log(p00·p11/(p01·p10))|
- τ = |√(p00·p11) − √(p01·p10)| / (√(p00·p11) + √(p01·p10))
- λ₂ = p00 + p11 − 1 = p00·p11 − p01·p10, the chain's second eigenvalue

**S23. Both maps contract by τ and have a range of length Δ.**
- f′(ℓ) = λ₂·e^ℓ/((p01 + p11·e^ℓ)·(p00 + p10·e^ℓ)), and |f(a) − f(b)| ≤ τ·|a − b| for all real a and b. The same bound holds for h.
- τ is the exact Lipschitz constant: |f′| equals τ at ℓ* = ½·log(p00·p01/(p10·p11)), and |h′| equals τ at m* = ½·log(p00·p10/(p01·p11)).
- f takes values between log(p01/p00) and log(p11/p10), and h between log(p10/p00) and log(p11/p01), strictly when λ₂ ≠ 0. Each interval has length Δ. At λ₂ = 0 both maps are constant and Δ = τ = 0.
- τ = tanh(Δ/4), so τ < 1.
- |λ₂| ≤ τ, with equality exactly when p00 = p11 or λ₂ = 0. At the stationary log-odds log(p01/p10), f′ = λ₂: with no data the chain forgets at its own rate.

**S24. The filter is this recursion, and it forgets at rate τ.**
- *Conditioning.* Take a prior with log-odds ℓ₀ on X₀, the chain, and weights g_1, …, g_n. Give a state path x_0, …, x_t the weight π₀(x_0)·Π_{s=1..t} p_{x_{s−1} x_s}·g_s(x_s). Let ℓ_t be the log of the total weight of paths ending in 1 over the total weight of paths ending in 0. Then ℓ_t = f(ℓ_{t−1}) + λ_t. This is the statement that the recursion is conditioning; it is a finite-sum identity.
- *Forgetting.* Run the recursion from two real starts a and b over the same λ_1, …, λ_k, with k ≥ 1. The results differ by at most τ^k·|a − b| and by at most Δ·τ^(k−1). The second bound is free of the starts. So a filter restarted k steps back from any prior agrees with the full-history filter within Δ·τ^(k−1) on every observation sequence, and their forecasts f(ℓ_k) of the next state agree within Δ·τ^k.
- *In probabilities and in loss.* With σ the logistic function, |σ(a) − σ(b)| ≤ |a − b|/4, and the Kullback–Leibler divergence from Bernoulli σ(a) to Bernoulli σ(b) is at most (a − b)²/8. So cutting the history to k steps moves the posterior probability by at most Δ·τ^(k−1)/4 and costs at most Δ²·τ^(2(k−1))/8 nats of expected log loss on the state.
- *Check values.* Figure 14.6's chain, p00 = 0.95 and p11 = 0.5, has λ₂ = 0.45, τ ≈ 0.6268, Δ = log 19 ≈ 2.944 and Δ·τ⁹ ≈ 0.0440.

**S25. The rate is sharp, and a zero transition breaks it.**
- Under the constant sequence λ_t = ℓ* − f(ℓ*), the point ℓ* is fixed and the k-step map has derivative f′(ℓ*)^k there, of absolute value τ^k. So τ^k is the exact worst-case Lipschitz constant of the k-step map, and no bound C·ρ^k with ρ < τ holds for all sequences and starts. Data can slow forgetting from the chain's own rate |λ₂| to τ and no further.
- Take p00 = 1, p01 = 0, and p10, p11 in (0, 1). Then f(ℓ) = ℓ + log p11 − log(1 + p10·e^ℓ) and f′(ℓ) = 1/(1 + p10·e^ℓ), which tends to 1 as ℓ → −∞. For every k and every ε > 0 there are two starts and one observation sequence after which the two posterior probabilities σ(ℓ_k) differ by at least 1 − ε. So S24 needs all four transition probabilities positive.

**S26. Lookahead obeys the same two constants.**
- *Conditioning.* The posterior log-odds of X_t given observations 1, …, t + L equal ℓ_t + b_t, where b_{t+L} = 0 and b_s = h(b_{s+1} + λ_{s+1}) for t ≤ s < t + L. State it with path weights as in S24.
- For L ≥ 1, b_t lies in the range interval of h from S23, between log(p10/p00) and log(p11/p01). Lookahead of any length changes the filtered log-odds by an amount in that interval. For Figure 14.6's chain the interval runs from about −0.642 to about 2.303.
- For 1 ≤ L ≤ L′ and every observation sequence, the backward terms for L and for L′ differ by at most Δ·τ^(L−1). The value of waiting beyond L steps decays at the rate at which the past is forgotten.
- The mirror of S25's first bullet holds with h and m*.

**S27. The scalar linear-Gaussian chain: one constant for both.** Conventions: x_{t+1} = a·x_t + w_t and y_t = x_t + v_t, with independent centred Gaussian noises of variances q > 0 and r > 0, and a any real number.
- *Steady state.* The equation Π = a²·Π·r/(Π + r) + q has exactly one positive root Π. Put K = Π/(Π + r), P = (1 − K)·Π and C = a·(1 − K). Π is the predicted variance, P the filtered variance, K the gain.
- *One constant.* a·P/Π = a·r/(Π + r) = C. The left side is the smoother's backward gain; C is the filter's coefficient on its own previous estimate. Also C² = (1 − q/Π)·(1 − K), so |C| < 1 for every a, including |a| ≥ 1.
- *The posterior covariance.* For n ≥ 0 let J be the symmetric tridiagonal matrix on indices 0, …, n with J_tt = 1/r + (1/Π if t = 0, else 1/q) + (a²/q if t < n, else 0) and J_{t,t+1} = −a/q. It is the precision of x_0, …, x_n given y_0, …, y_n when x_0 has prior variance Π, the scalar case of (8.8)–(8.9). Then J is invertible and
  (J⁻¹)_{s,t} = C^|t−s| · S_{n−max(s,t)}, with S_L = P − (Π − P)·Σ_{j=1..L} C^(2j).
- *Reading.* S_L is the variance of a state after L steps of lookahead. The L-th step buys exactly C^(2L)·(Π − P). The limit is S_∞ = P − C²·(Π − P)/(1 − C²), and S_L − S_∞ = C^(2(L+1))·(Π − P)/(1 − C²). The last column gives P·C^k between the present state and the state k steps back, so an observation k steps old has weight K·C^k in the present estimate. Past and future enter through powers of the same C.
- *The Gaussian form,* if Mathlib's Gaussian conditioning makes it workable: J⁻¹ is the conditional covariance in the model above. Otherwise the matrix identity is the statement and the reading stays prose.
- *Edges.* At q = 0 the equation has no positive root when |a| ≤ 1; when |a| > 1 the root is r·(a² − 1) and C = 1/a. For a ≠ 0, |C| < |a|: here data only shortens memory, while in S23 data can lengthen it up to τ. Put that contrast in the report's methods.

## Scope and order

- **Order:** S23, S24, S25, S26, then S27. S23–S26 are one chain. S27 is independent of them. All five are required.
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability and give an instance that meets it. Rational instances for the chain: p00 = p11 = 4/5 gives τ = 3/5 = λ₂; p00 = 9/25 and p11 = 25/169 give τ = 11/21 against |λ₂| = 2079/4225.
- **Placement** in the harness's stages as before; name modules by what they state.
- **For a later brief:** chains with more than two states (Birkhoff's coefficient with Δ the projective diameter of the transition matrix), vector states in S27, forecasts of the next observation as a mixture over the state, and every claim about transition probabilities fitted to recordings.
- **Left alone:** `src/`, `tests/`, `docs/`.

## Done

- S23–S27 proved without `sorry`, each with its witness, or returned with a counterexample and the corrected form proved.
- A report appended to this brief: per statement, the module, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proofs concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads.
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.
