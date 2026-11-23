# 7. At valid coverage, how often must a teacher admit both continuations?

Use two claims with different hypotheses. The first gives finite-sample marginal coverage for an observable acoustic contrast. The second constrains how informative *any* set with that coverage can be in the binary crossing law, including a set produced by the first construction.

1. Specialize the [conversation-band brief](../conformal-audio/01-conversation-band-brief.md) to one visibly selected crossing per exchangeable conversation, conditional on a separately frozen fit. Fix the mask, selection, inference budget and randomization protocol. For location \(\mu(I)\) and positive scale \(a(I)\), invert the score \(|Y-\mu(I)|/a(I)\) to obtain a band in contrast units. Use the existing split ranks and the group-level law lift specified in that brief. Include ties and the full-space case. If the lift is still open, record it as a shared dependency and discharge it once. The covered event is inclusion of the new conversation's selected contrast. A maximum score over crossings covers a different event. [Rank declarations](../../../../../lean/Enthymemata/ConformalValidity.lean) · [Conformal Bayesian computation](https://arxiv.org/abs/2106.06137)
2. For the signed binary witness let \(Y,R\in\{-1,1\}\) with \(R\) visible. Suppose \(\Pr(Y=R\mid\mathcal I)=q\) almost surely, \(1/2\le q\le1\), where \(\mathcal I\) includes **everything** used to form the set \(C\), including calibration data and randomization. Let \(b=\Pr(\{-1,1\}\subseteq C)\). Condition on \(\mathcal I\) to prove \(\Pr(Y\in C)\le q(1-b)+b\), allowing empty sets and intervals. For required coverage \(\gamma\) and \(q<1\), deduce \(b\ge\max(0,(\gamma-q)/(1-q))\). Prove sharpness by mixing the cue-favored singleton and both signs with independent randomness. Treat \(q=1\) directly.
3. At \(\gamma=9/10,\ q=13/25\), show \(b\ge19/24\), with equality attainable. Recover the fair-cue case \(q=1/2\) and the fully informative case. Compare with the earlier [fair hidden-sign size bound](../conformal-audio/02-ambiguity-and-set-size-brief.md). The optimal random mixture establishes a limit for all predictors. A particular conformal implementation can be more conservative.

**Acceptance.** State the coverage law and the information restriction separately. The bound measures the probability of admitting both signs, even for a continuous band. Show why marginal agreement alone is insufficient, for example by adding a visible feature that reveals which cues are wrong while preserving the same overall agreement.

## Report (Lean chip, 2026-11-23)

All three parts are proved without `sorry`. Conformal-audio slice 1's group-level law lift is discharged here once, as `coverage_law_invariant`, a shared dependency. No posing was false.

**Module.** `lean/Enthymemata/TimeFrequency/CrossingResolution.lean`, namespace `TimeFrequency.Crossing`. It imports `ConformalValidity` for the rank machinery (`Conformal.Accepts`, `Conformal.permsOn`, `Conformal.Equivariant`, `Conformal.coverage_orderings`). The TimeFrequency barrel imports it.

**Checks.** Every closed result prints `[propext, Classical.choice, Quot.sound]` (13 results, three of them added after review). The module builds without a warning from the committed sources, and meta-CI marks it `PROOF-CLOSED`.

### Per part
- **The coverage law and the information restriction, separately.**
  - Part 1's claim rests on exchangeability of the units given a frozen fit: the law of whole data sets is invariant under permutations of the units.
  - Part 2's claim rests on calibration given everything used to form the set: P(Y = R | W) = q, with the cue and the set functions of W.
  - The two hypotheses are independent of each other. A set built by part 1 satisfies part 2's bound whenever its whole construction (calibration data, randomization) is inside W.
- **Part 1.**
  - `coverage_law_invariant` is the lift, discharged once. It assumes a probability law on data sets ι → Z, invariant under every permutation of the units of C, and a measurable acceptance event. Then an equivariant score accepts the test unit with probability at least 1 − k/|C|. A random frozen fit enters as part of the unit data or of the law, held fixed by the permutations.
  - `bandScore` is −|Y − μ(I)|/a(I), read unit by unit from a frozen fit with a > 0. The repository ranks larger scores as better, so the nonconformity enters negated.
  - `band_iff` inverts the score: |Y − μ|/a ≤ q exactly when Y ∈ [μ − qa, μ + qa], in contrast units.
  - `band_accepts_iff` gives the rule with ties: more than k units of C, the new one included, have nonconformity at least the new one's.
  - `band_accepts_zero`: k = 0 accepts everything, the full-space case.
  - `band_coverage`: under exchangeability given the fit, P(the new conversation's selected contrast is accepted) ≥ 1 − k/|C|. Its hypotheses are measurable μ and a, a law invariant under permutations of conversations, and one visibly selected crossing per conversation with the mask, selection and randomization fixed as part of the unit.
  - Witnesses for the invariance hypothesis, added at the coordinating session's request:
    - `iid_invariant`: the product law of independent, identically distributed units is invariant under every permutation of the units. The preimage of a box under z ↦ z ∘ σ is the box with its sides permuted, and the product of the side measures does not change.
    - `band_coverage_iid` is therefore `band_coverage` for conversations drawn i.i.d. from any law.
    - `band_coverage_uniform` is a concrete instance whose law is not a point mass. There are three conversations, each with a contrast uniform on [0, 1], so P(Y ≤ 1/2) = 1/2. With fit μ = 0, a = 1 and k = 1, the band rule covers the third conversation's contrast with probability at least 2/3.
  - The covered event is inclusion of the new conversation's selected contrast. A maximum score over crossings would cover the event that every crossing is included, a different event.
  - **Not formalized here:** the restatement of the rule as "|Y − μ|/a ≤ the calibration order statistic G + 1 − k". The rule is used directly in its rank form, which is equivalent and counts ties the same way.
- **Part 2.**
  - `coverage_le_resolution` gives P(Y ∈ C) ≤ q(1 − b) + b, with b = P({−1, 1} ⊆ C), under these hypotheses:
    - Y, R ∈ {−1, 1}, with R visible;
    - W holds everything used to form C (calibration data, randomization), and R and C are functions of W;
    - P(Y = R | σ(W)) = q a.s. with 1/2 ≤ q ≤ 1;
    - C(w) is any subset of ℝ (empty sets and intervals included) whose membership of ±1 is measurable in w.
  - `resolution_lower_bound`: at coverage γ and q < 1, b ≥ max(0, (γ − q)/(1 − q)).
  - At q = 1, P(Y = R | W) = 1, so the cue singleton {R} covers with probability one at b = 0, and the bound gives no constraint.
  - `mixture_attains`: the cue-favoured singleton with probability 1 − β and both signs with probability β has coverage q(1 − β) + β, which equals γ at β = (γ − q)/(1 − q).
  - `mixture_witness` realizes the mixture as a law and shows the bound is attained. On Bool × Bool an agreement bit of mean q is independent of a coin of mean β. The information is the coin, the cue is +1, and the set is {1} on tails and {−1, 1} on heads. Then P(Y = R | coin) = q holds as a conditional expectation, the coverage is q(1 − β) + β, and b = β, so the hypotheses of `coverage_le_resolution` are met with equality.
- **Part 3.**
  - `resolution_numbers`: (9/10 − 13/25)/(1 − 13/25) = 19/24, attained by the mixture.
  - At q = 1/2 the bound is 2γ − 1, the fair-cue case. At q = 1 there is no constraint, the fully informative case.
  - Conformal-audio slice 2's fair hidden-sign bound, 𝔼|C ∩ {two values}| ≥ 2γ, is the same constraint read as size. With no empty sets 𝔼|C| = 1 + b, so it says b ≥ 2γ − 1, the q = 1/2 case here. The bound here extends it to an informative cue, 1/2 ≤ q ≤ 1.
  - The random mixture gives a limit for all predictors. A conformal band built in part 1 can be more conservative, since it need not randomize at the boundary.
- **Marginal agreement is insufficient.** `marginal_insufficient` takes a crossing whose cue agrees with probability q overall. A visible feature reveals whether the cue is right, and the set {Y} built from it covers with probability one while never admitting both signs. The conditional hypothesis given everything used to form the set is essential.
- **Trivial cases.**
  - At γ ≤ q the bound is b ≥ 0.
  - At q = 1 there is no constraint.
  - k = 0 gives the full space.
  - A one-unit C gives the bound 1 − k ≤ the probability, which is trivial for k ≥ 1.

### Methods

**The lift.**
- For each permutation σ of the units of C, invariance gives P(the reordered data set is accepted) = P(accepted).
- Averaging over the |permsOn C| permutations, P(accepted) equals the integral of the share of reorderings that accept.
- `coverage_orderings` bounds that share below by 1 − k/|C| at every data set, ties included, and integrating gives the bound.

**Part 2.**
- Let A and B record whether the cue's sign R and the other sign −R lie in C, and let e = 1{Y = R}. Since Y ∈ {R, −R}, 1{Y ∈ C} = A·e + B·(1 − e).
- A and B are functions of W, so the tower property and pulling out give 𝔼[A·e] = 𝔼[A·𝔼[e | W]] = q·𝔼[A], and likewise for B. Hence P(Y ∈ C) = 𝔼[qA + (1 − q)B].
- Pointwise, qA + (1 − q)B ≤ q(1 − AB) + AB, since q ≥ 1 − q. The four cases are 1 = 1, q ≤ q, 1 − q ≤ q and 0 ≤ q.
- Taking expectations, with b = 𝔼[AB], gives the bound. Solving for b gives the lower bound.
- Equality holds exactly when C always contains the cue's sign, so the mixture attains it.

**Insufficiency.** With W = 1{Y = R}, the set C = {R} if W else {−R} is a function of W and always contains Y, and it is never both signs. The marginal agreement P(Y = R) = q constrains nothing here, because P(Y = R | W) ∈ {0, 1}.
