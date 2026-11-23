# Slice 5 — an anytime alarm on a stream of conversation scores

**Null and claim.** Under the null, successive whole conversations follow an exchangeable law at every finite horizon, conditional on the frozen training fit. Use one prespecified score per conversation. Speaker alternation, dependence among its turns and its length are part of the conversation being scored. For a run starting at capital one, prove that the probability of ever crossing 1/δ is at most δ, for 0 < δ < 1.

1. At each prefix prove equivariance of the scorer under permutations of its conversations. The held-back-view score from [slice 1](01-conversation-band-brief.md) with a fixed aggregation is a concrete instance. Specify the order of scores and the randomization at ties. Apply `seqRank_uniform` by invariant-law averaging, or `seqRank_law` for finite observations. Derive the joint law of the sequential randomized ranks at every horizon, including all-tied scores.
2. At step t, counting from one, a randomized rank Rₜ lies in {1,…,t}. With independent uniform jitters Uₜ, also independent of the ranks, let pₜ = (Rₜ−1+Uₜ)/t. Prove the product-uniform law for each prefix. Show measurability and verify the exact finite-dimensional law required by `ville`. For measurable nonnegative bets selected using past p-values, with each bet's integral at most one, deduce the anytime bound. State the initial capital, threshold and single-run scope.
3. Exhibit a failure if only marginal uniformity is checked. Let every pₜ be the same uniform U and bet twice with f(p) = 2·1{p ≤ 1/2}. Each reported p-value is uniform and the bet integrates to one. Prove that capital reaches four with probability 1/2, exceeding the claimed 1/4 bound. Thus the product-law step does real work.

**Acceptance.** Verify the end-to-end null guarantee from the scored observations, the all-ties case and the dependent-p-value counterexample. The alarm tests the chosen null. Power against a new microphone, a speaker change or another specified alternative is a separate question.

[Sequential ranks and Ville's inequality](../../../../../lean/Enthymemata/ConformalValidity.lean) · [Runtime betting and alarm contract](../../../../../src/maths/regression/conformal/ConformalTestMartingale.cs) · [Conformal test martingales for change-point detection](https://arxiv.org/abs/2102.10439v1)

## Report (Lean chip, 2026-11-23)

All three parts are proved without `sorry`, each with a witness. No posing was false.

**Module.** `lean/Enthymemata/TimeFrequency/ConversationAlarm.lean`, namespace `TimeFrequency.ConformalAudio`. It imports `ConversationBand` (slice 1) for the averaging lift. It also imports `ContinuationForecast` (history slice 6) for `unif`, `unif_real_affine` and `unif_real_Iic`, and through it `ConformalValidity` for `seqRank_uniform`, `tieRankProb`, `capital` and `ville`. The TimeFrequency barrel imports it.

**Checks.** All 13 results print `[propext, Classical.choice, Quot.sound]`. The module builds with 0 warnings, and meta-CI marks it `PROOF-CLOSED`.

### Per part
- **Order and ties.**
  - A conversation's rank among the first m counts from the lowest score. It is the number of earlier conversations scoring strictly below it, plus a uniform draw among those tied with it, itself included (`Conformal.tieRankProb`).
  - To alarm on large nonconformity, feed the negated score.
  - In `seqRankProb` the rank sequence is listed newest first.
- **Part 1, the joint law of the ranks.**
  - `heldBack_equivariant`: a frozen fit read conversation by conversation is equivariant at every prefix, whatever fixed aggregation turns a conversation's turns into its one score. Slice 1's held-back-view score is one such score.
  - `seqRank_law_invariant`: under a law on n conversations invariant under every permutation, with the scorer equivariant at every prefix, each rank sequence the conversations can produce has probability 1/n!.
  - It is slice 1's `card_mul_integral_orbit` applied to `seqRank_uniform`, whose orbit sum is exactly 1 at every data set. Measurability of the rank probability is a hypothesis. The finite-alphabet case is the existing `seqRank_law`.
  - `seqRank_witness`: conversations drawn as i.i.d. fair coins, scored by a frozen fit that reads the coin, meet every premise. Ties are frequent there, so the tie draw is exercised under a law that is not a point mass.
  - `seqRankProb_invalid`: every other sequence has probability 0.
  - `inv_factorial_eq_prod`: 1/n! = ∏_{m ≤ n} 1/m. So the ranks are independent, the m-th uniform on {1, …, m}.
  - `seqRankProb_allTied`: when every score is tied, the tie draw alone gives each valid sequence probability 1/n!, on every data set.
  - `pi_rankLaw_real_singleton`: the product of the uniform rank laws `rankLaw` gives each valid sequence, in time order, the same 1/n!. Part 1's law is therefore the product law that part 2 takes as its premise.
- **Part 2, the p-values and the alarm.**
  - `rankJitter_map`: let R be uniform on {1, …, m} and U an independent uniform on [0, 1]. Then (R − 1 + U)/m is uniform.
  - `pvalue_joint_uniform` has three premises: every prefix of the ranks has the product law of part 1, every prefix of the jitters is i.i.d. uniform, and the two prefixes are independent. Under them, every prefix (p₁, …, pₙ) has the product uniform law. That is the exact finite-dimensional law `Conformal.ville` requires.
  - `measurable_pval`: each pₜ is measurable.
  - `alarm_ville` concerns a single run starting from capital one (`capital f 0 = 1`). The bets are measurable and nonnegative, each is chosen from the past p-values, and each integrates to at most one against the uniform law. Under these conditions the capital ever reaches 1/δ with probability at most δ, for every δ > 0, so in particular for 0 < δ < 1.
  - `alarm_witness`: ranks drawn independently from the rank laws, jitters i.i.d. uniform, and the two sequences independent meet every premise. The space is the product of two infinite products.
  - The end-to-end chain:
    1. The exchangeable null and the equivariant scorer give part 1's rank law.
    2. That law is the product law (`pi_rankLaw_real_singleton`).
    3. With independent jitters, the p-values have the product uniform law (`pvalue_joint_uniform`).
    4. Ville's inequality gives the anytime bound (`alarm_ville`).
  - Steps 1 to 2 are connected at the level of laws. Part 2's theorem takes the rank process's law as its premise. It does not build the tie draws as random variables on the data's sample space.
- **Part 3, marginal uniformity is not enough.**
  - `repeated_pvalue`: every pₜ is the same uniform U, and two bets f(p) = 2·1{p ≤ 1/2} are followed by no bet.
  - Each reported p-value is uniform, and each bet integrates to one.
  - The capital after two steps is 4·1{U ≤ 1/2}, so it reaches 4 with probability 1/2, which exceeds 1/4.
  - `repeated_not_joint`: the joint-law premise fails at some horizon. Otherwise `Conformal.ville` would bound that probability by 1/4. The product-law step does real work.
- **Scope.**
  - The alarm tests the chosen null.
  - Power against a new microphone, a speaker change or another alternative is a separate question.
- **Trivial cases.**
  - At n = 0 the empty sequence has probability 1 = 1/0!.
  - At the first step the rank is 1, and p₁ = U₁ is uniform.
  - All-tied scores are `seqRankProb_allTied`.
  - At δ ≥ 1 the bound is vacuous.

### Methods

**Ranks.**
- `seqRank_uniform` states that, at every data set, the probabilities of a valid rank sequence over all orderings sum to 1.
- Invariance moves each reordered expectation back to the original one (the lift), so n!·𝔼[seqRankProb] = 1.
- The probability is in [0, 1]: it is nonnegative, and it is at most its orbit sum, which is 1.
- An invalid sequence has a first entry outside [1, m], where the tie probability vanishes, or an invalid tail.
- With all scores tied, the strictly-below count is 0 and the at-most count is m, so each step contributes 1/m.

**One step.**
- P((R − 1 + U)/m ≤ x) = (1/m) Σ_{j<m} P(U ≤ mx − j) = (1/m) Σ_{j<m} clamp(mx − j).
- Clamps add along the unit split of [0, m] (`Conformal.clamp_add` by induction), so the sum is max(0, min(m, mx)) = m·clamp(x).
- The law is then the uniform law, since two probability laws on ℝ with the same distribution function agree.

**The prefix law.**
- Independence makes the joint law of the rank prefix and the jitter prefix a product.
- The measure-preserving rearrangement (Fin n → ℕ) × (Fin n → ℝ) ≅ Fin n → ℕ × ℝ turns it into the product over steps of (rank law ⊗ uniform).
- Applying the step map coordinatewise gives the product of the step laws, each uniform.

**The counterexample.**
- With pₜ = U for every t, the capital is 1, then 2·1{U ≤ ½}, then 4·1{U ≤ ½}, and it stays there.
- The event of ever reaching 4 is {U ≤ ½}.

## Report addendum (Lean chip, 2026-11-23): the join on one sample space

The returned piece is closed. The end-to-end guarantee now runs from the scored observations on one sample space. It replaces the law-level join described under part 2 of the report above.

**Module.** `lean/Enthymemata/TimeFrequency/AlarmFromScores.lean`, namespace `TimeFrequency.ConformalAudio`. It imports `ConversationAlarm`, and Mathlib's floor measurability. The TimeFrequency barrel imports it.

**Checks.** All 7 results print `[propext, Classical.choice, Quot.sound]`. The TimeFrequency build has 0 warnings, and meta-CI marks the module `PROOF-CLOSED`.

### What is proved
- **The space.** `scoreSpace μX` is the product law of three sequences: the conversations, with law μX; the tie uniforms θ, i.i.d. uniform on [0, 1]; and the jitters u, i.i.d. uniform on [0, 1].
  - `Exchangeable μX`: every finite prefix law of the conversations is invariant under every permutation.
  - The theorems are stated on this canonical product space.
- **The rank.** `seqRank S x θ i` is conversation i's randomized rank among the first i + 1.
  - It reads the scores of those conversations, newest first, as `seqRankProb` lists them.
  - It is the number scoring strictly below plus `tieDraw T (θ i)`, where T is the number of conversations tied with it, itself included.
  - `tieDraw T t = min T (⌊tT⌋ + 1)`.
- **Realising the tie probability.**
  - `unif_tieDraw_eq`: the draw is uniform on {1, …, T}.
  - `unif_rank_step`: the rank takes the value r with probability `Conformal.tieRankProb`.
  - `tie_prefix`: given the conversations, the first n ranks equal r with probability `seqRankProb S n` (newest-first prefix) (newest-first ranks). The tie uniforms are independent across steps.
- **The joined rank law.** `seqRank_prefix_law` assumes three things: the conversations are exchangeable; the scorer is equivariant at every prefix; and the scorer is measurable as a map to the scores, with real scores.
  - Under them, every prefix of the ranks has the product law of `rankLaw`.
  - The proof goes through `seqRank_law_invariant` and `pi_rankLaw_real_singleton`.
  - Rank vectors outside the valid range have probability zero on both sides.
- **The alarm.** `alarm_from_scores` concerns the process pₜ = (Rₜ − 1 + Uₜ)/t on that space.
  - The run starts from capital one. Each bet is measurable, nonnegative, chosen from the past p-values, and integrates to at most one against the uniform law.
  - Under these conditions the capital ever reaches 1/δ with probability at most δ.
  - The proof feeds `alarm_ville` the three premises it needs. The rank law is `seqRank_prefix_law`. The jitters' prefix law is i.i.d. uniform. Independence holds because the ranks read the conversations and tie uniforms, and the jitters are a separate factor.
- **The i.i.d. witness.**
  - `iid_exchangeable`: i.i.d. conversations from any law are exchangeable.
  - `alarm_iid`: such conversations, scored by a measurable frozen fit (any aggregation into one real score), meet every premise. The bound then holds outright.
- **Trivial cases.**
  - At n = 0 both prefix laws are the point mass on the empty vector.
  - When every score is tied, T = i + 1 and the rank is the tie draw alone.
  - At δ ≥ 1 the bound is vacuous.

### Methods

**The tie draw.**
- For 0 < k < T, {tieDraw T t ≤ k} = {t < k/T}. That holds because ⌊tT⌋ < k exactly when tT < k, for k ≠ 0.
- The set is empty at k = 0 and everything at k = T. Under the uniform law it therefore has mass k/T.
- Differencing consecutive levels gives 1/T for each k in {1, …, T}.
- Shifting by the strictly-below count a gives mass 1/T on (a, a + T]. Here a + T is the at-most count, which exceeds a because the unit ties with itself. That interval is exactly the support of `tieRankProb`.

**Given the conversations.**
- The event that the first n ranks equal r is a cylinder in θ: the i-th condition reads only θᵢ.
- The infinite product of uniforms gives it the product of the step masses.
- That product is `seqRankProb` read along the newest-first prefix, because dropping the newest conversation from the newest-first prefix of n + 1 leaves the newest-first prefix of n.

**Integrating out the conversations.**
- By Fubini on the product with the tie uniforms, the joint mass is ∫ seqRankProb(newest-first prefix) dμX.
- The newest-first prefix is the time-ordered prefix composed with `Fin.revPerm`. Exchangeability makes its law the prefix law.
- `seqRank_law_invariant` gives 1/n! for valid sequences, and `seqRankProb_invalid` gives 0 otherwise.
- The product of the rank laws gives the same values on singletons, and laws on the countable space of rank vectors agree when they agree on singletons.

**Measurability.**
- A rank is a function of the finitely many comparisons among measurable real scores, so it is a measurable map to a finite space.
- The tie draw is a floor composed with measurable maps.
- The step map is measurable on the countable rank pair times ℝ.
