# Slice 1 — a held-back spectral band on a new conversation

**Claim to prove.** Fix a predictor fitted on separate training conversations, including its posterior draws and preprocessing. Let G calibration conversations and one new conversation be exchangeable conditional on that fit. Their lengths and contents travel together under permutations. Take conversations with at least one evaluated turn. For each turn apply the same masking rule to obtain visible features X and a held-back vector Y on a fixed nonempty finite bin set. The predictor sees X. The waveform supplies Y for scoring. If masks or turn choices are random, include their independent, identically generated marks in the exchangeable units.

1. **Define acceptance in physical units.** For a turn use the nonconformity score s = max over bins b of |Yᵦ − mᵦ(X)| / aᵦ(X), with every fitted scale strictly positive. Prove s ≤ q exactly when every bin falls in the closed band mᵦ(X) ± q aᵦ(X). The repository ranks larger conformity scores as better, so apply its rule to −s. Prove the calibration-only order statistic agrees with that rule at the observed candidate, including ties. With k = floor(α(G+1)), k = 0 accepts the full space. For k > 0 the nonconformity threshold is calibration order statistic G+1−k, counted from one.
2. **Lift the rank theorem to the sampling law.** Show that per-unit scoring commutes with permuting whole conversations. For real-valued features, integrate the pointwise finite-permutation average in `coverage_orderings` under an invariant probability measure, assuming measurable scores and acceptance events. A fixed training fit suffices first. Allow a random frozen fit by joint invariance when the permutation fixes the fit. The existing `split_coverage` supplies the finite-alphabet check. The conclusion for the new unit is acceptance with probability at least 1−k/(G+1).
3. **Identify the covered event.** A maximum over turns gives a band covering every evaluated turn and bin of the new conversation simultaneously. A uniformly drawn turn per conversation gives simultaneous bin coverage for that sampled turn. Allow arbitrary dependence among turns. For a new-speaker application, identify the speaker-level object that must travel under permutations, including the treatment of recordings shared by speakers.
4. **Refute frame-level calibration by duplication.** Independently draw one fair bit per conversation and repeat it as the nonconformity score on all 20 frames. Treat one conversation's frames as 20 calibration units at α = 0.05. Derive a failure probability of 1/4 on a new independent conversation. With the proper G = 1 group rank the set is the whole space. Also recover G = 19 as the first count allowing an exclusion at that level.

**Acceptance.** Verify band membership, the measurable-law lift, both group events and the exact finite witness. Name the training and masking protocol in the resulting coverage statement. The existing density-grid group implementation supplies the group semantics. The proposed continuous spectral band has its own observable.

[Existing Lean ranks](../../../../../lean/Enthymemata/ConformalValidity.lean) · [Group score definitions](../../../../../src/maths/regression/conformal/GroupConformal.cs) · [Conformal Bayesian Computation](https://arxiv.org/abs/2106.06137v2) · [Multivariate functional bands](https://arxiv.org/abs/2106.01792v1) · [Hierarchical data](https://arxiv.org/abs/2306.06342v4)

## Report (Lean chip, 2026-11-23)

All four parts are proved without `sorry`, each with a witness. No posing was false.

**Module.** `lean/Enthymemata/TimeFrequency/ConversationBand.lean`, namespace `TimeFrequency.ConformalAudio`. It imports `CrossingResolution` (history slice 7) for `band_iff` and `iid_invariant`, and through it `ConformalValidity`. The TimeFrequency barrel imports it. It also holds the invariant-law averaging lift that slices 3, 4 and 5 import.

**Checks.** All 16 results print `[propext, Classical.choice, Quot.sound]` or a subset of it. The module builds with 0 warnings, and meta-CI marks it `PROOF-CLOSED`.

### Per part
- **Part 1, acceptance in physical units.**
  - `binScore` is s = max_b |Y_b − m_b(X)|/a_b(X) over a nonempty finite bin set.
  - `binScore_le_iff`: with every fitted scale positive, s ≤ q exactly when every bin lies in the closed band m_b(X) ± q·a_b(X).
  - `orderStat D r i` is the calibration order statistic i, counted from one, with ties repeated: the least calibration score with at least i calibration scores at most it. It is defined from the calibration scores alone.
  - `le_orderStat_iff`: x ≤ orderStat i exactly when fewer than i calibration scores lie strictly below x.
  - `accepts_iff_orderStat`: the repository's rule, applied to −s with calibration units D and the new unit t ∉ D, accepts t exactly when s(t) ≤ orderStat (G + 1 − k). Ties count for t, as in `Conformal.Accepts`. Here k ≤ G = |D|, which k = ⌊α(G + 1)⌋ meets for α < 1.
  - `accepts_zero`: at k = 0 every candidate is accepted, the full space. The order statistic G + 1 does not exist there.
  - With `binScore_le_iff`, the accepted set is the closed band of radius orderStat (G + 1 − k), in contrast units.
- **The general lift.** One lift serves slices 1, 3, 4 and 5.
  - `card_mul_integral_orbit`: for any finite family of measurable maps φ_σ, each preserving the law μ, and any integrable g, |Pm|·∫g dμ = ∫ Σ_σ g∘φ_σ dμ.
  - `integral_le_mul_of_orbit`: if Σ_σ g(φ_σ x) ≤ c·Σ_σ h(φ_σ x) at every point, then ∫g ≤ c·∫h. Slice 3 uses this form, with h the test unit's density ratio.
  - `integral_le_of_orbit` and `le_integral_of_orbit` are the cases with h = 1 under a probability law. Slice 4 uses the upper bound, and slice 1's coverage uses the lower bound.
  - Slice 5 uses `card_mul_integral_orbit` directly, since its orbit sum is exactly 1.
  - The maps are general. Here they permute the units and hold the fit. In slices 3, 4 and 5 they permute the units.
  - The hypothesis is integrability, not boundedness, because slice 3's density ratio can be unbounded.
- **Part 2, the lift to the sampling law.**
  - `coverage_law_fit` takes a probability law on (fit, data set) invariant under every permutation of the units of C that holds the fit, a score equivariant for every fit, and a measurable acceptance event. The new unit is then accepted with probability at least 1 − k/|C|.
  - Per-unit scoring commutes with permuting whole conversations: a score read unit by unit from the fit, like `binScore`, is equivariant (`Conformal.splitScore_equivariant`).
  - A fixed fit is the case of a point-mass fit law. History slice 7's `coverage_law_invariant` is the version without a fit.
  - As the brief allows, measurability of the scores and of the acceptance event is a hypothesis.
  - The finite-alphabet check is the existing `Conformal.split_coverage`. Here the fit and the units range over measurable spaces with real-valued features.
  - `fit_iid_invariant` and `coverage_fit_iid` show the hypothesis is satisfiable with something random: a fit drawn from any law, independent of conversations drawn i.i.d. from any law. History slice 7's `band_coverage_uniform` is a concrete instance with uniform contrasts.
- **Part 3, the covered events.**
  - `simultaneous_iff`: when the conversation's score is the maximum of `binScore` over its evaluated turns, acceptance means every evaluated turn has every bin in its band, simultaneously.
  - With a uniformly drawn turn, the drawn index is a mark carried inside the unit, independent and identically generated. The score is that turn's `binScore`, and acceptance means all bins of the sampled turn are in band (`binScore_le_iff`).
  - Exchangeability is only across conversations. Nothing is assumed about the dependence among turns, so the guarantee allows arbitrary dependence.
  - For a new-speaker application, the object that must travel under permutations is the speaker: all of that speaker's recordings together, as one unit. A recording shared by two speakers ties their units together. Either both go to the same side of the split, or the shared recordings are removed, or the speakers are not exchangeable units.
- **Part 4, frame-level calibration refuted by duplication.**
  - `dupScore` puts the calibration conversation's fair bit on all 20 of its frames and the new conversation's independent fair bit on the test frame. The bits are nonconformity scores, negated for the repository's rule.
  - At α = 0.05 and 21 frame units, k = ⌊0.05·21⌋ = 1.
  - `dup_rank` and `dup_accepts_iff`: the test frame is refused exactly when the calibration bit is 0 and the new bit is 1, and every tie favours acceptance.
  - `dup_failure`: under the uniform law on the two bits, the failure probability is 1/4. The frame-level rank bound would promise 1/21.
  - `group_whole_space`: with the proper group rank and G = 1 calibration conversation, k = ⌊0.05·2⌋ = 0, and the set is the whole space.
  - `first_exclusion`: ⌊0.05(G + 1)⌋ = 0 for G < 19 and 1 at G = 19, so G = 19 is the first count allowing an exclusion.
- **The coverage statement.** It is conditional on the frozen training fit and on the masking rule, the turn selection and the inference budget, all fixed before calibration and applied identically to every unit. Random masks or turn choices are independent, identically generated marks inside each unit.
- **Trivial cases.**
  - At k = 0 the set is the full space.
  - With one group, the set is the whole space at 95%.
  - When all scores are tied, every unit has rank |C|, so the rule accepts for every k < |C|.
  - The duplication witness is itself the all-tied case for the 20 calibration frames.

### Methods

**Band and order statistic.**
- A maximum is at most q exactly when each term is, and |y − m|/a ≤ q is y ∈ [m − qa, m + qa] for a > 0.
- For the rule, the rank of the new unit under −s, itself included, is 1 + #{calibration j : r_j ≥ r_t}. So acceptance at level k is #{j : r_j ≥ r_t} ≥ k, equivalently #{j : r_j < r_t} ≤ G − k.
- The order statistic i is the least calibration value v with #{r ≤ v} ≥ i. If x ≤ v, fewer than i scores lie below x: otherwise the largest score below x would be a smaller candidate. Conversely, if v < x, then {r ≤ v} ⊆ {r < x}, so at least i scores lie below x.
- With i = G + 1 − k the two conditions coincide.

**The lift.**
- For each map φ_σ, invariance moves the integral: ∫ g∘φ_σ dμ = ∫ g d(φ_σ)_*μ = ∫ g dμ. Integrability carries over the same way.
- Summing over the family gives |Pm|·∫g = ∫ Σ_σ g∘φ_σ.
- A pointwise inequality between orbit sums integrates to the inequality between expectations, and dividing by |Pm| > 0 finishes.
- For coverage, g is the acceptance indicator and φ_σ(w, z) = (w, z ∘ σ), which holds the fit. The orbit sum is the number of reorderings under which the test unit is accepted.
- `Conformal.coverage_orderings` bounds that number below by |perms|·(1 − k/|C|) at every data set and every fit, ties included.
- The i.i.d. witness: the preimage of a box under z ↦ z ∘ σ is the box with its sides permuted, and the product of the fit law with a permutation-invariant law is invariant under the map that holds the fit.

**Duplication.**
- When the calibration bit is 0 and the new bit is 1, the test frame is strictly stranger than all 20 calibration frames. Its rank is 1, and 1 ≤ k = 1 refuses it.
- In the other three cases it ties with all of them or is less strange, its rank is 21, and it is accepted.
- The refusal event has probability 1/4 under fair independent bits.
- The frames of one conversation are not exchangeable with a new conversation's frame, since they share one bit, so the rank guarantee does not apply to them. With conversations as the units, G = 1 gives k = 0, and no exclusion is possible below G = 19.
