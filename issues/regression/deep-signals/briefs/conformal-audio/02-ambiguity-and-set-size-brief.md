# Slice 2 — the size of a valid set when short windows lose a sign

**Question.** At fixed observable, units, nominal coverage and sampling protocol, how much precision can an extra view buy? Use [slice 1](01-conversation-band-brief.md) for the meaning of marginal coverage. The following lower bound applies to every predictor with that coverage.

1. Give the real waveforms (1,0,1) and (1,0,−1) equal probability. Use `gap_witness` and the rectangular DC convention to verify that all singleton magnitudes and both powers of every adjacent two-sample frame agree, while the three-sample DC targets are 4 and 0. Retain unnormalized powers in both experiments.
2. A prediction set C may depend on the short views, independent calibration data and independent algorithmic randomness. Prove that the new fair sign remains independent of the two membership indicators. By expanding the two cases, show P(Y ∈ C) = E[card(C ∩ {0,4})]/2. Hence 1−α marginal coverage requires at least 2(1−α) accepted target values on average. At 95% this is 1.9. Use counting measure on the two target values, even when C is an interval.
3. Show sharpness. At 95%, return both values with probability 0.9 and a singleton otherwise, using independent randomness. Check size and coverage exactly. Then keep the same target and give the predictor one other observable that distinguishes the signs. For example, verify the unnormalized frequency-one power of the three-point DFT is 1 on (1,0,1) and 3 on (1,0,−1). The DC target can then be predicted by a singleton with probability one. It remains held back.

**Acceptance.** Verify the lower bound, its attainment and the singleton control with the extra measured bin. State the independence premise and the reference measure. This is a two-point sharpness result. The separate `hoff_cb1_expectedSize_le` theorem uses its own hypothesis comparing coverage across orderings.

[Finite DFT and gap proof](../../../../../lean/Enthymemata/TimeFrequency/TwoSampleRecovery.lean) · [Existing expected-size theorem](../../../../../lean/Enthymemata/ConformalValidity.lean)

## Report (Lean chip, 2026-11-23)

All three parts are proved without `sorry`, each with a witness. No posing was false.

**Module.** `lean/Enthymemata/TimeFrequency/AmbiguitySetSize.lean`, namespace `TimeFrequency.ConformalAudio`. It imports `TwoSampleRecovery` for `framePower`, `gap_witness` and `SameTwoSampleViews`, and `CrossingResolution` for `bern`. The TimeFrequency barrel imports it.

**Checks.** All 9 results print `[propext, Classical.choice, Quot.sound]`. The module builds with 0 warnings, and meta-CI marks it `PROOF-CLOSED`.

### Per part
- **Part 1, the colliding pair.**
  - `wave s` is (1, 0, 1) on the plus sign and (1, 0, −1) on the minus sign.
  - `waveform_pair`: the pair satisfies `SameTwoSampleViews`, through `gap_witness 1 1`: every singleton magnitude agrees, and both powers of every adjacent two-sample frame agree.
  - The held-back target is the unnormalized rectangular DC power, `dcTarget s = framePower (wave s) 0 = (Σ xⱼ)²`. It is 4 on the plus sign and 0 on the minus sign.
  - `shortView` packs everything the short windows see: the singleton magnitudes and the two powers of both adjacent frames. `shortView_eq`: the two waveforms give the same short view.
- **Part 2, the lower bound.**
  - The independence premise: C = F(short view, ω′), where ω′ carries the calibration data and the algorithmic randomness. The law is the fair sign times any law of ω′.
  - `membership_factor`: because the short views agree, the indicators 1{0 ∈ C} and 1{4 ∈ C} are functions of ω′ alone.
  - `sign_indep_membership`: the fair sign is independent of the pair of indicators.
  - `coverage_eq_half_count`: on any probability space, let S be a fair sign independent of the two measurable membership indicators, and Y = 4 if S, else 0. Then P(Y ∈ C) = 𝔼[#(C ∩ {0, 4})]/2.
  - `twoCount` counts with counting measure on the two target values. C can be any set, intervals included.
  - `short_view_coverage` assembles the two results on the product space.
  - `count_lower_bound`: coverage 1 − α forces 𝔼# ≥ 2(1 − α). At 95% that is 1.9.
- **Part 3, sharpness and the extra view.**
  - `mixture_sharp`: a fair sign times an independent coin with mean 0.9. The set is {0, 4} on heads and {4} on tails.
  - The expected count is 1 + 0.9 = 1.9.
  - Coverage is 1/2 + (1/2)·0.9 = 0.95: the plus sign is always covered, and the minus sign only on heads.
  - `extra_view`: the unnormalized frequency-one power of the three-point DFT is 1 on (1, 0, 1) and 3 on (1, 0, −1).
  - Reading that bin, the singleton {4} or {0} covers the DC target with probability one. The DC target itself stays held back.
- **Scope.**
  - This is a two-point sharpness result.
  - The reference measure is counting measure on {0, 4}.
  - The premise is independence of the sign from C's randomness, given the short views.
  - `hoff_cb1_expectedSize_le` is separate and rests on its own hypothesis comparing coverage across orderings.
- **Trivial cases.**
  - At α = 0 the bound demands 𝔼# ≥ 2, so C holds both values almost surely.
  - At α = 1 it demands nothing.
  - The singleton in the mixture can be {0} instead, by symmetry.

### Methods

**Independence.**
- shortView(wave +) = shortView(wave −), so F(shortView(wave S), ω′) = F(shortView(wave +), ω′) at every point. The membership indicators therefore read only the ω′ coordinate.
- On a product space, measurable functions of different coordinates are independent (`indepFun_prod`).

**The count identity.**
- {Y ∈ C} is the disjoint union of {S = +, 4 ∈ C} and {S = −, 0 ∈ C}.
- Independence factors each piece, so P(Y ∈ C) = ½P(4 ∈ C) + ½P(0 ∈ C).
- That is ½𝔼[1{0 ∈ C} + 1{4 ∈ C}], half the expected count.

**The extra bin.**
- For (1, 0, c), the frequency-one DFT coefficient is X₁ = 1 + c·e^{−4πi/3}.
- With cos(4π/3) = −½ and sin²(4π/3) = ¾, |X₁|² = 1 − c + c².
- So |X₁|² = 1 at c = 1 and 3 at c = −1.
