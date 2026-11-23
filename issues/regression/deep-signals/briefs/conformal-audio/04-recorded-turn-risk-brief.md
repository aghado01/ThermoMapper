# Slice 4 — expected early-start loss on a recorded conversation

**Claim to prove.** Calibrate a threshold on held-out recordings. Bound the expected fraction of eligible turns where the proposed speaking start precedes the annotated completion in a new exchangeable conversation. The distribution averages over calibration and the new conversation, giving conversations equal weight. A recorded completion time is a fixed outcome in this experiment.

1. Fix an ordered finite grid of policies and an eligibility rule before calibration. For each eligible turn t define its reference completion eₜ and proposed start dₜ(λ), including an abstain value later than every completion. Require the proposed start to move weakly later as λ increases, and the last policy to abstain. Define L(c,λ) as the mean of 1{dₜ(λ) < eₜ} over a conversation's eligible turns. Set L = 0 for an empty eligible set and state that those conversations remain in the deployment population. Prove 0 ≤ L ≤ 1, antitonicity in λ, and zero loss at the last policy.
2. Specialize `crcRule` with B = 1. Its corrected calibration inequality at a threshold is (1 + sum of the G calibration losses)/(G+1) ≤ α. If no empirical threshold is feasible the rule takes the last policy. Use `crc_orderings` and the invariant-law averaging argument from [slice 1](01-conversation-band-brief.md) to prove E[L(new conversation, selected policy)] ≤ α. The deployed policy can use only the allowed observed prefix to decide when to start. Reference completions are used to score its recorded decisions.
3. Test the denominator. Give two eligible turns and two ordered policies. Under the first policy one start is early and the other on time. Under the second the early start remains and the on-time start becomes an abstention. Compute the eligible-turn loss at both policies and show that the early fraction among actual starts rises from 1/2 to 1. Include the all-abstain and empty-conversation cases.

**Acceptance.** Verify the loss properties, threshold rule, population expectation and denominator witness. State the time convention at equality and the sampling unit. A high-confidence assertion over calibration sets, a bound on each conversation, and the effect of speaking on a live partner's completion would each require a different argument.

[Conformal risk rule](../../../../../lean/Enthymemata/ConformalValidity.lean) · [Conformal Risk Control](https://arxiv.org/abs/2208.02814v4)

## Report (Lean chip, 2026-11-23)

All three parts are proved without `sorry`, each with a witness. No posing was false.

**Module.** `lean/Enthymemata/TimeFrequency/EarlyStartRisk.lean`, namespace `TimeFrequency.ConformalAudio`. It imports `ConversationBand` (slice 1) for the invariant-law averaging lift, and through it `ConformalValidity` for `crcRule` and `crc_orderings`. The TimeFrequency barrel imports it.

**Checks.** All 7 results print `[propext, Classical.choice, Quot.sound]`. The module builds with 0 warnings, and meta-CI marks it `PROOF-CLOSED`.

### Per part
- **Part 1, the loss.**
  - A `Conversation` holds its eligible turns (fixed before calibration), each turn's reference completion eₜ, and its proposed start dₜ(λ) on the policy grid λ = 0, …, K.
  - `earlyLoss` is the mean over eligible turns of 1{dₜ(λ) < eₜ}, and 0 on an empty eligible set.
  - Time convention: a start exactly at the completion is on time.
  - Conversations with no eligible turn stay in the deployment population with loss 0.
  - `earlyLoss_mem`: 0 ≤ L ≤ 1.
  - `earlyLoss_antitone`: with starts weakly later as λ increases, L is antitone in λ.
  - `earlyLoss_last`: when the last policy abstains later than every completion, its loss is 0.
  - `earlyLoss_is_loss` packages the three properties in `crcRule`'s form.
- **Part 2, the risk rule.**
  - `crc_expected_loss`: `crcRule` at B = 1 picks the first policy with (1 + Σ of the G calibration losses)/(G + 1) ≤ α, and the last policy when none qualifies.
  - The losses are in [0, 1], antitone and zero at the last policy, and α ≥ 0.
  - Under a law on the conversations invariant under their permutations, 𝔼[L(new conversation, selected policy)] ≤ α.
  - It is slice 1's lift `integral_le_of_orbit`, with the permutations of the conversations as the maps, applied to `crc_orderings`.
  - As in slice 1, measurability of the selected loss is a hypothesis.
  - `crc_witness`: conversations drawn i.i.d. from any law on a finite set of conversation types meet every premise.
  - The sampling unit is the conversation, with every conversation weighted equally. The expectation averages over calibration and the new conversation.
  - dₜ(λ) is the recorded decision of the deployed policy, which may use only the allowed observed prefix. The reference completion only scores that decision.
- **Part 3, the denominator.**
  - `denominator_witness` uses two eligible turns with completion 1, and abstention coded as start 2.
  - Under the first policy, turn 0 starts early (at 0) and turn 1 on time (at 1). Under the second, turn 0 is still early and turn 1 abstains.
  - The eligible-turn loss is 1/2 at both policies.
  - The early fraction among actual starts rises from 1/2 to 1.
  - The starts are monotone in λ.
  - If every eligible turn abstains, the loss is 0 and there are no starts, so `startFraction` is 0 by convention.
  - An empty conversation has loss 0.
- **Scope.**
  - This is an expectation bound.
  - A high-confidence bound over calibration sets, a bound on each conversation, and the effect of speaking on a live partner's completion would each need a different argument.
- **Trivial cases.**
  - At α ≥ 1 the bound is vacuous.
  - If no threshold is feasible, the rule falls back to the last policy, which has loss 0.

### Methods

**The loss.**
- The early set is a subset of the eligible set, so the mean is in [0, 1].
- If λ ≤ λ′ and starts are monotone, then {dₜ(λ′) < eₜ} ⊆ {dₜ(λ) < eₜ}, which gives antitonicity.
- An abstention later than every completion leaves the early set empty.

**The bound.**
- `crc_orderings` holds at every data set. Averaging over which unit plays the new conversation, the selected losses sum to at most α·|perms|. That is the CRC exchangeability argument, with the corrected inequality and the +1 for the unseen loss bounded by B = 1.
- The lift turns that pointwise bound into an expectation. Invariance makes each reordered expectation equal 𝔼[L(z_t, rule(z))], so |perms|·𝔼 ≤ α·|perms|.
- Integrability follows from the bound |L| ≤ 1.
