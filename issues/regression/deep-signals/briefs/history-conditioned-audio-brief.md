# When does recent audio resolve an ambiguous crossing?

Four proposed Lean slices, 2026-11-21. Two rising and falling spectral ridges meet at the same present observation. Can earlier sound tell a teacher which continuation to favor, how much weight to give it, and when to forget it? The deliverable is a prediction about a held-back acoustic measurement. The student may encode the relationship implicitly. Source names and a fixed number of output tracks are unnecessary.

| Order | Slice | What would settle it |
| --- | --- | --- |
| 1 | [Construct an observable crossing](history-conditioned-audio/01-observable-crossing-brief.md) | Two finite recordings agree sample for sample in the present and differ in a held-back band contrast. A causal rule derives the history edge from measured harmonic motion. An erased-cue control gives an exact ambiguity floor. |
| 2 | [Quantify the influence of history](history-conditioned-audio/02-harmonic-history-influence-brief.md) | On the graphs realized in slice 1, derive the signed prediction and its exact dependence on relative historical conductance. Identify what a label-invariant spectral summary discards. |
| 3 | [Find the break-even reliability](history-conditioned-audio/03-reliability-and-forgetting-brief.md) | Compute the sharp squared-loss gain over the present-only predictor. Exhibit both useful and harmful history, including a better-than-chance cue that receives too much weight. |
| 4 | [Compare heat-kernel prediction](history-conditioned-audio/04-heat-kernel-prediction-brief.md) | Derive the sign at every positive diffusion time for a positive history edge. Use one certified GP amplitude to compare clean and unreliable histories with the harmonic predictor on the same graph. |

**Execution order.** Start with 1. Slice 2 uses its observation-to-graph map. Slice 3 scores the prediction from 2. Slice 4 uses both the graph and the risk criterion. The remaining questions stay meaningful if a proposed equality fails. Record the corrected claim and which downstream hypotheses change.

**Prior results and scope.** The linked-profile result identifies acoustic profile pairs when same-source segment pairings are supplied. The predictive-information work quantifies information discarded by an encoder. Here the pairing is inferred from available sound, and we charge the predictor for an incorrect pairing. In degree zero the Schur-complement construction is established persistent-Laplacian theory. He et al. give a graph heat kernel for GP interpolation on a fixed estimated geometry. The research target here is the chain from a measured history to an anchored prediction and its risk. [Profile-pair result](wavelet-speakers/03-linked-context-profiles-brief.md#slice-3-result-and-proof-report) · [Predictive-information brief](predictive-information-in-audio-brief.md) · [Mémoli, Wan and Wang](https://arxiv.org/abs/2012.02808) · [He et al., local paper](../../abmrs-bamrs/papers/10.1093.jrsssb-qkaf057.md)

**Teacher and probe handoff.** Mapper overlaps and SPC co-membership are candidate sources of affinities on recordings. The first theorem sequence uses a fully specified acoustic rule so graph construction and prediction can be checked independently. Provide a probe with the present mask, the matched history pair, the erased-cue control, the measured response, and the analytic predictions in the units of each brief. Condition any real-audio conclusion on how reliably the chosen affinity predicts the declared observable. A current window shared with the previous window contributes each measured sample once.

**Reporting.** These are briefs for future proof work. Follow the [Lean harness conventions](../../../../lean/README.md) for module placement, scoped imports and build checks. Append the declarations, assumptions, build and axiom checks, corrected boundaries, and any doc changes owed to the corresponding brief. Each report should identify whether its strongest result concerns a waveform, an abstract graph, or a specified probability law.

## Slices 5–8: scoring the held-back prediction (queued 2026-11-23)

Status: **queued for the Lean chip at the user's request on 2026-11-23** (asked "Queue the four unexecuted history-conditioned slices (05–08) after S45?", the user answered "Yes, queue 05–08"). The four slices were scoped on 2026-11-21 alongside the [generalized Swendsen–Wang teacher draft](generalized-sw-audio-teacher-brief.md). The coordinating session checked each slice's stated numbers by hand before queuing; all of them hold.

| Order | Slice | What would settle it | Number checked |
| --- | --- | --- | --- |
| 5 | [Did history at the deployed strength reduce held-back loss?](history-conditioned-audio/05-sequential-gain-brief.md) | A betting supermartingale on the paired gain, with strengths and bets fixed before the outcome, and its anytime bound. | At reliability 13/25 the expected gain is −3/125 for s = 1/5 and 1/625 for s = 1/25. |
| 6 | [Does a stated continuation probability agree with the held-back audio?](history-conditioned-audio/06-continuation-forecast-brief.md) | The randomized transform is uniform under a correct forecast, and `ville` gives an anytime alarm. | True agreement 13/25 under a constant forecast 9/10 puts mass 12/25 in the lowest tenth. |
| 7 | [At valid coverage, how often must a teacher admit both continuations?](history-conditioned-audio/07-calibrated-crossing-resolution-brief.md) | b ≥ (γ − q)/(1 − q), attained by a random mixture. | 19/24 at γ = 9/10 and q = 13/25. |
| 8 | [What is the value of hearing one more crossing?](history-conditioned-audio/08-posterior-history-value-brief.md) | The predictive mean is a bounded martingale, and two teachers with one forecast today decide differently after one more crossing. | Updates 1/5 and −2/15 at κ = 5, 1/17 at κ = 50; value of adapting once 13/625 and 0. |

**Order and dependencies.** After S41–S45, then 5, 6, 7, 8. Each stands on slices 1–4 (`CrossingReliability`) and on `ConformalValidity` (`ville`, `sum_mul_wPitCdf`).
- Slice 7's first part leans on the group-level law lift of [conformal-audio slice 1](conformal-audio/01-conversation-band-brief.md), which has not been executed. Follow slice 7's own instruction: record the lift as a shared dependency and discharge it once. If the lift proves long, return parts 2 and 3 first and name what the lift lacks.
- Slice 8's third part, the law on infinite sequences, may be returned open as the slice allows; the finite decision theorem is required.

**Done, for each slice.**
- Proved without `sorry`, with a witness for every statement and `#print axioms` for every closed result, or returned with a counterexample and the corrected form proved. Read each hypothesis set for satisfiability.
- A report appended to the slice's own brief: the module, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proof concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`; this replaces the "Doc changes owed" heading of slices 1–4.

**Working rules.**
- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example zero strength, q = 1, or a forecast of 0 or 1).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the reports.

## Proof and replay results

Slices 1–4 are implemented in Lean. The causal builder recovers the historical orientation from four available waveform blocks. Erasing the historical cue gives minimum balanced squared loss 1, while the intact sign rule attains 0. At unit conductances the harmonic forecast has magnitude \(1/5\) and breaks even at reliability \(11/20\). With reliability \(13/25\), its gain over forgetting is \(-3/125\). The heat-kernel GP on the same graph has certified amplitude between 0.0436 and 0.0438 and gains about 0.00158637 at that reliability. Each linked slice above contains its declarations and assumptions. The independent replay covers both withheld target signs with intact, misleading and erased history. [Executable masked waveform probe](history-conditioned-audio/crossing-probe.md)
