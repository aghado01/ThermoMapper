# Conformal Bayes for conversation audio — proof sequence

Posed 2026-11-16. The [audio approach](../approach-brief.md) proposes using one view of a recording to predict another. Start with a coverage statement that names the observable and the sampling unit. Use it to study how ambiguity limits the precision of a prediction. The last three slices address transport, decisions and monitoring, each with a different probability statement.

| Order | Assignment | Depends on |
| --- | --- | --- |
| 1 | [A held-back spectral band on a new conversation](01-conversation-band-brief.md). Prove simultaneous bin coverage and distinguish a randomly sampled turn from every turn. | Existing split ranks and group-score contracts |
| 2 | [Set size under a known phase ambiguity](02-ambiguity-and-set-size-brief.md). Compute a sharp lower bound and exhibit the gain from one informative view. | The observable coverage target in 1 and the verified [gap witness](../phaseless-audio/01-two-sample-recovery-brief.md) |
| 3 | [Transporting synthetic latent coverage](03-latent-transport-brief.md). Derive the weighted guarantee and break it by changing the latent law at the same observed input. | Sampling unit from 1, witness from 2, existing weighted ranks |
| 4 | [Early starts on recorded turns](04-recorded-turn-risk-brief.md). Bound the expected fraction of eligible turns interrupted in a new conversation. | Conversation sampling from 1 and the existing conformal risk rule |
| 5 | [An anytime alarm on a conversation stream](05-conversation-alarm-brief.md). Connect randomized sequential ranks to the exact product-law premise of Ville's inequality. | Permutation averaging from 1 and the existing sequential rank and capital results |

The order after slice 2 sets reading priority. Slices 4 and 5 can use the conversation result directly. All five briefs pose statements for proof. Keep empirical claims about real conversations, simulators and shifts identifiable as hypotheses in the reports.

The [numerical companion](numerical-probes-brief.md) pairs each proof with a probe and starts with the matched short-window and long-window comparison on the same held-back spectrum.

**Proof and reporting.** Reuse the declarations in [ConformalValidity.lean](../../../../../lean/Enthymemata/ConformalValidity.lean) and follow the [Lean harness conventions](../../../../../lean/README.md). Append to each brief the exact conclusion and hypotheses, its witness or counterexample, the declarations and commit, and the verification commands and results. If a proposed implication fails, record the counterexample and the corrected claim. List any documentation work under **Doc changes owed**.

**Local reading.** The versioned papers below have TeX sources under `codex-scientiae/supellex-private/gauntlet/conformal-bayes`. Each brief points to the paper that owns its statistical argument. The project-specific witnesses use the phaseless audio proofs.

## Queued for the Lean chip (2026-11-23)

Status: **queued at the user's request on 2026-11-23** (asked "Queue the five unexecuted conformal-audio slices (01–05) for the Lean chip next?", the user answered "Yes, queue them"). The coordinating session checked each slice's stated numbers by hand before queuing, and confirmed that every Lean declaration the slices cite still exists under that name. All of the numbers hold.

| Slice | Number checked |
| --- | --- |
| 1 | Twenty duplicated frames of one calibration conversation at α = 0.05 give k = 1 and a failure probability of 1/4. One group gives k = 0, the whole space. G = 19 is the first count with k = 1. |
| 2 | Three-sample DC powers 4 and 0. Coverage 1 − α needs at least 2(1 − α) accepted values on average, 1.9 at 95%. Both values with probability 0.9 gives size 1.9 and coverage 0.95. Frequency-one powers 1 and 3. |
| 3 | With all source mass on (1, 0, 1) and all target mass on (1, 0, −1) the short views agree and {+1} covers with probability 1 and 0. |
| 4 | Eligible-turn loss 1/2 at both policies while the early fraction among actual starts rises from 1/2 to 1. |
| 5 | With one uniform repeated as every p-value and two bets of 2·1{p ≤ 1/2}, the capital reaches 4 with probability 1/2, above the bound 1/4. |

**Already proved, to reuse.** History-conditioned slices 6 and 7 landed parts of this sequence in `lean/Enthymemata/TimeFrequency/`:
- `CrossingResolution.lean` holds the lift of slice 1's second part for one scalar score per unit: `coverage_law_invariant`, `bandScore`, `band_iff`, `band_accepts_iff`, `band_accepts_zero`, `band_coverage`, `iid_invariant` and `band_coverage_iid`. Slice 1 still needs the maximum over bins, the two covered events of its third part and the duplication witness of its fourth.
- `coverage_le_resolution` at q = 1/2 is the both-signs form of slice 2's bound. Slice 2 still needs its own statement in expected size, which allows empty sets, the waveform pair, the attainment and the extra-view control.
- `ContinuationForecast.lean` connects a forecast's randomized transform to `Conformal.ville`. Slice 5 needs the same connection for sequential ranks, and its dependent p-value counterexample.

**Order.** 1, 2, then 4 and 5, then 3, following the dependencies in the table above. Slices 4 and 5 need the invariant-law averaging of slice 1 for the risk rule and for sequential ranks; say whether one general lift serves all three.

**Done, for each slice.**
- Proved without `sorry`, with a witness for every statement and `#print axioms` for every closed result, or returned with a counterexample and the corrected form proved. Read each hypothesis set for satisfiability, and give witnesses on spaces where something is random.
- A report appended to the slice's own brief: the module, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proof concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`; this replaces the "Doc changes owed" line above.

**Working rules.**
- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit and report the warning count.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example k = 0, one group, an empty eligible set, or all scores tied).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the reports.
