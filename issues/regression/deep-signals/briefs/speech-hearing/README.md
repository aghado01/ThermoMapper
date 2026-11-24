# Speech and hearing — proof sequence

Posed 2026-11-24 from the dive of McLoughlin (2009) chapters 3–4 and Ogunfunmi et al. (2015) chapters 6, 8, 9 and 10. The dive's journal and notebook are in `D:\aghado01\bibliotecha\codices\Ogunfunmi2015\.doc-dive` (run `20261124_062339`, entries N001–N019, `review-state.md`). The chapters are in `D:\aghado01\bibliotecha\codices\Mcloughlin2009` and `D:\aghado01\bibliotecha\codices\Ogunfunmi2015`.

Each slice turns one finding of the dive into a small exact statement. Together they say what one time-frequency reading carries, how a link graph between sound fragments reproduces a grouping threshold of hearing, how a state that moves toward a target can be predicted, and what a covariance can and cannot separate.

| Order | Assignment | Depends on |
| --- | --- | --- |
| 1 | [The log-power update in closed form](01-log-power-update-brief.md). The maximizer of a power reading's likelihood against quadratic prior terms, its sharpness and its response to the reading. Carries the corrected reading of Ogunfunmi (9.95). | Real analysis only |
| 2 | [Information about log-power in one reading](02-power-reading-information-brief.md). The information is the channel count, and the logarithm of a reading never attains it. | The likelihood of slice 1; Mathlib's gamma law and Γ′ |
| 3 | [One stream or two: alternating tones on the link graph](03-alternating-tone-streams-brief.md). Three regimes from the two-link theorem, what one listening demonstration fixes, and the two streams as components of a cut graph. | S31 (`RandomClusterTemperature.lean`), S30 (`RandomClusterCut.lean`) |
| 4 | [A state that moves toward a target](04-target-directed-state-brief.md). Reach, early identification of the target and memory under observation. | S27 (`ScalarKalman.lean`) |
| 5 | [Which source powers a covariance determines](05-source-power-identifiability-brief.md). The counts M², 2M − 1 and M − 1, and the one-channel case. | Linear algebra only |

The slices are independent of one another apart from slice 2's use of slice 1's likelihood. All five pose statements for proof. Claims about hearing and about recorded speech stay identifiable as hypotheses in the reports: the theorems are about the models.

## Queued for the Lean chip (2026-11-24)

Status: **queued at the user's request on 2026-11-24** ("pose the McLoughlin/Ogunfunmi dive's Lean candidates as a briefs and queue them for chip"), to run after the two joins returned the same day (the listening bound to its model in `SpeakerGeometry.lean`, the block to its bins in `HarmonicPhase.lean`).

The coordinating session checked every number the slices state before queuing, with gates, sizes, tolerances and the seed fixed before the first run (seed 20261125, 20 gates).

| Slice | Checked |
| --- | --- |
| 1 | On 4000 random draws (up to 5 components and 4 channels): the root, the product form, the bracket between the two estimates, the curvature A·(1 + w), the contraction in log T and the gain w/(1 + w). Both witnesses, and the erratum witness. |
| 2 | Var(G) = M, Cov(log G, G) = 1 and Var(log G) = ψ′(M) > 1/M at M = 1, 2, 4 by simulation. The integral of log² r/(1 + r)² is π²/6 on (0, 1) and π²/3 on (0, ∞) by quadrature. Γ′(1) = −γ and Γ′(2) = 1 − γ. |
| 3 | The three regimes on 2000 random draws. R(2, 1/4) = 3.8093 and R(20, 1/4) = 2.0182, giving 0.112 s and 0.214 s. By exhaustive enumeration of the random-cluster law at q = 2 on 4, 5 and 6 tones: inside the stated window every same-frequency neighbour pair has connection probability at least 1/2 and every cross pair less than 1/2. |
| 4 | On 2000 random draws: the solution, the periodic endpoint tanh(n·κ/2), Aitken's identification and the error factor coth(k·κ/2). The values 0.366, 0.778 and 0.939, the reach 0.764 and the factor 8.0. The S27 instance. |
| 5 | The explicit family has rank M² for M = 1, …, 5. On a line array any 2M − 1 distinct angles are independent and any 2M dependent (M = 1, …, 5, 50 draws each). The two-microphone pair of power vectors with equal covariance. |

**One gate failed on its first reading.** The slice 4 test of the periodic endpoint iterated 400 segments and compared at 10⁻⁸ where the transient had not yet died (one frame per segment with a above 0.95). The formula was not at fault. The test was replaced by the statement itself, one segment from −x* ends at +x*, and rerun on the same seed.

**Order.** 1, 2, 3, 4, 5. Slices 3, 4 and 5 can be taken in any order.

**Reach items.** Slice 2 part 3 (the exact value π²/3), slice 3 part 3 for a general number of tones, and slice 5 parts 3 and 4 for a general channel count are marked as reach in their briefs. Attempt each after the slice's required parts. When one does not close, return the exact reduction that remains and say so; the required parts and the stated instances carry the slice.

**Done, for each slice.**
- Proved without `sorry`, with a witness for every statement and `#print axioms` for every closed result, or returned with a counterexample and the corrected form proved. Read each hypothesis set for satisfiability and give an instance that meets it.
- A report appended to the slice's own brief: the module, status, axioms, and each change from the posed form. It ends in a **Methods** section that documents the logic of the proof concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

**Working rules.**
- Follow the [Lean harness conventions](../../../../../lean/README.md) for placement and imports. New modules sit beside the ones they extend; the briefs suggest names.
- Source slips are corrected and the corrected form is proved; report each as a corrected reading. Codex files stay as they are.
- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit and report the warning count.
- A sharpness or attainment statement is checked against its own trivial cases before it is reported (for example one component, one channel, equal couplings, a path already at its target, a single source).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the reports.
