# Review state: four codices on transport, topology and conformal prediction

Run `20261127_212319`, a new run so that the earlier runs' indexes stay as committed. The journal continues: entries N033–N036. First pass, 2026-11-27.

## Study contract

Read `Villani2006`, `PeyreCuturi2020`, `DeyWang2021` and `Vovk2005` under `D:\aghado01\bibliotecha\codices` for the audio work: separating talkers and training on mixtures only. The books total about 5 MB of markdown, so this pass is by question, not by chapter. Questions:

1. In which distances can the margin bound of `MixtureLawStability` be used with empirical laws, and at what sample rate?
2. What does transport on the line say about spectra along log-frequency?
3. What does the topology text give for the two-pitch torus of `PeriodWindows.torus_dense`?
4. What does the conformal text prove about change detection and about dependent sequences, the two points the reading list raises?

Products: anchored findings, candidates marked as candidates. Nothing posed without the user's word.

## Inventory and working grain

68 documents mounted (D0001–D0068): Dey and Wang D0001–D0013, Peyré and Cuturi D0014–D0025, Villani D0026–D0058, Vovk D0059–D0068.

| Book | Read | Share | Journal |
| --- | --- | --- | --- |
| Peyré and Cuturi | 8.2, 8.2.2, 8.4.1, 8.5, 6.1, 9.4, 10.4; remarks 2.28, 2.30, 7.1, 9.6, 9.7 | about 8% | N033 |
| Villani | remarks 6.4, 6.5, 6.12–6.14 | under 1% | N033 |
| Dey and Wang | 6.3–6.3.3; a keyword search of all 13 chapters | about 1.5% | N034 |
| Vovk, Gammerman and Shafer | 7.1, 8.1; the statements of 8.2; the openings of 8.6 and 6.3 | about 4% | N035 |

The remarks and openings were read through line extracts, so they are not in the run's read ledger. Both errata files with entries (`PeyreCuturi2020/errata.md`, `Vovk2005/errata.md`) were consulted by heading, and the inline notes were read where they fell in the sections above.

## How the findings connect

The transport text sorts distances between laws by their test functions, and says which of them empirical laws converge in: not total variation, slowly in transport distance, at rate n^(−1/2) in a kernel distance (N033). That decides where the proved ℓ¹ margin bound can be used and where it must be restated. The topology text gives the theorem that turns the proved density of sliding-window vectors in a torus into a count of periodic sources, but it does not cover the circular coordinates that would read out the two phases (N034). The conformal text proves exact p-values under compression models, of which exchangeability is one and a Markov chain another, and builds test martingales on them (N035).

## Candidates (N036), none posed

- A. The margin bound holds frequency by frequency for characteristic functions, hence in every kernel distance with a translation-invariant kernel, with a sample rate of 1/n in mean square in any dimension. A refinement moves the threshold with how negative the characteristic functions get.
- A′. The same bound in any dual norm whose ball is closed under averaged translations: the flat norm and W₁.
- B. Transposition along log-frequency is a straight line in transport distance; mixing is a straight line in the linear geometry.
- C. Counting periodic sources in one channel by the rank of H₁ of sliding-window vectors.
- D. A test martingale on conformal p-values under a Markov compression model as a talker-change detector with false-alarm chance at most 1/C.

## Follow-on, 2026-11-27: candidate A posed

Brief: `briefs/deep-teaching/stability-by-frequency-brief.md` (commit `39cd1c69`), posed 2026-11-27 and queued for the Lean chip on 2026-11-28 at the user's word. Journal N037. Seven gates in `check_spectral_stability.py` (seed 20261205), all passed on the first run. Posing added three things to the candidate. Noise multiplies the difference of characteristic functions by the noise's own, so in D_κ it is a reweighting of the frequencies, and the bound through noise holds for any sign of the margin. Identification holds frequency by frequency, so knowing the mixture's characteristic function on a band fixes the talker's there. And a fixed linear channel commutes with the mixture map, so the talker law is learned as seen through it. Candidates A′ and B are listed in the brief for later.

Proved 2026-11-28: Lean chip commit `82d97688`, module `MixtureLawSpectral` (60 theorems, 6 instances), report appended to the brief. Journal N038. Everything posed is proved, all six attempts included, and no posed statement was false. The chip widened several statements: finite in place of probability measures where the bound does not need mass 1, any sign for l and ρ in the floor, and the sample size without η < 1. The sample-size statement is a measurable event of probability at least 1 − η on which every law matching the empirical mixture law within δ is within (δ + √(κ(E)/(nη))) over the margin of the truth. Reviewed by the coordinating session: statements against the brief, hypotheses for satisfiability, no `sorry`, the barrel up to date with 0 warnings (3825 jobs), and an independent print of all 66 axiom sets, every one the standard three, which matches the report. Not given in Lean: an instance of a measure that charges every open set. Not re-run by the reviewer: meta-CI.

## Open questions

- Whether the kernel-distance bound survives an unknown channel filter, which multiplies every characteristic function by an unknown factor.
- Whether a torus image of two voices is an embedded torus for realistic window lengths, and what its feature size is.
- Whether one talker's token stream is close enough to one Markov chain for candidate D's null to be useful.
- Not held: de Silva, Morozov and Vejdemo-Johansson on circular coordinates; Perea and Harer on sliding windows.

## Conversion defects, reported and not corrected

- Peyré and Cuturi, chapter 10: running heads are converted as headings, so 10.1 to 10.5 each appear two or three times, some with a page number in the title. Chapter 8: the headings of 8.1, 8.2.1, 8.3 and 8.4 are lost or merged into running text, and page headers such as "122 *Statistical Divergences*" sit in the body.
- Vovk: chapters 1, 4 and 5 are absent. In chapter 8 two figures of section 8.5 sit inside the text of 8.6, and the outline has no 8.7; chapter 7 has no 7.4.
- Villani: `villani_00_introduction.md` is 667 bytes. Chapter 6 has a single heading, so sections are found by the numbered results.
- Dey and Wang: nothing noticed in the section read.

## Limits

One pass, by question. Most of each book is unread, Villani almost entirely. No statement here was checked numerically. The readings for the project are the coordinating session's and are in none of the books. Where the transport text cites results (Dudley, Sriperumbudur, Weed and Bach), the cited papers were not consulted.
