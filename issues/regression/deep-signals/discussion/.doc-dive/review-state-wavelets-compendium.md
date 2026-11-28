# Review state: wavelets compendium

Run `20261125_174850` (the same run as the audio-models discussion, so the journal continues). Journal entries N019–N022. One pass, 2026-11-25.

## Study contract

Read `D:\aghado01\bibliotecha\compendia\wavelets` for the separation of talkers in mono and stereo recordings: separate microphones with or without bleed, both talkers in both microphones, and one channel. Questions: what a footprint is and what is proved about it; what the tidal paper does and what of its method transfers; what the two scattering papers add; how each bears on the set-level and law-level results already proved or posed; what new statements follow. Products: anchored findings, candidates marked as candidates. Nothing posed without the user's word.

## Inventory and working grain

| Doc | Paper | Read | Journal |
| --- | --- | --- | --- |
| D0201 | Dragotti and Vetterli 2003, wavelet footprints | 94%: all but the numerical experiments | N019 |
| D0301 | Lopes and Machado 2017, tidal analysis | 79%: all but the references | N020 |
| D0101 | Andén and Mallat 2014, deep scattering spectrum | 47%: sections III to VII; mel spectrum, classification and appendix unread | N021 |
| D0401 | Wang, Benetos, Lostanlen and Chew 2019, adaptive time-frequency scattering | 33%: statistics, transform, feature input, conclusions | N021 |

## How the findings connect

A footprint is a signature subspace at a position along an axis the transform is covariant in (N019). The tidal data are lines of known frequency heard at many stations, so the paper's least-squares fit and its coherence between stations are the mono and the stereo tools in another field (N020). Scattering splits a voiced sound into filter, pitch and amplitude modulation, and its second order sees the beats between components a band cannot resolve (N021). Across all four, what identifies a source is a place where it is alone: a time, a cell, a line, a channel direction (N022).

## Follow-on, 2026-11-25: the candidates posed

Brief: `briefs/deep-teaching/single-talk-and-non-overlap-brief.md` (commit `f20d92ba`), posed and not queued. Journal N023. Six gates in `check_single_talk.py` (seed 20261202), all passed on the first run. Posing corrected one point of N022: where overlap also occurs the set-level image is the sum, which hides the union, so the union argument needs cells or stretches with one source. It also found two negatives: one mixed channel never shows whether overlap occurs, and with two different talker laws it does not tell them apart on ZMod 2.

Queued and proved the same day: Lean chip commit `e563c1ef`, modules `CompoundMixtureLaws` (34 declarations) and `SourcesAlone` (72), report appended to the brief. Every firm item holds as posed. Attempts proved: the equality case λ = 2μ on every commutative group, by an argument at a point where |p − q| is largest; unknown weights, under two unique sums; antichains of subspaces over an infinite field and of subgroups of a cyclic group. Not done: the period statements in characteristic 2, and sets of periods. The chip shows that the brief's operator argument does not extend to either: over the field of 2 elements the kernel of (S_d − 1)(S_e − 1) can exceed P_d + P_e, and for three periods the functional can vanish (n = 60, periods 4, 6, 10, f = 20). Both rest on gate G5 alone. Reviewed by the coordinating session: statements against the brief, hypotheses for satisfiability, no `sorry`, the barrel up to date with 0 warnings (3805 jobs), and an independent print of all 106 axiom sets (3 none, 3 `[propext]`, 15 `[propext, Quot.sound]`, 85 full), which matches the report. Commit `102b95a0` added the `#print axioms` lines to the three law modules, as returned in the review of `e852802d`; it changes nothing else. Not re-run by the reviewer: meta-CI.

## Second follow-on, 2026-11-25: projections and lifts posed

Brief: `briefs/deep-teaching/projections-and-lifts-brief.md` (commit `57a09436`), posed and not queued. Journal N024. Seven gates in `check_projections_lifts.py` (seed 20261203), all passed on the first run. It poses the two-microphone chord and the unmixing from two covariances, the Fine and Wilf window for two periods, and the count of axes that removes a crossing. It corrects a count given in conversation: energy over the time-frequency plane needs three feature axes, not two. Temporal coherence was left unposed until its papers are read.

Queued the same day (`3023c6fd`) and proved 2026-11-26: Lean chip commit `decf65ab`, modules `TwoChannelCovariances` (65 theorems), `PeriodWindows` (15) and `FeatureLifts` (8), report appended to the brief. Every firm item holds as posed, and all four attempts are proved. Three steps are argued in the report's prose and not formalized: that the pairing of lines for M microphones is one to one, that three distinct points of the sphere span a plane, and the labelling of windows by pairs of phases. The first bullet of part 2 is proved through `List.HasPeriod.gcd`, not the brief's telescoping sketch, and holds in every characteristic. The torus statement needs no continuity of h. Reviewed by the coordinating session: statements against the brief, hypotheses for satisfiability, no `sorry`, the barrel up to date with 0 warnings (3821 jobs), and an independent print of all 88 axiom sets (4 `[propext, Quot.sound]`, 84 full), which matches the report name for name. One note from the review: the hypothesis of `windows_injective`, no nonzero period, has no instance in Lean; by hand, n = 6 with v(i) = [i even] + [3 divides i] satisfies it over any field. Nothing was returned to the chip. Not re-run by the reviewer: meta-CI.

## Open questions

- Part 3 of the single-talk brief in characteristic 2, and sets of periods, are unproved.
- Whether a talker's footprint can be a fixed object at all, or only a law on signatures.
- With two different talker laws and single talk, what the mixed channel's law determines.
- How many talkers the union argument survives: a vector space over a finite field can be a union of three proper subspaces.

## Conversion defects, reported and not corrected

- D0201: inline symbols dropped throughout the running text; a body sentence promoted to a heading in Appendix C; Table I present as an image only; the second subsection of III.B numbered 1) again.
- D0101: inline symbols dropped in the running text and in the caption of Table I.
- D0401: section 2.2 breaks mid-sentence and the heading and opening of section 2.3 are lost; Tables 1 and 2 present as images only.
- D0301: clean; its inserted errata notes read correctly against the text.

## Limits

One pass. Proof appendices of D0201 were read, those of D0101 were not. No numerical check was made of any statement here. The readings for separation are the coordinating session's and are in neither paper. Literature outside the compendium that this stage leans on (time-frequency masking by channel ratios, finite rate of innovation, independent component analysis) is recalled, not consulted.
