# Review state: batch 261127

Run `20261125_174850` (the journal continues from the wavelets compendium). Journal entries N027–N030. One pass, 2026-11-26.

## Study contract

Read the four papers in `D:\aghado01\bibliotecha\compendia\batch` for the separation of talkers and for training on mixtures only. Questions: what each paper proves or constructs; how it meets the law-level and two-microphone results already proved; what new statements follow. Products: anchored findings, candidates marked as candidates. Nothing posed without the user's word.

## Inventory and working grain

Mounting this folder in the run reused the document ids of the wavelets mount (D0201, D0301, D0401) and overwrote its index files. Those were restored to the committed wavelets state after the reading, so the run holds no index and no read ledger for the batch papers. Journal entries N027–N029 are anchored by file name under the scope `batch`, and the coverage below is stated by hand.

| Paper | Read | Journal |
| --- | --- | --- |
| Bora, Price and Dimakis 2018, AmbientGAN | sections 1 to 5, the proofs of appendix A, 10.6, 10.7; experiments unread | N027 |
| Huang and coauthors 2011, temporal coherence | abstract, sections 1 to 3 definitions; kernel extension, experiments, comparison with slow feature analysis unread | N028 |
| Zeger and Gersho 1990, pseudo-Gray coding | sections I and II, the minimized quantity and the single-bit-error result of III, closing remarks; derivation of the bounds, the algorithm, experiments unread | N029 |
| Hou and coauthors 2011, joint embedding and sparse regression | formulation and relations to other methods; solution, convergence, experiments unread | N029 |

The errata for these papers are in `errata copy.md` in the same folder (batch 261127) and were read first.

## How the findings connect

AmbientGAN trains a generator on measurements only and rests on one condition: the map from the law of the object to the law of its measurement is injective (N027). The law-level theorems proved in `MixtureLawRoots`, `MixtureLawMeasures` and `CompoundMixtureLaws` are injectivity statements of that kind for mixtures of talkers. The temporal coherence paper is slow feature analysis, a generalized eigenproblem between the covariance of differences and the covariance, which is the algebra of the extraction theorems proved in `TwoChannelCovariances` with the second window replaced by a filtered copy of the first (N028). Pseudo-Gray coding gives a geometry to token indexes and an additive split of distortion that reads as a transport cost (N029). The feature-selection paper is the weakest tie.

## Candidates (N030), none posed

1. A stability bound for the single-talk law, with constant λ − 2μ in total variation, on any group.
2. Consistency of law matching on rendered mixtures, from AmbientGAN's Lemma 5.1 and the proved injectivity theorems.
3. One window with two statistics: extraction by any linear map applied to both channels; differencing gives slowness.
4. Token confusion as a transport cost, from Lemma 1 of Zeger and Gersho.

## Follow-on, 2026-11-26: the candidates posed

Brief: `briefs/deep-teaching/learnable-from-mixtures-brief.md` (commit `e1eecc65`), posed 2026-11-26 and queued for the Lean chip on 2026-11-27 at the user's word. Seven gates in `check_learnable.py` (seed 20261204), all passed on the first run. Posing sharpened the candidates. The bound holds for any number of simultaneous talkers with margin w₁ − Σ k·w_k, for competitors that are not laws, and through noise that leaves a sample alone more than half the time. On ZMod 2 the distance between two compound laws has a closed form, which gives the best constant, the loss of any linear bound at 2μ = λ, and a twin beyond it. In part 2 the ratio of filtered power to power of any output is the power-weighted mean of the two sources' ratios, so the slowest output is one source. In part 3 the excess distortion has a floor, the squared move of the mean codevector. Candidate 2, consistency, became the exact-matching and approximate-matching bullets of part 1.

Proved 2026-11-27: Lean chip commit `4d4b1660`, modules `MixtureLawStability` (63 theorems), `SlownessExtraction` (33) and `TokenConfusionCost` (12), report appended to the brief. All three attempts are proved. One posed statement was false: the bound through noise fails when the margin is negative and ε > 1/2, because both factors on the left are then negative. The chip proves it for ε ≤ 1/2 or a nonnegative margin, with a counterexample for the rest; the error was the coordinating session's and the brief is annotated. The other changes are generalizations: the unit ball of ℓ¹ in place of laws, any sign for w₀ and w₁, infinite groups, a mixing that need not be invertible, and a split that needs only unit row sums. Reviewed by the coordinating session: statements against the brief, hypotheses for satisfiability, no `sorry`, the barrel up to date with 0 warnings (3824 jobs), and an independent print of all 108 axiom sets, every one the standard three, which matches the report. Left by the chip: the measure bound for more than two talkers, and the converse for M microphones. Not re-run by the reviewer: meta-CI.

## Open questions

- Whether consistency survives an unknown mixing filter and an unknown turn-taking law together.
- What replaces orthogonality over the window for real speech in candidate 3.
- The auditory-streaming sense of temporal coherence is still unread; this paper is the slowness sense.

## Conversion defects, reported and not corrected

- Huang 2011: two H1 lines; the headings of sections 1, 2, 3, 4 and 6 are lost, so the abstract, introduction and section 2 sit under one heading made of the article-info line; a figure caption, "Fig. 5 (continued)", is promoted to H2; the inventory record has an empty abstract.
- Bora 2018: the appendix sits under "10. CONCLUSION" with its parts numbered 10.1 to 10.7; "9.1 MNIST" and "9.2 CIFAR-10" are siblings of section 9, not children.
- Zeger and Gersho 1990: running heads and page numbers appear in the body as display math; the first-page footnote breaks a sentence of the introduction.
- Hou 2011: sections are H3 directly under the H1; otherwise clean.

## Limits

One pass. No statement here was checked numerically. The readings for separation are the coordinating session's and are in none of the papers. The link from slow feature analysis to second-order blind source separation (Parra and Sajda; AMUSE; SOBI) is recalled, not consulted.
