# Review state: perplexity-audio-models

Run `20261125_174850`. Journal entries N001–N010 in that run's journal. One pass, 2026-11-25.

## Study contract

Read for the audio model direction. Five questions: what the discussion establishes about how native-audio models are built; what it misses against what this project has proved or read; every pointer it gives and whether it is held; what it says about the project's own framing (teaching, the physics of speech, how much mechanism); what follows. Products: anchored findings, a pointer table against holdings, candidates marked as candidates. Nothing posed or started without the user's word.

## Inventory and working grain

One document, `perplexity-audio-models.md.md`, 122 KB, seven user turns as H1. Read whole, one turn at a time, markup stripped: 99.9% by bytes.

| Turn | Subject | Journal |
| --- | --- | --- |
| 1 | The published textless recipe; what is public about Dessa | N002, N008 |
| 2 | Are audio tokenizers like BPE | N003 |
| 3 | A signal-processing teacher (read as pseudo-labels) | N003, N008 |
| 4 | Time-frequency tokens, generative priors, information geometry | N004 |
| 5 | What teaching means: the pivot away from distillation | N004 |
| 6 | Speech production as the physics | N005, N008 |
| 7 | How much mechanism: a hybrid source-filter generator | N005, N008 |

## How the findings connect

The discussion ends where the project already works: teaching is making the observation informative through an observation model and structural assumptions (N004), and identifiability is the deciding test (N005). It gives no condition for when unlabeled measurements suffice; the held papers of Tachella, Chen and Davies do (N007). It treats time-frequency transforms as evidence; Grohs and Rathmair make spectrogram inversion a question of connectivity, which is the project's link graph (N007). Its recommended generator exists as a held paper, SoFilNet (N007). It never gives a structural assumption for two talkers (N007, N009).

## Open questions

- One generator for teaching and for rendering, or two (N009).
- Which of the held papers to dive first: the sensing theorems, or the generator trio (N009).
- Whether to state two-stream timing through conditional intensities (Daley and Vere-Jones ch. 7) (N009).
- Candidate statements in N009 are unworked.

## Second stage, 2026-11-25: the sensing theorems and the generator trio

Six held papers read selectively from their TeX sources (gauntlet folders; mdnav does not index TeX, so anchors are file and line ranges). Journal N011–N015.

| Paper | Read | Journal |
| --- | --- | --- |
| Tachella, Chen, Davies, Sensing Theorems (2203.12513) | abstract, contributions, every statement in the body, definitions, consequences; proofs and experiments unread | N011 |
| Tachella, Chen, Davies, Unsupervised Learning From Incomplete Measurements (2201.12151) | outline only; its theory is carried by the paper above | N011 |
| Grohs, Rathmair, Stable Gabor Phase Retrieval and Spectral Clustering (1706.04374) | abstract, sources of instability, statements of section 2, the partition passage; proofs unread | N012 |
| SoFilNet (2610.18120) | model, key losses, resynthesis, ablations, discussion, limitations | N013 |
| Differentiable vocal-tract simulation (2609.36737) | background, experiments, conclusions; appendix unread | N013 |
| PINNs for speech production (2511.00428) | governing equations in outline, losses, inverse analysis, limitations | N013 |

Checks (N014): four gates in `check_sensing_trio.py`, seed 20261128. Three passed on the first run. The fourth, a rank count for a pole-zero filter sampled at harmonics, failed on its first reading because a finite-difference Jacobian with a 1e-7 tolerance could not see singular values as small as 2.5e-11; an analytic Jacobian at 60 digits gives the claimed ranks.

What changed (N015): teaching has a formal content (model identification from measurements, which needs operators or symmetries the measurement does not commute with); exchange of two talkers cannot teach separation, which supersedes that candidate in N009; the generator fork is settled by the papers' own quality numbers; reconstruction alone does not identify parameters in any of the three generators.

## Third stage, 2026-11-25: the two sensing statements posed

Brief: `briefs/deep-teaching/unpaired-linear-views-brief.md`, posed and not queued. It builds on `hull` in `UnpairedModels.lean` (phaseless slice 6), which already is the inferred set for a finite dictionary. Journal N016.

Worked while posing, by hand and then by seven gates in `check_unpaired_linear.py` (seed 20261129, all passed on the first run):

- The count is exact only for views injective on the model; a view that vanishes on the model can identify it below the count. The general form subtracts each view's rank less the dimension of the model's image.
- Coordinate masks attain the count for every n, k, m, G.
- Exchange at unequal gains passes the kernel test and fails the count (hull of dimension at least 2k).
- Shifting one source against the other does not identify a pair of linear source models: the hull is (X1+X2) x (X1+X2) plus the line that moves a constant from one source to the other. This corrects N015 and the second-stage report, which offered relative shifts as what could teach separation.

Queued and proved the same day: Lean chip commit `ed0ee041`, modules `UnpairedLinearViews` (34 results) and `SharedKernelViews` (44 results), report appended to the brief. All posed statements hold, including the three attempt items (converse with T surjective only, dimension gcd(d, n), exact hull under cyclic shifts). Reviewed by the coordinating session: statements against the brief, hypotheses for satisfiability, no `sorry`, axioms within the standard three, barrel current with 0 warnings. `masks_attain` is stated on `Fin n` only.

## Fourth stage, 2026-11-25: sparse sources under relative shifts posed

Brief: `briefs/deep-teaching/sparse-sources-relative-shifts-brief.md` (commit `82ec562d`), posed and not queued. Journal N017. Seven gates by exact enumeration over fields of 2, 3 and 5 elements in `check_sparse_shifts.py` (seed 20261130), all passed on the first run.

- The dichotomy of the linear brief's part 6 holds for any product of sets, so sparse occupancy does not escape it. This corrects the candidate offered at the end of the third stage.
- A part of the signal constant in time can be moved between the sources under time shifts, whatever the model; with any common kernel vector, an identified model has no injective view.
- Sparse models: the hull depends on the total budget only and holds every split of it; identified only at full budgets; no view injective. For n > 4k² the hull is exactly the total-budget pairs plus the stationary antidiagonal; enumeration found equality from n ≥ 3k − 1 and failure at n = 2k.
- Left open: the sharp bound; identification inside a class of models (the map from X to X + X); models of pairs with a coupling; laws.

Queued and proved the same day: Lean chip commit `df1eca87`, module `ShiftedSourceModels` (63 results), report appended to the brief. Parts 1 to 3 and both attempt items hold as posed. The exact hull is proved for n > max(5k − 2, (2k − 1)²), which gives n > 4k²; the bound stays quadratic against the observed 3k − 1. Reviewed by the coordinating session: statements against the brief, hypotheses for satisfiability, no `sorry`, axioms within the standard three (44 full, 19 `[propext, Quot.sound]`), barrel current with 0 warnings.

## Fifth stage, 2026-11-25: the law of one source from the law of the mixture posed

Brief: `briefs/deep-teaching/source-law-from-mixture-law-brief.md` (commit `7ae92bb0`), posed and not queued. Journal N018. Seven gates in `check_law_roots.py` (seed 20261201), all passed on the first run.

- Two independent sources with one law p give a mixture with law p ∗ p. Whether p is determined depends on the group the amplitudes add in.
- Real amplitudes: every law with finitely many values is determined, with no condition. On ℝ^d a connected set of nonzero frequencies of the mixture suffices, and so does bounded support. A classical heavy-tailed pair on ℤ shows a condition is needed.
- Finite groups: 2u − p is a twin when p ≠ u and p ≤ 2/n; subgroups give more; shifts keep them; for unit laws the roots are exactly (1 − 2e) ∗ p over idempotents. The uniform law is determined.
- This corrects the candidate offered at the end of the fourth stage: no zeros gives uniqueness on ℝ^d and the full list of roots on a finite group. Law-level checks over a finite field do not transfer to real amplitudes.
- Literature met: Norvidas (arXiv 2009.02777, read without formulas), Hofmann, Werner and Deng (arXiv 2212.06534, abstract), Yeredor (arXiv 1007.2071, abstract), mixture invariant training (held, no identification statement).
- Left open: stability and sample size; dependence between the talkers; two channels observed jointly.

Queued and proved the same day: Lean chip commit `e852802d`, modules `MixtureLawRoots` (134 declarations), `MixtureLawCyclicIdempotents` (22) and `MixtureLawMeasures` (26), report appended to the brief. Every firm item holds as posed, and four of the five attempts: bounded support on ℝ and on E, m sources, the law roots of u_H, the count on ZMod n. The triangle pair was not attempted, so in Lean the need for a condition on ℝ rests on gate G7. Two results are stronger than posed: over unique sums any element of mass 1 is determined, and m sources need no roots of unity. Reviewed by the coordinating session: statements against the brief, hypotheses for satisfiability, no `sorry`, the three modules up to date, and an independent print of all 182 axiom sets (1 `[propext]`, 15 `[propext, Quot.sound]`, 166 full), which matches the report. Returned: the modules carry no `#print axioms` lines, unlike the earlier ones. Not re-run by the reviewer: the barrel build and meta-CI.

The follow-on brief on single talk and non-overlap is recorded in `review-state-wavelets-compendium.md`.

## Limits

In the first stage, held papers were read at abstract level only. Holdings were matched by arXiv identifier and title keyword; a paper filed under a publisher file name could have been missed. Nothing was checked numerically.
