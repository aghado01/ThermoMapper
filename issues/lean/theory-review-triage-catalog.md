# Lean Theory Review & Triage Catalog (Pass 1)

Generated: 2026-11-27. Grounded in `artifacts/lean-triage/inventory.json` and the Pass 0 kernel axiom audit (`lean/scripts/meta-ci.ps1 -NoBuild -AuditAxioms`: 1,196 `Lemmas` + 14,690 `Enthymemata` kernel declarations checked; **zero** non-standard axioms outside the 4 explicitly apologizing modules).

## 1. Executive Summary

| Wing | `Enthymemata` (Proof-Closed) | `Enthymemata` (Open/Unstated) | `Lemmas` (Already Promoted) | Total Lines (Active) |
| --- | ---: | ---: | ---: | ---: |
| A. Regression Engine | 113 | 3 | 7 | 67014 |
| B. Audio & Signal Processing | 124 | 0 | 16 | 44332 |
| C. Statistical Physics, SPC & TDA Foundations | 1 | 3 | 14 | 5715 |
| **Total (non-barrel)** | **238** | **6** | **37** | **117061** |

Barrels (8 files): `Enthymemata/{ActiveSubspace,CumulativeField,GenerativePrior,HiddenState,TimeFrequency}.lean`, `Lemmas/{CumulativeField,Spline,TimeFrequency}.lean`. `Theorems/` is currently empty.

---

## 2. Explicit Cross-Wing Bridges

These 7 verified import edges (plus 2 conceptual crossovers) connect the three wings and fix the promotion ordering:

| Consumer (Wing) | Imports (Wing) | Role of the Bridge |
| --- | --- | --- |
| `Enthymemata.TimeFrequency.ContinuationForecast` (Audio) | `Enthymemata.ConformalValidity` (Regression) | Held-back audio continuation coverage uses conformal validity |
| `Enthymemata.TimeFrequency.CrossingResolution` (Audio) | `Enthymemata.ConformalValidity` (Regression) | Resolution of ambiguous acoustic crossings under valid coverage |
| `Enthymemata.GenerativePrior.IsometryProbability` (Audio) | `Enthymemata.BassContractionCover` (Regression) | Union-of-subspaces net/covering bound reused for generative-prior RIP |
| `Enthymemata.GenerativePrior.IsotropicProjection` (Audio) | `Enthymemata.ActiveSubspace.ProjectionMean` (Regression) | Orthogonal projection energy under isotropic noise |
| `Enthymemata.TimeFrequency.AlternatingToneStreams` (Audio) | `Lemmas.RandomClusterTemperature` (SPC/TDA) | Link-graph clustering of alternating tone streams (speech-hearing slice 3) |
| `Enthymemata.TimeFrequency.StreamLength` (Audio) | `Lemmas.RandomClusterExit` (SPC/TDA) | Two streams over a long sequence (speech-hearing slice 6; `RandomClusterExit` itself proves parts 1–3) |
| `Enthymemata.PathPersistence` (Regression) | `Lemmas.IntervalDecomposition` (SPC/TDA) | Path-filtration barcode of a BARS candidate list rests on relative PH interval decomposition |
| *Conceptual:* `Lemmas.Spline.TrigonometricBSpline` (Regression) | Damped oscillator / S8 (Audio crossover) | Order-2 trigonometric B-spline bridging spline-space theory and oscillatory signals |
| *Conceptual:* `TimeFrequency.ConformalAudio` (6 files, Audio) | Conformal framework (Regression crossover) | Audio-domain conformal bands, ambiguity set size, latent transport, early-start risk & anytime alarms |

---

## 3. Structural Findings & Reorganization Proposals

### 3.1 Artificial Ping-Pong Coupling to Break Before Promoting `Spline` & `ReversibleJump`
- `Spline/ClampedZeroCount.lean` imports `ReversibleJump/MeasurableConvergence.lean` only for `Spline.clamped_sum_one` (which was placed in S114e alongside `gate_count_le` and `gateFamily_card_le`).
- Moving `Spline.clamped_sum_one` into `Spline/BSplineBasis.lean` removes the `Spline → ReversibleJump → Spline` ping-pong, making `Spline` (except the seam module `GateFamily.lean`) strictly below `ReversibleJump`.

### 3.2 Unified Folder & Barrel Scheme for `Lemmas/`
Currently `Lemmas/` and `Enthymemata/` mix flat root files with subfolders (`BARS.lean` beside `BARS/`, `Bass*.lean` + `GuardedEstimator.lean` flat beside `ActiveSubspace/`, `Bgp*.lean` and `Conformal*.lean` flat, 8 `Bar*`/`Peak*`/`PathPersistence`/`PersistenceLandscape` files flat). Proposed unified shape on promotion (preserving all Lean namespaces/declaration names per `lean/README.md`):

- **Regression Engine under `Lemmas/`:**
  - `Lemmas/Spline/` (barrel `Lemmas/Spline.lean`) — existing 4 + 32 promoted (`GateFamily` can sit here or in `ReversibleJump/`).
  - `Lemmas/BARS/` (barrel `Lemmas/BARS.lean`) — move `Enthymemata/BARS.lean` → `Lemmas/BARS/PolynomialReadout.lean` (so `Lemmas/BARS.lean` can be a clean barrel!) alongside the 12 `BARS/*` files.
  - `Lemmas/PathPersistence/` (barrel `Lemmas/PathPersistence.lean`) — consolidate the 8 root barcode/peak/landscape files (`PathPersistence`, `BarMultiset`, `BarRefinement`, `BarStability`, `PeakBarcodeStability`, `PeakCountGate`, `PeakCountClosedEnds`, `PersistenceLandscape`).
  - `Lemmas/BAMRS/` (barrel `Lemmas/BAMRS.lean`) — existing `BamrsKroneckerGram.lean` + 11 promoted `BAMRS/*` files.
  - `Lemmas/ReversibleJump/` (barrel `Lemmas/ReversibleJump.lean`) — 30 promoted files.
  - `Lemmas/BASS/` (barrel `Lemmas/BASS.lean`) — existing `BassGaussianResponse`, `BassWhitenedMarginal` + `BassSensitivity`, `BassIntegrals`, `BassStructureChain`, `BassContractionCover`, `GuardedEstimator`.
  - `Lemmas/ActiveSubspace/` (barrel `Lemmas/ActiveSubspace.lean`) — 7 promoted files.
  - `Lemmas/BAPS/` (or `Lemmas/PenalizedAdmission.lean`) — 1 large file (`PenalizedAdmission.lean`, 1,733L).
  - `Lemmas/BGP/` (barrel `Lemmas/BGP.lean`) — 4 proof-closed helpers (`BgpCovering`, `BgpGaussianKL`, `BgpGaussianTails`, `BgpUnknownVariance`; `BgpUnknownVarianceTheorem` stays in `Enthymemata/`).
  - `Lemmas/Conformal/` (barrel `Lemmas/Conformal.lean`) — `ConformalValidity.lean` (12kL) + `ConformalDawson.lean` (5.7kL).
- **Audio & Signal Processing under `Lemmas/`:**
  - `Lemmas/TimeFrequency/` (barrel `Lemmas/TimeFrequency.lean`) — existing 16 + 99 promoted. **Decision point:** keep `Lemmas/TimeFrequency/` flat (115 files, matching current sub-namespaces) OR introduce sub-folders mirroring the existing sub-namespaces (`ContextTree/`, `Crossing/`, `Haar/`, `ConformalAudio/`, `PredictiveActivity/`, `LinkedProfiles/`, `MixtureLaws/`, `Sampling/`, `SpeechHearing/`).
  - `Lemmas/HiddenState/` (barrel `Lemmas/HiddenState.lean`) — 9 promoted files.
  - `Lemmas/GenerativePrior/` (barrel `Lemmas/GenerativePrior.lean`) — 15 promoted files.
  - `Lemmas/SupportRecovery.lean` (or under `TimeFrequency/`) — `PartialSupportRecovery.lean` (S33).
- **SPC / TDA under `Lemmas/`:**
  - Promote `Bifiltration.lean` beside `EdwardsSokal.lean` and `RandomCluster*.lean` (optionally group `RandomCluster*` + `EdwardsSokal` + `Bifiltration` under `Lemmas/RandomCluster/` in a later sweep, or leave already-promoted `Lemmas/` paths untouched to minimize churn).

---

## 4. Bottom-Up Promotion Waves (Dependency-Safe)

Every wave satisfies `Lemmas` never imports `Enthymemata` and lands as an independently green commit:

| Wave | Wing | Scope | Files | Unblocks |
| --- | --- | --- | ---: | --- |
| **Wave 0** | Mixed (Foundations & Cleanup) | `Bifiltration`, 4 `Bgp*` helpers, `PenalizedAdmission` (BAPS), `PartialSupportRecovery`, `ConformalValidity` + `ConformalDawson`; archive `PottsPK` (+ decide `Ascent`, `Stability`) | 9 promoted (+ 1–3 archived) | BASS, Audio Crossings & ConformalAudio |
| **Wave 1** | Regression | `BASS` (5 files) + `ActiveSubspace/` (7 files) | 12 | BAMRS, ReversibleJump, GenerativePrior |
| **Wave 2** | Audio | `HiddenState/` (9) + `GenerativePrior/` (15) + `TimeFrequency` Sampling/Uncertainty (8) | 32 | Self-contained after Wave 1 |
| **Wave 3a** | Audio (`TimeFrequency`) | Phaseless Core (8) + Context Trees / Depth-Four / Memory-Depth (24) + Predictive Activity (8) | 40 | SpeakerHarmonic, MixtureSeparation, ConformalAudio |
| **Wave 3b** | Audio (`TimeFrequency`) | Haar (8) + Linked Profiles (5) + Speaker Geometry & Harmonic Phase (2) + Speech-Hearing (5) | 20 | Standalone after 3a |
| **Wave 3c** | Audio (`TimeFrequency`) | Multi-Talker Mixture Laws & Two-Channel Separation (13) | 13 | Standalone after 3a |
| **Wave 3d** | Audio (`TimeFrequency`) | Acoustic Crossings (12) + Conformal Audio (6) | 18 | Standalone after Wave 0 + 3a |
| **Wave 4a** | Regression Core | `BARS` + `PathPersistence` + `Spline` carrier, zero counts, B-spline basis & knot identification (after extracting `clamped_sum_one` from `MeasurableConvergence`) | ~52 | BAMRS & ReversibleJump |
| **Wave 4b** | Regression Core | `BAMRS/` surface carrier, Bernstein/edge/partial discard & tensor draws | 11 | Standalone after 4a |
| **Wave 4c** | Regression Core | `ReversibleJump/` (30) + `Spline/GateFamily` (1) | 31 | Closes all 238 proof-closed Enthymemata |

---

## 5. Curated `Theorems/` Nominees (Flagship Project Deliverables)

`Theorems/` is curatorial — only stable, load-bearing capstone results belong there (most verified files remain `Lemmas/`). Candidate deliverables to review in Pass 3:

### Regression Engine
1. **Schoenberg–Whitney Nonsingularity at Full Multiplicity (Theorem 4.61, S133)** — `Spline/FullMultiplicity.lean` (`schoenberg_whitney_nonsingular_full`, `schoenberg_whitney_nonsingular_full_hi`, backed by `SplitCount.lean` Theorem 4.53 at every multiplicity).
2. **Knot Identification & B-Spline Divided-Difference Identity (S126–S128, S131)** — `Spline/KnotLaw.lean`, `Spline/TruncatedPowerForm.lean`, `Spline/DividedDifference.lean`, `Spline/BSplineCoordinates.lean`.
3. **Concrete Peak Barcode, Gated Count & Persistence Landscape Stability (S78–S80, S100, S130)** — `PeakBarcodeStability.lean`, `PersistenceLandscape.lean` (`confidence_landscape`, `ensemble_landscape_close`), `BARS/GatedCountBound.lean`.
4. **RJMCMC Tempering Scan Mixing Rate & Unit-Information Marginal Density (S120, S134)** — `ReversibleJump/ScanRate.lean` (`ReachHyp.scan_tv_sq_le`, `ReachHyp.scan_mse_le_rate`), `ReversibleJump/UnitInfoDensity.lean` (`unitInfo_density`).
5. **Conformal Validity & RoBAS-Full Dawson Bounds** — `ConformalValidity.lean`, `ConformalDawson.lean` (`robasDawsonBounds`, `robasFull_ordConnected`).
6. **BAPS Penalized System Admission Sharp Condition Bound (PA-5 to PA-7)** — `PenalizedAdmission.lean` (`comb_posDef_iff_of_pos`, `cond1_unitScale_le_sharp`, `inverse_part_unbounded_tridiagonal`).
7. **BASS Sensitivity Generator, Active-Subspace Matrix Poincaré & Guarded Estimators (SG-1–5, AS-2, GE-1–3)** — `BassSensitivity.lean`, `ActiveSubspace/WeightedPoincare.lean` (`matrix_poincare_box_mixed`), `GuardedEstimator.lean`.

### Audio & Signal Processing
8. **Multi-Talker Mixture Law Square-Root Identifiability & Stability** — `TimeFrequency/MixtureLawRoots.lean`, `TimeFrequency/MixtureLawStability.lean` (`compound_measure_bound`), `TimeFrequency/TwoChannelCovariances.lean`, `TimeFrequency/SlownessExtraction.lean`.
9. **Context-Tree Fourier Collision, Predictive-Activity Obstruction & Memory-Depth Confidence** — `TimeFrequency/ContextTreeCollision.lean`, `TimeFrequency/MemoryDepthPowerConfidence.lean`, `TimeFrequency/PredictiveActivityObstruction.lean`.
10. **Conformal Audio: Conversation Band, Latent Transport & Anytime Alarm** — `TimeFrequency/ConversationBand.lean`, `TimeFrequency/LatentTransport.lean` (`latent_transfer_coverage`), `TimeFrequency/AlarmFromScores.lean` (`alarm_from_scores`, `alarm_iid`).
11. **Harmonic Phase Basin & Speaker Geometry** — `TimeFrequency/HarmonicPhase.lean`, `TimeFrequency/SpeakerGeometry.lean`.
12. **Hidden-State Filter Forgetting, Sharp Lookahead & One-Bit Gaussian Innovation (S23–S27, S35)** — `HiddenState/FilterForgetting.lean`, `HiddenState/Lookahead.lean`, `HiddenState/GaussianConditioning.lean`, `HiddenState/BitFractionValues.lean`.
13. **Generative-Prior ReLU Range Restricted Isometry with High Probability (S17–S22, S36–S42)** — `GenerativePrior/GaussianRows.lean` (`gaussRows_rric`), `GenerativePrior/PiecewiseIsometry.lean`, `GenerativePrior/ReluPieces.lean`.
14. **Hadamard Sampling Lower Bound & Modified-CS Partial Support Recovery (S33, S44)** — `TimeFrequency/HadamardLowerBound.lean`, `PartialSupportRecovery.lean`.

### Statistical Physics / SPC / TDA
15. **Thermodynamic (β, θ) Bifiltration Monotonicity** — `Bifiltration.lean` (`potts_agreement_mono`, `cutGraph_mono`, backed by `Lemmas/EdwardsSokal.lean` + `Lemmas/RandomCluster.lean`) and `Lemmas/RelativeHomology.lean` + `Lemmas/IntervalDecomposition.lean`.

---

## 6. `Archeion/` Candidates & `Protolemmata/` Reconciliation

### Active `.lean` Files to Consider Retiring to `Archeion/`
- **`Enthymemata/PottsPK.lean`** (unstated, 0 decls) — **Strong archive candidate.** Its target (`fable-potts-griffiths-lemmas.md`) is already completely proved across `Lemmas/RandomCluster*.lean`, `Lemmas/EdwardsSokal.lean`, and `Enthymemata/Bifiltration.lean`.
- **`Enthymemata/Ascent.lean`** (unstated, 0 decls) — **Retire shell or formalize.** Currently triggers `-Validate` as a "protolemma in costume"; keeping the brief in `Protolemmata/fable-ascent-wellposedness-lemmas.md` and retiring the empty `.lean` shell cleans the ledger until L1–L5 are actually stated.
- **`Enthymemata/Stability.lean`** (1 `sorry`, 3 `axiom`s, 5 `opaque`s) — **Review for retirement/consolidation.** Its concrete 1D landscape obligation (`landscape_stable`) is now proved axiom-free in `PersistenceLandscape.lean` (S100), and its general-domain axiom counterpart lives in `StabilityOnDomain.lean` (the only file importing `Stability.lean`, purely for `PersistenceDiagram` and `bottleneck`).

### `Protolemmata/` Files Ready to Archive or Mark Closed
- **Already superseded / historical:** `Protolemmata/BARS/BARS.v2.lean.md` (draft superseded by `Enthymemata/BARS.lean`), `Protolemmata/BARS/Fable5-BARS-revisions.md` (marked historical 2026-08-09).
- **Discharged by verified Lean (keep as provenance or archive after promotion):** `bifiltration-bridge-lemmas.md`, `fable-bifiltration-lemmas.md`, `fable-potts-griffiths-lemmas.md`, `RandomCluster/random-cluster-link-lemmas.md`, `BAPS/penalized-admission-lemmas.md`, `BASS/*-lemmas.md`, `Conformal/conformal-lemmas.md`, `GenerativePrior/*`, `HiddenState/*`, `Spline/spline-space-lemmas.md`, `SupportRecovery/partial-support-recovery-lemmas.md`, `TimeFrequency/*`.
- **Genuinely open / unformalized (keep in `Protolemmata/`):** `fable-ascent-wellposedness-lemmas.md`, `BARS/bgp-twcd-lemmas.md`, `CumulativeField/design.md` (with `Local.lean`), plus raw exploratory notes (`argon-fisher-notes.md`, `graph-metrics-gem.md`, `opus-fisher-zeros-thermo-lengths.md`, `fable-lemma-questions.md`).

---

## 7. Complete Module-by-Module Catalog (All 281 Non-Barrel Modules)

### A. Regression Engine

#### A1. Spline Carrier, Zero Counts, B-Splines & Knot Identification (36 files, 14429 lines, 623 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/Spline/AffineInvariance.lean](../../lean/Enthymemata/Spline/AffineInvariance.lean) | PROOF-CLOSED | 124 | 8 | used by 1 | Invariance under an affine change of units, the remaining rows (S90, B8) |
| [Enthymemata/Spline/AffineSecondDerivative.lean](../../lean/Enthymemata/Spline/AffineSecondDerivative.lean) | PROOF-CLOSED | 60 | 2 | leaf | The second derivative under the affine map, as one statement (S122) |
| [Enthymemata/Spline/BasisPremise.lean](../../lean/Enthymemata/Spline/BasisPremise.lean) | PROOF-CLOSED | 140 | 8 | used by 4 | The B-spline premise, and a draw as a curve of the carrier (S84) |
| [Enthymemata/Spline/BreakInflection.lean](../../lean/Enthymemata/Spline/BreakInflection.lean) | PROOF-CLOSED | 260 | 13 | leaf | The kind of an inflection at a break (S91, B4.1) |
| [Enthymemata/Spline/BSplineBasis.lean](../../lean/Enthymemata/Spline/BSplineBasis.lean) | PROOF-CLOSED | 485 | 26 | used by 2 | The clamped B-spline basis meets the premise (S85) |
| [Enthymemata/Spline/BSplineCoordinates.lean](../../lean/Enthymemata/Spline/BSplineCoordinates.lean) | PROOF-CLOSED | 235 | 12 | leaf | A B-spline's truncated-power coordinates (S131) |
| [Enthymemata/Spline/BSplineSmooth.lean](../../lean/Enthymemata/Spline/BSplineSmooth.lean) | PROOF-CLOSED | 441 | 24 | used by 3 | The clamped basis is smooth (S85e) |
| [Enthymemata/Spline/ClampedDesign.lean](../../lean/Enthymemata/Spline/ClampedDesign.lean) | PROOF-CLOSED | 402 | 9 | used by 1 | The clamped design with a site at `hi` (the stage 16 closer) |
| [Enthymemata/Spline/ClampedZeroCount.lean](../../lean/Enthymemata/Spline/ClampedZeroCount.lean) | PROOF-CLOSED | 177 | 6 | used by 1 | Theorem 4.56's count on the clamped basis (S124a) |
| [Enthymemata/Spline/CountUnconstrained.lean](../../lean/Enthymemata/Spline/CountUnconstrained.lean) | PROOF-CLOSED | 405 | 17 | used by 1 | Any three counts (S51c) |
| [Enthymemata/Spline/DividedDifference.lean](../../lean/Enthymemata/Spline/DividedDifference.lean) | PROOF-CLOSED | 378 | 14 | used by 1 | The B-spline as a divided difference of truncated powers (S128) |
| [Enthymemata/Spline/DrawCurve.lean](../../lean/Enthymemata/Spline/DrawCurve.lean) | PROOF-CLOSED | 106 | 8 | used by 1 | The statements on the carrier, at a draw (S84c) |
| [Enthymemata/Spline/Enumeration.lean](../../lean/Enthymemata/Spline/Enumeration.lean) | PROOF-CLOSED | 352 | 15 | used by 3 | Enumeration on the carrier, and the derivative ladder (S53a to S53e) |
| [Enthymemata/Spline/FeatureCounts.lean](../../lean/Enthymemata/Spline/FeatureCounts.lean) | PROOF-CLOSED | 693 | 25 | used by 3 | Features on the carrier (S54, second part) |
| [Enthymemata/Spline/Features.lean](../../lean/Enthymemata/Spline/Features.lean) | PROOF-CLOSED | 371 | 20 | used by 2 | Features on the carrier (S54, first part) |
| [Enthymemata/Spline/FullMultiplicity.lean](../../lean/Enthymemata/Spline/FullMultiplicity.lean) | PROOF-CLOSED | 470 | 19 | leaf | Theorem 4.61 at interior knots of full multiplicity (S133) |
| [Enthymemata/Spline/GateFamily.lean](../../lean/Enthymemata/Spline/GateFamily.lean) | PROOF-CLOSED | 174 | 9 | used by 2 | The gate's family is closed under subsets (the seam between S95 and S97) |
| [Enthymemata/Spline/KnotInsertion.lean](../../lean/Enthymemata/Spline/KnotInsertion.lean) | PROOF-CLOSED | 446 | 22 | used by 3 | Removing a knot never lowers the smallest column mass (S95) |
| [Enthymemata/Spline/KnotInsertionRepeated.lean](../../lean/Enthymemata/Spline/KnotInsertionRepeated.lean) | PROOF-CLOSED | 381 | 14 | used by 1 | Knot insertion at an existing knot (S113) |
| [Enthymemata/Spline/KnotLaw.lean](../../lean/Enthymemata/Spline/KnotLaw.lean) | PROOF-CLOSED | 209 | 12 | used by 2 | Nested spaces, and the space identifies its knots (S126) |
| [Enthymemata/Spline/KnotSplitting.lean](../../lean/Enthymemata/Spline/KnotSplitting.lean) | PROOF-CLOSED | 480 | 14 | used by 2 | Lemma 4.51: splitting an `m`-tuple knot (S125a to c) |
| [Enthymemata/Spline/LocalIndependence.lean](../../lean/Enthymemata/Spline/LocalIndependence.lean) | PROOF-CLOSED | 155 | 4 | used by 1 | Local linear independence of the B-splines (S124, stage 15) |
| [Enthymemata/Spline/PiecewisePoly.lean](../../lean/Enthymemata/Spline/PiecewisePoly.lean) | PROOF-CLOSED | 623 | 47 | used by 4 | Piecewise-polynomial curves (S52) |
| [Enthymemata/Spline/RepeatedKnots.lean](../../lean/Enthymemata/Spline/RepeatedKnots.lean) | PROOF-CLOSED | 1021 | 27 | used by 1 | Theorem 4.61 on the clamped basis at repeated interior knots (S124b) |
| [Enthymemata/Spline/Rolle.lean](../../lean/Enthymemata/Spline/Rolle.lean) | PROOF-CLOSED | 924 | 42 | used by 2 | Rolle for continuous splines (S82, Theorem 4.50) |
| [Enthymemata/Spline/SchoenbergWhitney.lean](../../lean/Enthymemata/Spline/SchoenbergWhitney.lean) | PROOF-CLOSED | 844 | 28 | used by 1 | Theorem 4.61 on the clamped basis (S124a and S124c, stage 16) |
| [Enthymemata/Spline/SplitCount.lean](../../lean/Enthymemata/Spline/SplitCount.lean) | PROOF-CLOSED | 1263 | 51 | used by 1 | Lemma 4.52's count, and Theorem 4.53 at every multiplicity (S125d, S125e, S112c) |
| [Enthymemata/Spline/SuperlevelRuns.lean](../../lean/Enthymemata/Spline/SuperlevelRuns.lean) | PROOF-CLOSED | 135 | 4 | leaf | A candidate list is faithful to its curve (S67) |
| [Enthymemata/Spline/TruncatedPowerForm.lean](../../lean/Enthymemata/Spline/TruncatedPowerForm.lean) | PROOF-CLOSED | 428 | 13 | leaf | The truncated-power form (S127) |
| [Enthymemata/Spline/ZeroCount.lean](../../lean/Enthymemata/Spline/ZeroCount.lean) | PROOF-CLOSED | 455 | 18 | used by 4 | Zeros of splines counted with multiplicity (S53, with Schumaker's Theorem 4.53) |
| [Enthymemata/Spline/ZeroCountBound.lean](../../lean/Enthymemata/Spline/ZeroCountBound.lean) | PROOF-CLOSED | 421 | 29 | used by 2 | Theorem 4.53 at order 1 (S81) |
| [Enthymemata/Spline/ZeroCountMultiple.lean](../../lean/Enthymemata/Spline/ZeroCountMultiple.lean) | PROOF-CLOSED | 93 | 4 | used by 1 | Theorem 4.53 at repeated knots: the continuous step, and the reduction to Lemma 4.52 (S112) |
| [Lemmas/Spline/DesignRank.lean](../../lean/Lemmas/Spline/DesignRank.lean) | Lemmas | 395 | 19 | used by 1 | Ordered supports and full column rank (S7) |
| [Lemmas/Spline/FreeKnotSteps.lean](../../lean/Lemmas/Spline/FreeKnotSteps.lean) | Lemmas | 185 | 2 | leaf | Free knots against fixed knots, for piecewise constants (S9) |
| [Lemmas/Spline/HatDesignRank.lean](../../lean/Lemmas/Spline/HatDesignRank.lean) | Lemmas | 198 | 10 | used by 2 | Schoenberg–Whitney sufficiency for order-two B-splines |
| [Lemmas/Spline/TrigonometricBSpline.lean](../../lean/Lemmas/Spline/TrigonometricBSpline.lean) | Lemmas | 500 | 28 | leaf | The order-2 trigonometric B-spline and the damped oscillator (S8) |

#### A2a. BARS Per-Polynomial Readout, Prominence & Poisson Prior (13 files, 4454 lines, 228 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/BARS.lean](../../lean/Enthymemata/BARS.lean) | PROOF-CLOSED | 775 | 41 | used by 5 | BARS — the per-polynomial readout statements |
| [Enthymemata/BARS/BranchWidth.lean](../../lean/Enthymemata/BARS/BranchWidth.lean) | PROOF-CLOSED | 90 | 4 | leaf | The branch-relative width does not commute with averaging (S93) |
| [Enthymemata/BARS/ConvexHull.lean](../../lean/Enthymemata/BARS/ConvexHull.lean) | PROOF-CLOSED | 192 | 13 | used by 3 | The convex-hull bound (S50) |
| [Enthymemata/BARS/CountInstability.lean](../../lean/Enthymemata/BARS/CountInstability.lean) | PROOF-CLOSED | 275 | 10 | used by 2 | Counts under averaging and perturbation (S51a, S51b) |
| [Enthymemata/BARS/CubicFold.lean](../../lean/Enthymemata/BARS/CubicFold.lean) | PROOF-CLOSED | 233 | 16 | used by 2 | The cubic normal form and the fold (S48) |
| [Enthymemata/BARS/DerivativeReading.lean](../../lean/Enthymemata/BARS/DerivativeReading.lean) | PROOF-CLOSED | 160 | 5 | used by 1 | Reading the derivative (S49) |
| [Enthymemata/BARS/GatedCountBound.lean](../../lean/Enthymemata/BARS/GatedCountBound.lean) | PROOF-CLOSED | 173 | 6 | leaf | The gated count against the peak-count bound (S130) |
| [Enthymemata/BARS/GatedEnsemble.lean](../../lean/Enthymemata/BARS/GatedEnsemble.lean) | PROOF-CLOSED | 103 | 7 | used by 1 | S92 on S70's set (S123) |
| [Enthymemata/BARS/PairIndependence.lean](../../lean/Enthymemata/BARS/PairIndependence.lean) | PROOF-CLOSED | 117 | 3 | leaf | S129b under the hypotheses as posed (S135) |
| [Enthymemata/BARS/PoissonKnots.lean](../../lean/Enthymemata/BARS/PoissonKnots.lean) | PROOF-CLOSED | 300 | 12 | used by 1 | The prior's knots as Poisson points, and second moments (S129) |
| [Enthymemata/BARS/PooledFields.lean](../../lean/Enthymemata/BARS/PooledFields.lean) | PROOF-CLOSED | 195 | 10 | used by 2 | The pooled fields, as coded (S92) |
| [Enthymemata/BARS/Prominence.lean](../../lean/Enthymemata/BARS/Prominence.lean) | PROOF-CLOSED | 1531 | 76 | used by 2 | What the code computes, the jump at an end, and invariance (S70 to S73) |
| [Enthymemata/BARS/TieRule.lean](../../lean/Enthymemata/BARS/TieRule.lean) | PROOF-CLOSED | 310 | 25 | used by 2 | Two peaks of one height: the code and the barcode (S75c) |

#### A2b. Path Persistence, Peak Barcodes & Landscapes (BARS Readout) (8 files, 4743 lines, 290 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/BarMultiset.lean](../../lean/Enthymemata/BarMultiset.lean) | PROOF-CLOSED | 674 | 43 | used by 3 | The bar multiset of a list (S75, S76) |
| [Enthymemata/BarRefinement.lean](../../lean/Enthymemata/BarRefinement.lean) | PROOF-CLOSED | 905 | 40 | used by 1 | Refinement of a list (S76) |
| [Enthymemata/BarStability.lean](../../lean/Enthymemata/BarStability.lean) | PROOF-CLOSED | 220 | 11 | used by 2 | Stability of the bar multiset on lists (S77) |
| [Enthymemata/PathPersistence.lean](../../lean/Enthymemata/PathPersistence.lean) | PROOF-CLOSED | 1445 | 100 | used by 2 | The path filtration of a value list, and its barcode (S68, S69, S74) |
| [Enthymemata/PeakBarcodeStability.lean](../../lean/Enthymemata/PeakBarcodeStability.lean) | PROOF-CLOSED | 644 | 35 | used by 4 | Stability of a curve's peak barcode, the gated count, and the confidence statement (S78 to S80) |
| [Enthymemata/PeakCountClosedEnds.lean](../../lean/Enthymemata/PeakCountClosedEnds.lean) | PROOF-CLOSED | 202 | 16 | leaf | S79d with both ends closed (S111) |
| [Enthymemata/PeakCountGate.lean](../../lean/Enthymemata/PeakCountGate.lean) | PROOF-CLOSED | 163 | 12 | used by 1 | S79's upper half needs the lower gate above `2ε` (S79d) |
| [Enthymemata/PersistenceLandscape.lean](../../lean/Enthymemata/PersistenceLandscape.lean) | PROOF-CLOSED | 490 | 33 | leaf | The persistence landscape of a bar multiset and its stability (S100, D5) |

#### A3. BAMRS Surface Carrier & Tensor Splines (12 files, 2770 lines, 126 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/BAMRS/BassCell.lean](../../lean/Enthymemata/BAMRS/BassCell.lean) | PROOF-CLOSED | 34 | 2 | leaf | BASS's expansion is a cell expansion (S89) |
| [Enthymemata/BAMRS/BernsteinCoefficients.lean](../../lean/Enthymemata/BAMRS/BernsteinCoefficients.lean) | PROOF-CLOSED | 174 | 7 | used by 1 | A cell's Bernstein coefficients (S87) |
| [Enthymemata/BAMRS/BothPartials.lean](../../lean/Enthymemata/BAMRS/BothPartials.lean) | PROOF-CLOSED | 323 | 16 | leaf | Both discard tests on a surface (S94) |
| [Enthymemata/BAMRS/CubicRidge.lean](../../lean/Enthymemata/BAMRS/CubicRidge.lean) | PROOF-CLOSED | 471 | 23 | leaf | The ridge on a bicubic cell, and its folds (S57) |
| [Enthymemata/BAMRS/EdgeStep.lean](../../lean/Enthymemata/BAMRS/EdgeStep.lean) | PROOF-CLOSED | 276 | 13 | used by 1 | S87's edge step |
| [Enthymemata/BAMRS/MultiAffine.lean](../../lean/Enthymemata/BAMRS/MultiAffine.lean) | PROOF-CLOSED | 349 | 14 | leaf | Degree-1 surfaces (S56) |
| [Enthymemata/BAMRS/SmoothAgreement.lean](../../lean/Enthymemata/BAMRS/SmoothAgreement.lean) | PROOF-CLOSED | 91 | 4 | used by 1 | Agreement of order r from smoothness (S88) |
| [Enthymemata/BAMRS/StratifiedCandidates.lean](../../lean/Enthymemata/BAMRS/StratifiedCandidates.lean) | PROOF-CLOSED | 344 | 12 | used by 1 | The stratified candidate set (S58) |
| [Enthymemata/BAMRS/SurfaceCarrier.lean](../../lean/Enthymemata/BAMRS/SurfaceCarrier.lean) | PROOF-CLOSED | 392 | 18 | used by 5 | The surface carrier and its restrictions (S55) |
| [Enthymemata/BAMRS/TensorBand.lean](../../lean/Enthymemata/BAMRS/TensorBand.lean) | PROOF-CLOSED | 52 | 3 | used by 1 | The tensor premise and the surface band (S86a) |
| [Enthymemata/BAMRS/TensorDraw.lean](../../lean/Enthymemata/BAMRS/TensorDraw.lean) | PROOF-CLOSED | 158 | 7 | used by 1 | A tensor draw is a surface of the carrier (S86b) |
| [Lemmas/BamrsKroneckerGram.lean](../../lean/Lemmas/BamrsKroneckerGram.lean) | Lemmas | 106 | 7 | leaf | The Kronecker Gram (S5) |

#### A4. Reversible-Jump MCMC, Tempering Scan & Mixing (30 files, 10340 lines, 578 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/ReversibleJump/AcceptOnly.lean](../../lean/Enthymemata/ReversibleJump/AcceptOnly.lean) | PROOF-CLOSED | 113 | 6 | leaf | Repeating until acceptance changes the target (S64) |
| [Enthymemata/ReversibleJump/Bottleneck.lean](../../lean/Enthymemata/ReversibleJump/Bottleneck.lean) | PROOF-CLOSED | 193 | 21 | used by 2 | A bottleneck bounds every Poincaré constant (S104) |
| [Enthymemata/ReversibleJump/BottleneckLower.lean](../../lean/Enthymemata/ReversibleJump/BottleneckLower.lean) | PROOF-CLOSED | 371 | 9 | used by 1 | The lower half of the bottleneck theorem (S117) |
| [Enthymemata/ReversibleJump/CanonicalPaths.lean](../../lean/Enthymemata/ReversibleJump/CanonicalPaths.lean) | PROOF-CLOSED | 551 | 29 | used by 1 | A Poincaré constant from paths (S105) |
| [Enthymemata/ReversibleJump/ComposedLifts.lean](../../lean/Enthymemata/ReversibleJump/ComposedLifts.lean) | PROOF-CLOSED | 116 | 8 | used by 1 | The product kernel is the composed lifts (S108) |
| [Enthymemata/ReversibleJump/Convergence.lean](../../lean/Enthymemata/ReversibleJump/Convergence.lean) | PROOF-CLOSED | 369 | 13 | used by 2 | Convergence on a finite candidate set (S99) |
| [Enthymemata/ReversibleJump/CornerMass.lean](../../lean/Enthymemata/ReversibleJump/CornerMass.lean) | PROOF-CLOSED | 80 | 3 | leaf | The corner mass (S65) |
| [Enthymemata/ReversibleJump/CountSchedule.lean](../../lean/Enthymemata/ReversibleJump/CountSchedule.lean) | PROOF-CLOSED | 86 | 4 | used by 1 | The schedule cancels the count law (S61) |
| [Enthymemata/ReversibleJump/DirichletForm.lean](../../lean/Enthymemata/ReversibleJump/DirichletForm.lean) | PROOF-CLOSED | 262 | 20 | used by 1 | The flows are a Dirichlet form (S103) |
| [Enthymemata/ReversibleJump/EigenLowerBound.lean](../../lean/Enthymemata/ReversibleJump/EigenLowerBound.lean) | PROOF-CLOSED | 193 | 9 | used by 1 | An eigenvalue bounds mixing from below (S119) |
| [Enthymemata/ReversibleJump/FlowOrder.lean](../../lean/Enthymemata/ReversibleJump/FlowOrder.lean) | PROOF-CLOSED | 271 | 18 | used by 1 | The usual acceptance, the mixed proposal and the schedule, ordered by flow (S101) |
| [Enthymemata/ReversibleJump/GateChain.lean](../../lean/Enthymemata/ReversibleJump/GateChain.lean) | PROOF-CLOSED | 304 | 22 | leaf | The gate's family as a chain on a candidate set (S109) |
| [Enthymemata/ReversibleJump/Irreducible.lean](../../lean/Enthymemata/ReversibleJump/Irreducible.lean) | PROOF-CLOSED | 375 | 22 | used by 2 | The sampler reaches its whole support (S96, S97) |
| [Enthymemata/ReversibleJump/MatrixKernel.lean](../../lean/Enthymemata/ReversibleJump/MatrixKernel.lean) | PROOF-CLOSED | 237 | 12 | leaf | The finite case of S114, and a witness that is not degenerate (S132) |
| [Enthymemata/ReversibleJump/MeanSquare.lean](../../lean/Enthymemata/ReversibleJump/MeanSquare.lean) | PROOF-CLOSED | 503 | 28 | used by 1 | Draw averages converge in mean square at rate 1/n (S102) |
| [Enthymemata/ReversibleJump/MeasurableConvergence.lean](../../lean/Enthymemata/ReversibleJump/MeasurableConvergence.lean) | PROOF-CLOSED | 419 | 23 | used by 2 | Convergence on a measurable space (S114) |
| [Enthymemata/ReversibleJump/MovePairs.lean](../../lean/Enthymemata/ReversibleJump/MovePairs.lean) | PROOF-CLOSED | 297 | 20 | used by 3 | A chain that selects among move pairs (S62), and the source's `k = 0` pair (S63) |
| [Enthymemata/ReversibleJump/PathChebyshev.lean](../../lean/Enthymemata/ReversibleJump/PathChebyshev.lean) | PROOF-CLOSED | 181 | 5 | leaf | Theorem 12.21 as a probability (S115) |
| [Enthymemata/ReversibleJump/PathLaw.lean](../../lean/Enthymemata/ReversibleJump/PathLaw.lean) | PROOF-CLOSED | 354 | 22 | used by 2 | The law of a path, and S102's matrix form as an expected square (S107) |
| [Enthymemata/ReversibleJump/PoincareVariance.lean](../../lean/Enthymemata/ReversibleJump/PoincareVariance.lean) | PROOF-CLOSED | 964 | 71 | used by 2 | Draw averages with a Poincaré constant (S106) |
| [Enthymemata/ReversibleJump/ProductScan.lean](../../lean/Enthymemata/ReversibleJump/ProductScan.lean) | PROOF-CLOSED | 613 | 39 | used by 3 | The scan on the product kernel, and its convergence (S98, S99c) |
| [Enthymemata/ReversibleJump/ReadoutRule.lean](../../lean/Enthymemata/ReversibleJump/ReadoutRule.lean) | PROOF-CLOSED | 187 | 7 | leaf | The readout rule (S59) |
| [Enthymemata/ReversibleJump/RedrawRung.lean](../../lean/Enthymemata/ReversibleJump/RedrawRung.lean) | PROOF-CLOSED | 155 | 6 | leaf | A reference rung (S110) |
| [Enthymemata/ReversibleJump/ScanRate.lean](../../lean/Enthymemata/ReversibleJump/ScanRate.lean) | PROOF-CLOSED | 863 | 47 | leaf | The scan's rate in L² (S120) |
| [Enthymemata/ReversibleJump/SpectralGap.lean](../../lean/Enthymemata/ReversibleJump/SpectralGap.lean) | PROOF-CLOSED | 387 | 15 | used by 1 | The gap is an eigenvalue (S116), and it bounds mixing from below (S119d) |
| [Enthymemata/ReversibleJump/TargetForm.lean](../../lean/Enthymemata/ReversibleJump/TargetForm.lean) | PROOF-CLOSED | 393 | 18 | used by 1 | The target's form (S60) |
| [Enthymemata/ReversibleJump/TemperingScan.lean](../../lean/Enthymemata/ReversibleJump/TemperingScan.lean) | PROOF-CLOSED | 383 | 27 | used by 1 | A scan with exchanges is stationary for the product target (S98) |
| [Enthymemata/ReversibleJump/TwoStepMixing.lean](../../lean/Enthymemata/ReversibleJump/TwoStepMixing.lean) | PROOF-CLOSED | 546 | 23 | used by 1 | Mixing from the two-step constant (S118) |
| [Enthymemata/ReversibleJump/UnitInfoDensity.lean](../../lean/Enthymemata/ReversibleJump/UnitInfoDensity.lean) | PROOF-CLOSED | 418 | 23 | leaf | The density of E2's marginal (S134) |
| [Enthymemata/ReversibleJump/UnitInfoMarginal.lean](../../lean/Enthymemata/ReversibleJump/UnitInfoMarginal.lean) | PROOF-CLOSED | 156 | 8 | used by 1 | E2's marginal at the unit-information prior (S121) |

#### A5a. BASS Sensitivity, Structure, Contraction & Guarded Estimators (7 files, 4063 lines, 193 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/BassContractionCover.lean](../../lean/Enthymemata/BassContractionCover.lean) | PROOF-CLOSED | 749 | 22 | used by 1 | BASS — a union of subspaces' balls has a local cover free of `r` |
| [Enthymemata/BassIntegrals.lean](../../lean/Enthymemata/BassIntegrals.lean) | PROOF-CLOSED | 569 | 29 | used by 1 | BASS — the integral statements (SG-3 continuous, SG-4(b) with its tensor form) |
| [Enthymemata/BassSensitivity.lean](../../lean/Enthymemata/BassSensitivity.lean) | PROOF-CLOSED | 1204 | 65 | used by 2 | BASS — sensitivity as a Markov generator (SG-1, SG-2(a), SG-3, SG-4, SG-5) |
| [Enthymemata/BassStructureChain.lean](../../lean/Enthymemata/BassStructureChain.lean) | PROOF-CLOSED | 388 | 21 | used by 3 | BASS — the structure chain (SC-1, SC-2, SC-3) |
| [Enthymemata/GuardedEstimator.lean](../../lean/Enthymemata/GuardedEstimator.lean) | PROOF-CLOSED | 567 | 25 | used by 1 | BASS — estimators that stay valid whatever the emulator does (GE-1, GE-2, GE-3) |
| [Lemmas/BassGaussianResponse.lean](../../lean/Lemmas/BassGaussianResponse.lean) | Lemmas | 94 | 3 | used by 1 | The Gaussian law of the BASS linear response |
| [Lemmas/BassWhitenedMarginal.lean](../../lean/Lemmas/BassWhitenedMarginal.lean) | Lemmas | 492 | 28 | used by 1 | The whitened marginal (S4) |

#### A5b. Active Subspaces (Projection Mean, Poincaré, Refit) (7 files, 3148 lines, 142 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/ActiveSubspace/ContinuousPoincare.lean](../../lean/Enthymemata/ActiveSubspace/ContinuousPoincare.lean) | PROOF-CLOSED | 858 | 32 | used by 1 | Active subspaces — the matrix check on continuous laws (AS-2(d)) |
| [Enthymemata/ActiveSubspace/DirectionMoves.lean](../../lean/Enthymemata/ActiveSubspace/DirectionMoves.lean) | PROOF-CLOSED | 329 | 17 | leaf | Active subspaces — E36's direction moves (AS-3) |
| [Enthymemata/ActiveSubspace/MatrixPoincare.lean](../../lean/Enthymemata/ActiveSubspace/MatrixPoincare.lean) | PROOF-CLOSED | 252 | 17 | used by 1 | Active subspaces — the matrix Poincaré check (AS-2) |
| [Enthymemata/ActiveSubspace/ProductVariance.lean](../../lean/Enthymemata/ActiveSubspace/ProductVariance.lean) | PROOF-CLOSED | 332 | 11 | used by 1 | Active subspaces — Efron–Stein on a product of probability measures (AS-2(d)(ii)) |
| [Enthymemata/ActiveSubspace/ProjectionMean.lean](../../lean/Enthymemata/ActiveSubspace/ProjectionMean.lean) | PROOF-CLOSED | 337 | 23 | used by 2 | Active subspaces — the projection mean over mixed ranks (AS-1) |
| [Enthymemata/ActiveSubspace/Refit.lean](../../lean/Enthymemata/ActiveSubspace/Refit.lean) | PROOF-CLOSED | 532 | 30 | leaf | Active subspaces — rotate-and-refit's non-invariance (AS-4) |
| [Enthymemata/ActiveSubspace/WeightedPoincare.lean](../../lean/Enthymemata/ActiveSubspace/WeightedPoincare.lean) | PROOF-CLOSED | 508 | 12 | leaf | Active subspaces — weighted Poincaré on an interval (AS-2(e), AS-2(g)) |

#### A6. BAPS Penalized System Admission (1 files, 1733 lines, 111 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/PenalizedAdmission.lean](../../lean/Enthymemata/PenalizedAdmission.lean) | PROOF-CLOSED | 1733 | 111 | leaf | A penalized system's admission (PA-5 to PA-7) |

#### A7. BGP Unknown-Variance Posterior Contraction (5 files, 3203 lines, 97 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/BgpCovering.lean](../../lean/Enthymemata/BgpCovering.lean) | PROOF-CLOSED | 188 | 7 | used by 2 | BGP-4, UV-4a — covering a scaled family and an interval |
| [Enthymemata/BgpGaussianKL.lean](../../lean/Enthymemata/BgpGaussianKL.lean) | PROOF-CLOSED | 524 | 26 | used by 1 | BGP-4, UV-1c — the Gaussian KL divergence and log-ratio variance in closed form |
| [Enthymemata/BgpGaussianTails.lean](../../lean/Enthymemata/BgpGaussianTails.lean) | PROOF-CLOSED | 399 | 9 | used by 1 | BGP-4, UV-5 — Gaussian tail bounds for the tests |
| [Enthymemata/BgpUnknownVariance.lean](../../lean/Enthymemata/BgpUnknownVariance.lean) | PROOF-CLOSED | 259 | 8 | used by 1 | BGP-4 — bookkeeping lemmas for contraction with an unknown noise variance |
| [Enthymemata/BgpUnknownVarianceTheorem.lean](../../lean/Enthymemata/BgpUnknownVarianceTheorem.lean) | apologizing | 1833 | 47 | leaf | BGP-4, UV-6 — posterior contraction with an unknown noise variance (enthymema) |

#### A8. Conformal Validity & RoBAS-Full Dawson Bounds (2 files, 17829 lines, 657 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/ConformalDawson.lean](../../lean/Enthymemata/ConformalDawson.lean) | PROOF-CLOSED | 5755 | 128 | leaf | RoBAS-Full's four Dawson bounds, proved |
| [Enthymemata/ConformalValidity.lean](../../lean/Enthymemata/ConformalValidity.lean) | PROOF-CLOSED | 12074 | 529 | used by 3 | Conformal validity (CB-1 to CB-4, E35's M-1 and M-2, and slice 9's cross-fitted forms) |

#### A9. Open Stability Axiom Stubs (2 files, 302 lines, 11 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/Stability.lean](../../lean/Enthymemata/Stability.lean) | apologizing | 90 | 3 | used by 1 | 0. Abstract stand-ins for the TDA-layer objects (as Bifiltration.lean does for the measure). |
| [Enthymemata/StabilityOnDomain.lean](../../lean/Enthymemata/StabilityOnDomain.lean) | apologizing | 212 | 8 | leaf | The stability input on a domain (S66) |

### B. Audio & Signal Processing

#### B1. Phaseless Recovery, Noise Laws & Core Time-Frequency (24 files, 4848 lines, 248 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/TimeFrequency/FinitePowerMeasurements.lean](../../lean/Enthymemata/TimeFrequency/FinitePowerMeasurements.lean) | PROOF-CLOSED | 237 | 16 | used by 2 | Finite real waveforms observed through specified complex Fourier cells |
| [Enthymemata/TimeFrequency/FullGridHann.lean](../../lean/Enthymemata/TimeFrequency/FullGridHann.lean) | PROOF-CLOSED | 300 | 12 | leaf | Full-grid periodic Hann frames on a zero-extended real waveform |
| [Enthymemata/TimeFrequency/MeasuredStability.lean](../../lean/Enthymemata/TimeFrequency/MeasuredStability.lean) | PROOF-CLOSED | 304 | 19 | used by 1 | Stability in the retained finite power and log-power vectors |
| [Enthymemata/TimeFrequency/OffModelDecoding.lean](../../lean/Enthymemata/TimeFrequency/OffModelDecoding.lean) | PROOF-CLOSED | 329 | 22 | leaf | Decoding a signal that lies off the model (S34) |
| [Enthymemata/TimeFrequency/PairedViewLaws.lean](../../lean/Enthymemata/TimeFrequency/PairedViewLaws.lean) | PROOF-CLOSED | 181 | 15 | used by 1 | Identification from the labeled views of the same real waveform |
| [Enthymemata/TimeFrequency/TwoSampleRecovery.lean](../../lean/Enthymemata/TimeFrequency/TwoSampleRecovery.lean) | PROOF-CLOSED | 191 | 9 | used by 5 | Finite real phase recovery from one- and two-sample views |
| [Enthymemata/TimeFrequency/UnpairedModels.lean](../../lean/Enthymemata/TimeFrequency/UnpairedModels.lean) | PROOF-CLOSED | 255 | 18 | used by 1 | Identification from separate labeled views on a finite dictionary |
| [Enthymemata/TimeFrequency/WeightedSignCut.lean](../../lean/Enthymemata/TimeFrequency/WeightedSignCut.lean) | PROOF-CLOSED | 284 | 18 | used by 1 | Sharp conditioning of edge products at fixed real amplitudes |
| [Lemmas/TimeFrequency/CircularGaussianPowers.lean](../../lean/Lemmas/TimeFrequency/CircularGaussianPowers.lean) | Lemmas | 170 | 8 | leaf | The powers of a correlated unit circular complex Gaussian pair |
| [Lemmas/TimeFrequency/Contraction.lean](../../lean/Lemmas/TimeFrequency/Contraction.lean) | Lemmas | 121 | 3 | used by 1 | Contraction from a regularity inequality (S6) |
| [Lemmas/TimeFrequency/DilogKernel.lean](../../lean/Lemmas/TimeFrequency/DilogKernel.lean) | Lemmas | 120 | 4 | used by 1 | Evaluation of the bivariate log-power covariance kernel |
| [Lemmas/TimeFrequency/ExponentialMaximum.lean](../../lean/Lemmas/TimeFrequency/ExponentialMaximum.lean) | Lemmas | 101 | 5 | leaf | The maximum of a sample of independent unit exponentials |
| [Lemmas/TimeFrequency/FlatnessBound.lean](../../lean/Lemmas/TimeFrequency/FlatnessBound.lean) | Lemmas | 292 | 13 | leaf | The flatness bound (S3) |
| [Lemmas/TimeFrequency/GaussianComplexPowers.lean](../../lean/Lemmas/TimeFrequency/GaussianComplexPowers.lean) | Lemmas | 147 | 4 | leaf | Power covariance of a centered, potentially improper complex Gaussian pair |
| [Lemmas/TimeFrequency/GaussianFourthMoment.lean](../../lean/Lemmas/TimeFrequency/GaussianFourthMoment.lean) | Lemmas | 142 | 5 | used by 2 | The Gaussian fourth moment and its polarization |
| [Lemmas/TimeFrequency/GaussianQuadraticVariance.lean](../../lean/Lemmas/TimeFrequency/GaussianQuadraticVariance.lean) | Lemmas | 78 | 4 | leaf | Isserlis for the coordinates of a Gaussian vector, and the variance of its quadratic form |
| [Lemmas/TimeFrequency/LogLaplace.lean](../../lean/Lemmas/TimeFrequency/LogLaplace.lean) | Lemmas | 118 | 4 | used by 1 | Logarithms from Laplace transforms on the positive half-line |
| [Lemmas/TimeFrequency/LogPowerCovariance.lean](../../lean/Lemmas/TimeFrequency/LogPowerCovariance.lean) | Lemmas | 356 | 12 | used by 2 | The covariance of log powers (S10) and powers of a non-circular pair (S11) |
| [Lemmas/TimeFrequency/LogPowerLaplaceLaw.lean](../../lean/Lemmas/TimeFrequency/LogPowerLaplaceLaw.lean) | Lemmas | 248 | 10 | used by 1 | The log-power covariance from the joint Laplace transform |
| [Lemmas/TimeFrequency/PeakOfExponentials.lean](../../lean/Lemmas/TimeFrequency/PeakOfExponentials.lean) | Lemmas | 75 | 2 | used by 1 | The peak of `n` independent unit exponentials (S12) |
| [Lemmas/TimeFrequency/PhasePropagation.lean](../../lean/Lemmas/TimeFrequency/PhasePropagation.lean) | Lemmas | 218 | 10 | used by 2 | Phase propagation on a connected graph (S1) |
| [Lemmas/TimeFrequency/QuadraticFormVariance.lean](../../lean/Lemmas/TimeFrequency/QuadraticFormVariance.lean) | Lemmas | 192 | 7 | used by 1 | The variance of a Gaussian quadratic form (S15) |
| [Lemmas/TimeFrequency/WindowScaling.lean](../../lean/Lemmas/TimeFrequency/WindowScaling.lean) | Lemmas | 213 | 16 | leaf | Window scaling (S2) |
| [Lemmas/TimeFrequency/WindowTurnover.lean](../../lean/Lemmas/TimeFrequency/WindowTurnover.lean) | Lemmas | 176 | 12 | leaf | The rectangular window's turnover (S13) |

#### B2. Uncertainty, Additive Energy, Hadamard & Partial Support Recovery (9 files, 2957 lines, 145 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/PartialSupportRecovery.lean](../../lean/Enthymemata/PartialSupportRecovery.lean) | PROOF-CLOSED | 313 | 17 | leaf | Recovery with a partly known support (S33) |
| [Enthymemata/TimeFrequency/AdditiveEnergyCounts.lean](../../lean/Enthymemata/TimeFrequency/AdditiveEnergyCounts.lean) | PROOF-CLOSED | 490 | 19 | used by 1 | Counting the additive energy (S40) |
| [Enthymemata/TimeFrequency/FourierComb.lean](../../lean/Enthymemata/TimeFrequency/FourierComb.lean) | PROOF-CLOSED | 252 | 12 | used by 2 | The comb (S39) |
| [Enthymemata/TimeFrequency/FourierSampleRecovery.lean](../../lean/Enthymemata/TimeFrequency/FourierSampleRecovery.lean) | PROOF-CLOSED | 97 | 4 | leaf | Fourier samples on an arbitrary set (S43) |
| [Enthymemata/TimeFrequency/FourierUncertainty.lean](../../lean/Enthymemata/TimeFrequency/FourierUncertainty.lean) | PROOF-CLOSED | 290 | 15 | used by 2 | Two bases cannot both be sparse (S39) |
| [Enthymemata/TimeFrequency/HadamardCosets.lean](../../lean/Enthymemata/TimeFrequency/HadamardCosets.lean) | PROOF-CLOSED | 321 | 30 | used by 1 | Every Hadamard sampling set misses a sparse vector: subgroups and cosets (S44) |
| [Enthymemata/TimeFrequency/HadamardLowerBound.lean](../../lean/Enthymemata/TimeFrequency/HadamardLowerBound.lean) | PROOF-CLOSED | 824 | 27 | leaf | A coset inside every dense set, and the Hadamard sample count (S44) |
| [Enthymemata/TimeFrequency/RandomTimeEnergy.lean](../../lean/Enthymemata/TimeFrequency/RandomTimeEnergy.lean) | PROOF-CLOSED | 163 | 10 | leaf | The energy of a flat spectrum at random times (S45) |
| [Enthymemata/TimeFrequency/SampleEnergy.lean](../../lean/Enthymemata/TimeFrequency/SampleEnergy.lean) | PROOF-CLOSED | 207 | 11 | used by 1 | The fourth moment of a random time sample is an additive energy (S40) |

#### B3. Context Trees, Depth-Four Design & Memory-Depth Evidence (24 files, 4545 lines, 244 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/TimeFrequency/ContextTreeCollision.lean](../../lean/Enthymemata/TimeFrequency/ContextTreeCollision.lean) | PROOF-CLOSED | 428 | 23 | used by 1 | Stationary binary sources indistinguishable by every rectangular power vector |
| [Enthymemata/TimeFrequency/ContextTreeFourier.lean](../../lean/Enthymemata/TimeFrequency/ContextTreeFourier.lean) | PROOF-CLOSED | 137 | 9 | used by 3 | The full rectangular Fourier-power vector and its asymmetric control |
| [Enthymemata/TimeFrequency/ContextTreeRecovery.lean](../../lean/Enthymemata/TimeFrequency/ContextTreeRecovery.lean) | PROOF-CLOSED | 363 | 15 | used by 1 | Finite block reconstruction for stationary binary sources |
| [Enthymemata/TimeFrequency/DepthFourCompletion.lean](../../lean/Enthymemata/TimeFrequency/DepthFourCompletion.lean) | PROOF-CLOSED | 246 | 9 | used by 2 | Completing the depth-four binary observation design |
| [Enthymemata/TimeFrequency/DepthFourPrediction.lean](../../lean/Enthymemata/TimeFrequency/DepthFourPrediction.lean) | PROOF-CLOSED | 305 | 19 | used by 1 | Exact predictive cost of the stationary Fourier ambiguity |
| [Enthymemata/TimeFrequency/DepthFourSharpness.lean](../../lean/Enthymemata/TimeFrequency/DepthFourSharpness.lean) | PROOF-CLOSED | 210 | 14 | used by 1 | Two tapers are necessary within the four-site indicator class |
| [Enthymemata/TimeFrequency/DepthFourStationary.lean](../../lean/Enthymemata/TimeFrequency/DepthFourStationary.lean) | PROOF-CLOSED | 202 | 12 | used by 1 | Positive stationary witnesses for the depth-four measurement design |
| [Enthymemata/TimeFrequency/MemoryDepthBounds.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthBounds.lean) | PROOF-CLOSED | 177 | 6 | used by 1 | Uniform finite-sample transition bounds with rare-history dependence |
| [Enthymemata/TimeFrequency/MemoryDepthConcentration.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthConcentration.lean) | PROOF-CLOSED | 127 | 9 | used by 2 | Finite concentration tools for history-conditioned transition estimates |
| [Enthymemata/TimeFrequency/MemoryDepthConfidence.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthConfidence.lean) | PROOF-CLOSED | 186 | 13 | used by 2 | Supported depths and simultaneous source-law confidence bands |
| [Enthymemata/TimeFrequency/MemoryDepthCounts.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthCounts.lean) | PROOF-CLOSED | 148 | 9 | used by 1 | Counts, visits, and transition errors in independent history-response records |
| [Enthymemata/TimeFrequency/MemoryDepthEmpirical.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthEmpirical.lean) | PROOF-CLOSED | 139 | 6 | used by 1 | Sampling errors for bounded power summaries on separate independent views |
| [Enthymemata/TimeFrequency/MemoryDepthEvidence.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthEvidence.lean) | PROOF-CLOSED | 48 | 2 | leaf | Observation budgets for detecting the stationary depth-d alternative |
| [Enthymemata/TimeFrequency/MemoryDepthLikelihood.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthLikelihood.lean) | PROOF-CLOSED | 188 | 13 | used by 2 | Finite observed likelihoods for the all-depth source pair |
| [Enthymemata/TimeFrequency/MemoryDepthObservations.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthObservations.lean) | PROOF-CLOSED | 192 | 13 | used by 2 | Actual separate-view laws for the all-depth Fourier collision |
| [Enthymemata/TimeFrequency/MemoryDepthPaired.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthPaired.lean) | PROOF-CLOSED | 186 | 13 | used by 1 | Paired adjacent powers recover a sign-symmetric block experiment |
| [Enthymemata/TimeFrequency/MemoryDepthPowerConfidence.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthPowerConfidence.lean) | PROOF-CLOSED | 160 | 9 | leaf | Valid source confidence sets from the unpaired depth-four experiment |
| [Enthymemata/TimeFrequency/MemoryDepthPrediction.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthPrediction.lean) | PROOF-CLOSED | 63 | 3 | used by 1 | Prediction tolerance despite uncertainty about deeper memory |
| [Enthymemata/TimeFrequency/MemoryDepthReconstruction.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthReconstruction.lean) | PROOF-CLOSED | 240 | 8 | used by 2 | Explicit depth-four inversion from eight normalized power summaries |
| [Enthymemata/TimeFrequency/MemoryDepthStability.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthStability.lean) | PROOF-CLOSED | 136 | 8 | used by 1 | Quantified error propagation through the depth-four inversion |
| [Enthymemata/TimeFrequency/MemoryDepthTesting.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthTesting.lean) | PROOF-CLOSED | 159 | 10 | used by 2 | Necessary taper-bit budgets, including randomized decisions |
| [Enthymemata/TimeFrequency/MemoryDepthTree.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthTree.lean) | PROOF-CLOSED | 124 | 5 | used by 1 | Exact suffix-tree recovery from paired powers and separated transitions |
| [Enthymemata/TimeFrequency/MemoryDepthUnpaired.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthUnpaired.lean) | PROOF-CLOSED | 160 | 5 | used by 1 | The six-view depth-four sampling experiment |
| [Enthymemata/TimeFrequency/MemoryDepthUpper.lean](../../lean/Enthymemata/TimeFrequency/MemoryDepthUpper.lean) | PROOF-CLOSED | 221 | 11 | used by 2 | Sufficient budgets for the finite taper-bit experiment |

#### B4a. Predictive Activity & Information Retention (8 files, 792 lines, 52 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/TimeFrequency/PredictiveActivityBits.lean](../../lean/Enthymemata/TimeFrequency/PredictiveActivityBits.lean) | PROOF-CLOSED | 71 | 3 | used by 1 | Joint activity loss in bits, with an encoded-law probability floor |
| [Enthymemata/TimeFrequency/PredictiveActivityCore.lean](../../lean/Enthymemata/TimeFrequency/PredictiveActivityCore.lean) | PROOF-CLOSED | 90 | 6 | used by 1 | Finite joint activity laws and the three observable targets |
| [Enthymemata/TimeFrequency/PredictiveActivityEntropy.lean](../../lean/Enthymemata/TimeFrequency/PredictiveActivityEntropy.lean) | PROOF-CLOSED | 67 | 4 | used by 1 | Conditional entropy bookkeeping for a frozen representation |
| [Enthymemata/TimeFrequency/PredictiveActivityObstruction.lean](../../lean/Enthymemata/TimeFrequency/PredictiveActivityObstruction.lean) | PROOF-CLOSED | 146 | 13 | leaf | A one-bit obstruction to marginal future-activity objectives |
| [Enthymemata/TimeFrequency/PredictiveActivityProjection.lean](../../lean/Enthymemata/TimeFrequency/PredictiveActivityProjection.lean) | PROOF-CLOSED | 122 | 8 | used by 4 | Conditional projection on a frozen finite encoder |
| [Enthymemata/TimeFrequency/PredictiveActivityRetention.lean](../../lean/Enthymemata/TimeFrequency/PredictiveActivityRetention.lean) | PROOF-CLOSED | 114 | 5 | used by 1 | Three-head population excess controls the encoded joint activity law |
| [Enthymemata/TimeFrequency/PredictiveInformationContext.lean](../../lean/Enthymemata/TimeFrequency/PredictiveInformationContext.lean) | PROOF-CLOSED | 59 | 5 | leaf | The all-depth context-tree collision hides positive incremental information |
| [Enthymemata/TimeFrequency/PredictiveInformationPositive.lean](../../lean/Enthymemata/TimeFrequency/PredictiveInformationPositive.lean) | PROOF-CLOSED | 123 | 8 | used by 1 | Strictly positive predictive information from a lost conditional distinction |

#### B4b. Speaker Geometry & Harmonic Phase (2 files, 3303 lines, 179 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/TimeFrequency/HarmonicPhase.lean](../../lean/Enthymemata/TimeFrequency/HarmonicPhase.lean) | PROOF-CLOSED | 1884 | 84 | used by 1 | When does a weak fundamental put a harmonic phase teacher in the right basin? |
| [Enthymemata/TimeFrequency/SpeakerGeometry.lean](../../lean/Enthymemata/TimeFrequency/SpeakerGeometry.lean) | PROOF-CLOSED | 1419 | 95 | leaf | What speaker geometry must a predictive encoder preserve? (wavelet-speakers slice 4) |

#### B5a. Haar Wavelet Channels, Geometry & Noise (8 files, 1075 lines, 59 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/TimeFrequency/HaarChannels.lean](../../lean/Enthymemata/TimeFrequency/HaarChannels.lean) | PROOF-CLOSED | 132 | 8 | leaf | Harmonic amplitude channels and the ambiguity in source balance |
| [Enthymemata/TimeFrequency/HaarFamilies.lean](../../lean/Enthymemata/TimeFrequency/HaarFamilies.lean) | PROOF-CLOSED | 242 | 23 | used by 3 | Gain-normalized families at a fixed articulation context |
| [Enthymemata/TimeFrequency/HaarFamilyNoise.lean](../../lean/Enthymemata/TimeFrequency/HaarFamilyNoise.lean) | PROOF-CLOSED | 161 | 7 | leaf | Perturbing a raw block before computing normalized Haar energies |
| [Enthymemata/TimeFrequency/HaarFourierControl.lean](../../lean/Enthymemata/TimeFrequency/HaarFourierControl.lean) | PROOF-CLOSED | 78 | 3 | leaf | Full-block rectangular Fourier control for the two-scale collision |
| [Enthymemata/TimeFrequency/HaarGains.lean](../../lean/Enthymemata/TimeFrequency/HaarGains.lean) | PROOF-CLOSED | 81 | 2 | used by 1 | Exact responses at bins 3, 6, 4, and 8 |
| [Enthymemata/TimeFrequency/HaarGeometry.lean](../../lean/Enthymemata/TimeFrequency/HaarGeometry.lean) | PROOF-CLOSED | 160 | 8 | used by 3 | Two-scale collision and three-scale separation on the harmonic family |
| [Enthymemata/TimeFrequency/HaarHarmonics.lean](../../lean/Enthymemata/TimeFrequency/HaarHarmonics.lean) | PROOF-CLOSED | 106 | 6 | used by 1 | Two harmonics in a circular block of 24 samples |
| [Enthymemata/TimeFrequency/HaarMeasurements.lean](../../lean/Enthymemata/TimeFrequency/HaarMeasurements.lean) | PROOF-CLOSED | 115 | 2 | used by 1 | Translation-averaged Haar measurements and their frequency gains |

#### B5b. Linked Profiles & Recording-Condition Confounding (5 files, 622 lines, 34 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/TimeFrequency/ProfileAcousticPairs.lean](../../lean/Enthymemata/TimeFrequency/ProfileAcousticPairs.lean) | PROOF-CLOSED | 125 | 8 | used by 1 | A path and its missing acoustic prediction |
| [Enthymemata/TimeFrequency/ProfileBinaryLaws.lean](../../lean/Enthymemata/TimeFrequency/ProfileBinaryLaws.lean) | PROOF-CLOSED | 147 | 9 | used by 1 | Two attainable harmonic fractions realizing complete pair laws |
| [Enthymemata/TimeFrequency/ProfilePairConfounding.lean](../../lean/Enthymemata/TimeFrequency/ProfilePairConfounding.lean) | PROOF-CLOSED | 79 | 3 | leaf | Holding the speaker fixed while crossing a binary recording condition |
| [Enthymemata/TimeFrequency/ProfilePairGraph.lean](../../lean/Enthymemata/TimeFrequency/ProfilePairGraph.lean) | PROOF-CLOSED | 144 | 8 | used by 1 | Recovering two contrasts from products on sampled context pairs |
| [Enthymemata/TimeFrequency/ProfilePairMoments.lean](../../lean/Enthymemata/TimeFrequency/ProfilePairMoments.lean) | PROOF-CLOSED | 127 | 6 | used by 1 | Balanced same-source pair laws and recovery of context-specific means |

#### B6. Acoustic Crossings & Heat-Kernel / GP Conditioning (12 files, 2879 lines, 147 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/TimeFrequency/ContinuationForecast.lean](../../lean/Enthymemata/TimeFrequency/ContinuationForecast.lean) | PROOF-CLOSED | 532 | 13 | used by 1 | Does a stated continuation probability agree with the held-back audio? (slice 6) |
| [Enthymemata/TimeFrequency/CrossingHarmonic.lean](../../lean/Enthymemata/TimeFrequency/CrossingHarmonic.lean) | PROOF-CLOSED | 161 | 17 | used by 1 | Dirichlet energy of the graph built from the masked crossing |
| [Enthymemata/TimeFrequency/CrossingHeatOperator.lean](../../lean/Enthymemata/TimeFrequency/CrossingHeatOperator.lean) | PROOF-CLOSED | 131 | 6 | used by 1 | Spectral resolution of the three-vertex reduced star before GP conditioning |
| [Enthymemata/TimeFrequency/CrossingHeatPrediction.lean](../../lean/Enthymemata/TimeFrequency/CrossingHeatPrediction.lean) | PROOF-CLOSED | 200 | 12 | used by 1 | Conditioning on the two anchors of the reduced heat kernel |
| [Enthymemata/TimeFrequency/CrossingHeatScore.lean](../../lean/Enthymemata/TimeFrequency/CrossingHeatScore.lean) | PROOF-CLOSED | 123 | 5 | leaf | Certified fixed-tuning GP and harmonic predictions on the same masked recording |
| [Enthymemata/TimeFrequency/CrossingObservation.lean](../../lean/Enthymemata/TimeFrequency/CrossingObservation.lean) | PROOF-CLOSED | 115 | 10 | used by 1 | From masked samples to a weighted history edge |
| [Enthymemata/TimeFrequency/CrossingReliability.lean](../../lean/Enthymemata/TimeFrequency/CrossingReliability.lean) | PROOF-CLOSED | 208 | 16 | used by 2 | Squared loss under a balanced, fallible historical cue |
| [Enthymemata/TimeFrequency/CrossingResolution.lean](../../lean/Enthymemata/TimeFrequency/CrossingResolution.lean) | PROOF-CLOSED | 466 | 17 | used by 2 | At valid coverage, how often must a teacher admit both continuations? (slice 7) |
| [Enthymemata/TimeFrequency/CrossingWaveform.lean](../../lean/Enthymemata/TimeFrequency/CrossingWaveform.lean) | PROOF-CLOSED | 148 | 9 | used by 1 | Rectangular Fourier measurements of a 64-sample acoustic crossing |
| [Enthymemata/TimeFrequency/FeatureLifts.lean](../../lean/Enthymemata/TimeFrequency/FeatureLifts.lean) | PROOF-CLOSED | 123 | 8 | leaf | The axes that remove a crossing |
| [Enthymemata/TimeFrequency/PosteriorHistoryValue.lean](../../lean/Enthymemata/TimeFrequency/PosteriorHistoryValue.lean) | PROOF-CLOSED | 247 | 13 | leaf | What is the value of hearing one more crossing before choosing a history weight? (slice 8) |
| [Enthymemata/TimeFrequency/SequentialGain.lean](../../lean/Enthymemata/TimeFrequency/SequentialGain.lean) | PROOF-CLOSED | 425 | 21 | leaf | Did history at the deployed strength reduce held-back loss? (slice 5) |

#### B7. Conformal Audio (Bands, Transport, Risk & Anytime Alarms) (6 files, 2113 lines, 95 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/TimeFrequency/AlarmFromScores.lean](../../lean/Enthymemata/TimeFrequency/AlarmFromScores.lean) | PROOF-CLOSED | 439 | 23 | leaf | The conversation alarm from the scored observations (conformal-audio slice 5, the join) |
| [Enthymemata/TimeFrequency/AmbiguitySetSize.lean](../../lean/Enthymemata/TimeFrequency/AmbiguitySetSize.lean) | PROOF-CLOSED | 306 | 9 | used by 1 | The size of a valid set when short windows lose a sign (conformal-audio slice 2) |
| [Enthymemata/TimeFrequency/ConversationAlarm.lean](../../lean/Enthymemata/TimeFrequency/ConversationAlarm.lean) | PROOF-CLOSED | 484 | 26 | used by 1 | An anytime alarm on a stream of conversation scores (conformal-audio slice 5) |
| [Enthymemata/TimeFrequency/ConversationBand.lean](../../lean/Enthymemata/TimeFrequency/ConversationBand.lean) | PROOF-CLOSED | 356 | 19 | used by 3 | A held-back spectral band on a new conversation (conformal-audio slice 1) |
| [Enthymemata/TimeFrequency/EarlyStartRisk.lean](../../lean/Enthymemata/TimeFrequency/EarlyStartRisk.lean) | PROOF-CLOSED | 206 | 8 | leaf | Expected early-start loss on a recorded conversation (conformal-audio slice 4) |
| [Enthymemata/TimeFrequency/LatentTransport.lean](../../lean/Enthymemata/TimeFrequency/LatentTransport.lean) | PROOF-CLOSED | 322 | 10 | leaf | When synthetic latent coverage transfers to real audio (conformal-audio slice 3) |

#### B8a. Speech-Hearing Slices (Log-Power, Alternating Streams, Covariance) (5 files, 3533 lines, 229 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/TimeFrequency/AlternatingToneStreams.lean](../../lean/Enthymemata/TimeFrequency/AlternatingToneStreams.lean) | PROOF-CLOSED | 520 | 34 | used by 1 | One stream or two: alternating tones on the link graph (speech-hearing slice 3) |
| [Enthymemata/TimeFrequency/LogPowerUpdate.lean](../../lean/Enthymemata/TimeFrequency/LogPowerUpdate.lean) | PROOF-CLOSED | 600 | 36 | leaf | The log-power update in closed form (speech-hearing slice 1) |
| [Enthymemata/TimeFrequency/PowerReadingInformation.lean](../../lean/Enthymemata/TimeFrequency/PowerReadingInformation.lean) | PROOF-CLOSED | 934 | 84 | leaf | Information about log-power in one reading (speech-hearing slice 2) |
| [Enthymemata/TimeFrequency/SourcePowerIdentifiability.lean](../../lean/Enthymemata/TimeFrequency/SourcePowerIdentifiability.lean) | PROOF-CLOSED | 774 | 46 | leaf | Which source powers a covariance determines (speech-hearing slice 5) |
| [Enthymemata/TimeFrequency/StreamLength.lean](../../lean/Enthymemata/TimeFrequency/StreamLength.lean) | PROOF-CLOSED | 705 | 29 | leaf | Two streams over a long sequence (speech-hearing slice 6, parts 4 to 6) |

#### B8b. Multi-Talker Mixture Laws & Two-Channel Separation (13 files, 8740 lines, 578 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/TimeFrequency/CompoundMixtureLaws.lean](../../lean/Enthymemata/TimeFrequency/CompoundMixtureLaws.lean) | PROOF-CLOSED | 640 | 31 | used by 1 | One channel with single talk: compound laws |
| [Enthymemata/TimeFrequency/MixtureLawCyclicIdempotents.lean](../../lean/Enthymemata/TimeFrequency/MixtureLawCyclicIdempotents.lean) | PROOF-CLOSED | 270 | 15 | leaf | Idempotents of the real group algebra of a cyclic group, and the twins of a unit law |
| [Enthymemata/TimeFrequency/MixtureLawMeasures.lean](../../lean/Enthymemata/TimeFrequency/MixtureLawMeasures.lean) | PROOF-CLOSED | 347 | 24 | used by 1 | The law of one source from the law of a sum of two: laws on a real inner product space |
| [Enthymemata/TimeFrequency/MixtureLawRoots.lean](../../lean/Enthymemata/TimeFrequency/MixtureLawRoots.lean) | PROOF-CLOSED | 1362 | 119 | used by 2 | The law of one source from the law of a sum of two: square roots under convolution |
| [Enthymemata/TimeFrequency/MixtureLawStability.lean](../../lean/Enthymemata/TimeFrequency/MixtureLawStability.lean) | PROOF-CLOSED | 777 | 63 | leaf | Stability of the talker law under matching of mixture laws |
| [Enthymemata/TimeFrequency/PeriodWindows.lean](../../lean/Enthymemata/TimeFrequency/PeriodWindows.lean) | PROOF-CLOSED | 357 | 15 | leaf | The window that separates two periods |
| [Enthymemata/TimeFrequency/SharedKernelViews.lean](../../lean/Enthymemata/TimeFrequency/SharedKernelViews.lean) | PROOF-CLOSED | 704 | 45 | used by 2 | Views with one kernel, and symmetries that add nothing |
| [Enthymemata/TimeFrequency/ShiftedSourceModels.lean](../../lean/Enthymemata/TimeFrequency/ShiftedSourceModels.lean) | PROOF-CLOSED | 857 | 63 | leaf | Sparse sources shifted against each other: product models, and the hull of a budget |
| [Enthymemata/TimeFrequency/SlownessExtraction.lean](../../lean/Enthymemata/TimeFrequency/SlownessExtraction.lean) | PROOF-CLOSED | 534 | 33 | leaf | One window, two statistics: a linear filter gives the second covariance |
| [Enthymemata/TimeFrequency/SourcesAlone.lean](../../lean/Enthymemata/TimeFrequency/SourcesAlone.lean) | PROOF-CLOSED | 873 | 58 | used by 2 | Where a source is alone: unions of models, periods, and two channels |
| [Enthymemata/TimeFrequency/TokenConfusionCost.lean](../../lean/Enthymemata/TimeFrequency/TokenConfusionCost.lean) | PROOF-CLOSED | 310 | 12 | leaf | The cost of a token error |
| [Enthymemata/TimeFrequency/TwoChannelCovariances.lean](../../lean/Enthymemata/TimeFrequency/TwoChannelCovariances.lean) | PROOF-CLOSED | 1115 | 65 | used by 1 | Two microphones: what the covariance of a window says about two talkers |
| [Enthymemata/TimeFrequency/UnpairedLinearViews.lean](../../lean/Enthymemata/TimeFrequency/UnpairedLinearViews.lean) | PROOF-CLOSED | 594 | 35 | used by 1 | Unpaired linear views: the hull, the count, and masks that attain it |

#### B9. Hidden-State Filtering & One-Bit Innovation (9 files, 5456 lines, 380 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/HiddenState/BitFractionValues.lean](../../lean/Enthymemata/HiddenState/BitFractionValues.lean) | PROOF-CLOSED | 590 | 43 | leaf | The bit fraction: its maximum and its values (S35) |
| [Enthymemata/HiddenState/FilterForgetting.lean](../../lean/Enthymemata/HiddenState/FilterForgetting.lean) | PROOF-CLOSED | 768 | 50 | used by 1 | The two-state filter forgets at rate τ, and no faster bound holds (S24, S25) |
| [Enthymemata/HiddenState/GaussianConditioning.lean](../../lean/Enthymemata/HiddenState/GaussianConditioning.lean) | PROOF-CLOSED | 1044 | 57 | leaf | Gaussian conditioning for the filter (S27, S35) |
| [Enthymemata/HiddenState/LogOddsMaps.lean](../../lean/Enthymemata/HiddenState/LogOddsMaps.lean) | PROOF-CLOSED | 603 | 51 | used by 1 | The two-state chain's log-odds maps contract by τ = tanh(Δ/4) (S23) |
| [Enthymemata/HiddenState/Lookahead.lean](../../lean/Enthymemata/HiddenState/Lookahead.lean) | PROOF-CLOSED | 554 | 34 | leaf | Lookahead obeys the same two constants (S26) |
| [Enthymemata/HiddenState/OneBitInnovation.lean](../../lean/Enthymemata/HiddenState/OneBitInnovation.lean) | PROOF-CLOSED | 655 | 58 | used by 2 | One bit of a Gaussian innovation (S35) |
| [Enthymemata/HiddenState/PathSums.lean](../../lean/Enthymemata/HiddenState/PathSums.lean) | PROOF-CLOSED | 183 | 10 | used by 1 | Path sums of a chain are products of its step matrices |
| [Enthymemata/HiddenState/ScalarKalman.lean](../../lean/Enthymemata/HiddenState/ScalarKalman.lean) | PROOF-CLOSED | 607 | 49 | used by 2 | The scalar linear-Gaussian chain: one constant for past and future (S27) |
| [Enthymemata/HiddenState/TargetDirectedState.lean](../../lean/Enthymemata/HiddenState/TargetDirectedState.lean) | PROOF-CLOSED | 452 | 28 | leaf | A state that moves toward a target (speech-hearing slice 4) |

#### B10. Generative Priors & ReLU / Measurement Isometry (15 files, 3469 lines, 196 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/GenerativePrior/AngleMap.lean](../../lean/Enthymemata/GenerativePrior/AngleMap.lean) | PROOF-CLOSED | 249 | 25 | used by 2 | The deterministic ReLU angle map (S17) |
| [Enthymemata/GenerativePrior/ChiSquareTail.lean](../../lean/Enthymemata/GenerativePrior/ChiSquareTail.lean) | PROOF-CLOSED | 225 | 6 | used by 1 | A chi-square tail (S42) |
| [Enthymemata/GenerativePrior/ComparisonField.lean](../../lean/Enthymemata/GenerativePrior/ComparisonField.lean) | PROOF-CLOSED | 220 | 19 | leaf | Zeros of the deterministic comparison field (S20) |
| [Enthymemata/GenerativePrior/FrameBound.lean](../../lean/Enthymemata/GenerativePrior/FrameBound.lean) | PROOF-CLOSED | 152 | 7 | leaf | The frame bound (S38) |
| [Enthymemata/GenerativePrior/GaussianRows.lean](../../lean/Enthymemata/GenerativePrior/GaussianRows.lean) | PROOF-CLOSED | 172 | 6 | leaf | Gaussian rows concentrate (S42) |
| [Enthymemata/GenerativePrior/GaussianWeightMoment.lean](../../lean/Enthymemata/GenerativePrior/GaussianWeightMoment.lean) | PROOF-CLOSED | 117 | 6 | leaf | The standard planar Gaussian realizes the weight-condition matrix (S18) |
| [Enthymemata/GenerativePrior/IsometryCondition.lean](../../lean/Enthymemata/GenerativePrior/IsometryCondition.lean) | PROOF-CLOSED | 101 | 6 | used by 2 | What the range restricted isometry condition buys (S19) |
| [Enthymemata/GenerativePrior/IsometryFromNet.lean](../../lean/Enthymemata/GenerativePrior/IsometryFromNet.lean) | PROOF-CLOSED | 376 | 20 | used by 1 | From a net to the whole subspace (S36) |
| [Enthymemata/GenerativePrior/IsometryProbability.lean](../../lean/Enthymemata/GenerativePrior/IsometryProbability.lean) | PROOF-CLOSED | 341 | 12 | used by 1 | From concentration for one vector to the isometry condition (S42) |
| [Enthymemata/GenerativePrior/IsotropicProjection.lean](../../lean/Enthymemata/GenerativePrior/IsotropicProjection.lean) | PROOF-CLOSED | 144 | 8 | leaf | Isotropic noise energy under a fixed orthogonal projection (S21) |
| [Enthymemata/GenerativePrior/PiecewiseIsometry.lean](../../lean/Enthymemata/GenerativePrior/PiecewiseIsometry.lean) | PROOF-CLOSED | 349 | 20 | used by 1 | A generator with many linear pieces (S41) |
| [Enthymemata/GenerativePrior/ReluPieces.lean](../../lean/Enthymemata/GenerativePrior/ReluPieces.lean) | PROOF-CLOSED | 170 | 10 | leaf | The linear pieces of one ReLU layer (S41) |
| [Enthymemata/GenerativePrior/SignPatterns.lean](../../lean/Enthymemata/GenerativePrior/SignPatterns.lean) | PROOF-CLOSED | 298 | 18 | used by 1 | Strict signs of a central hyperplane arrangement (S22) |
| [Enthymemata/GenerativePrior/WeightCondition.lean](../../lean/Enthymemata/GenerativePrior/WeightCondition.lean) | PROOF-CLOSED | 153 | 11 | used by 1 | The angular second moment of two active ReLU gates (S18) |
| [Enthymemata/GenerativePrior/WhitenedRows.lean](../../lean/Enthymemata/GenerativePrior/WhitenedRows.lean) | PROOF-CLOSED | 402 | 22 | leaf | Whitened rows act as the projector onto the row space (S37) |

### C. Statistical Physics, SPC & TDA Foundations

#### C1. Potts / Random-Cluster, Bifiltration, CumulativeField, Relative PH & Ascent (18 files, 5715 lines, 298 pub thms)

| Module | Stage | Lines | Pub Thms | Role | Summary |
| --- | --- | ---: | ---: | --- | --- |
| [Enthymemata/Ascent.lean](../../lean/Enthymemata/Ascent.lean) | unstated | 21 | 0 | leaf | Ascent well-posedness — the "conditioning pays twice" stack |
| [Enthymemata/Bifiltration.lean](../../lean/Enthymemata/Bifiltration.lean) | PROOF-CLOSED | 131 | 6 | leaf | The (β, θ) thermodynamic bifiltration — physics → topology bridge |
| [Enthymemata/CumulativeField/Local.lean](../../lean/Enthymemata/CumulativeField/Local.lean) | apologizing | 59 | 2 | leaf | Cumulative fields — local calibration obligations |
| [Enthymemata/PottsPK.lean](../../lean/Enthymemata/PottsPK.lean) | unstated | 19 | 0 | leaf | Potts / FK theorem chain |
| [Lemmas/CumulativeField/Cut.lean](../../lean/Lemmas/CumulativeField/Cut.lean) | Lemmas | 61 | 3 | used by 1 | Cumulative fields — exponential cut coordinate |
| [Lemmas/CumulativeField/CutGraph.lean](../../lean/Lemmas/CumulativeField/CutGraph.lean) | Lemmas | 48 | 2 | leaf | Cumulative fields — graph cuts |
| [Lemmas/CumulativeField/Symmetrization.lean](../../lean/Lemmas/CumulativeField/Symmetrization.lean) | Lemmas | 64 | 7 | leaf | Cumulative fields — endpoint symmetrization |
| [Lemmas/EdwardsSokal.lean](../../lean/Lemmas/EdwardsSokal.lean) | Lemmas | 380 | 18 | used by 1 | The Potts model and the Edwards–Sokal two-point identity |
| [Lemmas/IntervalDecomposition.lean](../../lean/Lemmas/IntervalDecomposition.lean) | Lemmas | 450 | 21 | used by 1 | The persistent homology of a pair is a sum of the table's intervals |
| [Lemmas/PKWangAudit.lean](../../lean/Lemmas/PKWangAudit.lean) | Lemmas | 64 | 4 | leaf | PKWang audit — verified correction fragments |
| [Lemmas/RandomCluster.lean](../../lean/Lemmas/RandomCluster.lean) | Lemmas | 463 | 33 | used by 3 | The random-cluster measure and its comparison inequality |
| [Lemmas/RandomClusterCut.lean](../../lean/Lemmas/RandomClusterCut.lean) | Lemmas | 909 | 50 | used by 2 | One link and many links across a cut of the random-cluster measure (S29, S30) |
| [Lemmas/RandomClusterExit.lean](../../lean/Lemmas/RandomClusterExit.lean) | Lemmas | 296 | 17 | used by 1 | Leaving a group: one pair, open sets, and the first exit (speech-hearing slice 6, parts 1 to 3) |
| [Lemmas/RandomClusterOpening.lean](../../lean/Lemmas/RandomClusterOpening.lean) | Lemmas | 456 | 27 | used by 1 | Opening one pair of the random-cluster measure (S28) |
| [Lemmas/RandomClusterSymmetry.lean](../../lean/Lemmas/RandomClusterSymmetry.lean) | Lemmas | 244 | 17 | leaf | Symmetry of the random-cluster measure (S32) |
| [Lemmas/RandomClusterTemperature.lean](../../lean/Lemmas/RandomClusterTemperature.lean) | Lemmas | 574 | 34 | used by 1 | Temperature and the cluster weight (S31) |
| [Lemmas/RelativeHomology.lean](../../lean/Lemmas/RelativeHomology.lean) | Lemmas | 1087 | 41 | used by 1 | The relative barcode is the persistent homology of the pair |
| [Lemmas/RelativePersistence.lean](../../lean/Lemmas/RelativePersistence.lean) | Lemmas | 389 | 16 | used by 1 | Persistence relative to a subcomplex that comes first |


