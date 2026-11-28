Analyzed README.md:L1-5
Ran extract metadata and dependency graph for all Lean modules
Analyzed PartialSupportRecovery.lean:L1-35
Analyzed PenalizedAdmission.lean:L1-35
Analyzed GuardedEstimator.lean:L1-35
Analyzed Bifiltration.lean:L1-35
Ran inspect all non-TimeFrequency modules from inventory.json
Ran inspect all TimeFrequency modules from inventory.json
Analyzed output.txt:L1-173
Analyzed output.txt:L1-121
Ran map exact cross-wing imports and wing totals
Ran compute sub-cluster counts and inter-cluster dependency DAG
Analyzed Stability.lean:L1-89
Analyzed PersistenceLandscape.lean:L1-35
Ran inventory all Protolemmata files and titles
Ran list all Enthymemata leaf modules and their tail theorems
Analyzed output.txt:L25-65
Ran compute topological layers of 94-file Regression Core
Analyzed ClampedZeroCount.lean:L1-30
Analyzed MeasurableConvergence.lean:L1-45
Ran generate Pass 1 triage catalog markdown in issues/lean/
Analyzed theory-review-triage-catalog.md:L1-160

Pass 1 is built and written to [theory-review-triage-catalog.md](file:///d:/aghado01/ThermoMapper/issues/lean/theory-review-triage-catalog.md) (backed by machine-extracted metadata in [inventory.json](file:///d:/aghado01/ThermoMapper/artifacts/lean-triage/inventory.json)).

### Corrected 3-Wing Map (281 Non-Barrel Modules, 117k Lines)

| Wing | `Enthymemata` (Proof-Closed) | `Enthymemata` (Open / Unstated) | Already in `Lemmas/` |
| --- | ---: | ---: | ---: |
| **A. Regression Engine** (Spline, BARS, PathPersistence, BAMRS, ReversibleJump, BASS, ActiveSubspace, BAPS, BGP, Conformal, Stability) | 113 | 3 | 7 |
| **B. Audio & Signal Processing** (TimeFrequency, HiddenState, GenerativePrior, PartialSupportRecovery) | 124 | 0 | 16 |
| **C. Statistical Physics, SPC & TDA** (RandomCluster, EdwardsSokal, Bifiltration, CumulativeField, RelativePH, Ascent) | 1 | 3 | 14 |
| **Total** | **238** | **6** | **37** |

### Highlights Surfaced by the Dependency & Source Scan

- **Exact cross-wing bridges (7 import edges + 2 conceptual crossovers):**
  - *Conformal → Audio:* `TimeFrequency.ContinuationForecast` and `TimeFrequency.CrossingResolution` import `ConformalValidity` (plus 6 `TimeFrequency.ConformalAudio` modules).
  - *Regression → Audio:* `GenerativePrior.IsometryProbability → BassContractionCover` and `GenerativePrior.IsotropicProjection → ActiveSubspace.ProjectionMean`.
  - *SPC/TDA → Audio & Regression:* `TimeFrequency.AlternatingToneStreams → Lemmas.RandomClusterTemperature`, `TimeFrequency.StreamLength → Lemmas.RandomClusterExit` (speech-hearing slice 6), and `PathPersistence → Lemmas.IntervalDecomposition`.
- **One artificial ping-pong cycle to break cleanly:** [Spline/ClampedZeroCount.lean](file:///d:/aghado01/ThermoMapper/lean/Enthymemata/Spline/ClampedZeroCount.lean#L1-L2) imports [ReversibleJump/MeasurableConvergence.lean](file:///d:/aghado01/ThermoMapper/lean/Enthymemata/ReversibleJump/MeasurableConvergence.lean#L23-L25) solely for `Spline.clamped_sum_one` (tucked into S114e). Moving `Spline.clamped_sum_one` into [Spline/BSplineBasis.lean](file:///d:/aghado01/ThermoMapper/lean/Enthymemata/Spline/BSplineBasis.lean) puts `Spline` cleanly below `ReversibleJump`.
- **Clear `Archeion/` candidates:**
  - [Enthymemata/PottsPK.lean](file:///d:/aghado01/ThermoMapper/lean/Enthymemata/PottsPK.lean) (0 decls — already fully proved across `Lemmas/RandomCluster*`, `Lemmas/EdwardsSokal`, and `Enthymemata/Bifiltration`).
  - [Enthymemata/Ascent.lean](file:///d:/aghado01/ThermoMapper/lean/Enthymemata/Ascent.lean) (0 decls — empty shell duplicating [Protolemmata/fable-ascent-wellposedness-lemmas.md](file:///d:/aghado01/ThermoMapper/lean/Protolemmata/fable-ascent-wellposedness-lemmas.md)).
  - [Enthymemata/Stability.lean](file:///d:/aghado01/ThermoMapper/lean/Enthymemata/Stability.lean) (1 `sorry`, 3 `axiom`s — concrete 1D landscape stability is now proved axiom-free in [PersistenceLandscape.lean](file:///d:/aghado01/ThermoMapper/lean/Enthymemata/PersistenceLandscape.lean), and its only importer is `StabilityOnDomain.lean`).
  - Superseded protolemmata: [BARS.v2.lean.md](file:///d:/aghado01/ThermoMapper/lean/Protolemmata/BARS/BARS.v2.lean.md) and historical [Fable5-BARS-revisions.md](file:///d:/aghado01/ThermoMapper/lean/Protolemmata/BARS/Fable5-BARS-revisions.md).
- **15 flagship `Theorems/` nominees** across all three wings and **10 dependency-safe promotion waves** (Waves 0–4c) are laid out in sections 4–5 of the catalog.

---

### Decisions Needed Before Starting Pass 2

1. **Folder structure in `Lemmas/`:** When promoting flat root files, should we consolidate them into matching subfolders + barrels (`Lemmas/BASS/`, `Lemmas/BGP/`, `Lemmas/Conformal/`, `Lemmas/PathPersistence/`, `Lemmas/BARS/` with `BARS.lean` as a barrel), or keep their current flat paths?
2. **`Lemmas/TimeFrequency/` layout (115 files total):** Keep it flat (relying on the existing sub-namespaces like `TimeFrequency.ContextTree`, `TimeFrequency.Crossing`, `TimeFrequency.Haar`, `TimeFrequency.ConformalAudio`), or split into subfolders matching those sub-namespaces?
3. **`Archeion/` sweep:** Archive `PottsPK.lean` + `Ascent.lean` (plus `BARS.v2.lean.md` and `Fable5-BARS-revisions.md`) in Wave 0? And for `Stability.lean`, retire it into `Archeion/` (moving the two opaque types it lends to `StabilityOnDomain.lean`) or leave it in `Enthymemata/`?
4. **Starting wave & Pass 0 commit:** Want me to commit Pass 0 (`meta-ci.ps1` + `lean/README.md`) + the Pass 1 catalog first, then start Pass 2 at **Wave 0** (foundations + Conformal + BAPS + BGP helpers + Bifiltration + PartialSupportRecovery), or jump into a specific wing after Wave 0?