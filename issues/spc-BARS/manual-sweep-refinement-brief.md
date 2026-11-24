# Manual SPC sweep refinement with BARS

5A fitting, 5B grid preview and 5C acquisition and refitting are implemented. This brief expands [slice 5 of the SPC and Archivory plan](../spc/sweep-analysis-and-archival-brief.md#implementation-sequence). The operator can acquire an initial temperature grid, fit a named response with BARS, inspect the curve and measured partitions, choose the next measurements, and fit again to the accumulated observations. Each fit reopens against its published revision. The operator decides when to stop. The held-out Iris scoring experiment in 5D remains open. [Original workflow](discussions/sol-bars-workflow-notes.md) · [Thermal profile refinement design](thermal-profile-refinement-design.md)

## 5A. Fit one archived revision

**First deliverable.** Run one user-configured SW survey, publish its measured grid as one revision, and fit a named series. Expose the survey stage of the existing fixed-grid strategy independently so a caller can finish acquisition before plateau selection and the chosen-temperature equilibrium pass. The clustering command can continue from that same survey. Let the caller choose the grid, Potts settings, replica count, burn-in, measured draws, and retention. The Iris example requests FK co-membership at every temperature on the first pass so the operator can inspect a cut beside any measured point. This workflow is usable before subdivision and append are implemented. [Fixed-grid strategy](../../src/clustering/graphical/spc/runtime/scheduling/FixedGridSweepStrategy.cs) · [Iris acquisition settings](../../presets/spc/bwd1997-iris-profile.json)

Accept a run, an acquisition revision, a named response, a declared fit coordinate and evaluation grid, and serializable BARS settings. The Iris example uses `magnetization_fluctuation = chi_m * T / N`, the variance of normalized magnetization. Another named formula can be fitted to the same evidence. For the initial log-temperature workflow, map physical temperature onto the unit interval using the revision's declared window. Save the transform so a peak location or interval can be read back in physical temperature.

Build one observation per distinct measured survey temperature. Pool the retained moments across replicas before evaluating the formula. Carry the physical temperature, draw counts and contributing batch identities. Offer aligned memberships by node ID when requested. Support individual replica readouts and cuts where retention permits them, and report missing inputs explicitly. Draw counts describe measurement coverage. Any use of them as statistical weights requires an explicit observation model.

Use `site_count` for BWD's `N` in the readout description and `temperature_count` for grid size. Record `site_count` and `q` once for the system. Expose `max_spin_label_count` ($N_{\max}$) per measured draw and replica. For a checkpoint with `MagPerDraw`, recover that integer as $\operatorname{round}(N[1+(q-1)m]/q)$. The existing `MaxClusterSizePerDraw` measures the largest FK component. The largest correlation-partition size comes from the pooled cut at one temperature. Keep those three readouts individually named. [Sampler calculation](../../src/clustering/graphical/spc/runtime/core/sampler/SwendsenWang.cs) · [Retained draw arrays](../../src/clustering/graphical/spc/runtime/core/sampler/Accumulator.cs)

Call the existing BARS engine with the observation coordinates, response values and a separately specified evaluation grid. A fit evaluated at 500 locations on 12 measured temperatures still has 12 measurements. Link partitions only to measured locations. Record the revision, resolved response, window, transform, evaluation grid, basis, observation model, priors, chain count, burn-in, retained samples, seeds, peak prominence and span drop fraction. Publish the fitted curve and posterior SD, peak-location intervals, peak intensity, span coverage, modes and convergence diagnostics. Express feature locations in physical temperature as well as the fit coordinate. [Sweep analysis](../../src/clustering/graphical/spc/export/archive/SweepArchive.cs) · [BARS entry point](../../src/maths/regression/spline/bars/Bars.cs)

Make posterior retention a fit setting. A summary fit reopens its saved readouts. A fit with joint draws retained also reopens ordered draws by chain, including knots, coefficients, noise parameters and draw-wise peaks and spans. Use those draws to evaluate curves on a new mesh or compute a new draw-wise feature with zero SW calls and zero BARS sampling. Changing the response starts a separate fit against the same revision. [BARS results and retained draws](../../src/maths/regression/spline/bars/BarsEnsemble.cs)

## 5B. Use one subdivision operation for initial and subsequent grids

The grid definition owns the physical window, interpolation coordinate and endpoint policy. Resolve the physical bounds from explicit values or an existing graph-derived bracket such as `auto` or `span`. Record the requested rule, its basis and the resulting bounds. Linear and log temperature are the first interpolation coordinates. An explicitly supplied list declares its coordinate once when admitted to refinement. A resumed run recovers it from the saved definition. For an older archive, recover it from recorded configuration where possible and accept an explicit declaration where provenance is missing. [Bracket implementations](../../src/clustering/graphical/spc/runtime/scheduling/SpcScheduleHelpers.cs) · [Existing grid syntax and coordinate forms](../../src/user-repl/commands/TemperatureGridSpec.cs)

Implement one operation on the resolved grid, conceptually `Subdivide(left, right, intervalCount)`. It returns the interior division points in the grid's own coordinate. Map both flanks into that coordinate, interpolate at fractions $j/k$ for $j=1,\ldots,k-1$, and map each result back to physical temperature. Here $k$ is the interval count. Keep existing endpoints verbatim. Route both initial generation and later bisection through this code path.

| Request | How the planner uses the operation |
| --- | --- |
| Initial count | An endpoint-inclusive grid of $n$ points subdivides the whole window into $n-1$ intervals. The user chooses $n$. A preset may supply a default. |
| Bisect the current grid | Sort the distinct measured temperatures in the active window. Subdivide each adjacent pair into two intervals and propose its one interior point. The request takes neither a starting count nor an iteration number. Multiple replicas at one temperature occupy one grid location. |
| Target a percentage of the log window | A fraction $f$ specifies the largest permitted gap as $f$ times the width of the current window in log temperature. Split each oversized gap into the fewest equal intervals that meet this target. On an empty endpoint-inclusive window, 5% gives 20 intervals and 21 points. |
| Fill selected gaps | Apply the same subdivision to the intervals selected by the operator. The plan identifies each pair of measured flanks. |

`includeWindowEndpoints` requires coverage at the exact resolved positive $T_{\min}$ and $T_{\max}$. Zero on the normalized coordinate denotes $T_{\min}$. Reuse each endpoint already measured. When the window expands, persist the new bounds for that round. The former endpoint keeps its physical value and can become an interior observation. A subsequent fit uses the expanded transform. With endpoint enforcement disabled, the planner adds only points called for by the spacing rule or explicitly requested.

New grids store the resolved physical endpoints verbatim. For legacy grids preserve both the declared bounds and the measured endpoint identities when the acquisition record establishes their correspondence. The saved Iris preset requested `1e-12` and `0.2`, while its endpoint tasks stored `1.000000000000001E-12` and `0.20000000000000015`. Use the recorded physical endpoint values as the fit transform's anchors (0 and 1) and as the identities for filtering and reuse. If a partial legacy sweep lacks evidence that an endpoint was measured, report its coverage as unknown. [Historical Iris measurements](../../artifacts/bwd1997-iris-profile/20261124T043005.466Z/csv/spc_bwd_profile.csv)

Preview a plan before acquisition. Show the base revision, window, coordinate, measured locations reused, new locations and any requested replicas. Full bisection of $n$ distinct measured points proposes $n-1$ new locations when every gap has a representable interior point. A singleton has no gap. If conversion to sampler temperature collapses a proposed interior point onto an endpoint or outside the supported positive range, report the affected interval. Preserve the archive's exact temperature identities across retries, including in very cold windows.

## 5C. Append another survey round and refit

The archive writer already supports planning, resuming and publishing rounds. The fixed-grid coordinator currently maps survey and equilibrium to revisions 1 and 2. Give the manual workflow an acquisition operation on a specified base revision. It uses the existing graph, sampler identity and archive publication machinery. Keep the measurement role explicit in every round. SPC owns the plan, sampling semantics and fit provenance. Use Archivory's existing JSON, JSONL and tabular writers for their respective products. [Live coordinator](../../src/clustering/graphical/spc/export/archive/SweepArchiveAcquisition.cs) · [Archive writer](../../src/clustering/graphical/spc/export/archive/SweepArchiveWriter.cs)

Distinguish two requests. Measuring a new temperature fills a gap. Adding an independent replica at an existing temperature increases evidence there and can change its pooled response or partition. Persist the resolved tasks, replica IDs and seed provenance before execution. An interrupted acquisition resumes the same plan and publishes once. Detect a stale base revision before spending on a conflicting plan. A request already satisfied by archived measurements shows zero pending tasks.

Expose planning, acquisition and fitting as independently callable operations through the normal command surface after the engine contracts pass. A fit runs zero SW tasks. Refitting a new revision reads the cumulative survey evidence and pools the updated measurements at each temperature once. A user can compare the reopened and updated fits in physical temperature.

## 5D. Acceptance

**First deliverable (5A).** Run one seeded survey with two named responses and a per-temperature cut. Fit the first response with joint draws retained. In a fresh process, reopen the fit, evaluate its draws on a second mesh, and compare with evaluating those same draws before closing. Fit the second response on the same archived revision. Check that both fits reference the same measurement IDs and memberships, that the second mesh adds zero measurements, and that the only SW tasks dispatched were the original survey. Check the derived `max_spin_label_count` against directly counted spin labels on a retained draw.

1. **One domain, one implementation.** For both linear and log temperature, require the three-point initial grid and the two-endpoint grid followed by one bisection to yield the same stored midpoint. Between 0.01 and 1 the expected midpoints are 0.505 and 0.1 respectively, to numerical precision. Check several initial counts, an irregular explicit list, duplicate replica temperatures, a singleton, and a gap with no representable interior. Reopen the grid and reproduce the plan.
2. **Window and resolution.** Start from a partially measured log window, request a maximum gap fraction, then raise the upper bound. Check exact endpoint reuse, the necessary new endpoint and interior points, and the maximum gap across the resulting window. Reopen both fits with their original transforms. On the legacy Iris archive verify that both recorded endpoints survive filtering and each is reused exactly once.
3. **Live restart.** Run a small seeded survey and fit it. Close the process, bisect the measured grid and interrupt the next acquisition after a task completes. Resume and verify task counts and identities. Add a replica at one measured temperature and check its revised pooled response against the accumulated moments. With identical fit settings and seed, compare the refit inputs and outputs with a direct fit on the same union. The earlier revision and fit must still reopen.
4. **Held-out Iris replay.** Remeasure a dense Iris grid with the current implementation and fresh seeds. Record the source revision, graph identity, resolved temperatures, SW budget and cut definition. Keep the original 451-point archive as a historical comparator. For the fresh 721-point grid, release ten endpoint-inclusive temperatures (zero-based rows 0, 80, …, 720), then nine interleaved temperatures (40, 120, …, 680). Use their stored physical identities. Enforce the two releases through restricted archive views or staged revisions. Both the fitter and the operator see only the released scalar measurements and memberships. Assert 10 and 19 distinct input temperatures, with 702 still held out after the second release.

   Freeze each fit and its membership conclusions before scoring against the full fresh run. Score the cold and warm magnetization-variance peaks in physical temperature and the later structural change by its adjacent measured flanks and daughter node sets. Report unresolved peaks or splits and record when a peak and split occupy different intervals. A row index serves only to reproduce this release design. [Iris preset](../../presets/spc/bwd1997-iris-profile.json) · [Historical comparison](thermal-profile-refinement-design.md#what-the-iris-reference-measures)

## Fresh Iris acquisition for 5D (2026-11-24)

Two independent runs used a Release build from `476fe843` and the Iris preset's graph, Potts settings and cut. Both used 150 flowers, `q = 20`, four SW replicas per temperature, 400 burn-in cycles and 1,000 measured draws per replica. Both produced the same ordered graph fingerprint. The runs used separate output roots and sampled every temperature afresh. The table reads raw pooled magnetization variance from survey-role batches. It reports the two most prominent interior maxima, ordered by temperature. The split brackets come from comparing node memberships at consecutive measured temperatures. [Matched-grid manifest](../../artifacts/iris-remeasurement/matched/iris/20261124T175746.889Z/manifest.json) · [Wider-grid manifest](../../artifacts/iris-remeasurement/wide/iris/20261124T175746.890Z/manifest.json) · [Readout calculation](../../artifacts/iris-remeasurement/read-survey.cjs)

| Physical log grid | SW seed | Cold peak T | Warm peak T | Var(m) at warm peak | 83-flower split, last parent to first daughters |
| --- | ---: | ---: | ---: | ---: | --- |
| 451 temperatures, $10^{-12}$ to 0.2 | 20261124 | 6.2612 × 10⁻⁸ | 0.0444715 | 0.0176775 | 0.0471189 to 0.0499239 |
| 721 temperatures, $10^{-12}$ to 2.86 | 20261125 | 5.9558 × 10⁻⁸ | 0.0436328 | 0.0177652 | 0.0491716 to 0.0511699 |

Both runs produced the same three daughter node sets of sizes 42, 25 and 16. On the wider grid all four leave-one-replica-out estimates placed the warm peak at 0.0436328. On the matched grid, omitting one particular replica moved it one grid point hotter, to 0.0471189. These are sampled locations on finite grids. Grid spacing and seed both changed between runs. The wider survey supplies the fresh dense reference for the retrospective release test above. [Matched-grid readout](../../artifacts/iris-remeasurement/matched-readout.json) · [Wider-grid readout](../../artifacts/iris-remeasurement/wide-readout.json) · [Measured curves and split brackets](../../artifacts/iris-remeasurement/iris-magnetization.png)

## Dense Iris BARS fitting exercise (2026-11-24)

The exercise runner opened survey revision 1 of the wider run, resolved `magnetization_fluctuation` as `Var(m)`, and reused the published node memberships. All 721 input temperatures and variances matched the earlier CSV export exactly. The fit gave each temperature equal weight. It used cubic BARS with the default Normal model, a Poisson(5) knot-count prior and a 361-point readout mesh on normalized log temperature. Peak locations below come from the exact spline extrema of each coefficient draw, transformed back to physical temperature. A cut at $T=10^{-4}$ assigned already-detected peaks to the two known regions for this in-sample comparison. [Protocol](../../artifacts/iris-remeasurement/bars/protocol.md) · [Input revision, transform and batch coverage](../../artifacts/iris-remeasurement/bars/extended/inputs.json) · [Observations and batch IDs](../../artifacts/iris-remeasurement/bars/extended/observations.csv)

| Four-chain fit | Cold peak median T | Warm peak median T | Location R-hat, cold / warm | Bulk ESS, cold / warm |
| --- | ---: | ---: | --- | --- |
| 2,000 burn-in + 2,000 retained per chain | 6.0092 × 10⁻⁸ | 0.044245 | 2.42 / 2.56 | 4.9 / 4.8 |
| 6,000 burn-in + 8,000 retained per chain | 5.9820 × 10⁻⁸ | 0.043823 | 2.10 / 1.58 | 5.2 / 7.0 |

Every retained draw in both runs contained both peaks. In the longer run the middle 95% of sampled locations were 5.8889–6.0591 × 10⁻⁸ and 0.043227–0.044933. Both runs failed the predictive and structural convergence checks and the prespecified location gates. These ranges describe the collected draws. At the measured warm maximum the largest component still contained 88 flowers. Every sampled warm peak fell below the last measured 83-flower parent at 0.0491716, whose daughters first appeared at 0.0511699. The 361-point intensity histogram placed the cold mode's two interval endpoints in the same bin, even though the continuous cold locations disagreed across chains. Keep the draw-wise diagnostics alongside the gridded modes. [First fit diagnostics](../../artifacts/iris-remeasurement/bars/initial/diagnostics.json) · [Longer fit diagnostics](../../artifacts/iris-remeasurement/bars/extended/diagnostics.json) · [Fitted curve and measured split](../../artifacts/iris-remeasurement/bars/extended/iris-bars.png)

A fresh process reopened both sets of joint draws and reproduced predictions exactly at four off-mesh coordinates for all 8,000 and 32,000 draws respectively. The exercise adapter supplied the revision and response selection, physical-coordinate transform, fit configuration, draw persistence and join to measured partitions. The archive reader, BARS engine and spline evaluator supplied the numerical operations. Delivering those adapter choices through the normal command surface and scoring the held-out releases remain open. [Exercise runner](../../artifacts/iris-remeasurement/bars/runner/Program.cs) · [Longer fit replay check](../../artifacts/iris-remeasurement/bars/extended/replay.json)

## 5A production qualification

Use the published wide Iris survey at revision 1 and the extended exercise seed and budget. Require the same 721 observed temperatures, responses and 2,884 batch identities, identical measured node memberships, and agreement of the 361 fitted curve means and SDs to absolute tolerance 1e−14. Compare both interval-specific exact-location diagnostics and medians with the exercise. Replay all 32,000 retained draws in a fresh process at the four physical temperatures corresponding to its off-mesh coordinates. Allow 1e−14 absolute error for the physical-to-unit coordinate round trip. A fit that reproduces the recorded nonconvergence qualifies the integration only.

For a new acquisition use the Iris graph preset, 25 log-spaced temperatures from 1e−7 to 0.15, two replicas, seed 927, 20 burn-in cycles and 40 measured cycles. Request the two existing magnetization responses, pooled measured cuts, and retained spin labels. Require 50 survey tasks, one published revision and the same measured node memberships and batch IDs for both fits. Use a small fixture to compare the survey checkpoint digests with the ordinary clustering path, verify maximum label occupancy against retained spins, and compare the reopened draw predictions directly with live in-memory spline evaluations.

Both fits of the fresh survey used the same 50 batch identities and identical memberships. For the 721-temperature revision all 721 observed magnetization variances, batch IDs, memberships, curve means, SDs, peak intensities, span coverages and both exact peak-location diagnostics reproduced the exercise. A fresh process evaluated the 32,000 saved coefficient draws at four new physical temperatures. The largest absolute difference over 128,000 predictions was 2.85e−19. The dense fit again reported nonconvergence. The initial cross-acquisition test compared raw checkpoint digests and failed because SPCX records the wall-clock acquisition time. With that one field aligned, the complete serialized sampler states agreed byte for byte. [Qualification receipt](../../artifacts/spc-bars-5a/qualification.json) · [State and replay test](../../tests/VizCore.Tests/ThermalProfileFitTests.cs)

All 1,000 exported maximum spin-label occupancies for replica 1 of the new Iris survey matched direct counts from its saved spin vectors. A summary-only fit reopened its summaries and reported the retention setting when asked for draw evaluations. A partial fit request uses the same defaults as a programmatic BARS specification. The normal-command qualification caught a source-generated JSON constructor zeroing omitted parameters, and the preset reader now fills those fields from the domain defaults before decoding.

The full regression assembly passed 3,809 tests on the initial regression build. The BARS-focused run on the final regression code passed all 67 tests. The SPC/VizCore assembly passed 721 tests with five skips under its default settings. Supplying the saved Iris reference, archive and command run enabled three of those skipped tests, and all three passed. The remaining two are existing Möbius fixture skips. [Full regression receipt](../../artifacts/spc-bars-5a/build/test-select/20261124_114717-slice/Slice.trx) · [BARS test output](../../artifacts/spc-bars-5a/bars-tests.log) · [SPC/VizCore receipt](../../artifacts/spc-bars-5a/viz-final.trx) · [Saved Iris qualification](../../artifacts/spc-bars-5a/iris-archive.trx)

### Running 5A

The following commands use the built `UserRepl` executable. The second command assumes the wide run from the exercise. Substitute its printed analysis directory for `<fit-dir>` to reopen the fit.

```text
UserRepl spc --config presets/spc/bwd1997-iris-profile.json --survey-only --temperatures logspace:1e-12,2.86,721 --bars-fit presets/spc/bars-iris-magnetization.json
UserRepl extract --run-dir artifacts/iris-remeasurement/wide/iris/20261124T175746.890Z --revision 1 --bars-fit presets/spc/bars-iris-magnetization.json
UserRepl bars-read <fit-dir>
UserRepl bars-read <fit-dir> --temperatures 0.041,0.043,0.045 --output warm-draws.csv
```

The named series and cuts come from the acquisition preset or an `--analysis` request. A fit request chooses the response, linear or log coordinate, evaluation count or explicit increasing full-window evaluation temperatures, BARS settings, peak intervals and posterior retention. The serializable regression settings cover B-splines, Normal or Student-t observations, a Poisson knot-count prior and local-Beta or uniform knot proposals. Region bounds are physical and optional at the survey endpoints. Omitting the bounds on one side uses the endpoint actually scheduled. `extract --replica 1 --spin-occupancy` reads one replica's series, cuts and draw counts. The published analysis includes `memberships.csv` for measured cuts, `bars-curve.csv` for the fit, and `bars-fit.json` for the transform and revision reference. Its `posterior/` directory reopens directly through `Maths.Regression.Export.BarsFitArchive`.

### Doc changes owed

Add the survey, named fit and posterior replay example to the SPC command guide. Describe the independent posterior archive in the BARS regression guide, including the distinction between the conditional-mean fit on its original mesh and evaluations of retained coefficient draws.

## 5B grid preview

`spc-grid` previews physical survey temperatures before dispatch. It accepts an SPC preset, an explicit physical window, or a saved survey. `auto:25` and `span:25` retain the bracket estimator and select 25 temperatures. For an irregular list, set `grid_coordinate` in its acquisition preset or pass `spc --grid-coordinate log`. An older explicit list can declare the coordinate in its preview with `--coordinate log`. The receipt records that declaration, the original and active bounds, endpoint coverage, measured replica IDs, proposed physical temperatures, and the requested replica count per new temperature. A revision-backed preview also identifies the revision by its digest. [Grid planner](../../src/clustering/graphical/spc/runtime/scheduling/SurveyGridPlanner.cs) · [Command](../../src/user-repl/commands/SpcGridCommand.cs)

```text
UserRepl spc-grid --config presets/spc/bwd1997-iris-profile.json --temperatures auto:25
UserRepl spc-grid --window 1e-12,2.86 --coordinate log --max-gap-fraction 0.05
UserRepl spc-grid --run-dir artifacts/iris-remeasurement/wide/iris/20261124T175746.890Z --revision 1 --bisect
```

To subdivide selected gaps, repeat `--gap left,right,k` using two adjacent measured temperatures and the desired interval count. `--window` changes the active bounds for this plan. `--no-endpoints` suppresses automatic endpoint proposals. `--output <new.json>` writes the receipt to a new file. An interval whose interior points collapse in sampler precision appears in `subdivisions` with `complete: false`.

### 5B qualification on Iris

The 451-temperature archive reused both historical endpoint doubles and all four replica IDs at each temperature. It proposed 450 interior points. Repeating the command in a fresh process produced a byte-identical receipt. Reading the original native checkpoints gave the same measured grid and proposals. Reading revision 2, which also contains equilibrium measurements, gave the same survey gaps. On the wide 721-temperature archive, bisection proposed 720 interior points and kept the measured hot endpoint at `2.860000000000013`. Both archives retained their original revision digests. A partial copy containing one interior checkpoint reported both endpoint coverages as unknown. [Qualification measurements](../../artifacts/spc-grid-5b/qualification.json) · [451-point preview](../../artifacts/spc-grid-5b/iris-451.json) · [721-point preview](../../artifacts/spc-grid-5b/iris-721.json)

For the initial-grid check, the Iris preset with `auto:9` supplied the graph and window. A separate survey used two replicas per temperature, five burn-in cycles and twelve measured cycles. All nine dispatched temperatures, the graph digest and the stored grid definition matched the initial preview exactly. Reopening revision 1 proposed eight midpoints. The 5% gap rule on an empty log window from `1e-12` to `2.86` proposed 21 temperatures. These counts qualify scheduling and carry no inference about the number of temperatures sufficient for a BARS fit. [Initial preview](../../artifacts/spc-grid-5b/preset-auto-nine.json) · [Measured survey preview](../../artifacts/spc-grid-5b/fresh-bisect.json) · [Planner tests](../../tests/VizCore.Tests/SurveyGridPlannerTests.cs)

The 25 targeted scheduling and thermal-fit tests passed. Across SPC/VizCore, 733 tests passed with the three saved-Iris checks enabled. The two existing Möbius fixture tests were skipped. [Targeted test results](../../artifacts/spc-grid-5b/targeted.trx) · [Full test results](../../artifacts/spc-grid-5b/viz.trx)

### Doc changes owed

Add `spc-grid`, the `auto:count` and `span:count` forms, and the measured-versus-proposed fields of the preview receipt to the SPC command guide.

## 5C acquisition and refitting

Pass a revision-backed preview to `spc-acquire`. The archive writer reserves the exact survey tasks under its exclusive lease before dispatch. Seeds use the same physical temperature and replica ID as a direct fixed-grid survey. On restart, the reserved plan supplies its budget and seeds. A conflicting plan fails before SW dispatch. Replaying a published plan returns its revision and reports zero executed tasks. [Acquisition implementation](../../src/clustering/graphical/spc/export/archive/SurveyRefinement.cs)

```text
UserRepl spc-grid --run-dir <run> --revision 1 --bisect --output bisect.json
UserRepl spc-acquire --run-dir <run> --plan bisect.json
UserRepl extract --run-dir <run> --revision 2 --bars-fit <fit-request.json>
UserRepl spc-grid --run-dir <run> --revision 2 --add-replica 0.15 --output replica.json
UserRepl spc-acquire --run-dir <run> --plan replica.json
```

In this example `0.15` is an exact measured temperature. Repeat `--add-replica T[,count]` for other measured locations. Use `--bisect` alongside it to request both kinds of work. The preview lists the new replica IDs. Acquisition accepts `--sweep`, `--seed` and `--workers` overrides. The published revision names its base digest, records its active planning window and carries the cumulative physical bounds for fitting. A narrow planning window selects where to spend measurements. Widening it can extend the transform of the new fit. Earlier fits keep their own transforms.

### Iris qualification

The test used the Iris graph preset, root seed 927, two replicas, 80 burn-in and 800 measured cycles per task. The initial survey comprised ten log-spaced temperatures between `1e-7` and `0.15`. Bisection requested nine new temperatures. After one of the eighteen new checkpoints was committed, the qualification runner killed its own acquisition process. Revision 1 was still the latest visible revision. A fresh process reused that checkpoint byte-for-byte, ran seventeen tasks, and published revision 2. Repeating the acquisition ran zero tasks.

| Revision | Measurements added | Temperatures in fit |
| --- | --- | ---: |
| 1 | Initial survey, two replicas per temperature | 10 |
| 2 | Nine midpoints, two replicas each | 19 |
| 3 | Third replica at `0.15`, bringing its pooled draw count to 2,400 | 19 |
| 4 | Hot endpoint `0.3`, two replicas | 20 |

The final fit included 41 survey batches on the expanded window. A separate Iris run acquired the same 20 physical temperatures up front and added the same third replica. Both fits used the same BARS settings and seed. Their observations and batch IDs agreed exactly, and both the fitted-curve and membership files matched byte-for-byte. The initial fit reopened with its original axis and revision digest. A sampler fixture also checked the updated magnetization variance against the retained draws and compared the refit with an independent single-round acquisition of the entire task union. The short BARS chains served the integration comparison. Scoring peaks and splits on held-out Iris measurements is the next scientific experiment. [Live qualification receipt](../../artifacts/spc-refinement-5c/qualification.json) · [Restart and direct-fit test](../../tests/VizCore.Tests/SurveyRefinementTests.cs)

A preview saved by 5B acquired all sixteen requested tasks on a private copy of its original run. The final build also replayed each of the three published Iris refinements with zero extra tasks and reproduced the direct fit again. The SPC/VizCore suite passed 735 tests with all saved-Iris checks enabled. The two existing Möbius fixtures were skipped. [Replay receipt](../../artifacts/spc-refinement-5c/final-replay.json) · [Test results](../../artifacts/spc-refinement-5c/viz-final.trx)

### Doc changes owed

Add the preview, acquire, resume and refit example to the SPC command guide, including replica-only refinements and per-revision fit bounds.

## Experiments enabled by the manual workflow

Keep endpoint-inclusive uniform reconnaissance available as a reference design. The graph-derived window can already be varied before sampling. A subsequent experiment can use pilot energy fluctuations to estimate thermodynamic length and place points at equal increments of that length. Record the pilot revision and the resolved coordinate map so that initialization and subdivision can share it. Compare policies at equal SW budgets on both peak localization and measured split brackets. The primer records why an energy-based interval score and a connectivity-based score can emphasize different events. [Thermodynamic length and stopping experiments](stopping-theory-primer.md)

An automated stopping experiment can later consume the same revision and issue the same acquisition requests as the operator. This permits independent tests of global grid adequacy, posterior feature uncertainty and local partition stability, with each decision traceable to measurements already available at the time. [Proposed refinement and stopping decisions](thermal-profile-refinement-design.md#proposed-refinement-and-stopping-decisions)
