# SPC temperature surveys and BARS fits

A survey measures a fixed Potts graph at specified physical temperatures. Each temperature–replica pair gets an independent Swendsen–Wang (SW) run. Revision 1 publishes the measurements and requested partitions. BARS fits a named scalar response across that revision. After inspecting the curve and the measured memberships, the caller can acquire more temperatures or replicas and fit the new revision. The caller chooses when to end the survey.

## Acquire and fit

Run from the repository root with the built `UserRepl` executable, or substitute `dotnet run --project projects/UserRepl/UserRepl.csproj -c Release --` for `UserRepl`. The example fits magnetization variance with four BARS chains, each using 6,000 burn-in and 8,000 retained draws. The fit request also specifies the log-temperature axis and separate cold and warm peak intervals. [Iris BARS preset](../../presets/spc/bars-iris-magnetization.json)

```text
UserRepl spc-grid --config presets/spc/bwd1997-iris-profile.json --temperatures logspace:1e-7,0.15,25 --replicas 2
UserRepl spc --config presets/spc/bwd1997-iris-profile.json --survey-only --temperatures logspace:1e-7,0.15,25 --replicas 2 --sweep burnin=20,cycles=40 --bars-fit presets/spc/bars-iris-magnetization.json
UserRepl bars-read <fit-dir>
UserRepl bars-read <fit-dir> --temperatures 0.01,0.04,0.07 --output draws.csv
```

`<run>` is the run directory and `<fit-dir>` is its printed analysis directory containing `bars-fit.json`. The two SW replicas contribute 40 measured draws each at each of 25 temperatures, giving BARS 25 pooled responses. The 32,000 retained spline draws and 361 evaluation points require no additional SW sampling. For the acquisition preset's full grid, omit `--temperatures` on `spc` (451 points from $10^{-12}$ to 0.2).

Define the fit response in `analysis.series`. The Iris acquisition preset also requests a cluster cut at each measured temperature. A custom analysis request can be supplied with `--analysis <file>`. [Iris acquisition preset](../../presets/spc/bwd1997-iris-profile.json) · [Analysis request and available observables](./SpcAnalysis.md#post-run-sweep-analysis)

## Choose what the survey keeps

**Susceptibility or BARS only.** A checkpoint saves one final spin per site and the RNG state for continuation. The default survey also saves scalar moments, the log-binned cluster-size histogram and a record of energy, magnetization, sum of squared FK cluster sizes and largest FK cluster size for every measured draw. These suffice for both `chi_m * T / N` and `chi_m / N`. For a lightweight survey, use the following fields in a dataset and graph preset, omitting `partitions`, `retention` and `accumulation`. The response name matches the Iris BARS fit request.

```json
{
  "survey_only": true,
  "analysis": { "series": { "magnetization_fluctuation": "chi_m * T / N" } }
}
```

**Cuts at each temperature.** A declared FK-based cut automatically enables co-membership counts along graph edges. To defer the choice of cut until replay, add the following field to the survey preset. It saves one count per graph edge slot, accumulated across draws. Those counts and the archived graph support later threshold changes. The color and FK partition histories can both stay off.

```json
{
  "retention": { "edge_statistics": ["fk_co_membership"] }
}
```

**Node colors or FK partitions on individual draws.** Use independent thinning intervals when an analysis needs the sampled configurations themselves. With the following field, a 40-draw measurement saves colors at zero-based draws 0, 10, 20 and 30 and FK partitions at draws 0 and 25. An omitted or zero interval disables that history. The setting applies to each temperature and replica. BARS's `retain_draws` controls the fitted spline draws separately.

```json
{
  "accumulation": "spins=10,partitions=25"
}
```

The run manifest records the effective survey settings under `sweep.retention`. Archive refinements reuse `run.retention` from `sweep-archive/archive.json`, so choose the histories needed for later analysis before the first acquisition. `survey_only` ends after the survey. In a full fixed-grid clustering run, a separately sampled equilibrium pass at the chosen temperature collects bond formation, spin agreement and FK co-membership with both draw histories off. [Engine settings and checkpoint encoding](./SpcEngine.md#configuration)

### Named memberships from sampled partitions

To score a conventional cut or a previously discovered core, take the `reference` object from its `spc-index` report. Place one such object per name in the ordered list below. The example names one set in a four-site dataset. In a real request, use the dataset ID and node order recorded in the archive's observation domain. The sets must be disjoint and may cover a subset of the sites.

```json
{
  "partition": "connected_colors",
  "every": 2,
  "references": [
    {"name":"core A","membership":{"domain":{"dataset_id":"four","node_order_id":"rows","count":4},"vertices":[0,1]}}
  ]
}
```

Save this object as `membership.json` for replay, or embed it as `retention.draw_membership` in a survey preset to count during sampling. The setting is optional. Live counting also runs during a separately sampled chosen-temperature equilibrium measurement. Each temperature and replica has its own counts. Live scoring requires no color or FK histories. Replay uses `spins=k` for `connected_colors` and `partitions=k` for `fk_components`. The scoring interval must be a positive multiple of the retained interval. Both start at measured draw zero after burn-in.

```text
UserRepl spc-index --run-dir <archive> --replay membership.json --replica 2 --temperature 0.05 --output replay.jsonl
UserRepl spc-index --run-dir <archive> --recorded-membership --output live.jsonl
```

Each command emits one JSONL record per selected survey measurement. `connected_colors` forms connected components along graph edges whose endpoints have the same post-update color. `fk_components` uses the sampled bond components. A component inherits a name when its intersection contains strictly more than half of both the component and the named set. Every site in that component receives the name, including sites outside the original set. Ties and unrecognized components contribute to unmatched.

For `K` names, site `i` occupies `result.counts.site_counts[i*(K+1) .. (i+1)*(K+1))` in `names` order, with unmatched in the final column. Divide each entry by `result.counts.draws` for that site's empirical membership probabilities. The row sums to the scored draw count. `result.counts.recognized[j]` counts draws in which name `j` was recognized anywhere. To pool replicas using equal weight per draw, add their counts and denominators for the same reference, representation and temperature. The number of names comes from the reference family and can exceed the number of Potts colors.

## Temperatures and coordinates

| Choice | Control | Meaning |
|---|---|---|
| Physical window | `logspace:L,H,K` or `linspace:L,H,K` | $K$ temperatures, including both positive endpoints for $K\ge2$. `auto:K` and `span:K` estimate bounds from the graph and use the requested count. [Bracket formulas](./SpcEngine.md#sweeps) |
| Irregular grid | `--temperatures T1,T2,...` | Exact physical values. Declare `--grid-coordinate log` or `linear` (preset `grid_coordinate`) for subsequent subdivision. |
| Fit axis | `coordinate` in the fit request | For $u(T)=\log T$ or $T$, use $x=[u(T)-u(L)]/[u(H)-u(L)]$. Thus $x=0$ represents the positive cold endpoint $L$. The fit records its transform and reports temperatures in physical units. |
| Readout mesh | `evaluation_count` or `evaluation_temperatures` | Default 201 points uniform in $x$. An explicit physical mesh must increase strictly and include both fit endpoints. |

Choose the physical bounds before resolution. A feature beyond an endpoint requires measurements outside the original window. Refining the interior only improves coverage inside it.

## Read the measurements

Let $N$ be the number of graph sites (150 for Iris), $q$ the number of spin labels, and $N_{\max}$ the number of sites carrying the most frequent label **in one SW draw**. Several disconnected FK components can receive the same label. With $D_T$ measured draws pooled across survey replicas at physical $T$,

$$
m=\frac{qN_{\max}/N-1}{q-1},\qquad
\chi_m(T)=\frac{N}{T}\left(\overline{m^2}_T-\bar m_T^2\right).
$$

The bars denote averages over all $D_T$ draws. The expression `chi_m * T / N` gives the pooled magnetization variance plotted in the BWD comparison. `chi_m / N` gives that variance divided by $T$. BARS receives one response per distinct measured $T$. It records $D_T$ and the contributing batch IDs as provenance. Replica counts affect the pooled response and carry no regression weight.

BARS fits $f(x)=\sum_j\beta_j B_j(x;\kappa)$, where the number and locations of spline knots $\kappa$ vary across posterior draws. The `regression` object controls the observation law (`observation_model` is `Normal` or `StudentT`), knot-count prior (`poisson_mean`), chain budgets and seed. Exact per-draw extrema support location readouts between mesh points.

For the Iris cut, $c_{ij}$ is the fraction of pooled draws in which edge endpoints share an FK component. The implied spin agreement is $[1+(q-1)c_{ij}]/q$. The preset joins edges with agreement strictly above 0.5, applies strongest-neighbor completion, then ranks the connected components by size. A fluctuation peak locates a transition candidate. To determine where a branch resolves, compare the node memberships across neighboring measured temperatures. Size ranks and numeric cluster labels are local to each cut.

| Output in `<fit-dir>` | Interpretation |
|---|---|
| `analysis.json`, `sweep.csv`, `memberships.csv` | Measurement provenance, named series and requested size ranks, and measured node labels for requested cuts. `extract --replica r --spin-occupancy` recovers the largest color-class count from the saved magnetization and pairs it with the largest FK component size per draw in `spin-occupancy.csv`. It works with the default survey record. |
| `bars-curve.csv` | Physical $T$, fit coordinate $x$, fitted mean, posterior SD, pointwise $\hat R$, expected significant-peak count in the mesh bin, and probability that a significant peak span covers the point. |
| `bars-fit.json` | Revision digest, transform, measured observations, mesh, global argmax and peak readouts. Named `peak_intervals` use physical bounds. Each draw contributes its highest significant interior peak in the interval if detected. The median and central 95% interval condition on detection. Read them alongside detections by chain and the convergence verdict. |
| `posterior/` | Generic BARS summary. With `retain_draws: true`, `bars-read --temperatures … --output …` evaluates the stored joint spline draws at new in-window temperatures, one row per chain and draw. Partitions require SW measurements at the requested temperature. |

## Refine and refit

```text
UserRepl spc-grid --run-dir <run> --revision 1 --bisect --output bisect.json
UserRepl spc-acquire --run-dir <run> --plan bisect.json
UserRepl extract --run-dir <run> --revision 2 --bars-fit presets/spc/bars-iris-magnetization.json
UserRepl spc-grid --run-dir <run> --revision 2 --add-replica 0.15 --output replica.json
UserRepl spc-acquire --run-dir <run> --plan replica.json
UserRepl extract --run-dir <run> --revision 3 --replica 0 --spin-occupancy
```

Read `plan.reused` for measured temperatures and replica IDs, `plan.proposed` for new temperatures and `additional_replicas` for more runs at measured points. Bisection adds 24 geometric midpoints, giving 49 temperatures. The third replica raises the hot endpoint from 80 to 120 draws. `extract` reanalyzes the selected revision without running SW.

- `--gap left,right,k` splits one adjacent measured gap into $k$ equal intervals in its declared coordinate. Bisection uses $k=2$. `--max-gap-fraction f` limits gaps to fraction $f$ of the active coordinate width. The receipt reports subdivisions that collapse at floating-point precision.
- `--window L,H` focuses or extends the planning window. Endpoints are proposed by default. `--no-endpoints` suppresses automatic endpoint additions. A refit uses the revision's cumulative survey bounds and all its survey temperatures. Earlier fit archives keep their original axes.
- `--replicas R` sets the replica count at each new temperature. Repeat `--add-replica T[,count]` to increase sampling at exact measured temperatures. Both kinds of work can share one receipt.
- `spc-acquire` requires a revision-backed receipt. It reserves tasks, seeds and budgets before dispatch. Its `--sweep`, `--seed` and `--workers` options control acquisition. To resume after interruption, rerun the same plan. Completed tasks are reused, and replay of a published plan returns the same revision with zero new tasks.

## C# entry points

| Assembly | Responsibility and entry points |
|---|---|
| `Clustering.Graphical.SPC` | `SurveyGridPlanner.Initial`, `Preview` and `NextReplicas` plan physical measurements. `FixedGridSweepStrategy.AcquireSurvey` runs the initial grid. `SweepArchive.Open` selects a revision. `MeasuredGrid()`, `AnalyzeWithSavedCuts` and `AnalyzeReplica` read it. `SurveyRefinement.Acquire` executes a receipt and returns the published archive plus planned and executed task counts. |
| `Clustering.Graphical.SPC.Bars` | `ThermalProfileFit.Build(archive, analysis, request)` maps a named response to the fit axis. `ThermalFitArchive.Write` and `Open` persist and reopen the fit. `ReadMeasurements()` reopens its source revision. `Evaluate(temperatures)` streams retained draws in physical coordinates. |
| `Maths.Regression`, `Maths.Regression.Export` | `BarsFitSpec.Fit(x, y, grid)` owns spline inference and readouts. `BarsFitArchive.Write`, `Open` and `ReadDraws()` persist and replay the generic posterior. [BARS regression](../Maths/Regression/BARS.md) |

To read a saved fit and its measured cuts from C# using the Iris example above:

```csharp
using Clustering.Graphical.SPC.Bars;

var fit = ThermalFitArchive.Open(analysisDirectory);
var measured = fit.ReadMeasurements();
var cutsByTemperature = measured.Partitions["spin_correlation_cut"];
var splineDraws = fit.Evaluate([0.01, 0.04, 0.07]);  // one Values array per chain/draw
```
