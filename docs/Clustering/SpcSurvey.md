# SPC temperature surveys and BARS fits

A survey measures a fixed Potts graph at specified physical temperatures. Each temperature–replica pair gets an independent Swendsen–Wang (SW) run. Revision 1 publishes the measurements and requested partitions. BARS fits a named scalar response across that revision. After inspecting the curve and the measured memberships, the caller can acquire more temperatures or replicas and fit the new revision. The caller chooses when to end the survey.

## Acquire and fit

Run the commands from the repository root using the built `UserRepl` executable, or substitute `dotnet run --project projects/UserRepl/UserRepl.csproj -c Release --` for `UserRepl`. Save the following as `fit.json`. This small budget exercises the workflow. The [Iris fit preset](../../presets/spc/bars-iris-magnetization.json) gives a four-chain example with separate cold and warm peak intervals.

```json
{
  "response": "magnetization_fluctuation",
  "coordinate": "Log",
  "evaluation_count": 101,
  "retain_draws": true,
  "regression": { "chains": 2, "master_seed": 22, "burn_in": 100, "max_samples": 200 }
}
```

```text
UserRepl spc-grid --config presets/spc/bwd1997-iris-profile.json --temperatures logspace:1e-7,0.15,25 --replicas 2
UserRepl spc --config presets/spc/bwd1997-iris-profile.json --survey-only --temperatures logspace:1e-7,0.15,25 --replicas 2 --sweep burnin=20,cycles=40 --bars-fit fit.json
UserRepl bars-read <fit-dir>
UserRepl bars-read <fit-dir> --temperatures 0.01,0.04,0.07 --output draws.csv
```

`<run>` is the run directory and `<fit-dir>` is its printed analysis directory containing `bars-fit.json`. The example measures 25 temperatures with two replicas and 40 post-burn-in draws each. The 101 spline evaluation points cost no additional SW draws. For the preset's full temperature grid, omit `--temperatures` on `spc` (451 points from $10^{-12}$ to 0.2).

The [acquisition preset](../../presets/spc/bwd1997-iris-profile.json) supplies the graph, $q$, SW settings, retention, named series and per-temperature cuts. `--analysis <file>` supplies a custom analysis request. Define the fit response in `analysis.series`. Acquisition retains the edge statistics required by requested cuts. Use `retention.edge_statistics` to save others, or `--accumulation partitions=10,spins=10` to keep every tenth FK partition and spin vector. Later cuts require the corresponding saved statistics. [Analysis request and available observables](./SpcAnalysis.md#post-run-sweep-analysis)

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
| `analysis.json`, `sweep.csv`, `memberships.csv` | Measurement provenance, named series and requested size ranks, and measured node labels for requested cuts. `extract --replica r --spin-occupancy` also writes `spin-occupancy.csv` with maximum spin-label count and largest FK component size per draw. |
| `bars-curve.csv` | Physical $T$, fit coordinate $x$, fitted mean, posterior SD, pointwise $\hat R$, expected significant-peak count in the mesh bin, and probability that a significant peak span covers the point. |
| `bars-fit.json` | Revision digest, transform, measured observations, mesh, global argmax and peak readouts. Named `peak_intervals` use physical bounds. Each draw contributes its highest significant interior peak in the interval if detected. The median and central 95% interval condition on detection. Read them alongside detections by chain and the convergence verdict. |
| `posterior/` | Generic BARS summary. With `retain_draws: true`, `bars-read --temperatures … --output …` evaluates the stored joint spline draws at new in-window temperatures, one row per chain and draw. Partitions require SW measurements at the requested temperature. |

## Refine and refit

```text
UserRepl spc-grid --run-dir <run> --revision 1 --bisect --output bisect.json
UserRepl spc-acquire --run-dir <run> --plan bisect.json
UserRepl extract --run-dir <run> --revision 2 --bars-fit fit.json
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
