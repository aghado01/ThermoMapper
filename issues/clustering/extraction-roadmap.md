# Clustering extraction roadmap

Status: draft from the design discussion of 2026-12-08/09. Nothing here is built. Decisions marked **open** are not
settled.

Scope: pull shared pieces out of the clustering engines (GMM first among them) into `Clustering.Primitives`, the
resolution layer and `maths`, and remove the duplicate logic across them. Defects found on the way are fixed in their
own commits. The GMM build-out (more models, estimators, criteria, manifolds) and the SPC → GMM bridge come after, as
their own initiatives; their notes close this page so the extraction is shaped for them. Mapper is out of scope: its
follow-ups are on the [Shelf](../SHELF.md) under "Mapper follow-ups from the clustering resolution work".

## At a glance

1. **Maths** (M): log-sum-exp, the multivariate normal, divergences between Gaussians, entropy, standard-normal draws,
   the weighted fit of one distribution family.
2. **Clustering.Primitives** (S1, S3, C1, C2, C5, C6): `Assignment` operations, `Groups` operations and producers,
   abstention conventions, the model-predictor interface.
3. **Resolution layer** (S4–S6, C3, C4): the rename, shared tree selection, the completion seam, mode grouping and
   entropy merging on the shared tree.
4. **Engines adopt** (R, D): GMM, k-means, e-means, HDBSCAN, the thermal resolvers and dendrogram cuts move onto the
   shared pieces, and the defects this exposes are fixed.
5. **Evaluation** (S7, D4): abstention counting as an option, coverage beside every score.
6. **Cleanup sweep**: delete superseded code, then the doc batch.

## Placement rule

- **A piece is as general as its inputs.** It goes to the lowest layer that holds the types it reads, not to the layer
  of the engine that first needed it. Evaluation is general because external scores read only labels and a
  reference; the bond evaluators also read a graph, which is why `Clustering.Evaluation` references
  `Graphs.Primitives`.
- **Maths owns distributions; GMM owns fitting a mixture to data.** Maths holds single distributions and mixtures as
  distributions: densities with their normalizers, sampling, the weighted fit of one family, distances between
  distributions. `Clustering.Statistical.GMM` holds EM, the constraints and priors it fits under, supervision, choosing
  K, and reading clusters out of the fit. The hyperbolic mixture paper (KY 2604.24895) names the seam: weighted
  maximum-likelihood estimation of one component is the fundamental subproblem in mixture fitting.
- **Engines don't reference each other or their consumers.** Compositions (SPC → GMM, Mapper's clusterers) sit above
  both and speak shared types.

## How a move lands

- **Move** commits keep behavior, and a parity test pins the old outputs bit for bit.
- **Fix** commits are separate. Their tests assert the corrected reference, never parity with the flaw.
- A move that cannot keep its bits (a solve in place of an explicit inverse, another random stream, another summation
  order) is listed under open decision 8 and decided before it lands.
- New code goes beside the old; deletions wait for the cleanup sweep.
- Seams take the shape the known future needs (manifold families, t components, priors, warm-started partial fits)
  while implementing only today's behavior.

## Unassigned points: three stages

| Stage | Question | Examples | Home |
|---|---|---|---|
| 1. Abstain | Which points get no label? | engine selection (HDBSCAN EOM vs leaf); reject rules on soft membership (largest posterior ≤ θ, top-two margin); outlier rules (density floor, Mahalanobis against χ²); inside the model, a GMM noise component | selection in the engines; reject rules in Primitives (they read `Groups`); outlier rules where their evidence lives; the noise component in GMM |
| 2. Complete | Which unassigned points take an existing label? | Ascend, Capture, neighbor vote, `Groups` argmax, prediction from a fitted model | `Assignment` and `Groups` rules in Primitives; graph rules in the resolution layer; model prediction behind an interface in Primitives, implemented by each engine |
| 3. Count | How does a consumer that can't hold abstentions count them? | drop, one extra cluster, one cluster per point | operations in Primitives; the choice belongs to the consumer's config (evaluation, later Mapper) |

- **Outlier vs ambiguous.** A floor keeps outliers unassigned; completion resolves the ambiguous points between cores.
- **Completion invariants.** A completion reads only the core labels (so point order doesn't matter), never relabels an
  assigned point, never merges cores, and returns the core and completed assignments side by side. Blatt–Domany step
  2 (`AffinityThreshold.Connect(peripheralCapture: true)`) can fuse cores, so it belongs to the operator, not to
  completion.
- **Evidence comes from the engine.** ThermalEom supplies a landscape column; SPC its correlations as edge weights and
  `MembershipCounts` as `Groups`; HDBSCAN its mutual-reachability graph and λ; GMM its responsibilities, density and
  model; k-means its centroids. Validation rejects a completion whose evidence the engine lacks.
- **Sizes after a reject.** A post-hoc reject rule can leave a cluster below the engine's minimum size; proposed, the
  cluster stands (open decision 9).
- **GMM.** Completion mostly does not apply: the model labels every point, so its abstentions are deliberate.

## Inventory

### Redundancies

| ID | Logic | Copies | Shared home |
|---|---|---|---|
| R1 | Climb to the nearest selected ancestor | `Condensation.ResolveLabeled`, `Condensation.ToAssignment`, `LandscapeWalk.ToAssignment` | one resolver over parent pointers |
| R2 | Excess-of-mass selection, bottom-up, topmost only | `Condensation.SelectByExcessOfMass`, `LandscapeWalk.SelectByExcessOfMass` | one EOM over parent pointers |
| R3 | Densify labels | `UnionFindLabeler.Densify`, `EvaluationHelpers.MapLabelsToDense`; `Dendrogram.CutToK`/`CutAt` densify, then drop the `Assignment` | an `Assignment` operation |
| R4 | Abstention conventions | raw `< 0` and `>= 0` tests (`HdbscanResult.IsNoise`, `HdbscanSession.NoiseCount`, GMM `hardLabels`); `HdbscanSession.MapNoiseToOwnCluster`; `EvaluationHelpers.AssignedSubset` and `AssignedByPredicted` | `Assignment` operations and the stage-3 option |
| R5 | Nearest-center assignment | `AssignLabels` in `kmeans.cs`, `EMeans.Assign` and `EMeans.Nearest`, the nearest-seed partition inside GMM `RobustInitialize` | one primitive (home: open decision 7) |
| R6 | Seeding | `KMeansPlusPlus.Cluster`'s private copy beside `KMeansPlusPlusSeeding.Seed` (see [emeans-design](emeans-design.md)); Fisher–Yates copies in GMM `RandomInitialize` and `RobustInitialize` | `KMeansPlusPlusSeeding` and one random-draw seeder |
| R7 | Point → component → cluster composed by hand | `ToClusterLabels` in `src/viz-core/gmm_adapter.cs`, `projects/VizApi/Program.cs` (near line 435), `MapperGMM` (Shelf) | GMM's resolution returning `Assignment` |
| R8 | The periphery-completion option | `ThermalPeripheryCompletion`, declared in `ThermalEom.cs` and reused by `HierarchyEom`; the `Periphery` string in `SweepAnalysisConfig` and `RunManifest` | the completion seam (S5) |
| R9 | Log-sum-exp | GMM's E-step inline, `PredictiveChecks.LogSumExp` (internal), `Tournament.LogSum`; `IContinuousDistribution.LogAdd` covers two terms only | M1 |
| R10 | Standard-normal draws (Box–Muller) | `GaussianComponent.Sample`, `Normal.SampleStandard`, `ICA`, `SpectralNoiseField`, `SubspaceAnnealer`, `SyntheticData`, `HyperbolicEyeTorus` | `Normal.SampleStandard` (stream changes: open decision 8) |
| R11 | Entropy | `EntropyMergeStrategy`'s own `XlogX` | `Shannon.EntropyNats` |
| R12 | Weighted mean and scatter | GMM `MaximizationStep` with `GaussianComponent.CommitScratch` | `EuclideanMean.ComputeWithScatter` (check that its divisor is the total weight, as maximum likelihood needs) |
| R13 | Gaussian log-density | `GaussianComponent` (explicit Σ⁻¹ through `Mahalanobis`); inline multivariate-normal log-densities in regression (`Pointwise.cs`, `BassBasisDensity`, `CalibrationModel`, `GpRegression`, `HierarchicalPSpline`) | M2; audit the regression copies, which may be specialized marginals |

### Out of GMM into maths

| ID | Piece | Notes |
|---|---|---|
| M1 | Log-sum-exp over a span | retires R9 |
| M2 | Multivariate normal: a mean and an `ISpdFactor`; log-density, squared Mahalanobis and draws through the factor | `DenseCholesky` already gives the log-determinant, `bᵀA⁻¹b` by solves, and draws; `GaussianComponent` becomes a weight, this, and EM scratch |
| M3 | Divergences between two Gaussians | `BhattacharyyaCoefficient` moves beside `KLDivergence` and `JSDistance`; Gaussian KL joins it; Gaussian W2 later (home: open decision 10) |
| M4 | A differentiable log-density in ℝᵈ (value and gradient) and an ascent routine over it | generalizes `ModeAscent`; a mixture of normals implements it; on a manifold the step goes through `IRiemannianManifold.ExpMap` |
| M5 | The weighted fit of one distribution family, warm-startable | Euclidean Gaussian = `EuclideanMean.ComputeWithScatter`; robust = `EuclideanMedian`; manifold = `GeometricMean` or `ManifoldMedian` (same output layout); the warm start allows generalized EM's partial updates |
| M6 | Entropy of soft membership | retires R11 |

### Out of GMM into shared clustering

| ID | Piece | Notes |
|---|---|---|
| C1 | `Groups.Pool(map)`: membership summed over a component → cluster map | the pooled posterior; SPC's `MembershipCounts` is the other producer |
| C2 | Reject rules on `Groups` (largest ≤ θ, margin), returning a partial `Assignment` | Bishop 1.5.3; runs on pooled membership |
| C3 | Entropy merging as an operation on any `Groups` | `EntropyMergeStrategy` works from the responsibilities and uses the components only to count them; it yields a merge sequence and a `Dendrogram` |
| C4 | Mode grouping as single linkage at τ over the ascent end points, cut with `Dendrogram.CutAt` | replaces the greedy loop (D3) |
| C5 | A model-predictor interface | completion's model kind and out-of-sample labeling are one operation |
| C6 | Error-rate estimate from `Groups`: 1 − the mean largest posterior | McL 2.8.5; a quality reading for any soft clustering |

### Other shared clustering pieces

| ID | Piece |
|---|---|
| S1 | `Assignment` operations: densify, compose through a map, all-unassigned, abstentions as one cluster or as singletons, sizes and members; raw sentinel tests replaced |
| S2 | Producers return `Assignment`: GMM `Predict`, merge maps (open decision 4), k-means, e-means, `HdbscanResult`, dendrogram cuts |
| S3 | `Groups` producers: GMM responsibilities, SPC `MembershipCounts` (keeping the unmatched column: the evidence of no cluster) |
| S4 | Rename `Clustering.Dendrograms` → `Clustering.Resolution`, with role folders (trees, selection, completion, thermal) (open decision 1) |
| S5 | The completion seam: one shared option {None, Ascend, Capture, …}, an evidence record each engine fills, and a floor; `ThermalPeripheryCompletion` moves out of `ThermalEom.cs`; `PeripheryPolicies.Capture` becomes reachable; `peripheralCapture` is renamed `LinkStrongestNeighbor` (open decision 2) |
| S6 | Shared tree selection: R1 and R2 |
| S7 | Evaluation: stage-3 counting as an option, and coverage with every score (open decision 3) |

### Defects

| ID | Defect | Fix |
|---|---|---|
| D1 | A GMM point takes its best single component's cluster, not the cluster with the most pooled responsibility. With r = (0.40 A, 0.35 B1, 0.25 B2) and B1, B2 merged, today's label is A; pooled, it is B at 0.60 | C1, then argmax |
| D2 | Modal merging ascends component means, never points; `ModeAscent.GetBasin` is unused and returns a component index | per-point ascent defines the clusters |
| D3 | Mode grouping is greedy, order-dependent and not transitive | C4 |
| D4 | The external evaluators (ARI, NMI, purity, homogeneity, completeness, Rand) drop the points the prediction left unassigned and report no coverage, so abstaining more raises their scores | S7 |
| D5 | HDBSCAN returns no `Assignment`; noise is tested with `< 0`; noise-as-own-cluster lives in the session | S1, S2, S7 |
| D6 | `PeripheryPolicies.Capture` is unreachable; Ascend is hard-wired to the coldest landscape column | S5 |
| D7 | `Dendrogram.CutToK` and `CutAt` drop the `Assignment` | S2 |
| D8 | GMM source comments point to `docs/gmm.md`; the page is `docs/Clustering/GaussianMixtures.md` | cleanup sweep |

## Sequence

1. **Maths**: M1, M2, M3, M6; check M5's divisor; M4's interface. R9–R11 and R13 retire as their consumers move.
2. **Clustering.Primitives**: S1, S3, C1, C2, C6, C5's interface; R3, R4.
3. **Resolution layer**: S4, S6 (R1, R2), S5 (R8), C3, C4.
4. **Engines adopt**: GMM (S2, M2, M5, R5, R6, R12; fixes D1–D3); k-means and e-means (R5, R6, S2); HDBSCAN (S2,
   D5); the thermal resolvers (S5, D6); dendrogram cuts (D7); the viz and VizApi callers (R7), behavior kept. Mapper
   gets mechanical caller updates only.
5. **Evaluation**: S7 (D4).
6. **Cleanup sweep**: delete what was superseded, D8, then the doc batch (`docs/Clustering/GaussianMixtures.md`,
   `ClusterResolution.md`, `ClusterEvaluation.md`).

Each phase ends with a fresh-eyes review before the next starts. A brief per phase is written when the phase is
picked up.

## Open decisions

1. Rename `Clustering.Dendrograms` → `Clustering.Resolution`.
2. Completion as one shared option, an engine-supplied evidence record and a floor, rather than policy objects passed
   in.
3. Whether evaluators take `Assignment`; whether references may be partial, and how a reference's own unlabeled
   points are counted.
4. Merge maps: an `Assignment` over components, or a distinct `ComponentMap` type (`Assignment` is documented as over
   points).
5. Per-point ascent costs about N × steps × K × d². Proposed: it is the definition of modal clusters, with no cheaper
   substitute under the same name.
6. Whether an unassigned point records why: outlier, ambiguous, or claimed by a noise component.
7. The home of seeding and the nearest-center partition: `Maths.Geometry`, `Clustering.Primitives` or
   `Clustering.Geometric`.
8. Moves that change low bits or random streams: `KMeansPlusPlus.Cluster`'s seeding, Box–Muller consolidation, the
   log-density by solves instead of an explicit inverse, the M-step through `EuclideanMean`.
9. A post-hoc reject that leaves a cluster below the minimum size. Proposed: the cluster stands.
10. The home of divergences between Gaussians: `Maths.Information` or `Maths.Distance`.

## After the extraction: the GMM build-out

The module today: one full-covariance Gaussian family; one EM behind four `Fit` overloads; random, robust and explicit
initialization; BIC over K; entropy and modal merging. Gaps against McLachlan & Peel (2000, "McL") and Bishop (2006),
with the sections to read:

| Stage | Gap | Sources |
|---|---|---|
| Model | covariance structures; a noise component; t components; factor analyzers | McL 3.12, 7.7 (and Example 3.11), ch. 7, ch. 8; Bishop 12.2 |
| Estimation | the stopping test is absolute on the total log-likelihood, so it tightens as n grows; the covariance ridge is an unstated prior; the soft-constraint blend is not a likelihood method; the π update ignores how the labels were sampled | McL 2.10, 2.11, 2.12.4, 2.13, 2.19 (eq. 2.74), 2.20, 2.21; Bishop 9.3–9.4 |
| Supervision | a pin reaches one component only; labeled points don't initialize the fit; soft evidence as r ∝ s·π·f (not yet checked against a source) | McL 2.9, 2.19 |
| Initialization | unseeded by default; spurious maximizers | McL 2.12, 3.9.3, 3.10 |
| Abstention | the reject option; atypicality; the noise component | Bishop 1.5.3; McL 2.18, 7.7 (eq. 7.37) |
| Choosing K | ICL and NEC; evidence by `LadderEvidence`; reversible jump | McL 6.9.3, 6.9.6, 6.10; Bishop 10.2 |
| Bayesian | Gibbs from `ConjugateUpdates`, `InverseWishart` and `GaussianConditional`; a Dirichlet is missing | McL ch. 4; Bishop 10.2 |
| Manifolds | one distribution family per manifold, with its normalizer; EM unchanged | KY 2604.24895 (hyperbolic), 2106.06375 (spherical normal), 2608.02593 (a normalizer that varies with the center) |

For layout: classification EM gives the k-means criterion under equal weights and restricted equal covariances (McL
2.21; Bishop 9.3.2), so k-means is a special case of the mixture machinery in theory.

## After the extraction: SPC → GMM

The design is Azriel's, from spike sorting with SPC and GMMs in MATLAB: SPC finds the clusters and labels the dense
cores, and GMM completes them. SPC acts as a prior for EM, and many components per cluster cover shapes that are not
ellipsoids (McL 1.15.1: the components then match subgroups, not groups).

| SPC supplies | Effect on EM | Where |
|---|---|---|
| Structure: K, and which components belong to which cluster | removes the search over K and over grouping | the initializer and a component → cluster map given up front |
| Labels: cores, or draw frequencies | a prior on each point's latent label | supervision in the likelihood (`Assignment`, `Groups`) |
| Parameters: each core's mean, scatter and size | Normal–inverse-Wishart and Dirichlet priors (MAP) | the M-step; `InverseWishart` exists, a Dirichlet does not |
| Path: start near SPC, then let go | picks the local maximum without moving it | the annealing schedule; `AnnealedSoftConstraint`'s default λ from 0.8 to 0 does this |

- **Theory: McL 2.20, nonrandom partial classification.** Labels assigned by region are ignorable, so pinning the cores
  and fitting on all points gives the MLE of eq. 2.75, with labeled points counting toward π (what `Fit` does today).
  Fitting on the cores alone is biased by truncation. Table 2.4: the labels help most when groups overlap.
- **Caveats.** SPC picks its region from the same data (empirical Bayes: state a pseudo-count and sweep it). Core labels
  can be wrong (soft evidence hedges). A cluster may need several components, so a pin goes to a cluster's components.
- **Prerequisites here.** S3 (with the unmatched column as noise evidence), M5, the partition initializer pulled out of
  `RobustInitialize` (R5), `Fit` taking `Assignment` and `Groups`, C5, and W2 matching between core Gaussians and
  fitted components (next section).

## After the extraction: Wasserstein and optimal transport

- **Exists.** `Wasserstein1`, `EarthMover.Distance1D`. Reading: Villani (2006) in `bibliotecha/codices/Villani2006`;
  Ho et al. (2017), Wasserstein means for multilevel clustering, in `bibliotecha/compendia/tda`.
- **Maths.** A discrete transport-plan solver (exact and Sinkhorn); Gaussian W2 (needs an SPD square root, which
  `MatrixFunctions.Symmetric` gives); a W2-like distance between vMF laws (KY 2504.14164); Bures–Wasserstein as an
  `IRiemannianManifold`, so `GeometricMean` and `ManifoldMedian` give Gaussian barycenters and Wasserstein medians
  (KY 2209.03318); free-support barycenters and medians (KY 2509.11435, 2606.19148); heterogeneity and eccentricity
  across fits or draws (KY 2603.14815).
- **Clustering.** Merging components by a distance is a third merge producer on `Dendrogram`, beside entropy and
  modes. Matching components across restarts, warm starts or SPC draws is a transport problem with W2 cost, a
  candidate to share with `ReferencePartition`.

## Sources

- McLachlan & Peel (2000), `bibliotecha/codices/McLachlan2000/chapters/`. Read for this note: 1.15, 2.8.5,
  2.18–2.21, 7.3, 7.7. Other sections are cited from the contents.
- Bishop (2006), `bibliotecha/codices/Bishop2006/chapters/`. Read: 1.5.3. Other sections are cited from the contents.
- KY: the Kisung You corpus, `bibliotecha/corpora/kisungyou/` (inventory `kisungyou.jsonl`), cited by arXiv id;
  abstracts read.
