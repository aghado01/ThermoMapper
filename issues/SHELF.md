# The Shelf

A place to jot down action items for later when they come up organically in the course of doing other work

## Dummy Example

Each entry can house a given concept and may be appended or amended over time as an idea incubates before it is promoted

## RNG one-die migration (from the seed-derivation audit, 2026-07-17)

The seed-derivation aliasing audit (see `project-rng-hygiene` memory) fixed the three arithmetic
derivation sites (DistributedSpred `+1009·block`, BicKSweep `+7919·restart`, ChainEnsemble additive
readout salt — all now SeedTree/SplitMix64). What remains is the **one-die** half of the theme:
`System.Random` still serves as the die in the GMM stack (`GaussianMixtureModel.RandomInitialize`,
`BicKSweep`), `kmeans`, `MapperGMM`, `ICA`, `MatrixOps`, and the synthetic generators. Migrating
them to `Xoshiro256PlusPlus` is API churn (signatures take `Random`) with cross-version stream
stability as the payoff — `System.Random`'s algorithm is not pinned across .NET versions, Xoshiro's
is ours. Do it as one deliberate pass, regenerating any pinned fixture expectations.

## EyeTorusToy noise-stream derivation (audit note, 2026-07-17)

`EyeTorusToy.cs` derives its noise stream as `seed ^ 0x9E3779B9` — the XOR cousin of the fixed
additive aliasing (main stream of seed `s ^ C` ≡ noise stream of seed `s`). Benign in practice:
it's a fixture generator and the two streams serve different draws. Fold a `SeedTree.Derive(seed, 2)`
pair into the next moment the fixture's generated clouds are allowed to churn (any pinned
expectations regenerate with it); not worth a churn cycle on its own.

## Left over from closing the PH loose ends (2026-11-02)

None of these blocks anything. Context: `issues/ph/ph-loose-ends-brief.md`, its report.

- **The relative reading's timing on a quiet machine.** Today's ran at 80–100% load, so `ComputeBothReadings` against `ComputeBarcode` has a sign at
  42,000 triangles and no reliable size, and no sign at n≤200. Set `RELATIVE_READING_TIMING` to an output file and run `BothReadings_Timing` in Release,
  about 25 minutes under load at the default three passes. Pick up on a quiet machine, or if a caller wants both readings and the internal method's cost matters. `PersistentCohomology` now reads the quotient directly, which is a third route for the relative barcode alone; add it to the harness then.

## Mapper follow-ups from the clustering resolution work (2026-12-08)

Found while reworking how clustering turns its structures into labels and handles unassigned points
(`Clustering.Primitives`, `Clustering.Dendrograms`, the GMM and HDBSCAN outputs). Mapper reaches clustering
through its own `IClusterer` / `IGraphClusterer` seam, so these wait for a Mapper pass once the clustering work
lands. Clustering's changes reach Mapper's adapters only as caller updates that keep today's behavior. Add to this
entry as the clustering slices turn up more.

- **HDBSCAN noise becomes a node.** `Mapper.cs` groups each bin's points by label with no test for −1, so a bin's
  noise forms one node and joins the nerve through shared points. `MapperHdbScan.cs` says to filter −1 nodes
  afterwards; nothing does. Choices: noise belongs to no node; each noise point is its own node; or the adapter
  completes noise with a periphery policy before Mapper sees the labels.
- **`ClusterResult(int[] Labels, int K)` has no unassigned state.** Once the engines return `Assignment`, whether
  Mapper's seam carries `Assignment` and its abstention conventions is the Mapper-side question.
- **`MapperGMM` composes its labels by hand** (`Predict`, then the modal merge map). It inherits two defects the
  clustering work fixes: a point takes its best single component's cluster, not the cluster with the most pooled
  responsibility; and points are never ascended, only component means. Take clustering's fixed resolution then.
- **`MapperConnectedComponents` densifies union-find roots in its own loop**, the same work as clustering's
  `UnionFindLabeler.Densify`.
