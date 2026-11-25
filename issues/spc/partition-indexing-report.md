# Exact membership retrieval and frozen vertex addresses

The shared [membership index](../../src/clustering/graphical/indexing/MembershipIndex.cs) reads assignments on an explicitly ordered vertex domain. A reference holds its name, original vertices and membership digest. Each occurrence carries its own provenance and local label. Exact recurrence verifies the member sequence. Positive-overlap queries retain every candidate, with intersection, fraction of the reference recovered, fraction of the candidate belonging to the reference, and Jaccard. An unassigned observation contributes to no cluster.

The [graph primitive](../../src/graphs/primitives/FrozenPartitionTree.cs) stores the leaf order in original observation IDs and the number of leaves in each left subtree. Its digest identifies the oriented layout on the declared domain. The empty prefix denotes the root. Encoding lists maximal fully occupied prefixes. A parent-scoped tree accepts subsets of those parent members. Loading the saved tree reproduces the exact address even if an eigensolver on another platform would choose a different direction in a repeated eigenspace.

The [builder](../../src/graphs/spectral/SpectralPartitionTree.cs) accepts undirected, nonnegative affinities and partitions the positive support. Each recursive median or minimum-conductance cut uses the combinatorial Laplacian on that induced graph. Orient the Fiedler vector by its largest absolute coordinate, break equal coordinate ties by original row order, and orient the resulting children with the smallest original vertex on the left. Disconnected regions split between whole components in original minimum-vertex order. The row-order control bisects original ordinals at the median. Each result records its source graph digest and cut and solver settings.

## Querying an archive

Use `UserRepl spc-index --run-dir <run-or-sweep-archive> --request request.json --output report.json`. Omit `--output` to stream JSON. Use `--revision N` to inspect a published revision. For the saved Iris example, this request selects a measured daughter and builds a tree inside its 83-flower parent.

```json
{
  "select": {
    "name": "iris/83-parent/A",
    "cut": "spin_correlation_cut",
    "temperature": 0.04992388750332188,
    "label": 3
  },
  "tree_scope": {
    "name": "83-flower parent",
    "cut": "spin_correlation_cut",
    "temperature": 0.04711888401839797,
    "label": 2
  },
  "build_tree": { "cut": "fiedler_median" },
  "weight_kind": "coupling",
  "cut": "spin_correlation_cut"
}
```

Use `{"reference_from":"report.json","tree_from":"report.json","cut":"spin_correlation_cut"}` to query the same frozen observations and tree on another revision or aligned archive. File paths are resolved from the working directory. Cuts are ordered by increasing physical temperature. Each cut retains its definition and input batch IDs. The named reference and any measured parent used to scope the tree retain their own original revision, cut, and local label. These operations read published partitions and the reference graph. They require no new Swendsen–Wang draws.

New SPC runs record an ordered observation fingerprint independent of the selected metric, alongside the graph-cache dataset fingerprint and weight kind. Older archives use their existing dataset and node-order identifiers. An explicit `alignment` contains the shared `domain` (`dataset_id`, `node_order_id`, `count`) and a complete `source_to_domain` permutation. The caller establishes observation correspondence. Distance weights require conversion to affinities before spectral analysis.

## Replay

The [replay driver](../../artifacts/vertex-index-replay/Program.cs) reads 451 Iris temperatures and reconstructs 195 Landsat partitions from saved FK columns on the mutual five-neighbor graph. It rebuilds the Landsat coupling graph and checks its complete undirected edge order against the saved endpoint list. The inputs, query definitions, and original retrieval evidence are in [the Landsat review](../../artifacts/mdnav/spc-landsat/review-state.md). Each prefix count below is for an exact address decoded back to the selected members.

| Reference and tree scope | Fiedler median | Fiedler minimum conductance | Row-order median |
|---|---:|---:|---:|
| Iris daughter, 42 of 83 parent members | 1 | 1 | 11 |
| Same Iris daughter, full graph of 150 | 5 | 1 | 23 |
| Landsat cotton, 389 of 6,435 | 37 | 32 | 152 |
| Landsat red parent, 916 of 6,435 | 325 | 327 | 449 |
| Landsat red daughter A, 387 of 6,435 | 184 | 177 | 240 |
| Landsat red daughter B, 273 of 6,435 | 144 | 155 | 173 |

The Iris daughter recurred exactly at four temperatures. At the later erosion query its closest match retained 39 members. The command reopened the saved reference and tree and reproduced the report. The same index queried the Iris SPC reference against the two groups returned by HDBSCAN with `MinPts=4`. The Landsat cotton core recurred exactly on all three seeds. On the two comparison seeds, the red parent had same-temperature Jaccard values 0.260 and 0.270 and exceeded 0.87 one measured temperature warmer. The two daughters gave same-temperature Jaccards of 0.972–0.987. These fixtures compare representations of the same observed memberships. See the [verified replay output](../../artifacts/vertex-index-replay/verified.log).

The initial matrix-free Landsat root solve reached a dimensionless residual of 1.10519e-6 after 4,000 iterations against a target of 1e-7. Both full trees completed with a 32,000-iteration cap at the original tolerance. This is the configurable default cap, with early exit on convergence. A failed solve reports its residual and aborts tree construction.

## Tracking a branch as the system warms

Add `"lineage": {"rule": {"min_cluster_size": 3, "split_share": 0.10}}` to the Iris request above. The report keeps the fixed reference in `reference` and its direct overlaps in `cuts`. Under `lineage`, it returns the measured cluster IDs and sizes at every level, the transfer table and decisions for each adjacent temperature pair, and the traced occurrences with their exact vertices. The default anchor is the frozen membership at its original temperature. On another run, an explicit `lineage.anchor` with name, cut, temperature and local label can follow a measured counterpart. Its recorded name and first occurrence identify the choice.

Each observation contributes to exactly one transfer per step, including transitions into, out of, and within the unassigned set (label −1). A column with several contributing clusters exposes a merger. Both overlap fractions use full cluster sizes. The [shared plurality rule](../../src/clustering/primitives/PartitionTransfer.cs) filters undersized successors, continues to the largest contributor, and stops when the second reaches the specified fraction of the source. A tied plurality is recorded. When the configured split share permits a tied continuation, the earliest shared observation in the canonical vertex order breaks the tie, preserving the existing resolver's convention.

One family uses a single cut, graph, run, and archive revision. Bisection replaces one adjacent comparison with two in the refined family. Reopening the earlier revision recovers its original adjacency. A trace reports its measured endpoint span in natural log temperature. It marks the first warmer measurement it could not link, or ends at the hot boundary. The existing persistence resolver retains its separate cell-weighted lifetime and decidedness score.

The C# consumer interface supplies the same `MembershipSample<T>` shape to an observable in two ways. `family.FixedSamples(reference)` supplies the original vertices at every temperature, including after dispersion. `family.Trace(temperature, label).TrackedSamples()` supplies the actual vertices at each accepted continuation and ends with that branch. Either series can feed a regression or topology readout through its measurement provenance. The transfer evidence lives in clustering primitives, the thermal analysis lives in graphical indexing, and the SPC archive adapter lives in UserRepl.Commands.

## Iris and Landsat qualification

Iris's 83-member parent transferred exactly 42, 25 and 16 members to its three daughters. The 42-member reference recurred at four temperatures, at size ranks 2, 2, 2 and 1. Its continuation still held 39 of those flowers and no outsiders at 0.07063. Starting at 0.04992 the default rule followed eight measurements through 0.07483, a measured span of 0.40478 in log temperature.

On Landsat, the frozen-core criterion asks for two disjoint clusters, each containing at least 20% of the anchor and drawing at least 80% of its members from it, with at least 70% of the anchor recovered jointly. The local rule instead measures the second successor's share of the immediately colder cluster. The hypothesis that both criteria date the red split to the same measured temperature failed on the reference seed. These are the observed hot endpoints.

| Landsat seed | Frozen red anchor temperature | Local 10% split | First frozen-core daughter pair |
|---|---:|---:|---:|
| 20261102 | 0.07912 | 0.09073 | 0.09716 |
| 20261103 | 0.08473 | 0.09716 | 0.09716 |
| 20261104 | 0.08473 | 0.09716 | 0.09716 |

For a two-dimensional check we cut the same reference-seed FK draws at spin-agreement thresholds 0.50 and 0.55, at 0.09073 and 0.09716. Starting from the closest match to the frozen red parent at the lower temperature and threshold, warming first ended the lineage in a split. Raising the threshold first selected a cluster with Jaccard 0.552 against the start. Warming then continued to a cluster with direct Jaccard 0.509 against the start. [ThermalSquare.Compare](../../src/clustering/graphical/indexing/ThermalSquare.cs) reports both paths, all tied best positive Jaccard matches across controls, and the direct endpoint overlap. The second control here is a partition readout on the same draws.

The [saved-data tests](../../tests/VizCore.Tests/SavedThermalLineageTests.cs) accept `SPC_IRIS_ARCHIVE_DIRECTORY` and `SPC_LANDSAT_FK_DIRECTORY`. Run the `SavedThermalLineageTests` filter in `VizCore.Tests` to reproduce both replays. This run used `artifacts/spc-slice4-tests/qualified/bwd1997-iris-profile/20261124T164345.667Z/sweep-archive` and `artifacts/closure-gap/landsat-theta-columns`. Retrieval and lineage use observation IDs throughout. The synthetic tests cover noise on both sides, ties, mergers, disagreeing square endpoints, and refinement invariance.
