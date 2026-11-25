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
