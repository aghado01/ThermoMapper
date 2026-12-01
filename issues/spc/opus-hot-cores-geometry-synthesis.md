# Hot cores as the geometry estimator for SPC graph construction

> Discussion synthesis, 2026-12-01. It started from the EyeTorusToy temperature slider (melt order, contact
> fusion) and ran through density-adaptive kernels, the FLGP paper and notions of distance. Nothing here is
> built. The scratch probe behind the numbers lived in a session scratchpad and is not preserved; its recipe
> is given where its numbers appear.

The organizing idea: one Potts model in two roles. Run hot, it estimates local geometry. Run cold, it clusters
on a graph built with that geometry. Azriel's seeds: cooling to reveal cores; k-means, then SPC, to choose
landmarks; combining the landmark walk with angle-constrained paths; the magnetic and persistent Laplacians;
measuring core covariance at a temperature more disordered than ordered but above noise; seeding mixture models
from SPC cores, as in spike-sorting practice. A review of this note added bond-draw local PCA, the split of the
first measurement into an orientation question and a dimension question, and the point that a reproducible core
need not be a pure one. A second review ([carbon-manifold-spc-notes](carbon-manifold-spc-notes.md)) added the
triangle-defect reading of d_T, the contact-ridge trap in the core arm, the connection Laplacian's blind spot at a
change of rank, and the induced tree for object cuts. Its follow-up
([carbon-manifold-spc-pressure-solutions](carbon-manifold-spc-pressure-solutions.md)) added junction tests that
work in three dimensions, the chord-in-tangent coupling factor, transport on tangent and normal spaces together,
exact counts under non-nested conflicts and by object count, and the case for taking object cuts from the refined
hierarchy. A third ([carbon-manifold-spc-beyond-eyetorustoy](carbon-manifold-spc-beyond-eyetorustoy.md)) moved the
pieces off three-dimensional assumptions, and a fourth
([carbon-manifold-spc-regression-tools](carbon-manifold-spc-regression-tools.md)) mapped the open problems onto
regression, subspace, conformal and sampler code already in `src/maths`.

## Starting observations

**Melt order follows coupling strength, not radius.** Default eye: `EyeTorusRequest` defaults; graph Euclidean,
MutualKnn K = 10, NoRepair, Gaussian kernel, MeanEdgeDistance bandwidth, InverseMeanDegree gauge, LMP off; q = 20.
Each object melts according to its neighbour spacing relative to the one global bandwidth, and dimension enters:
the pupil is a 3D ball, the tubes are 2D shells. Moving the pupil to (6, 0, 0), or shifting the whole cloud,
left every melt temperature unchanged. The pupil is the sparsest object. Each tube's cross-section weight
(1 − g) + g(1 − cos φ)/2 puts its dense side toward the origin, so the order looks radial without being so; the
upper lid outlasting the lower lid breaks monotonicity in radius.

**Contacts fuse because the Hamiltonian is attractive and depends on distance alone.** A contact is a dense
ridge, denser than the pupil's interior. Two frozen blocks joined by a bridge of coupling J agree with δ̄ > θ
below T = J / ln(θ(q − 1)/(1 − θ)) ([SpcAnalysis](../../docs/Clustering/SpcAnalysis.md)). The missing-link penalty
of the Absolute Potts Model (Ronhovde–Nussinov) has no γ that separates even a grazing contact while keeping the
lids and iris whole.

**A bandwidth exponent sets density sensitivity.** σ_i = a·(r₁₀(i) / geometric mean of r₁₀)^β, with
J_ij ∝ ½[exp(−d²/2σ_i²) + exp(−d²/2σ_j²)], on the default eye over T ∈ [0.0045, 0.3] (45 log-spaced levels).
β = 0 reproduced the compiler's couplings exactly.

| β | Reading | Highest ÷ lowest regional melt T | Order |
|---|---|---:|---|
| 0 | one bandwidth (today) | 1.98 | dense first |
| 0.5 | tempered | 1.43 | preserved |
| 1 | self-tuning (Zelnik-Manor–Perona; the ISOLET §B5 plan) | 1.12 | scrambled |
| 1.5 | Abramson's law with a kNN density in 3D (β = D/2) | 1.25 | inverted |

Tempered β keeps the dense-first order and compresses its spread. Strict locality needs a fixed h and reference
r₀ in place of the cloud-wide a and geometric mean.

**FLGP supplies the landmark operator and three cautions.** He, Ma, Kang & Yang, JRSSB 88(2)
([copy](../regression/abmrs-bamrs/papers/10.1093.jrsssb-qkaf057.md)).

- The two-step matrix ZΛ⁻¹Zᵀ, with Λ the column sums of Z, is (recalled, not checked against a held copy) the
  anchor graph of Liu, He & Chang (ICML 2010). [LandmarkWalk](../../src/graphs/pipeline/filters/LandmarkWalk.cs)
  samples exactly this walk, their equation (4) included, to propose annulus candidates.
- ZΛ⁻¹Zᵀ is symmetric and row-stochastic, so its stationary measure is the sample. A local walk with that
  property has generator Δ + ∇ln g·∇: Coifman–Lafon α = ½. The first step removes density, the return step puts
  half back. Theorem 2's γₙ measures the gap to the one-step α = 1 walk and tends to g_max/g_min − 1 under
  non-uniform sampling, while its hypothesis needs ηₙ + γₙ below a threshold that shrinks with n. The theorem
  is silent on non-uniform data. (Derived; not checked numerically.)
- The O(n) cost holds at fixed s, where Lemma 2's distortion term η₂/ε stops shrinking. η₂ is a supremum, the
  k-center objective, so farthest-point sampling is the landmark rule the bound favours.

**Distance comes in three layers.** At short range, straight-line distance is intrinsic to third order
(ρ − c ≈ κ²ρ³/24), so SPC on a short-edge graph is already intrinsic: correlations travel along chains of edges.
Ambient coordinates mislead only through admission, by short circuits. Geodesic distance on a union of touching
objects stays short across the contact; what differs there is local structure, tangent subspace and dimension. A
lifted distance d² = ‖x − y‖² + λ·‖P_x − P_y‖²_F, with P_x the projector onto the tangent space at x, separates
crossing manifolds (Arias-Castro, Lerman & Zhang). It counts a change of dimension, which principal angles alone
miss: ‖P_a − P_b‖²_F = |r_a − r_b| + 2Σᵢ sin²θᵢ over the min(r_a, r_b) principal angles, and a plane inside a full
3D tangent space has every principal angle zero.
[MoMPCA](../../src/maths/geometry/dim-reduction/MoMPCA.cs) uses a fixed-rank product metric of this kind to
aggregate block estimates.

**Geodesic stretch is a weaker admission test than the angle test.** For a path that bends by θ, with legs a and
b, stretch ≈ 1 + abθ²/(2(a + b)²). At a midpoint bend the tests agree when δ = α²/2. Near one endpoint (b ≪ a)
the angle test still rejects bends sharper than about α; stretch admits bends up to about α√(a/b). Stretch's
advantage is cost: one bounded Dijkstra per source tests all of that source's candidates. `PathNeighborRefiner`
returns min(edge, shortest path), which for Euclidean features is the edge length itself.

## The Potts measure as kernel, operator and distance

⟨n_ij⟩_T is the fraction of SW draws in which i and j share a bond cluster (the `CoMembership` currency), and the
readout's discriminant is δ̄_ij = ((q − 1)⟨n_ij⟩ + 1)/q.

- **Kernel.** N_T = [⟨n_ij⟩_T] = E_T[Σ_c 1_c 1_cᵀ] is positive semidefinite. It is the covariance of the Potts
  field: ⟨δ(s_i, s_j)⟩ − 1/q = (1 − 1/q)⟨n_ij⟩.
- **Operator.** P_T = E_T[Σ_c 1_c 1_cᵀ / |c|] averages orthogonal projections onto cluster-constant functions. It
  is symmetric, doubly stochastic and PSD with spectrum in [0, 1]: an anchor graph whose anchors are each draw's
  bond clusters, chosen by the Hamiltonian, with a range that follows local coupling strength. Nearest known
  relative: evidence-accumulation co-association (Fred & Jain 2005), from memory.
- **Distance.** d_T(i, j) = −ln⟨n_ij⟩_T satisfies the triangle inequality. The random-cluster measure has the FKG
  lattice property for q ≥ 1 (Grimmett 2006, Theorem 3.8; the edge-dependent factors p_e = 1 − e^(−J_e/T) are
  modular, so only the q^k(ω) term needs the proof's argument). The FKG inequality (Theorem 2.19) applies to the
  increasing events {i↔j} and {j↔k}, and {i↔j} ∩ {j↔k} ⊆ {i↔k}, so ⟨n_ik⟩ ≥ ⟨n_ij⟩⟨n_jk⟩. The readout
  δ̄_ij > θ is d_T(i, j) < ln((q − 1)/(qθ − 1)): 0.747 at q = 20, θ = 0.5, tending to ln 2 as q grows. The engine
  accumulates ⟨n_ij⟩ on edges only; shortest paths over edge values of d_T bound the other pairs from above.
- **Triangle defect.** Across a cut edge b = (j, j′) between vertex sets A and B the cluster count splits,
  k(ω) = k(ω_A) + k(ω_B) − ω_b, so the random-cluster weight factors: the bridge is open independently of both
  sides, with probability p_b/(p_b + q(1 − p_b)), and d_T(i, k) = d_T(i, j) + d_T(j, j′) + d_T(j′, k) exactly. On a
  forest every edge is independent in this way and d_T adds along paths. The defect, the shortest-path bound minus
  d_T, therefore measures how much parallel paths reinforce a connection: zero through a bridge, large across a 2D
  or 3D interior. Reading d_T directly for pairs that are not edges needs pair co-membership from per-draw labels,
  for example archived FK columns, for the pairs of interest.
- **Local PCA from the operator.** Pick i, draw a bond partition, and pick a point uniformly from i's bond cluster
  C_i: that point has law P_T(i, ·). Its mean and covariance are a local PCA defined by the Potts measure, before
  any core is named. Per draw, each bond cluster's count, coordinate sum and second-moment matrix are added to
  each member's accumulators: O(n·p²) per draw, no dense matrix, a sibling of the per-node cluster-size landscape,
  and computable offline from archived FK columns. The neighbourhood follows the couplings, small patches when hot
  and whole objects when cold, so it is read hot, with its size matched to kNN through E|C_i|. Where bond clusters
  span a contact it blends, as a kNN ball does.
- **Between temperatures.** `Wham`'s multiple-histogram reweighting can interpolate observables between the sweep's
  levels, given overlapping energy histograms and per-draw energies. Spin observables reweight through the energy.
  Bond-cluster observables such as ⟨n_ij⟩ need each draw's bond states, since the Edwards–Sokal weight ratio
  between two temperatures depends on which satisfied edges carry bonds, not on the energy alone.

## The loop

Four layers. The first three are graph-compiler stages available to any consumer of the coupling graph.

1. **Local distance.** Straight-line distance at short range, kept.
2. **Admission.** From straightness to surface continuation: admit a pair when some short-step path keeps each step
   inside the tangent space of the point it leaves, with tangent spaces turning smoothly along the path. Reach
   follows curvature, and a change of surface shows as a tangent jump or a dimension change. On the core graph
   this is inexpensive: test continuation between neighbouring cores, and let point pairs inherit the decision.
3. **Coupling.** Three dials. Density: α or β, in the range that keeps dense cores melting last. Anisotropy:
   point-to-core weights N(x; μ_c, Σ_c + h²I) in place of one isotropic ε. Connection: phases or O(d) alignments
   from core tangents. The magnetic Laplacian is the U(1) case and vector diffusion maps (Singer & Wu) the O(d)
   case. Transport aligns pieces of equal rank. Across a change of rank a 2D basis embeds isometrically in a 3D
   one with zero frustration, the same blind spot as principal angles, so a scalar weight
   exp(−‖P_i − P_j‖²_F / σ_P²) carries that separation and multiplies the transport.
   A chord-in-tangent factor, exp(−[‖(I − P_i)ê_ij‖² + ‖(I − P_j)ê_ij‖²] / 2σ_c²) with ê_ij the unit edge
   direction, catches what the projector term misses: two parallel sheets close together have P_i = P_j, but the
   edge between them runs along their normal. Together the two factors cover parallel sheets (chord), transverse
   crossings (principal angles) and a sheet in a volume (rank). The chord factor is the one-step form of
   surface-continuation admission, used as a weight; σ_c sits above h/ℓ, the tilt that noise gives an edge of
   length ℓ. The identity behind both is tr(P_iP_j) + tr(P_i^⊥P_j^⊥) = p − ‖P_i − P_j‖²_F. For diffusion, edge
   blocks w_ij(P_iP_j ⊕ P_i^⊥P_j^⊥) define a sheaf Laplacian whose stalks are the local tangent and normal spaces
   included in ℝᵖ: positive semidefinite by construction, free of basis choices, and indifferent to varying rank.
   Where a sheet enters a volume the volume's normal space is zero, so the sheet's normal sections die there. A
   scalar alternative keeps U(1) phases on oriented two-dimensional patches and damps edge moduli by the two
   geometric factors. Away from p = 3, the soft operators S_i of [Beyond the eye fixture](#beyond-the-eye-fixture)
   take the place of the projectors.
4. **Potts measure.** Gives N_T, P_T and d_T, and at hot temperatures exposes cores.

A hot sweep exposes cores. Each core gives a mean, covariance, tangent subspace and local dimension, which feed
layers 2 and 3. A cold sweep then runs on the refined graph, or on the s-node core graph with effective couplings
inferred from the core-to-core block of N_T. Effective couplings change with T, so the coarse model holds near
the temperature where it was measured; re-measure at a few temperatures.

Against FLGP the landmarks change character. FLGP's are random or k-means, isotropic, and share one ε. These are
chosen by the Potts measure, respect gaps at the coupling scale, and carry their own covariance. Hot cores leave
sparse points uncovered; farthest-point landmarks fill that coverage.

## What already exists

- **Per-branch selection** ([SpcAnalysis](../../docs/Clustering/SpcAnalysis.md), dense T-stack and resolvers).
  Track 2, `LineagePersistence`, links clusters through the stack by plurality successor, scores each lineage
  ∫δ̄ d ln T and by default keeps the longest-lived lineage on each branch. Track 1, `HierarchyEom`, walks the
  thermal dendrogram over a landscape and resolves it by excess of mass. Each branch is already read at its own
  temperature.
- **Exact identity and tracking** ([partition-indexing-report](partition-indexing-report.md)). `MembershipIndex`
  freezes a cluster as a `NamedMembership` with an exact digest on an ordered vertex domain and queries exact
  recurrence and positive overlaps (intersection, recall, precision, Jaccard) across temperatures, seeds, revisions
  and archives. `ThermalLineage` follows a frozen cluster as the system warms: `Trace(...).TrackedSamples()` yields
  its actual vertices at each accepted continuation, `FixedSamples(reference)` the frozen set at every level.
  `ThermalSquare` compares two routes through two controls. `FrozenPartitionTree` gives parent-scoped spectral
  addresses.
- **Landmark walk.** `LandmarkWalk`, with uniform random landmarks.
- **Heat kernel.** [MagneticHeat](../../src/graphs/spectral/MagneticHeat.cs) computes exp[−t(I − S)] on existing
  edges by a Poisson-weighted series, without eigendecomposition. S = D^(−1/2) W D^(−1/2) is the α = 0 operator,
  so it already favours dense cores. Its phases come from a uniform field through two coordinate axes.
- **Robust local PCA.** `MoMPCA`: median of means over blocks, geometric median on ℝᵖ × Gr(r, p).
- **Regression, subspace, conformal and sampler tools** in `src/maths`: `RankPosterior`, `MatrixTPredictive`,
  `ChangepointPosterior`, `MxPbf`, `ConformalBayes` with `CovariateShiftPValues`, `CutSmc` with
  `CalibrationBridge`, `EmpiricalBayesBandwidthPrior`, `Wham`, `MulticanonicalRun` and `ParallelTempering`. Their
  roles here are under [Beyond the eye fixture](#beyond-the-eye-fixture), the Bayesian version and Risks.

## How the indexing work enters

- **Cores as named landmarks.** Lineages that Track 2 selects become `NamedMembership`s. Their digests outlive
  revisions and reruns, so a landmark set is a list of names, not a label vector bound to one run.
- **Geometry along the erosion profile.** `TrackedSamples` is the interface the measurement needs: per level, the
  core's mean, covariance, tangent subspace and dimension, so each core's geometry becomes a function of T. Under
  truncation of an elliptical density, orientation and axis ratios hold while scale shrinks. A core whose
  orientation or dimension drifts as it erodes is eroding toward a junction ridge. Two of the risks below become
  readouts. Cooling runs the other way: a core's colder container, read from the same transfer tables, grows along
  one surface or along two. When two subspaces fit the points added between levels better than one, the core has
  two ways out and sits at a junction. A core can be a good geometry probe and a poor final cluster: a patch on the
  iris's inner wall gives a clean tangent, and a patch at a contact recurs because the ridge is dense.
- **Significance across seeds.** Exact recurrence across seeds (the Landsat cotton core recurred on all three)
  joins the lineage score: a core that recurs is a landmark.
- **Closing the loop.** New runs record an observation fingerprint independent of the metric, so cores from the
  baseline graph and from the refined graph share one vertex domain. Recurrence and Jaccard between the two core
  sets measure what refinement changed: cores that recur exactly are fixed points, large changes flag
  circularity. The route comparison of `ThermalSquare` extends to a refinement control: refine-then-warm against
  warm-then-refine.
- **Junction cores (hypothesis).** In a parent-scoped `FrozenPartitionTree`, a junction core's first Fiedler cut
  on a tangent-weighted induced graph is a candidate split into its two objects' parts.

## Mixture models and memberships

Concepts from a side chat ([claude-spc-manifolds-aside](claude-spc-manifolds-aside.md)): Mahalanobis steps to
cores, core-seeded EM (the spike-sorting recipe: SPC cores as the start of a full-covariance fit), merging
components into objects, Riemannian and spherical mixtures (Kisung You), and separate metrics for components,
memberships and the hierarchy. They are recorded as concepts; the mixture route is one option among them.

**What exists** in [Clustering.Statistical.Gmm](../../src/clustering/statistical/gmm):

- `GaussianMixtureModel.InitializeWithParameters(means, covariances, weights)`, the counterpart of fitgmdist's
  `Start` structure.
- `CovarianceRegularization`, the h² floor. It defaults to 1e-6; the eye's noise scale gives about 6e-4.
- `EntropyMergeStrategy` (Baudry et al. 2010) and `ModeAscent` modal merging; `BicKSweep`.
- `IResponsibilityConstraint` with `AnnealedSoftConstraint`, which blends an external N×K confidence matrix s
  into each E-step, r ← (1 − λ)r + λs, with λ annealed.

Core-seeded full-covariance EM with a floor composes from these. Absent: low-rank components (mixtures of factor
analysers or PPCA), a background component, priors on component parameters, and merging restricted to adjacent
components.

**Anisotropy is what separates contacts.** A GMM separates a lid from the pupil through anisotropic components.
Mahalanobis couplings, d_c(x)² = (x − μ_c)ᵀ(Σ_c + h²I)⁻¹(x − μ_c), put the same anisotropy into the Hamiltonian
from each core's mean and covariance alone. EM's own contributions are likelihood-based boundaries where clouds
overlap, assignment of new points outside the sample, and calibrated soft memberships.

**Potts memberships.** In each SW draw, let C_i be the bond cluster of i and k_i the number of cores it holds, a
core being held when C_i contains any of its points. Then

m_i(c) = E_T[1{C_i holds c} / k_i],   m_i(∅) = P_T(k_i = 0),

which sum to 1 over the cores and the background entry, so SPC's −1 survives. This is the Potts counterpart of the
E-step. It costs O(n) per draw for a fixed core list, and its square root puts it on a sphere, where Fisher–Rao
geometry and spherical mixtures apply. With isotropic couplings it blends at a contact, because the contact
fuses; its entropy then marks the contact without separating it. It is also the s matrix that
`IResponsibilityConstraint` takes, so SPC can start EM and keep steering it. That keeps EM near its
initialisation without parameter priors.

**The merge step decides objects.** For blob clusters, as in spike sorting, seeding carries the method. For
manifold-shaped objects, seeding fixes the components and merging decides the objects. Merging by component
similarity, as in a Bures–Wasserstein or You-style mixture reduction, splits curved tubes: consecutive components
along a bend differ as much as components at a contact. Entropy merging joins components that share
responsibility, which along a manifold means adjacency; consecutive components along a tube share boundary points
and merge first. At a contact, the shared responsibility depends on how anisotropic the fitted components are.

**Metric layers.** Coordinates: Euclidean. Components: Bures–Wasserstein, between adjacent cores. Memberships:
Fisher–Rao. Lineage tree: hyperbolic, on the repo's Lorentz or Poincaré manifolds. Hyperbolic or simplex metrics
on raw coordinates bring back the dependence on the origin that the translation tests excluded.

**Corrections to the side chat.**

- Fisher–Rao is twice the great-circle distance: √p lies on the unit sphere, and
  d_FR(p, q) = 2·arccos Σᵢ √(pᵢ qᵢ).
- With Σ + h²I in ℝᵖ, a member's squared Mahalanobis distance is roughly χ² with p degrees of freedom, not d.
  χ²_d applies to the tangent part, and the part across the surface is tested against h². A blended core fails
  one of the two: two modes along the tangent, or excess spread across the surface.

## Selecting cores

The regression side's EBIC count law applies to choosing which cores become components
([claude-spc-manifolds-ebic](claude-spc-manifolds-ebic.md);
[EbicPrior](../../src/maths/regression/spline/bars/ComplexityPriors.cs), He, Yang & Kang's law from ABMRS). Over
C exchangeable candidates its prior on k is log p(k) = (1 − γ)·log C(C, k). The indexing work settles how C is
defined and what replaces C(C, k). Mixtures are irregular where components coincide or weights vanish, so EBIC's
guarantees from sparse regression do not carry over, and γ is set by checks (Keribin 2000 on BIC for K).

**Candidates.** One per lineage: clusters linked by `ThermalLineage`'s plurality continuation are one core. Across
seeds and revisions, exact recurrence (the `MembershipIndex` digest) merges identical candidates. Pooling allows a
temperature shift of about one level: Landsat's red parent had Jaccard 0.26 at the same temperature on the other
seeds and above 0.87 one level warmer. Counting a core twice raises C and the penalty with it.

**The count over antichains.** Lineages nest, so a valid model is a set of lineages with no ancestor–descendant
pair. With plurality parents taken from the transfer tables the lineages form a forest, and N_k, the number of
size-k antichains, is the coefficient of x^k in

A_v(x) = x + Π_c A_c(x) over the children c of v,   1 + x at a leaf,   the product over roots for the forest.

The count law becomes log p(k) = (1 − γ)·log N_k. For γ > 1 it rises wherever N_k falls, so the plausible k must
sit below N_k's mode. For the binomial count the mode is C/2, which is `EbicPrior`'s C ≥ 2·k_max. Where nesting
fails (Track 2 does not restore it), the index's overlap queries give the conflicting pairs directly. Antichains
are the independent sets of the comparability graph, and each conflict outside the tree adds an edge. The edge
recursion I(G) = I(G − e) − w_u w_v x²·I(G − N[u] − N[v]), neighbourhoods taken in G − e, reduces m such edges to
2^m evaluations of the forest recursion, since every induced subposet of a forest order is again one. m is small,
typically confined to contact splits.

**Weighted candidates.** A prior proportional to Π w_l over the chosen lineages changes the recursion to
A_v(x) = w_v·x + Π_c A_c(x). Track 2's ∫δ̄ d ln T, cross-seed recurrence and the density-matched null supply the
weights, so persistence and EBIC's penalty on the size of the model space share one prior. Persistence and
recurrence measure reproducibility, not purity: a contact ridge is dense, persists and recurs across seeds. Junction
screening comes before weighting, or junction cores enter only as split candidates.

**Objects.** Choosing objects from components is a partition. Bell numbers count unrestricted groupings. Adjacency
restricts the space to partitions of the core graph into connected blocks, and SPC's hierarchy restricts it
further, to cuts through the lineage tree: K_v = 1 + Π_c K_c, with K = 1 at a leaf. There the mixture refines
boundaries and the tree decides objects. The count runs over T(S), the tree induced on the chosen antichain S: S
and the lowest common ancestors of its pairs, with degree-two nodes contracted. Every leaf is then in S, and halo
points shed to −1 drop out. Grading by object count, K_v(z) = z + Π_c K_c(z) with K = z at a leaf, makes
[z^m]K_root(z) the number of cuts into m objects, and an EBIC law (1 − γ_obj)·log [z^m]K_root(z) on m parallels
the law on k.

T(S) for objects comes from the refined hierarchy, the coarse-core Potts tree or the entropy-merge tree, not from
the baseline tree. On the baseline graph a dense contact can fuse two objects before an object's own sparse flank
joins it, and then no cut assembles the whole object without the other. On the default eye's numbers the lower
lid's outer flank melts at 0.094 while the iris's inner side holds to 0.103, so at a lower-lid–iris contact the
iris could join first. The baseline tree supplies the candidates and the antichain prior.

**Bayesian version with reversible jump.** The state is an antichain S of lineages, one component per lineage,
mixture weights, and a fixed background component.

- *Priors.* P(S) ∝ (Π_{l∈S} w_l)·W_{|S|}^(−γ), with W_k the coefficient of x^k in the weighted recursion, so
  P(|S| = k) ∝ W_k^(1−γ): the EBIC law over antichains, which reduces to N_k when every w_l = 1. The W_k term is a
  function of k and sits behind `IComplexityPrior`; the per-lineage weights enter the target. Each component's
  parameters get a prior centred on its core: Normal–Inverse-Wishart on (μ, Σ) at the core's mean and inflated
  covariance, or, for a low-rank component, a loading prior centred on the core's tangent basis. Weights are
  Dirichlet.
- *Moves from the tree.* Birth and death add or remove a lineage with no ancestor or descendant in S. Split
  replaces a lineage by an antichain of its children; merge reverses it. The lineage tree supplies the split and
  merge pairs that Richardson & Green (1997) built by moment matching. New component parameters drawn from
  core-centred proposals, with the dropped ones as the reverse move's auxiliaries, make the dimension-matching map
  the identity, so the Jacobian is 1 and the proposal term is a density ratio. Allocations of the affected points
  can be proposed from Potts memberships m_i(c).
- *Within a model.* Gibbs on allocations, conjugate updates of (μ, Σ) under the Normal–Inverse-Wishart prior, and
  Dirichlet weights. Conjugacy keeps the exact marginal given allocations, the BARS correction "keep the exact
  marginal where it is cheap" carried over.
- *Identity.* Components are tied to named lineages, so the chain has no label switching. Per-component posterior
  summaries are defined across the chain, and P(l ∈ S | data), each lineage's posterior inclusion probability, is
  a significance readout for each core.
- *Objects.* A cut through T(S) from the refined hierarchy, sampled as a discrete variable with its own count
  [z^m]K_root(z).
- *Engine.* `Maths.Samplers.Rjmcmc` carries this as a new target with tree moves: `IRjMove` declares a key, its
  reverse, a selection weight and a proposal with its auxiliary-density ratio and Jacobian, and
  `ReversibleJumpChain` and `ParallelTempering` run the chain.
- *Without jumps.* Fix the finest covering antichain and give the weights a sparse Dirichlet: below a concentration
  of d/2, d the per-component parameter count, superfluous components empty out (Rousseau & Mengersen 2011, from
  memory). Objects then come from the cut variable alone.
- *Mixing and qualification.* Birthing a component of dimension p meets the marginal barrier BAMRS meets when it
  births a knot slice, and the BAMRS pattern carries over: collapsed conjugate marginals, the complexity prior kept
  apart from the moves, tempering or multicanonical runs over model size (`ParallelTempering`,
  `MulticanonicalRun`), and qualification against exact enumeration on small trees, for example every antichain of
  a four-node lineage tree.

The γ > 1 condition and the selection bias below apply to the sampler as to the criterion. A full posterior does
not rest on the Laplace approximation, so mixture irregularity matters less than for BIC; weight priors that keep
components from vanishing carry that role.

**Selection bias.** EBIC assumes a candidate list fixed before the data; cores come from a search on the same data.
Portable identities let candidates come from one seed and scoring from another (`reference_from`), which removes
selection on sampler noise. Reuse of the data points remains; a point-level held-out split needs a subsample
domain with an explicit alignment.

**Description length (speculative).** `FrozenPartitionTree` encodes a membership as maximal fully occupied
prefixes: under the Fiedler median tree the Iris daughter takes 1, Landsat's red parent 325. The prefix count is a
per-candidate description length relative to the graph's spectral hierarchy, an MDL counterpart to EBIC's
combinatorial penalty.

## Beyond the eye fixture

The eye has p = 3 and known, homoscedastic noise. The method has to serve spike-sorting features, Landsat and
ISOLET (p up to 617), noisy blobs and filaments, noise that varies across features, and cores with fewer points
than dimensions, without integer manifold dimensions or a generator's h. In that frame the eye is the test for one
corner, thin structures that touch or cross; blob benchmarks and the archived Iris and Landsat runs guard the
others.

**Soft signal operator.** Each core gets a low-rank-plus-floor covariance Σ̃_c = V_c D_c V_cᵀ + Λ_0,c. Its Wiener
gain S_c = V_c D_c V_cᵀ (V_c D_c V_cᵀ + Λ_0,c)⁻¹ replaces the hard projector P_c wherever one appears: the
projector distance, the chord factor and the sheaf stalks. S_c is built from the signal part, not the sample
covariance, so that noise directions go to 0 rather than ½. It is symmetric when the floor is isotropic, and is
otherwise taken in coordinates whitened by the floor. In the sharp limit S_c → P_c and
‖S_a − S_b‖²_F → |r_a − r_b| + 2Σ sin²θ_k; inside a blob that fills every direction S_c ≈ I, and the projector and
chord factors stand down.

- *The floor.* For isotropic noise, Gavish and Donoho's estimate from the median singular value supplies it with no
  generator parameter (from memory). Per-feature floors from nearest-neighbour differences, the analogue of
  difference-based variance estimation in regression, hold only where sampling is dense relative to noise;
  otherwise the tangent displacement between neighbours enters the estimate. On the eye the nearest-neighbour
  spacing and the 0.025 noise are comparable.
- *Fewer points than dimensions.* A core's sample rank is at most |c| − 1, so low rank alone is not evidence of a
  thin structure. A gate acts only where the signal rank sits well below min(|c| − 1, p) and holds under
  subsampling; elsewhere S_c = I.
- *Local scales.* Tang, Wu, Cheng and Dunson's empirical-Bayes prior (`EmpiricalBayesBandwidthPrior`) reads
  intrinsic dimension through the averaged kNN distance without estimating it. That suits patch sizes and noise
  floors for geometry. As a coupling bandwidth it equalizes couplings across densities, as β = 1 does, and erases
  the dense-first order.

**The Bayesian soft operator.** `RankPosterior` already gives the posterior version of S_c: P̄ = Σ_s w_s P_s over
posterior draws of mixed rank, tr P̄ the mean rank, the median-probability subspace (eigenvalues of P̄ above ½), and
each draw's distance to it, d² = |k_s − k*|/2 + Σ sin²θ_i, reported as a rank term and a containment term: the two
readouts of the first measurement. On small or noisy cores the draws scatter and P̄ softens by itself. S_c is the
single-fit plug-in; P̄ takes its place wherever posterior draws exist.

**Cost in high dimension.** A p × p accumulator per node per draw is nine numbers on the eye and 3.8 × 10⁵ on
ISOLET. Cores take a thin SVD of their |c| × p matrix, O(|c|²p), and Woodbury then gives d_c(x)² and
ln det Σ̃_c in O(p·k_c). Bond-draw PCA in high p runs offline from archived FK partitions at one chosen
temperature, for the nodes that need it (edge endpoints near suspected contacts), with a randomized sketch of rank
k_max ≪ p.

**Junction tests that do not depend on dimension.** Two likelihood tests generalize the three-dimensional ones
under Risks.

- *Accretion surprise, made Bayesian.* Score the accreted shell C_cold \ C_hot by posterior predictive rather than
  plug-in: under a Normal–Inverse-Wishart prior the predictive is a multivariate Student-t (`MatrixTPredictive`),
  which widens for small cores. Compare named models rather than one score: pure growth (same shape, larger
  scale), a bend (one component whose axis turns), and a branch or bridge (a second component); a bend is not a
  junction. Summed over shells in accretion order, the log predictives give the log marginal likelihood, since the
  chain rule holds in any order, so the increments of the log Bayes factor locate the step where the evidence
  turns. Both models score the same ordered shells, so the bias from points joining in density order largely
  cancels in their difference. Bayesian surprise on shape, the divergence from the posterior over orientation and
  eigenvalue ratios before a shell to the one after with scale integrated out (Itti & Baldi, from memory), stays
  near zero for growth by truncation and moves at a branch. Shell points are weighted by their rise in membership
  between levels, m_i(c, T_cold) − m_i(c, T_hot), so threshold flicker from finite draws makes no shells.
  Misspecification makes Bayes factors overconfident (the fixture's tubes are skewed toward their inner side), and
  Bayes factors depend on the prior's scale (Lindley), so thresholds are calibrated on the guard corners and priors
  are centred on cores or shared across them. Above p = 3 the low-rank-plus-floor model is not conjugate and needs
  a variational or Laplace approximation.
- *Events along a lineage.* Shape summaries along `TrackedSamples` form series in ln T. `ChangepointPosterior` gives
  the exact posterior over break locations by dynamic programming across the L ≈ 45 levels, BARS gives knots with
  credible intervals, and the EBIC law behind `IComplexityPrior` sets how many events a lineage may carry. The
  series to segment is shape, not the raw shells: a pure core's shells are annuli, which a piecewise Gaussian model
  on points would read as changes.
- *One component against two.* Fit one and two low-rank-plus-floor components to the core and compare them by BIC
  or ICL. Seed the pair from a Fiedler cut, which suits merged blobs, and from a two-subspace fit, which suits
  crossings, and keep the better likelihood. One rule then covers merged units in spike sorting, bridged classes in
  Landsat and crossings on the eye. For |c| < p, `MxPbf`'s two-sample mean and covariance Bayes factors work from
  Gram matrices. A test across a cut chosen to separate the core is biased toward difference, as is any test of
  clusters found by clustering (Gao, Bien & Witten, from memory); calibrate it against cuts of pure cores simulated
  from the one-component fit, or find the cut on one half of the core and test on the other.
- *Compatible-core sets.* A conformal set of compatible cores from `ConformalBayes` sorts points into background
  (no core), interior (one) and contact (two or more) at a stated miscoverage α, in place of a tuned likelihood
  gap. Its guarantee is marginal over points. Treating truncation as covariate shift needs soft selection: exterior
  points lie outside a hard-truncated core's support, where the likelihood ratio is infinite. Potts memberships as
  selection probabilities keep the ratio finite, at the cost of large weights and a low effective sample size where
  membership is small.

**Corners as tests.** Well-separated isotropic blobs: the refined graph's cores should recur against the baseline
in `MembershipIndex`. Overlapping anisotropic blobs: S_c ≈ I keeps the geometric gates inactive, and Mahalanobis
couplings, core-seeded EM and the antichain prior do the work. Thin structures that touch or cross: the gates
switch on. The first corner's fixed point is a result to check, not a given; Mahalanobis couplings rescale
coupling strength core by core, which acts like the density dial and can move melt temperatures.

## New pieces

| Piece | Lands in | Upgrades |
|---|---|---|
| Density-matched null for lineage significance | Track 2 resolver | The lineage score, whose lifetime moves with grid extent |
| Core geometry readout per level | A consumer of `MembershipSample<T>` | — |
| Bond-draw local PCA (per-node bond-cluster moments) | SW accumulation beside `ClusterSizeLandscape`, or archived FK columns | — |
| Coverage fill by farthest-point sampling | Landmark selection | `LandmarkWalk`'s uniform landmarks |
| Anisotropic point-to-core weights | Coupling stage | The single global bandwidth |
| Density dial: Coifman–Lafon α, or β with fixed h and r₀ | Coupling stage, beside `GlobalBandwidthScaler` | — |
| Data-derived connection phases or alignments | Magnetic diffusion stage | `MagneticHeat`'s uniform-field phases |
| Surface-continuation admission | Filter stage, beside `AngleConstrainedPaths` | — |
| Potts model on the core graph with effective couplings | SPC runtime | — |
| Potts memberships m_i(c) over a frozen core list | SW accumulation, beside `CoMembership` | — |
| Low-rank components, a background component, component priors | `Clustering.Statistical.Gmm` | Full-covariance components only |
| Antichain count law and weighted lineage prior | Beside `EbicPrior`, behind `IComplexityPrior` | The binomial count for nested candidates |
| Reversible-jump sampler over lineage antichains | A target and tree moves on `Maths.Samplers.Rjmcmc` | — |
| Chord-in-tangent and projector coupling factors | Coupling stage | — |
| Sheaf diffusion on tangent and normal spaces | Beside `MagneticHeat` | Scalar phases from a uniform field |
| Hold-out or splitting of multi-cone vertices | Graph compiler and SPC readout | The index's permutation-only alignment |
| Soft signal operator S_c with a local noise floor | Core geometry readout | Hard projectors P_c |
| Likelihood junction tests: accretion surprise, one component against two | Junction screening | The three-dimensional tests |
| Corner guards on Iris, Landsat and blob benchmarks | Tests | — |
| Bayesian accretion: predictive scores, named-model Bayes factors, shape surprise, soft shells | Junction screening | Plug-in accretion surprise |
| Changepoints on lineage shape series | `ChangepointPosterior` or BARS over `TrackedSamples` | — |
| P̄ from posterior core draws | Core geometry readout, via `RankPosterior` | The plug-in S_c |
| Cut posterior for the mixture and refinement stages | `CutSmc`, `CalibrationBridge` | — |
| Calibrated split tests (simulated pure cuts or split halves) | Junction screening | Uncalibrated tests across a chosen cut |
| Degree-0 persistent Laplacian on growing core-point sets | tda/ph spectral wing (unbuilt) | — |

On the last row: when the vertex set is fixed and only edges are added as T falls, the degree-0 persistent
Laplacian of a pair equals the colder graph's ordinary Laplacian and adds nothing. Let the vertex set grow
instead, K_T = the points in cores at T. The up-persistent Laplacian of K ⊂ L is then the Schur complement (Kron
reduction) of L's Laplacian onto K's vertices (Mémoli, Wan & Wang 2022, from memory). Its kernel counts the
colder components that contain hot cores. Its off-diagonal entries are effective conductances between core points
through the colder graph, so its small nonzero eigenvalues measure how weakly the hot cores are joined, that is,
how close they are to merging.

## How firm each piece is

- **Solid:** N_T is PSD; P_T is doubly stochastic and PSD; d_T satisfies the triangle inequality; the readout
  bound on d_T; melt-order invariance under translation; the β measurements; the antichain and tree-cut
  recursions; the unit Jacobian of the tree moves; no label switching for lineage-tied components; the bond-draw
  sampling identity for the rows of P_T; the projection-distance identity; additivity of d_T through a cut edge and
  along a forest; the tangent-and-normal trace identity; the exact count under non-nested conflicts; the
  object-count polynomial; S_c tending to P_c in the sharp limit; the prequential identity behind accretion Bayes
  factors; the bond-state requirement for reweighting bond-cluster observables; `RankPosterior`'s mixed-rank
  readouts, which are built.
- **Derived, not checked numerically:** FLGP's two-step walk behaves as α = ½; Theorem 2's hypothesis fails under
  non-uniform density; the stretch and angle asymptotics.
- **Recalled, not checked against a held source:** the Liu–He–Chang anchor graph; Fred & Jain co-association; the
  Schur-complement form of the persistent Laplacian; the Rousseau–Mengersen d/2 threshold; Itti–Baldi surprise;
  the Gao–Bien–Witten selective-inference result; the Gavish–Donoho noise estimate.
- **Hypotheses:** core or bond-draw tangents separate contact edges better than kNN tangents; the shell shows up as a flat hot
  core inside the pupil; α holds the dense-first order better than β; a Fiedler cut splits junction cores;
  Potts memberships separate a contact once couplings are anisotropic; entropy merging keeps a tube's chain of
  components whole and splits contacts when the components are anisotropic; the prefix count is a useful
  per-candidate description length; core-centred proposals let the tree moves mix well; the rank trajectories at
  the hot end of the erosion profile; holding out or splitting multi-cone vertices keeps contacts apart; the
  likelihood junction tests work across regimes; refined cores recur on well-separated blobs; shape surprise
  separates growth by truncation from branching; changepoints on shape series locate junctions.

## Risks

- **Circularity.** SPC estimates geometry for SPC, so a junction core's blended covariance feeds admission and
  coupling. Junction detection breaks the loop: orientation or dimension that disagrees with neighbours, or drifts
  along the erosion profile. Generator labels stay outside the loop, for evaluation only. A cut posterior makes the
  separation formal: p_cut(e, θ | X) = p_Potts(e | X)·p(θ | X, e), with e the archived SW draws, seeds or core
  graphs and θ the mixture or refined-coupling parameters. The mixture's shape assumptions then cannot feed back
  into the Potts geometry, while uncertainty in e reaches θ. `CutSmc` and `CalibrationBridge` from the BASS
  calibration implement this for discrete outer draws, bridging between draws by linear tempering. Components keep
  their identity across outer draws through lineage names.
- **Truncation bias.** Hot cores are density super-level sets. On the eye's tubes, denser toward the inner edge,
  a core sits on the dense side: its tangent survives, its cross-tube spread and centre do not. Take tangents
  from cores and scale from soft co-membership weights at a colder level, or from the erosion profile.
- **Small cores.** Subspace error grows as noise over eigengap (Davis–Kahan). A core needs many more points than
  the ambient dimension; MoMPCA's blocks need larger cores still.
- **Contacts become cores.** The contact ridge is denser than the pupil's interior and surfaces as a hot core
  whose covariance matches neither neighbour. It is the junction signal.
- **Rank three in three dimensions.** In ℝ³ a crossing of two sheets and the interior of a ball both show three
  large eigenvalues, so spread across the surface cannot tell them apart. Three tests can. *Rank at the hot end of
  the erosion profile:* a crossing core is born on the one-dimensional crossing curve, where the two densities add,
  and grows from rank 1 to 3; a sheet passing through a volume is born near rank 2; a ball's interior stays at rank
  3 (hypothesis). *Bisection:* halves of a ball keep rank 3, while splitting a junction core into its parts drops at
  least one half to rank 2. A two-subspace fit gives that split; a Fiedler cut of an X-shaped core can return two
  V-shaped halves, each still of rank 3. *Accretion components:* around a core at a point contact between two
  manifolds of dimension d ≥ 2, the accretion region C_cold \ C_hot has two components, one sphere S^(d−1) per
  manifold, against one annulus around an interior core. Around a crossing along a curve the two annuli meet beyond
  the core's ends and the region is connected, so this test covers point contacts only. These are the p = 3
  forms; the general tests are under [Beyond the eye fixture](#beyond-the-eye-fixture).
- **A shared vertex is a bridge.** A point on A ∩ B has a tangent cone, T_xA ∪ T_xB, not one subspace; it shows as
  small likelihoods under two cores with incompatible projectors. Cutting every direct A–B edge still leaves the
  path i − x − j through x's single spin. Two remedies: hold such points out of the cold sweep and attach them
  afterwards by their Potts memberships, as `PeripheralCapture` attaches periphery points; or split each such
  vertex into one copy per branch, wired by tangent compatibility. Splitting changes the vertex set, so the index
  then needs a many-to-one map from copies to observations where it now takes a complete permutation, and a
  readout that lets a point belong to two objects.

## First measurement

**Decisions it informs:** whether the hot half of the loop is worth building, and if so, what buys the geometry:
the Potts neighbourhoods themselves, or tracking patches through temperature.

**Two questions, one per contact type.** At a lid–iris crossing both objects are sheets, and the angle between
their normals can tell them apart: can thermal patches recover *orientation* through a crossing? At a shell–pupil
contact a correctly estimated shell plane lies inside the pupil's full 3D tangent space, so every principal angle
is zero, and an angle-only score would count a correct estimate as a failure: can thermal patches recover
*dimension* where a sheet enters a volume? Each question is scored on its own.

**Setup.** A frozen eye with both contact types, on the default graph stated above. Three tangent sources at
matched neighbourhood size: kNN local PCA; bond-draw PCA from the rows of P_T; persistent cores from Track 2
lineages, frozen with `MembershipIndex` and measured along `TrackedSamples`. Generator labels only mark each edge
near a contact as within-object or cross-object.

**Endpoint tangents in the core arm.** A kNN ball or a row of P_T is gathered around its endpoint, so near a
contact it straddles both objects and blends. A core breaks that symmetry only when it formed away from the
contact and grew toward the endpoint from one side, or when two flanking cores compete for the endpoint under
d_c(x)². The contact ridge can itself be a persistent core; an edge whose endpoints both inherit it scores a
projection distance of zero, a false negative against the cores. The core arm therefore screens junctions first,
with the tests under Risks (rank at the hot end, two-subspace bisection, accretion components), since spread across
the surface alone cannot separate a crossing from a ball in ℝ³. It assigns endpoints in rejected or uncovered
regions to the pure core with the smallest regularized Gaussian negative log-likelihood,
d_c(x)² + ln det(Σ_c + h²I), which puts cores of different shapes on one scale. It reports the arm with and
without screening, which measures the size of the trap.

**Readout.** For each edge near a contact and each source: at the crossing, the principal angles between the two
endpoint subspaces; at the sheet–volume contact, the estimated ranks and the projection distance
|r_a − r_b| + 2Σ sin²θᵢ. Then the separation of cross-object from within-object edges, per source and contact
type.

**Outcomes.** Persistent cores beat bond draws: tracking a patch through temperature buys the geometry; build the
core readout and anisotropic, connection-weighted couplings. Bond draws match cores and beat kNN: take tangents
from P_T rows, and keep cores for landmarks, selection and the coarse model. Neither beats kNN: contact repair goes
through kNN local PCA. Orientation and dimension can come out differently, and each outcome applies to its own
contact type. Sample size, seeds, margin and the rerun rule are fixed before the first reading.

**Guard.** The same refinement runs on the archived Iris and Landsat sweeps. The geometric gates should stay
inactive there and the cores should recur against the baseline. A regression on those corners blocks adoption,
whatever the eye shows.

## Ruled out

- **LMP and β = 1:** erase the density ordering the fixture is built to test.
- **Abramson's law with a kNN density:** inverts the order in 3D.
- **APM repulsion:** no γ separates the contact while keeping the lids and iris whole.
- **Geodesic distance in couplings:** admitted edges are already nearly straight, and geodesic neighbourhoods
  multiply cross edges at contacts.
- **Geodesic stretch for admission:** misses bends near one endpoint, where contacts leak.
- **Hyperbolic or simplex metrics on raw coordinates:** reintroduce dependence on the origin.
