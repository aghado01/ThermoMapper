# how might mahalanobis distance be useful here

Mahalanobis distance is where a core's covariance actually gets used. It measures a step from point x to core c as d_c(x)² = (x − μ_c)ᵀ Σ_c⁻¹ (x − μ_c), so a step along the core's long axes costs little and a step across them costs a lot. It could do four jobs in the loop.

1. Contact-aware coupling. Today the step from a point to a landmark is weighted by exp(−‖x−u‖²/4ε²), which treats every direction the same. Replacing that with exp(−d_c(x)²/2) changes what happens at a contact:

A lid core's covariance is long along the tube and thin across it.
A pupil point sitting beside the tube is close in straight-line distance but many core-widths away across the tube, so its weight to the lid core is small.
Lid points further along the tube keep strong weights.

This acts at admission and coupling, which is where contact fusion happens. The Potts model stays as it is.

2. A distance between cores. A symmetrised form such as ½(d_a(μ_b)² + d_b(μ_a)²) is small for consecutive cores along one tube and large for two cores that touch but run in different directions. It is a cheaper, rougher version of the tangent-plus-position distance from earlier:

It captures orientation and scale.
It misses rotation that happens in the null directions of Σ, and it misses a change of dimension unless you inspect Σ's eigenvalues.

3. Soft membership and coverage. Points left out by the hot cut can be assigned by Mahalanobis distance to the nearest core, with a χ² cut-off at the local dimension. That fills the coverage gap without k-means. A point that is far from every core in its own metric is a genuine outlier or junction, not just a point a long way from a centre.

4. Detecting junctions. If a core's own points don't follow a χ² distribution under its fitted Σ (one Gaussian is a poor fit), the core is probably a blend, such as a contact core. A two-component fit would then show which surfaces meet there.

Cautions.

Σ needs regularising. A surface core has near-zero variance across the surface, so Σ⁻¹ blows up and treats any off-surface step, even noise, as infinitely far. Use Σ + h²I, with h around the noise scale; the eye fixture's noise is 0.025. That h also sets how strict the test is.
Hot-core Σ is too narrow. As noted earlier, a hot core is a trimmed density level set, so its covariance underestimates the object's spread. Mahalanobis distance computed from it over-penalises genuine members near the edges. Inflate Σ, or estimate it from soft co-membership measured at a colder temperature along the core's lineage.
It is linear. Σ describes the core only out to about its radius of curvature. On a curved tube, a far point along the same tube falls off the core's principal axis and looks distant. Use it only for core-to-neighbour steps and let chains of cores follow the curve; that matches the "locally straight, chain globally" structure of the annular rule.
Small cores give unstable inverses. Shrink Σ toward a scaled identity (Ledoit–Wolf, or the h² term) when the core has few points relative to the dimension.

Of the four jobs, the first is the direct answer to contact fusion. The measurement that decides it is the one already proposed: on the eye fixture with a real contact, does the Mahalanobis-weighted walk separate contact edges from within-object edges better than kNN local PCA does?

# ive also thought about using this to hand off the clustering work to GMM models, initialized or seeded by cores and their covariance

That's a sound hand-off, and a well-known weak spot of GMMs, initialisation, is exactly what hot cores supply. Where it works and where it doesn't depends on the shape of the objects.

What cores give EM.

Number of components: the selected lineages (Track 2's longest-lived reading) instead of a BIC sweep over K.
Means and covariances: per core, with Σ inflated to correct the truncation bias.
Weights: core sizes, or soft co-membership mass.

EM started from these converges fast and avoids the usual traps: merged components, components stuck on outliers, label permutations across restarts. Lineage identities also give each component a stable name.

What a GMM adds that SPC lacks.

A generative density, so you get likelihoods, out-of-sample assignment and calibrated soft memberships.
Explicit anisotropy, which a distance-only Hamiltonian can't express. At a contact, two components with different orientations can share space, so EM does what the Mahalanobis weighting does, but as a fitted model rather than a graph heuristic.

Where it breaks.

Objects aren't Gaussian. A torus, a curved lid arc or a shell is badly fit by one ellipsoid. A single component per object smears across the iris hole or the lid's curvature, and EM's maximum-likelihood fit will happily split one tube into pieces or merge pieces across a gap.
The fix: many components per object (one per core, i.e. a chain of local ellipsoids), with object identity coming from SPC lineage or core adjacency, not from the GMM.
So the GMM models local density, and SPC keeps the topology. That's a mixture of mixtures. Merging components into clusters is a known step (Hennig 2010; Baudry et al. 2010 entropy merging), and here the merge graph can come from the Potts couplings between cores.
EM undoes the initialisation. Unconstrained EM drifts: components slide into the denser region, swallow neighbours or collapse onto surfaces (singular Σ). Remedies:
covariance floor h²I (same role as in the Mahalanobis case);
priors on μ and Σ centred on the core estimates (MAP-EM or variational Bayes), so cores act as priors, not just starting points;
optionally a few EM steps only, as refinement.
Junction cores. A contact core seeded as one component stays a blend. Flag it first (poor χ² fit, mismatched dimension) and seed two components, or drop it and let neighbours compete for its points.
Background and sparse points. Add a broad noise component or a uniform term; otherwise sparse periphery inflates nearby Σs. That also preserves SPC's "decline to place" output (−1).
Circularity, again. Evaluating the GMM against the SPC partition that seeded it says little. Score against generator labels and on held-out points.

A cleaner framing. Treat the GMM as the density model and SPC as the source of its prior: K, the location and shape of each component, and which components belong to one object. Bayesian GMM with core-centred Normal–Inverse-Wishart priors makes that literal. The repo's Bayesian-clustering design note (issues/spc/bayesian-clustering-design.md) may already sketch something nearby; worth checking before building.

Decisive check on the eye fixture: seed one component per hot core, run constrained EM, merge by core adjacency, and compare with plain SPC on the contact cases: does the GMM separate the lid–pupil contact that SPC fuses, without splitting tubes?

# higher order advanced  GMM models can fit almost any shape

You're right on density: Gaussian mixtures are universal approximators, and richer families need fewer components. Mixtures of factor analysers and mixtures of probabilistic PCA give low-rank Σ per component, which suits surfaces. Skew-normal and skew-t mixtures handle asymmetric tubes like the fixture's inner-biased ones. Mixtures of manifold or principal-curve components, flow-based mixtures and deep GMMs go further. Any of these can fit a torus or a lid arc well.

The catch is that fitting the shape and finding the clusters are different problems, and flexibility helps the first more than the second.

What a component means. With enough flexibility, one component can wrap a lid and part of the pupil through the contact just as easily as it fits the lid alone; likelihood doesn't prefer object boundaries. Gaussians at least fail in a known way (convexity). A flexible component's failures are harder to see.
Identifiability. The more expressive the components, the more partitions fit equally well: one big flexible blob versus several simple ones. You then need a prior or penalty that encodes "one object", and that is the topology question again.
Contacts. At a contact the union of two objects is itself a perfectly fittable shape. Only a constraint on the component's structure, such as one intrinsic dimension, smooth orientation or low-rank Σ along one surface, separates them. That's the Mahalanobis or tangent idea built into the component.
Cost and stability. Expressive mixtures need good starts even more than plain GMMs do, so the core seeding matters more, not less.

The most useful choices for this setting:

Mixture of factor analysers (or PPCA) seeded per core: each component's loading matrix is the core's tangent basis, and its noise variance is the h² floor. That turns the core covariance directly into a surface-aware component. It also handles the shell-in-ball case if the shell's components are low-rank and the pupil's full-rank.
Skew or t components for density gradients and heavy-tailed peripheries.
Object identity still from the merge step, via Potts couplings or tangent continuity between components, not from one flexible component per object.

So yes, use advanced components, but as a better local model inside the loop. Let them fit shapes; keep deciding what counts as one object from structural agreement, which is what SPC lineages and tangent continuity provide.

i mean the core seeding is everything here. and i know from experience it works very well in spike sorting, where i've actually done this in the past using matlab's GMM tools, which were a bit of a black box to me but allowed for sophisticated modeling and ultimatley spit out very nice clusters initialized from SPC cores

That's strong evidence, and it fits why the method works. In spike sorting the space is wavelet or PCA coefficients, and each unit's waveforms form a roughly elliptical cloud: Gaussian noise around a template, perhaps stretched by amplitude drift. The hard parts are K, finding small units beside big ones, and boundaries where clouds overlap. SPC cores solve the first two: dense cores at hot temperatures, one per unit, untouched by outliers and overlaps. EM solves the third, because the likelihood places boundaries better than any threshold on co-membership. Each method covers the other's weakness.

The MATLAB tool was most likely fitgmdist with a Start structure (means mu, covariances Sigma, weights ComponentProportion) taken from the cores, plus RegularizationValue, which is the h² floor discussed earlier. Full covariances, with or without shared Σ. There's nothing more opaque in it than EM with a covariance floor. With that start, EM is near its optimum from the beginning, so it mostly refines borders and rarely wanders.

Your experience also says where the eye fixture differs:

Spike-sorting clusters are blobs; the eye's objects are manifolds. One component per core still works, but an object is then a chain of components, so the "which components are one object" step is new; spike sorting didn't need it.
Spike units rarely share a lower-dimensional surface that crosses another. Overlap is mostly two ellipsoids meeting. The eye's contacts (shell through ball) are geometrically different, and per-core low-rank components (factor analysers) are what carry your spike-sorting recipe across.

So I'd treat seeding as the method and keep the rest light:

Hot SPC → cores via Track 2 lineages.
Per core: mean, inflated Σ, weight; flag junction cores.
EM with a covariance floor (and a noise component), the fitgmdist recipe.
Only for manifold-shaped data: merge components into objects by core adjacency.

A cheap first check is to reproduce what you already trust: run it on a dataset where clusters are blob-like (Iris or Landsat, both with archived runs and lineages), and compare SPC alone, GMM with random or k-means starts, and GMM seeded from cores. If core seeding wins there as it did in spike sorting, the eye fixture then tests only the extension to manifolds.

there's also EM that can be done on manifolds, maybe that's the adaptation here. i think kisungyou's work touches on this somewhere

There are two different things called "EM on manifolds", and only one fits the eye fixture directly.

1. Data that live on a known manifold. Points sit on a sphere, the SPD cone, a Grassmannian and so on, and each component is a Riemannian Gaussian: a density in geodesic distance around a Fréchet mean, or a wrapped normal built through the Log map. The E-step is the usual responsibility; the M-step replaces the weighted mean with a weighted Fréchet mean (iterated Exp/Log) and computes the covariance in the tangent space at that mean. Kisung You's work sits in this territory: his R packages (Riemann, and RiemBase before it) cover learning on these manifolds, and I believe mixture models are among them. I can't confirm the exact functions; the local corpus folder the repo cites (graveyard/codex-scientiae/bibliotecha/corpora/KisungYou/) isn't at that path anymore.

The repo already has the pieces for this: IRiemannianManifold with Exp/Log, and Sphere, Grassmann, Stiefel, Poincaré and Lorentz manifolds, product manifolds, and ScaledManifold (citing You on metric scaling). MoMPCA already aggregates on ℝᵖ × Gr(r,p) with a geodesic median.

2. Data near an unknown manifold in ℝᵖ (the eye). Here the manifold isn't given, so nothing to run Riemannian EM on directly. The adaptation is local: each component is a Gaussian on a tangent space, which is what a mixture of factor analysers or PPCA is (loading matrix = tangent basis, isotropic noise across). Seeded from cores, that's your spike-sorting recipe with surface-shaped components.

Where approach 1 does fit: the merge step. After the core-seeded fit, each component has a mean and a tangent subspace, i.e. a point on ℝᵖ × Gr(r,p). Running Riemannian EM (or SPC) on those points, in the product metric MoMPCA already uses, groups components by position and orientation together. Components along one tube share a slowly turning subspace and close means; a lid component and a pupil component at a contact share position but not subspace, or not dimension. So a known-manifold mixture solves "which local components are one object", using infrastructure you already have.

Put together:

Hot SPC → cores.
Core-seeded EM with low-rank (factor-analyser) components in ℝᵖ.
Riemannian clustering of the components on ℝᵖ × Gr(r,p) to assemble objects.

If you can point me at where You's mixture work lives now, I'll check what it actually covers before we lean on it.

D:\aghado01\codex-scientiae\supellex-private\gauntlet\kisungyou

Your memory was right. His EM-on-manifolds work is on the sphere, and two papers held here bear directly on the plan.

1. Spherical Laplace distribution (2208.11929v3). He defines a Laplace-type distribution on the unit hypersphere and fits finite mixtures of it with an explicit EM: the E-step computes responsibilities, the M-step does weighted location and scale updates on the sphere (Algorithm "EM for the mixture of SL distributions", around line 485 of main.tex). He compares it with von Mises–Fisher (vMF) and spherical-normal mixtures and with spherical k-means, and cites his own earlier spherical-normal mixture paper (You 2022, on parameter estimation and model-based clustering). This is approach 1 from before: EM where the data live on a known manifold.

2. Wasserstein-like geometry on vMF distributions (2504.14164v1). Its main application is mixture model reduction: starting from a mixture with too many vMF components, merge the most similar pair under that distance and repeat (greedy), or partition the components and replace each group by a barycenter (partitional). That is the merge step in our plan: many small core-seeded components, then grouped into objects by a principled distance between components rather than by heuristics.

Mapped onto the plan:

Where data sit on a sphere, his mixtures apply directly. That covers the directional pieces of the pipeline: normalised tangent directions, wavelet or spike features after normalising, and principal axes of cores (each a point on a sphere up to sign, i.e. an axial distribution). So clustering core orientations is a vMF/SL mixture problem he has solved.
The eye's objects are still data near an unknown manifold in ℝᵖ, so the core-seeded EM stays Euclidean with low-rank components.
The merge step generalises his reduction scheme: a distance between components, then greedy or barycentric merging. For ℝᵖ Gaussians the natural counterpart is the 2-Wasserstein (Bures) distance, which separates components that share a position but differ in orientation or shape. That is exactly the contact case. His paper gives the vMF-specific version and the algorithmic template; the Gaussian one is standard.

One limitation to keep in view: his reduction merges by similarity of components, not by adjacency along a structure. Two consecutive components along a curved tube differ in orientation as much as a lid component and a pupil component at a contact might. So the merge distance should combine Wasserstein similarity with core adjacency from the Potts couplings, so that only neighbours are candidates. Reduction alone would treat a long curved object as several objects.

The other holdings with mixture mentions (2611.16152v1 on bounded metrics for probability measures on the sphere, 2209.03318v5 on the Wasserstein median) give tools for robust barycenters in the partitional merge, the same robustness idea as MoMPCA.

# what if i embedded the eye fixture on the ball and used lorentz inner product as my metric

It would change the clustering, but mostly by bringing back the dependence on the origin that you were trying to rule out at the start.

What the metric does. Two standard ways to lift a point x ∈ ℝ³:

Poincaré ball: first squash the data into the unit ball. Distance is d = arcosh(1 + 2‖x−y‖² / ((1−‖x‖²)(1−‖y‖²))). Locally that's Euclidean distance multiplied by 2/(1−‖x‖²), which grows toward the boundary.
Hyperboloid (Lorentz): lift x to (√(1+‖x‖²), x). Distance is arcosh(−⟨x,y⟩L), with ⟨x,y⟩L = −x₀y₀ + x·y. For two nearby points at radius r, it's again roughly Euclidean distance scaled by a factor that depends on r (one factor along the radius, another across it).

Either way, distances depend on where a point sits relative to the origin. Hyperbolic isometries don't include Euclidean translations, so moving the cloud changes every coupling. The invariance tests we ran earlier (moving the pupil to (6,0,0), shifting the whole cloud) would no longer give identical results.

Effect on the eye. Objects far from the origin get stretched: their neighbours look farther apart, their couplings weaken relative to a single bandwidth, and they melt earlier. The pupil at the centre is barely changed. So the hyperbolic metric would build in the "periphery first, pupil last" order you originally suspected was a bug. As an experiment that might be useful as a deliberate contrast: a known, controllable radial bias next to the measured density-driven order. As a metric for finding the objects, it encodes a centre the data doesn't have.

There's also a fit problem. Hyperbolic space suits data whose volume grows exponentially with radius: trees, hierarchies, branching. The eye's objects are flat-ish tori and a ball in ordinary 3D, with polynomial growth. Hyperbolic geometry gives them no advantage and distorts them unevenly.

Where the Lorentz model does fit. The cluster tree is hierarchical. Lineages, cores and their merges form a tree over temperature. Embedding that tree in the hyperboloid (the repo has LorentzHyperboloidManifold and PoincareBallManifold) gives:

distances between cores that respect the hierarchy;
a natural place to run the merge step, because a mixture on the hyperboloid groups components by branch.

And the origin then means something: the root of the hierarchy, i.e. the hottest scale.

So I'd keep Euclidean distance for the points (it's intrinsic at short range, as discussed) and put hyperbolic geometry on the hierarchy of cores, not on the coordinates. If you want the first version anyway, as a contrast experiment, run it with the invariance tests to show exactly how the radial bias enters.

# what about embedding in simplex with fisher-rao

The same issue arises for raw coordinates, but the simplex has a natural home in this pipeline, and a better one than the hyperboloid.

For the coordinates themselves: no. To put a 3D point on the simplex you need a map such as softmax or shift-and-normalise, and every such map picks an origin and a scale. Fisher–Rao distance, 2·arccos(Σᵢ √(pᵢqᵢ)), then measures how those arbitrary proportions differ, not where points are. Translations and rescalings of the cloud change all the distances, as with the hyperbolic version. Near the simplex boundary small coordinate changes become large distances, so you'd get another built-in position bias.

For soft memberships: yes. Once cores exist, each point has a membership vector over them: GMM responsibilities, or normalised co-membership with each core. That vector really is a probability distribution, so the simplex is its true space and Fisher–Rao is its canonical metric (Čencov: the only metric invariant under sufficient statistics).

What it gives:

The square-root map p ↦ √p sends the simplex onto the positive orthant of a sphere, where Fisher–Rao is half the great-circle distance. So membership vectors become directional data, and You's spherical mixtures (vMF, spherical Laplace) apply as they stand. Clustering points by membership profile, or merging cores by the profiles of their points, is then the problem those papers solve.
Junctions become visible. A point inside one object has membership concentrated on one core or chain of cores (near a vertex or edge of the simplex). A point at a contact splits between unrelated cores (interior of the simplex). Its distance from the vertices, or the entropy of its membership, flags contact regions without any geometric model.
Membership changes across temperature become a path on the sphere. Fisher–Rao speed along it is a principled measure of how fast a point's assignment is changing, which links to lineage persistence and to the decidedness score.
Between Gaussian components Fisher–Rao has no closed form in general (it does for fixed means or diagonal cases), so for the merge step the Wasserstein/Bures distance remains the practical choice. Fisher–Rao is the right metric when comparing distributions over cores, not when comparing the ellipsoids themselves.

So the clean division is:

Coordinates: Euclidean (intrinsic at short range).
Components: Wasserstein / Bures, restricted to adjacent cores.
Memberships: Fisher–Rao on the simplex, i.e. the sphere via square roots, where You's mixtures apply.
Hierarchy: hyperbolic, if you want to embed the lineage tree.