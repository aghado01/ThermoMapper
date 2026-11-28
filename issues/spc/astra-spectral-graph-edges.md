The graph you want would let **a point on the upper lid have stronger connections along that lid, even where an iris point is its closest Euclidean neighbor**. The default eye already gives you four clean components because of the gaps. The revealing case is where a lid and iris approach or cross: can the graph carry connectivity *through the contact along each object*? That is a question about graph construction before it is a question about SPC.

There’s a paper that formulates almost exactly this objective. García Trillos, He, and Li call the two properties **full inner connectivity** and **sparse outer connectivity**. Their construction considers pairs of points at an intermediate distance and admits an edge when the observations between them support a chain of short steps roughly aligned with the line joining the endpoints. Two points a little way apart on the same curved lid can have that support. Two points on different surfaces can be very close yet lack it. Repeating this local test builds connectivity around the bend. It also avoids asking a single local PCA fit at the crossing to decide which surface a point belongs to. [*Large sample spectral analysis of graph-based multi-manifold clustering*, especially §§3 and 4.2](https://www.jmlr.org/papers/volume24/21-1254/21-1254.pdf)

For SPC, I’d borrow **the edge rule**. You can feed the resulting graph into the same coupling and SW pipeline and ask whether the objects become thermodynamically distinguishable. This also clarifies where diffusion or geodesics fit. The edge rule uses surrounding *point geometry* to judge whether a connection is credible. Geodesic and diffusion distances then describe travel on the graph those decisions produced. Diffusion can tolerate some stray bridges, but if the base graph freely mixes the two surfaces at contact, the walk inherits that mixing.

On a frozen eye with an actual contact, I’d judge success by two measurements, using generator labels only for evaluation:

- **How much coupling crosses between the two objects near the contact?** Measuring it locally prevents the many easy points elsewhere from hiding the failure.
- **How well does each object connect across its own contact region?** A rule that cuts every edge in the vicinity can score perfectly on the first measure while severing the lid in two.

The pupil also gives you a particularly informative comparison. Two crossing shells can each supply evidence of surface continuation. A shell passing through a solid pupil is harder: the pupil supplies plausible paths in many directions, including along the shell. I’d expect those two contacts to behave differently. Seeing *which* one defeats a graph construction would tell you more about the geometry it captures than recovering all four objects in the separated eye.

I’d integrate it as an **optional geometric edge filter in Stage 2 of `GraphCompiler`**, immediately after candidate pairs are symmetrized and before the compiler measures connectivity or attempts repair. That is where the compiler decides **who can be neighbors**. Both the distance graph and the coupling graph would then inherit the same decision, and SPC could consume the resulting CSR graph through its existing entry point. [GraphCompiler.cs](D:/aghado01/ThermoMapper/src/graphs/GraphCompiler.cs:101)

### How an edge would get admitted

For a first implementation, I’d use the paper’s radius-based construction. The existing `EpsilonBallGenerator` can do the expensive neighborhood search once. The geometric filter would use that result at two scales. [EpsilonBallGenerator.cs](D:/aghado01/ThermoMapper/src/graphs/pipeline/generators/EpsilonBallGenerator.cs:18)

1. **Generate a broad neighborhood** out to an outer radius. This matters for the eye. If we start from the final mutual-10 graph and only prune it, we can delete an iris neighbor but can never admit a lid neighbor that ranked eleventh.
2. **Use short edges as evidence.** Pairs closer than a configured step radius form a temporary graph for finding paths. Pairs between an inner and outer radius are candidates for the *output* graph. Choosing the step radius below the inner radius forces a candidate to have support from intermediate observations.
3. **Test each candidate against its own direction.** For candidate \(i,j\), keep the edge if there is a path of short steps from \(i\) to \(j\) such that **each step points within the chosen angle of the chord \(x_j-x_i\)**. The test is local, so a sequence of admitted edges can follow a curved lid from end to end. For the first experiment I’d retain the original endpoint distance on each admitted edge and let the existing kernel assign its coupling. That isolates the effect of changing the neighborhood. [García Trillos, He and Li, §3](https://www.jmlr.org/papers/volume24/21-1254/21-1254.pdf)

### Where it fits in this codebase

| Location | Proposed change |
|---|---|
| [GraphCompilerConfig.cs](D:/aghado01/ThermoMapper/src/graphs/GraphCompilerConfig.cs:87) | Add an optional `Filter.AngleConstrainedPaths` config with `InnerRadius`, `MaxStepDistance`, and `MaxAngleDegrees`. `Topology.Epsilon` already supplies the outer radius. Keep OR/mutual as the independent choice of how endpoints nominate candidate pairs. |
| [GraphCompiler.cs](D:/aghado01/ThermoMapper/src/graphs/GraphCompiler.cs:103) | Apply the rule to the symmetric candidate selection before `connectivityPre`. The resulting selection becomes the input to repair, refinement, and projection. Place the implementation beside the existing filters in `Graphs.Proximity`. |
| [GraphMetric.cs](D:/aghado01/ThermoMapper/src/graphs/GraphMetric.cs:20) | Pass the bound Euclidean features into this filter to evaluate chord and step directions. The compiler already has them. Make Euclidean feature space explicit for this first version, since an angle on a sphere or simplex needs its own geometric definition. |
| [EyeGraphSettings.cs](D:/aghado01/ThermoMapper/projects/VizApi/EyeGraphSettings.cs:30) | Expose it under **Graph settings → Neighborhood**. The viewer translates the controls into the same compiler config used by other callers. |

The existing `PathNeighborRefiner` is worth distinguishing here. It runs *after repair*, preserves adjacency, and takes the minimum of an existing edge distance and a shortest-path distance. By then the lid–iris edge has already been admitted. The proposed filter decides whether that edge exists in the first place. For the eye comparison I’d use `NoRepair`, since MST repair could reconnect the very objects the filter separated. [PathNeighborRefiner.cs](D:/aghado01/ThermoMapper/src/graphs/pipeline/refinement/PathNeighborRefiner.cs:71) · [Repair config](D:/aghado01/ThermoMapper/src/graphs/GraphCompilerConfig.cs:114)

The first comparison I’d run is **the same frozen, contacting eye and the same annular candidate pairs, with the angle test off and on**. That isolates what the path evidence contributes beyond the choice of radius. I’d record candidate and accepted edge counts in the build result, then use generator labels outside the compiler to measure both cross-object coupling at contact and whether each lid remains connected through that region. That would tell you whether the geometry improved the graph before a temperature or cut is chosen.

The current implementation picks **256 actual points uniformly at random, without replacement**, from the 12,000-point eye. It picks them once when compiling the graph, so the same landmarks serve every SPC temperature. I replayed seed 42: it selected **85 iris, 45 upper-lid, 84 lower-lid, and 42 pupil points**. The generator labels are used only to count them afterward. [Landmark selection](D:/aghado01/ThermoMapper/src/graphs/pipeline/filters/LandmarkWalk.cs:19)

Then each point chooses **which of those landmarks to use**. For an upper-lid point \(i\), the procedure is:

1. Find its **four nearest landmarks** in Euclidean space.
2. Draw one of the four using Gaussian distance weights, adjusted for how many points each landmark represents and how much kernel weight it receives.
3. From that landmark, draw a point \(j\) among the points that use it. This proposes \(i,j\) as neighbors.
4. Repeat **64 times**. Distinct proposals inside the annulus go through the same angle-constrained path test as the exhaustive method. [Weights and proposal draws](D:/aghado01/ThermoMapper/src/graphs/pipeline/filters/LandmarkWalk.cs:28)

The consequential choice is that **landmark placement follows sampling density**. A dense patch gets more landmarks on average. A sparsely sampled stretch of lid can get few, and near contact an upper-lid point can have iris landmarks among its nearest four. The path test can reject a proposed shortcut. It can’t recover a good along-lid neighbor that was never proposed.

That also distinguishes two controls in the viewer: increasing **proposals per point** explores the same landmark set more thoroughly; increasing **landmark count** changes the spatial coverage itself. Changing the **proposal seed** redraws both the landmarks and the walks.

The suggestion was **Euclidean edge lengths for the baseline, then diffusion distance on the angle-filtered graph as the next comparison**.

In the current implementation, the angle rule decides whether \(i\) and \(j\) are neighbors. If a qualifying path exists, the compiler keeps the straight-line endpoint distance \(\lVert x_i-x_j\rVert\), and the Gaussian kernel converts it to a Potts coupling. The landmark variant changes which pairs get tested. Both versions assign the same coupling to an edge they share when the bandwidth and gauge are fixed. [Edge admission](D:/aghado01/ThermoMapper/src/graphs/pipeline/filters/AnnularPathFilter.cs:55)

We discussed two possible graph distances:

- **Geodesic distance** asks how short a route connects two points. For an already-admitted edge, the direct Euclidean chord is already a shortest route on the output graph. A meaningful alternative is to measure the length of the **short-step path that justified the edge**. Even that has limited range here: with a 30° angle limit, every step projects at least \(\cos 30^\circ\) of its length toward the endpoint, so the entire path can be at most about **15.5% longer** than the chord.
- **Diffusion distance** asks whether walks starting at the two points reach similar parts of the graph after \(t\) steps. Two equally short admitted edges could then receive different Potts couplings: an edge running along the lid could join points whose walks spread over the same lid, while an edge crossing to the iris could join points whose walks mostly go different places.

For your eye experiment, I’d **freeze the admitted edge set** and compare Euclidean-chord couplings with diffusion-distance couplings on those same edges. That tests whether the surrounding graph can distinguish a within-lid edge from a cross-object edge even after both passed the local angle test. Diffusion time \(t\) sets the geometric scale of that comparison; Potts temperature \(T\) controls sampling on the resulting couplings.