
## Readouts: how the BARS contract extends

**What BARS has.** Each retained draw holds its knots and one joint draw of (β, σ²). `SplineExtrema` reduces that draw exactly: the candidate set is the endpoints, the knots and each span's derivative roots, in closed form for degree ≤ 3. Peaks pass a prominence gate, and each peak's span is the level crossing at a drop fraction of its prominence, again as a closed-form root. The pooled views are λ(T), π(T) and `PeakModes`. This is a cubic method, and it is a method for one variable.

**What carries over unchanged.**
- The rule: the posterior mean of a readout affine in the surface pools each draw's conditional mean, and nonlinear readouts use the joint draw.
- The order: reduce each draw exactly, then pool. MP-2 and SP-3 are statements about averaging and do not depend on the dimension.
- The affine readouts: the fit, partial derivatives and integrals over an axis.
- *Spread needs the coefficients.* `FitSd` is not affine. BARS takes it from the law of total variance: the variance over draws of the conditional mean, plus the mean over draws of the conditional variance (`BarsEnsemble.cs:573`–`577`). The spread of every affine readout has the same two terms. A fixed-knot fixture isolates the second: every draw has the same conditional mean, and the fit's posterior spread is still positive.
- *Sobol outputs are functionals of a draw.* A variance component is quadratic in the coefficients, and an index is a ratio of two. Neither is a functional of the conditional mean. Each is computed on the draw's joint (β, σ²) and summarized over draws, as BASS does (`SobolDecomposition`). A variance component βᵀQβ also has a closed-form conditional expectation, β̄ᵀQβ̄ + tr(Q·Cov(β | ξ)); an index has none. The decomposition of the posterior mean surface is a different quantity, which leaves out the posterior spread, and it takes its own name if it is ever reported.

**Tier 1: restrictions reuse the curve engine as it stands.** Fix every axis but one. f(·, θ) is a spline in T on axis 1's knots, with coefficients cⱼ(θ) = Σₗ βⱼₗ Bₗ(θ). `SplineExtrema` applies to it unchanged, so each draw gives the ridge T*(θ), its height, its significant peaks and their spans along T, exactly, at any θ. Pooled over a θ grid these are λ(T | θ) and π(T | θ), and a posterior band for the ridge.
- *What needs no change, and what needs an entry beside.* `SplineExtrema` takes (`KnotConfig`, coefficients, `SplineBasis`).
  - An axis-aligned restriction is a spline on axis 1's own `KnotConfig` with coefficients cⱼ(θ), so `SplineExtrema` reads it as it stands.
  - A derivative spline (below) is a spline of degree p − 1 on the same knots, which the same entry reads with a `SplineBasis` of that degree.
  - Only an oblique line asks for more. There a bicubic restricts to a piecewise polynomial of degree 6, which is no spline on either axis's knots. Its reader takes breakpoints, an evaluator and a degree, and the general-degree path already handles degree 6. By Decision 1's rule it is an entry beside `SplineExtrema`'s own or a type in BAMRS's folder, and BARS's calls are untouched.
- *The ridge is a peak set at each θ.* T*(θ) jumps where two ridges exchange dominance. So the pooled readout is the peak set along T at each θ, λ(T | θ), and the argmax is one view of it.
- *Ridge births and ends belong to this tier.* The interior ones are found among the roots of one polynomial in θ, and the rest are a branch leaving the box (see the fold on a surface, below).

**Tier 2: degree-1 surfaces have a closed form.** On each cell a degree-1 tensor spline is affine in each coordinate. A function affine in each coordinate attains its maximum over a box at a vertex, so every strict local extremum of the surface sits on the knot lattice, the boundary lattice included. A weak extremum can fill a line, as a ridge of constant height along a cell edge does. A bilinear cell's one interior critical point is a saddle. So at degree 1 peak inference is knot inference, which is the source's simulation, here with coefficient draws and the boundary.

**Tier 3: joint extrema of a cubic surface are new mathematics.** Fermat's candidate set stratifies over the cells: lattice vertices; critical points of the cubic restricted to each cell edge, which the existing closed form finds; and interior solutions of ∂₁f = ∂₂f = 0. The interior system has bidegrees (2, 3) and (3, 2), so at most 2·2 + 3·3 = 13 isolated solutions per cell. A cell can also hold a curve of critical points, as −(u − v)² does. That is the surface's counterpart of a flat span, and it needs its own result.
- *Recommended solver.* Convert each cell's patch to Bernstein form and subdivide. The control net bounds the patch, so cells are excluded with a certificate, and the global argmax needs only branch and bound on that bound.
- *Alternatives.* A resultant reduces the system to one polynomial of degree 13, which is ill-conditioned in the monomial basis. Newton from seeds gives no completeness.
- *What changes in the contract.* "Exact, in closed form" becomes "enclosed to a stated tolerance". The guarantee is one-sided: no critical point lies outside the returned boxes, and that a box holds exactly one is a separate test. The `argmax_in_closed_form_set` specification weakens accordingly for cubic surfaces, and holds as stated at degree 1.
- The same solver finds saddles, so it is one tool for two readouts. The fold points of ridges need only one-variable roots (below).

**Significance in two variables.** Prominence generalizes as the persistence of a maximum in the superlevel-set merge tree, and a span as the superlevel component at the drop level: a region, with an area and axis extents. Both need saddles. Obligation O3 already assigns the merge and col definitions to the planned carrier-generic π₀ and merge-tree foundation; the surface readout should consume that foundation too, and wait for it.

## Features on spline curves beyond peaks

This answers the user's wish to characterize more kinds of feature. It is a proposal. The readouts are functions of one curve (knots, coefficients, basis), so they serve every Tier 1 restriction of a surface and would serve a BARS draw as well. They are built with BAMRS. Whether BARS takes them up is a separate decision, outside this rollout.

**The organizing fact.** The derivative of a degree-p spline is a degree-(p−1) spline on the same knots, with coefficients from differences. So one extrema-and-crossings engine, run on f, f′ and f″, reads features of every order:

| Order | Zero set | Features | For a cubic |
|---|---|---|---|
| 0 | f = ℓ | Level crossings, spans, occupancy above a level | Cubic roots; built |
| 1 | f′ = 0 | Peaks and valleys; monotone stretches between them | Quadratic roots; built |
| 2 | f″ = 0 | Inflections: steepest ascents and descents, a peak's flanks, shoulders | Linear per span; new and trivial |
| 3 | jumps of f‴ | The knots | The knot posterior |

- The last row is why "knot inference" and "peak inference" coincide in the source only at degree 1: there the order-p features, the knots, are the order-1 features.
- **Steepest slopes** are the peaks and valleys of f′: the curve engine on the derivative spline.
- **Plateaus** are level crossings of f′ at ±ε: the span arithmetic on the derivative spline.
- **Inflection width.** The distance between the two inflections flanking a peak needs no baseline. The half-prominence span does, and O3 records that its level is a convention.
- **Apex curvature** f″(x*) and **left and right half-widths** (already in `PeakSpan`) give sharpness and asymmetry. The area above the drop level is a closed-form integral.
- **Monotonicity on [a, b]** has a posterior probability for each direction: the share of draws with f′ ≥ 0 throughout [a, b], and likewise with f′ ≤ 0. The test is the sign of f′'s least (or greatest) value on the interval, from the curve engine on the derivative spline. Counting critical points is the wrong test: (T − ½)³ is strictly increasing through an interior stationary point.
- **Transitions and kinks.** With distinct knots f(c⁺) − f(c⁻) = 0 on every draw, so a cluster of p + 1 knots inside one data gap has no jump size to read. Its readout is the contrast across a named interval, f(g⁺) − f(g⁻), with [g⁻, g⁺] a gap in the data or a window the caller gives. The contrast is affine in the coefficients, so its mean and spread follow the fit's. On a surface it is a spline along the other axis ([item 4](#what-the-product-structure-changes)). The steepest-slope readout above finds where to place the interval. At degree 1 each knot is a slope change, which is the quantity the source's triceps tests address by plug-in.
- **The topological summary** is the curve's 0-dimensional persistence diagram, exact from the candidate set. Prominence is persistence under the elder rule, up to the boundary convention of O1, and `Stability.lean` already pushes a sup-norm band forward to it.

**Shoulders and the fold.** A shoulder is a local minimum of |f′| at a nonzero value: a root of f″ where f′ keeps its sign. On a cubic span with f′(u) = Au² + Bu + C and discriminant Δ = B² − 4AC, taken where the inflection u* = −B/(2A) lies inside the span:
- f′(u*) = −Δ/(4A), the shoulder's residual slope;
- for Δ > 0 a maximum and a minimum straddle the inflection, separated by √Δ/|A|, with height difference Δ^(3/2)/(6A²);
- for Δ < 0 there is no critical pair, and |Δ/(4A)| measures how far the span is from having one.

So one closed-form scalar per span orders a strong peak-and-valley pair, a marginal pair, a shoulder and a plain monotone stretch. Its zero set is the fold in MP-3's catastrophe set ("a critical pair annihilates: the per-span quadratic discriminant crosses 0"). A shoulder and a marginal peak are the two sides of that fold. The newborn pair's prominence is the height difference above, which starts at zero, so a positive prominence gate is passed beyond the fold, where Δ^(3/2)/(6A²) reaches the gate. One feature then has two posterior probabilities: that the pair exists (Δ > 0), and that its peak is significant (the gate is passed). The fold moves the raw count and leaves the gated count alone. In general, where a pair straddles a knot, the definition goes through the derivative spline and not the per-span discriminant.

**On a surface the fold becomes a point.** In a family f(T, θ), a ridge is born or ends where ∂_T f = 0 and ∂²_T f = 0 together: the parameter value at which a shoulder becomes a peak. On a bicubic cell ∂_T f is a quadratic in the span coordinate whose coefficients A(θ), B(θ) and C(θ) are cubics in θ. So the ridge branches are the quadratic formula in θ, and the roots of Δ(θ) = B(θ)² − 4A(θ)C(θ), one polynomial of degree at most 6, are the candidate folds.
- *A root is a fold where Δ changes sign,* with A ≠ 0 and the double root u* = −B/(2A) inside the span. A pair of branches then exists on the side where Δ > 0 and on no other. At the double root Δ′ = −4A·∂_θ∂_T f, so a simple root of Δ is the transversal fold, the generic case.
- *A root of even order is no birth.* ∂_T f = (T − ½)² − (θ − ½)² has Δ = 4(θ − ½)², which vanishes at θ = ½, and it has two stationary points on both sides. The branches cross there.
- *A cell's branch count also changes with no fold,* when a root passes through the span's end into the next span or out of the box. A ridge's ends are its folds and its exits from the box.

The root finder behind `SplineExtrema`'s general-degree path covers degree 6, so ridge births and ends are a Tier 1 readout.
