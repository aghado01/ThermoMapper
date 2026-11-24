# Stopping conditions for SPC × BARS under dyadic refinement — a theory primer

Date: 2026-10-24. Status: a briefing primer for a separate exploration thread. §1–§12 record no decisions; round 2
(§13, 2026-10-30/31) records the user's, each marked and dated. The engine-side stopping strategy (OQ7, OQ8) stays
parked until the SPC readout design is complete (bass-preparation-brief.md, "Parked decisions").

**Sources.** The primer consolidates three discussions and adds one synthesis of its own (§5.3):
- [opus-ESS-bars-spc-etc.md](discussions/opus-ESS-bars-spc-etc.md): the dyadic scheme, the two regimes, and the
  unsampled-feature problem;
- [opus-fisher-zeros-thermo-lengths.md](../../lean/Protolemmata/opus-fisher-zeros-thermo-lengths.md): feature
  concentration, conformal Bayes, Fisher zeros, thermodynamic length, and the a priori point counts;
- [argon-fisher-notes.md](../../lean/Protolemmata/argon-fisher-notes.md): a gate-by-gate stopping protocol and a
  critique of the note above.

Each claim carries its status:
- **checked here:** verified while writing this primer;
- **derived, unverified:** derived in conversation, not yet checked;
- **disputed:** the sources disagree;
- **withdrawn:** retracted in the sources.

---

## 1. The setting

**Two regimes doing unrelated jobs** (from the dyadic-scheme discussion):
- **Regime A, location.** Swendsen–Wang runs on a uniform, nested temperature grid. BARS is refitted on the union of
  every point sampled so far. Its job is the joint posterior over the whole thermal curve, cheaply, to find the
  regions of interest.
- **Regime B, accuracy.** Dense, expensive SW at those regions, with richer observables. Clustering happens only here.
- **"Densify" means different things.** In A it is grid refinement; in B, replica and equilibration depth. An argument
  that slides between the two is wrong wherever it lands.

**The dyadic schedule.**
- The bracket is normalized to [0, 1]. §3 argues the normalization should be in ln T.
- It starts at S₀ = {0, 1}. Each volley adds the complementary midpoints, and BARS refits on the union Uᵣ: never
  composing earlier fits, and never discarding a point.
- With N independent replicates per point, the spacing after v volleys is h_v = 2^(−v), uniform at every volley.
- **Why refitting on the superset matters.** Successive fits are directly comparable, with no compounded
  approximation error, and early knot configurations don't constrain later ones. So agreement across volleys is a real
  convergence signal, not a fit agreeing with itself.

**The bracket** is expansion-only on a log axis, keeps and remaps every prior observation, and extrapolates nothing.
That forecloses the degenerate direction of narrowing until everything looks resolved.

**Replicates** give the observation variance per point empirically and without a model. That is the natural input to
BARS's per-point weights.
- **The caveat:** replicates measure precision, not accuracy.
- **Why it is mostly moot here:** SW is the standard cure for critical slowing down, so its residual bias is small and
  measured rather than modelled.

**The closed-form readout is what licenses the sparse grid.** Peak and span locations are read analytically from each
posterior draw, from knots, endpoints and derivative roots. So feature location is limited by the posterior, not by
the grid spacing.

---

## 2. What a stop has to certify

**The core problem.** A feature that falls entirely between grid points is invisible to every internal diagnostic:
- the neighbouring points read as baseline;
- BARS fits a smooth curve through them, with no knots and no span to flag;
- the posterior is confidently featureless.

Dyadic refinement finds the feature eventually, since h halves each volley. But **the stopping rule may fire first,
because everything visible looks fine.** No criterion computed from the samples alone can close this gap.

**So a stop certifies "no features narrower than w_min",** not "no unresolved features." That claim is honest,
falsifiable, and calibrated by measurement.

**The pieces that compose** (the Fisher-zeros note):
- **Concentration** of the features that define regions of interest, computed per draw as the readout already does:
  - P(K = k̂) ≥ 1 − α for the significant-peak count;
  - each peak location's credible width below the window the dense phase will sample;
  - the same for the span endpoints.
- **Resolution**, the clause above: h_v small against w_min, so each span contains several grid points.
- **Calibration**, by conformal Bayes (Fong & Holmes 2021): full conformal intervals from the existing posterior draws,
  by importance-weighting each draw with the left-out point. That needs exactly the per-draw pointwise log densities
  that `BarsEnsemble.PointwiseLogDensity` now provides (OQ17, built 2026-10-24).
  - **What it gives:** a check that the posterior's confidence is calibrated, not a stopping criterion.
  - **Its limit:** it covers χ at a temperature, not derived features such as peak locations.
- **The learning curve** across volleys, as a report and not as the criterion: concentration needn't be monotone, since a
  later volley can reveal a second peak.

**Two knobs, one symptom** (the dyadic-scheme discussion). A wide posterior has two causes with opposite remedies:
- the grid is too coarse;
- the runs at existing points are too short.

Replicate spread separates them. Large spread at measured points means the measurements are inadequate; small spread
with a wide posterior between points means the grid is.

---

## 3. Thread I — a priori resolution from the graph: the discovery count

Status: **derived, unverified** (the Fisher-zeros note), except where marked.

**The giant-spin switch.** Treat a cluster as one rigid spin, switching between two states with energy gap ΔE and
entropy gap ΔS = ln g, where g is the ratio of state counts. Then:
- **The switch temperature:** T* = ΔE/ΔS.
- **Its 25–75% width:** 2 ln 3/ΔE in β, which is about 2.2/ΔS in ln T whatever ΔE is. **Checked here.**
- **The nearest Fisher zero:** Im β₁ = π/ΔE, at the zeros of 1 + g e^(−βΔE). **Checked here.**
- **Its thermodynamic length.** With p the high-state probability, σ_E dβ = −dp/√(p(1−p)), so traversing p from p₁ to p₂
  costs 2(arcsin√p₂ − arcsin√p₁), whatever ΔE and ΔS. **Checked here, with a correction to the source note.**
  - **The note's "exactly π"** is the whole real β-line, p from 0 to 1, which includes negative temperatures.
  - **At physical temperatures** p runs from 0 (cold) to g/(1+g) (T → ∞). The full length is 2 arcsin√(g/(1+g)): 2.69 at
    g = q − 1 = 19, approaching π as g grows.

**SPC's two kinds of feature:**
- **A split** (A ∪ B breaks into A and B; J_AB is the total coupling between them) has ΔS = ln(q − 1). So its
  T* = J_AB/ln(q − 1), and its width in ln T is about **w_q = 2.2/ln(q − 1)**, roughly 0.75 at q = 20, whatever the
  cluster sizes.
  - No bump in χ can be narrower than w_q.
  - A cluster that lives less than about w_q in ln T shows up as a shoulder, not a bump.
- **A melt** (a cluster of n_c spins going free) has ΔS ≈ (n_c − 1) ln q, so it is sharp. But it is a step at the
  plateau's hot edge, and a coarse grid can only narrow a step down to one interval; it can't lose it.

**The count.**
- **The narrowest feature.** w_min = min over significant clusters of max(lifetime, w_q). A lifetime is
  ln(T_breakup/T_separation), read from PKWang's closed-form ladder (`PKWang.EstimateBracket` already uses that
  ladder's ends to set the window). In ln T, the constants that are hard to pin down cancel: ln 2 against ln(q − 1),
  the 1/K̂ gauge, and multiplicative mean-field shifts.
- **The sampling constant is geometric.** Spacing h ≤ w/2 guarantees at least two samples above half-maximum on any bump
  of half-max width w.
- **On a grid evenly spaced in ln T** over a window of E e-folds:
  n_min = 1 + ⌈2E/w_min⌉ ≤ 1 + ⌈2E·ln(q − 1)/2.2⌉.
  That is 14 points for E = 4.6 (a 100× window) at q = 20, for any graph.
- **Under the dyadic schedule** from S₀ = {0, 1}, the floor is v* = ⌈log₂(2E/w_min)⌉ volleys, which is v* = 4
  (17 points) for that case.
- **Evenly spaced in T instead,** the cold end forces about 260 points for the same window. So normalize ln T, and take
  geometric midpoints.

**Idealizations to pressure-test:**
- **Clusters aren't rigid.** Real clusters peel apart gradually. That widens features, so the count stays an upper bound.
- **k-way simultaneous splits** have ΔS = (k − 1) ln(q − 1), so they are k − 1 times narrower.
- **Mean-field shifts don't fully cancel.** They cancel in lifetimes, but not in the window E, so pad E.
- **A size floor for "significant" clusters is required.** Without one, the weakest cut isolates one loose point and E
  blows up.

---

## 4. Thread II — analyticity and the dense count

Status: **derived, unverified** (the Fisher-zeros note); its operational use is **disputed** (the argon notes).

- **Why the curve is smooth.** For N spins, Z(β) is a finite sum of exponentials, so its zeros (Fisher 1965) lie off the
  real axis. χ is analytic in a strip whose half-width is set by the nearest zero, Im β₁.
- **The spacing.** Cauchy estimates bound every derivative there, roughly |χ⁽ⁿ⁾| ≲ n!·M/(Im β₁)ⁿ. Fed into the cubic
  spline's h⁴ error bound, the spacing for accuracy ε is h ≈ a·(16ε/5)^(1/4), with a the strip width.
- **The dense count.** For a melt, a ≈ π/((n_c − 1) ln q) in ln T. A 200-spin cluster at ε = 1% then needs about 2,000
  points across the window, but only near the melt's edges. That is regime B's job.
- **Finite-size scaling.** Im β₁ ~ L^(−1/ν) on lattices (Itzykson, Pearson & Zuber 1983). Data graphs have no known
  exponents, which is an argument for estimating from data rather than prescribing from theory.

**The dispute** (argon notes):
- **The claim:** Im β₁ can't be estimated from real-axis Monte Carlo before the peak is already resolved, since it needs
  analytic continuation. And χ⁽⁴⁾ is a sixth-order cross-cumulant, too noisy to estimate in practice.
- **The response here:** both points hold for estimating a from sampled data. Neither touches Thread I's a priori route,
  which takes switch widths from the graph alone, before any sampling. The Fisher-zero bound remains the explanation of
  why refinement converges, and the dense count's order of magnitude.

---

## 5. Thread III — information geometry: lengths and divergences

**5.1 Thermodynamic length** (Salamon & Berry 1983; Crooks 2007).
- The Gibbs family's Fisher information in β is Var(E), so ds = σ_E dβ.
- The length L = ∫σ_E dβ counts statistically distinguishable temperatures along the path.
- **In practice:** neighbouring temperatures need overlapping energy histograms, Δβ ≲ c/σ_E. That is the replica
  exchange and Ferrenberg–Swendsen reweighting condition.
- **The count it implies** grows like √N, because it promises the whole ensemble at every temperature. So it is the
  wrong count for discovery (Thread I), and the right tool for placing regime B's points.

**5.2 The Jeffreys divergence across an interval** (argon notes; the identity is standard, **checked here**).
- For the Gibbs family, KL(P_{β₁} ‖ P_{β₂}) + KL(P_{β₂} ‖ P_{β₁}) = (β₂ − β₁)(⟨E⟩_{β₁} − ⟨E⟩_{β₂}) =: D_J. It needs only
  the endpoints' mean energies, which every SW run gives with replicate error bars.
- **The argon notes' gate:** D_J ≤ c_J² with c_J ∈ [1, 2], plus a quadrature-closure ratio for curvature.
- **Their bounded-excursion form:** since d⟨A⟩/dβ = −Cov(A, E), Cauchy–Schwarz gives
  |Δ⟨A⟩| ≤ √(∫Var(A) dβ) · √(Δ⟨E⟩).
- **The gap in that form:** as written it needs ∫Var(A) across the unsampled gap, which is circular. 5.3 closes the gap
  for bounded observables.

**5.3 A synthesis: an endpoint-only certificate against hidden switches** (new here). Status: the inequalities are
**checked here**; the corollary rests on one approximation, flagged below.

1. **Length is bounded by the divergence.** Cauchy–Schwarz on L = ∫σ_E dβ over [β₁, β₂]:
   L² ≤ (β₂ − β₁)·∫σ_E² dβ = (β₂ − β₁)(⟨E⟩_{β₁} − ⟨E⟩_{β₂}) = D_J.
   Equality holds exactly when σ_E is constant across the interval.
2. **The excursion of any bounded mean is bounded.** For an observable A with values in [a, b], Var(A) ≤ (b − a)²/4.
   Applying the argon inequality on every sub-interval [β₁, β], whose two factors are monotone in β, gives
   sup over β ∈ [β₁, β₂] of |⟨A⟩_β − ⟨A⟩_{β₁}| ≤ ((b − a)/2)·√D_J.
   Nothing unsampled enters.
3. **The corollary.** A switch is hidden in an interval when both endpoints sit on its plateaus: p ≤ θ at one end and
   p ≥ 1 − θ at the other, so neither endpoint sees it. Across the interval the switch then traverses at least
   ℓ(θ) = 2(arcsin√(1 − θ) − arcsin√θ) of length (§3). So L ≥ ℓ(θ), and therefore D_J ≥ ℓ(θ)².
   - **The values:** ℓ(0.05)² ≈ 5.0, ℓ(0.10)² ≈ 3.4, and ℓ(0.25)² = (π/3)² ≈ 1.1.
   - **The approximation:** L ≥ ℓ(θ) assumes the system's Var(E) is at least the switching cluster's own. That holds
     exactly when the cluster's energy is uncorrelated with the rest, which is the giant-spin picture's assumption. For
     coupled clusters it needs checking.
   - **The certificate:** an interval with D_J < ℓ(θ)² cannot hide a rigid switch traversed beyond its θ-plateaus. A
     switch that isn't hidden shows at the endpoints, as a difference in the switching probability.

**What it gives.** A feature-free, per-interval certificate, from endpoint mean energies only. It complements Thread I's
a priori count, since one is computed after sampling and the other before. It places the argon gate (D_J ≤ c_J² ≤ 4):
that gate excludes a switch hidden beyond its 5% plateaus (5.0), but not one hidden beyond its 10% plateaus (3.4).

**What it doesn't give.** A bound on χ's excursion directly. χ is a variance, so the route is through bounded means such
as ⟨m⟩ and ⟨m²⟩, with a factor of N/T that makes it loose for large N. Normalized observables (cluster fractions, label
entropy) suit it better.

---

## 6. Thread IV — sequential evidence across volleys

- **Each volley's midpoints are a free holdout** (argon notes). The new midpoints are space-filling and out of sample for
  the previous fit. Standardized surprises z = (χ̄_SW − χ̂_{v−1})/s_{v−1} at the midpoints test the previous fit's
  predictive band:
  - **under-resolved,** surprises are large wherever a new point lands on an unresolved feature;
  - **resolved,** they behave like N(0, 1).
- **The argon rule:** wait for two consecutive quiet volleys, to reduce quarter-point aliasing.
- **Why that rule needs care** (a suggestion of this primer):
  - **It is an optional-stopping decision** over an unbounded sequence of volleys. Fixed z-thresholds lose their error
    rate under optional stopping.
  - **A fix with a guarantee:** anytime-valid tests (e-processes, test martingales; Ramdas, Grünwald, Vovk & Shafer 2023)
    keep the error rate whenever the rule fires.
  - **What remains open:** whether an e-process over midpoint surprises has useful power here.
- **The aliasing limit is unchanged.** No surprise statistic sees a feature that no point has touched. Thread I's floor,
  or 5.3's certificate, is what bounds that risk.

---

## 7. Claims register

| # | Claim | Source | Status | How to settle |
|---|---|---|---|---|
| C1 | A switch's width is 2 ln 3/ΔE in β, about 2.2/ΔS in ln T | Fisher-zeros note | Checked here | Lean (L2) |
| C2 | Its nearest Fisher zero is at Im β₁ = π/ΔE | Fisher-zeros note | Checked here | Lean (L2) |
| C3 | Its thermodynamic length is π for any ΔE and ΔS | Fisher-zeros note | Corrected here: π over the whole β-line; 2(arcsin√p₂ − arcsin√p₁) for a traversal, 2.69 for the physical range at q = 20 | Lean (L2) |
| C4 | A split's width is w_q = 2.2/ln(q − 1), independent of cluster size | Fisher-zeros note | Partly refuted by E1 (§12.9): FkReduced respects it; variance observables at melts and at the toy's background-mediated split run 3–9× narrower | done (E1) |
| C5 | n_min ≤ 1 + ⌈2E·ln(q − 1)/2.2⌉ on a grid evenly spaced in ln T | Fisher-zeros note | Partly checked (§12.9–12.10): the width floor fails for variance observables (E1); BARS registers bumps at 0.6–2.1 points per FWHM, under the geometric 2 (E4) | E3 |
| C6 | The dense spacing is h ≈ a·(16ε/5)^(1/4) | Fisher-zeros note | Derived, unverified | Numeric, on a known analytic curve |
| C7 | Im β₁ can't be estimated before the peak is resolved | Argon notes | Disputed in scope (§4); partly reopened (§13.5): a grid point inside a first-order switch gives its width, and the zero, from the energy histogram's latent heat | Literature on zeros from Monte Carlo data |
| C8 | D_J is the symmetrized KL divergence between endpoint Gibbs measures | Argon notes | Checked here (standard) | Lean (L1) |
| C9 | L² ≤ D_J | This primer | Checked here | Lean (L1) |
| C10 | A bounded mean's excursion is at most ((b − a)/2)√D_J | This primer | Checked here; tightened in §12.2 (C15) | Lean (L1) |
| C11 | A rigid switch hidden beyond its θ-plateaus forces D_J ≥ ℓ(θ)² | This primer | Checked here, unconditional (§12.1): holds for coupled clusters; θ-plateaus restated against (q − 1)/q | Lean (L1); E2 on toys |
| C12 | Two quiet volleys reduce aliasing | Argon notes | Heuristic, tested (§12.11, §12.14): on the n₀ = 10 schedule it stops once before a bump registers (iris's minor melt); retired with the volley-sequential rule (§13.3) | none needed |
| C13 | The global grid's union is non-uniform after refinement | Early dyadic discussion | Withdrawn (the union stays uniform) | none needed |
| C14 | Critical slowing down makes regime-A noise heteroscedastic | Early dyadic discussion | Withdrawn (SW suppresses it; replicates measure the rest); its premise reopened in part (§13.6, §13.14): at q = 20 replicas can stick at transitions | none needed |
| C15 | A [0, 1] observable's Fisher angle moves at most L ≤ √D_J, so its excursion is at most (b − a)·sin(min(√D_J, π)/2), sharply | §12.1–12.2 | Checked here (proof; enumeration) | Lean (L1) |
| C16 | D_J is blind to size; its false-alarm floor is about 2.8ρ(Δ ln T)² at q = 20 | §12.3 | Confirmed by E2 (§12.9): D_J scales with N, and reaches 127 on intervals with no cluster change | done (E2) |
| C17 | Pair connectivities, so S₂, are monotone in β; ΔS₂ bounds every merge inside an interval | Argon notes (seed); §12.4 | Checked here (Grimmett 3.21; enumeration; parity dump; all 64 steps of the extended run) | Lean (L4) |
| C18 | Superadditive cluster functionals are monotone; F_n counts significant merges | §12.4 | Checked here (proof; enumeration) | Lean (L4) |
| C19 | S₂ at the bracket ends bounds the merge mass outside the bracket | §12.5 | Checked here (a corollary of C17); usefulness open | E5, against the graph's components |
| C20 | S₂ bounds FkReduced: inside an interval, sup \|Δχ_red\| ≤ N·ΔS₂ | §12.7 | Checked here (proof; enumeration) | Lean (L4) |
| C21 | No monotone cluster functional ignores shedding: merge(n, n) ≤ n·max join(a) over a ∈ [n, 2n) | §12.7 | Checked here (proof) | none needed |
| C22 | The toy dump's bracket clips its cold edge | User observation; §12.7 | Checked here (§12.8), and confirmed by the extended run (§12.9): the cold side of the stripe split lies below the old T_lo; not components. Cause corrected (§13.14, C44): the anchor is miscomputed, and the corrected T_lo is 0.0045 | done |
| C23 | A spanning tree's S₂ is a closed-form lower bound on S₂(T) | §12.8 | Checked here (comparison inequality; all 48 grid points on both datasets) | Lean (L4) |
| C24 | A split through a sparse bridging population frees those spins too, so it is sharper than a bare split, towards a melt | §12.9 | Derived from E1, unverified | Toys that vary the bridge density |
| C25 | Per-interval ΔS₂ tests lose power at fine volleys; a test that descends the dyadic tree keeps it | §12.9, §12.14, §12.17 | Designed (§12.17: hereditary quiet, α spent over levels, narrowest-over-threshold localization); no quiet certification contradicted by an independent sweep | More datasets; replicate allocation for indeterminate blocks |
| C26 | BARS registers a bump at about one point per FWHM, roughly placed; its prominence gate, not the grid, drops weak bumps | §12.10, §12.14 | Observed (E4 on both schedules, equal weights): 0.2–2.4 points per FWHM, the low end from lucky lattice phases | E3; weighted fits |
| C27 | Registration depends on the lattice's phase as well as its density, so a minimum should plan on the worst phase | §12.14 | Observed (n₀ = 2 against n₀ = 10 lattices) | Shifted lattices at fixed n₀ |
| C28 | From about 145 points the default BARS fits sit at the replicate noise floor, so tighter fits need replicates, not settings | §12.18 | Observed (against an independent sweep) | More replicates on one curve |
| C29 | Replicate weights through the robust-weight seam over-shrink, because the unweighted g-prior borrows the weighted σ² | §12.18 | Observed harm; mechanism a hypothesis. §13.9 refines it: a measured-variance model, y ~ N(f, φs²) with the weighted unit-information prior, against the robust model's unweighted one; untested | A weighted entry point with its own prior scale |
| C30 | Two rigid blocks joined by total coupling C split, under BWD's rule, at T = C/ln(q + 1), so a graph's stages can be read off its cuts before sampling | §12.27 | Observed: exact to a grid step on a tree of blocks (BlattHierarchy, Cauchy K = 5); 0.5–1 e-fold cold where blocks form loops | Random-cluster connectivity on the block graph instead of the pairwise rule |
| C31 | One KNN graph shows one hierarchy level per K: K selects by cluster mass, the bandwidth grows with K, and the finer gaps fill with edges | §12.27 | Predicted by C30 across K = 5–320; SW-checked at K = 5 and 10 | SW at K = 40–320 |
| C32 | A union of KNN scales weighted (a_min/a_s)², a discrete Gaussian scale mixture, puts every level of a hierarchy into one T-stack | §12.27 | Observed on BlattHierarchy; equal weights flood; `HierarchyEom` mixes levels on it | Other spreads and real data; a resolver that reads levels |
| C33 | On hierarchical data a range-relative bump gate sees only each curve's largest feature; the smaller levels are steps and shoulders | §12.28 | Observed (BlattHierarchy, both graphs) | Scale-relative prominence, or a split-rate channel from each volley's own points |
| C34 | The compiler drops MST repair edges whose coupling underflows, so Gaussian graphs come out disconnected across wide gaps, and a stage that begins at the grid's cold end then measures the grid | §12.27, §12.29 | Observed (edge counts against Cauchy; S₂ at the cold end) | Find where the edges are dropped; keep repair edges at a floor coupling, or report components |
| C35 | For a function f of the FK bonds (S₂, FkReduced, c_max), −Cov(f, H) with the spin energy is not the β-slope; the slope is Cov(f, Σ_e J_e ω_e/p_e) | §13.2 | Checked here (derivation; one edge: J(1 − 1/q)φ(1 − φ) against Jφ(1 − φ)/p) | Enumeration on small graphs |
| C36 | (⟨Σ c ln c⟩ at the cold end − at the hot end)/N is the expected variation of information between the endpoint partitions | §13.5 | Derived here (C17's monotone coupling; entropy of nested partitions); unverified numerically | Enumeration, as for C18 |
| C37 | Cross-replica products estimate τ_e² without bias; Σ_e τ_e and Σ_e τ_e² are monotone in β, the pair indecision Σ_e τ_e(1 − τ_e) is not | §13.6 | Derived here (independence; C17) | none needed |
| C38 | BWD's θ-partition at any T inside an interval lies between the endpoint partitions, in expectation | §13.6 | Derived here (C17); noise near θ breaks nesting in the data | E9 |
| C39 | Under nested uniform refinement, an active parent's split ratio is near ½ when its event is resolved and near 0 or 1 when the event is narrower than the grid | §13.5 | Derived here (ρ = ½ − r₁H/(8r₀) for a locally linear split rate); unverified | E8 |
| C40 | A threshold set by replica noise makes "quiet" depend on the budget; certifying an absence needs a margin, the scale of interest | §13.7 | Argued here | none needed |
| C41 | An interval is resolved when the trapezoid of its endpoint slopes matches its exact increment (ΔS₂, or Δ⟨E⟩ for energy), within error; the mismatch shrinks like h² | §13.5 | Derived here (exact integral; trapezoid error); on energy, observed across E20's panel at q = 5 and 20 (§13.20) | E7 |
| C42 | A replica stuck in one basin mixes well inside it, so no single-chain diagnostic or ESS weighting reveals it; only comparison across replicas does | §13.6 | Standard (the reason R̂ exists) | E10 |
| C43 | For q ≥ 1, Bernoulli(p̃) ≤ Potts(q) ≤ Bernoulli(p) in the random-cluster order, p̃ = p/(p + q(1 − p)), so every increasing functional (S₂, F_n, τ_e) lies between two independent-bond percolations | §13.13 | Checked against Grimmett (2006), Theorem 3.21: (3.22) with q₂ = 1 gives the upper side, (3.23) with q₂ = 1 the lower; edge-dependent p_e per §11.4 (11.28); consistent with C23 (lower side, on a tree) and C30 (one edge's crossing) | E14 |
| C44 | The bracket's anchor is e^(−⟨d²⟩/2a²)/(4 ln(1 + √q)), and the code has ln(1 + √q) in the numerator: 0.258 where the formula gives 0.089 at q = 20, and it rises with q | §13.14 | Checked here (BWD 1997 eq. 4.2; (3.22) forbids a rise with q; measured melts 0.10–0.117) | Fixed 2026-11-01; multipliers stand (§13.14) |
| C45 | A dense cluster's melt sits at T = s/(d·K_d(q)), K_d(q) = ln[(q − 2)/((q − 1)^(1 − 2/d) − 1)], tending to s/λ_c with λ_c = 2((q − 1)/(q − 2))ln(q − 1); d·K_d is 6.22–7.14 at q = 20 | §13.14 | Closed forms checked here (free-energy crossing, Maxwell equality); against round 1's numbers about 1.2× cold, arithmetic only | E15 |
| C46 | For q > 2 the disordered phase is metastable well below the melt (1.17 e-folds at q = 20, complete graph), and every replica starts disordered, so R̂ can miss a shared metastable phase | §13.14 | Derived here (Lemma 10.11; on a Bethe lattice, 0.44–0.68 e-folds at d = 5–10); no sign at round 1's sizes or at q = 20 on E20's panel; measured at q = 100 (§13.20, C62) | E16 |
| C47 | For signed couplings at q = 2, \|⟨σ_xσ_y⟩_J\| ≤ φ_{\|J\|,2}(x ↔ y) ≤ Bernoulli(p(\|J\|))(x ↔ y): a hot-side envelope survives, while monotonicity in β does not | §13.14 | Checked against Grimmett (Proposition 11.38, (11.44), Theorem 11.40); Potts form open | The Potts analogue |
| C48 | One process of edge thresholds has, at every T at once, the law φ_{p(T),q}: each draw is a dendrogram in T, and ΔS₂ ≥ 0 per draw | §13.14 | Update rule derived here for edge-dependent couplings (Grimmett §8.6's construction; its displays are missing from the copy); mixing and cost unknown | E17 |
| C49 | `LineagePersistence` on iris at k = 5 reads the published first stage and not the species: no selected lineage mixes setosa with the others in 60 of 60 runs, while the species-level reading passes 3 of 12 seeds at the parity budget and 0 of 12 at 8 × (1000, 2000) | §13.14 | Observed (12 seeds × 5 bracket and budget settings); agrees with §12.22. Weakened (§13.17, C58): on this graph setosa hangs from one repair edge, so "no lineage mixes" can't fail, and "not the species" is a k = 5, Gaussian reading | A resolver that reads levels; lifetimes in ln T; the representative's choice |
| C50 | Z_{p,q} = φ_{p,1}(q^k): the family is exponential in ln q with conjugate k, so ln Z(T, q) = ∫₀^(ln q) ⟨k⟩ d ln q′, with an exact reference rung at q = 1 for every T | §13.14 | Grimmett (3.59), and §10.8; the closure unbuilt | E18 |
| C51 | The mean-field first-order line ends at q = 2, so a path through q = 2 joins q = 20's two phases without a jump | §13.14 | Derived from §10.2 (lattices end the line higher, (4.64), and q = 2 stays on the continuous side); unverified on graphs; literature unchecked | E18 |
| C52 | A cut F changes ln Z by at most \|F\| ln q nats at q ≥ 1, so a thin cut can move a block's melt by at most about \|F\| ln q/(2.65·n) e-folds at q = 20 | §13.14 | The bound is Grimmett's Theorem 3.63; the shift is an estimate on the mean-field slope | E15 |
| C53 | At the melt the mean-field free-energy barrier is 0.168 nats per spin at q = 20 (0.015 at q = 5, 0.489 at q = 100), so a homogeneous cluster of about 50 points could stick within a parity budget | §13.14 | Computed here; a barrier in the stationary law, not in SW's dynamics; heterogeneity should lower it. Corrected by the third pass: on data of intrinsic dimension d the cost goes with the surface, n^((d − 1)/d), not n (Grimmett Theorem 5.108), so this holds only for a dense, nearly complete cluster | E16 |
| C54 | In a block's ordered bulk a shed fragment of n points is exponentially rare, exp(−γ·n^((d − 1)/d)), so shedding is dust and a size floor can be modest; C21's worst case isn't the typical one | §13.14 | Lattice result (Grimmett Theorem 5.104, Conjecture 5.101); matches the toy's cold edge (§12.9); on data graphs an analogy | The exact histogram across a plateau |
| C55 | Theorem 9.35's literal form fails at q ≥ 3: Q(x ↔ y in the union of two sourceless Z_q currents) exceeds τ², by (q − 1)^L on a path of L edges at weak coupling; Q ≥ τ² held in all 126 cases | §13.14 | Observed by exact enumeration (q = 2 exact in 42 of 42); leading-order ratio derived; the inequality unproven | A proof, or a counterexample |
| C56 | At any q ≥ 1, τ_xy² is the probability that x and y share a block of the meet of two independent FK draws, and equals (q⟨δ(ρ_x, ρ_y)⟩ − 1)/(q − 1) for the replicas' difference field ρ | §13.14 | Derived here (mixture convolution); checked by enumeration at q = 2 and 3 | E19 |
| C57 | `LineagePersistence`'s dependence on seed and grid comes from four separable defects: the representative, a score counted in levels, the ratio elbow and `GapThreshold`. With all four fixed, iris at K = 5 under a Gaussian reads its first stage on 12 of 12 seeds with ARI 1.000 between seeds at 8 × (1000, 2000) (a split one repair edge enforces there, §13.17; under a Cauchy at K = 10 that edge opens inside the grid and the resolver follows it, §13.16), and every density design returns the same partition. Which hierarchy level to report stays a modelling choice: the longest-lived reading depends on the grid's extent and on the graph, and a slice at T* holds across extent but is in one graph's units | §13.15, §13.16 | Observed (150 sweeps over 5 graphs, twice: resolver copy checked against the code on all of them; on the revised compiler the graphs are bit-identical bar five clamped bridges, and 134 sweeps byte-identical, §13.16); the defects hold on every graph probed over K and the coupling, the level, the share and T* are read on these graphs only. Built in `ad840ca` | Vary what the probe left fixed: the filter, repair, bandwidth rule, gauge, q and θ |
| C58 | Under `BwdParityTests`' recipe (g = 1/K̂, Gaussian at the mean edge length) mean node strength is s̄ = ⟨κ⟩ ≈ e^(−1/2) whatever the data or K, so T_ps's fit and the hot end's S₂·N are one fact about the recipe, not independent evidence. On that recipe iris's setosa joins the rest by one repair edge at k = 5–40, open with probability at most 0.012 at the grid's cold end, so that split is the graph's | §13.17 | Identity derived here; 0.603–0.643 and the bridge read from the built graphs; no SPC. E20's panel widens the range to 0.603–0.710 (§13.20) | E20, run |
| C59 | Across the filter, the repair, the bandwidth rule, `ScaleEdges`, the gauge, q and θ, `LineagePersistence`'s readings move with the graph, and its two provisional defaults don't: the midpoint beats the largest level in 1 of 133 cells, where neither passes, and no share beats 0.10 under the rule written first. The filter decides Landsat, the MAD bandwidth moves every dataset toward finer stages, and θ = 0.5 isn't q-free: δ̄ between two frozen blocks crosses θ at T = J/ln(θ(q − 1)/(1 − θ)), which moves faster with q than T_fs does, and θ = 0.6 restores Landsat at q = 5 | §13.18 | Observed (63 graphs, 133 cells, 12 seeds, one pass, mostly at the low budget, one generator seed: exploration); the two-block T derived, and it brackets the bridge on 9 of 9 Cauchy arms | E20; `auto` under a narrow bandwidth; the REPL's window |
| C60 | `auto`'s edge-statistics top is 5·(median J/g)·s̄/ln q, so it scales with the kernel's median before the gauge and sits below the last melt on all 14 MAD graphs. A quantile of J doesn't repair it. The 90th percentile of strength over ln(1 + √q) holds the hot end on 63 of 63 with no gauge declared, and still fails the readings, because Landsat's reading follows where the T_fs window starts: a band 5–12 times wide, which T_fs misses when the lens's bottom cuts a stage's shoulder. The same lens loses iris's and the toy's cold structure. No candidate cleared the criteria | §13.19 | The identity derived and checked to 3·10⁻¹⁴ on 63 graphs. The rest observed (63 graphs at 6 seeds, 33 at 12 seeds, low budget, one pass: exploration); the scan of starts added after the candidates failed | A lens spanning the graph, read per χ stage (run, §13.21); T_fs at a lens's edge |
| C61 | On `BwdParityTests`' recipe across k = 5, 10, 20, two kernels and four datasets at q = 20, s̄/(4 ln(1 + √q)) places the C_v peak at 1.16–1.70 times itself and the hottest structure at 1.47–2.00, the same for either kernel, and 4·T_ps leaves S₂·N at 1.09–1.16. S₂'s half-fall T½ spans a factor of 13 and reads necks and levels rather than a melt; the lower percolation envelope brings that to 3.3 overall and 1.3–1.7 at a given k, with no SPC. T_ps's cold end isn't general: it leaves two of BlattHierarchy's three levels below it on every Cauchy graph | §13.20 | Observed (24 graphs and a control, one seed, 8 × (500, 1,000)); k, kernel and q varied, the rest of the recipe fixed | Off-recipe graphs; E21 |
| C62 | R̂ and energy closure catch different failures. At q = 100 with burn-in 500 the replicas are all still ordering through the recorded draws: R̂ sits near 1 at T_ps while closure is off by 4–15 times, flat in h, and S₂ breaches C43's lower envelope on Landsat. At burn-in 5,000 closure reads 0.87–1.06 and R̂ flags rise from 10–16 to 26–29 of 36 temperatures, because the replicas have settled into different long-lived states. At q ≤ 20 neither fires much, and burn-in 500 holds on the two largest k = 10 graphs | §13.20 | Observed (4 graphs traced, 6 re-measured); unplanned, chasing an anomaly | E16 |
| C63 | The stop rule as written (every parent quiet or ρ in [¼, ¾]) stops on 7–11 of 24 graphs and reverses on 5 of 7 and 6 of 10, because ρ carries no noise term. With a jackknife band over replicas S₂ stops on 23 of 24 at v2–v5, reverses on 2 of 17, and its interpolation error at the stop is at most 0.053. The stop's density moves by a factor of 8 with k and kernel | §13.20 | Observed; the band was written after seeing the strict rule fail, so it's exploration | E21 |
| C64 | A lens from the graph alone (top p90(s)/ln(1 + √q), bottom J_first/(4·ln(1 + q))) holds both ends on 62–63 of 63 graphs at 48–233 levels. T_fs on it gains the toy and passes none of Landsat's four narrow graphs. The hottest χ stage passes all four on 12 of 12, where one dataset is all the evidence. χ's stages don't reach BlattHierarchy's levels; confining the window does, and blind bands reach them as well as shelves. Under MAD and compiler defaults BlattHierarchy's reading becomes a per-branch mix of planted blocks. §13.18's rule flags `auto` against itself on 18 of 63, so no arm could meet the 60 asked | §13.21 | Observed (63 graphs at 12 seeds, low budget, one pass: exploration); constants fixed on the same graphs' curves; the control, the dataset-terms verdict and blind bands added after the results | A pass on data that fixed nothing; stages located by the partition |

---

## 8. Lean-worthy pieces

These are the elementary, load-bearing claims the rigor harness exists for, as candidates for protolemmata under
`lean/Protolemmata/`.

- **L1, the finite exponential-family certifier.** For a finite state space and P_β ∝ e^(−βE):
  - ∂_β⟨E⟩ = −Var(E);
  - ∂_β⟨A⟩ = −Cov(A, E), with |Cov| ≤ σ_A σ_E;
  - C8 to C10, by Cauchy–Schwarz.

  Finite sums and calculus in Mathlib; the argon notes call this the load-bearing theorem, and it is.
- **L2, the two-level switch.** C1 to C3. Closed forms on one explicit function, including the traversal length
  ∫dp/√(p(1 − p)) = 2(arcsin√p₂ − arcsin√p₁).
- **L3, the dense-count bound.** Cauchy estimates feeding a cubic spline error bound: C6 with explicit constants.
  Heavier, but Mathlib has Cauchy estimates.

---

## 9. Experiments that need no new engine work

- **E1. The narrowest bump.** In the existing dense χ(T) sweeps (the Domany parity battery and the BWD toy), measure
  the narrowest distinct bump in ln T and compare it with w_q ≈ 0.75 at q = 20 (C4).
- **E2. D_J against known switches.** On the same sweeps, compute D_J for every adjacent pair of a coarse dyadic
  subsample, and check that every interval hiding a known split has D_J ≥ ℓ(θ)² (C11). Also record how large D_J gets on
  featureless intervals, the certificate's false-alarm side.
- **E3. c_BARS.** Measure how many points per feature width BARS needs to register a bump: synthetic bumps of known
  width at known spacing and replicate counts, in the style of `BirthBenchmark`. This calibrates C5's sampling constant
  against BARS rather than geometry.
- **E4. The miss rate.** On BWD datasets with known feature inventories, measure the volley at which each feature is
  first registered, against its width. That turns the unsampled-feature risk into an operating curve, and tests C12.

---

## 10. Reading list

These are cited from memory; confirm the details before relying on them.
- **Partition-function zeros:** M. E. Fisher (1965), *The nature of critical points*; T. D. Lee & C. N. Yang (1952),
  Phys. Rev. 87.
- **Finite-size scaling of zeros:** C. Itzykson, R. B. Pearson & J.-B. Zuber (1983), Nucl. Phys. B 220; W. Janke &
  R. Kenna (2001), J. Stat. Phys. 102.
- **Thermodynamic length:** P. Salamon & R. S. Berry (1983), Phys. Rev. Lett. 51; G. E. Crooks (2007), Phys. Rev.
  Lett. 99.
- **Histogram reweighting:** A. M. Ferrenberg & R. H. Swendsen (1988, 1989), Phys. Rev. Lett. 61 and 63.
- **The sampler and the method:** R. H. Swendsen & J.-S. Wang (1987), Phys. Rev. Lett. 58; M. Blatt, S. Wiseman &
  E. Domany (1996), Phys. Rev. Lett. 76, and (1997), Neural Computation 9.
- **Conformal Bayes:** E. Fong & C. Holmes (2021), *Conformal Bayesian computation*, NeurIPS.
- **Anytime-valid inference:** A. Ramdas, P. Grünwald, V. Vovk & G. Shafer (2023), *Game-theoretic statistics and safe
  anytime-valid inference*, Statistical Science 38.

---

## 11. Open questions for the exploring thread

1. **Coupled clusters.** Does C11 survive them? The question is whether the system's energy variance is at least each
   cluster's, or what replaces that inequality.
2. **What should the certificate's observable be?** Energy (which D_J uses), or a normalized cluster observable, for
   which 5.3's excursion bound is tighter?
3. **A priori or a posteriori?** Should the a priori floor (Thread I) set the minimum number of volleys before any stop,
   with 5.3's certificate checked per interval after each volley? Or does one make the other redundant?
4. **Volley-to-volley evidence.** Is there an anytime-valid formulation (§6) with useful power, given the replicate
   noise?
5. **The bracket.** How do the window E and its padding interact with the expansion-only bracket loop? And does
   normalizing ln T change that loop's identifiability limit?
6. **What should regime B inherit** from regime A's final grid: the D_J map, the σ_E map, the regions' posterior widths?
   And should regime-B points ever feed back into the curve, which would need the per-point weights to pool
   observations of different provenance?

---

## 12. Findings, 2026-10-24 (exploration thread)

A first pass on §5.3. Nothing here is a decision; §12.5 lists what it changes in §11, for discussion.

**How it was checked.**
- **Exact enumeration on a 9-spin toy:** two 4-cliques (J = 1) joined by a weak cut (four edges of 0.15), plus a loose
  point (one edge of 0.03, so it detaches about 3 e-folds colder than the split). Spins are enumerated at q = 3, the
  random-cluster measure at q = 20. The script is a scratch file, not committed.
- **The Sep-16 parity profile dump,** `artifacts/parity-profiles.tsv`: the toy (N = 3200) and iris (k = 10), 48 log steps
  over [0.05, 4]·T_ps, so Δ ln T = 0.093. It carries the FK channels but not MeanEnergy.

### 12.1 C11 holds for coupled clusters (§11 Q1)

- **Where the assumption came from.** 5.3 compared the system's thermodynamic length with the switching cluster's own,
  which needs the cluster's energy uncorrelated with the rest. Comparing through an observable removes it.
- **The bound.** Take any observable A with values in [0, 1] and mean μ(β). Bhatia–Davis gives Var(A) ≤ μ(1 − μ), so
  |μ′| = |Cov(A, E)| ≤ √(μ(1 − μ))·σ_E. Integrating:
  2|arcsin√μ(β₂) − arcsin√μ(β₁)| ≤ L(β₁, β₂) ≤ √D_J.
  - The left side is the Fisher–Rao angle between Bernoulli(μ₁) and Bernoulli(μ₂).
  - So this is data processing for Fisher information: no coarse-graining of the Gibbs path is longer than the path.
- **The corollary, now unconditional.** For a split, take A = 1{A's and B's majority labels differ}, a function of the
  whole coupled system. Its traversal forces L ≥ ℓ whatever the coupling. **Checked here:** on the coupled cliques,
  three traversals give arcsine length ≤ L ≤ √D_J (1.03 ≤ 2.33 ≤ 3.01; 1.32 ≤ 3.26 ≤ 4.66; 0.43 ≤ 0.90 ≤ 0.97).
- **A correction to the plateaus.** For a split, that indicator's hot plateau is (q − 1)/q, not 1, so θ > 1/q.
  - At q = 20 the "5% plateaus" case is the T → ∞ limit, so ℓ(0.05)² ≈ 5.0 is never reached at finite T.
  - 5.3's placement of the argon gate should be read with θ ∈ (1/q, ½).

### 12.2 The sharp excursion bound (C10 tightened)

- **The bound.** From the arcsine form, for A with values in [a, b]:
  sup over β ∈ [β₁, β₂] of |⟨A⟩_β − ⟨A⟩_{β₁}| ≤ (b − a)·sin(min(L, π)/2) ≤ (b − a)·sin(min(√D_J, π)/2).
- **It is sharp.** The two-level switch traces a Fisher–Rao geodesic and attains the bound on its own indicator:
  sin(ℓ(θ)/2) = 1 − 2θ exactly.
- **It never exceeds the trivial bound** b − a, unlike C10's linear form.
- **Checked here:** 40 random observables × 300 random intervals, with worst ratios 0.75 (angle against L) and 0.61
  (excursion against the sine bound). The two-level length over β ∈ [0, 20] at g = 19 is 2.6902, matching C3's
  corrected closed form.

### 12.3 What D_J cannot do: it is blind to size

- **Every two-level event costs the same length** (C3), whatever the sizes on either side. A significant split and a
  loose point detaching both cost about 2.7 at q = 20.
  - Toy, in one-e-fold windows around each event, each about 2/3 traversed: D_J = 2.31 for the 4|4 split and 1.90 for
    the loose point.
- **So the false-alarm floor counts events, not mass.**
  - An event at T* releases a latent heat of about (1 − 1/q)·T*·ln(q − 1). An interval traversing events at density ρ
    per e-fold then has D_J ≈ (1 − 1/q)·ln(q − 1)·ρ·(Δ ln T)², about 2.8ρ(Δ ln T)² at q = 20.
  - On a graph with many loose points ρ is of order N/E, so a uniform gate D_J ≤ c² needs spacing of order c/√(2.8ρ).
    That is 5.1's √N count, reached from the event side.
  - **Derived, unverified at scale;** E2's false-alarm side measures it.
- **The θ-guarantee is vacuous for rigid splits after the first volleys.** At q = 20 a 10–90% traversal spans 1.93
  e-folds in ln T; the 25–75% width is 0.78, matching C1's linearized 0.75. Once h < 1.93, no rigid split can hide at
  θ = 0.1. The guarantee keeps its force for melts and k-way splits, which are narrower.
- **And D_J ≤ 4 passes intervals carrying most of a split.** The toy's split window passes at 2.31 with 2/3 of the
  traversal inside. That isn't a miss, since the split shows at the endpoints, but D_J can't tell it from background.
  Something else has to read it.

### 12.4 A monotone, size-weighted certificate

The seed is the argon notes' closing remark: the unsubtracted FK mean is monotone, and "acts as an anti-aliasing
certifier". The monotonicity chain itself is already written up in
[fable-potts-griffiths-lemmas.md](../../lean/Protolemmata/fable-potts-griffiths-lemmas.md) (Grimmett Thm 3.21 with the
Edwards–Sokal two-point identity).

- **The fact.** For ferromagnetic Potts (every J_e ≥ 0) with q ≥ 1 on a finite graph, every pair connectivity
  τ_ij(β) = φ_β(i ↔ j) is non-decreasing in β. That is the random-cluster comparison inequality, with the inhomogeneous
  p_e = 1 − e^(−βJ_e). The mean of every increasing bond functional is monotone the same way.
- **The observable is already recorded.** S₂ = ⟨Σ_k c_k²⟩/N² = (1/N²)·Σ_ij τ_ij is SusceptibilityFkCluster/N, the
  default χ (`SusceptibilityKind.FkCluster`).
- **The certificate.** Every τ_ij moves one way, so nothing inside an interval can exceed its endpoints. For disjoint
  vertex sets A and B, the pair-averaged connectivity change at any β in [β₁, β₂] satisfies
  Δτ̄_AB ≤ N²·ΔS₂/(2|A||B|). It needs endpoint means only: no Cauchy–Schwarz, no rigid clusters, no coupling
  assumption.
- **No event hides; an event can only be unlocalized.** An interval either carries a significant ΔS₂ or certifiably
  contains no significant merge. For this observable, §2's unsampled-feature problem becomes a localization problem.
- **The weighting is by size.** A merge of clusters of sizes a and b adds 2ab/N². Toy: ΔS₂ = 0.268 for the split against
  0.131 for the loose point (D_J: 2.31 against 1.90).
- **It weights by a product, not a minimum.** One point leaving a cluster of size a adds 2a/N², which beats a merge of
  two n-clusters once a > n².
  - **A size-floor-aware version.** Any superadditive g makes Σ_k g(c_k) increasing in the bonds. With g(c) = (c − n)₊,
    a merge of two clusters of size ≥ n adds exactly n, and one point joining adds 1.
  - So F_n = ⟨Σ_k (c_k − n)₊⟩/n counts significant merges, with shedding weighted 1/n. Toy (n = 3): 0.68 for the split
    against 0.22.
  - The SW kernel doesn't accumulate F_n today. It would be one more accumulator: engine work, parked with OQ7 and OQ8.
- **Checked here.**
  - Exact random-cluster enumeration at q = 20 over 601 temperatures: S₂, F₃, τ_AB and ⟨E⟩ are monotone throughout.
  - Real SW data, the parity dump: S₂ has no violations on the toy and two on iris, the larger 0.0025 (noise level).
- **A preview of the brackets:** ΔS₂ per interval, cold to hot, on stride subsamples of the 48-point grid (stride 16 is
  Δ ln T ≈ 1.49, stride 4 is 0.37):
  - toy: 0.460 0.180 0.000 at stride 16; 0.371 0.021 0.017 0.051 0.104 0.072 0.004 0 … at stride 4;
  - iris: 0.151 0.334 0.001 at stride 16; 0.018 0.020 0.034 0.078 0.099 0.195 0.035 0.005 0.001 0 … at stride 4.

### 12.5 What it changes in §11 (for discussion; nothing decided)

- **Q1** is answered: C11 holds for coupled clusters (12.1).
- **Q2:** the observable that suits a certificate is a monotone cluster functional, S₂ today or F_n with one
  accumulator. Energy is its size-blind cousin.
- **Q3:** with a monotone certificate an unflagged interval certifies itself, so a volley floor isn't needed for safety.
  Thread I's count becomes a budget prior. The stop would then certify that every flagged interval is narrower than the
  regime-B window, or resolved by the BARS readout.
- **Q4:** each interval's decision is a one-sided test on ΔS₂ against a floor such as 2n²/N², with replicate error bars.
  ΔS₂ telescopes over the dyadic tree: a parent's increment is the sum of its children's. How those tests compose across
  volleys is still open.
- **Q5:** the bracket gets an endpoint coverage check.
  - S₂(0) − S₂(T_lo), with S₂(0) = Σ n_comp²/N² over the graph's connected components, bounds the merge mass colder than
    the bracket. S₂(T_hi) − 1/N bounds what is hotter.
  - In the dump, both datasets sit at 1/N on the hot side. On the cold side the toy reads 0.640 and iris 0.493, and the
    toy's S₂ is still falling steeply at T_lo (0.17 in its first grid step).
  - Whether that is the graph's component floor or merges colder than the bracket is a direct check against the graph.

### 12.6 Experiments and Lean, refined

- **E1** runs on the dump as it is. Δ ln T = 0.093 is about 8 points per w_q, enough to measure the FWHM in ln T of the
  FkReduced and MagnetizationVariance bumps.
- **E2** needs the MeanEnergy channel, which every SweepProfile carries and the dump omits. Stride subsamples (16, 8, 4,
  2) of the 48-point grid are nested, so they stand in for volleys.
- **E5, new: the monotone certificate against known inventories** (toy: three stripes and residue; iris: setosa, then
  versicolor/virginica at stage 2). Score each stride's flagged intervals against the inventory, with ΔS₂'s noise floor
  taken from replicate spread.
- **L1 gains one lemma:** the Fisher-angle bound of 12.1 and 12.2 (Bhatia–Davis, then the arcsine substitution). It is
  elementary.
- **L4, new: monotone cluster functionals.**
  - A superadditive g makes Σ_k g(c_k) increasing under adding bonds: finite combinatorics.
  - Its mean is then monotone in β, either by the comparison inequality or by
    d/dβ φ(f) = Σ_e p_e′·Cov(f, ω_e)/(p_e(1 − p_e)) ≥ 0 under positive association.
  - It shares its one axiom with the potts-griffiths chain.

### 12.7 Continued: the toy's bracket, sufficiency, and weighting

- **The toy dump is suspect** (C22). The user saw the toy's cold edge still rising across several observables, and
  suspects the bracket, possibly through the graph compiler.
  - S₂ agrees that the edge is clipped. The toy's FK structure sits in the cold 1.5 e-folds of a 4.4 e-fold window:
    S₂ ≈ 1/N by T ≈ 0.1, both FkReduced peaks lie within 0.75 e-folds of T_lo, and S₂ falls 0.17 in the first grid step.
    Iris, by comparison, has its events mid-window.
  - Until the bracket is checked, the toy numbers in 12.4 and 12.5 are illustrations, not evidence.
- **Two explanations, and they separate.**
  - Either the couplings sit on a different scale from the one the q-only bracket assumes, which shifts every event
    cold, or the residue's weak edges let single points detach across the cold edge.
  - A clipped split is one large step in S₂; shedding is many small ones.
  - The per-edge cut temperatures T*_e = J_e/ln(q − 1) on the toy graph, read against [T_lo, T_hi], separate them
    without SW. So does the size histogram at T_lo: mostly singletons, or a second large cluster.
- **S₂ witnesses FkReduced** (C20).
  - Under a monotone coupling across an interval (Strassen, for the finite chain β₁ ≤ β ≤ β₂), clusters only merge.
  - The largest cluster's square then grows by at most 1.5 times Σc²'s growth. The worst case is the largest piece
    merging with an equal one.
  - So Σc² − c_max² moves within [−½, 1] times Σc²'s growth, and inside the interval sup |Δχ_red| ≤ N·ΔS₂.
  - FkCluster is S₂ itself. **Checked here:** enumeration on six random weighted graphs, worst ratio 0.44 against the
    bound 1.
- **The magnetization curves aren't witnessed this way.** N_max follows the colourings as well as the clusters. What it
  shows beyond S₂ is colour fluctuation, including the documented cold-edge artefact of weakly coupled spins: fluctuation
  without merging, which S₂ leaves unflagged.
- **The weighting is a choice of currency, and the certificate holds for each.** Every superadditive g gives a monotone
  ⟨Σ_k g(c_k)⟩ (C18):
  - g = c² counts pairs: ΔS₂ is the fraction of point pairs disconnected, a Rand-index currency dominated by big
    clusters;
  - g = c ln c is the partition entropy, so the expected FK partition entropy is monotone in T (checked by enumeration).
    It weights a merge by about the smaller side times 1 + ln(larger/smaller);
  - g = (c − n)₊ is a thresholded count.
  - On the toy (N = 3200), product weighting makes one residue point leaving a 2,500-point cluster outweigh a merge of two
    30-point clusters, by about 3 to 1. The concern about product weighting is right for residue-heavy data.
- **No monotone functional can ignore shedding** (C21).
  - Telescoping g(2n) − g(n) over single-point joins gives merge(n, n) ≤ n·max over a ∈ [n, 2n) of join(a). So a
    significant merge weighs at most about n shed points, whatever g is.
  - On residue-heavy data, every certificate's per-interval total is swamped by shedding once an interval sheds more than
    about n points.
  - What tells a split from shedding is concentration: a split is a step about w_q wide, while shedding spreads over the
    residue's cut temperatures. That is a question of shape across intervals, which is BARS's job, not of per-interval
    totals.
- **What is recorded today.** S₂ and ⟨c_max²⟩ exactly, through the FkCluster and FkReduced channels. The SW kernel's size
  histogram is log-binned (cluster counts in bins [2^k, 2^(k+1))), so it bounds the other functionals without giving
  them exactly.

### 12.8 The toy's cold edge, diagnosed

A scratch probe (not committed) rebuilt the parity battery's graphs: k = 10, mutual KNN, MST repair, a Gaussian kernel
at the mean edge distance, no LMP rescaling. It read the per-edge cut temperatures T*_e = J_e/ln(q − 1) against the
bracket [0.0129, 1.031].

- **The bracket isn't miscomputed; its recipe can't see this graph's weakest significant cut.** T_lo = 0.05·T_ps is what
  the q-only formula gives.
  - **Corrected 2026-11-01 (§13.14, C44).** It is miscomputed: the code's q-only formula has its logarithm in the wrong
    place, and the corrected T_lo is 0.0045, about where §12.9 later extended the grid by hand.
- **The stripes are joined only through the sparse background in the two gaps between them.** The graph has no
  stripe–stripe edges.
  - The background's bonds are weak because the one global bandwidth (0.162, the mean edge distance) is set by the dense
    stripes, and background edges are two to four times longer.
  - Background–background edges have a median T* of 0.005, an e-fold below T_lo, and 66% of them lie below it. Stripe
    edges have a median of 0.030, with 1% below.
- **So the bracket cuts through the toy's defining event.**
  - Single linkage puts the two stripe joins 0.2 and 0.3 e-folds below T_lo, each through a background–background
    bottleneck.
  - SW's collective binding lifts the split just inside the bracket: S₂ falls from 0.64 at T_lo to the three-stripe
    plateau of 0.25 by T = 0.0155, two grid steps up.
  - The split's cold side, with the stripes joined, lies colder than the bracket. That is the edge seen still rising.
- **Below that, the background keeps ordering for several e-folds** (5% of its bonds sit 6.6 e-folds below T_lo). It is
  a shedding tail, and matches the parity test's own note that Var(m)'s maximum sits on the sparse background's cold
  ordering transition.
- **Not components.** Before repair the toy has 13 components with a 3,179-point giant, an S₂ floor of 0.987. Its 12 MST
  repair edges don't matter.
- **Iris is clean, and shows a trap for the coverage check.**
  - Setosa is joined to the rest by a single MST repair edge with T* ≈ 2×10⁻⁶, 8.8 e-folds below T_lo.
  - Iris's S₂(T_lo) = 0.493 sits against a pre-repair floor of 0.504, so its bracket covers its real structure.
  - A coverage check (C19) has to measure against the pre-repair components, or it chases the repair edge.
- **A graph-only lower bound on S₂** (C23).
  - Any subgraph's connectivities are at most the full graph's: dropping an edge sets its p_e to 0, and the comparison
    inequality applies.
  - A spanning tree's random-cluster measure is a product measure with p̃_e = p_e/(p_e + q(1 − p_e)). So S₂_tree(T) is
    closed-form, O(N) per temperature, and S₂(T) ≥ S₂_tree(T) at every T.
  - **Checked here:** the maximum spanning tree's S₂ lies below the measured S₂ at all 48 grid points, on both datasets.
  - It is loose where binding is collective (the toy at T_lo: 0.14 against 0.64), since a tree breaks dense clusters at
    single bonds.
  - It still bounds the cold side from the graph alone. With the stripes apart, S₂ can't exceed 0.375, so
    P(stripes apart) ≤ (1 − S₂)/0.625. The toy's tree S₂ is 0.78 one e-fold below T_lo and 0.89 two e-folds below, so
    P(stripes apart) ≤ 0.36 and ≤ 0.18 there; the real join is warmer.
- **What this means for the experiments.** The toy's interior is sound, from the three-stripe plateau through the melt.
  E1–E5 on the toy need the cold end extended by about an e-fold (11 more steps at the current spacing) to hold the
  split's cold side. The background's tail is shedding, and can stay outside.
- **The graph-compiler link.** The background's couplings follow from one global bandwidth on data with two densities,
  under mutual KNN. LMP rescaling, off in the parity config, is the codebase's existing fix for density inhomogeneity.
  Whether parity wants it is a question for the graph-compiler work, not for this thread.

### 12.9 E1, E2 and E5 on an extended grid

**The run.**
- **The grid.** A scratch harness (not committed) reran the toy and iris sweeps on the parity grid extended 11 steps
  colder and 6 hotter at the same spacing: 65 temperatures from 0.0046 to 1.80, 5.97 e-folds, Δ ln T = 0.093. With 64
  intervals, the stride-2^(6−v) subsamples are exact dyadic volleys v = 1 to 6.
- **The budgets.** The main budget is 8 replicas × (1,000 burn-in, 2,000 cycles), 57 s for the toy. A cheap rerun at the
  parity test's budget, 4 replicas × (200, 400), gives the noise comparison.

**Two checks first.**
- **Monotonicity (C17) holds on real SW data.** At the main budget, S₂ falls and ⟨E⟩ rises at all 64 steps on both
  datasets, with no reversal beyond 2 SE. At the cheap budget, one reversal on iris exceeds 2 SE.
- **The colder bracket holds the stripe split** (C22).
  - The toy's S₂ is 0.857 at the new T_lo, against 0.564 at the old. The size histogram there shows one giant plus
    about 36 singletons, 21 pairs and a few small clusters per draw: the stripes are joined, and only the background's
    shedding tail lies outside.
  - Iris reaches 0.549, near its floor once setosa's repair edge (T* ≈ 2×10⁻⁶) is excluded: (50² + 100²)/150² = 0.556.
  - Iris's old T_lo missed about 0.06 of S₂ mass, consistent with small components joining through repair edges at
    T* = 0.006–0.011.

**E1, the narrowest bump** (C4).
- **The yardstick.** A rigid split's variance bump p(1 − p) has a full width at half maximum (FWHM) of 1.38 in ln T at
  q = 20. C4's 0.75 is the switch's 25–75% width, not a bump width.
- **The measurements:**
  - **FkReduced:** one bump on the toy, FWHM 1.57 at T = 0.025, which is the three stripes' lifetime. It respects the
    floor. Iris shows no distinct FkReduced bump.
  - **MagnetizationVariance:** 0.41 on the toy at T = 0.014, the stripe split itself; 0.24 on iris at T = 0.091.
  - **Heat capacity:** 0.31 on the toy at the stripes' melt (T = 0.11); 0.23 and 0.15 on iris (T = 0.10 and 0.16).
- **So C4's floor fails for variance-type observables,** by 3 to 9 times. Two mechanisms are at work, both outside the
  rigid giant-spin model:
  - **Melts are sharp** (ΔS ≈ (n_c − 1) ln q), as §3 says. But a melt is a step only in S₂. In the variance
    observables it is a narrow spike, and a spike can fall between grid points.
  - **The toy's split runs through the background in the gaps** (C24). It frees the bridging spins as well as cutting
    bonds, so its entropy jump exceeds ln(q − 1) and the split narrows towards a melt. The width implies an entropy jump
    of roughly 9 nats, against 2.9 for a bare split.
- **Bump widths need the main budget.** At the cheap budget noise makes spurious narrow bumps: down to 0.06 in the toy's
  heat capacity, and six bumps of 0.09–0.36 in iris's MagnetizationVariance.
- **For Thread I:** at the a priori count's spacing (17 points over 4.6 e-folds, h ≈ 0.29), iris's melt spikes
  (0.15–0.24) can fall between points in the variance observables. S₂ still shows each one as a step.

**E2, D_J** (C16).
- **The argon gate fails almost everywhere on the toy.** Even at v = 6 (h = 0.093), 28 of 64 intervals have D_J > 4,
  with a maximum of 155. Holding D_J ≤ 4 everywhere would need a spacing near 0.015 e-folds, about 400 points.
- **D_J is extensive.** At v = 6 its maximum is 155 on the toy and 6.5 on iris: a ratio of 24, against an N ratio of 21.
- **Its false alarms are where the theory puts them.** Of the toy's 28 intervals above 4 at v = 6, 9 have ΔS₂ below the
  floor:
  - on the three-stripe plateau (T = 0.023–0.033), D_J ≈ 6 per interval as points shed from the stripes. In
    2.8ρ(Δ ln T)² terms, that is about 250 events per e-fold;
  - after the melt (T = 0.12–0.19), D_J falls from 127 to 6 while S₂ is already near 1/N. That is short-range order
    dissolving, with no cluster mass at all.
- **The quadrature ratio R** (the argon notes' closure check) runs from 0.24 to 37 at the coarse volleys and sits near 1
  only on featureless intervals. Its departures follow σ_E²'s curvature at the events, so it doesn't isolate hidden
  spikes here.

**E5, the monotone certificate** (C17, C19).
- **At the main budget it recovers the toy's inventory.** v = 6 flags three runs:
  - the background's shedding tail at the cold edge, [0.0046, 0.0081] (ΔS₂ = 0.043);
  - the stripe split, [0.0089, 0.0225] (0.545);
  - the stripes' melts, [0.039, 0.121] (0.227).
  The quiet stretch between them, [0.0225, 0.039], is the three-stripe window that BWD cluster in.
- **Iris** flags [0.0272, 0.175] (0.444), where the versicolor/virginica separation and the melts overlap in ln T, plus
  [0.0081, 0.0089] (0.008), one small component's join through a repair edge.
- **Localization across volleys.** The toy's flagged share of intervals goes 2/2, 3/4, 5/8, 9/16, 18/32, 28/64. It
  converges to the share of ln T the events occupy (about 2.6 of 5.97 e-folds), not to zero: a broad event stays
  flagged at every spacing.
- **Noise sets the floor's cost.** At the main budget the median SE(ΔS₂) is 0.0003–0.001 on the toy and 0.0006–0.0015
  on iris, against floors of 0.005 and 0.0057. At the cheap budget iris's SE reaches 0.008 at v = 1, above its floor.
- **The per-interval test loses power at fine volleys** (C25).
  - An event spread over several intervals contributes ΔS₂ ∝ h to each, while SE stays fixed. At the cheap budget the
    toy's v = 6 flags fragment into 17 intervals in four runs, against 28 in three at the main budget.
  - ΔS₂ telescopes over the dyadic tree, so a test that descends from flagged parents keeps the parents' power. That
    bears on Q4.

### 12.10 E4: when BARS first registers each bump

**The run.**
- **The fits.** BARS (cubic, Poisson(5) knot prior, 4 chains × 4,000 draws after 2,000 burn-in, the default 10%
  prominence gate) ran on each volley's subsample of the main-budget curves of §12.9: v = 2 to 6, 5 to 65 points.
  v = 1 has 3 points, too few for a cubic.
- **Equal weights.** The run API takes no per-point weights, so every point weighs the same (W ≡ I).
- **v = 2 can't be fitted.** At 5 points even the zero-knot cubic fails the support gate, so BARS refuses to start
  (since 6bc5134 it says so; before, it returned NaN curves). The first usable fit is v = 3 (9 points).
- **The fits below are on 6bc5134.** Before it, a chain whose overdispersed start held too many knots could stay there,
  and that touched the 9-point fits. Rerun on the fix, every fit from v = 4 up is bit-identical and only v = 3 moved.
- **Registration.** A bump counts as registered when a peak mode with posterior mass ≥ 0.5 falls inside the dense bump's
  FWHM. Every registration here reached mass ≥ 0.9 at once.

| Bump | FWHM | First volley | h there | Points per FWHM | Location error | Interval width |
|---|---|---|---|---|---|---|
| toy FkReduced, T = 0.025 (the three-stripe lifetime) | 1.57 | 3 | 0.75 | 2.1 | +0.17 | 0.72 |
| toy MagnetizationVariance, T = 0.014 (the split) | 0.41 | 4 | 0.37 | 1.1 | +0.13 | 0.60 |
| toy heat capacity, T = 0.110 (the melt) | 0.31 | 4 | 0.37 | 0.8 | +0.16 | 0.27 |
| iris MagnetizationVariance, T = 0.091 | 0.24 | 5 | 0.19 | 1.3 | −0.06 | 0.36 |
| iris heat capacity, T = 0.100 | 0.23 | 4 | 0.37 | 0.6 | +0.03 | 0.24 |
| iris heat capacity, T = 0.160 | 0.15 | never | — | 1.6 at v = 6 | — | — |

Widths, errors and interval widths are in e-folds of ln T.

- **BARS registers a bump at about one point per FWHM** (0.6–2.1). That is below Thread I's geometric two points per
  FWHM (C5), so on these data the geometric constant is conservative. The closed-form readout does what §1 says: it
  places a peak between grid points.
- **At first registration the location is rough:** errors of 0.03–0.17 e-folds, with intervals 0.24–0.72 wide. By v = 5
  the intervals run 0.09–0.36 wide.
- **The location intervals cover the dense peak** (to within its own grid quantization, ±h/2) in 12 of 13 fits from
  first registration on. The exception is iris's heat capacity at v = 5, which misses by about one grid step.
- **An under-resolved volley spreads its mass rather than misplacing it.** At v = 3 (w/h = 0.55) the toy's
  MagnetizationVariance splits its peak mass over three modes between T = 0.017 and 0.026, none above 0.43. A single
  mode of mass 0.57 half an e-fold off the split, seen before 6bc5134, came from a chain stuck at its start.
- **The one miss comes from the prominence gate, not the grid.**
  - Iris's bump at T = 0.160 rises about 5% of the curve's range above its higher neighbour, under BARS's 10% gate, and
    is one point wide even at v = 6.
  - It is plausibly setosa's melt: setosa's edges run hotter (median T* 0.037, against 0.026).
  - S₂'s flagged run at v = 6, [0.027, 0.175], covers it. The certificate doesn't let it hide; the BARS readout just
    doesn't count it. That is the division of labour of §12.7.
- **No false bumps.** No mode with mass ≥ 0.5 falls outside the dense features. Iris's FkReduced, which has no dense
  bump, never gets a mode above 0.2.
- **Not yet tested:**
  - C12's two-quiet-volleys rule, which needs each fit's predictive band at the next volley's midpoints;
  - an operating curve proper, which needs more than six bumps (E3's synthetic bumps, or more datasets);
  - the replicate-variance weights of §1, which need a weighted entry point.

### 12.11 C12: midpoint surprises and the two-quiet-volleys rule

**The run.**
- **The surprises.** Each volley's fit from §12.10 was read on the full grid. At the next volley's new midpoints,
  z = (ȳ − f̂)/√(sd_f² + se²), with ȳ the replicate mean, f̂ and sd_f the fit's posterior mean and sd, and se the
  midpoint's replicate standard error. A second form uses BARS's own noise variance σ̂² in place of se².
- **The rule.** A volley is quiet when max |z| over its midpoints stays under the Bonferroni threshold
  Φ⁻¹(1 − 0.05/2m), as the argon notes have it (2.73, 2.96 and 3.16 for 8, 16 and 32 midpoints). The rule stops at the
  second quiet volley in a row.
- **The first usable fit is v = 3,** since BARS can't start at 5 points. So surprises start at volley 4, and the rule
  can fire at volley 5 at the earliest.
- **Rerun on 6bc5134.** Only the v = 3 fits changed. Volley 4's surprises moved by at most 0.01, and every outcome below
  is the same.

| Curve | Bumps registered (E4) | max \|z\| at volley 4 / 5 / 6 | Rule fires (replicate z) | Rule fires (model z) |
|---|---|---|---|---|
| toy FkReduced | v = 3 | 1.2 / 2.1 / 2.1 | 5 | 5 |
| toy MagnetizationVariance | v = 4 | **13.7** / 1.0 / 1.4 | 6 | 6 |
| toy heat capacity | v = 4 | **6.5** / 2.9 / 1.9 | 6 | never by 6 |
| iris FkReduced | none | **2.9** / 1.8 / 2.4 | 6 | 5 |
| iris MagnetizationVariance | v = 5 | 1.5 / 2.4 / 2.1 | 5 | 5 |
| iris heat capacity | v = 4; the T = 0.16 bump never | 1.8 / **5.9** / 2.3 | never by 6 | never by 6 |

Bold marks a volley that wasn't quiet.

- **No stop came before the last registration** on these six curves.
- **The surprises find features when a midpoint lands on them.**
  - The toy's MagnetizationVariance volley 4 peaks at T = 0.0141, the split's own peak.
  - Its heat capacity peaks at T = 0.133, on the melt's shoulder.
  - Iris's heat capacity volley 5 peaks at T = 0.110, where the v = 4 fit had the melt registered but its shape
    under-resolved.
- **But a quiet volley can mean a wide band, not a resolved curve.**
  - Iris's volley 4 is quiet on MagnetizationVariance and heat capacity, though neither bump had registered in the
    v = 3 fit.
  - Iris's MagnetizationVariance is quiet at volleys 4 and 5, so the rule fires at 5: the very volley its bump first
    registers, with no surprise ever flagging it. One volley less of resolution and the stop would have been premature.
  - This is the power question §6 left open, now observed: the holdout's power falls where the posterior band is wide.
- **The minor melt doesn't move the rule either way.** Iris's heat capacity never fires because of the main melt's
  shoulder at volley 5. The unregistered T = 0.16 bump draws no surprise of its own.
- **The two noise forms mostly agree.** BARS's homoscedastic σ̂² is smaller than the replicate variance at the heat
  capacity peaks, which run noisiest. So the model form is louder there (8.3 against 5.9 on iris) and quieter on flat
  stretches.
- **Coverage.** At quiet volleys, 88–100% of midpoints fall within ±1.96, against a nominal 95%, on 8 to 32 midpoints.
- **Where that leaves C12.** The rule is a reasonable heuristic here, not a guarantee, and its failure mode is the one
  §6 predicted: optional stopping over low-power tests. The S₂ certificate doesn't share it.
  - The flagged runs of §12.9 hold every event bump of both datasets, the unregistered one included, whatever the
    surprises say.
  - The toy's FkReduced bump is a lifetime, not an event. Its peak sits on the quiet three-stripe plateau, between the
    flagged split and melts that bound it, so the flags hold 2 of the toy's 3 bump peaks (and all 3 of iris's).

The experiments are charted in a dashboard, https://claude.ai/artifact/4a51qGP11a5JH2Qr5V4g3n (private; built from the
scratch data, not from the repo).

### 12.12 Discussion: a minimum, then one afterburn volley

The user's working practice, recorded as a heuristic rather than a rule: set a minimum number of volleys, then run one
more so the fit can mature.
- **What E4 says about it.**
  - The last first registration comes at volley 4 on the toy and volley 5 on iris, so an afterburn stops at 5 and 6.
  - One afterburn volley narrows the location intervals 2–7×: toy MagnetizationVariance 0.60 → 0.09 e-folds, heat
    capacity 0.27 → 0.09, FkReduced 0.72 → 0.36; iris MagnetizationVariance 0.36 → 0.12, heat capacity 0.24 → 0.12.
- **Why it fits the geometry.** BARS registers a bump at about one point per FWHM (C26), so one more volley gives about
  two, which is Thread I's geometric constant, h ≤ w/2. The heuristic amounts to that rule, once the minimum is set from
  the narrowest bump that matters.
- **Its caution.** Tighter isn't always right. Iris's heat-capacity afterburn fit (v = 5) is the one location interval
  that missed the dense peak, by about one grid step.
- **What stays open.**
  - Setting the minimum before sampling: E1 puts the narrowest bumps at melts and background-mediated splits (0.15–0.41
    e-folds), not at the rigid split's 1.38, so a priori the minimum needs melt widths.
  - How much of the afterburn's gain the BARS settings could deliver a volley earlier.

### 12.13 What the stopping work asks of SW retention

The SW retention brief (`issues/spc/sw-retention-brief.md`, items S1–S6) predates this thread. Read against it:
- **S6, replica spread in `SweepCurves`, comes first.** The certificate's per-interval test runs on SE(ΔS₂) from the
  replicate spread. The harness had to compute that from the raw runs.
- **S1 with S3, the per-sweep records,** would serve the certificate twice:
  - within-run error bars, so a single-replica sweep could carry the certificate's SE;
  - Ferrenberg–Swendsen reweighting, to predict a midpoint's S₂ or C_v from its endpoints before it is run.
  The second reaches only so far at this size. Reweighting needs overlapping energy histograms, which is the D_J ≲ 4
  regime, and E2 found D_J > 4 on most toy intervals even at h = 0.093.
- **S2, the higher moments,** would put error bars on the heat-capacity peaks of E1 and E4.
- **Not in the brief: an exact cluster-size histogram.**
  - The log-binned histogram bounds Σ_k g(c_k) without giving it.
  - Counts per exact size, summed over sweeps, are a sufficient statistic for the mean of every cluster functional
    Σ_k g(c_k): S₂, F_n at any size floor, the partition entropy.
  - It costs N integers per run (13 KB for the toy), far less than S1, and it lets the size floor and the currency of
    §12.7 be chosen after the run.
  - S5's partitions would give the same means, at gigabytes.
  - Added to the brief as S7 (de7bb49).
- **Since built** (2026-10-29/30): S1–S4, S6 and S7 (the retention chip), and within-run Monte Carlo errors from the
  per-draw record (`MonteCarloError`): S₂'s SE as χ_FK's over N, so a single-replica sweep can carry the certificate's
  SE; Var(m)'s, as weights for BARS on the detection curve; and C_v's. Each matches the spread across independent SW
  replicas. Reweighting is not built.

### 12.14 The experiments on the user's schedule (n₀ = 10)

**The correction.**
- **What ran before.** §12.9–12.11 ran bisection from S₀ = {0, 1}: n_v = 2^v + 1, so 3, 5, … 65 points.
- **The user's design.** It starts from n₀ points, 10 in practice, so n_v = (n₀ − 1)·2^v + 1: 10, 19, 37, 73, 145, 289.
- **Comparing the two.** Match them by spacing, not by volley index.

**The run.**
- **The grid.** 289 temperatures (9·2⁵ + 1) over the same 5.97 e-folds, so volleys 0–5 are exact subsamples, with h from
  0.663 to 0.021 e-folds.
- **The budget.** 8 replicas × (1,000 burn-in, 2,000 cycles), 251 s for the toy. BARS, at its defaults on 6bc5134,
  fitted every volley.

**The results.**
- **Monotonicity holds at all 288 steps.** No S₂ reversal exceeds 2 SE on either dataset; one ⟨E⟩ reversal does on
  iris.
- **E1 needs a noise-aware bump finder at this density.**
  - Point to point, heat capacity and all of iris's curves move by about one replicate SE.
  - Topographic prominence (at least 10% of the range and 4 SE) recovers the 65-point widths: toy 1.58, 0.43, 0.30;
    iris 0.29, 0.16, 0.09.
  - It adds a one-point bump at the toy's melt (T = 0.1034), at the noise level.
- **E2.** The toy still has 16 intervals over D_J = 4 at v5 (h = 0.021, maximum 7.9); iris clears the gate from v4 on.
- **E5, and C25 at full strength.**
  - The per-interval test flags one run over the active region at v0–v2, then localizes at v3 (toy: 24 of 72 intervals,
    in 5 runs).
  - Then it fragments. At v5 the toy flags 13 of 288 intervals in 8 runs, and the test misses bump peaks it held at
    coarser volleys: the toy's melt at v4–v5, iris's minor melt at v4–v5.
  - A first-cut descending test keeps a child flagged when its parent is flagged and the child's own ΔS₂ exceeds 2 SE,
    without the floor. It holds every bump peak at every volley except iris's main melt at v5, flagging 84 and 90 of 288
    intervals at v5.

**E4, first registration** (mass ≥ 0.5 inside the dense FWHM):

| Bump | FWHM | First volley | Points per FWHM there |
|---|---|---|---|
| toy FkReduced, the three-stripe lifetime | 1.58 | v0 (10 points) | 2.4 |
| toy MagnetizationVariance, the split | 0.43 | v1 (19) | 1.3 |
| toy heat capacity, the melt | 0.30 | v0 (10) | 0.4 |
| toy heat capacity, the one-point bump | 0.02 | never | — |
| iris MagnetizationVariance | 0.29 | v2 (37) | 1.8 |
| iris heat capacity, the main melt | 0.16 | v0 (10) | 0.2 |
| iris heat capacity, the minor melt | 0.09 | v5 (289) | 4.5 |

- **Registration depends on the lattice's phase as well as its density** (C27). The low values (0.2, 0.4 points per
  FWHM) are lucky landings: the 10-point grid happens to put a point on each melt's shoulder. A minimum set from one
  lattice can be optimistic. The worst case across phases is the one to plan on, about 1–2 points per FWHM here.
- **The minimum on this schedule** is volley 1 (19 points) on the toy and volley 2 (37) on iris, or volley 5 to include
  iris's minor melt. An afterburn then stops at 2 and 3 (or 6).
- **Iris's minor melt registers here.** It never registered on the 65-point lattice; here it registers at v5, at 4.5
  points per FWHM.
- **Location intervals turn overconfident at fine volleys.**
  - From v3 on, intervals 0.00–0.04 e-folds wide exclude the dense argmax for the toy's melt and both
    MagnetizationVariance peaks.
  - The dense argmax is itself noisy at this spacing, so this isn't yet a calibration verdict. That needs an independent
    dense sweep, at another seed, as the truth.
- **The default BARS stops mixing on heat capacity.**
  - From 37 points up, the heat-capacity fits reach knot R̂ of 1.08–1.40 and knot ESS of 8–44. On iris their fit R̂
    runs 1.45–2.95, and the knot count climbs to 11.6 as the fit chases noise at the melt peaks.
  - MagnetizationVariance's peak R̂ reaches 1.1–1.2 at 73–145 points.
  - Equal weights on sharp, noisy peaks is the likely cause. Replicate weights and tempering are what a settings sweep
    should try first.
- **C12 on this schedule.**
  - The two-quiet rule stops at v2–v4: toy FkReduced v2, MagnetizationVariance v3, heat capacity v2; iris FkReduced v2,
    MagnetizationVariance v3, heat capacity v4.
  - Every stop comes after the curve's main bump registers. But iris's heat capacity stops at v4, before its minor melt
    registers at v5: the first premature stop.
  - Fine volleys turn loud again after the stops (toy MagnetizationVariance 4.7 at v5; heat capacity 4.3 and 3.9 at
    v4–v5), as the fits mismodel the noisy peaks.

### 12.15 Discussion: which observable for which job

The user's position: MagnetizationVariance is the detection observable, since it peaks where it should and
unambiguously. FkReduced gives a smoother bump, which is worse for detection but perhaps better for extracting features.
Heat capacity is out of scope. Pressure-tested against the 289-point cluster-size histograms:
- **MagnetizationVariance peaks on the giant's breakup.**
  - Toy: at T = 0.0141 the giant (≥ 2,048 points) is present in 22% of draws and the 1,024–2,047 bin in 48%: the
    stripe split, caught in the act.
  - Iris: at T = 0.0858 the versicolor-plus-virginica cluster (64–127 points) is present in half the draws.
- **First caveat: it is giant-dominated.** It weights an event by how far it moves the largest colour group. The toy's
  stripe melts (T ≈ 0.09–0.11) sit at 0.8–4.5% of its peak, so it is blind to the lower levels of a hierarchy. Those
  show as S₂ steps.
- **Second caveat: colour collisions raise its baseline.** Separated clusters share a colour with probability 1/q, so
  N_max still fluctuates on a plateau. On iris it stays at 65% of its peak across the whole setosa-apart plateau
  (T = 0.03–0.06), so the peak stands only about 35% above it.
- **FkReduced measures a lifetime, so its span is the clustering window.** On the toy, its bump (FWHM 1.58) is the three
  stripes' lifetime, bounded by the split and the melts, which suits regime B's windows. But it needs the second
  cluster to be born by a split. Iris's setosa is a separate component from T = 0 (FkReduced ≈ 50²/150 ≈ 16.7 at the
  cold end), so iris's FkReduced only declines and has no bump to read.
- **Neither is covered by C20 the same way.** S₂ bounds FkReduced's excursions (C20), but not MagnetizationVariance's,
  which follows the colourings as well. In practice its peaks sit inside S₂-flagged runs on both datasets.
- **So the jobs split three ways:**
  - MagnetizationVariance locates the giant's transitions;
  - FkReduced gives spans where a second cluster is born by a split;
  - S₂'s flags cover every event, the lower hierarchy levels included.

### 12.16 Why iris reads differently, and how BWD and Domany read it

From the 289-point cluster-size histograms (cluster counts per draw by size bin):
- **The stage-1 plateau starts at about zero temperature.**
  - From T = 0.0046 to about 0.05, every draw holds exactly one 32–63-point cluster (setosa) and one 64–127-point
    cluster (versicolor plus virginica).
  - Setosa splits off through the single MST repair edge at T* ≈ 2×10⁻⁶ (§12.8). So within any sensible bracket there is
    no ordered phase and no cold peak: the superparamagnetic plateau is already there.
  - FkReduced therefore reads as a plateau (setosa²/N ≈ 16.7), then a cliff, with no rise. MagnetizationVariance sits at
    62–71% of its peak across the plateau, from setosa's colour collisions with the larger cluster.
- **The three-species stage is too short to make a plateau.**
  - The versicolor-plus-virginica cluster starts breaking near T = 0.05; at T = 0.0858 it is present in half the draws,
    which is the MagnetizationVariance peak.
  - By T = 0.10 it is gone, and its pieces are already falling below 32 points. By T = 0.12 the system has melted.
  - The three species coexist for roughly 0.2–0.3 e-folds, under a split's own width w_q ≈ 0.75. That is Thread I's
    shoulder case: a cluster that lives less than w_q makes no bump of its own, and here its split overlaps the melt.
- **How the papers read it,** as recorded in the parity battery (`BwdParityTests.cs`):
  - **BWD 1997 §5.4 and Domany 1999 §3.1** describe two transitions on the full 150-flower, four-feature, mutual-5-NN system. In the first regime the prominent groups have sizes 80 and 40 (setosa). In the second the reported sizes are 45, 40 and 38 (versicolor, virginica and setosa). The text also reports 125 correct and 25 unclassified. The three stated sizes sum to 123. The original Domany PDF, printed pp. 163–164, reports the same data. An archived Markdown repair gives different numbers. Neither source section describes reclustering a subset.
  - **The plotted observable** in BWD Fig. 7a is χT/N = Var(m) for normalized Potts magnetization. Fig. 7b ranks sizes from the correlation partition at each temperature. On the plotted axis the peaks lie near 0.007 and 0.059 and both reach about 0.15. The prose quotes transitions near 0.1 and 0.6 and representative temperatures 0.2 and 0.7, although the axis ends at 0.10. Use the plotted axis for a figure comparison and leave the cause of the discrepancy open.
  - **The parity battery** tests aspects of the stage structure using FK-reduced landmarks and the T-stack dendrogram. Its 50/100 target describes an ideal species split. A 50/100 result and a low residue are distinct from reproducing the published curves or their reported cluster sizes.
  - **Production Figure 7 comparison.** The [Iris preset](../../presets/spc/bwd1997-iris-profile.json) uses seed 42, four replicas and 1,000 measured draws per replica at each of 451 temperatures. Its cold density maximum is 0.03074 at T = 5.91×10⁻⁸. At the warmer maximum (0.01736 at T = 0.04447), the largest component still contains 44 versicolor and 44 virginica. At T = 0.07063 the three largest components are pure groups of 41 setosa, 39 versicolor and 25 virginica. The other 45 flowers belong to smaller components. These are reads from the same sweep of the full dataset. For BARS-SPC this supplies a concrete test of whether refining a fluctuation peak also samples the hotter interval where the split becomes visible.
- **What it means for regime A's readout.**
  - Peaks alone miss iris's structure. The readout has to read plateaus and cliffs as well. S₂ carries every event as a
    step: the steepest points of S₂, the roots of its second derivative, are a closed-form readout the spline already
    supports. The current readout only reads maxima.
  - That extension would be engine work, parked with the readout design.
- **What it means for regime B** (a hypothesis, unverified).
  - A cluster that lives less than w_q can't be resolved by sampling it more densely: its split overlaps the melt in the
    physics, whatever the grid.
  - A proposed second sweep on a rebuilt subset changes the system. A global rescale of the couplings wouldn't separate the split from
    the melt, since it moves both temperatures by the same factor. The rebuilt graph's own bandwidth changes the
    contrast between near and far edges nonlinearly, and that can.
  - If so, regime B for short-lived clusters is a re-graphed subset, not a denser sweep.

### 12.17 The descending test (Q4), designed and checked

**The design.**
- **Each interval is tested once.** Its drop ΔS₂ and Welch standard error are fixed once both endpoints exist, and new
  volleys only add children. So the only multiplicity is the growing tree.
  - Levels spend α_v = 6α/(π²(v + 1)²), split evenly over the level's intervals.
  - The union bound then holds at whatever volley the schedule stops. That is the anytime validity §6 asked for,
    without an e-process.
- **Three states,** with t quantiles at the Welch degrees of freedom (8 replicates per temperature):
  - **Q, certified quiet:** ΔS₂ + t·SE < floor. It is hereditary: S₂ is monotone, so every sub-interval is quiet in
    truth, and descendants inherit Q untested.
  - **A, active:** ΔS₂ − t·SE > floor.
  - **I, indeterminate:** neither.
- **Localization.** Events are the maximal runs of non-Q intervals at the current volley. Each is localized
  narrowest-over-threshold, after Baranowski, Chen & Fryzlewicz's NOT (cited from memory): at the narrowest dyadic
  interval, or adjacent pair, inside it whose lower bound clears the floor. An event spread over many fine intervals is
  then reported at the coarser width where its mass still concentrates, which ends C25's fragmentation.
- **What an indeterminate block means.** A block with no active interval is a measurement verdict, not a resolution
  one: it needs more replicates there, not more volleys (the two knobs of §2).

**Checked on the 10-point schedule at α = 0.05,** against an independent sweep at another seed (4242, same grid and
budget):
- **Validity.** No quiet certification on the main sweep (281 on the toy, 265 on iris, over all volleys) is contradicted
  by the independent sweep's active bound. The two sweeps agree on 85–100% of interval states, volley by volley.
- **Quiet share.** The certified share of ln T grows from 44% to 52% on the toy, and from 33% to 51% on iris, over
  v0–v5.
- **Localization on the toy.**
  - v0–v3 report one block over the active region. From v4 it splits into the split region [0.0060, 0.0253], localized
    to 0.08 e-folds, and the melt region [0.0304, 0.1100], localized to 0.04.
  - The certified-quiet gap between them, [0.0253, 0.0304], is the three-stripe plateau. The clustering window falls
    out of the certificate as a certified-quiet run between active blocks.
- **Localization on iris.**
  - The main block [0.0304, 0.1411] localizes to 0.04 e-folds by v5.
  - The stage-1 plateau stays largely indeterminate. Setosa and its partner shed loose points continuously, about 0.1
    of S₂ over two e-folds, which at 8 replicates keeps many fine intervals' bands across the floor. More replicates
    there would certify it.
- **Inventory, against the independent sweep's bump peaks.**
  - Iris: 5 of 5 lie inside non-quiet intervals at v5.
  - Toy: 1 of 3. The MagnetizationVariance split peak is inside. The FkReduced lifetime peak sits on the certified
    plateau, as a lifetime should (§12.11). The heat-capacity melt peak (T = 0.117) sits where S₂ has stopped moving,
    because by then the stripes have broken into fragments below the 160-point floor.
  - The certificate certifies the size floor, not every χ bump.

### 12.18 The BARS settings sweep, scored against the independent sweep

**The run.**
- **What varied.** One knob at a time from BARS's defaults, on every volley of the 10-point schedule (10 to 289 points),
  for FkReduced, MagnetizationVariance and heat capacity on both datasets: 10 settings × 6 volleys × 3 curves × 2
  datasets.
- **The truth** is the independent sweep (seed 4242), which no fit saw.
  - Error is the RMSE against its curve, as a share of its range.
  - Registration and coverage are scored against its bumps (by topographic prominence) and their peaks, within one dense
    grid step.
- **Replicate weights** entered through a fixed-weights stand-in for the robust weight block: 1/SE², with SE clamped at a
  fifth of its median, normalized to mean 1.
- **One combination can't run.** The engine refuses tempering together with a weight resampler (or with adaptive τ), so
  weights-plus-tempering doesn't run.

| Setting | Median error against the default | Bump registrations (of 48 bump-volleys) | Peak intervals covering the truth | Fits with fit R̂ > 1.1 (of 36) | Mean knots | Seconds per fit |
|---|---|---|---|---|---|---|
| Defaults | 1.00 | 28 | 79% | 14 | 5.4 | 1.5 |
| Replicate weights | 7.37 | 3 | 100% (3 intervals) | 0 | 3.4 | 1.5 |
| Support gate 0.5 | 1.00 | 26 | 77% | 13 | 5.9 | 1.3 |
| Support gate 0.25 | 1.00 | 27 | 78% | 12 | 6.0 | 1.3 |
| Poisson(10) knot prior | 0.95 | 29 | 86% | 13 | 6.2 | 1.4 |
| Uniform knot prior, up to 20 | 1.01 | 25 | 76% | 14 | 5.6 | 1.4 |
| Log response | 1.57 | 17 | 88% | 7 | 4.5 | 1.3 |
| Quadratic basis | 0.97 | 24 | 71% | 18 | 5.5 | 1.1 |
| Adaptive kernel | 1.00 | 26 | 85% | 13 | 5.5 | 1.3 |
| Tempering, 4 rungs | 1.00 | 28 | 79% | 10 | 5.4 | 2.0 |

- **From about 145 points, the default fits are already at the measurement noise** (C28).
  - The two independent dense sweeps disagree with each other by 0.4–2.7% of the range: toy FkReduced 0.83%,
    MagnetizationVariance 1.35%, heat capacity 2.74%; iris 0.39%, 2.64%, 2.00%.
  - The default fits at v4 (145 points) sit at 0.7–1.9%. That is at or below the floor for MagnetizationVariance and
    heat capacity, since smoothing beats the raw points, and slightly above it for FkReduced.
  - A tighter fit there needs more replicates, not other settings.
- **Settings matter at the coarse volleys.** At v1 (19 points) the default errors run 5.7–8.7%, against floors of
  0.4–2.7%. Poisson(10) and the quadratic basis recover some of the gap:
  - toy MagnetizationVariance 0.080 → 0.042 (quadratic, though with fit R̂ 1.11);
  - iris FkReduced 0.063 → 0.051 (Poisson(10)).
- **Poisson(10) is the one consistent small gain.** Its median error is 0.95 of the default's, with the most
  registrations (29) and better coverage (86%). With tempering and with the support gate at 0.5, it also registers
  iris's MagnetizationVariance peak a volley earlier, at v1 instead of v2.
- **Replicate weights, as BARS takes them now, do harm** (C29; the mechanism is a hypothesis).
  - The coefficient prior stays the unweighted g-prior, β ~ N(μ₀, mσ²(ZᵀZ)⁻¹), while σ² becomes the noise of a
    unit-weight point.
  - With weights spread over orders of magnitude, the flat, precisely measured stretches set σ² small. The prior then
    shrinks the curve toward flat, peaks included.
  - §1's replicate weights need a prior that doesn't borrow the weighted noise scale, or a different normalization,
    before they can be used.
- **The log response is a trade.** It gives up held-out error (1.57×) and registrations (17, since the 10% prominence
  gate reads differently on a log scale). It gains the best location error (0.018 e-folds), the best coverage (88%) and
  the best convergence (7 fits over R̂ 1.1, against 14).
- **Tempering helps mixing modestly:** 10 fits over R̂ 1.1 against 14, at 1.3× the time. Iris's heat-capacity fits stay
  unconverged under every setting (fit R̂ up to 2.95).
- **The support gate doesn't bind** at these spacings: at 0.5 or 0.25 the errors are unchanged.

This is one pre-scored pass on two datasets: exploration, not a basis for defaults.

### 12.19 The stopping rule as it stands (a synthesis; nothing decided)

**What survived from the original threads.**
- **Thermal intervals stayed, with a different observable.** The rule still works interval by interval on the
  temperature grid, from endpoint means only. The size-blind energy quantity (D_J, the thermodynamic length bound) gave
  way to pair connectivity S₂, which is monotone and weights events by size (§12.3–12.4).
- **Fisher zeros stayed as explanation and budget, not as a test.** They explain why refinement converges and set the
  switch widths behind Thread I's a priori count. They can't be estimated from real-axis data in time to stop on (C7).
  E1 showed the rigid-split widths they imply don't bound melts or background-mediated splits.

**Before volley 0.**
- Set the bracket so the window holds every significant event. Check its cold edge against the spanning tree's
  closed-form S₂ lower bound (C23), and against the graph's pre-repair components (C19).
- Take a minimum volley count from the narrowest feature that matters, planned on the worst lattice phase (C27).

**After each volley.**
1. **Certify (§12.17).** Classify every interval as quiet, active or open by its drop in S₂ against the size floor,
   spending α over the levels.
   - Quiet passes down the tree: nothing of significant size can hide inside a quiet interval.
   - Active runs are events, each localized at the narrowest interval that still clears the floor.
   - An open interval needs more replicates there, not more volleys.
2. **Read (§12.15–12.16).** BARS on the detection curve (MagnetizationVariance) for the giant's transitions, and
   FkReduced or S₂ for spans and cliffs. Plateaus come out as the certified-quiet runs between active blocks.
3. **Stop when all of these hold:**
   - every interval is quiet, or lies inside an active block localized within the regime-B window;
   - no open interval remains, after adding replicates where the test asks for them;
   - every active block contains something the readout registered: a peak, a plateau edge or a cliff;
   - one afterburn volley has run past the last registration (§12.12).

**What a stop certifies.** No merge of two clusters at or above the size floor hides in any quiet interval, with a
family-wise error at most α at whichever volley the rule stops. It does not certify every χ bump: lifetime peaks sit on
quiet plateaus by construction, and melts of fragments below the floor go unflagged.

**What sits beside the rule.** The two-quiet-volleys surprise rule stays as a soft check, since it stopped once too
early (C12). The engine side (OQ7, OQ8) stays parked with the readout design.

### 12.20 Iris across bandwidths: does a second axis open the species split?

**The run.**
- **The slices.** Iris on its fixed edge set (k = 10 mutual KNN with MST repair), with the Gaussian bandwidth scaled by
  λ ∈ {0.5, 0.7, 1, 1.4, 2}. Since J = e^(−d²/2a²)/K̂, the scaled couplings are exactly J_λ = (K̂·J)^(1/λ²)/K̂; here
  K̂ = 7.04, and the strongest edge has K̂·J = 1.
- **The sweep.** 145 temperatures from 10⁻⁴ to 2, 8 replicas × 2,000 cycles, with per-edge co-membership. The
  accumulator counts each undirected edge on one slot only (the j > i one), so a mean over both slots reads half the
  true connectivity.
- **The species window** is where the versicolor–virginica cut edges are mostly broken (mean co-membership < ½) while
  both species hold (> ½).

| Bandwidth | Cut breaks at T | Versicolor, virginica melt at T | Setosa melts at T | Species window | Most 32–63-point clusters per draw |
|---|---|---|---|---|---|
| ×0.5 | 0.020 | 0.030, 0.021 | 0.079 | 0 | 1.83 |
| ×0.7 | 0.058 | 0.067, 0.057 | 0.120 | 0 | 1.77 |
| ×1 | 0.100 | 0.109, 0.099 | 0.152 | 0 | 1.65 |
| ×1.4 | 0.131 | 0.138, 0.130 | 0.167 | 0 | 1.37 |
| ×2 | 0.153 | 0.159, 0.152 | 0.177 | 0 | 1.13 |

- **No bandwidth opens a species window.** At every scale the cut breaks within 0.05 e-folds of the species' own melts,
  against a split's width of about 0.75. Three ~50-point clusters never coexist: the 32–63-point bin peaks at 1.1–1.8
  per draw.
- **What the bandwidth axis does do is separate clusters of different tightness.** Setosa's edges are short (median
  d²/2a² = 0.26), so its melt pulls away from the versicolor–virginica event as the bandwidth shrinks: 1.37 e-folds
  apart at ×0.5, 0.15 at ×2.
- **Why it can't separate these two.**
  - The cut edges are as long as the species' own: median d²/2a² of 0.71 for the 34 cut edges, against 0.53
    (versicolor) and 0.68 (virginica). Scaling the bandwidth scales all of them nearly alike.
  - The cut is also thick. 27 of the 100 points (13 versicolor, 14 virginica) have an edge across, and the cut carries
    17–21% of each species' internal coupling.
  - On this graph, versicolor and virginica are one elongated cluster with a boundary, not two clusters with a bridge.
- **Where a second axis would have to act instead.**
  - On the edge set: the neighbour count K, a density-aware scaler, or the feature space itself.
  - BWD 1996's sparser K ≥ 5 graph found a three-species stage. Plain mutual 5-NN iris has 11 components, so its
    MST-repaired versicolor–virginica link is thin by construction.
  - That points a grid search at the graph's construction parameters, scored by the cut's co-membership against the
    species' own, rather than at the bandwidth alone.

**The neighbour count K** (mutual KNN with MST repair, the default bandwidth rule and 1/K̂; same sweep):

| K | Edges (cut) | Pre-repair components | Cut breaks at T | Versicolor, virginica melt at T | Gap to the first melt | Species window |
|---|---|---|---|---|---|---|
| 5 | 262 (13) | 16 | 0.088 | 0.113, 0.102 | +0.15 | 0.14 |
| 7 | 353 (19) | 8 | 0.095 | 0.113, 0.098 | +0.04 | 0.07 |
| 10 | 528 (34) | 6 | 0.100 | 0.109, 0.099 | −0.01 | 0 |
| 15 | 824 (52) | 4 | 0.100 | 0.104, 0.097 | −0.03 | 0 |

- **Sparser graphs open only a sliver.** The cut stays at 7–10% of the two species' edges at every K, and only one cut
  edge comes from the MST repair. At the cut's half point virginica's own edges hold 0.51–0.61 of the time: virginica
  is the weak side.
- **Edge-averaged windows understate the cores, though.** The mean over all internal edges includes the boundary points.
  BWD 1996's three-way stage left 25 points unclassified, which is to say the cores separate after the boundary sheds.
  - The size bins show that kind of stage: about 3.2 clusters of 16 or more points per draw at K = 5 and T ≈ 0.06, and
    about 2.7 at K = 10 and T ≈ 0.097, with many points shed into small clusters.
  - Whether those are species-pure cores needs BWD's own partition rule (co-membership above ½ on edges, then
    components) and a purity count; see the purity check below.

**BWD's partition rule through the three-core stage.** Per-edge co-membership, pooled over 8 replicas, at 33
temperatures from 0.02 to 0.16. Edges above ½ are kept, components taken. A cluster of 20 or more points counts as
real, residue is the points in clusters under 5, and "correct" is the sum of the real clusters' majority counts.
- **K = 5 has a three-species stage,** from T = 0.0465 to 0.0687, about 0.39 e-folds.
  - At its onset: setosa 43 (pure), versicolor 38 (pure), virginica 36 (33 virginica and 3 versicolor). That is 114
    correct, with residue 28 and 5 more points in small clusters.
  - BWD 1996 read 45/40/38 with 25 unclassified, so this graph reproduces their stage closely.
  - Through the stage the virginica core shrinks to 21 points while versicolor holds at 34–38.
  - Its MagnetizationVariance peak (T = 0.0455) sits at the stage's onset.
- **K = 10 never reaches it.** The merged cluster sheds from 90 to 67 points (T = 0.02 to 0.089), then loses virginica
  to fragments: 47 points (38 versicolor, 9 virginica) at T = 0.095. Virginica melts before it separates as a cluster.
- **So the neighbour count is the second axis that matters for iris, read at the level of cores.**
  - The split happens between cores once the boundary points have shed, which is why the edge-averaged window above
    understated it.
  - On a sparser graph, virginica's core holds together long enough to come apart from versicolor's.
  - Bandwidth and kernel shape don't reach this: they reweight the same edges by length.
  - The stage is still narrower than a split's width w_q ≈ 0.75. So in χ it shows as a shoulder rather than its own
    plateau, and regime A would read it from MagnetizationVariance's peak with a narrow window after it.
- **The parity battery already reads iris at K = 5.** Its Domany 1999 iris tests (capture, the two-stage hierarchy and
  lineage persistence) build k = 5 graphs. Only the BWD 1996 flat test and the profile dump use k = 10, which this
  thread followed until here.

### 12.21 Lineages across temperature

Final assignments come from tracing clusters across temperatures, and the tree already holds the machinery under
`src/clustering/graphical/spc/partitions/hierarchical/`:
- **`DenseTStack`** cuts BWD's partition at every grid temperature, from pooled co-membership. It is schedule-agnostic
  and accepts non-uniform grids.
- **`HierarchyEom`** checks that the stack nests, restores nesting when sampling noise breaks it, bridges the stack to a
  dendrogram and selects clusters by excess of mass.
- **`LineagePersistence`** tracks each cluster lineage across the stack, keeping a cluster that erodes at its periphery
  distinct from one that splits. It scores persistence as levels survived × decidedness.

**How this thread's results sit under it.**
- **Monotone connectivity makes the stack a merge tree.** Every pair connectivity τ_ij is monotone in T (C17), so the
  edge sets kept by BWD's threshold are nested in T, in expectation, and so are their components.
  - The T-stack is then a dendrogram, and a lineage's lifetime is the persistence of a one-parameter filtration.
  - Nesting breaks only through sampling noise near the threshold, which is what `HierarchyEom`'s nesting gate catches,
    or through peripheral capture's argmax step, which isn't monotone and so belongs to the zigzag engine.
- **The certificate localizes the tree's nodes.**
  - Active blocks of §12.17 are where splits and melts happen, the tree's nodes. Certified-quiet runs are its edges,
    the plateaus.
  - So regime A finds the nodes coarsely, regime B samples densely across each node with co-membership, and the T-stack
    resolvers trace the lineages through those windows to the assignments.
  - On iris at K = 5 that is one node near T = 0.046 (the species split) and the melt sequence after about 0.069.
- **One interaction to settle with regime B's design** (engine side, parked).
  - Persistence measured in levels survived depends on the grid once sampling is uneven: a lineage inside a densely
    sampled window survives many more levels than an equally long-lived one elsewhere.
  - The code's reason for levels over spans (an absolute span over-rewards the hot end of a log grid, a log span the
    cold end of a linear one) holds for uniform grids. SPC × BARS's grids won't be uniform.
  - A lifetime in ln T, or in thermodynamic length, is a property of the lineage rather than of the sampling, and would
    keep persistence comparable across a sparse-plus-dense schedule.

### 12.22 The T-stack resolvers on iris at K = 5

**The run.**
- **The sweep.** One rich sweep (co-membership and the cluster-size landscape) on 129 log-spaced temperatures from 0.005
  to 0.3, with 8 replicas × 2,000 cycles.
- **The resolvers.** `HierarchyEom` (θ = ½, minimum cluster 5) and `LineagePersistence` (θ = ½, minimum 5, no window),
  each run on subsamples of that same sweep.
- **Species counts** are written setosa/versicolor/virginica.

| Grid design (levels) | `HierarchyEom` clusters | Unassigned | `LineagePersistence` selection |
|---|---|---|---|
| Uniform (129, 65 or 33) | 92 [0/46/46], 49 [49/0/0] | 9 | the merged 87–74 [0/43/44], two 5-point setosa remnants |
| Dense in [0.04, 0.08], sparse outside (49) | 92, 49 | 9 | merged 74, a 5-point virginica core, setosa remnants |
| Sparse in [0.04, 0.08], dense outside (113) | 92, 49 | 9 | as uniform |
| Cold edge at 0.0129, the parity bracket's (99) | 88 [0/44/44], 48 [48/0/0] | 14 | as uniform |
| Cold edge at 0.025 (78) | 48 [48/0/0], 37 [0/37/0], 21 [0/0/21], 14 [0/3/11], 5 [0/0/5] | 25 | one 5-point setosa lineage (145 unassigned) |
| Cold edge at 0.035 (68) | 37, 21, 14, 13, 9, 5, 5 (setosa in pieces) | 46 | one 5-point setosa lineage |

- **Neither resolver selects the species on its own.** Persistence and excess of mass both favour the long-lived coarse
  stage.
  - The merged versicolor-plus-virginica cluster lives about 2.2 e-folds on this grid, and in truth back to setosa's
    split near 2×10⁻⁶. Its species children live 0.45–0.65 e-folds: the versicolor core (31–33 points) about 0.45–0.48,
    the virginica core (15–17) about 0.5–0.65.
  - The species lineages are all in `LineagePersistence`'s list but never selected.
- **The grid's cold edge, a bracket choice, decides `HierarchyEom`'s answer.** Starting the grid at 0.025 cuts most of
  the merged cluster's cold levels. Its children then win on excess of mass: 48/37/21 with 25 unassigned, close to BWD
  1996's 125 correct and 25 unclassified. Starting at 0.035 cuts into setosa's own stable stage, and setosa fragments.
- **Density inside the window moves `LineagePersistence`'s ranking.** Densifying [0.04, 0.08] lifts the species
  lineages' scores (the versicolor core from 3.8 at 4 levels to 15.2 at 16) and changes the selection. Their ln-spans
  stay put across every design (versicolor 0.45–0.48, merged 2.18–2.24).
  - Scoring in levels makes the final clustering a function of the sampling design, both its density and its extent.
    Lifetimes in ln T are design-invariant, as §12.21 expected.
- **`LineagePersistence` is fragile off its tested grid.** With the cold edge at 0.025 or 0.035 it selects a single
  5-point lineage and leaves 145 points unassigned. It also represents setosa by a 5-point remnant: its representative
  is the lineage's least-decided, most eroded level. The parity test passes on its own grid and window.
- **What it means for the final assignment.** On iris, persistence picks the coarse stage: two clusters, the species
  merged. The species are a short-lived refinement of it.
  - Reporting three species means choosing a level, say a leaf-style selection, or a scale of interest. That is a
    modelling choice, not something a stability criterion settles. Here it was the bracket that made the choice,
    silently.
  - Design-invariant lifetimes would make that choice explicit, but they wouldn't make it for you. In ln T the merged
    cluster outlives its children by far.

### 12.23 A Mahalanobis metric for iris (static check)

**The question** (the user's): GMMs with full covariance give the best iris results the user knows of, so would SPC on a
Mahalanobis metric do better?
- **The reduction.** With a fixed Σ, Mahalanobis distance is Euclidean distance after x → L⁻¹x (Σ = LLᵀ). That makes it
  a change of the edge set and of the edge lengths, unlike the bandwidth or the kernel's shape.
- **The check.** Mutual 5-NN geometry, without the MST repair, for five metrics:

| Metric | Cut edges | P(cut edge longer than a versicolor edge, a virginica edge) | Cut's coupling share (against versicolor, virginica) | 1-NN accuracy, versicolor against virginica |
|---|---|---|---|---|
| Euclidean | 12 | 0.74, 0.56 | 0.117, 0.134 | 0.94 |
| Standardized features | 15 | 0.81, 0.58 | 0.133, 0.169 | 0.92 |
| Global Mahalanobis (all data) | 31 | 0.72, 0.58 | 0.353, 0.466 | 0.87 |
| Within-core Mahalanobis (SPC's cores, no labels) | 10 | 0.80, 0.60 | 0.090, 0.117 | 0.95 |
| Within-class Mahalanobis (true labels, oracle) | 10 | 0.81, 0.55 | 0.095, 0.122 | 0.95 |

- **The global covariance hurts.** Its large directions are the ones the species differ along, so whitening by it shrinks
  exactly the separating directions: the cut grows to 31 edges and its coupling share roughly triples.
- **The within-cluster covariance helps, modestly.** The cut's coupling share falls by about 23% against versicolor and
  13% against virginica.
- **Estimated from SPC's own cores, it matches the label oracle.** The cores are BWD's rule at the start of K = 5's
  three-species stage: 43, 38 and 36 points. So an unsupervised alternation is viable: SPC, then cores, then their
  pooled covariance, then SPC again.
- **It doesn't remove the overlap.** A cut edge is still longer than a virginica edge only about 55–60% of the time.
  Versicolor and virginica overlap in feature space under any linear metric. Connectivity clustering needs a gap or a
  density dip, and here there is none to find.
- **Why a GMM does better here.** It models each class's covariance and assigns the overlap probabilistically, a
  parametric model of the overlap rather than a connectivity criterion.
  - That argues for the user's hybrid: SPC for the cores, where connectivity is unambiguous, and the GMM to fill in the
    overlap.
  - Per-cluster covariances inside SPC would make the metric move with the clustering: the adaptive scheme the first
    dyadic discussion warned degenerates. An alternation run a fixed number of rounds keeps clear of that.
- **Not yet run:** SPC itself on the within-core-whitened features, scored by BWD's rule as in §12.20.

### 12.24 Is versicolor–virginica a projection artifact?

**The question** (the user's intuition): two manifolds can look overlapped in one projection and come apart in another,
so might a non-Euclidean distance or another embedding separate these two species?
- **There is no hidden dimension.** Fisher's iris has exactly four measurements per flower, and every run here used all
  four. The petal measurements carry the separation:
  - Fisher ratios of 4.37 (petal width) and 3.24 (petal length), against 0.65 and 0.21 for the sepals;
  - even so, 37–38% of the two species fall in the range they share on each petal feature.
- **Every unsupervised axis of the merged cloud has one mode.** Along each, with errors at the best single threshold (of
  100 flowers):
  - its main axis (84% of the variance): 12 errors;
  - log-size, the first principal component of the log measurements: 6 errors;
  - the log-shape axes: 32 and 41 errors.
- **The species nearly separate along one direction.**
  - Fisher's discriminant, which needs labels, misplaces only 2 of the 100. Even there the density has only a shallow
    dip, bottoming out at 75% of the lower mode.
  - Learned from SPC's own cores instead (38 points and 36, without labels), the direction lies within about 12° of
    the label oracle's (cos 0.979). It misplaces 3, with a dip at 73% of the lower mode.
- **So it is not a hidden-manifold case.** A nonlinear embedding (geodesic, diffusion or hyperbolic) rearranges the same
  neighbourhoods; it can't open a gap that the four measurements don't hold. The separation that exists is a thin
  margin along one direction, with only a mild density dip, which a connectivity method sees as one cluster and a margin
  or a mixture model reads well.
- **The biology fits** (cited from memory, to confirm): Anderson (1936), whose measurements these are, proposed
  *I. versicolor* as an allopolyploid derived from *I. virginica* and *I. setosa*. That would make it morphologically
  intermediate, on a size continuum with virginica, rather than a separate manifold.
- **It supports the user's hybrid quantitatively.** SPC's cores already carry nearly all the information needed to
  learn the separating direction: 3 errors against the oracle's 2. SPC finds the cores, and a discriminant or a GMM
  trained on them assigns the rest.

**The SPC → GMM hybrid, as the user has run it in spike sorting.** A GMM wins on iris because it is given K and fits
full covariances to a maximum of the likelihood. SPC supplies K, and labels from points near dense cores. Two
refinements from iris:
- **K = 3 needs the right level of the hierarchy.** Persistence and excess of mass chose 2 on iris unless the bracket cut
  the merged cluster (§12.22). The three-species stage lasts about 0.4 e-folds at K = 5 and is absent at K = 10. Spike
  units are usually better separated, which makes K easier there.
- **Core covariances are truncated.** Against each full species, the cores' covariance volumes are 0.29× (setosa),
  0.22× (versicolor) and 0.10× (virginica), with traces of 0.68×, 0.70× and 0.41×.
  - Fixed as class models, the narrowest core, virginica's, would lose its boundary points.
  - Used as EM's starting point on all the points instead, the covariances can grow back to the species' spread.

### 12.25 SPC on its own: a first pass over q, K and the coupling

The user's focus: what generalized SPC can do without the hybrid, through choices in modelling the data and building
the graph.

**The run.**
- **The grid.** Iris over q ∈ {20, 100, 1000} × K ∈ {5, 7} × four couplings on the mutual-KNN edge set with MST repair.
  193 temperatures from 10⁻⁴ to 3, 8 replicas × 2,000 cycles, one seed.
- **The couplings:**
  - the default Gaussian;
  - the compiler's LMP rescaling;
  - shared nearest neighbours, J = max(|N(i) ∩ N(j)|/K, 0.05)/K̂;
  - mutual reachability, a Gaussian on max(core distance of i, core distance of j, d).
- **The scores,** fixed before running:
  - the width of the three-species stage under BWD's rule (§12.20), where at least three clusters of 20 or more points
    have distinct majority species;
  - its best correct count and residue;
  - whether `HierarchyEom` selects three species-led clusters on the whole grid.

**Two cells can't be read as run.**
- **q = 1000 isn't equilibrated at the cold end.** S₂ at T = 10⁻⁴ is 0.22–0.36 where at least the 0.556 setosa floor
  belongs. With 1,000 colours a random start almost never aligns neighbours, so SW orders very slowly at low
  temperature. It needs an ordered start before it says anything.
- **LMP fragments iris.** Its strongest coupling (0.69) exceeds the Gaussian's (0.29), yet S₂ at T = 10⁻⁴ is only 0.09
  (K = 5) and 0.15 (K = 7): many edges are driven to near-zero coupling, leaving about ten pieces at any temperature.

**The readable cells:**

| K | Coupling | q | Stage (e-folds) | Best reading under BWD's rule | Correct | Residue | `HierarchyEom` |
|---|---|---|---|---|---|---|---|
| 5 | Gaussian | 20 | 0.43 | 43 [43/0/0], 38 [0/38/0], 36 [0/3/33] | 114 | 28 | two clusters |
| 5 | Gaussian | 100 | 0.38 | 40, 38, 35 [0/3/32] | 110 | 32 | two clusters |
| 5 | Shared neighbours | 20 | 0.75 | 67 [0/18/49], 34 [34/0/0], 33 [0/32/1] | 115 | 1 | **three:** 67 [0/18/49], 34 [34/0/0], 33 [0/32/1] |
| 5 | Shared neighbours | 100 | 0.64 | as at q = 20 | 115 | 1 | two clusters |
| 5 | Mutual reachability | 20 | 0.21 | 41, 36 [0/3/33], 35 [0/35/0] | 109 | 38 | two clusters |
| 5 | Mutual reachability | 100 | 0.21 | 40, 34, 21 | 95 | 41 | two clusters |
| 7 | Gaussian | 20, 100 | 0 | — | — | — | two clusters |
| 7 | Shared neighbours | 20 | 0.16 | 56 [0/43/13], 34 [0/0/34], 25 [25/0/0] | 102 | 17 | two clusters |
| 7 | Mutual reachability | 20, 100 | 0 | — | — | — | two clusters |

- **q doesn't widen the stage** between 20 and 100: 0.43 to 0.38 for the Gaussian, 0.75 to 0.64 for shared neighbours.
  - The rigid-split width w_q shrinks with q, but the stage's length is set by the ratio of the split's temperature to
    the melt's, and both shift together.
  - So the hope of a wider stage at larger q, drawn from Thread I's w_q, fails between 20 and 100. q = 1000 is untested
    until it is equilibrated.
- **Shared-nearest-neighbour couplings are the one lever that moved the readings.** At K = 5 and q = 20:
  - the stage widens to 0.75 e-folds, about a split's own width w_q;
  - `HierarchyEom` selects three species-led clusters, the only configuration here where it does;
  - the residue falls to 1.
  - The cost is in assignment: 18 versicolor sit in the virginica cluster, and setosa splits, with 34 in the real
    cluster and the rest in a smaller one.
- **Mutual reachability narrows the stage** (0.21) and sheds more points. Iris's density dip is too shallow for core
  distances to sharpen it.
- **K = 7 mostly closes the stage again;** only shared neighbours keep a sliver (0.16).
- **One pass, one seed: exploration, not a basis for defaults.**
- **Natural next steps:**
  - shared-neighbour variants: the neighbour count separate from the graph's K, the floor, Jaccard normalization;
  - q = 1000 from an ordered start;
  - the readout's θ and peripheral capture, applied to the shared-neighbour stage.

### 12.26 Per-cluster covariances across temperature

**The idea** (the user's): bring the GMM's insight inside SPC as an observable. Compute each cluster's covariance at
each temperature and follow how it evolves.
- **The hypothesis.** Shedding from a cluster's outer edge shrinks its variance in every direction. Shedding from the
  saddle between two hidden lobes empties the middle, so variance along the axis joining them holds up while the others
  shrink, until the split.
- **The data.** BWD's partition at each of 33 temperatures (K = 5, Gaussian couplings, the per-edge co-membership of
  §12.20), with 4×4 covariances of each cluster of 20 or more points. The label-based separating direction is used only
  to check.

**What the merged versicolor-plus-virginica lineage does before it splits** (T = 0.020 → 0.044, 90 → 74 points):
- **Variance along the eventual split axis holds while the rest shrinks.**
  - Total variance falls by 32%: the top eigenvalue 0.906 → 0.590, the third 0.068 → 0.040.
  - Variance along the separating direction stays near 0.23–0.26, so its share of the total rises from 0.23 to 0.30.
  - At the split (T = 0.0465), the children's shares drop to 0.07 (versicolor core) and 0.16 (virginica core).
- **No single snapshot shows it.** The top axis stays unimodal (bimodality coefficient 0.41–0.44, under the 0.555
  threshold), and it isn't the split axis (cos 0.45–0.53).
- **Without labels, the direction is only loosely identified.** The direction where variance holds up best between two
  temperatures solves C(T₂)v = λC(T₁)v.
  - Its top ratio barely leads the second (1.07–1.08 against 1.02–1.06), while one direction loses 50–67%.
  - So the trajectory narrows the split axis to a plane rather than a line. The leading vector's agreement with the
    label direction wanders with the window (cos 0.44–0.93).
  - Projected on it, the 100 versicolor and virginica flowers give 11–29 errors at the best threshold, against 3 for
    the direction learned from the cores after the split. The margin is thin enough that a 20° tilt costs a lot.
- **What it is good for.**
  - A split precursor: a lineage whose variance share along some direction rises as it sheds is likely to split. That
    could tell regime B where to sample densely for hierarchy nodes.
  - Each lineage's shape becomes a feature tracked across T, which suits the process-visualization ambition.
  - For assignment, the children's covariances after the split, the cores, still give the sharp direction.

**The kernel's shape can't help here** (a static check on the K = 10 edge lengths, kernels matched in scale):
- A cut edge is longer than a virginica edge 51% of the time, and longer than a versicolor edge 70% of the time.
- A kernel is a monotone map from distance to coupling, so it can only reweight by length. The cut's share of coupling
  barely moves across kernels: 0.169 and 0.212 (against versicolor's and virginica's interiors) for the Gaussian,
  0.168 and 0.205 for the Laplace, 0.170 and 0.207 for the Cauchy, and 0.167 and 0.217 for a sharper e^(−r⁴/4).
- Kernels matter when cut edges are systematically longer, where a sharper kernel buys contrast. They also matter when
  long internal edges melt a diffuse cluster early, where a heavier tail keeps it whole. Iris's versicolor–virginica cut
  is neither: the information that separates them isn't in the edge lengths at this scale.
- **What could carry it:** density, through a density-aware rescaling such as LMP or mutual-reachability distances,
  which lengthen edges across a density dip; or the features themselves.

### 12.27 BlattHierarchy: what the graph lets SPC see

**The data.** `BlattHierarchy` at 1,200 points: 2 coarse, 6 medium and 24 fine clusters of 50 points each, in 2-D,
leaf spread 0.15. Each level's gaps need a different coupling strength, so the graph decides which levels can appear.

**A rigid-block model reads the stages off the graph before any sampling (C30).**
- Two internally ordered blocks joined by total coupling C share an SW cluster with probability
  (e^(C/T) − 1)/(e^(C/T) + q − 1), which crosses ½ at T = C/ln(q + 1).
- Contract the fine clusters to blocks, and at each T join the blocks whose cut exceeds T ln(q + 1). Each level's
  predicted stage is where the result equals that level's partition.
- **On the Cauchy K = 5 graph it matches SW to a grid step:**

  | Level | Predicted | Observed (BWD's rule) |
  |---|---|---|
  | Coarse | 1.80 e-folds [4.5×10⁻⁶, 2.6×10⁻⁵] | 1.92 [4.9×10⁻⁶, 3.0×10⁻⁵] |
  | Medium | 4.25 [3.5×10⁻⁵, 2.3×10⁻³] | 4.26 [3.7×10⁻⁵, 2.4×10⁻³] |
  | Fine | from 7.1×10⁻³ | from 6.2×10⁻³; shedding from about 0.04, dust by 0.2 |

- **On the multi-scale union below it runs 0.5–1 e-fold cold.** The likely reason: the model joins two blocks only
  through their direct cut. In the union, the three medium clusters inside each coarse cluster are all coupled to each
  other, so each pair has a second path, and splits happen hotter. Under Cauchy K = 5 the blocks hang on a tree of
  repair edges.

**One KNN graph shows one level per K (C31).** The user's idea was a larger K, to couple the coarser levels through
many edges. Block model, mutual KNN with MST repair, q = 20 (the OR rule gives the same picture):

| K | Bandwidth | Edges crossing fine / medium / coarse gaps | Gaussian: clean stages | Cauchy: clean stages |
|---|---|---|---|---|
| 5 | 0.07 | 18 / 4 / 1 | medium only below 10⁻⁹; fine from 2×10⁻⁴ | coarse 1.9, medium 4.3, fine from 0.007 |
| 40 | 0.20 | 44 / 4 / 1 | medium below 4×10⁻⁴; fine from 0.013 | coarse 1.8, medium 4.2, fine from 0.018 |
| 80 | 0.43 | 11,339 / 4 / 1 | medium up to 0.26; fine gone | coarse 1.8, medium 9.1; fine gone |
| 160 | 0.85 | 59,728 / 4 / 1 | medium 20 e-folds, up to 1.9 | coarse 1.8, medium 10.1 |
| 320 | 2.1 | 90,000 / 36,011 / 1 | coarse 20.5 e-folds, up to 0.1 | coarse 9.3, medium 1.6 |

- **K selects by mass, not distance.** Edges cross a gap only once K exceeds the cluster's point count: K = 320 for
  the 200-point medium clusters; no K here for the 600-point coarse pair. Below that, MST repair edges are the only
  crossings: 4 between medium clusters and 1 between the coarse pair.
- **The bandwidth grows with K,** from a mean edge length of 0.07 to 2.1, and the finer gaps fill with edges: 18 cross
  them at K = 5, 11,339 at K = 80.
- **The melt barely moves.** Node strength stays near 0.6 at every K through the 1/K̂ normalization, so a finer level
  whose splits would start above the melt is lost.
- **So a Gaussian graph shows one level at a time:** fine for K ≤ 40, medium at 80–160, coarse at 320. A larger K does
  couple a coarser level through many edges, but in one graph it gives up the finer ones. One K is one mass scale, as
  one bandwidth is one distance scale.
- **Cauchy at small K shows all three levels.** But each coarser stage rests on single repair edges, whose lengths
  depend on the two closest points across each gap.
- **Compiler observation.** The Gaussian graphs keep no edges across the medium and coarse gaps: 0, against 4 and 1
  under Cauchy with the same topology settings. The repair edges' couplings underflow to zero and are dropped, so MST
  repair doesn't keep a Gaussian graph connected across wide gaps.

**How a set of K's returns one finished result** (discussion). Each run at one K returns a T-stack, which a resolver
reads as that K's level. Three routes to one result:
- **Pick a K by a rule.** The widest stage would pick the coarse pair at K = 320, the least informative answer.
- **Run several K and merge the partitions** if they nest. This makes K a second axis beside T. One reading is a path
  through (K, T), which needn't be monotone (the zigzag case), from the 2026-07 working frame.
- **Build one multi-scale graph,** whose single T-stack the existing resolvers read. This is the route tested below.

**A multi-scale union puts every level into one T-stack (C32).**
- **The graph.** The union of the mutual-KNN edge sets at K = 5, 40 and 320, with 155,412 edges.
  - Each scale is coupled by its own Gaussian at its mean edge length a_s (0.083, 0.20 and 2.11) and its own 1/K̂_s.
  - Each scale's coupling is weighted by w_s and summed per edge.
- **Equal weights flood, as the block model predicted.** The coarse stage holds 12.6 e-folds, an exact 600/600, up to
  T = 0.26. Medium and fine never appear, and `HierarchyEom` returns the coarse pair.
- **With w_s = (a_min/a_s)², every level appears, each joined across many edges.**
  - The sum is a discrete Gaussian scale mixture whose envelope falls as d⁻², which is how a Cauchy kernel arises as a
    mixture of Gaussians.
  - Coarse: 6.5 e-folds, from the grid's cold end to 6×10⁻⁴. Medium: 2.0 [1.0×10⁻³, 6.9×10⁻³]. Fine: 2.45
    [9.5×10⁻³, 0.099].
- **The weights place each scale's stages along T but don't set the medium stage's width.** That width is 2.6 e-folds
  predicted at every exponent from 0 to 3, and comes from the order of cuts inside the K = 320 graph. So the spacing
  between levels is a design choice; the widths within a scale are the data's.
- **`HierarchyEom` mixes levels on this T-stack.** By excess of mass it keeps one medium cluster whole, plus about 20
  fine ones, with 55 points unassigned. The hierarchy is in the T-stack, but this resolver doesn't read it out as
  levels.
- **Cost.** About 30 minutes for one 141-temperature, 4-replica sweep at N = 1,200 under load, against seconds for one
  small-K graph.
- **One pass, one seed, one spread: exploration, not a basis for defaults.**

### 12.28 The stopping experiments on BlattHierarchy

**The setup.**
- **The schedule.** n₀ = 10 and V = 5 (289 points) over [10⁻⁶, 0.3], 12.6 e-folds, set from S₂: the cold end sits
  below the coarse split, the hot end past the melt.
- **The sampling.** 8 replicas × 2,000 cycles at q = 20, seeds 42 (main) and 4242 (independent).
- **Two graphs.** Cauchy K = 5, which shows all three levels; and Gaussian K = 10, the pipeline's default graph, which
  shows only the fine splits' cold tail and the melt.
- **The readouts.** Default BARS on FkReduced, magnetization variance and heat capacity on every volley. The floor uses
  n = 5% of N (60), as for toy and iris.

**The curves (Cauchy K = 5).**
- **Heat capacity is unreadable below about 10⁻⁴.** It's (⟨E²⟩ − ⟨E⟩²)/T² from running sums: the variance is lost
  to cancellation and then multiplied by 1/T². On the Gaussian graph the readings go negative. The dashboard leaves it
  out there.
- **The hierarchy shows mostly as steps.**
  - Magnetization variance has one big bump, at the coarse split: 0.069 at 4.2–4.8×10⁻⁶. The medium splits leave only
    a shoulder, and the fine splits don't show, because the variance follows the largest clusters and a fine cluster
    is 4% of N.
  - FkReduced climbs to 265 across the coarse and medium splits, sits near 165 across the medium stage, falls to
    about 48 across the fine splits, then melts.
  - Heat capacity peaks at the melt (0.114, FWHM 0.97 e-folds), with a shoulder at the fine splits: about 46 at
    3.2×10⁻³, under 2% of the melt's height.
- **The spanning-forest S₂ bound is nearly exact,** as blocks on a tree of repair edges would make it: 0.585 against
  0.594 at 8×10⁻⁶, and 0.1688 against 0.1686 on the medium plateau. 5 of the 289 points sit more than 3 standard
  errors above S₂, about what t-tails on 7 degrees of freedom give.

**E4 registration.**
- **The range-relative gate finds one bump per curve.** At 10% of the range and 4 standard errors, it finds:
  - FkReduced's broad hump at 1.3×10⁻⁵ (FWHM 6.2 e-folds);
  - the coarse split in magnetization variance at 4.2×10⁻⁶ (1.43);
  - the melt in heat capacity.
- **BARS registers all three by volley 1,** at 19 points.
- **Lowering the gate to 2% adds nothing that registers:** only FkReduced's plateau edge and a 0.05-e-fold shoulder,
  neither of which BARS registers.
- **The medium and fine splits never become bumps under a range-relative gate,** because each curve's largest feature
  sets the range (C33).

**C12, two quiet volleys.** On the Cauchy graph it stops at volley 3 for FkReduced and magnetization variance, and at
volley 2 for heat capacity. On the Gaussian graph: volleys 3 and 2, and 5 for heat capacity, whose cold-end noise keeps
it surprised.

**The descending S₂ test.** On the Cauchy graph, the blocks left open at each volley:

| Volley | Open blocks (T range, widest localized event) |
|---|---|
| 1 | [10⁻⁶, 2.7×10⁻⁴] 0.70; [0.0011, 0.149] 0.70 |
| 2 | [10⁻⁶, 1.9×10⁻⁴] 0.35; [0.0011, 0.0128] 0.35; [0.0258, 0.105] 0.35 |
| 3 | [1.2×10⁻⁶, 1.4×10⁻⁴] 0.18; [0.0013, 0.0076] 0.18 |
| 4 | [1.3×10⁻⁶, 1.0×10⁻⁴] 0.09; [0.0013, 0.0053] 0.18 |
| 5 | [1.4×10⁻⁶, 1.0×10⁻⁴] 0.09; [0.0015, 0.0045] 0.18; two narrow undecided blocks either side |

- **Validity.** 287 quiet certifications on the main sweep, none contradicted by the independent sweep. The two sweeps
  agree on 97% of interval states at volley 5.
- **The coarse and medium events merge into one block.** Two blocks joined by one edge of coupling C share an SW
  cluster with probability ≈ C/(qT) once T ≫ C. That tail keeps S₂ falling at about the floor's rate per finest
  interval right through the short coarse stage.
- **The fine splits** are localized to 0.18 e-folds by volley 4.
- **The melt is certified quiet from volley 3.** Each fine cluster's 50 points sit under n = 60, so its dissolving
  counts as peripheral. A floor set from n = 25 would track it.
- **On the Gaussian K = 10 graph,** everything is quiet by volley 4.

**What it says about stopping on hierarchical data.**
- **A bump-based minimum is set by each curve's largest feature.** E4's first registration sees only that. The smaller
  levels' steps and shoulders would need a scale-relative prominence (on the curve's log, or against a local range), or
  a split-rate channel −dS₂/d ln T computed from each volley's own points, so that each split gets a bump of its own.
- **The descending test sees every level as active intervals, but its floor sets which ones count.** With n at 5% of
  N, the 50-point fine clusters' events are peripheral.
- **The rules disagree by a volley here.** Two quiet volleys stops at volley 3, one volley before the descending test
  has localized the fine splits.
- **A stopping rule can't find what the graph removed.** On the Gaussian K = 10 graph the test goes quiet by volley 4
  because the coarse and medium levels aren't in the T-stack at all. So the graph choice (§12.27) comes before the
  stopping rule.
- **One spread and one seed pair: exploration.**

### 12.29 The lever grid beyond iris: AnisotropicGaussian, BlattHierarchy's spreads and Landsat

The user dropped iris as too limited and asked for the same SPC-only levers on the datasets in the repo.

**The run.**
- **The grid.** K ∈ {5, 10} × five couplings (Gaussian, Cauchy, LMP, shared neighbours, mutual reachability) ×
  q ∈ {20, 100}. 141 temperatures over [10⁻⁶, 3], 4 replicas × 1,000 cycles, one seed.
- **The scores, per label level, by BWD's rule.**
  - **A stage:** the partition has exactly k real clusters, each holding at least 0.4 of the level's smallest class
    (iris's 20 of 50), with k distinct majority labels.
  - **Best matched share:** each class is credited once, by its largest real cluster.
  - **`HierarchyEom`'s pick:** minimum cluster size N/50, and whether its selection matches the level.

**A caveat that changes how the stage widths read (C34).**
- **The Gaussian graphs lose the MST repair edges whose couplings underflow** (§12.27). The shared-neighbour and
  mutual-reachability graphs here reuse the Gaussian graph's edge set, so they lose them too.
- **Where classes are far apart, these graphs start out disconnected** at the grid's cold end: S₂ there is 0.333 for the
  three isotropic classes and 0.167 for BlattHierarchy's six medium clusters. Their stage begins at the end of the grid,
  so its width measures the grid, not a coupling.
- **The Cauchy graphs stay connected** (S₂ = 1 at the cold end) and give the honest widths.

**AnisotropicGaussian.**
- **The generator's seed.** Generator seed 55 spreads the three mean directions evenly. Seed 42, the default, puts two
  means 0.53–0.59 apart at radius 4, so at a = 1 two of its classes are the same distribution.
- **a = 1 (means 6.9σ apart).** Every lever except LMP at K = 5 finds the three classes, with matched 0.998, and EOM
  picks three. On the connected Cauchy graph the stage is 3.0–4.2 e-folds.
- **a = 3 and a = 5.** No lever finds three. The best are slivers, with matched 0.55: 0.11 e-folds (mutual
  reachability, K = 10, a = 3) and 0.21 (shared neighbours, K = 5, a = 5). EOM returns one to three clusters.
- **Elongated clusters whose long axes reach toward each other leave no density dip at the KNN scale.** This is the
  GMM's case: it's decided by shape, which a graph built on distances alone doesn't see. The Bayes accuracy under the
  generator's true model isn't computed yet, so how much of the loss is unavoidable is open.

**BlattHierarchy across leaf spread** (stage e-folds at q = 20; spreads 0.3 and 0.45 read alike):

| Spread | Gaussian K = 5, 10 | Cauchy K = 5, 10 | Others | `HierarchyEom` |
|---|---|---|---|---|
| 0.15 | fine 6.0–6.1, from the cold end | coarse 1.9, medium 4.3–4.5, fine 1.9–3.1 | LMP K = 10: fine 12.1; shared neighbours and mutual reachability: medium plus fine | the 24 fine clusters, except LMP K = 5 |
| 0.3, 0.45 | medium 9.6–11.4; fine gone | coarse 2.1–2.6, medium 5.0–6.4; fine gone | medium 8–12; fine gone | the 6 medium clusters on most graphs |

- **At spread 0.3 the fine clusters stop separating on every graph.** Their centres are 1.13 apart, which is 3.8σ.
- **Only Cauchy shows the coarse pair,** because it's the only kernel whose repair edges survive.
- **EOM picks the finest level each graph resolves,** never the coarse pair.

**Landsat** (all 6,435 points, 36 raw features):
- **No lever finds the six classes, or anything near them, at any temperature.**
  - Every graph except LMP is connected at the cold end, and that one cluster sheds and melts without splitting.
  - The best matched share is 0.24–0.41: one giant cluster led by one class.
  - EOM returns one or two clusters.
- **The remaining levers are in modelling the data, not the graph.** The 36 features are a 3×3 pixel neighbourhood × 4
  spectral bands. Candidates: the centre pixel's four bands, standardization, or a projection.

**Across datasets.**
- q = 100 against 20 moves stage widths by under 10% everywhere, as on iris.
- LMP at K = 5 fragments every dataset (S₂ 0.01–0.03 at the cold end), as on iris. At K = 10 it behaves.
- **One pass, one seed: exploration.**

---

## 13. Round 2, 2026-10-30/31: reopening round 1's closures

The user reopened what round 1 closed, as an adversarial round with new capabilities in hand. Round 2 was discussion: it
ran no experiments (one quantile table was computed), and it changed no code. Where the user decided something, the
entry says so and gives the date; everything else is open, with the experiment that would settle it. Experiments
continue round 1's numbering (E6–E19, §13.12). New claims are C35–C57 in §7.

**What round 1 did not have**, all on `main` by 2026-10-30:
- **The per-draw record** on `Accumulator`: `EnergyPerDraw`, `MagPerDraw`, `SumSqClusterSizesPerDraw`,
  `MaxClusterSizePerDraw` (`bc70bf2`); the burn-in trace (`1322e47`); the exact cluster-size histogram with
  `Graphs.Observables.ClusterSizeSums`, which gives S₂, F_n at any floor and ⟨Σ c ln c⟩ (`d7269ea`).
- **Replica spread** in `SweepCurves.ByTemperatureWithSpread` (`96de69d`); the Binder cumulant (`f542951`); the energy
  moments and the energy cumulant V (`c50b273`).
- **Within-run Monte Carlo errors** (`MonteCarloError`, `622a51c`), each matched against the spread across SW
  replicas: C_v's; Var(m)'s; and χ_FK's, which over N is S₂'s.
- **On the samplers side, not wired to SPC:** `ChainDiagnostics` (R̂, ESS); the convergence verdict on every ensemble
  run and on BARS (`e8547d3`, `1c26dcd`, N14), with groups of functionals and a stopping scope; `LadderEvidence`; and
  the flat-histogram engine (`src/maths/samplers/flathistogram`: SAMC learning, WHAM, reweighting to any b; Phases 1–2
  built, SPC's adapter is Phase 3 and not built).

### 13.1 What round 1 closed, and what round 2 did with each

The inventory was taken before arguing anything. "Retired" means made moot by the reframing of §13.3, not refuted.

| # | Round 1's position (where) | Round 2 |
|---|---|---|
| 1 | D_J replaced by S₂ as the certificate (§12.3–12.5) | Stands; the size-blindness unpacked (§13.5) |
| 2 | Argon's D_J gate and quadrature ratio R dropped (§12.9) | R's mechanism reused, in S₂'s currency, as a resolution test (§13.5) |
| 3 | S₂ as the currency; floor n = 5% of N; F_n parked as engine work (§12.4, §12.7) | Reopened: F_n and the information currency are free now (§13.5) |
| 4 | The descending test's α over levels, by a union bound; Welch SE on 8 replicas (§12.17) | Simplified to one grid's Bonferroni; the SE source reopened (§13.5) |
| 5 | Splits told from shedding by BARS's shape (C21, §12.7) | The information currency resists shedding (§13.5) |
| 6 | A stop certifies the size floor, not every χ bump (§12.17) | Stands; the floor restated as a margin (§13.7) |
| 7 | Var(m) detects, FkReduced gives spans, S₂ covers events, C_v out of scope (§12.15) | Not reached as a whole; Var(Σc²) noted as a new candidate (§13.9) |
| 8 | Argon's Gate 2, slope consistency: never tested | Reworked without the spline, as the closure test (§13.5) |
| 9 | Replicate weights shelved (C29, §12.18) | A diagnosis for the settings pass (§13.9) |
| 10 | Readout extensions parked: plateaus, cliffs, split rate, scale-relative prominence (§12.16, C33) | Laid out for the settings pass (§13.9) |
| 11 | OQ7/OQ8 parked with the readout design | Machinery exists (N14); the decision stays with the settings pass (§13.9) |
| 12 | Argon's Gates 3–4 (posterior stability, knot saturation): not adopted | Moved to BARS's trust criterion (§13.8) |
| 13 | Two quiet volleys kept as a soft check (C12) | Retired |
| 14 | One afterburn volley (§12.12) | Retired as a BARS clause; given a mechanism by the split ratio (§13.5) |
| 15 | A volley minimum from the narrowest feature on the worst lattice phase (C27) | Recast as the minimum density (§13.4) |
| 16 | Conformal Bayes as a check, never run (§2) | Future work, laid out (§13.10) |
| 17 | Fisher zeros as explanation only (C7) | Partly reopened: local widths from cumulants (§13.5) |
| 18 | Reweighting out of reach at D_J > 4 (§12.13) | A catch recorded for FK observables (§13.2); otherwise not reached |
| 19 | SW's bias "mostly moot"; C14 withdrawn (§1) | Reopened as the equilibration gate (§13.5, §13.6) |
| 20 | Open intervals need replicates, not volleys; C28's noise floor | Cycles, replicas and the SE source worked through (§13.5) |
| 21 | Global uniform refinement (the user's position, never pressure-tested) | Pressure-tested; the user's position held (§13.3) |
| 22 | The bracket (Q5): coverage checks only (C19, C23) | Not reached |
| 23 | Regime B (Q6) unanswered; the re-graphed subset hypothesis (§12.16, §12.28) | Not reached |
| 24 | Persistence in levels against lifetimes in ln T (§12.21–12.22) | Not reached |

Two observations from taking it:
- **The synthesis came before half the findings.** §12.19 was written before §12.20–12.29, so C30 (stages from the
  graph), C33 (one bump per curve on hierarchical data) and the BlattHierarchy runs never fed back into the rule.
- **Three of argon's gates were dropped without a test.** Gate 2 (slope consistency) and Gates 3–4 (posterior and knot
  stability) are absent from §5–§12; only Gate 1 and the quadrature ratio were measured.

### 13.2 Catches in the new capabilities

Checked in the code while taking the inventory.
- **The recorded energy is the spin energy H, which is not the β-conjugate of an FK observable (C35).**
  - For a function f of the bonds ω (Σc², c_max), the random-cluster weight gives
    d⟨f⟩/dβ = Cov(f, Σ_e J_e ω_e/p_e), with p_e = 1 − e^(−βJ_e). That is §12.6's formula with p_e′ = J_e(1 − p_e).
  - −Cov(f, H) is a different number. On one edge, take f the bond's indicator, whose mean is
    φ = p/(p + q(1 − p)). The spin route gives J(1 − 1/q)·φ(1 − φ); the true slope dφ/dβ is J·φ(1 − φ)/p.
  - S₂'s slope therefore needs one of two columns the record lacks: B = Σ_e J_e ω_e/p_e over the draw's bonds, or the
    colour-class sum Σ_s N_s² on the same spins as H. The second works because S₂ = (q⟨Σ_s N_s²⟩/N² − 1)/(q − 1), a
    spin observable, whose slope is −Cov(Σ_s N_s², H). Σc² is that estimator Rao–Blackwellized:
    E[Σ_s N_s² | ω] = (1 − 1/q)Σc² + N²/q.
  - The same catch applies to reweighting. S₂ and FkReduced can't be reweighted from H alone; a finite step needs
    Σ_{e∈ω} ln(p_e(β′)/p_e(β)), which is not one scalar when the couplings differ.
- **m and E describe different spins.** The chip's tests pin m to the spins leaving a draw and E to the spins entering
  it (`SwDrawRecordTests`). A same-state pair is (m_t, E_{t+1}). Spin observables such as Var(m) get their slopes from
  today's record through that pairing.
- **C_v is still reduced from running sums** (`SweepProfile`: ⟨E²⟩ − ⟨E⟩² from the pooled sums), so §12.28's
  cancellation below 10⁻⁴ remains. The record allows the two-pass form, a change to the view only.
- **BARS's weighted model keeps the unweighted g-prior with the weighted σ²** (`WeightedNormalModel`, its decision Q2),
  so the mechanism C29 suspects is still in the code. That code is in `src/maths`, outside this thread.

### 13.3 The reframing (decided by the user, 2026-10-30)

**Decisions.**
1. **Bisection is not a requirement.** It was a means to keep the number of temperatures small, building the curve up
   from few points. Points still accumulate by nested uniform refinement.
2. **The question is when a BARS fit on a given grid can be trusted** to say whether features of interest exist, and
   where. The dense pass for the ranges that matter to clustering is a separate question. The user's framing: this is
   the same question a dense sweep of the old kind faces.
3. **The reconnaissance grid stays uniform,** anchored at both ends of the bracket. Adaptive or uneven placement is
   rejected.
4. **The stopping criterion uses no BARS.** Something else says when to stop; BARS then measures the features on a fit
   that is already trusted.

**Decision 3: the arguments.**
- *Against (this round, withdrawn).* Points could go where the active intervals are, since a certified-quiet interval
  needs nothing more: cost would scale with the features' total width, not with the window over the narrowest one. The
  descending test's hereditary quiet guards against tunnel vision for events at the floor or above.
- *For (the user).* Adaptivity adds no certainty, and uneven spacing changes the fit in ways that are hard to predict.
  Its mechanism, made precise here: the likelihood principle makes an adaptive design ignorable only under a correct
  model, and BARS isn't one. Its single σ² is shared by every point, so a densely sampled stretch sets the noise for
  the whole curve (C29's route), and the knot prior's pull trades off against the local density. The repo has seen
  design-dependence downstream: `LineagePersistence`'s selections moved with the grid's density (§12.22). Reconnaissance
  is cheap (the 289-point toy sweep took 251 s), so the cost argument is weak.
- *Outcome.* The pass stays uniform.

**On "a uniform grid with BARS guarantees the features emerge".** Agreed in the limit. Z(β) has no real zeros at finite
N, so refinement converges as h → 0. But analyticity gives no rate without the strip's width, the distance to the
nearest Fisher zero, which is the unknown. Every finite system is well behaved, and that bounds none of them: melts
sharpen with cluster size (ΔS ≈ (n_c − 1) ln q), and at q = 20 transitions behave first-order, with zeros approaching
the axis as N grows. The guarantee also covers only the bracket's inside (C22). This is why a stopping criterion is
needed at all.

**On "once the peak is resolved, the rest of the curve is".** True when the peak is the narrowest feature of interest.
Iris's minor melt (FWHM 0.09 e-folds) registered only at 289 points, long after the main peak; BlattHierarchy's medium
and fine splits never registered as bumps (C33). The user's reply: the aim is arbitrary systems, whose minimum density
moves with how volatile or complex they are (§13.4).

**What decision 4 does to §12.19.**
- Two of its stop clauses ran through BARS: "every active block contains something the readout registered", and the
  afterburn "past the last registration". Under decision 4 they leave the stopping rule. This also clears the
  circularity of a fit vouching for itself, the principle of validation independence.
- The volley-sequential pieces are retired with decision 1: the α spent over levels, two quiet volleys, and the volley
  minimum. On one grid, α is split over that grid's intervals.
- BARS's own reliability becomes a separate criterion on the measurement side (§13.8).

### 13.4 The minimum density, abstractly

**What it is.** Each stretch of the curve needs points in proportion to the width w of the features there, so the grid
as a whole is priced by the narrowest: n ≈ c·E/w_min, with E the window in e-folds (§3) and c points per feature width.
Round 1 measured c ≈ 1 for BARS to register a bump and about 2 to place it (C26), planned on the worst lattice phase
(C27). The precise form of "volatility" is the nearest partition-function zero's distance from the real axis: it sets
the curve's strip of analyticity, which is its local bandwidth (§4).

**The point counts round 1 measured**, over a 5.97 e-fold window:

| Job | Points | Source |
|---|---|---|
| First registration of each main bump | 10–37 (v0–v2 of the n₀ = 10 schedule) | E4, §12.14 |
| Iris's minor melt (FWHM 0.09 e-folds) | 289 | §12.14 |
| Default BARS fits at the noise between two independent sweeps | about 145 | C28, §12.18 |
| D_J ≤ 4 on every toy interval | about 400 | E2, §12.9 |
| Thread I's a priori count | 17 | §3; refuted for variance curves by E1 |

C28's 145 is a crossover with measurement noise at one budget (8 replicas × 2,000 cycles) and one window width. It
says more points stopped paying there, not that the grid had resolved the curve. A wider window needs more:
BlattHierarchy's 12.6 e-folds at 145 points is h ≈ 0.087, twice as coarse.

**Three ways to know a grid is dense enough.** For an arbitrary system w_min belongs to a curve not yet seen, and a fit
alone can't certify what lies between its points (§2). So:
- **(a) Bound w_min before sampling, from the system.** Weak in general. C1's switch width bounds splits but not melts:
  melts and background-mediated splits ran 3–9× narrower than a rigid split's bump (E1), yet melts were far wider than
  the rigid-melt 2.2/((n_c − 1) ln q). A melt's width
  may be set by the spread of the couplings inside its cluster, collectively bound; that is a hypothesis (E13). The
  graph-only pilots (C23's spanning-tree bound, C30's block model) predict where stages sit; whether they predict widths
  is untested. Use: a budget prior.
- **(b) Measure it from the samples.** That needs a second look wherever the first was not enough.
- **(c) A monotone companion observable** that makes hidden features impossible rather than unlikely: S₂ and every
  superadditive cluster functional, monotone in β for ferromagnetic Potts on any graph (C17, C18).

A one-shot guarantee on a fixed grid can come only from (a) or (c). Under decision 4, (b) must be read from the samples
without BARS (§13.5).

**Where "arbitrary" breaks.**
- **Signed couplings.** The comparison inequality behind C17 needs every J ≥ 0. Frustrated SPC has no known monotone
  companion, so (c) fails there, leaving (a), (b) and holdouts. At q = 2 a hot-side envelope survives (§13.14). Whether frustrated systems are in
  scope is open (§13.12).
- **Non-equilibrium.** Monotonicity holds for the true means; a stuck replica can break it in the data (§13.6).
- **Below the floor,** by construction: the floor is the scale of interest.

### 13.5 A certification stack without BARS (proposed; nothing decided)

| Stage | Question | Tool | State |
|---|---|---|---|
| Equilibration | Can each temperature be trusted? | R̂ across replicas; the replica outlyingness test; per-replica against pooled V (§13.6); two starts (§13.14, C46) | Views over built pieces; an ordered start is a small engine change |
| Endpoints | Is each grid point's partition decided? | Replica agreement, or the per-edge SE (§13.6) | Views; per-edge counts are an option |
| Quiet intervals | Is anything significant missing? | A monotone currency, against a margin | Built |
| Active intervals | Is each event resolved? | The split ratio at each refinement (means only); the closure test from slopes | Split ratio: views. Closure: built for energy and Var(m); S₂ needs a new column |

The stop: every interval quiet or resolved, and every endpoint decided. Then BARS measures. What it would certify: no
change at or above the margin hides in a quiet interval; every active interval is resolved at its parent's scale; and
each grid point's partition is reproducible across replicas.

**Quiet intervals: the currency and D_J.**
- *D_J stands as retired, and why.* D_J = Δβ·(⟨E⟩_{β₁} − ⟨E⟩_{β₂}) is in nats, and where σ_E is roughly constant,
  √D_J ≈ Δ⟨E⟩/σ_E: how many energy standard deviations apart the endpoints' energy distributions sit. The toy's
  largest, 155 at v6 (h = 0.093), puts them about 12σ apart; the argon gate's 4 is about 2σ. D_J grows with N, since
  every small event adds its latent heat (iris peaks at 6.5; the ratio of maxima, 24, tracks the ratio of point counts,
  21). C11's threshold is absolute, a few nats whatever N is, so a per-interval D_J test loses signal against
  background as N grows. Dividing by N would make the threshold fall with N and void the guarantee. A size-aware
  background model (§12.3's 2.8ρ(Δ ln T)²) needs the event density ρ, which isn't known in advance.
- *The information currency (C36).* With H(P) = ln N − (1/N)·Σ_k c_k ln c_k the entropy of a partition, nested
  partitions have variation of information VI = H(fine) − H(coarse) (Meilă's metric on partitions, cited from memory).
  Monotone coupling lets the hot draw refine the cold one, so
  (⟨Σ c ln c⟩_cold − ⟨Σ c ln c⟩_hot)/N is the expected VI between the endpoint partitions. The difference of means
  doesn't depend on the coupling. It's monotone (C18), endpoint-only, and available through `SizeLogSize`.
- *The currencies are partition metrics:* S₂ counts pairs (the Rand index's currency), ⟨Σ c ln c⟩ measures information
  (VI), F_n counts mass above a floor.

  | Event | S₂ adds | ⟨Σ c ln c⟩/N adds |
  |---|---|---|
  | One point leaves a cluster of size a | 2a/N² | about (ln a + 1)/N |
  | Two n-clusters merge | 2n²/N² | 2n ln 2/N |

  On the toy, under S₂ one residue point leaving the 2,500-point cluster outweighs a merge of two 30-point clusters by
  about 3 to 1 (§12.7). Under the information currency the merge wins by about 4.7 to 1 (60 ln 2 = 41.6 against 8.8).
  Shedding counts logarithmically and merges linearly in n, so it resists shedding without a floor while staying
  size-aware.
- *One grid, one test.* With bisection retired, α is split over the grid's intervals (Bonferroni), not spent over
  levels.

**Active intervals: two resolution tests.**
- *The closure test (C41).* Write r = −dS₂/dβ ≥ 0, the density of merges, so ΔS₂ = ∫r dβ exactly. Slopes at the grid
  points are cumulants (§13.2). An interval is resolved when the trapezoid of its endpoint slopes matches the measured
  ΔS₂ within error. The relative mismatch shrinks like h² when the grid resolves the curve; a split-rate peak hidden
  inside makes ΔS₂ much larger than the trapezoid; a shoulder shows as curvature. It needs no count of features.
  - *A reversal of round 1.* §12.9 set aside argon's energy closure because its departures "follow σ_E²'s curvature at
    the events". For the reframed question, curvature the grid misses is what "not enough points" means. Moved to S₂,
    the test reads resolution in the currency clustering cares about. It joins argon's Gate 1 (an exact integral) and
    Gate 2 (measured slopes) without a spline.
  - *What's buildable.* Energy: the slope is −Var(E), argon's original closure, on today's record with C_v's error, but
    size-blind. Var(m): its slope is −Cov(m², H) + 2⟨m⟩·Cov(m, H), on today's record through (m_t, E_{t+1}). S₂: one
    new number per draw (§13.2), an engine change in SPC (the cycle, the record, an SPCX version), and the user's call.
  - *Limits.* A peak whose integral sits below ΔS₂'s noise passes: the floor again, as a resolution floor. Covariances
    react to a stuck replica before means do, so the test needs R̂ ≈ 1 first.
- *The split ratio under nested uniform refinement (C39).* Refining a uniform grid splits each parent's increment
  exactly between its children (ΔS₂ telescopes, §12.5). On active parents, take ρ = ΔS₂(left child)/ΔS₂(parent).
  - Resolved, the parent's mass is spread smoothly and ρ ≈ ½. For a split rate locally linear across a parent of width
    H, ρ = ½ − r₁H/(8r₀), so |ρ − ½| measures the parent's width against the scale on which the split rate varies.
  - An event narrower than the grid puts its whole step in one child: ρ ≈ 0 or 1.
  - A threshold such as |ρ − ½| ≤ ¼, with its noise from the within-run SEs, needs no BARS, no slopes and no new
    column. Every currency telescopes, so it works for ⟨Σ c ln c⟩ and F_n too.
  - It gives the user's afterburn (§12.12) a mechanism: a grid can be certified as resolved only once its refinement
    has run, whose midpoints certify the parent's scale.
  - *Gaps.* A step can sit inside the new midpoint's small window by luck and pass, with chance about its width over h;
    the check repeats at each refinement. It certifies the parent's scale, not the children's.

**The cumulants' role.** The energy cumulant V and the Binder cumulant flag a grid point that sits inside a first-order
switch. There, the gap between the energy histogram's two peaks gives the latent heat ΔE, and the switch's width in ln T
is about 2.2·T/ΔE (C1 with ΔS = ΔE/T*); C2's nearest zero sits at Im β₁ = π/ΔE. That is a local width without BARS for
any feature that has a point on it, and it partly reopens C7: the zero is estimable locally once a point lands in the
switch's window. The per-draw energies also give ⟨e^(−iτE)⟩ at every point, the characteristic function whose zeros
Monte Carlo studies of Fisher zeros track.

**Noise: cycles, replicas and the SE source.**
- *Scaling.* SE ≈ σ·√(2τ_int/(replicas × cycles)). From 2,000 to 4,000 cycles every SE falls by √2, if burn-in is
  adequate. Cost per temperature: 8 × (1,000 + 4,000) = 40k sweeps against 24k now; 16 × 2,000 buys the same SE for
  48k, since burn-in is paid per replica. Cycles are cheaper; replicas buy R̂ and the exchangeable units §13.10 needs.
- *What it does.* The test's band narrows by 29%. Only intervals whose true ΔS₂ is near the floor change state: at the
  main budget, median SE(ΔS₂) was 0.0003–0.001 on the toy against a floor of 0.005.
- *The quantile matters more.* §12.17 used Welch t quantiles at about 14 degrees of freedom (equal variances; down to 7
  otherwise). Per-interval α falls fast across the levels, and t sits far above z there. Computed here, assuming
  one-sided quantiles at the per-interval α:

  | Volley | Intervals | Per-interval α | z | t₁₄ | t₇ |
  |---|---|---|---|---|---|
  | v0 | 9 | 3.4×10⁻³ | 2.71 | 3.17 | 3.80 |
  | v3 | 72 | 2.6×10⁻⁵ | 4.04 | 5.72 | 8.71 |
  | v5 | 288 | 2.9×10⁻⁶ | 4.53 | 7.04 | 12.15 |

  The within-run SE takes its error from an ESS in the hundreds or more, so it uses z.
- *A worked example, from round 1's iris numbers.* Iris's stage-1 plateau sheds about 0.1 of S₂ over two e-folds:
  about 0.001 per interval at v5 (h = 0.021), against a floor of 0.0057. Certifying it quiet needs q·SE < 0.0047, with
  median SE(ΔS₂) of 0.0006–0.0015.

  | Budget | SE source | q·SE | Plateau intervals certified |
  |---|---|---|---|
  | 8 × 2,000 | Welch (t₁₄ = 7.04) | 0.004–0.011 | few (what §12.17 saw) |
  | 8 × 4,000 | Welch | 0.003–0.0075 | roughly half |
  | 8 × 2,000 | within-run (z = 4.53) | 0.0027–0.0068 | roughly half |
  | 8 × 4,000 | within-run | 0.0019–0.0048 | nearly all |

  Rough, from the median range; the direction holds. Switching the SE source is worth as much as doubling the cycles,
  and costs nothing, but it trusts the chain's mixing: use the within-run SE where R̂ ≈ 1, and the replica spread or
  more replicas where it isn't. It errs exactly where τ_int is largest, at the edges of active blocks near transitions.
- *Depth.* An event spread over many intervals gives each a ΔS₂ ∝ h while the quantile rises, so holding it above the
  noise one level deeper takes about 4.5× the draws. That is C25's loss of power in cycles, and why narrowest-over-
  threshold localization reports a spread event at the coarser width where it still clears the floor.
- *Unchanged by cycles:* a stuck replica (§13.6), and an interval whose true ΔS₂ sits at the floor.

### 13.6 Replicas: what they carry, and how they compose

**Three kinds of disagreement**, which round 1 treated as one:
1. *Intrinsic.* At a fixed T a partition is a random object, so two draws differ on undecided pairs even at
   equilibrium. It never shrinks with draws; it measures the ensemble's own indecision.
2. *Estimation.* The replicas' averages differ by Monte Carlo error, shrinking as 1/√draws.
3. *Non-ergodicity.* Replicas settled in different basins disagree until one tunnels across. Near a q = 20
   transition this can outlast a run, in the region the stopping problem cares about most.

Per-draw labels never converge (1); averages do (2), unless (3).

**The composition rules.**
- Linear functionals of the measure (S₂, ⟨E⟩, each edge's co-membership τ_e) pool across replicas in any order.
- Labels never compose, since colours are arbitrary. Only label-invariant quantities do: co-memberships, overlaps,
  partition distances.
- Nonlinear reductions of the ensemble pool first, then reduce, as Var(m) and C_v already do.
- *The rule that needs replicas (C37).* A product of two independent replicas' estimates is unbiased for the product of
  expectations, E[τ̂ᵃ_e·τ̂ᵇ_e] = τ_e², where one chain's τ̂_e² is biased upward by its own variance: the U-statistic, or
  cross-fitting, idea.

**What it gives.**
- *Pair indecision* Σ_e τ_e(1 − τ_e), the total Bernoulli variance of the edges' connectivities. It is zero on a crisp
  plateau and peaks where edges sit near BWD's ½, where sampling noise can flip an edge's side; cross-replica products
  estimate it without bias. Its parents Σ_e τ_e and Σ_e τ_e² are both monotone in β, since each τ_e ∈ [0, 1] is, so
  both are endpoint certificates. It needs the per-edge co-membership option and two replicas; the accumulator counts
  each edge on one slot only (§12.20). Not to be confused with `LineagePersistence`'s `Decidedness`, the mean
  co-membership over a cluster's internal edges.
- *The partition sandwich (C38).* With every τ_e monotone, BWD's θ-partition at any T inside an interval lies between
  the endpoint partitions, in expectation (§12.21's merge tree, used as a certificate). If both endpoints keep the same
  edges above θ, the clustering readout can't change inside: the interval is certified in the currency clustering reads.
  The intervals where edges cross θ are where the T-stack changes, so they name the dense pass's windows. Noise near θ
  breaks nesting in the data; the per-edge SE says which edges are undecided, as `HierarchyEom`'s nesting gate does.
- *Consensus over replica readouts.* Consensus over draws is SPC's readout already: pooled co-memberships are the
  co-association matrix, and BWD's rule is its majority cut. New information comes from cutting each replica's own
  co-memberships into a partition and comparing the R partitions. Each is built from averages, so (1) has washed out
  and what remains is (2) and (3).
  - *Votes against pooling.* Votes per edge are robust (a stuck replica counts once) but weak: with 8 replicas,
    unanimity bounds an edge's per-replica error rate only below 0.31 (95%, exact). Pooled evidence is efficient but a
    stuck replica contaminates it. They keep different information, so both: pooling as the test, votes as the check.
  - *Stuck replicas, detected.* A replica that mixes averages over both phases. If the replica partitions at one T fall
    into groups (say 5 against 3), the replicas sat in different phases all run. Clustering the R × R overlap matrix
    detects (3) specifically, from today's per-replica counts with the co-membership option on; the finer overlap
    distribution P(Q) needs per-draw partitions (S5).
  - *Reproducibility, not validity.* Replicas resample the chain on fixed data; agreement says another run would give
    the same partition, not that it is real. Resampling the data, as consensus clustering does (Monti et al. 2003,
    cited from memory), answers the second question.
- *Robust estimators.* Right for heavy tails, wrong for stuck replicas.
  - Near peaks the variance curves' per-replica estimates are skewed; a median-of-means or trimmed mean tames them, at
    a cost: the median keeps 2/π ≈ 64% of the mean's efficiency under Gaussian noise (SEs about 1.25× larger), and
    with 8 replicas its own SE is noisy.
  - A stuck replica isn't an outlier: its draws are correct samples from one phase, over-weighted because it never
    tunnelled. A robust centre picks the majority phase, set by the starts and the barriers rather than by equilibrium
    weights, and its tidy error bar hides the bias. The certificate would then certify through a transition. The
    repo ruled the same way for BARS tempering: "the failure that matters is the silent one" (bass-preparation brief,
    parked decisions of 2026-10-22).
  - *Why one chain can't see it (C42).* A replica stuck in a basin mixes well inside it: short τ, high ESS. ESS-weighted
    pooling (WHAM's effective draws) does not down-weight it either. Only comparison across replicas shows it.
  - *Detect, don't estimate.* The per-replica within-run SE sharpens detection: flag replica a when
    |x̄_a − median of the others|/√(se_a² + se_others²) is large. A flagged temperature is undecided in the
    certificate (no interval touching it is certified quiet) and marks a window. The remedy is sampling: longer runs,
    more replicas, or a barrier-crossing sampler (the flat-histogram engine names q > 4 Potts as a target; SPC's
    adapter is unbuilt). Dropping the flagged replica and estimating from the rest is the robust mean again.
- *Divergences between replicas.* The energy cumulant V per replica against pooled: unimodal replicas (V ≈ 2/3) with a
  bimodal pool (V < 2/3) means replicas sit in different phases, caught by shape where R̂ on means catches location.
  VI between replica partitions is the information version of replica agreement.

### 13.7 Changepoints and thresholds from the data

- **Round 1 already used a changepoint method:** narrowest-over-threshold localization (§12.17), frequentist, with no
  prior or likelihood. The division of labour holds: the monotone currency certifies what is absent; changepoints
  locate where the mass sits.
- **The split ratio (§13.5)** is the threshold read from observed data that certifies resolution.
- **A threshold derived from replica noise can't certify absence (C40).** Certifying an interval quiet because its
  endpoint partitions differ less than replicas at one temperature do (by permutation, in VI) detects change well, but:
  failing to reject isn't certification; and the noise floor shrinks with draws, so more sampling would turn certified
  intervals active, making quiet a property of the budget rather than of the system. Certifying an absence needs a
  margin δ, the smallest change that matters (an equivalence test). The data decide relative to δ and can't supply it.
- **The margin can be stated in units that carry across datasets:** bits per point changed, in the information
  currency, rather than S₂'s 2n²/N².

### 13.8 BARS's own needs: a trust criterion for the measurement

BARS has its own sample-size needs, separate from the stopping rule. Round 1 traced both sides.
- **Too few points.** At 5 points even the zero-knot cubic fails the support gate and BARS refuses to start; 9 points
  was the first usable fit (§12.10). At 19 points the knot prior and basis mattered: Poisson(10) and the quadratic basis
  cut the error, and Poisson(10) registered iris's Var(m) peak a volley earlier than Poisson(5); by about 145 points
  the settings had stopped mattering (§12.18). An under-resolved feature spreads its peak mass: at 9 points the toy's
  split put it on three modes, none above 0.43 (§12.10).
- **Many points under the wrong noise model.** On heat capacity from 37 points up, knot R̂ reached 1.08–1.40 and ESS
  fell to 8–44; on iris the fit R̂ reached 2.95 and the knot count climbed to 11.6 (§12.14). One shared σ² against
  heteroscedastic SW noise, largest at the peaks, gives BARS noise structure to absorb with knots. Location intervals
  also turned overconfident at fine volleys.

**The checks, read per fit:**

| Check | Passes when | Round 1's failure it catches |
|---|---|---|
| Convergence | The verdict (N14) passes on the knot count and the readouts used | Heat-capacity R̂ up to 2.95 |
| The data dominate | The readout is stable across reasonable knot priors; KL(posterior on k ‖ prior on k) is well above zero | 19-point fits that depended on the prior |
| Knots saturate | E[k] levels off as nested grids grow (argon's Gate 4, read as a check on the noise model) | Iris's heat-capacity knot count climbing with n |
| Consistent with measured noise | Residuals look like noise against the within-run SEs; BARS's σ̂ agrees with them | The shared σ̂ undershooting at peaks (§12.11) |
| Features concentrated | Each feature's mass sits in one mode, at least 0.9 | Mass spread over three modes at 9 points |
| Points per feature | At least about 2 grid points across each feature's posterior width | Lucky landings at 0.2–0.4 points per FWHM (C27) |

The dense pass needs both the stopping rule and trust. Failures map to remedies: convergence, longer chains; the prior
dominating, more points; knots or noise, a better noise model. Trust never overrides the stopping rule.

**Severity (the user's call, 2026-10-30).** Over-fitting at high n is a minor threat in practice, and BARS's settings
will get defaults reconciled with the use case in a settings pass of its own; the use case isn't settled and depends on
other work. Round 1 supports the call for the curves in scope: the bad non-mixing was all on heat capacity, while Var(m)
peaked at R̂ 1.1–1.2 at 73–145 points and FkReduced showed nothing notable. The threats, ranked:
1. *Missing a feature that matters.* A premature stop or aliasing. Silent and irreversible, since the dense pass never
   samples what the stop missed. The stopping rule is aimed here.
2. *Stuck replicas at transitions.* Silent, and it corrupts the temperatures that matter. Detection exists (§13.6).
3. *Fits dominated by the prior at low n.* Visible through the checks; the fix is cheap, more points.
4. *Over-fitting at high n.* Visible through R̂ and the knot count, mild on the curves in scope; settings fix it.

The first two are the stopping problem; the last two are BARS's settings. Until the settings pass, the minimum kept is
the convergence verdict, plus a check that the readout doesn't move with the knot prior at low n. One residual on Var(m)
belongs to that pass: at fine volleys its location intervals were 0.00–0.04 e-folds wide and excluded the dense argmax
(§12.14), which only scoring against an independent sweep can judge.

### 13.9 BARS's settings: the options, laid out for the settings pass

Nothing here is decided; the user will settle defaults against the use case. The pass has a home: OQ14's single
designed pass over every efficiency default, with a criterion fixed before the run (bass-preparation brief), which the
stopping strategy OQ7 joins once the readout design exists. Round 1's sweep (§12.18: one knob at a time, two datasets,
scored against an independent sweep) was exploration, not a basis for defaults.

1. **The noise model.**
   - *Equal weights* (the default). Under-weights the precise flat stretches and over-weights the noisy peaks.
   - *Robust weights,* latent scale-mixture weights with a free σ² and the unweighted g-prior (decision Q2 in
     `WeightedNormalModel`). Right for outliers.
   - *Measured variances* (proposed): y_i ~ N(f(T_i), φ·s_i²), with s_i the within-run SE (built for Var(m), χ_FK and
     C_v) and a dispersion φ whose prior is centred at 1. Its unit-information prior would use the weighted information,
     mσ²(ZᵀWZ)⁻¹. The hypothesis for C29: §12.18's fixed-weights stand-in applied the robust model's prior to
     measured-variance weights, so the flat, precise stretches set σ² small and the prior shrank the peaks. Untested,
     and the code is in `src/maths`, outside this thread.
   - A measured-variance model is the precondition for BARS scaling with n (§13.8), and it gives the lack-of-fit check
     its reference.
2. **The knot prior.** Poisson(5) is the default. Poisson(10) was round 1's one consistent small gain: 0.95 of the
   default's median error, the most registrations (29 of 48) and better coverage (86% against 79%). A uniform prior up
   to 20 knots gained nothing. An idea for the pass: tie the expected knot count to the window and the features expected
   there (for instance from C30's stage map). The trust criterion's prior-sensitivity check reads this axis.
3. **The basis.** Cubic is the default. Quadratic recovered some coarse-volley error (toy Var(m) at 19 points, 0.080 →
   0.042) at a fit R̂ of 1.11, and had the most fits over R̂ 1.1 overall (18 of 36).
4. **The response scale.** The log response gave up held-out error (1.57×) and registrations (17 of 48, since the
   range-relative gate reads differently on a log scale). It gained the best location error (0.018 e-folds), the best
   coverage (88%) and the best convergence (7 fits over R̂ 1.1, against 14). It pairs naturally with a scale-relative
   prominence gate.
5. **The prominence gate.** The range-relative 10% gate misses iris's minor melt (about 5% above its neighbour) and
   every hierarchy level below a curve's largest feature (C33). Options: SE-aware prominence (E1's finder used 10% of
   the range and 4 SE together); scale-relative prominence, on the curve's log or against a local range; a split-rate
   channel, giving each split its own bump.
6. **The readout's features.** Today it reads maxima. Parked with the readout design: plateaus and cliffs (§12.16), S₂'s
   steepest points (the roots of its second derivative, a closed form the spline supports), and the split rate
   −dS₂/d ln T. The spans' clipping flags at the window's ends came back with the fix of BARS's two contract breaches
   (bass-preparation brief).
7. **Which curves BARS reads.** Var(m) for detection (§12.15); FkReduced for spans where a split births a second
   cluster; S₂ for steps, which as a monotone curve could take a shape-constrained fit, or be read through its
   derivative; and Var(Σc²), a new candidate. Argon's "estimator 3" spikes at every split, weighted by 2c₁c₂, rather
   than following the giant as Var(m) does. It was never a candidate in round 1, since only Σc²'s mean was recorded; the
   per-draw record gives it and its error. C_v stays out of scope.
8. **Mixing and run length.**
   - Tempering with 4 rungs gave 10 fits over R̂ 1.1 against 14, at 1.3× the time. The engine refuses tempering with a
     weight resampler, so measured weights with tempering need that combination allowed.
   - The relocation kernel and move schedule are regime-dependent (OQ14): DMGK's schedule at c = 0.4 won where the prior
     wants fewer knots than the data and lost where it wants more.
   - OQ7: which readouts gate an R̂ stop. The verdict's groups and stopping scope (N14) can now gate on a chosen group;
     for SPC that would be the peak count and peak location. The peak location's τ of 250–330 puts an ESS-gated stop
     near 30,000 draws per chain on peaked fits (bass-preparation brief), against today's default of 2,000.
9. **The support gate** didn't bind at round 1's spacings (0.5 and 0.25 left the errors unchanged).
10. **The pass's regimes, for SPC.** Sparse grids (10–37 points) and dense ones (145–289); peaked variance curves and
    monotone S₂; equal against measured-variance weights; hierarchical data (BlattHierarchy) beside single-transition
    data; scored against an independent sweep, as §12.18 did.

### 13.10 Conformal Bayes and resampled readouts: future work

**Where it sits.** On the trust side, not the stopping side: it uses BARS, which decision 4 keeps out of the stopping
rule, and its guarantee covers sampled temperatures, so it can't see between grid points. Its job comes after a stop:
checking that the fit's uncertainty is honest before features are read off it.

**The plan exists.** `issues/regression/bass/extensions-brief.md` lays out one layer over BARS's retained draws and the
unit map, at three levels:
1. *A new replicate at a measured temperature: conformal Bayes, the consumer.* Fong and Holmes, *Conformal Bayesian
   Computation* (NeurIPS 2021; arXiv 2106.06137; a local copy in `codex-scientiae/supellex-private/gauntlet/conformal-bayes/`).
   Add-one-in importance weights w_s ∝ p(y | x, θ_s) turn the retained draws into conformal prediction sets with no
   refits. Sweeping the candidate y gives a calibrated predictive distribution (Vovk, Shen, Manokhin and Xie 2019). The
   seam is built (OQ17: retained draws, the n × S matrix of pointwise log densities, the unit and stratum maps in
   `Pointwise.cs`, where SPC × BARS takes a replicate's observation as the unit and the temperature as the stratum); the
   consumer is not, deferred to this work (`docs/Maths/BayesianRegression.md`, the pointwise section).
2. *A new sweep's whole curve: conformal bands.* Lei, Rinaldo and Wasserman (2015); Diquigiovanni, Fontana and Vantini
   (arXiv 2106.01792). The nonconformity score is the curve's largest scaled residual, so the band widens where the
   posterior is uncertain.
3. *The readouts: posteriors by resampling units.* BayesBag (Huggins and Miller 2023); martingale posteriors (Fong,
   Holmes and Walker, *JRSS B* 85(5), 2023), uncertainty as missing data imputed by predictive resampling; Syring and
   Martin's calibration (E15 of that brief). The synthesis: refit BARS on resamples of replicate sweeps and pool the
   peak readouts its draws already carry.

The user confirmed the 2023 paper is the one remembered, and believes a copy is in the library. Papers to read when the
budget allows: `gauntlet/bayesian` with its `inventory.jsonl`, and the SPC and Bayesian PDFs in `supellex-private`.

**What round 2 adds to it.**
- *Replicate sweeps are the exchangeable unit,* and §13.6 says what one is: one replica index across the grid, each run
  seeded per (T, replica). Sweeps are exchangeable whatever their equilibration, so curve-level coverage holds.
- *Coverage measures reproducibility.* Stuck replicas widen the bands honestly but don't reveal the equilibrium value,
  so the equilibration gate comes first.
- *The martingale reading of the grid.* The unsampled temperatures are literally the missing data. Predictive
  resampling of the gaps gives the readouts' uncertainty from the curve not yet measured. The imputation runs through
  BARS's predictive, so it stays on the trust side.
- *A first target.* Round 1's overconfident Var(m) location intervals at fine volleys (§12.14) are the readout level's
  natural test case.
- *Budget.* The brief's constraint, that curve-level work needs replicate sweeps, meets §13.5's trade: replicas buy
  exchangeable units, cycles buy cheaper effective draws.

**Limits.** Level 1 covers values at measured temperatures, not derived features. On a fixed grid with uneven noise,
coverage is an average over the grid points, in steps of 1/(k + 1) with k replicates, not a guarantee at each
temperature.

### 13.11 Not reached in round 2

These stand as round 1 left them: the bracket (Q5, C19, C23; a construction from the graph alone is proposed in §13.13);
regime B (Q6, §12.16's re-graphed subset); persistence
in levels against lifetimes in ln T (§12.21–12.22); C34's dropped repair edges; and the observable split of §12.15 as
a whole.

### 13.12 Open questions and experiments after round 2

**Open questions for the user.**
1. Are features of interest the dominant transition only, or every clustering level above some size? The answer sets
   the margin, and decides whether "peak resolved ⇒ curve resolved" serves.
2. Do arbitrary systems include signed couplings? There the monotone certificate fails (§13.4), and a hot-side envelope survives at q = 2 (§13.14).
3. Should S₂'s conjugate (B, or Σ_s N_s² on the same spins) join the per-draw record, or the closure be tried first on
   energy and Var(m), which need no engine change?
4. Which currency should the certificate use: S₂, the information currency, F_n, or several?
5. Which stages of §13.5's stack become the rule?

**Experiments (none run in round 2, E20 since: §13.20, which also reads parts of E10, E11 and E14; toy and BlattHierarchy
rather than iris, at the user's preference).**
- **E6. The SE source.** Nested uniform grids at 8 × (1,000, 4,000), the certificate scored with Welch on replicas and
  with the within-run SE gated on R̂, against an independent seed: the quiet share, and any contradicted certification.
- **E7. The closure test.** Per interval on nested uniform grids, energy and Var(m) on today's record (S₂ once its
  column exists), against a dense independent sweep: does the closure pass exactly where the dense curve is resolved?
- **E8. The split ratio.** ρ for every active parent at every refinement, against the same truth: are the parents with
  ρ near ½ those whose event the dense curve spreads over several children?
- **E9. The partition sandwich and replica agreement.** With co-membership on, certify intervals by agreeing endpoint
  partitions; is each certified interval's partition constant inside, on the independent sweep? Where do vote and
  pooled verdicts differ?
- **E10. Stuck replicas.** At q = 20, the outlyingness test, per-replica against pooled V, and R̂ at every temperature:
  do flagged temperatures coincide with the transitions? Once SPC's flat-histogram adapter exists, its estimates there
  measure how far the pooled and robust means each miss.
- **E11. The information currency.** The certificate in ⟨Σ c ln c⟩ beside S₂ on the toy (residue-heavy) and
  BlattHierarchy: does it flag the stripe split and the medium and fine levels with fewer active intervals from
  shedding? Needs only the exact-histogram option.
- **E12. BARS's trust checks** at each refinement for each curve, against the independent sweep's error and coverage:
  do failing fits account for round 1's bad readouts? Part of the settings pass.
- **E13. A width predictor from the graph.** Predict each melt's width from its cluster's internal coupling spread;
  compare with the measured widths on the toy, BlattHierarchy and AnisotropicGaussian.
- **E14. The percolation sandwich (§13.13), after the graph compiler revision.** Both percolation curves on the toy,
  BlattHierarchy (both graphs) and Landsat: does every SW curve sit between them, as C43 requires? How
  wide is the sandwich at each event? Does the bracket recipe hold the toy's cold edge (C22)?
- **E15. Melts from the graph.** T_melt = s/(d·K_d(q)) per cluster, with its mean node strength and degree measured,
  against measured melts on the toy, BlattHierarchy's fine clusters and AnisotropicGaussian, at q = 20 and 100. After the
  graph compiler revision.
- **E16. Two starts.** Half the replicas from an ordered start, half random, at q = 20 and 100 and growing cluster size:
  where do the two disagree, against C46's window? Does R̂ within each start stay quiet there? A large uniform cloud is the
  worst case (C53), and the sharpest test; run it at two intrinsic dimensions, since the barrier's scaling separates mean
  field from a surface cost.
- **E17. The coupled sampler on small graphs.** Level-set marginals against exact enumeration; coalescence time; ΔS₂'s
  noise against independent endpoints at equal work.
- **E18. The path in q.** ln Z(T, q) from q = 1 up an integer ladder, against a tree's closed form and small-graph enumeration;
  then whether a ladder through q = 2 frees C46's stuck replicas, at what cost beside the flat-histogram route.
- **E19. The meet as a currency.** From kept partitions, S₂⁽²⁾ and the all-pairs indecision across T on the toy and
  BlattHierarchy, against the per-edge form; the meet within one replica against between replicas, as a test for stuck
  replicas beside R̂.

### 13.13 Addendum, 2026-10-31: a percolation sandwich, from the CumulativeField question

The user asked whether the CumulativeField work (Wang et al. 2020's construction, solved in closed form here) points to
a cheap way to learn about a system up front, through a mean-field "thermal curve".
- **CumulativeField's curve** is single linkage on the coupling graph, with temperature mapped to a cut depth (T·ln 2)
  on a cumulative ladder. It is free, dense and noise-free, and its merge order is the maximum spanning tree's. How it
  maps merges onto temperature has no proven relation to SW, so its order of significant merges is the part to read.
- **The continuum that pays is the random-cluster family in q (C43).** The FK measure is defined for every real q ≥ 1;
  at q = 1 it is independent-bond percolation, with exact independent samples and no Markov chain. Grimmett's comparison
  inequalities sandwich Potts between two percolations: Bernoulli(p̃) ≤ Potts(q) ≤ Bernoulli(p), with
  p = 1 − e^(−J_e/T) and p̃ = p/(p + q(1 − p)), for every increasing functional: S₂, F_n, ⟨Σ c ln c⟩, each τ_e.
  - *The source* (Grimmett, *The Random-Cluster Model*, 2006, Theorem 3.21; a markdown copy in
    `D:\aghado01\graveyard\bibliotecha\bibliotecha\codices\Grimmett2006`, Chapter 3, §3.4). (3.22):
    φ_{p₁,q₁} ≤st φ_{p₂,q₂} if q₁ ≥ q₂, q₁ ≥ 1 and p₁ ≤ p₂; with q₂ = 1 and p₁ = p₂ = p, the upper side. (3.23):
    φ_{p₁,q₁} ≥st φ_{p₂,q₂} if q₁ ≥ q₂, q₁ ≥ 1 and p₁/(q₁(1 − p₁)) ≥ p₂/(q₂(1 − p₂)); with q₂ = 1 and equality, p₂ = p̃,
    the lower side. The copy's extraction garbles (3.23)'s fraction; the reading above is the only one consistent with
    monotonicity in p (at q₁ = q₂ it must reduce to p₁ ≥ p₂).
  - C23's tree bound is the lower side restricted to a spanning tree; on the full graph the lower bound is tighter. The
    upper side is new here.
  - C30's rigid-block split T = C/ln(q + 1) is the lower bound's crossing for a single edge of coupling C.
- **What it gives up front.**
  - *A guaranteed bracket from the graph alone (Q5).* Cold end: where the lower curve's floored functional (F_n) reaches
    the pre-repair component floor, the true curve has too. Hot end: where the upper curve reaches 1/N, so has the
    truth. The size floor keeps it from chasing repair edges such as iris's at 2×10⁻⁶ (§12.8).
  - *Windows where events can sit.* Each edge's θ-crossing lies between its two percolation crossings: for a lone edge
    of coupling J at q = 20, J/ln 21 and J/ln 2, 1.48 e-folds apart; for dense clusters up to ln q ≈ 3.0 e-folds, since
    p̃ ≈ p/q at the hot end.
  - *A self-assessing a priori map.* Tight where the structure is tree-like (the tree bound alone was nearly exact on
    BlattHierarchy's Cauchy graph, §12.28), loose where binding is collective (the toy). The sandwich's width says how
    far to trust the map: route (a) of §13.4 with its own error bar.
- **What it doesn't give.** Feature widths: the bounds pin where events can be, not how sharp they are, so E13 stays
  open. Signed couplings: the sandwich is ferromagnetic, like C17; at q = 2 its upper side survives (§13.14).
- **Mean field proper** (naive mean field, or the Bethe approximation through belief propagation) approximates the curve
  itself and handles loops approximately. No guarantee for Potts is known here (for the ferromagnetic Ising model the
  mean-field T_c is an upper bound, cited from memory), so it would be a point estimate inside the sandwich.
- **Cost.** One union-find pass over the edges per sample, with no autocorrelation; a few hundred samples per
  temperature put S₂ at about 10⁻³, on any grid. `ClusterSizeSums` reduces the samples unchanged. The sampler is small;
  its placement is the user's call.
- **Sequencing (the user, 2026-10-31).** E14 waits on the graph compiler revision (`graph-compiler-brief.md`). The
  theorem holds on any graph, but the bracket and the sandwich's widths are properties of the compiled graph, and the
  brief's changes move them: the coupling floor cutting repair edges (its §2.1, C34) decides connectivity across wide
  gaps; K and the coupling scale (§2.3) and where the gauge and scale are decided (§4.1) shift every crossing; LMP's
  fragmentation at small K (§2.7) changes which components exist. Confirming the citation is reading, not an
  experiment, and needn't wait.

### 13.14 Addendum, 2026-11-01: mining Grimmett, and a transcription error in the bracket's anchor

The user cleaned the markdown copy of Grimmett (2006) and asked whether more in it was worth mining. Read through mdnav:
§1.5, §3.3–3.4, §3.7's first theorems, §8.4–8.6, §10.1–10.3, §10.5 (its opening), §10.7, §11.4–11.5. Chapters 4–7 and 9
are infinite-volume and lattice theory by their outlines, and were not read. Some displays are still missing from the
copy: (8.14)–(8.18), (10.4) and (10.78). The closed forms below were checked by independent numerics (a scratch script,
no SW and no dataset), so nothing here rests on those displays. Experiments are named, not run, apart from what the
anchor's fix needed.

**The bracket's anchor had its logarithm in the wrong place (C44).**
- **The code, until the fix below.** `BwdPottsCriticalEstimate.TpsUpperBound` computed (e^(−1/2)/4)·ln(1 + √q): 0.258 at
  q = 20, rising with q (0.13 at q = 2, 0.36 at q = 100). Its comment said the formula was read from the PRL by hand
  because the extraction garbled it. The 1996 compendium copy carries no display of it.
- **The source.** BWD 1997 (Neural Computation), eq. (4.2): T ≈ (1/(4 log(1 + √q)))·exp(−⟨d²⟩/2a²), from Wu's
  square-lattice T_c = J/ln(1 + √q) at four neighbours. (A local copy:
  `graveyard/bibliotecha/bibliotecha/compendia/clustering/BWD1997.md`.) BWD report 0.075 from it, "in good agreement"
  with their curve, and add that a mean-field estimate "yields a very similar value". At q = 20 with e^(−1/2), it reads
  0.089. The two differ by ln²(1 + √q) = 2.89.
- **Why the code's form can't be right.** By (3.22), connectivity falls as q rises at fixed p, so no transition can move
  hotter with q. The code's anchor did.
- **What it does to round 1.** §12.8 said the bracket wasn't miscomputed, and blamed the recipe. On the corrected
  anchor, [0.05, 4]·T_ps is [0.0045, 0.357]. Round 1 extended the toy's cold end by hand to 0.0046 to hold the stripe
  split (C22, §12.9), so the clipped cold edge is what the error produced. The measured melts (0.10–0.117) sit near the
  corrected anchor, and well below the code's.
- **Fixed, 2026-11-01 (the user's call).** `TpsUpperBound` now divides by the logarithm; the REPL and the parity battery
  share `BwdPottsCriticalEstimate.Bracket`. The multipliers were read against measurements, and stand at [0.05, 4]: the
  same factor of 80, moved 1.06 e-folds colder.
  - *The hot end.* (§13.17: these four readings are one check, since the recipe pins the mean strength.) S₂·N at T = 0.357 is
    1.12–1.14 on the toy, iris (k = 5, 10) and Landsat, so no cluster mass lies past it; the 12 grid points the old window spent above it were featureless. The test's note that iris's stage 2 sits at
    "≈ 3×T_ps" had no support on these graphs, and a rebuilt subgraph has the same s ≈ 0.6, so the same melt by C45; it
    is gone.
  - *The cold end.* S₂ = 0.858 on the toy at T = 0.00446, with its stripes joined, where the old cold end read
    0.56–0.64.
  - *The anchor's q-dependence, measured.* On a homogeneous cloud (400 uniform points, k = 10) the melt, read where S₂
    falls through half its cold value, is 0.87·T_ps at each of q = 5, 20 and 100. Against the old form the ratios run
    0.63, 0.30 and 0.15.
  - *One parity test had passed by luck (C49).* `LineagePersistence_Iris_SelectsPersistentSpeciesLineages` failed on the
    new grid, on its purity assertion. Its recipe across 12 seeds:
    | Bracket, budget | All its old assertions | Clean setosa core (≥ 35 at ≥ 0.90) | No lineage mixes setosa with the others |
    |---|---|---|---|
    | Old, 1 × (200, 400), the test's own | 3 of 12 (seed 42 among them) | 5 of 12 | 12 of 12 |
    | Corrected, 1 × (200, 400) | 2 of 12 | 9 of 12 | 12 of 12 |
    | Corrected, 4 × (500, 1000) | 2 of 12 | 7 of 12 | 12 of 12 |
    | Corrected, 8 × (1000, 2000) | 0 of 12 | 5 of 12 | 12 of 12 |
    | Old, 8 × (1000, 2000) | 1 of 12 | 3 of 12 | 12 of 12 |

    More sampling makes the merged versicolor-plus-virginica lineage win, as §12.22 found, so the species-level reading
    was noise. Changing either end of the bracket alone also breaks seed 42, through different assertions. A setosa
    lineage represented by a 5-point remnant is §12.22's defect in the representative (the least-decided level), which
    costs the clean-setosa assertion on many seeds. The test now asserts the published first stage, which holds in all
    60 runs: each selected lineage is setosa only or holds no setosa, with both sides present. Choosing a seed that
    passes was the alternative, and it would have kept a claim the resolver doesn't make. (§13.17: on this graph the
    setosa half of that assertion can't fail; only "both sides present" has content.)
  - *Left as they are.* `AutoGridFixedSweep` still uses the data heuristic (the compiler brief's §4.1). exp(−⟨d²⟩/2a²)
    stays at e^(−1/2), though a is the mean distance, so ⟨d²⟩ ≥ a²; BWD's own 0.075 implies an exponent above ½, and the
    measured 0.87 may be this. The seed helper quantizes T to ⌊1000·T⌋, so pairs among the corrected bracket's coldest
    points (below T ≈ 0.01) share a seed within a replica: each marginal is right, but those adjacent endpoints are
    correlated. Grids below 10⁻³ (§12.28) share one seed per replica throughout, if the harness seeded through this
    helper, which would weaken the Welch SE's independence across an interval there.
  - *The seed collision, fixed the same day.* `SpcSeedHelper.Derive` now folds T's own bits, so every seeded SPC stream
    moved, and `TemperatureQuantizationFactor` is gone; nothing relied on nearby temperatures sharing a seed. The old
    fold shared seeds within a replica at 3 pairs on the corrected bracket's 48 points, and at 223 of the 289 points on
    §12.28's schedule, 158 of them (all those below 10⁻³) on one seed. The round-1 harness did seed through it: its
    code, read from its session, sets `BaseSeed = seed` on the fixed-grid sweep.

    *Do §12.28's cold-grid standard errors need re-reading?* Not for validity, on the graph measured: its bands at the
    two finest volleys below 10⁻³ erred wide. BlattHierarchy, Cauchy K = 5, §12.28's schedule and budget, 12 independent
    sweeps per fold, intervals below 10⁻³:

    | Interval (fine steps, e-folds) | Volley | Endpoint correlation, old / new fold | SD(ΔS₂) ÷ Welch SE, old / new fold |
    |---|---|---|---|
    | 1, 0.044 | v5 | +0.33 / 0.00 | 0.81 / 1.04 |
    | 2, 0.088 | v4 | +0.19 / −0.01 | 0.89 / 0.96 |
    | 4, 0.175 | v3 | +0.04 / −0.02 | 0.89 / 0.90 |
    | 8, 0.35 | v2 | +0.01 / −0.06 | 0.93 / 0.84 |

    - *The graph, as resolved.* BlattHierarchy at N = 6000, seed 42: mutual KNN at K = 5, MST repair (158 of 11,525
      edges), path-neighbor refinement, one coupled component. Cauchy kernel, no LMP, mean-edge bandwidth 0.0346 read
      after repair, gauge 1/K̂ = 0.260, floor 10⁻¹⁰ with nothing cut, not BWD units. J runs 2.3×10⁻⁶ to 0.26, median
      0.16, with mean node strength 0.60. The probe predates `Resolved`, so this was read on e1eea5d with the gauge and
      the scale edges set explicitly; its couplings match the probe's commit bit for bit.
    - *Scope.* The table holds for that graph. The same config on today's defaults (no gauge, bandwidth read before
      repair) builds another, with J up to 1.0 and mean node strength 2.13. §12.28's own Cauchy graph has these settings
      at N = 1200 (bandwidth 0.0831, 82 repair edges, gauge 0.277), and it too is bit for bit the same across the
      revision. Its Gaussian K = 10 graph isn't: the old code's lacks 5 of today's 37 repair edges.
    - *The noise.* The correlation is pooled by variance; by decade at v5 it is +0.26, +0.54 and +0.36 from the coldest
      up. The new fold's SD column shows that ratio's own noise, since its truth is 1.
    - *The direction.* Positive correlation puts the true noise of ΔS₂ below what Welch assumes, so Q and A were both
      harder to reach than they should have been. §12.28's 287 quiet certifications stand, and some open cold blocks at
      volleys 4–5 may read narrower on the new fold.
    - *What didn't move.* The Welch SE itself: at v5 across 10⁻⁵–10⁻⁴ its rms is 5.7×10⁻⁴ on the old fold and 5.8×10⁻⁴
      on the new. Point SEs stand too, since replicas never shared a seed within a temperature.
    - *Above 10⁻³.* A shared seed shows no correlation here: +0.01 at v5 and −0.04 at v4, over the pairs in [10⁻³, 0.03]
      that shared one. So the correlated cold pairs feared above don't show on this graph.
    - *Why, as a reading from the kernel's code.* SW draws once per agreeing edge and once per cluster, so one differing
      bond shifts the stream and the two chains part. Below 10⁻³ most couplings sit far above T (J's 10th percentile is
      0.072), so decisions rarely differ.
    - *Not measured.* §12.28's own N: this ran at the generator's default N = 6000, against its 1200. Its Gaussian
      K = 10 graph: a reboot killed that arm. The descending test's states rerun on the new fold. The toy and iris
      graphs.

    *Parity across both folds.* `BwdParityTests`, `BwdPottsCriticalEstimateTests` and `BinderCumulantTests` (27 cases)
    ran on 12 seeds under each fold, on the tree before the compiler revision. An old-fold switch reproduced the
    pre-change numbers to the printed digit. 26 cases pass on all 12 seeds under both, with readings in the same ranges
    (11 rank-sum comparisons, smallest p = 0.05, uncorrected). `LineagePersistence_Toy_SelectsThreeStripeLineages`
    passes seed 42 under both but only 7 of 12 seeds on the old fold and 6 of 12 on the new, and its third lineage at
    seed 42 falls from 855 to 149 against the test's floor of 100. The fold didn't cause that: §13.15 counts 5 of 12 on
    its own run, and the test stands until §13.15's choices settle what the resolver reports. With the compiler
    revision in, all of them pass on their own seeds under the new fold, and full VizCore is green in Release.

    These readings are scoped to the parity graphs: Gaussian kernel, no LMP, mean-edge bandwidth read after repair,
    gauge 1/K̂, mutual KNN, MST repair, BWD units. They are the toy at K = 10 (N = 3200, bandwidth 0.162, 12 repair
    edges), iris at K = 5 and 10 (N = 150; 0.307 and 0.365; 15 and 5) and landsat at K = 5 (N = 6435; 22.7; 983). Each is
    bit for bit the same from 63589b3 to e1eea5d, so the compiler revision didn't move these graphs under the sweep.

**A dense cluster's melt in closed form: the mean-field thermal curve (C45).**
- **The complete graph (Bollobás, Grimmett and Janson 1996; §10.2–10.3).** With p = λ/n, the giant's share θ solves
  e^(−λθ) = (1 − θ)/(1 + (q − 1)θ), (10.6). For q > 2 the transition is first-order, with a jump θ₀ = (q − 2)/(q − 1) at
  λ_c = 2((q − 1)/(q − 2))·ln(q − 1). Reading λ = s/T, with s a cluster's mean node strength, gives T_melt = s/λ_c, and
  (10.6) gives the curve θ(T) itself. At q = 20: λ_c = 6.216, θ₀ = 0.947. Above the melt the bond density is p/q
  (§10.3(d)), so the hot phase follows the sandwich's lower side (§13.13). *Checked here:* f(θ₀) = λ_c and equal free
  energies at λ_c.
- **Finite degree: the Bethe lattice.** K_d(q) = ln[(q − 2)/((q − 1)^(1 − 2/d) − 1)], the expression in Grimmett's
  (3.82) (there with the maximum degree, as a boundary of the Ising domination), gives T_melt = J̄/K_d(q) = s/(d·K_d) on
  degree d. *Checked here:* against the free-energy crossing of belief propagation's fixed points, to five decimals, at
  q = 20 and 100, d = 3–50. Its limit is λ_c as d → ∞. At q = 20, d·K_d runs 7.14, 6.72, 6.56, 6.42, 6.35, 6.22 at d =
  3, 4, 5, 7, 10, ∞, so the degree hardly matters.
- **Against round 1's numbers (arithmetic only; exploration).**
  - s ≈ 0.6 gives 0.092–0.095 at d = 5–10, and explains why "the melt barely moves" with K (§12.27). The measured melts:
    toy 0.110–0.117, iris 0.10, BlattHierarchy 0.114.
  - §12.20's iris melts, across bandwidths, with s ≈ e^(−x/λ²) from the median x (0.26, 0.53, 0.68) and d ≈ 7:

    | Bandwidth | Predicted: setosa, versicolor, virginica | Measured | Measured over predicted |
    |---|---|---|---|
    | ×0.5 | 0.055, 0.019, 0.010 | 0.079, 0.030, 0.021 | 1.44, 1.61, 2.05 |
    | ×0.7 | 0.092, 0.053, 0.039 | 0.120, 0.067, 0.057 | 1.31, 1.27, 1.47 |
    | ×1 | 0.120, 0.092, 0.079 | 0.152, 0.109, 0.099 | 1.27, 1.19, 1.25 |
    | ×1.4 | 0.136, 0.119, 0.110 | 0.167, 0.138, 0.130 | 1.22, 1.16, 1.18 |
    | ×2 | 0.146, 0.136, 0.131 | 0.177, 0.159, 0.152 | 1.21, 1.17, 1.16 |

    It holds the order across species and a factor of eight in T, about 1.2 cold. The gap widens at ×0.5, as it should
    if the median understates the mean of e^(−x/λ²) when couplings spread. "Measured" is §12.20's co-membership half
    point.
  - *The stage length's q-independence.* With C30's T_split = C/ln(q + 1), the ratio T_melt/T_split carries q only
    through d·K_d/ln(q + 1): 2.11 at q = 20, 2.03 at q = 100, a shift of 0.04 e-folds. That is the "q doesn't widen the
    stage" of §12.25 and §12.29 (0.43 → 0.38 on the Gaussian graph), from the graph, for rigid thin cuts only (C30's
    caveat; iris's thick cut isn't one).
- **What it gives.** The map from the graph that the CumulativeField question was reaching for (§13.13): the merge order
  from single linkage, T_split from C30, T_melt from C45, per block. It's an estimate inside the sandwich, not a
  guarantee. It gives no width: the mean-field jump is a step at N → ∞, and real widths come from finite size and
  coupling spread (E13).

**Replicas all start in one phase, so R̂ can miss metastability (C46).** This is a gap in §13.5's equilibration gate.
- **The window.** The disordered root θ = 0 stays stable until λ = f(0+) = q, and the ordered root until λ = min f
  (Lemma 10.11). At q = 20 the disordered phase is metastable for 1.17 e-folds below T_melt, and the ordered phase for
  only 0.13 above; at q = 100, 2.38 and 0.22. Those are complete-graph numbers, indicative on a KNN graph.
- **The hole.** `SwendsenWang` starts every chain from random spins (high-T disorder), so the "overdispersed" replicas
  of the retention brief's S1 all begin on the same side. If they all stay there, R̂ ≈ 1 and the outlyingness test of
  §13.6 are quiet, and the certificate reads a biased curve.
- **Is it happening?** At q = 100, yes (§13.20, C62). No sign at round 1's sizes: its melts land hotter than T_melt, not colder. §12.25's q = 1000
  failure (a random start not ordering at the cold end) is the same mechanism. It should grow with q and with cluster
  size.
- **The remedy to test (E16):** half the replicas from an ordered start, one colour everywhere. Disagreement between the
  two starts is hysteresis, and marks the temperature. The single-edge Gibbs sampler has a theorem behind this: chains
  from all-closed and all-open sandwich every other chain, and approach the invariant measure monotonically from either
  side ((8.32), Lemma 8.31). SW has no such monotone coupling that I know of, so for SW the two starts are a diagnostic,
  not a bound. An ordered start is a small engine change, undecided.
- **C14's premise, again.** Grimmett notes that at the critical point SW approaches equilibrium only slowly (§8.5's
  footnote, citing Borgs et al. 1999, *Torpid mixing of some MCMC algorithms in statistical physics*). "SW cures it"
  holds at second-order points, not at q = 20's first-order ones.

**The sandwich on data graphs, and on signed couplings.**
- **Edge-dependent couplings (C43).** Theorem 3.21 is stated with one p. §11.4 extends the theory to edge-dependent p_e,
  "including the comparison inequalities", and uses both directions at (11.28). So p̃_e = p_e/(p_e + q(1 − p_e)) per
  edge stands, which data graphs need.
- **A hot-side envelope survives frustration, at q = 2 (C47).** For real-valued J, Proposition 11.38 gives ⟨σ_xσ_y⟩ =
  φ_p(η_{x,y}), with η the path's sign product and 0 if x and y aren't connected, and φ_p the q = 2 FK measure with p_e
  from |J_e|, conditioned on no frustration. That event is decreasing, so (11.44) puts the measure below the
  ferromagnet's. Hence |⟨σ_xσ_y⟩_J| ≤ φ_{|J|,2}(x ↔ y) ≤ Bernoulli(p(|J|))(x ↔ y), and β_c(J) ≥ β_c(|J|) (Theorem
  11.40). So frustrated systems keep an upper bound on correlations, and a guaranteed hot end. They lose the
  certificate: "correlations are not generally monotonic in β". The text covers q = 2 only; the Potts form is open. It
  narrows open question 2.

**One process for every temperature: the coupled Gibbs sampler (C48).** §8.6 builds a Markov process on [0, 1]^E whose
level sets have law φ_{p,q} for every p at once, monotone in the start. The update rules (8.14)–(8.18) are missing from
the copy; re-derived here for edge-dependent couplings.
- *The state.* A threshold Y_e per edge: e is open at T exactly when T ≤ Y_e. A draw's partitions are nested in T, so
  each draw is one dendrogram, the maximum spanning tree of Y. *The query.* F_e = the best bottleneck over paths joining
  e's ends and avoiding e. So e's ends are connected at T without e exactly when T ≤ F_e.
- *The update.* With α uniform, let A be the T where p_e(T) = α, and B the T where p̃_e(T) = α, so B ≤ A. Set Y_e = A if
  A ≤ F_e, otherwise Y_e = max(F_e, B). *Check:* for T ≤ F_e, P(Y_e ≥ T) = p_e(T); for T > F_e, it is p̃_e(T). That is
  the heat bath at every T at once.
- *What it would change.* There is no grid to stop on, since any T reads off the same draws. ΔS₂ ≥ 0 per draw, with
  common random numbers, so an interval's noise could fall far below two independent endpoints'. The partition sandwich
  (C38) holds per draw, not only in expectation. Coalescence of the all-open and all-closed chains is an exact sample
  (§8.4).
- *What stands in the way.* These are local, single-edge moves, so mixing near a first-order melt should be poor, and it
  has to mix at every T at once. Each update needs a bottleneck query: a path-minimum in a dynamic tree for non-tree
  edges, a replacement search for tree edges. It's a research bet, for small graphs first (E17).

**Smaller items.**
- *The slope (C35).* Theorem 2.46/3.12's cov(|η|, X)/(p(1 − p)) is the homogeneous form of C35's Σ_e J_e ω_e/p_e.
- *Sharp thresholds (Theorem 3.16)* need a transitive automorphism group, which data graphs lack, and bound slowness
  rather than sharpness. They give no floor on widths.
- *Series and parallel laws (Theorem 3.89).* The parallel law is why C30's couplings add to one C. The series law
  extends C23's tree bound to series-parallel subgraphs, in closed form.
- *The q ↓ 0 limit (§1.5)* gives uniform spanning trees and forests, not single linkage. So CumulativeField isn't simply
  the family's q → 0 end, and I wouldn't claim that continuum.

**Read in the same pass, and recorded after a coverage check showed they had been dropped.**
- *The partition function is an expectation over percolation (C50; §10.8's identity, general by the definition).*
  Z_{p,q} = φ_{p,1}(q^k(ω)), with k the cluster count. So the family is exponential in ln q with conjugate k: d ln Z/d
  ln q = ⟨k⟩, and d⟨f⟩/d ln q = Cov(f, k) (Theorem 3.12's second formula). Then ln Z(T, q) = ∫₀^(ln q) ⟨k⟩ d ln q′, with
  q = 1 an exact reference rung at every T, Z = 1 and independent draws. That is a closure for Thread 5's free energy
  (`issues/spc/opus-spin-glass-threads.md`) that needs no path from β = 0. ⟨k⟩ is already available: the exact
  histogram's Σ_s n_s over the draws. Reweighting percolation draws straight to q = 20 by q^k is hopeless beyond small
  graphs, since ln q^k spans hundreds of nats, so it would be a ladder in q.
- *A way around the first-order line (C51; an idea, unverified, and the literature unchecked).* In mean field the
  transition is continuous for q ≤ 2 and first-order above it (§10.2), so the line ends at q = 2, and a path can join q
  = 20's two phases without a jump: from a disordered state lower q at fixed T to q = 2; cool through the continuous
  transition; raise q at a T below every λ_c(q) up to 20, staying ordered, since λ_c rises with q. Integer rungs
  suffice, so SW runs it as it stands, with swaps between q's weighted by (q₁/q₂)^(k₂ − k₁). It would sit beside the
  flat-histogram route for C46's metastability, whose multibondic form the design doc cautions against at large q.
- *A sampler at any real q (Proposition 10.16; Chayes and Machta, the book's [93, 94]).* Colour each cluster red with
  probability r. Given the red vertex set, the red subgraph is random-cluster with parameter rq, and the rest with (1 −
  r)q; at r = 1/q the red part is plain percolation. That is an SW-type step for every real q ≥ 1. The book states it on
  K_n, and its calculation is generic. Not needed for C51's integer path; it would make q a continuous axis.
- *The melt's latent entropy, and what it says about widths (§10.7).* The edge density jumps at λ_c, from λ_c/(2q) to
  (λ_c/2q)(1 + (q − 1)θ₀²): 2.65 bonds per vertex at q = 20. The energy jumps by (s/2)(1 − 1/q)θ₀² = 0.426·s per vertex,
  so the entropy jump ΔE/T is also 2.65 per vertex. A melt of n spins rounded only by finite size would then be about
  2.2/(2.65·n) = 0.83/n wide in ln T: 0.017 e-folds at n = 50, under 0.001 at the toy's stripes. Measured melts run
  0.09–0.97. So their widths aren't finite-size rounding, which strengthens E13's hypothesis that the spread of
  couplings inside a cluster sets them. This derivation is mine, from the book's ψ and θ.
- *Kirchhoff at the q → 0 end (Theorem 3.97's proof).* A uniform spanning tree holds an edge with probability equal to
  its effective resistance, with a transfer-current matrix for several edges. So the family's far end has a closed form
  from the graph Laplacian. Tangential to stopping, but a concrete tie from this family to the spectral side
  (`Graphs.Spectral`, and effective-resistance filtering, which I'd want to source before relying on it).
- *Two that lead nowhere practical.* Theorem 3.24 strictly improves (3.22) on bounded-degree graphs, which would tighten
  the sandwich's upper side, but its γ comes from a Markov-chain argument with no usable constant (Proposition 3.28: it
  "may be written down"). Theorem 3.79 dominates a Potts cluster set by an Ising model with a field, but the field is
  negative only below a β that tends to 0 as the maximum degree grows, the book's own caveat.
**A second pass over what was still unread, 2026-11-01.** Added to the reading: §3.5–3.6, §8.3, §10.8, §10.10's main
theorem, §11.2, §2.5. Closed forms checked by a scratch script, no SW and no dataset.
- *C46's window at KNN degrees.* The book's binary-tree limit, p = q/(q + 1) (§10.11), is the d = 3 case of the
  disordered phase's linear stability on a Bethe lattice: K_dis = ln(1 + q/(d − 2)). The ordered limit K_ord, from
  belief propagation's fixed point (the book's (10.78) is missing from the copy), completes the window. In e-folds
  around the melt, disordered below and ordered above:
  | d | q = 20: below, above | q = 100: below, above |
  |---|---|---|
  | 3 | 0.25, 0.05 | 0.34, 0.08 |
  | 5 | 0.44, 0.08 | 0.62, 0.14 |
  | 7 | 0.56, 0.09 | 0.82, 0.16 |
  | 10 | 0.68, 0.10 | 1.02, 0.18 |
  | 50 | 1.03, 0.12 | 1.80, 0.21 |
  | complete graph | 1.17, 0.13 | 2.38, 0.22 |

    So at K = 5–10 and q = 20, about half an e-fold below each melt is where a random start could sit disordered,
  narrower than the complete-graph figure, and always asymmetric. A grid at h = 0.09 has several points inside it.
- *The barrier that §10.8's theorem leaves open (C53).* Theorem 10.58 gives the large-deviation rate of the cluster
  count, "except when the levels ... lie within the interval of discontinuity", which is where tunnelling happens. The
  Curie–Weiss free energy gives it directly: at λ_c the barrier per spin is 0.015 at q = 5, 0.071 at q = 10, 0.168 at q
  = 20 and 0.489 at q = 100. So e^(n·b) reaches 2,000 at n ≈ 45 for q = 20, and n ≈ 500 for q = 5. Read literally, a
  homogeneous 50-point cluster already sticks within a parity budget at q = 20. Three cautions: this is a barrier in the
  stationary law, and SW's moves are not local in θ; data clusters aren't homogeneous, and melts 10–50× wider than
  rounding (above) suggest coexistence is largely dissolved; and round 1's replicas showed no such sticking. It says
  where to look: a large uniform cloud is the worst case, and the sharpest test of E16. The third pass below corrects its scale.
- *A sparse cut barely moves Z (C52; Theorems 3.60 and 3.63).* For a set F of edges whose removal splits G into G₁ and
  G₂, Z_{G₁}Z_{G₂}q^(−|F|) ≤ Z_G ≤ Z_{G₁}Z_{G₂} at q ≥ 1, for every p. The proof is edge by edge, so edge-dependent
  couplings are fine, and the bound holds whatever the coupling's size. So ln Z factorizes over blocks to within |F| ln
  q nats. Against the melt's latent entropy of 2.65 per vertex at q = 20, a cut can move a block's melt by at most about
  |F| ln q/(2.65·n) in ln T (the slope is mean-field, so the shift is an estimate): 0.02 e-folds for one repair edge on
  50 points, 0.29 for iris's 13-edge cut at k = 5, 0.77 for its 34 edges at k = 10. It is the justification for reading
  melts block by block (C45) when cuts are thin, and it says where that stops being safe.
- *The two-parameter family (Theorem 3.73, (3.59)).* C50's identity is (3.59) in the book: Z_G(p, q) = φ_p(q^k), the
  moment generating function of the cluster count. With π = ln(p/(1 − p)) and κ = ln q, ln Z is convex on the plane,
  with joint cumulants of (|η|, k) as its derivatives, for homogeneous p. The ln q direction stays an exact exponential
  family whatever the couplings, so D_J's analogue holds along q: Δ ln q·Δ⟨k⟩ is the exact Jeffreys divergence between
  two q's at one T. It is size-blind, as D_J is.
- *Smaller.* §8.3's coupling preserves order across q as well as p and the start, so C48 extends to a coupled q-path.
  §10.8's remark that λ = 2 is a weak singularity of plain percolation, seen only through large deviations, fits C50: q
  = 1 draws carry the first-order information, at exponential cost.
- *Read, and no use for data graphs.* §2.5's steepness inequality is for product measures. Theorem 3.45's sprinkling
  bound (an edge's probability rises by at least Δp/q) gives no floor on S₂. Theorem 11.3 is about infinite-volume Gibbs
  states. Theorem 10.82's tree theory is for infinite trees with boundary conditions, apart from the limits used above.
**A third pass, 2026-11-01: §5.7, §9.1 and §4.5.**
- *§5.7 corrects C53: a droplet pays for its surface, not its volume.* Theorem 5.108 gives log φ(n^d ≤ |C| < ∞)/n^(d −
  1) → −γ for d ≥ 3, and the book says the results hold in two dimensions too: a finite droplet of N sites costs about
  exp(−γ·N^((d − 1)/d)), the price accumulating around its boundary. Tunnelling follows the same logic: Berg and Neuhaus
  1992 (`supellex-private/PDFs/SPC`) report tunnelling suppressed exponentially in the linear size L, on the 2D 10-state
  lattice. So C53's n·b is the mean-field scale, right only for a dense, nearly complete cluster. On data of intrinsic
  dimension 2 the barrier grows like √n, with a γ this book doesn't give for data graphs. "About 50 points" overstated
  the risk there; the barrier still grows with size, more slowly. E16 should run at two intrinsic dimensions, since the
  scaling is what separates the pictures.
- *Shed fragments are small in a block's bulk (C54).* In the ordered phase a finite cluster's radius has an exponential
  tail, and its volume the stretched exponential exp(−γ·n^((d − 1)/d)): Theorem 5.104 proves the radius for d ≥ 3 above
  the slab critical point, and Conjecture 5.101 states both. So C21's worst case isn't the typical one: shedding is
  dust, and a fragment of n points is exponentially rare, which is why F_n's floor could be modest. It matches round 1's
  toy at its cold edge: one giant, about 36 singletons, 21 pairs and a few small clusters per draw (§12.9). On data
  graphs this is an analogy from lattices, checkable from the exact histogram.
- *Edge density and cluster count jump together (Theorems 4.60(c) and 4.63; (4.72)).* At q > 1 the pressure has one
  partial derivative at a point exactly when it has both, and its gradient is (edge density, cluster density). So in the
  infinite-volume theory a first-order jump in bonds is a jump in ⟨k⟩. That makes ⟨k⟩ a detector worth having: it is
  free from the exact histogram, monotone in β (C18), and C50's integrand. It is size-blind, so a detector, not a
  certificate.
- *Where C51's line ends.* (4.64) conjectures that the singular set is empty for q ≤ Q(d) and a single point above it.
  Mean field has Q = 2; lattices are higher (Q = 4 in two dimensions, from memory). q = 2 stays on the continuous side
  in every case, so the path through it stands.
- *§9.1, flows and random currents: no use at q = 20, one thing to keep.* Theorem 9.11 writes a Potts correlation as a
  ratio of expected flow polynomials on a Poisson graph, edge-dependent couplings allowed; at q = 2 that becomes
  even-subgraph probabilities (9.14). Beyond q = 2 the book says the cases "remain largely unexplained", and flow counts
  aren't something to estimate. To keep: Theorem 9.35, σ(x, y)² = Q(x ↔ y in P₁ + P₂). The union of two independent
  currents gives the squared correlation, an exact replica composition rule at q = 2, sibling to C37's product of FK
  estimates. Simon's inequality across a separator (9.37) holds at q = 1 and 2 and is open beyond. The section also
  marks first-order transitions by strict exponential decay of connectivity at the critical point, so at q = 20 a melt's
  hot side should show no critical tail: a rounded step, not a divergence.
- *Still unread:* about 250 KB of Chapters 4–7 and 9.2–9.4, §2.1–2.4, §8.1–8.2, §8.7–8.9, §10.4, §10.6, §10.9,
  §10.11–10.12, §11.3 and §11.6. By their outlines these are infinite-volume and lattice theory, and no candidate for
  data graphs is left among them. The finite-graph material is mined.

**Does Theorem 9.35 extend to any q? (the user's question, 2026-11-01)** Theorem 9.35 says σ(x, y)² = Q(x ↔ y in P₁ + P₂): at q = 2,
the squared correlation is a connectivity in the union of two independent sourceless currents.
- *The literal form is false at q ≥ 3 (C55).* Theorem 9.15's expansion gives Z_q currents at any q, so the right side
  can be computed. By exact enumeration on 14 random small graphs at fixed couplings, q = 2 reproduces the theorem in
  all 42 cases, which checks the code. At q = 3, 5 and 20, Q exceeds τ² in all 126 cases: the median ratio is 1.84, 3.56
  and 16.3, with a maximum of 4,045. So Q ≥ τ² held throughout, unproven, and far too loose to be useful at q = 20.
- *Why q = 2 is special.* On a path of L edges at weak coupling, a sourceless edge needs a neutral pair of charges,
  whose weight carries a factor q − 1, so Q/τ² → (q − 1)^L. The ratio is 1 exactly when there is one non-trivial
  character. The proof shows the same thing: the switching lemma moves a path's edges between the replicas, and at q = 2
  moving an edge either way changes the sources alike, since ±1 agree mod 2. At q ≥ 3 the two directions differ by sign,
  so the map stops being a shift. I found no Potts switching lemma in the literature, and Grimmett and Janson's *Flows
  and ferromagnets* (arXiv math/0509127) names the general-q analysis as the main open area. So a true extension would
  be new mathematics, and I don't have one.
- *What does hold at any q (C56).* The theorem's left side has a representation at every q ≥ 1, in a partition rather
  than a graph. For independent FK draws ω₁ and ω₂, τ_xy² = P(x and y share a block of the meet ω₁ ∧ ω₂), and k draws
  give τ^k. On spins, the replicas' difference field ρ = σ − σ′ has τ_xy² = (q⟨δ(ρ_x, ρ_y)⟩ − 1)/(q − 1), the same form
  as τ = (q⟨δ(σ_x, σ_y)⟩ − 1)/(q − 1). Checked here at q = 2 and 3 by spin enumeration, to nine decimals. The reason is
  short: σ_x − σ_y is a mixture of a point mass with weight τ and a uniform law, and convolving two such mixtures gives
  weight τ². At q = 2, ρ is the XOR-Ising field, which the clusters of a double current represent (arXiv 1712.02305), so
  9.35 is this statement with a graph in place of the meet. What the meet gives up is the graph: its block event is not
  a connectivity in one random graph, and ρ isn't independent across blocks, only pairwise so. The theorem's proofs lean
  on exactly that structure, so the meet won't carry them over.
- *Why it matters here.* It makes C37's second moment global and cheap. Σ_xy τ_xy² = ⟨Σ_{A∈ω₁, B∈ω₂} |A ∩ B|²⟩, one pass
  over the nodes for a pair of draws from two replicas, over all pairs instead of graph edges, and with no per-edge
  counts: `Accumulator.KeptPartitions` (S5) keeps the partitions it needs. So S₂⁽²⁾ = Σ_xy τ²/N² is a second monotone
  currency, since the meet's blocks only merge as either draw gains bonds, and any superadditive g gives another. And S₂
  − S₂⁽²⁾ = Σ_xy τ(1 − τ)/N² is the all-pairs pair indecision of §13.6: a per-temperature scalar for the first kind of
  disagreement, read without BARS. Comparing the meet between replicas with the meet between far-apart draws of one
  replica would be a partition-level test of the third kind, stuck replicas (E19).

### 13.15 Addendum, 2026-11-01: `LineagePersistence` measured: four defects, then a level choice (C57)

§12.21, §12.22 and C49 left two defects on record: the representative and a score counted in levels. This section
measures the candidates, and finds two more defects. Nothing in the tree has changed; the defaults wait on the user's
decision at the end.

**The run.**
- **The recipe.** `BwdParityTests`': mutual KNN with MST repair, a kernel at the mean edge length, no LMP, q = 20, FK-reduced
  χ for `SpPlateau`. Each graph as resolved, and what its settings could explain, is in §13.16. Seeds 42 and 1–11 on the sampler; the toy's and BlattHierarchy's data stay at seed 42.
- **Iris and the toy.** Iris at k = 5, minimum cluster 5; the toy at k = 10, minimum 50. The parity grid (the bracket, 48
  log steps) at 1 × (200, 400) and 8 × (1000, 2000), with the parity test's window (T_fs up).
- **BlattHierarchy.** 1,200 points, k = 5, minimum 10. Gaussian on the parity grid at those two budgets. Cauchy on 161 log
  steps from 10⁻⁶ to 0.357, the only graph here carrying all three levels (§12.27), at 1 × (200, 400) and 4 × (500, 1000).
- **Landsat.** k = 5, minimum 50, because its parity test rests on this resolver: 12 seeds at 1 × (200, 400), 6 at
  4 × (500, 1000), with the test's window.
- **The designs.** Iris and the toy also swept 160 levels: 129 on the bracket, plus 31 at eight times the step down to
  10⁻⁶. §12.22's designs are subsets of those same sweeps. These sweeps ran with the seed fold that takes T's bits, uncommitted
  at the time (§13.16), so every level had its own stream.
- **The checks.** The harness (scratch, not committed) carries a copy of the resolver with the options below. Its
  unmodified path matched `LineagePersistence.Resolve` on lineages, scores, representatives, split share and assignment
  in all 150 sweeps and all three windows. It also reproduces §13.14's old-assertion counts, 2 of 12 and 0 of 12; its
  clean-setosa counts (10 and 2, against 9 and 5) differ, and that table's seed list isn't recorded.
- **Exploration.** One generator seed per synthetic dataset, and no held-out dataset. Nothing here is a basis for tuning a
  number beyond these five graphs.

**Four defects.**
1. **The representative.** The least-decided level is the hottest and most eroded. A 50-point setosa lineage reports 5
   points at the high budget, and on BlattHierarchy the fine clusters are lost: ARI 0.35–0.42 to the fine level, against
   0.93–0.98 for the other representatives.
2. **Levels.** Levels and ln T select alike on uniform grids (the "ln T only" rows match, or nearly), and part ways on
   any other. On iris at the high budget:

   | Design | Setosa: e-folds (levels) | Merged | Versicolor core |
   |---|---|---|---|
   | Uniform 129 | 2.79 (82) | 2.38 (70) | 0.51 (15) |
   | Uniform 65 | 2.77 (41) | 2.36 (35) | 0.55 (8) |
   | Uniform 33 | 2.81 (21) | 2.40 (18) | 0.55 (4) |
   | Dense in [0.04, 0.08] | 2.79 (34) | 2.38 (22) | 0.56 (15) |
   | Sparse in [0.04, 0.08] | 2.81 (69) | 2.40 (66) | 0.50 (4) |
   | Cold edge at 0.025 | 1.04 (31) | 0.63 (19) | 0.51 (15) |
   | Cold edge at 10⁻⁶ | 11.28 (113) | 10.87 (101) | 0.51 (15) |

   Lifetimes hold within 0.06 across density and move with extent, since the cold edge censors any lineage that reaches it.
   Virginica's core does less well (0.72–0.96): a split spread over two steps reads as one on a coarser grid, and the
   split test works step by step.
3. **The ratio elbow (new).** `SelectByGap` cuts at the largest ratio in the sorted scores and fires at 1.5. With a whole
   representative, deduplication leaves two lineages on iris: setosa 40.0 and merged 25.8, a ratio of 1.55. So the merged
   cluster is dropped and 100 points go unassigned, on 9 of 12 seeds at the high budget. The least-decided representative
   only hid this: its remnants survive deduplication, and put a larger ratio further down. So fixing the representative
   alone makes the first stage worse (10 and 3 of 12), and the two fixes go together. A lineage disjoint from the others
   has no reason to be dropped for living less long.
4. **`GapThreshold` finds no gap (new).** The shares it looks through have no structure: pooled over 12 seeds on iris at
   the high budget, the 70 values in its band have a widest spacing of 0.028. So a run's threshold is the widest spacing
   among its few values (a median of 2–36 per run, by graph), and moves between seeds on one grid: 0.300–0.427 on iris,
   0.286–0.462 on the Cauchy graph. The species split sits at a share of 0.44–0.49 when it happens in one step, and
   0.18–0.29 when it spreads over two. So on 3 of 12 seeds at the low budget and 1 of 12 at the high one, the threshold
   sits above it and reads erosion: that is how one grid reads a split on one seed and erosion on another. With one value
   in the band, the threshold equals that share exactly, so the reading can turn on the last bit: the harness's one
   mismatch while it was being written, on one BlattHierarchy run, came from writing v/n for v·(1/n).

**What the share should be.** A fixed share replaces the search. Measured with the largest representative:
- **Any second successor of at least the minimum size (the size rule, HDBSCAN's).** It has no knob and keeps Landsat's
  classes apart (12 of 12). But each 5-point chip ends the lineage: the merged stage's longest piece runs 2.21 e-folds
  against 2.38, and a slice just after a chip reports the remnant (at T\* = 0.04, ARI to the 50/100 stage 0.62–0.69 in
  three of the four grid-and-budget pairs, against 0.96–1.00).
- **0.20 and above.** The stage stays whole, but a class under a fifth of its cluster stays in the chain, so the largest
  level still holds it. Landsat's purity falls to 0.885, and its parity assertions hold on 9 of 12.
- **0.10.** Keeps the stage whole (a 5-point chip on 98 is 0.05) and catches the class peel-offs on these data: 11 of 12
  on Landsat at the low budget, 6 of 6 at the higher. The miss is seed 9, where a 1,180-point cluster pulls purity to
  0.828. With the midpoint representative it's 12 of 12. It is fit to these five graphs, so it stays an exposed parameter.

**All four fixed, side by side.** "All" means ln T widths, no elbow, and a share of 0.10. Each cell gives the low budget,
then the high.

*Iris, k = 5.* The first stage counts seeds where each selected lineage is setosa only or holds no setosa, with both sides
present.

| Change | First stage (of 12) | Setosa points in its representative | Assigned | ARI to 50/100 | ARI between seeds, median (min) |
|---|---|---|---|---|---|
| Current | 12, 12 | 44, 5 | 111, 97 | 0.577, 0.582 | 0.565 (−0.168), 0.793 (0.123) |
| Largest only | 10, 3 | 50, 50 | 148, 50 | 0.964, 0.181 | 0.983 (0.193), 1.000 (0.193) |
| ln T only | 12, 12 | 44, 5 | 111, 97 | 0.577, 0.582 | 0.565 (−0.168), 0.793 (0.123) |
| Share 0.25 only | 12, 12 | 44, 35 | 123, 122 | 0.642, 0.678 | 0.828 (0.090), 0.959 (0.660) |
| No elbow only | 12, 12 | 44, 5 | 118, 102 | 0.579, 0.584 | 0.587 (−0.084), 0.795 (0.160) |
| All, least-decided | 12, 12 | 44, 36 | 126, 122 | 0.642, 0.681 | 0.828 (0.154), 0.908 (0.712) |
| All, midpoint | 12, 12 | 49, 49 | 141, 141 | 0.855, 0.855 | 1.000 (0.984), 1.000 (1.000) |
| All, largest | 12, 12 | 50, 50 | 148, 148 | 0.964, 0.964 | 1.000 (0.983), 1.000 (1.000) |

*The toy, k = 10.* The parity test's own assertions held on 5 of 12 seeds at its budget, so seed 42 was passing by luck
here too.

| Change | Parity assertions (of 12) | Assigned | ARI to the stripes | ARI between seeds, median (min) |
|---|---|---|---|---|
| Current | 5, 8 | 1656, 2610 | 0.309, 0.690 | 0.145 (−0.037), 0.755 (0.425) |
| Largest only | 3, 8 | 1847, 2760 | 0.519, 0.690 | 0.744 (−0.092), 0.807 (0.745) |
| ln T only | 4, 7 | 1656, 2375 | 0.309, 0.569 | 0.105 (0.001), 0.750 (0.425) |
| Share 0.25 only | 10, 12 | 2608, 2612 | 0.689, 0.691 | 0.795 (−0.058), 0.997 (0.994) |
| No elbow only | 4, 7 | 1837, 2484 | 0.324, 0.572 | 0.240 (0.056), 0.752 (0.508) |
| All, least-decided | 12, 12 | 2610, 2611 | 0.689, 0.691 | 0.965 (0.781), 0.997 (0.857) |
| All, midpoint | 12, 12 | 2719, 2718 | 0.703, 0.705 | 0.992 (0.844), 0.999 (0.872) |
| All, largest | 12, 12 | 2766, 2771 | 0.689, 0.691 | 0.986 (0.842), 0.996 (0.871) |

The midpoint's stripes (seed 42: 911/909/903) sit closer to BWD's 900/894/877 than the largest's (941/923/922), which
carry more background.

*BlattHierarchy, Gaussian k = 5, which shows only its fine level (§12.27).*

| Change | Clusters | Assigned of 1,200 | ARI to fine | ARI between seeds, median (min) |
|---|---|---|---|---|
| Current | 25, 25 | 575, 516 | 0.423, 0.345 | 0.656 (0.479), 0.688 (0.477) |
| Largest only | 24, 24 | 1165, 1165 | 0.974, 0.974 | 1.000 (0.998), 1.000 (0.987) |
| All, least-decided | 26, 25 | 692, 629 | 0.552, 0.498 | 0.802 (0.684), 0.906 (0.831) |
| All, midpoint | 25, 25 | 1131, 1128 | 0.931, 0.928 | 0.989 (0.979), 0.997 (0.994) |
| All, largest | 25, 25 | 1185, 1185 | 0.977, 0.977 | 0.999 (0.998), 1.000 (1.000) |

*BlattHierarchy, Cauchy k = 5.* Current: ARI 0.82 to medium, and 7 of 12 seeds reach 0.8, at both budgets. Each "all" row:
six clusters, ARI 1.000 to medium, 12 of 12, 1.000 between seeds.

*Landsat, k = 5.* Its test asks for at least 4 clusters at purity ≥ 0.85.

| Change | Parity assertions | Purity | Points covered of 6,435 | ARI between seeds, median (min) |
|---|---|---|---|---|
| Current | 12/12, 6/6 | 0.946, 0.962 | 899, 748 | 0.507 (0.174), 0.863 (0.824) |
| Largest only | 6/12, 4/6 | 0.847, 0.890 | 2754, 2056 | 0.424 (0.057), 0.221 (0.061) |
| All, least-decided | 12/12, 6/6 | 0.907, 0.901 | 1364, 1149 | 0.513 (0.163), 0.931 (0.902) |
| All, midpoint | 12/12, 6/6 | 0.917, 0.915 | 1720, 1726 | 0.670 (0.392), 0.941 (0.921) |
| All, largest | 11/12, 6/6 | 0.915, 0.915 | 2444, 2368 | 0.614 (0.293), 0.814 (0.745) |

This is the real cost: current has the highest purity, at 12–14% coverage. The fixes trade 3–5 points of purity for about
three times the coverage. Current and both new representatives pass all three parity tests' assertions at seed 42.

**Which representatives keep different information.** Three do, and the other two track them (those two read at a share
of 0.25):
- **Largest:** the cluster when it formed, so capture. **Most decided** nearly always falls on the same cold level (setosa
  50, iris ARI 0.947 against 0.964, BlattHierarchy 0.967 against 0.977), so it adds nothing.
- **Midpoint in ln T:** a core, with the periphery that erodes in the first half of its life gone. Points present for at
  least half the lifetime read about the same (assigned 141 against 141 on iris), and are the one to keep if a per-point
  membership share is wanted later, the fraction of the lifetime each point stays in.
- **Least decided:** the eroded core and the smallest. Once the other three fixes are in, it's dominated on these graphs,
  Landsat's purity included (0.907 and 0.901, against 0.915–0.917). Its old purity came with the elbow's short list.

**The score.** ∫ δ̄ d ln T, with each level owning the half-gaps to its neighbours. The δ̄ factor changed no selection on
iris, the toy or BlattHierarchy. On Landsat it changed some (7 of 12 seeds and 3 of 6 read the same sizes without it), and raised ARI between seeds from 0.541 to
0.644 and from 0.610 to 0.814 (read at the size rule), so it stays. The doc comment's reason for it doesn't hold, though:
a merge doesn't read low. Mean δ̄ is 0.991 for the merged lineage, 0.982 for setosa, 0.948 for versicolor and 0.951 for
virginica's core.

**What's left is the level, and that is the modelling choice.** Two readings stand:

- **Longest-lived on each branch.** Rank by score and drop what overlaps a better lineage. It takes the widest stage:
  setosa plus merged on iris, the fine level on the Gaussian BlattHierarchy, the medium level on the Cauchy one (4.26
  e-folds; it never reaches coarse or fine). It's invariant to density, but not to extent, since the cold edge censors the
  long roots, so the bracket or the window can still make the choice silently, as in §12.22.
- **A slice at an explicit T\*.** The lineages with a cluster at the grid level nearest T\*, each represented whole. It
  reaches every level. It's invariant to density and extent, and more sampling now helps.

ARI of each reading against itself, same seed, on uniform 129 (median/min), with the iris reading:

| Design | Iris, high budget: current | Longest-lived, all fixed | Slice T\* = 0.06 | Toy, low budget: current | Longest-lived | Slice T\* = 0.03 |
|---|---|---|---|---|---|---|
| Uniform 65 | 0.879/0.038 | 1.000/1.000, merged | 1.000/1.000, species | 0.763/0.607 | 0.998/0.985 | 0.998/0.985 |
| Uniform 33 | 0.191/0.068 | 1.000/1.000, merged | 0.990/0.990, species | 0.671/0.462 | 0.995/0.985 | 0.995/0.985 |
| Dense in [0.04, 0.08] | 0.995/0.004 | 1.000/1.000, merged | 1.000/1.000, species | 0.478/0.018 | 0.995/0.985 | 0.995/0.985 |
| Sparse in [0.04, 0.08] | 0.191/0.052 | 1.000/1.000, merged | 0.990/0.990, species | 0.907/0.088 | 1.000/1.000 | 1.000/1.000 |
| Cold edge at 0.0129 | 1.000/0.998 | 0.890/0.890, merged | 0.986/0.986, species | 1.000/0.998 | 0.999/0.999 | 1.000/1.000 |
| Cold edge at 0.025 | 0.074/0.004 | 0.350/0.261, species | 0.986/0.986, species | 0.911/0.302 | 0.972/0.968 | 0.973/0.969 |
| Cold edge at 0.035 | 0.071/0.004 | 0.187/0.100, species, setosa in pieces | 0.972/0.972, species | 0.584/0.302 | 0.812/0.587 | 0.955/0.953 |
| Cold edge at 10⁻⁶ | 1.000/0.213 | 0.964/0.964, merged | 1.000/1.000, species | 0.089/0.044 | 0.000/0.000, the giant | 1.000/1.000 |

The slice with the largest representative and a share of 0.10, low budget then high:

| Dataset, grid | T\* | Reading (seeds of 12) | ARI to that level | ARI between seeds, median (min) |
|---|---|---|---|---|
| Iris, 160 levels | 0.02 | Setosa + merged (12, 12) | 1.000, 1.000 (50/100) | 1.000 (1.000), 1.000 (1.000) |
| | 0.04 | Setosa + merged (12, 12) | 1.000, 1.000 | 1.000 (0.714), 1.000 (1.000) |
| | 0.06 | Setosa + species (11, 12) | 0.636, 0.662 (species) | 0.843 (0.771), 1.000 (1.000) |
| | 0.07 | Setosa in pieces + species (9); setosa + species (12) | 0.454, 0.659 | 0.856 (0.666), 1.000 (1.000) |
| Iris, parity grid | 0.04 | Setosa + merged (12, 12) | 0.964, 0.964 | 1.000 (0.705), 1.000 (1.000) |
| | 0.06 | Setosa + species (11, 12) | 0.652, 0.662 | 0.963 (0.664), 1.000 (0.990) |
| Toy, parity grid | 0.02–0.04 | Three clusters, one per stripe (12, 12) | 0.679, 0.679 (stripes) | 0.994 (0.985), 0.999 (0.994) |
| BlattHierarchy, Cauchy | 10⁻⁵ | Coarse (12, 12) | 1.000, 1.000 | 1.000 (1.000), 1.000 (1.000) |
| | 10⁻⁴–10⁻³ | Medium (12, 12) | 1.000, 1.000 | 1.000 (1.000), 1.000 (1.000) |
| | 0.01 | Fine (12, 12) | 0.998, 0.998 | 1.000 (0.998), 1.000 (0.999) |

- **The species reading is now reliable, given the level.** At T\* = 0.06 on iris, the old test's assertions pass on 11 and 12
  of 12 at the two budgets, on both grids. §13.14 had 2 and 0 for the resolver's own choice. So those assertions failed
  on the choice of level, and not on the lineages.
- **T\* costs a number in units of T.** `AllLineages` is the menu it's read from. Past setosa's fragmentation near
  T ≈ 0.08 it stops being useful: there the lineages alive are the melt's fragments.

**One option measured and set aside: a floor on lifetime.** The finest antichain whose lineages live at least τ e-folds, on the
tree of plurality parents, with τ doing the work of the share too. It is one knob and design-invariant. But it can't reach
a stage shorter than its children: on the Cauchy graph, τ = 0.6–1.5 gives fine, τ = 3 gives medium, and nothing gives
coarse (1.9 e-folds under medium's 4.26). And on iris, setosa's melt fragments outlive the species (reading "setosa in
pieces" on 8 of 12 seeds at τ = 0.3–0.5), even with a chain dying once its children hold under half its largest size. A
mass share of 2/3 fixes that (11 of 12), but that number is tuned on iris.

**Recommendation, for the user's decision.**
1. Score by ∫ δ̄ d ln T on the grid's cells.
2. Remove the ratio elbow, and keep every lineage left after deduplication. `selectTopK` stays.
3. Remove `GapThreshold`. Default the share to a fixed 0.10, exposed as `splitShare` now is.
4. Default the representative to the largest level, with the midpoint and the least-decided level selectable. Keep each
   lineage's levels on the record, so other reductions stay views.
5. On the level: longest-lived as the default, and an optional T\* for the slice. That leaves the coarse reading as what
   the resolver says by itself, and the species one a thing asked for by number. This one is the modelling choice, and the
   user's.

The largest level over the midpoint is the closest call. It covers about 40% more on Landsat, and reads iris (0.964 against
0.855) and BlattHierarchy (0.977 against 0.931) better, at the price of that one Landsat seed, lower stability on Landsat
(0.61 against 0.67, 0.81 against 0.94), and more background on the toy.

**Seen in passing, not settled here.**
- **The REPL's window.** `SpcCommand` clips at T_ps, where the parity test doesn't. On Landsat that window passes the test's
  assertions on 3 of 12 seeds and 0 of 6 under the current resolver, and 5 of 12 and 3 of 6 with the changes above. The
  window itself is what's limiting there.
- **The chain's cold end.** A lineage reaching the grid's cold edge is censored, and nothing marks it. The cold edge's
  effect on the longest-lived reading could at least be reported.
- **Thermodynamic length** (§12.21) wasn't tried: it needs the energy variance, which this producer-agnostic core doesn't
  get.

### 13.16 Addendum, 2026-11-01: §13.15 rechecked on the revised graph compiler

The compiler revision (`7a35ffd`..`dfcb817`, `graph-compiler-brief.md`) landed partly while §13.15 was measuring, so the
user asked for its measurements to be rechecked before anything was built. **The revision changed nothing in those
measurements.** The four defects and the recommended build stand. A second draw of the sampler adds one correction, and
raises one price.

**Which build §13.15 ran on.** Its notes didn't say. The checksums in the old build's PDBs, against the git blobs, do:
`GraphCompiler.cs` and `GlobalBandwidthScaler.cs` at `be04f35`, so the floor exemption was in, and so was the T_ps fix
(`681bf5c`). The gauge, `ScaleEdges` and `AutoBracket` commits came after it. It also held three uncommitted files from
another session: `SpcSeedHelper`, `SpcExecutor` and `SpcExecutionOptions`, the seed fold that takes T's bits. So §13.15's
sweeps ran with distinct streams at every level, and its remark that the cold levels share seeds was wrong for them; that
remark is corrected above. The fold has since landed (`2d817d3`).

**The two arms.** Both use the parity recipe as `BwdParityTests` now declares it (`Gauge = InverseMeanDegree`,
`ScaleEdges = AfterRepair`), with the same seeds, budgets, grids and worker count. Each build came from an export of the
commit, not from the working tree, and the harness's copy of the resolver matched `LineagePersistence.Resolve` on every
run analysed, all 150 on the clean arm.
- **Clean `c08fb6b`:** all 150 sweeps. It has the old fold, ⌊1000·T⌋, so its streams differ from §13.15's at every level,
  and it serves as a second draw of the same graphs.
- **`c08fb6b` plus the three seed files:** the seed-matched arm, which isolates the compiler. 134 of the 150 sweeps: all but
  5 of Landsat's 6 and 11 of the toy's 12 at the high budget, the slowest, where one seed each stands as the check.

**The graphs, as resolved.** "The parity recipe" hides settings that could explain a result, and default settings aren't correct
settings. So here each graph is as `GraphBuildResult.Resolved` reports it. All are Euclidean kNN, mutual filter, `MstMin` repair, no
LMP, a floor of 10⁻¹⁰ cutting no edge, no repair edge dropped or zeroed, one component, and q = 20. All use the mean-edge bandwidth.
`Auto` refinement resolves to `PathNeighbor`, which has no effect under Euclidean distance: it takes the shorter of the edge and the
shortest path, and the direct edge is the shortest. So these couplings are the kernel of Euclidean distance.

| Graph | K | n, edges | Largest component before repair | Repair edges | Kernel | Bandwidth | Scale edges | Gauge 1/K̂ (K̂) | `auto` bracket |
|---|---|---|---|---|---|---|---|---|---|
| Iris | 5 | 150, 262 | 53% | 15 | Gaussian | 0.3065 | all, after repair | 0.2863 (3.49) | [0.004461, 0.3569] |
| The BWD toy | 10 | 3,200, 12,655 | 99% | 12 | Gaussian | 0.1622 | all, after repair | 0.1264 (7.91) | [0.004461, 0.3569] |
| Landsat | 5 | 6,435, 9,048 | 78% | 983 | Gaussian | 22.71 | all, after repair | 0.3556 (2.81) | [0.004461, 0.3569] |
| BlattHierarchy | 5 | 1,200, 2,169 | 4% | 82 | Gaussian | 0.08313 | all, after repair | 0.2766 (3.615) | [0.004461, 0.3569] |
| BlattHierarchy | 5 | 1,200, 2,169 | 4% | 82 | Cauchy | 0.08313 | all, after repair | 0.2766 (3.615) | [0.006888, 0.6888] |
| BlattHierarchy, compiler defaults | 5 | 1,200, 2,169 | 4% | 82 | Gaussian | 0.06391 | before repair | none | [0.02282, 2.282] |
| BlattHierarchy, compiler defaults | 5 | 1,200, 2,169 | 4% | 82 | Cauchy | 0.06391 | before repair | none | [0.01683, 1.683] |

Two things stand out. BlattHierarchy's mutual graph holds 4% of its points in its largest component, so what links its fine clusters is
the 82 repair edges, not the kNN graph. And the first five rows are what every number in §13.15 is read on, at the one K each has.

**The graphs, old build against `c08fb6b`, edge by edge.**

| Graph | Edges | Couplings bit-identical | Components, old and new |
|---|---|---|---|
| Iris | 262 | All | 1, 1 |
| The toy | 12,655 | All | 1, 1 |
| Landsat | 9,048 | All | 1, 1 |
| BlattHierarchy, Cauchy | 2,169 | All | 1, 1 |
| BlattHierarchy, Gaussian | 2,169 | 2,164; the other five are the clamped bridges, 1e-300 before and 2.77e-301 now, since the gauge comes last | 1, 1 |

**The sweeps.** The seed-matched arm is **byte-identical to §13.15's caches on all 134**. So the BWD presets and the parity
config do hold, as the compiler's report says, and the two BlattHierarchy graphs hold too. Neither expected move happened:
- **The Gaussian graph** was already one component at `be04f35`, and SW can't feel the bridges anyway (below). The only bits
  that changed are five couplings of about 10⁻³⁰⁰.
- **The Cauchy graph** doesn't go through `AutoBracket` here: the harness fixes its grids. The bracket's move is read
  separately below.

Since `2d817d3`, main has that arm's seeds, so **§13.15's numbers are main's numbers.**

**Old against the second draw.** A cell shows one value where the two agree, and old → new where they don't. Nothing below
comes from the compiler; it's the sampler's spread, on identical graphs. Low budget, then high.

*Iris.*

| Change | First stage | Setosa points | Assigned | ARI to 50/100 | Old assertions | ARI between seeds |
|---|---|---|---|---|---|---|
| Current | 12, 12 | 44, 5 → 42, 6 | 111, 97 → 100, 98 | 0.577, 0.582 → 0.349, 0.583 | 2, 0 → 3, 0 | 0.565 (−0.168), 0.793 (0.123) → 0.417 (0.060), 0.882 (0.660) |
| Largest only | 10, 3 → 12, 5 | 50, 50 | 148, 50 | 0.964, 0.181 | 0, 0 | 0.983 (0.193), 1.000 (0.193) → 1.000 (0.983), 0.193 (0.193) |
| ln T only | 12, 12 | 44, 5 → 42, 6 | 111, 97 → 100, 98 | 0.577, 0.582 → 0.349, 0.583 | 2, 0 → 3, 0 | 0.565 (−0.168), 0.793 (0.123) → 0.417 (0.060), 0.882 (0.660) |
| Share 0.25 only | 12, 12 | 44, 35 → 44, 36 | 123, 122 → 122, 122 | 0.642, 0.678 → 0.608, 0.681 | 0, 0 | 0.828 (0.090), 0.959 (0.660) → 0.807 (−0.099), 0.949 (0.710) |
| No elbow only | 12, 12 | 44, 5 → 42, 6 | 118, 102 → 110, 103 | 0.579, 0.584 → 0.353, 0.584 | 0, 0 → 1, 0 | 0.587 (−0.084), 0.795 (0.160) → 0.431 (0.085), 0.884 (0.664) |
| All, least-decided | 12, 12 | 44, 36 | 126, 122 → 127, 123 | 0.642, 0.681 → 0.650, 0.684 | 0, 0 → 1, 0 | 0.828 (0.154), 0.908 (0.712) → 0.828 (0.381), 0.949 (0.712) |
| All, midpoint | 12, 12 | 49, 49 | 141, 141 | 0.855, 0.855 | 0, 0 | 1.000 (0.984), 1.000 (1.000) |
| All, largest | 12, 12 | 50, 50 | 148, 148 | 0.964, 0.964 | 0, 0 | 1.000 (0.983), 1.000 (1.000) |

*The toy.*

| Change | Parity assertions | Assigned | ARI to stripes | ARI between seeds |
|---|---|---|---|---|
| Current | 5, 8 → 4, 10 | 1656, 2610 → 1748, 2440 | 0.309, 0.690 → 0.341, 0.611 | 0.145 (−0.037), 0.755 (0.425) → 0.535 (−0.002), 0.780 (0.743) |
| Largest only | 3, 8 → 4, 6 | 1847, 2760 → 1857, 2312 | 0.519, 0.690 → 0.519, 0.606 | 0.744 (−0.092), 0.807 (0.745) → 0.925 (0.727), 0.752 (0.742) |
| ln T only | 4, 7 | 1656, 2375 → 1748, 2440 | 0.309, 0.569 → 0.341, 0.611 | 0.105 (0.001), 0.750 (0.425) → 0.163 (−0.000), 0.747 (0.404) |
| Share 0.25 only | 10, 12 → 11, 12 | 2608, 2612 → 2622, 2611 | 0.689, 0.691 → 0.691, 0.691 | 0.795 (−0.058), 0.997 (0.994) → 0.806 (0.374), 0.997 (0.996) |
| No elbow only | 4, 7 → 4, 8 | 1837, 2484 → 2064, 2480 | 0.324, 0.572 → 0.350, 0.612 | 0.240 (0.056), 0.752 (0.508) → 0.400 (0.065), 0.763 (0.450) |
| All, least-decided | 12, 12 | 2610, 2611 → 2622, 2611 | 0.689, 0.691 → 0.691, 0.691 | 0.965 (0.781), 0.997 (0.857) → 0.970 (0.786), 0.997 (0.996) |
| All, midpoint | 12, 12 | 2719, 2718 → 2718, 2718 | 0.703, 0.705 → 0.705, 0.705 | 0.992 (0.844), 0.999 (0.872) → 0.993 (0.862), 0.999 (0.998) |
| All, largest | 12, 12 | 2766, 2771 → 2770, 2771 | 0.689, 0.691 | 0.986 (0.842), 0.996 (0.871) → 0.987 (0.853), 1.000 (0.991) |

*BlattHierarchy, Gaussian.*

| Change | Clusters | Assigned | ARI to fine | ARI between seeds |
|---|---|---|---|---|
| Current | 25, 25 → 25.5, 24.5 | 575, 516 → 567, 488 | 0.423, 0.345 → 0.406, 0.299 | 0.656 (0.479), 0.688 (0.477) → 0.686 (0.492), 0.711 (0.514) |
| Largest only | 24, 24 | 1165, 1165 | 0.974, 0.974 | 1.000 (0.998), 1.000 (0.987) → 1.000 (0.986), 1.000 (0.987) |
| All, least-decided | 26, 25 → 25, 25 | 692, 629 → 682, 652 | 0.552, 0.498 → 0.534, 0.515 | 0.802 (0.684), 0.906 (0.831) → 0.828 (0.756), 0.932 (0.868) |
| All, midpoint | 25, 25 | 1131, 1128 → 1130, 1128 | 0.931, 0.928 → 0.929, 0.928 | 0.989 (0.979), 0.997 (0.994) → 0.990 (0.982), 0.998 (0.995) |
| All, largest | 25, 25 | 1185, 1185 | 0.977, 0.977 | 0.999 (0.998), 1.000 (1.000) → 1.000 (0.998), 1.000 (1.000) |

*BlattHierarchy, Cauchy.*

| Change | Clusters | ARI to medium | Seeds ≥ 0.8 | ARI between seeds |
|---|---|---|---|---|
| Current | 10.5, 10 → 9, 11 | 0.820, 0.814 → 0.858, 0.773 | 7, 7 → 9, 5 | 0.783 (0.459), 0.817 (0.656) → 0.789 (0.605), 0.841 (0.558) |
| All, least-decided | 6, 6 | 1.000, 1.000 | 12, 12 | 1.000 (1.000), 1.000 (1.000) |
| All, midpoint | 6, 6 | 1.000, 1.000 | 12, 12 | 1.000 (1.000), 1.000 (1.000) |
| All, largest | 6, 6 | 1.000, 1.000 | 12, 12 | 1.000 (1.000), 1.000 (1.000) |

*Landsat.*

| Change | Parity assertions | Purity | Covered | ARI between seeds |
|---|---|---|---|---|
| Current | 12, 6 | 0.946, 0.962 → 0.960, 0.960 | 899, 748 → 862, 714 | 0.507 (0.174), 0.863 (0.824) → 0.567 (0.119), 0.662 (0.609) |
| Largest only | 6, 4 → 5, 3 | 0.847, 0.890 → 0.819, 0.607 | 2754, 2056 → 2616, 2476 | 0.424 (0.057), 0.221 (0.061) → 0.572 (0.067), 0.101 (0.048) |
| All, least-decided | 12, 6 → 11, 6 | 0.907, 0.901 → 0.911, 0.897 | 1364, 1149 → 1400, 1106 | 0.513 (0.163), 0.931 (0.902) → 0.449 (0.052), 0.869 (0.838) |
| All, midpoint | 12, 6 | 0.917, 0.915 → 0.914, 0.919 | 1720, 1726 → 1894, 1738 | 0.670 (0.392), 0.941 (0.921) → 0.716 (0.600), 0.933 (0.904) |
| All, largest | 11, 6 → 9, 6 | 0.915, 0.915 → 0.896, 0.910 | 2444, 2368 → 2644, 2550 | 0.614 (0.293), 0.814 (0.745) → 0.643 (0.415), 0.820 (0.705) |

**The slices.** Share 0.10, largest representative. `S` is setosa whole and `s` setosa in pieces; `stripesN` counts clusters
holding at least 500 of one stripe at purity ≥ 0.85.

| Dataset, grid | T* | Reading | ARI to that level | ARI between seeds |
|---|---|---|---|---|
| iris f160 | 0.02 | S+merged:12, S+merged:12 | 1.000, 1.000 | 1.000 (1.000), 1.000 (1.000) |
| iris f160 | 0.04 | S+merged:12, S+merged:12 | 1.000, 1.000 | 1.000 (0.714), 1.000 (1.000) → 1.000 (0.673), 1.000 (1.000) |
| iris f160 | 0.06 | S+species:11, S+species:12 → S+species:12, S+species:12 | 0.636, 0.662 → 0.656, 0.662 | 0.843 (0.771), 1.000 (1.000) → 0.919 (0.801), 1.000 (0.996) |
| iris f160 | 0.07 | s+species:9, S+species:12 → s+species:6, S+species:12 | 0.454, 0.659 → 0.476, 0.659 | 0.856 (0.666), 1.000 (1.000) → 0.886 (0.767), 1.000 (0.996) |
| iris p48 | 0.04 | S+merged:12, S+merged:12 | 0.964, 0.964 | 1.000 (0.705), 1.000 (1.000) → 1.000 (0.605), 1.000 (1.000) |
| iris p48 | 0.06 | S+species:11, S+species:12 → S+species:10, S+species:12 | 0.652, 0.662 → 0.650, 0.662 | 0.963 (0.664), 1.000 (0.990) → 0.893 (0.688), 1.000 (0.990) |
| toy p48 | 0.02 | stripes2:12, stripes2:12 | 0.679, 0.679 → 0.680, 0.678 | 0.994 (0.985), 0.999 (0.994) → 0.993 (0.984), 0.999 (0.996) |
| toy p48 | 0.03 | stripes2:12, stripes2:12 | 0.679, 0.679 → 0.680, 0.678 | 0.994 (0.985), 0.999 (0.994) → 0.993 (0.984), 0.999 (0.996) |
| toy p48 | 0.04 | stripes2:12, stripes2:12 | 0.679, 0.679 → 0.680, 0.678 | 0.994 (0.985), 0.999 (0.994) → 0.993 (0.984), 0.999 (0.996) |
| blatt-cauchy w161 | 1E-05 | coarse:12, coarse:12 | 1.000, 1.000 | 1.000 (1.000), 1.000 (1.000) |
| blatt-cauchy w161 | 0.0001 | medium:12, medium:12 | 1.000, 1.000 | 1.000 (1.000), 1.000 (1.000) |
| blatt-cauchy w161 | 0.001 | medium:12, medium:12 | 1.000, 1.000 | 1.000 (1.000), 1.000 (1.000) |
| blatt-cauchy w161 | 0.01 | fine:12, fine:12 | 0.998, 0.998 | 1.000 (0.998), 1.000 (0.999) → 0.999 (0.998), 1.000 (0.999) |

The old test's assertions at iris's T\* = 0.06: 11 and 12 of 12 → 10 and 12 on the parity grid, 11 and 12 → 12 and 12 on the
160-level one.

**Longest-lived, what it takes.** Iris setosa plus merged, 12 of 12 at both budgets. The toy three clusters, with
`stripes3` on 8 and 11 → 9 and 12. Gaussian BlattHierarchy fine, 12 of 12. Cauchy on the wide grid medium, 12 of 12. Landsat
8–11 clusters of at least 50 at the low budget, and 9 clusters holding 6 classes on all 6 seeds at the higher, both draws.

**Its dependence on the design** holds as well. Against uniform 129 on iris at the high budget, every longest-lived cell
agrees within 0.001, except the minimum at the cold edge 0.025 (0.261 → 0.107). The slice at T\* = 0.06 agrees within
0.004. On the toy the longest-lived medians agree within 0.02, and the cold edge at 10⁻⁶ still returns the giant on 12 of 12. The current
path keeps swinging on those same cells: 0.995 → 0.796 on iris's dense design. Full tables are in the shared notes
(`lineage-persistence/recheck/results/compare-a.txt`).

**The four defects, each on the second draw.**
1. **The representative.** Setosa 42 and 6 points; ARI to fine 0.406 and 0.299 on the Gaussian graph, against 0.977 for the
   largest.
2. **Levels.** The current path's cells swing as above, and lifetimes hold.
3. **The elbow.** Largest alone: setosa plus merged on 12 and 5 of 12 (it was 10 and 3), with a median of 50 assigned at the
   high budget. So it's worse only at the high budget on this draw, and all four together are 12 and 12 on both.
4. **`GapThreshold`.** Thresholds 0.292–0.450 on iris, 0.300–0.465 on the Cauchy graph, and a widest pooled spacing of
   0.025–0.032 among iris's band values. There is still no gap.

**The bracket's move, and the compiler's new defaults.** Beyond the 150, on the seed-matched build: 12 seeds, at
1 × (200, 400) then 4 × (500, 1000), except Gaussian on T_ps, whose second cell is 8 × (1000, 2000) as in §13.15.

| Graph | Bracket | Longest-lived reads | ARI to fine: all fixed, largest | All fixed, midpoint | Current |
|---|---|---|---|---|---|
| Gaussian, declared | T_ps, [0.00446, 0.357] | fine (12 of 12) | 0.977, 0.977 | 0.931, 0.928 | 0.423, 0.345 |
| Gaussian, declared | Wide, [10⁻⁶, 0.357] | fine (12 of 12) | 0.998, 0.998 | 0.997, 0.997 | 0.446, 0.282 |
| Gaussian, compiler defaults | `auto`, [0.0228, 2.28] | fine (12 of 12) | 0.938, 0.936 | 0.860, 0.856 | 0.447, 0.296 |
| Cauchy, declared | T_ps, what `auto` gave before | fine (12 of 12) | 0.985, 0.985 | 0.949, 0.949 | 0.423, 0.240 |
| Cauchy, declared | `auto` now, [0.00689, 0.689] | fine (12 of 12) | 0.985, 0.984 | 0.928, 0.928 | 0.448, 0.325 |
| Cauchy, declared | Wide, [10⁻⁶, 0.357] | medium (12 of 12) | 0.353, 0.353 | 0.353, 0.353 | 0.391, 0.417 |
| Cauchy, compiler defaults | `auto`, [0.0168, 1.68] | fine (12 of 12) | 0.984, 0.985 | 0.915, 0.915 | 0.428, 0.425 |

- **`auto` moved, and the reading didn't.** On the Cauchy graph it went from [0.00446, 0.357] to [0.00689, 0.689], and
  longest-lived reads fine on 12 of 12 on both. It reads medium only on the wide grid. That isn't new behaviour, since it's
  §13.15's dependence on extent, but it means "the medium level on the Cauchy one" in §13.15 is a statement about that grid,
  and a user on `auto` gets fine.
- **T\* reaches only what the grid holds.** No `auto` bracket here reaches down to the medium stage, and the harness's slice
  snaps to the nearest level, so T\* = 10⁻⁵ on the Cauchy graph's T_ps bracket silently reads the cold edge (about 20 clusters).
- **The largest beats the midpoint in every row that reads fine.** On the wide Cauchy grid they tie, both reading medium.

**What SW can reach on the Gaussian graph.** Merge heights in the parity recipe's couplings, with δ̄ on each merge's edge from
the wide grid at 4 × (500, 1000):

| Merges | log₁₀ J | δ̄ against the T-stack's 0.5 |
|---|---|---|
| 13 inside the fine clusters | −0.63 to −1.38 | Clear it up to T = 0.013–0.148 |
| 7 of the 18 fine-to-medium | −3.49 to −5.31 | Clear it up to T = 1.0·10⁻⁴ to 1.6·10⁻⁶ |
| The other 11 | −5.68 to −8.52 | Never, down to 10⁻⁶: δ̄ there is 0.284 falling to 0.050 |
| The 5 above medium | −300.56, tied at the clamp | Never: δ̄ = 0.050 = 1/q at every level and seed |

So the graph holds 24 fine clusters at T = 10⁻³, 20 at 10⁻⁵ and 17 at 10⁻⁶, the coldest level swept. The bridges on these
edges clear 0.5 near T ≈ J/ln(1 + q) (J/ln(q − 1), §13.18, which differs little at q = 20), J/3 at q = 20, which fits the rows above and the Cauchy graph's: not J/ln 2, because
joining two blocks costs a factor of q in the cluster count. So a whole medium stage would need T ≈ 10⁻⁹, and the five merges
above it tie at T of order 10⁻³⁰¹, some 670 e-folds further, which leaves coarse no width at all.

**What that does to the ARI-to-fine reading.** On this graph the fine stage is the only whole stage in reach, and on the
parity grid the only one at all: across all its levels and seeds, the strongest bridge reaches δ̄ = 0.055, and the rest stay
within 0.001 of 1/q. So ARI to fine doesn't test the choice of
level here. The resolver can't choose anything else, so 0.977 measures the representative's capture of the one stage on
offer, and it says nothing for longest-lived over a slice or the reverse. The Cauchy graph is the only one here that tests
the level. The compiler's fix restores the structure, as its report says, and not what SW sees. With a Gaussian kernel at this
bandwidth, the levels above fine aren't visible to this resolver at any temperature swept here.

**Two findings from the second draw.**
- **The largest level's price on Landsat is higher than §13.15 said.** Below the test's purity of 0.85 at the low budget: 1 of
  12 and now 3 of 12, so 4 of 24, as low as 0.818. The midpoint: 0 of 24, with a minimum of 0.886. At the higher budget
  neither misses (12 of 12, minimum 0.903). The largest still covers 40–47% more on this draw, and leads on iris (0.964
  against 0.855) and BlattHierarchy (0.977 against 0.929), so the call doesn't flip. It stays the closest call, and it's a
  low-budget cost: more sampling closes it, while the midpoint's lower capture stays. The midpoint stays selectable.
- **Two supporting numbers in §13.15 were one draw's.**
  - *The share.* On Landsat at the low budget, with the largest representative, summed over both draws: the size rule 24 of 24,
    0.10 20 of 24, 0.15 18, 0.20 15, 0.25 15. So the ordering holds, and it's sharper. §13.15's case against the size rule
    (it cuts a stage at each chip) is untouched, and 0.10 stays provisional.
  - *The δ̄ factor.* §13.15 credited it with raising Landsat's ARI between seeds, read at the size rule, from 0.541 to 0.644 and from 0.610 to 0.814. On
    this draw the medians barely move: 0.668 to 0.680, and 0.810 to 0.820. The minima improve on both draws (0.316 to 0.381 and
    0.306 to 0.543; 0.548 to 0.745 and 0.522 to 0.705). It stays, for its floor rather than its median.

**What the graph settings could explain.** To scope these findings, a probe ran the same arms over K and the coupling, from the same
frozen build at main's seeds, with 12 seeds. Everything else stays as in the table above, including q = 20 and the mutual filter. Shared
neighbours is §12.25's coupling, J = max(|N(i) ∩ N(j)|/K, 0.05)/K̂ on the same edge set.

*Iris, on one grid for every graph, [10⁻⁴, 0.357] with 96 log steps, at 4 × (500, 1000).*

| K, coupling | Longest-lived, T_fs window: reading (seeds of 12) | ARI to 50/100: largest, midpoint | Longest-lived, full window | Species read at T\* | Current, T_fs window: setosa points, ARI to 50/100 |
|---|---|---|---|---|---|
| 5, Gaussian | Setosa + pair (12) | 0.964, 0.855 | Setosa + pair (12) | 0.05–0.07 | 32, 0.663 |
| 7, Gaussian | Setosa + pair (12) | 0.947, 0.778 | Setosa + pair (12) | None settled (0.09 on some seeds) | 33, 0.083 |
| 10, Gaussian | Setosa + pair (12) | 1.000, 0.815 | Setosa + pair (12) | About 0.11 | 25, 0.048 |
| 15, Gaussian | Setosa + pair (12) | 1.000, 0.871 | Setosa + pair (12) | None | 26, 0.054 |
| 5, Cauchy | Setosa + pair (9), Setosa + species (3) | 0.947, 0.839 | One lineage of 150 (12) | About 0.05 | 36, 0.186 |
| 10, Cauchy | Setosa + pair (12) | 0.930, 0.784 | Setosa + pair (12) | None settled | 29, 0.066 |
| 5, shared neighbours | Setosa in pieces + species (12) | 0.189, 0.164 | One lineage of 150 (12) | 0.03–0.09, setosa in pieces | 13, 0.110 |
| 7, shared neighbours | Setosa in pieces + pair (9), Setosa + pair (3) | 0.808, 0.786 | One lineage of 150 (12) | 0.06–0.11, setosa in pieces | 16, 0.648 |

*Landsat at 1 × (200, 400), parity grid and window: assertions passed of 12; median purity; median points covered. The K = 5 row is §13.15's
stream, with the measured arm's score.*

| K | Current | Size rule, largest | 0.10, largest | 0.15, largest | 0.25, largest | 0.10, midpoint | 0.25, midpoint |
|---|---|---|---|---|---|---|---|
| 5 | 12; 0.95; 899 | 12; 0.91; 2,238 | 11; 0.92; 2,444 | 10; 0.90; 2,520 | 9; 0.89; 2,684 | 12; 0.92; 1,720 | 12; 0.92; 1,678 |
| 10 | 1; 0.55; 1,934 | 4; 0.66; 2,792 | 9; 0.94; 2,289 | 9; 0.94; 2,289 | 11; 0.89; 2,475 | 2; 0.64; 2,516 | 10; 0.94; 2,015 |
| 20 | 2; 0.58; 1,850 | 6; 0.82; 3,128 | 8; 0.96; 2,770 | 9; 0.96; 2,753 | 9; 0.91; 2,784 | 5; 0.70; 2,866 | 6; 0.82; 2,828 |

*The toy at 1 × (200, 400), parity grid and window: assertions passed of 12; clusters; ARI to the stripes.*

| K | Current | All fixed, largest | All fixed, midpoint |
|---|---|---|---|
| 5 | 1; 12 clusters; ARI 0.150 | 2; 13 clusters; ARI 0.371 | 2; 14 clusters; ARI 0.355 |
| 10 | 5; 4 clusters; ARI 0.309 | 12; 3 clusters; ARI 0.689 | 12; 3 clusters; ARI 0.703 |
| 20 | 0; 3 clusters; ARI 0.305 | 12; 3 clusters; ARI 0.697 | 12; 3 clusters; ARI 0.706 |

Read against those:
- **The four defects aren't explained by the settings.** They come from the resolver's logic, and they show on every graph probed. The
  current representative holds 13–36 of setosa's 50 points on iris's graphs, and thresholds move between seeds on each, from 0.21 to 0.48
  overall. A count of levels depends on the grid and on nothing in the graph. *Whether the elbow fires* does depend on the graph and the
  grid, since it needs scores 1.5 apart. On iris's Gaussian graphs at the full window it doesn't, and at K = 10 under a Cauchy it does.
  Nothing justifies the cut where it fires.
- **The level reading is partly the graph's, as the user suspected.** "Longest-lived takes setosa plus the pair" holds under a Gaussian at K
  = 5–15 and a Cauchy at K = 10. Under shared neighbours at K = 5, with the T_fs window, it reads the species with setosa in pieces. That's the
  same direction as `HierarchyEom` on that graph in §12.25, though with this resolver setosa's pieces hold ARI to the species at 0.40. So persistence
  preferring the coarse stage is on record for these graphs and not in general.
- **The full-window reading collapses on some graphs.** At the cold edge of 10⁻⁴, the Cauchy at K = 5 and shared neighbours at K = 5 and 7 read
  one lineage of 150, the failure the toy shows at 10⁻⁶. Those graphs couple across the gap more strongly, so the giant lives inside the grid.
  That lineage reaches the cold edge, so `ColdCensored` marks it. The T_fs window avoids it on all three.
- **T\* doesn't carry between graphs.** The species' T\* moves from 0.05–0.07 at K = 5 to about 0.11 at K = 10, and at K = 15 no T\* tried reads them.
  That's the same closing of the stage with K that §12.25 found. So "T\* = 0.06" is a fact about iris's graph at K = 5.
- **The split share is K's as well.** §13.15's order on Landsat (the size rule, then 0.10, then 0.25) holds only at K = 5. At K = 10 and 20 the
  size rule is the worst of them and 0.25 passes most often, though 0.10 keeps the higher median purity. Across the three K, 0.10, 0.15 and 0.25 pass
  on 28, 28 and 29 of 36, and the size rule on 22. So 0.10 is defensible but not selected by this, and it stays provisional.
- **Largest over midpoint firms up.** The midpoint's advantage on Landsat belongs to K = 5. At the 0.10 share, at K = 10 and 20, its median purity is 0.64
  and 0.70, against 0.94 and 0.96, with 2 and 5 of 12 passing against 9 and 8. It depends on the share too: at 0.25 and K = 10 the midpoint recovers (10 of 12,
  0.94). On iris the largest leads at every K and coupling here.
- **Landsat's "real cost" belongs to K = 5.** §13.15 had current at the highest purity, the fixes trading 3–5 points for coverage. At K = 10 and 20
  current passes 1 and 2 of 12, at purity 0.55 and 0.59. There the fixes gain on both.
- **The toy's 12 of 12 is K's too.** K = 10 and 20 give it. At K = 5 the graph breaks the stripes up, into about 13 clusters, whichever resolver reads it.
- **Iris's first stage is the graph's on this recipe (§13.17).** One edge joins setosa to the rest on every graph here. Under the Gaussian it has J = 1.7·10⁻⁷ at
  K = 5 and 5.7·10⁻⁶ at K = 10, shut at every level swept. So reading that split shows the fixes keep it whole, 50 points where the current representative
  kept 5–44, and not that the resolver found it. The test that can fail needs the bridge felt. Under a Cauchy at K = 10 the edge has J = 0.0067 and clears
  δ̄ = 0.5 near J/ln 21 = 0.0022, inside the grid, and the built resolver follows it on 12 of 12 seeds at both budgets: one lineage of 150 at T\* = 0.001, then
  setosa's whole 50 plus the pair from T\* = 0.005 to 0.03. `LineagePersistence_IrisCauchy_TracksTheSetosaBridge` asserts that. T_fs (about 0.011) sits above the
  bridge, so with that window the longest-lived reading never sees the giant: there the window does part of the reading's work. The same goes for the Cauchy at
  K = 5 and shared neighbours (J = 0.0097–0.014), where the full window reads the giant.

None of that puts a defect or the recommendation in doubt, so the build goes on. The scope is what changes: this is K and the coupling only, on one
generator seed per synthetic dataset. The filter, the repair, the bandwidth rule, the gauge, q and θ weren't varied, and each of these readings could
move with them; §13.18 varies them.

**The verdict, and the decision.** On the revised compiler, none of the four defects changed, no reading or stage the recommendation relies on moved,
and the largest-against-midpoint call stands. The user approved §13.15's recommendation on this condition, with one addition:
lineages censored by the grid's cold edge are flagged, so the longest-lived reading's dependence on the bracket is visible. It
gets built as recommended.


**The build (`ad840ca`).** As recommended, with the cold-edge flag:
- `LineagePersistenceConfig` holds the options, since the list had outgrown a signature, and `ClusterLineage` gains `Lifetime`, `ColdCensored` and
  `Levels`, replacing `TSpan`.
- **Three decisions the measurements left open.** A level holding two clusters of a lineage counts once, as ∫ δ̄ d ln T says, where the measured arm
  summed them. A T\* outside the levels read throws, since the harness's snapping read another stage silently. A lineage left with no point isn't
  selected, so label k is always `Selected[k]`. In the REPL, a T\* reads the full grid, so its lineages stay whole.
- **Against the measured arm**, on all 150 sweeps and the second draw's 150, in both windows and all three representatives, at the longest-lived reading and
  eight T\*: lifetimes match everywhere. Counting a level once reorders labels widely and rarely changes a partition. On Landsat at the low budget and the T_fs window, it does on 1 of 12 seeds
  on one stream and 2 of 12 on the other, at ARI 0.85, 0.77 and 0.89 to the measured partition at the largest level. Everywhere else, ARI ≥ 0.998. On Landsat the
  largest level then clears 0.85 on 21 of 24 seeds, rather than the 20 above, and the seed the test runs passes on both streams.
- **The parity tests** pin their graph as resolved, and assert bounds that held on every seed measured: all 24 runs at their budget, on the two streams. So
  they're statements about those graphs. `VizCore.Tests` passes in full.

Harness and raw tables: `side-session-notes/.../lineage-persistence/recheck/`.

### 13.17 Addendum, 2026-11-02: the graphs behind round 2's numbers (C58)

The user's objection: "these experiments that involve running SPC aren't taking into account what the settings on the graph
are, these things needs to be made explicit so at least we know and can consider if there settings used might explain the
results. default settings != correct settings".

It holds. §13.1–§13.12 quote results by dataset and never name K, and §13.14 names K and little else. Once the settings are
read, three of round 2's results turn out to be largely the graph's doing: the bracket's hot end, the cold end on the toy, and
the setosa half of C49. C34 had already recorded the mechanism behind the last, and I didn't apply it.

No SPC ran for this section. The graphs were built on the current compiler, the settings read from
`GraphBuildResult.Resolved`, and percolation run over the edges. Harness and raw output:
`side-session-notes/.../graph-settings-round2/`.

**The graphs round 2 ran on.** All use `BwdParityTests`' recipe: Euclidean distance on raw features, KNN topology, mutual
filter, MST repair, `PathNeighbor` refinement, a Gaussian kernel with bandwidth a = the mean edge length, gauge g = 1/K̂ over
the edges after repair, no LMP, floor 10⁻¹⁰, q = 20 unless stated. Each is one component. s̄ is the mean node strength.

| Graph | N × D | k | K̂ | In-degree skew | Largest component before repair | Repair edges | a | s̄ (p10, p90, max) |
|---|---|---|---|---|---|---|---|---|
| Uniform cloud | 400 × 2 | 10 | 8.46 | 0.18 | 1.000 | 0 | 0.058 | 0.603 (0.386, 0.816, 0.96) |
| The toy | 3,200 × 2 | 10 | 7.91 | −0.44 | 0.993 | 12 (0.1%) | 0.162 | 0.636 (0.159, 0.945, 1.12) |
| Iris | 150 × 4 | 5 | 3.49 | 0.18 | 0.527 | 15 (5.7%) | 0.307 | 0.616 (0.151, 1.126, 1.43) |
| Iris | 150 × 4 | 10 | 7.04 | −0.02 | 0.633 | 5 (0.9%) | 0.365 | 0.613 (0.179, 1.123, 1.27) |
| Landsat | 6,435 × 36 | 5 | 2.81 | 1.51 | 0.779 | 983 (10.9%) | 22.7 | 0.614 (0.185, 1.170, 2.55) |

BlattHierarchy's two graphs are in §13.15 and §13.16, which state their recipe.

- **Refinement has no effect on these.** `Auto` resolves to `PathNeighbor`, which takes the smaller of the edge and the
  shortest path (`PathNeighborRefiner.cs:84`), and under Euclidean distance the triangle inequality makes the edge the smaller.
  Against the true distances, repair edges included, the largest difference over all five graphs is 5.6×10⁻¹⁷. It could only
  matter on a dissimilarity that breaks the triangle inequality.
- **"Default" has been standing in for settings.** §12.28 calls Gaussian K = 10 "the pipeline's default graph". It's the recipe
  at K = 10. Nothing in round 2 ran on the compiler's actual defaults, and they make a different graph. The REPL's defaults
  are close to these, except that repair and LMP stay off unless asked for:

  | Only K and a Gaussian kernel named | Filter | Repair (edges) | a (recipe's a over this) | LMP | Coupled components | s̄ |
  |---|---|---|---|---|---|---|
  | Uniform cloud, k = 10 | OR | none | 0.017 (3.5) | on | 1 | 2.58 |
  | The toy, k = 10 | OR | none | 0.056 (2.9) | off | 57 | 1.17 |
  | Iris, k = 5 | OR | MST (1) | 0.121 (2.5) | off | 1 | 0.60 |
  | Iris, k = 10 | OR | MST (1) | 0.141 (2.6) | off | 1 | 0.98 |
  | Landsat, k = 5 | OR | none | 6.73 (3.4) | off | 177 | 0.09 |

  The bandwidth rule is `MadConsistencyFactor`, with no gauge. `Auto` picks LMP and repair per dataset, and s̄ spans a factor of
  29. So neither column is "correct": the recipe is one chosen graph and the defaults are another.

**The recipe pins the temperature scale (C58).** With g = 1/K̂, the mean node strength is exactly the mean kernel value, because
s̄ = K̂·⟨J⟩ = K̂·g·⟨κ⟩ = ⟨κ⟩. With a = the mean edge length and a Gaussian kernel, that is ⟨e^(−d²/2a²)⟩ ≈ e^(−1/2) = 0.607,
whatever the data or K. Over the toy, iris and Landsat at k = 5, 10, 20, 40 and the cloud, s̄ runs 0.603–0.643. T_ps's
prefactor, 0.1516, is e^(−1/2)/4, the same number. What follows from that:
- **The hot end's four checks are one check.** I read S₂·N = 1.12–1.14 at T = 0.357 on four graphs as support for the multiplier
  of 4. To first order S₂·N ≈ 1 + s̄/(qT) = 1.09, the same arithmetic each time. The lower percolation envelope gives 1.10–1.13
  from the graph alone at every k above. The upper envelope is no use there (6.9 to 806).
- **"The melt barely moves with K" (§12.27, C45) is the same fact.** T_ps tracks the measured melts because the recipe normalizes
  them to it. It isn't evidence about the data.
- **What keeps the hot end safe on this recipe.** A cluster's strength is at most its degree over K̂, so at most k/K̂ on a mutual
  graph, setting repair edges aside. T = 0.357 clears a melt at s/(d·K_d) while that stays under about 2.3. The highest here is
  Landsat's, 1.78 at k = 5 and 1.88 at k = 10–40, and hub-heavier data could pass it. Arithmetic, not measured.
- **Off the recipe, none of this transfers.** On these same edges s̄ is 0.52–0.56 under Cauchy and 0.18–0.26 under Gaussian with
  LMP, which also fragments (coupled components 1, 75, 29, 6 and 1,862 in the table's order). Neither declares BWD units.
- **The recipe doesn't pin the spread.** Strength p10 to p90 spans 0.75 e-folds on the uniform cloud and 1.8–2.0 on the rest. By
  C45 local melts scale with local strength, so this spread is a candidate for how wide a graph's transitions are, and so for what
  a grid has to resolve. Not measured.

**K moves the rest.** Parity recipe, graph only. S₂ at the cold end T = 0.00446 lies between the percolation envelopes (C43):

| k | The toy: largest before repair, repair edges, S₂ | Iris: same | Landsat: same |
|---|---|---|---|
| 5 | 0.192, 83, [0.631, 0.831] | 0.527, 15, [0.538, 0.552] | 0.779, 983, [0.992, 0.998] |
| 10 | 0.993, 12, [0.838, 0.936] | 0.633, 5, [0.540, 0.555] | 0.946, 282, [0.986, 0.997] |
| 20 | 0.999, 1, [0.949, 0.995] | 0.667, 1, [0.554, 0.571] | 0.991, 52, [0.982, 0.998] |
| 40 | 1.000, 0, [0.987, 1.000] | 0.667, 1, [0.557, 0.640] | 0.999, 6, [0.967, 0.997] |

- **The toy's cold end is a k = 10 reading.** The S₂ = 0.858 I measured sits inside its row. k = 5 can't reach 0.84, and k = 20 starts
  at 0.95, so the same multiplier means something different at each. The toy's k = 10 also sits just above a connectivity jump:
  0.192 to 0.993. Within that graph, one bandwidth across two densities leaves the background at strength 0.159 (p10) against a
  median of 0.703, and that is where C22's cold-edge trouble lives.
- **Landsat at k = 5 is close to a tree.** K̂ = 2.81, one edge in nine added by repair, in-degree skew 1.51. §12.29's "no lever finds
  the six classes" covers K ∈ {5, 10} on raw features with one seed. K = 20 and 40 are unread, and higher K doesn't change the cold
  end's connectedness.

**Iris's setosa hangs from one edge.** At every k above, exactly one edge joins setosa to the other species, an MST repair edge
about 1.64 long. A bridge is open in the FK measure with probability exactly p̃ = p/(p + q(1 − p)), largest at the grid's cold end:

| k | The edge's J | p̃ at T = 0.00446 | versicolor–virginica cut: edges, ΣJ |
|---|---|---|---|
| 5 | 1.7×10⁻⁷ | 2.0×10⁻⁶ | 13, 1.68 |
| 10 | 5.7×10⁻⁶ | 6.4×10⁻⁵ | 34, 2.35 |
| 20 | 1.2×10⁻⁴ | 1.3×10⁻³ | 76, 2.65 |
| 40 | 9.5×10⁻⁴ | 1.2×10⁻² | 285, 4.38 |

Over the whole bracket, then, the split is there from the cold end. S₂ can't pass (50² + 100²)/150² = 0.556 on k = 5 or 10, as
the envelopes above show.
- **C49 weakens.** "No selected lineage mixes setosa with the others in 60 of 60 runs" can't fail on this graph. I restated
  `LineagePersistence_Iris_SelectsPersistentSpeciesLineages` to assert it, and only its "both sides present" half has content. The
  claim isn't false, but it carries almost no weight about the resolver. C34 recorded this mechanism in round 1.
- **C57's iris row stands on the same split.** 12 of 12 seeds at ARI 1.000 shows the fixed resolver doesn't damage a split the graph
  enforces. §13.16 already says the like of the Gaussian BlattHierarchy. The defects it found are untouched by this.
- **"Not the species" is a k = 5, Gaussian reading.** §12.25's shared-neighbour coupling, at k = 5, widened that stage to 0.75 and
  `HierarchyEom` selected three. The cut's ΣJ grows with k, which fits k = 10 having no species stage.
- **A test with teeth needs a graph where the bridge is felt.** Under Cauchy the same edge at k = 5 gets J ≈ 0.01 (arithmetic), which
  is on the grid. BlattHierarchy's Cauchy graph is the one on record that tests the level.

**Each result, scoped.**

| Result | Rests on | What in the graph could explain it | How to read it now |
|---|---|---|---|
| Hot end: multiplier 4, S₂·N 1.12–1.14 (§13.14) | Toy k = 10, iris k = 5, 10, Landsat k = 5 | s̄ pinned by the gauge and bandwidth rule | One check, on this recipe. Safe by arithmetic while k/K̂ stays under about 2.3. Says nothing off the recipe |
| Cold end: multiplier 0.05, S₂ = 0.858 (§13.14) | Toy k = 10 | K, one bandwidth on two densities | A reading at k = 10 on one dataset |
| Melt at 0.87·T_ps for q = 5, 20, 100 (§13.14) | Uniform cloud k = 10 only | Homogeneous: half the strength spread of the others | The q-dependence on one graph. 0.87 isn't shown to be a constant, and across E20's panel it isn't one (§13.20) |
| C45's melts, d·K_d | s ≈ 0.6, d ≈ 7 from iris k = 10 | s̄ pinned; dense clusters assumed | Prediction for this recipe's dense clusters. Doesn't apply to near-tree graphs such as Landsat k = 5 |
| C46, C53: metastable windows, barrier | Arithmetic at K = 5–10, q = 20 | Degree, cut size, intrinsic dimension | As scoped there. No run behind it |
| C49 | Iris k = 5 | The setosa bridge; K and kernel for the species | Above |
| C57, iris row | Iris k = 5 | The setosa bridge | Above. Other graphs as §13.16 states |
| Densities quoted in §13.3, §13.4 (iris's minor melt 0.09 e-folds, the toy's about 400 points for D_J ≤ 4, BlattHierarchy's 145) | Round 1's dumps: toy and iris on the recipe at k = 10, BlattHierarchy on Cauchy k = 5 | Stage widths move with K and kernel (§12.27–§12.29) | Per graph. The graph is part of the system whose volatility sets the density |

Standing: the T_ps correction is the paper's formula and doesn't depend on any of this. The certification stack (§13.5) is built
from quantities that don't assume a graph, but its thresholds have been reasoned on these graphs and tried on none.

**How every SPC result states its graph from here on.** Read from `Resolved`, one line, for example:

> iris 150 × 4, Euclidean, raw; KNN k = 5, mutual (skew 0.18), MST repair (15 edges, largest 0.527 before), `PathNeighbor`; Gaussian
> a = 0.307 (mean edge), g = 0.286 (1/K̂, after repair), no LMP, floor 10⁻¹⁰; K̂ = 3.49, s̄ = 0.616 (0.151, 1.126), one component,
> weakest bridge J = 1.7×10⁻⁷; q = 20, budget, grid, seeds, commit.

A claim about the data or the method needs more than one graph behind it, and says when only one was tried.

**What this buys for the stopping question.** Two things.
- **The bad news.** A stopping rule tried on one recipe is tried on one recipe. The experiments in §13.12 need a graph axis.
- **The good news, and it bears on the earlier question of what can be learned cheaply up front.** These readings took seconds, with
  no SPC: the bridges and what's open at the grid's ends, the strength spread, S₂'s envelopes at both ends of the bracket. They say
  in advance which splits are the graph's rather than the sampler's, and so which questions a sweep can't answer. Not built; it
  would be the user's call.

**E20. The graph panel (run: §13.20).** The toy, BlattHierarchy, AnisotropicGaussian and Landsat at K ∈ {5, 10, 20}, Gaussian and Cauchy,
with the recipe's gauge. Read the hot end's S₂·N, melts over T_ps, the cold end's S₂ and §13.12's stopping quantities, each under its
graph line. Which of round 2's readings survive across the panel, and which belong to one graph?

### 13.18 Addendum, 2026-11-02: `LineagePersistence` across the remaining graph settings (C59)

§13.16 scoped its readings to K and the coupling, and said the filter, the repair, the bandwidth rule, the gauge, q and θ could each move them. This varies those, one at a time.

**Neither default needs reconsidering on this evidence.** The largest level and the 0.10 share both stand under the criteria written before the sweeps, and 0.10 stays provisional. Nothing was changed. The readings themselves do move, and they follow the graph:

| Setting | Moved | Held |
|---|---|---|
| Filter: OR for mutual | Landsat: 0 and 1 of 12 passing at K = 5 and 10, purity 0.58–0.59. Iris at K = 5: T_fs rises 14-fold, so that window reads the species. The toy's full window reads one lineage | Iris at K = 10 under both kernels. The toy at T_fs. BlattHierarchy |
| Repair: none | Iris at K = 5: setosa in pieces. BlattHierarchy: fine only, ARI 0.88 | Landsat at T_fs. The toy. Iris's reading at K = 10 |
| Bandwidth rule: MAD | Every dataset, toward finer stages. Iris at K = 5 reads the species on every window, Landsat 5 classes with 33–42% less covered, the toy fragments, BlattHierarchy medium or fine by seed. T\* falls by 6–55 times | Iris's reading at K = 10 |
| `ScaleEdges`: before repair | Nothing beyond the noise | Every reading |
| Gauge: none | On the same lens, graphs with K̂ ≥ 5 lose the hot end. On the lens × K̂, nothing | Every reading on that lens |
| q: 5 and 40 | T\*, as 1/ln(q − 1). Landsat at K = 5 and q = 5: 3 of 12, purity 0.32, and 0 of 12 at the higher budget. θ = 0.6 restores it to 12 of 12 at both | Readings on iris at T_fs, the toy, BlattHierarchy. q = 40 everywhere |
| θ: 0.3–0.7 | T\*. Landsat's counts. The toy at 0.7 | Iris and BlattHierarchy at all five |

Two findings reach past the brief and are the user's to decide: `auto` stops short of Landsat's transition under the MAD bandwidth, and the REPL's [T_fs, T_ps] window reads something different from T_fs alone. Both are below.

**What ran.** A build from an export of `aeebe0d`, read through `LineagePersistence.Resolve`, at 12 seeds (42, 1–11). One base sweep matches §13.16's cache byte for byte, and Landsat at K = 10 reproduces §13.16's row. Seven base graphs on the recipe (mutual, MST, mean edge length after repair, gauge 1/K̂, no LMP, q = 20), each changed one setting at a time. "Compiler defaults" sets K and the kernel only, so it changes several at once. θ runs on the base sweeps with no new sampling.
- *Iris:* K = 5 and 10 under a Gaussian, K = 10 under a Cauchy. 96 log steps on [10⁻⁴, top of T_ps(q)'s bracket], at 4 × (500, 1000) and at 1 × (200, 400). Tables show the higher.
- *The toy, Landsat:* T_ps(q)'s bracket with 48 levels, at 1 × (200, 400). The toy at K = 10, Landsat at K = 5 and 10.
- *BlattHierarchy:* K = 5 under a Cauchy, 161 log steps on [10⁻⁶, top of the bracket], at 1 × (200, 400).
- *Also:* no gauge on the lens × K̂, since the gauge is a rescaling of T. Graphs outside BWD's units on their own `auto` bracket, 48 levels, at 1 × (200, 400).

That's 63 graphs and 133 cells, read in one pass as exploration. The criteria for "moved" and for bringing a default back were written first (`lineage-persistence/settings-probe/README.md`). A reading moved if the modal reading changes, its seeds fall by 3 or more of 12, or a median ARI or purity moves by 0.05 or more.

The gauge gives that rule a yardstick. No gauge on the lens × K̂ is base's model on other draws, since the seed fold takes T's bits. The reading matches on all seven graphs, T_fs·K̂ within 9%. The gaps are up to 4 of 12 on a count near its threshold (iris's Cauchy graph, 7 against 11), 0.035 on ARI and 0.015 on purity. So 3 of 12 is about the noise on such a count.

**The graphs, as resolved.** All are Euclidean kNN with `PathNeighbor` refinement (no effect under Euclidean distance), no LMP, a floor of 10⁻¹⁰, and q = 20 bar the two arms named for it. No gauge and q = 5, 40 change nothing below except the gauge or q.

| Graph | Arm | Filter | Edges (K̂) | Largest component before repair | Repair edges | Components | Bandwidth rule | a | Cut by the floor | Scale edges | Gauge |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Iris, K = 5, Gaussian | Base | mutual | 262 (3.49) | 53% | 15 | 1 | mean edge | 0.3065 | 0 | after | 0.2863 |
|  | OR filter | OR | 517 (6.89) | 65% | 1 | 1 | mean edge | 0.3896 | 0 | after | 0.1451 |
|  | No repair | mutual | 247 (3.29) | 53% | 0 | 16 | mean edge | 0.2893 | 0 | after | 0.3036 |
|  | MAD bandwidth | mutual | 262 (3.49) | 53% | 15 | 1 | MAD | 0.1212 | 0 | after | 0.2863 |
|  | Scale before repair | mutual | 262 (3.49) | 53% | 15 | 1 | mean edge | 0.2893 | 0 | before | 0.2863 |
|  | Compiler defaults | OR | 504 (6.72) | 65% | 1 | 1 | MAD | 0.1212 | 13 | before | none |
| Iris, K = 10, Gaussian | Base | mutual | 528 (7.04) | 63% | 5 | 1 | mean edge | 0.3645 | 0 | after | 0.1421 |
|  | OR filter | OR | 995 (13.27) | 67% | 1 | 1 | mean edge | 0.4754 | 0 | after | 0.0754 |
|  | No repair | mutual | 523 (6.97) | 63% | 0 | 6 | mean edge | 0.3602 | 0 | after | 0.1434 |
|  | MAD bandwidth | mutual | 525 (7.00) | 63% | 5 | 1 | MAD | 0.1414 | 3 | after | 0.1429 |
|  | Scale before repair | mutual | 528 (7.04) | 63% | 5 | 1 | mean edge | 0.3602 | 0 | before | 0.1421 |
|  | Compiler defaults | OR | 967 (12.89) | 67% | 1 | 1 | MAD | 0.1414 | 28 | before | none |
| Iris, K = 10, Cauchy | Base | mutual | 528 (7.04) | 63% | 5 | 1 | mean edge | 0.3645 | 0 | after | 0.1421 |
|  | OR filter | OR | 995 (13.27) | 67% | 1 | 1 | mean edge | 0.4754 | 0 | after | 0.0754 |
|  | No repair | mutual | 523 (6.97) | 63% | 0 | 6 | mean edge | 0.3602 | 0 | after | 0.1434 |
|  | MAD bandwidth | mutual | 528 (7.04) | 63% | 5 | 1 | MAD | 0.09535 | 0 | after | 0.1421 |
|  | Scale before repair | mutual | 528 (7.04) | 63% | 5 | 1 | mean edge | 0.3602 | 0 | before | 0.1421 |
|  | Compiler defaults | OR | 995 (13.27) | 67% | 1 | 1 | MAD | 0.09535 | 0 | before | none |
| The toy, K = 10, Gaussian | Base | mutual | 12,655 (7.91) | 99% | 12 | 1 | mean edge | 0.1622 | 0 | after | 0.1264 |
|  | OR filter | OR | 19,357 (12.10) | 100% | 0 | 1 | mean edge | 0.2206 | 0 | after | 0.0827 |
|  | No repair | mutual | 12,643 (7.90) | 99% | 0 | 13 | mean edge | 0.162 | 0 | after | 0.1265 |
|  | MAD bandwidth | mutual | 12,019 (7.51) | 99% | 12 | 56 | MAD | 0.05568 | 636 | after | 0.1331 |
|  | Scale before repair | mutual | 12,655 (7.91) | 99% | 12 | 1 | mean edge | 0.162 | 0 | before | 0.1264 |
|  | Compiler defaults | OR | 14,747 (9.22) | 100% | 0 | 57 | MAD | 0.05568 | 2109 | before | none |
| Landsat, K = 5, Gaussian | Base | mutual | 9,048 (2.81) | 78% | 983 | 1 | mean edge | 22.71 | 0 | after | 0.3556 |
|  | OR filter | OR | 24,284 (7.55) | 99% | 0 | 1 | mean edge | 24.8 | 0 | after | 0.1325 |
|  | No repair | mutual | 8,065 (2.51) | 78% | 0 | 984 | mean edge | 22.32 | 0 | after | 0.3990 |
|  | MAD bandwidth | mutual | 8,925 (2.77) | 78% | 983 | 66 | MAD | 6.732 | 123 | after | 0.3605 |
|  | Scale before repair | mutual | 9,048 (2.81) | 78% | 983 | 1 | mean edge | 22.32 | 0 | before | 0.3556 |
|  | Compiler defaults | OR | 15,742 (4.89) | 99% | 0 | 177 | MAD | 6.732 | 524 | before | none |
| Landsat, K = 10, Gaussian | Base | mutual | 17,109 (5.32) | 95% | 282 | 1 | mean edge | 23.84 | 0 | after | 0.1881 |
|  | OR filter | OR | 47,850 (14.87) | 100% | 0 | 1 | mean edge | 26.59 | 0 | after | 0.0672 |
|  | No repair | mutual | 16,827 (5.23) | 95% | 0 | 283 | mean edge | 23.77 | 0 | after | 0.1912 |
|  | MAD bandwidth | mutual | 16,872 (5.24) | 95% | 282 | 36 | MAD | 7.762 | 237 | after | 0.1907 |
|  | Scale before repair | mutual | 17,109 (5.32) | 95% | 282 | 1 | mean edge | 23.77 | 0 | before | 0.1881 |
|  | Compiler defaults | OR | 31,459 (9.78) | 100% | 0 | 51 | MAD | 7.762 | 853 | before | none |
| BlattHierarchy, K = 5, Cauchy | Base | mutual | 2,169 (3.62) | 4% | 82 | 1 | mean edge | 0.08313 | 0 | after | 0.2766 |
|  | OR filter | OR | 3,933 (6.55) | 8% | 20 | 1 | mean edge | 0.1059 | 0 | after | 0.1526 |
|  | No repair | mutual | 2,087 (3.48) | 4% | 0 | 83 | mean edge | 0.06391 | 0 | after | 0.2875 |
|  | MAD bandwidth | mutual | 2,169 (3.62) | 4% | 82 | 1 | MAD | 0.02741 | 0 | after | 0.2766 |
|  | Scale before repair | mutual | 2,169 (3.62) | 4% | 82 | 1 | mean edge | 0.06391 | 0 | before | 0.2766 |
|  | Compiler defaults | OR | 3,933 (6.55) | 8% | 20 | 1 | MAD | 0.02741 | 0 | before | none |

`auto`, as `AutoBracket` resolves it. `T_ps` marks BWD's q-only bracket, and the rest are edge statistics over the gauge.

| Graph | Base | OR filter | No repair | Scale before repair | MAD bandwidth | No gauge | q = 5 | q = 40 | Compiler defaults |
|---|---|---|---|---|---|---|---|---|---|
| Iris, K = 5, Gaussian | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | [1.16·10⁻⁴, 0.0116] | [0.0222, 2.22] | T_ps [0.00646, 0.516] | T_ps [0.00381, 0.305] | [1.2·10⁻⁴, 0.012] |
| Iris, K = 10, Gaussian | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | [1.1·10⁻⁴, 0.011] | [0.0442, 4.42] | T_ps [0.00646, 0.516] | T_ps [0.00381, 0.305] | [1.41·10⁻⁴, 0.0141] |
| Iris, K = 10, Cauchy | [0.00451, 0.451] | [0.00477, 0.477] | [0.00461, 0.461] | [0.00441, 0.441] | [1.11·10⁻⁴, 0.0111] | [0.0317, 3.17] | [0.00839, 0.839] | [0.00366, 0.366] | [6.62·10⁻⁴, 0.0662] |
| The toy, K = 10, Gaussian | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | [1.05·10⁻⁴, 0.0105] | [0.0564, 5.64] | T_ps [0.00646, 0.516] | T_ps [0.00381, 0.305] | [3.58·10⁻⁴, 0.0358] |
| Landsat, K = 5, Gaussian | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | [3.6·10⁻⁶, 3.6·10⁻⁴] | [0.019, 1.9] | T_ps [0.00646, 0.516] | T_ps [0.00381, 0.305] | [9.57·10⁻⁶, 9.57·10⁻⁴] |
| Landsat, K = 10, Gaussian | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | T_ps [0.00446, 0.357] | [1.6·10⁻⁵, 0.0016] | [0.0364, 3.64] | T_ps [0.00646, 0.516] | T_ps [0.00381, 0.305] | [7.3·10⁻⁵, 0.0073] |
| BlattHierarchy, K = 5, Cauchy | [0.00689, 0.689] | [0.00604, 0.604] | [0.0049, 0.49] | [0.00466, 0.466] | [6.5·10⁻⁴, 0.065] | [0.0249, 2.49] | [0.0128, 1.28] | [0.00559, 0.559] | [0.0016, 0.16] |

The edge joining setosa to the rest: how many, and J.

| Graph | Base | OR filter | No repair | Scale before repair | MAD bandwidth | No gauge | q = 5 | q = 40 | Compiler defaults |
|---|---|---|---|---|---|---|---|---|---|
| Iris, K = 5, Gaussian | 1: 1.7·10⁻⁷ | 1: 2.1·10⁻⁵ | none | 1: 3·10⁻⁸ | 1: 4.9·10⁻⁴¹ | 1: 6.1·10⁻⁷ | 1: 1.7·10⁻⁷ | 1: 1.7·10⁻⁷ | 1: 1.7·10⁻⁴⁰ |
| Iris, K = 10, Gaussian | 1: 5.7·10⁻⁶ | 1: 2·10⁻⁴ | none | 1: 4.5·10⁻⁶ | 1: 8.4·10⁻³¹ | 1: 4·10⁻⁵ | 1: 5.7·10⁻⁶ | 1: 5.7·10⁻⁶ | 1: 5.9·10⁻³⁰ |
| Iris, K = 10, Cauchy | 1: 0.0067 | 1: 0.0058 | none | 1: 0.0065 | 1: 4.8·10⁻⁴ | 1: 0.047 | 1: 0.0067 | 1: 0.0067 | 1: 0.0034 |

**The readings.** Read through the built resolver at θ = 0.5 and the 0.10 share, largest level unless the column says otherwise. `auto` rows are at the low budget. Iris's readings use §13.16's labels, with "pieces" for setosa in pieces. The T\* column lists the slices reading setosa plus the species on at least 9 of 12 seeds, on a ladder of every third level, about 1.3 times apart.

*Iris, K = 5, Gaussian.*

| Arm | T_fs, T_ps (seeds with a cliff, if not 12) | T_fs window: reading | ARI to 50/100: largest, midpoint | Full window: reading; seeds `ColdCensored` | [T_fs, T_ps]: reading | Species at T* (≥ 9 seeds) |
|---|---|---|---|---|---|---|
| Base | 0.00442, 0.038 | setosa + pair (12) | 0.965, 0.855 | setosa + pair (12); 12 | setosa + pair (12) | 0.0493–0.0638 |
| OR filter | 0.0611, 0.0826 | setosa + species (11), setosa + pair (1) | 0.293, 0.257 | setosa + pair (12); 12 | setosa + pair (12) | 0.0826 |
| No repair | 0.0515, 0.0826 | pieces + species (12) | 0.107, 0.084 | pieces + pair (12); 12 | pieces + species (12) | 0.0493–0.0826, setosa in pieces |
| Scale before repair | 0.00341, 0.038 | setosa + pair (12) | 0.965, 0.855 | setosa + pair (12); 12 | setosa + pair (12) | 0.0493–0.0638 |
| MAD bandwidth | 4.92·10⁻⁴, 0.00171 | setosa + species (11), setosa + one species (1) | 0.319, 0.255 | setosa + species (11), setosa + one species (1); 12 | setosa + species (12) | 4.71·10⁻⁴–0.00222 |
| No gauge | 0.0154, 0.127 | setosa + pair (12) | 0.965, 0.855 | setosa + pair (12); 12 | setosa + pair (12) | 0.179–0.232 |
| q = 5 | 0.00524, 0.0544 | setosa + pair (12) | 1.000, 0.938 | setosa + pair (12); 12 | setosa + pair (12) | 0.112–0.147 |
| q = 40 | 0.00411, 0.0325 | setosa + pair (12) | 0.965, 0.855 | setosa + pair (12); 12 | setosa + pair (12) | 0.0437 |
| Compiler defaults | 1.29·10⁻⁴, 0.00807 | setosa + pair (12) | 0.734, 0.683 | setosa + pair (12); 12 | setosa + pair (12) | 0.00287–0.00807 |
| No gauge, × K̂ lens | 0.0155, 0.133 | setosa + pair (12) | 0.965, 0.855 | setosa + pair (12); 12 | setosa + pair (12) | 0.172–0.223 |
| MAD bandwidth, `auto` | 4.59·10⁻⁴, 0.00164 | setosa + species (9), setosa + one species (3) | 0.319, 0.251 | setosa + species (9), setosa + one species (3); 12 | setosa + species (12) | 5.06·10⁻⁴–0.0022 |
| No gauge, `auto` | 0.0234, 0.143 | setosa + pair (12) | 0.947, 0.855 | setosa + pair (12); 12 | setosa + pair (12) | 0.313, setosa in pieces |
| Compiler defaults, `auto` | 1.54·10⁻⁴, 0.00813 | setosa + pair (8), setosa + species (4) | 0.720, 0.676 | setosa + pair (12); 12 | setosa + pair (8), setosa + species (4) | 0.00305–0.00737 |

*Iris, K = 10, Gaussian.*

| Arm | T_fs, T_ps (seeds with a cliff, if not 12) | T_fs window: reading | ARI to 50/100: largest, midpoint | Full window: reading; seeds `ColdCensored` | [T_fs, T_ps]: reading | Species at T* (≥ 9 seeds) |
|---|---|---|---|---|---|---|
| Base | 0.00373, 0.0585 | setosa + pair (12) | 1.000, 0.815 | setosa + pair (12); 12 | setosa + pair (12) | 0.107 |
| OR filter | 0.0168, 0.09 | setosa + pair (12) | 1.000, 0.947 | setosa + pair (12); 12 | setosa + pair (12) | None |
| No repair | 0.0124, 0.0638 | setosa + pair (12) | 0.831, 0.791 | setosa + pair (12); 12 | setosa + pair (12) | 0.107 |
| Scale before repair | 0.00372, 0.0585 | setosa + pair (12) | 1.000, 0.815 | setosa + pair (12); 12 | setosa + pair (12) | None |
| MAD bandwidth | 10⁻⁴, 0.00442 | setosa + pair (12) | 0.748, 0.676 | setosa + pair (12); 12 | setosa + pair (12) | 0.00372–0.00482 |
| No gauge | none (0) | setosa + pair (12) | 1.000, 1.000 | setosa + pair (12); 12 | setosa + pair (12) | None |
| q = 5 | 0.00438, 0.0934 | setosa + pair (12) | 1.000, 0.839 | setosa + pair (12); 12 | setosa + pair (12) | None |
| q = 40 | 0.00377, 0.0475 | setosa + pair (12) | 1.000, 0.815 | setosa + pair (12); 12 | setosa + pair (12) | None |
| Compiler defaults | 0.00121, 0.0349 | setosa + pair (12) | 0.734, 0.668 | setosa + pair (12); 12 | setosa + pair (12) | 0.0294–0.038 |
| No gauge, × K̂ lens | 0.0285, 0.412 | setosa + pair (12) | 1.000, 0.815 | setosa + pair (12); 12 | setosa + pair (12) | 0.753 |
| MAD bandwidth, `auto` | 1.1·10⁻⁴, 0.00454 | setosa + pair (12) | 0.720, 0.676 | setosa + pair (12); 12 | setosa + pair (12) | 0.00373–0.00501 |
| No gauge, `auto` | 0.0442, 0.421 | setosa + pair (12) | 0.982, 0.815 | setosa + pair (12); 12 | setosa + pair (12) | None |
| Compiler defaults, `auto` | none (0) | setosa + pair (12) | 0.855, 0.734 | setosa + pair (12); 12 | setosa + pair (12) | None |

*Iris, K = 10, Cauchy.*

| Arm | T_fs, T_ps (seeds with a cliff, if not 12) | T_fs window: reading | ARI to 50/100: largest, midpoint | Full window: reading; seeds `ColdCensored` | [T_fs, T_ps]: reading | Species at T* (≥ 9 seeds) |
|---|---|---|---|---|---|---|
| Base | 0.0114, 0.0537 | setosa + pair (12) | 0.930, 0.783 | setosa + pair (12); 0 | setosa + pair (12) | 0.0826 |
| OR filter | 0.032, 0.0757 | setosa + pair (12) | 1.000, 0.896 | setosa + pair (12); 0 | setosa + pair (12) | None |
| No repair | 0.0092, 0.0585 | setosa + pair (12) | 0.896, 0.791 | setosa + pair (12); 12 | setosa + pair (12) | 0.0826 |
| Scale before repair | 0.0114, 0.0537 | setosa + pair (12) | 0.930, 0.783 | setosa + pair (12); 0 | setosa + pair (12) | None |
| MAD bandwidth | 0.00102, 0.0068 | setosa + pair (12) | 0.896, 0.783 | setosa + pair (12); 0 | setosa + pair (12) | 0.0135 |
| No gauge | none (0) | one lineage of 150 (12) | 0.000, 0.000 | one lineage of 150 (12); 12 | one lineage of 150 (12) | None |
| q = 5 | 0.0232, 0.0934 | setosa + pair (12) | 0.965, 0.783 | one lineage of 150 (12); 12 | setosa + pair (12) | None |
| q = 40 | 0.00878, 0.0437 | setosa + pair (12) | 0.965, 0.783 | setosa + pair (12); 0 | setosa + pair (12) | None |
| Compiler defaults | 0.0227, 0.107 | setosa + pair (12) | 1.000, 0.904 | setosa + pair (12); 0 | setosa + pair (12) | None |
| No gauge, × K̂ lens | 0.0769, 0.378 | setosa + pair (12) | 0.965, 0.783 | setosa + pair (12); 0 | setosa + pair (12) | 0.581 |
| Base, `auto` | 0.0109, 0.0522 | setosa + pair (12) | 0.965, 0.787 | setosa + pair (12); 12 | setosa + pair (12) | None |
| OR filter, `auto` | 0.0307, 0.0741 | setosa + pair (12) | 1.000, 0.909 | setosa + pair (12); 12 | setosa + pair (12) | None |
| No repair, `auto` | 0.0101, 0.0589 | setosa + pair (12) | 0.879, 0.799 | setosa + pair (12); 12 | setosa + pair (12) | None |
| Scale before repair, `auto` | 0.0117, 0.0511 | setosa + pair (12) | 0.960, 0.783 | setosa + pair (12); 12 | setosa + pair (12) | None |
| MAD bandwidth, `auto` | 0.00111, 0.00677 | setosa + pair (12) | 0.896, 0.800 | setosa + pair (12); 0 | setosa + pair (12) | None |
| No gauge, `auto` | 0.0766, 0.367 | setosa + pair (12) | 0.951, 0.783 | setosa + pair (12); 12 | setosa + pair (12) | 0.6 |
| q = 5, `auto` | 0.0223, 0.0881 | setosa + pair (12) | 0.982, 0.791 | setosa + pair (12); 12 | setosa + pair (12) | None |
| q = 40, `auto` | 0.00884, 0.0424 | setosa + pair (12) | 0.960, 0.783 | setosa + pair (12); 12 | setosa + pair (12) | None |
| Compiler defaults, `auto` | none (0) | setosa + pair (12) | 1.000, 1.000 | setosa + pair (12); 0 | setosa + pair (12) | None |

*Landsat.* Passing is at least 4 clusters of 50 or more at purity ≥ 0.85, §13.16's count. The test is what `BwdParityTests` asserts, counted over the 12 seeds: at least 6 such clusters, with purity ≥ 0.80 and 1,900 covered for the largest, 0.85 and 1,400 for the midpoint.

K = 5:

| Arm | T_fs, T_ps | Largest, 0.10: passing, test; purity; covered; classes | Midpoint, 0.10: same | Largest, passing at size rule, 0.10, 0.15, 0.25 | Midpoint, same | Full window: passing | [T_fs, T_ps], largest: passing; purity |
|---|---|---|---|---|---|---|---|
| Base | 0.0731, 0.0881 | 11, 12; 0.91; 2,391; 6 | 12, 12; 0.92; 1,720; 6 | 12, 11, 10, 9 | 12, 12, 12, 12 | 0 | 5; 0.80 |
| OR filter | 0.0881, 0.0967 | 0, 0; 0.59; 4,148; 4 | 0, 0; 0.58; 3,389; 4 | 0, 0, 0, 0 | 0, 0, 0, 0 | 0 | 0; 0.59 |
| No repair | 0.0881, 0.0967 | 12, 11; 0.90; 2,326; 6 | 12, 12; 0.91; 1,678; 6 | 12, 12, 7, 5 | 12, 12, 12, 12 | 0 | 3; 0.81 |
| Scale before repair | 0.0731, 0.0881 | 12, 12; 0.90; 2,520; 6 | 12, 11; 0.91; 1,721; 6 | 12, 12, 11, 7 | 12, 12, 12, 12 | 0 | 8; 0.86 |
| MAD bandwidth | 0.00446, 0.00537 | 12, 0; 0.93; 1,394; 5 | 12, 0; 0.95; 945; 5 | 12, 12, 12, 11 | 12, 12, 12, 12 | 12 | 11; 0.93 |
| No gauge | 0.224, 0.246 | 12, 12; 0.89; 2,646; 6 | 12, 12; 0.92; 2,036; 6 | 12, 12, 8, 8 | 12, 12, 12, 12 | 0 | 6; 0.84 |
| q = 5 | 0.106, 0.128 | 3, 3; 0.32; 5,428; 2 | 3, 3; 0.32; 4,924; 2 | 6, 3, 5, 5 | 7, 3, 5, 5 | 0 | 0; 0.32 |
| q = 40 | 0.0624, 0.0752 | 12, 11; 0.91; 2,314; 6 | 12, 12; 0.93; 1,602; 6 | 12, 12, 12, 9 | 12, 12, 12, 12 | 0 | 7; 0.86 |
| Compiler defaults | 0.0173, 0.0218 | 12, 0; 0.93; 1,661; 5 | 12, 0; 0.94; 1,162; 5 | 12, 12, 12, 12 | 12, 12, 12, 12 | 12 | 12; 0.93 |
| No gauge, × K̂ lens | 0.216, 0.248 | 12, 12; 0.90; 2,504; 6 | 12, 12; 0.92; 1,804; 6 | 12, 12, 9, 7 | 12, 12, 12, 12 | 0 | 6; 0.85 |
| MAD bandwidth, `auto` | 1.22·10⁻⁴, 3.6·10⁻⁴ (8) | 0, 0; 0.56; 4,501; 3 | 0, 0; 0.56; 4,266; 3 | 0, 0, 0, 0 | 0, 0, 0, 0 | 0 | 0; 0.56 |
| No gauge, `auto` | 0.221, 0.243 | 12, 12; 0.91; 2,576; 6 | 12, 12; 0.92; 1,958; 6 | 12, 12, 12, 7 | 12, 12, 12, 12 | 0 | 8; 0.87 |
| Compiler defaults, `auto` | none (0) | 0, 0; 0.32; 5,422; 2 | 0, 0; 0.32; 5,209; 2 | 0, 0, 0, 0 | 0, 0, 0, 0 | 0 | 0; 0.32 |

K = 10:

| Arm | T_fs, T_ps | Largest, 0.10: passing, test; purity; covered; classes | Midpoint, 0.10: same | Largest, passing at size rule, 0.10, 0.15, 0.25 | Midpoint, same | Full window: passing | [T_fs, T_ps], largest: passing; purity |
|---|---|---|---|---|---|---|---|
| Base | 0.0967, 0.117 | 9, 7; 0.94; 2,289; 6 | 2, 2; 0.64; 2,516; 4 | 4, 9, 9, 11 | 4, 2, 2, 10 | 0 | 0; 0.59 |
| OR filter | 0.0881, 0.106 | 1, 0; 0.58; 4,262; 4 | 1, 0; 0.59; 3,936; 4 | 1, 1, 1, 0 | 1, 1, 1, 1 | 0 | 0; 0.57 |
| No repair | 0.0967, 0.117 | 8, 6; 0.91; 2,438; 6 | 6, 5; 0.79; 2,300; 4 | 7, 8, 8, 9 | 7, 6, 6, 8 | 0 | 0; 0.59 |
| Scale before repair | 0.0967, 0.117 | 7, 6; 0.89; 2,202; 5 | 3, 2; 0.64; 2,394; 4 | 5, 7, 7, 9 | 5, 3, 3, 9 | 0 | 1; 0.59 |
| MAD bandwidth | 0.0094, 0.0113 | 12, 0; 0.93; 1,538; 5 | 12, 0; 0.94; 1,093; 5 | 12, 12, 12, 11 | 12, 12, 12, 12 | 12 | 12; 0.93 |
| No gauge | 0.27, 0.325 (7) | 0, 0; 0.25; 5,032; 1 | 0, 0; 0.33; 4,862; 2 | 0, 0, 0, 0 | 0, 0, 0, 0 | 0 | 0; 0.25 |
| q = 5 | 0.14, 0.169 | 9, 9; 0.93; 2,758; 6 | 2, 2; 0.66; 2,908; 4 | 11, 9, 9, 9 | 11, 2, 0, 8 | 0 | 0; 0.58 |
| q = 40 | 0.0752, 0.0906 | 7, 7; 0.88; 2,254; 5 | 4, 3; 0.62; 2,302; 4 | 7, 7, 7, 7 | 7, 4, 5, 6 | 0 | 0; 0.58 |
| Compiler defaults | 0.00446, 0.0094 | 0, 0; 0.55; 4,280; 3 | 0, 0; 0.58; 3,366; 4 | 0, 0, 0, 0 | 0, 0, 0, 0 | 0 | 0; 0.57 |
| No gauge, × K̂ lens | 0.514, 0.592 | 8, 6; 0.94; 2,113; 6 | 4, 4; 0.65; 2,358; 4 | 4, 8, 8, 10 | 4, 4, 4, 10 | 0 | 0; 0.59 |
| MAD bandwidth, `auto` | 6.62·10⁻⁴, 0.00145 | 0, 0; 0.57; 4,466; 3 | 0, 0; 0.57; 4,204; 3 | 0, 0, 0, 0 | 0, 0, 0, 0 | 0 | 0; 0.57 |
| No gauge, `auto` | 0.514, 0.625 | 9, 8; 0.94; 2,091; 6 | 3, 3; 0.60; 2,347; 4 | 3, 9, 9, 10 | 3, 3, 3, 8 | 0 | 0; 0.59 |
| Compiler defaults, `auto` | none (0) | 0, 0; 0.32; 5,722; 2 | 0, 0; 0.32; 5,410; 2 | 0, 0, 0, 0 | 0, 0, 0, 0 | 0 | 0; 0.32 |

*The toy, K = 10.* The test is 3 or more clusters, the top two ≥ 900, the third ≥ 450, and 2,700 assigned.

| Arm | T_fs, T_ps | T_fs window, largest: test; clusters; ARI | Midpoint: same | Full window: test; clusters; ARI; seeds `ColdCensored` | [T_fs, T_ps]: test; clusters; ARI |
|---|---|---|---|---|---|
| Base | 0.0251, 0.0504 | 12; 3; 0.689 | 9; 3; 0.703 | 12; 4; 0.680; 12 | 12; 3; 0.692 |
| OR filter | 0.0607, 0.0881 | 12; 3; 0.688 | 12; 3; 0.695 | 0; 1; 0.000; 12 | 12; 3; 0.688 |
| No repair | 0.0251, 0.0504 | 12; 3; 0.691 | 10; 3; 0.704 | 12; 4; 0.680; 11 | 12; 3; 0.692 |
| Scale before repair | 0.0239, 0.0504 | 12; 3; 0.689 | 9; 3; 0.704 | 12; 4; 0.680; 12 | 12; 3; 0.690 |
| MAD bandwidth | 0.00446, 0.0059 | 0; 19; 0.088 | 0; 19; 0.066 | 0; 19; 0.088; 12 | 0; 18; 0.095 |
| No gauge | none (0) | 0; 1; 0.002 | 0; 1; 0.004 | 0; 1; 0.002; 12 | 0; 1; 0.002 |
| q = 5 | 0.0417, 0.0729 | 12; 3; 0.686 | 12; 3; 0.701 | 11; 4; 0.677; 6 | 12; 3; 0.686 |
| q = 40 | 0.0204, 0.0411 | 12; 3; 0.689 | 9; 3; 0.703 | 12; 4; 0.680; 11 | 12; 3; 0.694 |
| Compiler defaults | 0.00446, 0.00711 | 0; 20; 0.147 | 0; 20; 0.101 | 0; 20; 0.147; 0 | 0; 6; 0.493 |
| No gauge, × K̂ lens | 0.189, 0.398 | 12; 3; 0.692 | 11; 3; 0.704 | 12; 4; 0.680; 12 | 12; 3; 0.694 |
| MAD bandwidth, `auto` | 1.05·10⁻⁴, 2.79·10⁻⁴ | 0; 13; 0.409 | 0; 13; 0.386 | 0; 13; 0.409; 12 | 12; 3; 0.704 |
| No gauge, `auto` | 0.201, 0.4 | 12; 3; 0.689 | 7; 3; 0.704 | 12; 3; 0.679; 0 | 12; 3; 0.694 |
| Compiler defaults, `auto` | 3.58·10⁻⁴, 0.00209 | 2; 6; 0.586 | 0; 6; 0.583 | 2; 6; 0.586; 12 | 12; 3; 0.700 |

*BlattHierarchy, K = 5, Cauchy.* The full window reads as T_fs does on every arm.

| Arm | T_fs, T_ps | T_fs and full windows, largest: reading; clusters; ARI coarse/medium/fine | Midpoint ARI | Full: seeds `ColdCensored` | [T_fs, T_ps] | T* bands (≥ 11 seeds) |
|---|---|---|---|---|---|---|
| Base | 1.19·10⁻⁵, 2.08·10⁻⁵ | medium (12); 6; 0.332/1.000/0.353 | 0.332/1.000/0.353 | 0 | coarse (12); 2; 1.000/0.332/0.082 | coarse 5.36·10⁻⁶–2.87·10⁻⁵ ; medium 3.64·10⁻⁵–0.00347 ; fine 0.0044–0.0994 |
| OR filter | 1.1·10⁻⁵, 1.92·10⁻⁵ | medium (12); 6; 0.332/1.000/0.353 | 0.332/1.000/0.353 | 0 | coarse (12); 2; 1.000/0.332/0.082 | coarse 5.36·10⁻⁶–2.26·10⁻⁵ ; medium 2.87·10⁻⁵–0.00273 ; fine 0.0044–0.0994 |
| No repair | 10⁻⁶, 0.0277 | fine (12); 25; 0.066/0.291/0.884 | 0.066/0.291/0.884 | 12 | fine (12); 25; 0.066/0.291/0.884 | coarse – ; medium – ; fine 10⁻⁶–0.0782 |
| Scale before repair | 7.09·10⁻⁶, 1.19·10⁻⁵ | medium (12); 6; 0.332/1.000/0.353 | 0.332/1.000/0.353 | 0 | coarse (12); 2; 1.000/0.332/0.082 | coarse 3.32·10⁻⁶–1.4·10⁻⁵ ; medium 2.26·10⁻⁵–0.00215 ; fine 0.00273–0.0782 |
| MAD bandwidth | 1.38·10⁻⁶, 2.22·10⁻⁶ | medium (7), fine (5); 16; 0.205/0.729/0.533 | 0.200/0.717/0.515 | 0 | coarse (12); 2; 1.000/0.332/0.082 | coarse 10⁻⁶–2.61·10⁻⁶ ; medium 4.21·10⁻⁶–4.01·10⁻⁴ ; fine 5.09·10⁻⁴–0.03 |
| No gauge | 4.63·10⁻⁵, 7.48·10⁻⁵ | medium (12); 6; 0.332/1.000/0.353 | 0.332/1.000/0.353 | 0 | coarse (12); 2; 1.000/0.332/0.082 | coarse 2.26·10⁻⁵–9.51·10⁻⁵ ; medium 1.54·10⁻⁴–0.0115 ; fine 0.0146–0.329 |
| q = 5 | 1.78·10⁻⁵, 3.43·10⁻⁵ | medium (12); 6; 0.332/1.000/0.353 | 0.332/1.000/0.353 | 0 | coarse (12); 2; 1.000/0.332/0.082 | coarse 1.18·10⁻⁵–5.18·10⁻⁵ ; medium 8.48·10⁻⁵–0.00718 ; fine 0.00919–0.177 |
| q = 40 | 9.11·10⁻⁶, 1.71·10⁻⁵ | medium (12); 6; 0.332/1.000/0.353 | 0.332/1.000/0.353 | 0 | coarse (12); 2; 1.000/0.332/0.082 | coarse 5.24·10⁻⁶–2.17·10⁻⁵ ; medium 2.75·10⁻⁵–0.00247 ; fine 0.00397–0.068 |
| Compiler defaults | 4.39·10⁻⁶, 8.32·10⁻⁶ | fine (12); 21; 0.124/0.497/0.786 | 0.123/0.495/0.782 | 0 | coarse (12); 2; 1.000/0.332/0.082 | coarse 2.05·10⁻⁶–8.65·10⁻⁶ ; medium 1.4·10⁻⁵–0.00133 ; fine 0.00169–0.16 |
| No gauge, × K̂ lens | 4.48·10⁻⁵, 8.16·10⁻⁵ | medium (12); 6; 0.332/1.000/0.353 | 0.332/1.000/0.353 | 0 | coarse (12); 2; 1.000/0.332/0.082 | coarse 2.46·10⁻⁵–8.16·10⁻⁵ ; medium 1.32·10⁻⁴–0.0125 ; fine 0.0159–0.359 |
| Base, `auto` | 0.00689, 0.0246 | fine (12); 25; 0.080/0.344/0.985 | 0.071/0.313/0.928 | 12 | fine (12); 24; 0.082/0.352/0.997 | coarse – ; medium – ; fine 0.00689–0.0971 |
| OR filter, `auto` | 0.00604, 0.0575 | fine (12); 24; 0.082/0.353/1.000 | 0.082/0.352/0.998 | 12 | fine (12); 24; 0.082/0.353/1.000 | coarse – ; medium – ; fine 0.00604–0.0851 |
| No repair, `auto` | 0.0049, 0.0286 | fine (12); 26; 0.065/0.288/0.879 | 0.061/0.274/0.851 | 12 | fine (12); 25; 0.066/0.290/0.885 | coarse – ; medium – ; fine 0.0049–0.0691 |
| Scale before repair, `auto` | 0.00466, 0.0184 | fine (12); 25; 0.080/0.344/0.985 | 0.070/0.308/0.919 | 12 | fine (12); 24; 0.082/0.351/0.997 | coarse – ; medium – ; fine 0.00466–0.0656 |
| MAD bandwidth, `auto` | 6.5·10⁻⁴, 0.00256 | fine (12); 25; 0.080/0.345/0.985 | 0.069/0.305/0.913 | 12 | fine (12); 24; 0.082/0.353/0.998 | coarse – ; medium – ; fine 6.5·10⁻⁴–0.0297 |
| No gauge, `auto` | 0.0249, 0.089 | fine (12); 25; 0.080/0.344/0.985 | 0.071/0.312/0.926 | 12 | fine (12); 24; 0.082/0.352/0.998 | coarse – ; medium – ; fine 0.0249–0.351 |
| q = 5, `auto` | 0.0128, 0.0342 | fine (12); 25; 0.080/0.345/0.986 | 0.073/0.321/0.943 | 12 | fine (12); 24; 0.082/0.353/0.998 | coarse – ; medium – ; fine 0.0128–0.181 |
| q = 40, `auto` | 0.00559, 0.0221 | fine (12); 25; 0.080/0.344/0.984 | 0.071/0.311/0.924 | 12 | fine (12); 24; 0.082/0.352/0.997 | coarse – ; medium – ; fine 0.00559–0.0788 |
| Compiler defaults, `auto` | 0.0016, 0.00262 | fine (12); 24; 0.082/0.353/1.000 | 0.081/0.350/0.995 | 12 | fine (12); 21; 0.106/0.439/0.854 | coarse – ; medium – ; fine 0.00215–0.132 |

*θ on the base sweeps, T_fs window.*

| θ | Iris K = 5: reading; ARI to 50/100 | Iris K = 10 Cauchy | Landsat K = 5, largest: passing, test; purity | Landsat K = 10 | Toy: test; clusters; ARI | BlattHierarchy: reading; ARI to medium |
|---|---|---|---|---|---|---|
| 0.3 | setosa + pair (12); 0.965 | setosa + pair (12); 1.000 | 9, 9; 0.90 | 5, 4; 0.65 | 12; 3; 0.685 | medium (12); 1.000 |
| 0.4 | setosa + pair (12); 0.965 | setosa + pair (12); 0.965 | 9, 11; 0.90 | 7, 7; 0.91 | 12; 3; 0.689 | medium (12); 1.000 |
| 0.5 | setosa + pair (12); 0.965 | setosa + pair (12); 0.930 | 11, 12; 0.91 | 9, 7; 0.94 | 12; 3; 0.689 | medium (12); 1.000 |
| 0.6 | setosa + pair (12); 0.965 | setosa + pair (12); 0.888 | 12, 10; 0.92 | 6, 6; 0.80 | 12; 3; 0.693 | medium (12); 1.000 |
| 0.7 | setosa + pair (12); 0.947 | setosa + pair (12); 0.888 | 12, 8; 0.91 | 7, 5; 0.91 | 10; 4; 0.619 | medium (12); 1.000 |

**Read against those, setting by setting.**
- **The filter decides Landsat.** Under OR it reads about 5 clusters holding 4 classes at either K, with purity 0.58–0.59, and the midpoint reads the same. It isn't density: OR at K = 5 has K̂ = 7.55, and the mutual graph at K = 20 has K̂ = 10.64 and passes on 8 of 12 (§13.16). The filter also moves T_fs on iris at K = 5, from 0.0044 to 0.061 (T_ps 0.083). T_fs then sits above the pair's stage, so that window reads the species on 11 of 12, while the full window and [T_fs, T_ps] still read the pair. There the window is doing the reading, as §13.16 found on the Cauchy graph. At K = 10 the pair's stage is wide enough that T_fs stays inside it.
- **Repair links what the kNN graph doesn't, and only that.** On Landsat, with 984 components, and on the toy, with 13, the readings hold. On iris at K = 5, with 16 components, setosa's largest piece has 19 points. On BlattHierarchy, with 83, only the fine stage exists: T_fs falls to the grid's bottom and no T\* reads coarse or medium, which confirms §13.16's remark on the 82 repair edges.
- **The MAD bandwidth moves every dataset toward finer stages.** It narrows the kernel 2.5–3.8 times, so under a Gaussian J spans far more e-folds, and the score is an integral over ln T. Iris at K = 5 reads setosa (47 points) plus the species on every window, and the species' slices widen from two rungs to seven. Landsat loses a class and a third or more of its coverage, keeps its purity, and passes on 12 of 12 at both K while failing the test, with 5 clusters. The toy reads fragments, and only [T_fs, T_ps] on `auto` finds its stripes. Iris at K = 10 keeps the pair. The floor also cuts edges here (123 and 237 on Landsat, 636 on the toy, none under a Cauchy), which splits those graphs into 36–66 components, so this arm isn't only the bandwidth.
- **`ScaleEdges` moved nothing beyond the noise.** It changes a by up to 23%. Two things pass the rule: Landsat at K = 10, purity 0.94 to 0.89 and 9 to 7 passing, a median on a bimodal spread; and iris's one-rung species at K = 10, which falls just under 9 seeds on both kernels.
- **The gauge is a rescaling, as it should be.** See the yardstick above. On the same lens, iris at K = 10 and the toy show no cliff, and Landsat at K = 10 shows one on 7 of 12. Those read one lineage (the toy, iris's Cauchy graph, Landsat at 5,032 points). Iris's Gaussian graph at K = 10 keeps the pair only because its bridge stays shut. `auto` recovers all of them: the edge statistics find the lens without the gauge.
- **q moves T\* more than expected, and θ = 0.5 doesn't travel with it.** T_ps follows T_ps(q) exactly: Landsat at K = 5 reads 0.0881, 0.128 and 0.0752 at q = 20, 5 and 40, as ln(1 + √q) says. A crossing of δ̄ scales differently, as 1/ln(q − 1) (below): the species' slices move 2.3 times at q = 5, where that predicts 2.1. So q = 5 pulls the two apart: at T_fs the weakest coupling that holds a join at θ = 0.5 falls by about 30%. On Landsat at K = 5 and q = 5, 9 of 12 seeds then read a giant of 5,055–5,262 points. **Raising θ undoes it, with no new sampling: θ = 0.6 passes on 12 of 12 at purity 0.93 with 6 classes, and θ = 0.7 on 12 of 12.** At K = 10, θ = 0.5, 0.6 and 0.7 pass on 9, 5 and 12 of 12, which is noisier. Matching that coupling back at q = 5 gives θ ≈ 0.66, and the reading has already turned by 0.6. Iris's readings at T_fs, the toy and BlattHierarchy hold at q = 5 anyway, and iris's Cauchy graph reads one lineage on the full window because its bridge now opens twice as hot. So θ = 0.5 isn't q-free. q = 40 holds, with one cell past the rule: Landsat at K = 10, purity 0.94 to 0.88 and 9 to 7 passing, on the same bimodal median as `ScaleEdges`.
- **θ on the base sweeps.** Iris and BlattHierarchy read the same at all five. The toy holds to 0.6 and reads 4 clusters at 0.7. On Landsat the test count peaks at 0.5 at K = 5 (9, 11, 12, 10, 8), and passing is noisy at K = 10 (5, 7, 9, 6, 7). The species' slices move hotter as θ falls, as the crossing says.
- **Compiler defaults read as their strongest parts.** On Landsat at K = 5, OR alone fails and MAD alone passes, and together they pass on 12 of 12 with MAD's 5 classes. At K = 10 they fail, like OR. The toy reads fragments and BlattHierarchy fine, as under MAD. This is also the one reading budget alone moves far: iris at K = 5 reads the species on 7 of 12 at the low budget and the pair on 12 of 12 at the higher.
- **Iris's species at T\*.** The reading is available on most arms at K = 5, and at K = 10 on at most two rungs and often none. T\* moves with every setting but `ScaleEdges`, so §13.16's "T\* is in one graph's units" extends to all of them.
- **The first stage stays the graph's on every Gaussian arm.** The strongest bridge, OR at K = 10, has J = 2·10⁻⁴ and clears θ near 7·10⁻⁵, below the grid. Under a Cauchy it opens on every arm that has it, and the resolver follows it, in the table under the correction below.

**A follow-up, added after reading the above.** Landsat's two collapses at K = 5 could have been the low budget's. The criteria's own budget follow-up didn't trigger, so this one is labelled as added: base, OR and q = 5 again at 4 × (500, 1000), on the same 12 seeds, with θ read on q = 5's sweeps.

| Arm | Budget | Largest, 0.10: passing, test; purity; covered | Midpoint, 0.10: same | Largest at the size rule: passing | Seeds with a lineage over 4,000, largest | [T_fs, T_ps], largest: passing |
|---|---|---|---|---|---|---|
| Base, θ = 0.5 | low | 11, 12; 0.91; 2,391 | 12, 12; 0.92; 1,720 | 12 | 0 | 5 |
| Base, θ = 0.5 | higher | 12, 12; 0.91; 2,423 | 12, 12; 0.92; 1,722 | 12 | 0 | 7 |
| OR filter, θ = 0.5 | low | 0, 0; 0.59; 4,148 | 0, 0; 0.58; 3,389 | 0 | 0 | 0 |
| OR filter, θ = 0.5 | higher | 0, 0; 0.59; 4,204 | 0, 0; 0.57; 3,822 | 0 | 0 | 0 |
| q = 5, θ = 0.5 | low | 3, 3; 0.32; 5,428 | 3, 3; 0.32; 4,924 | 6 | 9 | 0 |
| q = 5, θ = 0.5 | higher | 0, 0; 0.32; 5,490 | 0, 0; 0.32; 5,002 | 8 | 12 | 0 |
| q = 5, θ = 0.6 | low | 12, 12; 0.93; 2,398 | 12, 12; 0.93; 1,809 | 12 | 0 | – |
| q = 5, θ = 0.6 | higher | 12, 12; 0.93; 2,203 | 12, 12; 0.93; 1,612 | 12 | 0 | – |
| q = 5, θ = 0.7 | low | 12, 11; 0.93; 2,223 | 12, 12; 0.92; 1,667 | 12 | 0 | – |
| q = 5, θ = 0.7 | higher | 12, 12; 0.90; 2,352 | 12, 12; 0.92; 1,772 | 12 | 0 | – |

Neither collapse is the budget's. OR stays at 0 of 12. At q = 5 and θ = 0.5, more sampling sharpens the giant, from 9 of 12 seeds to all 12, and θ = 0.6 clears it at both budgets. At the higher budget the shares 0.10–0.25 all read the giant where the size rule passes on 8 of 12, one short of the criteria's trigger, but every share passes at θ = 0.6, so that's θ's doing and no case against 0.10. On base, [T_fs, T_ps] gains with budget and stays behind T_fs alone.

**Against what was written first.**
- *No gauge on the lens × K̂ matches base.* Yes, on all seven.
- *No gauge on the same lens loses the hot end by K̂.* Yes, once K̂ ≥ 5. Below that the lens had room.
- *Setosa's edge moves with OR, MAD and `ScaleEdges`, and no repair removes it.* Yes. It stayed shut on every Gaussian arm regardless.
- *q moves T\* a little and the readings not much.* Wrong for q = 5: T\* moves 2.3 times, and Landsat at K = 5 collapses. Right for q = 40.
- *θ = 0.5 isn't special to the resolver.* Right on iris and BlattHierarchy. It is special relative to q.

**The two defaults.**
- **The largest level stands.** Over the 133 cells at the T_fs window, by the rule written first (2 or more seeds passing, or 0.05 on ARI or purity), the largest wins 82, 50 tie and the midpoint wins 1. That one is Landsat at K = 10 with no gauge on the same lens, where neither passes, so the budget follow-up didn't trigger on it. Wins, ties: iris 18, 5 at K = 5; 19, 4 at K = 10; 27, 2 under the Cauchy. The toy 6, 7. BlattHierarchy 5, 14. Landsat at K = 10 7, 5. Landsat at K = 5 ties all 13: on the nine arms where both pass on most seeds, the midpoint is up to 0.03 purer and covers 23–32% less. §13.16's closest call stays exactly that, on more arms.
- **0.10 stands, and stays provisional.** Summed over Landsat's 26 cells, 312 seeds, the largest passes on 168 at the size rule, 180 at 0.10, 168 at 0.15 and 156 at 0.25. No share beats 0.10 by the 10% the rule asks, and no arm has another share at 9 or more with 0.10 under 6. It isn't selected by this either, since K pulls opposite ways: at K = 5 the counts are 114, 110, 98, 80, and at K = 10 they are 54, 70, 70, 76. All of 0.10's lead over the size rule is at K = 10.
- **One pairing to know about.** The rule does trigger for the midpoint: 148 at 0.10 against 185 at 0.25, with no arm losing purity, and four arms where another share reaches 9–11 with 0.10 at 2–4. But the midpoint at 0.25 only draws level with the largest at 0.10 on Landsat (185 against 180) while covering 12–30% less on the base graphs, and it loses elsewhere: ARI to iris's first stage 0.855 against 0.965, and to BlattHierarchy's fine stage on `auto` about 0.93 against 0.985. So it's no case against the default pair.
- **Where 0.10 costs.** Against the size rule on the largest level, it does 2 or more seeds worse only at q = 5: 3 against 6 at K = 5, 9 against 11 at K = 10, and 0 against 8 at K = 5 in the follow-up. That's θ's doing, and the share only sharpens it: at θ = 0.6 they tie at 12 of 12. The first forms aren't in this build, so the line in the criteria about a fix doing worse than the old behaviour can be read only for the alternatives the resolver still exposes.

**Past the brief: `auto` under a narrow bandwidth.** `SpcScheduleHelpers.Estimate` scales the bracket by the median edge's J times the mean weighted degree. Under MAD the median J falls far below the couplings that hold the transition, which is the likely reason the bracket lands too cold, by 12–23 times at K = 5 on Landsat. §13.19 measures this: that ratio doesn't measure a transition, and a quantile doesn't repair the median.

| Landsat graph | `auto`'s top | T_fs, T_ps on the T_ps lens | Passing there | Passing on `auto` |
|---|---|---|---|---|
| K = 5, MAD | 3.6·10⁻⁴ | 0.00446, 0.00537 | 12 | 0 |
| K = 5, compiler defaults | 9.57·10⁻⁴ | 0.0173, 0.0218 | 12 | 0, no cliff on any seed |
| K = 10, MAD | 0.0016 | 0.0094, 0.0113 | 12 | 0 |
| K = 10, compiler defaults | 0.0073 | 0.00446, 0.0094 | 0 | 0, no cliff on any seed |

Under the mean edge length `auto` matches the T_ps lens (no gauge: 12 and 9 of 12). Iris, the toy and BlattHierarchy aren't hit this way. The REPL's own defaults (`GraphRunOptions`) sit near the last row: K = 10, OR, no gauge, scale before repair, bandwidth left to the compiler, no repair unless asked. On that row the lineage reading is 2 clusters at purity 0.32, and the only sign of a missed transition is the absent cliff. The REPL itself wasn't run. This isn't the resolver's doing, and "default settings aren't correct settings" applies to the bracket too.

**Past the brief: the REPL's window.** The REPL bounds longest-lived by [T_fs, T_ps], the tests by T_fs alone (`SpcAnalysis.md`'s open point), and this settles neither way.
- *Landsat, against the bound.* T_ps/T_fs is 1.10–1.26 wherever a reading works, 2 to 4 of 48 levels, so a lifetime has no room to differ and the band acts as a slice. Passing falls on every mutual mean-edge arm: at K = 5 from 11–12 to 3–8 (and from 3 to 0 at q = 5), at K = 10 from 7–9 to 0–1. No Landsat arm gains.
- *BlattHierarchy, a different level.* On the wide grid, bar no repair, the band sits inside the coarse stage, so it reads coarse (ARI 1.000) where T_fs alone reads medium. Both are real levels. On `auto` it reads fine either way, a little better on most arms (0.985 to 0.997), and worse on compiler defaults (1.000 to 0.854).
- *The toy, for the bound.* On the recipe the two tie. On `auto`, under MAD and under compiler defaults, T_fs alone reads 13 and 6 clusters and passes on 0 and 2 of 12, where the band passes on 12 of 12 at ARI 0.70.
- *Iris.* A tie, bar OR at K = 5, where the band keeps the pair and T_fs alone reads the species.

So the better bound depends on the graph. The window has no option in the REPL today. Exposing one and leaving the current default commits to nothing, and which default to take is the user's call.

**Two corrections.**
- **The bridge's temperature is J/ln(q − 1), not J/ln(1 + q).** Two frozen blocks joined by one edge of coupling J agree with probability e^(J/T)/(e^(J/T) + q − 1), so δ̄ crosses θ at T = J/ln(θ(q − 1)/(1 − θ)). §13.16's J/ln(1 + q) agrees to 3% at q = 20, which is why it fit, and q = 5 separates them. The sanity check is q = 2, where δ̄ never falls below 1/2. Iris's Cauchy graph follows the corrected form on all nine arms below, where "one lineage" and "setosa + pair" are the last and first slices settled on at least 11 of 12 seeds.

| Arm | J | J/ln(q − 1) | Last one lineage | First setosa + pair |
|---|---|---|---|---|
| Base | 0.00669 | 0.00227 | 0.00171 | 0.00287 |
| OR filter | 0.00584 | 0.00198 | 0.00171 | 0.00222 |
| Scale before repair | 0.00653 | 0.00222 | 0.00171 | 0.00287 |
| MAD bandwidth | 4.78·10⁻⁴ | 1.63·10⁻⁴ | 1.29·10⁻⁴ | 2.17·10⁻⁴ |
| No gauge | 0.0471 | 0.0160 | 0.0135 | 0.0175 |
| No gauge, × K̂ lens | 0.0471 | 0.0160 | 0.0156 | 0.0202 |
| q = 5 | 0.00669 | 0.00482 (J/ln 6 = 0.00373) | 0.00438 | 0.00574 |
| q = 40 | 0.00669 | 0.00183 | 0.00162 | 0.00209 |
| Compiler defaults | 0.00337 | 0.00114 | 0.00102 | 0.00132 |

- **`ColdCensored` under a window marks the window's edge.** Its comparison runs over the levels read, as its documentation says, so with a T_fs window nearly every run has a flagged lineage, right or wrong. Only the full window speaks to the grid's cold edge, and there the flag marks exposure, not failure. Iris's pair under a Gaussian is flagged on 12 of 12 and is the right reading, because the bridge never opens. Under a Cauchy, where the grid reaches below the bridge, it's flagged on none. The one lineage of 150 on the too-cold lens and at q = 5 is flagged on 12 of 12. BlattHierarchy on `auto` is flagged throughout, since that bracket stops above medium.

**Limits.** This is exploration on one pass. It's one generator seed per synthetic dataset, 12 seeds per cell, and the low budget except on iris and the follow-up, so a low-budget reading here says nothing of what sampling might close. Settings changed one at a time, so interactions are read only through compiler defaults, which changes several at once and can't attribute any. The mechanism for q = 5 rests on θ read on Landsat alone, at two K. Not varied: distance, ε-ball topology, LMP, the floor, `ScaleRank`, generator seeds, kernels beyond those named. The T\* ladder has rungs about 1.3 apart, so a band of one rung is a statement about that ladder.

Harness, resolved dump and raw tables: `side-session-notes/.../lineage-persistence/settings-probe/`.

### 13.19 Addendum, 2026-11-02: `auto`'s bracket against a wide lens (C60)

§13.18 said `auto` lands 12–23 times too cold on Landsat under a narrow bandwidth, and guessed the median edge's J was why. This measures both and tests replacements for the statistic. Nothing was changed.

**No candidate earns a change to `AutoBracket`, and the bracket's top isn't what decides Landsat's reading.**

- *The statistic's defect is exact.* `auto`'s top is 5·(median J/g)·s̄/ln q, where median J/g is the kernel's median before the gauge. That median is 0.50–0.67 under the mean edge length and 0.006–0.17 under MAD, and the top falls with it. On all 14 MAD graphs the top sits below the last melt, at 0.01–0.99 of it. On the other 19 graphs on edge statistics it sits at 2.9–5.0 times.
- *A better top exists.* The 90th percentile of node strength over ln(1 + √q) sits 1.7–5.0 times above the last melt on 63 of 63 graphs and needs no gauge declared.
- *It doesn't repair the readings.* On Landsat it passes on 8, 0 and 0 of 12 where 9 were required, and under MAD it loses the toy's stripes and breaks up iris at K = 5.
- *Landsat's reading follows where the T_fs window starts.* Each of its four MAD graphs reads 4–6 of the six classes from any start in a band 5–12 times wide. `auto`'s top stops 1.8–3.5 times short of that band. The new lens contains the band, but T_fs lands on the lens's edge below it.
- *"12–23 times" wasn't a measure of a transition.* It set the top against T_fs and T_ps on the T_ps lens, whose constant bottom of 0.00446 happens to clear the first break's shoulder on three of these graphs. `auto` does hold a transition, the first break. It stops 6–19 times short of the next stage and 21–92 times short of the last melt.

**What ran.** The same build and the same 63 graphs as §13.18, whose table states each as resolved. The table below repeats the 33 that use edge statistics. The criteria were written first (`lineage-persistence/auto-bracket/README.md`).
- *A wide lens on every graph:* [10⁻⁷, 4], 180 log levels, 6 seeds at 1 × (200, 400). It reads T_fs and T_ps from the detector, and T_melt, the hottest level with median S₂·N ≥ 2, which uses no χ and no threshold in q, as the hot end's target.
- *χ's stages on that lens:* local maxima of the smoothed median χ, at 10% or more of its largest, above 2, standing 1.5 times above the deepest point to the next higher one.
- *The candidates' readings:* 12 seeds at 1 × (200, 400), 48 levels, T_fs window, largest, 0.10, against §13.18's `auto` runs on the same seeds.

Three things departed from what was written first:
- The criteria listed peaks of T·χ, assuming χ carries a 1/T. The detector's χ here is the reduced FK sum, ⟨Σ|c|² − |c_max|²⟩/N, which has none and goes to 1 when hot, so T·χ just runs to T. The stage rule above replaced it after seeing the curves. T_melt doesn't use χ, so criterion 2 doesn't move.
- B missed criterion 2 by one graph and was swept anyway.
- The scan of window starts below wasn't planned. It re-reads cached sweeps, and it came after both swept candidates failed.

**The graphs on edge statistics, as resolved.** All are Euclidean kNN with `PathNeighbor` refinement (no effect under Euclidean distance), no LMP, a floor of 10⁻¹⁰, q = 20 bar the arms named for it, and `ScaleEdges` after repair bar its own arm and compiler defaults. The floor cuts edges only under MAD, and the statistics are read on what survives. "Median J before the gauge" is median J/g. T_fs, T_ps, the stages and T_melt are read on the wide lens. Top/T_melt is today's `auto`, then D.

| Graph | Arm | Filter, K̂, repair edges, cut by the floor | Bandwidth rule, a | Gauge | s̄ | Median J before the gauge | `auto`'s bottom, top | T_fs, T_ps | χ stages | T_melt | Top / T_melt: today, D |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Iris, K = 5, Gaussian | MAD bandwidth | mutual, 3.49, 15, 0 | MAD, 0.1212 | 0.2863 | 0.149 | 0.0467 | 1.16·10⁻⁴, 0.0116 | 4.49·10⁻⁴, 0.0016 | none | 0.0597 | 0.20, 3.59 |
|  | No gauge | mutual, 3.49, 15, 0 | mean edge, 0.3065 | none | 2.15 | 0.619 | 0.0222, 2.22 | 0.0194, 0.118 | 0.0224 | 0.566 | 3.93, 3.97 |
|  | Compiler defaults | OR, 6.72, 1, 13 | MAD, 0.1212 | none | 0.602 | 0.012 | 1.2·10⁻⁴, 0.012 | 2.3·10⁻⁷, 0.00766 | none | 0.259 | 0.05, 3.52 |
| Iris, K = 10, Gaussian | MAD bandwidth | mutual, 7.00, 5, 3 | MAD, 0.1414 | 0.1429 | 0.132 | 0.0497 | 1.1·10⁻⁴, 0.011 | 1.4·10⁻⁶, 0.00426 | none | 0.0658 | 0.17, 3.11 |
|  | No gauge | mutual, 7.04, 5, 0 | mean edge, 0.3645 | none | 4.32 | 0.613 | 0.0442, 4.42 | 0.0332, 0.422 | 0.0332 | 1.12 | 3.94, 4.12 |
|  | Compiler defaults | OR, 12.89, 1, 28 | MAD, 0.1414 | none | 0.977 | 0.00862 | 1.41·10⁻⁴, 0.0141 | 7.77·10⁻⁶, 0.0332 | none | 0.513 | 0.03, 2.99 |
| Iris, K = 10, Cauchy | Base | mutual, 7.04, 5, 0 | mean edge, 0.3645 | 0.1421 | 0.534 | 0.505 | 0.0045, 0.45 | 0.0113, 0.0541 | 0.0113 | 0.144 | 3.13, 3.95 |
|  | OR filter | OR, 13.27, 1, 0 | mean edge, 0.4754 | 0.0754 | 0.539 | 0.531 | 0.00477, 0.477 | 0.0349, 0.0726 | 0.0332 | 0.118 | 4.03, 4.05 |
|  | No repair | mutual, 6.97, 0, 0 | mean edge, 0.3602 | 0.1434 | 0.532 | 0.519 | 0.00461, 0.461 | 0.0119, 0.0541 | none | 0.144 | 3.20, 3.96 |
|  | MAD bandwidth | mutual, 7.04, 5, 0 | MAD, 0.09535 | 0.1421 | 0.101 | 0.0654 | 1.11·10⁻⁴, 0.0111 | 0.00108, 0.00694 | 0.00108 | 0.0366 | 0.30, 3.27 |
|  | Scale before repair | mutual, 7.04, 5, 0 | mean edge, 0.3602 | 0.1421 | 0.529 | 0.499 | 0.00441, 0.441 | 0.00979, 0.0541 | 0.00931 | 0.144 | 3.06, 3.92 |
|  | No gauge | mutual, 7.04, 5, 0 | mean edge, 0.3645 | none | 3.76 | 0.505 | 0.0317, 3.17 | 0.08, 0.383 | 0.0883 | 1.02 | 3.12, 3.93 |
|  | q = 5 | mutual, 7.04, 5, 0 | mean edge, 0.3645 | 0.1421 | 0.534 | 0.505 | 0.00839, 0.839 | 0.0224, 0.0883 | 0.0224 | 0.285 | 2.94, 2.88 |
|  | q = 40 | mutual, 7.04, 5, 0 | mean edge, 0.3645 | 0.1421 | 0.534 | 0.505 | 0.00366, 0.366 | 0.00766, 0.0445 | 0.00766 | 0.118 | 3.09, 4.10 |
|  | Compiler defaults | OR, 13.27, 1, 0 | MAD, 0.09535 | none | 0.912 | 0.0435 | 6.62·10⁻⁴, 0.0662 | 0.0236, 0.107 | 0.0248 | 0.315 | 0.21, 3.35 |
| Toy, K = 10, Gaussian | MAD bandwidth | mutual, 7.51, 12, 636 | MAD, 0.05568 | 0.1331 | 0.155 | 0.0406 | 1.05·10⁻⁴, 0.0105 | 1.79·10⁻⁶, 2.27·10⁻⁴ | 1.88·10⁻⁶ | 0.0491 | 0.21, 3.84 |
|  | No gauge | mutual, 7.91, 12, 0 | mean edge, 0.1622 | none | 5.03 | 0.671 | 0.0564, 5.64 | 0.184, 0.383 | 0.193 | 1.12 | 5.02, 3.92 |
|  | Compiler defaults | OR, 9.22, 0, 2109 | MAD, 0.05568 | none | 1.17 | 0.0184 | 3.58·10⁻⁴, 0.0358 | 1.27·10⁻⁵, 0.00195 | 1.33·10⁻⁵ | 0.383 | 0.09, 3.71 |
| Landsat, K = 5, Gaussian | MAD bandwidth | mutual, 2.77, 983, 123 | MAD, 6.732 | 0.3605 | 0.0232 | 0.0093 | 3.6·10⁻⁶, 3.6·10⁻⁴ | 1.32·10⁻⁴, 3.69·10⁻⁴ | 1.39·10⁻⁴, 0.00288 | 0.0204 | 0.02, 2.02 |
|  | No gauge | mutual, 2.81, 983, 0 | mean edge, 22.71 | none | 1.73 | 0.66 | 0.019, 1.9 | 0.213, 0.259 | 0.213 | 0.465 | 4.09, 4.16 |
|  | Compiler defaults | OR, 4.89, 0, 524 | MAD, 6.732 | none | 0.0898 | 0.00639 | 9.57·10⁻⁶, 9.57·10⁻⁴ | 4.28·10⁻⁴, 0.00119 | 7.8·10⁻⁷, 3.69·10⁻⁴, 0.0185 | 0.0883 | 0.01, 1.73 |
| Landsat, K = 10, Gaussian | MAD bandwidth | mutual, 5.24, 282, 237 | MAD, 7.762 | 0.1907 | 0.0422 | 0.0227 | 1.6·10⁻⁵, 0.0016 | 6.64·10⁻⁴, 0.00138 | 4.53·10⁻⁶, 6.64·10⁻⁴, 0.00931 | 0.0332 | 0.05, 2.22 |
|  | No gauge | mutual, 5.32, 282, 0 | mean edge, 23.84 | none | 3.28 | 0.667 | 0.0364, 3.64 | 0.489, 0.566 | 0.465 | 0.923 | 3.95, 4.04 |
|  | Compiler defaults | OR, 9.78, 0, 853 | MAD, 7.762 | none | 0.314 | 0.0139 | 7.3·10⁻⁵, 0.0073 | 0.00368, 0.00844 | 2.39·10⁻⁵, 0.0035, 0.0726 | 0.235 | 0.03, 2.24 |
| BlattHierarchy, K = 5, Cauchy | Base | mutual, 3.62, 82, 0 | mean edge, 0.08313 | 0.2766 | 0.634 | 0.651 | 0.00689, 0.689 | 1.1·10⁻⁵, 2.07·10⁻⁵ | 1.21·10⁻⁵ | 0.159 | 4.34, 3.88 |
|  | OR filter | OR, 6.55, 20, 0 | mean edge, 0.1059 | 0.1526 | 0.593 | 0.61 | 0.00604, 0.604 | 1.09·10⁻⁵, 1.87·10⁻⁵ | 1.09·10⁻⁵ | 0.131 | 4.63, 3.91 |
|  | No repair | mutual, 3.48, 0, 0 | mean edge, 0.06391 | 0.2875 | 0.548 | 0.536 | 0.0049, 0.49 | 1·10⁻⁷, 0.0273 | none | 0.144 | 3.41, 3.88 |
|  | MAD bandwidth | mutual, 3.62, 82, 0 | MAD, 0.02741 | 0.2766 | 0.231 | 0.169 | 6.5·10⁻⁴, 0.065 | 1.21·10⁻⁶, 2.29·10⁻⁶ | 1.27·10⁻⁶ | 0.0658 | 0.99, 4.19 |
|  | Scale before repair | mutual, 3.62, 82, 0 | mean edge, 0.06391 | 0.2766 | 0.532 | 0.524 | 0.00466, 0.466 | 6.7·10⁻⁶, 1.33·10⁻⁵ | 6.7·10⁻⁶ | 0.144 | 3.24, 3.74 |
|  | No gauge | mutual, 3.62, 82, 0 | mean edge, 0.08313 | none | 2.29 | 0.651 | 0.0249, 2.49 | 3.9·10⁻⁵, 7.37·10⁻⁵ | 3.9·10⁻⁵ | 0.566 | 4.40, 3.94 |
|  | q = 5 | mutual, 3.62, 82, 0 | mean edge, 0.08313 | 0.2766 | 0.634 | 0.651 | 0.0128, 1.28 | 1.7·10⁻⁵, 3.2·10⁻⁵ | 1.62·10⁻⁵ | 0.285 | 4.49, 3.13 |
|  | q = 40 | mutual, 3.62, 82, 0 | mean edge, 0.08313 | 0.2766 | 0.634 | 0.651 | 0.00559, 0.559 | 1.09·10⁻⁵, 1.78·10⁻⁵ | 1.09·10⁻⁵ | 0.131 | 4.29, 4.03 |
|  | Compiler defaults | OR, 6.55, 20, 0 | MAD, 0.02741 | none | 1.01 | 0.0948 | 0.0016, 0.16 | 4.53·10⁻⁶, 8.57·10⁻⁶ | 5·10⁻⁶ | 0.285 | 0.56, 4.02 |

**The other 30 graphs use T_ps's bracket,** [0.00446, 0.357] at q = 20. T_melt is inside on all 30, with the top at 1.64–3.02 times T_melt. The wide lens's T_fs is inside on 24. The other six are all iris, on the plateau where χ reads setosa's component (50²/150 = 16.7). Per graph, in the harness's results: `auto-wide-table.tsv`.

**The candidates.** Each is read from the graph alone, on all 63, including A on the graphs where `auto` uses T_ps's bracket instead. "Spread" is the standard deviation of ln(T_melt/top) over the 33 graphs on edge statistics.

| | Top | Bottom | Worst equivariance error, base against no gauge | Needs g declared | T_melt ≤ top ≤ 10·T_melt, of 63 | Top/T_melt | Spread | Readings |
|---|---|---|---|---|---|---|---|---|
| A, today's | 5·median J·s̄/(g ln q) | top/100 | 6·10⁻¹⁵ | Yes | 49 | 0.011–5.85 | 1.99 | The baseline |
| B, mean strength | s̄/ln(1 + √q) | top/80 | 2·10⁻¹⁵ | No | 59: Landsat's four, at 0.60–0.79 | 0.60–3.07 | 0.40 | Swept past the criteria. Fails |
| C, upper quantile of J | 5·p90(J)·s̄/(g ln q) | top/100 | 2·10⁻¹⁵ | Yes | 57 | 0.09–7.69 | 1.22 | Not swept |
| D, upper quantile of strength | p90(s)/ln(1 + √q) | top/80 | 4·10⁻¹⁶ | No | 63 | 1.73–5.02 | 0.22 | Swept. Fails |
| E, percolation (§13.13) | T where the lower envelope's S₂·N falls to 1.13 | top/80 | 2.4%, sampling noise | No | 60 | 0.92–3.99 | 0.32 | Not swept |
| F, connecting coupling | 4·J_b/ln(q − 1) | top/80 | 2·10⁻¹⁶ | No | 7 | 3·10⁻⁵–1.72 | 3.34 | Not swept |

B, D and F are a pass over the edges and at most a sort, not timed separately. E takes 1–7 s on Landsat. B returns BWD's bracket on the recipe with no new constant (0.36–0.374 against 0.357), which is §13.17's identity.

**The explanation in §13.18 doesn't hold as stated.** Written first: ln(T_melt/A's top) tracks ln(p90 J/median J) at Spearman 0.7 or more, and C's spread is at most a third of A's. The first holds, at 0.93. The second doesn't: 1.22 against 1.99. A quantile can't repair it, since the defect isn't which coupling is read. Rewriting A gives the reason:

A's top / B's top = 5·(median J/g)·ln(1 + √q)/ln q,

which holds to 3·10⁻¹⁴ on all 63. B's scale, the strength, is the one with the right size, and A multiplies it by a factor set by the kernel, about 1.8 on the recipe and 0.02–0.5 under MAD. Against −ln(median J/g), ln(T_melt/A's top) has Spearman 0.97 over the 33 and 0.94 inside the 14 MAD graphs, where ln(p90 J/median J) manages 0.50.

**The readings.** Cells are seeds passing of 12, the modal count of big clusters (classes they hold) and median purity.

| Landsat graph | `auto` | T_ps lens | D | B |
|---|---|---|---|---|
| K = 5, MAD | 0, 3 (3), 0.56 | 12, 5 (5), 0.93 | 8, 6 (5), 0.92 | 0, 4 (3), 0.54 |
| K = 5, compiler defaults | 0, 3 (2), 0.32, no cliff | 12, 5 (5), 0.93 | 0, 6 (4), 0.62 | 0, 4 (3), 0.55 |
| K = 10, MAD | 0, 3 (3), 0.57 | 12, 5 (5), 0.93 | 0, 4 (3), 0.54 | 0, 4 (3), 0.54 |
| K = 10, compiler defaults | 0, 2 (2), 0.32, no cliff | 0, 4 (3), 0.55 | 0, 4 (3), 0.55 | 0, 4 (3), 0.55 |

The criterion asked for 9 or more of 12 on the first three rows, so D and B both fail it. Against today's `auto` by §13.18's rule, D does this:
- *The 19 graphs on the mean edge length:* nothing falls. Landsat at K = 10 with no gauge changes its modal reading at 4 of 12 on both sides, passing 9 and 7, and passing counts on iris's Cauchy graph move by up to 3 either way, which is about the noise §13.18 measured.
- *Falls under MAD:* the toy loses its stripes (MAD: 1 stripe to none, ARI 0.41 to 0.13; compiler defaults: 2 to none, passing 12 to 0, ARI 0.59 to 0.13). Iris at K = 5 under MAD falls from S+species to s+species, ARI 0.63 to 0.20. Iris's Cauchy graph under MAD goes from 8 passing to 0 on the same reading. BlattHierarchy under MAD stays fine with its ARI at 0.985 to 0.880. Landsat's ARI falls too, a cost of the finer level (see the limits).
- *Moves between planted levels, reported:* iris at K = 5 under compiler defaults and K = 10 under MAD and compiler defaults go from S+merged to S+species, at 5–6 selected clusters. At K = 5 the ARI to the species also falls, 0.52 to 0.40.
- *A lost warning:* §13.18 named the absent cliff as the only sign of trouble on the REPL's nearest row. On D's lens that row finds a cliff on every seed, with T_fs on the lens's edge, and reads 4 clusters at purity 0.55.

B falls on the same Gaussian iris graphs and the toy, and on Landsat at K = 10 with no gauge (purity 0.94 to 0.79). Its Landsat readings all fail.

**Where the window starts.** The same cached sweeps were re-read with the window [T, ∞) at every third level. This is past what was written first.

| Landsat graph | χ stages | `auto`'s top | Starts passing on 9 or more of 12 | T_melt | D's bottom | Seeds with T_fs in the band on D's lens |
|---|---|---|---|---|---|---|
| K = 5, MAD | 1.39·10⁻⁴, 0.00288 | 3.6·10⁻⁴ | 6.8·10⁻⁴–0.0084 | 0.0204 | 5.13·10⁻⁴ | 8 |
| K = 5, compiler defaults | 7.8·10⁻⁷, 3.69·10⁻⁴, 0.0185 | 9.57·10⁻⁴ | 0.0033–0.031 | 0.0883 | 0.0019 | 0 |
| K = 10, MAD | 4.53·10⁻⁶, 6.64·10⁻⁴, 0.00931 | 0.0016 | 0.0028–0.015 | 0.0332 | 9.21·10⁻⁴ | 0 |
| K = 10, compiler defaults | 2.39·10⁻⁵, 0.0035, 0.0726 | 0.0073 | 0.020–0.108 | 0.235 | 0.00656 | 0 |

- *The start decides it.* D's lens and the T_ps lens agree on the band to within a rung where they overlap. Inside it the reading is 4–9 big clusters at purity 0.92 or more. Below it the reading is 4–6 clusters at purity 0.54–0.62, and above it 3 or fewer. A start at the upper χ stage passes on 12 of 12 on all four, including the last row, which fails on every lens as run.
- *D's lens holds the band and misses it.* T_fs is χ's largest value on the lens. D's bottom cuts the first break's shoulder, where χ is still above the upper stage's peak, so T_fs sits on the lens's bottom on 12 of 12 seeds on three of the four rows and 4 of 12 on the first.
- *That isn't peculiar to D.* T_fs sits on the bottom of the lens on 9 or more of 12 seeds on 11 of the 33 graphs under today's `auto`, 14 under B and 19 under D, and a cliff can still be reported from there.
- *The T_ps lens passes for a similar reason.* Its bottom is a constant, 0.00446, inside the band on three rows and below it on the fourth.

The same lens that holds Landsat's band loses cold structure. The toy under compiler defaults holds its stripes only from starts at or below 6.4·10⁻⁴, about 600 times under T_melt, where D's bottom is 0.0178. Iris at K = 5 under compiler defaults reads the species in 4 clusters at ARI 0.58–0.63 from starts of 7·10⁻⁴–0.0074, and at D's bottom, 0.0114, in 6 at ARI 0.40. So where `auto` works on these graphs, it does so for the reason it fails on Landsat: the kernel median pushes it cold. From the stage with the largest χ to T_melt, the MAD graphs span 50–240 times on Landsat, 26,000–29,000 on the toy and about 50,000 on BlattHierarchy, so no lens 80 times wide holds them.

**Recommendation: leave `AutoBracket` as it is.** No candidate cleared the criteria, and the top alone doesn't decide the reading. Three things are worth keeping, and the choices among them are the user's:
- *D as the hot end of a later lens.* It's cheap, equivariant with no declaration, and never cut T_melt. On its own it trades Landsat's partial gain for iris's and the toy's loss and the lost warning.
- *A lens spanning the graph, read per stage.* The question left isn't an anchor. It's a lens from first break to last melt, with levels set by the span, and a reading from each χ stage rather than from one T_fs (BWD1996 has one peak per pseudotransition). The connecting coupling offers a cold end: J_b/ln(q − 1) falls within 5.4 times of a χ stage on the 10 MAD graphs that have one, median 2.3, read after the fact. That's a new pass with its own criteria, since Landsat, the toy and iris want different stages. It ran: §13.21.
- *T_fs at a lens's edge isn't a peak.* `SpPlateau` could say so, which would restore a warning on every lens.

**Limits.** This is exploration on one pass.
- The wide lens has 6 seeds at the low budget with levels 1.10 apart. The readings have 12 seeds at the low budget and one generator seed per synthetic dataset.
- T_melt's threshold is a choice and scales with N: on Landsat one cluster of about 80 nodes holds S₂·N at 2. The hot end turned out not to be what the reading needs, so criterion 2 is a test of that statistic and not of a usable lens.
- The stage rule was chosen after seeing the curves. The band comes from levels about 1.3 apart and from Landsat alone.
- Landsat's pass (4 big clusters at purity 0.85) rewards a fine level. ARI against the six classes, which counts coverage, prefers the coarse reading (under MAD, K = 5: 0.28 on `auto`, 0.13 on D; K = 10: 0.31, 0.20), and by §13.18's rule that's a fall on its own.
- E wasn't swept. It fails equivariance only on sampling noise, and its lens lies between B's and D's, which both fail, but that's an inference.
- Not varied: the 48 levels, the width of 80, budgets above the low one, distance, LMP, the floor, generator seeds, the T_ps path for graphs in BWD's units.

Harness, wide-lens curves, readings and scans: `side-session-notes/.../lineage-persistence/auto-bracket/`.

### 13.20 Addendum, 2026-11-02: E20, the graph panel (C61, C62, C63)

E20 asks which of round 2's readings survive across graphs and which belong to one graph. The tests and ten expectations
were written before any sweep ran. The follow-ups weren't planned; each came from chasing an anomaly or a failure, and
each is marked.

- **Survive.** The hot end. T_ps as the scale of the energy melt and of the hottest structure, once s̄ replaces
  e^(−1/2). The q-form. C43 at q ≤ 20. The quiet certificate, never contradicted. Closure's h² law on melts.
- **Belong to one graph.** Melt = 0.87·T_ps, which is the cloud's. T½ as "the melt". The cold multiplier 0.05, which is
  the toy's at k = 10. The stop volley. How hard the sampler has to work.
- **New.** R̂ and closure catch different failures, and at q = 100 they split cleanly (C62). The stop rule as written
  reverses itself, and a version with a noise band mostly doesn't (C63). The lower percolation envelope gets T½ from the
  graph alone to a factor of 1.3–1.7 at a given K, where T_ps is off by up to 13 (C61).

**What ran.** Harness, preregistration and every readout: `side-session-notes/.../e20/`.
- *Sampling.* 8 × (500, 1,000), each temperature and replica independent, random start, base seed 20261102. One pass and
  one seed, at half the draws of round 1's main budget, so absolute quiet shares hold at this budget only.
- *Grid.* 257 points uniform in ln T over [10⁻⁶, 3], both ends anchored, plus the bracket's ends as extras. Volleys
  nest: v0–v5 are 9, 17, 33, 65, 129, 257 points at h = 1.86, 0.93, 0.47, 0.23, 0.12, 0.058 e-folds. The bracket holds
  4.38 e-folds of it, so v2–v5 put about 10, 19, 38 and 75 intervals inside it.
- *Build.* Commit 04cfbcb, clean `src`. 3 h 54 min at below-normal priority with at most 8 workers on a shared machine.
  The follow-up modes were added to the harness after the panel; on the envelope recheck the graphs match the panel's
  edges and s̄ at all 142 points.
- *Controls, both passed before the panel started.* The cloud gives T½/T_ps = 0.871. The toy at k = 10 gives S₂(0.00446)
  = 0.859 and S₂·N(0.357) = 1.115.
- *Scope of "survives".* K, kernel and q varied. Metric, filter, repair, bandwidth rule, gauge, `ScaleEdges`, LMP and
  floor did not, and §13.18 shows those move readings too. Everything here is about this recipe.

**The graphs as resolved.** Euclidean on raw features, KNN, mutual filter, MST repair, `PathNeighbor` (no effect),
Gaussian or Cauchy with a = the mean edge length, g = 1/K̂ over the edges after repair, no LMP, floor 10⁻¹⁰.
BlattHierarchy: 50 per fine cluster, leaf spread 0.15, seed 42. AnisotropicGaussian: 400 per class, separation 4, ratio
1, seed 55. The toy: seed 42. Per graph, with in-degree skew and the weakest J: `e20/graphs.tsv`.

| Graph | k | K̂ | Largest before repair | Repair edges | a | s̄ Gaussian (p10, p90) | s̄ Cauchy (p10, p90) |
|---|---|---|---|---|---|---|---|
| Uniform cloud, 400 × 2 | 10 | 8.47 | 1.000 | 0 | 0.0584 | 0.603 (0.386, 0.816) | Not run |
| BlattHierarchy, 1,200 × 2 | 5 | 3.62 | 0.042 | 82 | 0.0831 | 0.710 (0.219, 1.164) | 0.634 (0.197, 1.048) |
| | 10 | 7.17 | 0.042 | 37 | 0.0956 | 0.650 (0.206, 1.051) | 0.574 (0.193, 0.922) |
| | 20 | 14.71 | 0.126 | 20 | 0.1269 | 0.620 (0.218, 0.969) | 0.546 (0.201, 0.852) |
| AnisotropicGaussian, 1,200 × 2 | 5 | 3.91 | 0.328 | 19 | 0.1717 | 0.631 (0.200, 1.030), 2 components | 0.564 (0.205, 0.910) |
| | 10 | 7.97 | 0.336 | 5 | 0.2273 | 0.621 (0.214, 0.955) | 0.552 (0.220, 0.844) |
| | 20 | 15.73 | 0.998 | 2 | 0.3063 | 0.616 (0.209, 0.921) | 0.545 (0.215, 0.808) |
| The toy, 3,200 × 2 | 5 | 3.86 | 0.192 | 83 | 0.1204 | 0.643 (0.150, 1.022), 2 components | 0.573 (0.169, 0.905) |
| | 10 | 7.91 | 0.993 | 12 | 0.1622 | 0.636 (0.159, 0.945) | 0.563 (0.180, 0.834) |
| | 20 | 15.98 | 0.999 | 1 | 0.2269 | 0.633 (0.158, 0.900) | 0.559 (0.178, 0.789) |
| Landsat, 6,435 × 36 | 5 | 2.81 | 0.779 | 983 | 22.71 | 0.614 (0.185, 1.170) | 0.524 (0.161, 0.989) |
| | 10 | 5.32 | 0.946 | 282 | 23.84 | 0.616 (0.129, 1.192) | 0.527 (0.113, 1.009) |
| | 20 | 10.64 | 0.991 | 52 | 25.27 | 0.620 (0.133, 1.217) | 0.531 (0.128, 1.030) |

**The readings, q = 20.** T_lo = 0.00446 and T_hi = 0.357 are the bracket's ends, T_ps = 0.0892. T½ is where S₂ falls
through half its value at T_lo, the hottest such crossing. The hot edge is the hottest T with mean S₂·N ≥ 2: §13.19's
T_melt on means rather than medians, and not C45's T_melt. "Stop" gives the rule as written with within-run SE, then
with Welch, then with C63's band, and a dash means none by v5; † marks a band stop that a later volley reverses. "Flags"
counts grid temperatures with R̂ > 1.1 in S₂ or E. ARI is the pooled partition at θ = 0.5 against truth, best over T,
per level from coarse to fine.

| Graph | S₂·N(T_hi) | S₂(T_lo) | S₂(10⁻⁶) | T½/T_ps | C_v peak/T_ps | Hot edge/T_ps | Stop | Flags | Best ARI |
|---|---|---|---|---|---|---|---|---|---|
| Cloud k10 Gaussian | 1.104 | 1.000 | 1.000 | 0.871 | 1.15 | 1.47 | 5, 5, 4 | 2 | |
| Blatt k5 Gaussian | 1.161 | 0.041 | 0.075 | 0.689 | 1.45 | 2.07 | 2, 2, 2 | 0 | 0.145, 0.562, 0.997 |
| Blatt k5 Cauchy | 1.135 | 0.070 | 1.000 | 0.275 | 1.21 | 1.87 | –, –, 3 | 0 | 1.000, 1.000, 0.997 |
| Blatt k10 Gaussian | 1.120 | 0.041 | 0.100 | 1.00 | 1.45 | 1.85 | 2, 2, 2† | 2 | 0.193, 0.698, 0.997 |
| Blatt k10 Cauchy | 1.102 | 0.053 | 0.998 | 0.693 | 1.36 | 1.63 | –, –, 4 | 2 | 1.000, 1.000, 0.997 |
| Blatt k20 Gaussian | 1.105 | 0.042 | 0.167 | 1.10 | 1.45 | 1.67 | –, 4, 4 | 7 | 0.332, 1.000, 0.998 |
| Blatt k20 Cauchy | 1.090 | 0.051 | 0.980 | 0.836 | 1.21 | 1.47 | –, 3, 3 | 7 | 1.000, 1.000, 0.995 |
| Aniso k5 Gaussian | 1.133 | 0.304 | 0.332 | 0.409 | 1.29 | 1.83 | 3, 3, 3 | 0 | 0.998 |
| Aniso k5 Cauchy | 1.112 | 0.330 | 1.000 | 0.363 | 1.08 | 1.63 | –, –, 3 | 0 | 0.998 |
| Aniso k10 Gaussian | 1.111 | 0.323 | 0.335 | 0.945 | 1.36 | 1.67 | –, –, 5 | 4 | 0.998 |
| Aniso k10 Cauchy | 1.095 | 0.331 | 1.000 | 0.815 | 1.21 | 1.49 | –, –, 3 | 0 | 0.998 |
| Aniso k20 Gaussian | 1.103 | 0.328 | 0.999 | 1.01 | 1.36 | 1.58 | –, –, 2† | 8 | 0.998 |
| Aniso k20 Cauchy | 1.089 | 0.335 | 1.000 | 0.874 | 1.21 | 1.41 | –, –, – | 6 | 0.998 |
| Toy k5 Gaussian | 1.137 | 0.680 | 0.991 | 0.082 | 1.36 | 1.85 | 3, –, 3 | 0 | 0.696 |
| Toy k5 Cauchy | 1.115 | 0.948 | 1.000 | 0.129 | 1.15 | 1.64 | 3, 3, 2 | 0 | 0.694 |
| Toy k10 Gaussian | 1.115 | 0.859 | 0.999 | 0.160 | 1.21 | 1.69 | –, –, 5 | 4 | 0.708 |
| Toy k10 Cauchy | 1.098 | 0.984 | 1.000 | 0.218 | 1.15 | 1.50 | –, –, 4 | 3 | 0.707 |
| Toy k20 Gaussian | 1.106 | 0.982 | 1.000 | 0.292 | 1.29 | 1.53 | –, –, 5 | 5 | 0.710 |
| Toy k20 Cauchy | 1.091 | 0.994 | 1.000 | 0.322 | 1.15 | 1.36 | –, –, 5 | 6 | 0.710 |
| Landsat k5 Gaussian | 1.137 | 0.993 | 1.000 | 0.549 | 1.53 | 1.91 | 4, 4, 4 | 1 | 0.235 |
| Landsat k5 Cauchy | 1.107 | 1.000 | 1.000 | 0.464 | 1.02 | 1.62 | 3, 3, 3 | 1 | 0.208 |
| Landsat k10 Gaussian | 1.118 | 0.988 | 1.000 | 0.609 | 1.72 | 1.99 | –, 5, 5 | 5 | 0.236 |
| Landsat k10 Cauchy | 1.095 | 0.999 | 1.000 | 0.558 | 1.45 | 1.72 | –, 4, 4 | 8 | 0.230 |
| Landsat k20 Gaussian | 1.109 | 0.988 | 1.000 | 0.654 | 1.72 | 2.04 | –, –, 5 | 9 | 0.278 |
| Landsat k20 Cauchy | 1.090 | 0.997 | 1.000 | 0.561 | 1.45 | 1.75 | –, 4, 4 | 11 | 0.279 |

C_v's peak is quantized by the grid to about 6%.

**The ten expectations, scored.** Written before the panel, unchanged since, apart from a note before it started that 3
and 4 would be read on the C_v peak too.

| # | Expected | Measured | Verdict |
|---|---|---|---|
| 1 | Gaussian S₂·N(0.357) in 1.08–1.20, hot edge below 0.357 | 1.103–1.161, hot edge at most 0.185 | Held |
| 2 | Cauchy under 1.30 | 1.089–1.135. The largest is BlattHierarchy at k = 5, not Landsat | Held |
| 3 | T½/T_ps moves under 25% across K where one melt dominates, and doesn't settle on 0.87 | T½ max/min: Landsat 1.19, 1.21, the rest 1.59–3.57. AnisotropicGaussian has one melt and moves 2.4–2.5. C_v peak: at most 1.12 on 7 of 8, Landsat Cauchy 1.42. T½ runs 0.08–1.10 | Failed on T½, held on the C_v peak on 7 of 8. Second half held |
| 4 | T½/T_ps moves under 15% across q at k = 10 | 1.05–1.11 as run, but the q = 100 sweeps weren't stationary. At burn-in 5,000: 1.01–1.08 on three datasets, the toy's q = 100 T½ not re-measured. C_v peak: 1.04–1.10 on three, Landsat 1.24 | Held on T½ after the fix. C_v peak on 3 of 4 |
| 5 | The toy's cold end moves with K, S₂ inside its envelopes | Gaussian 0.68, 0.86, 0.98. Cauchy 0.95, 0.98, 0.99. Envelopes: see C62's section | Held at q ≤ 20. The q = 100 breach is the stuck sampler the expectation names |
| 6 | Gaussian BlattHierarchy and AnisotropicGaussian well under 1 at the cold end, Cauchy near 1 | Cauchy at least 0.98. Gaussian on 5 of 6: AnisotropicGaussian at k = 20 reaches 0.999, since mutual edges join its classes (largest before repair 0.998) | Held, one exception |
| 7 | The stop moves with the graph on at least two datasets, and Cauchy BlattHierarchy needs at least as many volleys | Moves on all four. At k = 5 and 10 Cauchy has no stop against Gaussian's v2. At k = 20 under Welch it's v3 against v4 | Held, one exception |
| 8 | The information currency stops no later than S₂ on the toy and Landsat | 11 of 12, Landsat k = 5 Cauchy the exception | Held, but see the stop rule below |
| 9 | R̂ flags at melts at every K, fewer at q = 5 than q = 100 | q = 20: 89 flags, 74 inside an event, sitting around the C_v peak. q = 5: 0. q = 100: 44–54, of which 64–80% lie below 0.3·T_ps | Held at q ≤ 20. At q = 100 they mark drift, not melts |
| 10 | The transition's width rises with ln(s_p90/s_p10), Spearman above 0.5 on single-melt graphs | 0.46 on AnisotropicGaussian and Landsat (n = 12), 0.17 on all 24 | Failed |

The preregistration's test: if 1, 3, 4 and 7 hold, §13.17's reading stands. 1, 4 and 7 held, and 3 split in a way that
corrects it: the T_ps scale holds for energy and the hot edge, and T½ doesn't follow it.

**The scale survives, on C_v and the hot edge (C61).**
- *Hot end.* 4·T_ps is safe on all 24 graphs, with the hot edge at most 2.07·T_ps. Across q it's 2.37–2.64 at q = 5, and
  1.42–1.65 at q = 100 on the unequilibrated sweeps. S₂·N exceeds §13.17's first-order 1 + s̄/(qT) by 0.013–0.062 at q =
  20 and 0.115–0.150 at q = 5. It stays one fact about the recipe, as C58 said, and is now measured at more K and on a
  second kernel.
- *What s̄ buys.* Over T_ps, the C_v peak is 1.02–1.72, with Cauchy running low. Over s̄/(4 ln(1 + √q)), it's 1.16–1.70,
  the same range for both kernels. The hot edge goes from 1.36–2.07 to 1.47–2.00 the same way. So the kernel's effect on
  the temperature scale is its s̄, which the graph gives with no SPC. This fits §13.19's candidate B. It isn't evidence
  off the recipe.
- *Three "melts", three things.* C_v's peak counts bonds, so it reads the loss of local order. T½ counts connected mass,
  so it reads necks and levels. They agree only where there's one homogeneous melt. On the toy T½ is the stripe split,
  and it moves 3.6 times across K while C_v's peak moves 1.12. Var(m)'s peak sits at 0.05–0.34·T_ps on BlattHierarchy,
  AnisotropicGaussian and the toy, and it's a melt only on the cloud and Landsat.
- *The order.* On BlattHierarchy and AnisotropicGaussian the finest level's ARI stops reading 0.9 at 0.09–0.57·T_ps, far
  below the C_v peak at 1.08–1.45. Across the panel the hot edge lies 1.15–1.59 times above the C_v peak. Clusters
  readable at θ = 0.5 are gone well before the energy melt finishes, so the C_v peak doesn't locate the dense pass. What
  does depends on open question 1.
- *K ≥ 10.* Most of T½'s failure across K is k = 5, K̂ near 4. From k = 10 to 20, T½ moves at most 1.21 except on the
  toy, where it isn't a melt.

**The cold multiplier is the toy's, and it can cost levels (C61).** S₂(T_lo) runs from 0.041 to 1.000 across the panel.
On Landsat almost nothing lies below T_lo. On Cauchy BlattHierarchy nearly all of S₂'s range does, along with two of its
three levels:

| BlattHierarchy, Cauchy | L0, coarse: T with ARI ≥ 0.9 | L1 | L2, fine | T_lo |
|---|---|---|---|---|
| k = 5 | 4.6×10⁻⁶ – 2.6×10⁻⁵ | 3.5×10⁻⁵ – 0.0025 | 0.0056 – 0.028 | 0.00446 |
| k = 10 | 3.0×10⁻⁶ – 1.7×10⁻⁵ | 2.3×10⁻⁵ – 0.0017 | 0.0035 – 0.038 | |
| k = 20 | 2.7×10⁻⁶ – 1.5×10⁻⁵ | 2.0×10⁻⁵ – 0.0014 | 0.0028 – 0.045 | |

Every L0 and L1 temperature sits below T_lo, and each reads 1.000 at its best. The Gaussian BlattHierarchy graphs read
L2 alone, plus L1 at k = 20. Their weakest edges sit at the kernel's clamp, J about 10⁻³⁰¹, so the bridges between
levels can't be felt. This bears on the user's grid decision. The uniform grid isn't what's at issue. It can only show
what its anchors contain, and an anchor taken from T_ps would never have shown these levels. Where the anchors come from
is still open, and the next reading is the cheap way to set them.

**What the graph says first (C61, unplanned).** No SPC, and it's C43 applied.
- *T½ from the lower envelope.* Find where Bernoulli(p̃) falls through half its own value at T_lo. T½ over that is
  0.98–1.29 at k = 5, 1.48–2.51 at k = 10, 2.12–3.20 at k = 20. That is a factor of 1.3–1.7 at a given K and 3.3
  overall, against 13 for T_ps. It rises with K for a reason: on a tree the FK bonds are exactly Bernoulli(p̃), so a
  near-tree graph sits on the lower envelope and loops lift it off.
- *The sandwich at T½.* 0.84–2.26 e-folds wide at q = 20, 0.91–1.17 at q = 5, 1.87–2.36 at q = 100, on a rigorous bound.
- *The cold end.* The upper envelope at T_lo bounds S₂ there: 0.12–0.15 on Cauchy BlattHierarchy, whose S₂ reaches 1. So
  the graph says, before a sweep, that most of S₂ lies below T_lo. The weakest edge says how far: T = J_min/ln(q − 1) is
  within a factor of 1.3–2.4 of where S₂ finishes rising on the Cauchy BlattHierarchy and AnisotropicGaussian graphs,
  where that edge carries a real split. Where it holds only a pendant point it predicts nothing: the toy at k = 20,
  Gaussian, gives 10⁻¹⁰ against 0.003. The envelope weighs that automatically; the edge alone doesn't.
- *E14.* Its first question, whether every curve sits between the envelopes, is answered in the next part for these
  graphs. Its second, the width at each event, is answered at T½ only.

**R̂ and closure catch different failures (C62, unplanned).** Energy closure at q = 100 failed on every volley at every
graph, by 4–15 times in the median over the melt window, and the factor didn't shrink with h. Discretization shrinks, so
this wasn't resolution. A trace of energy by quarter of the recorded run, then a re-measure at 8 × (5,000, 1,000) over
0.3–2.5·T_ps on the k = 10 Gaussian graphs:

| Graph, q, T | Burn-in | Mean E by quarter | R̂_E | Trapezoid/ΔE |
|---|---|---|---|---|
| Landsat k10, 100, T_ps | 500 | −1,334, −1,419, −1,457, −1,471 | 1.003 | 39 |
| | 5,000 | −1,485, −1,482, −1,483, −1,485 | 1.11 | 0.73 |
| AnisotropicGaussian k10, 100, T_ps | 500 | −235, −261, −274, −283 | 1.02 | 18 |
| | 5,000 | −300, −298, −297, −299 | 1.49 | 0.82 |
| | 20,000 | −298, −299, −300, −302 | 1.54 | 0.69 |
| AnisotropicGaussian k10, 20, T_ps | 500 | −307, −307, −306, −307 | 1.03 | 0.84 |

- *The split.* At burn-in 500 every replica drifts together, so R̂ stays quiet while the curve is wrong, and closure
  sees it. At burn-in 5,000 closure's median over the window is 0.87–1.06, and R̂ flags *rise* from 10–16 to 26–29 of 36
  temperatures, because the replicas have settled into different long-lived states. R̂ got worse as the sweep got
  better. This is C46's hole, measured: "R̂ can miss a shared metastable phase". Neither check alone would have told us.
- *The mechanism fits C46.* A random start opens an edge only if its ends share a colour, so its open degree is at most
  K̂/q, 0.05–0.08 at q = 100 and 0.27–0.40 at q = 20 on these k = 10 graphs. The disordered phase can't percolate from
  there, and order waits on local nuclei.
- *What moved.* T½/T_ps at q = 100: AnisotropicGaussian 0.864 to 0.939, BlattHierarchy 0.939 to 0.972, Landsat 0.576 to
  0.593. The C_v peak moved 1.08–1.36 to 1.28–1.53. The burn-in-500 peaks at 0.05–0.07·T_ps were drift.
- *C43 caught it too.* After recomputing the lower envelope on 20,000 draws (4,000 above N = 2,000), the misses at q ≤
  20 are gone: they were the panel's 200-draw estimate on one stream, and the worst z left is 4 on points selected for
  being low, across 8,481 comparisons. Points where the panel's estimate itself read low weren't rechecked. At q = 100
  Landsat sits at S₂ = 0.9985–0.9990 against a bound of 1.0000 at nine cold temperatures, z = 3.4–5.5, all independent
  runs. A theorem about the stationary measure, breached, means the chain isn't there.
- *Controls.* q = 20 at burn-in 5,000, same window: Landsat T½ 0.609 to 0.607, C_v peak unchanged. The toy's T½ lies
  below the window, its S₂(T_lo) is 0.8592 to 0.8596, and its C_v peak moves one grid step. Closure and R̂ flags barely
  move. So burn-in 500 holds at q = 20, tested at k = 10 on the two largest graphs and elsewhere only through closure's
  median staying near 1.
- *Still not mixing.* At burn-in 5,000 and 20,000, R̂ at q = 100 runs up to 3.3 near and above the melt, and Landsat at
1.5·T_ps still drifts. Its numbers above are better, not certified. §13.18 and §13.19 ran q = 40 mostly at burn-in 200,
  which nothing here traced: if a q arm there reads oddly, burn-in comes first.

R̂ also tracks K. At q = 20, flags total 2, 28, 59 at k = 5, 10, 20 and the largest R̂ runs 1.04–1.32, 1.08–1.61,
1.30–2.33. That fits higher K looking more mean-field, and so more first-order, to the sampler, which wasn't tested
further. Either way the sampler's load belongs to the graph.

**The stop rule (C63).** As written, a parent is quiet or has ρ in [¼, ¾].
- *As written it fails.* S₂ stops on 7 of 24 graphs within-run and 11 under Welch, the information currency on 17, F_n
  on 19. It also reverses: of the stops with a later volley to check, 5 of 7 and 6 of 10 fail at a later one. ρ has no
  noise term, and at v5 one noisy parent in 128 sinks the volley: the toy at k = 10 fails there on 3 unresolved parents
  and 4 unproved, out of 128.
- *With a band (exploration, written after that failure).* A parent fails only if a jackknife band over replicas, t on 7
  df, Bonferroni over the volley, excludes [¼, ¾]. S₂ then stops on 23 of 24: 4 at v2, 7 at v3, 6 at v4, 6 at v5. It
  reverses on 2 of the 17 with a later volley. S₂'s piecewise-linear error against the full grid at the stop has median
  0.013, largest 0.053.
- *The density needed moves with the graph.* The stop spans v2 to v5, a factor of 8. It tends to rise with K: median v3
  at k = 5, v4 at k = 10, v4–v5 at k = 20. So the user's "a few volleys" holds on some graphs and not others, which is
  the abstract minimum density of §13.4 showing up.
- *An earlier stop isn't a better one.* The information currency held expectation 8, and with the band it stops on all
  24, 10 of them at v2. But it reverses on 6 of 22, and at its stop S₂'s curve is off by up to 0.106. That's less
  sensitivity as much as less work. Open question 4 isn't settled by stop volleys.
- *Not tested.* Whether a BARS fit at the stop is one to trust. Interpolation error stands in for it here, and BARS
  smooths.

**Closure.**
- *C41's h² holds on energy.* Median trapezoid/ΔE on not-quiet intervals, across graphs at v2, v3, v4, v5: 1.259, 1.062,
  1.007, 0.994 at q = 20, and 1.196, 1.056, 1.014, 0.998 at q = 5. The first halvings shrink the bias by 3.5–4.2 times.
- *The 10% gate belongs to melts.* Pass shares at v4: Landsat 123 of 144, the toy 152 of 207, AnisotropicGaussian 105 of
  199, BlattHierarchy 55 of 176. On Cauchy BlattHierarchy the failures scatter both ways, 0.52–1.68, and refining makes
them no better: 15 of 93 at v5 for k = 5. The likely reason: a bridge moves S₂ a lot and E barely, so Var(E) rests on a
  few flips.
  Closure needs a noise term there, and on bridges it's blind by design: it sees energy.
- *Var(m)'s closure doesn't work at this budget.* It passes on 15% of intervals at v2–v4 and 10% at v5, and its median
  trapezoid/Δ at v5 is 0.56–1.04, below 1 on 22 of 23 graphs at q = 20, nearer 1 at q = 5 (0.91–0.99). Cause not chased.

**Smaller readings.**
- *The outlyingness test is at chance.* z > 5 on 8 normal replicas fires 4.7% of the time by simulation, so 12 of 257.
  The panel reads 7–25 at q = 20 and 9–27 at q = 5, then 18–124 at q = 100. §13.6's threshold doesn't discriminate at
  this replica count.
- *The certificate.* 0 of 1,415 quiet certifications contradicted at v3 and 0 of 6,106 at v5, half the replicas against
  the other half, over all 33 cells. Four replicas make this a weak test, and it's the same seed.
- *Levels are the graph's, or the data's.* AnisotropicGaussian reads 0.998 on all six, with its window 8.0–10.1 e-folds
  under Gaussian (open to the grid's cold end) and 2.3–3.1 under Cauchy. The toy reads 0.69–0.71 and Landsat 0.21–0.28
  on every K and kernel, so neither moves their best ARI at θ = 0.5 on this recipe. That extends §12.29 to k = 20 and
  Cauchy. §13.18 says the filter is what moves Landsat.
- *Spread and the hot edge.* ln(s_p90/s_p10) doesn't predict the width, but it does track the hot edge over its anchor:
  Spearman 0.70, n = 24, exploratory. It fits the hottest structure living on the strongest nodes.
- *The compiler's floor (fixed since, at the user's ruling).* On Gaussian k = 5 the 10⁻¹⁰ floor cut one mutual-KNN edge
  that was a graph bridge, on the toy (345–671, d/a = 7.52, κ = 5.25×10⁻¹³, leaving 3,199 + 1) and AnisotropicGaussian
  (307–863, d/a = 7.15, κ = 8.05×10⁻¹², leaving 800 + 400). A wider measure then found the floor splitting 24 of 90 graphs,
  all Gaussian, 22 of them under the MAD bandwidth or compiler defaults. The floor now restores the strongest dropped edge
  across each split, and protects it under LMP (`docs/Graphs/GraphConstruction.md`). This panel's toy and AnisotropicGaussian
  k = 5 Gaussian graphs, and the MAD and default graphs of §13.18 and §13.19, were built before that and weren't rerun. The
  restored edges sit at ln J of about −23 or lower, so SW doesn't feel them at reachable T, and their edge count shifts the
  random stream and moves the gauge by at most 1.5%. `RefinementKind.Euclidean`, which only threw, is gone.

**Corrections.**
- §13.17's "s̄ runs 0.603–0.643": on the Gaussian panel it's 0.603–0.710, at BlattHierarchy k = 5, whose long repair
  edges raise a. s̄ = ⟨κ⟩ stays exact, and ≈ e^(−1/2) is what loosens.
- §13.14's melt at 0.87·T_ps is the cloud's T½. Across q the form held, and tighter once q = 100 was equilibrated.
- §13.14's "no sign at round 1's sizes" for C46 still holds at q = 20 on this panel and doesn't at q = 100.
- My first analysis scored E10 on all 24 graphs. The preregistration scoped it to single-melt graphs, and that's the
  0.46 above.

**What it means for the stack (§13.5). A recommendation, not a decision.**

| Stage | After E20 |
|---|---|
| Equilibration | Two checks, because they see different things: R̂ for stuck replicas, energy closure for shared drift. Drop outlyingness at z > 5 on 8 replicas |
| Endpoints | Untouched. Undecided bands run 7–72 grid points at q = 20, by graph |
| Quiet intervals | Stands, on a weak test |
| Active intervals | The rule as written is out. ρ with a band is the candidate. Closure is a resolution diagnostic on melts only |

Four of the things that failed were mine: T½ as the melt, Var(m)'s closure, the outlyingness threshold, and ρ without a
noise term. Nothing here argues against the user's uniform grid, though no alternative was run. Its anchors are the part
that isn't settled. The cheap read up front, which the user asked about, is better than I expected: the envelopes place
T½ and flag missing cold structure from the graph alone.

**E21. The band rule on a fresh seed, and BARS at the stop (not run).** Fix the band rule and its thresholds in advance.
On a new seed at the panel's budget, on the 24 graphs, run volleys to the stop. Fit BARS to S₂ at the stop with its
settings stated, since the settings pass hasn't happened. Against the panel's 257-point curve as the independent
reference: does the fit find the same features at the same temperatures, and does the rule reverse? This is the
experiment that answers the question round 2 set: when a fit on a grid can be trusted to say whether features exist and
where. About 3–4 hours on this machine. Off-recipe graphs and E16 remain separate.

### 13.21 Addendum, 2026-11-02: a lens spanning the graph, read per stage (C64)

§13.19 left a question: a lens from first break to last melt, with a reading from each χ stage instead of one T_fs. The user asked to have it run. Nothing in the engine changed.

**No arm passes as written, and the criterion that stopped them was set wrong. The lens itself works. On it the hottest χ stage is the first single reading to clear all four of Landsat's narrow graphs, at a cost on BlattHierarchy and iris under narrow bandwidths. That gain rests on one dataset, so I recommend changing no default until it's read on other data.**

- *The lens works.* Its top is p90(s)/ln(1 + √q) and its bottom J_first/(4·ln(1 + q)), both from the graph. It's equivariant to 2·10⁻¹⁶. S₂·N at its top is below 2 on 63 of 63, and χ at its bottom is under the graph's own components plus one block of m on 62. It takes 48–233 levels, median 102, and its time follows them: 2.5–4.5 times `auto`'s on the toy's and Landsat's narrow graphs. T_fs sits on its bottom on 9 or more of 12 seeds on 2 of 63, against 11 of 33 on `auto`'s lens.
- *On its own it gains the toy and not Landsat.* T_fs on this lens reads all 3 stripes on 12 of 12 under MAD and compiler defaults, where `auto` reads 1 and 2. On Landsat's four narrow graphs it passes on 0 of 12, since χ's largest value is now the first big break, which is a stage below the classes.
- *The hottest χ stage reads Landsat.* A window from there passes on 12 of 12 on all four, at 5–6 big clusters holding 5 of the six classes and purity 0.93–0.94, on 24–28% of the nodes. `auto` reads 0 on each. On §13.19's build D read 8, 0, 0, 0 and the T_ps lens 12, 12, 12, 0. Elsewhere it changes one modal reading against T_fs. §13.19 had already seen this stage work, after the fact, on this dataset.
- *χ's stages don't see a hierarchy, and confining the window does.* BlattHierarchy's χ has one stage, so χ's lists reach at most one planted level. Shelves of S₂·N, read as slices, reach all three on 7 of 9 graphs, where blind slices never reach the coarse one. But blind bands reach all three on 8 of 9, against 6 for shelf bands, so what reaches the levels is the window's confinement more than its boundaries.
- *The cost.* In each dataset's own terms `hot` is not a loss on 56 of 63. Of its 7 losses, 2 lie within `auto`'s disagreement with itself, and T_fs on this lens loses the same 7, so they come with the lens. BlattHierarchy under MAD and compiler defaults goes from passing on 12 to 3, and it's a per-branch mix of planted blocks rather than a garbled partition.
- *The bar was wrong.* Criterion 4 asked for 60 of 63 by §13.18's rule, which counts any change of the modal reading as a fall, gains included. `auto`'s first six seeds against its last six get flagged on 18 of 63 by the same rule.

**What ran.** The criteria were written first (`lineage-persistence/span-lens/README.md`).
- *Build:* `394e3ef`, since the coupling floor now keeps connectivity, which changes 6 of the 63 graphs (the toy and Landsat under MAD and compiler defaults). 20 `auto` baselines ran on it: those 6, 2 unchanged graphs that came back identical row for row, and 12 iris graphs §13.18 had run only on a wider grid. The other 43 carry over from §13.18.
- *The lens:* rungs of 1.098, the 48-level lens's spacing. J_first is the coupling of the coldest split a reading could keep: going down the edges by J, the last edge to join two components of m or more nodes, m being `MinClusterSize`. Edges below the floor, tested before the gauge, don't count, since they're the graph's connectivity, and counting them drops the bottom by up to 33 decades. A bridge of coupling J opens at even odds at J/ln(1 + q). The 4 is a margin set from a table of these against the wide lens's first breaks, with no labels.
- *χ's stages:* §13.19's rule, unchanged, now read per seed. *Shelves:* χ's height is in nodes, so a balanced hierarchy's later stages make no local maximum. A shelf is a minimum of −d ln(S₂·N)/d ln T, a central difference over ±4 rungs on a 3-point smoothed curve, below the last melt, where the rate rises by 0.25 or more on both sides. The constants were set on §13.19's curves, with no labels.
- *The readings:* 12 seeds at 1 × (200, 400), largest, 0.10, θ = 0.5.
  - `chi up`, the primary: the whole lens, and [T_k, ∞) from each stage. `chi band`: between neighbouring stages. `chi slice`: the whole lens, and the slice at each stage.
  - `shelf up`, `shelf band`, `shelf slice`: the same over shelves, from a shelf's cold step, between its steps, at its flat point.
  - `null`: the whole lens, and [T, ∞) at K evenly spaced points in ln T.
  - `tfs`: today's detector on this lens. `hot`: [T_K, ∞) from the hottest χ stage, or the whole lens if there's none.

Two criteria were amended after the sweep started and before any result was read, since each decided graphs by construction:
- The bottom's test now allows for the components the graph has above the floor. Against m²/N alone it's 53 of 63.
- On Landsat's four rows a position reading the target holds `auto`, where the first version excused only ARI.

Past what was written first, after seeing the results:
- The rule against itself, half the seeds each way.
- The verdict in each dataset's terms.
- The check of BlattHierarchy's clusters against the planted blocks.
- Blind slices and bands, since `null` only tried `up`, including four bands on all 63.

**The graphs on edge statistics, as resolved.** All are Euclidean kNN with `PathNeighbor` refinement (no effect under Euclidean distance), no LMP, a floor of 10⁻¹⁰, q = 20 bar the arms named for it, and `ScaleEdges` after repair bar its own arm and compiler defaults. The stages and shelves are the medians over the seeds with the modal count.

| Graph | Arm | Filter, K̂, repair edges, cut by the floor | Bandwidth rule, a | Gauge | J_first (nodes on its smaller side) | Lens: bottom, top, levels | χ stages | Shelves |
|---|---|---|---|---|---|---|---|---|
| Iris, K = 5, Gaussian | MAD bandwidth | mutual, 3.49, 15, 0 | MAD, 0.1212 | 0.2863 | 6.25·10⁻⁴ (38) | 5.13·10⁻⁵, 0.214, 91 | none | 0.0012, 0.00578 |
|  | No gauge | mutual, 3.49, 15, 0 | mean edge, 0.3065 | none | 6.06·10⁻⁷ (50) | 4.98·10⁻⁸, 2.25, 191 | 0.0173 | 1.89·10⁻⁵ |
|  | Compiler defaults | OR, 6.72, 1, 13 | MAD, 0.1212 | none | 0.00307 (38) | 2.52·10⁻⁴, 0.912, 89 | none | 0.00571, 0.0305 |
| Iris, K = 10, Gaussian | MAD bandwidth | mutual, 7.00, 5, 3 | MAD, 0.1414 | 0.1429 | 0.00203 (38) | 1.67·10⁻⁴, 0.205, 78 | none | 0.0128 |
|  | No gauge | mutual, 7.04, 5, 0 | mean edge, 0.3645 | none | 4.02·10⁻⁵ (50) | 3.3·10⁻⁶, 4.62, 153 | 0.0365 | 0.00141 |
|  | Compiler defaults | OR, 12.89, 1, 28 | MAD, 0.1414 | none | 0.0142 (38) | 0.00117, 1.54, 79 | none | 0.097 |
| Iris, K = 10, Cauchy | Base | mutual, 7.04, 5, 0 | mean edge, 0.3645 | 0.1421 | 0.00669 (50) | 5.49·10⁻⁴, 0.568, 76 | 0.0116 | 0.0128 |
|  | OR filter | OR, 13.27, 1, 0 | mean edge, 0.4754 | 0.0754 | 0.00584 (50) | 4.8·10⁻⁴, 0.48, 76 | 0.0303 | 0.0145 |
|  | No repair | mutual, 6.97, 0, 0 | mean edge, 0.3602 | 0.1434 | 0.0621 (38) | 0.0051, 0.57, 52 | none | none |
|  | MAD bandwidth | mutual, 7.04, 5, 0 | MAD, 0.09535 | 0.1421 | 4.78·10⁻⁴ (50) | 3.93·10⁻⁵, 0.12, 88 | 9.03·10⁻⁴ | 6.85·10⁻⁴ |
|  | Scale before repair | mutual, 7.04, 5, 0 | mean edge, 0.3602 | 0.1421 | 0.00653 (50) | 5.37·10⁻⁴, 0.565, 76 | 0.0115 | 0.0104 |
|  | No gauge | mutual, 7.04, 5, 0 | mean edge, 0.3645 | none | 0.0471 (50) | 0.00387, 4, 76 | 0.0714 | 0.0707 |
|  | q = 5 | mutual, 7.04, 5, 0 | mean edge, 0.3645 | 0.1421 | 0.00669 (50) | 9.33·10⁻⁴, 0.822, 74 | 0.022 | none |
|  | q = 40 | mutual, 7.04, 5, 0 | mean edge, 0.3645 | 0.1421 | 0.00669 (50) | 4.5·10⁻⁴, 0.485, 76 | 0.00771 | 0.00702 |
|  | Compiler defaults | OR, 13.27, 1, 0 | MAD, 0.09535 | none | 0.00337 (50) | 2.77·10⁻⁴, 1.05, 90 | 0.0196 | 0.0113, 0.165 |
| Toy, K = 10, Gaussian | MAD bandwidth | mutual, 7.55, 12, 581 | MAD, 0.05568 | 0.1325 | 3.47·10⁻⁷ (923) | 2.85·10⁻⁸, 0.188, 170 | 1.55·10⁻⁶ | 2.76·10⁻⁵ |
|  | No gauge | mutual, 7.91, 12, 0 | mean edge, 0.1622 | none | 0.00389 (53) | 3.19·10⁻⁴, 4.4, 104 | 0.189 | 0.228 |
|  | Compiler defaults | OR, 9.25, 0, 2053 | MAD, 0.05568 | none | 2.62·10⁻⁶ (930) | 2.15·10⁻⁷, 1.42, 170 | 1.41·10⁻⁵ | 1.73·10⁻⁴ |
| Landsat, K = 5, Gaussian | MAD bandwidth | mutual, 2.79, 983, 58 | MAD, 6.732 | 0.3579 | 2.05·10⁻¹⁰ (393) | 1.68·10⁻¹¹, 0.0408, 233 | 7.69·10⁻¹⁰, 1.21·10⁻⁴, 0.00274 | 1.67·10⁻⁴ |
|  | No gauge | mutual, 2.81, 983, 0 | mean edge, 22.71 | none | 0.154 (393) | 0.0127, 1.93, 55 | 0.207 | none |
|  | Compiler defaults | OR, 4.92, 0, 421 | MAD, 6.732 | none | 7.69·10⁻⁷ (436) | 6.32·10⁻⁸, 0.152, 159 | 7.09·10⁻⁷, 4.15·10⁻⁴, 0.0179 | 5.74·10⁻⁴, 0.026 |
| Landsat, K = 10, Gaussian | MAD bandwidth | mutual, 5.25, 282, 202 | MAD, 7.762 | 0.1903 | 4.8·10⁻⁶ (437) | 3.94·10⁻⁷, 0.0736, 132 | 4.38·10⁻⁶, 6.52·10⁻⁴, 0.00873 | 0.00165 |
|  | No gauge | mutual, 5.32, 282, 0 | mean edge, 23.84 | none | 0.326 (436) | 0.0267, 3.73, 54 | 0.527 | none |
|  | Compiler defaults | OR, 9.79, 0, 812 | MAD, 7.762 | none | 2.52·10⁻⁵ (440) | 2.07·10⁻⁶, 0.525, 135 | 2.54·10⁻⁵, 0.00366, 0.0747 | 0.00461 |
| BlattHierarchy, K = 5, Cauchy | Base | mutual, 3.62, 82, 0 | mean edge, 0.08313 | 0.2766 | 1.33·10⁻⁵ (600) | 1.1·10⁻⁶, 0.616, 144 | 1.11·10⁻⁵ | 9.22·10⁻⁶, 5.94·10⁻⁴, 0.0138 |
|  | OR filter | OR, 6.55, 20, 0 | mean edge, 0.1059 | 0.1526 | 1.2·10⁻⁵ (600) | 9.81·10⁻⁷, 0.51, 143 | 1.09·10⁻⁵ | 8.27·10⁻⁶, 4.88·10⁻⁴, 0.0218 |
|  | No repair | mutual, 3.48, 0, 0 | mean edge, 0.06391 | 0.2875 | 0.0388 (10) | 0.00319, 0.559, 57 | none | none |
|  | MAD bandwidth | mutual, 3.62, 82, 0 | MAD, 0.02741 | 0.2766 | 1.45·10⁻⁶ (600) | 1.19·10⁻⁷, 0.276, 159 | 1.33·10⁻⁶ | 1.06·10⁻⁶, 6.56·10⁻⁵, 0.00202 |
|  | Scale before repair | mutual, 3.62, 82, 0 | mean edge, 0.06391 | 0.2766 | 7.89·10⁻⁶ (600) | 6.48·10⁻⁷, 0.538, 148 | 6.9·10⁻⁶ | 6·10⁻⁶, 3.72·10⁻⁴, 0.0091 |
|  | No gauge | mutual, 3.62, 82, 0 | mean edge, 0.08313 | none | 4.83·10⁻⁵ (600) | 3.96·10⁻⁶, 2.23, 144 | 4.4·10⁻⁵ | 4.01·10⁻⁵, 0.00179, 0.05 |
|  | q = 5 | mutual, 3.62, 82, 0 | mean edge, 0.08313 | 0.2766 | 1.33·10⁻⁵ (600) | 1.86·10⁻⁶, 0.892, 142 | 1.81·10⁻⁵ | 7.74·10⁻⁴, 0.0239 |
|  | q = 40 | mutual, 3.62, 82, 0 | mean edge, 0.08313 | 0.2766 | 1.33·10⁻⁵ (600) | 8.99·10⁻⁷, 0.526, 144 | 1.1·10⁻⁵ | 8.75·10⁻⁶, 4.53·10⁻⁴, 0.0112 |
|  | Compiler defaults | OR, 6.55, 20, 0 | MAD, 0.02741 | none | 5.25·10⁻⁶ (600) | 4.31·10⁻⁷, 1.15, 160 | 4.84·10⁻⁶ | 3.34·10⁻⁶, 2.2·10⁻⁴, 0.0132 |

**The other 30 graphs** are the arms of iris at K = 5 and 10 under a Gaussian kernel, the toy and Landsat that use T_ps's bracket, unchanged by the floor's change and stated in §13.18's table. Their lenses take 48–209 levels. Per graph, in the harness's results: `span-lens.tsv`, `span-resolved.tsv`.

**The criteria.** The number needed is in brackets. "Holds by the rule" counts a position with no fall (strict), a position reading the target on Landsat's four rows, or a move between planted levels. "Not a loss" is the verdict written afterwards, below.

| Arm | 2. Seeds agree, of 63 (51) | 3. Landsat: passing on the four rows (9 each) | 4. Holds `auto` by the rule, of 63 (60) | Not a loss in the dataset's terms, of 63 | 5. Beats blind | 6. Longest list (4) |
|---|---|---|---|---|---|---|
| `chi up`, the primary | 52 | 12, 12, 12, 12 | 47 (strict 38, target 2, move 7) | 56 | Yes | 4 |
| `hot` | 52 | 12, 12, 12, 12 | 46 (strict 36, target 4, move 6) | 56 | – | 1 |
| `tfs` | – | 0, 0, 0, 0 | 43 (strict 37, target 0, move 6) | 56 | – | 1 |
| `chi band` | 52 | 12, 12, 12, 12 | 44 (strict 35, target 3, move 6) | 56 | Yes | 4 |
| `chi slice` | 52 | 4, 10, 12, 12 | 38 (strict 27, target 2, move 9) | 40 | Yes | 4 |
| `shelf up` | 41 | 0, 12, 0, 0 | 35 (strict 33, target 1, move 1) | 40 | Yes | 4 |
| `shelf band` | 41 | 0, 12, 0, 0 | 35 (strict 33, target 1, move 1) | 40 | Yes | 4 |
| `shelf slice` | 41 | 0, 12, 0, 0 | 37 (strict 35, target 1, move 1) | 40 | Yes | 4 |
| `null`, χ's length | – | 0, 12, 12, 12 | 40 (strict 38, target 1, move 1) | 44 | – | 4 |
| `null`, shelves' length | – | 0, 0, 0, 0 | 35 (strict 34, target 0, move 1) | 40 | – | 4 |
| Four blind bands, past the criteria | – | 0, 12, 12, 12 | 41 (strict 39, target 1, move 1) | 46 | – | 4 |

Criterion 1, the lens, is common to all and passes. So `chi up`, the primary, passes 1, 2, 3, 5 and 6 and fails 4, and `hot` passes 1, 2, 3 and 6 and fails 4. The shelf arms "beat blind" only because `null` fails Landsat, and they hold at most 2 more graphs than it does. χ's seed agreement clears its bar by one graph, and 5 of its 11 failures are at q = 40, where the low budget may leave the cold end uncoalesced. That wasn't checked at a higher budget. The modal list has 2 readings on 48 graphs.

**What `hot`'s falls are.** A loss here needs 3 or more seeds' passes, 0.05 of purity or ARI, or a class or stripe. By dataset:

| | Same | Gain | Move between planted levels | Loss |
|---|---|---|---|---|
| Iris, 27 graphs | 20 | 5 | | 2 |
| Toy, 9 | 7 | 2 | | |
| Landsat, 18 | 10 | 5 | | 3 |
| BlattHierarchy, 9 | 1 | | 6 | 2 |

- Of the rule's 17 falls, 5 are gains, 5 are no change in these terms, and 7 are the losses. The half-seed control flags 9 of those 17 graphs on `auto` itself.
- On the 30 graphs that use T_ps's bracket there are 2 losses, Landsat at K = 10 base and q = 5. Both are inside what `auto` shows against itself: purity 0.94 to 0.79 and 0.94 to 0.76 between its own first and last six seeds.
- The other 5 are on edge statistics. Landsat at K = 10 with no gauge: purity 0.94 to 0.88, passing 9 to 7. Iris under compiler defaults: K = 5 moves from S+merged at ARI 0.72 to S+species at 0.62, K = 10 falls 0.86 to 0.73, and both have no χ stage, so `hot` is the whole lens there. BlattHierarchy under MAD and compiler defaults are below.

**Landsat.** Cells are seeds passing of 12, the median count of big clusters (classes they hold), median purity and the share of nodes in them.

| Landsat graph | χ stages | Starts passing on 9 or more of 12, and their share of the lens | `auto` | `tfs` | `hot` |
|---|---|---|---|---|---|
| K = 5, MAD | 7.69·10⁻¹⁰, 1.21·10⁻⁴, 0.00274 | 7.43·10⁻⁴–0.00695, 9 of 78 | 0, 3 (3), 0.56, 70% | 0, 4 (3), 0.54, 65% | 12, 6 (5), 0.93, 28% |
| K = 5, compiler defaults | 7.09·10⁻⁷, 4.15·10⁻⁴, 0.0179 | 0.00445–0.0313, 8 of 53 | 0, 3 (2), 0.32, 84% | 0, 4 (3), 0.55, 67% | 12, 5 (5), 0.93, 25% |
| K = 10, MAD | 4.38·10⁻⁶, 6.52·10⁻⁴, 0.00873 | 0.00287–0.0152, 7 of 44 | 0, 3 (3), 0.57, 69% | 0, 4 (3), 0.54, 64% | 12, 5 (5), 0.93, 24% |
| K = 10, compiler defaults | 2.54·10⁻⁵, 0.00366, 0.0747 | 0.0203–0.108, 7 of 45 | 0, 2 (2), 0.32, 89% | 0, 4 (3), 0.55, 67% | 12, 5 (5), 0.94, 26% |

- The hottest stage sits inside the band of passing starts on all four, and that band is 12–16% of the lens's starts.
- χ's three stages read coarse to fine: purity 0.31–0.33 on 88–97% of the nodes, then 0.54–0.55 on 64–67%, then 0.93–0.94 on 24–28%.
- Four blind bands pass on 0, 12, 12, 12, and on the last three they read better than `hot`: 7 big clusters holding all six classes, purity 0.95, on 33–36% of the nodes. They fail K = 5 MAD because a near-floor J_first stretches that lens, so its top band starts at 1.8·10⁻⁴, below the classes. Over all 63 they aren't a loss on 46. They lose 7 of the toy's 9 graphs and 9 of Landsat's 18, all on the mean edge length, where the lens is narrow and a band's edge cuts the transition, and iris at K = 10 under compiler defaults.

**The toy.**

| Toy graph | `auto` | `tfs` and `hot` | Full lens | At the shelf |
|---|---|---|---|---|
| MAD | 1 stripe on 12, ARI 0.41 | 3 stripes on 12, ARI 0.69 | 2 stripes on 12, ARI 0.68 | 2 stripes on 12, ARI 0.68 |
| No gauge | 3 stripes on 7, ARI 0.69 | 3 stripes on 8, ARI 0.69 | 0 stripes on 12, ARI 0.00 | 2 stripes on 12, ARI 0.68 |
| Compiler defaults | 2 stripes on 9, ARI 0.59 | 3 stripes on 12, ARI 0.69 | 1 stripe on 11, ARI 0.67 | 1 stripe on 10, ARI 0.68 |

The stage reads what the shelf doesn't, and this is the lens's gain, not `hot`'s. The toy's no-gauge graph reads the same as today.

**BlattHierarchy.** Levels are those any position in the list reads at ARI ≥ 0.8: C coarse, M medium, F fine. Blind lists have the shelves' length on each graph.

| Graph | `auto` | `hot` | `chi up` | `shelf band` | Blind bands | `shelf slice` | Blind slices |
|---|---|---|---|---|---|---|---|
| Base | fine on 12, passing 12, ARI 0.98 | medium on 12, passing 12, ARI 1.00 | –M– | CMF | CMF | CMF | –MF |
| OR filter | fine on 12, passing 12, ARI 1.00 | medium on 12, passing 12, ARI 1.00 | –M– | CMF | CMF | CMF | –MF |
| No repair | fine on 12, passing 12, ARI 0.88 | fine on 12, passing 12, ARI 0.88 | ––F | ––F | ––F | ––F | ––F |
| MAD bandwidth | fine on 12, passing 12, ARI 0.99 | medium on 11, passing 3, ARI 0.73 | ––– | CMF | CMF | CMF | –MF |
| Scale before repair | fine on 12, passing 12, ARI 0.98 | medium on 12, passing 12, ARI 1.00 | –M– | CMF | CMF | CMF | –MF |
| No gauge | fine on 12, passing 12, ARI 0.98 | medium on 12, passing 12, ARI 1.00 | –M– | CMF | CMF | CMF | –MF |
| q = 5 | fine on 12, passing 12, ARI 0.99 | medium on 12, passing 12, ARI 1.00 | –M– | –MF | CMF | –MF | –MF |
| q = 40 | fine on 12, passing 12, ARI 0.98 | medium on 12, passing 12, ARI 1.00 | –M– | CMF | CMF | CMF | –MF |
| Compiler defaults | fine on 12, passing 12, ARI 1.00 | fine on 12, passing 3, ARI 0.79 | ––– | C–F | CMF | CMF | –MF |

- The lens moves six graphs from fine to medium, clean at ARI 1.00, because it now holds medium's long shelf. T_fs on it does the same.
- Under MAD and compiler defaults the reading is longest-lived per branch across a span of 2–3·10⁶. Checked against the planted blocks, within 5% both ways, every node under compiler defaults lies in one, on every seed, with 0–2 blocks at medium and the rest fine. Under MAD 1149–1150 of 1200 do, with 2–4 at medium, 7–15 fine and 2 clusters that match neither. ARI to any one level falls, and which branches stay whole varies by seed (between-seed ARI 0.77 under MAD, 1.00 on `auto`).
- Four blind bands read coarse, medium and fine at ARI 1.00 on 7 of the 9, in that order from cold to hot, including under MAD.

**Iris** mostly holds: S+merged on 12 of 12 on 23 of 27 graphs under `auto` and 22 under `hot`. The whole lens reads it at ARI 1.00 to the stage on 10 graphs where `hot` reads 0.86–0.98, since a window start can drop a few nodes.

**Recommendation: change no default on this pass.** `AutoBracket` and T_fs stay. The case for `hot` over T_fs comes from Landsat alone, and the rule's constants were set on these graphs' curves. Worth keeping, and the choices are the user's:
- *The lens as an option beside `auto`.* It passed its criterion cleanly, and its cost is known. As a default it would move BlattHierarchy's recipe graphs to medium and take on the seven losses.
- *A pass on data that fixed nothing,* over `hot`, χ's bands and blind bands, with the bar set from the rule's own noise and each dataset's terms written first. ISOLET is on disk, `datasets/prep/fetch_uci.py` fetches more, and the toy and BlattHierarchy have other generator seeds. The bands keep BlattHierarchy where `hot` loses it, and `hot` keeps 13 of the bands' 17 losses, so whether a single reading is the right shape at all is part of the question.
- *Stages located by the partition.* χ and S₂·N are summaries. Reading windows along the lens and comparing neighbours would find where the partition itself is stable. Not tested.
- *T_fs at a lens's edge,* from §13.19. On this lens it's rare, so the flag matters mainly on narrow ones.

**Limits.** This is exploration on one pass, and it can't validate a rule.
- Four datasets, 12 seeds at the low budget, one generator seed per synthetic dataset. Every constant was set on these graphs, and `hot`'s Landsat reading was known beforehand.
- The verdict in each dataset's terms, the half-seed control and every blind band came after the results. The control compares six seeds with six, so it overstates the rule's noise on twelve.
- Landsat's pass rewards a fine level. `hot` covers about a quarter of the nodes and fails the stricter test on every seed (6 big clusters on 1900 nodes). Its ARI under MAD is 0.11–0.14 against `auto`'s 0.29–0.30, though under compiler defaults it's the higher, 0.13–0.14 against 0.09. Between-seed ARI falls too, 0.96–0.99 to 0.91–0.95.
- The whole lens is no fallback for a graph with no stage. On recipe graphs it selects the root, since the lens credits it with the frozen span (Landsat: one big cluster, purity 0.24). All 8 graphs with no stage here are split below the floor or have no repair, so this hasn't been tested the other way.
- The bottom fails once, on BlattHierarchy at q = 40 (χ 0.95 against 0.08), and J_first needs `MinClusterSize`, so the lens depends on the reading's own unit.
- Not varied: the budget, distance, LMP, the floor, θ, generator seeds, the rungs.

**Built, 2026-11-04, on the user's call.** `SpcScheduleHelpers.SpanBracket`, `--temperatures span`, beside `auto`, which stays the default. No reading rule came with it. It gives the probe's lens exactly on all 63 graphs: the same ends and levels. Three things go past the probe, none changing those 63. Edges tied at a coupling merge at once, so the bottom doesn't hang on their order. A span past 240 levels keeps its ends and widens its rungs. The top takes the strongest node when the percentile falls to zero or under the bottom. At the REPL's default `MinClusterSize` of 1, which none of this swept, any split sets the bottom, down to a lone node's. It falls on 35 of 63, and the 63 take 55–240 levels, median 144, 8 of them at the cap, so the REPL warns.

Harness, curves, readings and scans: `side-session-notes/.../lineage-persistence/span-lens/`.
