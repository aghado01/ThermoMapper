# Readouts and checks the Lean statements license: an engine brief

Date: 2026-11-28. Status: **written at the user's request on 2026-11-28** ("Yes, write it"), after the Lean statements S46 to S135 closed. Drafted by the supervising session. **Not commissioned:** no slice starts until the user says who takes it.

## Why

The Lean work mostly certifies the sampler and the readout as they are. Where it reaches the code, it does three things.

- **It gives the peak readout a gate with a meaning.** The readout keeps a peak when its prominence is a chosen fraction of the range. The stability statements replace that fraction with twice the half-width of a posterior band, and say what then holds with stated probability.
- **It proves identities the code can be tested against.** They are ground truth from outside the estimator.
- **It exposes two places where the code falls short of what is proved** for the mathematics.

One change has already landed: the boundary policy, both ends cut by default (`48741076`).

## Sources

- **The statements,** by number, in `lean/Enthymemata/`: `PeakBarcodeStability.lean` (S78, S79, S80), `PeakCountGate.lean` and `PeakCountClosedEnds.lean` (S79d, S111), `PersistenceLandscape.lean` (S100), `BARS/GatedCountBound.lean` (S130), `BARS/Prominence.lean` and `PathPersistence.lean` (S67 to S74), `Spline/AffineInvariance.lean` (S90), `Spline/KnotInsertion.lean` (S95), `ReversibleJump/MeasurableConvergence.lean` (S114e), `ReversibleJump/Bottleneck.lean` and `PoincareVariance.lean` (S104, S106), `Spline/SchoenbergWhitney.lean`, `ClampedDesign.lean` and `FullMultiplicity.lean` (S124, S133), `ReversibleJump/UnitInfoMarginal.lean` and `UnitInfoDensity.lean` (S121, S134).
- **Their briefs and reports:** `issues/lean/`, the six statement briefs. The boundary policy and the user's decisions of 2026-11-24 are in [the free-knot statements brief](../lean/free-knot-spline-statements-brief.md), "Decided by the user".
- **An earlier probe of the rank rule:** [spline-space probes](spline-space-probes-brief.md), P1 and its first proposed primitive. E6 builds on it and does not repeat it.
- **The engine:** `src/maths/regression/spline/bars/` (`SplineExtrema`, `BarsEnsemble`, `BarsPosterior`, `SplineTarget`, `DmgkSchedule`), `src/maths/samplers/ensemble/`.

## What is proved, in the form the code will use

For two curves F and H that are continuous and piecewise polynomial on the window, as a spline draw with simple knots is, and within ε of each other everywhere on it, under either boundary reading:

- **Bars match** (S78). Their bars split into matched pairs, birth and death levels each within ε, and unmatched bars, each of length at most 2ε. A bar's birth is its peak's height and its death is the level at which the peak merges into higher ground or reaches a cut end.
- **Counts** (S79). Write N(F; g) for the number of bars of F of length at least g. For every g > 0, N(F; g + 2ε) ≤ N(H; g). For g > 2ε also N(H; g) ≤ N(F; g − 2ε). At a gate g ≤ 2ε the second inequality is false (S79d, S111): nothing bounds the number of small peaks from above.
- **With a relative gate** (S79b, S130): N(F; θ·range F + 2ε·(1 + θ)) ≤ N(H; θ·range H).
- **Landscapes** (S100). Every persistence landscape of F is within ε of H's, at every order and level. So is the mean landscape of any weighted set of curves that all lie within ε of H.
- **Confidence** (S80). If the posterior gives mass at least 1 − α to the curves within ε of a fixed reference, it gives at least that mass to each of the conclusions above with the reference as F.

What is proved is about **levels and counts**. No statement yet places a matched peak's location.

## The slices

**E1. Peaks with a posterior gate.** First.
- **(a) The distance between two draws.** `SplineExtrema.SupDistance`: the greatest |f − g| on the window for two splines of one degree. On each span of the merged knots the difference is one polynomial, so the candidates are the merged breaks and the interior roots of its derivative, which the existing enumeration already finds for one spline. Exact for cubics up to the root solve.
- **(b) The bars of a draw.** `SplineExtrema.PeakBars`: for each strict local maximum the boundary policy admits, its location, height, death level (none when it never dies) and prominence. It is the view behind `SignificantPeaks`, which becomes a filter on it.
- **(c) The reduction.** `PeakConfidence`, computed from a run's retained draws, outside the sampling loop:
  - *The reference:* a retained draw. By default the central one: from a seeded subset of candidates, the draw whose (1 − α)-quantile distance to the other draws is least. A caller may supply any spline instead.
  - *The band:* ε, the least half-width that holds at least 1 − α of the retained draws within it of the reference, with that share.
  - *The certain peaks:* the reference's bars longer than 2ε, each with location, height and death level. In every draw inside the band each has a partner whose height and death level are within ε.
  - *The count:* for a gate g > 2ε, the interval from N(ref; g + 2ε) to N(ref; g − 2ε). For 0 < g ≤ 2ε, the lower end only.
  - *The claim's size:* the share of draws in the band estimates a posterior probability. Report its Monte Carlo error from the effective sample size of the in-band indicator, with the existing diagnostics.
- **(d) What it leaves alone.** `SignificantPeaks`, λ, π, `PeakModes` and `PeakPosterior` stay as they are. This is a new reduction beside them. No consumer is wired to it in this brief.
- **(e) Locations.** A certain peak's location is the reference's, and is labelled so. See "Theory owed".
- **Checks.**
  - *(a) against a scan:* on a seeded sweep of spline pairs, `SupDistance` against the maximum over a fine grid, which it must reach or exceed, and against constructed pairs whose distance is known.
  - *The theorems as the oracle:* on seeded pairs of draws with ε their `SupDistance`, the bars from (b) must satisfy the count inequalities above at gates kept a stated margin away from every bar length. A violation beyond rounding is a defect in (a) or (b).
  - *End to end:* the two-bump fixture of `PeakCountTests` gives two certain peaks at α = 0.1; a flat response with noise gives none.
- **Decisions to record in the report,** with alternatives and what each costs: the reference rule and its candidate count; whether the band's share is measured on all draws or only on those not used to choose the reference.

**E2. Tests that pin the code to the proofs.** May run beside E1.
- *Critical points:* a cubic draw with K interior knots has at most K + 2 critical points inside its spans where it is not flat (S53, `critical_ncard_le_three`).
- *Affine invariance:* under y ↦ a·y + b with a > 0, the same peaks at the same locations, prominences multiplied by a, spans unchanged; under reversal of the window, the mirrored peaks (S72, S90). At a in {10⁻⁹, 10⁻³, 1, 10³, 10⁹}. This is E5's gate and is expected to fail before E5.
- *The gate under knot removal:* a configuration that passes the support gate passes it after any one knot is removed (S95), and holds at most (Σ wᵢ)/c − (degree + 1) knots (S114e).
- *The marginal:* where the model is the unit-information prior, its log marginal against the closed form, the quadratic form a = ‖y − Zβ̂‖² + bᵀG⁻¹b/(m + 1) with the factor (m + 1)^{−p/2} (S121, S134). Where the model's prior differs, say how and leave the test out.

**E3. The mean persistence landscape.** After E1.
- `PersistenceLandscape`: from a list of bars and a floor for the bar that never dies, the k-th landscape λ_k(t) = the k-th largest of max(0, min(birth − t, t − death)), on a grid of levels.
- The ensemble's mean landscape, with E1's ε as its stated distance from the reference's for the draws in the band.
- *Checks:* S100's witnesses (a second landscape that is not zero; one bar of length 2ε against none, differing by exactly ε); and on seeded pairs within ε, landscapes within ε at every sampled order and level.

**E4. A floor on a share's variance.** Independent. In `Maths.Samplers`.
- For a true-or-false series along one chain: the share μ̂, the rate Q̂ of steps that leave the event, the floor μ̂·(1 − μ̂)·(2·μ̂·(1 − μ̂)/Q̂ − 1) on the asymptotic variance, and the ceiling it puts on the effective sample size, n/(2·μ̂·(1 − μ̂)/Q̂ − 1).
- *Where it applies* (S106e): a stationary reversible kernel read at every step. BARS reports it for an untempered run whose step is one reversible block, and reports "not applicable" otherwise, never a number. A tempered scan and a step of several blocks are compositions, which S106 does not cover.
- It is an estimate, since μ̂ and Q̂ are estimated. Say so where it is reported.
- *Checks:* the two-state chain, where the floor is the variance itself (S106's witness); on seeded small reversible chains, the floor against the asymptotic variance from the chain's fundamental matrix.

**E5. Two corrections.** After E2.
- *Tolerances that do not scale.* `SplineExtrema` compares response-side quantities with fixed numbers (the leading-coefficient tests of the root solves at 10⁻¹², the pivot floor of the small linear solve). They become relative to the span's own scale. The window-side ones (a knot within 10⁻¹² of an end, a span shorter than that) are on the normalized window and stay. *Gate:* E2's affine-invariance test at every stated scale.
- *A citation.* `DmgkSchedule`'s docstring cites Green § 4.1; the schedule is in § 4.3.

**E6. The exact rank test, as a primitive.** Independent.
- `DesignRank`: one pass over the sorted distinct sites and the knots that says whether the design has full column rank, by matching one site to each support in order. A support is closed on the left where its first knots coincide to full multiplicity, as the first one's always do, and the last support is closed on the right. On failure it names the first support left without a site. Proved exact at every knot multiplicity (S124, S133).
- It is not wired into admission.
- *Checks:* against the numerical rank on seeded sweeps that include repeated knots up to full multiplicity, a site at the right end, and tied sites.
- *To report:* whether the mass gate at level 1, with weights at most 1 and distinct sites, ever admits a design the test refuses; and the tied-site case, where the gate passes and the rank fails.

## Theory owed

To be posed to the Lean session if the user agrees; none blocks a slice.

- **Locations for E1.** That in every draw inside the band, the partner of a certain peak lies in the part of the window where the reference stays above that peak's height less 2ε, around the reference's peak.
- **The mass gate and rank.** With weights at most 1 and distinct sites, the gate at level 1 gives every block of consecutive basis functions at least as many sites in the union of their supports as functions, since the basis sums to one. For supports that are intervals in order, that is the matching. The earlier probe found no singular design admitted; this would be why.
- **Rank under knot removal.** A full-rank design stays full rank when a knot is removed, by knot insertion read backwards. Needed only if the support rule changes.

## Left to the user

- **Whether admission moves from the mass rule to the matching rule.** The earlier probe measured that the mass gate refuses 78% of the full-rank designs with more sites than functions. E6 builds the test; changing the rule changes the sampler's support and is its own decision.
- **Which consumer reads E1 first,** once it is built.

## Scope

- **Code in `src/`, tests in `tests/`, commits by pathspec** with informative messages and no co-author line. `docs/` stays as it is.
- **Engine first.** No consumer is wired to validate a slice. Validation is against the theorems, brute-force references and constructed cases.
- **Gates come first.** Before a statistical check's first reading, its size, seeds, tolerance and the rerun rule for a marginal failure go into the report.
- **Each numerical primitive gets a seeded random sweep** beside its chosen cases.
- **The test gate** is `scripts/test-select.ps1` at commit scope on every test project the change reaches, found by listing every project on disk, not from a hand list.
- **Order.** E1, with E2 beside it; then E5; then E3. E4 and E6 at any point.

## Done

- E1 to E6 built, each with its checks run against a pre-stated gate, or stopped with what it lacks.
- The decisions named in E1 recorded with their alternatives and trade-offs.
- A report appended here, one entry per slice, with an **In progress** entry kept current, and an **Exposition** section of self-contained segments in a methods paper's register, with no pointers into `docs/`.
- Each slice ends with a fresh-eyes review of its own output, fixed before it is reported.

## Report

### In progress

Written 2026-11-28. Nothing started.
