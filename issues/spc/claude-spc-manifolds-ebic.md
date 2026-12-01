Yes, and it fits the core-seeded setting better than it fits ordinary GMM selection.

**Why it fits.** Ordinary BIC picks a number of components K. With core seeding, you pick a **subset**: k of the C candidate cores. That's the structure EBIC was built for (Chen & Chen 2008). When the model space is large and combinatorial, plain BIC over-selects, because many subsets of size k compete and the best of them fits noise. Your `EbicPrior` adds exactly the correction for that, the count law (1−γ)·log C(C,k) over k chosen from C candidates ([ComplexityPriors.cs:92](src/maths/regression/spline/bars/ComplexityPriors.cs:92)). Choosing which candidate knots enter a spline and choosing which candidate cores become components are the same selection problem.

How the pieces map:
- **Candidates C:** the core lineages from Track 2, not every cluster at every temperature. Clusters along one lineage are the same core seen at different temperatures, so counting them separately would inflate C.
- **k:** the number of cores kept as components.
- **Fit term:** the mixture log-likelihood after core-seeded EM, with a parameter count per component that depends on the component type: p + p(p+1)/2 for full covariance, much less for factor-analyser components of rank r.
- **γ:** the same three regimes as in the docs: 0 is BIC's uniform prior over subsets, 1 is flat in k, above 1 penalises.

**Caveats.**
- **BIC's justification is shakier for mixtures.** The Laplace approximation behind BIC assumes regular models; mixtures are not regular where components coincide or weights vanish. BIC for choosing K is still consistent in practice (Keribin 2000), but EBIC's sparse-regression guarantees don't carry over automatically. Treat γ as tuned by checks, not by theory.
- **Candidates aren't exchangeable.** Core lineages nest and overlap; EBIC's count assumes any subset is equally plausible a priori. A prior that rules out choosing both a parent and its child (as Track 2's overlap rule does) makes the count smaller than C(C,k). The right count is over valid antichains of the lineage tree, not all subsets.
- **Object-level choice is separate.** EBIC chooses components; merging components into objects (the Wasserstein-plus-adjacency step) is another decision, though the same logic applies there: choosing a partition of k components has its own model-space size (Bell numbers) and EBIC's idea extends to it.

**In the Bayesian version.** If the GMM becomes a Bayesian mixture with core-centred priors (or reversible-jump over which cores are included), `EbicPrior` plugs in directly through `IComplexityPrior` as the prior on k. That's the same role it plays in BARS, so the "corrections to the sources" carry over: keep the exact marginal where it's cheap, and keep C ≥ 2·k_max for γ > 1.

So it's directly relevant, with C counted as lineages and ideally as valid antichains of the lineage tree.