# Random-cluster link statements: a Lean brief

Date: 2026-11-22. Status: **posed at the user's request on 2026-11-22** ("ok draft the lean statement briefs and send them to lean chip"). Drafted by the coordinating session. Siblings posed the same day: [hidden-state memory and lookahead statements](hidden-state-memory-statements-brief.md), which comes first, and [support-change recovery statements](support-change-recovery-statements-brief.md), which comes last. This brief is second.

## Why

The [generalized Swendsen–Wang brief](generalized-sw-audio-teacher-brief.md) asks in its first section for a specified prior over unlabeled groupings and for that prior's treatment of the number of groups. The random-cluster measure is the natural candidate. It is the prior behind SPC's co-membership. Its q = 2 spin form, an Ising prior with one constant coupling on the time–frequency lattice of on/off indicators, is what Murphy and Godsill use in chapter 14 of Carmi 2014. `Lemmas.RandomCluster` and `Lemmas.EdwardsSokal` already define the measure with a parameter per pair, prove the comparison inequality, and tie spin agreement to connection probability.

What is missing is what the prior says about a given weak place in a graph. Four exact facts would settle how to read it as a grouping prior:

- what a single link between two groups contributes;
- what several links between two groups can contribute at most;
- how the cluster weight q sets the temperature contrast needed to tell two links apart;
- what symmetry forces when couplings are constant.

The last is the exact form of a claim the coordinating session made about chapter 14: constant couplings on a homogeneous lattice single out no place at any temperature, so localized groups need couplings that depend on the data.

S28 is Grimmett's theorem. The rest are the coordinating session's derivations. Exhaustive enumeration on small graphs agreed with every formula below. Nothing here is formal beyond the two modules named. A statement found false as posed is a result: record the counterexample and the corrected form.

## Sources

- **The harness's rules:** [lean/README.md](../../../../lean/README.md).
- **The modules these statements extend.** Write in their symbols.
  - [lean/Lemmas/RandomCluster.lean](../../../../lean/Lemmas/RandomCluster.lean): `Config`, `Conn`, `IsEdgeParameter`, `componentCount`, `rcWeight`, `rcProb`, `rcProb_one_edge`, `comparison_inequality`, `pe`, `connCutGraph`.
  - [lean/Lemmas/EdwardsSokal.lean](../../../../lean/Lemmas/EdwardsSokal.lean): `edwards_sokal_twopoint`.
- **Grimmett 2006,** by chapter under `D:\aghado01\bibliotecha\codices\Grimmett2006\Chapters`:
  - Chapter 3, Theorem 3.1 with (3.3): the conditional probability of one edge given the rest. This is S28.
  - Chapter 3, §3.8, Theorem 3.89: the series and parallel laws, which lie behind S29's path formula. The conversion garbles the definitions of π and σ there, so S29 is posed from the measure's definition. By the coordinating session's derivation, the series law in odds y = p/(1 − p) is y = y₁·y₂/(y₁ + y₂ + q).
  - Theorem 3.21 is the existing `comparison_inequality`.
- **Carmi 2014,** `D:\aghado01\bibliotecha\codices\Carmi2014\carmi_ch14_structured_sparse_bayesian_modelling_for_audio_restoration.md`: (14.28)–(14.29), the Ising prior with coupling J and field K on four neighbours.

## The statements

Numbering continues from S27. Each is the coordinating session's posing. Sharpen hypotheses and conventions as Lean requires, and say what changed.

**Conventions.** V is finite, `p` satisfies `IsEdgeParameter p`, q > 0 is real, and probabilities are `rcProb hp q`. The **link value** of a parameter is ρ(p, q) = p/(p + q·(1 − p)).

**S28. Opening one pair** (Grimmett, Theorem 3.1(a), with a parameter per pair). Let x ≠ y, let ω be a configuration without the pair {x, y}, and let ω⁺ be ω with that pair added.
- `componentCount ω⁺` equals `componentCount ω` when x and y are joined in ω, and is one less otherwise.
- When they are joined, (1 − p x y)·`rcWeight` ω⁺ = p x y·`rcWeight` ω. Otherwise q·(1 − p x y)·`rcWeight` ω⁺ = p x y·`rcWeight` ω.
- So given the rest of the configuration, the pair is open with probability p x y in the first case and ρ(p x y, q) in the second.

**S29. One link between two sides.** Let S be a set of vertices with x ∈ S and y ∉ S, and let p i j = 0 for every i ∈ S and j ∉ S other than the pair (x, y). Write p° for p with that pair set to zero.
- The pair is open with probability ρ(p x y, q). This is `rcProb_one_edge` on any finite graph.
- The pair's state is independent of every event that does not depend on it.
- For i and i′ on the same side, the connection probability under p equals the one under p°. One link to another group leaves co-membership inside each group unchanged.
- For i ∈ S and j ∉ S, the connection probability of i and j under p is the product of three factors: the connection probability of i and x under p°, the link value ρ(p x y, q), and the connection probability of y and j under p°.
- *Corollary.* When the pairs with positive parameter form a path x_0, …, x_n, the connection probability of its two ends is the product of ρ(p_e, q) over its pairs. Co-membership along a single chain of links decays geometrically in the number of links, at every q and every temperature.
- *Remark.* At integer q, `edwards_sokal_twopoint` turns each line into a statement about spin agreement.

**S30. Several links: a bound by the cut.** Let q ≥ 1, let S be any set of vertices, i ∈ S and j ∉ S.
- The connection probability of i and j is at most 1 − Π (1 − p u v), the product over pairs with u ∈ S and v ∉ S. With p = `pe J β` and β ≥ 0 this is 1 − exp(−β·W), where W is the sum of J over those pairs. The bound holds for every S that separates i from j, so the smallest cut weight governs it. It is free of q and of everything inside the two sides.
- For x ≠ y, the connection probability of x and y is at least ρ(p x y, q).
- *Sharpness.* The first bound is an equality at q = 1 with one link. The second is an equality for one link at every q, by S29. On `Fin 2` with q < 1 and a positive parameter the first bound fails.
- *A route that checked by hand.* Group configurations by their restriction off the cut. Within a group, opening cut pairs multiplies the weight by at most the product of p/(1 − p) over the pairs opened, because the cluster count cannot rise and q ≥ 1. The second bullet follows from S28 by summing over configurations without the pair.

**S31. Temperature and the cluster weight.** With p = `pe J β`, the link value across a pair of coupling J > 0 is ρ = (e^(β·J) − 1)/(e^(β·J) − 1 + q).
- It increases strictly in β on β ≥ 0, from 0 towards 1, and equals θ ∈ (0, 1) exactly at β·J = log(1 + q·θ/(1 − θ)). The half-point is β·J = log(1 + q).
- *Two links.* For couplings J_a, J_b > 0 and 0 < ε < 1/2, some β ≥ 0 gives link a a value of at least 1 − ε and link b a value of at most ε if and only if J_a/J_b ≥ R(q, ε), with R(q, ε) = log(1 + q·(1 − ε)/ε)/log(1 + q·ε/(1 − ε)).
- R(q, ε) > 1, and R is strictly decreasing in q. If cheap, also R → ((1 − ε)/ε)² as q → 0 and R → 1 as q → ∞. So equal couplings are never separated, and a larger cluster weight narrows the contrast two links need. Check values: R(2, 1/4) ≈ 3.81, R(20, 1/4) ≈ 2.02, R(2, 1/10) ≈ 14.67.
- *A window on any graph,* from S30. Let q ≥ 1 and θ ∈ (0, 1). Let i and j be a pair with coupling J_in > 0, inside a set S whose cut has weight W > 0. For every β with log(1 + q·θ/(1 − θ))/J_in ≤ β < −log(1 − θ)/W, the graph `connCutGraph J φ β θ` has the edge i–j and no edge leaving S. That interval is nonempty exactly when W/J_in < −log(1 − θ)/log(1 + q·θ/(1 − θ)), which at θ = 1/2 reads W/J_in < log 2/log(1 + q). The true window can be wider, since both bounds ignore cooperation among links.

**S32. Symmetry.** Let π be a permutation of V with p (π i) (π j) = p i j for all i and j.
- The probability of an event equals the probability of its image under π. In particular the connection probability of π i and π j equals that of i and j.
- So when π preserves J, π is an automorphism of `connCutGraph J φ β θ` at every β and θ.
- *Witness.* On `ZMod n` with J depending only on i − j, adjacency in every cut graph depends only on i − j. Every vertex then has the same degree and the clusters are translates of one another.

## Scope and order

- **Order:** S28, S29, S30, S31, S32. S29 and S30 use S28. S31 uses both. S32 is independent. All five are required.
- **Placement.** Extend the two modules or add siblings that import them, in their namespace and symbols. Closed results sit where `RandomCluster.lean` sits, by the harness's promotion rule.
- **A witness for every statement** and `#print axioms` for every closed result. Read each hypothesis set for satisfiability and give an instance that meets it.
- **For a later brief:** the series law as a graph reduction that deletes a vertex of degree two, lower bounds that use cooperation among links, likelihood terms on the links (the affinities of the generalized Swendsen–Wang brief), and the dynamics.
- **Left alone:** `src/`, `tests/`, `docs/`, and the text of the generalized Swendsen–Wang brief. The report says which of that brief's requirements each statement meets.

## Done

- S28–S32 proved without `sorry`, each with its witness, or returned with a counterexample and the corrected form proved.
- A report appended to this brief: per statement, the module, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proofs concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

## Working rules

- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads.
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.
