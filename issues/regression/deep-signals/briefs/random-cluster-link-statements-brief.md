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

## Report (Lean chip, 2026-11-22)

All five statements are proved without `sorry`, each with a witness. No posing was false.

**Modules.** Four siblings of `RandomCluster.lean` sit in `lean/Lemmas/`, in namespace `Bifiltration`, and are imported by the `Lemmas` barrel:
- `RandomClusterOpening.lean` holds S28 and the pairing tools;
- `RandomClusterCut.lean` holds S29, S30 and the independence of two sides;
- `RandomClusterTemperature.lean` holds S31;
- `RandomClusterSymmetry.lean` holds S32.

They are written in the existing symbols: `Config`, `Conn`, `IsEdgeParameter`, `componentCount`, `edgeConstant`, `rcWeight`, `rcProb`, `pe` and `connCutGraph`.

**Checks.** Every closed result prints `[propext, Classical.choice, Quot.sound]`: 12 in Opening, 17 in Cut, 19 in Temperature (after the additions below) and 6 in Symmetry. The `Lemmas` stage builds lint-clean, and meta-CI passes, which rules out `sorry`, `axiom` and `Enthymemata` imports.

### Per statement

**S28 — `RandomClusterOpening.lean`.** Status: proved.
- **The opened configuration.** ω⁺ is `openPair ω x y = ω ⊔ fromEdgeSet {s(x, y)}`. "Without the pair" is `¬ ω.Adj x y`.
- **The cluster count.**
  - `componentCount_openPair_of_reachable` keeps the count.
  - `componentCount_openPair_of_not_reachable` gives k(ω⁺) + 1 = k(ω).
  - Both need only `[Finite V]`.
- **The weights.** `rcWeight_openPair_of_reachable` and `rcWeight_openPair_of_not_reachable` are the posed identities.
- **The conditional.** `condOpen_of_reachable` and `condOpen_of_not_reachable` state it as W(ω⁺)/(W(ω) + W(ω⁺)), equal to p or to ρ(p, q) (`linkValue`). They assume W(ω) > 0, since the conditional is undefined otherwise.
- **Also proved:** the reachability characterization after opening (`reachable_openPair_iff`).
- **Witness:** `condOpen_witness`, the empty configuration on `Fin 2`.

**S29 — `RandomClusterCut.lean`.** Status: proved.
- **Hypotheses.** The one-link hypothesis is `OneLink p S x y`: x ∈ S, y ∉ S, and p vanishes on every other crossing pair. p° is `zeroPair p x y`.
- **The bullets:**
  - `rcProb_adj_one_link`: the link is open with probability ρ.
  - `rcProb_inter_adj_one_link`: the link is independent of every event that does not depend on it. "Does not depend on it" is formalized as invariance under opening the pair, on configurations without it.
  - `rcProb_conn_same_side`: connection probabilities on one side, stated for i ∈ S ↔ i′ ∈ S, are those of p°.
  - `rcProb_conn_cross`: across the cut, P(i ↔ j) = P°(i ↔ x)·ρ·P°(y ↔ j).
- **The path corollary (`rcProb_conn_path`)** is formalized on `Fin (N + 1)` with the path 0 – 1 – ⋯ – n, n ≤ N, and arbitrary link values. Vertices beyond n are isolated. Any other labelling of a path reduces to this one by S32.
- **The remark.** Composing with `edwards_sokal_twopoint` turns each line into spin agreement at integer q. This is left as prose, since it is a one-line rewrite per statement.
- **Witnesses:**
  - `oneLink_fin_two` and `rcProb_adj_one_link_witness` agree with `rcProb_one_edge`.
  - `rcProb_conn_path_witness`: three links of value ρ(½, q) give ρ(½, q)³.

**S30 — `RandomClusterCut.lean`.** Status: proved.
- **The cut** is `cutPairs S`, the unordered pairs crossing S.
- **The upper bound.**
  - `rcProb_conn_le_cut` gives P(i ↔ j) ≤ 1 − ∏_cut (1 − p_e).
  - `rcProb_conn_le_exp` gives 1 − exp(−β·W), where W is `cutWeight J hJs S`, J is symmetric and β ≥ 0.
- **The lower bound.** `linkValue_le_rcProb_conn` holds for x ≠ y.
- **Sharpness**, on `Fin 2` with S = {0}:
  - `rcProb_conn_fin_two_one`: equality at q = 1.
  - `cut_bound_fails_fin_two`: strict failure for 0 < q < 1 and p > 0.
  - The lower bound's equality for one link at every q is `rcProb_conn_cross` with i = x and j = y.
- **A different route from the posed one,** and stronger: `rcProb_closedOn_ge` holds for every finite set of pairs, not just a cut. Instead of grouping by the restriction off the cut, the proof chains one pair at a time.
- **Witness:** `rcProb_conn_le_cut_witness`.

**S31 — `RandomClusterTemperature.lean`.** Status: proved, including the optional limits (added 2026-11-23).
- **The link value.** `linkValue_pe` gives ρ = `tempLink (βJ) q`.
- **Monotonicity and limits.** `tempLink_strictMonoOn` holds for J, q > 0. `tempLink_zero` and `tendsto_tempLink` give the values 0 and 1 at the ends.
- **Thresholds.** `tempLink_eq_iff` places ρ = θ at βJ = `linkThreshold q θ`, for βJ ≥ 0. The half-point is `tempLink_eq_half_iff`.
- **Two links (`two_links_iff`).** This needs q > 0, 0 < ε < ½ and J_a, J_b > 0. R(q, ε) is `contrastRatio`.
- **R itself.**
  - `one_lt_contrastRatio` gives R > 1.
  - `contrastRatio_strictAntiOn` gives R strictly decreasing on q > 0, for each fixed ε.
  - **The limits, added 2026-11-23.** `tendsto_contrastRatio_zero` gives R → ((1 − ε)/ε)² as q → 0⁺ and `tendsto_contrastRatio_atTop` gives R → 1 as q → ∞, both for 0 < ε < 1. `contrastRatio_limits_witness` instantiates them at ε = ¼, where the first limit is 9.
- **Check values (`contrastRatio_check`), as intervals:**
  - R(2, ¼) ∈ (3.80, 3.82); the true value is 3.809.
  - R(20, ¼) ∈ (2.01, 2.03); the true value is 2.018.
  - R(2, 1/10) ∈ (14.6, 14.7); the true value is 14.673.
- **The window.**
  - `cutGraph_window` drops the hypothesis that i and j lie inside S: the edge i–j appears and no edge leaves S, wherever i and j sit.
  - `cutGraph_window_nonempty_iff` and `window_half` give when the window is nonempty, and its θ = ½ form.
- **Witnesses:** `two_links_witness` (J_a = 4, J_b = 1, q = 2, ε = ¼) and `contrastRatio_strictAntiOn_witness`.
- **Added after review: the window's hypotheses hold together.** `cutGraph_window_witness` takes the path 0 –(4)– 1 –(1)– 2, S = {0, 1}, q = 2, θ = ½ and φ = `randomCluster 2`.
  - The cut weight is 1 (`cutWeight_window`), and the window is log 3/4 ≤ β < log 2.
  - At β = log 3/4 the cut graph has the edge 0–1 and no edge leaving S.
- **Added after review: dropping "i and j inside S" is harmless.** `window_empty_of_crossing` shows that for q ≥ 1 the window is empty when the pair itself crosses S.
  - Its coupling is one term of the cut weight, so W/J_in ≥ 1.
  - −log(1 − θ) = log(1 + θ/(1 − θ)) ≤ log(1 + qθ/(1 − θ)), so the window's upper end −log(1 − θ)/W lies below its lower end log(1 + qθ/(1 − θ))/J_in.

**S32 — `RandomClusterSymmetry.lean`.** Status: proved.
- **The action.** π acts on configurations by `permConfig π ω = ω.comap π⁻¹`, an isomorphism (`permConfigIso`). Invariance of p is `IsInvariant π p`.
- **The bullets.**
  - `rcProb_image`: an event and its image have equal probability, for any q.
  - `rcProb_conn_perm`: P(π i ↔ π j) = P(i ↔ j).
  - `connCutGraph_perm_adj` and `connCutGraph_perm_iso`: π is an automorphism of the cut graph for **β ≥ 0**. The restriction is a change from the posing: `IsRandomCluster` constrains φ only on edge parameters, so for β < 0 the cut graph is unconstrained.
- **The witness on `ZMod n` (`connCutGraph_translate`)** covers any symmetric, non-negative J with J(i + c, j + c) = J(i, j). It proves three things:
  - adjacency in every cut graph depends only on i − j;
  - every vertex has the same degree, stated with `ncard` of neighbour sets;
  - the clusters are translates, since reachability is invariant under translation.

  `ringCoupling` and `connCutGraph_translate_witness` instantiate it with the nearest-neighbour ring.

### What the generalized Swendsen–Wang brief asked for

That brief's first section asks for a specified prior over unlabeled groupings and for that prior's treatment of the number of groups. With the random-cluster measure as that prior, each statement answers part of it:
- **S28: the number of groups.** Merging two groups through one pair costs exactly a factor 1/q relative to an internal pair, so the opening probability is ρ(p, q) instead of p. This is the cluster-count weighting, made local.
- **S29: the co-membership C_ij it teaches** at a single weak link. C_ij factorizes into each side's internal co-membership times ρ, internal co-membership is untouched, and along a chain it decays geometrically.
- **S30: several links.** For q ≥ 1, the cut bounds cross-group co-membership with no dependence on q or on either side's interior.
- **S31: separating two links.** q sets the temperature contrast needed to tell two links apart, and the cut graph has an explicit window that isolates a group.
- **S32: constant couplings.** On a homogeneous lattice no place is singled out at any temperature, so localized groups need data-dependent couplings: the affinities q_e of that brief's §2.

### Methods

**Opening a pair: dimension and weight.**
- **The cluster count by dimension.** k(G) is the dimension of `edgeConstant G`, the functions constant along G's edges. Opening {x, y} intersects that subspace with the hyperplane H = {f : f(x) = f(y)}, the kernel of f ↦ f(x) − f(y).
  - **Joined case.** If x and y are joined, every edge-constant function already lies in H, so k is unchanged.
  - **Not joined.** H has dimension |V| − 1 by rank–nullity. The modular law gives dim(A ∩ H) ≥ dim A − 1. The indicator of x's cluster lies in A but not in H, so the drop is exactly one.
- **The weight.** It is a product over unordered pairs, and opening changes one factor, from 1 − p to p. With the cluster-count change this gives (1 − p)·W(ω⁺) = p·W(ω) when x and y are joined, and q·(1 − p)·W(ω⁺) = p·W(ω) when they are not.
- **Reachability after opening** follows by walk induction: u and v are joined in ω⁺ iff they are joined in ω, or one reaches x and the other y.

**Pairing configurations.** ω ↦ ω ⊔ {x, y} is a bijection from configurations without the pair onto those with it; the inverse removes the pair. So Σ_ω F(ω) = Σ_{ω ∌ xy} (F(ω) + F(ω⁺)), and every probability below is a sum over pairs (ω, ω⁺).

**The cut bound, q ≥ 1.**
- **One pair.** From S28, (1 − p)·W(ω⁺) ≤ p·W(ω) in both cases: equality when joined, and a factor 1/q ≤ 1 when not.
- **Chaining.** Summing over the pairs (ω, ω⁺) gives P(B ∩ {xy closed}) ≥ (1 − p)·P(B) for every event B that ignores the pair. Chaining this over a finite set F of pairs, with B = "all earlier pairs closed", gives P(F all closed) ≥ ∏_F (1 − p_e).
- **The bound.** A configuration with every cut pair closed has no open pair across S. Clusters then cannot leave S (`NoCross.mem_iff`), so Conn i j lies in the complement of "cut all closed".
- **In temperature.** With p = pe J β the product is ∏ e^{−βJ_e} = e^{−βW}.
- **The lower bound.** q·(1 − p)·W(ω⁺) ≥ p·W(ω) gives q·(1 − p)·P(open) ≥ p·P(closed), hence P(open) ≥ ρ.
- **Failure at q < 1.** The joined case is what breaks below q = 1, and `Fin 2` exhibits the failure.

**One link: the transfer to p°.**
- **Three transfer identities**, for every configuration ω without the pair:
  - W_p(ω) = (1 − p)·W°(ω);
  - W°(ω⁺) = 0;
  - q·W_p(ω⁺) = p·W°(ω).
- **Why the third holds.** If W°(ω) ≠ 0, every open pair of ω has a positive p°-parameter, so none crosses S, x and y lie in different clusters, and the not-joined case of S28 applies. If W°(ω) = 0, both sides vanish.
- **Summed.** q·M_p(A) = Σ_{ω ∌ xy} (q(1 − p)·1_A(ω) + p·1_A(ω⁺))·W°(ω), and q·Z_p = (q(1 − p) + p)·Z°. Each S29 bullet is a choice of A:
  - "the link is open" has 1_A(ω) = 0 and 1_A(ω⁺) = 1, which gives ρ;
  - an event that ignores the pair gives P(B ∩ open) = ρ·P(B);
  - a same-side connection is unchanged by opening on configurations with no crossing pair, which gives P_p = P°;
  - a cross connection has 1_A(ω) = 0 and 1_A(ω⁺) = 1[i ↔ x ∧ y ↔ j](ω), which gives ρ·P°(i ↔ x ∩ y ↔ j).

**Independence of two sides.** With no positive crossing parameter, every configuration of positive weight splits uniquely as a ⊔ b, with a inside S (a ≤ K_S) and b outside (b ≤ K_{Sᶜ}). The sum over configurations becomes a double sum over (a, b).
- **The side product rule, W(a ⊔ b)·W(⊥) = W(a)·W(b).**
  - **Pair factors.** a and b share no pair, so pair by pair f(a ⊔ b)·f(⊥) = f(a)·f(b).
  - **Clusters.** k(a ⊔ b) + |V| = k(a) + k(b) by the modular law. Here `edgeConstant (a ⊔ b)` = `edgeConstant a` ⊓ `edgeConstant b`, and the two subspaces sum to all functions, since f = f·1_{Sᶜ} + f·1_S.
- **Consequence.** Masses factor as M(A ∩ B)·W(⊥) = M_S(A)·M_T(B), so P(A ∩ B) = P(A)·P(B) for events read from one side each.
- **Reading connections from one side.** A walk in a ⊔ b that starts in S uses only edges of a.

**The path.** Induct on the length with the vertex set fixed. The cut is S = {0, …, n}. The (n + 1)-path with its last link zeroed is the n-path, and P°(n + 1 ↔ n + 1) = 1.

**Temperature.**
- **The link value.** p = 1 − e^{−x} gives ρ = (e^x − 1)/(e^x − 1 + q).
- **Thresholds.** For θ ∈ (0, 1), clearing denominators gives ρ ≤ θ ⟺ e^x ≤ 1 + qθ/(1 − θ). The two-link condition is then the consistency of a lower and an upper threshold on β, which reads J_a/J_b ≥ L(1 − ε)/L(ε) = R.
- **R decreases in q.** R(q) = log(1 + Aq)/log(1 + Bq) with A = (1 − ε)/ε > B = ε/(1 − ε).
  - The sign of R′ reduces to ψ(Bq) < ψ(Aq), where ψ(u) = (1 + u)·log(1 + u)/u.
  - ψ increases because ψ′(u) = (u − log(1 + u))/u² > 0, and Mathlib's strict-monotonicity-from-derivative lemmas close both steps.
- **The limits of R.** As q → 0⁺, log(1 + cq)/q → c is the derivative of u ↦ log(1 + cu) at 0, read as a right-hand slope. So R = (log(1 + Aq)/q)/(log(1 + Bq)/q) → A/B = ((1 − ε)/ε)², since B = 1/A. As q → ∞, log(1 + cq) = log q + log(c + 1/q), and log(c + 1/q) → log c stays bounded while log q → ∞. So log(1 + cq)/log q → 1 for each c > 0, and R → 1/1. Equal couplings are never separated at any q, and the contrast two links need falls from ((1 − ε)/ε)² towards 1 as the cluster weight grows.
- **Check values.** Each is an integer power comparison a^m < b^n, read through log.
- **The window.** It combines S30's lower bound, with βJ_in ≥ L(θ), and its cut bound, with 1 − e^{−βW} < θ.

**Symmetry.** ω ↦ ω.comap π⁻¹ is a graph isomorphism.
- It keeps the cluster count through `connectedComponentEquiv`.
- It permutes the non-diagonal pairs through `Sym2.map π` and keeps their parameters, so the weight is invariant.
- It is a bijection on configurations, so the probability sum reindexes.

Any event and its image therefore have equal probability. Isomorphisms preserve reachability, which gives the connection statement and, with J invariant, the cut-graph automorphism. On `ZMod n` translations are invariant permutations, and neighbour sets and clusters are their translates.
