I just checked the inventory in [arboreal-bayes](file:///D:/aghado01/codex-scientiae/supellex-private/gauntlet/arboreal-bayes/inventory.jsonl)—there is a *direct mathematical isomorphism* between the Kontoyiannis–Papageorgiou **Bayesian Context Trees** papers in that collection and what you independently derived in [opus-hot-cores-geometry-synthesis.md](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L238-L300), plus deep structural links to **BCF** and **Twiggy CART**.

In fact, building your `arboreal-bayes` arm and building neo-SPC's core/object selector can share the **exact same core tree-inference primitive**. Here is how the pieces line up:

---

### 1. Bayesian Context Trees (`2007.14900`, `2106.03023`, `2202.02239`, `2211.02676`) Eliminate RJMCMC on Fixed Hierarchies

Compare your recursions in [opus-hot-cores-geometry-synthesis.md](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L242-L256) ($A_v(x) = w_v x + \prod_c A_c(x)$ and $K_v = 1 + \prod_c K_c$) with **Context Tree Weighting (CTW)** in Kontoyiannis et al. (`2007.14900v3`) and **BCT State-Space Mixtures** in Papageorgiou & Kontoyiannis (`2106.03023v3`):

$$P_{w,v} = (1 - \beta_v) P_{e,v}(X_v) + \beta_v \prod_{c \in \operatorname{ch}(v)} P_{w,c}.$$

CTW is literally your tree-cut recursion weighted by each node's **collapsed marginal evidence** $P_{e,v}(X_v) = \int p(X_v \mid \theta_v)\pi(\theta_v)\,d\theta_v$ (`MatrixTPredictive` / collapsed PPCA in neo-SPC; `CollapsedGPrior` / AR / Dirichlet in regression):

1. **Exact i.i.d. sampling instead of RJMCMC (`2202.02239v4`):**
   - Papageorgiou & Kontoyiannis prove that whenever child subsets partition parent subsets ($X_v = \bigsqcup_c X_c$) and leaf models factor, the **posterior over all tree cuts is an exact inhomogeneous branching process** with posterior stopping probability $\pi(v \text{ stops} \mid X) = (1 - \beta_v)P_{e,v}/P_{w,v}$.
   - On **`FrozenPartitionTree`**, $X_v = \bigsqcup_c X_c$ holds automatically.
   - On **`ThermalLineage`**, warming sheds halo points $\Delta X_v = X_v \setminus \bigsqcup_c X_c$ into $-1$. Attach $\Delta X_v$ as a **terminal halo leaf** under $v$ scored by the background density $p_{\text{bg}}(\Delta X_v)$: now $X_v$ partitions disjointly at every split!
   - **What that buys:** Exact model evidence $P_{w,\text{root}}$, exact MAP cut (and top-$k$ cuts via $k$-BCT), exact per-lineage inclusion probabilities, and **exact i.i.d. posterior draws in $O(C)$ with zero MCMC**.
   - **With global EBIC $W_k^{-\gamma}$:** Because $W_k^{-\gamma}$ couples branches through total leaf count $k$, promote $P_{w,v}$ to a length-$|\text{leaves}(v)|$ log-evidence table $L_v[1..\text{size}(v)]$ combined via tree-knapsack convolution. By the tree-convolution bound, the *entire* bottom-up pass costs $O(C^2)$ exact arithmetic; then sample $k \sim P(k \mid X)$ at the root and back-sample top-down (identical in spirit to your [ChangepointPosterior.cs](file:///D:/aghado01/ThermoMapper/src/maths/regression/changepoint/ChangepointPosterior.cs)).
   - **Inside a soft-allocation mixture:** Even when point allocations $z_i$ move across overlapping Gaussian tails, *conditioning on $z$* in a Gibbs scan restores disjoint leaf sets—so the BCT / $O(C^2)$ pass becomes an **exact collapsed block-Gibbs update over exponentially many tree cuts in one step**.

2. **Your "speculative" MDL remark ([L297–L300](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L297-L300)) is already a theorem (`2211.02676v4`):**
   - Kontoyiannis (`2211.02676v4`) proves that the BCT prior predictive on a prefix tree (`FrozenPartitionTree`!) achieves Rissanen's MDL bound pointwise and minimax non-asymptotically while matching BIC asymptotically.

---

### 2. Ronen–Yu (`2210.09352`) + Kim & Ročková (`2306.00126`) + XBART (`2002.03375`): Why Myopic Tree Moves Stall at Junctions

- Ronen et al. (`2210.09352v1`) and Kim & Ročková (`2306.00126v1`) prove that single-node grow/prune MCMC has **exponential mixing time** whenever a signal is non-monotone across one split (e.g., an XOR / crossing junction where splitting once looks flat until a second split separates the branches).
- That directly warns against 1-level split/merge RJMCMC ([L268–L270](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L268-L270)) when an intermediate thermal node is a blended contact core.
- Both cures from `arboreal-bayes` apply directly:
  - **Twiggy moves (`2306.00126v1`):** Attach/detach multi-generation twigs of the lineage tree at once (or let the exact BCT block pass above jump across arbitrary depths in one step).
  - **XBART warm-start (`2002.03375v4`):** SPC's hot-to-cold sweep plays the exact role of XBART's fast recursive sweep seeding downstream Bayesian refinement.

---

### 3. Bayesian Causal Forests (`1706.09523v3`) $\longrightarrow$ Deconfounding Density ("Propensity") from Geometry ("Contrast")

Hahn, Murray & Carvalho's **BCF** insight goes well beyond treatment effects—it solves **Regularization-Induced Confounding (RIC)** whenever a structural contrast $z$ is confounded with a strong baseline intensity $\pi(x)$:

$$y = \underbrace{\mu\big(x, \hat{\pi}(x)\big)}_{\text{baseline driven by density/propensity}} + \underbrace{\tau(x)\cdot z}_{\text{structural contrast shrunk to homogeneity}} + \varepsilon.$$

In neo-SPC, **local sampling density / baseline degree $\hat{\pi}(x)$ is the confounder**:
- **Density-matched lineage null ([L306](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L306)):** Dense contact ridges and inner tube walls persist longer simply because $\hat{\pi}(x)$ is high. Parameterizing lineage persistence / coupling calibration into a density-driven baseline $\mu(\hat{\pi})$ plus an excess structural contrast $\tau$ shrunk toward $0$ ("shrink to homogeneity") prevents dense ridges from masquerading as pure cores and keeps anisotropic couplings shrinking cleanly back to baseline SPC when geometry adds nothing.
- **SoftBART (`2310.13975v1`) & GP-BART (`2204.02112v4`):** SoftBART's smooth gating down tree paths is the supervised twin of Potts hierarchical memberships $m_i(c)$, and GP-BART's leaf-local kernels mirror core-local Mahalanobis/GP couplings inside terminal clusters.

---

### Architectural payoff: one shared `BctTree` primitive

When you build the `arboreal-bayes` engine, factoring out a generic **bottom-up tree-evidence & exact branching/knapsack sampler** (`INodeMarginal` + `BctWeighting` / `SizeGradedTreeDp`) gives you three things for the price of one:
1. Discrete **BCT** (`2007.14900`, `2202.02239`),
2. Continuous **BCT-SSM** mixtures (`2106.03023`) over your existing `CollapsedGPrior` / spline / AR leaf models, and
3. **Neo-SPC's exact antichain / tree-cut / MDL selector** over `ThermalLineage` and `FrozenPartitionTree`.