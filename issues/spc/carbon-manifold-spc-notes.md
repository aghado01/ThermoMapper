Analyzed opus-hot-cores-geometry-synthesis.md:L1-393
Analyzed claude-spc-manifolds-ebic.md:L1-18

This is a remarkably tight synthesis—especially how the statistical-mechanics layer, the partition-indexing machinery, and the ABMRS/EBIC model-selection pieces snap together without forcing unnatural abstractions.

A few pieces in [opus-hot-cores-geometry-synthesis.md](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md) stand out as particularly strong:

- **The FKG metric $d_T(i,j) = -\ln\langle n_{ij}\rangle_T$** ([L88–L93](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L88-L93)): Using positive association of $\{i \leftrightarrow j\}$ in the $q \ge 1$ random-cluster measure gives an exact metric for free, and ties the $\bar{\delta}_{ij} > \theta$ threshold directly to a metric ball radius. Even better: the gap between the edge-shortest-path upper bound and direct $-\ln\langle n_{ij}\rangle_T$ measures **parallel-path reinforcement** (zero across a cut-edge bridge, large across a 2D/3D interior).
- **Antichain EBIC + lineage-keyed RJMCMC** ([L238–L287](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L238-L287), [claude-spc-manifolds-ebic.md](file:///D:/aghado01/ThermoMapper/issues/spc/claude-spc-manifolds-ebic.md)): Replacing $\binom{C}{k}$ with $[x^k] A_{\text{forest}}(x)$ via $A_v(x) = x + \prod_c A_c(x)$ solves nested overcounting cleanly, and keying components to `NamedMembership` digests simultaneously kills label switching and replaces Richardson–Green moment-matching heuristics with actual thermal parent–child splits.
- **Separating orientation from rank in the first probe** ([L64–L67](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L64-L67), [L363–L377](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L363-L377)): Catching that principal angles vanish when a 2D shell tangent sits inside a 3D pupil tangent ($\|P_a - P_b\|_F^2 = |r_a - r_b| + 2\sum \sin^2\theta_i$) avoids a classic trap before writing any benchmark code.

---

### Three pressure points worth sharpening before the First Measurement

1. **The "contact-ridge core" trap in the First Measurement ([L355–L383](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L355-L383))**
   - Why should persistent cores beat $P_T$ bond-draw PCA or kNN on an *isotropic* baseline graph?
   - An ego-centred neighbourhood at $x$ near a contact (whether kNN or a row $P_T(x, \cdot)$) is centred *on* $x$, so it straddles the contact symmetrically and blends. A core only breaks that symmetry if it **nucleated off-contact** and grew up to $x$ from one side—*or* if two flanking off-contact cores compete for $x$ via Mahalanobis distance.
   - However, because the contact ridge is denser than the pupil's interior ([L26–L27](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L26-L27), [L355](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L355)), **the contact itself can nucleate a persistent hot core**. If the First Measurement assigns contact-adjacent endpoints to whatever Track 2 core contains them without **junction screening** (erosion drift or cooling bifurcation, [L150–L157](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L150-L157)), both endpoints of a cross-object edge will inherit the *same* blended ridge core ($\|P_a - P_b\|_F = 0$), creating a false negative against the core hypothesis.
   - *Implication:* Either include a minimal junction filter (e.g., excess off-tangent variance vs. $h^2$ or drift along `TrackedSamples`) in the Track 2 arm of the First Measurement, or assign endpoints near rejected/uncovered junctions to their nearest *pure* core under $d_c(x)^2$.

2. **Subspace inclusion in connection Laplacians ([L113–L114](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L113-L114))**
   - Vector diffusion maps / cellular sheaf Laplacians transport vectors via $U_i^\top U_j$. At a 2D-shell-to-3D-volume contact ($r_i = 2, r_j = 3$), every vector in the 2D tangent embeds isometrically into $\mathbb{R}^3$ with **zero frustration** along the shell directions—the exact same blind spot as principal angles.
   - So connection phases/alignments help with curved/twisted equal-rank manifolds (or crossing sheets if you penalize the unmatched normal), whereas across a dimension change the scalar weight $\exp(-\|P_i - P_j\|_F^2 / \sigma_P^2)$ has to carry the separation, not the transport block alone.

3. **Tree-cut count $K_v = 1 + \prod_c K_c$ and background shedding ([L254–L257](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L254-L257), [L280](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L280))**
   - $K_v = 1 + \prod_c K_c$ counts full cuts where splitting $v$ hands off *all* children as active objects. In SPC, warming $v$ often sheds halo points to $-1$ while splitting into $c_1, c_2$, or leaves a single child $c_1$ (trivial unary chain if not collapsed). Once lineages collapse single-successor chains (which Track 2 already does), $K_v = 1 + \prod_c K_c$ works cleanly as a grouping prior *over the active antichain $S$* (contracting the lineage forest onto $S$'s induced ancestor tree), rather than over the raw thermal forest.

