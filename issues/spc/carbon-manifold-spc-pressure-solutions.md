Analyzed carbon-manifold-spc-notes.md:L1-28

Here are concrete fixes for each of the three pressure points, designed around what you already have in ThermoMapper.

---

### 1. Fixing the Contact-Ridge Core Trap (Junction Quarantine + Lateral Extrapolation + Tangent Cones)

There are two separate failure modes near a contact: **(a)** a ridge core forms *on* the contact and blends both manifolds, and **(b)** points literally in the $h$-neighbourhood of $A \cap B$ act as 2-hop ferromagnetic bridges ($i - x - j$) even if direct cross-edges $(i, j)$ are cut.

A three-part pipeline handles both—and already sharpens the **First Measurement**:

1. **Screen cores before trusting their covariance (watch out for $2\text{D} \times 2\text{D}$ in $\mathbb{R}^3$!)**
   - Subtlety in $p = 3$: a naive normal-floor check ($\lambda_{r+1} \lesssim h^2$) cannot tell a **crossing of two 2D sheets** apart from the **3D pupil**, because both have three large eigenvalues ($\lambda_1, \lambda_2, \lambda_3 \gg h^2$, apparent rank $3$).
   - Two checks separate them cleanly using [opus-hot-cores-geometry-synthesis.md](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L150-L166):
     - **Erosion rank/shape drift along `TrackedSamples`:** A crossing ridge has peak density $g_1 + g_2$ along the **1D intersection curve**, so at hottest birth $r(T_{\text{birth}}) = 1$ and cooling jumps $1 \to 3$. Inside the 3D pupil, $r = 3$ all the way to birth.
     - **Bisection rank collapse (your L165 Fiedler hypothesis as a test):** Bisect any apparent high-rank core $c \to c_1 \sqcup c_2$ (Fiedler cut or 2-plane EM). Splitting a 3D ball leaves two 3D hemispheres ($\lambda_3 \gg h^2$ on both); splitting a $2\text{D} \times 2\text{D}$ crossing or $2\text{D}+3\text{D}$ grazing core drops rank ($3 \to 2$, $\lambda_3 \to h^2$) on at least one half.
     - *(Bonus for point/grazing contacts in $d \ge 2$):* **Punctured accretion link** $\Delta C = C_{\text{cold}} \setminus C_{\text{hot}}$. Deleting an interior disk from a smooth $d \ge 2$ manifold leaves **1** connected annulus ($S^{d-1}$); deleting a grazing-contact core leaves **2** disconnected rings ($S^{d-1} \sqcup S^{d-1}$).
   - Cores that fail are either **quarantined** from donating geometry or replaced by their pure split halves.

2. **Assign tangents by lateral Mahalanobis extrapolation from pure cores, not ego-lookup**
   - Score every vertex $i$ against pure cores $c \in \mathcal{C}_{\text{pure}}$ via regularized Gaussian negative log-likelihood:
     $$d_c(i)^2 = (x_i - \mu_c)^\top (\Sigma_c + h^2 I)^{-1}(x_i - \mu_c) + \log\det(\Sigma_c + h^2 I).$$
   - Because $(\Sigma_{c_A} + h^2 I)$ is wide *along* sheet $A$ and thin ($h^2$) *orthogonal* to it, an off-ridge core $c_A$ extrapolates its clean tangent laterally right up to the contact on sheet $A$, while rejecting points across the contact on $B$ by $(x_\perp)^2 / h^2 \gg 1$.
   - **In the First Measurement:** Add this fourth readout column (*quarantined Track 2 + Mahalanobis attribution*) alongside raw Track 2 lookup—that directly tests whether off-contact nucleation breaks the symmetry that ego-balls (`kNN` and $P_T$ rows) cannot.

3. **Give truly ambiguous contact points a *tangent cone* (kill 2-hop short circuits)**
   - For a point $x$ literally on $A \cap B$, *both* $d_{c_A}(x)^2$ and $d_{c_B}(x)^2$ are small while $\|P_{c_A} - P_{c_B}\|_F^2 > \tau_P$. Geometrically, $T_x(A \cup B) = T_x A \cup T_x B$ is a **union** of subspaces, not one subspace.
   - If spin $s_x$ is a single scalar, $i - x - j$ glues $A$ to $B$ by transitivity. Two cheap ways to prevent that:
     - **Hold-out & soft readout:** Exclude multi-cone points ($d_{c_{(2)}}^2 - d_{c_{(1)}}^2 < \Delta$ with incompatible projectors) from the cold backbone sweep, then read out their soft Potts/EM memberships $m_x(c)$ afterward (giving $m_x(A) \approx 0.5, m_x(B) \approx 0.5$).
     - **Local vertex blow-up:** Split only multi-cone vertices $x$ into branch copies $(x, c_A)$ and $(x, c_B)$ wired by tangent compatibility. Away from contacts ($>95\%$ of vertices), the graph is unchanged; across the crossing, both manifolds keep full point density without short-circuiting.

---

### 2. Fixing the Subspace-Inclusion Blind Spot ($T \oplus T^\perp$ Dual Transport + Chord Factor)

Why did $U_i^\top U_j$ miss a 2D shell entering a 3D volume? Because $\operatorname{tr}(P_i P_j)$ only measures **tangent overlap**, throwing away **normal overlap** ($P_i^\perp = I_p - P_i$). Notice the exact identity:

$$\operatorname{tr}(P_i P_j) + \operatorname{tr}(P_i^\perp P_j^\perp) = p - \|P_i - P_j\|_F^2 = p - |r_i - r_j| - 2\sum_{k=1}^{\min(r_i, r_j)} \sin^2\theta_k.$$

That gives clean solutions at both compiler stages:

- **For scalar Potts couplings $J_{ij}$ (Layer 3):** Pair the projector kernel with a **chord-in-tangent** factor ($\hat{e}_{ij} = (x_j - x_i)/\|x_j - x_i\|$):
  $$w_{\text{geom}}(i, j) = \exp\!\left(-\frac{\|P_i - P_j\|_F^2}{2\sigma_P^2}\right) \cdot \exp\!\left(-\frac{\|(I - P_i)\hat{e}_{ij}\|^2 + \|(I - P_j)\hat{e}_{ij}\|^2}{2\sigma_{\text{chord}}^2}\right).$$
  Neither factor suffices alone, and together they cover all four contact geometries:
  - *Parallel close lids* ($P_i = P_j$, $r_i = r_j = 2$): $\|P_i - P_j\|_F = 0$, caught by $w_{\text{chord}}$ ($\hat{e}_{ij} \perp P_i$).
  - *Transverse crossing*: $\hat{e}_{ij}$ near the crease is caught by $2\sin^2\theta_k$ in $\|P_i - P_j\|_F^2$.
  - *2D shell tangential to 3D ball*: principal angles and $w_{\text{chord}}$ are zero, caught by $|r_i - r_j| = 1$ in $\|P_i - P_j\|_F^2$.

- **For operator / diffusion stages (`MagneticHeat` upgrade):**
  - Instead of transporting only $T$ via $P_i P_j$, run **dual-bundle diffusion** on $T \oplus T^\perp$ with symmetric edge blocks $W_{ij}^{\text{bi}} = w_{ij}(P_i P_j \oplus P_i^\perp P_j^\perp)$ in fixed dimension $2p$ (no basis choice $U_i$ needed, works for varying $r_i$, and still has non-trivial curvature holonomy along loops since $P_1 P_2 P_3 \neq P_1 P_3$). At a $2\text{D} \to 3\text{D}$ contact, $P_{\text{pupil}}^\perp = 0$, killing normal transport immediately.
  - Or, to keep `MagneticHeat` strictly complex-scalar ($U(1)$): use parallel-transported $U(1)$ phases on oriented $r = 2$ patches while damping edge moduli $|W_{ij}|$ by $w_{\text{geom}}(i, j)$.

---

### 3. Fixing Tree-Cut Counting, Non-Nested Conflicts, and Early Contact Fusion

Three small adjustments make the combinatorial priors in [opus-hot-cores-geometry-synthesis.md](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L238-L287) exact:

1. **Non-nested candidate conflicts ([L245](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L245)) via deletion–contraction**
   - An antichain is an independent set in the ancestor comparability graph. When `MembershipIndex` finds $m$ extra overlap conflicts outside strict tree nesting ($m$ is typically tiny, only at contact splits), deletion–contraction on one endpoint per extra edge reduces the **exact** weighted polynomial $A_G(x) = \sum_k W_k x^k$ to $O(2^m)$ evaluations of your $O(C)$ tree recursion $A_v(x) = w_v x + \prod_c A_c(x)$.

2. **Steiner/LCA contraction + $z$-graded object cuts**
   - Given active component antichain $S$, form the **induced LCA tree $T(S)$** (keep only $S$ and $\operatorname{LCA}(a, b)$ for $a, b \in S$, contracting degree-2 nodes). Every leaf is now in $S$, and $-1$ halo shedding vanishes.
   - Upgrade $K_v = 1 + \prod_c K_c$ to a **polynomial in object count $z$**:
     $$K_v(z) = z + \prod_{c \in \operatorname{ch}(v)} K_c(z), \qquad K_{\text{leaf}}(z) = z.$$
     Then $[z^m] K_{\text{root}}(z)$ is the exact number of cuts of $T(S)$ into $m$ objects—giving an EBIC penalty $(1 - \gamma_{\text{obj}})\log([z^m] K_{\text{root}}(z))$ on object count $m$ directly parallel to $(1 - \gamma)\log W_k$ on component count $k$.

3. **Build $T(S)$ from the *anisotropic* hierarchy, never the baseline cold tree**
   - Crucial topology catch: on the baseline isotropic graph, a dense lid–pupil contact melts *later* (fuses *hotter*) than a sparse lid flank merges with the rest of the lid ([L18–L27](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L18-L27)). That means in the *baseline* lineage tree, $\operatorname{LCA}(\text{lid}_{\text{inner}}, \text{pupil})$ sits *below* $\operatorname{LCA}(\text{lid}_{\text{inner}}, \text{lid}_{\text{outer}})$—so **no cut** of the baseline tree can assemble the whole lid without swallowing the pupil!
   - Solution: use the baseline tree only to define the candidate pool and antichain prior $A_v(x)$ for **hot cores** $S$; once $S$ has anisotropic geometry, define $T(S)$ for **objects** from either the **refined coarse-core Potts tree** ([L118](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L118)) or `EntropyMergeStrategy`'s **mutual-responsibility merge tree** ([L180](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L180), [L208](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L208)), where contact bridges are already broken.