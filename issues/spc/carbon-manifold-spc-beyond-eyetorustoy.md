Fair point—and stepping back from `EyeTorusToy` actually exposes four places where $p = 3$ surface-toy thinking was creeping in (both in my pressure-point notes and in a couple of spots in [opus-hot-cores-geometry-synthesis.md](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md)).

If neo-SPC is going to be a general method—handling $p = 32\text{–}600$ (spike sorting, Landsat, ISOLET), noisy blobs, filaments, varying noise across features, and $|c| < p$—each piece has to work without integer manifold dimensions, $3\text{D}$ topology tricks, or a known generator floor $h^2$.

Here is how those mechanisms generalize into regime-agnostic primitives:

### 1. Replace hard rank-$r$ projectors $P_c$ and known $h^2$ with **soft shrinkage operators** and **local 1-NN noise scales**
- **Toy trap:** Choosing an integer rank $r_c$ creates threshold cliffs when spectra decay continuously, and falsely chops up interior edges if forced onto a thick $10\text{D}$ blob; a global scalar $h^2$ assumes known, homoscedastic noise.
- **General tool:** Give each core $c$ a regularized **low-rank + diagonal (PPCA / Gavish–Donoho shrinkage)** covariance $\tilde{\Sigma}_c = V_c D_c V_c^\top + \Lambda_{0,c}$, where the baseline floor $\Lambda_{0,c}$ is estimated locally from 1-NN / shortest MutualKnn edge differences inside $c$ (the multivariate analogue of difference-based variance estimation in regression—zero generator hyperparameters).
- Replace hard $P_c$ everywhere with the **soft signal operator**
  $$S_c = \Sigma_c (\Sigma_c + \Lambda_{0,c})^{-1} \in [0, I_p].$$
  - Along clean manifold tangents ($\lambda_k \gg \lambda_0$), eigenvalues of $S_c \to 1$; along noise ($\lambda_k \ll \lambda_0$), $\to 0$; in gradual spectral tails, smooth in $(0, 1)$.
  - $\|S_a - S_b\|_F^2$ reduces continuously to $|r_a - r_b| + 2\sum\sin^2\theta_k$ in the sharp-manifold limit, **and** vanishes automatically ($S_c \approx I$) inside full-rank blobs so `w_chord` and `w_proj` become no-ops when the data aren't thin manifolds ("do no harm" contract).

### 2. Watch the $O(n p^2)$-per-draw trap in bond-draw PCA ([L97](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L97))
- **Toy trap:** Accumulating a $p \times p$ second-moment matrix per vertex per SW draw is trivial at $p = 3$ ($9$ floats) and fatal on ISOLET ($p = 617 \implies 3.8 \times 10^5$ floats $\times n \times$ draws $\times$ temperatures).
- **General tool:**
  - For **cores**, compute thin SVD directly on the $|c| \times p$ core matrix in $O(|c|^2 p)$ when $|c| < p$ (Woodbury gives Mahalanobis $d_c(x)^2$ and $\log\det \tilde{\Sigma}_c$ in $O(p k_c)$, never $O(p^3)$, and stays well-conditioned when $|c| \ll p$).
  - If you ever want per-node bond-draw PCA in high $p$, compute it **offline from archived FK bond partitions** via randomized/Woodbury sketch of rank $k_{\max} \ll p$ ($O(n p k_{\max})$ total at one chosen hot $T$, not inside the inner SW loop across the whole $T$-grid).

### 3. Replace topological/3D junction heuristics with **two pure likelihood tests**
- **Toy trap:** Punctured annuli ($S^{d-1}$) and $3\text{D}$ rank-collapse rules assume clean low-dimensional surfaces.
- **General tool:** Any pure core—whether a $600\text{D}$ speech phoneme cluster, a $7\text{D}$ Landsat crop blob, or a $2\text{D}$ curved patch—is locally well-described by one regularised elliptical/PPCA model that stays consistent as it cools by $\Delta T$:
  1. **Accretion out-of-sample surprise:** Fit $\mathcal{N}(\mu_{\text{hot}}, \tilde{\Sigma}_{\text{hot}})$ on $C_{\text{hot}}$ and score the mean predictive NLL of the newly accreted shell $\Delta C = C_{\text{cold}} \setminus C_{\text{hot}}$ (calibrated against $\chi^2$ / bootstrap within $C_{\text{hot}}$). Any bend, crossing, or touching-blob bridge spikes predictive surprise upon cooling.
  2. **1- vs. 2-component PPCA split ($\Delta\text{BIC}$ / ICL):** Seed a 2-component PPCA on $c$ from its Fiedler cut ([L165](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L165)). That single test detects merged Gaussian blobs in spike sorting, bridged classes in Landsat, *and* crossing/grazing manifolds in `EyeTorusToy` with one statistical rule.

### 4. Explicit "no-op / fallback" invariants across data regimes
A general method should behave predictably at the corners of its input space without retuning:
- **Well-separated isotropic blobs:** $S_c$ is uniform, Mahalanobis reduces to local scale adaptation, baseline and refined core digests match in `MembershipIndex` (fixed point in 1 pass).
- **Overlapping anisotropic blobs (spike sorting, multispectral classes):** $S_c \approx I$ on active coordinates, so admission/projector gates stand down while Mahalanobis couplings + core-seeded PPCA-EM + antichain EBIC do the work.
- **Touching/crossing thin structures (`EyeTorusToy`, trajectories, phase-space manifolds):** Low-rank $S_c$ activates automatically where $\lambda_k \ll \Lambda_{0,c}$, separating orientations, offsets, and rank changes.

Viewed that way, `EyeTorusToy` is just the unit test specifically designed to exercise that third corner while ISOLET, Landsat, and standard blob benchmarks guard the first two.