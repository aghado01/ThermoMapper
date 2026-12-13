Analyzed ComplexityPriors.cs:L1-116
Analyzed bamrs-brief.md:L1-160
Ran list files in src/maths
Analyzed output.txt:L75-350
Analyzed MxPbf.cs:L1-120
Analyzed RankPosterior.cs:L1-120
Analyzed ConsistencyFactors.cs:L1-57
Analyzed CalibrationBridge.cs:L1-86
Analyzed CutSmc.cs:L1-120
Analyzed MatrixTPredictive.cs:L1-101
Analyzed ConformalBayes.cs:L1-120
Analyzed ChangepointPosterior.cs:L1-90
Analyzed EmpiricalBayesBandwidthPrior.cs:L1-90

A quick look through `src/maths` confirms you have *far* more than loose inspiration—almost every hard calibration problem in neo-SPC maps directly onto machinery you have already built and verified in regression, subspaces, conformal inference, and samplers.

Here are the six strongest bridges between what is already in `src/maths` and what neo-SPC needs:

---

### 1. `CutSmc` + `CalibrationBridge` $\longrightarrow$ Propagating Hot-Core Uncertainty Without Circularity
- **Existing code:** [CalibrationBridge.cs](file:///D:/aghado01/ThermoMapper/src/maths/regression/spline/bass/calibration/CalibrationBridge.cs), [CutSmc.cs](file:///D:/aghado01/ThermoMapper/src/maths/regression/spline/bass/calibration/CutSmc.cs)
- **The neo-SPC problem:** Hot Potts / SW yields uncertain geometry and candidate cores ([opus-hot-cores-geometry-synthesis.md](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L347-L349)). A **plug-in** core covariance drops finite-sample uncertainty (dangerous on small cores), while a **joint** Potts+mixture posterior lets parametric Gaussian shape assumptions feed backward and distort the nonparametric Potts geometry.
- **How it carries over:** That is literally a **cut posterior** $p_{\text{cut}}(e, \theta \mid X) = p_{\text{Potts}}(e \mid X)\,p(\theta \mid X, e)$, where $e_1, \dots, e_S$ are discrete outer draws (archived FK bond draws, seed runs, or core-graph realisations) whose structures cannot be linearly interpolated, and $\theta$ is the downstream mixture / refined-coupling parameter. `CalibrationBridge` tempers linearly between induced log-likelihoods $\ell_a(\theta) \to \ell_b(\theta)$ along a `CutSmcOrder.Tour` at fixed `TargetConditionalEss = 0.99`—giving uncertainty-propagated downstream calibration with zero parametric feedback into SPC.

### 2. `RankPosterior` $\longrightarrow$ Bayesian Soft Projectors & Mixed-Dimension Distance Without Picking $r$
- **Existing code:** [RankPosterior.cs](file:///D:/aghado01/ThermoMapper/src/maths/regression/subspaces/RankPosterior.cs#L92-L120)
- **The neo-SPC problem:** Replacing brittle integer rank selection $r_c$ and handling small-core Davis–Kahan uncertainty ([L353](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L353)).
- **How it carries over:** You don't even need an ad-hoc shrinkage formula $S_c$: given posterior covariance draws of a core (or per-draw SW bond-cluster subspaces), `RankPosterior` **already computes** $\bar{P}_c = \sum_s w_s P_s \in [0, I_p]$ across mixed per-draw ranks $k_s$:
  - $\operatorname{tr}\bar{P}_c = \mathbb{E}[k_s]$ is a continuous expected local dimension;
  - When a core is small and noisy, draws $P_s$ disperse on the Grassmannian so $\bar{P}_c$ **automatically contracts toward isotropy**, self-calibrating geometric confidence;
  - Lines [L103–L105](file:///D:/aghado01/ThermoMapper/src/maths/regression/subspaces/RankPosterior.cs#L103-L105) *already* decompose Ye–Lim projection distance into `rankTerms` ($|k_s - k^*|/2$) and `containment` ($\sum \sin^2\theta_i$)—the exact two readouts of your First Measurement.

### 3. `EmpiricalBayesBandwidthPrior` $\longrightarrow$ Intrinsic-Dimension-Adaptive Scales Without Estimating $d$
- **Existing code:** [EmpiricalBayesBandwidthPrior.cs](file:///D:/aghado01/ThermoMapper/src/maths/regression/bgp/EmpiricalBayesBandwidthPrior.cs#L7-L30)
- **The neo-SPC problem:** Abramson's $\beta = D/2$ inverted melt order ([L41](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L41)) because ambient $D$ disagrees with local intrinsic $d(x)$ when sheets, filaments, and volumes coexist.
- **How it carries over:** Tang–Wu–Cheng–Dunson's observable prior $p(t) \propto t^{-a_0}\exp(-b_0/\hat{v}_n(t))$ on $(\gamma_1 T_n^2, 1]$ pairs local kNN distance $T_n \sim n^{-1/d}$ with local kernel affinity $\hat{v}_n(t) \sim t^{d/2}$ so $t$ concentrates at the $d$-adaptive rate **without ever estimating $d$**. Running that observable per core or neighbourhood calibrates local bandwidths/floors across mixed dimensions automatically.

### 4. `ChangepointPosterior` + `MatrixTPredictive` + `MxPbf` $\longrightarrow$ Threshold-Free Junction & Erosion Calibration
- **Existing code:** [ChangepointPosterior.cs](file:///D:/aghado01/ThermoMapper/src/maths/regression/changepoint/ChangepointPosterior.cs#L28-L85), [MatrixTPredictive.cs](file:///D:/aghado01/ThermoMapper/src/maths/regression/gprior/MatrixTPredictive.cs), [MxPbf.cs](file:///D:/aghado01/ThermoMapper/src/maths/geometry/inference/MxPbf.cs)
- **The neo-SPC problem:** Deciding *where* along a cooling trajectory $T_0 > T_1 > \dots > T_L$ (`TrackedSamples`) a pure core hits a junction ridge, and testing 1-vs-2 splits in both low $p$ and $p \gg |c|$ without tuned $\chi^2$ cutoffs.
- **How it carries over:**
  - **Erosion changepoint:** Ordering the accreted shells $\Delta C_1, \dots, \Delta C_L$ from hot to cold turns "when did this lineage cross into a junction?" into an **exact 1D changepoint problem** ($L \approx 45$, so $O(L^2)$ is microseconds). Plugging collapsed NIW / `MatrixTPredictive` (or `PriorPencil`) segment log-evidences $\log D(a, b)$ into `ChangepointPosterior` gives exact posterior probabilities $P(\text{break at } T_\ell \mid X)$ for where to freeze each core's pure geometry.
  - **High-$p$ split Bayes factors:** When $|c| < p$ (e.g., ISOLET $p = 617$), [MxPbf.TwoSampleCovariance](file:///D:/aghado01/ThermoMapper/src/maths/geometry/inference/MxPbf.cs#L99-L100) + `TwoSampleMean` gives a calibrated two-sample log Bayes factor across a core's Fiedler cut using Gram-matrix dot products—no singular $p \times p$ inversions.

### 5. `ConformalBayes` + `ShiftWeights` $\longrightarrow$ Truncation-Corrected Core Sets & Calibrated Tangent Cones
- **Existing code:** [ConformalBayes.cs](file:///D:/aghado01/ThermoMapper/src/maths/regression/conformal/ConformalBayes.cs#L93-L104), [CovariateShiftPValues.cs](file:///D:/aghado01/ThermoMapper/src/maths/regression/conformal/CovariateShiftPValues.cs)
- **The neo-SPC problem:** Hot cores are density-truncated ([L350–L352](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L350-L352)), and classifying vertices into background ($-1$), single-core interior, or multi-cone contact zone needs a principled rule instead of an arbitrary Mahalanobis gap $\Delta$.
- **How it carries over:** Super-level-set truncation is **covariate shift** between core points and exterior points. Scoring candidate points against each pure core's `MatrixTPredictive` / PPCA posterior through `ConformalBayes` with density-ratio `ShiftWeights` yields a calibrated $1 - \alpha$ **set of compatible cores** $\mathcal{C}_{1-\alpha}(x) \subseteq \{1, \dots, K\}$:
  - $|\mathcal{C}_{1-\alpha}(x)| = 0 \implies$ background ($-1$),
  - $|\mathcal{C}_{1-\alpha}(x)| = 1 \implies$ pure lateral extrapolation,
  - $|\mathcal{C}_{1-\alpha}(x)| \ge 2 \implies$ calibrated **tangent-cone** vertex at a contact, controlled by miscoverage $\alpha$.

### 6. `Wham` + BAMRS Sampler Architecture $\longrightarrow$ Continuous-$T$ Observables & Dimension-Barrier Mixing
- **Existing code:** [Wham.cs](file:///D:/aghado01/ThermoMapper/src/maths/samplers/flathistogram/Wham.cs), [MulticanonicalRun.cs](file:///D:/aghado01/ThermoMapper/src/maths/samplers/flathistogram/MulticanonicalRun.cs), [bamrs-brief.md](file:///D:/aghado01/ThermoMapper/issues/regression/abmrs-bamrs/briefs-slices/bamrs-brief.md#L78-L85)
- **How it carries over:**
  - `Wham` came straight out of Potts/Ising physics: applying it across the SW $T$-stack interpolates $\langle n_{ij}\rangle_T$ and $\int \bar{\delta}\,d\ln T$ continuously between grid levels and gives free-energy differences $\Delta F(T)$ directly.
  - In the antichain RJMCMC ([opus-hot-cores-geometry-synthesis.md](file:///D:/aghado01/ThermoMapper/issues/spc/opus-hot-cores-geometry-synthesis.md#L259-L287)), birthing/splitting a $p$-dimensional component hits the exact same multi-parameter marginal barrier ($\Delta\nu \sim p r$) that BAMRS hits when birthing a knot slice. Your BAMRS pattern—collapsed conjugate marginals, `IComplexityPrior` cleanly separated from `ScheduledMove`, `MulticanonicalRun` / `ParallelTempering` over model size $k$, and qualification against a tiny **exact enumeration oracle** (e.g., all antichains of a 4-node lineage tree)—transfers almost verbatim.