# Deep Teaching principles for an unsupervised audio model

Date: 2026-11-17. Status: **questions 1 and 2 proved in Lean; reports below**. The research direction and later questions remain proposals. Historical novelty remains unassessed.

## Purpose

Develop a native audio foundation model from human conversation, without human annotations and with efficient use of recordings. Investigate whether principles suggested by Voroninski's inverse-problem work and Helm.ai's public disclosures can connect three operations: learning a signal prior, recovering useful structure through that prior, and teaching a model from the recovered structure.

The research hypothesis is that appropriately chosen observable views and structural constraints can supply reliable training targets, including distributions when a point target is not identifiable. A useful result must explain which information the target retains, how errors enter it, and why learning from it helps the intended prediction task.

This develops the [approach brief](approach-brief.md). It leaves the generator architecture open. Speech-production physics can inform constraints and observation operators; a neural generator can supply the expressive prior. A full articulatory simulator is not a prerequisite established by this research.

## What the public evidence supports

### Voroninski and collaborators

The relevant local sources are in `D:/aghado01/codex-scientiae/supellex-private/gauntlet/voroninski`. Versioned directories contain the TeX sources. The following public links identify the results, including papers written during the Helm.ai period.

| Source | Established contribution | Use here and boundary |
| --- | --- | --- |
| [PhaseLift, 1109.4499](https://arxiv.org/abs/1109.4499) | Exact recovery modulo phase and noise stability for specified random intensity measurements via convex lifting. | Missing information in one observation can be recovered from a suitable collection. This does not establish the same result for a chosen audio window family. |
| [ShapeFit, 1506.01437](https://arxiv.org/abs/1506.01437) | Recovery of global locations from corrupted pairwise directions under stated geometric and graph assumptions. | Redundancy and consistency can support robust inference. Its location-recovery theorem is not an audio theorem. |
| [Global Guarantees, 1705.07576](https://arxiv.org/abs/1705.07576) | Landscape guarantees for inversion through specified random expansive generators; descent away from neighborhoods of two distinguished latent points. | A generator supplies a restricted signal class and coordinates for optimization. A generic claim of no troublesome stationary points would overstate the result. |
| [Provably Convergent Scheme, 1812.04176](https://arxiv.org/abs/1812.04176) | Algorithmic recovery to the noise level under random expansive-network assumptions. | Connects favorable geometry to an actual solver. Trained audio generators require their own hypotheses. |
| [Generative phase retrieval, 1807.04261](https://arxiv.org/abs/1807.04261), [2008.10579](https://arxiv.org/abs/2008.10579) | Landscape and algorithmic results with measurement complexity scaling with latent dimension, with depth and logarithmic factors. | Structural priors can change recovery complexity. The generator is supplied to the recovery problem. |
| [Deep Denoising / Rate-Optimal Denoising, 1805.08855](https://arxiv.org/abs/1805.08855) | Denoising guarantees for specified generator-based optimization and encoder–generator procedures. | Connects structural inference to feedforward estimation. It supplies no general guarantee for learning the generator from unlabeled speech. |

**Measurement efficiency and learning efficiency are separate claims.** A bound on measurements per reconstructed signal, given a generator, does not bound the number of recordings required to learn that generator. Likewise, population identifiability does not by itself give a stable estimator or a finite-sample learning rate.

### Public Helm.ai mechanisms

The four US grants examined belong to three families. They disclose concrete procedures, rather than a complete reproducible specification of the original Deep Teaching system. Each audio connection in this table is a research inference.

| Disclosure | Procedure described | Possible audio connection |
| --- | --- | --- |
| Camera-invariant 3D property formulation: [US12579725B1](https://patents.justia.com/patent/12579725), continuation [US12694601B1](https://patents.justia.com/patent/12694601) | Predict normalized geometric quantities and combine them with calibration. Improve training labels with tracks and physical measurements. Surrounding frames, including future frames, can denoise labels for a single-image predictor. | Give an offline teacher more observations and computation than the streaming student; explicitly handle known recording transformations. |
| Label image synthesis using generative AI: [US12205197B1](https://patents.google.com/patent/US12205197B1/en), claims 1 and 10 | Condition synthesis on segmentation labels and scene prompts, then use the image and conditioning labels as training data. | Generate variations with known target correspondence. The source of the initial structure and its validity on real audio remain separate questions. |
| Road surface detection and prediction: [US12643557B1](https://patents.google.com/patent/US12643557B1/en) | Train image-based road-condition prediction using physically sensed traction information. | Use an additional observable, possibly available only during training, to supply targets for a restricted-input predictor. |

Helm's [2020 announcement](https://helm.ai/post/deep-teaching) describes training without human annotation or simulation. Voroninski's [December 2025 account](https://helm.ai/post/factored-embodied-ai) describes perception learned from unlabeled video, a geometric interface to policy, and subsequent simulation in that representation space. These are company descriptions. The later simulation and synthesis components should not be substituted for a disclosed recipe for the original unsupervised method, and the company's performance claims are not consequences of the recovery theorems.

## Mathematical setup and information contracts

Let a waveform be x, a candidate generator be G_theta(z), and the known view operators be M_j. A frozen-generator recovery step has the schematic form

\[
\widehat z\in\operatorname*{argmin}_z\sum_j
\ell_j(M_j(G_\theta(z)),y_j),\qquad y_j=M_j(x)+e_j.
\]

Learning theta is an additional statistical problem. The target of that learning might be a waveform law, a conditional future law, or a useful function of either. Latent coordinates themselves are generally nonunique under changes of parameterization; every identification claim must name its equivalence relation.

The views may be deliberately constructed from a fully observed recording. Magnitude-only observations are one choice of learning objective, not a restriction imposed on every stage of the project. A negative result about separate population power laws does not imply impossibility when raw waveforms or paired temporal observations are retained.

Every candidate theorem must specify:

- **Training information:** raw records, paired view tuples, or separately labeled marginal laws; exact population information versus finite samples.
- **Deployment information:** the causal input U available to the student, distinguished from the richer offline observation V.
- **Target:** an observable Y, a recoverable functional, a conditional law, or a latent with a defined interpretation.
- **Model class:** source family, generator restrictions, stationarity or temporal dependence, positivity and signal-amplitude bounds.
- **Allowed transformations:** which changes preserve the target, change it by a known rule, or remove useful information. Speaker identity, prosody and loudness are not universally disposable nuisance variables.
- **Sampling unit:** independent recordings or an explicitly justified dependence model. Multiple windows from one recording do not automatically supply independent examples.

An offline teacher T(V) may produce a point estimate, distribution, or set. Under squared loss, an unrestricted population student trained on T learns E[T|U]. It predicts E[Y|U] only when the appropriate conditional-bias condition holds. A teacher using future observations cannot transfer their realized unpredictable content to a causal student. These conditional-expectation facts are standard tools; the research concerns when the proposed inference procedure satisfies the needed conditions.

The direct predictor of a held-back observable is an essential comparator: its target is already available without human labels. A structural teacher must justify its additional assumptions through reduced estimation error, useful constraints, or a demonstrated learning-efficiency advantage.

## Existing mathematical boundary

These summaries were checked against the current briefs and declaration names. Their verification status comes from the linked proof reports; this documentation pass did not rerun Lean.

| Existing result | Consequence for new work |
| --- | --- |
| [Measured stability](phaseless-audio/04-measured-stability-brief.md): quotient-error transfer from a positive measured lower gain; explicit cut, scaling and blind-window obstructions. | Prove a concrete gain or a target-specific substitute on a meaningful class. Repeating a residual triangle inequality is not a new slice. |
| [Paired model identification](phaseless-audio/05-paired-model-identification-brief.md): paired powers identify laws on a common compact sign quotient when they separate its points. | Establish separation for the chosen class, or determine the smaller target that remains identifiable. |
| [Unpaired model identification](phaseless-audio/06-unpaired-model-identification-brief.md): finite-dictionary support and marginal-incidence criteria, with physical Fourier witnesses. | Use the criteria to design measurements and quantify ambiguity on a specified source class. |
| [Context-tree memory](context-tree-memory-identifiability-brief.md): under stationary sign symmetry, positive block masses and a known memory bound, separate exact rectangular DC-power laws identify the binary source through depth three. At every greater depth there is a stationary collision, surviving full rectangular powers jointly within each width through D+1. One asymmetric taper distinguishes that constructed pair. | A pair-separating taper does not prove recovery of the whole class. A constructive completion theorem is the next identification question. |
| [Conformal audio](conformal-audio/README.md): observable coverage, ambiguity, transport, recorded risk and alarms have separate contracts. | Calibration can assess a specified observable target. It cannot resolve a measurement collision or supply unproved synthetic-to-real conditional-law agreement. |

The [phaseless sequence](phaseless-audio/README.md) locates the distinct contributions of Jaganathan–Eldar–Hassibi, Grohs–Rathmair and Tachella–Chen–Davies. In particular, model-set identification, probability-law identification and identification of a generator parameterization must remain separate.

## Proposed Lean questions, in dependency order

Questions 1 and 2 are now settled in the [completion report](deep-teaching/01-depth-four-completion-brief.md#result-and-proof-report--2026-11-17) and [prediction report](deep-teaching/02-predictive-ambiguity-brief.md#result-and-proof-report--2026-11-17). Questions 3–5 remain proposals; the final section gives concrete candidate statements.

### 1. Complete the first unresolved measurement boundary

**Question:** For every stationary, sign-symmetric binary source of memory at most four with positive length-five word masses, do the separate rectangular DC-power laws at widths one through five, augmented by the two four-site DC-power laws below, determine the transition kernel and its minimal context tree?

Use signs X_i in {-1,1}, zero-based positions in a length-five block, and unnormalized powers. Define

\[
Y_w=\left(\sum_{i=0}^{w-1}X_i\right)^2,\qquad
Z_S=\left(\sum_{i\in S}X_i\right)^2,
\qquad A=\{0,1,2,4\},\ B=\{0,1,3,4\},\ C=\{0,2,3,4\}.
\]

The proposed augmentation observes the laws of Z_A and Z_B separately. It needs no correspondence between their individual samples. The proposed sharpness statement is that **one extra four-site indicator taper on the same five sites cannot identify the entire class**, even if the original rectangular observations retain all frequency powers jointly within each width. This minimality claim is only within that taper class. Arbitrary real weights, extra windows or paired measurements are different experiments.

The commissioning proposal followed this algebraic route, now verified in the completion report:

1. Existing power-mean second differences recover r_1 through r_4, where r_k=E[X_0 X_k]. Width-four extreme power recovers q=E[X_0 X_1 X_2 X_3]; stationarity also supplies the shifted four-way moment.
2. Write q_S=E[product of X_i over i in S]. Each selected four-site law gives
   \[
   q_S=8\Pr(Z_S=16)-1-\sum_{i<j\in S}r_{j-i}.
   \]
3. The width-five extreme event gives
   \[
   16\Pr(Y_5=25)=1+4r_1+3r_2+2r_3+r_4+2q+q_A+q_B+q_C.
   \]
   Thus the two new laws recover the two remaining independent degrees of freedom. Sign symmetry removes odd moments; finite Walsh inversion recovers the length-five law, then positivity permits division to obtain transitions.
4. For necessity, examine the two-parameter family
   \[
   p_{a,b}(x)=2^{-5}\{1+a\chi_A(x)+b\chi_B(x)-(a+b)\chi_C(x)\},
   \qquad |a|+|b|+|a+b|<1,
   \]
   where chi_S is the product over S. Each character contains both endpoints, so proper contiguous marginals are fair and both length-four endpoint marginals agree. The report verifies a positive stochastic shift-and-append kernel with invariant uniform histories and this five-word law. Cyclic-shift invariance of the full rectangular Fourier-power vector cancels the zero-sum quartic perturbation. Any one four-site indicator taper retains at most one linear combination of a and b.

The [verified completion report](deep-teaching/01-depth-four-completion-brief.md#result-and-proof-report--2026-11-17) connects these steps to actual `framePower` observations and a stationary finite-state source construction. It records the formal hypotheses, all 35 public axiom checks, and the distinction between finite conditional reconstruction and identification under a memory bound.

**Why this matters:** it identifies an exact, modest change in an observation objective that makes previously invisible temporal structure learnable. It extends the existing depth cutoff to a constructive design decision. General depth D is a subsequent question; two tapers at depth four imply no uniform result for larger memory.

### 2. Determine the predictive cost of discarded structure

**Verified outcome:** the [prediction report](deep-teaching/02-predictive-ambiguity-brief.md#result-and-proof-report--2026-11-17) derives the actual family conditionals, their exact two-source minimax costs, a sharp supremal ambiguity cost of 1/8 on the fair-observation fiber, and the complete classification of its linear predictive functionals. Both added tapers remove the population ambiguity term throughout the positive depth-four class.

**Question:** What unavoidable next-symbol prediction error is imposed by training information that cannot distinguish the stationary sources above? Which predictive quantities can still be learned without identifying the full source?

For two indistinguishable sources with a shared history law pi and next-positive probabilities q_0(h), q_1(h), define Brier excess

\[
\mathcal E_i(a)=\sum_h\pi(h)(a(h)-q_i(h))^2.
\]

The standard two-point argument gives max_i E_i(a) at least one quarter of the squared L2(pi) distance between q_0 and q_1; the midpoint predictor attains the bound for that known two-source decision problem. The substantive task is to derive the exact separation from the stationary Fourier collision, characterize which predictive functionals escape it, and show how an admissible measurement augmentation changes the bound. Do not commission the abstract two-point inequality alone.

The learner in this statement receives only the specified population summaries, plus the declared deployment history. If it may inspect full ordered training recordings, the indistinguishability premise must be re-established or withdrawn.

**Why this matters:** it connects the observation objective to an actual prediction loss. A representation can be adequate for a target even when waveform or source identification fails; the target must be named.

### 3. Quantify stability on the completed class

**Question:** How accurately must the observable law summaries be estimated to control transition predictions or teacher targets?

Start with the class and measurement family settled in question 1. Specify the norm on histogram or moment error and assume a positive lower bound eta on history mass when dividing to form transition probabilities. Derive explicit conditioning constants, attainable bad cases, and their dependence on eta. Separate recovery of the block law from division into conditional laws. Determine whether a predictive target has better conditioning than full-law recovery.

The later neural-prior version must establish conditioning on the chosen generator range or target, and quantify model mismatch. A hypothesis asserting the desired inverse bound is not itself that result. Existing `MeasuredStability.residual_error` already handles transfer once a lower gain is available.

**Why this matters:** exact population identifiability can coexist with a teacher too unstable to be useful. This result gives tolerances for an eventual estimator or probe and a reason to compare measurement designs.

### 4. Transfer an offline teacher to a causal student

The [harmonic phase alignment brief](deep-teaching/harmonic-phase-alignment-brief.md) poses an acoustic instance. It asks when the observed fundamental places a two-harmonic teacher in the correct basin under noise and phase drift, and what a wrong half-period shift costs a causal student predicting a signed sample.

**Question:** When does inference with richer observations yield the correct conditional prediction from the student's restricted input?

Specify Y, U and V, with U measurable from V where a nested-information argument is used. An exact teacher T=E[Y|V] has E[T|U]=E[Y|U]. For an approximate teacher T=E[Y|V]+e, its unrestricted population squared-loss student differs from the Bayes predictor by E[e|U]. Approximation and finite-sample student errors are additional terms.

These identities are standard scaffolding. The research target is to connect the measurement and model errors from question 3 to the relevant conditional bias for a specified temporal source family. Include an explicit failure case: internally consistent inverse solutions may select a latent or source branch that biases causal predictions. If a target is not determined by observations, define a distribution or set target and its loss before asserting a transfer guarantee.

**Why this matters:** this is the precise mathematical connection suggested by the patent's richer training observations. An accurate offline reconstruction and a useful causal teaching target are distinct properties.

### 5. Establish a learning-efficiency claim

**Question:** Under what conditions does the structural teacher or representation reduce the number of independent recordings needed for a specified prediction accuracy?

Choose the same observable target and deployment input for the teacher-assisted and direct held-back-prediction estimators. Specify hypothesis classes, teacher training data, estimation procedures and dependence assumptions. Account for learning the prior itself, including any separate data it consumes. The desired bound separates target ambiguity, teacher bias, estimation variance and student approximation error; it must say where an improvement occurs and exhibit a regime in which it does not.

This follows the preceding questions rather than inheriting a sample-complexity claim from compressive recovery. A result about a finite source class can establish a mechanism worth generalizing. No result about arbitrary speech networks is presumed.

## Scope, sequencing and acceptance

The [evidence-for-memory-depth follow-up](deep-teaching/evidence-for-memory-depth-brief.md) separates pair discrimination, whole-tree recovery and prediction tolerance. For the specified all-depth pair, the taper-bit budget has matching necessary/sufficient order a⁻²log(1/δ), with span d+1 events. Paired adjacent powers recover a tree with sufficient independent-block budget ceil(16 ln(2^(d+1)/δ)/(π_min γ²)). The depth-four unpaired design uses six groups of n independent blocks and eight bounded summaries, with n ≥ ceil(ln(16/δ)/(2ε²)) per group. Its normalized-summary inversion has a proved conservative block-mass constant 385/16; conditional error also depends on a positive history-mass floor. The owning report supplies exact assumptions, declarations and verification. None of these budgets is a concentration guarantee for overlapping windows from one conversation.

Questions 1 and 2 now establish the depth-four design and its predictive consequence. The evidence follow-up supplies a conservative stability bound for question 3; its exact-norm target remains open. Question 4 connects an approximate teacher to deployment inputs. Question 5 addresses the ultimate data-efficiency claim. No conversation recording is needed to resolve these first mathematical questions.

For each later slice brief, require a concrete source class, actual observation operators, exact quantifiers, a useful positive statement and an obstruction or sharpness case where applicable. Standard factorization, conditional-expectation, linear-algebra and risk identities are supporting lemmas. The main deliverable must settle a project decision that those identities alone leave open.

Use the [Lean harness conventions](../../../../lean/README.md), scoped imports and the existing modules. Record hypotheses remaining as premises, declaration paths, axiom checks, and build results in the owning slice's report. Distinguish established literature, project-proved statements, candidate extensions and empirical assumptions. A formal proof establishes the stated result, not its historical novelty or its empirical applicability to speech.

Generator selection and engine implementation follow the resulting contracts. Borrowing a voice-network architecture and borrowing pretrained weights are different research choices; the latter must account for any transcript or other annotation supervision used in pretraining. Synthetic labels are exact relative to the chosen generator, while their relevance to real audio remains a model-validation question.

## Commissioning record

On 2026-11-17 the user authorized this Lean session to begin [depth-four measurement completion](deep-teaching/01-depth-four-completion-brief.md), followed by [predictive ambiguity and its repair](deep-teaching/02-predictive-ambiguity-brief.md). The owning slice briefs carry proof obligations and verification reports. Questions 3–5 have concrete, unproved statements in the final section, informed by those results.

## Preparation record

- Reviewed the public paper and patent material in the preceding research discussion; source links above preserve that evidence.
- Checked current reports for the phaseless slices and context-tree result, and located the corresponding Lean declarations. Reused established results instead of assigning them again. That preparation pass did not run Lean; the subsequent proof receipts are in the two owning slice reports.
- Read the existing approach and conformal sequence. This brief supplements their research direction without changing their reported outcomes.
- Investigation anchors are retained under `artifacts/doc-dive/deep-teaching-research/`; authored findings identify this coordinating session.

### Doc changes owed

After a proposed theorem is verified, update the approach's measurement and teacher claims with its precise source class, observation regime and stability assumptions. Keep this research brief's conjectures visibly separate from subsequent proof reports.

## Concrete follow-up statements from the depth-four slices

The following are candidate assignments for questions 3–5. The evidence-for-memory-depth follow-up now supplies the affine reconstruction and a conservative stability bound for question 3; its final verification receipt is recorded in that brief. The exact operator norm, teacher-transfer and learning-efficiency questions remain open.

**Question 3.** Use the eight real summaries \(m=(M_2,M_3,M_4,M_5,e_4,e_5,e_A,e_B)\), where \(e_4=\Pr(Y_4=16)\), \(e_5=\Pr(Y_5=25)\) and \(e_S=\Pr(Z_S=16)\). Construct the affine map from these summaries to \((r_1,r_2,r_3,r_4,q,q_A,q_B,q_C)\), followed by the signed Walsh map to the 32 word masses. Prove the exact operator norm from a declared weighted supremum norm on \(m\) to block-mass error, with an attained example when possible. On two valid recovered distributions whose four-word history masses are at least \(\eta>0\), test the conditional bound
\[
\|q-\widetilde q\|_\infty\leq
\frac{\|p-\widetilde p\|_\infty}{\eta}.
\]
The weights should account for powers up to 25 and probabilities up to 1. Determine which combinations of moment errors control the predictive target more tightly, and construct a small-history-mass family testing the dependence on \(\eta\).

**Question 4.** Let \(U=H\) be the signed causal history, \(Y\) the next-positive indicator, and \(V\) a specified richer offline observation containing \(U\). Build an approximate teacher from the source estimate of question 3 and quantify \(\|\mathbb E[T(V)-\mathbb E[Y\mid V]\mid H]\|_{L^2(\pi)}\) in terms of the measured-law errors and the declared model mismatch. Compare this with a teacher that selects one branch of the Fourier collision. Require an explicit branch-selection example attaining nonzero predictive bias. When the measurements leave both sources admissible, analyze the midpoint or a declared set of conditional probabilities under its stated loss. The completed population design removes the source ambiguity term; the finite-sample estimation and conditional-bias terms still need proofs.

**Question 5.** Begin with independent five-sign blocks from the two-parameter stationary family and the same next-sign target and length-four deployment history for both estimators. Write \(\theta=(a,b,-a-b)\). Estimate its three quartic moments from raw blocks and project onto the zero-sum plane. Compare its induced predictor with the explicit unpooled unbiased estimate
\[
\widehat q_{\rm unpooled}(h)=\tfrac12+
\frac8n\sum_{\ell=1}^n
\mathbf1\{H_\ell=h\}S_{\ell,4}.
\]
The candidate exact averaged excess risks before clipping are
\[
R_{\rm projected}=\frac{2-\|\theta\|_2^2}{4n},
\qquad
R_{\rm unpooled}=\frac{16-\|\theta\|_2^2}{4n}.
\]
Verify these identities, the effects of clipping, and the additional bias under a concrete departure from the zero-sum quartic family. This comparison uses a known structural class, so a learned prior must account for its own data. An unrestricted direct estimator receiving the same raw blocks can reproduce the projection procedure. Any efficiency claim must therefore identify the compared estimator or computational restriction. A separate variant should analyze estimation from the two tapered-power histograms and count their independent recording samples explicitly.
