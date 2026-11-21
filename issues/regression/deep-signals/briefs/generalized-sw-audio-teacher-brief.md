# Can generalized Swendsen–Wang cuts teach a student which acoustic fragments belong together?

Research draft, 2026-11-21. The [four history-conditioned audio slices](history-conditioned-audio-brief.md) fix the measured cue, graph and prediction loss. This follow-up asks whether scoring a longer stretch of visible sound improves the teacher's posterior prediction, whether collective moves make that posterior practical to sample, and which errors a conformal or sequential check can detect. The proposed comparisons below await execution.

## 1. Settle the acoustic model by exact enumeration

Let \(I\) contain the visible mixture measurements and patch indices, \(Y\) the held-back signed band contrast, and \(W\) an **unlabeled partition of patches**. A block describes a candidate group of fragments. More than one block may come from one speaker. Where a patch is genuinely mixed, define an ambiguous observation or keep the atoms fine enough for the stated partition model. Use available history only for a causal teacher. Score \(Y\) after prediction; exclude its samples from feature extraction, graph construction, proposal fitting and inference on that example.

Start with the existing two-continuation witness. For a second fixture, include two ambiguous patches and a short possible backchannel so a split, merge and reassignment lead to distinguishable legal partitions. Specify the partition prior, including its treatment of the number of groups. Compare a pairwise compatibility target with a target that additionally scores how well a **single** contour explains the earlier slope, the dropout and the displacement of a visible harmonic over several blocks. Use the same recordings, target support, held-back response and scoring rule. Fix score weights using training data or the declared finite law. If claiming a likelihood, specify its noise law and normalization. If using an energy, call the normalized finite distribution a Gibbs target.

Enumerate each allowed partition once. For a predictive model \(p(Y\mid W,I)\), compute both

\[
C_{ij}=\sum_W p(W\mid I)\,\mathbf1\{i,j\text{ share a block in }W\},\qquad
\widehat y=\sum_W p(W\mid I)\,\mathbb E[Y\mid W,I].
\]

The first quantity supplies a label-invariant relation to teach. The second has an observable loss on recorded audio. In the symmetric signed case, posterior weight \(w\) on the positive continuation gives \(m(2w-1)\). Evaluate both the clean and misleading-history regimes from [the reliability slice](history-conditioned-audio/03-reliability-and-forgetting-brief.md). The decisive comparison is the change in paired predictive loss when the longer contour enters the target. Include an equal-energy swapped history and an erased cue. Better recovery of the synthetic partition and better prediction of the withheld audio are separately measurable outcomes.

## 2. Check the sampler against the enumerated posterior

Barbu and Zhu grow a connected chunk inside a current label by opening eligible edges with data-dependent probabilities \(q_e\). Reassigning the chunk to an occupied or available label permits regrouping, splitting and merging. The Metropolis–Hastings ratio contains the target ratio and the reverse-to-forward proposal ratio. Their boundary-cut cancellation simplifies the chunk-selection factor; the destination-label probabilities also enter. If the model explicitly samples curve parameters, include their proposal factors or integrate them out under the declared model. The [authors' paper, §§4.1–4.3 and Theorems 1–2](https://doi.org/10.1109/TPAMI.2005.161) and the [project's context-partition proposal](../../../spc/PBCT%20and%20SPC%20Synthesis.md) give the two starting points. A local Markdown conversion would provide line-level anchors for the exact chosen variant.

On the small fixture build the transition matrix \(P\). Check row normalization, reachability on the intended support and detailed balance \(\pi_i P_{ij}=\pi_j P_{ji}\) for every pair, including changes in group count. Accumulate the chain state after **every** iteration, including repeats after rejection. Compare its partition weights, co-memberships and predictions with enumeration. Auxiliary proposal chunks are disposable. Averaging only accepted jumps would also change the weights of states with different holding times.

At fixed target, compare single-patch moves, SWC with local ridge affinities, and SWC with heat-kernel proposal affinities. Keep enough proposal support to split mistaken joins. Compare error per unit time against enumeration, transitions between the competing continuations, and variation across independently started chains. Changing proposal diffusion time tests sampling efficiency. Changing the strength of the contour likelihood or the partition prior changes the statistical model. An optional SPC baseline can average full partition co-memberships across draws at a specified temperature; matching stationarity is meaningful only if both samplers actually target the same law.

## 3. Calibrate what can be observed

Fit on training conversations and freeze the scoring procedure, including masks, inference budget and the rule for random seeds. For one prespecified crossing in each calibration conversation, let \(\widehat y(I)\) and \(a(I)>0\) be a predictive location and scale supplied by enumeration or SWC. Calibrate the score \(|Y-\widehat y(I)|/a(I)\) using the existing group split-rank rule. A maximum over eligible crossings gives a different, simultaneous conversation-level event. Define eligibility from visible data; treat recordings from the same speaker as a group when speakers are the exchangeable unit. For prediction-inference randomness, freeze a common random mechanism or attach independent, identically distributed random marks to the exchangeable units.

Under exchangeability conditional on the fit, this yields finite-sample marginal coverage for the specified observable on a new unit. Compare prediction-set width at the same nominal coverage, paired squared loss and performance on the misleading-history control. Coverage can hold even for an inaccurate finite sampler if the scoring procedure treats units symmetrically. For posterior mass on a particular latent grouping, use the enumerated posterior to assess numerical error and a simulator with known grouping to assess model calibration under its generating law. Real audio alone can admit distinct latent partitions with identical observable predictions. [Conversation-band construction](conformal-audio/01-conversation-band-brief.md) · [Fong and Holmes, Conformal Bayesian Computation](https://arxiv.org/abs/2106.06137)

## 4. Give the two martingale questions different nulls

**Does predictive behavior change across conversations?** Use one frozen nonconformity score per conversation. Under an exchangeable stream, use randomized sequential ranks, fresh tie randomization and bets selected from past p-values with integral at most one. A test martingale starting at one crosses \(1/\delta\) with probability at most \(\delta\) under that null. Stable overconfidence can itself generate exchangeable scores. A change alarm can also have several causes, including changes in the acoustic regime or the deployed scoring algorithm. The [conversation-alarm brief](conformal-audio/05-conversation-alarm-brief.md), [scalar-stream probe report](conformal-audio/numerical-probes-brief.md) and [existing rank and Ville declarations](../../../../lean/Enthymemata/ConformalValidity.lean) supply the foundation.

**Does the teacher assign the right probability to a verifiable event?** Select a crossing with a visible, nonzero signed history cue \(R_t\), and define \(B_t=\mathbf1\{R_tY_t>0\}\) with ties counted as zero. Before revealing \(Y_t\), record the issued posterior predictive probability \(p_t\) of \(B_t=1\). Start with one crossing per conversation. The stronger null is \(\Pr(B_t=1\mid\mathcal F_t^-)=p_t\), where \(\mathcal F_t^-\) contains prior observations and jitters, the visible input, the issued forecast and its inference randomness. With a fresh independent \(U_t\sim\mathrm{Unif}(0,1)\), form

\[
V_t=
\begin{cases}
(1-p_t)U_t,& B_t=0,\\
1-p_t+p_t U_t,& B_t=1 .
\end{cases}
\]

Proposed proof obligation: derive conditional uniformity and hence the finite-prefix product law, including endpoint forecasts under the null. This supplies the premise for the existing Ville result with bets on past transformed values. The transform tests a forecast that is recorded before the outcome. This differs from ranking residuals under exchangeability. On an independent stream with actual agreement \(13/25\) and issued probability \(9/10\), the scores remain exchangeable, yet \(\Pr(V_t\le 1/10)=12/25\) instead of \(1/10\). This gives the probe a stable, overconfident control as well as an abrupt change control. A failure implicates the issued observable forecast; comparison with exact enumeration can then separate sampler error from model error on the fixture. [Randomized predictive transforms](https://arxiv.org/abs/1106.1638) · [Conformal test martingales](https://proceedings.mlr.press/v152/vovk21b.html)

The betting capital measures evidence against the chosen null. Turning it into posterior odds for a particular partition would require an explicit alternative, its likelihood and prior odds.

**Decision for a later commission.** First establish whether longer-range scoring improves observable prediction under exact enumeration. Next establish how much of that gain a finite SWC run retains at a fixed budget. Then compare the calibrated bands and the two alarms under their respective nulls. A student can train on those predictions and be scored against the recording even when the speaker partition is unobserved.

## Proposed Lean follow-up to the four crossing slices

Each question below can be settled on observable crossings before choosing a real-audio sampler. The numbers give a working order. Slices 6 and 7 can proceed independently once the masking and scoring law are fixed.

| Order | Question | Evidence the proof should deliver |
| --- | --- | --- |
| 5 | [Did the deployed strength help?](history-conditioned-audio/05-sequential-gain-brief.md) | A sequential test on the paired losses, with its conditional null and an admissible bet derived in the units of the contrast. |
| 6 | [Can we test the issued continuation probability?](history-conditioned-audio/06-continuation-forecast-brief.md) | A conditional binary forecast supplies the exact product law required by the existing Ville theorem. A stationary, overconfident forecast gives a distinguishing control. |
| 7 | [How often must the calibrated band admit both signs?](history-conditioned-audio/07-calibrated-crossing-resolution-brief.md) | Apply the conversation-band guarantee to the crossing. Derive a sharp two-sign probability of at least \(19/24\) in the weak-cue witness at 90% coverage. |
| 8 | [What does one more crossing tell us about the value of history?](history-conditioned-audio/08-posterior-history-value-brief.md) | Two explicit predictive updates agree on today's continuation probability yet assign different decision value to hearing one more crossing. |

For each slice, append the declarations, exact hypotheses, witness, build and axiom checks, and any doc changes owed to its brief. The [Lean harness](../../../../lean/README.md) gives the reporting and module conventions.
