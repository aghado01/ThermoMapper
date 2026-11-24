# When does a weak fundamental put a harmonic phase teacher in the right basin?

**Proposed Lean slice.** An offline teacher has a full voiced block. The fundamental carries an unambiguous but noisy timing cue. A stronger second harmonic measures timing more precisely within each half-period, but admits two alignments. Can the teacher certify which alignment it is refining, beat the best fundamental-only timing estimate, and bound the resulting error in the label a causal student learns? The comparison uses the same signal class, noise bounds and angular loss for both estimators. [Deep Teaching transfer question](../deep-teaching-audio-research-brief.md#4-transfer-an-offline-teacher-to-a-causal-student)

## Observation and teacher

Use a real 24-sample periodic block with known fundamental frequency \(\omega=2\pi/24\) and known amplitudes \(a_1,a_2>0\). The unknown alignment is \(\phi\) modulo \(2\pi\). The second harmonic can depart from exact phase locking by an unknown \(\xi\), constant over this block, with \(|\xi|\le\Delta\). Synthesize
\[
x[n]=a_1\cos(\omega n+\phi)+a_2\cos(2\omega n+2\phi+\xi).
\]
Derive the following observations from the two signed complex bins using \(z_j=(2/24)\sum_n x[n]\exp(-ij\omega n)+e_j\), for \(j=1,2\):
\[
z_1=a_1e^{i\phi}+e_1,\qquad z_2=a_2e^{i(2\phi+\xi)}+e_2,\qquad |e_j|\le\sigma_j<a_j .
\]
The errors range over closed complex disks. Phase error is shortest circular distance in radians. Divide by \(\omega\) for timing error in samples. With clean bins, taking magnitudes alone erases \(\phi\). [Existing finite harmonic construction](../../../../../lean/Enthymemata/TimeFrequency/HaarHarmonics.lean)

The teacher reads \(c=\arg z_1\), \(\gamma=\arg z_2\) and uses fixed positive weights \(w_j\), for example \(a_j^2\). Its phase loss is
\[
F(t)=w_1[1-\cos(t-c)]+w_2[1-\cos(2t-\gamma)].
\]
This corresponds to squared chordal error after normalizing the measured phasors. Raw noisy complex least squares gives weights depending on the measured magnitudes and would require a different bound. All constants below are drafting targets to verify.

## 1. Locate the wrong basin on clean data

Set \(\phi=\xi=0\) and remove measurement error. Factor the derivative as \(\sin t\,(w_1+4w_2\cos t)\). For \(0<w_1<4w_2\), zero is the unique global optimum modulo \(2\pi\), while \(\pi\) is a strict local minimum with excess loss \(2w_1\). The intervening maxima lie at \(\pm\arccos[-w_1/(4w_2)]\). Classify the derivative on each arc and identify the basin of zero for downhill gradient flow, excluding stationary starting points at its boundary. At equality classify the flat maximum at \(\pi\) by the derivative sign or fourth-order expansion. Above the threshold it is a strict maximum. With \(w_1=0\) the half-period shift is an exact symmetry. This noiseless control establishes why the richer teacher needs an initialization theorem. [Hand and Voroninski's landscape theorem](https://arxiv.org/abs/1705.07576)

## 2. Certify basin entry and a gain under noise

This is the main deliverable. Set \(\alpha_j=\arcsin(\sigma_j/a_j)\), \(E=\alpha_1\), and \(B=(\alpha_2+\Delta)/2<\pi/2\). Derive the angular error bounds from the noise disks. The minimax error of observing \(z_1\) alone is exactly \(E\). For the lower bound use phases \(\pm E\), whose disks share the reading \(a_1\cos E\). Thus a strict improvement on \(E\) answers a statistical question as well as a solver question.

**Observable branch check.** Of the two roots of \(2t=\gamma\bmod 2\pi\), let \(\beta\) be the one nearest to \(c\) and let \(d=\operatorname{dist}(c,\beta)\). Accept when
\[
d<\pi/4,\qquad E+B<\pi-d .
\]
Prove that a root is within \(B\) of truth, and the other root is \(\pi-d\) from \(c\). The gate therefore certifies \(\operatorname{dist}(\beta,\phi)\le B\), including across the phase wrap. A tie or failed gate can return the fundamental-only estimate \(c\). The gate uses measured phases and known error budgets.

**Specified iteration.** Lift the shorter arc between \(c\) and \(\beta\) to a real interval \(I\). Start at \(t_0=c\), set \(M=w_1+4w_2\), and iterate \(t_{k+1}=t_k-F'(t_k)/M\). Handle \(d=0\) directly. On \(I\), establish
\[
\mu=w_1\cos d+4w_2\cos(2d)>0,\qquad \mu\le F''\le M,\qquad \rho=1-\mu/M .
\]
Use the endpoint derivative signs and monotonicity of the update to prove that every iterate stays in \(I\) and contracts toward its unique minimizer \(t_*\). The clean basin boundary alone supplies no such noisy guarantee. Since \(|F'(\beta)|=w_1\sin d\), aim for the per-record bound
\[
\operatorname{dist}(t_k,\phi)\ \le\ B+\min\{d,w_1\sin(d)/\mu\}+\rho^k d .
\]
The elementary branch-only estimate \(\beta\) already has error at most \(B\). Report that benchmark alongside the joint solver so the value of choosing a branch and the cost of finite iteration remain visible. [Existing local contraction lemma](../../../../../lean/Lemmas/TimeFrequency/Contraction.lean)

**Uniform strict improvement.** Use \(a_1=1,a_2=2\), \(w_1=1,w_2=4\), \(E=\pi/12\), \(\alpha_2=\Delta=\pi/48\), with \(\sigma_j=a_j\sin\alpha_j\). Every admissible record should pass the gate since \(d\le E+B=5\pi/48\). Prove \(\mu>8,\ \rho<9/17\), and conclude after two joint steps that the worst-case error is bounded above by
\[
\frac{\pi}{48}+\left[\frac18+\left(\frac9{17}\right)^2\right]\frac{5\pi}{48}<\frac{\pi}{12}.
\]
This regime has a strong second harmonic, nonzero measurement noise in both bins and nonzero permitted phase mismatch. Also settle the best achievable error with both readings. The root estimate \(\beta\) has worst-case error at most \(B=\pi/48\). For a matching lower bound, take \(\phi=\pm B,\ \xi=\mp\Delta\). Both phases permit the same real readings \(z_1=a_1\cos B,\ z_2=a_2\cos\alpha_2\), since \(B\le E\) and \(2B-\Delta=\alpha_2\). Thus the model can distinguish the gain from unwrapping the second harmonic from the bound achieved by joint descent.

**Failure under larger drift.** Keep the fundamental noise budget fixed and take \(\Delta\ge2E\). The two phases \(\pm E\) can give the same first reading as above and the same exact second reading \(a_2\) by choosing opposite offsets \(\xi=\mp2E\). Prove the full two-bin minimax error equals \(E\) in this regime. The example establishes an impossibility for every estimator. The sufficient acceptance gate need not be necessary outside these two regimes. For time variation *within* the analysis block, one useful extension is \(\xi_n=\xi+v_n\), \(|v_n|\le v\). Under the stated DFT normalization the induced error in **each** bin is at most \(2a_2v\) by the cosine Lipschitz bound. Use enlarged budgets only where the nonzero-bin and angular hypotheses still hold.

## 3. Carry teacher error into a causal prediction

Assume the modeled parameters persist to a declared later query sample \(q\). The offline teacher gets the reference block and the student sees a causal prefix \(U\). For a phase estimate with uniform error \(r\), let the teacher synthesize the signed sample at \(q\) with zero offset. Against the clean \(Y=x[q]\), obtain \(|T-Y|\le(a_1+2a_2)r+a_2\Delta\). On a finite population with this uniform guarantee, bound the excess squared risk of the optimal student trained on \(T\) by bounding \(\mathbb E[(\mathbb E[T-Y\mid U])^2]\). If using selective acceptance, specify the fallback and include its error on rejected records.

For a sharp contrast between targets, take equally likely \(\phi=0,\pi\), zero offset and clean samples, \(U=x[0]\) and \(q=36\). A teacher that always selects \(\phi+\pi\) introduces conditional signed-sample bias of magnitude \(2a_1\) and student excess risk \(4a_1^2\). The fraction of clean power carried by the fundamental has zero error under the same slip. It is constant in this fixed-amplitude control. This exhibits exactly when a branch mistake matters to the teaching objective. [Existing conditional projection identity](../../../../../lean/Enthymemata/TimeFrequency/PredictiveActivityProjection.lean)

**Closure.** Deliver the clean stationary-point classification, a certificate evaluated from the observed bins, a finite-iterate improvement over the sharp single-bin baseline, the common-reading drift obstruction, and the two target consequences. Record declarations, scoped builds and axiom checks in this brief under the [Lean harness conventions](../../../../../lean/README.md). This slice uses a frozen two-harmonic generator and known frequency. Learning the generator or inferring a changing pitch from speech requires further hypotheses.

## Queued for the Lean chip (2026-11-23)

Status: **queued at the user's request on 2026-11-23** (asked "Queue the two leftover single slices (wavelet-speakers 04, harmonic-phase alignment) next?", the user answered "Yes, queue both"). The brief calls its constants drafting targets. The coordinating session checked each of them by hand before queuing; all of them hold.

| Section | Check |
| --- | --- |
| 1 | F′(t) = sin t·(w₁ + 4w₂·cos t). At π the second derivative is 4w₂ − w₁ and the excess loss is 2w₁. At w₁ = 4w₂, F′ = 4w₂·sin t·(1 + cos t), so π is a flat maximum. |
| 2, gate | The far root is π − d from c. If it were the root near the truth, then π − d ≤ E + B, which the gate excludes. |
| 2, iteration | On the arc, w₁·cos d + 4w₂·cos 2d ≤ F″ ≤ w₁ + 4w₂. F′ has opposite signs at the two ends, and \|F′(β)\| = w₁·sin d. |
| 2, example | B = π/48 and d ≤ 5π/48. At d = 5π/48, μ ≈ 13.64 > 8, so ρ < 9/17. The two-step bound is (π/48)·(1 + 5·(1/8 + 81/289)) ≈ 0.0631π, below π/12 ≈ 0.0833π. |
| 2, lower bounds | For one bin, phases ±E share the reading a₁·cos E. For two bins, φ = ±B with ξ = ∓Δ share both readings, since B ≤ E and 2B − Δ = α₂. With Δ ≥ 2E, phases ±E with ξ = ∓2E share both readings, so the two-bin minimax error is E. |
| 2, drift in the block | Each bin moves by at most 2a₂v. |
| 3 | \|T − Y\| ≤ (a₁ + 2a₂)·r + a₂·Δ. In the contrast, x[36] = −a₁·cos φ + a₂, the slipped teacher gives a₁·cos φ + a₂, the bias is 2a₁ and the student's excess risk is 4a₁². |

**Order.** After the wavelet-speakers slice 4. It uses `HaarHarmonics`, the contraction lemma in `lean/Lemmas/TimeFrequency/Contraction.lean` and `PredictiveActivityProjection`, all of which exist under those names.

**Done.**
- Proved without `sorry`, with a witness for every statement and `#print axioms` for every closed result, or returned with a counterexample and the corrected form proved. Read each hypothesis set for satisfiability.
- The five deliverables of the closure paragraph are required. The extension to drift within the block may be returned open with what it lacks.
- A report appended below this section: the module, status, axioms and each change from the posed form. It ends in a **Methods** section that documents the logic of the proof concisely, with exposition and the key mathematical points, like a dense methods paper. It carries no pointers into `docs/`.

**Working rules.**
- Commits land on `main` by pathspec, each one informative about its work, with no co-author trailer; nothing stays staged.
- `lake build` runs at below-normal priority with capped threads, and the committed sources are the ones built: rebuild after the last edit and report the warning count.
- A sharpness or impossibility statement is checked against its own trivial cases before it is reported (for example d = 0, w₁ = 0, or zero noise).
- Each step ends with a fresh-eyes review of its own output, fixed before it is reported.
- Messages are terse events; results travel in the report.
