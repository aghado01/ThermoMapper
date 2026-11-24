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

## Report (Lean chip, 2026-11-23)

All five closure deliverables are proved without `sorry`:
- the clean stationary-point classification;
- a certificate evaluated from the observed bins;
- a finite-iterate improvement over the sharp single-bin baseline;
- the common-reading drift obstruction;
- the two target consequences.

The optional drift within the block is also proved. No drafting constant was false.

**Module.** `lean/Enthymemata/TimeFrequency/HarmonicPhase.lean`, namespace `TimeFrequency.HarmonicPhase`. It imports:
- `PredictiveActivityProjection`, for finite laws and the projection identity;
- `Lemmas/TimeFrequency/Contraction`, for the iteration `descent`;
- Mathlib's complex argument, trigonometric derivatives, `AddCircle` norm, mean value theorem and intermediate value theorem.

The TimeFrequency barrel imports it.

**Checks.** All 29 results print `[propext, Classical.choice, Quot.sound]`. The TimeFrequency build has 0 warnings, and meta-CI marks the module `PROOF-CLOSED`.

### Changes from the posed form
- **Circular distance.** `cdist s t` is the norm of `s − t` in `ℝ/2πℤ` (`AddCircle (2π)`), the shortest circular distance in radians.
- **The readings.** The bins enter as `zⱼ = aⱼe^{iθⱼ} + eⱼ`. The 24-point DFT computation that turns the block into these two bins is not formalized. The theorems start from the reading model. The fact that clean magnitudes `|zⱼ| = aⱼ` carry no phase is not stated separately either.
- **The basins.** They are identified by the sign of `F′` on each arc. The facts that downhill gradient flow trajectories are monotone and converge to the stationary point `−F′` points toward are standard for one-dimensional autonomous flow, and are not formalized.
- **The iteration.** It uses `descent` from the contraction module, with `v = F′` and `α = 1/M`. That module's regularity lemma needs a contraction factor of at most `1/2`, and here `ρ` reaches `9/17`. So the contraction is proved directly in one dimension (`step_toward`, `iterate_bound`). The case `d = 0` needs no separate treatment.
- **Fallback.** Every admissible record in the example passes the gate, so its teacher needs no fallback. In general a rejected record falls back to `c`, whose error is at most `E`. The teacher's uniform error is then the larger of `E` and the accepted bound, and that uniform `r` enters `teacher_sample_error`. This combination is stated in prose, not as a theorem.

### Results
- **Section 1, the clean landscape** (`c = γ = 0`).
  - `clean_dloss`: `F′ = sin t·(w₁ + 4w₂ cos t)`.
  - `clean_loss`: `F = (1 − cos t)(w₁ + 2w₂(1 + cos t))`.
  - `clean_global_min`: for `w₁ > 0`, `F ≥ 0`, with equality exactly at `t ∈ 2πℤ`.
  - `pi_excess`: `F(π) − F(0) = 2w₁`.
  - `pi_shift`: `F(π + u) − F(π) = (1 − cos u)(2w₂(1 + cos u) − w₁)`.
  - `pi_strict_local_min`: for `0 ≤ w₁ < 4w₂`, every `0 < |u| < arccos(w₁/(2w₂) − 1)` raises the loss, so `π` is a strict local minimum.
  - With `t_c = arccos(−w₁/(4w₂))`, `basin_zero` gives `t·F′(t) > 0` on `0 < |t| < t_c`, and `basin_pi` gives `t·F′(t) < 0` on `t_c < |t| < π`. So `F′` changes sign at `±t_c`, which are the intervening maxima, and the basin of zero is `(−t_c, t_c)`, its boundary points excluded.
  - `flat_maximum`: at `w₁ = 4w₂`, `F(π + u) − F(π) = −2w₂(1 − cos u)²`, which is flat to fourth order, and `F′ = 4w₂ sin t(1 + cos t)`.
  - `strict_maximum`: above the threshold, `π` is a strict maximum.
  - `half_period_symmetry`: at `w₁ = 0` the half-period shift is an exact symmetry.
  - `hasDerivAt_loss`: `F′` is the derivative of `F`.
- **Section 2, the certificate.**
  - `angle_error`: `|e| ≤ σ < a` gives `cdist(arg(ae^{iθ} + e), θ) ≤ arcsin(σ/a)`.
  - `single_bin_minimax`: the phase of `z₁` errs by at most `E = α₁`. Every estimator reading only `z₁` errs by at least `E` on one of `φ = ±E`, whose disks share the reading `a₁ cos E`. The single-bin minimax error is exactly `E`.
  - `root_near`: one root of `2t ≡ γ` is within `B = (α₂ + Δ)/2` of `φ`.
  - `far_root`: the other root is at distance `π − d` from `c`.
  - `gate_certifies`: when `E + B < π − d`, the nearest root `β` satisfies `dist(β, φ) ≤ B`, across the phase wrap. This is the branch-only benchmark.
  - `iterate_bound`: on the lifted arc of length `d < π/4`, `μ ≤ F″ ≤ M`, and the iterates from `c` satisfy `|t_k − β̃| ≤ min(d, w₁ sin d/μ) + ρᵏd`.
  - `teacher_error`: on accepted records, `dist(t_k, φ) ≤ B + min(d, w₁ sin d/μ) + ρᵏd`.
  - `example_improvement`: take `a₁ = 1`, `a₂ = 2`, `w₁ = 1`, `w₂ = 4`, `E = π/12`, `α₂ = Δ = π/48` and `σⱼ = aⱼ sin αⱼ`.
    - Every admissible record passes the gate, since `d ≤ E + B = 5π/48`.
    - The branch root errs by at most `π/48`.
    - Inside the proof, `μ > 8` and `ρ < 9/17`.
    - Two joint steps err by at most `π/48 + (1/8 + (9/17)²)·5π/48 < π/12`.
  - `example_two_bin_lower`: the records `φ = ±π/48`, `ξ = ∓π/48` share `z₁ = cos(π/48)` and `z₂ = 2cos(π/48)` within the budgets. Every two-reading estimator errs by at least `π/48`, and the branch root attains it. The best two-reading error is exactly `π/48`, below the `≈ 0.0631π` of two joint steps. So the model separates the gain from unwrapping the second harmonic from what finite joint descent achieves.
  - `drift_obstruction`: with `Δ ≥ 2E`, the records `φ = ±E`, `ξ = ∓2E` give the same `z₁ = a₁ cos E` and the exact `z₂ = a₂`. Every two-bin estimator errs by at least `E`, while `c` attains `E`. The two-bin minimax error is `E`, an impossibility for every estimator. The gate is sufficient and need not be necessary.
  - `drift_in_block`: a per-sample wobble `|vₙ| ≤ v` of the second harmonic's phase moves each normalized bin by at most `2a₂v`. Enlarged budgets `σⱼ + 2a₂v` apply only where they stay below `aⱼ` and the angular hypotheses hold.
- **Section 3, the targets.**
  - `teacher_sample_error`: a phase estimate within `r`, synthesized at `q` with zero offset, errs against the clean `x[q]` by at most `(a₁ + 2a₂)r + a₂Δ`.
  - `student_excess`: on a finite population, the student trained on `T` has excess squared risk exactly `E[(E[T − Y | U])²]`, which is at most `b²` when `|T − Y| ≤ b`.
  - `slip_contrast` (the samples): take `φ ∈ {0, π}`, `U = x[0]` and `q = 36`.
    - The clean label is `x[36] = −a₁ cos φ + a₂`, and the slipped teacher gives `a₁ cos φ + a₂`, a bias of magnitude `2a₁`.
    - `U` separates the two phases: `x[0] = a₁ + a₂` at `φ = 0` and `−a₁ + a₂` at `φ = π`.
  - `slip_student` (the student; amended after review, the instance of `student_excess`):
    - The population is the two phases, equally likely (`twoPhase`), with `U = x[0]` as an injective code onto its range (`slipInput`).
    - On an injective code a conditional mean reads the value back (`conditionalMean_injective`), so `E[T − Y | U] = T − Y`.
    - Through `student_excess`, the student trained on the slipped label `T = x_{φ+π}[36]` has excess squared risk against `Y = x_φ[36]` of exactly `E[(T − Y)²] = 4a₁²`.
    - `|T − Y| = 2a₁` on both phases, so the bound `b²` with `b = 2a₁` is attained.
  - `slip_fraction`: the slip flips the fundamental's sign and leaves the second harmonic. Each component's power, and so the fraction of clean power the fundamental carries, is unchanged. The phase slip matters to the signed-sample target and not to the power-fraction target.
- **Trivial cases.**
  - At `d = 0` the bound is `B + ρᵏ·0 = B`.
  - At `w₁ = 0`, `half_period_symmetry` holds.
  - With zero noise, `E = α₂ = 0`, and at `Δ = 0` the certificate gives the exact phase.
  - At `Δ ≥ 2E` the two-bin and one-bin minimax errors agree.

### Methods

**The landscape.**
- `1 − cos 2t = 2(1 − cos t)(1 + cos t)` factors `F` and its shift about `π`.
- The signs of `1 − cos u` and of the bracket `2w₂(1 + cos u) − w₁` give each classification.
- The bracket is positive near `u = 0` exactly when `w₁ < 4w₂`, identically `−2w₂(1 − cos u)` at `w₁ = 4w₂`, and negative above.

**The disk.**
- Rotate by `e^{−iθ}`: `w = a + e′`, with `|e′| ≤ σ` and `Re w ≥ a − σ > 0`.
- The identity `(a·Im w)² + (Re w(Re w − a) + Im w²)² = |w|²|w − a|²` gives `a|Im w| ≤ σ|w|`.
- So `|arg w| = |arcsin(Im w/|w|)| ≤ arcsin(σ/a)`.
- The argument of a product adds as an angle, so `arg z ≡ θ + arg w`.

**The gate.**
- Reading the second bin to within `α₂` and the drift to within `Δ` places `φ` within `B` of `γ/2 + πk`, and the parity of `k` picks the root.
- If the near root were the far one, its distance from `c` would be `π − d ≤ E + B`, which the gate excludes.

**The iteration.**
- Lift `β` to `β̃` with `|β̃ − c| = d`. Then `2β̃ − γ ∈ 2πℤ`.
- On the arc, `cos(t − c) ≥ cos d` and `cos(2t − γ) = cos 2(t − β̃) ≥ cos 2d`. So `μ ≤ F″ ≤ M`, and by the mean value theorem every slope of `F′` lies in `[μ, M]`.
- `F′(c) = 2w₂ sin 2(c − β̃)` and `F′(β̃) = w₁ sin(β̃ − c)` have opposite signs, so the intermediate value theorem gives `t⋆` on the arc.
- A step `t − F′(t)/M` from either side lands between `t` and `t⋆`, with `|t′ − t⋆| ≤ ρ|t − t⋆|`.
- Strong monotonicity gives `μ|β̃ − t⋆| ≤ |F′(β̃)| = w₁ sin d`.

**Lower bounds.**
- `a cos θ − ae^{±iθ} = ∓i·a sin θ`, so the real reading `a cos θ` lies on both disks of radius `a sin θ`.
- Two records with equal readings and phases `2b` apart force any estimate to err by at least `b` on one, by the triangle inequality.

**Targets.**
- For the label error, use `|cos x − cos y| ≤ |x − y|` on representatives within `r`. The second harmonic doubles the phase error and adds the offset.
- The projection identity writes the student's excess as `E[(E[Y|U] − E[T|U])²]`. A conditional mean of a function bounded by `b` is bounded by `b`.
- In the slip contrast the code `U = x[0]` is injective, since the two phases give `±a₁ + a₂`. Each fiber holds one record, so the conditional bias is the bias itself, `±2a₁`, and its mean square `4a₁²` equals `b²`.

## Report: from the block to its bins (Lean chip, 2026-11-24)

This join was returned in the review of ae972bf1 and 20fe0ed8: the theorems started from the readings `zⱼ = aⱼe^{iθⱼ} + eⱼ`, and nothing derived a reading from samples. The join is now proved without `sorry`, for a general block length with `ω = 2π/N`, and `N = 24` is the instance that matches `slipBlock`. No posed statement was false. The first bin's identity needs only `N ≥ 4`. This closes the earlier report's open item on the DFT derivation of the bins.

**Module.** `lean/Enthymemata/TimeFrequency/HarmonicPhase.lean`, new Section 4. It adds one import, Mathlib's `SpecialFunctions.Complex.Log`, for `Complex.exp_eq_one_iff`.

**Checks.** The module has 44 results, all printing `[propext, Classical.choice, Quot.sound]`. The 15 new ones are:
- `root_sum_zero`, `root_sum_dvd`, `bin_tone`, `bin_tone_self`, `bin_tone_other`;
- `bin_one_clean`, `bin_two_clean`, `bin_two_aliased`, `bin_noise`;
- `block_readings`, `block_gate`, `block_teacher_error`;
- `slip_bins`, `slip_bins_phase`, `block_example`.

The TimeFrequency build has 0 warnings, and meta-CI marks the module `PROOF-CLOSED`.

### Changes from the posed form
- **The bin.** `bin N j x = (2/N) Σ_{q<N} x[q] e^{−ijωq}` is as posed, with `x : ℕ → ℝ`. The clean block is `cleanBlock N a₁ a₂ φ ξ q = synth a₁ a₂ (2π/N) q φ ξ`.
- **Block length.**
  - `bin_one_clean` holds for `N ≥ 4`, weaker than the posed `N ≥ 5`. Its cross sums sit at `|k| ∈ {1, 2, 3}`.
  - `bin_two_clean` needs `N ≥ 5`, with cross sums at `|k| ∈ {1, 3, 4}`.
  - `bin_two_aliased` shows that `N ≥ 5` cannot be lowered to `4` for the second bin.
- **Noise.** `bin_noise` is as posed: it takes `|w q| ≤ η` for `q < N`, and needs `0 < N`. It is stated as a bound, not as sharp.
- **End to end.**
  - The hypotheses are `N ≥ 5` and `2η < aⱼ`. `η ≥ 0` follows from the block's first sample.
  - `block_gate` and `block_teacher_error` discharge the reading hypotheses of `gate_certifies` and `teacher_error`, which have the same form.
  - The readings enter as equations `c = arg(bin N 1 y)` and `γ = arg(bin N 2 y)`, with `E = arcsin(2η/a₁)` and `α₂ = arcsin(2η/a₂)`.

### Results
- **Root sums.**
  - `root_sum_zero`, `root_sum_dvd`: `Σ_{q<N} e^{i(kωq + c)}` is `0` when `N ∤ k`, and `N e^{ic}` when `N ∣ k`.
  - `bin_tone`: bin `j` of `cos(hωq + θ)` is `(1/N)` times the root sum at `h − j` (phase `θ`) plus the root sum at `−(h + j)` (phase `−θ`).
  - `bin_tone_self`: when `N ∤ 2h`, the tone's own bin is `e^{iθ}`.
  - `bin_tone_other`: when `N ∤ h − j` and `N ∤ h + j`, bin `j` is `0`.
- **The clean block.**
  - `bin_one_clean`: `bin N 1 (cleanBlock N a₁ a₂ φ ξ) = a₁e^{iφ}` for `N ≥ 4`.
  - `bin_two_clean`: `bin N 2 (…) = a₂e^{i(2φ+ξ)}` for `N ≥ 5`.
  - `bin_two_aliased`: at `N = 4` the second bin reads the real number `2a₂cos(2φ + ξ)`.
    - For `a₂ ≠ 0` this differs from `a₂e^{i(2φ+ξ)}` by `a₂e^{−i(2φ+ξ)}`.
    - Its argument is `0` or `π`, so the bin keeps only the sign of `cos(2φ + ξ)`.
- **Noise.** `bin_noise`: if `|w q| ≤ η` for `q < N`, then `‖bin N j (x + w) − bin N j x‖ ≤ 2η` for every `j`.
- **End to end.**
  - `block_readings`: assume `N ≥ 5`, every sample within `η` of the clean block, and `2η < aⱼ`. Then `cdist(arg bin₁, φ) ≤ arcsin(2η/a₁)` and `cdist(arg bin₂, 2φ + ξ) ≤ arcsin(2η/a₂)`.
  - `block_gate`: when the gate `arcsin(2η/a₁) + (arcsin(2η/a₂) + Δ)/2 < π − dist(c, β)` holds, the block's root `β` is within `(arcsin(2η/a₂) + Δ)/2` of `φ`.
  - `block_teacher_error`: `teacher_error`'s finite-iterate bound with the block's readings and `α₂ = arcsin(2η/a₂)`.
- **The slip example.**
  - `slip_bins`: `bin 24 1 (slipBlock a₁ a₂ φ) = a₁e^{iφ}` and `bin 24 2 (…) = a₂e^{2iφ}`.
  - `slip_bins_phase`: on the two phases `φ ∈ {0, π}`, the first bin reads `±a₁` and the second `a₂`. The slip flips the first bin and leaves the second, which is `slip_contrast` seen in the bins.
- **The 24-sample instance** (`block_example`).
  - Take `a₁ = 1`, `a₂ = 2`, `|ξ| ≤ π/48`, and every sample within `sin(π/48) ≈ 0.065` of the clean block.
  - Then the block's own bins satisfy `example_improvement`'s conclusions:
    - every record passes the gate;
    - the branch root errs by at most `π/48`;
    - two joint steps err by at most `π/48 + (1/8 + (9/17)²)·5π/48 < π/12`.
  - The second bin's budget `σ₂ = 2 sin(π/48)` is met exactly. For the first, `2 sin(π/48) ≤ π/24 ≤ 1/6 ≤ sin(π/12) = σ₁`.
  - Witnesses: `w = 0`, or any `w` with `|w q| ≤ sin(π/48)`.
- **Not sharp.** `bin_noise` is the triangle inequality. The worst-case noise aligns with the kernel, `w_q = η·sgn cos(ψ⋆ − jωq)`, and gives the sharp constant `(2/N)·max_ψ Σ_q |cos(ψ − jωq)|`. This tends to `4/π ≈ 1.27` as `N` grows. None of this is formalized.
- **Trivial cases.**
  - At `η = 0`, `block_readings` gives exact phases, since `arcsin 0 = 0`.
  - At `N = 4`, the second bin aliases (`bin_two_aliased`).
  - At `N = 0` every bin is `0`, which is why `bin_noise` assumes `0 < N`.

### Methods

**Roots of unity.**
- With `r = e^{ikω}`, each term is `e^{i(kωq + c)} = e^{ic}r^q`, and `r^N = e^{2πik} = 1`.
- `r = 1` exactly when `kω ∈ 2πℤ`. Comparing imaginary parts of `kω·i = m·2πi` gives `k = Nm`, so this happens exactly when `N ∣ k`.
- For `N ∤ k`, the geometric sum `(r^N − 1)/(r − 1)` vanishes. For `N ∣ k`, every term equals `e^{ic}`.

**Tones.**
- `cos α · e^{is} = (e^{i(α+s)} + e^{i(−α+s)})/2`.
- So bin `j` of `cos(hωq + θ)` is `(1/N)` times the root sums at `h − j` (phase `θ`) and `−(h + j)` (phase `−θ`).

**The clean block.**
- The block is `a₁·tone(1, φ) + a₂·tone(2, 2φ + ξ)`, and the bin is linear.
- Bin 1 meets the frequencies `0, −2` from the fundamental and `1, −3` from the harmonic.
- Bin 2 meets `−1, −3` and `0, −4`.
- Only frequency zero survives once `N` divides none of the others: `N ∤ 1, 2, 3` for bin 1, and `N ∤ 1, 3, 4` for bin 2.
- At `N = 4`, the harmonic's conjugate at `−4` survives as well, so `bin₂ = a₂(e^{iψ} + e^{−iψ}) = 2a₂ cos ψ`.

**Noise.**
- Linearity gives `bin(x + w) − bin(x) = bin(w)`.
- Every kernel term has modulus one, so `‖bin w‖ ≤ (2/N)·N·η`.

**End to end.**
- `bin₁ = a₁e^{iφ} + e₁` with `‖e₁‖ ≤ 2η < a₁`, so `angle_error` bounds the phase error by `arcsin(2η/a₁)`. The same holds for bin 2.
- These two bounds are exactly the reading hypotheses `h1` and `h2` of `gate_certifies` and `teacher_error`.

**The instance.**
- Jordan's inequality `sin x ≥ (2/π)x` on `[0, π/2]` gives `sin(π/12) ≥ 1/6`.
- `sin x ≤ x` gives `2 sin(π/48) ≤ π/24 ≤ 1/6`.

### Addendum: like for like with the single bin (Lean chip, 2026-11-24)

This was returned on 756884e9. `block_example` kept `example_improvement`'s budget `E = π/12`, but the block's own noise bound already holds the single bin within `arcsin(2 sin(π/48))`. All three parts are now proved without `sorry`, on the posed instance: `N = 24`, `a₁ = 1`, `a₂ = 2`, `η = sin(π/48)`, `|ξ| ≤ π/48`.

**Checks.** The module now has 55 results (11 new), all printing `[propext, Classical.choice, Quot.sound]`. The TimeFrequency build has 0 warnings, and meta-CI passes. The module also imports Mathlib's `π` bounds.

**What the comparison now shows.**
- **Two bins against one.** The branch root is guaranteed within `π/48`. That is strictly below `θ = arcsin(κ sin(π/48))`, which no estimator reading only the first bin can guarantee from the same samples.
- **The joint steps.** Their bounds are compared only with the single bin's upper bound. They are not shown to beat the single-bin lower bound.

**Results.**
- **Part 1.** `single_bin_upper`: `dist(arg bin₁, φ) ≤ arcsin(2 sin(π/48))`, and `π/48 ≤ arcsin(2 sin(π/48))/2`. So the branch root's bound is at most half the single bin's.
- **Part 2.**
  - The noise is the posed `signNoise t = t·sgn(sin(2πq/24))`, and `κ = (1/12)·Σ_{q<24}|sin(2πq/24)|` (`kappa`).
  - `bin_signNoise`: `bin 24 1 (signNoise t) = −i·κ·t`.
  - `kappa_bounds`: `1 < κ < 2`.
  - `common_reading`: with `θ = arcsin(κη/a₁)`, the block at `+θ` with noise `+η·sgn` and the block at `−θ` with noise `−η·sgn` both read `a₁ cos θ` in the first bin, for every `a₂` and `ξ`.
  - `single_bin_lower`: for every `est : ℂ → ℝ` there are a sign `s` and noise within `η` with `dist(est(bin₁), s·θ) ≥ θ`. This holds in general for `a₁ > 0`, `η ≥ 0` and `κη ≤ a₁`.
  - `single_bin_lower_instance`: on the instance, `π/48 < θ < arcsin(2 sin(π/48))`, together with the lower bound.
  - **Not formalized:** the exact value `κ = (2 + √2 + √3 + √6)/6 ≈ 1.266`, and with it `θ ≈ 0.0829`, which comes from that value. Only `1 < κ < 2` is proved. The sign noise's second bin, `0`, is also not formalized; the argument does not use it.
- **Part 3.**
  - `block_joint_steps`: the root's distance from `c` is `d ≤ arcsin(2 sin(π/48)) + π/48`, and `k` joint steps err by at most `π/48 + (1/8 + (9/17)ᵏ)·d`.
  - `block_joint_values`: `d < 0.1975`. Two steps err by less than `0.146`, three by less than `0.120`.
- **Where the joint steps land.**
  - The single bin's upper bound is at least `π/24 > 0.1309`, from part 1.
  - At `k = 3` the joint bound `0.120` is below that upper bound. At `k = 2`, `0.146` is above it.
  - Neither is below the single-bin lower bound `θ ≈ 0.083` (numerical). So for the joint steps the comparison is between upper bounds only.
  - The two-bin claim proper, the branch root at `π/48 < θ`, is a comparison against a lower bound.

**Methods.**
- **Upper bound.** `sin(π/24) = 2 sin(π/48) cos(π/48) ≤ 2 sin(π/48)`, and `arcsin` is monotone, so `π/24 ≤ arcsin(2 sin(π/48))`.
- **The sign noise.**
  - Its bin is `(1/12)·t·Σ_q sgn(sin a_q)(cos a_q − i sin a_q)`, with `a_q = 2πq/24`.
  - The cosine sum vanishes by the involution `q ↦ (24 − q) mod 24`. It reverses the sign of `sin` and keeps `cos`, and its fixed points `q = 0, 12` contribute nothing because `sin` is zero there (`Finset.sum_involution`).
  - The sine sum is `Σ|sin a_q|`, since `sgn(s)·s = |s|`.
- **`1 < κ < 2`.**
  - `|sin| ≥ sin²`, strictly at `q = 1`. Taking real parts of S31's root-of-unity sum at frequency `2`, `Σ_q sin² a_q = 24/2 − (1/2)Σ cos 2a_q = 12`. So `Σ|sin| > 12`.
  - `Σ|sin| < 24` because the `q = 0` term is `0`.
- **The common reading.**
  - `a₁e^{±iθ} ∓ iκη = a₁ cos θ ± i(a₁ sin θ − κη)`, and `a₁ sin θ = κη` by the choice of `θ`.
  - An estimator sees one reading for two phases `2θ` apart (`dist(θ, −θ) = 2θ ≤ π`). So it errs by at least `θ` on one of them, by the circular triangle inequality.
- **Joint steps.**
  - `d ≤ dist(c, φ) + dist(φ, r)`, where `r` is the root within `π/48` of `φ` (`root_near`) and `nearestRoot` is no farther from `c` than `r`.
  - `block_teacher_error`, with `E = arcsin(2 sin(π/48))` and `α₂ = arcsin(sin(π/48)) = π/48`, gives `π/48 + min(d, sin d/μ) + ρᵏd`.
  - For `d < 0.2`, `μ = cos d + 16 cos 2d ≥ 8` from `cos x ≥ 1 − x²/2`. So `sin d/μ ≤ d/8` and `0 ≤ ρ = 1 − μ/17 ≤ 9/17`.
  - Numerically, `arcsin(2 sin(π/48)) < 0.132` because `2 sin(π/48) ≤ π/24 < 0.132 − 0.132³/6 < sin 0.132`.
