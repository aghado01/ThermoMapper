# 4. Does a heat-kernel GP preserve the useful history preference?

Use the anchored graphs of [slice 2](02-harmonic-history-influence-brief.md) and the scoring law of [slice 3](03-reliability-and-forgetting-brief.md). He et al. use a heat-kernel covariance estimated on the observed domain for GP prediction. Here we can study its prediction exactly on three retained patches. This is a proposed finite comparison inspired by their method. [He et al., §§3.1 and 5.3](../../../abmrs-bamrs/papers/10.1093.jrsssb-qkaf057.md)

## Fix the operator and the observations

Order the boundary vertices as \((q,a_+,a_-)\). For history \(R=+1\), let \(L_+\) be the combinatorial Laplacian of the reduced star with conductances \(c+g\) from \(q\) to \(a_+\) and \(c\) from \(q\) to \(a_-\), for \(c>0,g=\rho d\ge0\). For \(R=-1\), conjugate by the anchor swap. Define \(K_R(\tau)=\exp(-\tau L_R)\), diffusion time \(\tau\ge0\), prior mean zero and unit covariance amplitude. Observe the anchor vector \(y_A=(1,-1)^\top\) with GP noise variance \(\eta>0\) per anchor. The estimated signed query is

\[
\mu_R=K_R[q,A]\,(K_R[A,A]+\eta I_2)^{-1}y_A .
\]

The target block stays masked during graph construction and conditioning. The graph is reduced **before exponentiation**. Exponentiating a full four-vertex operator and then restricting the covariance defines a separate experiment. Keep diffusion time \(\tau\), acoustic age through \(\rho\), and any SPC temperature used to propose affinities distinct.

## Proof obligations

1. Write \(K=K_+\), \(B=K[A,A]+\eta I_2\). Prove \(\det B>0\) and the sign-swap identity \(\mu_-=-\mu_+\). Use symmetry and unit row sums of \(K\) in the two-by-two adjugate to obtain \(k=\mu_+=(1+\eta)(K_{01}-K_{02})/\det B\). Recover zero for \(g=0\) and at \(\tau=0\).
2. Set \(D=\sqrt{c^2+cg+g^2}\) and \(\lambda_\pm=2c+g\pm D\). Prove \(0<\lambda_-<\lambda_+\) and
   \[
   K_{01}-K_{02}=\frac{g}{2D}\left(e^{-\tau\lambda_-}-e^{-\tau\lambda_+}\right).
   \]
   One finite proof route uses the constant projector and the two nonconstant spectral projectors of \(L_+\). Identify their exponential sum with the specified matrix heat kernel by the power series or uniqueness of the heat equation with \(K(0)=I\). Deduce \(k>0\) for **every** \(\tau>0,\ g>0\), and \(\partial_\tau k(0)=g/(1+\eta)\). At fixed \(\eta>0\), show \(\det B\to\eta(\eta+2/3)\) and \(k\to0\) as \(\tau\to\infty\). At \(\eta=0\) the limiting anchor block is singular. A boundary check for the positive-noise hypothesis is \(\det K[A,A]=\det K\,(K^{-1})_{00}\) at finite time. The coefficient of the slowest exponential in this minor is the \(00\) entry of the fast spectral projector, \((2c+g+2D)/(6D)\). Consequently the noiseless ratio tends to \(3g/(2c+g+2D)\), positive for \(g>0\).
3. Score \(kR\) using \(G(k)=2m(2p-1)k-k^2\) and harmonic strength \(s=1/5\) on the same graph. Set \(c=u=v=\rho=\eta=m=1,\ \tau=1/4\). Certify \(0.0436<k<0.0438\) in Lean. A reproducible rational check uses the matrix exponential through degree 18. Here \(\|\tau L_+\|_\infty=5/4\) in the maximum absolute row-sum norm. Bound the tail by \((5/4)^{19}/[19!(1-(5/4)/20)]<10^{-13}\), then enclose the two-by-two determinant. Compare the history swap and erased cue as well.

   | Cue reliability | Harmonic gain | Heat-kernel GP gain |
   | --- | --- | --- |
   | \(p=1\) | \(9/25\) | \(k(2-k)\approx0.08547365\) |
   | \(p=13/25\) | \(-3/125\) | \(k(2/25-k)\approx0.00158637\) |

   Derive both orderings from the certified interval. The unreliable cue still points in the right direction more often than chance. Its optimal gain comes at strength \(1/25\), close to the GP strength in this example. This is a comparison at the same fixed tuning. Slice 3 also allows the harmonic predictor to retune its decay to the cue reliability.

**Acceptance.** Return a checked finite prediction, an analytic sign or failure boundary, and one numeric probe target with a certified interval or exact value. The result concerns a GP teacher conditional on specified graph weights. Document which additional assumptions would be needed to transfer it to estimated SPC or Mapper affinities. Full FLGP approximation, general persistent-Laplacian infrastructure and empirical audio performance are separate questions.

## Result and proof report

The reduced star is the same quadratic form obtained by eliminating the historical vertex in slice 2. For \(c>0\) and \(g\ge0\), its matrix exponential has a constant mode and two decaying modes with rates \(2c+g\pm D\), where \(D=\sqrt{c^2+cg+g^2}\). The anchor covariance minor stays positive at finite diffusion time for \(\eta\ge0\). Conditioning on the two physical anchor signs gives
\[
k=\frac{1+\eta}{\det B}\frac{g}{2D}
\big(e^{-\tau(2c+g-D)}-e^{-\tau(2c+g+D)}\big).
\]
Thus \(k>0\) at every \(\tau>0,\ g>0\). Swapping the measured endpoint reverses the forecast. Erasing the edge or taking \(\tau=0\) gives zero. The derivative at zero is \(g/(1+\eta)\). [Matrix exponential and mode identities](../../../../../lean/Enthymemata/TimeFrequency/CrossingHeatOperator.lean) · [Conditioning and limits](../../../../../lean/Enthymemata/TimeFrequency/CrossingHeatPrediction.lean)

Positive anchor noise matters for the long-time conclusion. At fixed \(\eta>0\), the determinant tends to \(\eta(\eta+2/3)\) and the prediction tends to zero. At \(\eta=0\), the determinant tends to zero. Its slowest-decaying coefficient is the query diagonal of the fast projector, \((2c+g+2D)/(6D)\). The noiseless prediction tends to \(3g/(2c+g+2D)\), strictly positive for \(g>0\).

For \(c=u=v=\rho=\eta=m=1\) and \(\tau=1/4\), Lean bounds both scalar exponentials with rational Taylor sums and certifies **\(0.0436<k<0.0438\)**. An independent degree-18 matrix Taylor replay gives \(k\approx0.0436912880\). Gains below are reductions in squared loss against predicting zero on the same held-back block. Erasure gives zero gain for both methods. [Certified interval and waveform composition](../../../../../lean/Enthymemata/TimeFrequency/CrossingHeatScore.lean) · [Replay and gates](crossing-probe.md)

| Reliability | Harmonic gain at strength \(1/5\) | Heat-kernel GP gain |
| --- | ---: | ---: |
| \(p=1\) | \(9/25\) | \(k(2-k)\approx0.08547365\) |
| \(p=13/25\) | \(-3/125\) | \(k(2/25-k)\approx0.00158637\) |

The orderings hold for this fixed tuning. At \(p=13/25\), slice 3 gives optimal strength \(1/25\), attainable by retuning harmonic decay. Applying the comparison to SPC or Mapper affinities requires a causal rule for producing their graph, evidence for its orientation reliability and response calibration on held-back recordings, and a score in the same acoustic units.

**Declarations.** `lap_reduced`, `heat_spectral`, `spectral_entries`, `heat_swap`, `gp_swap`, `heat_conditioning`, `minor_pos`, `heat_sign`, `zero_heat`, `initial_slope`, `minor_limit`, `noisy_limit`, `noiseless_minor_identity`, `noiseless_limit`, `certified_amplitude`, `fixed_tuning_risks`, `forecast_on_waveform` and `gp_realized_gain`.

**Verification.** The full `lake build` completed 3,845 jobs. `meta-ci.ps1 -NoBuild` passed and classified all seven crossing modules as proof-closed. Separate `#print axioms` checks on the 23 public heat-kernel theorems and the 52 preceding theorems reported only `propext`, `Classical.choice` and `Quot.sound`. The waveform probe passed all six cases and both population comparisons.

### Doc changes owed

Document graph reduction before exponentiation, the positive-noise boundary for forgetting, and the acoustic mask and fixed tuning used for the risk comparison.
