# 3. When does trusting the earlier contour beat forgetting it?

[Slice 2](02-harmonic-history-influence-brief.md) gives a signed prediction \(sR\). Real acoustic histories can support the wrong continuation. The question is how reliable the measured cue must be at a given age for its influence to lower held-back squared loss. Risk is measured in squared units of the signed target from [slice 1](01-observable-crossing-brief.md).

## A finite law with a waveform interpretation

Let \(S\) be a fair target orientation. Conditional on either value of \(S\), the measured historical orientation \(R\) equals \(S\) with probability \(p\) and equals \(-S\) otherwise. Keep the present observations fixed. Assume \(\mathbb E[Y\mid S,R]=mS\), with \(m>0\) and finite second moment, on cells of positive probability. A finite witness uses the past blocks generated with sign \(R\) and the withheld block generated with sign \(S\); the latter gives \(m=1\). Thus a wrong cue is an actual sequence with an equal-energy but misleading history. Latent \(S\) and the calibration parameters describe the scoring law. At inference the predictor sees only the available measurements.

## Proof obligations

\(S\) and \(R\) are dimensionless orientations. The magnitude \(m\) converts an orientation into a conditional mean in units of \(Y\), incorporating any attenuation of the target contrast. For a target in physical units the multiplier of \(R\) in the predictor must also be expressed in those units before applying the risk formula. The normalized witness fixes that calibration to one.

1. Prove zero is the optimal present-only prediction. For a deterministic strength \(s\ge0\), derive the gain
   \[
   G(s)=\mathbb E[Y^2]-\mathbb E[(Y-sR)^2]
       =2m(2p-1)s-s^2 .
   \]
   For \(s>0\) prove gain, equality and harm on the appropriate sides of \(p=1/2+s/(4m)\). Include \(s=0\), an independent cue (\(p=1/2\)), and the wrong-sign case. With \(s=1/5,m=1\), the break-even reliability is \(11/20\). The better-than-chance cue \(p=13/25\) gives gain \(-3/125\).
2. Under the symmetric law, compute \(\mathbb E[Y\mid R]=m(2p-1)R\) and the excess squared loss of a student that maps both observed histories to the same code, compared with the optimal cue-aware predictor. State the excess for the *best* decoder given that code and the common present, assuming it has no other inputs. This is the implicit-tracking claim: predictive performance can require retaining the signed distinction while all internal labels remain arbitrary. Reuse the existing two-point squared-loss accounting if it fits. [Predictive ambiguity report](../deep-teaching/02-predictive-ambiguity-brief.md#result-and-proof-report--2026-11-17)
3. With \(s=s(\rho)\) from slice 2 and \(0\le\rho\le1\), derive the best achievable strength by clipping \(m(2p-1)\) to \([0,d/(2c+d)]\). Distinguish the best strength from the strength at which gain reaches zero. For an age-dependent claim, apply the result within each fixed gap with parameters \(p_\Delta,m_\Delta,\rho_\Delta\) under the same balance assumptions. Give an example where old evidence still helps and one where attenuated old evidence still hurts. Age alone supplies neither a reliability curve nor a universal forgetting half-life.

**Probe handoff.** Prespecify the masked signed band contrast \(Y\) and a gap before measuring outcomes. For a fixed strength the observable gain also equals \(2s\,\mathbb E[RY]-s^2\); the empirical comparison can use the paired losses directly without true speaker IDs or separate estimates of \(m,p\). If strengths vary across examples, score the paired losses example by example. Report intact, erased and equal-energy mismatched histories. The finite-law identity is a population result; repeated overlapping windows from a single recording supply dependent measurements.

**Acceptance.** Deliver the sharp risk boundary, the waveform-backed adverse case, the representation loss and a measurable probe contrast. [Slice 4](04-heat-kernel-prediction-brief.md) changes the predictor while keeping this scoring law.
