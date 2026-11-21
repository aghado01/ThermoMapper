# 2. How far can a measured history edge move a present prediction?

Use the two graphs exported by [the waveform slice](01-observable-crossing-brief.md). The query \(q\) has unknown value \(z\); the anchors have fixed values \(+1,-1\). The measured historical slope \(R\in\{-1,+1\}\) determines the endpoint of the path \(q\!-\!h\!-\!a_R\). Retain the two present edges at conductance \(c>0\). Multiply both historical conductances \(u,v>0\) by an age factor \(0\le\rho\le1\).

## Target and proof route

1. Starting with the full graph, write its energy, counting each edge once, as
   \[
   c(z-1)^2+c(z+1)^2+\rho u(z-h)^2+\rho v(h-R)^2.
   \]
   Minimize first in the history value \(h\). The effective extra conductance from \(q\) to \(a_R\) should be \(g=\rho d\), where \(d=uv/(u+v)\). Handle \(\rho=0\) directly, when \(h\) is unconstrained and the query minimizer is still unique. This gives a variational proof of the degree-zero reduction even at the singular endpoint. [Persistent Laplacians and Schur complements](https://arxiv.org/abs/2012.02808)
2. Derive the minimizer \(z_R=R\,s\), where \(s=g/(2c+g)\). Prove \(s(0)=0\), strict increase with \(\rho\) for positive \(c,u,v\), and invariance of \(z_R\) to common positive rescaling of all conductances. If a decay half-life is supplied, substitute its \(\rho\) only after proving the general response. Exchanging a historical link with a current one would change the model.
3. Exhibit the permutation that fixes the query and swaps the two anchors in the *unlabeled* reduced operators. Prove conjugacy and that any summary invariant under this swap is identical for both histories. Relabel the operator and the anchor data together and prove the same query value by uniqueness of the minimizer. Then compare the two measured histories with the anchor values fixed at their physical locations. The predictions differ by \(2s\). This establishes what is lost if a teacher supplies just the spectrum or an unlabeled cluster summary. An operator with its patch indices retained supports the distinction.
4. Compose the signed prediction with both waveforms from slice 1. Report squared loss \((1-s)^2\) on the normalized noiseless target, compared with 1 using the present alone. The witness \(c=u=v=\rho=1\) gives \(d=1/2,\ s=1/5\) and squared loss \(16/25\). The erased-history graph predicts zero.

**Acceptance.** Export the reduced operator or its explicit quadratic form, the unique query value and the composition theorem on actual measurements. Keep the anchor-pooled observation and its loss floor available as a negative control. The next slice takes \(s\) as the weight the teacher gives an imperfect cue. [Risk and forgetting](03-reliability-and-forgetting-brief.md)

## Result and proof report

Eliminating the historical value leaves conductance \(g=\rho d\), with \(d=uv/(u+v)\), on the measured query–anchor edge. The full energy minus the reduced energy is \(\rho(u+v)(h-(uz+vR)/(u+v))^2\). At \(\rho=0\) every historical value minimizes this term. The reduced energy above its minimum is \((2c+g)(z-Rs)^2\), where \(s=g/(2c+g)\). The query minimizer is unique, including at zero age weight. Its magnitude increases strictly with \(\rho\) for positive \(c,u,v\), and a common positive rescaling of conductances preserves it.

Swapping the anchors conjugates the boundary forms. Relabeling the anchor observations with the vertices preserves the minimizer. Keeping the physical anchor signs fixed and swapping the measured history moves the prediction by \(2s\). A decoder of a swap-invariant summary incurs balanced loss \(1+z^2\) at its common prediction \(z\). Keeping the measured endpoint gives waveform loss \((1-s)^2\). For unit conductances and \(\rho=1\), the strength is \(1/5\) and loss is **16/25**. Erasure returns the forecast to zero. [Variational proof and waveform loss](../../../../../lean/Enthymemata/TimeFrequency/CrossingHarmonic.lean)

**Declarations.** `full_energy`, `eliminate_history`, `minimizing_history`, `query_square`, `query_minimum`, `zero_age`, `age_increases`, `strength_rescale`, `swap_conjugacy`, `relabelled_minimum`, `pooled_summaries`, `pooled_loss`, `waveform_loss` and `unit_harmonic`.

**Verification.** The full harness built `CrossingHarmonic` and classified it as proof-closed. `#print axioms` on all 17 public theorems reported only `propext`, `Classical.choice` and `Quot.sound`.

### Doc changes owed

Record the physical anchor data alongside the reduced form. Give the zero-weight case when documenting the elimination.
