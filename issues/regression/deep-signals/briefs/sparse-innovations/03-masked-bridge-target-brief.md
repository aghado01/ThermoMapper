# 3. Can a perfect interpolation rule discard the source law?

Proposed after [excitation identification](02-innovation-law-brief.md). Chapter 10 computes posterior means for first-order processes, including a three-point Lévy example. For unsupervised learning, a different question matters. Does achieving the minimum possible prediction error for a missing sample force a code to carry any information about its source? [Chapter 10, §10.4](../../../../../../bibliotecha/codices/Unser2014/unser_ch10_recovery_of_sparse_signals.md) · [Existing predictive-information theorem](../predictive-information-in-audio-brief.md)

**Same training records for both targets.** Draw a hidden source \(s\in\{A,B\}\) with equal probability. Generate a three-sample path \((0,U_1,S)\), where \(S=U_1+U_2\) and the two increments are iid conditional on \(s\). Let \(D=2U_1-S\), the signed deviation of the midpoint from linear interpolation in doubled units. The training target is calculated from the recorded path. Give the encoder an independent reference snippet \(R\) from the same source and give the head the endpoint parity \(B_0=(-1)^S\). The encoder receives no source name or held-out midpoint. Compare predicting \(D\) and \(D^2\) under squared loss with exactly these inputs.

**A common optimum.** Conditional exchangeability of the two increments gives \(\mathbb E[D\mid S,R]=0\). Even with the full endpoint visible, \(\mathbb E[U_1\mid S,R]=S/2\). Thus the constant encoder is population-optimal for the signed-deviation task. Prove this on the actual paired-source experiment, including the coarser endpoint-parity protocol.

**Two excitation laws with matched controls.** Use symmetric compound-Poisson jumps of sizes \(1,2,3\), with respective rates \((2,3,1)/8\) for A and \((1,1,2)/8\) for B. Both give increment variance \(23/8\), identical endpoint parity laws with \(r=\mathbb E[B_0]=e^{-3/2}\), and identical unconditional \(\mathbb E[D^2]=23/4\). Compute instead \(C_s=\mathbb E[D^2 B_0\mid s]\). The drafting values are \(C_A=r/4\) and \(C_B=-15r/4\). One route differentiates the joint characteristic function of \(S,D\) at frequency \((\pi,0)\). Another uses Poisson parity identities. All required moments exist.

**Learning claim.** At parity \(b\in\{-1,1\}\), establish the source-specific target mean \(m_s(b)=(23/4+b C_s)/(1+b r)\). Use one additional independent increment \(U'\) to generate a one-bit reference \(R\in\{-1,1\}\) with \(\Pr(R=1\mid U')=(1+\cos(\pi U'/2))/2\). Its mean is \(e^{-9/8}\) under A and \(e^{-5/8}\) under B. Let \(p_R=\Pr(A\mid R)\), and let \(Z=e(R)\) be a frozen code with \(p_Z=\Pr(A\mid Z)\). Target the following excess Bayes risk for predicting \(D^2\) from the code and parity relative to the reference and parity.

\[
\mathbb E[(p_R-p_Z)^2]\;\sum_{b=\pm1}\Pr(B_0=b)[m_A(b)-m_B(b)]^2.
\]

Verify that the multiplier reduces to \(16r^2/(1-r^2)>0\) and that the explicit reference gives strictly positive gain over a constant code. Because the parity law agrees across sources, parity alone reveals no source identity. A successful proof gives an actual missing-sample target for which a shared-source reference has measurable value, alongside an optimal target that can discard it. Report any observation of the endpoint needed at training or deployment. This is a population statement with known pair membership.
