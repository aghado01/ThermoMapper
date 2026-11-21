# 4. Does a heat-kernel GP preserve the useful history preference?

Use the anchored graphs of [slice 2](02-harmonic-history-influence-brief.md) and the scoring law of [slice 3](03-reliability-and-forgetting-brief.md). He et al. use a heat-kernel covariance estimated on the observed domain for GP prediction. Here we can study its prediction exactly on three retained patches. This is a proposed finite comparison inspired by their method. [He et al., §§3.1 and 5.3](../../../abmrs-bamrs/papers/10.1093.jrsssb-qkaf057.md)

## Fix the operator and the observations

Order the boundary vertices as \((q,a_+,a_-)\). For history \(R=+1\), let \(L_+\) be the combinatorial Laplacian of the reduced star with conductances \(c+g\) from \(q\) to \(a_+\) and \(c\) from \(q\) to \(a_-\), for \(c>0,g=\rho d\ge0\). For \(R=-1\), conjugate by the anchor swap. Define \(K_R(\tau)=\exp(-\tau L_R)\), diffusion time \(\tau\ge0\), prior mean zero and unit covariance amplitude. Observe the anchor vector \(y_A=(1,-1)^\top\) with GP noise variance \(\eta>0\) per anchor. The estimated signed query is

\[
\mu_R=K_R[q,A]\,(K_R[A,A]+\eta I_2)^{-1}y_A .
\]

The target block stays masked during graph construction and conditioning. The graph is reduced **before exponentiation**. Exponentiating a full four-vertex operator and then restricting the covariance defines a separate experiment. Keep diffusion time \(\tau\), acoustic age through \(\rho\), and any SPC temperature used to propose affinities distinct.

## Proof obligations

1. Establish invertibility of the noisy anchor block, the sign-swap identity \(\mu_-=-\mu_+\), and zero prediction for the symmetric graph \(g=0\) and at \(\tau=0\). Derive an exact finite-dimensional expression for \(k=\mu_+\), or certified bounds tight enough to resolve sign and risk on an explicit parameter range. A matrix-function proof and a verified three-eigenvalue calculation are both suitable.
2. Establish or correct the proposed first-order coefficient \(\partial_\tau\mu_+(0)=g/(1+\eta)\). For \(g>0\), obtain a nonempty interval of positive diffusion times with \(k>0\). Supply either a computable endpoint or a certified finite operating point so a probe can test the result. Handle the long-diffusion limit for fixed \(\eta>0\): on the connected graph the covariance approaches the projector onto constants and the two opposite anchor values should cancel. A claim of positive gain for all diffusion times would require a separate proof.
3. Score \(kR\) using \(G(k)=2m(2p-1)k-k^2\). Compare its gain with harmonic strength \(s\) on the **same** history and graph. For a reproducible starting case use \(c=u=v=\rho=\eta=1,\ m=p=1,\ \tau=1/4\). A floating-point drafting check gave \(k\approx0.04369129\) and \(G(k)\approx0.08547365\), compared with harmonic gain \(9/25\). Certify, for example, \(0.0436<k<0.0438\), or correct the target and locate the discrepancy. Compare the history swap and erased cue at that time. A small GP posterior variance is a property of the assigned model; the held-back loss supplies the accuracy comparison.

**Acceptance.** Return a checked finite prediction, an analytic sign or failure boundary, and one numeric probe target with a certified interval or exact value. The result concerns a GP teacher conditional on specified graph weights. Document which additional assumptions would be needed to transfer it to estimated SPC or Mapper affinities. Full FLGP approximation, general persistent-Laplacian infrastructure and empirical audio performance are separate questions.
