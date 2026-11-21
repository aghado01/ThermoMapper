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
