# 1. From half-period uniqueness to the error on a withheld value

First slice of [Spline observations](../schumaker-spline-observations-brief.md). Start with the existing sine determinant and damped homogeneous solutions. Schumaker's Example 2.28 and Theorem 10.5 supply the context for the endpoint in Example 10.4. [Chapter 2](../../../../../../bibliotecha/codices/Schumaker2007/Schumaker_Ch02_Preliminaries.md) · [Chapter 9, Theorem 9.1](../../../../../../bibliotecha/codices/Schumaker2007/Schumaker_Ch09_Tchbycheffian_Splines.md) · [Chapter 10](../../../../../../bibliotecha/codices/Schumaker2007/Schumaker_Ch10_L-Splines.md) · [Existing collocation and Green-function lemmas](../../../../../lean/Lemmas/Spline/TrigonometricBSpline.lean)

**Interval obligation.** In the span of \(\cos t,\sin t\), show that on \([0,\pi]\) the two endpoint values do not determine the midpoint. On \([0,\pi)\) every distinct ordered pair determines the function, yet every nonzero member has a zero on that interval. Thus no basis has a strictly positive first function. On a shorter closed interval centered at \(c\), the basis \((\cos(t-c),\sin(t-c))\) has positive first member and Wronskian one. On \((0,\pi)\) use \((\sin t,-\cos t)\). Express the distinction between the T property and admitting an extended complete basis using these concrete two-dimensional predicates.

**Observable target.** Let \(u(v)=e^{-\gamma v}(A\cos\omega v+B\sin\omega v)\), with known \(\gamma\ge0,\omega>0\), unrestricted real \(A,B\), observed times \(s<t\), and fixed query \(r\). Put \(D=\sin(\omega(t-s))\). For \(D\ne0\), derive

\[
u(r)=\ell_su(s)+\ell_tu(t),\qquad
\ell_s=e^{-\gamma(r-s)}\frac{\sin(\omega(t-r))}{D},\qquad
\ell_t=e^{-\gamma(r-t)}\frac{\sin(\omega(r-s))}{D}.
\]

If each observed amplitude carries arbitrary error of magnitude at most \(\epsilon\), prove the minimax absolute prediction error is exactly \(\epsilon(|\ell_s|+|\ell_t|)\). For the lower bound construct opposite homogeneous states whose noisy observations can both be zero. At \(D=0\), classify the query: \(u(r)\) is still determined exactly from noiseless data iff \(\sin(\omega(r-s))=0\). Otherwise find an invisible state and scale it to make the target unbounded.

**Closure witness.** With zero damping, \(r=(s+t)/2\), and \(0<\theta=\omega(t-s)<\pi\), the amplification should be \(1/\cos(\theta/2)\). It approaches one for short spacings and diverges at a half-period. Explain why ill-conditioning of the full state can coexist with accurate interpolation at some query times. Export the two query weights and the singular-query test for slice 5.
