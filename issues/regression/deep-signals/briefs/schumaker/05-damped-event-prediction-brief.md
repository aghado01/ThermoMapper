# 5. Can an operator-matched measurement predict an excited resonance?

Combine the [two-site oscillator result](01-resonance-interpolation-brief.md), [event measurements](03-two-event-moments-brief.md) and [noisy prediction argument](04-noisy-contour-prediction-brief.md). Let \(L=D^2+2\gamma D+(\gamma^2+\omega^2)I\), \(\gamma\ge0,\omega>0\), on \([0,1]\). Candidates are a homogeneous state plus at most two delayed Green functions with real amplitudes. They are continuous and each impulse produces a jump in the first derivative. Reuse the existing damped Green function, its ODE on each open piece, and its unit right derivative at onset. [Formalized oscillator basis](../../../../../lean/Lemmas/Spline/TrigonometricBSpline.lean) · [Schumaker, §§10.2–10.3](../../../../../../bibliotecha/codices/Schumaker2007/Schumaker_Ch10_L-Splines.md)

**Matched experiment.** Measure \(x(s),x(t)\) at two fixed distinct sites, and \(\int_0^1 x L^*\phi_j\) at the same four test functions as in slice 3, with \(L^*=D^2-2\gamma D+(\gamma^2+\omega^2)I\). Integrate by parts across actual pieces, allowing a state-reading site to coincide with a knot. The integrals recover the four weighted moments. Invert the moments and remove the forced response from the two state readings. Characterize identifiability of the residual homogeneous state and of a query \(r\) using slice 1. At a singular spacing the moments still recover the events, even as an invisible homogeneous oscillation can change a withheld value.

**Prediction rather than coordinate error.** For \(D=\sin(\omega(t-s))\ne0\) let \(\ell_s,\ell_t\) be the interpolation weights at \(r\), and \(G\) the causal Green function. The prediction after subtracting \(\ell_s x(s)+\ell_t x(t)\) uses the weighted atomic test
\[
K_r(k)=\frac{G(r-k)-\ell_sG(s-k)-\ell_tG(t-k)}{w(k)}.
\]
On the guarded family in slice 4, derive a bound of the form \((|\ell_s|+|\ell_t|)\eta+C\epsilon^{1/3}\) for pairwise state-reading and moment discrepancies \(\eta,\epsilon\le1\). State the dependence of \(C\) on damping, frequency, boundary guard, amplitude cap and interpolation weights. The translated Green functions are continuous with a derivative kink. Justify a smooth approximation with error \(O(\tau)\) and derivatives through order three bounded by \(O(\tau^{-2})\), or prove the needed test-function bound directly. Verify that any singular denominator has an actual observation ambiguity or identify it as a limitation of the bound.

**Misspecified operator.** Use a known nominal operator \(L_0\) to build the sensors and predict. If the true operator is \(L\), then \(L_0x=\sum_i A_i\delta_{k_i}+v\), where on the smooth pieces
\[
v=2(\gamma_0-\gamma)x'+[(\gamma_0^2+\omega_0^2)-(\gamma^2+\omega^2)]x.
\]
Bound \(\|v\|_1\) by the parameter errors and stated bounds on \(\|x\|_1,\|x'\|_1\). Account for both effects: each nominal moment acquires \(\int v\phi_j\), and the waveform acquires the distributed response \(G_0*v\). Its contribution to the residual at the query is at most \((1+|\ell_s^0|+|\ell_t^0|)\|G_0\|_{\infty,[0,1]}\|v\|_1\). Close with a single prediction bound for a nominal candidate fitting a perturbed true record. State the measurement tolerance and fit residual separately. Estimating \(\gamma,\omega\) from recordings would require another acquisition model.
