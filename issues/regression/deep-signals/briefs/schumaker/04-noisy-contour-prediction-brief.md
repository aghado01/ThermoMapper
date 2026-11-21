# 4. How predictable is a contour when two events nearly coincide?

Use the [six waveform measurements](03-two-event-moments-brief.md) on \([0,1]\). Fix \(0<\rho<1/2\) and \(M>0\). Each signal has at most two distinct knots in \([\rho,1-\rho]\), with signed jumps \(|A_i|\le M\) and arbitrary affine background. Allow arbitrarily close knots and arbitrarily small nonzero jumps. The target is a withheld waveform value. Polynomial interpolation of a smooth test function on the union of two supports is an established technique in moment comparison. The requested result is for the specific signed waveform measurements, boundary observations and hinge target. [Wu and Yang, moment comparison](https://arxiv.org/abs/1807.07237) · [Schumaker, divided differences](../../../../../../bibliotecha/codices/Schumaker2007/Schumaker_Ch02_Preliminaries.md)

**Upper bound to settle.** Let two candidates differ by at most \(\eta\) at each endpoint and at most \(\epsilon\) in each of the four moment coordinates. Target
\[
\sup_{r\in[0,1]}|x(r)-y(r)|\ \le\ \eta+C(\rho,M)\epsilon^{1/3}
\qquad(0<\epsilon\le1).
\]
Give a computable bound on the constant, uniform in the positions and in the target time. For two candidates fitting one noisy observation, convert the sensor tolerances into pairwise tolerances.

**Proof route.** Subtract the line interpolating the endpoints. The remaining value at \(r\) is the integral of
\[
H_r(k)=\frac{(r-k)_+-r(1-k)}{w(k)}
\]
against \(\sum_i b_i\delta_{k_i}\). The difference of two such measures has at most four distinct support sites and bounded total variation. Replace \(z_+\) by \((z+\sqrt{z^2+\tau^2})/2\) for \(0<\tau\le1\). On the guarded interval the uniform error is \(O_\rho(\tau)\), while the first three derivatives of the smoothed test function, and its value, are bounded by \(O_\rho(\tau^{-2})\). Interpolate the smoothed function at the distinct sites of the difference using degree at most three. Bound the Newton coefficients by derivative bounds and convert to the monomial basis on \([0,1]\). This step must be uniform as sites merge. The resulting moment error is \(O_\rho(\epsilon\tau^{-2})\); choose \(\tau=\epsilon^{1/3}\). Include empty and shorter supports. An equivalent proof with explicit inequalities is welcome.

**Sharpness at a fixed query.** Fix \(r=1/2\), an amplitude \(0<a\le M/3\), and small \(h>0\). Compare one contour with positive jumps \(a,3a\) at \(r-h,r+h\) against another with positive jumps \(3a,a\) at \(r,r+2h\). Use the same initial line. Their endpoint values agree and their values at \(r\) differ by \(ah\). Each moment difference is a signed third finite difference of \(w(k)k^j\), of size at most \(a h^3\sup |(w(\cdot)(\cdot)^j)'''|\). Use the common midpoint of the two measurement vectors to lower-bound worst-case absolute prediction error with adversarial sensor noise. An exponent greater than \(1/3\) cannot hold uniformly, even for positive jumps. The claim leaves room for stronger results with a minimum event spacing.

**Closure.** Pair the lower witness with a constructive uniform upper proof or give the corrected best boundary reached. Explain separately what happens to event localization: an arbitrarily weak event can move a fixed distance while changing the waveform arbitrarily little. The requested noise bound controls a sample of the predicted contour.
