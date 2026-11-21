# 3. How much of a held-back coefficient do the visible filters determine?

Use finite real Euclidean spaces. A same-clip teacher measures \(t(x)=\langle b,x\rangle\). The learner sees \(y=Ax+e\), with known linear rows \(A\) and deterministic \(\|e\|\le\delta\), where \(\delta\ge0\). For a nonempty compact waveform class \(M\), measure worst-case absolute scalar error over all \(x\in M\) and all allowed errors. The predictor can be any function of \(y\). This is an unrestricted performance baseline for choosing a teaching view. [Mallat's frame consistency theorem](../../../../../../bibliotecha/codices/Mallat2008/mallat_ch05_frames.md) · [Missing-data model, §13.3.3](../../../../../../bibliotecha/codices/Mallat2008/mallat_ch13_inverse_problems.md)

**Sharp target.** Prove
\[
R_\delta(M)=\tfrac12\max\{|\langle b,x-x'\rangle|:x,x'\in M,\ \|A(x-x')\|\le2\delta\}.
\]
The midpoint of the two noiseless measurements is admissible for both waveforms. For the opposite inequality, predict the midpoint of the minimum and maximum target values on each nonempty feasible fiber. Assign any value on an empty fiber. This distinguishes one sensor tolerance from the two tolerances in the pair test.

**Redundancy control.** On the unit ball at zero noise, obtain exactly \(\|b-P_{\operatorname{row}A} b\|\), including \(b\) in the row space. Use the opposite unit residual directions when the residual is nonzero. Give one redundant finite analysis bank on three orthonormal packet coordinates. Visible rows \(e_1,e_2,(e_1+e_2)/\sqrt2\) exactly determine a hidden \((e_1-e_2)/\sqrt2\) reading, whereas hiding the \(e_3\) reading yields risk one. Interpret all rows as inner products with synthesized filters. Compare with the existing [projected-energy and row-space work](../approach-brief.md).

**Model restriction.** Characterize a \(K\)-Lipschitz target function on \(A(M)\) by the inequality \(|\langle b,x-x'\rangle|\le K\|A(x-x')\|\) for all pairs in \(M\). This permits different waveforms with identical visible data and equal target. It gives \(R_\delta(M)\le K\delta\) for the optimal scalar predictor. On the unit-ball intersection with the plane \(x_3=x_1\), the hidden \(e_3\) value is predictable from the preceding visible bank. Produce an unequal-target collision on the unrestricted ball. [Existing generator-isometry results](../../../../../lean/Enthymemata/GenerativePrior/IsometryCondition.lean)

**Closure.** Deliver a mask whose low loss follows from a linear identity, one whose loss improves through a prior, and the sharp noisy formula encompassing both. This single-clip analysis is the input to the [sparse-prior slice](04-sparse-target-completion-brief.md). Cross-turn prediction requires the separate stochastic experiment in [slice 2](02-predictive-information-by-scale-brief.md).
