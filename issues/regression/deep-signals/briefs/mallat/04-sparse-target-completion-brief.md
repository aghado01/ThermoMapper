# 4. Which missing measurements does a sparse synthesis prior make predictable?

After [slice 3](03-held-back-measurement-brief.md), replace the waveform ball by an explicit synthesis model. Fix a known finite dictionary \(D\) in a real waveform space. Let \(\Sigma_s(D)=\{Da:\#\operatorname{supp}(a)\le s\}\), with arbitrary real amplitudes. The visible filters give \(Ax\), the teacher asks for \(t(x)=\langle b,x\rangle\), and the learner is never told the active support. Mallat's support-conditioned stability analysis motivates a test that ranges over every pair of allowed supports. [Mallat §§12.4.4 and 12.5.1](../../../../../../bibliotecha/codices/Mallat2008/mallat_ch12_sparsity_in_redundant_dictionaries.md) · [§13.3.1](../../../../../../bibliotecha/codices/Mallat2008/mallat_ch13_inverse_problems.md)

**Criterion and best constant.** Prove that \(\Sigma_s(D)-\Sigma_s(D)=\Sigma_{2s}(D)\) by partitioning each coefficient support. For every set \(T\) of at most \(2s\) atoms, write \(D_T\) for the synthesis map restricted to these columns. Show that the target is determined on every observation fiber exactly when
\[
\ker(A D_T)\subseteq\ker(b^\top D_T)
\quad\text{for every such }T.
\]
In finite dimensions this makes the target Lipschitz on the measured model. Prove that the smallest nonnegative Lipschitz constant is the maximum over \(T\) of the minimum \(\|w\|_2\) solving \((AD_T)^\top w=D_T^\top b\). Include zero columns, repeated atoms, the empty support, and a constant target. Each \(w\) is a certificate on a pair of supports. An implementable decoder sees only the measurements. Exact support recovery is a stronger objective.

**Sharp finite example.** Take four orthonormal synthesized packet atoms. In their coordinates use visible rows \(A x=(x_1+x_2+x_4,\ x_3+x_4)\) and target \(x_4\). On one-atom signals \(e_1\) and \(e_2\) are indistinguishable, while their target agrees. Compute the best constant \(K=1\) by enumerating pairs and give an attaining pair. On two-atom signals \(e_4\) and \(e_1+e_3\) give identical visible data and targets one unit apart. At this record any predictor incurs worst-case error at least \(1/2\). Unrestricted amplitudes allow scaling. Use actual linear combinations of the packet atoms as analysis filters. The same mask, dictionary and target are used throughout.

**Compressible signals.** Assume each admissible \(x\) lies within waveform norm \(\tau\) of an \(s\)-atom signal, and \(\|e\|\le\delta\). Derive a worst-case target bound
\[
K\delta+\bigl(K\|A\|+\|b\|\bigr)\tau.
\]
One route extends the scalar \(K\)-Lipschitz predictor from \(A(\Sigma_s)\) to the measurement space. Alternatively bound the target diameter on feasible fibers and use a midpoint. For the latter, supply the boundedness argument or intersect with a declared compact amplitude range before invoking slice 3. State which direction of the inequality survives under any chosen amplitude restriction. The result attributes a gain to sparse *waveform* approximation and gives its price when the exact support model is misspecified.
