# Slice 4 — a state that moves toward a target

**Question.** A hidden state moves a fixed fraction of the way toward a target at every frame. How far does it get in a short segment, how early can the target be read off its path, and how long is it remembered once it is observed in noise?

**Source.** Ogunfunmi et al. (2015), chapter 6 (Deng and Togneri), the hidden dynamic model (6.8): z(k+1) = Φ_s·z(k) + (I − Φ_s)·T_s + w(k), with Φ_s diagonal and T_s the target of phone regime s. The coefficient range comes from chapter 10 (Paliwal and Schwerin), §10.1: modulation frequencies from 1 to 16 Hz carry speech, most of all 4 Hz.

**Conventions.** One coordinate within one regime, in S27's symbols: x_{t+1} = a·x_t + (1 − a)·u + w_t, with coefficient 0 < a < 1 and target u. Put κ = −log a. Parts 1 to 3 are about the path without noise unless they say otherwise.

1. **Centring.** e_t = x_t − u satisfies e_{t+1} = a·e_t + w_t, the state equation of S27. Without noise x_t = u + a^t·(x_0 − u). With noise x_t = u + a^t·(x_0 − u) + Σ_{s<t} a^(t−1−s)·w_s.
2. **Reach.**
   - After n frames x_n = a^n·x_0 + (1 − a^n)·u.
   - Let the target alternate between +u and −u, n frames each. There is exactly one path that repeats with that period. Its segments end at ±u·(1 − a^n)/(1 + a^n) = ±u·tanh(n·κ/2). The reach (1 − a^n)/(1 + a^n) increases strictly in n and tends to 1.
   - So that periodic path reaches a fraction θ ∈ (0, 1) of its target exactly when a^n ≤ (1 − θ)/(1 + θ).
3. **Reading the target early.**
   - With a known, two samples k ≥ 1 frames apart give the target: u = (x_k − a^k·x_0)/(1 − a^k). If each sample is in error by at most η, the value so computed is in error by at most η·(1 + a^k)/(1 − a^k) = η·coth(k·κ/2), and that is attained.
   - With a unknown, three successive samples with x_1 ≠ x_0 give both: a = (x_2 − x_1)/(x_1 − x_0) and u = x_2 − (x_2 − x_1)²/(x_2 − 2·x_1 + x_0), which is Aitken's extrapolation. State it as identifiability: two triples (a, u, x_0) and (a′, u′, x_0′) with a ≠ 1 whose paths agree at frames 0, 1 and 2, with x_1 ≠ x_0, are equal. When x_0 = u the path is constant, the target is known and a is not determined.
4. **The coefficient range.** f ↦ exp(−2π·f·Δt) is strictly decreasing, so corner frequencies in [f_lo, f_hi] correspond exactly to coefficients in [exp(−2π·f_hi·Δt), exp(−2π·f_lo·Δt)]. Check values at a 10 ms step, as intervals: 16 Hz gives a in (0.365, 0.367), 4 Hz gives (0.777, 0.779), 1 Hz gives (0.939, 0.940). At the 4 Hz value the reach of part 2 with eight frames per segment is about 0.764 and the one-frame error factor of part 3 is about 8.0; the factor is about 2.15 at 16 Hz and 31.8 at 1 Hz. State these as intervals if cheap.
5. **Memory under observation.** With y_t = x_t + v_t, the centred chain is S27 with 0 < a < 1. Cite its results in `ScalarKalman.lean` to state that the filter's coefficient C satisfies 0 < C < a, so an observation k frames old has weight K·C^k and the estimate forgets faster than the state moves. Instance: a = 1/2, q = 7/8, r = 1 gives Π = 1, K = 1/2, P = 1/2 and C = 1/4.

**Acceptance.** Parts 1 to 3 and 5 proved, with the uniqueness in part 2 and the attainment in part 3. Part 4 proved with its check values. Check the trivial cases: n = 0 gives reach 0, and a path that starts at its target stays there.

**Suggested module.** A sibling of [ScalarKalman.lean](../../../../../lean/Enthymemata/HiddenState/ScalarKalman.lean), for example `TargetDirectedState.lean`.

**For a later brief.** The target as a second, constant state, which needs the vector form of S27. Targets that switch with a hidden regime, joining this slice to S23–S26. The target read from n noisy samples by least squares. The hidden dynamic model without process noise as a piecewise-affine generator in the sense of S41, one piece per sequence of regimes and durations.
