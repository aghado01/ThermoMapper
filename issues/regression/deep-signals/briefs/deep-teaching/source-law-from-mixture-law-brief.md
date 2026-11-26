# The law of one source from the law of a sum of two: square roots under convolution

Posed 2026-11-25. Queued for the Lean chip the same day at the user's request (asked "Queue the law-level brief for the Lean chip?", the user answered "Yes, queue it").

**Question.** [Unpaired linear views](unpaired-linear-views-brief.md) and [sparse sources shifted against each other](sparse-sources-relative-shifts-brief.md) worked with sets of admissible signals and closed in the negative: no product of source models is both identified and separable by a view, and the hull of a mixture model holds every split of the mixture. Both left laws open. Take two independent sources with one law p. The mixture s₁ + s₂ then has the law p ∗ p. Is p determined by p ∗ p? The decision it bears on: if it is, recordings of two talkers in one channel can teach the law of one talker with no separate-channel data; if it is not, they cannot, whatever the estimator.

**Answers posed for proof.**

- It depends on the group the amplitudes add in. Over real amplitudes every law with finitely many values is determined, with no condition, because the convolution algebra has no zero divisors. For general laws on ℝ^d it is enough that the set where the mixture's characteristic function is not zero is connected, or that the law has bounded support. A classical pair with heavy tails shows that some condition is needed.
- On a finite group, as for amplitudes in a finite field, it fails broadly. With u the uniform law, 2u − p is a second law with the same mixture whenever p ≠ u and no point carries more than twice the uniform mass, every subgroup gives the same construction with its own uniform law, and shifting one source against the other does not remove 2u − p. For a law that is a unit of the algebra the solutions are exactly the (1 − 2e) ∗ p over the idempotents e, and near the uniform law all of those of mass 1 are laws. The uniform law itself is determined, and so is a point mass when no element has order 2.
- The positive result uses the masses and uses one law. In ℤ two different sets can have one sumset, and two different pairs of laws can have one convolution.

This corrects the candidate offered when the brief was proposed, that p is determined once the mixture's characteristic function has no zeros. That holds on ℝ^d. On a finite group the same condition gives the full list of solutions and not uniqueness.

**Source.** The question for laws on ℝ is in the literature in this form. Norvidas, *A note on powers of the characteristic function* ([arXiv 2009.02777](https://arxiv.org/abs/2009.02777)), asks when two characteristic functions have one n-th power, takes the question from Ushakov's *Selected Topics in Characteristic Functions* (1999), gives a pair of periodic functions as the well-known example for even n, bounds the number of such functions through the connected components of the set where the function is not zero, and remarks that the normal, Laplace, Poisson and Cauchy laws give the trivial class. It was read in a rendering that drops formulas: the pair is taken here to be the triangle pair of part 5, which was then verified on its own (G7), and the exact form of the bound was not read. For bounded support the route in the inverse-problems literature is Titchmarsh's convolution theorem: Hofmann, Werner and Deng ([arXiv 2212.06534](https://arxiv.org/abs/2212.06534), abstract only) prove that a function on the unit cube is fixed up to sign by its autoconvolution. Yeredor ([arXiv 1007.2071](https://arxiv.org/abs/1007.2071), abstract only) treats several mixtures over a prime field observed jointly, a different setting, and finds the model identifiable exactly when no source is uniform. Wisdom and coauthors' mixture invariant training ([arXiv 2006.12701](https://arxiv.org/abs/2006.12701), held under `gauntlet/voice-models`) trains separation from mixtures alone; its source has no identification statement (its four uses of "identif" or "unique" concern the order of the outputs and repeated source clips). Parts 1 to 4 are the coordinating session's, worked by hand as standard algebra with no source consulted. Recalled and not consulted: Raikov's theorem that a factor of an analytic characteristic function is analytic (Lukacs, *Characteristic Functions*), the classical route to the bounded case.

**Conventions.**

- G is a commutative group written additively: the group the signals add in. For signals on cells with values in K it is the functions from cells to K.
- ℝ[G] is the finitely supported real functions on G with convolution, Mathlib's `AddMonoidAlgebra ℝ G`. δ_g is the point mass at g, the mass of p is the sum of its values, a ring homomorphism to ℝ, and p̃(g) = p(−g).
- A *law* is a p in ℝ[G] with every value ≥ 0 and mass 1, which on a finite type is `Probability` of [UnpairedModels.lean](../../../../../lean/Enthymemata/TimeFrequency/UnpairedModels.lean). Independent sources with laws p and q have a sum with law p ∗ q.
- A *root* of p is a q in ℝ[G] with q ∗ q = p ∗ p. A *twin* of a law p is a law q ≠ p that is a root of p. A law is *determined* when it has no twin.
- An *idempotent* is an e with e ∗ e = e. In part 4, G is finite with n elements, u is the uniform law and u_H the uniform law on a subgroup H.
- For an automorphism T of G, (T p)(g) = p(T⁻¹ g), the law of T s when s has law p.
- In part 5, E is a finite-dimensional real inner product space, μ and ν are Borel probability measures on it, μ ∗ ν is Mathlib's `Measure.conv` and the characteristic function is `charFun`.

1. **The algebra of roots.** R is a commutative ring.
   - If e is idempotent then (1 − 2e)² = 1, so ((1 − 2e)·p)² = p² for every p.
   - If 2 is a unit, e ↦ 1 − 2e is a bijection from the idempotents to the elements of square 1.
   - If p is a unit, then q² = p² exactly when q = ε·p for some ε with ε² = 1. With 2 a unit this is q = (1 − 2e)·p for an idempotent e, and e is unique.
   - If R has no zero divisors, q² = p² exactly when q = p or q = −p.
   - For every commutative group G, ℝ[G] has no nilpotents: d ∗ d = 0 forces d = 0. The value of d ∗ d̃ at 0 is the sum of the squares of d, the reflection respects convolution, and s = d ∗ d̃ has s̃ = s and s ∗ s = 0, so the squares of s sum to 0.
   - An idempotent e of ℝ[G] has ẽ = e, and the sum of its squares is e(0) ≤ 1. For a = e − e ∗ ẽ, a ∗ ã = 0.
2. **Laws on any commutative group.**
   - Supports add: for p and q with every value ≥ 0, the support of p ∗ q is the set of sums of a point of each support. So the support of the mixture's law is the sum of the supports of the source laws, and the set-level theory of the last two briefs is what is left of this one when the masses are forgotten.
   - (δ_a ∗ p) ∗ (δ_a ∗ p) = δ_(a+a) ∗ (p ∗ p), and p is determined exactly when δ_a ∗ p is. If t + t = 0 then δ_t ∗ p is a root of p.
   - A law q with q ∗ q = δ_g is δ_h for an h with h + h = g. So δ_g is determined exactly when no t ≠ 0 has t + t = 0.
3. **Amplitudes without torsion.** G has unique sums, Mathlib's `UniqueSums`: ℤ, and every module over ℚ, so every real vector space.
   - Every root of p is p or −p, and every law is determined. More, if p and q have every value ≥ 0, p ≠ 0 and q ∗ q = p ∗ p, then q = p. A twin has finitely many values by definition; a law with infinitely many values cannot have the mixture p ∗ p either, since supports add, and this is not asked.
   - Attempt, m sources: for laws p and q and m ≥ 1, if the m-fold convolutions agree then p = q. Over ℂ the difference of m-th powers factors through the m-th roots of unity, and a root of unity times p has every value ≥ 0 only if it is 1.
   - Sets are not determined. In ℤ, {0, 1, 3, 4} and {0, 1, 2, 3, 4} have the sumset {0, …, 8}, and the uniform laws on them have different mixtures.
   - Two unknown laws are not determined. On ℤ, with U the uniform law on a set, U{0, 1} ∗ U{0, 2, 4} = U{0, 1, 2} ∗ U{0, 3} = U{0, …, 5}, and neither pair is the other reordered or translated.
4. **Finite groups.**
   - u_H ∗ u_H = u_H, the value of u_H ∗ p at g is the average of p over the coset g + H, and u ∗ p is u times the mass of p.
   - Twins from subgroups. For a law p and a subgroup H, q = 2·u_H ∗ p − p has mass 1 and q ∗ q = p ∗ p. It is a law exactly when p(g) is at most twice the average of p over g + H for every g, and q = p exactly when p is constant on the cosets of H. At H = G: every law p ≠ u with every value ≤ 2/n has the twin 2u − p. At |H| = 2, q is p translated by the nonzero element of H.
   - The uniform law is determined. More, the only real q of mass 1 with q ∗ q = u is u. With d = q − u, d ∗ d = 0.
   - Attempt: the laws q with q ∗ q = u_H are exactly the uniform laws on the cosets a + H with a + a ∈ H. So u_H is determined exactly when a + a ∈ H implies a ∈ H. Supports add, which puts q on one such coset, and after a translation the last bullet's argument applies with u_H for u.
   - Shifts keep the twins. For an automorphism T of G with T(H) = H and any p, (2·u_H ∗ p − p) ∗ T(2·u_H ∗ p − p) = p ∗ T p. So when the views are s₁ + T_j s₂ for automorphisms T_j that each map H onto itself, the law of every view is the same for the source law p and for 2·u_H ∗ p − p. With H = G this is every family of automorphisms: on cells with values in a finite field, every family of shifts in time.
   - Laws that are units. If p is a unit of ℝ[G], its roots are exactly the (1 − 2e) ∗ p with e idempotent, each from one e, and the root has mass 1 − 2·(mass of e) with the mass of e in {0, 1}. So the roots of mass 1 are the (1 − 2e) ∗ p with e of mass 0. On a finite group p is a unit exactly when no character vanishes on it; this equivalence is not asked.
   - Near the uniform law positivity removes nothing. If |p(g) − 1/n| ≤ 1/(n·(1 + 2·√n)) for every g and e is an idempotent of mass 0, then (1 − 2e) ∗ p is a law. This uses part 1's last bullet: the absolute values of 1 − 2e sum to at most 1 + 2·√n. So a law that is a unit and this close to u has the twin (1 − 2e) ∗ p for every e ≠ 0 of mass 0.
   - Attempt: ℝ[ZMod n] has exactly 2^(⌊n/2⌋ + 1) idempotents, of which 2^⌊n/2⌋ have mass 0. So a law on ZMod n that is a unit and within the last bullet's distance of u has exactly 2^⌊n/2⌋ − 1 twins.
5. **Real amplitudes: laws on ℝ^d.**
   - If μ ∗ μ = ν ∗ ν and the set of t where the characteristic function of μ ∗ μ is not 0 is connected, then μ = ν. In particular when it has no zeros. On that set the two characteristic functions are continuous with equal squares and agree at 0, so they agree; off it both vanish.
   - Attempt, m sources: the same with the m-fold convolutions, a continuous map from a connected set to the m-th roots of unity being constant.
   - Attempt, bounded support. On ℝ, if μ gives mass 1 to [−M, M] and μ ∗ μ = ν ∗ ν, then ν gives mass 1 to [−M, M] and μ = ν. Mass of ν beyond M would put mass of ν ∗ ν beyond 2·M. Both laws then have entire moment generating functions with equal squares, and of two entire functions with product 0 one is 0. Then on E through the one-dimensional images under ⟨t, ·⟩.
   - Attempt, last in order: the condition cannot be dropped. On ℤ let a(k) = 4/(π²·k²) for odd k and 0 otherwise, and let b(0) = 1/2, b(x) = 8/(π²·x²) for x ≡ 2 mod 4 and 0 otherwise. Both are laws, a ≠ b, and a ∗ a = b ∗ b = c with c(0) = 1/3, c(m) = 8/(π²·m²) for even m ≠ 0 and c(m) = 0 for odd m. Their characteristic functions are a triangle wave and its absolute value. A proof without Fourier series: 1/(j²·(m − j)²) = (1/m²)·(1/j² + 1/(m − j)²) + (2/m³)·(1/j + 1/(m − j)), the last bracket sums to 0 over odd j when m is even, and the sums of 1/k² and 1/k⁴ over odd k ≥ 1 are π²/8 and π⁴/96.

**Checked before posing.** Thirteen finite groups: ZMod n for n from 2 to 9, and the products of orders 2·2, 2·4, 3·3, 2·2·2 and 2·3. Convolutions were computed from the addition table. Gates, sizes and tolerances were fixed before the first run, with seed 20261201. All seven gates passed on the first run.

| Gate | Claim | Size |
| --- | --- | --- |
| G1 | Part 1's first and last bullets on idempotents built from sets of characters closed under conjugation; their number, 2^(⌊n/2⌋ + 1) on ZMod n | 504 idempotents, 10,080 squares, worst error 1e-15 |
| G2 | Part 4, unit laws: the real roots of mass 1, found by trying every sign pattern on the character values, are the (1 − 2e) ∗ p with e of mass 0 | 260 laws. On the 7 groups of at most 6 elements, 2,800 Newton runs on q ∗ q = p ∗ p from random starts all converged, each to plus or minus a listed root |
| G3 | Part 4: twins from subgroups, the uniform law, the law roots of u_H, and part 2's point masses | 61 subgroups, 3,050 twins, 79 point masses |
| G4 | Part 4, near the uniform law; and 2u − p | 1,300 laws at the stated distance, lowest value of a root 0.71/n; 1,300 twins |
| G5 | Part 4, shifts keep the twins, for every automorphism and every subgroup it maps onto itself | 259 automorphisms, 4,820 checks |
| G6 | Part 3 in exact rational arithmetic: p recovered from p ∗ p by a recursion from the lowest point; the same for 3 and 4 sources; sets against laws; the two-law witness | 200 laws on ℤ, 50 on ℤ², 200 with 3 or 4 sources; 18 sumsets shared by 54 of the 255 nonempty subsets of {0, …, 7}, the squares of their uniform laws all different |
| G7 | Part 5's last bullet, sums truncated at \|j\| ≤ 2·10⁶ + 1 | masses within 2e-7 of 1; a ∗ a and b ∗ b within 6e-17 of c at the 41 even m with \|m\| ≤ 40 |

Limits of the check. The finite-group gates build idempotents and list roots through characters; the only check of completeness that uses no transform is Newton's, on at most 6 elements, and it found every root for 58 of 140 laws, which is a record and was not a gate. The count 2^⌊n/2⌋ was checked for n ≤ 9. G4's lowest value shows the stated distance is not sharp. Nothing in part 5's first three bullets was checked numerically, the arguments being topological and analytic. Nothing here bears on stability or on sample size.

**Where Mathlib stands**, as found in the repository's copy on 2026-11-25: `eq_or_eq_neg_of_sq_eq_sq`; the `NoZeroDivisors` instance for a group algebra over a type with unique sums (`Algebra/MonoidAlgebra/NoZeroDivisors.lean`) and `TwoUniqueSums` for modules over ℚ (`Algebra/Group/UniqueProds/VectorSpace.lean`); `charFun_conv`, `continuous_charFun`, `Measure.ext_of_charFun`, `charFun_dirac`, `charFun_gaussianReal`; `IsPreconnected.eq_of_sq_eq` and `IsPreconnected.constant_of_mapsTo`; `analyticOnNhd_complexMGF` and `AnalyticOnNhd.eq_zero_or_eq_zero_of_mul_eq_zero`; `IsPrimitiveRoot.pow_sub_pow_eq_prod_sub_mul`. No reflection or star on the group algebra was found.

**Acceptance.** Part 1 in any commutative ring, its last two bullets for any commutative group. Part 2 for any commutative group. Part 3's first, third and fourth bullets. Part 4 on any finite commutative group, apart from its two attempts. Part 5's first bullet. Attempt and report, in this order: bounded support on ℝ and then on E; m sources in parts 3 and 5; the law roots of u_H; the count on ZMod n; the triangle pair. Read each hypothesis set for satisfiability and give an instance:

- Part 1, unit bullet, and part 4, unit laws: on ZMod 3 the point mass δ_g is a unit and its roots of mass 1 are δ_g and 2u − δ_g, which has a negative value, so positivity can remove a root; and p = (1/2, 1/2, 0) is a unit with the twin 2u − p = (1/6, 1/6, 2/3).
- Part 2, point masses: on ZMod 2, δ_0 and δ_1 are twins; on ZMod 3 every point mass is determined.
- Part 3: a law on ℤ and a law on a real vector space, to show that the instances are found.
- Part 4, shifts: G the functions from ZMod n to ZMod 2, T a shift in time, p the uniform law on a set holding at least half of G and not all of it.
- Part 5, first bullet: a point mass and a Gaussian law on ℝ.

**For the report.** Say plainly what this settles and what it leaves.

- It settles: whether mixtures alone fix the law of one source depends on the group the amplitudes add in. For real amplitudes with finitely many values, with bounded support, or with a connected set of nonzero frequencies, they do. On a finite group they do not in general, and the twins are listed exactly for unit laws.
- It settles: the no-zeros candidate is right on ℝ^d and wrong on finite groups. A law-level check over a finite field therefore says nothing about real amplitudes, unlike the set-level statements of the last two briefs, which hold over any field.
- It settles: the positive result is about masses and about one law. Sets are not determined by sumsets, and two unknown laws are not determined by their convolution.
- What it changes: when p is determined, so is the conditional law of the pair given the mixture, with weight p(x)·p(y − x)/(p ∗ p)(y) on the split of y into x and y − x. So mixtures alone fix the best separator in the mean, although by the last two briefs no view separates exactly.
- It leaves: stability and sample size, the autoconvolution problem being ill-posed in the inverse-problems literature. Dependence between the talkers, where the pair's law is not a product. Two channels observed jointly. The roots of a law that is not a unit on a finite group. Laws on ℝ^d that meet neither sufficient condition.

**Suggested modules.** `Enthymemata/TimeFrequency/MixtureLawRoots.lean` for parts 1 to 4 and `Enthymemata/TimeFrequency/MixtureLawMeasures.lean` for part 5. Neither needs the modules of the last two briefs.

**Working rules.** Those of the [speech and hearing sequence](../speech-hearing/README.md): the report is appended to this brief, lists each change from the posed form, gives each result's axiom set as printed, and ends in a **Methods** section; no file under `docs/` is touched; each step ends with a fresh-eyes review; a result whose hypotheses cannot hold is reported as such, not as proved.

**For a later brief.** None of these is worked. Which dependence between two sources keeps the law of one determined by the law of the mixture. Two channels with crosstalk observed jointly, where the classical results are those of independent component analysis. Rates for the square root of a law. On a finite group, whether shifts of a source whose law is not stationary remove the twins that do not come from a subgroup.
