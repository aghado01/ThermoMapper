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

## Report (Lean chip, 2026-11-25)

Every firm item is proved without `sorry`, and four of the five attempts: bounded support on ℝ and on E, m sources in parts 3 and 5, the law roots of u_H, and the count on ZMod n. The triangle pair, last in order, was not attempted. No statement failed as posed. Two results came out stronger than posed: on a group with unique sums, nothing about positivity is used, and the m-source result needs no roots of unity.

**Checks.**
- Three new modules in the TimeFrequency barrel, 182 declarations in all: 134 in MixtureLawRoots, 22 in MixtureLawCyclicIdempotents, 26 in MixtureLawMeasures.
  - `Enthymemata/TimeFrequency/MixtureLawRoots.lean`: parts 1 to 4.
  - `Enthymemata/TimeFrequency/MixtureLawCyclicIdempotents.lean`: the count on ZMod n. It is separate because it imports Mathlib's discrete Fourier transform.
  - `Enthymemata/TimeFrequency/MixtureLawMeasures.lean`: part 5.
- The barrel builds with 0 warnings (3802 jobs), the lake-only linters included.
- Meta-CI passes and marks all three modules `PROOF-CLOSED`.

**Axioms, as printed.** All 182 declarations were printed with `#print axioms`. None uses `sorryAx` or any axiom outside the standard three.
- **1 print `[propext]`:**
  - MixtureLawRoots: `mul_self_eq_iff_of_noZeroDivisors`.
- **15 print `[propext, Quot.sound]`:**
  - MixtureLawRoots: `one_sub_two_mul_self`, `root_of_idempotent`, `timeShift`, `zmod3_zero_ne_one`, `zmod3_zero_ne_two`, `zmod3_one_ne_two`, `zmod3_one_ne_zero`, `zmod3_two_ne_zero`, `zmod3_two_ne_one`.
  - MixtureLawCyclicIdempotents: `rep`, `rep_neg`, `natCast_rep`, `rep_natCast`, `evenEquiv`, `zeroFalseEquiv`.
- **166 print `[propext, Classical.choice, Quot.sound]`:**
  - MixtureLawRoots: `idempotentEquiv`, `mul_self_eq_iff_of_isUnit`, `mul_self_eq_iff_idempotent`, `ext_coeff`, `pt`, `refl`, `coeff_refl`, `refl_refl`, `coeff_mul_refl_zero`, `eq_zero_of_mul_refl`, `eq_zero_of_mul_self`, `instIsReduced`, `idempotent_defect`, `refl_eq_of_idempotent`, `sum_sq_of_idempotent`, `coeff_zero_mem_Icc`, `mass`, `mass_apply`, `mass_single`, `mass_eq_sum`, `IsLaw`, `Determined`, `IsTwin`, `determined_iff_no_twin`, `ne_zero_of_mass`, `support_nonempty_of_mass`, `support_mul_of_nonneg`, `pt_mul_pt`, `pt_zero`, `pt_mul_pt_neg`, `coeff_pt_mul`, `mass_pt_mul`, `IsLaw.pt_mul`, `pt_mul_mul_self`, `root_of_two_torsion`, `Determined.pt_mul`, `determined_pt_mul_iff`, `coeff_pt`, `eq_pt_of_mul_self`, `isLaw_pt`, `determined_pt_iff`, `mul_self_eq_iff_of_uniqueSums`, `eq_of_nonneg_of_mul_self`, `eq_of_pow_eq`, `eq_of_pow_eq_of_isLaw`, `determined_of_mass`, `unif`, `coeff_unif`, `isLaw_unif`, `unif_mul_unif`, `determined_int`, `determined_euclidean`, `sumset_witness`, `unif_sq_ne`, `two_laws_witness`, `two_laws_not_translate`, `act`, `coeff_act`, `coeff_two_mul`, `isUnit_two`, `isUnit_pt`, `unit_law_roots`, `mass_idempotent`, `mass_root`, `mass_root_eq_one_iff`, `coeff_one`, `coeff_mul_eq_sum`, `unifSub`, `coeff_unifSub`, `coeff_unifSub_of_mem`, `coeff_unifSub_of_notMem`, `coeff_unifSub_eq_of_iff`, `card_ne_zero`, `sum_indicator`, `mass_unifSub`, `isLaw_unifSub`, `support_unifSub`, `unifSub_mul_self`, `coeff_unifSub_mul`, `unifSub_top_mul`, `unifSub_top_mul_of_mass`, `coeff_unifSub_top`, `subTwin`, `coeff_subTwin`, `mass_subTwin`, `subTwin_mul_self`, `isLaw_subTwin_iff`, `subTwin_eq_self_iff`, `subTwin_top`, `twin_top`, `subTwin_card_two`, `eq_unifSub_top_of_mul_self`, `determined_unifSub_top`, `pt_mul_unifSub`, `mul_unifSub_of_support`, `mul_self_eq_unifSub_iff`, `determined_unifSub_iff`, `act_unifSub`, `subTwin_mul_act`, `subTwin_top_mul_act`, `sum_sq_univ_of_idempotent`, `sum_abs_coeff_le_sqrt`, `sum_abs_one_sub_two_le`, `isLaw_root_near_unif`, `twin_near_unif`, `shift_instance`, `sum_zmod3`, `zmod3_cases`, `zmod3_idempotents`, `zmod3_pt_roots`, `zmod3_pt_root_neg`, `zmod3_pt_determined`, `zmod2_pt_twins`, `zmod2_subTwin`, `halfLaw`, `coeff_halfLaw`, `halfLaw_isUnit`, `halfLaw_twin`, `nearUnif`, `coeff_nearUnif`, `isLaw_nearUnif`, `isUnit_nearUnif`, `nearUnif_near`, `near_instance`.
  - MixtureLawCyclicIdempotents: `transform`, `transform_mul`, `transform_injective`, `transform_zero`, `isIdempotentElem_iff_transform`, `transform_even`, `conj_invDFT`, `ofTransform`, `transform_ofTransform`, `pattern`, `idempotentEquivPattern`, `idempotentEquivPattern_zero`, `card_idempotents`, `card_idempotents_mass_zero`, `card_twins_near_unif`, `card_twins_nearUnif`.
  - MixtureLawMeasures: `charFun_conv_self`, `charFun_zero_prob`, `eq_of_conv_self_eq`, `eq_of_conv_self_eq_of_ne_zero`, `dirac_determined`, `gaussian_determined`, `convPow`, `isProbabilityMeasure_convPow`, `charFun_convPow`, `isDiscrete_rootsOfUnity`, `eq_of_convPow_eq`, `dirac_determined_convPow`, `conv_compl_Icc_eq_zero`, `ae_mem_Icc`, `sq_Ioi_le_conv_self`, `sq_Iio_le_conv_self`, `bounded_of_conv_self_eq`, `integrable_cexp_of_ae_mem_Icc`, `analyticOnNhd_complexMGF_of_bounded`, `complexMGF_conv`, `complexMGF_zero_prob`, `eq_of_conv_self_eq_of_bounded`, `dirac_bounded`, `dirac_ball`, `charFun_eq_charFun_map_inner`, `eq_of_conv_self_eq_of_ball`.

**Instances for the hypothesis sets.**
- **Part 1, unit bullet, and part 4, unit laws.**
  - `isUnit_pt`: every point mass is a unit.
  - `zmod3_pt_roots`: on ZMod 3 the roots of mass 1 of δ_g are exactly δ_g and 2u − δ_g. This is the full list, as an iff. It rests on `zmod3_idempotents`: the idempotents of mass 0 in ℝ[ZMod 3] are 0 and 1 − u.
  - `zmod3_pt_root_neg`: 2u − δ_g has the value −1/3 at g, so positivity removes that root.
  - `halfLaw_isUnit`: p = (1/2, 1/2, 0) is a unit, with inverse δ_0 − δ_1 + δ_2.
  - `halfLaw_twin`: its twin 2u − p is (1/6, 1/6, 2/3).
- **Part 2, point masses.**
  - `zmod2_pt_twins`: on ZMod 2, δ_0 and δ_1 are twins.
  - `zmod3_pt_determined`: on ZMod 3 every point mass is determined.
- **Part 3.** Both show that the `UniqueSums` instance is found:
  - `determined_int`: the uniform law on {0, 1, 3} ⊂ ℤ.
  - `determined_euclidean`: the uniform law on {0, x} in `EuclideanSpace ℝ (Fin 2)`.
- **Part 4, shifts.** `shift_instance`, for every n ≥ 1 and every shift j:
  - G = ZMod n → ZMod 2, and p is the uniform law on the nonzero signals. That set holds at least half of G and is not all of G.
  - `subTwin ⊤ p` is a twin of p, and q ∗ T_j q = p ∗ T_j p.
- **Part 4, |H| = 2.** `zmod2_subTwin`: on ZMod 2 with H = ⊤, the twin is the translate by 1.
- **Part 4, near the uniform law.** `near_instance`, on every finite group with at least two elements:
  - p = (1 − ε)u + εδ_0, with ε = 1/(n(1 + 2√n)), is a unit law within the stated distance of u (`isUnit_nearUnif`, `nearUnif_near`).
  - e = 1 − u is a nonzero idempotent of mass 0.
  - So `twin_near_unif` applies.
- **Count.** `card_twins_nearUnif`: the same p on ZMod n has exactly 2^⌊n/2⌋ − 1 twins, for every n ≥ 1.
- **Part 5, first bullet.**
  - `dirac_determined` and `gaussian_determined`: a point mass and a Gaussian law on ℝ. Their characteristic functions have no zeros (`eq_of_conv_self_eq_of_ne_zero`).
  - `dirac_determined_convPow`: the point mass for m sources.
- **Part 5, bounded support.**
  - `dirac_bounded`: δ_x gives mass 1 to [−|x|, |x|].
  - `dirac_ball`: on E, δ_x gives mass 1 to the closed ball of radius ‖x‖.
- **Trivial cases.**
  - At n = 1 the count gives 2 idempotents, 1 of mass 0, and 0 twins: ℝ[ZMod 1] ≅ ℝ.
  - At n = 2 it gives 4, 2 and 1, matching ℝ × ℝ.
  - `near_instance` needs n ≥ 2, since 1 − u = 0 when n = 1.
  - In the bounded results, M < 0 makes the hypothesis impossible, and the instances use M ≥ 0.

**Results by part.** Unprefixed names are in `TimeFrequency.MixtureLawRoots` or, for part 5, in `TimeFrequency.MixtureLawMeasures`.

- **Part 1, any commutative ring.**
  - `one_sub_two_mul_self`, `root_of_idempotent`: (1 − 2e)² = 1, so ((1 − 2e)p)² = p².
  - `idempotentEquiv`: with 2 a unit, e ↦ 1 − 2e is a bijection from the idempotents onto the elements of square 1, with inverse ε ↦ (1 − ε)/2.
  - `mul_self_eq_iff_of_isUnit`: for p a unit, q² = p² exactly when q = εp with ε² = 1.
  - `mul_self_eq_iff_idempotent`: with 2 also a unit, exactly when q = (1 − 2e)p for a unique idempotent e.
  - `mul_self_eq_iff_of_noZeroDivisors`: without zero divisors, q² = p² exactly when q = ±p.
- **Part 1, ℝ[G] for any commutative group.**
  - `refl`: the reflection, an algebra automorphism.
  - `coeff_mul_refl_zero`: (d ∗ d̃)(0) = Σ d².
  - `eq_zero_of_mul_self`: d ∗ d = 0 forces d = 0. `instIsReduced` records this as an instance.
  - `refl_eq_of_idempotent`: ẽ = e.
  - `sum_sq_of_idempotent`: Σ e² = e(0).
  - `coeff_zero_mem_Icc`: 0 ≤ e(0) ≤ 1.
  - `idempotent_defect`: (e − eẽ)(e − eẽ)~ = 0.
- **Part 2, any commutative group.**
  - `mass`: the mass, as an algebra map to ℝ.
  - `IsLaw`, `Determined`, `IsTwin`, and `determined_iff_no_twin`.
  - `support_mul_of_nonneg`: supports add.
  - `pt_mul_mul_self`: (δ_a ∗ p)² = δ_(a+a) ∗ p².
  - `determined_pt_mul_iff`: p is determined exactly when δ_a ∗ p is.
  - `root_of_two_torsion`: if t + t = 0, then δ_t ∗ p is a root of p.
  - `eq_pt_of_mul_self`: a law q with q ∗ q = δ_g is δ_h for some h with h + h = g.
  - `determined_pt_iff`: δ_g is determined exactly when no t ≠ 0 has t + t = 0.
- **Part 3, `UniqueSums G`.**
  - `mul_self_eq_iff_of_uniqueSums`: every root is ±p.
  - `eq_of_nonneg_of_mul_self`: as posed. If p and q have every value ≥ 0, p ≠ 0 and q² = p², then q = p.
  - `determined_of_mass`: every element of mass 1 is determined, so every law is.
  - `eq_of_pow_eq` and `eq_of_pow_eq_of_isLaw`, the m-source attempt: two elements of one nonzero mass with one m-th power are equal, m ≥ 1. Laws are the special case.
  - `sumset_witness` and `unif_sq_ne`: two sets with one sumset whose uniform laws have different mixtures.
  - `unif_mul_unif`: when sums are unique on A × B, U_A ∗ U_B = U_(A+B).
  - `two_laws_witness`: U{0,1} ∗ U{0,2,4} = U{0,1,2} ∗ U{0,3} = U{0,…,5}.
  - `two_laws_not_translate`: no translate of U{0,1} is U{0,1,2} or U{0,3}.
- **Part 4, finite commutative groups.**
  - `unifSub`, `unifSub_mul_self`: u_H and u_H ∗ u_H = u_H.
  - `coeff_unifSub_mul`: the value of u_H ∗ p at g is the average of p over g + H.
  - `unifSub_top_mul`: u ∗ p = (mass p)·u.
  - `subTwin`: the twin 2·u_H ∗ p − p from a subgroup.
    - `mass_subTwin`: it has mass 1.
    - `subTwin_mul_self`: it has the same square as p.
    - `isLaw_subTwin_iff`: it is a law exactly when p(g) ≤ 2·(u_H ∗ p)(g) for every g.
    - `subTwin_eq_self_iff`: it equals p exactly when p is constant on the cosets of H.
  - `twin_top`: H = G, as posed.
  - `subTwin_card_two`: when |H| = 2, the twin is the translate δ_t ∗ p.
  - `eq_unifSub_top_of_mul_self` and `determined_unifSub_top`: the uniform law is determined. More, it is the only q of mass 1 with q ∗ q = u.
  - `mul_self_eq_unifSub_iff`, the attempt: the law roots of u_H are the δ_a ∗ u_H with a + a ∈ H.
  - `determined_unifSub_iff`: u_H is determined exactly when a + a ∈ H implies a ∈ H.
  - `act`: an automorphism acting on laws.
  - `act_unifSub` and `subTwin_mul_act`: shifts keep the twins. `subTwin_top_mul_act` is the case H = G, for every automorphism.
  - Unit laws, on any commutative group:
    - `unit_law_roots`: the roots are the (1 − 2e)p, each from one e.
    - `mass_idempotent`: the mass of an idempotent is 0 or 1.
    - `mass_root`: (1 − 2e)p has mass 1 − 2·(mass e).
    - `mass_root_eq_one_iff`: that mass is 1 exactly when e has mass 0.
  - Near the uniform law:
    - `sum_abs_coeff_le_sqrt`: Σ|e| ≤ √n.
    - `sum_abs_one_sub_two_le`: Σ|1 − 2e| ≤ 1 + 2√n.
    - `isLaw_root_near_unif`: the posed bullet.
    - `twin_near_unif`: the twin for every e ≠ 0 of mass 0.
- **Count on ZMod n, the attempt** (`MixtureLawCyclicIdempotents`, n ≥ 1).
  - `transform_mul`: the transform takes convolution to the pointwise product.
  - `transform_injective`: the transform is injective.
  - `isIdempotentElem_iff_transform`: e is idempotent exactly when its transform takes only the values 0 and 1.
  - `transform_even`: the transform of an idempotent is even.
  - `conj_invDFT`: the inverse transform of an even real pattern is real.
  - `idempotentEquivPattern`: the idempotents correspond to the even Boolean patterns.
  - `evenEquiv`: an even pattern is fixed by its values on 0, …, ⌊n/2⌋.
  - `card_idempotents`: 2^(⌊n/2⌋ + 1) idempotents.
  - `card_idempotents_mass_zero`: 2^⌊n/2⌋ of mass 0.
  - `card_twins_near_unif`: exactly 2^⌊n/2⌋ − 1 twins.
- **Part 5, finite-dimensional real inner product space E.**
  - `eq_of_conv_self_eq`: the connected-frequencies bullet.
  - `eq_of_conv_self_eq_of_ne_zero`: the case with no zeros.
  - m sources, the attempt:
    - `convPow`, `charFun_convPow`: the m-fold convolution and its characteristic function.
    - `isDiscrete_rootsOfUnity`: the m-th roots of unity form a discrete set.
    - `eq_of_convPow_eq`: the m-source result.
  - Bounded support, the attempt:
    - `conv_compl_Icc_eq_zero`: convolving two laws on [−M, M] gives a law on [−2M, 2M].
    - `sq_Ioi_le_conv_self`, `sq_Iio_le_conv_self`: mass of ν beyond ±M forces mass of ν ∗ ν beyond ±2M.
    - `bounded_of_conv_self_eq`: ν gives mass 1 to [−M, M].
    - `analyticOnNhd_complexMGF_of_bounded`: the complex moment generating function is entire.
    - `complexMGF_conv`: the transform of a convolution is the product.
    - `eq_of_conv_self_eq_of_bounded`: the result on ℝ.
    - `eq_of_conv_self_eq_of_ball`: the result on E.

**Not done: the triangle pair.** It was last in order and was not attempted in Lean. A proof here would need three things:
- Sums over the odd integers of 1/k² and 1/k⁴, taken from ζ(2) and ζ(4) by splitting off the even terms.
- The partial-fraction step.
- Most costly, the vanishing over odd j of the absolutely summable 1/j + 1/(m − j). That sum is invariant under j ↦ m − j, so the cancellation has to come from symmetric partial sums and a passage to the limit.

The case b ∗ b reduces to the same odd-index sum on writing x = 2y, which leaves a single analytic lemma to prove.

**Changes from the posed form.**
1. Part 3, "every law is determined" is proved for every element of mass 1 (`determined_of_mass`); positivity is not used. The nonnegative form is proved as posed.
2. Part 3, m sources: proved for any two elements with one nonzero mass. The route changed: q^m − p^m = S·(q − p) with S = Σ qⁱp^(m−1−i), and S has mass m·c^(m−1) ≠ 0. ℝ[G] has no zero divisors, so q = p. No passage to ℂ and no roots of unity.
3. Part 1, "e ↦ 1 − 2e is a bijection" is an equivalence of subtypes. "No nilpotents" is given both as d ∗ d = 0 ⇒ d = 0 and as an `IsReduced` instance.
4. Part 2, "supports add" is an equality of sets, through the coercion of finite supports.
5. Part 3, "neither pair is the other reordered or translated" is proved as: no translate of U{0,1} is U{0,1,2} or U{0,3}. That excludes both orders under every translation.
6. Part 4, the average over g + H is (Σ_{h ∈ H} p(g + h))/|H|, the sum running over H as a type. "u ∗ p is u times the mass" reads u ∗ p = (mass p) • u.
7. Part 4, the bullet at |H| = 2 takes |H| = 2, t ∈ H and t ≠ 0; t + t = 0 is derived.
8. Part 4, T(H) = H is written as ∀ g, T g ∈ H ↔ g ∈ H.
9. Part 4 near the uniform law: `isLaw_root_near_unif` needs p only to have mass 1, not to be a law. The twin result keeps p a law and a unit.
10. Part 4 count: the idempotents are counted with `Nat.card` of a subtype, and the twins with `Set.ncard`.
11. Part 5, "connected" is `IsPreconnected`. The set contains 0, so it is nonempty, and the two agree.
12. Bounded support on E is taken as mass 1 on a closed ball about 0, which covers every bounded set.
13. Laws are the new predicate `IsLaw` on ℝ[G]. No bridge to `Probability` of UnpairedModels is proved; the brief notes it and does not ask for one.
14. The instance for part 1's unit bullet is proved as the complete list of roots of mass 1 on ZMod 3, through a classification of the idempotents of mass 0.

**What this settles.**
- Whether mixtures alone fix the law of one source depends on the group the amplitudes add in:
  - **Real amplitudes with finitely many values:** yes, for any number of sources. Any element of mass 1 with the same m-th power as a law is that law, which is more than determinacy among laws.
  - **Laws on ℝ^d with bounded support, or with a connected set of nonzero frequencies:** yes. With connected frequencies it also holds for m sources.
  - **A finite group:** in general no.
    - Every subgroup H gives the twin 2·u_H ∗ p − p whenever p is bounded by twice its coset averages and is not constant on the cosets.
    - Every shift that maps H onto itself keeps that twin.
    - For unit laws the roots are listed exactly by the idempotents.
    - On ZMod n a unit law near u has exactly 2^⌊n/2⌋ − 1 twins, and such laws exist for every n.
    - The uniform law on H is determined exactly when a + a ∈ H forces a ∈ H. Its law roots are the uniform laws on the cosets a + H with a + a ∈ H.
- The no-zeros candidate is right on ℝ^d and wrong on finite groups. On a finite group it lists the roots but does not make them unique.
- A law-level check over a finite field says nothing about real amplitudes.
- The positive result is about masses and about one law. Sets are not determined by sumsets, and two unknown laws are not determined by their convolution.

**What it leaves.**
- The triangle pair, so in Lean the necessity of some condition on ℝ rests on the brief's own check G7.
- Stability and sample size.
- Dependent sources.
- Two channels observed jointly.
- The roots of a law that is not a unit on a finite group.
- Laws on ℝ^d meeting neither condition.
- The equivalence between being a unit on a finite group and no character vanishing, which was not asked.

**Methods.**

*Roots in a ring.* Every identity in part 1 is a polynomial certificate checked by `linear_combination`:
- (1 − 2e)² − 1 = 4(e² − e).
- For ε² = 1 and w·2 = 1, the element e = w(1 − ε) satisfies e² − e = w²(ε² − 1) + w(1 − ε)(2w − 1). The two inverse laws reduce to multiples of w·2 − 1.
- For a unit p, take ε = qp⁻¹. Then ε² − 1 = (p⁻¹)²(q² − p²) + (p⁻¹p + 1)(p⁻¹p − 1).
- Uniqueness of e cancels the unit p, then the unit 2.

*No nilpotents in ℝ[G].*
- The reflection is `domCongr` of the negation automorphism, hence an algebra automorphism.
- The convolution formula (d ∗ y)(g) = Σ_h d(h)·y(g − h), with y = d̃ and g = 0, gives (d ∗ d̃)(0) = Σ d², which vanishes only at d = 0.
- For d ∗ d = 0, put s = d ∗ d̃. Then s̃ = s and s ∗ s̃ = s² = d²·d̃² = 0, so s = 0 and then d = 0.
- For an idempotent e, a = e − eẽ satisfies a ∗ ã = (e² − e)(ẽ² − ẽ) as a polynomial identity, so a = 0. Applying the reflection gives ẽ = e.
- Then Σ e² = (e ∗ ẽ)(0) = e(0), and e(0)² ≤ Σ e² = e(0) puts e(0) in [0, 1].

*Masses and supports.*
- The mass is the algebra map lifted from the trivial character, so it multiplies.
- For nonnegative p and q:
  - support(p ∗ q) ⊆ support p + support q is Mathlib's.
  - The reverse holds because (p ∗ q)(a + b) is a sum of nonnegative terms, one of which is p(a)q(b) > 0.
- A law q with q ∗ q = δ_g has support S with S + S = {g}. Every b in S then satisfies a + b = g = a + a, so S = {a}, and mass 1 gives q = δ_a.
- Translation determinacy uses δ_a ∗ δ_(−a) = 1.

*Unique sums.*
- `UniqueSums G` makes ℝ[G] free of zero divisors (Mathlib), and `mul_self_eq_mul_self_iff` gives ±p.
- For m sources, (Σ_{i<m} qⁱp^(m−1−i))(q − p) = q^m − p^m. The first factor has mass Σ_{i<m} c^i c^(m−1−i) = m·c^(m−1).
- The sumset identity, the cardinalities and the injectivity of (a, b) ↦ a + b on the two products are decided by `decide` on finsets of ℤ. `unif_mul_unif` reindexes Σ_{A×B} δ_(a+b)/(|A||B|) through that injectivity.
- Mixtures are told apart by a value: U{0,1,3,4} and U{0,…,4} differ at 2, so their squares differ by `determined_of_mass`.

*Finite groups.*
- Coefficients: (p ∗ q)(g) = Σ_a p(a)·q(g − a).
- u_H is the indicator of H at height 1/|H|, and Σ_a 1_H(a)·c = c·|H|.
  - u_H² = u_H: for x ∈ H every a ∈ H contributes c², and for x ∉ H no term survives.
  - The coset average comes from summing over H as a type and reindexing by negation.
  - u ∗ p = (mass p)·u comes from reindexing by g − ·.
- The twin identity is (2u_H p − p)² − p² = 4p²(u_H² − u_H). Being a law is a pointwise inequality.
- Constancy on cosets:
  - For p equal to its averages, reindex h ↦ h₀ + h on H to get p(g + h₀) = p(g).
  - Conversely, the average of a constant is that constant.
- At |H| = 2, H = {0, t} by counting, and t + t ∈ H with t ≠ 0 forces t + t = 0.
- For q ∗ q = u_H with q a law:
  - Supports add, so every pair from the support of q sums into H. Hence a + a ∈ H, and q' = δ_(−a) ∗ q is supported in H.
  - q' ∗ q' = δ_(−a−a) ∗ u_H = u_H, and q' ∗ u_H = (mass q')·u_H = u_H.
  - So d = q' − u_H has d² = 0, d = 0, and q = δ_a ∗ u_H.
  - H = G gives the uniform law without positivity.
- Shifts:
  - `act T` is `domCongr T`, and T(H) = H makes it fix u_H.
  - The shifted identity is (2u p − p)(2u Tp − Tp) − p·Tp = 4p·Tp·(u² − u).
- Unit laws:
  - The ring results apply with 2 = algebraMap 2 a unit.
  - The mass of an idempotent is idempotent in ℝ, so it is 0 or 1.
- Near the uniform law:
  - Σ|1 − 2e| ≤ 1 + 2·Σ|e|.
  - (Σ|e|)² ≤ n·Σe² = n·e(0) ≤ n, by Mathlib's `sq_sum_le_card_mul_sum_sq`.
  - With c = 1 − 2e of mass 1, (c ∗ p)(g) = 1/n + Σ_a c(a)(p(g − a) − 1/n) ≥ 1/n − (1 + 2√n)·ε = 0.
  - The instance (1 − ε)u + εδ_0 has inverse −((1 − ε)/ε)u + ε⁻¹δ_0, checked by a certificate modulo u² = u. Its distance to u is at most ε.
- ZMod 3:
  - ẽ = e gives e(1) = e(2), and mass 0 gives e(0) = −2e(1).
  - Σ e² = e(0) then gives e(1)(3e(1) + 1) = 0, so e = 0 or e = 1 − u.

*The count on ZMod n.*
- The transform is Mathlib's `ZMod.dft` applied to the values.
- Convolution to product: reindex x = b + a and use χ(−((b + a)k)) = χ(−ak)·χ(−bk) for the standard character.
- The transform is injective because `dft` is a linear equivalence.
- An idempotent has an idempotent transform, whose values are 0 or 1. It is even by ẽ = e and Mathlib's `dft_even_iff`.
- An even 0/1 pattern S comes from a real element: conj(𝓕⁻S(j)) = n⁻¹·𝓕S(j) by `AddChar.map_neg_eq_conj`, and n⁻¹·𝓕S(j) = n⁻¹·𝓕S(−j) = 𝓕⁻S(j) because 𝓕S is even.
- The real parts then form an idempotent with that transform.
- Even Boolean functions correspond to their values on 0, …, ⌊n/2⌋ through the representative min(k, n − k):
  - `ZMod.neg_val` gives rep(−k) = rep(k).
  - The cast of the representative is k or −k.
- The mass is the transform at 0, so mass 0 is the pattern pinned to `false` at 0, counted by `Fin.cons`/`Fin.tail`.
- Twins are the image of {idempotents of mass 0} \ {0} under e ↦ (1 − 2e)p. That map is injective because p and 2 are units.

*Part 5.*
- `charFun_conv` gives the square. On S = {charFun(μ ∗ μ) ≠ 0} the characteristic function of ν does not vanish, both are 1 at 0, and `IsPreconnected.eq_of_sq_eq` gives agreement on S. Off S both vanish, and `Measure.ext_of_charFun` concludes.
- For m sources the ratio of the two characteristic functions is continuous on S with values in the m-th roots of unity. These lie in `nthRoots m 1`, so they form a finite, hence discrete, set, and `IsPreconnected.constant_of_mapsTo` makes the ratio 1.
- Bounded support on ℝ, the transfer to ν:
  - Under the product measure, (ν ∗ ν)((2M, ∞)) ≥ ν((M, ∞))².
  - μ ∗ μ gives (2M, ∞) measure 0, because the box [−M, M]² has full mass.
- Analyticity:
  - `integrable_exp_mul_of_mem_Icc` makes `integrableExpSet` all of ℝ, so `analyticOnNhd_complexMGF` covers ℂ.
  - The transform of a convolution is the product by `integral_conv`. Integrability comes from the bound exp(|Re z|·2M) a.e.
  - (f − g)(f + g) ≡ 0 with analytic factors on connected ℂ forces one factor to vanish, and f(0) + g(0) = 2 rules out the second.
  - `Measure.ext_of_complexMGF_id_eq` concludes.
- On E:
  - Push forward by ⟨t, ·⟩, which is `innerSL ℝ t`.
  - `map_conv_continuousLinearMap` carries the mixture equation over, and |⟨t, x⟩| ≤ ‖t‖M carries the support.
  - charFun μ t = charFun(μ_t)(1), where μ_t is the push-forward.
