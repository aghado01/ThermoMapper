# Where a source is alone: what single talk and non-overlap identify

Posed 2026-11-25. Queued for the Lean chip the same day at the user's request (asked "Queue the single-talk brief behind the law-level brief?", the user answered "Yes, queue it"), to follow the law brief.

**Question.** The last three briefs studied two sources that are always both present. At the level of sets the mixture model holds every split of the mixture ([sparse sources shifted against each other](sparse-sources-relative-shifts-brief.md)). At the level of laws the source law is fixed by the mixture's law over real amplitudes and not on finite groups ([the law of one source from the law of a sum of two](source-law-from-mixture-law-brief.md)). Recordings of people talking are not like that. Most of the time one person talks, and when both do they differ in pitch and sit at different places. The [speaker-signature study](../wavelet-speaker-signatures-brief.md) worked with single-speaker segments and noted that following a source through simultaneous speech needs a mixture model. What does the mixture determine once the sources are sometimes alone: in time, in frequency, or in a channel direction? The decision it bears on: whether one mixed channel of ordinary conversation can teach the law of a talker on any amplitude alphabet, and what two microphones add.

**Answers posed for proof.**

- One channel, laws. Let single talk carry weight λ and overlap weight μ, chosen independently of what is said, with one law p for both talkers. The mixed channel then has the compound law λ·p + μ·p ∗ p. If λ > 2·μ, p is determined on every commutative group, finite ones and heavy tails included, and on ZMod 2 the threshold is exact. Over amplitudes without torsion there is no threshold. The mixed channel cannot tell whether overlap occurs at all, and with two different talker laws it cannot tell them apart on ZMod 2.
- Sets. A subgroup inside the union of two subgroups is inside one of them, so a union of two models fixes the pair when neither holds the other. The model in which at most one source is active is found from its image and separated by the one view, which no product model is. For three sources this fails over the field of 2 elements.
- Periods. The sum of the spaces of two periodic sources fixes the two periods unless one divides the other, and the mixture fixes each source up to a part whose period is the greatest common divisor.
- Two channels. Coherence over a window is one exactly when the two sources are linearly dependent over it: one silent, or the two proportional. With separate microphones, single talk gives the bleed and the pair is recovered wherever 1 − g₁₂·g₂₁ is not a zero divisor.

**Source.** Every statement is the coordinating session's, worked by hand and then checked (table below). Literature met while posing, at the level of search summaries and not read: Yılmaz and Rickard, *Blind separation of speech mixtures via time-frequency masking*, for separation by masks when the sources do not share time-frequency cells, which they call W-disjoint orthogonality, and for the estimate of mixing parameters from the ratio of two channels; the decompounding literature (Buchmann and Grübel 2003; Bøgsted and Pitts 2010; Belomestny and coauthors, [arXiv 2405.05419](https://arxiv.org/abs/2405.05419)) for recovering a summand law from a random sum with a known count law, where the condition reported is that the count's generating function can be inverted; Sethares and Staley, *Periodicity transforms* (1999), and Arora and Sethares for the decomposition of a sequence into periodic parts, unique for coprime periods. Part 1's threshold is the statement that z ↦ λ·z + μ·z² is injective on the closed unit disc exactly when λ ≥ 2·μ. Part 4's coherence is that of eq. 11 in Lopes and Machado, *Tidal analysis using time-frequency signal processing and information clustering* (2017), read in full.

**Conventions.** Laws, δ_g, mass, ∗ and ℝ[G] are those of the [law brief](source-law-from-mixture-law-brief.md), and part 1's measures are those of its part 5. `shift` and `periodic_gcd` are those of [SharedKernelViews.lean](../../../../../lean/Enthymemata/TimeFrequency/SharedKernelViews.lean).

- The *compound law* of a law p with weights λ, μ ≥ 0 is λ·p + μ·p ∗ p. It is the law of the mixed channel over the stretches where someone talks, when a stretch has one talker with weight λ and two with weight μ, independently of what is said, and both talkers have law p. Silence adds a multiple of δ_0, which cancels from every statement below.
- For sets X₁, X₂ of a module that contain 0, the *exclusive model* is the set of pairs (x, 0) with x in X₁ together with the pairs (0, x) with x in X₂.
- For n ≥ 1 and d dividing n, P_d is the set of v : ZMod n → K with v(i + d) = v(i) for every i, a subspace.
- In part 4 a window is a finite set I, a channel is a function I → ℂ, and the *coherence* of two nonzero channels x₁, x₂ is |Σ x₁·conj x₂|² / (Σ |x₁|² · Σ |x₂|²).

1. **One channel: compound laws.**
   - In ℝ[G] for any commutative group G: if 2·μ < λ and p, q are laws with λ·p + μ·p ∗ p = λ·q + μ·q ∗ q, then p = q. The difference factors as (p − q) ∗ (λ·δ_0 + μ·(p + q)) = 0, the sum of absolute values is submultiplicative under ∗, and p + q has sum 2.
   - Attempt: the same at λ = 2·μ > 0. Then 2·(p − q) = −(p − q) ∗ (p + q), and the sum of squares is strictly convex: every translate of p − q by a point of the support of p + q must be −(p − q), and that support contains the support of p − q.
   - On ZMod 2, for μ > 0 and λ ≥ 0, two different laws with one compound law exist exactly when λ < 2·μ. At λ = μ: (2/5, 3/5) and (1/10, 9/10).
   - Completing the square: for μ ≠ 0 and c = λ/(2·μ), λ·p + μ·p ∗ p = μ·((p + c·δ_0) ∗ (p + c·δ_0) − c²·δ_0). So a compound law poses the law brief's square-root question for p + c·δ_0.
   - On a group with unique sums, for λ, μ ≥ 0 not both 0, laws p and q with one compound law are equal. There is no threshold.
   - A compound law with λ + μ = 1 is a law. So the mixed channel is always explained by its own law with no overlap, and the overlap weight is not determined by it.
   - Attempt, on a group with unique sums: if λ + μ = λ′ + μ′ = 1 with all four positive, p ≠ δ_0, and λ·p + μ·p ∗ p = λ′·q + μ′·q ∗ q, then λ = λ′ and p = q. After completing both squares the difference of the squares is a multiple of δ_0, and a product of two elements that is a nonzero multiple of δ_0 forces both to be supported at one point.
   - Measures on E: if a > 0, 0 ≤ 2·b ≤ a, and a·μ + b·(μ ∗ μ) = a·ν + b·(ν ∗ ν) for probability measures μ, ν, then μ = ν. The characteristic functions φ, ψ satisfy (φ − ψ)·(a + b·(φ + ψ)) = 0 with |φ + ψ| ≤ 2, and φ + ψ = −2 forces φ = ψ.
   - Two laws: for μ ≠ 0, λ₁·p₁ + λ₂·p₂ + μ·p₁ ∗ p₂ + (λ₁·λ₂/μ)·δ_0 = μ·(p₁ + (λ₂/μ)·δ_0) ∗ (p₂ + (λ₁/μ)·δ_0). So two talkers with different laws pose a factorization question. On ZMod 2 with λ₁ = λ₂ = 2/5 and μ = 1/5 the pairs (u, u) and ((3/4, 1/4), (3/10, 7/10)) have one compound law, and the second pair is not the first reordered.
2. **Sets: a union shows its parts.**
   - For subgroups A, B, C of a commutative group: if C is inside A ∪ B as a set, then C ≤ A or C ≤ B. The same for submodules.
   - If A ∪ B = A′ ∪ B′ and in neither pair is one member inside the other, the pairs are equal as unordered pairs.
   - The sum maps the exclusive model of X₁, X₂ onto X₁ ∪ X₂, and is injective on it exactly when X₁ and X₂ meet in 0 only. So among exclusive models of two subgroups that meet in 0 only, the model is determined by its image up to exchanging the sources, and the one view is injective on it. This is determination inside a class: the hull of the exclusive model under that view is the set of pairs whose sum is in X₁ ∪ X₂, which is larger.
   - Three sources: in (ZMod 2)³ the three subgroups of order 4 that contain (1, 0, 0) and the three that contain (0, 1, 0) are two different triples, pairwise incomparable, with one union.
   - Attempt: over an infinite field, a subspace inside a finite union of subspaces is inside one of them, so a finite family of pairwise incomparable subspaces is fixed by its union. Attempt: the same for subgroups of a cyclic group, a generator lying in one member.
3. **Periods.** K is a field, n ≥ 1, and d, e, f divide n.
   - P_d ∩ P_e = P_gcd(d, e), and the dimension of P_d is d.
   - For a, a′ in P_d and b, b′ in P_e: a + b = a′ + b′ exactly when a − a′ = b′ − b and this difference is in P_gcd(d, e). So the dimension of P_d + P_e is d + e − gcd(d, e), and the mixture fixes each source up to a part of period gcd(d, e). For coprime periods that part is a constant, the line through (1, −1) of `hull_cyclic`.
   - If 2 ≠ 0 in K: P_f ≤ P_d + P_e exactly when f divides d or f divides e. With S_d the shift by d, the operator (S_d − 1)·(S_e − 1) kills P_d + P_e, and applied to the indicator of the multiples of f it has the value 1 or 2 at 0 when f divides neither.
   - Hence, if 2 ≠ 0 in K and in neither of the pairs (d, e), (d′, e′) does one member divide the other: P_d + P_e = P_d′ + P_e′ forces the pairs to be equal as unordered pairs.
   - Attempt: the last two bullets when 2 = 0 in K. The image of S_d − 1 on P_e is the vectors of P_e that sum to 0 over each class modulo gcd(d, e).
   - Attempt: for a set D of divisors of n, P_f lies in the sum of the P_d over D exactly when f divides a member of D.
4. **Two channels.**
   - For nonzero channels x₁, x₂ the coherence is at most 1, and it is 1 exactly when x₂ = r·x₁ for some r in ℂ.
   - Let a₁, a₂ in ℂ² be linearly independent, s₁, s₂ be channels, and x_k = a₁(k)·s₁ + a₂(k)·s₂ for k = 1, 2. Then x₁, x₂ are linearly dependent exactly when s₁, s₂ are. So for nonzero x₁, x₂ the coherence is 1 exactly when one source is silent on the window or the two are proportional on it.
   - If s₂ = 0 and a₁(1) ≠ 0, then x₂ = (a₁(2)/a₁(1))·x₁: the ratio is the relative transfer of source 1. If s₂ = κ·s₁, the ratio is (a₁(2) + κ·a₂(2))/(a₁(1) + κ·a₂(1)) where the denominator is not 0. So coherence 1 does not by itself certify one source.
   - Cells with one source active have their channel vectors in the union of the lines through a₁ and a₂, and by part 2 that union fixes the two lines.
   - Separate microphones with bleed, in a commutative ring: x₁ = s₁ + g₁₂·s₂ and x₂ = g₂₁·s₁ + s₂. If s₁ = 0 then x₁ = g₁₂·x₂, and g₁₂ is the only such factor when x₂ is not a zero divisor. Always x₁ − g₁₂·x₂ = (1 − g₁₂·g₂₁)·s₁ and x₂ − g₂₁·x₁ = (1 − g₁₂·g₂₁)·s₂. So the pair is determined when 1 − g₁₂·g₂₁ is not a zero divisor, recovered by division when it is a unit, and when g₁₂·g₂₁ = 1 the pair (1, −g₂₁) maps to 0.

**Checked before posing.** Gates, sizes and tolerances were fixed before the first run, with seed 20261202. The thirteen finite groups are those of the law brief. All six gates passed on the first run.

| Gate | Claim | Size |
| --- | --- | --- |
| G1 | Part 1, first and third bullets: at λ/μ in {2, 2.5, 4, 9} the only law among all real solutions, found by choosing a root at every character, is p; twins on ZMod 2 at four ratios below 2 and the exact pair | 1,040 laws on thirteen groups. Record: at λ = μ, 59 of 260 random laws have a twin |
| G2 | Part 1 in exact rationals on the integers: the completed square, and recovery of p from its compound law at weights on both sides of λ = 2·μ. Unknown weights, floating point: no law at weights 0.1 or more away explains the compound law | 200 laws, 200 laws |
| G3 | Part 1, two laws: the exact pair on ZMod 2 and the product identity | 360 pairs, 100 of them exact on the integers |
| G4 | Part 2: subgroups inside a union of two; pairs fixed by their union; triples in (ZMod 2)³; antichains in cyclic groups | fifteen groups with ZMod 12 and ZMod 30; 103 pairs; 29 unions shared by different triples; 51 antichains |
| G5 | Part 3: dimensions, containment for triples of periods, and for sets of periods, over the fields of 2, 3, 5 and 1000003 elements | n in {6, 8, 12, 30}; 3,424 triples and 10,152 set cases |
| G6 | Part 4: coherence in the three cases and the bleed formulas | 12,000 window draws, the lowest 1 − coherence for independent sources 1.1e-5; 1,000 bleed draws |

Limits of the check. G1 lists solutions through characters. The equality case λ = 2·μ on an infinite group, the measure statement and the infinite-field statement were not checked numerically. G5 covers characteristic 2, where the short argument of part 3 does not apply, so the attempt there has numerical support only. Nothing here bears on noise, on stability, or on how the weights or the single-talk stretches would be found from one channel.

**Where Mathlib stands**, as found in the repository's copy on 2026-11-25: `norm_inner_eq_norm_iff` for the equality case of Cauchy and Schwarz; `Subspace.biUnion_ne_univ_of_top_notMem` in `GroupTheory/CosetCover.lean` for unions of subspaces over an infinite field; `norm_charFun_le_one`. Not found: a lemma that a subgroup inside a union of two is inside one, a norm on the group algebra, and additivity of `charFun` in the measure.

**Acceptance.** Part 1 apart from its two attempts. Part 2's first four bullets. Part 3's first four bullets. Part 4. Attempt and report, in this order: the equality case λ = 2·μ; unknown weights; part 3 when 2 = 0; sets of periods; the two attempts of part 2. Read each hypothesis set for satisfiability and give an instance:

- Part 1, first bullet: any law with λ = 3 and μ = 1; the pair on ZMod 2 shows the hypothesis is used.
- Part 2, second bullet: in ZMod 6 the subgroups of orders 2 and 3.
- Part 3: n = 6, d = 2, e = 3, where the two spaces meet in the constants and the sum has dimension 4.
- Part 4, bleed: g₁₂ = g₂₁ = 1/2 over ℚ.

**For the report.** Say plainly what this settles and what it leaves.

- It settles: single talk restores at the level of laws what overlap alone loses. With single talk at least twice as frequent as overlap the talker's law is fixed on every amplitude group, and the bound is exact on ZMod 2.
- It settles what one mixed channel cannot tell: whether overlap occurs at all, and, on ZMod 2, which of two different laws is which talker's.
- It settles: a union of two models shows both, a sum does not. The exclusive model is found and separated where every product model fails one of the two, and three sources over the field of 2 elements break it.
- It settles, for periodic sources: the two periods are read from the mixture model unless one divides the other, and what cannot be assigned is the part with both periods.
- It settles, for two channels: coherence 1 means dependent sources and not always one source; bleed between separate microphones is found in single talk and removed where 1 − g₁₂·g₂₁ allows.
- It leaves: finding the single-talk stretches or the weights from one channel. Two different talkers over amplitudes without torsion, which is a factorization question. A choice of who talks that depends on what is said. Noise and stability.

**Suggested modules.** `Enthymemata/TimeFrequency/CompoundMixtureLaws.lean` for part 1, on the definitions of the law brief's module, and `Enthymemata/TimeFrequency/SourcesAlone.lean` for parts 2 to 4, importing `SharedKernelViews` for `shift` and `periodic_gcd`.

**Working rules.** Those of the [speech and hearing sequence](../speech-hearing/README.md): the report is appended to this brief, lists each change from the posed form, gives each result's axiom set as printed, and ends in a **Methods** section; no file under `docs/` is touched; each step ends with a fresh-eyes review; a result whose hypotheses cannot hold is reported as such, not as proved.

**For a later brief.** None of these is worked. Whether single-talk stretches can be told from overlap in one channel, by the dimension of the set the signal lies on or otherwise. Two different talker laws on amplitudes without torsion, where a product of two factors in several variables is generically prime. Who talks depending on what is said. The joint law of two channels, where the classical results are those of independent component analysis.

## Report (Lean chip, 2026-11-25)

Every firm item is proved without `sorry`, and so are four of the attempts, all with the standard axioms: the equality case λ = 2·μ, unknown weights, and both attempts of part 2. The two attempts of part 3 were not done: the sum of periodic spaces when 2 = 0, and sets of periods. No statement failed as posed. Two results hold more widely than posed: the equality case holds on every commutative group, and the unknown-weights result needs no positivity of q. The unknown-weights result also uses a hypothesis stronger than the brief's: two unique sums rather than unique sums.

**Checks.**
- Two new modules in the TimeFrequency barrel, 106 declarations in all:
  - `Enthymemata/TimeFrequency/CompoundMixtureLaws.lean`: part 1, on MixtureLawRoots and MixtureLawMeasures.
  - `Enthymemata/TimeFrequency/SourcesAlone.lean`: parts 2 to 4, on SharedKernelViews (`shift`, `iter_periodic`) and UnpairedModels (`hull`).
- The barrel builds with 0 warnings (3805 jobs), the lake-only linters included. Each module ends with a `#print axioms` line for every theorem and instance, so the build prints the axioms too.
- Meta-CI passes and marks both modules `PROOF-CLOSED`.

**Axioms, as printed.** All 106 declarations were printed with `#print axioms`. None uses `sorryAx` or any axiom outside the standard three.
- **3 print that they depend on no axioms:**
  - SourcesAlone: `pair_eq_of_cover`, `sumView`, `V3`.
- **3 print `[propext]`:**
  - SourcesAlone: `exclusive`, `injOn_sumView_iff`, `bleed_single_talk`.
- **15 print `[propext, Quot.sound]`:**
  - SourcesAlone: `sumView_image_exclusive`, `hull_exclusive`, `exclusive_ne_hull`, `per`, `mem_per`, `zsmul_periodic`, `per_le_of_dvd`, `mem_per_one`, `ind`, `dvd_val_natCast`, `ind_mem_per`, `bleed_unique`, `bleed_identities`, `bleed_determined`, `bleed_kernel`.
- **85 print `[propext, Classical.choice, Quot.sound]`:**
  - CompoundMixtureLaws: `compound`, `coeff_compound`, `coeff_smul_add_smul_mul`, `exists_max_abs`, `max_point`, `eq_zero_of_smul_add_smul_mul`, `smul_add_smul_mul_of_compound_eq`, `eq_of_compound_eq_of_le`, `eq_of_compound_eq`, `determined_three_one`, `eq_of_compound_eq_of_eq`, `compound_eq_square`, `isLaw_compound`, `overlap_not_determined`, `eq_of_compound_eq_uniqueSums`, `two_laws_factor`, `eq_single_of_mul_eq`, `weights_of_compound_eq`, `weights_of_compound_eq_int`, `law2`, `zmod2_cases`, `sum_zmod2`, `coeff_law2_zero`, `coeff_law2_one`, `isLaw_law2`, `coeff_mul_zmod2`, `ext_zmod2`, `zmod2_twin_iff`, `zmod2_pair_example`, `zmod2_pair_twins`, `compound₂`, `zmod2_two_laws_example`, `charFun_add_smul`, `eq_of_compound_measure_eq`.
  - SourcesAlone: `le_or_le_of_subset_union`, `le_or_le_of_subset_union'`, `pair_eq_of_union_eq`, `pair_eq_of_union_eq'`, `eq_bot_of_le_of_inter`, `pair_eq_of_bot`, `pair_eq_of_union_eq_of_inter`, `exclusive_determined`, `neg_V3`, `ofFinset`, `mem_ofFinset`, `H₁`, `H₂`, `H₃`, `K₁`, `K₂`, `K₃`, `three_sources`, `zmod6_instance`, `exists_le_of_subset_iUnion`, `exists_le_of_subset_iUnion_cyclic`, `antichain_eq`, `subspaces_eq_of_union_eq`, `subgroups_eq_of_union_eq_cyclic`, `per_inf`, `finrank_per`, `add_eq_add_iff`, `finrank_per_sup`, `add_eq_add_iff_coprime`, `delta_eq_zero`, `per_le_sup_iff`, `periods_determined`, `periods_instance`, `coherence`, `inner_toLp`, `sq_norm_toLp`, `coherence_eq`, `coherence_le_one`, `coherence_eq_one_iff`, `Dependent`, `dependent_iff`, `dependent_mix`, `coherence_eq_one_iff_sources`, `ratio_single_talk`, `ratio_proportional`, `coherence_one_both_active`, `cell_mem_union`, `not_span_le`, `lines_determined`, `bleed_recover`, `bleed_instance`.

**Instances for the hypothesis sets.**
- **Part 1, first bullet.**
  - `determined_three_one`: λ = 3, μ = 1 applies to every pair of laws.
  - `zmod2_pair_example` and `zmod2_pair_twins`: at λ = μ, (2/5, 3/5) and (1/10, 9/10) are two different laws with one compound law. So the hypothesis 2·μ < λ is used.
- **Part 1, unknown weights.** `weights_of_compound_eq_int`: the instance `TwoUniqueSums ℤ` is found.
- **Part 2, second bullet.** `zmod6_instance`: in ZMod 6 the subgroups generated by 3 and by 2, of orders 2 and 3, are incomparable.
- **Part 2, three sources.** `three_sources`, in (ZMod 2)³:
  - The triple H₁, H₂, H₃ of order-4 subgroups containing (1, 0, 0), and the triple K₁, K₂, K₃ containing (0, 1, 0), have one union. Each triple is pairwise incomparable.
  - H₂ is not among the K's, so the triples differ, although H₁ = K₁ as sets.
- **Part 3.** `periods_instance`: n = 6, d = 2, e = 3. P_2 ∩ P_3 = P_1, the constants, and P_2 + P_3 has dimension 4.
- **Part 4.**
  - `bleed_instance`: g₁₂ = g₂₁ = 1/2 over ℚ makes 1 − g₁₂·g₂₁ = 3/4 a unit.
  - `coherence_one_both_active`: unmixed channels, with two equal active sources, have coherence 1.
- **Trivial cases.**
  - At μ = 0 the compound law is λ·p.
  - At λ = 0 on ZMod 2, `zmod2_twin_iff` gives the twins δ_0 and δ_1 of the law brief.
  - `exclusive_ne_hull` needs only 0 ∈ X₁ and some nonzero vector in the module.

**Results by part.** Unprefixed names are in `TimeFrequency.CompoundMixtureLaws` for part 1 and in `TimeFrequency.SourcesAlone` for parts 2 to 4.

- **Part 1, on any commutative group.**
  - `compound`: the compound law λ·p + μ·p ∗ p.
  - `eq_zero_of_smul_add_smul_mul`, the key step: if λd + μ(s ∗ d) = 0, with 0 ≤ 2μ ≤ λ, λ > 0, s ≥ 0 of mass 2 and the support of d inside that of s, then d = 0. `max_point` and `exists_max_abs` supply the maximum.
  - `eq_of_compound_eq`: the firm bullet, 0 ≤ μ and 2μ < λ.
  - `eq_of_compound_eq_of_eq`: the attempt λ = 2μ > 0.
  - `eq_of_compound_eq_of_le`: both together.
  - `zmod2_twin_iff`: on ZMod 2, for μ > 0 and λ ≥ 0, twins exist exactly when λ < 2μ. The witnesses are (0, 1) and (1 − c, c) with c = λ/(2μ).
  - `compound_eq_square`: completing the square.
  - `eq_of_compound_eq_uniqueSums`: over unique sums there is no threshold, for any weights with λ + 2μ ≠ 0 and elements of mass 1.
  - `isLaw_compound` and `overlap_not_determined`: with λ + μ = 1 the compound law is a law, and it equals its own compound law with λ = 1, μ = 0.
  - `two_laws_factor`: the factorization identity for two talkers.
  - `zmod2_two_laws_example`: (u, u) and ((3/4, 1/4), (3/10, 7/10)) at λ₁ = λ₂ = 2/5, μ = 1/5.
  - Measures on E:
    - `charFun_add_smul`: the characteristic function is additive in the measure, with nonnegative weights.
    - `eq_of_compound_measure_eq`: the posed bullet, with a, b ≥ 0 as `ℝ≥0` weights.
  - Unknown weights, the attempt:
    - `eq_single_of_mul_eq`: over two unique sums, a product equal to K·δ_0 with K ≠ 0 has a one-point first factor.
    - `weights_of_compound_eq`: the posed attempt.
- **Part 2.**
  - `le_or_le_of_subset_union`, and `le_or_le_of_subset_union'` for submodules: a subgroup inside a union of two is inside one of them.
  - `pair_eq_of_union_eq`, `pair_eq_of_union_eq'`: incomparable pairs are fixed by their union.
  - `pair_eq_of_cover`: the abstract step, for any transitive antisymmetric relation.
  - `pair_eq_of_union_eq_of_inter`: pairs of subgroups that meet in 0 are fixed by their union, the trivial subgroup included.
  - `exclusive`, `sumView`: the exclusive model and the one view.
  - `sumView_image_exclusive`: the image is X₁ ∪ X₂.
  - `injOn_sumView_iff`: the view is injective on the model exactly when X₁ ∩ X₂ ⊆ {0}.
  - `exclusive_determined`: determination within the class of subgroups that meet in 0.
  - `hull_exclusive`: the hull is {c | c₁ + c₂ ∈ X₁ ∪ X₂}.
  - `exclusive_ne_hull`: that hull is strictly larger than the model.
  - `three_sources`: the (ZMod 2)³ witness.
  - Attempts:
    - `exists_le_of_subset_iUnion`: over an infinite field, a subspace inside a finite union of subspaces is inside one member.
    - `subspaces_eq_of_union_eq`: finite antichains of subspaces are fixed by their union.
    - `exists_le_of_subset_iUnion_cyclic` and `subgroups_eq_of_union_eq_cyclic`: the same for subgroups of a cyclic group, where the family may be infinite.
    - `antichain_eq`: the abstract step.
- **Part 3.**
  - `per`: P_d, defined as the kernel of S_d − 1.
  - `per_inf`: P_d ∩ P_e = P_gcd, for all d and e.
  - `finrank_per`: dim P_d = d for d dividing n.
  - `add_eq_add_iff`: the mixture fixes each source up to a part in P_gcd.
  - `finrank_per_sup`: dim (P_d + P_e) = d + e − gcd.
  - `add_eq_add_iff_coprime`: for coprime periods the ambiguity is c·(1, −1).
  - `per_le_sup_iff`: when 2 ≠ 0, P_f ≤ P_d + P_e exactly when f divides d or e, for f dividing n.
  - `periods_determined`: an incomparable pair of periods is fixed by the sum.
- **Part 4.**
  - `coherence_le_one`, `coherence_eq_one_iff`: coherence is at most 1, with equality exactly for proportional channels.
  - `dependent_iff`: dependent means one silent or the two proportional.
  - `dependent_mix`: an invertible mixing keeps dependence.
  - `coherence_eq_one_iff_sources`: for nonzero channels, coherence 1 exactly when a source is silent or the two are proportional.
  - `ratio_single_talk`, `ratio_proportional`: the two ratios.
  - `cell_mem_union`: cells with one source active lie on the union of the two lines.
  - `lines_determined`: that union fixes the two lines, through part 2.
  - Bleed: `bleed_single_talk`, `bleed_unique`, `bleed_identities`, `bleed_determined`, `bleed_recover`, `bleed_kernel`.

**Not done: the attempts of part 3.**
- **When 2 = 0.** The functional used for 2 ≠ 0 is v(d + e) − v(d) − v(e) + v(0). On the indicator of the multiples of f it reads 1 + [f ∣ d + e], which is 0 in characteristic 2 when f divides d + e. It cannot be repaired by shifting the indicator:
  - The kernel of (S_d − 1)(S_e − 1) can be strictly larger than P_d + P_e when 2 = 0. For n = 12, d = 2, e = 6 over the field of 2 elements, the kernel has dimension 8 against 6.
  - So any proof there needs the finer description of the image of S_d − 1 on P_e that the brief offers.
- **Sets of periods.** The product of the S_d − 1 over D, applied to the indicator of the multiples of f and read at 0, is the alternating sum Σ_{T ⊆ D} (−1)^(|D|−|T|)·[f ∣ ΣT]. It can vanish even for an antichain:
  - For n = 60, D = {4, 6, 10} and f = 20 it is −1 + 0 − 0 + 1 = 0. No member of D and no sum of two members is a multiple of 20, while 4 + 6 + 10 = 20 is.
  - So the functional of the two-period case does not extend, and a proof needs another witness.
  - The route through the factorization of x^n − 1 into cyclotomic factors needs n invertible in K, while the brief's claim covers every field.

**Changes from the posed form.**
1. Part 1, first bullet, proved as posed (0 ≤ μ, 2μ < λ). The attempt λ = 2μ > 0 is also proved, on every commutative group, with no positivity of q beyond being a law.
2. Part 1's key step argues at a point where |p − q| is largest, in place of the posed submultiplicativity of the sum of absolute values or the strict convexity of the sum of squares. At λ = 2μ a largest point x gives (p − q)(x − a) = −(p − q)(x) for every a in the support of p + q. Taking a = x puts the largest value at 0 with the opposite sign, and taking a = 0 then forces it to vanish.
3. Part 1 over unique sums: proved for any weights with λ + 2μ ≠ 0 and elements of mass 1. This covers λ, μ ≥ 0 not both 0.
4. Part 1 unknown weights: proved under `TwoUniqueSums G` in place of `UniqueSums G`. ℤ and every ℚ-vector space have it, and Mathlib has no implication from the second to the first. q is required only to be a law.
5. Part 1 measures: the weights a, b are `ℝ≥0` and the hypothesis 0 ≤ 2b is carried by the type.
6. Part 1 "overlap is not determined" is proved as: the compound law with λ + μ = 1 is a law, and it equals its own compound law at λ = 1, μ = 0.
7. Part 2 "the same for submodules" goes through `toAddSubgroup`. Determination among exclusive models of subgroups meeting in 0 includes the case of a trivial subgroup, where incomparability fails.
8. Part 2 "the hull is larger" is proved as: the model differs from its hull whenever 0 ∈ X₁ and the module has a nonzero vector.
9. Part 3 `per_inf` holds for all d and e, not only divisors of n, and `per_le_sup_iff` needs only f ∣ n.
10. Part 3 coprime: the ambiguity is stated as a − a′ = c and b − b′ = −c for a constant c. Through `hull_cyclic` this is the line through (1, −1).
11. Part 4: a₁, a₂ linearly independent is written as a₁(1)·a₂(2) − a₁(2)·a₂(1) ≠ 0. Dependence is ∃ (α, β) ≠ 0 with αu + βv = 0.
12. Part 4 bleed: signals are elements of the ring, and "not a zero divisor" is membership in `nonZeroDivisors R`.

**What this settles.**
- Single talk restores at the level of laws what overlap alone loses. When single talk carries at least twice the weight of overlap, the talker's law is fixed on every commutative group, finite ones included; the equality case is included. On ZMod 2 below that ratio there are always twins. Over two unique sums the weights are fixed too, apart from the point mass at 0.
- What one channel cannot tell:
  - whether overlap occurs at all, since a compound law is its own compound law with no overlap;
  - on ZMod 2, which of two different laws belongs to which talker.
- A union of two models shows both, and a sum does not.
  - The exclusive model is found from its image and separated by the one view when its parts meet in 0. Its hull under that view is larger.
  - Over an infinite field, and in a cyclic group, every finite antichain of models is fixed by its union.
  - Three sources over the field of 2 elements break this.
- Periodic sources:
  - The mixture fixes each source up to the part with both periods. That part is a constant for coprime periods.
  - When 2 ≠ 0, the two periods are read from the sum unless one divides the other.
- Two channels:
  - Coherence 1 means dependent sources, not always one source.
  - The ratio in single talk is the relative transfer.
  - Bleed between separate microphones is found in single talk and removed wherever 1 − g₁₂g₂₁ is not a zero divisor. It cannot be removed when g₁₂g₂₁ = 1.

**What it leaves.**
- Part 3 in characteristic 2, and sets of periods.
- Finding the single-talk stretches or the weights from one channel.
- Two different talker laws over amplitudes without torsion.
- A choice of who talks that depends on what is said.
- Noise and stability.

**Methods.**

*The key step of part 1.*
- From λp + μp² = λq + μq² comes λd + μ s ∗ d = 0, with d = p − q and s = p + q: a nonnegative element of mass 2 whose support holds that of d.
- The convolution formula gives, at every x, λd(x) + μ Σ_{a ∈ supp s} s(a) d(x − a) = 0.
- Pick x where |d| is largest (`Finset.exists_max_image` on the support) and write v = d(x).
- Each term s(a)(v·d(x − a) + v²) is ≥ 0, because |v·d(x − a)| ≤ v². Their sum is v·Σ s(a) d(x − a) + 2v², and μ times it equals (2μ − λ)v².
- So (λ − 2μ)v² ≤ 0, which ends the case 2μ < λ.
- At λ = 2μ > 0 the sum vanishes, so every term does: d(x − a) = −v for a in the support of s.
- Since x lies in the support of d, which sits inside that of s, the choice a = x gives d(0) = −v. Then 0 is also a largest point, and the choice a = 0 gives d(0) = −d(0). So v = 0.

*ZMod 2 and the identities.*
- On ZMod 2: (f ∗ g)(0) = f₀g₀ + f₁g₁ and (f ∗ g)(1) = f₀g₁ + f₁g₀, from the finite convolution formula.
- The witnesses (0, 1) and (1 − c, c) satisfy the two coefficient identities by `ring` once λ = 2μc.
- Completing the square and the two-law identity are `linear_combination` certificates. They use the algebra-map facts μ·(λ/(2μ))·2 = λ and μ·(λ_i/μ) = λ_i.

*Unique sums.*
- (p − q)(λ + μ(p + q)) = 0. The second factor has mass λ + 2μ ≠ 0, and there are no zero divisors.

*Unknown weights.*
- Complete both squares: P = p + c, Q = q + c′ with c = λ/(2μ).
- With α = √μ and β = √μ′: (αP − βQ)(αP + βQ) = K·δ_0, where K = μc² − μ′c′².
- If K = 0, then αP = ±βQ. The masses rule out the minus sign and give α(1 + c) = β(1 + c′). Since α(1 + c) = (1 + α²)/(2α), this reads (α − β)(αβ − 1) = 0 with α, β < 1, so μ = μ′.
- If K ≠ 0, two unique sums make αP − βQ a single point mass a·δ_x, by `coeff_mul_add_of_uniqueAdd` at two distinct unique pairs.
  - Then αP + βQ = (K/a)·δ_(−x), and 2αP = a·δ_x + (K/a)·δ_(−x).
  - Since P(0) ≥ c > 0, x = 0. So p is a multiple of δ_0, hence δ_0.

*Measures.*
- `integral_add_measure` and `integral_smul_nnreal_measure` give the additivity of the characteristic function.
- With φ, ψ the two characteristic functions at t: (φ − ψ)(a + b(φ + ψ)) = 0.
- If the second factor vanishes, the real parts force a ≤ 2b, hence a = 2b. Then Re φ + Re ψ = −2 with |φ|, |ψ| ≤ 1, so φ = ψ = −1.

*Part 2.*
- A subgroup C with x ∈ C \ A and y ∈ C \ B: then x + y can lie in neither A nor B.
- Pairs are fixed by four covering facts and antisymmetry.
- With trivial members, the union collapses to the other member, which settles that case directly.
- The (ZMod 2)³ witness is decided on explicit carriers.
- Over an infinite field, C is covered by the comaps of the members, and `Subspace.exists_eq_top_of_iUnion_eq_univ` makes one of them everything.
- In a cyclic group, a generator of C lies in one member.

*Part 3.*
- Periodicity extends to integer multiples (`zsmul_periodic`). Bézout's gcd(d, e) = d·gcdA + e·gcdB then gives P_d ∩ P_e ⊆ P_gcd.
- dim P_d = d: P_d is the range of the injective pullback along ZMod n → ZMod d. The surjection comes from i = (i mod d) + ⌊i/d⌋·d.
- Containment uses the functional Δ(v) = v(d + e) − v(d) − v(e) + v(0), which vanishes on P_d + P_e. On the indicator of the multiples of f it is 1 + [f ∣ d + e], because f ∣ (y mod n) ⟺ f ∣ y for f ∣ n.

*Part 4.*
- Channels embed in `EuclideanSpace ℂ I` through `toLp`. Σ x₁·conj x₂ is the inner product ⟨x₂, x₁⟩, and Σ|x|² is the squared norm.
- `norm_inner_le_norm` gives the bound, and `norm_inner_eq_norm_iff` the equality case.
- Dependence passes through the mixing by the explicit inverse (α, β) ↦ (αa₁₁ + βa₁₂, αa₂₁ + βa₂₂), whose determinant is the posed one.
- The bleed identities are `ring` certificates. Cancellation uses `mem_nonZeroDivisors_iff`.
