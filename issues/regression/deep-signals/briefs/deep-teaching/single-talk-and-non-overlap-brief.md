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
