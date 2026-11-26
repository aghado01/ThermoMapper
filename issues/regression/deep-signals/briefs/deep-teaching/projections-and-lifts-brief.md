# Projections and lifts for two sources: the chord between two talkers, the window that separates two periods, and the axes that remove a crossing

Posed 2026-11-25. Queued for the Lean chip the same day at the user's request (asked "Queue the projections-and-lifts brief behind slice 6?", the user answered "sure queue 'em up").

**Question.** [Where a source is alone](single-talk-and-non-overlap-brief.md) found that a source is identified where the mixture shows a union and not a sum. Three constructions do more with less. On two microphones, does the covariance of a window, a sum over cells, still say where each talker is when no cell holds one talker alone? For two periodic sources, how long a stretch of the mixture fixes both? And when two sources collide in time and frequency, how many further coordinates remove the collision? The decision each bears on: whether a two-microphone recording of two talkers can be unmixed from its own second-order statistics; how short an analysis window can be for two voices; how many feature axes a representation needs before two sources stop overlapping.

**Answers posed for proof.**

- Two microphones. In the four Stokes numbers of a 2×2 covariance, a single source is a point of the unit sphere, and a window of two sources that are orthogonal over it lies on the chord between their two points. Two windows with different power ratios fix both directions with no single-source cell. They also give, as generalized eigenvectors, two vectors that each return one source from every cell, overlapped cells included. Three sources are not fixed by three windows.
- Two periods. A mixture of sources with periods d and e is fixed by d + e − gcd(d, e) consecutive samples, about one period of each, and by no smaller set of samples. Windows of that length at different positions are different unless the mixture repeats between them.
- Lifts. Two feature fields over m parameters, with values in k coordinates, have disjoint graphs for almost every offset when k > m, and can meet for every offset when k ≤ m. Tracks over time need two coordinates, frequency and one more. Energy spread over the time-frequency plane needs three feature axes.

**Source.** Part 1's statements are the coordinating session's, worked by hand. The Stokes numbers and their sphere are those of polarization optics, and in these coordinates four times the determinant is the Minkowski form, so normalized covariances of positive determinant fill the projective model of hyperbolic 3-space, where geodesics are chords; this is recalled background and no statement below depends on it. Separation from two covariances by a generalized eigenvalue problem is in Parra and Sajda, *Blind source separation via generalized eigenvalue decomposition* (JMLR 4, 2003), read at abstract level; its abstract notes that the estimates are sensitive to errors. Part 2's first bullet is the theorem of Fine and Wilf, *Uniqueness theorems for periodic functions* (Proc. AMS 16, 1965), met through secondary sources: two sequences of periods h and k that agree on h + k − gcd(h, k) consecutive terms agree everywhere, and the bound is sharp. Mathlib has the version for words, `List.HasPeriod.gcd`. The torus behind part 2's last attempt is in Gakhar and Perea ([arXiv 2103.04540](https://arxiv.org/abs/2103.04540), abstract only). Part 3 is the coordinating session's; it corrects the count that session gave when the idea was raised, which was two axes for energy over the plane. The count is three.

**Conventions.** `coherence` and `dependent_mix` are those of [SourcesAlone.lean](../../../../../lean/Enthymemata/TimeFrequency/SourcesAlone.lean), and so is `per`, the space P_d of vectors on ZMod n with period d.

- For a in ℂ², A(a) is the 2×2 matrix with entries a(j)·conj a(k), and ⟨a, w⟩ is Σ_j conj a(j)·w(j).
- For channels x₁, x₂ on a finite window, the covariance C(x) has entries C_jk = Σ x_j·conj x_k over the window.
- The *Stokes numbers* of a Hermitian 2×2 matrix H are S0 = h₁₁ + h₂₂, S1 = h₁₁ − h₂₂, S2 = 2·Re h₁₂, S3 = 2·Im h₁₂. For a ≠ 0, n(a) is (S1, S2, S3)/S0 of A(a), and the *normalized point* of H with S0 ≠ 0 is (S1, S2, S3)/S0.
- Sources s₁, s₂ are channels, mixed as x_k = a₁(k)·s₁ + a₂(k)·s₂. P_k is Σ |s_k|² over the window. The sources are *orthogonal over the window* when Σ s₁·conj s₂ = 0.
- In part 2, L = d + e − gcd(d, e), and the window of length L at i₀ is the set of positions i₀ + k in ZMod n for k < L.
- In part 3, ℝ^k carries Lebesgue measure and "almost every" refers to it.

1. **Two microphones: covariances.**
   - 4·det H = S0² − S1² − S2² − S3², and H is positive semidefinite exactly when S0 ≥ 0 and S1² + S2² + S3² ≤ S0².
   - For a ≠ 0, n(a) has length 1. For a, b ≠ 0, n(a) = n(b) exactly when b = r·a for some r ≠ 0.
   - For nonzero channels, the normalized point of C(x) has squared length 1 − 4·C₁₁·C₂₂·(1 − coherence)/(C₁₁ + C₂₂)². So it is on the sphere exactly when the coherence is 1.
   - C(x) = P₁·A(a₁) + P₂·A(a₂) + γ·M + conj γ·Mᴴ, with γ = Σ s₁·conj s₂ and M the matrix with entries a₁(j)·conj a₂(k). So for sources orthogonal over the window, C(x) = P₁·A(a₁) + P₂·A(a₂).
   - The chord: for a₁, a₂ ≠ 0 and P₁, P₂ ≥ 0 not both 0, the normalized point of P₁·A(a₁) + P₂·A(a₂) is w·n(a₁) + (1 − w)·n(a₂), with w = P₁·|a₁|²/(P₁·|a₁|² + P₂·|a₂|²).
   - det(x·A(a₁) + y·A(a₂)) = x·y·|a₁(1)·a₂(2) − a₁(2)·a₂(1)|² for real x, y. So for linearly independent a₁, a₂, the matrices of rank at most 1 in the real span of A(a₁) and A(a₂) are the multiples of A(a₁) and the multiples of A(a₂).
   - Two windows fix both directions. Let a₁, a₂ be independent and b₁, b₂ be independent, and let the real pairs (P₁, P₂), (P₁′, P₂′) satisfy P₁·P₂′ ≠ P₂·P₁′. If P₁·A(a₁) + P₂·A(a₂) = Q₁·A(b₁) + Q₂·A(b₂) and P₁′·A(a₁) + P₂′·A(a₂) = Q₁′·A(b₁) + Q₂′·A(b₂) for some real Q, Q′, then the lines through b₁ and b₂ are the lines through a₁ and a₂, in some order.
   - Extraction. Let a₁, a₂ be independent, P₁, P₂ > 0, C = P₁·A(a₁) + P₂·A(a₂), C′ = P₁′·A(a₁) + P₂′·A(a₂), and ρ_k = P_k′/P_k.
     - If ⟨a₂, w⟩ = 0, then C′·w = ρ₁·C·w, and for every cell x = s₁·a₁ + s₂·a₂, ⟨w, x⟩ = s₁·⟨w, a₁⟩. The same with the indices exchanged.
     - If ρ₁ ≠ ρ₂, w ≠ 0 and C′·w = λ·C·w, then either λ = ρ₁ and ⟨a₂, w⟩ = 0, or λ = ρ₂ and ⟨a₁, w⟩ = 0.
     - The trace of C⁻¹·C′ is ρ₁ + ρ₂ and its determinant is ρ₁·ρ₂. So the two changes of power are read from the two covariances without the directions.
   - Any number of sources: det(Σ_k P_k·A(a_k)) = Σ_{j<k} P_j·P_k·|a_j(1)·a_k(2) − a_j(2)·a_k(1)|². So for P_k ≥ 0 and pairwise independent a_k, the sum has rank at most 1 exactly when at most one P_k is not 0: the windows of rank 1 are the windows with one source.
   - Three sources are not fixed by three windows. With the sources (1, 1), (1, −1), (1, −i) at the weights (4, 2, 2), (5, 1, 2), (3, 1, 4), and with the sources (1, −i), (1, i), (1, 1) at the weights (4, 2, 2), (3, 1, 4), (5, 1, 2), the three covariances Σ_k weight_k·A(a_k) agree window by window. Both weight matrices are invertible, and (1, −1) and (1, i) are proportional to no member of the other triple.
   - Without orthogonality nothing is fixed: for invertible B and positive semidefinite C, G = B⁻¹·C·(Bᴴ)⁻¹ is positive semidefinite and C = B·G·Bᴴ.
   - A change of mixing: M·A(a)·Mᴴ = A(M·a) and det(M·C·Mᴴ) = |det M|²·det C. So it carries single sources to single sources and chords to chords.
   - Attempt: for pairwise independent a₁, a₂, a₃ and b ≠ 0, A(b) is in the real span of the A(a_k) exactly when n(b) is in the plane through the three points n(a_k). So three sources are seen through their span only as a circle on the sphere.
   - Attempt: M microphones and M sources, with B invertible and columns b_k. The rank of B·diag(x)·Bᴴ is the number of nonzero x_k, so M windows with linearly independent power vectors fix the M lines, and for positive powers C′·w = ρ_k·C·w whenever ⟨b_j, w⟩ = 0 for every j ≠ k.
2. **The window that separates two periods.** K is a field and d and e divide n, so L ≤ n.
   - If v is in P_d ⊔ P_e and vanishes on a window of length L, then v = 0. For v = a + b, the vector (S_e − 1)·a is in P_d, vanishes on d − gcd consecutive positions, and sums to 0 over each class modulo gcd within a period, because those sums telescope. The remaining gcd positions of a period hold one member of each class, so it vanishes; then a has period gcd, v has period e, and v vanishes on e consecutive positions.
   - So if a, a′ are in P_d and b, b′ in P_e, and a + b and a′ + b′ agree on a window of length L, then a − a′ = b′ − b and this difference is in P_gcd(d, e).
   - No fewer samples suffice: for every set of fewer than L positions there is a nonzero v in P_d ⊔ P_e that vanishes on it.
   - Windows as points: if v is in P_d ⊔ P_e and v(t + k) = v(t′ + k) for every k < L, then v(i + (t′ − t)) = v(i) for every i. So for coprime d and e, a mixture with no period shorter than d·e has d·e different windows of length L, one for each pair of phases.
   - Attempt: the first bullet for sequences on ℤ with values in any type: a sequence of period d and a sequence of period e that agree on L consecutive integers are equal.
   - Attempt, last in order: for continuous g of period 1 and h of period α irrational, and offsets τ₀, …, τ_M, the vectors (f(t + τ_k))_k with f = g + h are dense, over t in ℝ, in the image of the torus (ℝ/ℤ) × (ℝ/αℤ) under (x, y) ↦ (g(x + τ_k) + h(y + τ_k))_k.
3. **The axes that remove a crossing.**
   - If φ₁, φ₂ : ℝ^m → ℝ^k are Lipschitz and m < k, then for almost every c in ℝ^k no z has φ₁(z) = φ₂(z) + c. The offsets that fail are the range of φ₁ − φ₂, a Lipschitz image of ℝ^m.
   - If k ≤ m, take φ₁ the projection on the first k coordinates and φ₂ = 0: every c in ℝ^k is attained.
   - So two tracks over time (m = 1) are apart for almost every offset once each carries two coordinates, and two fields over the time-frequency plane (m = 2) once each carries three.

**Checked before posing.** Gates, sizes and tolerances were fixed before the first run, with seed 20261203. All seven gates passed on the first run.

| Gate | Claim | Size |
| --- | --- | --- |
| G1 | Part 1, first three bullets | 2,000 Hermitian matrices, 2,000 vectors, 2,000 windows |
| G2 | Part 1, the cross terms and the chord | 2,000 windows of 2 to 8 cells |
| G3 | Part 1, the determinant and extraction: power ratios as eigenvalues, each eigenvector orthogonal to the other source and returning its own source from a cell with both active | 2,000 draws, worst error 5e-13 |
| G4 | Part 1: the three-source example in exact Gaussian integers; the determinant identity for 2 to 6 sources; the circle | 500 identities, 500 circles |
| G5 | Part 1, last attempt, for 2, 3 and 4 microphones | 300 draws, worst error 7e-14 |
| G6 | Part 2 over the fields of 2, 3, 5 and 1000003 elements for periods up to 7: every window of length L has full rank on P_d + P_e; equal windows force a period; sequences over three symbols that agree on L positions agree; over two symbols some pair agrees on L − 1 positions and differs | 7,248 windows, 5,600 equal-window pairs, 435 agreeing pairs, sharpness found for all 25 pairs of periods |
| G7 | Part 3 on piecewise linear tracks: with one coordinate every sampled offset gives a meeting, with two none does | 2,000 offsets each |

Limits of the check. Part 1 was checked on exact model covariances; nothing was estimated from data, so the sensitivity the literature reports is untouched. The statement that a positive semidefinite matrix stays so under B⁻¹·C·(Bᴴ)⁻¹, and the change-of-mixing identities, were not gated, being one-line algebra. Part 2's "no fewer samples" is a dimension count and was not gated separately; its two attempts were not checked beyond the symbol sequences of G6. Part 3's first bullet is a statement about measure and G7 is only a sanity check of it.

**Where Mathlib stands**, as found in the repository's copy on 2026-11-25: `Matrix.det_fin_two`; `List.HasPeriod.gcd` in `Data/List/PeriodicityLemma.lean`; `ZMod.chineseRemainder`; `LipschitzOnWith.dimH_image_le`, `measure_zero_of_dimH_lt`, `hausdorffMeasure_pi_real` and `dense_compl_of_dimH_lt_finrank`; `AddCircle.denseRange_zsmul_iff`. Not found: a criterion for a 2×2 Hermitian matrix to be positive semidefinite.

**Acceptance.** Part 1 apart from its two attempts. Part 2's first four bullets. Part 3. Attempt and report, in this order: Fine and Wilf on ℤ; M microphones; the circle; the torus. Read each hypothesis set for satisfiability and give an instance:

- Part 1, two windows: a₁ = (1, 0), a₂ = (1, 1), powers (1, 1) and (1, 2).
- Part 1, extraction: the same, with w = (1, −1) for source 1 and w = (0, 1) for source 2.
- Part 2: n = 6, d = 2, e = 3, L = 4, where `periods_instance` gives the dimension 4; and a nonzero v vanishing on three positions.
- Part 3: m = 1, k = 2 with φ₁(t) = (t, 0) and φ₂ = 0, where the offsets that fail are a line.

**For the report.** Say plainly what this settles and what it leaves.

- It settles: on two microphones, two talkers orthogonal over each window are located and unmixed from two covariances at different power ratios. No cell with one talker is needed, and the unmixing vectors act on every cell.
- It settles what second-order statistics do not give: with three talkers on two microphones, three windows can have two explanations; and without orthogonality over the window a covariance fixes nothing.
- It settles: two periodic sources are fixed by d + e − gcd consecutive samples and by no fewer samples of any kind.
- It settles: disjointness for almost every offset needs more coordinates than parameters, two for tracks over time and three for fields over the time-frequency plane.
- It leaves: covariances estimated from finite windows, where the sources are only nearly orthogonal. A mixing that changes across a band or over time, as in a room. The conditioning of the window map when the two periods are close or nearly commensurate. Feature fields of two talkers that are not in general position, such as equal pitch.

**Suggested modules.** `Enthymemata/TimeFrequency/TwoChannelCovariances.lean` for part 1 and `Enthymemata/TimeFrequency/PeriodWindows.lean` for part 2, both importing `SourcesAlone`; `Enthymemata/TimeFrequency/FeatureLifts.lean` for part 3.

**Working rules.** Those of the [speech and hearing sequence](../speech-hearing/README.md): the report is appended to this brief, lists each change from the posed form, gives each result's axiom set as printed, and ends in a **Methods** section; each module ends with a `#print axioms` line for every theorem and instance; no file under `docs/` is touched; each step ends with a fresh-eyes review; a result whose hypotheses cannot hold is reported as such, not as proved.

**For a later brief.** None of these is worked. Temporal coherence as the source of the couplings in the link graph of the speech and hearing sequence, after the papers on it are read. How far the unmixing vectors move when the covariances are estimated. More talkers than microphones with anchors, where the talkers are the extreme points of the observed normalized points. Circular coordinates from persistent cohomology as a reading of two pitch phases.
