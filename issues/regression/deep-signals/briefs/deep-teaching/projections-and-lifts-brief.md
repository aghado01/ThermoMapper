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

## Report (Lean chip, 2026-11-26)

**Status: proved, attempts included.** Everything the Acceptance paragraph asks for is proved without `sorry`: part 1 apart from its attempts, part 2's first four bullets, and part 3. All four attempts are also proved, three of them in a form slightly changed from the posed one, listed under the changes below:
- Fine and Wilf on ℤ, as posed.
- M microphones: the rank count and the extraction as posed. For the lines, each column of B is shown proportional to a column of B′. That this pairing is a bijection follows by counting and is not formalized.
- The circle: stated as an affine combination of the points. That three distinct points of the sphere span a plane is not formalized.
- The torus: the image is taken over ℝ × ℝ, and h needs no continuity.

No statement failed as posed.

**Modules.** Each is in the TimeFrequency barrel after StreamLength and ends with a `#print axioms` line for every theorem and instance.
- `Enthymemata/TimeFrequency/TwoChannelCovariances.lean`, part 1. It imports SourcesAlone and Mathlib's PosDef, QuadraticDiscriminant and Matrix.Rank.
- `Enthymemata/TimeFrequency/PeriodWindows.lean`, part 2. It imports SourcesAlone, `Data.List.PeriodicityLemma` and `Topology.Instances.AddCircle.DenseSubgroup`.
- `Enthymemata/TimeFrequency/FeatureLifts.lean`, part 3. It imports only Mathlib's Hausdorff dimension and Hausdorff measure.

**Checks.**
- `lake build Enthymemata.TimeFrequency` succeeds (3821 jobs) with 0 warnings.
- Meta-CI marks all three modules `PROOF-CLOSED`. Meta-CI as a whole reports FAIL, and the cause is outside this work: the untracked `Enthymemata/ReversibleJump/Bottleneck.lean` and `DirichletForm.lean` of another session are not in the Enthymemata import closure. Neither file is touched here.

**Axioms, as printed.** All 88 theorems were printed with `#print axioms`. None uses `sorryAx` or any axiom outside the standard three.
- **4 print `[propext, Quot.sound]`:**
  - PeriodWindows: `periodic_reduce`, `eq_add_val`, `shift_mem_per`, `int_periodic`.
- **84 print `[propext, Classical.choice, Quot.sound]`:**
  - TwoChannelCovariances: `sq3_normPt`, `herm_diag`, `herm_off`, `herm_ext`, `four_det`, `quad_re`, `posSemidef_iff`, `A_isHermitian`, `stokes_A`, `S0_A`, `nsq_pos`, `sq3_normPt_A`, `A_smul`, `smul_A_isHermitian`, `stokes_smul`, `eq_smul_of_A_eq`, `normPt_eq_iff`, `sum_mul_conj`, `sum_norm_sq_pos`, `sq3_normPt_cov`, `on_sphere_iff`, `cov_mix`, `cov_mix_orth`, `stokes_add`, `normPt_chord`, `det_comb`, `D_conj_ne_zero`, `det_comb_eq_zero_iff`, `ne_zero_of_D_left`, `ne_zero_of_D_right`, `A_ne_zero`, `det_A`, `D_smul`, `not_both`, `source_of_comb`, `two_windows`, `A_mulVec`, `comb_mulVec`, `ip_swap`, `extract_one`, `extract_two`, `indep_coeffs`, `ip_not_both`, `eigen_picks`, `trace_adjugate_comb`, `trace_det_ratio`, `det_sum`, `det_sum_eq_zero_iff`, `three_sources`, `no_orthogonality`, `mixing_A`, `mixing_det`, `mixing_comb`, `mixCov_apply`, `rank_mixCov`, `mixCov_eigen`, `mixCov_vecMul`, `mixCov_single`, `mixCov_lines`, `mixCov_instance`, `stokes_sum`, `normPt_apply`, `span_iff_affine`, `normPt_ne_of_D`, `windows_instance`.
  - PeriodWindows: `window_fine_wilf`, `window_congr`, `eq_zero_of_window`, `sources_of_window`, `exists_ne_zero_of_card_lt`, `period_of_equal_windows`, `windows_injective`, `windows_instance`, `int_period_of_window`, `fine_wilf_int`, `torus_dense`.
  - FeatureLifts: `meetOffsets_eq_range`, `volume_meetOffsets`, `ae_graphs_disjoint`, `lipschitz_proj`, `meetOffsets_proj`, `tracks`, `fields`, `line_instance`.

**Instances for the hypothesis sets.**
- **Part 1, two windows and extraction.** `TwoChannelCovariances.windows_instance` takes a₁ = (1, 0), a₂ = (1, 1), powers (1, 1) and (1, 2). It checks:
  - D(a₁, a₂) = 1 ≠ 0, and P₁·P₂′ = 2 ≠ 1 = P₂·P₁′;
  - ρ₁ = 1 ≠ 2 = ρ₂;
  - ⟨a₂, (1, −1)⟩ = 0 and ⟨(1, −1), a₁⟩ ≠ 0, so (1, −1) returns source 1;
  - ⟨a₁, (0, 1)⟩ = 0 and ⟨(0, 1), a₂⟩ ≠ 0, so (0, 1) returns source 2.
- **Part 1, three sources.** The example is itself the instance. Both weight matrices are invertible, with determinants −16 and 16.
- **Part 1, M microphones.** `mixCov_instance`: identity mixings and unit weights on three microphones satisfy every hypothesis of `mixCov_lines`.
- **Part 1, the circle.** The hypotheses, nonzero a_k and b, hold for the three sources of the brief's example. `normPt_ne_of_D` shows their points are distinct.
- **Part 2.** `PeriodWindows.windows_instance` takes n = 6, d = 2, e = 3, L = 4:
  - P_2 + P_3 has dimension 4 (`periods_instance`);
  - `exists_ne_zero_of_card_lt` gives a nonzero vector of it vanishing on {0, 1, 2}.
- **The torus.** The hypotheses hold for α = √2 (`irrational_sqrt_two`), g = cos 2πx and h = cos(2πx/α). This instance is given in prose only.
- **Part 3.** `line_instance`: m = 1, k = 2, φ₁(t) = (t, 0), φ₂ = 0. The offsets that fail are exactly the line {c₂ = 0}, and that line has volume 0.

**Results by part.**
- **Part 1, covariances.**
  - Basics:
    - `four_det`: 4·det H = S0² − S1² − S2² − S3², for H Hermitian.
    - `posSemidef_iff`: H ⪰ 0 ↔ S0 ≥ 0 ∧ S1² + S2² + S3² ≤ S0². This is the criterion the brief found missing from Mathlib.
    - `herm_ext`: Hermitian matrices with equal Stokes numbers are equal.
  - Single sources:
    - `sq3_normPt_A`: n(a) is a unit vector.
    - `normPt_eq_iff`: n(a) = n(b) ↔ ∃ r ≠ 0, b = r·a.
  - Windows:
    - `sq3_normPt_cov`: the formula with the coherence of SourcesAlone.
    - `on_sphere_iff`: the point is on the sphere ↔ the coherence is 1.
    - `cov_mix` and `cov_mix_orth`: the cross terms, and the orthogonal case.
    - `normPt_chord`: the chord, with w = P₁|a₁|²/(P₁|a₁|² + P₂|a₂|²).
  - Determinants:
    - `det_comb`: det(x·A(a₁) + y·A(a₂)) = x·y·|D|².
    - `det_comb_eq_zero_iff`: for D ≠ 0, the determinant is 0 ↔ x = 0 ∨ y = 0.
  - `two_windows`: the lines through b₁, b₂ are those through a₁, a₂, in some order.
  - Extraction:
    - `extract_one` and `extract_two`: the first bullet, and the same with the indices exchanged.
    - `eigen_picks`: the second bullet.
    - `trace_det_ratio`: tr(C⁻¹C′) = ρ₁ + ρ₂ and det(C⁻¹C′) = ρ₁ρ₂.
  - Any number of sources:
    - `det_sum`: det(Σ P_k·A(a_k)) = Σ_{j<k} P_j·P_k·|D(a_j, a_k)|².
    - `det_sum_eq_zero_iff`: the windows of rank 1 are the windows with one source.
  - `three_sources`: three windows with two explanations.
  - `no_orthogonality`: without orthogonality nothing is fixed.
  - Change of mixing:
    - `mixing_A`: M·A(a)·Mᴴ = A(M·a).
    - `mixing_det`: det(M·C·Mᴴ) = |det M|²·det C.
    - `mixing_comb`: chords go to chords.
  - Attempt, M microphones:
    - `rank_mixCov`: rank(B·diag(x)·Bᴴ) = #{k : x_k ≠ 0}, for invertible B.
    - `mixCov_eigen`: C′·w = (P′_k/P_k)·C·w whenever ⟨b_j, w⟩ = 0 for every j ≠ k.
    - `mixCov_lines`: M windows with an invertible weight matrix put each column of B on the line of a column of B′.
  - Attempt, the circle:
    - `span_iff_affine`: A(b) ∈ span_ℝ{A(a_k)} ↔ n(b) = Σ λ_k·n(a_k) for some λ with Σ λ_k = 1.
    - `normPt_ne_of_D`: independent sources have distinct points.
- **Part 2, the window.**
  - `eq_zero_of_window`: a vector of P_d ⊔ P_e that vanishes on L consecutive positions is 0.
  - `sources_of_window`: a − a′ = b′ − b, and this difference is in P_gcd(d, e).
  - `exists_ne_zero_of_card_lt`: for every set of fewer than L positions, some nonzero vector of P_d ⊔ P_e vanishes on it.
  - Windows as points:
    - `period_of_equal_windows`: v(i + (t′ − t)) = v(i) for every i.
    - `windows_injective`: a mixture with no nonzero period has a different window at every position.
  - Attempt: `fine_wilf_int`, Fine and Wilf on ℤ with values in any type.
  - Attempt: `torus_dense`, the vectors of samples lie in the torus image and are dense in it.
- **Part 3, lifts.**
  - `volume_meetOffsets` and `ae_graphs_disjoint`: for m < k, the failing offsets are null, and the graphs are disjoint for almost every offset.
  - `meetOffsets_proj`: for k ≤ m, the projection against 0 meets at every offset.
  - `tracks` (m = 1, k = 2) and `fields` (m = 2, k = 3): the two counts.

**Changes from the posed form.**
1. "Rank at most 1" is stated as "determinant 0" in `det_comb_eq_zero_iff` and `det_sum_eq_zero_iff`. For 2×2 matrices the two are the same.
2. `two_windows` concludes that either b₁ = r·a₁ and b₂ = r′·a₂, or b₁ = r·a₂ and b₂ = r′·a₁, for complex r and r′. That is the statement about lines.
3. `trace_det_ratio` needs only P₁, P₂ ≠ 0, not P₁, P₂ > 0. C⁻¹ is Mathlib's nonsingular inverse.
4. Attempt, M microphones:
   - The weights are complex, with an invertible weight matrix over ℂ. Real powers with linearly independent power vectors are the special case, since the determinant commutes with the cast.
   - The conclusion is one direction: each column of B is proportional to a column of B′. That the columns pair off one to one is a counting step, since two columns of B on one line of B′ would make B singular. It is not formalized.
   - `mixCov_eigen` needs only P_k ≠ 0, not positive powers, and holds for any B.
5. Attempt, the circle:
   - It is stated for any number of sources, as membership in the affine combinations of the points n(a_k), and needs only a_k, b ≠ 0.
   - For three pairwise independent sources, the points are distinct (`normPt_ne_of_D`), and three distinct points of a sphere are not collinear. So the affine combinations make up the plane through them, which the sphere meets in a circle. This last geometric step is not formalized.
6. Part 2:
   - The first bullet is proved through Fine and Wilf (`List.HasPeriod.gcd`), not through the telescoping sketch. It holds over any field.
   - "Windows as points" is proved as injectivity of t ↦ (window at t) for a mixture with no nonzero period of ZMod n. The count d·e for coprime d, e is the case n = d·e. The labelling of windows by pairs of phases, which is the Chinese remainder theorem, is not formalized.
7. Attempt, the torus:
   - The image is taken over ℝ × ℝ, which by the two periods is the image of (ℝ/ℤ) × (ℝ/αℤ).
   - Continuity of h is not needed and is dropped.
   - The offsets are any finite family τ : Fin M → ℝ.
8. Part 3:
   - "The graphs meet after offset c" is ∃ z, φ₁(z) = φ₂(z) + c.
   - "Almost every" is with respect to `volume` on Fin k → ℝ.
   - The counts are stated as: with k = m the projection meets at every offset, and with k = m + 1 Lipschitz fields are apart for almost every offset.

**What this settles.**
- On two microphones, two talkers that are orthogonal over each window are located and unmixed from two covariances at different power ratios.
  - No cell with one talker is needed.
  - The unmixing vectors are the generalized eigenvectors, and they act on every cell, overlapped cells included.
  - The two changes of power are read from tr(C⁻¹C′) and det(C⁻¹C′) without the directions.
- What second-order statistics do not give:
  - With three talkers on two microphones, three windows can have two explanations.
  - Without orthogonality over the window, a covariance fixes nothing.
- With M microphones and M talkers, M windows with independent power vectors fix every talker's line, and each talker is extracted by a vector orthogonal to the other mixing columns.
- Two periodic sources are fixed by d + e − gcd(d, e) consecutive samples. No set of fewer samples, of any shape, suffices. On ℤ the same holds for sequences with values in any alphabet.
- For incommensurate periods on ℝ, the vectors of samples at any finite set of offsets are dense in the image of the torus.
- Disjointness for almost every offset needs more coordinates than parameters: two for tracks over time, three for fields over the time-frequency plane.

**What it leaves.**
- Covariances estimated from finite windows, where the sources are only nearly orthogonal. Also, how far the generalized eigenvectors move when the covariances are estimated.
- A mixing that changes across a band or over time, as in a room.
- The conditioning of the window map when the two periods are close or nearly commensurate.
- Feature fields of two talkers that are not in general position, such as equal pitch.
- The one-to-one pairing of lines for M microphones, the non-collinearity step behind the circle, and the labelling of windows by phase pairs, each noted above.

**Methods.**

*Stokes numbers and positive semidefiniteness (part 1).*
- Write x = h₁₁, y = h₂₂ (real for Hermitian H) and z = h₁₂ = z₁ + i·z₂. Then S1² + S2² + S3² ≤ S0² is |z|² ≤ x·y, and 4·det H = (x + y)² − (x − y)² − 4|z|².
- Forward direction:
  - The quadratic form at the basis vectors gives x, y ≥ 0.
  - At v = (s, −conj z) it is x·s² − 2|z|²·s + y·|z|², nonnegative for every real s.
  - Its discriminant is therefore ≤ 0 (`discrim_le_zero`), which gives |z|²·(|z|² − x·y) ≤ 0.
- Backward direction, by the sum-of-squares identity, with v = (u₁ + i·u₂, w₁ + i·w₂):
  x·q(v) = (x·u₁ + z₁·w₁ − z₂·w₂)² + (x·u₂ + z₁·w₂ + z₂·w₁)² + (x·y − |z|²)·(w₁² + w₂²).
  - For x > 0 this gives q ≥ 0.
  - For x = 0, the bound gives z = 0, and q = y·|w|² ≥ 0.
  - x < 0 cannot occur: x·y ≥ |z|² ≥ 0 would force y ≤ 0, against S0 ≥ 0.
- Hermitian matrices are fixed by their Stokes numbers: the diagonal by S0 ± S1, h₁₂ by S2 and S3, h₂₁ = conj h₁₂, and the diagonal imaginary parts are 0.

*Single sources and windows.*
- S(A(a)) = |a|²·(1, n(a)) and A(r·a) = |r|²·A(a).
- If A(b) = c·A(a) and b_k ≠ 0, then b = (conj b_k/(c·conj a_k))·a, read entrywise.
- C₁₁ and C₂₂ are Σ|x_k|². Then |C₁₂|² = coherence·C₁₁·C₂₂ by the definition in SourcesAlone, so S1² + S2² + S3² = S0² − 4·C₁₁·C₂₂·(1 − coherence).
- The cross-term decomposition is bilinearity of the entries.
- The chord uses that the Stokes numbers are additive and real-homogeneous, with S0(P·A(a)) = P·|a|².

*Two windows.*
- det A(a) = 0, so the cross terms of det(x·A(a₁) + y·A(a₂)) leave x·y·|D|².
- Eliminating between the two window equations gives Δ·A(a₁) = α·A(b₁) + β·A(b₂), with Δ = P₁P₂′ − P₂P₁′ ≠ 0.
- The left side has determinant 0, so α = 0 or β = 0, and a₁ is proportional to b₂ or to b₁. The same holds for a₂.
- a₁ and a₂ cannot share a b_j, because D(r·b, r′·b) = 0.

*Extraction.*
- A(a)·w = ⟨a, w⟩·a, so C·w = P₁⟨a₁, w⟩·a₁ + P₂⟨a₂, w⟩·a₂.
- If ⟨a₂, w⟩ = 0, the ratio C′·w : C·w is ρ₁.
- If C′·w = λ·C·w, independence of a₁, a₂ makes both coefficients (P′_k − λP_k)⟨a_k, w⟩ vanish.
- w ≠ 0 forces one ⟨a_k, w⟩ ≠ 0, because the 2×2 system has determinant conj D. That fixes λ = ρ_k, and ρ₁ ≠ ρ₂ kills the other inner product.
- C⁻¹ = adj(C)/det C. The trace of adj(C)·C′ is the mixed determinant (P₁P₂′ + P₂P₁′)·|D|², and det(C⁻¹C′) = det C′/det C.

*Any number of sources.*
- `det_fin_two` of the sums is a double sum Σ_{j,k} f(j, k).
- Split it at k < j, k = j (zero) and k > j, then exchange the first part to k > j. Each pair gives f(j, k) + f(k, j) = P_j·P_k·|D_jk|².
- With P ≥ 0, all the terms are real and nonnegative, so the sum is 0 exactly when every term is.

*The other part 1 items.*
- The three-source example is checked entrywise over ℂ by `norm_num`. The weight determinants are −16 and 16, and non-proportionality is a comparison of components.
- No orthogonality: `PosSemidef.mul_mul_conjTranspose_same` with B⁻¹ and (B⁻¹)ᴴ = (Bᴴ)⁻¹.
- Change of mixing: by entries, det multiplicative, and det Mᴴ = conj det M.

*M microphones.*
- Rank is unchanged by invertible factors on either side. Then use `rank_diagonal`.
- Extraction: Bᴴ·w = ⟨b_k, w⟩·e_k when ⟨b_j, w⟩ = 0 for j ≠ k.
- Lines:
  - c = e_k·W⁻¹ satisfies Σ_r c_r·W_r = e_k. Linearity of x ↦ B·diag(x)·Bᴴ then gives A(b_k) = B′·diag(c·Q)·B′ᴴ.
  - Rank 1 forces c·Q = q·e_m.
  - Entrywise, b_k(i)·conj b_k(j₀) = q·b′_m(i)·conj b′_m(j₀), with b_k(j₀) ≠ 0 because a zero column would make det B = 0. Hence b′_m = c′·b_k.

*The circle.*
- The Stokes map is real-linear on sums Σ μ_k·A(a_k).
- If A(b) = Σ μ_k·A(a_k), divide the Stokes four-vectors by |b|². This gives λ_k = μ_k·|a_k|²/|b|² with Σ λ_k = 1 and n(b) = Σ λ_k·n(a_k).
- Conversely, μ_k = λ_k·|b|²/|a_k|² reproduces the four Stokes numbers of A(b). Both sides are Hermitian, so they are equal.

*The window (part 2).*
- For v = a + b vanishing on the window, a = −b there.
- So the word of a's values on the window has periods d and e, and by `List.HasPeriod.gcd` period g = gcd(d, e).
- The window has length ≥ d and a has period d, so a has period g everywhere (`periodic_reduce`, through the first window positions). Then v has period e and vanishes on e consecutive positions, so v = 0.
- `sources_of_window` applies this to the difference of the two mixtures. a − a′ lies in P_d ∩ P_e = P_g (`per_inf`).
- Sharpness: P_d ⊔ P_e has dimension L (`finrank_per_sup`), so restriction to fewer than L positions has a nonzero kernel (`LinearMap.ker_ne_bot_of_finrank_lt`).
- Equal windows: the shift v(· + s) stays in P_d ⊔ P_e, and the difference of v and its shift vanishes on a window.

*Fine and Wilf on ℤ.*
- f = g on the L window integers, so the word there has periods d and e, hence g.
- A d-periodic sequence whose word on at least d consecutive integers has period g ∣ d has period g everywhere (`int_period_of_window`): reduce any index into the window modulo d. The same holds for g with e.
- f and g agree on g consecutive integers and both have period g, so they are equal.

*The torus.*
- AddSubgroup.closure{α, 1} = ℤα + ℤ is dense in ℝ for irrational α (`dense_addSubgroupClosure_pair_iff`).
- For a target (x, y), the map s ↦ (g(s + τ_k) + h(y + τ_k))_k is continuous. So pick u = mα + l near x − y and put t = y + mα.
- Then h(t + τ_k) = h(y + τ_k) by period α, and g(t + τ_k) = g(y + u + τ_k) by period 1.

*Lifts (part 3).*
- The failing offsets are the range of φ₁ − φ₂, which is Lipschitz.
- Its Hausdorff dimension is ≤ dimH ℝ^m = m (`LipschitzWith.dimH_range_le`, `Real.dimH_univ_pi_fin`).
- dimH < k gives μH[k] = 0 (`hausdorffMeasure_of_dimH_lt`), and μH[k] is Lebesgue measure on ℝ^k (`hausdorffMeasure_pi_real`).
- For k ≤ m, extend c by zeros to a preimage under the projection.
